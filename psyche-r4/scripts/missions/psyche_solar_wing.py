"""Detailed concept checks for the Psyche sampling spacecraft solar wings."""

import math
from pathlib import Path

from spacecraft_design.engineering.propulsion_transient import STANDARD_GRAVITY_M_S2
from spacecraft_design.engineering.structural_fem import StructuralFemEvaluator


PANEL_THICKNESS_MM = 25
ROOT_GAP_MM = 25


def wing_hardware(side, direction, bus_width, wing, detail, stowed):
    """Return mounting and mechanism envelopes relative to the spacecraft bus."""
    panel_width = wing["panel_width_mm"]
    parts = {}
    root_gap = 17.5 if stowed else ROOT_GAP_MM
    for row in range(2):
        y = panel_width * (row - 0.5)
        parts[f"{side}_root_mount_{row + 1}"] = (
            (root_gap, 220, 160), (direction * (bus_width / 2 + root_gap / 2), y, 0)
        )
    if stowed:
        for index, (y_sign, z_sign) in enumerate(((-1, -1), (-1, 1), (1, -1), (1, 1)), start=1):
            parts[f"{side}_hold_down_{index}"] = (
                (root_gap, 180, 150),
                (direction * (bus_width / 2 + root_gap / 2), y_sign * 1800, z_sign * 1000),
            )
    else:
        joint_x = direction * (bus_width / 2 + ROOT_GAP_MM + wing["panel_span_mm"])
        hinge_z = detail["outboard_hinge_axis_above_midplane_mm"]
        for row in range(2):
            parts[f"{side}_span_hinge_{row + 1}"] = (
                (120, 240, PANEL_THICKNESS_MM / 2),
                (joint_x, panel_width * (row - 0.5), hinge_z),
            )
        for column in range(2):
            parts[f"{side}_row_hinge_{column + 1}"] = (
                (260, 120, PANEL_THICKNESS_MM / 2),
                (direction * (bus_width / 2 + ROOT_GAP_MM + wing["panel_span_mm"] * (column + 0.5)),
                 0, hinge_z),
            )
    return parts


def screen_solar_wing(platform, wing, materials, fem, directory):
    detail = platform["solar_wing_detail"]
    if (wing["columns"], wing["rows"]) != (2, 2):
        raise ValueError("The detailed solar wing concept requires two rows and two columns.")
    if detail["hold_downs_per_wing"] != 4:
        raise ValueError("The stowed CAD reserves four hold-down locations per wing.")
    length = wing["deployed_span_per_wing_mm"] / 1000
    width = wing["deployed_width_mm"] / 1000
    panel_mass = detail["panel_areal_mass_kg_m2"] * length * width
    mass = panel_mass + detail["mechanism_mass_per_wing_kg"]
    material = materials["materials"][detail["material_id"]]
    modulus = material["elastic_modulus_gpa"] * 1e9
    section_width, section_height = (value / 1000 for value in detail["equivalent_section_mm"])
    inertia = section_width * section_height**3 / 12
    acceleration = detail["deployed_transverse_acceleration_m_s2"]
    stiffness = detail["root_rotational_stiffness_nm_per_rad"]
    if min(length, width, panel_mass, mass, modulus, section_width, section_height, acceleration, stiffness) <= 0:
        raise ValueError("Solar wing screening inputs must be positive.")
    transverse_force = mass * acceleration
    moment = transverse_force * length / 2
    deflection = transverse_force * length**3 / (8 * modulus * inertia)
    natural_frequency = 1.8751040687**2 / (2 * math.pi * length**2) * math.sqrt(
        modulus * inertia / (mass / length)
    )
    launch_force = mass * detail["stowed_launch_acceleration_g"] * STANDARD_GRAVITY_M_S2
    structure = {
        "equivalent_section_mm": detail["equivalent_section_mm"],
        "equivalent_stiffness_material": detail["material_id"],
        "wing_mass_kg": mass,
        "panel_mass_kg_per_wing": panel_mass,
        "remaining_power_storage_mass_allocation_kg": platform["dry_mass_allocations_kg"]["power_and_storage"] - 2 * mass,
        "assumed_transverse_acceleration_m_s2": acceleration,
        "root_shear_n": transverse_force,
        "root_moment_nm": moment,
        "equivalent_root_bending_stress_mpa": moment * section_height / (2 * inertia) / 1e6,
        "fixed_root_tip_deflection_mm": deflection * 1000,
        "compliant_root_tip_deflection_mm": (deflection + length * moment / stiffness) * 1000,
        "fixed_root_first_frequency_hz": natural_frequency,
        "launch_inertial_force_n": launch_force,
        "launch_equal_share_per_hold_down_n": launch_force / detail["hold_downs_per_wing"],
    }
    directory.mkdir()
    numerical = beam_cross_check(fem, directory, length, section_width, section_height, modulus, mass, acceleration,
                                 deflection, natural_frequency)
    return {"structure": structure, "calculix": numerical, "outboard_sweep": screen_outboard_sweep(wing, detail)}


def screen_outboard_sweep(wing, detail):
    """Sample the last stage, with the inboard row pair held open and horizontal."""
    span = wing["panel_span_mm"]
    axis = detail["outboard_hinge_axis_above_midplane_mm"]
    half_thickness = PANEL_THICKNESS_MM / 2
    if axis <= half_thickness:
        raise ValueError("The outboard hinge axis must sit above the panel surface.")
    minimum_bus_plane_clearance = math.inf
    maximum_height = -math.inf
    for angle in range(181):
        theta = math.radians(angle)
        for spanwise in (0, span):
            for thickness_coordinate in (-half_thickness, half_thickness):
                offset = thickness_coordinate - axis
                x = ROOT_GAP_MM + span + spanwise * math.cos(theta) - offset * math.sin(theta)
                z = axis + spanwise * math.sin(theta) + offset * math.cos(theta)
                minimum_bus_plane_clearance = min(minimum_bus_plane_clearance, x)
                maximum_height = max(maximum_height, z)
    return {
        "scope": "outboard panel pair, during upward rotation; inboard panels already horizontal",
        "angle_step_deg": 1,
        "minimum_clearance_to_bus_side_plane_mm": minimum_bus_plane_clearance,
        "maximum_height_above_wing_midplane_mm": maximum_height,
        "folded_panel_face_gap_mm": 2 * (axis - half_thickness),
        "full_deployment_sequence_status": "pending",
    }


def beam_cross_check(fem, directory, length, width, height, modulus, mass, acceleration, deflection, frequency):
    executable = Path(fem["calculix_executable"])
    if not fem["enabled"] or not executable.is_file():
        return {"status": "unavailable"}
    name = "fixed_root_wing"
    count = 20
    density = mass / (length * width * height) / 1e12  # tonne/mm³
    element_force = mass * acceleration / count
    lines = ["*HEADING", "Psyche solar wing equivalent beam - N mm tonne s", "*NODE, NSET=NALL"]
    lines.extend(f"{node + 1},{1000 * length * node / count:.9f},0,0" for node in range(count + 1))
    lines.append("*ELEMENT, TYPE=B31, ELSET=WING")
    lines.extend(f"{element},{element},{element + 1}" for element in range(1, count + 1))
    lines.extend([
        "*MATERIAL, NAME=EQUIVALENT", "*ELASTIC", f"{modulus / 1e6},0.33",
        "*DENSITY", f"{density:.12g}", "*BEAM SECTION, ELSET=WING, MATERIAL=EQUIVALENT, SECTION=RECT",
        f"{1000 * width},{1000 * height}", "0,1,0", "*BOUNDARY", "1,1,6",
        "*STEP", "*STATIC", "*CLOAD",
    ])
    lines.extend(f"{node},3,{-element_force * (0.5 if node == count + 1 else 1):.12g}"
                 for node in range(2, count + 2))
    lines.extend(["*NODE PRINT, NSET=NALL", "U", "*END STEP", "*STEP", "*FREQUENCY", "3", "*END STEP"])
    (directory / f"{name}.inp").write_text("\n".join(lines) + "\n", encoding="ascii")
    try:
        completed = StructuralFemEvaluator._run(
            [str(executable), "-i", name], directory, str(directory), str(directory), fem["timeout_seconds"]
        )
    except OSError as exc:
        return {"status": "fail", "error": str(exc)}
    (directory / f"{name}.log").write_text(completed.stdout + completed.stderr, encoding="utf-8")
    values = StructuralFemEvaluator._parse_ccx_dat(directory / f"{name}.dat")
    values.pop("maximum_von_mises_stress_mpa")
    frequencies = values["frequencies_hz"]
    if completed.returncode or not frequencies or values["maximum_displacement_mm"] <= 0:
        return {"status": "fail", "return_code": completed.returncode, **values}
    displacement_error = abs(values["maximum_displacement_mm"] / (1000 * deflection) - 1)
    frequency_error = abs(frequencies[0] / frequency - 1)
    return {
        "status": "pass" if max(displacement_error, frequency_error) <= 0.05 else "fail",
        **values,
        "deflection_relative_error": displacement_error,
        "frequency_relative_error": frequency_error,
        "relative_tolerance": 0.05,
    }

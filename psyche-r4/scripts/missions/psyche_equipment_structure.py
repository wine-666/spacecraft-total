"""Concept beam screening of cruise tank and return-carrier support rails."""

import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

from spacecraft_design.engineering.propulsion_transient import STANDARD_GRAVITY_M_S2
from spacecraft_design.engineering.structural_fem import StructuralFemEvaluator


def equipment_supports(data, state, materials, fem, directory, cad_directory):
    import cadquery as cq

    definition = data["overall_integration"]
    config = definition["equipment_support_screen"]
    material = materials["materials"][config["material_id"]]
    tank_box = definition["internal_equipment"]["cruise_propulsion_and_tank"]
    assemblies = {
        "tank": (tank_box["center_mm"][1], state["mass_kg"]["cruise_propellant_at_separation"]
                 + data["platform"]["dry_mass_allocations_kg"]["cruise_propulsion_and_tank"]),
        "return_mount": (data["sample_return"]["mount_y_mm"], state["sample_return"]["vehicle_mass_carried_outbound_kg"]
                         + state["sample_return"]["platform_mount_kg"]),
    }
    directory.mkdir()
    cases = {}
    for name, dimensions in config["sections_mm"].items():
        width, height, *section_wall = dimensions
        wall = section_wall[0] if section_wall else 0
        if section_wall and not 0 < wall < min(width, height) / 2:
            raise ValueError(f"Invalid hollow rail wall for {name}")
        inner_width, inner_height = (width - 2 * wall, height - 2 * wall) if wall else (0, 0)
        area = width * height - inner_width * inner_height
        screens = {}
        member_mass = 0
        for assembly, (_, mass) in assemblies.items():
            geometry = config[assembly]
            span = geometry["span_mm"]
            mass_per_rail = area * span * 1e-9 * material["density_kg_m3"]
            rail_count = len(geometry["rail_offsets_y_mm"])
            member_mass += mass_per_rail * rail_count
            for direction, g, depth, inner_depth, axis in (
                ("vertical", config["vertical_load_g"], height, inner_height, 3),
                ("lateral", config["lateral_load_g"], width, inner_width, 2),
            ):
                inertia = (width * height * depth**2 - inner_width * inner_height * inner_depth**2) / 12
                result = analyze(
                    f"{assembly}_{name}_{direction}", area, inertia, depth, geometry, mass / rail_count,
                    mass_per_rail, g * STANDARD_GRAVITY_M_S2, axis, material, config, fem, directory,
                )
                screens[f"{assembly}_{direction}"] = result
        worst = max(case["displacement_with_joint_compliance_mm"] for case in screens.values())
        cases[name] = {
            "section_mm": [width, height], "wall_mm": wall, "section_area_mm2": area, "rail_mass_kg": member_mass,
            "maximum_displacement_mm": worst, "load_cases": screens,
            "screening_status": "within_allocations" if all(case["within_allocations"] for case in screens.values())
            else "exceeds_allocations",
        }
    allowable_mass = data["platform"]["dry_mass_allocations_kg"]["structure_and_interfaces"]
    eligible = [name for name, result in cases.items()
                if result["screening_status"] == "within_allocations" and result["rail_mass_kg"] <= allowable_mass]
    if config.get("joint_design") and config.get("tank_end_connection"):
        # The socket and bulkhead act in series. No finite socket stiffness
        # can reach a joint target at or above the assumed bulkhead stiffness.
        bulkhead = config["tank_end_connection"]["minimum_wall_stiffness_assumption_n_mm"]
        for name in eligible:
            joints = joint_design(config, cases[name], assemblies, material)
            target = joints["tank"].get("target_joint_stiffness_n_mm")
            cases[name]["tank_joint_target_n_mm"] = target
            if target is None or target >= bulkhead or "target_joint_stiffness_n_mm" not in joints["return_mount"]:
                cases[name]["screening_status"] = "infeasible_joint_target"
        eligible = [name for name in eligible if cases[name]["screening_status"] == "within_allocations"]
    selected = min(eligible, key=lambda name: (cases[name]["rail_mass_kg"], cases[name]["maximum_displacement_mm"]),
                   default=None)
    output = {"cases": cases, "selected": selected}
    if selected is not None:
        width, height = cases[selected]["section_mm"]
        wall = cases[selected]["wall_mm"]
        model = cq.Assembly(name="equipment_support_rails")
        for name, (y, _) in assemblies.items():
            geometry = config[name]
            for index, offset in enumerate(geometry["rail_offsets_y_mm"], 1):
                span = geometry["span_mm"]
                rail = cq.Workplane("XY").box(span, width, height)
                if wall:
                    rail = rail.cut(cq.Workplane("XY").box(span + 2, width - 2 * wall, height - 2 * wall))
                rail = rail.translate(
                    (0, y + offset, geometry["rail_center_z_mm"])
                )
                model.add(rail, name=f"{name}_support_rail_{index}")
        step = cad_directory / "equipment_support_rails.step"
        model.export(str(step))
        output.update({
            "step": f"cad/{step.name}",
            "primary_structure_allocation_remaining_kg": allowable_mass - cases[selected]["rail_mass_kg"],
        })
        if config.get("joint_design"):
            output["joint_design"] = joint_design(config, cases[selected], assemblies, material)
    return output


def joint_design(config, section, assemblies, material):
    design = config["joint_design"]
    limit = config["displacement_allocation_mm"]
    reference = config["end_joint_translational_stiffness_n_mm"]
    step = design["stiffness_increment_n_mm"]
    margin = design["stiffness_margin_fraction"]
    elements = design["modal_elements"]
    if min(step, elements, reference) <= 0 or margin < 0:
        raise ValueError("Invalid equipment joint target or mesh inputs.")

    def combined(vertical, lateral, stiffness):
        return math.hypot(*(case["analytical_displacement_mm"] + case["end_reaction_n"] / stiffness
                            for case in (vertical, lateral)))

    loads = section["load_cases"]
    cases = {}
    for name, (_, installed_mass) in assemblies.items():
        vertical, lateral = (loads[f"{name}_{axis}"] for axis in ("vertical", "lateral"))
        rigid = math.hypot(vertical["analytical_displacement_mm"], lateral["analytical_displacement_mm"])
        if rigid >= limit:
            cases[name] = {"status": "beam_exceeds_combined_displacement_with_rigid_joints"}
            continue
        total_reaction = math.hypot(vertical["end_reaction_n"], lateral["end_reaction_n"])
        # Triangle inequality sets a finite upper bracket for the stiffness needed.
        upper = 1.01 * total_reaction / (limit - rigid)
        minimum = brentq(lambda stiffness: combined(vertical, lateral, stiffness) - limit, upper * 1e-6, upper)
        target = max(reference, math.ceil(minimum * (1 + margin) / step) * step)
        geometry = config[name]
        rail_mass = section["section_area_mm2"] * geometry["span_mm"] * 1e-9 * material["density_kg_m3"]
        point_mass = installed_mass / (2 * len(geometry["rail_offsets_y_mm"]))
        directions = {}
        for key, load_case in (("vertical", vertical), ("lateral", lateral)):
            stiffness_ei = load_case["bending_rigidity_n_mm2"]
            results = [beam_mode(geometry, stiffness_ei, rail_mass, point_mass, target, count)
                       for count in (elements, 2 * elements)]
            directions[key] = {
                "local_first_frequency_hz": results[1],
                "coarse_mesh_frequency_hz": results[0],
                "mesh_relative_difference": abs(results[0] / results[1] - 1),
            }
        cases[name] = {
            "status": "joint_stiffness_target_is_screened",
            "combined_displacement_at_reference_mm": combined(vertical, lateral, reference),
            "minimum_joint_stiffness_n_mm": minimum,
            "target_joint_stiffness_n_mm": target,
            "combined_displacement_at_target_mm": combined(vertical, lateral, target),
            "maximum_end_reaction_combined_n": total_reaction,
            "local_modal": directions,
        }
    return cases


def beam_mode(geometry, ei, rail_mass_kg, equipment_pad_mass_kg, joint_stiffness, elements):
    span = geometry["span_mm"]
    edge = (span - geometry["pad_spacing_mm"]) / 2
    nodes = np.unique(np.r_[np.linspace(0, span, elements + 1), edge, span - edge])
    size = 2 * len(nodes)
    stiffness, mass = np.zeros((size, size)), np.zeros((size, size))
    for index, length in enumerate(np.diff(nodes)):
        length_sq = length**2
        dofs = slice(2 * index, 2 * index + 4)
        stiffness[dofs, dofs] += ei / length**3 * np.array([
            [12, 6 * length, -12, 6 * length],
            [6 * length, 4 * length_sq, -6 * length, 2 * length_sq],
            [-12, -6 * length, 12, -6 * length],
            [6 * length, 2 * length_sq, -6 * length, 4 * length_sq],
        ])
        mass[dofs, dofs] += (rail_mass_kg * length / span / 1000 / 420) * np.array([
            [156, 22 * length, 54, -13 * length],
            [22 * length, 4 * length_sq, 13 * length, -3 * length_sq],
            [54, 13 * length, 156, -22 * length],
            [-13 * length, -3 * length_sq, -22 * length, 4 * length_sq],
        ])
    for coordinate in (edge, span - edge):
        dof = 2 * int(np.searchsorted(nodes, coordinate))
        mass[dof, dof] += equipment_pad_mass_kg / 1000
    stiffness[0, 0] += joint_stiffness
    stiffness[-2, -2] += joint_stiffness
    first = eigh(stiffness, mass, eigvals_only=True, subset_by_index=(0, 0))[0]
    return math.sqrt(first) / (2 * math.pi)


def analyze(name, area, inertia, depth, geometry, supported_mass, rail_mass, acceleration, axis,
            material, config, fem, directory):
    span, spacing = geometry["span_mm"], geometry["pad_spacing_mm"]
    edge = (span - spacing) / 2
    if not 0 < edge < span / 2:
        raise ValueError(f"Invalid rail pad separation for {name}")
    load = supported_mass * acceleration / 2
    uniform = rail_mass * acceleration / span
    elastic = material["elastic_modulus_gpa"] * 1000
    displacement = (
        load * edge * (3 * span**2 - 4 * edge**2) / 24 + 5 * uniform * span**4 / 384
    ) / (elastic * inertia)
    stress = (load * edge + uniform * span**2 / 8) * depth / (2 * inertia)
    allowable = material["allowable_stress_mpa"] / config["design_factor"]
    reaction = load + uniform * span / 2
    stiffness = config.get("end_joint_translational_stiffness_n_mm")
    if stiffness is not None and stiffness <= 0:
        raise ValueError(f"Invalid end joint stiffness for {name}")
    joint_deflection = reaction / stiffness if stiffness is not None else 0
    total_displacement = displacement + joint_deflection
    result = {
        "equipment_pad_load_n": load, "end_reaction_n": reaction,
        "analytical_displacement_mm": displacement, "analytical_bending_stress_mpa": stress,
        "screening_allowable_mpa": allowable,
        "bending_rigidity_n_mm2": elastic * inertia,
        "displacement_with_joint_compliance_mm": total_displacement,
        "within_allocations": stress <= allowable and total_displacement <= config["displacement_allocation_mm"],
    }
    equivalent_depth = math.sqrt(12 * inertia / area)
    equivalent_breadth = area / equivalent_depth
    width, height = (equivalent_breadth, equivalent_depth) if axis == 3 else (equivalent_depth, equivalent_breadth)
    result["calculix"] = solve_case(name, width, height, span, edge, load, uniform, axis, elastic, displacement,
                                    fem, directory)
    return result


def solve_case(name, width, height, span, edge, pad_load, uniform, axis, elastic, predicted, fem, directory):
    executable = Path(fem["calculix_executable"])
    if not fem["enabled"] or not executable.is_file():
        return {"status": "unavailable"}
    coordinates = sorted({*(span * index / 20 for index in range(21)), edge, span - edge})
    count = len(coordinates)
    loads = [0.0] * count
    for index, (left, right) in enumerate(zip(coordinates, coordinates[1:])):
        half = uniform * (right - left) / 2
        loads[index] += half
        loads[index + 1] += half
    loads[coordinates.index(edge)] += pad_load
    loads[coordinates.index(span - edge)] += pad_load
    lines = ["*HEADING", name, "*NODE,NSET=NALL"]
    lines.extend(f"{index},{x:.6f},0,0" for index, x in enumerate(coordinates, 1))
    lines.append("*ELEMENT,TYPE=B31,ELSET=RAIL")
    lines.extend(f"{index},{index},{index + 1}" for index in range(1, count))
    lines.extend([
        "*MATERIAL,NAME=ALUMINUM", "*ELASTIC", f"{elastic},0.33",
        "*BEAM SECTION,ELSET=RAIL,MATERIAL=ALUMINUM,SECTION=RECT", f"{width},{height}", "0,1,0",
        "*BOUNDARY", "1,1,4", f"{count},2,3", "*STEP", "*STATIC", "*CLOAD",
    ])
    lines.extend(f"{index},{axis},{-load:.9f}" for index, load in enumerate(loads, 1))
    lines.extend(["*NODE PRINT,NSET=NALL", "U", "*END STEP"])
    (directory / f"{name}.inp").write_text("\n".join(lines) + "\n", encoding="ascii")
    try:
        solver = StructuralFemEvaluator._run(
            [str(executable), "-i", name], directory, str(directory), str(directory), fem["timeout_seconds"]
        )
    except OSError as exc:
        return {"status": "fail", "error": str(exc)}
    (directory / f"{name}.log").write_text(solver.stdout + solver.stderr, encoding="utf-8")
    parsed = StructuralFemEvaluator._parse_ccx_dat(directory / f"{name}.dat")
    measured = parsed["maximum_displacement_mm"]
    error = abs(measured / predicted - 1)
    return {"status": "pass" if solver.returncode == 0 and error <= 0.05 else "fail",
            "displacement_mm": measured, "relative_difference": error, "return_code": solver.returncode}

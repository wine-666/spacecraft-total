"""Local tank beam socket and bulkhead interface screening."""

from itertools import product
import math
from pathlib import Path

from spacecraft_design.engineering.structural_fem import StructuralFemEvaluator


def tank_end_connection(data, support, material, fem, directory, cad_directory):
    config = data["overall_integration"]["equipment_support_screen"]
    spec = config["tank_end_connection"]
    rail = support["cases"][support["selected"]]
    target = support["joint_design"]["tank"]["target_joint_stiffness_n_mm"]
    force_y = rail["load_cases"]["tank_lateral"]["end_reaction_n"]
    force_z = rail["load_cases"]["tank_vertical"]["end_reaction_n"]
    force = math.hypot(force_y, force_z)
    length = spec["length_mm"]
    flange_thickness, flange_width, flange_height = spec["flange_mm"]
    width, height = spec["outer_width_mm"], spec["outer_height_mm"]
    allowable = material["allowable_stress_mpa"] / config["design_factor"]
    directory.mkdir()
    candidates = []
    for wall in spec["wall_candidates_mm"]:
        if not 0 < wall < min(width, height) / 2:
            raise ValueError("Invalid tank connector wall thickness.")
        numerical = [solve_socket(spec, wall, force_y, force_z, material, fem, directory, refinement)
                     for refinement in (2, 3)]
        fine = numerical[-1]
        candidate = {"wall_mm": wall, "calculix": fine, "coarse_calculix": numerical[0],
                     "status": "solver_unavailable_or_failed"}
        if all(result["status"] == "solved" for result in numerical):
            displacement = fine["maximum_displacement_mm"]
            socket_stiffness = force / displacement
            coarse_error = abs(numerical[0]["maximum_displacement_mm"] / displacement - 1)
            wall_target = 1 / (1 / target - 1 / socket_stiffness) if socket_stiffness > target else None
            combined = 1 / (1 / socket_stiffness + 1 / spec["minimum_wall_stiffness_assumption_n_mm"])
            volume = length * (width * height - (width - 2 * wall) * (height - 2 * wall))
            volume += flange_thickness * flange_width * flange_height
            candidate.update({
                "socket_stiffness_n_mm": socket_stiffness, "minimum_bulkhead_stiffness_n_mm": wall_target,
                "combined_stiffness_n_mm": combined, "mesh_displacement_difference_fraction": coarse_error,
                "bracket_mass_kg": volume * material["density_kg_m3"] * 1e-9,
                "status": "passes_local_screen" if coarse_error <= 0.05 and combined >= target
                and fine["maximum_von_mises_stress_mpa"] <= allowable else "below_local_requirement",
            })
        candidates.append(candidate)
    eligible = [case for case in candidates if case["status"] == "passes_local_screen"]
    selected = min(eligible, key=lambda case: case["bracket_mass_kg"], default=None)
    bolts = bolt_group(spec, force_y, force_z, config["design_factor"])
    selected_bolts = next((item for item in bolts if item["status"] == "passes_local_screen"), None)
    result = {"candidates": candidates, "bolt_group": bolts, "required_load_resultant_n": force,
              "selected_wall_mm": selected["wall_mm"] if selected else None,
              "selected_bolt_count": selected_bolts["count"] if selected_bolts else None}
    if selected and selected_bolts:
        result["step"] = export_brackets(config, spec, data, selected["wall_mm"],
                                         selected_bolts["count"], cad_directory)
        result["remaining_primary_structure_kg_excluding_fasteners"] = (
            support["primary_structure_allocation_remaining_kg"] - 4 * selected["bracket_mass_kg"]
        )
    return result


def bolt_group(spec, force_y, force_z, design_factor):
    half_y, half_z = spec["bolt_grid_half_span_yz_mm"]
    corners = list(product((-half_y, half_y), (-half_z, half_z)))
    length = spec["length_mm"]
    design_shear = design_factor * math.hypot(force_y, force_z)
    # Two moments at the flange plane from the offset load.
    my, mz = -design_factor * force_z * length, design_factor * force_y * length
    preload = spec["bolt_preload_n"]
    proof_force = spec["bolt_tensile_area_mm2"] * spec["bolt_proof_stress_mpa"]
    results = []
    for coordinates in (corners + [(-half_y, 0), (half_y, 0)],
                        corners + [(-half_y, 0), (half_y, 0), (0, -half_z), (0, half_z)]):
        iy, iz = sum(z*z for _, z in coordinates), sum(y*y for y, _ in coordinates)
        tension = [max(0, my*z / iy - mz*y / iz) for y, z in coordinates]
        # Remove estimated unloading from the retained clamp before crediting friction.
        clamp = max(0, len(coordinates) * preload * spec["retained_preload_fraction"] - sum(tension))
        slip = clamp * spec["contact_friction"]
        bolt = preload + max(tension)
        results.append({"count": len(coordinates), "hole_centers_yz_mm": coordinates,
                        "design_shear_n": design_shear, "friction_capacity_n": slip, "slip_margin_n": slip - design_shear,
                        "peak_bolt_tension_with_preload_n": bolt, "proof_force_assumption_n": proof_force,
                        "status": "passes_local_screen" if slip >= design_shear and bolt <= proof_force
                        else "below_local_requirement"})
    return results


def solve_socket(spec, wall, fy, fz, material, fem, directory, refinement):
    executable = Path(fem["calculix_executable"])
    if not fem["enabled"] or not executable.is_file():
        return {"status": "unavailable"}
    width, height, length = spec["outer_width_mm"], spec["outer_height_mm"], spec["length_mm"]
    name = f"tank_socket_{wall:g}mm_mesh_{refinement}"

    def grid(extent):
        points = [-extent/2, -extent/2 + wall, extent/2 - wall, extent/2]
        return [left + (right - left) * k / (scale * refinement)
                for left, right, scale in zip(points, points[1:], (1, 4, 1))
                for k in range(scale * refinement)] + [points[-1]]

    xs = [length * i / (4 * refinement) for i in range(4 * refinement + 1)]
    ys, zs = grid(width), grid(height)
    nodes, elements, face_weights = {}, [], {}
    for i, j, k in product(range(len(xs)-1), range(len(ys)-1), range(len(zs)-1)):
        if refinement <= j < len(ys)-1-refinement and refinement <= k < len(zs)-1-refinement:
            continue
        keys = [(i+di, j+dj, k+dk) for di, dj, dk in
                ((0,0,0), (1,0,0), (1,1,0), (0,1,0), (0,0,1), (1,0,1), (1,1,1), (0,1,1))]
        for key in keys:
            nodes.setdefault(key, len(nodes) + 1)
            if key[0] == len(xs)-1:
                weight = (ys[j+1] - ys[j]) * (zs[k+1] - zs[k]) / 4
                face_weights[key] = face_weights.get(key, 0) + weight
        elements.append([nodes[key] for key in keys])
    area = sum(face_weights.values())
    lines = ["*HEADING", name, "*NODE,NSET=NALL"]
    lines.extend(f"{n},{xs[i]:.9f},{ys[j]:.9f},{zs[k]:.9f}" for (i, j, k), n in nodes.items())
    lines.append("*ELEMENT,TYPE=C3D8I,ELSET=SOCKET")
    lines.extend(f"{n}," + ",".join(map(str, ids)) for n, ids in enumerate(elements, 1))
    lines.extend(["*MATERIAL,NAME=ALUMINUM", "*ELASTIC", f"{material['elastic_modulus_gpa']*1000},0.33",
                  "*SOLID SECTION,ELSET=SOCKET,MATERIAL=ALUMINUM", "*BOUNDARY"])
    lines.extend(f"{n},1,3" for key, n in nodes.items() if key[0] == 0)
    lines.extend(["*STEP", "*STATIC", "*CLOAD"])
    for key, weight in face_weights.items():
        lines.extend([f"{nodes[key]},2,{fy*weight/area:.10f}", f"{nodes[key]},3,{fz*weight/area:.10f}"])
    lines.extend(["*NODE PRINT,NSET=NALL", "U", "*EL PRINT,ELSET=SOCKET", "S", "*END STEP"])
    (directory / f"{name}.inp").write_text("\n".join(lines) + "\n", encoding="ascii")
    completed = StructuralFemEvaluator._run(
        [str(executable), "-i", name], directory, str(directory), str(directory), fem["timeout_seconds"]
    )
    (directory / f"{name}.log").write_text(completed.stdout + completed.stderr, encoding="utf-8")
    parsed = StructuralFemEvaluator._parse_ccx_dat(directory / f"{name}.dat")
    valid = not completed.returncode and parsed["maximum_displacement_mm"] > 0 and parsed["maximum_von_mises_stress_mpa"] > 0
    return {**parsed, "status": "solved" if valid else "solver_failed", "elements": len(elements)}


def export_brackets(config, spec, data, wall, bolt_count, directory):
    import cadquery as cq

    length, width, height = (spec[key] for key in ("length_mm", "outer_width_mm", "outer_height_mm"))
    flange_x, flange_y, flange_z = spec["flange_mm"]
    half_y, half_z = spec["bolt_grid_half_span_yz_mm"]
    centers = list(product((-half_y, half_y), (-half_z, half_z))) + [(-half_y, 0), (half_y, 0)]
    if bolt_count == 8:
        centers += [(0, -half_z), (0, half_z)]
    flange = cq.Workplane("XY").box(flange_x, flange_y, flange_z)
    for y, z in centers:
        flange = flange.cut(cq.Workplane("YZ").center(y,z).circle(6.5).extrude(flange_x + 2, both=True))
    socket = cq.Workplane("XY").box(length, width, height)
    socket = socket.cut(cq.Workplane("XY").box(length + 2, width - 2 * wall, height - 2 * wall))
    tank = config["tank"]
    bay_y = data["overall_integration"]["internal_equipment"]["cruise_propulsion_and_tank"]["center_mm"][1]
    assembly = cq.Assembly(name="tank_end_connections")
    for index, (sign, offset) in enumerate(product((-1, 1), tank["rail_offsets_y_mm"]), 1):
        start = tank["span_mm"] / 2
        y, z = bay_y + offset, tank["rail_center_z_mm"]
        assembly.add(socket.translate((sign * (start + length / 2), y, z)), name=f"socket_{index}")
        assembly.add(flange.translate((sign * (start + length + flange_x / 2), y, z)), name=f"bolt_flange_{index}")
    path = directory / "tank_end_connections.step"
    assembly.export(str(path))
    return f"cad/{path.name}"

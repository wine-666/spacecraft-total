"""Equipment integration and quasi-static attached-load screening for Psyche."""

from itertools import combinations

import numpy as np


def support_centers_mm(bus_size_mm, leg_height_mm):
    width, depth, height = bus_size_mm
    return {
        f"support_{x_sign}_{y_sign}": (
            x_sign * width * 0.37, y_sign * depth * 0.37, -height / 2 - leg_height_mm / 2
        )
        for x_sign, y_sign in ((-1, -1), (-1, 1), (1, -1), (1, 1))
    }


def internal_layout(data, directory):
    import cadquery as cq

    definition = data["overall_integration"]
    half_bus = np.array(data["platform"]["bus_size_mm"]) / 2
    reserve = definition["wall_and_service_reserve_mm"]
    assembly = cq.Assembly(name="bus_internal_equipment")
    envelopes = {}
    for name, item in definition["internal_equipment"].items():
        center, size = np.array(item["center_mm"]), np.array(item["size_mm"])
        if len(center) != 3 or len(size) != 3 or np.any(size <= 0):
            raise ValueError(f"Invalid internal equipment envelope: {name}")
        envelopes[name] = (center - size / 2, center + size / 2)
        assembly.add(cq.Workplane("XY").box(*size).translate(tuple(center)).val(), name=name)
    clearances = {
        name: float(min(np.min(low + half_bus - reserve), np.min(half_bus - reserve - high)))
        for name, (low, high) in envelopes.items()
    }
    overlaps = [
        [a, b] for (a, (low_a, high_a)), (b, (low_b, high_b)) in combinations(envelopes.items(), 2)
        if np.all(np.minimum(high_a, high_b) > np.maximum(low_a, low_b))
    ]
    step = directory / "internal_equipment.step"
    assembly.export(str(step))
    return {
        "step": f"cad/{step.name}",
        "equipment_group_count": len(envelopes),
        "wall_and_service_reserve_mm": reserve,
        "minimum_clearance_beyond_service_reserve_mm": min(clearances.values()),
        "clearance_by_group_mm": clearances,
        "overlaps": overlaps,
        "status": "pass" if not overlaps and min(clearances.values()) >= 0 else "fail",
    }


def phased_mass(data, mass_budget, solar_detail, sample_return=None):
    platform, sample = data["platform"], data["sampling_interface"]
    definition = data["overall_integration"]
    equipment = definition["internal_equipment"]
    allocations = platform["dry_mass_allocations_kg"]
    origin = (0, 0, 0)
    wing_mass = solar_detail["structure"]["wing_mass_kg"]
    power_mass = allocations["power_and_storage"] - 2 * wing_mass
    if power_mass < 0:
        raise ValueError("Solar wing mass exceeds the power and storage allocation.")
    bus_height = platform["bus_size_mm"][2]
    leg_height = sample.get("ground_clearance_mm", sample["work_envelope_mm"][2])
    base = [
        (power_mass if category == "power_and_storage" else allocations[category], item["center_mm"])
        for category, item in equipment.items()
    ]
    base.extend([
        (allocations["structure_and_interfaces"], origin),
        (allocations["mass_growth_allowance"], origin),
        (sample["package_mass_kg"], sample.get("stowed_cg_bus_mm", (0, 0, -(bus_height + sample["stowed_size_mm"][2]) / 2))),
        (mass_budget["near_surface_propellant_allocation"], equipment["near_surface_propulsion_and_tank"]["center_mm"]),
    ])
    if "sample_transfer" in allocations:
        base.append((allocations["sample_transfer"], definition["s2"]["transfer_cg_mm"]))
    cruise_full = mass_budget["cruise_propellant_at_separation"]
    cruise_remaining = cruise_full - mass_budget["cruise_propellant_consumed"]
    stages = {}
    cases = [
        ("separation", False, cruise_full, 0, mass_budget["separation"]),
        ("after_cruise", False, cruise_remaining, 0, mass_budget["after_cruise"]),
        ("attached_empty", True, cruise_remaining, 0, mass_budget["after_cruise"]),
        ("after_sampling_nominal", True, cruise_remaining, sample["sample_nominal_kg"],
         mass_budget["after_sampling_upper_bound_nominal"]),
        ("after_sampling_capacity_case", True, cruise_remaining, sample["sample_capacity_case_kg"],
         mass_budget["after_sampling_upper_bound_capacity_case"]),
    ]
    if sample_return is not None:
        spec = data["sample_return"]
        antenna = spec["external_antenna_mass_kg"]
        if not 0 <= antenna <= allocations["telecommunications"]:
            raise ValueError("External antenna mass exceeds telecommunications allocation.")
        base.extend([
            (-antenna, equipment["telecommunications"]["center_mm"]),
            (antenna, (0, spec["antenna_y_mm"], bus_height / 2 + 190)),
            (sample_return["platform_mount_kg"], sample_return["mount_center_mm"]),
        ])
        cases.extend([
            ("loaded_return_attached", True, cruise_remaining, spec["sample_kg"], mass_budget["loaded_return_attached"]),
            ("platform_after_return_release", True, cruise_remaining, 0, mass_budget["platform_after_return_release"]),
        ])
    for name, attached, cruise_fuel, collected, expected in cases:
        sample_center = definition["sample_storage_center_mm"]
        if name == "loaded_return_attached":
            sample_center = sample_return["vehicle_center_mm"]
        # Equal port/starboard wings at z=y=0 cancel their first moments in all stages.
        stage = base + [
            (2 * wing_mass, origin),
            (cruise_fuel, equipment["cruise_propulsion_and_tank"]["center_mm"]),
            (collected, sample_center),
        ]
        if sample_return is not None and name != "platform_after_return_release":
            stage.append((sample_return["vehicle_mass_carried_outbound_kg"], sample_return["vehicle_center_mm"]))
        if name in ("loaded_return_attached", "platform_after_return_release") and "residue_kg" in sample:
            stage.append((sample["residue_kg"], sample["residue_center_mm"]))
        support_height = leg_height if attached else 200
        stage.extend((allocations["support_and_fixation"] / 4, center)
                     for center in support_centers_mm(platform["bus_size_mm"], support_height).values())
        total = sum(mass for mass, _ in stage)
        center = sum(mass * np.array(position) for mass, position in stage) / total
        stages[name] = {
            "mass_kg": total,
            "cg_mm": center.tolist(),
            "mass_residual_kg": total - expected,
            "near_surface_propellant_kg": mass_budget["near_surface_propellant_allocation"],
        }
    return stages


def contact_screening(data, mass_stage, missing_foot=None):
    definition = data["overall_integration"]["contact_screening"]
    bus_size = data["platform"]["bus_size_mm"]
    sample = data["sampling_interface"]
    leg_height = sample.get("ground_clearance_mm", sample["work_envelope_mm"][2])
    plane_z = -bus_size[2] / 2 - leg_height
    feet = {
        name: np.array([x, y, plane_z]) / 1000
        for name, (x, y, _) in support_centers_mm(bus_size, leg_height).items()
    }
    if missing_foot is not None:
        del feet[missing_foot]
    basis = np.eye(3)
    influence = np.column_stack([
        np.r_[axis, np.cross(position, axis)] for position in feet.values() for axis in basis
    ])
    cg_m = np.array(mass_stage["cg_mm"]) / 1000
    tool_point_m = np.array([*definition["tool_force_surface_xy_mm"], plane_z]) / 1000
    friction = definition["friction_coefficient"]
    if friction < 0:
        raise ValueError("The friction coefficient must be nonnegative.")
    cases = {}
    for name, case in definition["cases"].items():
        gravity = case["effective_gravity_m_s2"]
        if gravity <= 0:
            raise ValueError("Effective gravity magnitude must be positive.")
        weight = np.array([0, 0, -mass_stage["mass_kg"] * gravity])
        tool_force = np.array(case["tool_force_n"])
        moment = np.cross(cg_m, weight) + np.cross(tool_point_m, tool_force) + case["tool_couple_nm"]
        external = np.r_[weight + tool_force, moment]
        solution, _, _, _ = np.linalg.lstsq(influence, -external, rcond=None)
        error = influence @ solution + external
        reactions = {}
        for foot_name, vector in zip(feet, solution.reshape(-1, 3)):
            compression = max(0.0, vector[2])
            shear = float(np.linalg.norm(vector[:2]))
            reactions[foot_name] = {
                "reaction_n": vector.tolist(),
                "tension_demand_n": float(max(0.0, -vector[2])),
                "friction_only_shear_capacity_n": friction * compression,
                "shear_demand_above_friction_n": float(max(0.0, shear - friction * compression)),
            }
        tension = max(item["tension_demand_n"] for item in reactions.values())
        excess = max(item["shear_demand_above_friction_n"] for item in reactions.values())
        cases[name] = {
            "weight_n": abs(float(weight[2])),
            "net_required_normal_reaction_n": -float(external[2]),
            "maximum_foot_compression_n": float(max(0, np.max(solution[2::3]))),
            "reactions": reactions,
            "maximum_foot_tension_demand_n": tension,
            "maximum_foot_shear_above_friction_n": excess,
            "force_balance_residual_n": float(np.linalg.norm(error[:3])),
            "moment_balance_residual_nm": float(np.linalg.norm(error[3:])),
            "support_only_status": "fixation_required" if max(tension, excess) > 1e-8 else "within_assumptions",
        }
    return {"foot_locations_m": {key: value.tolist() for key, value in feet.items()}, "cases": cases}

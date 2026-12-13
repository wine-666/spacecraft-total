import copy
import math
from typing import Any

from spacecraft_design.engineering.spacecraft_cad import form_factor_dimensions_mm
from spacecraft_design.engineering.cad_layout import (
    Envelope,
    ZonedInternalLayoutOptimizer,
)


def bus_dimensions_mm(mission_config: dict[str, Any]) -> tuple[float, float, float]:
    physical = mission_config.get("physical_sizing", {})
    dimensions = physical.get("bus_dimensions_mm")
    if dimensions:
        return tuple(float(value) for value in dimensions)
    return form_factor_dimensions_mm(int(mission_config["mission"]["unit_size"]))


class MassVolumeSizingEvaluator:
    def synchronize(
        self, mission_config: dict[str, Any]
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        synchronized = copy.deepcopy(mission_config)
        platform = synchronized.get("platform", {})
        if platform.get("sizing_mode") != "mass_optimized_unconstrained_volume":
            dimensions = form_factor_dimensions_mm(
                int(synchronized["mission"]["unit_size"])
            )
            report = {
                "status": "pass",
                "mode": "legacy_form_factor",
                "bus_dimensions_mm": list(dimensions),
                "volume_limit_active": True,
                "checks": [],
                "failed_checks": [],
            }
            synchronized["physical_sizing"] = report
            return synchronized, report

        assumptions = platform["physical_assumptions"]
        budgets = synchronized["budgets"]
        masses = budgets["mass"]["subsystems_kg"]
        power = budgets["power"]
        propulsion = budgets["propulsion"]

        battery_mass = float(power["battery_capacity_wh"]) / float(
            assumptions["battery_specific_energy_wh_kg"]
        )
        battery_volume_l = float(power["battery_capacity_wh"]) / float(
            assumptions["battery_volumetric_energy_wh_l"]
        )
        solar_array_area_m2 = float(power["solar_array_power_w"]) / float(
            assumptions["solar_array_specific_power_w_m2"]
        )
        solar_array_mass = float(power["solar_array_power_w"]) / float(
            assumptions["solar_array_specific_power_w_kg"]
        )
        required_power_mass = (
            battery_mass
            + solar_array_mass
            + float(assumptions["power_electronics_fixed_mass_kg"])
        )
        masses["power"] = round(max(float(masses["power"]), required_power_mass), 6)

        propellant_mass = float(propulsion["propellant_mass_kg"])
        propulsion_hardware_mass = float(
            propulsion["tank_thruster_hardware_mass_kg"]
        )
        propulsion_hardware_volume_l = propulsion_hardware_mass / float(
            assumptions["propulsion_hardware_bulk_density_kg_l"]
        )

        subsystem_power_w = {
            "payload": float(power["payload_power_w"]),
            "telecom": float(power["telecom_power_w"]),
            "adcs": float(power["adcs_power_w"]),
            "cdh": float(power["bus_power_w"]),
            "thermal": float(power["thermal_power_w"]),
        }
        bulk_density = assumptions["subsystem_bulk_density_kg_l"]
        power_density = assumptions["electronics_power_density_w_l"]
        product_volume_minima_l = synchronized.get(
            "product_geometry_allocations", {}
        ).get("volume_minima_l", {})
        volumes_l = {
            name: max(
                float(masses[name]) / float(bulk_density[name]),
                load_w / float(power_density[name]),
                float(product_volume_minima_l.get(name, 0.0)),
            )
            for name, load_w in subsystem_power_w.items()
        }
        volumes_l["power"] = (
            max(
                battery_volume_l
                + solar_array_area_m2
                * float(assumptions["stowed_solar_array_thickness_mm"])
                + float(assumptions["power_electronics_volume_l"]),
                float(product_volume_minima_l.get("power", 0.0)),
            )
        )
        packing_fraction = float(assumptions["target_internal_packing_fraction"])
        aspect_x, aspect_y, aspect_z = (
            float(value) for value in assumptions["preferred_bus_aspect_ratio"]
        )
        increment_mm = float(assumptions["dimension_increment_mm"])
        auto_size_propellant = bool(propulsion.get("auto_size_propellant", False))
        required_delta_v_m_s = float(
            synchronized["scenario"].get("required_delta_v_m_s", 0.0)
        )
        minimum_reserve_kg = float(
            propulsion.get("minimum_propellant_reserve_kg", 0.0)
        )
        propellant_design_factor = float(
            propulsion.get("propellant_design_factor", 1.0)
        )
        for _ in range(12):
            masses["propulsion"] = round(
                propellant_mass + propulsion_hardware_mass, 6
            )
            tank_internal_volume_l = (
                propellant_mass
                / float(assumptions["propellant_density_kg_l"])
                / float(assumptions["tank_fill_fraction"])
            )
            volumes_l["propulsion"] = (
                tank_internal_volume_l
                + max(
                    propulsion_hardware_volume_l,
                    float(product_volume_minima_l.get("propulsion", 0.0)),
                )
            )
            internal_equipment_volume_l = sum(volumes_l.values())
            required_bus_volume_l = internal_equipment_volume_l / packing_fraction
            scale_mm = (
                required_bus_volume_l
                * 1.0e6
                / (aspect_x * aspect_y * aspect_z)
            ) ** (1.0 / 3.0)
            dimensions = [
                math.ceil(scale_mm * aspect / increment_mm) * increment_mm
                for aspect in (aspect_x, aspect_y, aspect_z)
            ]
            allocations = synchronized.get("product_geometry_allocations", {}).get(
                "items", []
            )
            payload_height_mm = max(
                (
                    float(item["packed_envelope_mm"][2])
                    for item in allocations
                    if item.get("volume_domain") == "payload"
                ),
                default=0.0,
            )
            thruster_height_mm = max(
                (
                    float(item["unit_envelope_mm"][2])
                    for item in allocations
                    if item.get("volume_domain") == "propulsion"
                    and item.get("mode") == "distributed_units"
                ),
                default=0.0,
            )
            tank_envelope_volume_mm3 = 1.10 * tank_internal_volume_l * 1.0e6
            tank_radius_mm = min(
                0.22 * min(dimensions[0], dimensions[1]),
                max(
                    75.0,
                    (tank_envelope_volume_mm3 / (2.2 * math.pi)) ** (1.0 / 3.0),
                ),
            )
            tank_height_mm = max(
                min(70.0, 0.19 * dimensions[2]),
                tank_envelope_volume_mm3 / (math.pi * tank_radius_mm**2),
            )
            internal_clearance_mm = float(
                assumptions.get("solar_array_topology", {}).get(
                    "internal_component_clearance_mm", 12.0
                )
            )
            zoned_height_minimum_mm = (
                payload_height_mm
                + thruster_height_mm
                + tank_height_mm
                + 4.0 * internal_clearance_mm
                + 4.0
            )
            dimensions[2] = max(
                dimensions[2],
                math.ceil(zoned_height_minimum_mm / increment_mm) * increment_mm,
            )
            dimensions, internal_layout_sizing = self._close_internal_layout(
                dimensions=dimensions,
                increment_mm=increment_mm,
                aspect_ratio=(aspect_x, aspect_y, aspect_z),
                volumes_l=volumes_l,
                battery_volume_l=battery_volume_l,
                tank_internal_volume_l=tank_internal_volume_l,
                propulsion_hardware_volume_l=propulsion_hardware_volume_l,
                propulsion=propulsion,
                allocations=allocations,
                clearance_mm=internal_clearance_mm,
            )
            actual_bus_volume_l = math.prod(dimensions) / 1.0e6
            actual_packing_fraction = (
                internal_equipment_volume_l / actual_bus_volume_l
            )
            surface_area_m2 = 2.0 * (
                dimensions[0] * dimensions[1]
                + dimensions[0] * dimensions[2]
                + dimensions[1] * dimensions[2]
            ) / 1.0e6
            internal_deck_count = int(
                assumptions.get("internal_deck_count_for_mass", 0)
            )
            internal_deck_area_m2 = (
                internal_deck_count * dimensions[0] * dimensions[1] / 1.0e6
            )
            load_bearing_structure_area_m2 = (
                surface_area_m2 + internal_deck_area_m2
            )
            required_structure_mass = (
                load_bearing_structure_area_m2
                * float(assumptions["structure_areal_mass_kg_m2"])
                + float(assumptions["structure_fixed_mass_kg"])
            )
            masses["structure"] = round(
                max(float(masses["structure"]), required_structure_mass), 6
            )
            if not auto_size_propellant or required_delta_v_m_s <= 0.0:
                break
            dry_mass_kg = (
                sum(
                    float(value)
                    for name, value in masses.items()
                    if name != "propulsion"
                )
                + propulsion_hardware_mass
            )
            exhaust_velocity_m_s = (
                float(propulsion["specific_impulse_s"]) * 9.80665
            )
            mass_ratio = math.exp(required_delta_v_m_s / exhaust_velocity_m_s)
            required_propellant_mass = (
                (dry_mass_kg + minimum_reserve_kg) * mass_ratio
                - dry_mass_kg
            )
            sized_propellant_mass = (
                required_propellant_mass * propellant_design_factor
            )
            if abs(sized_propellant_mass - propellant_mass) <= 1.0e-6:
                break
            propellant_mass = sized_propellant_mass

        propulsion["propellant_mass_kg"] = round(propellant_mass, 6)
        masses["propulsion"] = round(
            propellant_mass + propulsion_hardware_mass, 6
        )
        total_mass_kg = sum(float(value) for value in masses.values())
        propulsion["dry_mass_kg"] = round(total_mass_kg - propellant_mass, 6)

        checks = [
            self._check(
                "battery_specific_energy",
                float(masses["power"]) + 1.0e-6 >= required_power_mass,
                float(masses["power"]),
                required_power_mass,
                "kg",
            ),
            self._check(
                "physical_packaging_closure",
                actual_packing_fraction <= packing_fraction,
                actual_packing_fraction,
                packing_fraction,
                "ratio",
            ),
            self._check(
                "internal_layout_sizing_closure",
                internal_layout_sizing["status"] == "pass",
                1.0 if internal_layout_sizing["status"] == "pass" else 0.0,
                1.0,
                "boolean",
            ),
        ]
        failed = [item for item in checks if item["status"] == "fail"]
        report = {
            "status": "pass" if not failed else "fail",
            "mode": platform["sizing_mode"],
            "objective": "minimize_wet_mass_subject_to_physical_density_constraints",
            "volume_limit_active": False,
            "legacy_unit_size_geometry_ignored": True,
            "bus_dimensions_mm": [round(value, 3) for value in dimensions],
            "zoned_height_minimum_mm": round(zoned_height_minimum_mm, 6),
            "required_bus_volume_l": round(required_bus_volume_l, 6),
            "actual_bus_volume_l": round(actual_bus_volume_l, 6),
            "internal_equipment_volume_l": round(internal_equipment_volume_l, 6),
            "target_internal_packing_fraction": packing_fraction,
            "actual_internal_packing_fraction": round(
                actual_packing_fraction, 6
            ),
            "internal_layout_sizing": internal_layout_sizing,
            "load_bearing_structure_area_m2": round(
                load_bearing_structure_area_m2, 6
            ),
            "internal_deck_count_for_mass": internal_deck_count,
            "internal_deck_area_m2": round(internal_deck_area_m2, 6),
            "optimized_total_mass_kg": round(total_mass_kg, 6),
            "mass_limit_active": budgets["mass"].get("system_limit_kg") is not None,
            "mass_limit_kg": budgets["mass"].get("system_limit_kg"),
            "reference_mass_kg": budgets["mass"].get("reference_mass_kg"),
            "battery": {
                "capacity_wh": float(power["battery_capacity_wh"]),
                "minimum_cell_pack_mass_kg": round(battery_mass, 6),
                "minimum_pack_volume_l": round(battery_volume_l, 6),
                "specific_energy_wh_kg": float(
                    assumptions["battery_specific_energy_wh_kg"]
                ),
                "volumetric_energy_wh_l": float(
                    assumptions["battery_volumetric_energy_wh_l"]
                ),
            },
            "solar_array": {
                "rated_power_w": float(power["solar_array_power_w"]),
                "required_active_area_m2": round(solar_array_area_m2, 6),
                "minimum_mass_kg": round(solar_array_mass, 6),
            },
            "propulsion": {
                "propellant_mass_kg": propellant_mass,
                "auto_sized": auto_size_propellant,
                "required_delta_v_m_s": required_delta_v_m_s,
                "minimum_reserve_kg": minimum_reserve_kg,
                "design_factor": propellant_design_factor,
                "propellant_density_kg_l": float(
                    assumptions["propellant_density_kg_l"]
                ),
                "tank_fill_fraction": float(assumptions["tank_fill_fraction"]),
                "minimum_tank_internal_volume_l": round(
                    tank_internal_volume_l, 6
                ),
                "hardware_mass_kg": propulsion_hardware_mass,
                "hardware_volume_l": round(propulsion_hardware_volume_l, 6),
                "total_propulsion_envelope_volume_l": round(
                    volumes_l["propulsion"], 6
                ),
            },
            "subsystem_minimum_volumes_l": {
                name: round(value, 6) for name, value in volumes_l.items()
            },
            "subsystem_masses_kg": {
                name: round(float(value), 6) for name, value in masses.items()
            },
            "checks": checks,
            "failed_checks": failed,
        }
        synchronized["physical_sizing"] = report
        synchronized["platform"]["derived_bus_dimensions_mm"] = report[
            "bus_dimensions_mm"
        ]
        return synchronized, report

    @staticmethod
    def _close_internal_layout(
        *,
        dimensions: list[float],
        increment_mm: float,
        aspect_ratio: tuple[float, float, float],
        volumes_l: dict[str, float],
        battery_volume_l: float,
        tank_internal_volume_l: float,
        propulsion_hardware_volume_l: float,
        propulsion: dict[str, Any],
        allocations: list[dict[str, Any]],
        clearance_mm: float,
    ) -> tuple[list[float], dict[str, Any]]:
        allocation_by_component = {
            item["target_component"]: item for item in allocations
        }
        attempts = 0
        layout: dict[str, Any] = {"status": "fail"}
        while attempts < 40:
            attempts += 1
            width, depth, height = dimensions

            def box_for_volume(
                volume_l: float,
                width_fraction: float,
                depth_fraction: float,
                minimum_height_mm: float,
            ) -> tuple[float, float, float]:
                box_width = width_fraction * width
                box_depth = depth_fraction * depth
                return (
                    box_width,
                    box_depth,
                    max(
                        minimum_height_mm,
                        volume_l * 1.0e6 / (box_width * box_depth),
                    ),
                )

            payload_size = box_for_volume(
                volumes_l["payload"],
                0.55,
                0.55,
                min(70.0, 0.19 * height),
            )
            payload_allocation = allocation_by_component.get("payload_camera")
            if payload_allocation:
                payload_size = tuple(
                    max(
                        payload_size[axis],
                        float(payload_allocation["packed_envelope_mm"][axis]),
                    )
                    for axis in range(3)
                )
            battery_size = box_for_volume(
                battery_volume_l,
                0.58,
                0.62,
                min(48.0, 0.14 * height),
            )
            battery_allocation = allocation_by_component.get("battery_pack")
            if battery_allocation:
                battery_size = tuple(
                    max(
                        battery_size[axis],
                        float(battery_allocation["packed_envelope_mm"][axis]),
                    )
                    for axis in range(3)
                )
            avionics_size = box_for_volume(
                volumes_l["cdh"],
                0.62,
                0.62,
                min(42.0, 0.12 * height),
            )
            adcs_volume_mm3 = volumes_l["adcs"] * 1.0e6
            wheel_target_height = max(
                120.0,
                min(0.28 * height, adcs_volume_mm3 ** (1.0 / 3.0) * 1.25),
            )
            wheel_size = min(
                0.36 * min(width, depth),
                max(140.0, math.sqrt(adcs_volume_mm3 / wheel_target_height)),
            )
            wheel_envelope = (
                wheel_size,
                wheel_size,
                max(34.0, adcs_volume_mm3 / (wheel_size**2)),
            )
            tank_volume_mm3 = 1.10 * tank_internal_volume_l * 1.0e6
            tank_radius = min(
                0.22 * min(width, depth),
                max(75.0, (tank_volume_mm3 / (2.2 * math.pi)) ** (1.0 / 3.0)),
            )
            tank_height = max(
                min(70.0, 0.19 * height),
                tank_volume_mm3 / (math.pi * tank_radius**2),
            )
            control_size = box_for_volume(
                propulsion_hardware_volume_l,
                0.28,
                0.34,
                42.0,
            )
            thrust_n = max(0.0, float(propulsion.get("thrust_n", 0.0)))
            nozzle_exit_mm = max(24.0, min(95.0, 25.0 + 15.0 * math.sqrt(thrust_n)))
            chamber_length_mm = max(28.0, 0.78 * nozzle_exit_mm)
            payload_center = (
                0.0,
                0.0,
                height / 2.0 - payload_size[2] / 2.0 - 12.0,
            )
            chamber_center = (
                0.0,
                0.0,
                -height / 2.0 + 2.0 + chamber_length_mm / 2.0,
            )
            layout = ZonedInternalLayoutOptimizer().optimize(
                (width, depth, height),
                {
                    "battery_pack": battery_size,
                    "avionics_stack": avionics_size,
                    "reaction_wheel_cluster": wheel_envelope,
                    "propulsion_tank": (
                        2.0 * tank_radius,
                        2.0 * tank_radius,
                        tank_height,
                    ),
                    "propulsion_control_module": control_size,
                    "propulsion_valve_manifold": (72.0, 48.0, 34.0),
                },
                Envelope(payload_size, payload_center),
                Envelope(
                    (nozzle_exit_mm, nozzle_exit_mm, chamber_length_mm),
                    chamber_center,
                ),
                clearance_mm=clearance_mm,
            )
            if layout["status"] == "pass":
                break
            dimensions = [
                value
                + increment_mm
                * max(1, math.ceil(aspect_ratio[index]))
                for index, value in enumerate(dimensions)
            ]
        return dimensions, {
            "status": layout["status"],
            "attempt_count": attempts,
            "packing_axis": layout.get("packing_axis"),
            "vertical_clearance_to_payload_mm": layout.get(
                "vertical_clearance_to_payload_mm"
            ),
            "missing_component_centers": layout.get(
                "missing_component_centers", []
            ),
            "bus_dimensions_mm": [round(value, 3) for value in dimensions],
        }

    @staticmethod
    def _check(
        check_id: str,
        passed: bool,
        actual: float,
        limit: float,
        unit: str,
    ) -> dict[str, Any]:
        return {
            "check_id": check_id,
            "status": "pass" if passed else "fail",
            "actual": round(float(actual), 9),
            "limit": round(float(limit), 9),
            "unit": unit,
        }

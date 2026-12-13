import math
from pathlib import Path
from typing import Any

import cadquery as cq

from spacecraft_design.engineering.cad_geometry import (
    CadAssemblyState,
    form_factor_dimensions_mm,
)
from spacecraft_design.engineering.cad_validation import CadValidator
from spacecraft_design.engineering.cad_layout import (
    Envelope,
    ZonedInternalLayoutOptimizer,
    find_aabb_clearance_violations,
)
from spacecraft_design.engineering.propulsion_nozzle import PropulsionNozzleEvaluator


class SpacecraftCadAssemblyBuilder:
    def build(
        self,
        unit_size: int,
        output_path: Path,
        mission_family: str = "earth_observation",
        mission_config: dict[str, Any] | None = None,
        deployment_state: str = "deployed",
        generate_stowed: bool = True,
    ) -> dict[str, Any]:
        if deployment_state not in {"deployed", "stowed"}:
            raise ValueError("deployment_state must be 'deployed' or 'stowed'")
        physical = (mission_config or {}).get("physical_sizing", {})
        payload_config = (
            (mission_config or {}).get("budgets", {}).get("payload", {})
        )
        propulsion_config = (
            (mission_config or {}).get("budgets", {}).get("propulsion", {})
        )
        telecom_antenna = (mission_config or {}).get("telecom_antenna_geometry", {})
        if physical.get("bus_dimensions_mm"):
            width, depth, height = (
                float(value) for value in physical["bus_dimensions_mm"]
            )
        else:
            width, depth, height = form_factor_dimensions_mm(unit_size)
        wall = 2.0
        rail_size = max(8.5, 0.03 * min(width, depth))
        panel_thickness = 4.0
        topology = (
            (mission_config or {})
            .get("platform", {})
            .get("physical_assumptions", {})
            .get("solar_array_topology", {})
        )
        resolved_topology = topology.get("resolved_topology", {})
        panel_width = min(
            float(
                resolved_topology.get(
                    "panel_width_mm",
                    topology.get("maximum_panel_width_mm", 500.0),
                )
            ),
            max(180.0, 0.90 * depth),
        )
        solar_area_m2 = float(
            physical.get("solar_array", {}).get("required_active_area_m2", 0.0)
        )
        active_length_per_wing = (
            solar_area_m2 * 1.0e6 / (2.0 * panel_width)
            if solar_area_m2 > 0
            else 1.15 * height
        )
        maximum_segment_length = float(
            topology.get("maximum_segment_length_mm", active_length_per_wing)
        )
        stowed_edge_margin = min(
            float(topology.get("stowed_edge_margin_mm", 40.0)),
            0.05 * min(depth, height),
        )
        maximum_stowed_segment_length = max(180.0, height - 2.0 * stowed_edge_margin)
        default_segment_count = max(
            1,
            math.ceil(active_length_per_wing / maximum_segment_length),
            math.ceil(active_length_per_wing / maximum_stowed_segment_length),
        )
        chordwise_rows = max(
            1, int(resolved_topology.get("chordwise_rows", 1))
        )
        spanwise_columns = max(
            1,
            int(
                resolved_topology.get(
                    "spanwise_columns", default_segment_count
                )
            ),
        )
        segment_count = chordwise_rows * spanwise_columns
        segment_length = float(
            resolved_topology.get(
                "segment_length_mm",
                active_length_per_wing / segment_count,
            )
        )
        segment_gap = float(topology.get("inter_segment_hinge_gap_mm", 12.0))
        row_gap = float(topology.get("inter_row_hinge_gap_mm", segment_gap))
        panel_length = (
            spanwise_columns * segment_length
            + (spanwise_columns - 1) * segment_gap
        )
        deployed_panel_chord = (
            chordwise_rows * panel_width + (chordwise_rows - 1) * row_gap
        )
        hinge_z = 0.10 * height
        assembly = cq.Assembly(
            name=f"detailed_{unit_size}u_spacecraft_{deployment_state}"
        )
        components: list[str] = []
        envelopes: dict[str, dict[str, Any]] = {}
        minimum_volumes_l = physical.get("subsystem_minimum_volumes_l", {})
        component_materials = (
            (mission_config or {})
            .get("platform", {})
            .get("material_model", {})
            .get("component_materials", {})
        )
        route_materials = {
            "electrical_route": "copper_conductor_ptfe_insulation",
            "data_route": "shielded_copper_twinax_ptfe_jacket",
            "propellant_route": "titanium_3al2p5v_tubing",
            "route_support": "aluminum_bracket_ptfe_cushion",
            "connector": "aluminum_shell_copper_contacts_peek_insert",
        }
        optimized_layout_enabled = (
            physical.get("mode") == "mass_optimized_unconstrained_volume"
        )
        product_allocations = {
            item["target_component"]: item
            for item in (mission_config or {})
            .get("product_geometry_allocations", {})
            .get("items", [])
        }
        installed_interfaces = (
            (mission_config or {}).get("product_installed_interfaces", {}).get(
                "items", []
            )
        )
        cross_domain_routes = (mission_config or {}).get("cross_domain_routing", {})
        electrical_integrity = (mission_config or {}).get(
            "electrical_interface_integrity", {}
        )
        cad_route_geometry: list[dict[str, Any]] = []
        geometry_state = CadAssemblyState(
            width=width,
            depth=depth,
            assembly=assembly,
            components=components,
            envelopes=envelopes,
            component_materials=component_materials,
            route_materials=route_materials,
            cad_route_geometry=cad_route_geometry,
        )
        box_for_volume = geometry_state.box_for_volume
        add = geometry_state.add
        add_derived = geometry_state.add_derived
        build_route_geometry = geometry_state.build_route_geometry
        thrust_n = max(0.0, float(propulsion_config.get("thrust_n", 0.0)))
        unit_thrust_n = max(
            0.0, float(propulsion_config.get("unit_thrust_n", thrust_n))
        )
        thruster_count = max(1, int(propulsion_config.get("thruster_count", 1)))
        specific_impulse_s = max(
            1.0, float(propulsion_config.get("specific_impulse_s", 220.0))
        )
        propulsion_geometry = (
            (mission_config or {})
            .get("platform", {})
            .get("physical_assumptions", {})
            .get("propulsion_geometry", {})
        )
        if mission_config is not None and thrust_n > 0.0 and propulsion_geometry.get("status") != "pass":
            evaluated_geometry = PropulsionNozzleEvaluator().synchronize(mission_config)
            if evaluated_geometry.get("status") == "pass":
                propulsion_geometry = {
                    key: value
                    for key, value in evaluated_geometry.items()
                    if key not in {"agent", "selected_config"}
                }
        nozzle_flow_exit_diameter = float(
            propulsion_geometry.get(
                "nozzle_exit_diameter_mm",
                max(24.0, min(95.0, 25.0 + 15.0 * math.sqrt(thrust_n))),
            )
        )
        nozzle_flow_throat_diameter = float(
            propulsion_geometry.get(
                "nozzle_throat_diameter_mm",
                max(
                    3.0,
                    min(
                        0.24 * nozzle_flow_exit_diameter,
                        4.0 + 1.5 * math.sqrt(thrust_n),
                    ),
                ),
            )
        )
        nozzle_length = float(
            propulsion_geometry.get(
                "nozzle_length_mm",
                max(22.0, min(135.0, 1.35 * nozzle_flow_exit_diameter)),
            )
        )
        nozzle_wall_thickness = float(
            propulsion_geometry.get("nozzle_wall_thickness_mm", 1.0)
        )
        nozzle_exit_outer_diameter = float(
            propulsion_geometry.get(
                "nozzle_exit_outer_diameter_mm",
                nozzle_flow_exit_diameter + 2.0 * nozzle_wall_thickness,
            )
        )
        flange_diameter = float(
            propulsion_geometry.get(
                "mounting_flange_diameter_mm", 1.20 * nozzle_exit_outer_diameter
            )
        )
        flange_thickness = float(
            propulsion_geometry.get("mounting_flange_thickness_mm", 8.0)
        )
        chamber_diameter = float(
            propulsion_geometry.get(
                "chamber_diameter_mm", max(18.0, 0.58 * nozzle_exit_outer_diameter)
            )
        )
        chamber_length = float(
            propulsion_geometry.get(
                "chamber_length_mm", max(28.0, 0.78 * nozzle_exit_outer_diameter)
            )
        )
        nozzle_chamber_end_outer_diameter = float(
            propulsion_geometry.get(
                "nozzle_chamber_end_outer_diameter_mm", chamber_diameter
            )
        )
        nozzle_max_outer_diameter = max(
            nozzle_exit_outer_diameter, nozzle_chamber_end_outer_diameter
        )

        shell = (
            cq.Workplane("XY")
            .box(width, depth, height)
            .faces(">Z")
            .shell(-wall)
        )
        add(shell, "outer_shell", (0.0, 0.0, 0.0), (width, depth, height), "structure")

        for x_sign, y_sign, label in (
            (-1, -1, "neg_x_neg_y"),
            (-1, 1, "neg_x_pos_y"),
            (1, -1, "pos_x_neg_y"),
            (1, 1, "pos_x_pos_y"),
        ):
            center = (
                x_sign * (width / 2.0 + rail_size / 2.0),
                y_sign * (depth / 2.0 + rail_size / 2.0),
                0.0,
            )
            rail = cq.Workplane("XY").box(rail_size, rail_size, height + 12.0).translate(center)
            add(rail, f"primary_rail_{label}", center, (rail_size, rail_size, height + 12.0), "structure")

        deck_size = (width - 14.0, depth - 14.0, 2.0)
        if not optimized_layout_enabled:
            for index, z_fraction in enumerate((-0.34, 0.0, 0.34), start=1):
                center = (0.0, 0.0, z_fraction * height)
                deck = cq.Workplane("XY").box(*deck_size).translate(center)
                add(deck, f"internal_deck_{index}", center, deck_size, "structure")

        communications_mission = mission_family == "leo_communications"
        payload_size = box_for_volume(
            float(minimum_volumes_l.get("payload", 0.0)),
            0.55,
            0.55,
            min(70.0, 0.19 * height),
        )
        payload_product_allocation = product_allocations.get("payload_camera")
        if payload_product_allocation:
            payload_size = tuple(
                max(
                    float(payload_size[axis]),
                    float(payload_product_allocation["packed_envelope_mm"][axis]),
                )
                for axis in range(3)
            )
        payload_center = (0.0, 0.0, height / 2.0 - payload_size[2] / 2.0 - 12.0)
        payload = cq.Workplane("XY").box(*payload_size).translate(payload_center)
        if communications_mission:
            add(payload, "broadband_sdr_processor", payload_center, payload_size, "payload")
            array_size = (0.78 * width, 0.78 * depth, 5.0)
            array_center = (0.0, 0.0, height / 2.0 + array_size[2] / 2.0)
            phased_array = cq.Workplane("XY").box(*array_size).translate(array_center)
            add(phased_array, "ka_band_phased_array_panel", array_center, array_size, "payload")
            baffle_radius = 0.0
        else:
            add(payload, "payload_camera", payload_center, payload_size, "payload")
            required_aperture_mm = float(payload_config.get("aperture_mm", 0.0))
            baffle_radius = max(32.0, required_aperture_mm / 2.0 + 6.0)
            baffle_height = max(38.0, min(180.0, 0.12 * height))
            baffle_center = (0.0, 0.0, height / 2.0 + baffle_height / 2.0)
            baffle = cq.Workplane("XY").cylinder(baffle_height, baffle_radius).translate(baffle_center)
            add(
                baffle,
                "payload_aperture_baffle",
                baffle_center,
                (2.0 * baffle_radius, 2.0 * baffle_radius, baffle_height),
                "payload",
            )

        battery_size = box_for_volume(
            float(physical.get("battery", {}).get("minimum_pack_volume_l", 0.0)),
            0.58,
            0.62,
            min(48.0, 0.14 * height),
        )
        battery_product_allocation = product_allocations.get("battery_pack")
        if battery_product_allocation:
            battery_size = tuple(
                max(
                    float(battery_size[axis]),
                    float(battery_product_allocation["packed_envelope_mm"][axis]),
                )
                for axis in range(3)
            )
        avionics_size = box_for_volume(
            float(minimum_volumes_l.get("cdh", 0.0)),
            0.62,
            0.62,
            min(42.0, 0.12 * height),
        )
        adcs_volume_mm3 = float(minimum_volumes_l.get("adcs", 0.0)) * 1.0e6
        wheel_target_height = max(120.0, min(0.28 * height, adcs_volume_mm3 ** (1.0 / 3.0) * 1.25))
        wheel_size = min(
            0.36 * min(width, depth),
            max(140.0, math.sqrt(adcs_volume_mm3 / wheel_target_height)),
        )
        wheel_height = max(
            34.0,
            adcs_volume_mm3 / (wheel_size * wheel_size),
        )
        wheel_envelope_size = (wheel_size, wheel_size, wheel_height)

        tank_volume_l = float(
            physical.get("propulsion", {}).get(
                "minimum_tank_internal_volume_l", 0.0
            )
        )
        tank_envelope_volume_mm3 = 1.10 * tank_volume_l * 1.0e6
        tank_radius = min(
            0.22 * min(width, depth),
            max(75.0, (tank_envelope_volume_mm3 / (2.2 * math.pi)) ** (1.0 / 3.0)),
        )
        tank_height = max(
            min(70.0, 0.19 * height),
            tank_envelope_volume_mm3 / (math.pi * tank_radius**2),
        )
        tank_size = (2.0 * tank_radius, 2.0 * tank_radius, tank_height)
        propulsion_hardware_volume_l = float(
            physical.get("propulsion", {}).get("hardware_volume_l", 0.0)
        )
        propulsion_control_size = box_for_volume(
            propulsion_hardware_volume_l,
            0.28,
            0.34,
            42.0,
        )
        thruster_ring_radius = (
            0.0
            if thruster_count == 1
            else min(
                0.28 * min(width, depth),
                max(2.5 * flange_diameter, 0.18 * min(width, depth)),
            )
        )
        thruster_product_allocation = product_allocations.get(
            "main_thruster_hardware_body"
        )
        thruster_product_size = (
            tuple(
                float(value)
                for value in thruster_product_allocation["unit_envelope_mm"]
            )
            if thruster_product_allocation
            else (chamber_diameter, chamber_diameter, chamber_length)
        )
        if thruster_count > 1:
            thruster_ring_radius = max(
                thruster_ring_radius,
                0.80 * max(thruster_product_size[0], thruster_product_size[1]),
            )
        thruster_xy_positions = (
            [(0.0, 0.0)]
            if thruster_count == 1
            else [
                (
                    thruster_ring_radius * math.cos(2.0 * math.pi * index / thruster_count),
                    thruster_ring_radius * math.sin(2.0 * math.pi * index / thruster_count),
                )
                for index in range(thruster_count)
            ]
        )
        chamber_center = (
            0.0,
            0.0,
            -height / 2.0 + wall + chamber_length / 2.0,
        )
        chamber_cluster_size = (
            2.0 * thruster_ring_radius + max(chamber_diameter, thruster_product_size[0]),
            2.0 * thruster_ring_radius + max(chamber_diameter, thruster_product_size[1]),
            max(chamber_length, thruster_product_size[2]),
        )
        thruster_keepout_center = (
            0.0,
            0.0,
            -height / 2.0 + wall + chamber_cluster_size[2] / 2.0,
        )
        layout = {
            "status": "not_applicable",
            "method": "legacy_fractional_positions",
            "clearance_mm": 0.0,
            "packing_axis": "legacy",
            "vertical_clearance_to_payload_mm": None,
            "component_centers_mm": {
                "battery_pack": [0.0, 0.0, -0.36 * height],
                "avionics_stack": [0.0, 0.0, -0.12 * height],
                "reaction_wheel_cluster": [0.0, 0.0, -0.02 * height],
                "propulsion_tank": [-0.26 * width, 0.0, -0.22 * height],
                "propulsion_control_module": [0.24 * width, 0.0, 0.04 * height],
            },
            "deck_z_mm": [-0.34 * height, 0.0, 0.34 * height],
        }
        manifold_size = (72.0, 48.0, 34.0)
        if optimized_layout_enabled:
            layout = ZonedInternalLayoutOptimizer().optimize(
                (width, depth, height),
                {
                    "battery_pack": battery_size,
                    "avionics_stack": avionics_size,
                    "reaction_wheel_cluster": wheel_envelope_size,
                    "propulsion_tank": tank_size,
                    "propulsion_control_module": propulsion_control_size,
                    "propulsion_valve_manifold": manifold_size,
                },
                Envelope(payload_size, payload_center),
                Envelope(
                    chamber_cluster_size,
                    thruster_keepout_center,
                ),
                wall_mm=wall,
                clearance_mm=float(
                    topology.get("internal_component_clearance_mm", 12.0)
                ),
            )
            for index, deck_z in enumerate(layout["deck_z_mm"], start=1):
                center = (0.0, 0.0, float(deck_z))
                deck = cq.Workplane("XY").box(*deck_size).translate(center)
                add(deck, f"internal_deck_{index}", center, deck_size, "structure")

        centers = {
            name: tuple(float(value) for value in center)
            for name, center in layout["component_centers_mm"].items()
        }
        battery_center = centers["battery_pack"]
        battery = cq.Workplane("XY").box(*battery_size).translate(battery_center)
        add(battery, "battery_pack", battery_center, battery_size, "power")

        avionics_center = centers["avionics_stack"]
        avionics = cq.Workplane("XY").box(*avionics_size).translate(avionics_center)
        add(avionics, "avionics_stack", avionics_center, avionics_size, "avionics")

        wheel_center = centers["reaction_wheel_cluster"]
        wheel_cluster = (
            cq.Workplane("XY")
            .box(*wheel_envelope_size)
            .translate(wheel_center)
        )
        add(
            wheel_cluster,
            "reaction_wheel_cluster",
            wheel_center,
            wheel_envelope_size,
            "adcs",
        )

        tank_center = centers["propulsion_tank"]
        tank = cq.Workplane("XY").cylinder(tank_height, tank_radius).translate(tank_center)
        add(tank, "propulsion_tank", tank_center, tank_size, "propulsion")

        propulsion_control_center = centers["propulsion_control_module"]
        propulsion_control = (
            cq.Workplane("XY")
            .box(*propulsion_control_size)
            .translate(propulsion_control_center)
        )
        add(
            propulsion_control,
            "propulsion_control_module",
            propulsion_control_center,
            propulsion_control_size,
            "propulsion",
        )

        for thruster_index, (thruster_x, thruster_y) in enumerate(
            thruster_xy_positions, start=1
        ):
            suffix = "" if thruster_index == 1 else f"_{thruster_index}"
            if thruster_product_allocation:
                hardware_center = (
                    thruster_x,
                    thruster_y,
                    -height / 2.0 + wall + thruster_product_size[2] / 2.0,
                )
                hardware = (
                    cq.Workplane("XY")
                    .box(*thruster_product_size)
                    .translate(hardware_center)
                )
                add(
                    hardware,
                    f"main_thruster_hardware_body{suffix}",
                    hardware_center,
                    thruster_product_size,
                    "propulsion",
                )
            nozzle_center = (
                thruster_x,
                thruster_y,
                -height / 2.0 - nozzle_length / 2.0,
            )
            nozzle = (
                cq.Workplane("XY")
                .circle(nozzle_exit_outer_diameter / 2.0)
                .workplane(offset=nozzle_length)
                .circle(nozzle_chamber_end_outer_diameter / 2.0)
                .loft(combine=True)
                .translate(
                    (
                        thruster_x,
                        thruster_y,
                        -height / 2.0 - nozzle_length,
                    )
                )
            )
            add(
                nozzle,
                f"main_thruster_nozzle{suffix}",
                nozzle_center,
                (nozzle_max_outer_diameter, nozzle_max_outer_diameter, nozzle_length),
                "propulsion_hot_structure",
            )
            flange_center = (
                thruster_x,
                thruster_y,
                -height / 2.0 - flange_thickness / 2.0,
            )
            flange = (
                cq.Workplane("XY")
                .cylinder(flange_thickness, flange_diameter / 2.0)
                .translate(flange_center)
            )
            add(
                flange,
                f"main_thruster_mounting_flange{suffix}",
                flange_center,
                (flange_diameter, flange_diameter, flange_thickness),
                "propulsion_hot_structure",
            )
            unit_chamber_center = (
                thruster_x,
                thruster_y,
                chamber_center[2],
            )
            chamber = (
                cq.Workplane("XY")
                .cylinder(chamber_length, chamber_diameter / 2.0)
                .translate(unit_chamber_center)
            )
            add(
                chamber,
                f"main_thruster_chamber{suffix}",
                unit_chamber_center,
                (chamber_diameter, chamber_diameter, chamber_length),
                "propulsion_hot_structure",
            )

        bracket_size = max(8.0, min(16.0, 0.015 * min(width, depth)))
        for mounted_name, mounted_center, mounted_size in (
            ("payload", payload_center, payload_size),
            ("battery", battery_center, battery_size),
            ("avionics", avionics_center, avionics_size),
            ("wheel_cluster", wheel_center, wheel_envelope_size),
        ):
            bracket_z = mounted_center[2] - mounted_size[2] / 2.0 - bracket_size / 2.0
            for x_sign, y_sign, corner in (
                (-1.0, -1.0, "neg_x_neg_y"),
                (-1.0, 1.0, "neg_x_pos_y"),
                (1.0, -1.0, "pos_x_neg_y"),
                (1.0, 1.0, "pos_x_pos_y"),
            ):
                bracket_center = (
                    mounted_center[0]
                    + x_sign * (mounted_size[0] / 2.0 - bracket_size / 2.0),
                    mounted_center[1]
                    + y_sign * (mounted_size[1] / 2.0 - bracket_size / 2.0),
                    bracket_z,
                )
                bracket = (
                    cq.Workplane("XY")
                    .box(bracket_size, bracket_size, bracket_size)
                    .translate(bracket_center)
                )
                add(
                    bracket,
                    f"{mounted_name}_mount_bracket_{corner}",
                    bracket_center,
                    (bracket_size, bracket_size, bracket_size),
                    "structure",
                )

        ring_thickness = 6.0
        ring_outer_radius = tank_radius + 8.0
        ring_inner_radius = tank_radius + 2.0
        for ring_name, z_offset in (
            ("lower", -tank_height / 2.0 + 18.0),
            ("upper", tank_height / 2.0 - 18.0),
        ):
            ring_center = (
                tank_center[0],
                tank_center[1],
                tank_center[2] + z_offset,
            )
            ring = (
                cq.Workplane("XY")
                .circle(ring_outer_radius)
                .circle(ring_inner_radius)
                .extrude(ring_thickness / 2.0, both=True)
                .translate(ring_center)
            )
            add(
                ring,
                f"propellant_tank_support_ring_{ring_name}",
                ring_center,
                (2.0 * ring_outer_radius, 2.0 * ring_outer_radius, ring_thickness),
                "structure",
            )

        installation_clearance = max(8.0, float(layout["clearance_mm"]))
        manifold_center = tuple(
            float(value)
            for value in layout["component_centers_mm"].get(
                "propulsion_valve_manifold",
                (
                    propulsion_control_center[0],
                    propulsion_control_center[1],
                    propulsion_control_center[2]
                    + propulsion_control_size[2] / 2.0
                    + installation_clearance
                    + manifold_size[2] / 2.0,
                ),
            )
        )
        manifold = cq.Workplane("XY").box(*manifold_size).translate(manifold_center)
        add(
            manifold,
            "propulsion_valve_manifold",
            manifold_center,
            manifold_size,
            "propulsion",
        )
        propellant_routes = cross_domain_routes.get("propellant_routes", [])
        if propellant_routes:
            route = propellant_routes[0]
            build_route_geometry(
                route,
                [
                    "propellant_feed_line_tank_leg",
                    "propellant_feed_line_cross_bus",
                    "propellant_feed_line_control_leg",
                ],
                "propellant_route",
                float(route["line_outer_diameter_mm"]),
            )
        else:
            route_y = wheel_envelope_size[1] / 2.0 + installation_clearance + 3.0
            feed_line_radius = 3.0
            for line_name, line_center, line_size, workplane, line_length in (
                (
                    "propellant_feed_line_tank_leg",
                    (tank_center[0], route_y / 2.0, manifold_center[2]),
                    (6.0, route_y, 6.0),
                    "XZ",
                    route_y,
                ),
                (
                    "propellant_feed_line_cross_bus",
                    (
                        (manifold_center[0] + tank_center[0]) / 2.0,
                        route_y,
                        manifold_center[2],
                    ),
                    (abs(manifold_center[0] - tank_center[0]), 6.0, 6.0),
                    "YZ",
                    abs(manifold_center[0] - tank_center[0]),
                ),
                (
                    "propellant_feed_line_control_leg",
                    (manifold_center[0], route_y / 2.0, manifold_center[2]),
                    (6.0, route_y, 6.0),
                    "XZ",
                    route_y,
                ),
            ):
                feed_line = (
                    cq.Workplane(workplane)
                    .cylinder(line_length, feed_line_radius)
                    .translate(line_center)
                )
                add(feed_line, line_name, line_center, line_size, "propulsion")

        antenna_thickness = 4.0
        patch_antenna_x = (
            -0.32 * width
            if telecom_antenna.get("architecture") == "parabolic_reflector"
            else 0.0
        )
        for name, z_fraction, size in (
            ("x_band_patch_antenna", 0.24, min(58.0, 0.45 * width)),
            ("s_band_patch_antenna", -0.24, min(48.0, 0.38 * width)),
        ):
            center = (
                patch_antenna_x,
                -depth / 2.0 - antenna_thickness / 2.0,
                z_fraction * height,
            )
            antenna = cq.Workplane("XZ").box(size, size, antenna_thickness).translate(center)
            add(antenna, name, center, (size, antenna_thickness, size), "telecom")

        telecom_antenna_checks: list[dict[str, Any]] = []
        if (
            telecom_antenna.get("architecture") == "parabolic_reflector"
            and telecom_antenna.get("checks")
        ):
            antenna_diameter = float(telecom_antenna["selected_diameter_mm"])
            antenna_radius = antenna_diameter / 2.0
            focal_length = float(telecom_antenna["focal_length_mm"])
            reflector_depth = float(telecom_antenna["reflector_depth_mm"])
            maximum_protrusion = float(
                telecom_antenna["maximum_stowed_protrusion_mm"]
            )
            gimbal_stack_depth = float(
                (mission_config or {})
                .get("budgets", {})
                .get("telecom", {})
                .get("gimbal_stack_depth_mm", 30.0)
            )
            face_margin = 40.0
            antenna_x = width / 2.0 - face_margin - antenna_radius
            antenna_z = min(
                height / 2.0 - face_margin - antenna_radius,
                0.18 * height,
            )
            bus_face_y = -depth / 2.0
            reflector_center_y = (
                bus_face_y - gimbal_stack_depth - reflector_depth / 2.0
            )
            reflector_material = str(telecom_antenna["reflector_material"])
            feed_material = str(telecom_antenna["feed_material"])
            deployable_reflector = (
                telecom_antenna.get("deployment_mode")
                == "deployable_dual_axis_reflector"
            )
            antenna_stowed = deployable_reflector and deployment_state == "stowed"
            shell_thickness = max(1.5, 0.008 * antenna_diameter)
            vertex_radius = max(4.0, 0.025 * antenna_diameter)
            outer_reflector = (
                cq.Workplane("XY")
                .workplane(offset=-reflector_depth / 2.0)
                .circle(vertex_radius + shell_thickness)
                .workplane(offset=reflector_depth)
                .circle(antenna_radius)
                .loft(combine=True)
            )
            inner_reflector = (
                cq.Workplane("XY")
                .workplane(offset=-reflector_depth / 2.0 + shell_thickness)
                .circle(vertex_radius)
                .workplane(offset=reflector_depth)
                .circle(antenna_radius - shell_thickness)
                .loft(combine=True)
            )
            reflector = (
                outer_reflector
                .cut(inner_reflector)
                .rotate((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), 90.0)
                .translate((antenna_x, reflector_center_y, antenna_z))
            )
            add_derived(
                reflector,
                "ka_band_high_gain_reflector",
                "telecom_antenna",
                reflector_material,
            )

            vertex_y = bus_face_y - gimbal_stack_depth
            feed_length = max(28.0, min(60.0, 0.16 * antenna_diameter))
            feed_center_y = (
                bus_face_y
                - float(telecom_antenna["estimated_stowed_protrusion_mm"])
                + feed_length / 2.0
                if antenna_stowed
                else vertex_y - focal_length
            )
            feed = (
                cq.Workplane("XY")
                .workplane(offset=-feed_length / 2.0)
                .circle(0.055 * antenna_diameter)
                .workplane(offset=feed_length)
                .circle(0.025 * antenna_diameter)
                .loft(combine=True)
                .rotate((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), 90.0)
                .translate((antenna_x, feed_center_y, antenna_z))
            )
            add_derived(feed, "ka_band_feed_horn", "telecom_antenna", feed_material)

            support_length = (
                max(30.0, min(60.0, 0.10 * antenna_diameter))
                if antenna_stowed
                else max(12.0, focal_length - reflector_depth)
            )
            support_center_y = (
                bus_face_y - gimbal_stack_depth - reflector_depth
                + feed_center_y
            ) / 2.0
            for index, (x_offset, z_offset) in enumerate(
                ((-0.32, -0.18), (0.32, -0.18), (0.0, 0.32)), start=1
            ):
                support = (
                    cq.Workplane("XZ")
                    .cylinder(support_length, 2.0)
                    .translate(
                        (
                            antenna_x + x_offset * antenna_radius,
                            support_center_y,
                            antenna_z + z_offset * antenna_radius,
                        )
                    )
                )
                add_derived(
                    support,
                    f"ka_band_feed_support_{index}",
                    "telecom_antenna",
                    "cfrp_tube_titanium_end_fittings",
                )

            azimuth_gimbal = (
                cq.Workplane("XZ")
                .cylinder(18.0, 0.12 * antenna_diameter)
                .translate((antenna_x, bus_face_y - 9.0, antenna_z))
            )
            add_derived(
                azimuth_gimbal,
                "ka_band_azimuth_gimbal",
                "telecom_antenna",
                "titanium_bearing_aluminum_housing",
            )
            elevation_gimbal = (
                cq.Workplane("YZ")
                .cylinder(0.22 * antenna_diameter, 9.0)
                .translate((antenna_x, bus_face_y - 20.0, antenna_z))
            )
            add_derived(
                elevation_gimbal,
                "ka_band_elevation_gimbal",
                "telecom_antenna",
                "titanium_bearing_aluminum_housing",
            )
            antenna_mount = (
                cq.Workplane("XY")
                .box(0.30 * antenna_diameter, 18.0, 0.24 * antenna_diameter)
                .translate((antenna_x, bus_face_y - 9.0, antenna_z))
            )
            add_derived(
                antenna_mount,
                "ka_band_antenna_mount",
                "telecom_antenna",
                "aluminum_7075_titanium_inserts",
            )

            required_components = {
                "ka_band_high_gain_reflector",
                "ka_band_feed_horn",
                "ka_band_feed_support_1",
                "ka_band_feed_support_2",
                "ka_band_feed_support_3",
                "ka_band_azimuth_gimbal",
                "ka_band_elevation_gimbal",
                "ka_band_antenna_mount",
            }
            patch_clearance = min(
                abs(antenna_x - float(envelopes[name]["center_mm"][0]))
                - antenna_radius
                - envelopes[name]["size_mm"][0] / 2.0
                for name in ("x_band_patch_antenna", "s_band_patch_antenna")
            )
            reflector_envelope = envelopes["ka_band_high_gain_reflector"]
            actual_reflector_diameter = float(reflector_envelope["size_mm"][0])
            actual_reflector_depth = float(reflector_envelope["size_mm"][1])
            actual_protrusion = max(
                bus_face_y
                - (
                    float(envelopes[name]["center_mm"][1])
                    - float(envelopes[name]["size_mm"][1]) / 2.0
                )
                for name in required_components
            )

            def projected_clearance(component_name: str) -> float:
                envelope = envelopes[component_name]
                delta_x = abs(
                    antenna_x - float(envelope["center_mm"][0])
                ) - (
                    antenna_radius + float(envelope["size_mm"][0]) / 2.0
                )
                delta_z = abs(
                    antenna_z - float(envelope["center_mm"][2])
                ) - (
                    antenna_radius + float(envelope["size_mm"][2]) / 2.0
                )
                if delta_x <= 0.0 and delta_z <= 0.0:
                    return max(delta_x, delta_z)
                return math.hypot(max(delta_x, 0.0), max(delta_z, 0.0))

            protected_components = [
                name
                for name in (
                    "payload_aperture_baffle",
                    "left_solar_array_hinge",
                    "right_solar_array_hinge",
                    "left_solar_array_drive",
                    "right_solar_array_drive",
                )
                if name in envelopes
            ]
            protected_clearance = min(
                (projected_clearance(name) for name in protected_components),
                default=math.inf,
            )
            approved_geometry = all(
                item.get("status") == "pass"
                for item in telecom_antenna.get("checks", [])
            )
            telecom_antenna_checks.extend(
                [
            CadValidator._check(
                        "telecom_antenna_geometry_transaction",
                        approved_geometry,
                        1.0 if approved_geometry else 0.0,
                        1.0,
                        "boolean",
                        "minimum",
                    ),
                    CadValidator._check(
                        "telecom_antenna_mounting_face_fit",
                        antenna_diameter <= min(width, height) - 2.0 * face_margin,
                        antenna_diameter,
                        min(width, height) - 2.0 * face_margin,
                        "mm",
                        "maximum",
                    ),
                    CadValidator._check(
                        "telecom_antenna_focal_geometry",
                        antenna_stowed
                        or abs((vertex_y - feed_center_y) - focal_length) <= 1.0e-6,
                        (
                            float(telecom_antenna["estimated_stowed_protrusion_mm"])
                            if antenna_stowed
                            else vertex_y - feed_center_y
                        ),
                        (
                            maximum_protrusion
                            if antenna_stowed
                            else focal_length
                        ),
                        "mm",
                        "maximum" if antenna_stowed else "target",
                    ),
                    CadValidator._check(
                        "telecom_antenna_cad_aperture",
                        actual_reflector_diameter + 1.0e-6 >= antenna_diameter,
                        actual_reflector_diameter,
                        antenna_diameter,
                        "mm",
                        "minimum",
                    ),
                    CadValidator._check(
                        "telecom_antenna_reflector_depth",
                        abs(actual_reflector_depth - reflector_depth) <= 0.1,
                        actual_reflector_depth,
                        reflector_depth,
                        "mm",
                        "target",
                    ),
                    CadValidator._check(
                        "telecom_antenna_stowed_protrusion",
                        actual_protrusion
                        <= (
                            maximum_protrusion
                            if antenna_stowed
                            else float(telecom_antenna["deployed_protrusion_mm"])
                            + 1.0
                        ),
                        actual_protrusion,
                        (
                            maximum_protrusion
                            if antenna_stowed
                            else float(telecom_antenna["deployed_protrusion_mm"])
                            + 1.0
                        ),
                        "mm",
                        "maximum",
                    ),
                    CadValidator._check(
                        "telecom_antenna_required_components",
                        required_components.issubset(components),
                        len(required_components.intersection(components)),
                        len(required_components),
                        "count",
                        "minimum",
                    ),
                    CadValidator._check(
                        "telecom_antenna_patch_clearance",
                        patch_clearance >= 10.0,
                        patch_clearance,
                        10.0,
                        "mm",
                        "minimum",
                    ),
                    CadValidator._check(
                        "telecom_antenna_payload_and_solar_root_clearance",
                        protected_clearance >= 10.0,
                        protected_clearance,
                        10.0,
                        "mm",
                        "minimum",
                    ),
                    CadValidator._check(
                        "telecom_antenna_material_assignment",
                        reflector_envelope["material"] == reflector_material
                        and envelopes["ka_band_feed_horn"]["material"]
                        == feed_material,
                        1.0
                        if reflector_envelope["material"] == reflector_material
                        and envelopes["ka_band_feed_horn"]["material"]
                        == feed_material
                        else 0.0,
                        1.0,
                        "boolean",
                        "minimum",
                    ),
                    CadValidator._check(
                        "telecom_antenna_geometry_identity",
                        bool(telecom_antenna.get("geometry_id")),
                        1.0 if telecom_antenna.get("geometry_id") else 0.0,
                        1.0,
                        "boolean",
                        "minimum",
                    ),
                ]
            )

        star_tracker_size = 24.0
        star_tracker_center = (width / 2.0 + star_tracker_size / 2.0, 0.22 * depth, 0.20 * height)
        star_tracker = cq.Workplane("YZ").box(star_tracker_size, star_tracker_size, star_tracker_size).translate(star_tracker_center)
        add(star_tracker, "star_tracker", star_tracker_center, (star_tracker_size,) * 3, "adcs")

        harness_size = (12.0, 0.70 * depth, 0.64 * height)
        harness_center = (-width / 2.0 + 8.0, 0.0, -0.02 * height)
        harness = cq.Workplane("XY").box(*harness_size).translate(harness_center)
        add(harness, "harness_service_tray", harness_center, harness_size, "avionics")
        for route in cross_domain_routes.get("electrical_routes", []):
            build_route_geometry(
                route,
                [],
                "electrical_route",
                float(route["bundle_diameter_mm"]),
                tray_x=harness_center[0],
            )
        for route in cross_domain_routes.get("data_routes", []):
            build_route_geometry(
                route,
                [],
                "data_route",
                float(route["cable_diameter_mm"]),
                tray_x=harness_center[0],
            )

        panel_centers = {}
        stack_gap = float(topology.get("stowed_inter_panel_gap_mm", 2.0))
        stowed_stack_thickness = (
            segment_count * panel_thickness + (segment_count - 1) * stack_gap
        )
        configuration_panel_span = panel_length
        for side, sign in (("left", -1.0), ("right", 1.0)):
            if deployment_state == "deployed":
                panel_center = (
                    sign * (width / 2.0 + panel_length / 2.0 + 14.0),
                    0.0,
                    hinge_z,
                )
                panel_centers[side] = panel_center
                chain_start = width / 2.0 + 14.0
                for row_index in range(chordwise_rows):
                    row_z = hinge_z + (
                        row_index - (chordwise_rows - 1) / 2.0
                    ) * (panel_width + row_gap)
                    for column_index in range(spanwise_columns):
                        segment_offset = (
                            chain_start
                            + segment_length / 2.0
                            + column_index * (segment_length + segment_gap)
                        )
                        segment_center = (sign * segment_offset, 0.0, row_z)
                        suffix = (
                            ""
                            if row_index == 0 and column_index == 0
                            else f"_r{row_index + 1}_c{column_index + 1}"
                        )
                        panel = (
                            cq.Workplane("XY")
                            .box(segment_length, panel_thickness, panel_width)
                            .translate(segment_center)
                        )
                        add(
                            panel,
                            f"{side}_deployed_solar_panel{suffix}",
                            segment_center,
                            (segment_length, panel_thickness, panel_width),
                            "solar_array",
                        )
                        cell_center = (
                            segment_center[0],
                            segment_center[1] - panel_thickness / 2.0 - 0.5,
                            segment_center[2],
                        )
                        cell_face = (
                            cq.Workplane("XY")
                            .box(segment_length - 10.0, 1.0, panel_width - 10.0)
                            .translate(cell_center)
                        )
                        add(
                            cell_face,
                            f"{side}_solar_cell_blanket{suffix}",
                            cell_center,
                            (segment_length - 10.0, 1.0, panel_width - 10.0),
                            "solar_array",
                        )
                        if column_index > 0:
                            fold_hinge_x = sign * (
                                chain_start
                                + column_index * segment_length
                                + (column_index - 0.5) * segment_gap
                            )
                            fold_hinge_center = (fold_hinge_x, 0.0, row_z)
                            fold_hinge = (
                                cq.Workplane("XY")
                                .cylinder(panel_width, 4.0)
                                .translate(fold_hinge_center)
                            )
                            add(
                                fold_hinge,
                                f"{side}_solar_fold_hinge_r{row_index + 1}_c{column_index}",
                                fold_hinge_center,
                                (8.0, 8.0, panel_width),
                                "deployable",
                            )
                if chordwise_rows > 1:
                    branch_center = (
                        sign * (width / 2.0 + 24.0),
                        0.0,
                        hinge_z,
                    )
                    branch_beam = (
                        cq.Workplane("XY")
                        .box(36.0, 18.0, deployed_panel_chord)
                        .translate(branch_center)
                    )
                    add(
                        branch_beam,
                        f"{side}_solar_branch_yoke",
                        branch_center,
                        (36.0, 18.0, deployed_panel_chord),
                        "deployable",
                    )
            else:
                configuration_panel_span = stowed_stack_thickness
                stack_center_x = sign * (
                    width / 2.0 + 8.0 + stowed_stack_thickness / 2.0
                )
                panel_center = (stack_center_x, 0.0, 0.0)
                panel_centers[side] = panel_center
                for segment_index in range(segment_count):
                    layer_offset = 8.0 + panel_thickness / 2.0 + segment_index * (
                        panel_thickness + stack_gap
                    )
                    segment_center = (
                        sign * (width / 2.0 + layer_offset),
                        0.0,
                        0.0,
                    )
                    panel = (
                        cq.Workplane("XY")
                        .box(panel_thickness, panel_width, segment_length)
                        .translate(segment_center)
                    )
                    add(
                        panel,
                        f"{side}_stowed_solar_panel_{segment_index + 1}",
                        segment_center,
                        (panel_thickness, panel_width, segment_length),
                        "solar_array",
                    )
                    cell_center = (
                        segment_center[0] + sign * (panel_thickness / 2.0 + 0.5),
                        0.0,
                        0.0,
                    )
                    cell_face = (
                        cq.Workplane("XY")
                        .box(1.0, panel_width - 10.0, segment_length - 10.0)
                        .translate(cell_center)
                    )
                    add(
                        cell_face,
                        f"{side}_stowed_solar_cell_blanket_{segment_index + 1}",
                        cell_center,
                        (1.0, panel_width - 10.0, segment_length - 10.0),
                        "solar_array",
                    )
                    folded_hinge_center = (
                        sign * (width / 2.0 + layer_offset),
                        panel_width / 2.0 + 5.0,
                        0.0,
                    )
                    folded_hinge = (
                        cq.Workplane("XY")
                        .cylinder(10.0, 4.0)
                        .translate(folded_hinge_center)
                    )
                    add(
                        folded_hinge,
                        f"{side}_stowed_fold_hinge_{segment_index + 1}",
                        folded_hinge_center,
                        (8.0, 8.0, 10.0),
                        "deployable",
                    )

            hinge_center = (sign * (width / 2.0 + 5.0), 0.0, hinge_z)
            root_hinge_span = min(deployed_panel_chord, 0.90 * depth)
            hinge = cq.Workplane("XY").cylinder(root_hinge_span, 5.0).translate(hinge_center)
            add(
                hinge,
                f"{side}_solar_array_hinge",
                hinge_center,
                (10.0, 10.0, root_hinge_span),
                "deployable",
            )
            drive_center = (sign * (width / 2.0 + 15.0), 0.0, hinge_z)
            drive = cq.Workplane("XY").cylinder(32.0, 12.0).translate(drive_center)
            add(
                drive,
                f"{side}_solar_array_drive",
                drive_center,
                (24.0, 24.0, 32.0),
                "deployable",
            )
            pin_center = (sign * (width / 2.0 + 7.0), 0.0, hinge_z)
            pin = cq.Workplane("XY").cylinder(root_hinge_span + 20.0, 3.0).translate(pin_center)
            add(
                pin,
                f"{side}_solar_root_hinge_pin",
                pin_center,
                (6.0, 6.0, root_hinge_span + 20.0),
                "deployable",
            )
            for y_sign, lug_label in ((-1.0, "lower"), (1.0, "upper")):
                lug_center = (
                    sign * (width / 2.0 + 3.0),
                y_sign * (root_hinge_span / 2.0 + 6.0),
                    hinge_z,
                )
                lug = cq.Workplane("XY").box(12.0, 12.0, 28.0).translate(lug_center)
                add(
                    lug,
                    f"{side}_solar_root_bracket_{lug_label}",
                    lug_center,
                    (12.0, 12.0, 28.0),
                    "deployable",
                )
            release_x = sign * (
                width / 2.0
                + 8.0
                + (stowed_stack_thickness if deployment_state == "stowed" else 10.0)
            )
            for y_sign, release_label in ((-1.0, "lower"), (1.0, "upper")):
                release_center = (
                    release_x,
                    y_sign * (root_hinge_span / 2.0 - 28.0),
                    -segment_length / 2.0 + 35.0,
                )
                release = cq.Workplane("XY").box(20.0, 24.0, 30.0).translate(release_center)
                add(
                    release,
                    f"{side}_solar_hold_down_release_{release_label}",
                    release_center,
                    (20.0, 24.0, 30.0),
                    "deployable",
                )

        output_path.parent.mkdir(parents=True, exist_ok=True)
        assembly.save(str(output_path))
        checks = CadValidator.validate(
            width,
            depth,
            height,
            payload_center,
            payload_size,
            baffle_radius,
            panel_centers,
            configuration_panel_span,
            components,
            output_path,
            communications_mission,
            0.0 if communications_mission else required_aperture_mm,
            envelopes,
            bool(topology.get("enforce_internal_containment", False)),
        )
        checks.extend(telecom_antenna_checks)
        checks.extend(
            [
                CadValidator._check(
                    "thruster_physical_flowpath_available",
                    thrust_n <= 0.0 or propulsion_geometry.get("status") == "pass",
                    1.0 if propulsion_geometry.get("status") == "pass" else 0.0,
                    1.0 if thrust_n > 0.0 else 0.0,
                    "boolean",
                    "minimum",
                ),
                CadValidator._check(
                    "thruster_nozzle_positive_length",
                    nozzle_length > 0.0,
                    nozzle_length,
                    0.0,
                    "mm",
                    "minimum",
                ),
                CadValidator._check(
                    "thruster_nozzle_expansion",
                    nozzle_flow_exit_diameter > nozzle_flow_throat_diameter,
                    nozzle_flow_exit_diameter / nozzle_flow_throat_diameter,
                    1.0,
                    "diameter_ratio",
                    "minimum",
                ),
                CadValidator._check(
                    "thruster_nozzle_wall_clearance",
                    nozzle_exit_outer_diameter
                    >= nozzle_flow_exit_diameter + 2.0 * nozzle_wall_thickness,
                    nozzle_exit_outer_diameter - nozzle_flow_exit_diameter,
                    2.0 * nozzle_wall_thickness,
                    "mm",
                    "minimum",
                ),
            ]
        )
        if optimized_layout_enabled:
            collision_names = [
                "payload_camera" if not communications_mission else "broadband_sdr_processor",
                "battery_pack",
                "avionics_stack",
                "reaction_wheel_cluster",
                "propulsion_tank",
                "propulsion_control_module",
                "propulsion_valve_manifold",
            ]
            collision_names.extend(
                name
                for name in components
                if name.startswith("main_thruster_hardware_body")
            )
            if not thruster_product_allocation:
                collision_names.append("main_thruster_chamber")
            clearance_violations = find_aabb_clearance_violations(
                envelopes,
                collision_names,
                float(layout["clearance_mm"]),
            )
            checks.extend(
                [
                    {
                        "check_id": "optimized_internal_layout",
                        "status": layout["status"],
                        "actual": layout["vertical_clearance_to_payload_mm"],
                        "limit": layout["clearance_mm"],
                        "unit": "mm",
                        "criterion": "minimum",
                    },
                    {
                        "check_id": "internal_component_clearance",
                        "status": "pass" if not clearance_violations else "fail",
                        "actual": clearance_violations,
                        "limit": [],
                        "unit": "component_pairs",
                        "criterion": "maximum",
                    },
                ]
            )
        if deployment_state == "stowed":
            checks.extend(
                [
                    CadValidator._check(
                        "stowed_panel_height_fit",
                        segment_length <= height - 2.0 * stowed_edge_margin,
                        segment_length,
                        height - 2.0 * stowed_edge_margin,
                        "mm",
                        "maximum",
                    ),
                    CadValidator._check(
                        "stowed_panel_width_fit",
                        panel_width <= depth - 2.0 * stowed_edge_margin,
                        panel_width,
                        depth - 2.0 * stowed_edge_margin,
                        "mm",
                        "maximum",
                    ),
                ]
            )
        geometry_envelope_mismatches = [
            {
                "component": name,
                "declared_size_mm": envelope["size_mm"],
                "geometry_size_mm": envelope["geometry_size_mm"],
                "maximum_error_mm": envelope["geometry_envelope_error_mm"],
            }
            for name, envelope in envelopes.items()
            if float(envelope["geometry_envelope_error_mm"]) > 0.5
        ]
        checks.append(
            {
                "check_id": "component_geometry_envelope_consistency",
                "status": "pass" if not geometry_envelope_mismatches else "fail",
                "actual": geometry_envelope_mismatches,
                "limit": 0.5,
                "unit": "mm",
                "criterion": "maximum_axis_error",
            }
        )
        product_geometry_checks = []
        for allocation in product_allocations.values():
            target = allocation["target_component"]
            if allocation["mode"] == "distributed_units":
                names = [
                    name for name in components if name.startswith(target)
                ]
                required_size = allocation["unit_envelope_mm"]
                passed = (
                    len(names) == int(allocation["installed_quantity"])
                    and all(
                        all(
                            float(envelopes[name]["size_mm"][axis])
                            + 1.0e-6
                            >= float(required_size[axis])
                            for axis in range(3)
                        )
                        for name in names
                    )
                )
                actual = {
                    "component_count": len(names),
                    "component_names": names,
                }
            else:
                required_size = allocation["packed_envelope_mm"]
                envelope = envelopes.get(target)
                passed = bool(envelope) and all(
                    float(envelope["size_mm"][axis]) + 1.0e-6
                    >= float(required_size[axis])
                    for axis in range(3)
                )
                actual = envelope["size_mm"] if envelope else None
            product_geometry_checks.append(
                {
                    "check_id": f"product_geometry_{allocation['evidence_id']}",
                    "status": "pass" if passed else "fail",
                    "actual": actual,
                    "limit": required_size,
                    "unit": "mm",
                    "criterion": "component_envelope_minimum",
                }
            )
        checks.extend(product_geometry_checks)
        product_installed_interface_checks = []
        installed_collision_names = {
            "payload_camera" if not communications_mission else "broadband_sdr_processor",
            "battery_pack",
            "avionics_stack",
            "reaction_wheel_cluster",
            "propulsion_tank",
            "propulsion_control_module",
            "propulsion_valve_manifold",
        }
        installed_collision_names.update(
            name for name in components if name.startswith("main_thruster_hardware_body")
        )
        for interface in installed_interfaces:
            target = interface["target_component"]
            names = (
                [name for name in components if name.startswith(target)]
                if interface["mode"] == "distributed_units"
                else [target]
            )
            keepout = [float(value) for value in interface["service_keepout_mm"]]
            containment_axes = interface.get("containment_axes", [0, 1, 2])
            mounting = interface["installed_mounting_footprint_mm"]
            violations = []
            mounting_passed = True
            for name in names:
                target_envelope = envelopes.get(name)
                if not target_envelope:
                    violations.append({"component": name, "type": "missing_component"})
                    mounting_passed = False
                    continue
                mounting_passed = mounting_passed and (
                    float(target_envelope["size_mm"][0]) + 1.0e-6 >= float(mounting[0])
                    and float(target_envelope["size_mm"][1]) + 1.0e-6 >= float(mounting[1])
                )
                center = [float(value) for value in target_envelope["center_mm"]]
                expanded_half = [
                    float(target_envelope["size_mm"][axis]) / 2.0 + keepout[axis]
                    for axis in range(3)
                ]
                bus_half = [width / 2.0 - wall, depth / 2.0 - wall, height / 2.0 - wall]
                if any(
                    abs(center[axis]) + expanded_half[axis] > bus_half[axis] + 1.0e-6
                    for axis in containment_axes
                ):
                    violations.append({"component": name, "type": "bus_containment"})
                for other_name in installed_collision_names:
                    if other_name == name or other_name not in envelopes:
                        continue
                    other = envelopes[other_name]
                    separations = [
                        abs(center[axis] - float(other["center_mm"][axis]))
                        - expanded_half[axis]
                        - float(other["size_mm"][axis]) / 2.0
                        for axis in range(3)
                    ]
                    if max(separations) < -1.0e-6:
                        violations.append(
                            {
                                "component": name,
                                "other_component": other_name,
                                "type": "service_keepout_collision",
                                "axis_clearance_mm": [round(value, 6) for value in separations],
                            }
                        )
            passed = (
                len(names) == int(interface["installed_quantity"])
                if interface["mode"] == "distributed_units"
                else len(names) == 1
            ) and mounting_passed and not violations
            product_installed_interface_checks.append(
                {
                    "check_id": f"product_installed_interface_{interface['evidence_id']}",
                    "status": "pass" if passed else "fail",
                    "actual": {
                        "component_names": names,
                        "mounting_footprint_mm": mounting,
                        "service_keepout_mm": keepout,
                        "thermal_contact_area_mm2": interface[
                            "aggregate_thermal_contact_area_mm2"
                        ],
                        "containment_axes": containment_axes,
                        "violations": violations,
                    },
                    "limit": "contained, collision-free installed interface",
                    "unit": "interface_envelope",
                    "criterion": "required",
                }
            )
        checks.extend(product_installed_interface_checks)
        cross_domain_routing_checks = []
        maximum_internal_route_mm = 2.0 * (width + depth + height)
        for route in cross_domain_routes.get("electrical_routes", []):
            route_geometry = next(
                (
                    item
                    for item in cad_route_geometry
                    if item["network"] == "electrical_harness"
                    and item["route_id"] == route["route_id"]
                ),
                None,
            )
            passed = (
                route.get("status") == "pass"
                and "harness_service_tray" in components
                and float(route["route_length_mm"]) <= maximum_internal_route_mm
                and float(route["routed_bend_radius_mm"]) <= min(width, depth) / 2.0
                and route_geometry is not None
                and route_geometry["status"] == "pass"
            )
            cross_domain_routing_checks.append(
                {
                    "check_id": f"cad_electrical_route_{route['route_id']}",
                    "status": "pass" if passed else "fail",
                    "actual": {
                        "route_length_mm": route.get("route_length_mm"),
                        "routed_bend_radius_mm": route.get("routed_bend_radius_mm"),
                        "harness_service_tray_present": "harness_service_tray" in components,
                        "route_geometry": route_geometry,
                    },
                    "limit": {
                        "maximum_route_length_mm": round(maximum_internal_route_mm, 6),
                        "maximum_bend_radius_mm": round(min(width, depth) / 2.0, 6),
                    },
                    "unit": "mm",
                    "criterion": "routing_corridor_available",
                }
            )
        for route in cross_domain_routes.get("data_routes", []):
            route_geometry = next(
                (
                    item
                    for item in cad_route_geometry
                    if item["network"] == "data_harness"
                    and item["route_id"] == route["route_id"]
                ),
                None,
            )
            passed = (
                route.get("status") == "pass"
                and "harness_service_tray" in components
                and float(route["route_length_mm"]) <= maximum_internal_route_mm
                and float(route["routed_bend_radius_mm"]) <= min(width, depth) / 2.0
                and route_geometry is not None
                and route_geometry["status"] == "pass"
                and len(route_geometry["connector_components"]) == 2
            )
            cross_domain_routing_checks.append(
                {
                    "check_id": f"cad_data_route_{route['route_id']}",
                    "status": "pass" if passed else "fail",
                    "actual": {
                        "effective_capacity_mbps": route.get("effective_capacity_mbps"),
                        "required_data_rate_mbps": route.get("required_data_rate_mbps"),
                        "harness_service_tray_present": "harness_service_tray" in components,
                        "route_geometry": route_geometry,
                    },
                    "limit": {
                        "maximum_route_length_mm": round(maximum_internal_route_mm, 6),
                        "maximum_bend_radius_mm": round(min(width, depth) / 2.0, 6),
                    },
                    "unit": "mixed",
                    "criterion": "data_capacity_connectors_and_corridor_available",
                }
            )
        propellant_components = {
            "propellant_feed_line_tank_leg",
            "propellant_feed_line_cross_bus",
            "propellant_feed_line_control_leg",
        }
        for route in cross_domain_routes.get("propellant_routes", []):
            route_geometry = next(
                (
                    item
                    for item in cad_route_geometry
                    if item["network"] == "propellant_feed"
                    and item["route_id"] == route["route_id"]
                ),
                None,
            )
            passed = (
                route.get("status") == "pass"
                and propellant_components.issubset(components)
                and float(route["route_length_mm"]) <= maximum_internal_route_mm
                and float(route["routed_bend_radius_mm"]) <= min(width, depth) / 2.0
                and route_geometry is not None
                and route_geometry["status"] == "pass"
            )
            cross_domain_routing_checks.append(
                {
                    "check_id": f"cad_propellant_route_{route['route_id']}",
                    "status": "pass" if passed else "fail",
                    "actual": {
                        "route_length_mm": route.get("route_length_mm"),
                        "routed_bend_radius_mm": route.get("routed_bend_radius_mm"),
                        "feed_line_components_present": propellant_components.issubset(components),
                        "route_geometry": route_geometry,
                    },
                    "limit": {
                        "maximum_route_length_mm": round(maximum_internal_route_mm, 6),
                        "maximum_bend_radius_mm": round(min(width, depth) / 2.0, 6),
                    },
                    "unit": "mm",
                    "criterion": "routing_corridor_available",
                }
            )
        emc_separation_checks = []
        emc_routes = [
            item
            for item in cad_route_geometry
            if item["network"] in {"electrical_harness", "data_harness"}
        ]
        for first_index, first in enumerate(emc_routes):
            for second in emc_routes[first_index + 1 :]:
                required = max(
                    float(
                        first["minimum_separation_by_class_mm"].get(
                            second["emc_class"], 0.0
                        )
                    ),
                    float(
                        second["minimum_separation_by_class_mm"].get(
                            first["emc_class"], 0.0
                        )
                    ),
                )
                actual = abs(
                    float(first["tray_lane_offset_mm"])
                    - float(second["tray_lane_offset_mm"])
                )
                passed = actual + 1.0e-6 >= required
                emc_separation_checks.append(
                    {
                        "check_id": (
                            f"cad_emc_separation_{first['route_id']}_{second['route_id']}"
                        ),
                        "status": "pass" if passed else "fail",
                        "actual": round(actual, 6),
                        "limit": required,
                        "unit": "mm",
                        "criterion": "minimum_tray_lane_centerline_separation",
                        "route_ids": [first["route_id"], second["route_id"]],
                        "emc_classes": [first["emc_class"], second["emc_class"]],
                    }
                )
        checks.extend(emc_separation_checks)
        electrical_interface_integrity_checks = []
        integrity_interfaces = [
            *electrical_integrity.get("power_interfaces", []),
            *electrical_integrity.get("data_interfaces", []),
        ]
        routed_interfaces = {
            item["route_id"]: item
            for key in ("electrical_routes", "data_routes")
            for item in cross_domain_routes.get(key, [])
        }
        for interface in integrity_interfaces:
            route_id = interface.get("route_id")
            route = routed_interfaces.get(route_id)
            route_geometry = next(
                (
                    item
                    for item in cad_route_geometry
                    if item["route_id"] == route_id
                    and item["network"] in {"electrical_harness", "data_harness"}
                ),
                None,
            )
            declared_envelope = (
                [float(value) for value in route["connector_envelope_mm"]]
                if route is not None
                else []
            )
            cad_envelope = (
                [float(value) for value in route_geometry["connector_envelope_mm"]]
                if route_geometry is not None
                else []
            )
            envelope_contains_declaration = (
                len(cad_envelope) == len(declared_envelope) == 3
                and all(
                    actual + 1.0e-6 >= required
                    for actual, required in zip(cad_envelope, declared_envelope)
                )
            )
            connector_components = (
                route_geometry.get("connector_components", [])
                if route_geometry is not None
                else []
            )
            used_pin_count = int(interface.get("used_pin_count", -1))
            available_pin_count = int(interface.get("available_pin_count", -1))
            pin_map = interface.get("pin_map", {})
            netlist = interface.get("netlist", [])
            source_pins = {
                pin
                for pins in pin_map.get("source", {}).values()
                for pin in pins
            }
            destination_pins = {
                pin
                for pins in pin_map.get("destination", {}).values()
                for pin in pins
            }
            netlist_valid = (
                len(netlist) == used_pin_count
                and len({item.get("net_id") for item in netlist}) == len(netlist)
                and all(
                    item.get("source_pin") in source_pins
                    and item.get("destination_pin") in destination_pins
                    and item.get("role")
                    in pin_map.get("source", {})
                    and item.get("source_pin")
                    in pin_map["source"][item["role"]]
                    and item.get("destination_pin")
                    in pin_map["destination"][item["role"]]
                    for item in netlist
                )
            )
            power_net_model_valid = True
            if interface.get("interface") == "power_connector":
                power_net_model_valid = (
                    float(interface.get("wire_loss_w", -1.0)) > 0.0
                    and abs(
                        sum(float(item.get("wire_loss_w", -1.0)) for item in netlist)
                        - float(interface.get("wire_loss_w", -1.0))
                    )
                    <= 1.0e-8
                    and all(
                        float(item.get("conductor_area_mm2", -1.0))
                        >= float(
                            interface.get("minimum_net_conductor_area_mm2", 0.0)
                        )
                        and float(item.get("hot_resistance_ohm", -1.0))
                        >= float(item.get("reference_resistance_ohm", 0.0))
                        for item in netlist
                    )
                )
            bonding_impedance_valid = (
                float(interface.get("bonding_resistance_mohm", math.inf))
                <= float(interface.get("maximum_bonding_resistance_mohm", -math.inf))
            )
            passed = (
                interface.get("status") == "pass"
                and route is not None
                and route_geometry is not None
                and len(connector_components) == 2
                and all(name in components for name in connector_components)
                and envelope_contains_declaration
                and 0 <= used_pin_count <= available_pin_count
                and len(source_pins) == used_pin_count
                and len(destination_pins) == used_pin_count
                and netlist_valid
                and power_net_model_valid
                and bonding_impedance_valid
            )
            electrical_interface_integrity_checks.append(
                {
                    "check_id": f"cad_electrical_integrity_{route_id}",
                    "status": "pass" if passed else "fail",
                    "actual": {
                        "route_id": route_id,
                        "connector_components": connector_components,
                        "cad_connector_envelope_mm": cad_envelope,
                        "used_pin_count": used_pin_count,
                        "available_pin_count": available_pin_count,
                        "net_count": len(netlist),
                        "netlist_valid": netlist_valid,
                        "power_net_model_valid": power_net_model_valid,
                        "wire_loss_w": interface.get("wire_loss_w", "not_applicable"),
                        "bonding_resistance_mohm": interface.get(
                            "bonding_resistance_mohm"
                        ),
                        "grounding_topology": interface.get("grounding_topology"),
                        "shield_bonding_topology": interface.get(
                            "shield_bonding_topology", "not_applicable"
                        ),
                        "current_derating_factor": interface.get(
                            "current_derating_factor", "not_applicable"
                        ),
                    },
                    "limit": {
                        "connector_count": 2,
                        "minimum_connector_envelope_mm": declared_envelope,
                        "maximum_used_pin_count": available_pin_count,
                        "required_net_count": used_pin_count,
                    },
                    "unit": "mixed",
                    "criterion": "route_connector_envelope_and_pin_allocation_consistent",
                }
            )
        checks.extend(electrical_interface_integrity_checks)
        for contact in cross_domain_routes.get("thermal_contacts", []):
            target = contact["target_component"]
            target_present = target in components or any(
                name.startswith(target) for name in components
            )
            passed = (
                contact.get("status") == "pass"
                and target_present
                and float(contact["contact_conductance_w_k"]) > 0.0
                and float(contact["contact_resistance_k_w"])
                <= float(contact["maximum_contact_resistance_k_w"])
            )
            cross_domain_routing_checks.append(
                {
                    "check_id": f"cad_thermal_contact_{contact['evidence_id']}",
                    "status": "pass" if passed else "fail",
                    "actual": {
                        "target_component_present": target_present,
                        "contact_conductance_w_k": contact.get("contact_conductance_w_k"),
                        "contact_resistance_k_w": contact.get("contact_resistance_k_w"),
                    },
                    "limit": {"minimum_contact_conductance_w_k": 0.0},
                    "unit": "W/K",
                    "criterion": "positive_mounted_thermal_contact",
                }
            )
        checks.extend(cross_domain_routing_checks)
        if physical.get("mode") == "mass_optimized_unconstrained_volume":
            battery_cad_volume_l = math.prod(battery_size) / 1.0e6
            tank_cad_volume_l = math.pi * tank_radius**2 * tank_height / 1.0e6
            propulsion_cad_volume_l = (
                tank_cad_volume_l + math.prod(propulsion_control_size) / 1.0e6
            )
            checks.extend(
                [
                    CadValidator._check(
                        "battery_volume_density_closure",
                        battery_cad_volume_l
                        >= float(physical["battery"]["minimum_pack_volume_l"]),
                        battery_cad_volume_l,
                        float(physical["battery"]["minimum_pack_volume_l"]),
                        "L",
                        "minimum",
                    ),
                    CadValidator._check(
                        "propellant_tank_volume_closure",
                        tank_cad_volume_l >= tank_volume_l,
                        tank_cad_volume_l,
                        tank_volume_l,
                        "L",
                        "minimum",
                    ),
                    CadValidator._check(
                        "propulsion_envelope_volume_closure",
                        propulsion_cad_volume_l
                        >= float(
                            physical["propulsion"][
                                "total_propulsion_envelope_volume_l"
                            ]
                        ),
                        propulsion_cad_volume_l,
                        float(
                            physical["propulsion"][
                                "total_propulsion_envelope_volume_l"
                            ]
                        ),
                        "L",
                        "minimum",
                    ),
                ]
            )
        failed = [item for item in checks if item["status"] == "fail"]
        result = {
            "status": "pass" if not failed else "fail",
            "maturity": "interface_aware_detailed_envelope",
            "model_file": str(output_path),
            "deployment_state": deployment_state,
            "form_factor": (
                (mission_config or {}).get("platform", {}).get(
                    "class", f"{unit_size}U"
                )
            ),
            "mission_family": mission_family,
            "bus_dimensions_mm": [width, depth, height],
            "component_count": len(components),
            "solar_array_topology": {
                "candidate_id": resolved_topology.get("candidate_id", "legacy_serial"),
                "layout": resolved_topology.get(
                    "layout", f"{chordwise_rows}x{spanwise_columns}"
                ),
                "deployment_mechanism": resolved_topology.get(
                    "deployment_mechanism", "serial_accordion"
                ),
                "required_active_area_m2": solar_area_m2,
                "panel_width_mm": round(panel_width, 6),
                "chordwise_rows": chordwise_rows,
                "spanwise_columns": spanwise_columns,
                "panels_per_wing": segment_count,
                "segments_per_wing": segment_count,
                "segment_length_mm": round(segment_length, 6),
                "deployed_span_per_wing_mm": round(panel_length, 6),
                "deployed_chord_per_wing_mm": round(deployed_panel_chord, 6),
                "stowed_stack_thickness_per_wing_mm": round(
                    stowed_stack_thickness, 6
                ),
                "maximum_stowed_segment_length_mm": round(
                    maximum_stowed_segment_length, 6
                ),
            },
            "internal_layout": layout,
            "propulsion_geometry": {
                "model": propulsion_geometry.get(
                    "model", "legacy_monopropellant_thruster_envelope"
                ),
                "status": propulsion_geometry.get("status", "legacy_envelope"),
                "propellant_model": propulsion_geometry.get("propellant_model"),
                "thrust_n": round(thrust_n, 6),
                "installed_total_thrust_n": round(thrust_n, 6),
                "unit_thrust_n": round(unit_thrust_n, 6),
                "thruster_count": thruster_count,
                "architecture_id": propulsion_config.get("architecture_id"),
                "specific_impulse_s": round(specific_impulse_s, 6),
                "mass_flow_kg_s": propulsion_geometry.get("mass_flow_kg_s"),
                "chamber_pressure_pa": propulsion_geometry.get("chamber_pressure_pa"),
                "expansion_ratio": propulsion_geometry.get("expansion_ratio"),
                "nozzle_exit_diameter_mm": round(nozzle_flow_exit_diameter, 6),
                "nozzle_exit_outer_diameter_mm": round(
                    nozzle_exit_outer_diameter, 6
                ),
                "nozzle_throat_diameter_mm": round(
                    nozzle_flow_throat_diameter, 6
                ),
                "nozzle_length_mm": round(nozzle_length, 6),
                "mounting_flange_diameter_mm": round(flange_diameter, 6),
                "mounting_flange_thickness_mm": round(flange_thickness, 6),
                "chamber_diameter_mm": round(chamber_diameter, 6),
                "chamber_length_mm": round(chamber_length, 6),
            },
            "telecom_antenna_geometry": {
                **telecom_antenna,
                "deployment_state": deployment_state,
                "cad_geometry_id": telecom_antenna.get("geometry_id"),
                "cad_components": [
                    name for name in components if name.startswith("ka_band_")
                ],
                "cad_checks": telecom_antenna_checks,
            },
            "components": components,
            "component_envelopes": envelopes,
            "component_material_assignments": {
                name: envelope["material"]
                for name, envelope in envelopes.items()
            },
            "product_geometry_allocations": list(product_allocations.values()),
            "product_geometry_checks": product_geometry_checks,
            "product_installed_interfaces": installed_interfaces,
            "product_installed_interface_checks": product_installed_interface_checks,
            "cross_domain_routing": cross_domain_routes,
            "cad_route_geometry": cad_route_geometry,
            "emc_separation_checks": emc_separation_checks,
            "cross_domain_routing_checks": cross_domain_routing_checks,
            "electrical_interface_integrity_checks": (
                electrical_interface_integrity_checks
            ),
            "physical_sizing": physical,
            "checks": checks,
            "failed_checks": failed,
            "interfaces_modeled": [
                "primary rails and internal decks",
                "payload mount and optical keepout",
                "battery, avionics, and wheel envelopes",
                "equipment mounting brackets and zoned internal decks",
                "tank support rings, valve manifold, feed line, chamber, and thrust-axis nozzle",
                "patch antenna mounting faces and Ka-band reflector, feed, support, gimbal, and parked-launch envelopes",
                "solar panel, cell blanket, branch yoke, root/fold hinge, drive, bracket, and hold-down envelopes",
                "star tracker and harness service tray",
                "endpoint-resolved electrical and propellant centerlines with support locations",
            ],
            "limitations": (
                "Detailed envelope model only; fastener preload, connector geometry, "
                "connector-level harness geometry, valve internals, release pyrotechnics, and measured "
                "joint stiffness remain release-level work."
            ),
        }
        if deployment_state == "deployed" and generate_stowed:
            stowed_path = output_path.with_name(
                f"{output_path.stem}_stowed{output_path.suffix}"
            )
            stowed_result = self.build(
                unit_size,
                stowed_path,
                mission_family,
                mission_config,
                deployment_state="stowed",
                generate_stowed=False,
            )
            stowed_check = {
                "check_id": "stowed_configuration",
                "status": stowed_result["status"],
                "actual": stowed_result["model_file"],
                "limit": "valid stowed STEP",
                "unit": "file",
                "criterion": "required",
            }
            checks.append(stowed_check)
            failed = [item for item in checks if item["status"] == "fail"]
            result["status"] = "pass" if not failed else "fail"
            result["failed_checks"] = failed
            result["stowed_configuration"] = {
                "status": stowed_result["status"],
                "model_file": stowed_result["model_file"],
                "component_count": stowed_result["component_count"],
                "solar_array_topology": stowed_result["solar_array_topology"],
                "telecom_antenna_geometry": stowed_result[
                    "telecom_antenna_geometry"
                ],
                "checks": stowed_result["checks"],
                "failed_checks": stowed_result["failed_checks"],
            }
        return result

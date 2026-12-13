from __future__ import annotations

import itertools
from dataclasses import dataclass
from typing import Any


@dataclass(frozen=True)
class Envelope:
    size_mm: tuple[float, float, float]
    center_mm: tuple[float, float, float]


class ZonedInternalLayoutOptimizer:
    def optimize(
        self,
        bus_dimensions_mm: tuple[float, float, float],
        component_sizes_mm: dict[str, tuple[float, float, float]],
        payload_envelope: Envelope,
        thruster_chamber_envelope: Envelope,
        *,
        wall_mm: float = 2.0,
        clearance_mm: float = 12.0,
    ) -> dict[str, Any]:
        width, depth, height = bus_dimensions_mm
        inner_half_width = width / 2.0 - wall_mm
        inner_half_depth = depth / 2.0 - wall_mm
        inner_bottom = -height / 2.0 + wall_mm
        payload_bottom = (
            payload_envelope.center_mm[2] - payload_envelope.size_mm[2] / 2.0
        )
        chamber_top = (
            thruster_chamber_envelope.center_mm[2]
            + thruster_chamber_envelope.size_mm[2] / 2.0
        )

        battery_size = component_sizes_mm["battery_pack"]
        avionics_size = component_sizes_mm["avionics_stack"]
        wheel_size = component_sizes_mm["reaction_wheel_cluster"]
        tank_size = component_sizes_mm["propulsion_tank"]
        control_size = component_sizes_mm["propulsion_control_module"]
        core_names = {
            "battery_pack",
            "avionics_stack",
            "reaction_wheel_cluster",
            "propulsion_tank",
            "propulsion_control_module",
        }
        has_additional_components = bool(set(component_sizes_mm) - core_names)

        bay_bottom = max(inner_bottom + clearance_mm, chamber_top + clearance_mm)
        bay_top = payload_bottom - clearance_mm
        primary_width = max(battery_size[0], avionics_size[0], control_size[0])
        primary_depth = max(battery_size[1], avionics_size[1], control_size[1])
        primary_height = (
            battery_size[2]
            + avionics_size[2]
            + control_size[2]
            + 2.0 * clearance_mm
        )
        secondary_width = max(tank_size[0], wheel_size[0])
        secondary_depth = tank_size[1] + clearance_mm + wheel_size[1]
        secondary_height = max(tank_size[2], wheel_size[2])
        group_width = primary_width + clearance_mm + secondary_width
        group_depth = max(primary_depth, secondary_depth)
        bay_height = bay_top - bay_bottom
        two_column_fits = (
            not has_additional_components
            and group_width <= 2.0 * inner_half_width
            and group_depth <= 2.0 * inner_half_depth
            and max(primary_height, secondary_height) <= bay_height
        )
        primary_x = -group_width / 2.0 + primary_width / 2.0
        secondary_x = group_width / 2.0 - secondary_width / 2.0
        tank_y = -secondary_depth / 2.0 + tank_size[1] / 2.0
        wheel_y = secondary_depth / 2.0 - wheel_size[1] / 2.0
        battery_z = bay_bottom + battery_size[2] / 2.0
        avionics_z = (
            bay_bottom + battery_size[2] + clearance_mm + avionics_size[2] / 2.0
        )
        control_z = (
            bay_bottom
            + battery_size[2]
            + clearance_mm
            + avionics_size[2]
            + clearance_mm
            + control_size[2] / 2.0
        )
        centers = {
            "battery_pack": (primary_x, 0.0, battery_z),
            "avionics_stack": (primary_x, 0.0, avionics_z),
            "propulsion_control_module": (primary_x, 0.0, control_z),
            "propulsion_tank": (secondary_x, tank_y, bay_bottom + tank_size[2] / 2.0),
            "reaction_wheel_cluster": (
                secondary_x,
                wheel_y,
                bay_bottom + wheel_size[2] / 2.0,
            ),
        }
        packing_axis = "x_two_column_zoned" if two_column_fits else "unresolved"
        if not two_column_fits:
            secondary_row_width = tank_size[0] + clearance_mm + wheel_size[0]
            vertically_zoned_height = secondary_height + clearance_mm + primary_height
            vertical_zones_fit = (
                not has_additional_components
                and secondary_row_width <= 2.0 * inner_half_width
                and max(tank_size[1], wheel_size[1], primary_depth)
                <= 2.0 * inner_half_depth
                and vertically_zoned_height <= bay_height
            )
            if vertical_zones_fit:
                tank_x = -secondary_row_width / 2.0 + tank_size[0] / 2.0
                wheel_x = secondary_row_width / 2.0 - wheel_size[0] / 2.0
                primary_bottom = bay_bottom + secondary_height + clearance_mm
                centers = {
                    "propulsion_tank": (
                        tank_x,
                        0.0,
                        bay_bottom + tank_size[2] / 2.0,
                    ),
                    "reaction_wheel_cluster": (
                        wheel_x,
                        0.0,
                        bay_bottom + wheel_size[2] / 2.0,
                    ),
                    "battery_pack": (
                        0.0,
                        0.0,
                        primary_bottom + battery_size[2] / 2.0,
                    ),
                    "avionics_stack": (
                        0.0,
                        0.0,
                        primary_bottom
                        + battery_size[2]
                        + clearance_mm
                        + avionics_size[2] / 2.0,
                    ),
                    "propulsion_control_module": (
                        0.0,
                        0.0,
                        primary_bottom
                        + battery_size[2]
                        + clearance_mm
                        + avionics_size[2]
                        + clearance_mm
                        + control_size[2] / 2.0,
                    ),
                }
                packing_axis = "z_stacked_zones"

        if packing_axis == "unresolved":
            names = tuple(component_sizes_mm)
            best_shelf_layout = None
            for ordered_names in itertools.permutations(names):
                for cut_mask in range(1 << (len(names) - 1)):
                    layers = []
                    layer = []
                    for index, name in enumerate(ordered_names):
                        layer.append(name)
                        if index == len(names) - 1 or cut_mask & (1 << index):
                            layers.append(tuple(layer))
                            layer = []
                    for rotation_mask in (0,):
                        oriented_sizes = {}
                        for index, name in enumerate(names):
                            size = component_sizes_mm[name]
                            oriented_sizes[name] = (
                                (size[1], size[0], size[2])
                                if rotation_mask & (1 << index)
                                else size
                            )
                        layer_metrics = []
                        feasible = True
                        for shelf in layers:
                            shelf_width = sum(oriented_sizes[name][0] for name in shelf)
                            shelf_width += clearance_mm * (len(shelf) - 1)
                            shelf_depth = max(oriented_sizes[name][1] for name in shelf)
                            shelf_height = max(oriented_sizes[name][2] for name in shelf)
                            if (
                                shelf_width > 2.0 * inner_half_width
                                or shelf_depth > 2.0 * inner_half_depth
                            ):
                                feasible = False
                                break
                            layer_metrics.append(
                                (shelf_width, shelf_depth, shelf_height)
                            )
                        if not feasible:
                            continue
                        total_height = sum(item[2] for item in layer_metrics)
                        total_height += clearance_mm * (len(layers) - 1)
                        if total_height > bay_height:
                            continue
                        score = (
                            total_height,
                            len(layers),
                            max(item[0] for item in layer_metrics),
                        )
                        if best_shelf_layout is None or score < best_shelf_layout[0]:
                            best_shelf_layout = (
                                score,
                                layers,
                                oriented_sizes,
                                layer_metrics,
                            )
            if best_shelf_layout is not None:
                _, layers, oriented_sizes, layer_metrics = best_shelf_layout
                centers = {}
                layer_bottom = bay_bottom
                for shelf, metrics in zip(layers, layer_metrics):
                    shelf_width, _, shelf_height = metrics
                    cursor_x = -shelf_width / 2.0
                    for name in shelf:
                        size = oriented_sizes[name]
                        centers[name] = (
                            cursor_x + size[0] / 2.0,
                            0.0,
                            layer_bottom + shelf_height / 2.0,
                        )
                        cursor_x += size[0] + clearance_mm
                    layer_bottom += shelf_height + clearance_mm
                packing_axis = "adaptive_shelf_layers"

        missing_components = sorted(set(component_sizes_mm) - set(centers))
        packed_bay_top = max(
            (
                centers[name][2] + component_sizes_mm[name][2] / 2.0
                for name in centers
            ),
            default=bay_bottom,
        )
        vertical_clearance = payload_bottom - packed_bay_top
        status = (
            "pass"
            if not missing_components
            and packing_axis != "unresolved"
            and vertical_clearance >= clearance_mm
            else "fail"
        )
        deck_z_mm = [
            bay_bottom - 4.0,
            bay_bottom + battery_size[2] + clearance_mm / 2.0,
            payload_bottom - 4.0,
        ]
        return {
            "status": status,
            "method": "adaptive_zoned_clearance_packing",
            "clearance_mm": clearance_mm,
            "packing_axis": packing_axis,
            "missing_component_centers": missing_components,
            "vertical_clearance_to_payload_mm": round(vertical_clearance, 6),
            "component_centers_mm": {
                name: [round(value, 6) for value in center]
                for name, center in centers.items()
            },
            "deck_z_mm": [round(value, 6) for value in deck_z_mm],
        }


def find_aabb_clearance_violations(
    envelopes: dict[str, dict[str, Any]],
    names: list[str],
    clearance_mm: float,
) -> list[dict[str, Any]]:
    violations = []
    for first_index, first_name in enumerate(names):
        first = envelopes[first_name]
        for second_name in names[first_index + 1 :]:
            second = envelopes[second_name]
            separations = []
            for axis in range(3):
                center_delta = abs(
                    float(first["center_mm"][axis])
                    - float(second["center_mm"][axis])
                )
                required = (
                    float(first["size_mm"][axis]) / 2.0
                    + float(second["size_mm"][axis]) / 2.0
                    + clearance_mm
                )
                separations.append(center_delta - required)
            if max(separations) < -1.0e-6:
                violations.append(
                    {
                        "components": [first_name, second_name],
                        "axis_clearance_mm": [round(value, 6) for value in separations],
                    }
                )
    return violations

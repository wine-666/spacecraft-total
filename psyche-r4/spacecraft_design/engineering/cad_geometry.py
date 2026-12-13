import math
from typing import Any

import cadquery as cq


def form_factor_dimensions_mm(unit_size: int) -> tuple[float, float, float]:
    if unit_size <= 0:
        raise ValueError("unit_size must be a positive integer")
    if unit_size <= 3:
        return 100.0, 100.0, 100.0 * unit_size
    if unit_size <= 6:
        return 100.0, 200.0, 300.0
    if unit_size <= 12:
        return 200.0, 200.0, 300.0
    scale = math.sqrt(unit_size / 12.0)
    return 200.0 * scale, 200.0 * scale, 300.0


class CadAssemblyState:
    def __init__(
        self,
        *,
        width: float,
        depth: float,
        assembly: cq.Assembly,
        components: list[str],
        envelopes: dict[str, dict[str, Any]],
        component_materials: dict[str, str],
        route_materials: dict[str, str],
        cad_route_geometry: list[dict[str, Any]],
    ) -> None:
        self.width = width
        self.depth = depth
        self.assembly = assembly
        self.components = components
        self.envelopes = envelopes
        self.component_materials = component_materials
        self.route_materials = route_materials
        self.cad_route_geometry = cad_route_geometry


    def box_for_volume(
        self,
        volume_l: float,
        width_fraction: float,
        depth_fraction: float,
        minimum_height_mm: float,
    ) -> tuple[float, float, float]:
        width = self.width
        depth = self.depth
        box_width = width_fraction * width
        box_depth = depth_fraction * depth
        box_height = max(
            minimum_height_mm,
            volume_l * 1.0e6 / (box_width * box_depth),
        )
        return box_width, box_depth, box_height

    def add(
        self,
        shape: cq.Workplane,
        name: str,
        center: tuple[float, float, float],
        size: tuple[float, float, float],
        category: str,
        material: str | None = None,
    ) -> None:
        assembly = self.assembly
        components = self.components
        envelopes = self.envelopes
        component_materials = self.component_materials
        route_materials = self.route_materials
        assembly.add(shape, name=name)
        components.append(name)
        bounding_box = shape.val().BoundingBox()
        geometry_size = [
            float(bounding_box.xlen),
            float(bounding_box.ylen),
            float(bounding_box.zlen),
        ]
        envelopes[name] = {
            "center_mm": list(center),
            "size_mm": list(size),
            "geometry_size_mm": [round(value, 6) for value in geometry_size],
            "geometry_envelope_error_mm": round(
                max(
                    abs(geometry_size[axis] - float(size[axis]))
                    for axis in range(3)
                ),
                6,
            ),
            "category": category,
            "material": component_materials.get(
                category, route_materials.get(category, "unspecified")
            ) if material is None else material,
        }

    def add_derived(
        self,
        shape: cq.Workplane,
        name: str,
        category: str,
        material: str | None = None,
    ) -> None:
        add = self.add
        bounding_box = shape.val().BoundingBox()
        center = (
            (bounding_box.xmin + bounding_box.xmax) / 2.0,
            (bounding_box.ymin + bounding_box.ymax) / 2.0,
            (bounding_box.zmin + bounding_box.zmax) / 2.0,
        )
        size = (bounding_box.xlen, bounding_box.ylen, bounding_box.zlen)
        add(shape, name, center, size, category, material)

    def endpoint_center(
        self, component_name: str
    ) -> tuple[float, float, float]:
        envelopes = self.envelopes
        envelope = envelopes.get(component_name)
        if envelope is None:
            candidates = sorted(
                name for name in envelopes if name.startswith(component_name)
            )
            if not candidates:
                raise ValueError(f"CAD route endpoint is missing: {component_name}")
            envelope = envelopes[candidates[0]]
        return tuple(float(value) for value in envelope["center_mm"])

    def route_points(
        self,
        route: dict[str, Any], tray_x: float | None = None
    ) -> list[tuple[float, float, float]]:
        endpoint_center = self.endpoint_center
        start = endpoint_center(route["source_component"])
        end = endpoint_center(route["endpoint_component"])
        if route["routing_strategy"] == "orthogonal_service_tray":
            if tray_x is None:
                raise ValueError("service-tray route requires a tray coordinate")
            lane_y = float(route["tray_lane_offset_mm"])
            candidates = [
                start,
                (tray_x, start[1], start[2]),
                (tray_x, lane_y, start[2]),
                (tray_x, lane_y, end[2]),
                (tray_x, end[1], end[2]),
                end,
            ]
        else:
            candidates = [
                start,
                (start[0], start[1], end[2]),
                (end[0], start[1], end[2]),
                end,
            ]
        points = [candidates[0]]
        for point in candidates[1:]:
            if math.dist(points[-1], point) > 1.0e-6:
                points.append(point)
        return points

    def support_positions(
        self,
        points: list[tuple[float, float, float]], maximum_spacing_mm: float
    ) -> list[list[float]]:
        segment_lengths = [
            math.dist(first, second)
            for first, second in zip(points, points[1:])
        ]
        total_length = sum(segment_lengths)
        support_count = max(2, math.ceil(total_length / maximum_spacing_mm) + 1)
        distances = [
            total_length * index / (support_count - 1)
            for index in range(support_count)
        ]
        positions = []
        for distance in distances:
            remaining = distance
            for index, length in enumerate(segment_lengths):
                if remaining <= length + 1.0e-9:
                    first = points[index]
                    second = points[index + 1]
                    fraction = 0.0 if length <= 0.0 else remaining / length
                    positions.append(
                        [
                            round(
                                first[axis]
                                + fraction * (second[axis] - first[axis]),
                                6,
                            )
                            for axis in range(3)
                        ]
                    )
                    break
                remaining -= length
        return positions

    def build_route_geometry(
        self,
        route: dict[str, Any],
        segment_names: list[str],
        category: str,
        cross_section_mm: float,
        tray_x: float | None = None,
    ) -> dict[str, Any]:
        route_points = self.route_points
        add = self.add
        support_positions = self.support_positions
        cad_route_geometry = self.cad_route_geometry
        points = route_points(route, tray_x)
        segment_component_names = []
        segment_lengths = []
        safe_id = route["route_id"].replace("-", "_")
        for index, (first, second) in enumerate(zip(points, points[1:])):
            differences = [abs(second[axis] - first[axis]) for axis in range(3)]
            axis = max(range(3), key=differences.__getitem__)
            length = differences[axis]
            if length <= 1.0e-6 or sum(value > 1.0e-6 for value in differences) != 1:
                raise ValueError("CAD route segment must be positive and axis aligned")
            center = tuple((first[item] + second[item]) / 2.0 for item in range(3))
            size = [cross_section_mm, cross_section_mm, cross_section_mm]
            size[axis] = length
            name = (
                segment_names[index]
                if index < len(segment_names)
                else f"{category}_{safe_id}_segment_{index + 1}"
            )
            shape = cq.Workplane("XY").box(*size).translate(center)
            add(shape, name, center, tuple(size), category)
            segment_component_names.append(name)
            segment_lengths.append(length)
        supports = support_positions(
            points, float(route["maximum_support_spacing_mm"])
        )
        clamp_names = []
        for index, position in enumerate(supports[1:-1], start=1):
            name = f"{category}_{safe_id}_clamp_{index}"
            clamp_size = max(6.0, 1.5 * cross_section_mm)
            shape = cq.Workplane("XY").box(
                clamp_size, clamp_size, clamp_size
            ).translate(tuple(position))
            add(
                shape,
                name,
                tuple(position),
                (clamp_size, clamp_size, clamp_size),
                "route_support",
            )
            clamp_names.append(name)
        connector_names = []
        connector_size = tuple(float(value) for value in route["connector_envelope_mm"])
        for label, position in (("source", points[0]), ("destination", points[-1])):
            name = f"connector_{safe_id}_{label}"
            shape = cq.Workplane("XY").box(*connector_size).translate(position)
            add(shape, name, position, connector_size, "connector")
            connector_names.append(name)
        actual_length = sum(segment_lengths)
        maximum_actual_spacing = (
            actual_length / (len(supports) - 1) if len(supports) > 1 else actual_length
        )
        geometry = {
            "network": route["network"],
            "evidence_id": route["evidence_id"],
            "route_id": route["route_id"],
            "source_component": route["source_component"],
            "endpoint_component": route["endpoint_component"],
            "routing_strategy": route["routing_strategy"],
            "centerline_points_mm": [list(point) for point in points],
            "actual_centerline_length_mm": round(actual_length, 6),
            "declared_analysis_length_mm": float(route["route_length_mm"]),
            "length_margin_mm": round(
                float(route["route_length_mm"]) - actual_length, 6
            ),
            "segment_components": segment_component_names,
            "support_positions_mm": supports,
            "support_components": clamp_names,
            "connector_components": connector_names,
            "connector_envelope_mm": list(connector_size),
            "maximum_actual_support_spacing_mm": round(
                maximum_actual_spacing, 6
            ),
            "maximum_allowed_support_spacing_mm": float(
                route["maximum_support_spacing_mm"]
            ),
            "reserved_bend_radius_mm": float(route["routed_bend_radius_mm"]),
            "emc_class": route.get("emc_class", "not_applicable"),
            "tray_lane_offset_mm": float(route.get("tray_lane_offset_mm", 0.0)),
            "minimum_separation_by_class_mm": route.get(
                "minimum_separation_by_class_mm", {}
            ),
            "status": "pass"
            if actual_length <= float(route["route_length_mm"]) + 1.0e-6
            and maximum_actual_spacing
            <= float(route["maximum_support_spacing_mm"]) + 1.0e-6
            else "fail",
        }
        cad_route_geometry.append(geometry)
        return geometry

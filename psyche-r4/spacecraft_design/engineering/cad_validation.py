from pathlib import Path
from typing import Any


class CadValidator:
    def validate(
        width: float,
        depth: float,
        height: float,
        payload_center: tuple[float, float, float],
        payload_size: tuple[float, float, float],
        baffle_radius: float,
        panel_centers: dict[str, tuple[float, float, float]],
        panel_length: float,
        components: list[str],
        output_path: Path,
        communications_mission: bool,
        required_aperture_mm: float,
        envelopes: dict[str, dict[str, Any]],
        enforce_internal_containment: bool,
    ) -> list[dict[str, Any]]:
        payload_top = payload_center[2] + payload_size[2] / 2.0
        optical_clearance = height / 2.0 - payload_top
        symmetry_error = abs(panel_centers["left"][0] + panel_centers["right"][0])
        panel_clearance = abs(panel_centers["right"][0]) - panel_length / 2.0 - width / 2.0
        checks = [
            CadValidator._check("step_file_written", output_path.is_file() and output_path.stat().st_size > 10000, output_path.stat().st_size if output_path.is_file() else 0, 10000, "byte", "minimum"),
            CadValidator._check("detailed_component_count", len(components) >= 25, len(components), 25, "count", "minimum"),
            CadValidator._check("positive_bus_dimensions", min(width, depth, height) > 0, min(width, depth, height), 0, "mm", "minimum"),
            CadValidator._check("payload_optical_clearance", optical_clearance >= 8.0, optical_clearance, 8.0, "mm", "minimum"),
            CadValidator._check(
                "mission_payload_geometry",
                (
                    "ka_band_phased_array_panel" in components
                    and "broadband_sdr_processor" in components
                    if communications_mission
                    else 2.0 * baffle_radius <= min(width, depth) - 12.0
                ),
                1.0 if communications_mission else 2.0 * baffle_radius,
                1.0 if communications_mission else min(width, depth) - 12.0,
                "boolean" if communications_mission else "mm",
                "minimum" if communications_mission else "maximum",
            ),
            CadValidator._check(
                "optical_aperture_envelope",
                communications_mission
                or 2.0 * baffle_radius >= required_aperture_mm,
                1.0 if communications_mission else 2.0 * baffle_radius,
                1.0 if communications_mission else required_aperture_mm,
                "boolean" if communications_mission else "mm",
                "minimum",
            ),
            CadValidator._check("deployed_panel_bus_clearance", panel_clearance >= 8.0, panel_clearance, 8.0, "mm", "minimum"),
            CadValidator._check("solar_array_symmetry", symmetry_error <= 1e-6, symmetry_error, 1e-6, "mm", "maximum"),
        ]
        if enforce_internal_containment:
            external_components = {
                "outer_shell",
                "payload_aperture_baffle",
                "ka_band_phased_array_panel",
                "main_thruster_nozzle",
                "main_thruster_mounting_flange",
                "x_band_patch_antenna",
                "s_band_patch_antenna",
                "star_tracker",
            }
            external_components.update(
                name
                for name, envelope in envelopes.items()
                if envelope["category"] in {
                    "structure",
                    "solar_array",
                    "deployable",
                    "telecom_antenna",
                }
            )
            external_components.update(
                name
                for name in envelopes
                if name.startswith("main_thruster_nozzle")
                or name.startswith("main_thruster_mounting_flange")
            )
            violations = []
            for name, envelope in envelopes.items():
                if name in external_components:
                    continue
                center = envelope["center_mm"]
                size = envelope["size_mm"]
                limits = (width / 2.0 - 2.0, depth / 2.0 - 2.0, height / 2.0 - 2.0)
                if any(
                    abs(float(center[axis])) + float(size[axis]) / 2.0
                    > limits[axis] + 1.0e-6
                    for axis in range(3)
                ):
                    violations.append(name)
            checks.append(
                {
                    "check_id": "internal_component_containment",
                    "status": "pass" if not violations else "fail",
                    "actual": violations,
                    "limit": [],
                    "unit": "component_names",
                    "criterion": "maximum",
                }
            )
        return checks

    @staticmethod
    def _check(
        check_id: str,
        passed: bool,
        actual: float,
        limit: float,
        unit: str,
        comparison: str,
    ) -> dict[str, Any]:
        return {
            "check_id": check_id,
            "status": "pass" if passed else "fail",
            "actual": round(float(actual), 9),
            "limit": limit,
            "unit": unit,
            "comparison": comparison,
        }


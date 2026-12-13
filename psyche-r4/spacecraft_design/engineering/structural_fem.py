import importlib.util
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

from spacecraft_design.engineering.celestial_environment import get_celestial_body
from spacecraft_design.integration.settings import PROJECT_ROOT
from spacecraft_design.engineering.physical_sizing import bus_dimensions_mm
from spacecraft_design.engineering.material_model import MaterialModelEvaluator
from spacecraft_design.integration.external_tool_fingerprints import ExternalToolFingerprinter


STANDARD_GRAVITY_M_S2 = 9.80665


class StructuralFemEvaluator:
    def evaluate(
        self,
        mission_config: dict[str, Any],
        screening: dict[str, Any],
        config: dict[str, Any],
    ) -> dict[str, Any]:
        if not config.get("enabled", False):
            return {"backend": "gmsh+calculix", "status": "disabled"}
        gmsh = Path(config["gmsh_executable"])
        calculix = Path(config["calculix_executable"])
        missing = [str(path) for path in (gmsh, calculix) if not path.is_file()]
        if missing:
            return {
                "backend": "gmsh+calculix",
                "status": "fail" if config.get("required_when_enabled", True) else "unavailable",
                "error": f"Structural backend executable missing: {missing}",
            }
        scenario_id = self._safe_name(mission_config["scenario"]["id"])
        run_directory = Path(config["run_root"]) / scenario_id
        run_directory.mkdir(parents=True, exist_ok=True)
        gmsh_log = Path(config["gmsh_log_root"]) / f"{scenario_id}_assembly_mesh.log"
        ccx_log = Path(config["calculix_log_root"]) / f"{scenario_id}_equivalent_bus.log"
        gmsh_log.parent.mkdir(parents=True, exist_ok=True)
        ccx_log.parent.mkdir(parents=True, exist_ok=True)
        assembly = self._mesh_assembly(
            mission_config, gmsh, run_directory, gmsh_log, config
        )
        equivalent_coarse = self._solve_equivalent_bus(
            mission_config,
            screening,
            gmsh,
            calculix,
            run_directory,
            ccx_log,
            config,
            job_suffix="_coarse" if config.get("mesh_convergence_enabled") else "",
        )
        equivalent = equivalent_coarse
        mesh_convergence = {"status": "not_requested"}
        if config.get("mesh_convergence_enabled", False) and equivalent_coarse["status"] == "pass":
            refined_config = dict(config)
            refined_config["equivalent_mesh_size_mm"] = float(
                config["equivalent_mesh_size_mm"]
            ) * float(config["mesh_refinement_ratio"])
            refined_log = ccx_log.with_name(
                f"{ccx_log.stem}_refined{ccx_log.suffix}"
            )
            equivalent_refined = self._solve_equivalent_bus(
                mission_config,
                screening,
                gmsh,
                calculix,
                run_directory,
                refined_log,
                refined_config,
                job_suffix="_refined",
            )
            if equivalent_refined["status"] == "pass":
                mode_difference_percent = self._relative_difference_percent(
                    equivalent_coarse["first_mode_hz"],
                    equivalent_refined["first_mode_hz"],
                )
                displacement_difference_percent = self._relative_difference_percent(
                    equivalent_coarse["maximum_displacement_mm"],
                    equivalent_refined["maximum_displacement_mm"],
                )
                stress_difference_percent = self._relative_difference_percent(
                    equivalent_coarse["maximum_von_mises_stress_mpa"],
                    equivalent_refined["maximum_von_mises_stress_mpa"],
                )
                mesh_convergence = {
                    "status": "pass"
                    if mode_difference_percent
                    <= float(config["maximum_mode_mesh_difference_percent"])
                    and displacement_difference_percent
                    <= float(config["maximum_displacement_mesh_difference_percent"])
                    and stress_difference_percent
                    <= float(config["maximum_stress_mesh_difference_percent"])
                    else "fail",
                    "coarse_mesh_size_mm": float(config["equivalent_mesh_size_mm"]),
                    "refined_mesh_size_mm": float(
                        refined_config["equivalent_mesh_size_mm"]
                    ),
                    "mode_difference_percent": round(mode_difference_percent, 6),
                    "displacement_difference_percent": round(
                        displacement_difference_percent, 6
                    ),
                    "stress_difference_percent": round(
                        stress_difference_percent, 6
                    ),
                    "limits_percent": {
                        "mode": float(config["maximum_mode_mesh_difference_percent"]),
                        "displacement": float(
                            config["maximum_displacement_mesh_difference_percent"]
                        ),
                        "stress": float(
                            config["maximum_stress_mesh_difference_percent"]
                        ),
                    },
                    "coarse": equivalent_coarse,
                    "refined": equivalent_refined,
                }
                equivalent = equivalent_refined
            else:
                mesh_convergence = {
                    "status": "fail",
                    "reason": "refined_mesh_solution_failed",
                    "coarse": equivalent_coarse,
                    "refined": equivalent_refined,
                }
        modal_correlation_difference_percent = (
            self._relative_difference_percent(
                screening["first_mode_hz"], equivalent["first_mode_hz"]
            )
            if equivalent.get("status") == "pass"
            else math.inf
        )
        modal_correlation = {
            "status": "pass"
            if modal_correlation_difference_percent
            <= float(config["maximum_analytical_fem_mode_difference_percent"])
            else "fail",
            "analytical_first_mode_hz": screening["first_mode_hz"],
            "fem_first_mode_hz": equivalent.get("first_mode_hz", 0.0),
            "difference_percent": round(modal_correlation_difference_percent, 6),
            "maximum_difference_percent": float(
                config["maximum_analytical_fem_mode_difference_percent"]
            ),
        }
        connected_shell = self._solve_connected_shell_bus(
            mission_config,
            screening,
            calculix,
            run_directory,
            ccx_log.with_name(f"{ccx_log.stem}_connected_shell{ccx_log.suffix}"),
            config,
        )
        status = (
            "pass"
            if assembly["status"] == "pass"
            and equivalent["status"] == "pass"
            and mesh_convergence["status"] in {"pass", "not_requested"}
            and modal_correlation["status"] == "pass"
            and connected_shell["status"] in {"pass", "disabled"}
            else "fail"
        )
        return {
            "backend": "gmsh+calculix",
            "status": status,
            "maturity": "engineering_fem_cross_check",
            "assembly_mesh": assembly,
            "equivalent_bus": equivalent,
            "mesh_convergence": mesh_convergence,
            "modal_correlation": modal_correlation,
            "connected_shell_bus": connected_shell,
            "evidence": {
                "geometry_scope": "Full STEP assembly is checked for tetrahedral meshability.",
                "load_scope": "Static and modal solutions use a mass-equivalent connected bus solid.",
                "limitations": "Assembly contacts, fasteners, hinges, release hardware, and joint stiffness are not yet defined; claiming full-assembly stress would be false precision.",
            },
        }

    def _mesh_assembly(
        self,
        mission_config: dict[str, Any],
        gmsh: Path,
        run_directory: Path,
        log_path: Path,
        config: dict[str, Any],
    ) -> dict[str, Any]:
        step_path = PROJECT_ROOT / mission_config["mission"]["model_file_name"]
        mesh_path = run_directory / "assembly_mesh.msh"
        if not step_path.is_file():
            return {
                "status": "fail",
                "error": f"STEP model not found: {step_path}",
                "step_path": str(step_path),
            }
        command = [
            str(gmsh),
            str(step_path),
            "-3",
            "-format",
            "msh2",
            "-o",
            str(mesh_path),
            "-clmin",
            str(config["assembly_mesh_min_mm"]),
            "-clmax",
            str(config["assembly_mesh_max_mm"]),
            "-v",
            "4",
        ]
        completed = self._run(
            command,
            gmsh.parent,
            config["gmsh_temp_root"],
            config["gmsh_user_root"],
            config["timeout_seconds"],
        )
        output = completed.stdout + completed.stderr
        log_path.write_text(output, encoding="utf-8", errors="replace")
        node_count, tetra_count = self._msh2_counts(mesh_path)
        volume_match = re.search(r"3D Meshing (\d+) volumes?", output)
        volume_count = int(volume_match.group(1)) if volume_match else 0
        passed = (
            node_count > 0
            and tetra_count > 0
            and volume_count >= int(config["minimum_assembly_volume_count"])
        )
        return {
            "status": "pass" if passed else "fail",
            "step_path": str(step_path),
            "mesh_path": str(mesh_path),
            "log_path": str(log_path),
            "return_code": completed.returncode,
            "solver_warning": (
                "Gmsh returned a nonzero code after writing a valid tetrahedral mesh."
                if completed.returncode != 0 and passed
                else None
            ),
            "volume_count": volume_count,
            "node_count": node_count,
            "tetrahedron_count": tetra_count,
        }

    def _solve_equivalent_bus(
        self,
        mission_config: dict[str, Any],
        screening: dict[str, Any],
        gmsh: Path,
        calculix: Path,
        run_directory: Path,
        log_path: Path,
        config: dict[str, Any],
        job_suffix: str = "",
    ) -> dict[str, Any]:
        width_mm, depth_mm, length_mm = screening["bus_dimensions_mm"]
        geo_path = run_directory / f"equivalent_bus{job_suffix}.geo"
        mesh_input_path = run_directory / f"equivalent_bus{job_suffix}_mesh.inp"
        job_path = run_directory / f"equivalent_bus{job_suffix}"
        geo_path.write_text(
            "SetFactory(\"OpenCASCADE\");\n"
            f"Box(1) = {{0, 0, 0, {width_mm}, {depth_mm}, {length_mm}}};\n"
            f"Mesh.MeshSizeMin = {float(config['equivalent_mesh_size_mm'])};\n"
            f"Mesh.MeshSizeMax = {float(config['equivalent_mesh_size_mm'])};\n",
            encoding="ascii",
        )
        mesh_result = self._run(
            [
                str(gmsh),
                str(geo_path),
                "-3",
                "-format",
                "inp",
                "-o",
                str(mesh_input_path),
                "-v",
                "2",
            ],
            gmsh.parent,
            config["gmsh_temp_root"],
            config["gmsh_user_root"],
            config["timeout_seconds"],
        )
        if mesh_result.returncode != 0 or not mesh_input_path.is_file():
            return {
                "status": "fail",
                "stage": "equivalent_bus_mesh",
                "return_code": mesh_result.returncode,
            }
        nodes, elements = self._read_gmsh_inp(mesh_input_path)
        total_mass_kg = float(screening["total_mass_kg"])
        volume_mm3 = width_mm * depth_mm * length_mm
        density_tonne_mm3 = total_mass_kg / 1000.0 / volume_mm3
        fixed_nodes = [
            node_id for node_id, coordinates in nodes.items()
            if abs(coordinates[2]) <= 1.0e-6
        ]
        deck_path = job_path.with_suffix(".inp")
        deck_path.write_text(
            self._build_ccx_deck(
                nodes,
                elements,
                fixed_nodes,
                density_tonne_mm3,
                mission_config,
                screening,
            ),
            encoding="ascii",
        )
        completed = self._run(
            [str(calculix), "-i", job_path.name],
            run_directory,
            config["calculix_temp_root"],
            config["calculix_user_root"],
            config["timeout_seconds"],
        )
        output = completed.stdout + completed.stderr
        log_path.write_text(output, encoding="utf-8", errors="replace")
        dat_path = job_path.with_suffix(".dat")
        values = self._parse_ccx_dat(dat_path)
        safety_factor = float(screening["equivalent_allowable_mpa"]) / max(
            values["maximum_von_mises_stress_mpa"], 1.0e-12
        )
        first_mode_hz = values["frequencies_hz"][0] if values["frequencies_hz"] else 0.0
        passed = (
            completed.returncode == 0
            and "Job finished" in output
            and safety_factor >= float(config["minimum_yield_safety_factor"])
            and first_mode_hz >= float(config["minimum_first_mode_hz"])
        )
        return {
            "status": "pass" if passed else "fail",
            "return_code": completed.returncode,
            "bus_dimensions_mm": [width_mm, depth_mm, length_mm],
            "node_count": len(nodes),
            "tetrahedron_count": len(elements),
            "input_path": str(deck_path),
            "result_path": str(job_path.with_suffix(".frd")),
            "log_path": str(log_path),
            "modeled_mass_kg": round(density_tonne_mm3 * volume_mm3 * 1000.0, 9),
            "mass_residual_kg": round(density_tonne_mm3 * volume_mm3 * 1000.0 - total_mass_kg, 9),
            "maximum_displacement_mm": values["maximum_displacement_mm"],
            "maximum_von_mises_stress_mpa": values["maximum_von_mises_stress_mpa"],
            "yield_safety_factor": round(safety_factor, 6),
            "material_model": screening["material_model"],
            "equivalent_elastic_modulus_gpa": screening[
                "equivalent_elastic_modulus_gpa"
            ],
            "solid_equivalent_elastic_modulus_gpa": screening[
                "solid_equivalent_elastic_modulus_gpa"
            ],
            "frequencies_hz": values["frequencies_hz"],
            "first_mode_hz": round(first_mode_hz, 6),
            "mesh_size_mm": float(config["equivalent_mesh_size_mm"]),
        }

    @staticmethod
    def _relative_difference_percent(first: float, second: float) -> float:
        denominator = max(abs(float(second)), 1.0e-12)
        return abs(float(first) - float(second)) / denominator * 100.0

    def _solve_connected_shell_bus(
        self,
        mission_config: dict[str, Any],
        screening: dict[str, Any],
        calculix: Path,
        run_directory: Path,
        log_path: Path,
        config: dict[str, Any],
    ) -> dict[str, Any]:
        if not config.get("connected_shell_model_enabled", False):
            return {"status": "disabled"}
        width_mm, depth_mm, length_mm = (
            float(value) for value in screening["bus_dimensions_mm"]
        )
        mesh_size_mm = float(config["connected_shell_mesh_size_mm"])
        material_model = mission_config.get("platform", {}).get(
            "material_model", {}
        )
        shell_thickness_mm = float(
            material_model.get(
                "load_bearing_facesheet_equivalent_thickness_mm",
                config["connected_shell_thickness_mm"],
            )
        )
        deck_thickness_mm = float(
            material_model.get(
                "internal_deck_load_bearing_thickness_mm",
                config["connected_deck_thickness_mm"],
            )
        )
        shell_structural_depth_mm = float(
            material_model.get("primary_panel_thickness_mm", shell_thickness_mm)
        )
        deck_structural_depth_mm = float(
            material_model.get(
                "internal_deck_structural_depth_mm", deck_thickness_mm
            )
        )
        joint_model_enabled = bool(config.get("connected_joint_model_enabled", False))
        requested_deck_edge_inset_mm = float(
            config.get("connected_deck_edge_inset_mm", 0.0)
        )
        deck_edge_inset_mm = (
            min(requested_deck_edge_inset_mm, 0.2 * min(width_mm, depth_mm))
            if joint_model_enabled
            else 0.0
        )
        joint_beam_width_mm = float(
            config.get("connected_joint_beam_width_mm", 0.0)
        )
        joint_beam_thickness_mm = float(
            config.get("connected_joint_beam_thickness_mm", 0.0)
        )
        joint_elastic_modulus_gpa = float(
            config.get("connected_joint_elastic_modulus_gpa", 0.0)
        )
        joint_softening_factor = float(
            config.get("connected_joint_softening_factor", 1.0)
        )
        if joint_model_enabled and (
            deck_edge_inset_mm <= 0.0
            or joint_beam_width_mm <= 0.0
            or joint_beam_thickness_mm <= 0.0
            or joint_elastic_modulus_gpa <= 0.0
            or not 0.0 < joint_softening_factor <= 1.0
        ):
            return {
                "status": "fail",
                "reason": "invalid_connected_joint_model_configuration",
            }
        (
            nodes,
            shell_elements,
            deck_elements,
            deck_center_nodes,
            joint_elements,
        ) = (
            self._connected_shell_mesh(
                width_mm,
                depth_mm,
                length_mm,
                mesh_size_mm,
                tuple(float(value) for value in config["internal_deck_z_fractions"]),
                deck_edge_inset_mm,
            )
        )
        primary_properties = screening["component_material_properties"].get(
            "structure", {}
        )
        base_density_kg_m3 = float(primary_properties.get("density_kg_m3", 900.0))
        shell_area_mm2 = (
            2.0 * width_mm * depth_mm
            + 2.0 * width_mm * length_mm
            + 2.0 * depth_mm * length_mm
        )
        deck_area_mm2 = len(deck_center_nodes) * (
            width_mm - 2.0 * deck_edge_inset_mm
        ) * (depth_mm - 2.0 * deck_edge_inset_mm)
        subsystem_masses = {
            name: float(value)
            for name, value in mission_config["budgets"]["mass"][
                "subsystems_kg"
            ].items()
        }
        structure_budget_kg = subsystem_masses.get("structure", 0.0)
        uses_sandwich_depth = (
            shell_structural_depth_mm > shell_thickness_mm + 1.0e-9
            or deck_structural_depth_mm > deck_thickness_mm + 1.0e-9
        )
        structural_volume_mm3 = (
            shell_area_mm2 * shell_structural_depth_mm
            + deck_area_mm2 * deck_structural_depth_mm
        )
        if uses_sandwich_depth:
            panel_mass_fraction = float(
                config["connected_shell_panel_structure_mass_fraction"]
            )
            shell_structure_mass_kg = structure_budget_kg * panel_mass_fraction
            effective_density_kg_m3 = (
                shell_structure_mass_kg / structural_volume_mm3 * 1.0e9
            )
        else:
            panel_mass_fraction = None
            effective_density_kg_m3 = base_density_kg_m3
            shell_structure_mass_kg = (
                structural_volume_mm3 * effective_density_kg_m3 * 1.0e-9
            )
        density_tonne_mm3 = effective_density_kg_m3 * 1.0e-12
        if shell_structure_mass_kg > structure_budget_kg + 1.0e-9:
            return {
                "status": "fail",
                "reason": "shell_and_deck_physical_mass_exceeds_structure_budget",
                "shell_structure_mass_kg": round(shell_structure_mass_kg, 9),
                "structure_budget_kg": round(structure_budget_kg, 9),
            }
        lumped_masses = []
        placement_order = [
            "power",
            "propulsion",
            "cdh",
            "adcs",
            "thermal",
            "telecom",
            "payload",
        ]
        placement_nodes = list(deck_center_nodes)
        if not placement_nodes:
            return {"status": "fail", "reason": "connected_shell_has_no_deck_nodes"}

        def support_nodes(center_node_id: int) -> list[int]:
            deck_z = nodes[center_node_id][2]
            candidates = [
                node_id
                for node_id, coordinates in nodes.items()
                if abs(coordinates[2] - deck_z) <= 1.0e-9
                and 1.0e-9 < coordinates[0] < width_mm - 1.0e-9
                and 1.0e-9 < coordinates[1] < depth_mm - 1.0e-9
            ]
            if not candidates:
                return [center_node_id]
            targets = (
                (0.25 * width_mm, 0.25 * depth_mm),
                (0.75 * width_mm, 0.25 * depth_mm),
                (0.25 * width_mm, 0.75 * depth_mm),
                (0.75 * width_mm, 0.75 * depth_mm),
            )
            selected = []
            for target_x, target_y in targets:
                node_id = min(
                    candidates,
                    key=lambda candidate: (
                        (nodes[candidate][0] - target_x) ** 2
                        + (nodes[candidate][1] - target_y) ** 2
                    ),
                )
                if node_id not in selected:
                    selected.append(node_id)
            return selected

        def add_distributed_mass(
            subsystem: str, mass_kg: float, center_node_id: int
        ) -> None:
            mounting_nodes = support_nodes(center_node_id)
            mass_per_node_kg = mass_kg / len(mounting_nodes)
            for node_id in mounting_nodes:
                lumped_masses.append(
                    {
                        "subsystem": subsystem,
                        "mass_kg": mass_per_node_kg,
                        "node_id": node_id,
                    }
                )

        for index, subsystem in enumerate(placement_order):
            mass_kg = subsystem_masses.get(subsystem, 0.0)
            if mass_kg <= 0.0:
                continue
            add_distributed_mass(
                subsystem,
                mass_kg,
                placement_nodes[min(index, len(placement_nodes) - 1)],
            )
        residual_structure_mass_kg = structure_budget_kg - shell_structure_mass_kg
        if residual_structure_mass_kg > 1.0e-9:
            add_distributed_mass(
                "structure_non_panel_hardware",
                residual_structure_mass_kg,
                placement_nodes[len(placement_nodes) // 2],
            )
        represented = set(placement_order) | {"structure"}
        unplaced_mass_kg = sum(
            mass for name, mass in subsystem_masses.items() if name not in represented
        )
        if unplaced_mass_kg > 1.0e-9:
            add_distributed_mass(
                "other_subsystems",
                unplaced_mass_kg,
                placement_nodes[len(placement_nodes) // 2],
            )
        fixed_nodes = [
            node_id
            for node_id, coordinates in nodes.items()
            if abs(coordinates[2]) <= 1.0e-9
        ]
        job_path = run_directory / "connected_shell_bus"
        deck_path = job_path.with_suffix(".inp")
        deck_path.write_text(
            self._build_connected_shell_deck(
                nodes,
                shell_elements,
                deck_elements,
                joint_elements,
                fixed_nodes,
                lumped_masses,
                density_tonne_mm3,
                shell_structural_depth_mm,
                deck_structural_depth_mm,
                joint_beam_width_mm,
                joint_beam_thickness_mm,
                joint_elastic_modulus_gpa,
                mission_config,
                screening,
            ),
            encoding="ascii",
        )
        completed = self._run(
            [str(calculix), "-i", job_path.name],
            run_directory,
            config["calculix_temp_root"],
            config["calculix_user_root"],
            config["timeout_seconds"],
        )
        output = completed.stdout + completed.stderr
        log_path.write_text(output, encoding="utf-8", errors="replace")
        values = self._parse_ccx_dat(job_path.with_suffix(".dat"))
        frequencies_hz = values["frequencies_hz"]
        first_mode_hz = frequencies_hz[0] if frequencies_hz else 0.0
        softened_joint_case = {"status": "not_applicable"}
        if joint_model_enabled and joint_softening_factor < 1.0:
            softened_job_path = run_directory / "connected_shell_bus_softened_joints"
            softened_input_path = softened_job_path.with_suffix(".inp")
            softened_input_path.write_text(
                self._build_connected_shell_deck(
                    nodes,
                    shell_elements,
                    deck_elements,
                    joint_elements,
                    fixed_nodes,
                    lumped_masses,
                    density_tonne_mm3,
                    shell_structural_depth_mm,
                    deck_structural_depth_mm,
                    joint_beam_width_mm,
                    joint_beam_thickness_mm,
                    joint_elastic_modulus_gpa * joint_softening_factor,
                    mission_config,
                    screening,
                ),
                encoding="ascii",
            )
            softened_completed = self._run(
                [str(calculix), "-i", softened_job_path.name],
                run_directory,
                config["calculix_temp_root"],
                config["calculix_user_root"],
                config["timeout_seconds"],
            )
            softened_output = softened_completed.stdout + softened_completed.stderr
            softened_log_path = log_path.with_name(
                f"{log_path.stem}_softened_joints{log_path.suffix}"
            )
            softened_log_path.write_text(
                softened_output, encoding="utf-8", errors="replace"
            )
            softened_values = self._parse_ccx_dat(
                softened_job_path.with_suffix(".dat")
            )
            softened_frequencies_hz = softened_values["frequencies_hz"]
            softened_first_mode_hz = (
                softened_frequencies_hz[0] if softened_frequencies_hz else 0.0
            )
            mode_drop_percent = max(
                0.0,
                (first_mode_hz - softened_first_mode_hz)
                / max(first_mode_hz, 1.0e-12)
                * 100.0,
            )
            softened_passed = (
                softened_completed.returncode == 0
                and "Job finished" in softened_output
                and softened_first_mode_hz
                >= float(config["minimum_first_mode_hz"])
                and mode_drop_percent
                <= float(config["maximum_joint_softening_mode_drop_percent"])
            )
            softened_joint_case = {
                "status": "pass" if softened_passed else "fail",
                "stiffness_factor": joint_softening_factor,
                "first_mode_hz": round(softened_first_mode_hz, 6),
                "mode_drop_percent": round(mode_drop_percent, 6),
                "maximum_mode_drop_percent": float(
                    config["maximum_joint_softening_mode_drop_percent"]
                ),
                "frequencies_hz": softened_frequencies_hz,
                "input_path": str(softened_input_path),
                "result_path": str(softened_job_path.with_suffix(".frd")),
                "log_path": str(softened_log_path),
            }
        analytical_first_mode_hz = float(
            screening.get(
                "conservative_lumped_mass_first_mode_hz",
                screening["first_mode_hz"],
            )
        )
        correlated_mode_index = 0
        correlated_mode_hz = 0.0
        if frequencies_hz:
            correlated_mode_index, correlated_mode_hz = min(
                enumerate(frequencies_hz, start=1),
                key=lambda item: abs(item[1] - analytical_first_mode_hz),
            )
        modal_difference_percent = self._relative_difference_percent(
            analytical_first_mode_hz, correlated_mode_hz
        )
        yield_safety_factor = float(screening["equivalent_yield_strength_mpa"]) / max(
            values["maximum_von_mises_stress_mpa"], 1.0e-12
        )
        modeled_mass_kg = shell_structure_mass_kg + sum(
            item["mass_kg"] for item in lumped_masses
        )
        total_mass_kg = float(screening["total_mass_kg"])
        passed = (
            completed.returncode == 0
            and "Job finished" in output
            and first_mode_hz >= float(config["minimum_first_mode_hz"])
            and modal_difference_percent
            <= float(config["maximum_shell_analytical_mode_difference_percent"])
            and yield_safety_factor >= float(config["minimum_yield_safety_factor"])
            and abs(modeled_mass_kg - total_mass_kg) <= 1.0e-6
            and softened_joint_case["status"] in {"pass", "not_applicable"}
        )
        return {
            "status": "pass" if passed else "fail",
            "model": "connected_s4_shell_internal_decks_and_lumped_subsystem_masses",
            "maturity": "pdr_connected_shell_global_model",
            "return_code": completed.returncode,
            "input_path": str(deck_path),
            "result_path": str(job_path.with_suffix(".frd")),
            "log_path": str(log_path),
            "mesh_size_mm": mesh_size_mm,
            "node_count": len(nodes),
            "bus_shell_element_count": len(shell_elements),
            "deck_shell_element_count": len(deck_elements),
            "joint_connector_element_count": len(joint_elements),
            "mass_element_count": len(lumped_masses),
            "joint_model": (
                "distributed_deck_edge_beam_connectors"
                if joint_model_enabled
                else "ideal_shared_nodes"
            ),
            "deck_edge_inset_mm": deck_edge_inset_mm,
            "joint_beam_width_mm": joint_beam_width_mm,
            "joint_beam_thickness_mm": joint_beam_thickness_mm,
            "joint_elastic_modulus_gpa": joint_elastic_modulus_gpa,
            "softened_joint_case": softened_joint_case,
            "shell_thickness_mm": shell_thickness_mm,
            "deck_thickness_mm": deck_thickness_mm,
            "shell_structural_depth_mm": shell_structural_depth_mm,
            "deck_structural_depth_mm": deck_structural_depth_mm,
            "base_material_density_kg_m3": round(base_density_kg_m3, 6),
            "effective_sandwich_density_kg_m3": round(
                effective_density_kg_m3, 6
            ),
            "panel_structure_mass_fraction": panel_mass_fraction,
            "shell_structure_mass_kg": round(shell_structure_mass_kg, 9),
            "lumped_mass_kg": round(sum(item["mass_kg"] for item in lumped_masses), 9),
            "modeled_mass_kg": round(modeled_mass_kg, 9),
            "mass_residual_kg": round(modeled_mass_kg - total_mass_kg, 9),
            "lumped_masses": lumped_masses,
            "maximum_displacement_mm": values["maximum_displacement_mm"],
            "maximum_von_mises_stress_mpa": values["maximum_von_mises_stress_mpa"],
            "yield_safety_factor": round(yield_safety_factor, 6),
            "frequencies_hz": frequencies_hz,
            "first_mode_hz": round(first_mode_hz, 6),
            "analytical_first_mode_hz": round(analytical_first_mode_hz, 6),
            "correlated_global_mode_index": correlated_mode_index,
            "correlated_global_mode_hz": round(correlated_mode_hz, 6),
            "analytical_mode_difference_percent": round(modal_difference_percent, 6),
            "maximum_analytical_mode_difference_percent": float(
                config["maximum_shell_analytical_mode_difference_percent"]
            ),
            "limitations": (
                "Global connected shell model with discrete subsystem masses and "
                "equivalent deck-edge connector beams; sandwich ply detail, inserts, "
                "individual fasteners, preload, nonlinear contact, and deployable "
                "joint flexibility remain unresolved."
            ),
        }

    @staticmethod
    def _connected_shell_mesh(
        width_mm: float,
        depth_mm: float,
        length_mm: float,
        mesh_size_mm: float,
        deck_fractions: tuple[float, ...],
        deck_edge_inset_mm: float = 0.0,
    ) -> tuple[
        dict[int, tuple[float, float, float]],
        list[tuple[int, int, int, int, int]],
        list[tuple[int, int, int, int, int]],
        list[int],
        list[tuple[int, int, int]],
    ]:
        nx = max(2, math.ceil(width_mm / mesh_size_mm))
        ny = max(2, math.ceil(depth_mm / mesh_size_mm))
        nz = max(
            2,
            math.ceil(length_mm / mesh_size_mm),
            len(deck_fractions) + 1,
        )
        node_by_coordinate: dict[tuple[float, float, float], int] = {}
        nodes: dict[int, tuple[float, float, float]] = {}
        shell_elements: list[tuple[int, int, int, int, int]] = []
        deck_elements: list[tuple[int, int, int, int, int]] = []
        joint_elements: list[tuple[int, int, int]] = []
        next_element_id = 1

        def node(x: float, y: float, z: float) -> int:
            key = (round(x, 9), round(y, 9), round(z, 9))
            if key not in node_by_coordinate:
                node_id = len(nodes) + 1
                node_by_coordinate[key] = node_id
                nodes[node_id] = key
            return node_by_coordinate[key]

        def unique_node(x: float, y: float, z: float) -> int:
            node_id = len(nodes) + 1
            nodes[node_id] = (round(x, 9), round(y, 9), round(z, 9))
            return node_id

        def surface(
            origin: tuple[float, float, float],
            u: tuple[float, float, float],
            v: tuple[float, float, float],
            nu: int,
            nv: int,
            target: list[tuple[int, int, int, int, int]],
        ) -> None:
            nonlocal next_element_id
            grid = []
            for j in range(nv + 1):
                row = []
                for i in range(nu + 1):
                    row.append(
                        node(
                            origin[0] + u[0] * i / nu + v[0] * j / nv,
                            origin[1] + u[1] * i / nu + v[1] * j / nv,
                            origin[2] + u[2] * i / nu + v[2] * j / nv,
                        )
                    )
                grid.append(row)
            for j in range(nv):
                for i in range(nu):
                    target.append(
                        (
                            next_element_id,
                            grid[j][i],
                            grid[j][i + 1],
                            grid[j + 1][i + 1],
                            grid[j + 1][i],
                        )
                    )
                    next_element_id += 1

        surface((0, 0, 0), (width_mm, 0, 0), (0, depth_mm, 0), nx, ny, shell_elements)
        surface((0, 0, length_mm), (width_mm, 0, 0), (0, depth_mm, 0), nx, ny, shell_elements)
        surface((0, 0, 0), (width_mm, 0, 0), (0, 0, length_mm), nx, nz, shell_elements)
        surface((0, depth_mm, 0), (width_mm, 0, 0), (0, 0, length_mm), nx, nz, shell_elements)
        surface((0, 0, 0), (0, depth_mm, 0), (0, 0, length_mm), ny, nz, shell_elements)
        surface((width_mm, 0, 0), (0, depth_mm, 0), (0, 0, length_mm), ny, nz, shell_elements)
        deck_center_nodes = []
        used_z_indices = set()
        for fraction in deck_fractions:
            z_index = min(max(round(fraction * nz), 1), nz - 1)
            if z_index in used_z_indices:
                continue
            used_z_indices.add(z_index)
            z = length_mm * z_index / nz
            if deck_edge_inset_mm <= 0.0:
                surface(
                    (0, 0, z),
                    (width_mm, 0, 0),
                    (0, depth_mm, 0),
                    nx,
                    ny,
                    deck_elements,
                )
                deck_center_nodes.append(
                    node(
                        width_mm * round(nx / 2) / nx,
                        depth_mm * round(ny / 2) / ny,
                        z,
                    )
                )
                continue
            deck_width_mm = width_mm - 2.0 * deck_edge_inset_mm
            deck_depth_mm = depth_mm - 2.0 * deck_edge_inset_mm
            grid = []
            for j in range(ny + 1):
                row = []
                for i in range(nx + 1):
                    row.append(
                        unique_node(
                            deck_edge_inset_mm + deck_width_mm * i / nx,
                            deck_edge_inset_mm + deck_depth_mm * j / ny,
                            z,
                        )
                    )
                grid.append(row)
            for j in range(ny):
                for i in range(nx):
                    deck_elements.append(
                        (
                            next_element_id,
                            grid[j][i],
                            grid[j][i + 1],
                            grid[j + 1][i + 1],
                            grid[j + 1][i],
                        )
                    )
                    next_element_id += 1
            deck_center_nodes.append(grid[round(ny / 2)][round(nx / 2)])

            def nearest_wall_node(
                coordinate_index: int,
                wall_coordinate: float,
                deck_node_id: int,
            ) -> int:
                deck_coordinates = nodes[deck_node_id]
                candidates = [
                    node_id
                    for node_id, coordinates in nodes.items()
                    if node_id != deck_node_id
                    and abs(coordinates[coordinate_index] - wall_coordinate)
                    <= 1.0e-9
                    and abs(coordinates[2] - z) <= 1.0e-9
                ]
                return min(
                    candidates,
                    key=lambda node_id: sum(
                        (nodes[node_id][axis] - deck_coordinates[axis]) ** 2
                        for axis in range(3)
                    ),
                )

            for j, row in enumerate(grid):
                for i, deck_node_id in enumerate(row):
                    wall_targets = []
                    if i == 0:
                        wall_targets.append((0, 0.0))
                    if i == nx:
                        wall_targets.append((0, width_mm))
                    if j == 0:
                        wall_targets.append((1, 0.0))
                    if j == ny:
                        wall_targets.append((1, depth_mm))
                    for coordinate_index, wall_coordinate in wall_targets:
                        joint_elements.append(
                            (
                                next_element_id,
                                deck_node_id,
                                nearest_wall_node(
                                    coordinate_index,
                                    wall_coordinate,
                                    deck_node_id,
                                ),
                            )
                        )
                        next_element_id += 1
        return (
            nodes,
            shell_elements,
            deck_elements,
            deck_center_nodes,
            joint_elements,
        )

    @staticmethod
    def _build_connected_shell_deck(
        nodes: dict[int, tuple[float, float, float]],
        shell_elements: list[tuple[int, int, int, int, int]],
        deck_elements: list[tuple[int, int, int, int, int]],
        joint_elements: list[tuple[int, int, int]],
        fixed_nodes: list[int],
        lumped_masses: list[dict[str, Any]],
        density_tonne_mm3: float,
        shell_thickness_mm: float,
        deck_thickness_mm: float,
        joint_beam_width_mm: float,
        joint_beam_thickness_mm: float,
        joint_elastic_modulus_gpa: float,
        mission_config: dict[str, Any],
        screening: dict[str, Any],
    ) -> str:
        equivalent_modulus_mpa = float(screening["equivalent_elastic_modulus_gpa"]) * 1000.0
        poisson_ratio = float(screening["poisson_ratio"])
        axial = float(mission_config.get("structural_loads", {}).get("axial_g", 12.0))
        lateral = float(mission_config.get("structural_loads", {}).get("lateral_g", 8.0))
        magnitude = math.hypot(axial, lateral) * STANDARD_GRAVITY_M_S2 * 1000.0
        direction_x = lateral / math.hypot(axial, lateral)
        direction_z = -axial / math.hypot(axial, lateral)
        lines = ["*HEADING", "Connected shell spacecraft global FEM", "*NODE, NSET=NALL"]
        lines.extend(
            f"{node_id}, {coordinates[0]}, {coordinates[1]}, {coordinates[2]}"
            for node_id, coordinates in nodes.items()
        )
        lines.append("*ELEMENT, TYPE=S4, ELSET=BUS_SHELL")
        lines.extend(
            f"{element[0]}, {element[1]}, {element[2]}, {element[3]}, {element[4]}"
            for element in shell_elements
        )
        lines.append("*ELEMENT, TYPE=S4, ELSET=DECK_SHELL")
        lines.extend(
            f"{element[0]}, {element[1]}, {element[2]}, {element[3]}, {element[4]}"
            for element in deck_elements
        )
        if joint_elements:
            lines.append("*ELEMENT, TYPE=B31, ELSET=DECK_JOINT_BEAMS")
            lines.extend(
                f"{element[0]}, {element[1]}, {element[2]}"
                for element in joint_elements
            )
        mass_element_start = max(
            [element[0] for element in shell_elements + deck_elements]
            + [element[0] for element in joint_elements],
            default=0,
        ) + 1
        for index, item in enumerate(lumped_masses):
            element_id = mass_element_start + index
            elset = f"MASS_{index + 1}"
            lines.extend(
                [
                    f"*ELEMENT, TYPE=MASS, ELSET={elset}",
                    f"{element_id}, {item['node_id']}",
                    f"*MASS, ELSET={elset}",
                    f"{item['mass_kg'] / 1000.0:.12e}",
                ]
            )
        fixed_lines = [
            ", ".join(str(value) for value in fixed_nodes[index:index + 16])
            for index in range(0, len(fixed_nodes), 16)
        ]
        lines.extend(
            [
                "*NSET, NSET=FIXED",
                *fixed_lines,
                "*MATERIAL, NAME=PRIMARY_SANDWICH_EQUIVALENT",
                "*ELASTIC",
                f"{equivalent_modulus_mpa:.9f}, {poisson_ratio:.9f}",
                "*DENSITY",
                f"{density_tonne_mm3:.12e}",
                "*SHELL SECTION, ELSET=BUS_SHELL, MATERIAL=PRIMARY_SANDWICH_EQUIVALENT",
                f"{shell_thickness_mm:.9f}",
                "*SHELL SECTION, ELSET=DECK_SHELL, MATERIAL=PRIMARY_SANDWICH_EQUIVALENT",
                f"{deck_thickness_mm:.9f}",
            ]
        )
        if joint_elements:
            lines.extend(
                [
                "*MATERIAL, NAME=DECK_JOINT_EQUIVALENT",
                "*ELASTIC",
                f"{joint_elastic_modulus_gpa * 1000.0:.9f}, {poisson_ratio:.9f}",
                "*BEAM SECTION, ELSET=DECK_JOINT_BEAMS, MATERIAL=DECK_JOINT_EQUIVALENT, SECTION=RECT",
                f"{joint_beam_width_mm:.9f}, {joint_beam_thickness_mm:.9f}",
                "0., 0., 1.",
                ]
            )
        lines.extend(
            [
                "*ELSET, ELSET=ALL_SHELLS",
                "BUS_SHELL, DECK_SHELL",
                "*BOUNDARY",
                "FIXED, 1, 6",
                "*STEP",
                "*STATIC",
                "*DLOAD",
                f"ALL_SHELLS, GRAV, {magnitude:.12f}, {direction_x:.12f}, 0., {direction_z:.12f}",
            ]
        )
        for index in range(len(lumped_masses)):
            lines.append(
                f"MASS_{index + 1}, GRAV, {magnitude:.12f}, {direction_x:.12f}, 0., {direction_z:.12f}"
            )
        lines.extend(
            [
                "*NODE PRINT, NSET=NALL",
                "U",
                "*EL PRINT, ELSET=ALL_SHELLS",
                "S",
                "*END STEP",
                "*STEP",
                "*FREQUENCY",
                "6",
                "*NODE FILE",
                "U",
                "*END STEP",
            ]
        )
        return "\n".join(lines) + "\n"

    @staticmethod
    def _run(
        command: list[str],
        working_directory: Path,
        temp_root: str,
        user_root: str,
        timeout_seconds: float,
    ) -> subprocess.CompletedProcess[str]:
        environment = os.environ.copy()
        environment.update(
            {
                "TEMP": temp_root,
                "TMP": temp_root,
                "APPDATA": str(Path(user_root) / "AppData" / "Roaming"),
                "LOCALAPPDATA": str(Path(user_root) / "AppData" / "Local"),
                "USERPROFILE": user_root,
                "HOME": user_root,
            }
        )
        try:
            return subprocess.run(
                command,
                cwd=working_directory,
                env=environment,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=float(timeout_seconds),
                check=False,
            )
        except subprocess.TimeoutExpired as exc:
            return subprocess.CompletedProcess(
                command,
                124,
                stdout=(exc.stdout or ""),
                stderr=(
                    (exc.stderr or "")
                    + f"\nSolver timeout after {timeout_seconds} seconds."
                ),
            )

    @staticmethod
    def _msh2_counts(path: Path) -> tuple[int, int]:
        if not path.is_file():
            return 0, 0
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
        node_count = 0
        tetra_count = 0
        for index, line in enumerate(lines):
            if line == "$Nodes" and index + 1 < len(lines):
                node_count = int(lines[index + 1])
            if line == "$Elements" and index + 1 < len(lines):
                element_count = int(lines[index + 1])
                for element_line in lines[index + 2:index + 2 + element_count]:
                    parts = element_line.split()
                    if len(parts) > 1 and int(parts[1]) in {4, 11}:
                        tetra_count += 1
        return node_count, tetra_count

    @staticmethod
    def _read_gmsh_inp(path: Path) -> tuple[dict[int, tuple[float, float, float]], list[tuple[int, list[int]]]]:
        nodes: dict[int, tuple[float, float, float]] = {}
        elements: list[tuple[int, list[int]]] = []
        section = ""
        include_elements = False
        for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith("*"):
                section = line.upper()
                include_elements = section.startswith("*ELEMENT") and "C3D4" in section
                continue
            if section == "*NODE":
                parts = [part.strip() for part in line.split(",")]
                nodes[int(parts[0])] = tuple(float(value) for value in parts[1:4])
            elif include_elements:
                parts = [part.strip() for part in line.split(",")]
                elements.append((int(parts[0]), [int(value) for value in parts[1:5]]))
        return nodes, elements

    @staticmethod
    def _build_ccx_deck(
        nodes: dict[int, tuple[float, float, float]],
        elements: list[tuple[int, list[int]]],
        fixed_nodes: list[int],
        density_tonne_mm3: float,
        mission_config: dict[str, Any],
        screening: dict[str, Any],
    ) -> str:
        axial = float(mission_config.get("structural_loads", {}).get("axial_g", 12.0))
        lateral = float(mission_config.get("structural_loads", {}).get("lateral_g", 8.0))
        magnitude = math.hypot(axial, lateral) * STANDARD_GRAVITY_M_S2 * 1000.0
        direction_x = lateral / math.hypot(axial, lateral)
        direction_z = -axial / math.hypot(axial, lateral)
        lines = ["*HEADING", "Mass-equivalent spacecraft bus FEM"]
        lines.append("*NODE, NSET=NALL")
        material_model = mission_config.get("platform", {}).get(
            "material_model", {}
        )
        equivalent_modulus_mpa = (
            float(screening["solid_equivalent_elastic_modulus_gpa"])
            * 1000.0
        )
        poisson_ratio = float(
            material_model.get("equivalent_poisson_ratio", 0.33)
        )
        lines.extend(
            f"{node_id}, {coordinates[0]}, {coordinates[1]}, {coordinates[2]}"
            for node_id, coordinates in nodes.items()
        )
        lines.append("*ELEMENT, TYPE=C3D4, ELSET=EALL")
        lines.extend(
            f"{element_id}, {', '.join(str(value) for value in connectivity)}"
            for element_id, connectivity in elements
        )
        fixed_node_lines = [
            ", ".join(str(value) for value in fixed_nodes[index:index + 16])
            for index in range(0, len(fixed_nodes), 16)
        ]
        lines.extend(
            [
                "*NSET, NSET=FIXED",
                *fixed_node_lines,
                "*MATERIAL, NAME=MIXED_BUS_EQUIVALENT",
                "*ELASTIC",
                f"{equivalent_modulus_mpa:.6f}, {poisson_ratio:.6f}",
                "*DENSITY",
                f"{density_tonne_mm3:.12e}",
                "*SOLID SECTION, ELSET=EALL, MATERIAL=MIXED_BUS_EQUIVALENT",
                "*BOUNDARY",
                "FIXED, 1, 3",
                "*STEP",
                "*STATIC",
                "*DLOAD",
                f"EALL, GRAV, {magnitude:.12f}, {direction_x:.12f}, 0., {direction_z:.12f}",
                "*NODE PRINT, NSET=NALL",
                "U",
                "*EL PRINT, ELSET=EALL",
                "S",
                "*END STEP",
                "*STEP",
                "*FREQUENCY",
                "6",
                "*NODE FILE",
                "U",
                "*END STEP",
            ]
        )
        return "\n".join(lines) + "\n"

    @staticmethod
    def _parse_ccx_dat(path: Path) -> dict[str, Any]:
        if not path.is_file():
            return {"maximum_displacement_mm": 0.0, "maximum_von_mises_stress_mpa": 0.0, "frequencies_hz": []}
        text = path.read_text(encoding="utf-8", errors="replace")
        maximum_displacement = 0.0
        maximum_stress = 0.0
        section = ""
        for line in text.splitlines():
            normalized = line.lower()
            if "e i g e n v a l u e   o u t p u t" in normalized:
                section = ""
                continue
            if "displacements (vx,vy,vz)" in normalized and "time  0.1000000e+01" in normalized:
                section = "displacement"
                continue
            if "stresses (elem, integ.pnt." in normalized and "time  0.1000000e+01" in normalized:
                section = "stress"
                continue
            if not line.strip():
                continue
            if re.match(r"\s*\d+\s", line):
                tokens = line.split()
                numeric_values = []
                for token in tokens:
                    try:
                        numeric_values.append(float(token))
                    except ValueError:
                        break
                if section == "displacement" and len(numeric_values) == 4:
                    maximum_displacement = max(
                        maximum_displacement,
                        math.sqrt(sum(value * value for value in numeric_values[1:4])),
                    )
                elif section == "stress" and len(numeric_values) >= 8:
                    s11, s22, s33, s12, s13, s23 = numeric_values[2:8]
                    von_mises = math.sqrt(0.5 * ((s11-s22)**2 + (s22-s33)**2 + (s33-s11)**2) + 3.0 * (s12**2 + s13**2 + s23**2))
                    maximum_stress = max(maximum_stress, von_mises)
        frequencies = []
        eigen_table = re.search(
            r"E I G E N V A L U E\s+O U T P U T.*?\(RAD/TIME\)\s+\(CYCLES/TIME\s+\(RAD/TIME\)(.*?)(?:P A R T I C I P A T I O N|$)",
            text,
            re.DOTALL,
        )
        if eigen_table:
            for line in eigen_table.group(1).splitlines():
                values = re.findall(r"[-+]?\d*\.\d+(?:[Ee][-+]?\d+)?", line)
                if re.match(r"\s*\d+\s", line) and len(values) >= 4:
                    frequencies.append(float(values[2]))
        return {
            "maximum_displacement_mm": round(maximum_displacement, 9),
            "maximum_von_mises_stress_mpa": round(maximum_stress, 9),
            "frequencies_hz": [round(value, 6) for value in frequencies[:6]],
        }

    @staticmethod
    def _safe_name(value: str) -> str:
        return "".join(character if character.isalnum() or character in "-_" else "_" for character in value)


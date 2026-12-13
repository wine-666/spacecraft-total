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


class SimulationBackendRegistry:
    def inspect(self, simulation_config: dict[str, Any] | None = None) -> dict[str, Any]:
        python_modules = {
            name: importlib.util.find_spec(name) is not None
            for name in ("numpy", "scipy", "cadquery", "orekit", "poliastro")
        }
        executables = {
            name: shutil.which(command)
            for name, command in {
                "gmat": "GMAT",
                "calculix": "ccx",
                "gmsh": "gmsh",
                "freecad": "FreeCADCmd",
                "java": "java",
            }.items()
        }
        configured_gmat = (
            simulation_config.get("backends", {})
            .get("orbit", {})
            .get("gmat", {})
            .get("executable")
            if simulation_config
            else None
        )
        if configured_gmat and Path(configured_gmat).is_file():
            executables["gmat"] = str(Path(configured_gmat))
        structure_config = (
            simulation_config.get("backends", {})
            .get("structure", {})
            .get("fem", {})
            if simulation_config
            else {}
        )
        for name, key in (
            ("gmsh", "gmsh_executable"),
            ("calculix", "calculix_executable"),
        ):
            configured_path = structure_config.get(key)
            if configured_path and Path(configured_path).is_file():
                executables[name] = str(Path(configured_path))
        return {
            "policy": "analytical and numerical baselines remain mandatory; external solvers are optional",
            "python_modules": python_modules,
            "executables": executables,
            "selected_backends": {
                "orbit": (
                    "scipy_two_body+gmat"
                    if executables["gmat"]
                    else "scipy_two_body"
                ),
                "structure": (
                    "equivalent_beam+gmsh+calculix"
                    if executables["gmsh"] and executables["calculix"]
                    else "equivalent_beam"
                ),
                "cad": "cadquery" if python_modules["cadquery"] else "unavailable",
            },
            "external_backends_available": [
                name for name, path in executables.items() if path
            ],
            "external_tool_fingerprints": ExternalToolFingerprinter().inspect(
                simulation_config or {}
            ),
        }


class GmatOrbitEvaluator:
    def evaluate(
        self,
        mission_config: dict[str, Any],
        scipy_result: dict[str, Any],
        config: dict[str, Any],
    ) -> dict[str, Any]:
        enabled = bool(config.get("enabled", False))
        executable = Path(config["executable"])
        if not enabled:
            return {"backend": "gmat", "status": "disabled"}
        if not executable.is_file():
            return {
                "backend": "gmat",
                "status": "fail" if config.get("required_when_enabled", True) else "unavailable",
                "error": f"GMAT executable not found: {executable}",
            }
        scenario_id = self._safe_name(mission_config["scenario"]["id"])
        run_directory = Path(config["run_root"]) / scenario_id
        log_directory = Path(config["log_root"])
        run_directory.mkdir(parents=True, exist_ok=True)
        log_directory.mkdir(parents=True, exist_ok=True)
        script_path = run_directory / "orbit_cross_check.script"
        report_path = run_directory / "orbit_cross_check.txt"
        log_path = log_directory / f"{scenario_id}_orbit_cross_check.log"
        report_path.unlink(missing_ok=True)
        script_path.write_text(
            self._build_script(mission_config, scipy_result, report_path),
            encoding="ascii",
        )
        environment = os.environ.copy()
        user_root = str(Path(config["user_root"]))
        temp_root = str(Path(config["temp_root"]))
        environment.update(
            {
                "TEMP": temp_root,
                "TMP": temp_root,
                "APPDATA": str(Path(user_root) / "AppData" / "Roaming"),
                "LOCALAPPDATA": str(Path(user_root) / "AppData" / "Local"),
                "USERPROFILE": user_root,
                "HOME": user_root,
                "GMAT_ROOT": str(executable.parents[1]),
                "GMAT_RUNS": str(Path(config["run_root"])),
            }
        )
        command = [
            str(executable),
            "--startup_file",
            str(Path(config["startup_file"])),
            "--run",
            str(script_path),
            "--logfile",
            str(log_path),
        ]
        try:
            completed = subprocess.run(
                command,
                cwd=executable.parent,
                env=environment,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=float(config["timeout_seconds"]),
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            return {
                "backend": "gmat",
                "status": "fail",
                "script_path": str(script_path),
                "log_path": str(log_path),
                "error": str(exc),
            }
        if completed.returncode != 0 or not report_path.is_file():
            return {
                "backend": "gmat",
                "status": "fail",
                "return_code": completed.returncode,
                "script_path": str(script_path),
                "log_path": str(log_path),
                "stdout_tail": completed.stdout[-2000:],
                "stderr_tail": completed.stderr[-2000:],
            }
        try:
            values = self._parse_report(report_path, include_speed="final_speed_km_s" in scipy_result)
        except ValueError as exc:
            return {
                "backend": "gmat",
                "status": "fail",
                "error": str(exc),
                "script_path": str(script_path),
                "report_path": str(report_path),
                "log_path": str(log_path),
            }
        if "final_radius_km" in scipy_result:
            expected_radius_km = float(scipy_result["final_radius_km"])
        else:
            body = get_celestial_body(mission_config["scenario"]["central_body"])
            orbit = mission_config["operations"]["environment"]["orbit"]
            expected_radius_km = float(body["radius_km"]) + float(orbit["altitude_km"])
        radius_difference_percent = (
            abs(values["radius_km"] - expected_radius_km)
            / expected_radius_km
            * 100.0
        )
        limit = float(config["maximum_radius_difference_percent"])
        result = {
            "backend": "gmat",
            "model": "GMAT R2026a RungeKutta89 point-mass propagation",
            "maturity": "independent_solver_cross_check",
            "status": "pass" if radius_difference_percent <= limit else "fail",
            "return_code": completed.returncode,
            "elapsed_seconds": round(values["elapsed_seconds"], 6),
            "final_radius_km": round(values["radius_km"], 9),
            "expected_radius_km": round(expected_radius_km, 9),
            "radius_difference_percent": float(f"{radius_difference_percent:.12g}"),
            "maximum_radius_difference_percent": limit,
            "script_path": str(script_path),
            "report_path": str(report_path),
            "log_path": str(log_path),
            "evidence": {
                "solver": "NASA GMAT R2026a GmatConsole",
                "installation": str(executable.parents[1]),
                "limitations": "Cross-check uses central-body point-mass propagation for consistency with the SciPy baseline.",
            },
        }
        if "final_speed_km_s" in scipy_result:
            expected_speed = float(scipy_result["final_speed_km_s"])
            speed_difference = abs(values["speed_km_s"] - expected_speed) / expected_speed * 100
            result["final_speed_km_s"] = values["speed_km_s"]
            result["speed_difference_percent"] = speed_difference
            if speed_difference > limit:
                result["status"] = "fail"
        return result

    @staticmethod
    def _build_script(
        mission_config: dict[str, Any],
        scipy_result: dict[str, Any],
        report_path: Path,
    ) -> str:
        environment = mission_config["operations"]["environment"]
        body = environment.get("gmat_body") or get_celestial_body(
            mission_config["scenario"]["central_body"]
        )
        central_body = body["gmat_body_name"]
        coordinate_system = body["gmat_coordinate_system"]
        coordinate_definition = ""
        if body["gmat_create_coordinate_system"]:
            coordinate_definition = (
                f"Create CoordinateSystem {coordinate_system};\n"
                f"{coordinate_system}.Origin = {central_body};\n"
                f"{coordinate_system}.Axes = MJ2000Eq;\n\n"
            )
        orbit = environment["orbit"]
        if "semimajor_axis_km" in orbit:
            radius_km = float(orbit["semimajor_axis_km"])
            eccentricity = float(orbit["eccentricity"])
            maximum_step_s = 86400
        else:
            radius_km = float(body["radius_km"]) + float(orbit["altitude_km"])
            eccentricity = 0.0
            maximum_step_s = 60
        primary_bodies = "{}" if body.get("gmat_use_point_mass") else f"{{{central_body}}}"
        point_masses = f"{{{central_body}}}" if body.get("gmat_use_point_mass") else "{}"
        duration_s = float(scipy_result["propagation_duration_s"])
        report_name = report_path.as_posix()
        speed_column = f" Cubesat.{coordinate_system}.VMAG" if "final_speed_km_s" in scipy_result else ""
        return f"""{coordinate_definition}Create Spacecraft Cubesat;
Cubesat.DateFormat = UTCGregorian;
Cubesat.Epoch = '01 Jan 2026 00:00:00.000';
Cubesat.CoordinateSystem = {coordinate_system};
Cubesat.DisplayStateType = Keplerian;
Cubesat.SMA = {radius_km:.12f};
Cubesat.ECC = {eccentricity:.12f};
Cubesat.INC = {float(orbit['inclination_deg']):.12f};
Cubesat.RAAN = {float(orbit.get('raan_deg', 0.0)):.12f};
Cubesat.AOP = 0.0;
Cubesat.TA = {float(orbit.get('argument_latitude_deg', 0.0)):.12f};

Create ForceModel PointMassModel;
PointMassModel.CentralBody = {central_body};
PointMassModel.PrimaryBodies = {primary_bodies};
PointMassModel.PointMasses = {point_masses};
PointMassModel.SRP = Off;
PointMassModel.RelativisticCorrection = Off;

Create Propagator PointMassProp;
PointMassProp.FM = PointMassModel;
PointMassProp.Type = RungeKutta89;
PointMassProp.InitialStepSize = 10;
PointMassProp.Accuracy = 1e-12;
PointMassProp.MinStep = 0.001;
PointMassProp.MaxStep = {maximum_step_s};
PointMassProp.MaxStepAttempts = 50;
PointMassProp.StopIfAccuracyIsViolated = true;

Create ReportFile OrbitReport;
OrbitReport.Filename = '{report_name}';
OrbitReport.Precision = 16;
OrbitReport.WriteHeaders = false;
OrbitReport.LeftJustify = false;
OrbitReport.ZeroFill = false;

BeginMissionSequence;
Propagate PointMassProp(Cubesat) {{Cubesat.ElapsedSecs = {duration_s:.12f}}};
Report OrbitReport Cubesat.ElapsedSecs Cubesat.{central_body}.RMAG{speed_column};
"""

    @staticmethod
    def _parse_report(report_path: Path, *, include_speed: bool = False) -> dict[str, float]:
        tokens = report_path.read_text(encoding="utf-8", errors="replace").split()
        columns = ("elapsed_seconds", "radius_km", "speed_km_s") if include_speed else ("elapsed_seconds", "radius_km")
        if len(tokens) < len(columns):
            raise ValueError(f"GMAT report is incomplete: {report_path}")
        values = dict(zip(columns, map(float, tokens[-len(columns):])))
        if not all(math.isfinite(value) for value in values.values()):
            raise ValueError(f"GMAT report contains nonfinite values: {report_path}")
        return values

    @staticmethod
    def _safe_name(value: str) -> str:
        return "".join(character if character.isalnum() or character in "-_" else "_" for character in value)


class NumericalOrbitEvaluator:
    def evaluate(
        self, mission_config: dict[str, Any], config: dict[str, Any]
    ) -> dict[str, Any]:
        scenario = mission_config["scenario"]
        environment = mission_config["operations"]["environment"]
        body = {
            **get_celestial_body(scenario["central_body"]),
            **environment.get("body", {}),
        }
        orbit = environment["orbit"]
        radius_km = float(body["radius_km"]) + float(orbit["altitude_km"])
        mu_km3_s2 = float(body["mu_km3_s2"])
        period_s = 2.0 * math.pi * math.sqrt(radius_km**3 / mu_km3_s2)
        velocity_km_s = math.sqrt(mu_km3_s2 / radius_km)
        inclination = math.radians(float(orbit["inclination_deg"]))
        initial_state = np.array(
            [
                radius_km,
                0.0,
                0.0,
                0.0,
                velocity_km_s * math.cos(inclination),
                velocity_km_s * math.sin(inclination),
            ],
            dtype=float,
        )
        solution = self.propagate(initial_state, mu_km3_s2, period_s, config)
        final_state = solution.y[:, -1]
        initial_energy = self._specific_energy(initial_state, mu_km3_s2)
        final_energy = self._specific_energy(final_state, mu_km3_s2)
        energy_drift = abs((final_energy - initial_energy) / initial_energy)
        radius_drift_percent = abs(
            np.linalg.norm(final_state[:3]) - radius_km
        ) / radius_km * 100.0
        phase = math.atan2(
            float(np.dot(final_state[:3], initial_state[3:])),
            float(np.dot(final_state[:3], initial_state[:3]) * velocity_km_s),
        )
        phase_error = abs(math.atan2(math.sin(phase), math.cos(phase)))
        period_error_percent = phase_error / (2.0 * math.pi) * 100.0
        checks = [
            self._check(
                "specific_energy_conservation",
                energy_drift <= float(config["maximum_specific_energy_drift"]),
                energy_drift,
                float(config["maximum_specific_energy_drift"]),
                "ratio",
            ),
            self._check(
                "orbital_radius_stability",
                radius_drift_percent <= float(config["maximum_radius_drift_percent"]),
                radius_drift_percent,
                float(config["maximum_radius_drift_percent"]),
                "%",
            ),
            self._check(
                "numerical_period_closure",
                period_error_percent <= float(config["maximum_period_error_percent"]),
                period_error_percent,
                float(config["maximum_period_error_percent"]),
                "%",
            ),
        ]
        failed = [item for item in checks if item["status"] == "fail"]
        return {
            "backend": "scipy_two_body",
            "model": "adaptive DOP853 Cartesian two-body propagation",
            "maturity": "engineering_cross_check",
            "status": "pass" if not failed else "fail",
            "central_body": scenario["central_body"],
            "propagation_duration_s": round(period_s, 6),
            "integration_steps": len(solution.t),
            "specific_energy_drift": float(f"{energy_drift:.12g}"),
            "radius_drift_percent": float(f"{radius_drift_percent:.12g}"),
            "period_error_percent": float(f"{period_error_percent:.12g}"),
            "checks": checks,
            "failed_checks": failed,
            "evidence": {
                "gravitational_parameter_source": "mission body constants",
                "solver": "SciPy solve_ivp DOP853",
                "limitations": "Two-body propagation excludes harmonics, third bodies, drag, SRP, and maneuver execution errors.",
            },
        }

    @classmethod
    def propagate(cls, initial_state, mu_km3_s2, duration_s, config, *, sample_times=None):
        solution = solve_ivp(
            lambda _, state: cls._two_body_derivative(state, mu_km3_s2),
            (0.0, duration_s),
            initial_state,
            method="DOP853",
            rtol=float(config["relative_tolerance"]),
            atol=float(config["absolute_tolerance"]),
            t_eval=sample_times,
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        return solution

    @staticmethod
    def _two_body_derivative(state: np.ndarray, mu_km3_s2: float) -> np.ndarray:
        position = state[:3]
        radius = np.linalg.norm(position)
        acceleration = -mu_km3_s2 * position / radius**3
        return np.concatenate((state[3:], acceleration))

    @staticmethod
    def _specific_energy(state: np.ndarray, mu_km3_s2: float) -> float:
        return float(np.dot(state[3:], state[3:]) / 2.0 - mu_km3_s2 / np.linalg.norm(state[:3]))

    @staticmethod
    def _check(
        check_id: str, passed: bool, actual: float, limit: float, unit: str
    ) -> dict[str, Any]:
        return {
            "check_id": check_id,
            "status": "pass" if passed else "fail",
            "actual": float(f"{actual:.12g}"),
            "limit": limit,
            "unit": unit,
        }


import copy
import math
from typing import Any


STANDARD_GRAVITY_M_S2 = 9.80665


CLASSICAL_PROPELLANT_MODELS: dict[str, dict[str, Any]] = {
    "hydrazine_classical_screening": {
        "propellant": "hydrazine_monopropellant",
        "density_kg_l": 1.004,
        "effective_characteristic_velocity_m_s": 1200.0,
        "specific_heat_ratio": 1.25,
        "chamber_temperature_k": 1150.0,
        "nominal_chamber_pressure_pa": 1_000_000.0,
        "nominal_specific_impulse_range_s": [215.0, 230.0],
        "nozzle_thrust_coefficient_efficiency": 0.97,
        "catalyst_bed_mass_flux_kg_m2_s": 10.0,
        "catalyst_bed_length_to_diameter": 1.8,
        "feed_pressure_drop_pa": 500_000.0,
        "feed_pressure_margin_factor": 1.25,
        "nozzle_half_angle_deg": 15.0,
        "nozzle_wall_thickness_mm": 1.0,
        "chamber_wall_thickness_mm": 2.0,
        "injector_and_plenum_length_mm": 18.0,
        "allowable_hot_structure_temperature_k": 1200.0,
        "hot_structure_material": "nickel_superalloy_hot_thruster_screening",
        "evidence": [
            {
                "title": "Empirical and Computational Performance Prediction for Monopropellant Hydrazine Thruster Employed for Satellite",
                "url": "http://www.nstl.gov.cn/paper_detail.html?id=a60d15bb7c9a0251a926bbfdd8bd7cca",
                "use": "5 N hydrazine thruster and 3.45-24.14 bar inlet-pressure context",
                "source_priority": "P4",
            },
            {
                "title": "Demonstration Testing of a Long-Life 5-Lbf MR-106L Monopropellant Hydrazine Rocket Engine Assembly",
                "url": "http://doi.org/10.2514/6.2005-3954",
                "use": "heritage hydrazine pressure-fed performance context",
                "source_priority": "P4",
            },
            {
                "title": "Propellant Handbook",
                "url": "http://www.researchgate.net/publication/235100611_PROPELLANT_HANDBOOK",
                "use": "classical liquid-propellant property and performance context",
                "source_priority": "P4",
            },
        ],
    }
}


class PropulsionNozzleEvaluator:
    def synchronize(self, mission_config: dict[str, Any]) -> dict[str, Any]:
        synchronized = copy.deepcopy(mission_config)
        propulsion = synchronized.get("budgets", {}).get("propulsion", {})
        total_thrust_n = float(propulsion.get("thrust_n", 0.0))
        thrust_n = float(propulsion.get("unit_thrust_n", total_thrust_n))
        specific_impulse_s = float(propulsion.get("specific_impulse_s", 0.0))
        if thrust_n <= 0.0 or specific_impulse_s <= 0.0:
            return {
                "agent": "PropulsionGeometryAgent",
                "status": "not_applicable",
                "selected_config": synchronized,
                "reason": "positive_thrust_and_specific_impulse_not_defined",
                "failed_checks": [],
            }

        model_id = str(
            propulsion.get("propellant_model", "hydrazine_classical_screening")
        )
        if model_id not in CLASSICAL_PROPELLANT_MODELS:
            return {
                "agent": "PropulsionGeometryAgent",
                "status": "fail",
                "selected_config": synchronized,
                "reason": "unsupported_propellant_model",
                "model_id": model_id,
                "failed_checks": ["supported_propellant_model"],
            }
        model = copy.deepcopy(CLASSICAL_PROPELLANT_MODELS[model_id])
        overrides = propulsion.get("nozzle_design", {})
        model.update(overrides)

        chamber_pressure_pa = float(model["nominal_chamber_pressure_pa"])
        characteristic_velocity_m_s = float(
            model["effective_characteristic_velocity_m_s"]
        )
        gamma = float(model["specific_heat_ratio"])
        nozzle_efficiency = float(model["nozzle_thrust_coefficient_efficiency"])
        mass_flow_kg_s = thrust_n / (specific_impulse_s * STANDARD_GRAVITY_M_S2)
        throat_area_m2 = (
            mass_flow_kg_s * characteristic_velocity_m_s / chamber_pressure_pa
        )
        throat_diameter_mm = 1000.0 * math.sqrt(4.0 * throat_area_m2 / math.pi)
        actual_thrust_coefficient = thrust_n / (
            chamber_pressure_pa * throat_area_m2
        )
        ideal_target_coefficient = actual_thrust_coefficient / nozzle_efficiency
        expansion_ratio, exit_mach, exit_pressure_ratio, ideal_coefficient = (
            self._solve_expansion_ratio(gamma, ideal_target_coefficient)
        )
        exit_diameter_mm = throat_diameter_mm * math.sqrt(expansion_ratio)
        half_angle_rad = math.radians(float(model["nozzle_half_angle_deg"]))
        divergent_length_mm = (
            (exit_diameter_mm - throat_diameter_mm)
            / (2.0 * math.tan(half_angle_rad))
        )

        catalyst_mass_flux = float(model["catalyst_bed_mass_flux_kg_m2_s"])
        catalyst_area_m2 = mass_flow_kg_s / catalyst_mass_flux
        catalyst_bed_diameter_mm = 1000.0 * math.sqrt(
            4.0 * catalyst_area_m2 / math.pi
        )
        catalyst_bed_length_mm = catalyst_bed_diameter_mm * float(
            model["catalyst_bed_length_to_diameter"]
        )
        chamber_wall_mm = float(model["chamber_wall_thickness_mm"])
        chamber_outer_diameter_mm = catalyst_bed_diameter_mm + 2.0 * chamber_wall_mm
        chamber_length_mm = catalyst_bed_length_mm + float(
            model["injector_and_plenum_length_mm"]
        )
        nozzle_wall_mm = float(model["nozzle_wall_thickness_mm"])
        nozzle_exit_outer_diameter_mm = exit_diameter_mm + 2.0 * nozzle_wall_mm
        nozzle_chamber_end_outer_diameter_mm = max(
            chamber_outer_diameter_mm,
            throat_diameter_mm + 2.0 * nozzle_wall_mm,
        )
        flange_diameter_mm = max(30.0, 1.35 * chamber_outer_diameter_mm)
        flange_thickness_mm = max(5.0, 2.5 * chamber_wall_mm)

        minimum_feed_pressure_pa = chamber_pressure_pa + float(
            model["feed_pressure_drop_pa"]
        )
        minimum_tank_regulated_pressure_pa = minimum_feed_pressure_pa * float(
            model["feed_pressure_margin_factor"]
        )
        chamber_temperature_k = float(model["chamber_temperature_k"])
        throat_temperature_k = chamber_temperature_k * 2.0 / (gamma + 1.0)
        exit_temperature_k = chamber_temperature_k / (
            1.0 + 0.5 * (gamma - 1.0) * exit_mach**2
        )
        allowable_temperature_k = float(
            model["allowable_hot_structure_temperature_k"]
        )

        checks = [
            self._check(
                "thruster_mass_flow_closure",
                abs(thrust_n - mass_flow_kg_s * specific_impulse_s * STANDARD_GRAVITY_M_S2)
                <= 1.0e-9,
                abs(thrust_n - mass_flow_kg_s * specific_impulse_s * STANDARD_GRAVITY_M_S2),
                1.0e-9,
                "N",
                "maximum",
            ),
            self._check(
                "thruster_characteristic_velocity_closure",
                abs(chamber_pressure_pa * throat_area_m2 / mass_flow_kg_s - characteristic_velocity_m_s)
                <= 1.0e-6,
                abs(chamber_pressure_pa * throat_area_m2 / mass_flow_kg_s - characteristic_velocity_m_s),
                1.0e-6,
                "m/s",
                "maximum",
            ),
            self._check(
                "thruster_thrust_coefficient_closure",
                abs(nozzle_efficiency * ideal_coefficient - actual_thrust_coefficient)
                <= 1.0e-6,
                abs(nozzle_efficiency * ideal_coefficient - actual_thrust_coefficient),
                1.0e-6,
                "ratio",
                "maximum",
            ),
            self._check(
                "nozzle_expansion_ratio_gate",
                1.0 < expansion_ratio <= 200.0,
                expansion_ratio,
                200.0,
                "ratio",
                "range_1_to_limit",
            ),
            self._check(
                "nozzle_manufacturable_throat_gate",
                throat_diameter_mm >= 0.5,
                throat_diameter_mm,
                0.5,
                "mm",
                "minimum",
            ),
            self._check(
                "propulsion_feed_pressure_gate",
                minimum_tank_regulated_pressure_pa > minimum_feed_pressure_pa > chamber_pressure_pa,
                minimum_tank_regulated_pressure_pa,
                minimum_feed_pressure_pa,
                "Pa",
                "minimum",
            ),
            self._check(
                "nozzle_thermal_screening_gate",
                allowable_temperature_k >= chamber_temperature_k,
                allowable_temperature_k - chamber_temperature_k,
                0.0,
                "K",
                "minimum",
            ),
        ]
        specific_impulse_range = model["nominal_specific_impulse_range_s"]
        checks.append(
            self._check(
                "propellant_specific_impulse_reference_gate",
                float(specific_impulse_range[0]) <= specific_impulse_s <= float(specific_impulse_range[1]),
                specific_impulse_s,
                float(specific_impulse_range[1]),
                "s",
                "reference_range",
            )
        )
        failed = [check for check in checks if check["status"] == "fail"]
        geometry = {
            "status": "pass" if not failed else "fail",
            "model": "compressible_flow_pressure_fed_monopropellant_nozzle",
            "maturity": "physics_closed_preliminary_design",
            "propellant_model": model_id,
            "propellant": model["propellant"],
            "thrust_n": round(thrust_n, 9),
            "installed_total_thrust_n": round(total_thrust_n, 9),
            "thruster_count": int(propulsion.get("thruster_count", 1)),
            "specific_impulse_s": round(specific_impulse_s, 9),
            "mass_flow_kg_s": round(mass_flow_kg_s, 12),
            "chamber_pressure_pa": round(chamber_pressure_pa, 6),
            "minimum_feed_pressure_pa": round(minimum_feed_pressure_pa, 6),
            "minimum_tank_regulated_pressure_pa": round(
                minimum_tank_regulated_pressure_pa, 6
            ),
            "effective_characteristic_velocity_m_s": round(
                characteristic_velocity_m_s, 6
            ),
            "specific_heat_ratio": gamma,
            "chamber_temperature_k": round(chamber_temperature_k, 6),
            "throat_temperature_k": round(throat_temperature_k, 6),
            "exit_temperature_k": round(exit_temperature_k, 6),
            "actual_thrust_coefficient": round(actual_thrust_coefficient, 9),
            "ideal_thrust_coefficient": round(ideal_coefficient, 9),
            "nozzle_efficiency": nozzle_efficiency,
            "expansion_ratio": round(expansion_ratio, 9),
            "exit_mach": round(exit_mach, 9),
            "exit_to_chamber_pressure_ratio": round(exit_pressure_ratio, 12),
            "nozzle_throat_area_mm2": round(throat_area_m2 * 1.0e6, 9),
            "nozzle_throat_diameter_mm": round(throat_diameter_mm, 6),
            "nozzle_exit_diameter_mm": round(exit_diameter_mm, 6),
            "nozzle_exit_outer_diameter_mm": round(
                nozzle_exit_outer_diameter_mm, 6
            ),
            "nozzle_chamber_end_outer_diameter_mm": round(
                nozzle_chamber_end_outer_diameter_mm, 6
            ),
            "nozzle_length_mm": round(divergent_length_mm, 6),
            "nozzle_wall_thickness_mm": nozzle_wall_mm,
            "catalyst_bed_diameter_mm": round(catalyst_bed_diameter_mm, 6),
            "catalyst_bed_length_mm": round(catalyst_bed_length_mm, 6),
            "chamber_diameter_mm": round(chamber_outer_diameter_mm, 6),
            "chamber_length_mm": round(chamber_length_mm, 6),
            "mounting_flange_diameter_mm": round(flange_diameter_mm, 6),
            "mounting_flange_thickness_mm": round(flange_thickness_mm, 6),
            "hot_structure_material": model["hot_structure_material"],
            "checks": checks,
            "failed_checks": failed,
            "evidence": model["evidence"],
            "limitations": [
                "Classical screening properties are not a procurement specification.",
                "Catalyst pellet sizing, injector pressure drop, pulse response, thermal soakback, fatigue, and plume impingement require hot-fire or qualified product data.",
            ],
        }
        assumptions = synchronized.setdefault("platform", {}).setdefault(
            "physical_assumptions", {}
        )
        assumptions["propulsion_geometry"] = copy.deepcopy(geometry)
        assumptions["propellant_density_kg_l"] = float(model["density_kg_l"])
        return {
            "agent": "PropulsionGeometryAgent",
            **geometry,
            "selected_config": synchronized,
        }

    @classmethod
    def _solve_expansion_ratio(
        cls, gamma: float, target_ideal_coefficient: float
    ) -> tuple[float, float, float, float]:
        low = 1.0001
        high = 500.0
        low_values = cls._nozzle_state(gamma, low)
        high_values = cls._nozzle_state(gamma, high)
        if not low_values[2] <= target_ideal_coefficient <= high_values[2]:
            raise ValueError(
                "Requested Isp/c* combination is outside the supported vacuum nozzle range."
            )
        for _ in range(100):
            middle = 0.5 * (low + high)
            values = cls._nozzle_state(gamma, middle)
            if values[2] < target_ideal_coefficient:
                low = middle
            else:
                high = middle
        expansion_ratio = 0.5 * (low + high)
        exit_mach, pressure_ratio, coefficient = cls._nozzle_state(
            gamma, expansion_ratio
        )
        return expansion_ratio, exit_mach, pressure_ratio, coefficient

    @classmethod
    def _nozzle_state(
        cls, gamma: float, expansion_ratio: float
    ) -> tuple[float, float, float]:
        low_mach = 1.0000001
        high_mach = 20.0
        for _ in range(100):
            mach = 0.5 * (low_mach + high_mach)
            area_ratio = cls._area_ratio(gamma, mach)
            if area_ratio < expansion_ratio:
                low_mach = mach
            else:
                high_mach = mach
        exit_mach = 0.5 * (low_mach + high_mach)
        pressure_ratio = (
            1.0 + 0.5 * (gamma - 1.0) * exit_mach**2
        ) ** (-gamma / (gamma - 1.0))
        momentum = math.sqrt(
            2.0
            * gamma**2
            / (gamma - 1.0)
            * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (gamma - 1.0))
            * (1.0 - pressure_ratio ** ((gamma - 1.0) / gamma))
        )
        coefficient = momentum + pressure_ratio * expansion_ratio
        return exit_mach, pressure_ratio, coefficient

    @staticmethod
    def _area_ratio(gamma: float, mach: float) -> float:
        return (
            1.0
            / mach
            * (
                2.0
                / (gamma + 1.0)
                * (1.0 + 0.5 * (gamma - 1.0) * mach**2)
            )
            ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
        )

    @staticmethod
    def _check(
        check_id: str,
        passed: bool,
        actual: float,
        limit: float,
        unit: str,
        criterion: str,
    ) -> dict[str, Any]:
        return {
            "check_id": check_id,
            "status": "pass" if passed else "fail",
            "actual": round(float(actual), 12),
            "limit": round(float(limit), 12),
            "unit": unit,
            "criterion": criterion,
        }

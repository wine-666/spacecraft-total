import math
from typing import Any


STANDARD_GRAVITY_M_S2 = 9.80665


class PropulsionTransientEvaluator:
    def evaluate(self, mission_config: dict[str, Any]) -> dict[str, Any]:
        propulsion = mission_config["budgets"]["propulsion"]
        scenario = mission_config["scenario"]
        dry_mass_kg = float(propulsion["dry_mass_kg"])
        propellant_mass_kg = float(propulsion["propellant_mass_kg"])
        specific_impulse_s = float(propulsion["specific_impulse_s"])
        if dry_mass_kg <= 0 or propellant_mass_kg <= 0 or specific_impulse_s <= 0:
            return {
                "agent": "OrbitPropulsionAgent",
                "status": "fail",
                "failed_checks": ["rocket_equation_domain"],
            }

        wet_mass_kg = dry_mass_kg + propellant_mass_kg
        exhaust_velocity_m_s = specific_impulse_s * STANDARD_GRAVITY_M_S2
        available_delta_v_m_s = exhaust_velocity_m_s * math.log(
            wet_mass_kg / dry_mass_kg
        )
        required_delta_v_m_s = float(
            scenario.get("required_delta_v_m_s", 0.0)
        )
        required_propellant_kg = wet_mass_kg * (
            1.0 - math.exp(-required_delta_v_m_s / exhaust_velocity_m_s)
        )
        propellant_margin_kg = propellant_mass_kg - required_propellant_kg

        thrust_n = propulsion.get("thrust_n")
        if thrust_n is None:
            return {
                "agent": "OrbitPropulsionAgent",
                "model": "rocket_equation_baseline",
                "maturity": "concept_delta_v",
                "scope": scenario.get(
                    "propulsion_scope", "correction_and_maintenance"
                ),
                "status": (
                    "pass"
                    if available_delta_v_m_s >= required_delta_v_m_s
                    else "fail"
                ),
                "transient_applicable": False,
                "transient_status": "pass",
                "available_delta_v_m_s": round(available_delta_v_m_s, 6),
                "required_delta_v_m_s": required_delta_v_m_s,
                "delta_v_margin_m_s": round(
                    available_delta_v_m_s - required_delta_v_m_s, 6
                ),
                "required_propellant_kg": round(required_propellant_kg, 9),
                "propellant_margin_kg": round(propellant_margin_kg, 9),
                "failed_checks": (
                    []
                    if available_delta_v_m_s >= required_delta_v_m_s
                    else ["lifetime_delta_v"]
                ),
            }

        thrust_n = float(thrust_n)
        event_delta_v_m_s = float(propulsion["scheduled_event_delta_v_m_s"])
        maneuver_window_s = float(propulsion["maneuver_window_s"])
        operation_power_w = float(propulsion.get("operation_power_w", 0.0))
        minimum_reserve_kg = float(
            propulsion.get("minimum_propellant_reserve_kg", 0.0)
        )
        if thrust_n <= 0 or event_delta_v_m_s <= 0 or maneuver_window_s <= 0:
            return {
                "agent": "OrbitPropulsionAgent",
                "status": "fail",
                "transient_applicable": True,
                "transient_status": "fail",
                "failed_checks": ["transient_input_domain"],
            }

        mass_flow_kg_s = thrust_n / exhaust_velocity_m_s
        event_propellant_kg = wet_mass_kg * (
            1.0 - math.exp(-event_delta_v_m_s / exhaust_velocity_m_s)
        )
        burn_duration_s = event_propellant_kg / mass_flow_kg_s
        event_impulse_n_s = event_propellant_kg * exhaust_velocity_m_s
        minimum_operational_thrust_n = event_impulse_n_s / maneuver_window_s
        thrust_design_factor = float(propulsion.get("thrust_design_factor", 1.0))
        required_single_failure_thrust_n = (
            minimum_operational_thrust_n * thrust_design_factor
        )
        single_failure_available_thrust_n = propulsion.get(
            "single_failure_available_thrust_n"
        )
        event_electrical_energy_wh = (
            operation_power_w * maneuver_window_s / 3600.0
        )
        event_thermal_energy_j = operation_power_w * maneuver_window_s
        checks = [
            self._check(
                "lifetime_delta_v",
                available_delta_v_m_s >= required_delta_v_m_s,
                available_delta_v_m_s,
                required_delta_v_m_s,
                "m/s",
            ),
            self._check(
                "lifetime_propellant_reserve",
                propellant_margin_kg >= minimum_reserve_kg,
                propellant_margin_kg,
                minimum_reserve_kg,
                "kg",
            ),
            self._check(
                "scheduled_burn_window",
                burn_duration_s <= maneuver_window_s,
                burn_duration_s,
                maneuver_window_s,
                "s",
            ),
            self._check(
                "event_propellant_availability",
                event_propellant_kg <= propellant_mass_kg,
                event_propellant_kg,
                propellant_mass_kg,
                "kg",
            ),
            self._check(
                "propulsion_energy_positive",
                event_electrical_energy_wh > 0,
                event_electrical_energy_wh,
                0.0,
                "Wh",
            ),
        ]
        if single_failure_available_thrust_n is not None:
            checks.append(
                self._check(
                    "single_thruster_failure_burn_window",
                    float(single_failure_available_thrust_n)
                    >= required_single_failure_thrust_n,
                    float(single_failure_available_thrust_n),
                    required_single_failure_thrust_n,
                    "N",
                )
            )
        failed = [item for item in checks if item["status"] == "fail"]
        return {
            "agent": "OrbitPropulsionAgent",
            "model": "rocket_equation_mass_flow_and_maneuver_transient",
            "maturity": "engineering_estimate",
            "status": "pass" if not failed else "fail",
            "transient_applicable": True,
            "transient_status": "pass" if not failed else "fail",
            "scope": scenario.get(
                "propulsion_scope", "correction_and_maintenance"
            ),
            "wet_mass_kg": round(wet_mass_kg, 9),
            "dry_mass_kg": round(dry_mass_kg, 9),
            "specific_impulse_s": specific_impulse_s,
            "exhaust_velocity_m_s": round(exhaust_velocity_m_s, 9),
            "thrust_n": thrust_n,
            "mass_flow_kg_s": round(mass_flow_kg_s, 12),
            "minimum_operational_thrust_n": round(
                minimum_operational_thrust_n, 9
            ),
            "required_single_failure_thrust_n": round(
                required_single_failure_thrust_n, 9
            ),
            "single_failure_available_thrust_n": (
                round(float(single_failure_available_thrust_n), 9)
                if single_failure_available_thrust_n is not None
                else None
            ),
            "available_delta_v_m_s": round(available_delta_v_m_s, 6),
            "required_delta_v_m_s": required_delta_v_m_s,
            "delta_v_margin_m_s": round(
                available_delta_v_m_s - required_delta_v_m_s, 6
            ),
            "required_propellant_kg": round(required_propellant_kg, 9),
            "propellant_margin_kg": round(propellant_margin_kg, 9),
            "minimum_propellant_reserve_kg": minimum_reserve_kg,
            "scheduled_event": {
                "delta_v_m_s": event_delta_v_m_s,
                "maneuver_window_s": maneuver_window_s,
                "burn_duration_s": round(burn_duration_s, 6),
                "window_margin_s": round(
                    maneuver_window_s - burn_duration_s, 6
                ),
                "propellant_consumed_kg": round(event_propellant_kg, 9),
                "impulse_n_s": round(event_impulse_n_s, 6),
                "operation_power_w": operation_power_w,
                "electrical_energy_wh": round(
                    event_electrical_energy_wh, 9
                ),
                "thermal_energy_j": round(event_thermal_energy_j, 6),
            },
            "checks": checks,
            "failed_checks": failed,
            "limitations": (
                "Steady thrust and specific impulse are assumed; valve transients, "
                "feed pressure decay, slosh, plume impingement, minimum impulse bit, "
                "and thrust-vector error require detailed propulsion analysis."
            ),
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

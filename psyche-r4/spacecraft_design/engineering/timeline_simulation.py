from typing import Any

from spacecraft_design.engineering.operations_schedule import OpportunityWindowScheduler
from spacecraft_design.engineering.orbit_environment import AnalyticalOrbitEnvironment


LOAD_KEYS = {
    "payload": "payload_power_w",
    "bus": "bus_power_w",
    "telecom": "telecom_power_w",
    "adcs": "adcs_power_w",
    "thermal": "thermal_power_w",
    "propulsion": "propulsion_power_w",
}


class MissionTimelineSimulator:
    def simulate(
        self,
        mission_config: dict[str, Any],
        additional_load_profile_w: list[float] | None = None,
        stable_imaging_fraction_by_start_min: dict[str, float] | None = None,
        generation_profile_w: list[float] | None = None,
    ) -> dict[str, Any]:
        operations = mission_config["operations"]
        assumptions = operations["assumptions"]
        power = mission_config["budgets"]["power"]
        step_min = int(assumptions["time_step_min"])
        duration_min = int(float(assumptions["simulation_duration_hours"]) * 60)
        orbit_period_min = int(assumptions["orbit_period_min"])
        battery_capacity_wh = float(power["battery_capacity_wh"])
        battery_energy_wh = battery_capacity_wh * float(
            assumptions["initial_battery_soc_percent"]
        ) / 100.0
        storage_gb = float(assumptions["initial_storage_gb"])
        storage_capacity_gb = float(assumptions["storage_capacity_gb"])
        minimum_energy_wh = battery_energy_wh
        maximum_storage_gb = storage_gb
        generated_gb = 0.0
        generated_by_payload_gb: dict[str, float] = {}
        downlinked_gb = 0.0
        curtailed_generation_wh = 0.0
        unmet_load_wh = 0.0
        overflow_gb = 0.0
        solar_energy_wh = 0.0
        load_energy_wh = 0.0
        additional_load_energy_wh = 0.0
        served_load_wh = 0.0
        battery_charge_input_wh = 0.0
        battery_charge_stored_wh = 0.0
        battery_discharge_draw_wh = 0.0
        battery_discharge_delivered_wh = 0.0
        curtailed_bus_energy_wh = 0.0
        initial_battery_energy_wh = battery_energy_wh
        mode_minutes: dict[str, int] = {}
        trace = []
        environment_result = self._resolve_environment(mission_config)
        environment_state = environment_result or {
            "model": "legacy_assumption",
            "maturity": "concept_assumption",
            "computed_orbit_period_min": orbit_period_min,
            "configured_orbit_period_min": orbit_period_min,
            "period_error_percent": 0.0,
            "period_error_abs_percent": 0.0,
            "window_sets": {},
            "eclipse_windows": [],
        }
        schedule_result = self._resolve_schedule(operations, environment_result)
        timeline = schedule_result["timeline"]

        expected_steps = len(range(0, duration_min, step_min))
        if additional_load_profile_w is not None and len(additional_load_profile_w) != expected_steps:
            raise ValueError("Additional load profile length does not match mission timeline")
        if generation_profile_w is not None and len(generation_profile_w) != expected_steps:
            raise ValueError("Generation profile length does not match mission timeline")

        for step_index, elapsed_min in enumerate(range(0, duration_min, step_min)):
            orbit_min = elapsed_min % orbit_period_min
            mode_config = self._mode_at(timeline, orbit_min)
            mode = mode_config["mode"]
            mode_minutes[mode] = mode_minutes.get(mode, 0) + step_min
            load_w = sum(
                float(power[LOAD_KEYS[load]])
                for load in mode_config.get("active_loads", [])
                if load in LOAD_KEYS
            )
            payload_mode_power_w = float(
                mode_config.get("payload_power_w", 0.0)
            )
            load_w += payload_mode_power_w
            additional_load_w = (
                float(additional_load_profile_w[step_index])
                if additional_load_profile_w is not None
                else 0.0
            )
            load_w += additional_load_w
            in_eclipse = self._in_eclipse(orbit_min, assumptions, environment_result)
            generation_w = (
                float(generation_profile_w[step_index])
                if generation_profile_w is not None
                else (
                    0.0
                    if in_eclipse
                    else float(power["solar_array_power_w"])
                    * float(assumptions["solar_generation_efficiency"])
                )
            )
            step_hours = step_min / 60.0
            solar_energy_wh += generation_w * step_hours
            load_step_wh = load_w * step_hours
            load_energy_wh += load_step_wh
            additional_load_energy_wh += additional_load_w * step_hours
            net_energy_wh = (generation_w - load_w) * step_hours
            if net_energy_wh >= 0:
                stored_wh = net_energy_wh * float(
                    assumptions["battery_charge_efficiency"]
                )
                available_capacity = battery_capacity_wh - battery_energy_wh
                accepted_wh = min(stored_wh, available_capacity)
                battery_energy_wh += accepted_wh
                curtailed_generation_wh += max(0.0, stored_wh - accepted_wh)
                charge_input_wh = accepted_wh / float(
                    assumptions["battery_charge_efficiency"]
                )
                battery_charge_input_wh += charge_input_wh
                battery_charge_stored_wh += accepted_wh
                curtailed_bus_energy_wh += max(0.0, net_energy_wh - charge_input_wh)
                served_load_wh += load_step_wh
            else:
                required_wh = -net_energy_wh / float(
                    assumptions["battery_discharge_efficiency"]
                )
                delivered_wh = min(required_wh, battery_energy_wh)
                battery_energy_wh -= delivered_wh
                unmet_load_wh += max(0.0, required_wh - delivered_wh)
                delivered_bus_wh = delivered_wh * float(
                    assumptions["battery_discharge_efficiency"]
                )
                battery_discharge_draw_wh += delivered_wh
                battery_discharge_delivered_wh += delivered_bus_wh
                served_load_wh += min(load_step_wh, generation_w * step_hours + delivered_bus_wh)

            generated_step_gb = 0.0
            downlinked_step_gb = 0.0
            payload_data_rate_mbps = mode_config.get(
                "generated_data_rate_mbps"
            )
            if payload_data_rate_mbps is not None or mode == "payload_imaging":
                stable_fraction = float(
                    (stable_imaging_fraction_by_start_min or {}).get(
                        str(mode_config["start_min"]), 1.0
                    )
                )
                generated_step_gb = (
                    float(
                        payload_data_rate_mbps
                        if payload_data_rate_mbps is not None
                        else assumptions["payload_compressed_data_rate_mbps"]
                    )
                    * step_min
                    * 60.0
                    / 8.0
                    / 1000.0
                    * stable_fraction
                )
                storage_gb += generated_step_gb
                generated_gb += generated_step_gb
                payload_models = mode_config.get(
                    "payload_models", ["legacy_primary_payload"]
                )
                mode_rate = max(
                    float(payload_data_rate_mbps or 0.0), 1.0e-12
                )
                resolved_modes = operations.get("payload_mode_matrix", {}).get(
                    "resolved_modes", {}
                )
                for payload_model in payload_models:
                    model_rate = float(
                        resolved_modes.get(mode, {}).get(
                            "generated_data_rate_mbps", mode_rate
                        )
                    )
                    if len(payload_models) > 1:
                        individual_mode = next(
                            (
                                item
                                for item in resolved_modes.values()
                                if item.get("payload_models") == [payload_model]
                            ),
                            {},
                        )
                        model_rate = float(
                            individual_mode.get(
                                "generated_data_rate_mbps", model_rate
                            )
                        )
                    share = model_rate / mode_rate
                    generated_by_payload_gb[payload_model] = (
                        generated_by_payload_gb.get(payload_model, 0.0)
                        + generated_step_gb * share
                    )
            if mode == "high_gain_downlink":
                possible_gb = (
                    float(assumptions["downlink_effective_rate_mbps"])
                    * float(assumptions["protocol_efficiency"])
                    * step_min
                    * 60.0
                    / 8.0
                    / 1000.0
                )
                downlinked_step_gb = min(possible_gb, storage_gb)
                storage_gb -= downlinked_step_gb
                downlinked_gb += downlinked_step_gb
            if storage_gb > storage_capacity_gb:
                overflow_gb += storage_gb - storage_capacity_gb
                storage_gb = storage_capacity_gb

            minimum_energy_wh = min(minimum_energy_wh, battery_energy_wh)
            maximum_storage_gb = max(maximum_storage_gb, storage_gb)
            if elapsed_min % orbit_period_min == 0 or mode_config["start_min"] == orbit_min:
                trace.append(
                    {
                        "elapsed_min": elapsed_min,
                        "orbit_min": orbit_min,
                        "mode": mode,
                        "in_eclipse": in_eclipse,
                        "load_w": round(load_w, 3),
                        "additional_load_w": round(additional_load_w, 3),
                        "payload_mode_power_w": round(
                            payload_mode_power_w, 3
                        ),
                        "generation_w": round(generation_w, 3),
                        "battery_soc_percent": round(
                            battery_energy_wh / battery_capacity_wh * 100.0, 3
                        ),
                        "storage_gb": round(storage_gb, 6),
                        "generated_step_gb": round(generated_step_gb, 6),
                        "downlinked_step_gb": round(downlinked_step_gb, 6),
                        "payload_models": list(
                            mode_config.get("payload_models", [])
                        ),
                    }
                )

        minimum_soc_percent = minimum_energy_wh / battery_capacity_wh * 100.0
        storage_margin_gb = storage_capacity_gb - maximum_storage_gb
        data_balance_gb = downlinked_gb - generated_gb
        return {
            "simulation_duration_hours": float(assumptions["simulation_duration_hours"]),
            "time_step_min": step_min,
            "mode_minutes": mode_minutes,
            "minimum_battery_soc_percent": round(minimum_soc_percent, 3),
            "required_minimum_soc_percent": float(
                assumptions["minimum_battery_soc_percent"]
            ),
            "battery_soc_margin_percent": round(
                minimum_soc_percent
                - float(assumptions["minimum_battery_soc_percent"]),
                3,
            ),
            "ending_battery_soc_percent": round(
                battery_energy_wh / battery_capacity_wh * 100.0, 3
            ),
            "curtailed_generation_wh": round(curtailed_generation_wh, 3),
            "unmet_load_wh": round(unmet_load_wh, 6),
            "additional_load_energy_wh": round(additional_load_energy_wh, 9),
            "attitude_stable_imaging_coupled": stable_imaging_fraction_by_start_min is not None,
            "attitude_solar_generation_coupled": generation_profile_w is not None,
            "energy_accounting": {
                "initial_battery_energy_wh": round(initial_battery_energy_wh, 9),
                "ending_battery_energy_wh": round(battery_energy_wh, 9),
                "solar_energy_wh": round(solar_energy_wh, 9),
                "load_energy_wh": round(load_energy_wh, 9),
                "served_load_wh": round(served_load_wh, 9),
                "battery_charge_input_wh": round(battery_charge_input_wh, 9),
                "battery_charge_stored_wh": round(battery_charge_stored_wh, 9),
                "battery_discharge_draw_wh": round(battery_discharge_draw_wh, 9),
                "battery_discharge_delivered_wh": round(battery_discharge_delivered_wh, 9),
                "curtailed_bus_energy_wh": round(curtailed_bus_energy_wh, 9),
            },
            "generated_data_gb": round(generated_gb, 6),
            "generated_data_by_payload_gb": {
                model: round(value, 6)
                for model, value in generated_by_payload_gb.items()
            },
            "downlinked_data_gb": round(downlinked_gb, 6),
            "ending_storage_gb": round(storage_gb, 6),
            "maximum_storage_gb": round(maximum_storage_gb, 6),
            "storage_capacity_gb": storage_capacity_gb,
            "storage_margin_gb": round(storage_margin_gb, 6),
            "data_balance_gb": round(data_balance_gb, 6),
            "data_backlog_growth_gb": round(max(0.0, storage_gb - float(assumptions["initial_storage_gb"])), 6),
            "overflow_gb": round(overflow_gb, 6),
            "schedule_strategy": schedule_result["strategy"],
            "schedule_decisions": schedule_result["decisions"],
            "unscheduled_opportunities": schedule_result["unscheduled_count"],
            "resolved_timeline": timeline,
            "environment": environment_state,
            "trace": trace,
        }

    @staticmethod
    def _resolve_schedule(
        operations: dict[str, Any], environment: dict[str, Any] | None
    ) -> dict[str, Any]:
        if operations.get("schedule", {}).get("strategy") == "environment_windows":
            if environment is None:
                raise ValueError("environment_windows requires an environment model")
            result = OpportunityWindowScheduler().build(
                operations, environment["opportunities"]
            )
            result["strategy"] = "environment_windows"
            return result
        if operations.get("schedule", {}).get("strategy") == "opportunity_windows":
            return OpportunityWindowScheduler().build(operations)
        return {
            "strategy": "fixed_timeline",
            "timeline": operations["mode_timeline"],
            "decisions": [],
            "unscheduled_count": 0,
        }

    @staticmethod
    def _resolve_environment(
        mission_config: dict[str, Any]
    ) -> dict[str, Any] | None:
        operations = mission_config["operations"]
        if operations.get("environment", {}).get("model") == "analytical_circular":
            return AnalyticalOrbitEnvironment().generate(mission_config)
        return None

    @staticmethod
    def _mode_at(timeline: list[dict[str, Any]], orbit_min: int) -> dict[str, Any]:
        for mode in timeline:
            start = int(mode["start_min"])
            end = start + int(mode["duration_min"])
            if start <= orbit_min < end:
                return mode
        raise ValueError(f"No operation mode covers orbit minute {orbit_min}")

    @staticmethod
    def _in_eclipse(
        orbit_min: int,
        assumptions: dict[str, Any],
        environment: dict[str, Any] | None = None,
    ) -> bool:
        if environment is not None:
            return bool(environment["eclipse_mask"][orbit_min])
        start = int(assumptions["eclipse_start_min"])
        duration = int(assumptions["eclipse_duration_min"])
        period = int(assumptions["orbit_period_min"])
        end = (start + duration) % period
        if duration >= period:
            return True
        if start + duration <= period:
            return start <= orbit_min < start + duration
        return orbit_min >= start or orbit_min < end

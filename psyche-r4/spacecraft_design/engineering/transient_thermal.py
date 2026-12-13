import math
from typing import Any

from spacecraft_design.engineering.timeline_simulation import LOAD_KEYS, MissionTimelineSimulator


STEFAN_BOLTZMANN = 5.670374419e-8
SPACE_TEMPERATURE_K = 3.0


class MultiNodeThermalEvaluator:
    NODE_NAMES = ("bus", "payload", "battery", "avionics", "radiator", "solar_array")

    def evaluate(self, mission_config: dict[str, Any]) -> dict[str, Any]:
        thermal = mission_config["budgets"]["thermal"]
        operations = mission_config["operations"]
        assumptions = operations["assumptions"]
        power = mission_config["budgets"]["power"]
        simulator = MissionTimelineSimulator()
        environment = simulator._resolve_environment(mission_config)
        timeline = simulator._resolve_schedule(operations, environment)["timeline"]
        step_min = int(assumptions["time_step_min"])
        duration_min = int(float(assumptions["simulation_duration_hours"]) * 60)
        orbit_period_min = int(assumptions["orbit_period_min"])
        nodes = self._build_nodes(mission_config)
        conductance = self._build_conductance(thermal)
        temperatures_k = {
            name: float(node["initial_temperature_c"]) + 273.15
            for name, node in nodes.items()
        }
        minimum_c = {name: temperatures_k[name] - 273.15 for name in nodes}
        maximum_c = dict(minimum_c)
        heater_profile_w: list[float] = []
        heater_energy_wh = 0.0
        incoming_energy_j = 0.0
        radiated_energy_j = 0.0
        initial_stored_energy_j = self._stored_energy(temperatures_k, nodes)
        trace: list[dict[str, Any]] = []
        previous_mode = None
        substep_seconds = min(10.0, step_min * 60.0)

        for elapsed_min in range(0, duration_min, step_min):
            orbit_min = elapsed_min % orbit_period_min
            mode_config = simulator._mode_at(timeline, orbit_min)
            mode = mode_config["mode"]
            in_eclipse = simulator._in_eclipse(orbit_min, assumptions, environment)
            heater_allocation_w = self._heater_allocation(temperatures_k, nodes, thermal)
            heater_w = sum(heater_allocation_w.values())
            heater_profile_w.append(heater_w)
            heater_energy_wh += heater_w * step_min / 60.0
            electrical_heat = self._electrical_heat(power, mode_config)
            step_seconds = step_min * 60.0
            substeps = max(1, math.ceil(step_seconds / substep_seconds))
            actual_substep_seconds = step_seconds / substeps
            for _ in range(substeps):
                net_w, input_w, radiation_w = self._heat_rates(
                    temperatures_k,
                    nodes,
                    conductance,
                    electrical_heat,
                    heater_allocation_w,
                    thermal,
                    in_eclipse,
                )
                temperatures_k = {
                    name: temperatures_k[name]
                    + net_w[name] * actual_substep_seconds
                    / float(nodes[name]["thermal_capacity_j_k"])
                    for name in nodes
                }
                incoming_energy_j += input_w * actual_substep_seconds
                radiated_energy_j += radiation_w * actual_substep_seconds
            for name, temperature_k in temperatures_k.items():
                temperature_c = temperature_k - 273.15
                minimum_c[name] = min(minimum_c[name], temperature_c)
                maximum_c[name] = max(maximum_c[name], temperature_c)
            if previous_mode != mode or elapsed_min % orbit_period_min == 0:
                trace.append(
                    {
                        "elapsed_min": elapsed_min,
                        "mode": mode,
                        "in_eclipse": in_eclipse,
                        "heater_power_w": round(heater_w, 6),
                        "temperatures_c": {
                            name: round(value - 273.15, 4)
                            for name, value in temperatures_k.items()
                        },
                    }
                )
            previous_mode = mode

        final_stored_energy_j = self._stored_energy(temperatures_k, nodes)
        conservation_residual_j = (
            final_stored_energy_j
            - initial_stored_energy_j
            - incoming_energy_j
            + radiated_energy_j
        )
        critical_names = tuple(
            name for name, node in nodes.items() if bool(node.get("critical", True))
        )
        violations = []
        for name in critical_names:
            node = nodes[name]
            if minimum_c[name] < float(node["minimum_temperature_c"]):
                violations.append(f"{name}:minimum")
            if maximum_c[name] > float(node["maximum_temperature_c"]):
                violations.append(f"{name}:maximum")
        residual_limit_j = max(1e-3, incoming_energy_j * 1e-9)
        finite = all(
            math.isfinite(value)
            for values in (minimum_c, maximum_c)
            for value in values.values()
        )
        status = "pass" if finite and not violations and abs(conservation_residual_j) <= residual_limit_j else "fail"
        peak_heater_w = max(heater_profile_w, default=0.0)
        hot_case_temp_c = max(maximum_c[name] for name in critical_names)
        cold_case_temp_c = min(minimum_c[name] for name in critical_names)
        return {
            "agent": "ThermalAgent",
            "model": "six_node_transient_lumped_parameter",
            "maturity": "engineering_estimate",
            "status": status,
            "critical_nodes": list(critical_names),
            "node_minimum_temperatures_c": {name: round(value, 4) for name, value in minimum_c.items()},
            "node_maximum_temperatures_c": {name: round(value, 4) for name, value in maximum_c.items()},
            "node_final_temperatures_c": {
                name: round(value - 273.15, 4) for name, value in temperatures_k.items()
            },
            "temperature_violations": violations,
            "hot_case_temp_c": round(hot_case_temp_c, 4),
            "cold_case_temp_c": round(cold_case_temp_c, 4),
            "hot_margin_c": round(float(thermal["max_operating_temp_c"]) - hot_case_temp_c, 4),
            "cold_margin_c": round(cold_case_temp_c - float(thermal["min_operating_temp_c"]), 4),
            "heater_energy_wh": round(heater_energy_wh, 9),
            "peak_heater_power_w": round(peak_heater_w, 6),
            "heater_duty_cycle": round(
                sum(1 for value in heater_profile_w if value > 0.0) / max(1, len(heater_profile_w)), 6
            ),
            "heater_load_profile_w": heater_profile_w,
            "thermal_energy_accounting": {
                "initial_stored_energy_j": round(initial_stored_energy_j, 6),
                "final_stored_energy_j": round(final_stored_energy_j, 6),
                "incoming_energy_j": round(incoming_energy_j, 6),
                "radiated_energy_j": round(radiated_energy_j, 6),
                "conservation_residual_j": round(conservation_residual_j, 9),
                "residual_limit_j": residual_limit_j,
            },
            "conductance_network_w_k": {
                f"{first}_{second}": round(value, 9)
                for (first, second), value in conductance.items()
            },
            "tool_result": "Multi-node transient thermal integration completed.",
            "trace": trace,
        }

    def _build_nodes(self, mission_config: dict[str, Any]) -> dict[str, dict[str, Any]]:
        thermal = mission_config["budgets"]["thermal"]
        total_mass = sum(float(value) for value in mission_config["budgets"]["mass"]["subsystems_kg"].values())
        total_capacity = max(8000.0, total_mass * 850.0)
        area = float(thermal["radiating_area_m2"])
        defaults = {
            "bus": (0.24, 0.18, True),
            "payload": (0.18, 0.12, True),
            "battery": (0.20, 0.08, True),
            "avionics": (0.16, 0.10, True),
            "radiator": (0.08, 0.42, False),
            "solar_array": (0.14, 0.10, False),
        }
        configured = thermal.get("transient_nodes", {})
        nodes = {}
        for name, (capacity_fraction, area_fraction, critical) in defaults.items():
            override = configured.get(name, {})
            nodes[name] = {
                "thermal_capacity_j_k": float(override.get("thermal_capacity_j_k", total_capacity * capacity_fraction)),
                "initial_temperature_c": float(override.get("initial_temperature_c", 20.0)),
                "minimum_temperature_c": float(override.get("minimum_temperature_c", thermal["min_operating_temp_c"] if critical else -100.0)),
                "maximum_temperature_c": float(override.get("maximum_temperature_c", thermal["max_operating_temp_c"] if critical else 120.0)),
                "radiating_area_m2": float(override.get("radiating_area_m2", area * area_fraction)),
                "absorptivity": float(override.get("absorptivity", thermal["absorptivity"])),
                "emissivity": float(override.get("emissivity", thermal["emissivity"])),
                "critical": bool(override.get("critical", critical)),
            }
        return nodes

    @staticmethod
    def _build_conductance(thermal: dict[str, Any]) -> dict[tuple[str, str], float]:
        configured = thermal.get("thermal_conductance_w_k", {})
        product_contacts = thermal.get("product_contact_conductance_w_k", {})
        defaults = {
            "bus_payload": 0.8,
            "bus_battery": 1.2,
            "bus_avionics": 1.5,
            "bus_radiator": 1.8,
            "bus_solar_array": 0.25,
        }
        edges = {}
        for key, default in defaults.items():
            first, second = key.split("_", 1)
            edges[(first, second)] = (
                float(configured.get(key, default))
                + MultiNodeThermalEvaluator._contact_conductance(
                    product_contacts, first, second
                )
            )
        return edges

    @staticmethod
    def _contact_conductance(
        contacts: dict[str, Any], first: str, second: str
    ) -> float:
        direct = float(contacts.get(f"{first}_{second}", 0.0))
        reverse = float(contacts.get(f"{second}_{first}", 0.0))
        return direct + reverse

    @staticmethod
    def _electrical_heat(power: dict[str, Any], mode_config: dict[str, Any]) -> dict[str, float]:
        heat = {name: 0.0 for name in MultiNodeThermalEvaluator.NODE_NAMES}
        allocation = {
            "payload": "payload",
            "bus": "bus",
            "telecom": "avionics",
            "adcs": "avionics",
            "thermal": "bus",
            "propulsion": "bus",
        }
        for load in mode_config.get("active_loads", []):
            if load in LOAD_KEYS:
                heat[allocation[load]] += float(power[LOAD_KEYS[load]])
        heat["payload"] += float(mode_config.get("payload_heat_w", 0.0))
        return heat

    @staticmethod
    def _heater_allocation(
        temperatures_k: dict[str, float],
        nodes: dict[str, dict[str, Any]],
        thermal: dict[str, Any],
    ) -> dict[str, float]:
        turn_on_c = float(thermal.get("heater_turn_on_temp_c", thermal["min_operating_temp_c"] + 5.0))
        demand = {
            name: max(0.0, turn_on_c - (temperatures_k[name] - 273.15))
            for name, node in nodes.items()
            if bool(node.get("critical", True))
        }
        total_demand = sum(demand.values())
        if total_demand <= 0.0:
            return {name: 0.0 for name in nodes}
        available_w = float(thermal["heater_peak_power_w"])
        return {
            name: available_w * demand.get(name, 0.0) / total_demand
            for name in nodes
        }

    @staticmethod
    def _heat_rates(
        temperatures_k: dict[str, float],
        nodes: dict[str, dict[str, Any]],
        conductance: dict[tuple[str, str], float],
        electrical_heat: dict[str, float],
        heater_allocation_w: dict[str, float],
        thermal: dict[str, Any],
        in_eclipse: bool,
    ) -> tuple[dict[str, float], float, float]:
        rates = dict(electrical_heat)
        for name, heater_w in heater_allocation_w.items():
            rates[name] += heater_w
        for (first, second), value in conductance.items():
            flow_w = value * (temperatures_k[second] - temperatures_k[first])
            rates[first] += flow_w
            rates[second] -= flow_w
        solar_input_w = 0.0
        if not in_eclipse:
            total_solar = float(thermal["sun_flux_w_m2"]) * float(thermal["projected_sun_area_m2"])
            for name, fraction in {"solar_array": 0.65, "bus": 0.25, "payload": 0.10}.items():
                absorbed = total_solar * fraction * float(nodes[name]["absorptivity"])
                rates[name] += absorbed
                solar_input_w += absorbed
        radiation_w = 0.0
        for name, node in nodes.items():
            radiated = float(node["emissivity"]) * STEFAN_BOLTZMANN * float(node["radiating_area_m2"]) * (
                temperatures_k[name] ** 4 - SPACE_TEMPERATURE_K ** 4
            )
            rates[name] -= radiated
            radiation_w += radiated
        input_w = sum(electrical_heat.values()) + sum(heater_allocation_w.values()) + solar_input_w
        return rates, input_w, radiation_w

    @staticmethod
    def _stored_energy(temperatures_k: dict[str, float], nodes: dict[str, dict[str, Any]]) -> float:
        return sum(
            float(nodes[name]["thermal_capacity_j_k"]) * temperatures_k[name]
            for name in nodes
        )

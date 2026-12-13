"""Batch energy and local approach abort screening for an attached platform."""

import math
from scipy.integrate import solve_ivp

from spacecraft_design.engineering.propulsion_transient import STANDARD_GRAVITY_M_S2


def attached_operations(data, power, mass_stages):
    integration = data["overall_integration"]
    operations = integration["attached_operations"]
    sample = data["sampling_interface"]
    target = data["sample_return"]["sample_kg"]
    retention = operations["transfer_retention"]
    if not 0 < retention <= 1 or target <= 0 or sample["sample_nominal_kg"] <= 0:
        raise ValueError("Batch sample inputs require positive masses and retention in (0, 1].")
    net_per_cycle = sample["sample_nominal_kg"] * retention
    count = math.ceil(target / net_per_cycle)
    platform = data["platform"]
    modes = power["modes"]
    sampling = modes["attached_sampling"]
    recharge = modes["downlink_recharge"]["adverse_average_margin_w"] * platform["battery_charge_efficiency"]
    usable = power["battery_usable_wh"]
    transfer_hours = operations["transfer_duration_h"]
    active_hours = sample["cycle_duration_h"] + transfer_hours
    shadow_hours = data["modes"]["safe_shadow"]["duration_h"]
    shadow_energy = modes["safe_shadow"]["average_load_w"] * shadow_hours / platform["battery_discharge_efficiency"]
    cycle_energy = sampling["average_load_w"] * sample["cycle_duration_h"] + operations["transfer_total_load_w"] * transfer_hours
    cases = {}
    for name, generation in (
        ("adverse_sunlight", sampling["adverse_generation_w"]),
        ("sampling_in_shadow", 0),
    ):
        sampling_deficit = max(0, sampling["average_load_w"] - generation) * sample["cycle_duration_h"]
        transfer_deficit = max(0, operations["transfer_total_load_w"] - generation) * transfer_hours
        depleted = (sampling_deficit + transfer_deficit) / platform["battery_discharge_efficiency"]
        recharge_hours = depleted / recharge if recharge > 0 else None
        # Each cycle starts from full charge. The final shadow event has no intermediate recharge.
        cases[name] = {
            "generation_w": generation,
            "peak_battery_bus_output_w": max(0, sampling["peak_load_w"] - generation,
                                             operations["transfer_total_load_w"] - generation),
            "battery_depletion_per_cycle_wh": depleted,
            "recharge_after_each_cycle_h": recharge_hours,
            "elapsed_to_final_load_h": count * active_hours + (count - 1) * recharge_hours
            if recharge_hours is not None else None,
            "battery_margin_after_final_cycle_and_shadow_wh": usable - depleted - shadow_energy,
        }
    return {
        "target_kg": target, "retained_per_cycle_kg": net_per_cycle,
        "cycles": count, "net_collected_before_loading_cap_kg": count * net_per_cycle,
        "active_operating_time_h": count * active_hours,
        "total_bus_energy_wh": count * cycle_energy,
        "cases": cases,
        "approach_abort": approach_abort(
            operations["abort"], mass_stages["after_cruise"],
            max(case["effective_gravity_m_s2"] for case in integration["contact_screening"]["cases"].values()),
        ),
    }


def approach_abort(spec, mass_stage, gravity):
    """Vertical stop and accelerate-away maneuver with constant initial mass."""
    mass = mass_stage["mass_kg"]
    delay = spec["response_delay_s"]
    initial_speed = spec["descent_speed_at_command_m_s"]
    acceleration = spec["outward_net_acceleration_m_s2"]
    speed_at_ignition = initial_speed + gravity * delay
    delay_distance = initial_speed * delay + gravity * delay**2 / 2
    stop_distance = delay_distance + speed_at_ignition**2 / (2 * acceleration)
    stop_height = spec["height_at_command_m"] - stop_distance
    thrust = mass * (gravity + acceleration)
    burn_time = (speed_at_ignition + spec["retreat_speed_m_s"]) / acceleration
    propellant = thrust * burn_time / (STANDARD_GRAVITY_M_S2 * spec["specific_impulse_s"])
    result = {
        "gravity_m_s2": gravity, "mass_kg": mass, "required_net_outward_thrust_n": thrust,
        "stopping_distance_including_delay_m": stop_distance, "minimum_clearance_m": stop_height,
        "burn_time_s": burn_time, "propellant_kg": propellant,
        "near_surface_allocation_kg": mass_stage["near_surface_propellant_kg"],
        "ground_clearance_status": "positive" if stop_height > 0 else "surface_intercept",
    }
    result["allocation_check"] = check_abort_allocation(
        spec, mass, gravity, spec["height_at_command_m"] - delay_distance, speed_at_ignition, thrust
    )
    return result


def check_abort_allocation(spec, mass, gravity, height, descent_speed, required_thrust):
    if "available_thruster_count" not in spec:
        return None
    count = spec["available_thruster_count"]
    unit = spec["unit_thrust_allocation_n"]
    angle = spec["thrust_axis_offset_deg"]
    if count < 1 or unit <= 0 or not 0 <= angle < 90:
        raise ValueError("Invalid near-surface thrust allocation.")
    projected_unit = unit * math.cos(math.radians(angle))
    projected = count * projected_unit
    result = {
        "projected_thrust_n": projected,
        "margin_n": projected - required_thrust,
        "one_unit_out_projected_thrust_n": (count - 1) * projected_unit,
        "one_unit_out_meets_thrust_requirement": (count - 1) * projected_unit >= required_thrust,
        "status": "meets_thrust_allocation" if projected >= required_thrust else "below_thrust_allocation",
    }
    if projected < required_thrust:
        return result
    mass_flow = count * unit / (STANDARD_GRAVITY_M_S2 * spec["specific_impulse_s"])

    def derivative(_, state):
        return state[1], projected / state[2] - gravity, -mass_flow

    def stop(_, state):
        return state[1]

    def retreat(_, state):
        return state[1] - spec["retreat_speed_m_s"]

    retreat.terminal = True
    lower_acceleration = projected / mass - gravity
    duration = (descent_speed + spec["retreat_speed_m_s"]) / lower_acceleration
    solution = solve_ivp(
        derivative, (0, duration * 1.01), (height, -descent_speed, mass),
        events=(stop, retreat), rtol=1e-9, atol=1e-11,
    )
    if not solution.success or not len(solution.y_events[0]) or not len(solution.y_events[1]):
        raise RuntimeError("Near-surface abort propagation did not reach the screening events.")
    result.update({
        "simulated_minimum_clearance_m": float(solution.y_events[0][0, 0]),
        "simulated_burn_time_s": float(solution.t_events[1][0]),
        "simulated_propellant_kg": float(mass - solution.y_events[1][0, 2]),
    })
    return result

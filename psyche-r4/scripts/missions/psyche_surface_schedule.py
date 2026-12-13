"""Energy-aware surface planning at one sampling cycle or contact per rotation."""

import math


def optimize_surface_schedule(data, power, operations, windows, *, initial_wh=None, standby_w=0,
                              charge_limit_w=None, discharge_limit_w=None):
    config = data["overall_integration"]["surface_windows"]
    sample = data["sampling_interface"]
    attached = data["overall_integration"]["attached_operations"]
    platform = data["platform"]
    modes = power["modes"]
    period = windows["rotation_period_h"]
    sun_end = windows["qualified_sunlight_h_per_rotation"]
    earth_half = windows["earth_window_h_per_rotation"] / 2
    active_end = sample["cycle_duration_h"] + attached["transfer_duration_h"]
    if active_end > period:
        raise ValueError("The surface plan requires a sampling cycle to fit within one rotation.")
    reserve = windows["shadow_reserve_wh"]
    capacity = power["battery_usable_wh"]
    initial_wh = capacity if initial_wh is None else initial_wh
    if not 0 <= initial_wh <= capacity or standby_w < 0:
        raise ValueError("Invalid surface start energy or additional load.")
    idle = modes["attached_sampling"]["platform_total_w"]
    dark = modes["safe_shadow"]["average_load_w"]
    downlink = modes["downlink_recharge"]
    irradiance = modes["cruise_thrust"]["adverse_generation_w"] / data["modes"]["cruise_thrust"]["sun_factor"]

    profile = operations.get("profile", [])
    segments = {item["start_s"]/3600: item["bus_w"] for item in profile}

    def simulate_rotation(battery, command, light_factor, contact_start, contact_end):
        times = {0, sun_end, period, sample["cycle_duration_h"], active_end, contact_start, contact_end}
        if command == "sample":
            times.update(segments)
        boundaries = sorted(times)
        minimum = battery
        for start, end in zip(boundaries, boundaries[1:]):
            sunlit = start < sun_end
            generation = irradiance * light_factor if sunlit else 0
            load = idle if sunlit else dark
            if command == "sample" and start < active_end:
                load = (modes["attached_sampling"]["average_load_w"] if start < sample["cycle_duration_h"]
                        else attached["transfer_total_load_w"])
                if segments:
                    load = segments[max(t for t in segments if t <= start)]
                generation = modes["attached_sampling"]["adverse_generation_w"] if sunlit else 0
            if command == "downlink" and contact_start <= start < contact_end:
                load = downlink["average_load_w"]
                generation = downlink["adverse_generation_w"] if sunlit else 0
            net = generation - load - standby_w
            if discharge_limit_w is not None and -net > discharge_limit_w:
                return battery, -math.inf
            if charge_limit_w is not None:
                net = min(net, charge_limit_w)
            battery = min(capacity, battery + (end - start) * (
                net * platform["battery_charge_efficiency"] if net >= 0 else net / platform["battery_discharge_efficiency"]
            ))
            minimum = min(minimum, battery)
        return battery, minimum

    plans = []
    for offset in config["earth_sun_hour_angle_offsets_deg"]:
        start = sun_end / 2 + offset * period / 360 - earth_half
        if not 0 <= start <= period - 2 * earth_half:
            raise ValueError("The modeled Earth window must fit between the modeled first light and the next rotation.")
        for mode, light_factor in (
            ("recharge_pointing", config["recharge_only_sun_factor"]),
            ("conservative_pointing", config["conservative_recharge_only_sun_factor"]),
        ):
            if not 0 < light_factor <= 1:
                raise ValueError("Invalid surface recharge-only Sun factor.")
            for rate_case, plan in windows["rate_plans"].items():
                goal = (operations["cycles"], plan["windows_required"])
                # For equal completed work at a rotation boundary, more stored energy dominates.
                frontier = {(0, 0): (initial_wh, [])}
                for _ in range(config["scheduling_horizon_rotations"]):
                    next_frontier = {}
                    for (cycles, contacts), (battery, history) in frontier.items():
                        choices = [("charge", cycles, contacts)]
                        if cycles < goal[0]:
                            choices.append(("sample", cycles + 1, contacts))
                        elif contacts < goal[1]:
                            choices.append(("downlink", cycles, contacts + 1))
                        for action, new_cycles, new_contacts in choices:
                            duration = plan["last_window_use_h"] if new_contacts == goal[1] else 2 * earth_half
                            end, minimum = simulate_rotation(battery, action, light_factor, start, start + duration)
                            key = new_cycles, new_contacts
                            if minimum >= reserve and (key not in next_frontier or end > next_frontier[key][0]):
                                next_frontier[key] = (end, history + [{
                                    "action": action, "end_usable_wh": end, "minimum_usable_wh": minimum,
                                }])
                    frontier = next_frontier
                    if goal in frontier or not frontier:
                        break
                history = frontier.get(goal, (0, []))[1]
                plans.append({
                    "earth_sun_offset_deg": offset, "mode": mode, "recharge_sun_factor": light_factor,
                    "downlink_rate_case": rate_case, "status": "scheduled" if history else "not_scheduled",
                    "rotations": len(history) if history else None,
                    "reserved_elapsed_h": len(history) * period if history else None,
                    "minimum_usable_wh": min((item["minimum_usable_wh"] for item in history), default=None),
                    "charge_only_rotations": sum(item["action"] == "charge" for item in history),
                    "sequence": history,
                })
    return {"required_battery_reserve_wh": reserve, "plans": plans}

"""Physical cross-checks for the anchored Psyche mission, independent of the planner's energy state."""
import csv
from copy import deepcopy
import math

from scipy.optimize import brentq

from scripts.missions.psyche_surface_schedule import optimize_surface_schedule


def close(label, a, b, tol=1e-6):
    if not math.isclose(a, b, abs_tol=tol, rel_tol=1e-10):
        raise ValueError(f"Physical check failed: {label} {a} vs {b}")


def read_events(data, source):
    """Rebuild bus demand from S2 device power and the two independent platform budgets."""
    integration = data["overall_integration"]
    transfer = integration["attached_operations"]
    start_transfer = data["sampling_interface"]["cycle_duration_h"] * 3600
    idle = sum(data["modes"]["attached_sampling"]["platform_loads_w"].values())
    events = []
    with (source / "power.csv").open(encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            t0, t1, device = (float(row[key]) for key in ("起始秒", "结束秒", "载荷W"))
            close("start", t0, events[-1][1] if events else 0)
            receiver = integration["s2"]["receiver_power_allocation_w"] if t0 >= start_transfer else 0
            events.append((t0, t1, row["事件"], idle + device + receiver))
    close("end", events[-1][1], start_transfer + transfer["transfer_duration_h"] * 3600)
    return events


def intervals(data, plan, events, light_h, irradiance, extra=0):
    """Seconds relative to first light. Split exactly at every event, including 2 s peaks."""
    modes = data["modes"]
    integration = data["overall_integration"]
    geometry = integration["surface_windows"]
    period = geometry["rotation_period_h"] * 3600
    sunlight = light_h * 3600
    contact = period * (180 - 2 * geometry["minimum_earth_elevation_deg"]) / 360
    first = (sunlight - contact) / 2 + period * plan["earth_sun_offset_deg"] / 360
    link = integration["earth_downlink"]
    rate = link["information_rate_kbps" if plan["downlink_rate_case"] == "nominal"
                else "fallback_information_rate_kbps"]
    transmit = link["batch_data_mbit"] * 1000 / rate
    idle = sum(modes["attached_sampling"]["platform_loads_w"].values())
    for i, action in enumerate(plan["sequence"]):
        name = action["action"]
        if name == "sample":
            tasks = events
        elif name == "downlink":
            duration = min(contact, transmit)
            if first < -1e-7 or first + duration > period + 1e-7:
                raise ValueError("Earth contact crosses the rotation boundary.")
            tasks = [(first, first + duration, "下传", sum(modes["downlink_recharge"]["platform_loads_w"].values()))]
            transmit -= duration
        else:
            tasks = []
        bounds = sorted({0, sunlight, period, *(t for row in tasks for t in row[:2])})
        for lo, hi in zip(bounds, bounds[1:]):
            mid = (lo + hi) / 2
            bright = mid < sunlight
            active = next((r for r in tasks if r[0] <= mid < r[1]), None)
            if active:
                label, load = active[2:]
                factor = modes["attached_sampling" if name == "sample" else "downlink_recharge"]["sun_factor"]
            elif bright:
                label, load, factor = "补电", idle, plan["recharge_sun_factor"]
            else:
                label, load, factor = "阴影安全", sum(modes["safe_shadow"]["platform_loads_w"].values()), 0
            yield (i + 1, i * period + lo, i * period + hi, label,
                   load + extra, irradiance * factor if bright else 0)
    close("untransmitted seconds", transmit, 0)


def replay(rows, platform, reserve, start, *, charge_limit=None, discharge_limit=None, trace=None):
    """Exact piecewise constant power balance. Track clipping, losses and unserved demand."""
    capacity = platform["battery_capacity_wh"] * platform["usable_discharge_fraction"]
    ec, ed = platform["battery_charge_efficiency"], platform["battery_discharge_efficiency"]
    if not (0 < ec <= 1 and 0 < ed <= 1 and 0 <= start <= capacity):
        raise ValueError("Invalid battery parameters")
    energy = minimum = start
    generated = used = lost = clipped = unmet = peak_out = peak_in = 0.
    lowest_h = 0.
    breach = 0 if start < reserve else None
    for rotation, t0, t1, event, load, solar in rows:
        h = (t1 - t0) / 3600
        before = energy
        generated += solar * h
        used += load * h
        delta = solar - load
        if delta >= 0:
            accepted = delta if charge_limit is None else min(delta, charge_limit)
            if energy < capacity - 1e-9:
                peak_in = max(peak_in, accepted)
            charge = min(accepted * h, (capacity - energy) / ec)
            clipped += delta*h - charge
            lost += charge * (1 - ec)
            energy = min(capacity, energy + charge * ec)
        else:
            demand = -delta
            peak_out = max(peak_out, demand)
            available = demand if discharge_limit is None else min(demand, discharge_limit)
            actual = min(available*h, energy * ed)
            unmet += demand*h - actual
            lost += actual * (1 / ed - 1)
            energy = max(0., energy - actual / ed)
            if breach is None and energy < reserve and available > 0:
                breach = t0 / 3600 + (before - reserve) * ed / available
        if energy < minimum:
            minimum, lowest_h = energy, t1 / 3600
        if trace is not None:
            trace.append(dict(rotation=rotation, start_s=t0, end_s=t1, event=event, load_w=load,
                              pv_w=solar, bus_deficit_w=load-solar, available_wh=energy,
                              above_reserve_wh=energy-reserve))
    residual = start + generated - clipped - (used - unmet) - lost - energy
    close("Wh balance", residual, 0)
    return dict(minimum_wh=minimum, minimum_at_h=lowest_h, reserve_margin_wh=minimum-reserve,
                first_breach_h=breach, end_wh=energy, generated_wh=generated, demand_wh=used,
                battery_loss_wh=lost, curtailed_wh=clipped, unmet_wh=unmet,
                peak_charge_bus_w=peak_in, peak_discharge_bus_w=peak_out, residual_wh=residual,
                feasible=minimum >= reserve - 1e-7 and unmet < 1e-7)


def physical_checks(state):
    data = state["inputs"]
    p, t, r = data["platform"], data["transfer"], data["sample_return"]
    alloc = data["overall_integration"]
    verify = alloc["power_verification"]
    mass, ret = state["mass_kg"], state["sample_return"]
    # Independent compartment ledger. Return samples originate at Psyche.
    dry = (sum(p["dry_mass_allocations_kg"].values()) + data["sampling_interface"]["package_mass_kg"]
           + r["empty_capsule_kg"] + sum(r["direct_entry"]["capsule_allocations_kg"].values())
           + r["vehicle_hardware_excluding_capsule_kg"] + r["mount_mass_kg"])
    close("dry", dry, mass["dry_including_sampling_package"])
    outbound = dry + mass["cruise_propellant_at_separation"] + t["near_surface_propellant_allocation_kg"]
    close("separation", outbound + sum(ret["propellant_kg"].values()), mass["separation"])
    close("arrival", mass["separation"] - mass["cruise_propellant_consumed"], mass["after_cruise"])
    close("sample balance", mass["after_cruise"] + state["sampling_s2"]["inventory"][-1]["ore_kg"],
          mass["platform_after_return_release"] + ret["vehicle_mass_at_surface_departure_kg"])
    g0 = 9.80665
    ve = t["specific_impulse_s"] * g0
    close("outbound delta-v", ve * math.log(mass["separation"]/mass["after_cruise"]),
          state["propulsion"]["required_delta_v_m_s"])
    burn = mass["cruise_propellant_consumed"] * ve / t["thrust_n"] / 86400
    close("days on", burn, state["propulsion"]["on_time_days"])
    # The earlier diversion reserve was sized before capsule separation. Test the
    # actual post-release carrier for adequate delta-v without modifying the allocation.
    carrier = r["vehicle_hardware_excluding_capsule_kg"]
    fuel = ret["propellant_kg"]
    carrier += fuel.get("held_reserve", 0)
    dv_after = g0 * r["direct_entry"]["carrier_diversion_isp_s"] * math.log1p(fuel["carrier_flyby"]/carrier)
    remaining = ret["vehicle_mass_at_surface_departure_kg"]
    if "surface_departure_control_mass_kg" in r:
        close("return control mass", remaining, r["surface_departure_control_mass_kg"])
    for leg, isp in [("surface_departure", r["surface_departure_isp_s"]), ("return_cruise", r["cruise_isp_s"])]:
        close(leg, g0 * isp * math.log(remaining / (remaining - fuel[leg])), ret["delta_v_m_s"][leg])
        remaining -= fuel[leg]
    close("carrier", remaining - ret["loaded_capsule_kg"] - fuel["carrier_flyby"], carrier)

    sizing = t["cruise_sizing"]
    area = 2 * p["panels_per_wing"] * p["wing_panel_span_mm"] * p["wing_width_mm"] / p["wing_panel_rows"] / 1e6
    close("wing area", area, state["power"]["array_area_m2"])
    array = 1361 * area * p["solar_cell_efficiency"] * p["solar_array_derating"]
    far = array / p["adverse_sun_distance_au"]**2
    modes = {}
    for name, spec in data["modes"].items():
        load = sum(spec["platform_loads_w"].values())
        if name == "cruise_thrust":
            load += t["input_power_w"]
        elif name == "attached_sampling":
            load += data["sampling_interface"]["peak_power_w"]
        gen = far * spec["sun_factor"]
        modes[name] = dict(peak_w=load, generation_w=gen, margin_w=gen - load)
        close(name, load, state["power"]["modes"][name]["peak_load_w"])
        close(name, gen, state["power"]["modes"][name]["adverse_generation_w"])
    cruise = modes["cruise_thrust"]
    required = cruise["peak_w"] * (1 + sizing["minimum_power_margin_fraction"])
    loss = ((1 - verify["annual_array_loss"])**(sizing["planning_duration_days"] / 365.25)
            * math.cos(math.radians(verify["pointing_offset_deg"])))
    jet = .5 * ve * t["thrust_n"]
    heat = cruise["peak_w"] - jet
    hot = state["thermal"]["hot_case_screen"]
    net = p["radiator_emissivity"] * 5.670374419e-8 * p["radiator_temperature_k"]**4 - p["radiator_absorbed_environment_w_m2"]
    available = net * hot["active_area_m2"]
    close("heat balance", heat, hot["modes"]["cruise_thrust"]["heat_w"])
    close("radiator", available, hot["heat_rejection_capacity_w"])
    comm = alloc["earth_downlink"]
    downlink = comm["transmit_power_w"] / comm["amplifier_efficiency"] + comm["electronics_power_w"]
    close("radio", downlink, state["earth_downlink"]["electrical_w"])
    nominal, limit = verify["candidate_s2_voltage_v"], verify["candidate_s2_limit_a"]
    left = p["dry_mass_allocations_kg"]["power_and_storage"] - 2*state["solar_wing_detail"]["structure"]["wing_mass_kg"]
    return dict(mass_and_impulse_closure=True, dry_mass_kg=dry, burn_days=burn,
                post_release_diversion_available_m_s=dv_after,
                post_release_dv_margin_m_s=dv_after - ret["delta_v_m_s"]["carrier_flyby"],
                power_storage_after_wings_kg=left,
                minimum_pack_wh_kg_if_no_other_electronics=p["battery_capacity_wh"]/left if left > 0 else None,
                modes=modes, array_1au_w=array, far_normal_w=far, required_cruise_w=required,
                cruise_above_requirement_w=cruise["generation_w"] - required,
                full_power_with_margin_au=math.sqrt(array*data["modes"]["cruise_thrust"]["sun_factor"]/required),
                stress_factor=loss, stress_cruise_w=cruise["generation_w"]*loss,
                stress_net_w=cruise["generation_w"]*loss-cruise["peak_w"],
                stress_above_requirement_w=cruise["generation_w"]*loss-required,
                heat_above_requirement_w=available - heat * (1 + sizing["minimum_heat_rejection_margin_fraction"]),
                downlink_margin_w=data["modes"]["downlink_recharge"]["platform_loads_w"]["communications"]-downlink,
                s2_peak_a=data["sampling_interface"]["peak_power_w"]/nominal,
                s2_min_voltage_v=data["sampling_interface"]["peak_power_w"]/limit)


def audit_power(state, source, directory):
    data = state["inputs"]
    platform = data["platform"]
    integ = data["overall_integration"]
    cfg = integ["power_verification"]
    windows = state["surface_data_windows"]
    plans = state["surface_schedule"]["plans"]
    events = read_events(data, source)
    c = physical_checks(state)
    far = c["far_normal_w"]
    sunlight = windows["qualified_sunlight_h_per_rotation"]
    reserve = windows["shadow_reserve_wh"]
    capacity = state["power"]["battery_usable_wh"]
    period = windows["rotation_period_h"]
    possible = [p for p in plans if p["mode"] == "conservative_pointing"
                and p["downlink_rate_case"] == "nominal" and p["sequence"]]
    c.update(status="not_scheduled", reference_cases_checked=0)
    if not possible:
        return c
    # Pick the later contact for the short-light sensitivity, keeping Earth contact
    # inside the simulated rotation while preserving its offset from solar noon.
    ref = max(possible, key=lambda p:p["earth_sun_offset_deg"])
    trace = []
    checks = []
    for plan in plans:
        if not plan["sequence"]:
            continue
        check = replay(intervals(data, plan, events, sunlight, far), platform, reserve, capacity,
                       trace=trace if plan is ref else None)
        close("schedule minimum", check["minimum_wh"], plan["minimum_usable_wh"])
        close("last charge", check["end_wh"], plan["sequence"][-1]["end_usable_wh"])
        checks.append(check)
        if plan is ref:
            c["reference"] = check
    directory.mkdir(exist_ok=True)
    with (directory / "power_trace.csv").open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(trace[0]))
        writer.writeheader()
        writer.writerows(trace)
    cycle_wh = sum((end - start)*w/3600 for start, end, _, w in events)
    close("cycle Wh", cycle_wh, state["sampling_s2"]["cycle_bus_wh"])
    active = state["attached_operations"]
    load_start = data["sampling_interface"]["cycle_duration_h"]*3600
    transfer_peak = max(r[3] for r in events if r[0] >= load_start)
    c["transfer_margin_w"] = integ["attached_operations"]["transfer_total_load_w"] - transfer_peak
    c["no_sun_single_cycle_wh_with_reserve"] = cycle_wh/platform["battery_discharge_efficiency"] + reserve
    c["active_batch_wh"] = cycle_wh*active["cycles"]
    c["reference_cases_checked"] = len(checks)
    c["reference_offset_deg"] = ref["earth_sun_offset_deg"]
    c["reference_h"] = ref["reserved_elapsed_h"]
    c["reserve_wh"] = reserve
    c["usable_wh"] = capacity
    c["reference_rate_kbps"] = integ["earth_downlink"]["information_rate_kbps"]
    c["peak_charge_all_scenarios_w"] = max(t["peak_charge_bus_w"] for t in checks)
    c["peak_discharge_all_scenarios_w"] = max(t["peak_discharge_bus_w"] for t in checks)
    load = c["modes"]["cruise_thrust"]["peak_w"]
    c["limits"] = {}
    for key, need in [("battery_charge_bus_limit_w", c["reference"]["peak_charge_bus_w"]),
                      ("battery_discharge_bus_limit_w", c["reference"]["peak_discharge_bus_w"]),
                      ("bus_output_limit_w", max(load, max(r["load_w"] for r in trace)))]:
        rated = cfg[key]
        c["limits"][key] = dict(required_to_replay_w=need, rated_w=rated,
                                 margin_w=None if rated is None else rated-need)
    idle = sum(data["modes"]["attached_sampling"]["platform_loads_w"].values())
    dark = c["modes"]["safe_shadow"]["peak_w"]
    ec, ed = platform["battery_charge_efficiency"], platform["battery_discharge_efficiency"]
    def waiting_balance(extra_w):
        net = far*ref["recharge_sun_factor"] - idle - extra_w
        return sunlight*net*ec - (period-sunlight)*(dark+extra_w)/ed
    c["waiting_only_net_wh_per_turn"] = waiting_balance(0)
    c["waiting_only_extra_limit_w"] = max(0, waiting_balance(0)/(sunlight*ec+(period-sunlight)/ed))
    # These are energy-only limits for this exact schedule, without crediting rescheduling.
    def margin(start=capacity, extra=0, factor=1):
        return replay(intervals(data, ref, events, sunlight, far*factor, extra), platform, reserve, start)["reserve_margin_wh"]
    c["minimum_start_wh"] = brentq(lambda x: margin(start=x), 0, capacity)
    c["maximum_unbudgeted_constant_w"] = brentq(lambda x: margin(extra=x), 0, far)
    c["max_generation_loss_fraction"] = 1 - brentq(lambda x: margin(factor=x), 0, 1)
    c["sensitivity"] = {}
    c["additional_planning_reserve_wh"] = cfg["additional_planning_reserve_wh"]
    c["transfer_peak_w"] = transfer_peak
    for name, light, scale, extra, start in [
        ("buffer", sunlight, 1, 0, capacity),
        ("initial", sunlight, 1, 0, cfg["reduced_start_fraction"]*capacity),
        ("standby", sunlight, 1, cfg["extra_continuous_w"], capacity),
        ("degraded", sunlight, c["stress_factor"], 0, capacity),
        ("short", cfg["short_light_h"], 1, 0, capacity),
        ("low_light", cfg["short_light_h"], c["stress_factor"], 0,
         cfg["reduced_start_fraction"]*capacity),
        ("combined", cfg["short_light_h"], c["stress_factor"], cfg["extra_continuous_w"],
         cfg["reduced_start_fraction"]*capacity),
    ]:
        case = dict(light_h=light, generation_factor=scale, extra_w=extra, initial_wh=start)
        c["sensitivity"][name] = case
        case["transfer_margin_w"] = c["transfer_margin_w"] - extra
        # If a short day puts the contact before the start of this rotation,
        # an ephemeris-aware planner is required. Never shift the window silently.
        if light/2 + ref["earth_sun_offset_deg"]*period/360 < windows["earth_window_h_per_rotation"]/2:
            case["status"] = "contact_crosses_boundary"
            continue
        case["fixed"] = replay(intervals(data, ref, events, light, far*scale, extra), platform, reserve, start)
        trial = deepcopy(data)
        geometry = trial["overall_integration"]["surface_windows"]
        geometry["earth_sun_hour_angle_offsets_deg"] = [ref["earth_sun_offset_deg"]]
        geometry["recharge_only_sun_factor"] = cfg["comparison_sun_factor"]
        planning_floor = reserve + (cfg["additional_planning_reserve_wh"] if name == "buffer" else 0)
        power = deepcopy(state["power"])
        for mode in power["modes"].values():
            mode["adverse_generation_w"] *= scale
        result = optimize_surface_schedule(
            trial, power, active, {**windows, "qualified_sunlight_h_per_rotation": light,
                                    "shadow_reserve_wh": planning_floor},
            initial_wh=start, standby_w=extra, charge_limit_w=cfg["battery_charge_bus_limit_w"],
            discharge_limit_w=cfg["battery_discharge_bus_limit_w"])
        case["alternatives"] = {}
        for plan in result["plans"]:
            if plan["downlink_rate_case"] != ref["downlink_rate_case"]:
                continue
            if plan["sequence"]:
                rerun = replay(intervals(data, plan, events, light, far*scale, extra), platform, reserve, start,
                               charge_limit=cfg["battery_charge_bus_limit_w"],
                               discharge_limit=cfg["battery_discharge_bus_limit_w"])
                close("replanned minimum", rerun["minimum_wh"], plan["minimum_usable_wh"])
                if not rerun["feasible"]:
                    raise ValueError("Replanned schedule fails independent replay")
            case["alternatives"][plan["mode"]] = dict(
                factor=plan["recharge_sun_factor"], hours=plan["reserved_elapsed_h"],
                min_wh=plan["minimum_usable_wh"],
                peak_charge_w=rerun["peak_charge_bus_w"] if plan["sequence"] else None,
                actions=[r["action"] for r in plan["sequence"]])
    violations = [key for key, item in c["limits"].items() if item["margin_w"] is not None and item["margin_w"] < 0]
    for field in ("transfer_margin_w", "downlink_margin_w", "cruise_above_requirement_w",
                  "heat_above_requirement_w", "post_release_dv_margin_m_s"):
        if c[field] < -1e-7:
            violations.append(field)
    c["violations"] = violations
    c["status"] = "allocation_shortfall" if violations else "conditional"
    c["unverified"] = ["battery_and_bus_ratings", "anchor_deployment_and_hold",
                       "return_vehicle_and_wait_loads", "actual_site_illumination", "flight_thrust_schedule"]
    return c


def validation_notes(state, short=False):
    if "power_verification" not in state:
        return []
    c = state["power_verification"]
    if c["status"] == "not_scheduled":
        return ["## 功率复核", "", "所选时域内无可行的基准排程，需重新核对供电和窗口。", ""]
    ref = c["reference"]
    cfg = state["inputs"]["overall_integration"]["power_verification"]
    plan = c["sensitivity"]["buffer"]["alternatives"]["conservative_pointing"]
    status = "已知额度内，仍需核对设备能力" if c["status"] == "conditional" else "存在超限，详见校核数据"
    lines = [
        "## 整器功率复核", "",
        f"- {status}。基准 {c['reference_h']:.1f} h 的最低可用电量 {ref['minimum_wh']:.1f} Wh，"
        f"仅高于储备 {ref['reserve_margin_wh']:.1f} Wh。装样余量 {c['transfer_margin_w']:+.1f} W，"
        f"通信支路余量 {c['downlink_margin_w']:+.1f} W。",
        f"- 按远日距正照，满推发电超过供电门槛 {c['cruise_above_requirement_w']:.1f} W。"
        f"叠加衰减及指向损失后的发电减负载为 {c['stress_net_w']:+.1f} W。"
        "不满足供电裕量时应停推，实际航时需由轨道组按时序重算。",
    ]
    if plan["hours"]:
        lines.append(f"- 仅作排程对照，将调度预留再提高 {cfg['additional_planning_reserve_wh']:g} Wh，"
                     f"时长 {plan['hours']:.1f} h，最低 {plan['min_wh']:.1f} Wh。未改变硬件与原设计储备。")
    lines.extend(["- 尚缺母线与电池额定功率、锚定与保持负载、返程等待负载及返回器独立供电数据，"
                  "无法据此确认全任务不过载。", ""])
    if short:
        return lines
    params = state["inputs"]["overall_integration"]["surface_windows"]
    lines.extend([
        f"以 {c['reference_offset_deg']:g}° 时角差、{c['reference_rate_kbps']:g} kbps、"
        f"补电系数 {params['conservative_recharge_only_sun_factor']:g} 为基准。"
        f"从供方功率表独立重构事件，保留每铲 2 s 峰值，核对 {c['reference_cases_checked']} 条排程。"
        "下传、采样和专用补电分圈进行，电池充放电功率按母线侧计。",
        "",
        f"- 六轮作业耗电 {c['active_batch_wh']/1000:.3f} kWh。"
        f"含等待和下传，负载 {ref['demand_wh']/1000:.3f} kWh，发电 {ref['generated_wh']/1000:.3f} kWh，"
        f"充放电损耗 {ref['battery_loss_wh']/1000:.3f} kWh，弃电 {ref['curtailed_wh']:.2f} Wh。"
        f"可用电量由 {c['usable_wh']:.0f} Wh 降至 {ref['end_wh']:.1f} Wh，"
        f"最低点在第 {ref['minimum_at_h']:.3f} h。",
        f"- 原时序不变，起始至少 {c['minimum_start_wh']:.1f} Wh。若仅改变一个因素，"
        f"额外持续负载的能量上限 {c['maximum_unbudgeted_constant_w']:.3f} W，"
        f"或最多损失发电 {c['max_generation_loss_fraction']:.3%}。瞬时分配需单独满足。",
        f"- 复现基准需充电 {ref['peak_charge_bus_w']:.1f} W、放电 {ref['peak_discharge_bus_w']:.1f} W。"
        f"全部所查排程最高充电 {c['peak_charge_all_scenarios_w']:.1f} W。"
        f"若整轮无光，含转移与后续安全储备至少需要 {c['no_sun_single_cycle_wh_with_reserve']:.1f} Wh，"
        f"放电峰值需覆盖 {state['power']['modes']['attached_sampling']['peak_load_w']:.0f} W。",
        f"- 采矿装置候选 {cfg['candidate_s2_voltage_v']:g} V 支路峰值 {c['s2_peak_a']:.2f} A。"
        f"按 {cfg['candidate_s2_limit_a']:g} A 限流，理想恒功率最低端电压 {c['s2_min_voltage_v']:.1f} V。"
        "该支路不承担全器负载，尚未计浪涌和压降。",
        f"- 满推计入供电裕量后正照半径上限 {c['full_power_with_margin_au']:.3f} AU。"
        f"排热满足既定裕量后剩 {c['heat_above_requirement_w']:.2f} W，未验证温度场。"
        f"电源储能分配扣除翼后剩 {c['power_storage_after_wings_kg']:.0f} kg。"
        "若全部用于电池，所需包级比能量为 "
        + (f"{c['minimum_pack_wh_kg_if_no_other_electronics']:.0f} Wh/kg，计入电源电子设备后要求更高。"
           if c['minimum_pack_wh_kg_if_no_other_electronics'] is not None else "无法满足。"),
        f"- 仅在连续等窗且不采选、无下传、照明与姿态保持基准时，"
        f"每圈稳态能量平衡容许额外恒载约 {c['waiting_only_extra_limit_w']:.1f} W。"
        "这不包含初始电量、充放电限流和返程窗口变化。",
        "",
        "### 原时序与重新排程对比", "",
        f"试算年衰减 {cfg['annual_array_loss']:.0%}、偏角 {cfg['pointing_offset_deg']:g}°，"
        f"发电倍率 {c['stress_factor']:.4f}。若原折减已含上述因素，不重复施加。"
        f"短日照 {cfg['short_light_h']:g} h 仅作敏感性测试。"
        "重排仅检查电量和时间窗。表中无解限于指定圈数及每圈一项任务的规则。",
        "",
        "| 工况 | 原时序最低 Wh | 未供电 Wh | 装样余量 W | 重排时长 h，补电系数 "
        f"{params['conservative_recharge_only_sun_factor']:g} | 重排时长 h，补电系数 {cfg['comparison_sun_factor']:g} |",
        "|---|---:|---:|---:|---:|---:|",
    ])
    names = dict(initial=f"初始可用量 {cfg['reduced_start_fraction']:.0%}",
                 standby=f"持续增加 {cfg['extra_continuous_w']:g} W",
                 degraded="衰减及偏角", short="短日照", low_light="初始不足、短日照与衰减偏角",
                 combined="上项再加持续负载")
    for name, label in names.items():
        case = c["sensitivity"][name]
        if "fixed" not in case:
            lines.append(f"| {label} | 窗口跨圈待算 | — | — | — | — |")
            continue
        fixed = case["fixed"]
        durations = []
        for mode in ("conservative_pointing", "recharge_pointing"):
            hours = case["alternatives"][mode]["hours"]
            durations.append(f"{hours:.1f}" if hours is not None else "无解")
        lines.append(f"| {label} | {fixed['minimum_wh']:.1f} | {fixed['unmet_wh']:.1f} | "
                     f"{case['transfer_margin_w']:+.1f} | {durations[0]} | {durations[1]} |")
    lines.extend(["", "未供电量按耗尽可用电量后统计，低于储备即应停止原计划。"
                  "若持续负载与装样同时出现，负余量意味着必须减载或重新分配，单纯延长排程不能解决。"
                  " [逐段母线与电池记录](power_trace.csv)", ""])
    return lines


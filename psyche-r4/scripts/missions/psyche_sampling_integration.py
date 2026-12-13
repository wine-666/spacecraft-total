"""S2 integration: cross-check supplier data and calculate anchorage loads.
All forces act on the platform. Coordinates in the supplier tables are mount-local.
"""
import csv
from copy import deepcopy
import math

import numpy as np
import yaml

from scripts.missions.psyche_overall_integration import contact_screening


def _rows(source, name):
    with (source / (name + ".csv")).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.reader(stream))[1:]


def _check(name, actual, expected, tolerance=1e-5):
    if not np.allclose(actual, expected, rtol=0, atol=tolerance):
        raise ValueError(f"S2 contract mismatch: {name} {actual} vs {expected}")


def read_sampling(data, source):
    """Reject mismatches before a run can quietly mix two revisions."""
    reply = yaml.safe_load((source / "sampling_response.yaml").read_text(encoding="utf-8"))
    mech, timing, cargo = (reply[k] for k in ("mechanical", "power_and_timing", "sample_and_data"))
    s = data["sampling_interface"]
    integ = data["overall_integration"]
    ops, config = integ["attached_operations"], integ["s2"]
    if mech["local_to_spacecraft_transform"] != "R=I, t=[0,0,-1300] mm":
        raise ValueError("Recheck S2 coordinate transform.")
    _check("mount", mech["force_moment_reference_point_mm"], [0, 0, 0])
    _check("stowed", s["stowed_size_mm"], mech["stowed_envelope_xyz_mm"])
    _check("working", s["work_envelope_mm"], mech["work_envelope_xyz_mm"])
    _check("force", s["interface_force_n"], mech["nominal_force_xyz_n"])
    _check("moment", s["interface_moment_nm"], mech["nominal_moment_xyz_nm"])
    _check("data", integ["earth_downlink"]["batch_data_mbit"], cargo["data_volume_mbit_per_batch"])
    _check("retention", ops["transfer_retention"], cargo["retained_fraction_after_transfer"])
    _check("sample", s["sample_nominal_kg"], cargo["collected_per_nominal_cycle_kg"])
    _check("capacity", s["sample_capacity_case_kg"], cargo["design_capacity_kg"])
    mass = np.array([row[1:] for row in _rows(source, "mass")], float)
    _check("hardware", mass[:, 0].sum(), s["package_mass_kg"])
    _check("hardware", s["package_mass_kg"], mech["mass_including_drive_and_collection_hardware_kg"])
    cg = np.average(mass[:, 1:], weights=mass[:, 0], axis=0)
    _check("CG", cg, mech["center_of_mass_mm"], .001)
    _check("bus CG", cg - [0, 0, 1300], s["stowed_cg_bus_mm"], .001)

    device_wh = 0
    last = 0
    profile = []
    peak_durations = []
    receiver = config["receiver_power_allocation_w"]
    platform = sum(data["modes"]["attached_sampling"]["platform_loads_w"].values())
    split = s["cycle_duration_h"] * 3600
    _check("duration", s["cycle_duration_h"], timing["cycle_duration_h"])
    _check("handoff duration", ops["transfer_duration_h"], timing["transfer_duration_h"])
    for event, *values in _rows(source, "power"):
        start, end, device_w, bus_w, wh = map(float, values)
        _check("continuity", start, last)
        if end <= start or start < split < end or device_w < 0:
            raise ValueError("Invalid sampling power interval.")
        _check("energy", device_w * (end - start) / 3600, wh)
        _check("bus", device_w + platform, bus_w)
        if end <= split:
            device_wh += wh
            if device_w == timing["peak_power_w"]:
                peak_durations.append(end - start)
        else:
            bus_w += receiver
            if bus_w > ops["transfer_total_load_w"]:
                raise ValueError("P1 receiver exceeds the bus allocation.")
        profile.append(dict(event=event, start_s=start, end_s=end, bus_w=bus_w))
        last = end
    _check("duration", last, split + ops["transfer_duration_h"] * 3600)
    _check("peak", max(row["bus_w"] for row in profile), s["peak_power_w"] + platform)
    _check("peak duration", peak_durations, [timing["peak_duration_s"]] * 9)
    _check("cycle energy", device_wh, s["energy_per_cycle_wh"])
    _check("cycle energy", device_wh, timing["cycle_energy_wh"], .0001)
    cycle_wh = sum((r["end_s"] - r["start_s"]) * r["bus_w"] / 3600 for r in profile)

    target = data["sample_return"]["sample_kg"]
    unit = s["sample_nominal_kg"] * ops["transfer_retention"]
    batches = []
    for index, row in enumerate(_rows(source, "material"), 1):
        number, ore, concentrate, loaded, retained, volume, combined = map(float, row)
        _check("material", [number, ore, loaded, retained, combined],
               [index, index * s["feed_per_cycle_kg"], min(target, index * unit),
                ore - loaded, s["package_mass_kg"] + ore])
        if concentrate < loaded / ops["transfer_retention"]:
            raise ValueError("S2 concentrate is insufficient.")
        batches.append(dict(cycle=index, ore_kg=ore, loaded_kg=loaded, residue_kg=retained))
    _check("cycles", len(batches), math.ceil(target / unit))
    _check("residue", batches[-1]["residue_kg"], s["residue_kg"])
    return dict(revision=reply["provider_revision"], inventory=batches,
                profile=profile, cycle_bus_wh=cycle_wh, profile_batch_wh=cycle_wh * len(batches),
                dry_local_inertia_kg_m2=mech["inertia_tensor_kg_m2"],
                capacity_test_kg=cargo["demonstrated_container_capacity_kg"])


def assess_anchors(state, source, directory):
    data = state["inputs"]
    info = state["sampling_s2"]
    config = data["overall_integration"]["s2"]
    stages = state["overall_integration"]["mass_stages"]
    stage = stages["attached_empty"]
    empty = stage["mass_kg"]
    moment = np.array(stage["cg_mm"]) * empty
    ret = state["sample_return"]
    inventory = info["inventory"]
    for batch in inventory:
        mass = empty + batch["ore_kg"]
        cg = (moment + np.array(ret["vehicle_center_mm"]) * batch["loaded_kg"]
              + np.array(data["sampling_interface"]["residue_center_mm"]) * batch["residue_kg"]) / mass
        batch.update(mass_kg=mass, cg_mm=cg.tolist())
    _check("loaded CG", inventory[-1]["cg_mm"], stages["loaded_return_attached"]["cg_mm"])
    _check("release", inventory[-1]["mass_kg"] - ret["vehicle_mass_at_surface_departure_kg"],
           stages["platform_after_return_release"]["mass_kg"])
    # Also screen a lighter case with the full near-surface allocation expended.
    spent = stage["near_surface_propellant_kg"]
    tank = data["overall_integration"]["internal_equipment"]["near_surface_propulsion_and_tank"]
    light = dict(mass_kg=empty-spent, cg_mm=((moment - spent * np.array(tank["center_mm"])) / (empty-spent)).tolist())
    check = deepcopy(data)
    contact = check["overall_integration"]["contact_screening"]
    cases = contact["cases"]
    height = data["sampling_interface"]["ground_clearance_mm"]
    cuts = _rows(source, "cuts")
    loads = _rows(source, "loads")
    _check("paths", [len(cuts), len(loads)], [len(inventory)*9, len(cuts)*4])
    if height <= 0 or min(float(row[5]) for row in cuts) != -data["sampling_interface"]["work_envelope_mm"][2]:
        raise ValueError("Cut plan outside stroke.")
    results = []
    degraded = []
    foot_peaks = {}
    for i, row in enumerate(loads):
        n, mode, duration, *values = row
        x, y, z, fx, fy, fz, mx, my, mz = map(float, values)
        cut = cuts[i // 4]
        _check("cut", [int(n), x, y, z], [i // 4 + 1, float(cut[2 + i % 2]), *map(float, cut[4:6])])
        _check("layer depth", -height-z, 20 * (1 + (int(n)-1)//18))
        if mode != ("normal" if i % 4 < 2 else "jam"):
            raise ValueError("Missing normal or jam case.")
        force = [fx, fy, fz]
        _check("moment", [mx,my,mz], np.cross(np.array([x,y,z])/1000, force))
        # Apply force at its surface projection plus the depth correction only.
        contact["tool_force_surface_xy_mm"] = [x, y]
        key = "nominal_assumption" if mode == "normal" else "adverse_assumption"
        spec = {**cases[key], "tool_force_n": force,
                "tool_couple_nm": np.cross([0, 0, (z+height)/1000], force).tolist()}
        contact["cases"] = {key: spec}
        if int(n) == 37 and i % 2 == 0:
            _check("reference force", force, cases[key]["tool_force_n"])
            _check("reference couple", spec["tool_couple_nm"], cases[key]["tool_couple_nm"])
        for name, m in (("attached_empty", stage), ("loaded_return_attached", stages["loaded_return_attached"]),
                        ("near_surface_spent", light)):
            solution = contact_screening(check, m)["cases"][key]
            if max(solution["force_balance_residual_n"], solution["moment_balance_residual_nm"]) > 1e-6:
                raise RuntimeError("Anchor equilibrium failed.")
            # Lost contact is a fault at the instant of the cut, not permission
            # to continue with only three anchors. Remove normal and shear reactions.
            for missing in solution["reactions"]:
                fault = contact_screening(check, m, missing)["cases"][key]
                if max(fault["force_balance_residual_n"], fault["moment_balance_residual_nm"]) > 1e-6:
                    raise RuntimeError("Unbalanced lost-foot case.")
                shear = max(math.hypot(*r["reaction_n"][:2]) for r in fault["reactions"].values())
                degraded.append(dict(missing=missing, cut=int(n), stage=name, mode=mode,
                                     point_mm=[x, y, z], shear_n=shear,
                                     tension_n=fault["maximum_foot_tension_demand_n"]))
            for foot, item in solution["reactions"].items():
                shear = math.hypot(*item["reaction_n"][:2])
                demand = dict(shear_no_friction_n=shear, shear_above_friction_n=item["shear_demand_above_friction_n"],
                              tension_n=item["tension_demand_n"])
                peak = foot_peaks.setdefault(foot, {})
                for field, value in demand.items():
                    peak[field] = max(value, peak.get(field, 0))
                results.append(dict(cut=int(n), mode=mode, stage=name, foot=foot, x_mm=x, y_mm=y, z_mm=z,
                                    duration_s=float(duration), fx_n=item["reaction_n"][0],
                                    fy_n=item["reaction_n"][1], fz_n=item["reaction_n"][2], **demand))
    with (directory/"anchor_reactions.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    factor = config["anchor_design_factor"]
    if factor < 1:
        raise ValueError("Invalid anchor factor.")
    worst = max(results, key=lambda r:r["shear_above_friction_n"])
    shear_fault = max(degraded, key=lambda r:r["shear_n"])
    pull_fault = max(degraded, key=lambda r:r["tension_n"])
    info["anchoring"] = dict(
        lost_foot=dict(cases=len(degraded), response="stop_sampling", worst_shear=shear_fault,
                       worst_pull=pull_fault, factored_shear_n=factor*shear_fault["shear_n"],
                       factored_pull_n=factor*pull_fault["tension_n"]),
        state_after_release="anchored", sampling_requires_all_four_locked=True,
        capacity_status="unverified", factor=factor, cases=len(loads)*3, per_foot=foot_peaks,
        worst_excess=worst, required_shear_no_friction_n=factor*max(r["shear_no_friction_n"] for r in results),
        required_tension_n=factor*max(r["tension_n"] for r in results),
        release_idle=contact_screening(data, stages["platform_after_return_release"])["cases"]["attached_idle"],
    )


def sampling_report(state, short=False):
    if "sampling_s2" not in state:
        return []
    info = state["sampling_s2"]
    cfg = state["inputs"]["overall_integration"]["s2"]
    a = info["anchoring"]
    route = info["route"]
    mass = state["mass_kg"]
    layout = state["layout"]["attached_work"]
    lines = [
        "", "## S2 采选与四点锚定", "",
        f"- 四足确认锚定后才允许采选。主平台无计划复飞，返回器分离后仍锚定。"
        f"装样前后工质按原分配保留，发运前 {mass['loaded_return_attached']:.2f} kg，"
        f"留驻平台 {mass['platform_after_return_release']:.2f} kg。",
        f"- 作业净高 {-layout['surface_z_mm'] - state['inputs']['platform']['bus_size_mm'][2]/2:g} mm，"
        f"最深位置低于理想地面 {-layout['tool_envelope_to_ideal_surface_mm']:.1f} mm。"
        f"按各支点不计摩擦、系数 {a['factor']:g}，采选工况单锚抗剪需求 {a['required_shear_no_friction_n']:.2f} N。"
        "锚固能力待测。",
        f"- P1 到候选接收面长 {route['length_mm']/1000:.3f} m，"
        f"距所查设备与结构最小间隙 {min(route['clearance_mm'].values()):.1f} mm。"
        "分离密封、驱动及弯道通料待验证。",
        "[锚定作业态](cad/attached_work.step) · [返回器离面后](cad/anchored_after_release.step) · "
        "[舱内通道](cad/sampling_transfer.step) · [逐足反力](anchor_reactions.csv)", "",
    ]
    if short:
        return lines
    lines.extend([
        "三态及留驻态采用供方 STEP。支腿、足板和地层内的锚固区为安装预留。"
        f"地层占位深度 {cfg['anchor_zone_depth_mm']} mm，不代表可实现的锚入深度。"
        "锚固机构质量包含在支撑与固定分配中，部署耗电和保持方式待核实。"
        "排程从锚定完成且电池充满起算，未包含锚定、等待返程与分离过程。",
        "",
        "| 轮次 | 累计原矿 kg | 净装样 kg | 留驻 kg | 总质量 kg | 质心 XYZ mm |",
        "|---|---:|---:|---:|---:|---|",
    ])
    for row in info["inventory"]:
        xyz = ", ".join(f"{v:.1f}" for v in row["cg_mm"])
        lines.append(f"| {row['cycle']} | {row['ore_kg']:.2f} | {row['loaded_kg']:.2f} | "
                     f"{row['residue_kg']:.2f} | {row['mass_kg']:.2f} | {xyz} |")
    worst = a["worst_excess"]
    lines.extend([
        "",
        f"- {a['cases']} 个静力工况包含空载、装样及近表面工质耗尽敏感性。"
        f"考虑给定摩擦时，第 {worst['cut']} 铲的 {worst['foot']} 超摩擦剪力最高"
        f" {worst['shear_above_friction_n']:.2f} N。采选工况计系数后最大抗拔需求"
        f" {a['required_tension_n']:.2f} N，未含冲击、坡地、土体破坏或返回器分离反力。"
        "结果采用等刚度静力近似。未验证锚固前不得据此判定可以作业。",
        f"- 另查 {a['lost_foot']['cases']} 个单足完全失去接触的瞬时静力情景。"
        f"其余锚点计系数后单点抗剪、抗拔需求分别最高 {a['lost_foot']['factored_shear_n']:.2f} N、"
        f"{a['lost_foot']['factored_pull_n']:.2f} N，两项峰值未必同时出现。"
        "任一锚点失锁即停止采选，不按三足持续作业设计。",
        f"- 物料输送净通径 {cfg['conduit_clear_mm']} mm，预留外径 {cfg['conduit_envelope_mm']} mm。"
        f"接收面中心 {cfg['receiver_mm']} mm。转移全程另计接收设备 {cfg['receiver_power_allocation_w']} W。"
        f"作业按分段功率积分为 {info['profile_batch_wh']/1000:.3f} kWh，未计等待和补电。"
        "六轮产量按 S2 富集假设估算，装样到地面暂按无额外损失。"
        "尚需验证连续运动与地形、供电峰值、留存率和仓容。",
        "",
    ])
    return lines


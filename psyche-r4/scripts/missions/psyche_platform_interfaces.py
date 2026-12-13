"""Cruise tank packaging and Earth downlink interfaces for the Psyche baseline."""

import math

from spacecraft_design.engineering.telecom_antenna import LIGHT_SPEED_M_S, TelecomLinkBudgetEvaluator


def tank_packaging(spec, equipment, loaded_mass_kg, directory):
    import cadquery as cq

    diameter, length = spec["outer_diameter_mm"], spec["outer_length_mm"]
    bore, inside_length = spec["net_internal_diameter_mm"], spec["net_internal_length_mm"]
    density, utilization = spec["xenon_density_assumption_kg_m3"], spec["packaging_capacity_fraction"]
    if not (0 < bore < diameter <= length and bore <= inside_length < length
            and density > 0 and 0 < utilization <= 1):
        raise ValueError("Invalid cruise tank envelope or effective capacity inputs.")
    radius_m = bore / 2000
    volume = math.pi * radius_m**2 * ((inside_length - bore) / 1000) + 4 * math.pi * radius_m**3 / 3
    effective_volume = volume * utilization
    outer_size = (length, diameter, diameter)
    gaps = [(bay - tank) / 2 for bay, tank in zip(equipment["size_mm"], outer_size, strict=True)]
    radius = diameter / 2
    straight_half = (length - diameter) / 2
    if straight_half == 0:
        solid = cq.Workplane("XY").sphere(radius)
    else:
        solid = (cq.Workplane("YZ").cylinder(2 * straight_half, radius)
                 .union(cq.Workplane("XY").sphere(radius).translate((straight_half, 0, 0)))
                 .union(cq.Workplane("XY").sphere(radius).translate((-straight_half, 0, 0))))
    shape = solid.translate(tuple(equipment["center_mm"])).val()
    if not shape.isValid():
        raise RuntimeError("Invalid cruise tank envelope geometry.")
    step = directory / "cruise_tank_envelope.step"
    cq.exporters.export(shape, str(step))
    capacity = effective_volume * density
    return {
        "step": f"cad/{step.name}", "outer_envelope_mm": outer_size, "center_mm": equipment["center_mm"],
        "net_internal_volume_m3": volume, "available_storage_volume_m3": effective_volume,
        "required_loaded_propellant_kg": loaded_mass_kg, "estimated_capacity_kg": capacity,
        "minimum_density_kg_m3": loaded_mass_kg / effective_volume,
        "mass_capacity_margin_kg": capacity - loaded_mass_kg,
        "bay_side_clearances_mm": gaps,
        "status": "fits_assumed_envelope" if min(gaps) >= 0 and capacity >= loaded_mass_kg else "allocation_shortfall",
    }


def earth_downlink(spec, au_km, platform_power_w):
    frequency = spec["frequency_ghz"]
    rate = spec["information_rate_kbps"]
    efficiency = spec["amplifier_efficiency"]
    aperture = spec["aperture_efficiency"]
    if not (0 < efficiency <= 1 and 0 < aperture <= 1 and spec["dish_diameter_m"] > 0):
        raise ValueError("Invalid downlink power or antenna assumptions.")
    wavelength = LIGHT_SPEED_M_S / (frequency * 1e9)
    gain = 10 * math.log10(aperture * (math.pi * spec["dish_diameter_m"] / wavelength)**2)
    contract = {
        "frequency_ghz": frequency, "distance_km": spec["distance_au"] * au_km,
        "transmit_power_w": spec["transmit_power_w"], "required_eb_n0_db": spec["required_eb_n0_db"],
        "downlink_information_rate_mbps": rate / 1000,
        "receiver_g_over_t_db_k": spec["ground_g_over_t_db_k"], "required_margin_db": spec["required_margin_db"],
        "other_path_loss_db": spec["path_and_implementation_loss_db"],
    }
    link = TelecomLinkBudgetEvaluator().evaluate(
        {"budgets": {"telecom": contract}}, gain - spec["pointing_loss_db"]
    )
    electrical = spec["transmit_power_w"] / efficiency + spec["electronics_power_w"]
    duration_h = spec["batch_data_mbit"] * 1000 / rate / 3600
    return {
        "link": link, "electrical_w": electrical, "platform_communications_allocation_w": platform_power_w,
        "electrical_margin_w": platform_power_w - electrical,
        "time_to_downlink_batch_h": duration_h, "contact_margin_h": spec["contact_allocation_h"] - duration_h,
        "minimum_data_storage_mbit": spec["batch_data_mbit"] * spec["stored_batches"],
        "status": "meets_assumptions" if link["status"] == "pass" and electrical <= platform_power_w
        and duration_h <= spec["contact_allocation_h"] else "allocation_shortfall",
    }


def surface_data_windows(data, power, nominal, fallback):
    """Compute Earth/Sun overlap for an equatorial site on a spherical rotator."""
    inputs = data["overall_integration"]["surface_windows"]
    period = inputs["rotation_period_h"]
    earth_min = inputs["minimum_earth_elevation_deg"]
    sun_min = inputs["minimum_solar_elevation_deg"]
    if period <= 0 or not 0 <= earth_min < 90 or not 0 <= sun_min < 90:
        raise ValueError("Invalid period or horizon elevation for surface window screening.")
    earth_half = 90 - earth_min
    sun_half = 90 - sun_min
    earth_duration = period * earth_half / 180
    sun_duration = period * sun_half / 180
    modes, platform = power["modes"], data["platform"]
    downlink = modes["downlink_recharge"]
    idle_w = modes["attached_sampling"]["platform_total_w"]
    dark_w = modes["safe_shadow"]["average_load_w"]
    generation = downlink["adverse_generation_w"]
    usable_energy = power["battery_usable_wh"]
    shadow_reserve = dark_w * data["modes"]["safe_shadow"]["duration_h"] / platform["battery_discharge_efficiency"]

    rate_plans = {}
    for label, link in (("nominal", nominal), ("fallback", fallback)):
        duration = link["time_to_downlink_batch_h"]
        windows = math.ceil(duration / earth_duration)
        last_window = duration - (windows - 1) * earth_duration
        rate_plans[label] = {
            "windows_required": windows, "last_window_use_h": last_window,
            "elapsed_from_window_start_h": (windows - 1) * period + last_window,
            "effective_downlink_h": duration,
            "within_nominal_contact_allocation": link["contact_margin_h"] >= 0,
            "link_margin_db": link["link"]["link_margin_db"],
            "information_rate_kbps": link["link"]["data_rate_mbps"] * 1000,
        }

    scenarios = []
    for offset in inputs["earth_sun_hour_angle_offsets_deg"]:
        phase = abs((offset + 180) % 360 - 180)
        overlap_deg = max(0, min(earth_half, phase + sun_half) - max(-earth_half, phase - sun_half))
        overlap = period * overlap_deg / 360
        intervals = (
            (overlap, generation, downlink["average_load_w"]),
            (earth_duration - overlap, 0, downlink["average_load_w"]),
            (sun_duration - overlap, generation, idle_w),
            (period - (earth_duration + sun_duration - overlap), 0, dark_w),
        )
        charge = sum(hours * max(0, solar - load) for hours, solar, load in intervals)
        discharge = sum(hours * max(0, load - solar) for hours, solar, load in intervals)
        charge *= platform["battery_charge_efficiency"]
        discharge /= platform["battery_discharge_efficiency"]
        scenarios.append({
            "earth_sun_offset_deg": phase,
            "earth_and_sun_overlap_h": overlap,
            "downlink_without_sun_h": earth_duration - overlap,
            "charge_potential_wh_per_rotation": charge,
            "battery_draw_wh_per_rotation": discharge,
            "battery_net_wh_per_rotation": charge - discharge,
            "battery_margin_from_full_after_cycle_draw_and_shadow_reserve_wh": usable_energy - discharge - shadow_reserve,
        })
    return {
        "rotation_period_h": period, "earth_window_h_per_rotation": earth_duration,
        "qualified_sunlight_h_per_rotation": sun_duration, "unavailable_earth_gap_h": period - earth_duration,
        "rate_plans": rate_plans, "scenarios": scenarios, "shadow_reserve_wh": shadow_reserve,
    }

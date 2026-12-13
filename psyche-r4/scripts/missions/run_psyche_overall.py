"""Run the first integrated spacecraft budgets and simulation checks for Psyche sampling."""

import argparse
from copy import deepcopy
import csv
import json
import math
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from spacecraft_design.engineering.celestial_environment import get_celestial_body
from spacecraft_design.engineering.propulsion_transient import (
    STANDARD_GRAVITY_M_S2,
    PropulsionTransientEvaluator,
)
from spacecraft_design.engineering.simulation_backends import (
    GmatOrbitEvaluator,
    NumericalOrbitEvaluator,
    SimulationBackendRegistry,
)
from spacecraft_design.engineering.transient_thermal import STEFAN_BOLTZMANN
from spacecraft_design.integration.config_registry import load_config
from scripts.missions.psyche_solar_wing import (
    PANEL_THICKNESS_MM, ROOT_GAP_MM, screen_solar_wing, wing_hardware,
)
from scripts.missions.psyche_overall_integration import (
    contact_screening, internal_layout, phased_mass, support_centers_mm,
)
from scripts.missions.psyche_sample_return import estimate_sample_return, return_mount_geometry
from scripts.missions.psyche_attached_operations import attached_operations
from scripts.missions.psyche_platform_interfaces import earth_downlink, surface_data_windows, tank_packaging
from scripts.missions.psyche_surface_schedule import optimize_surface_schedule
from scripts.missions.psyche_equipment_structure import equipment_supports
from scripts.missions.psyche_tank_connection import tank_end_connection
from scripts.missions.psyche_power_validation import audit_power, validation_notes
from scripts.missions.psyche_sampling_integration import read_sampling, assess_anchors, sampling_report
from scripts.missions.psyche_reflector import reflector_cad, reflector_dimensions


TASK = ROOT / "tasks/psyche_sampling_concept"
AU_KM = 149_597_870.7
SUN_MU_KM3_S2 = 132_712_440_018.0
DAY_S = 86400


def transfer_model(inputs, simulation, output):
    earth = get_celestial_body("earth")
    parking_radius = earth["radius_km"] + inputs["parking_altitude_km"]
    earth_mu = earth["mu_km3_s2"]
    target_radius = inputs["target_radius_au"] * AU_KM
    if target_radius <= AU_KM or inputs["parking_altitude_km"] <= 0:
        raise ValueError("The transfer model requires an outer target and a positive parking altitude.")
    axis = (AU_KM + target_radius) / 2
    eccentricity = (target_radius - AU_KM) / (target_radius + AU_KM)
    departure_speed = math.sqrt(SUN_MU_KM3_S2 * (2 / AU_KM - 1 / axis))
    arrival_speed = math.sqrt(SUN_MU_KM3_S2 * (2 / target_radius - 1 / axis))
    excess = departure_speed - math.sqrt(SUN_MU_KM3_S2 / AU_KM)
    duration = math.pi * math.sqrt(axis**3 / SUN_MU_KM3_S2)
    initial = np.array([AU_KM, 0, 0, 0, departure_speed, 0])
    tolerances = simulation["orbit_numerical"]
    solution = NumericalOrbitEvaluator.propagate(
        initial, SUN_MU_KM3_S2, duration, tolerances,
        sample_times=np.linspace(0, duration, 201),
    )
    positions, velocities = solution.y[:3], solution.y[3:]
    energy = np.sum(velocities**2, axis=0) / 2 - SUN_MU_KM3_S2 / np.linalg.norm(positions, axis=0)
    momentum = np.cross(positions.T, velocities.T)
    energy_drift = float(np.max(np.abs(energy / energy[0] - 1)))
    momentum_drift = float(np.max(np.abs(momentum[:, 2] / momentum[0, 2] - 1)))
    final_radius = float(np.linalg.norm(positions[:, -1]))
    final_speed = float(np.linalg.norm(velocities[:, -1]))
    position_error = float(np.linalg.norm(positions[:, -1] - [-target_radius, 0, 0]) / target_radius)
    speed_error = abs(final_speed / arrival_speed - 1)
    invariant_limit = tolerances["maximum_specific_energy_drift"]
    endpoint_limit = tolerances["maximum_radius_drift_percent"] / 100
    with (output / "transfer.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["elapsed_s", "x_km", "y_km", "z_km", "vx_km_s", "vy_km_s", "vz_km_s"])
        writer.writerows(zip(solution.t, *solution.y))
    return {
        "model": "coplanar circular endpoints, impulsive patched conics",
        "parking_departure_delta_v_km_s": math.sqrt(excess**2 + 2 * earth_mu / parking_radius)
        - math.sqrt(earth_mu / parking_radius),
        "launch_c3_km2_s2": excess**2,
        "heliocentric_arrival_match_delta_v_km_s": math.sqrt(SUN_MU_KM3_S2 / target_radius) - arrival_speed,
        "required_target_departure_phase_deg": math.degrees(
            math.pi - math.sqrt(SUN_MU_KM3_S2 / target_radius**3) * duration
        ),
        "transfer_days": duration / DAY_S,
        "propagation_duration_s": duration,
        "semimajor_axis_km": axis,
        "eccentricity": eccentricity,
        "final_radius_km": final_radius,
        "final_speed_km_s": final_speed,
        "scipy": {
            "status": "pass" if max(energy_drift, momentum_drift) <= invariant_limit
            and max(position_error, speed_error) <= endpoint_limit else "fail",
            "specific_energy_relative_drift": energy_drift,
            "angular_momentum_relative_drift": momentum_drift,
            "endpoint_position_relative_error": position_error,
            "endpoint_speed_relative_error": speed_error,
        },
    }


def gmat_cross_check(transfer, simulation, output, skip):
    config = simulation["backends"]["orbit"]["gmat"].copy()
    if skip or not config["enabled"]:
        return {"status": "skipped"}
    if not Path(config["executable"]).is_file():
        return {"status": "unavailable", "error": "Configured GMAT executable was not found."}
    source = Path(config["startup_file"])
    if not source.is_file():
        return {"status": "unavailable", "error": "Configured GMAT startup file was not found."}
    directory = output / "gmat"
    directory.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix="run-", dir=directory) as temporary:
        work = Path(temporary)
        startup = work / "gmat_startup.txt"
        overrides = {
            "OUTPUT_PATH": f"{work.as_posix()}/",
            "LOG_FILE": (work / "startup.log").as_posix(),
            "GUI_CONFIG_PATH": f"{work.as_posix()}/",
        }
        contents = source.read_text(encoding="utf-8-sig")
        for key, value in overrides.items():
            contents = re.sub(rf"(?m)^{key}\s*=.*$", f"{key} = {value}", contents)
        startup.write_text(contents, encoding="utf-8")
        config.update(startup_file=str(startup), run_root=str(work), log_root=str(work),
                      user_root=str(work), temp_root=str(work), timeout_seconds=60)
        mission = {
            "scenario": {"id": "psyche_transfer", "central_body": "sun"},
            "operations": {"environment": {
                "gmat_body": {
                    "gmat_body_name": "Sun",
                    "gmat_coordinate_system": "SunInertial",
                    "gmat_create_coordinate_system": True,
                    "gmat_use_point_mass": True,
                },
                "orbit": {
                    "semimajor_axis_km": transfer["semimajor_axis_km"],
                    "eccentricity": transfer["eccentricity"],
                    "inclination_deg": 0,
                },
            }},
        }
        result = GmatOrbitEvaluator().evaluate(mission, transfer, config)
        if result["status"] == "pass":
            error = abs(result["elapsed_seconds"] - transfer["propagation_duration_s"])
            result["elapsed_error_s"] = error
            if error > 1:
                result["status"] = "fail"
        return publish_gmat_evidence(result, directory)


def publish_gmat_evidence(result, directory):
    for key in ("script_path", "report_path", "log_path"):
        if key in result and Path(result[key]).is_file():
            source = Path(result[key])
            destination = directory / source.name
            content = source.read_bytes()
            if key == "script_path":
                report = source.with_suffix(".txt").as_posix()
                content = content.replace(report.encode(), (directory / Path(report).name).as_posix().encode())
            destination.write_bytes(content)
            result[key] = str(destination)
    return result


def solar_wing_geometry(platform):
    panels = platform["panels_per_wing"]
    rows = platform.get("wing_panel_rows", 1)
    if type(panels) is not int or type(rows) is not int or rows < 1 or panels < rows or panels % rows:
        raise ValueError("Solar wing panel count must be a positive multiple of the row count.")
    columns = panels // rows
    panel_span = platform["wing_panel_span_mm"]
    wing_width = platform["wing_width_mm"]
    if panel_span <= 0 or wing_width <= 0:
        raise ValueError("Solar wing dimensions must be positive.")
    return {
        "rows": rows,
        "columns": columns,
        "panel_span_mm": panel_span,
        "panel_width_mm": wing_width / rows,
        "deployed_span_per_wing_mm": columns * panel_span,
        "deployed_width_mm": wing_width,
    }


def overall_budgets(data, transfer, sample_return=None):
    t, platform, sample = (data[key] for key in ("transfer", "platform", "sampling_interface"))
    dry = sum(platform["dry_mass_allocations_kg"].values()) + sample["package_mass_kg"]
    arrival = dry + t["remaining_cruise_propellant_kg"] + t["near_surface_propellant_allocation_kg"]
    if sample_return is not None:
        dry += sample_return["empty_vehicle_dry_kg"] + sample_return["platform_mount_kg"]
        arrival += sample_return["vehicle_mass_carried_outbound_kg"] + sample_return["platform_mount_kg"]
    dv = 1000 * transfer["heliocentric_arrival_match_delta_v_km_s"] + t["correction_allowance_m_s"]
    exhaust_velocity = STANDARD_GRAVITY_M_S2 * t["specific_impulse_s"]
    external_consumption = t.get("external_cruise_consumption_kg")
    if external_consumption is None:
        consumed = arrival * math.expm1(dv / exhaust_velocity)
        consumption_source = "impulsive_equivalent_estimate"
    else:
        consumed = float(external_consumption)
        if consumed <= 0:
            raise ValueError("External cruise consumption must be positive.")
        dv = exhaust_velocity * math.log1p(consumed / arrival)
        consumption_source = "external_mass_input"
    propulsion = PropulsionTransientEvaluator().evaluate({
        "scenario": {"required_delta_v_m_s": dv, "propulsion_scope": "interplanetary_budget_proxy"},
        "budgets": {"propulsion": {
            "dry_mass_kg": arrival - t["remaining_cruise_propellant_kg"],
            "propellant_mass_kg": consumed + t["remaining_cruise_propellant_kg"],
            "specific_impulse_s": t["specific_impulse_s"],
        }},
    })
    propulsion["budget_closure_error_kg"] = abs(propulsion["required_propellant_kg"] - consumed)
    mass_flow = t["thrust_n"] / exhaust_velocity
    burn_days = consumed / mass_flow / DAY_S
    power_efficiency = t["thrust_n"] * exhaust_velocity / (2 * t["input_power_w"])
    if not 0 < power_efficiency <= 1:
        raise ValueError("Thrust, specific impulse and electrical power violate energy conservation.")

    wing = solar_wing_geometry(platform)
    array_area = 2 * wing["deployed_span_per_wing_mm"] * wing["deployed_width_mm"] / 1e6
    array_rating = array_area * 1361 * platform["solar_cell_efficiency"] * platform["solar_array_derating"]
    sample_average = sample["energy_per_cycle_wh"] / sample["cycle_duration_h"]
    if sample_average > sample["peak_power_w"]:
        raise ValueError("Sampling cycle energy implies an average above the allocated peak power.")
    modes = {}
    for name, mode in data["modes"].items():
        loads = mode.get("platform_loads_w")
        if loads is None:
            loads = {"platform": mode["platform_w"]}
        if any(not math.isfinite(value) or value < 0 for value in loads.values()):
            raise ValueError(f"Invalid platform power allocation: {name}")
        avg = peak = sum(loads.values())
        platform_load = avg
        if name == "cruise_thrust":
            avg = peak = avg + t["input_power_w"]
        if name == "attached_sampling":
            avg += sample_average
            peak += sample["peak_power_w"]
        nominal = array_rating * mode["sun_factor"] / t["target_radius_au"]**2
        adverse = array_rating * mode["sun_factor"] / platform["adverse_sun_distance_au"]**2
        modes[name] = {
            "average_load_w": avg, "peak_load_w": peak,
            "nominal_generation_w": nominal, "adverse_generation_w": adverse,
            "adverse_average_margin_w": adverse - avg, "adverse_peak_margin_w": adverse - peak,
            "platform_loads_w": loads, "platform_total_w": platform_load,
        }
    sampling_mode = modes["attached_sampling"]
    capacity = platform["battery_capacity_wh"] * platform["usable_discharge_fraction"]
    sample_no_sun_wh = sampling_mode["average_load_w"] * sample["cycle_duration_h"]
    shadow_wh = modes["safe_shadow"]["average_load_w"] * data["modes"]["safe_shadow"]["duration_h"]
    combined_wh = (sample_no_sun_wh + shadow_wh) / platform["battery_discharge_efficiency"]
    recharge_w = modes["downlink_recharge"]["adverse_average_margin_w"] * platform["battery_charge_efficiency"]
    thermal_coefficient = platform["radiator_emissivity"] * STEFAN_BOLTZMANN * platform["radiator_temperature_k"]**4
    radiator_width, _, radiator_height = radiator_size_mm(platform)
    active_area = radiator_width * radiator_height / 1e6 * platform.get("radiator_active_fraction", 1)
    net_flux = thermal_coefficient - platform.get("radiator_absorbed_environment_w_m2", 0)
    if not 0 < platform.get("radiator_active_fraction", 1) <= 1 or net_flux <= 0:
        raise ValueError("Invalid active radiator area or positive heat rejection flux.")
    radiator_capacity = active_area * net_flux
    hot_cases = {}
    for name in ("cruise_thrust", "attached_sampling"):
        # Credit only exhaust jet energy. All remaining modeled input is charged to the thermal budget.
        jet_power = t["input_power_w"] * power_efficiency if name == "cruise_thrust" else 0
        heat = modes[name]["average_load_w"] - jet_power
        hot_cases[name] = {"heat_w": heat, "required_active_area_m2": heat / net_flux,
                           "installed_capacity_margin_w": radiator_capacity - heat}
    minimum_transfer_thrust = consumed * exhaust_velocity / (transfer["transfer_days"] * DAY_S)
    minimum_transfer_bus = modes["cruise_thrust"]["platform_total_w"] + (
        minimum_transfer_thrust * exhaust_velocity / (2 * power_efficiency)
    )
    return {
        "mass_kg": {
            "dry_including_sampling_package": dry,
            "dry_allocations_kg": {
                **platform["dry_mass_allocations_kg"], "sampling_package": sample["package_mass_kg"],
                **({
                    "return_vehicle_dry": sample_return["empty_vehicle_dry_kg"],
                    "return_mount": sample_return["platform_mount_kg"],
                } if sample_return is not None else {}),
            },
            "cruise_propellant_consumed": consumed,
            "cruise_propellant_at_separation": consumed + t["remaining_cruise_propellant_kg"],
            "near_surface_propellant_allocation": t["near_surface_propellant_allocation_kg"],
            "separation": arrival + consumed, "after_cruise": arrival,
            "after_sampling_upper_bound_nominal": arrival + sample["sample_nominal_kg"],
            "after_sampling_upper_bound_capacity_case": arrival + sample["sample_capacity_case_kg"],
            **({
                "return_propellant_carried_outbound": sum(sample_return["propellant_kg"].values()),
                "loaded_return_attached": arrival + sample.get("residue_kg", 0) + data["sample_return"]["sample_kg"],
                "platform_after_return_release": arrival + sample.get("residue_kg", 0) - sample_return["vehicle_mass_carried_outbound_kg"],
            } if sample_return is not None else {}),
        },
        "propulsion": {**propulsion, "consumption_source": consumption_source, "on_time_days": burn_days,
                       "fraction_of_impulsive_transfer_time": burn_days / transfer["transfer_days"],
                       "continuous_thrust_lower_bound_n": minimum_transfer_thrust,
                       "continuous_thrust_lower_bound_bus_w": minimum_transfer_bus,
                       "implied_electrical_to_jet_efficiency": power_efficiency},
        "power": {"array_area_m2": array_area, "solar_wing": wing, "modes": modes,
                  "cruise_thrust_max_distance_au": math.sqrt(array_rating / modes["cruise_thrust"]["peak_load_w"]),
                  "battery_usable_wh": capacity, "battery_sampling_plus_shadow_wh": combined_wh,
                  "battery_capacity_margin_wh": capacity - combined_wh,
                  "battery_sampling_no_sun_peak_bus_w": sampling_mode["peak_load_w"],
                  "simultaneous_adverse_downlink_recharge_h": combined_wh / recharge_w if recharge_w > 0 else None},
        "thermal": {
            "model": "ideal deep-space radiation; absorbed sunlight and geometry excluded",
            "sampling_ideal_radiator_area_m2": sampling_mode["average_load_w"] / thermal_coefficient,
            "cruise_ideal_radiator_area_m2": (modes["cruise_thrust"]["average_load_w"]
                                             - t["input_power_w"] * power_efficiency) / thermal_coefficient,
            "cold_case_heater_allocation_in_safe_load_w": modes["safe_shadow"]["platform_loads_w"].get("thermal"),
            "hot_case_screen": {"active_area_m2": active_area, "net_flux_w_m2": net_flux,
                                "heat_rejection_capacity_w": radiator_capacity, "modes": hot_cases},
        },
    }


def radiator_size_mm(platform):
    width, _, height = platform["bus_size_mm"]
    return width * 0.85, 35, height * 0.8


def cruise_trade(data, transfer, sample_return, baseline):
    transfer_inputs = data["transfer"]
    sizing = transfer_inputs["cruise_sizing"]

    def summarize(case_id, budget, duration):
        prop, power = budget["propulsion"], budget["power"]
        thermal = budget["thermal"]["hot_case_screen"]["modes"]["cruise_thrust"]
        mode = power["modes"]["cruise_thrust"]
        duty = prop["on_time_days"] / duration
        power_margin = mode["adverse_peak_margin_w"]
        thermal_margin = thermal["installed_capacity_margin_w"]
        checks = {
            "duty": duty <= sizing["maximum_duty_fraction"],
            "far_power": power_margin >= mode["peak_load_w"] * sizing["minimum_power_margin_fraction"],
            "heat_rejection": thermal_margin >= thermal["heat_w"] * sizing["minimum_heat_rejection_margin_fraction"],
        }
        return {
            "id": case_id, "duration_days": duration, "duty_fraction": duty,
            "array_area_m2": power["array_area_m2"], "cruise_bus_w": mode["peak_load_w"],
            "far_power_margin_w": power_margin, "heat_margin_w": thermal_margin,
            "separation_mass_kg": budget["mass_kg"]["separation"],
            "minimum_calendar_days_at_duty_limit": prop["on_time_days"] / sizing["maximum_duty_fraction"],
            "checks": checks, "status": "meets_sizing_assumptions" if all(checks.values()) else "below_threshold",
        }

    selected = summarize("selected", baseline, sizing["planning_duration_days"])
    alternatives = []
    for case in sizing["comparison_cases"]:
        trial = deepcopy(data)
        trial["transfer"].update(thrust_n=case["thrust_n"], input_power_w=case["power_w"])
        platform = trial["platform"]
        area_change = case["array_area_m2"] - baseline["power"]["array_area_m2"]
        platform["wing_width_mm"] *= case["array_area_m2"] / baseline["power"]["array_area_m2"]
        platform["dry_mass_allocations_kg"]["power_and_storage"] += (
            area_change * platform["solar_wing_detail"]["panel_areal_mass_kg_m2"]
        )
        budget = overall_budgets(trial, transfer, sample_return)
        alternatives.append(summarize(case["id"], budget, case["duration_days"]))
    return {"selected": selected, "alternatives": alternatives}


def export_layout(data, directory, reflector=None, models=None):
    import cadquery as cq

    platform, sample = data["platform"], data["sampling_interface"]
    width, depth, height = platform["bus_size_mm"]
    wing = solar_wing_geometry(platform)
    span, panel_width = wing["panel_span_mm"], wing["panel_width_mm"]
    rows, columns = wing["rows"], wing["columns"]
    stow_depth, stow_height = panel_width, span
    if platform.get("wing_stow_span_along_bus_depth", False):
        stow_depth, stow_height = span, panel_width
    directory.mkdir()
    layout = {}
    if reflector is not None:
        antenna_spec = data["overall_integration"]["earth_downlink"]
        antenna_shapes = {stowed: reflector_cad(antenna_spec, reflector, stowed) for stowed in (True, False)}
        cq.exporters.export(antenna_shapes[False], str(directory / "high_gain_antenna.step"))
        reflector["stowed_height_mm"] = antenna_shapes[True].BoundingBox().zlen
        reflector["operational_height_mm"] = antenna_shapes[False].BoundingBox().zlen
    modes = ["launch_stowed", "cruise_deployed", "attached_work"]
    if data.get("sample_return", {}).get("direct_entry") is not None:
        from scripts.missions.psyche_return_cad import export_return_envelopes
        export_return_envelopes(platform, data["sample_return"], directory)
    if models is not None:
        from scripts.missions.psyche_sampling_cad import anchor_support
        cfg = data["overall_integration"]["s2"]
        modes.append("anchored_after_release")
    for mode in modes:
        released = mode == "anchored_after_release"
        attached = mode == "attached_work" or released
        stowed = mode == "launch_stowed"
        sample_size = sample["work_envelope_mm"] if attached and not released else sample["stowed_size_mm"]
        clearance = sample.get("ground_clearance_mm", sample["work_envelope_mm"][2])
        surface_z = -height / 2 - clearance
        parts = {
            "bus_envelope": ((width, depth, height), (0, 0, 0)),
            "sampling_package_envelope": (sample_size, (0, 0, -height / 2 - sample_size[2] / 2)),
            "high_gain_antenna_envelope": ((2000, 2000, 380), (0, 0, height / 2 + 190)),
            "cruise_thruster_envelope": ((1100, 400, 650), (0, depth / 2 + 200, 0)),
            "radiator_envelope": (radiator_size_mm(platform), (0, -depth / 2 - 17.5, 0)),
        }
        if "sample_return" in data:
            spec = data["sample_return"]
            parts["high_gain_antenna_envelope"] = ((2000, 2000, 380), (0, spec["antenna_y_mm"], height / 2 + 190))
            parts.update(return_mount_geometry(platform, spec))
            if released:
                del parts["sample_return_vehicle"]
        for side, direction in (("port", -1), ("starboard", 1)):
            parts[f"{side}_near_surface_thrusters"] = (
                (450, 350, 350), (direction * width * 0.28, depth / 2 + 175, -height * 0.32)
            )
            for column in range(columns):
                for row in range(rows):
                    index = column * rows + row
                    if stowed:
                        size = (PANEL_THICKNESS_MM, stow_depth, stow_height)
                        center = (direction * (width / 2 + 30 + 27 * index), 0, 0)
                    else:
                        size = (span, panel_width, PANEL_THICKNESS_MM)
                        center = (
                            direction * (width / 2 + ROOT_GAP_MM + span * (column + 0.5)),
                            panel_width * (row + 0.5 - rows / 2),
                            0,
                        )
                    parts[f"{side}_solar_leaf_{index + 1}"] = (size, center)
            if "solar_wing_detail" in platform:
                parts.update(wing_hardware(side, direction, width, wing, platform["solar_wing_detail"], stowed))
        leg_height = clearance if attached else 200
        for name, center in support_centers_mm(platform["bus_size_mm"], leg_height).items():
            parts[name] = ((300, 300, leg_height), center)
        assembly = cq.Assembly(name=mode)
        shapes = {}
        for name, (size, center) in parts.items():
            shape = cq.Workplane("XY").box(*size).translate(center).val()
            if models is not None:
                if name == "sampling_package_envelope":
                    name = "S2_working" if attached and not released else "S2_stowed"
                    shape = models[name[3:]]
                elif name.startswith("support_"):
                    shape = anchor_support(center, leg_height, attached, cfg)
                    if attached:
                        name = "anchored_" + name
                elif name in ("bus_envelope", "sample_return_mount"):
                    shape = shape.cut(models["envelope"])
                if name == "bus_envelope":
                    for x in (-395, 395):
                        for y in (-435, 435):
                            shape = shape.cut(cq.Solid.makeCylinder(5.5, 24, (x, y, -height / 2)))
            if reflector is not None and name == "high_gain_antenna_envelope":
                shape = antenna_shapes[stowed].translate((0, center[1], height / 2))
                name = "high_gain_reflector"
            if not shape.isValid():
                raise RuntimeError(f"Invalid CAD body: {mode}/{name}")
            assembly.add(shape, name=name, color=cq.Color(0.1, 0.6, 0.55) if name.startswith("S2_") else None)
            shapes[name] = shape.BoundingBox()
        pairs = []
        for index, (name, box) in enumerate(shapes.items()):
            for other_name, other in list(shapes.items())[index + 1:]:
                if all(min(getattr(box, axis + "max"), getattr(other, axis + "max"))
                       - max(getattr(box, axis + "min"), getattr(other, axis + "min")) > 1e-6
                       for axis in "xyz"):
                    pairs.append([name, other_name])
        if models is not None:
            # Dedicated cut-outs coincident with the tube's outer envelope. Do not
            # count a routed internal part as a collision with its own housing.
            assembly.add(models["tube"], name="P1_transfer", color=cq.Color(0.95, 0.49, 0.1))
        step = directory / f"{mode}.step"
        assembly.export(str(step))
        layout[mode] = {
            "step": step.name,
            "dimensions_mm": [max(getattr(box, axis + "max") for box in shapes.values())
                              - min(getattr(box, axis + "min") for box in shapes.values()) for axis in "xyz"],
            "component_count": len(shapes) + int(models is not None),
            "positive_volume_envelope_overlaps": pairs,
        }
        if models is not None:
            layout[mode].update(
                sample_state="working" if attached and not released else "stowed",
                anchor_count=4 if attached else 0, return_vehicle_installed=not released,
                surface_z_mm=surface_z if attached else None,
            )
        if attached:
            layout[mode]["ideal_plane_to_solar_wing_clearance_mm"] = min(
                box.zmin - surface_z for name, box in shapes.items() if "_solar_leaf_" in name
            )
            sample_name = "sampling_package_envelope" if models is None else "S2_" + layout[mode]["sample_state"]
            layout[mode]["tool_envelope_to_ideal_surface_mm"] = shapes[sample_name].zmin - surface_z
    return layout


def render_report(state):
    orbit, mass, power = state["transfer"], state["mass_kg"], state["power"]
    wing = power["solar_wing"]
    stowed_dimensions = " × ".join(
        f"{value / 1000:.3f}" for value in state["layout"]["launch_stowed"]["dimensions_mm"]
    )
    prop, thermal, gmat = state["propulsion"], state["thermal"], state["gmat"]
    source = ("轨道组给定的消耗量" if prop["consumption_source"] == "external_mass_input"
              else "脉冲等效模型")
    lines = [
        "# 灵神星附着采样航天器总体基线",
        "",
        "本轮采用 Psyche 风格的太阳能电推进参考架构。输入数值为概念设计分配，"
        "用于总体权衡。采矿平台按锚定留驻处理。",
        "",
        "## 转移与推进接口",
        "",
        f"- 近地停泊轨道出发 Δv {orbit['parking_departure_delta_v_km_s']:.3f} km/s，"
        f"C₃ {orbit['launch_c3_km2_s2']:.2f} km²/s²，由发射上面级承担。",
        f"- 日心速度匹配 Δv {orbit['heliocentric_arrival_match_delta_v_km_s']:.3f} km/s，"
        f"脉冲模型飞行 {orbit['transfer_days']:.1f} 天。SciPy 校核 {orbit['scipy']['status']}，"
        f"GMAT 末端距离、速度和耗时交叉校核 {gmat['status']}。",
        f"- 机载巡航推进剂携带量 {mass['cruise_propellant_at_separation']:.1f} kg，"
        f"其中消耗预算 {mass['cruise_propellant_consumed']:.1f} kg。"
        f"以假定恒推力估算，累计开启 {prop['on_time_days']:.1f} 天，"
        f"相当于脉冲模型飞行时间的 {prop['fraction_of_impulsive_transfer_time']:.1%}。",
        f"- 当前推进剂预算采用{source}。完整推进时序、可用发射窗口和星历需要轨道组确认。",
        "",
        "## 平台预算",
        "",
        f"- 干质量 {mass['dry_including_sampling_package']:.1f} kg，分离后 {mass['separation']:.1f} kg，"
        f"巡航后 {mass['after_cruise']:.1f} kg。未扣除近表面机动消耗时，"
        f"精仓 1 kg 单项质量为 {mass['after_sampling_upper_bound_nominal']:.1f} kg。",
        f"- 太阳翼 {power['array_area_m2']:.1f} m²。以当前选定功率和正照假设，"
        f"仅按供需相等、未留裕量的满推极限日距为 {power['cruise_thrust_max_distance_au']:.2f} AU。",
        f"- 无光采选（不含转移）接续安全阴影需电池内部可用能量 "
        f"{power['battery_sampling_plus_shadow_wh']:.0f} Wh，"
        f"剩余 {power['battery_capacity_margin_wh']:.0f} Wh，"
        f"采样峰值平台总用电 {power['battery_sampling_no_sun_peak_bus_w']:.0f} W。",
        f"- 采样和巡航理想排热面积分别为 {thermal['sampling_ideal_radiator_area_m2']:.2f} m²、"
        f"{thermal['cruise_ideal_radiator_area_m2']:.2f} m²。待核对吸热、视因数及低温加热。",
        "",
        "| 模式 | 平均负载 W | 峰值负载 W | 标称发电 W | 远日距发电 W |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, values in power["modes"].items():
        lines.append(f"| {name} | {values['average_load_w']:.0f} | {values['peak_load_w']:.0f} | "
                     f"{values['nominal_generation_w']:.0f} | {values['adverse_generation_w']:.0f} |")
    lines.extend([
        "",
        "## 整器布局与下一轮接口",
        "",
        "- STEP 包络包括发射收拢、巡航展开和锚定作业。几何检查覆盖静态包络和理想表面间隙。",
        f"- 太阳翼每侧沿展向 {wing['columns']} 列、沿翼宽 {wing['rows']} 排。"
        f"单片 {wing['panel_span_mm'] / 1000:g} × {wing['panel_width_mm'] / 1000:g} m，"
        f"单侧展开 {wing['deployed_span_per_wing_mm'] / 1000:g} × {wing['deployed_width_mm'] / 1000:g} m。",
        f"- 整器展开翼展 {state['layout']['cruise_deployed']['dimensions_mm'][0] / 1000:.2f} m，"
        f"收拢静态包络 {stowed_dimensions} m。待校核铰链、锁紧、展开扫掠和发射适配。",
        f"- 附着状态的太阳翼距理想平面 "
        f"{state['layout']['attached_work']['ideal_plane_to_solar_wing_clearance_mm'] / 1000:.2f} m。",
        "- 核实采选装置实际安装、交接与固定载荷，复核动态扫掠空间。",
        "- 轨道组更新机载推进剂、推进时序、最大日距、接近和中止条件。",
        "- 固定承力、近表面推进与中止、发射适配、通信链路、结构及热分析仍是待核对项。",
    ])
    if "solar_wing_detail" in state:
        detail = state["solar_wing_detail"]
        structure, sweep, numerical = detail["structure"], detail["outboard_sweep"], detail["calculix"]
        lines.extend([
            "",
            "## 太阳翼机构与载荷初筛",
            "",
            "- 整器 CAD 已补充根部安装区、展开铰链包络以及收拢态每侧四处锁紧预留。",
            f"- 单翼暂估 {structure['wing_mass_kg']:.0f} kg，计入电源与储能分配。"
            f"该分项剩余 {structure['remaining_power_storage_mass_allocation_kg']:.0f} kg，待核对电池与电子设备。",
            f"- 按 {structure['assumed_transverse_acceleration_m_s2']:g} m/s² 横向加速度，"
            f"单翼根部剪力 {structure['root_shear_n']:.1f} N，弯矩 {structure['root_moment_nm']:.1f} N·m。"
            f"固支翼尖挠度 {structure['fixed_root_tip_deflection_mm']:.2f} mm，"
            f"计入假定根部柔度后 {structure['compliant_root_tip_deflection_mm']:.2f} mm。"
            f"固支一阶频率 {structure['fixed_root_first_frequency_hz']:.2f} Hz。",
            f"- CalculiX 等效梁对照 `{numerical['status']}`。"
            "铰链、锁紧件局部强度和整器耦合模态待计算。",
            f"- 收拢态单翼惯性载荷 {structure['launch_inertial_force_n'] / 1000:.2f} kN。"
            f"四点均分参考值为每点 {structure['launch_equal_share_per_hold_down_n'] / 1000:.2f} kN，"
            "实际分配取决于安装刚度和发射载荷。",
            f"- 内侧两片展平后，外侧两片向上翻展的翼板几何与本体侧面基准平面的"
            f"最小横向间距为 {sweep['minimum_clearance_to_bus_side_plane_mm']:.0f} mm，"
            f"最大抬高 {sweep['maximum_height_above_wing_midplane_mm'] / 1000:.2f} m。"
            f"该阶段起点的两层翼板面间隙为 {sweep['folded_panel_face_gap_mm']:.0f} mm。"
            "根部翻转、翼宽方向展开及机构自身干涉待校核。",
        ])
    if "overall_integration" in state:
        integration = state["overall_integration"]
        internal = integration["internal_layout"]
        lines.extend([
            "",
            "## 第二轮整器集成",
            "",
            f"- 舱内布局包含 {internal['equipment_group_count']} 个设备组，校核 `{internal['status']}`。"
            f"在舱壁及服务空间预留 {internal['wall_and_service_reserve_mm']} mm 之外，"
            f"最小包络余量 {internal['minimum_clearance_beyond_service_reserve_mm']:.0f} mm。"
            "设备包络暂用于安装权衡，推进剂罐容、支架和线缆待落实。",
            "- 质心采用设备组集中质量，原点为本体几何中心。坐标依次为展翼方向、纵向和离地方向。"
            "附着前的推进剂消耗待定，表中保留其全部分配量。",
            "",
            "| 阶段 | 质量 kg | 质心 X mm | 质心 Y mm | 质心 Z mm |",
            "|---|---:|---:|---:|---:|",
        ])
        stage_labels = {
            "separation": "分离后", "after_cruise": "巡航后",
            "attached_empty": "附着空载", "after_sampling_nominal": "精仓 1 kg 单项",
            "after_sampling_capacity_case": "精仓 2 kg 单项",
            "loaded_return_attached": "装样及留置物合计" if "sampling_s2" in state else "返回器装样 5 kg",
            "platform_after_return_release": "返回器分离后平台",
        }
        for name, stage in integration["mass_stages"].items():
            x, y, z = stage["cg_mm"]
            lines.append(f"| {stage_labels[name]} | {stage['mass_kg']:.1f} | {x:.1f} | {y:.1f} | {z:.1f} |")
        lines.extend([
            "",
            "### 附着受力初筛",
            "",
            "以附着空载、水平面和四足等刚度反力分配做准静态核算。"
            "有效重力、摩擦系数和工具反力均为待替换的情景输入。"
            "固定件需求在同一反力分配下计算，需用足垫、地形和固定件实测能力校核。",
            "",
            "| 工况 | 重力 N | 单足最大拉力需求 N | 单足最大超摩擦剪力 N | 支撑判断 |",
            "|---|---:|---:|---:|---|",
        ])
        case_labels = {
            "attached_idle": "附着待机", "nominal_assumption": "标称采样代表点",
            "adverse_assumption": "不利采样代表点",
        }
        for name, case in integration["contact"]["cases"].items():
            judgment = "锚点分担剪力或拉力" if case["support_only_status"] == "fixation_required" else "静摩擦可覆盖，仍锚定"
            lines.append(f"| {case_labels.get(name, name)} | {case['weight_n']:.1f} | "
                         f"{case['maximum_foot_tension_demand_n']:.2f} | "
                         f"{case['maximum_foot_shear_above_friction_n']:.2f} | {judgment} |")
    if "sample_return" in state:
        result, spec = state["sample_return"], state["inputs"]["sample_return"]
        outer = " × ".join(f"{value / 1000:g}" for value in spec["vehicle_size_mm"])
        capsule = " × ".join(f"{value / 1000:g}" for value in spec["capsule_size_mm"])
        fuel = result["propellant_kg"]
        gap = spec["antenna_y_mm"] - 1000 - (spec["mount_y_mm"] + spec["vehicle_size_mm"][1] / 2)
        direct_entry = result["destination"] == "earth_ground_recovery"
        lines.extend([
            "",
            "## 5 kg 样品返回预估与总体接口",
            "",
            f"- 封存货包装满为 {result['loaded_sample_package_kg']:.0f} kg。"
            "分轮采选并交接装样，实际转移留存率待试验。",
            f"- 返回器概念包络 {outer} m，安装在本体顶面，与天线分区，"
            f"两者纵向静态间距 {gap:.0f} mm。平台侧转接和分离机构暂占 {result['platform_mount_kg']:.0f} kg。",
        ])
        if direct_entry:
            lines.extend([
                f"- 交付终点为地面回收。样品再入舱带样质量 {result['loaded_capsule_kg']:.0f} kg，"
                f"预留包络 {capsule} m，其中热防护、再入结构与分离、着陆与定位分别暂配 "
                + "、".join(f"{spec['direct_entry']['capsule_allocations_kg'][key]:g}" for key in (
                    "heat_shield_and_thermal_protection", "entry_structure_and_separation", "landing_and_recovery_beacon"
                )) + " kg。",
                f"- 地心惯性系在 {result['entry_interface_altitude_km']:g} km 的再入速度约 "
                f"{result['entry_inertial_speed_km_s']:.2f} km/s。样品再入舱承担大气减速，"
                "运输器飞越地球。再入走廊、分离和飞越轨迹、热载荷及落区待核算。",
                f"- 地球入轨推进剂为零，运输器飞越机动暂分配 {fuel['carrier_flyby']:.2f} kg。"
                "飞越额度为质量假设，未校核分离时序或安全掠地高度。",
            ])
        else:
            lines.append(
                f"- 按 {spec['delivery_altitude_km']} km 环地圆轨道及直接化学捕获，"
                f"入轨后整器 {result['vehicle_mass_after_earth_capture_kg']:.0f} kg，"
                f"近地制动前 {result['vehicle_mass_before_earth_capture_kg']:.0f} kg，"
                f"地球捕获推进剂 {fuel['earth_capture']:.0f} kg。封存舱包络 {capsule} m。"
            )
        if "held_reserve" in fuel:
            lines.append(
                f"- 离面控制质量 {result['surface_departure_control_mass_kg']:g} kg，"
                f"含运输器干质量暂配 {result['carrier_dry_kg']:g} kg、带样再入舱 {result['loaded_capsule_kg']:g} kg"
                f"及返程工质 {sum(fuel.values()):.2f} kg。工质中含随行储备 {fuel['held_reserve']:.3f} kg，"
                "暂不分配至具体储箱。独立能源、设备和推进剂储箱尚未验证。"
            )
        lines.extend([
            f"- 离面与返程巡航推进剂约 {fuel['surface_departure']:.1f} 和 {fuel['return_cruise']:.1f} kg。"
            f"灵神星离面前装样湿质量 {result['vehicle_mass_at_surface_departure_kg']:.1f} kg。"
            f"主平台去程额外携带 {result['vehicle_mass_carried_outbound_kg'] + result['platform_mount_kg']:.1f} kg，"
            "含平台侧转接机构。",
            "- 返程按脉冲等效和分段火箭方程估算，尚需核对储箱选型、返程低推力时序及供电。"
            "再入舱包络和分项质量用于总体预留。",
        ])
        if prop["fraction_of_impulsive_transfer_time"] > 1 and "cruise_trade" not in state:
            lines.append("- 当前去程假定推力的累计开机时间已超过简化转移时长，"
                         "需重新匹配去程推力、供电和飞行时间。")
    lines.extend(validation_notes(state))
    lines.extend(sampling_report(state))
    if "attached_operations" in state:
        work = state["attached_operations"]
        abort = work["approach_abort"]
        lines.extend([
            "",
            "## 整器锚定作业计算",
            "",
            f"- 单轮净留存 {work['retained_per_cycle_kg']:.2f} kg。"
            f"按 {work['cycles']} 轮的理论上限约 {work['net_collected_before_loading_cap_kg']:.1f} kg，"
            f"装舱按 {work['target_kg']:g} kg 截止。含每轮转移时间的累计作业时长 "
            f"{work['active_operating_time_h']:.1f} h，按转移功率上限计满时整器累计 {work['total_bus_energy_wh'] / 1000:.2f} kWh。",
            "",
            "| 情景 | 每轮电池消耗 Wh | 电池峰值输出 W | 轮间补电 h | 到最终装样 h | 最终轮及后续阴影电池余量 Wh |",
            "|---|---:|---:|---:|---:|---:|",
        ])
        case_labels = {"adverse_sunlight": "远日距受光", "sampling_in_shadow": "作业时无光"}
        for name, case in work["cases"].items():
            recharge = case["recharge_after_each_cycle_h"]
            elapsed = case["elapsed_to_final_load_h"]
            recharge_display = f"{recharge:.2f}" if recharge is not None else "不可补电"
            elapsed_display = f"{elapsed:.1f}" if elapsed is not None else "待定"
            lines.append(f"| {case_labels[name]} | {case['battery_depletion_per_cycle_wh']:.0f} | "
                         f"{case['peak_battery_bus_output_w']:.0f} | {recharge_display} | {elapsed_display} | "
                         f"{case['battery_margin_after_final_cycle_and_shadow_wh']:.0f} |")
        lines.extend([
            "",
            "轮间按下传工况补回本轮电量。耗时不含等待受光窗口、故障重试或最终轮之后的补电。"
            "电池平台预留峰值放电能力待按设备核对。",
            "",
            "| 不利采样工况 | 单足最大压载 N | 单足最大拉力 N | 单足最大超摩擦剪力 N |",
            "|---|---:|---:|---:|",
        ])
        integration = state["overall_integration"]
        for name, solution in (("附着空载", integration["contact"]),
                               ("5 kg 装舱质量状态", integration["loaded_contact"])):
            case = solution["cases"]["adverse_assumption"]
            lines.append(f"| {name} | {case['maximum_foot_compression_n']:.2f} | "
                         f"{case['maximum_foot_tension_demand_n']:.2f} | "
                         f"{case['maximum_foot_shear_above_friction_n']:.2f} |")
        lines.extend([
            "",
            f"- 固定前中止采用垂直一维模型。所需向外推力约 {abort['required_net_outward_thrust_n']:.0f} N，"
            f"含响应延迟的下降距离 {abort['stopping_distance_including_delay_m']:.2f} m，"
            f"最低离地间隙 {abort['minimum_clearance_m']:.2f} m。"
            f"减速至停并加速离地的单次耗剂约 {abort['propellant_kg']:.2f} kg。",
            "- 中止只覆盖近地垂直撤离的起始段。实际推力器布置、姿态、喷流和后续撤离轨迹待校核。",
        ])
        allocation = abort["allocation_check"]
        if allocation is not None:
            lines.append(f"- 暂定推进器有效向外推力 {allocation['projected_thrust_n']:.0f} N，"
                         f"相对需求的余量 {allocation['margin_n']:.0f} N。"
                         f"单台失效后有效推力 {allocation['one_unit_out_projected_thrust_n']:.0f} N。")
            if allocation["status"] == "meets_thrust_allocation":
                lines.append(f"- 计入耗剂后的数值传播得到最低间隙 "
                             f"{allocation['simulated_minimum_clearance_m']:.2f} m，"
                             f"耗剂 {allocation['simulated_propellant_kg']:.2f} kg。")
    lines.extend([
        "",
        "## 总体预算明细",
        "",
        "| 干质量分项 | kg |",
        "|---|---:|",
    ])
    mass_labels = {
        "structure_and_interfaces": "结构与接口", "power_and_storage": "电源与储能",
        "avionics_and_adcs": "航电与姿控", "telecommunications": "通信",
        "cruise_propulsion_and_tank": "巡航推进硬件与储箱",
        "near_surface_propulsion_and_tank": "近表面推进硬件与储箱",
        "thermal_and_harness": "热控与线束", "support_and_fixation": "支撑与固定",
        "sample_transfer": "P1 输送及接收接口（暂配）",
        "mass_growth_allowance": "质量增长预留", "sampling_package": "采样装置",
        "return_vehicle_dry": "空载返回器干质量", "return_mount": "平台侧返回器转接",
    }
    for name, item in mass["dry_allocations_kg"].items():
        lines.append(f"| {mass_labels.get(name, name)} | {item:g} |")
    lines.extend([
        f"| 合计 | {mass['dry_including_sampling_package']:g} |",
        "",
        "分系统功率为可替换的总体分配值。巡航电推进和采样载荷另计入模式总负载。",
        "",
        "| 模式 | 航电 W | 姿控 W | 通信 W | 热控 W | 供电转换 W | 近表面推进用电 W | 平台合计 W |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ])
    columns = ("avionics", "attitude_control", "communications", "thermal", "power_conversion",
               "near_surface_propulsion_electrical")
    for name, mode in power["modes"].items():
        loads = mode["platform_loads_w"]
        values = " | ".join(f"{loads.get(key, 0):g}" if "platform" not in loads else "待分配" for key in columns)
        lines.append(f"| {name} | {values} | {mode['platform_total_w']:g} |")
    radiator = thermal["hot_case_screen"]
    cruise_hot = radiator["modes"]["cruise_thrust"]
    lines.extend([
        "",
        f"- 现散热面几何折算有效面积 {radiator['active_area_m2']:.2f} m²。"
        f"计入暂定环境吸热后，可排热约 {radiator['heat_rejection_capacity_w']:.0f} W。"
        f"巡航热负荷约 {cruise_hot['heat_w']:.0f} W，需要 {cruise_hot['required_active_area_m2']:.2f} m²，"
        f"当前排热余量 {cruise_hot['installed_capacity_margin_w']:+.0f} W。",
        f"- 若要求在简化飞行时长内完成去程推进剂消耗，即使全程开机，"
        f"按现比冲和效率也至少需要 {prop['continuous_thrust_lower_bound_n']:.3f} N 和 "
        f"{prop['continuous_thrust_lower_bound_bus_w'] / 1000:.2f} kW 整器功率。"
        "实际时序与日距变化待轨道计算。",
    ])
    if "cruise_trade" in state:
        trade = state["cruise_trade"]
        criteria = state["inputs"]["transfer"]["cruise_sizing"]
        lines.extend([
            "",
            "## 去程总体权衡",
            "",
            f"方案筛选暂按开机占比不超过 {criteria['maximum_duty_fraction']:.0%}，"
            f"远日距供电余量至少 {criteria['minimum_power_margin_fraction']:.0%}，"
            f"散热余量至少 {criteria['minimum_heat_rejection_margin_fraction']:.0%}。"
            "三个门槛为本轮总体分配。太阳翼增面积方案计入板面增重及其推进剂联动，沿用散热包络。",
            "",
            "| 方案 | 计划天数 | 开机占比 | 翼面积 m² | 巡航负荷 W | 远日距电力余量 W | 排热余量 W | 分离质量 kg | 未满足项 |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---|",
        ])
        labels = {"selected": "选定基线", "previous_baseline": "上一轮", "larger_array": "增面积",
                  "short_transfer": "短航程"}
        checks = {"duty": "开机占比", "far_power": "供电", "heat_rejection": "散热"}
        for case in [trade["selected"], *trade["alternatives"]]:
            unmet = "、".join(checks[key] for key, passed in case["checks"].items() if not passed) or "通过"
            lines.append(f"| {labels.get(case['id'], case['id'])} | {case['duration_days']:.0f} | "
                         f"{case['duty_fraction']:.1%} | {case['array_area_m2']:.0f} | {case['cruise_bus_w']:.0f} | "
                         f"{case['far_power_margin_w']:+.0f} | {case['heat_margin_w']:+.0f} | "
                         f"{case['separation_mass_kg']:.0f} | {unmet} |")
        lines.append("计划天数用于总体资源分配。日心转移校核仍采用同一简化脉冲弧，实际低推力航次和窗口待核算。")
    if "cruise_tank" in state:
        tank = state["cruise_tank"]
        lines.extend([
            "",
            "## 巡航储箱与地球下传",
            "",
            f"- 储箱包络沿本体 X 轴布置。按暂定氙密度与容量折减，可装 "
            f"{tank['estimated_capacity_kg']:.1f} kg，当前携带需求 {tank['required_loaded_propellant_kg']:.1f} kg，"
            f"容量余量 {tank['mass_capacity_margin_kg']:.1f} kg。"
            f"储箱对推进设备组包络的最小单侧间隙 {min(tank['bay_side_clearances_mm']):.0f} mm。",
            f"- 按该净容积，满载要求有效氙密度至少 {tank['minimum_density_kg_m3']:.0f} kg/m³。"
            "外形包络用于布局，压力温度、承压壁厚、实际干质量、阀件和安装件还需设备数据。",
        ])
    if "earth_downlink" in state:
        downlink = state["earth_downlink"]
        link = downlink["link"]
        spec = state["inputs"]["overall_integration"]["earth_downlink"]
        lines.extend([
            f"- {spec['distance_au']:.2f} AU 地球通信距离下，按 {spec['dish_diameter_m']:g} m 高增益天线、"
            f"{link['transmit_power_w']:g} W 射频输出和暂定地面站 G/T 计算，"
            f"{spec['information_rate_kbps']:g} kbps 下传获得 {link['link_margin_db']:.2f} dB 链路余量，"
            f"要求 {link['required_margin_db']:g} dB。",
            f"- 每批 {spec['batch_data_mbit']:g} Mbit，需 {downlink['time_to_downlink_batch_h']:.2f} h 有效下传，"
            f"按 {spec['stored_batches']} 批预留缓存至少 {downlink['minimum_data_storage_mbit']:.0f} Mbit。"
            f"通信耗电 {downlink['electrical_w']:.0f} W，功率额度余量 {downlink['electrical_margin_w']:.0f} W。",
            "- 有效下传用时按信息速率折算。实际窗口随作业点、地面站排班和天线转动范围变化。",
        ])
    if "surface_data_windows" in state:
        windows = state["surface_data_windows"]
        spec = state["inputs"]["overall_integration"]["surface_windows"]
        lines.extend([
            "",
            "## 表面下传与补电窗口",
            "",
            f"- 暂按球形赤道站点、地球和太阳赤纬为零，自转周期 {windows['rotation_period_h']:.3f} h。"
            f"地球仰角超过 {spec['minimum_earth_elevation_deg']:g}° 的时间约 "
            f"{windows['earth_window_h_per_rotation']:.2f} h/圈，相邻窗口间隔约 "
            f"{windows['unavailable_earth_gap_h']:.2f} h。太阳仰角超过 "
            f"{spec['minimum_solar_elevation_deg']:g}° 的时间约 {windows['qualified_sunlight_h_per_rotation']:.2f} h/圈。",
            "",
            "| 下传工况 | 速率 kbps | 链路余量 dB | 有效下传 h | 所需窗口 | 首窗起算 h | 原联络额度 |",
            "|---|---:|---:|---:|---:|---:|---|",
        ])
        for name, plan in windows["rate_plans"].items():
            label = "标称地面站" if name == "nominal" else "地面站能力下降"
            within = "满足" if plan["within_nominal_contact_allocation"] else "需增加"
            lines.append(f"| {label} | {plan['information_rate_kbps']:g} | {plan['link_margin_db']:.2f} | "
                         f"{plan['effective_downlink_h']:.2f} | {plan['windows_required']} | "
                         f"{plan['elapsed_from_window_start_h']:.2f} | {within} |")
        lines.extend([
            "",
            "| 太阳与地球时角差 | 同时可下传和受光 h/圈 | 无光下传 h/圈 | 电池净补电潜力 Wh/圈 |",
            "|---|---:|---:|---:|",
        ])
        for case in windows["scenarios"]:
            lines.append(f"| {case['earth_sun_offset_deg']:g}° | {case['earth_and_sun_overlap_h']:.2f} | "
                         f"{case['downlink_without_sun_h']:.2f} | {case['battery_net_wh_per_rotation']:+.0f} |")
        lines.append(
            "表中按每个对地窗口都能用、采用远日距定额发电，并在两个批次采样之间安排下传和补电。"
            "耗时从首个可用窗口开始，实际由地面站排班、地形遮挡、天线指向和太阳翼角度共同决定。"
            "净补电潜力受电池荷电状态限制。"
        )
    if "high_gain_reflector" in state:
        antenna = state["high_gain_reflector"]
        lines.extend([
            "",
            "## 高增益天线几何",
            "",
            f"- 按通信口径生成直径 {antenna['aperture_diameter_mm']:.0f} mm 的轴对称抛物面，"
            f"焦径比 {antenna['focal_ratio']:.2f}，焦距 {antenna['focal_length_mm']:.0f} mm，"
            f"反射面深度 {antenna['dish_depth_mm']:.1f} mm。",
            f"- {antenna['frequency_ghz']:g} GHz 的名义增益按口径效率折算为 {antenna['nominal_gain_dbi']:.2f} dBi。"
            f"整器 STEP 采用反射面实体，展开态细化到焦点馈源及三根撑杆。"
            f"相对安装面高度为收拢 {antenna['stowed_height_mm']:.1f} mm，展开 {antenna['operational_height_mm']:.1f} mm。",
            "- 焦径比为本轮几何选择。收拢态标出馈源停放位置，折展、锁紧、指向范围、馈源方向图和实际增益待校核。",
        ])
    if "surface_schedule" in state:
        schedule = state["surface_schedule"]
        lines.extend([
            "",
            "## 批次作业排程优化",
            "",
            f"每圈安排采样、下传或专用补电之一，最后一轮包含后续阴影。"
            f"全过程保留至少 {schedule['required_battery_reserve_wh']:.0f} Wh 可用电量，"
            "供额外两小时阴影使用。时长从首轮受光起算。",
            "",
            "| 专用补电受光系数 | 地球与太阳时角差 | 下传工况 | 预留时长 h | 专用补电圈数 | 最低可用电量 Wh |",
            "|---:|---:|---|---:|---:|---:|",
        ])
        for plan in schedule["plans"]:
            label = "14 kbps 工况" if plan["downlink_rate_case"] == "nominal" else "降速工况"
            elapsed = f"{plan['reserved_elapsed_h']:.1f}" if plan["reserved_elapsed_h"] is not None else "未排出"
            minimum = f"{plan['minimum_usable_wh']:.0f}" if plan["minimum_usable_wh"] is not None else "—"
            lines.append(f"| {plan['recharge_sun_factor']:.2f} | {plan['earth_sun_offset_deg']:g}° | {label} | "
                         f"{elapsed} | {plan['charge_only_rotations']} | {minimum} |")
        lines.append(
            "按 0.40 计入交接基线，0.58 为专用补电姿态的改善情景。两者采用同一电池、太阳翼面积和采样功率。"
            "该排程依赖各圈地面站窗口可用，尚需用实际光照与指向时序复核。"
        )
    if "equipment_supports" in state:
        support = state["equipment_supports"]
        lines.extend([
            "",
            "## 储箱与返回器局部承力校核",
            "",
            "储箱与返回器各由两根横梁分担。按两端简支、各梁两点载荷及梁自重进行比较。"
            "竖向和侧向载荷分别施加，当前采用 12 g 和 8 g 的概念工况。"
            "CalculiX 用保留截面积与本方向截面惯性矩的等效梁对照。"
            "表中的含节点位移叠加了暂定连接刚度引起的端部平移。",
            "",
            "| 截面 | 载荷组 | 理想简支手算位移 mm | CalculiX 位移 mm | 含节点位移 mm | 手算弯曲应力 MPa |",
            "|---|---|---:|---:|---:|---:|",
        ])
        for section, candidate in support["cases"].items():
            width, height = candidate["section_mm"]
            wall = f"，壁厚 {candidate['wall_mm']:g} mm" if candidate["wall_mm"] else "，实心"
            for key, case in candidate["load_cases"].items():
                value = case["calculix"].get("displacement_mm")
                solver = f"{value:.2f}" if value is not None else "未取得"
                lines.append(f"| {width:g} × {height:g} mm{wall} | {key} | "
                             f"{case['analytical_displacement_mm']:.2f} | "
                             f"{solver} | {case['displacement_with_joint_compliance_mm']:.2f} | "
                             f"{case['analytical_bending_stress_mpa']:.1f} |")
        if support["selected"] is not None:
            selected = support["cases"][support["selected"]]
            section_type = f"闭口箱形，壁厚 {selected['wall_mm']:g} mm" if selected["wall_mm"] else "实心"
            lines.append(f"建议采用 {selected['section_mm'][0]} × {selected['section_mm'][1]} mm 的截面"
                         f"，{section_type}。"
                         f"四梁估算质量 {selected['rail_mass_kg']:.1f} kg，暂从 285 kg 结构与接口分项内划拨，"
                         f"该分项余额 {support['primary_structure_allocation_remaining_kg']:.1f} kg。")
        else:
            lines.append("当前候选截面均需继续调整。")
        lines.append("CAD 给出横梁位置预留。梁端如何接入主承力结构、储箱鞍座、返回器转接节点和整器模态待校核。")
        if "joint_design" in support:
            lines.extend([
                "",
                "### 支撑节点与局部模态",
                "",
                "在竖向与侧向加速度同时作用的筛选情景下合成位移。"
                "节点刚度指单根梁的单个端部，按两个方向相同的线性弹簧建模。",
                "",
                "| 位置 | 原刚度组合位移 mm | 最低节点刚度 kN/mm | 带裕量目标 kN/mm | 目标位移 mm | 端部合力 kN | "
                "竖向／侧向局部频率 Hz |",
                "|---|---:|---:|---:|---:|---:|---:|",
            ])
            for name, case in support["joint_design"].items():
                label = "储箱支撑" if name == "tank" else "返回器支撑"
                if "local_modal" not in case:
                    lines.append(f"| {label} | 梁本体超位移额度 | — | — | — | — | — |")
                    continue
                modes = case["local_modal"]
                lines.append(f"| {label} | {case['combined_displacement_at_reference_mm']:.2f} | "
                             f"{case['minimum_joint_stiffness_n_mm'] / 1000:.1f} | "
                             f"{case['target_joint_stiffness_n_mm'] / 1000:.0f} | "
                             f"{case['combined_displacement_at_target_mm']:.2f} | "
                             f"{case['maximum_end_reaction_combined_n'] / 1000:.1f} | "
                             f"{modes['vertical']['local_first_frequency_hz']:.1f}／"
                             f"{modes['lateral']['local_first_frequency_hz']:.1f} |")
            lines.append(
                "局部频率由带集中设备质量和弹性端点的单梁模型计算，并做网格加密对照。"
                "节点目标用于后续舱壁与连接设计，仍需检查接头局部应力、滑移和整器耦合模态。"
            )
    if "tank_end_connection" in state:
        result = state["tank_end_connection"]
        lines.extend([
            "",
            "### 储箱梁端连接座",
            "",
            f"按每端 {result['required_load_resultant_n'] / 1000:.1f} kN 组合剪力检查。"
            "CalculiX 对闭口连接座采用实体单元、舱壁侧面固定及梁端分布载荷。"
            "连接座和舱壁的刚度按串联合成。",
            "",
            "| 壁厚 mm | 固定舱壁时位移 mm | 峰值等效应力 MPa | 舱壁最低刚度 kN/mm | 单座质量 kg | 判断 |",
            "|---:|---:|---:|---:|---:|---|",
        ])
        for candidate in result["candidates"]:
            fine = candidate["calculix"]
            if "minimum_bulkhead_stiffness_n_mm" not in candidate:
                lines.append(f"| {candidate['wall_mm']:g} | — | — | — | — | 求解未取得 |")
                continue
            status = "满足筛选" if candidate["status"] == "passes_local_screen" else "未满足筛选"
            stiffness = candidate["minimum_bulkhead_stiffness_n_mm"]
            text = f"{stiffness / 1000:.1f}" if stiffness is not None else "连接座不足"
            lines.append(f"| {candidate['wall_mm']:g} | {fine['maximum_displacement_mm']:.3f} | "
                         f"{fine['maximum_von_mises_stress_mpa']:.1f} | {text} | "
                         f"{candidate['bracket_mass_kg']:.2f} | {status} |")
        for bolt in result["bolt_group"]:
            lines.append(f"- {bolt['count']} 个紧固件的接触面估计抗滑力 "
                         f"{bolt['friction_capacity_n'] / 1000:.1f} kN，"
                         f"带系数剪力需求 {bolt['design_shear_n'] / 1000:.1f} kN。")
        if "step" in result:
            lines.append(f"- 建议采用壁厚 {result['selected_wall_mm']:g} mm、"
                         f"每座 {result['selected_bolt_count']} 个紧固件的位置分配。"
                         f"从结构额度内扣除四座后余 "
                         f"{result['remaining_primary_structure_kg_excluding_fasteners']:.1f} kg，"
                         "紧固件质量待选型后分配。")
        lines.append("应力来自固定面的局部实体模型。舱壁、法兰与螺栓接触、孔承压和连接滑移尚待联合验证。")
    return "\n".join(lines) + "\n"


def render_review_summary(state):
    mass = state["mass_kg"]
    tank, link = state["cruise_tank"], state["earth_downlink"]
    spec = state["inputs"]["overall_integration"]["earth_downlink"]
    trade, batch = state["cruise_trade"]["selected"], state["attached_operations"]
    stages = state["overall_integration"]["mass_stages"]
    cg_shift = stages["after_cruise"]["cg_mm"][1] - stages["separation"]["cg_mm"][1]
    sample = state["inputs"]["sampling_interface"]
    envelope = " × ".join(f"{value / 1000:g}" for value in sample["work_envelope_mm"])
    windows = state.get("surface_data_windows")
    window_note = ""
    if windows is not None:
        nominal = windows["rate_plans"]["nominal"]
        window_note = f"，按表面自转窗口分 {nominal['windows_required']} 次下传"
    operations_note = ""
    if "surface_schedule" in state:
        conservative = [plan["reserved_elapsed_h"] for plan in state["surface_schedule"]["plans"]
                        if plan["mode"] == "conservative_pointing" and plan["downlink_rate_case"] == "nominal"]
        operations_note = (f"。含轮间补电及整批下传预留 {max(conservative):.1f} h"
                           if conservative and None not in conservative else "。保守排程待复核")
    return "\n".join([
        "# 灵神星采样航天器总体设计评审摘要",
        "",
        "主航天器锚定留驻灵神星。独立返回器携带 5 kg 净样离面，样品舱直接再入，地面回收。",
        "",
        "## 本轮总体基线",
        "",
        "| 项目 | 可用于接口对接的当前值 |",
        "|---|---|",
        f"| 平台质量 | 干质量 {mass['dry_including_sampling_package']:.0f} kg，"
        f"分离后 {mass['separation']:.0f} kg，巡航后 {mass['after_cruise']:.0f} kg |",
        f"| 去程 | 计划 {trade['duration_days']:.0f} 天，开机占比 {trade['duty_fraction']:.1%}，"
        f"巡航功率 {trade['cruise_bus_w'] / 1000:.2f} kW |",
        f"| 供电与热控 | 远日距巡航电力余量 {trade['far_power_margin_w']:+.0f} W，"
        f"排热余量 {trade['heat_margin_w']:+.0f} W |",
        f"| 舱内改动 | 巡航储箱携带 {tank['required_loaded_propellant_kg']:.1f} kg，"
        f"估算可用容量 {tank['estimated_capacity_kg']:.1f} kg，"
        f"分离至抵达纵向质心变化 {cg_shift:+.0f} mm |",
        f"| 采样接口 | 作业包络 {envelope} m，额定每轮 {sample['energy_per_cycle_wh']:.2f} Wh，"
        f"按 {batch['cycles']} 轮计算{operations_note} |",
        f"| 远距离回传 | {spec['information_rate_kbps']:g} kbps，链路余量 {link['link']['link_margin_db']:.2f} dB，"
        f"每批预计占用 {link['time_to_downlink_batch_h']:.2f} h{window_note} |",
        f"| 返回交付 | 离面 {state['sample_return']['vehicle_mass_at_surface_departure_kg']:.2f} kg，"
        f"带样再入舱 {state['sample_return']['loaded_capsule_kg']:.0f} kg，带回 5 kg 矿样 |",
        "",
        *validation_notes(state, short=True),
        *sampling_report(state, short=True),
        "## 下一次接口核对",
        "",
        "- **轨道组**提供低推力开机与日距时序、交会状态、地球视线与作业点光照，核对 850 天的资源假设。",
        "- **采样组**确认实际装置包络、循环耗电、转移损耗及最大安装面力和力矩。",
        "- **总体组**核对氙储箱的额定压力和温区、储箱总成质量、天线指向及实际地面站链路。"
        "中止推力、固定件和再入方案按情景结果进入后续专业校核。",
        "",
        "[完整总体报告](baseline.md) · [分阶段预算与校核数据](baseline.json) · "
        "[舱内布局 STEP](cad/internal_equipment.step) · [巡航储箱包络 STEP](cad/cruise_tank_envelope.step)",
        "",
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=TASK / "inputs/baseline.yaml")
    parser.add_argument("--skip-gmat", action="store_true", help="Run the SciPy baseline without GMAT.")
    args = parser.parse_args()
    with args.input.open(encoding="utf-8") as stream:
        data = yaml.safe_load(stream)
    simulation = load_config("simulation")
    output = TASK / "outputs"
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="baseline-", dir=output) as temporary:
        work = Path(temporary)
        transfer = transfer_model(data["transfer"], simulation, work)
        gmat = gmat_cross_check(transfer, simulation, work, args.skip_gmat)
        platform = data["platform"]
        sample_return = None
        if "sample_return" in data:
            sample_return = estimate_sample_return(data["sample_return"], transfer, platform)
        antenna = data.get("overall_integration", {}).get("earth_downlink", {})
        reflector = reflector_dimensions(antenna) if "reflector_geometry" in antenna else None
        solar_detail = None
        if "solar_wing_detail" in platform:
            solar_detail = screen_solar_wing(
                platform, solar_wing_geometry(platform), load_config("materials"),
                simulation["backends"]["structure"]["fem"], work / "solar_wing",
            )
        models = None
        if "s2" in data.get("overall_integration", {}):
            from scripts.missions.psyche_sampling_cad import build_geometry, check_route
            source = args.input.parent / data["overall_integration"]["s2"]["source"]
            s2 = read_sampling(data, source)
            models = build_geometry(data, source)
        state = {
            "maturity": "concept_assumptions",
            "inputs": data,
            "transfer": transfer,
            "gmat": gmat,
            "layout": export_layout(data, work / "cad", reflector, models),
            "available_backends": SimulationBackendRegistry().inspect(simulation)["selected_backends"],
            **overall_budgets(data, transfer, sample_return),
        }
        if sample_return is not None:
            state["sample_return"] = sample_return
        if reflector is not None:
            state["high_gain_reflector"] = reflector
        if "cruise_sizing" in data["transfer"]:
            state["cruise_trade"] = cruise_trade(data, transfer, sample_return, state)
        if solar_detail is not None:
            state["solar_wing_detail"] = solar_detail
        integration = None
        if "overall_integration" in data:
            stages = phased_mass(data, state["mass_kg"], solar_detail, sample_return)
            integration = {
                "internal_layout": internal_layout(data, work / "cad"),
                "mass_stages": stages,
                "contact": contact_screening(data, stages["attached_empty"]),
            }
            state["overall_integration"] = integration
            definition = data["overall_integration"]
            if "cruise_tank" in definition:
                state["cruise_tank"] = tank_packaging(
                    definition["cruise_tank"], definition["internal_equipment"]["cruise_propulsion_and_tank"],
                    state["mass_kg"]["cruise_propellant_at_separation"], work / "cad",
                )
            if "earth_downlink" in definition:
                communications = state["power"]["modes"]["downlink_recharge"]["platform_loads_w"]["communications"]
                downlink = definition["earth_downlink"]
                state["earth_downlink"] = earth_downlink(downlink, AU_KM, communications)
                if "surface_windows" in definition:
                    fallback = earth_downlink({
                        **downlink,
                        "ground_g_over_t_db_k": downlink["fallback_ground_g_over_t_db_k"],
                        "information_rate_kbps": downlink["fallback_information_rate_kbps"],
                    }, AU_KM, communications)
                    state["surface_data_windows"] = surface_data_windows(
                        data, state["power"], state["earth_downlink"], fallback
                    )
            if "attached_operations" in data["overall_integration"] and sample_return is not None:
                integration["loaded_contact"] = contact_screening(data, stages["loaded_return_attached"])
                state["attached_operations"] = attached_operations(data, state["power"], stages)
                if models is not None:
                    state["sampling_s2"] = s2
                    assess_anchors(state, source, work)
                    state["attached_operations"]["profile"] = s2["profile"]
                if "surface_data_windows" in state and "scheduling_horizon_rotations" in definition["surface_windows"]:
                    state["surface_schedule"] = optimize_surface_schedule(
                        data, state["power"], state["attached_operations"], state["surface_data_windows"]
                    )
            if "equipment_support_screen" in definition and sample_return is not None:
                materials = load_config("materials")
                fem = simulation["backends"]["structure"]["fem"]
                state["equipment_supports"] = equipment_supports(
                    data, state, materials, fem,
                    work / "equipment_structure", work / "cad",
                )
                config = definition["equipment_support_screen"]
                support = state["equipment_supports"]
                if "tank_end_connection" in config and support.get("joint_design", {}).get("tank", {}).get(
                    "target_joint_stiffness_n_mm"
                ) is not None:
                    state["tank_end_connection"] = tank_end_connection(
                        data, support, materials["materials"][config["material_id"]], fem,
                        work / "tank_connection", work / "cad",
                    )
        if models is not None:
            check_route(models, work / "cad", data, state)
            if "power_verification" in definition:
                state["power_verification"] = audit_power(state, source, work)
            if any(item["positive_volume_envelope_overlaps"] for item in state["layout"].values()):
                raise RuntimeError("S2 layout overlaps. Keeping previous baseline.")
        if gmat.get("script_path"):
            script = Path(gmat["script_path"])
            script.write_text(script.read_text(encoding="ascii").replace(
                (work / "gmat").as_posix(), (output / "gmat").as_posix()), encoding="ascii")
        for key in ("script_path", "report_path", "log_path"):
            if key in gmat:
                gmat[key] = str(output / "gmat" / Path(gmat[key]).name)
        (work / "baseline.json").write_text(json.dumps(state, indent=2, allow_nan=False), encoding="utf-8")
        (work / "baseline.md").write_text(render_report(state), encoding="utf-8")
        if {"cruise_tank", "earth_downlink", "cruise_trade", "attached_operations"} <= state.keys():
            (work / "review_summary.md").write_text(render_review_summary(state), encoding="utf-8")
        for path in work.rglob("*"):
            if path.is_file():
                target = output / path.relative_to(work)
                target.parent.mkdir(exist_ok=True)
                path.replace(target)
    print(output / "baseline.md")
    print(f"SciPy: {transfer['scipy']['status']}; GMAT: {gmat['status']}")
    if "power_verification" in state:
        print("Power validation:", state["power_verification"]["status"])
    if (state.get("power_verification", {}).get("status") in ("allocation_shortfall", "not_scheduled")
            or transfer["scipy"]["status"] != "pass"
            or state["propulsion"]["status"] != "pass"
            or gmat["status"] == "fail"
            or (solar_detail is not None and solar_detail["calculix"]["status"] == "fail")
            or any(case["calculix"]["status"] == "fail"
                   for candidate in state.get("equipment_supports", {}).get("cases", {}).values()
                   for case in candidate["load_cases"].values())
            or (integration is not None and (
                integration["internal_layout"]["status"] != "pass"
                or any(abs(stage["mass_residual_kg"]) > 1e-6 for stage in integration["mass_stages"].values())
                or any(max(case["force_balance_residual_n"], case["moment_balance_residual_nm"]) > 1e-6
                       for key in ("contact", "loaded_contact") if key in integration
                       for case in integration[key]["cases"].values())
            ))
            or any(item["positive_volume_envelope_overlaps"] for item in state["layout"].values())):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

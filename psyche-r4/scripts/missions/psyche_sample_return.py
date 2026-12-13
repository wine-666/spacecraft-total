"""Concept sizing of an independent sample return vehicle carried by the platform."""

import math

from spacecraft_design.engineering.celestial_environment import get_celestial_body
from spacecraft_design.engineering.propulsion_transient import STANDARD_GRAVITY_M_S2


def return_mount_geometry(platform, spec):
    deck_z = platform["bus_size_mm"][2] / 2
    adapter = spec["mount_height_mm"]
    width, depth, height = spec["vehicle_size_mm"]
    return {
        "sample_return_mount": ((width, depth, adapter), (0, spec["mount_y_mm"], deck_z + adapter / 2)),
        "sample_return_vehicle": ((width, depth, height), (0, spec["mount_y_mm"], deck_z + adapter + height / 2)),
    }


def estimate_sample_return(spec, transfer, platform):
    earth = get_celestial_body("earth")
    entry = spec.get("direct_entry")
    altitude = spec["delivery_altitude_km"] if entry is None else entry["interface_altitude_km"]
    radius = earth["radius_km"] + altitude
    mu = earth["mu_km3_s2"]
    approach_speed = math.sqrt(transfer["launch_c3_km2_s2"] + 2 * mu / radius)
    cruise_dv = transfer["heliocentric_arrival_match_delta_v_km_s"] * 1000 + spec["cruise_correction_allowance_m_s"]
    departure_dv = spec["surface_departure_delta_v_allowance_m_s"]

    def propellant(final_mass, delta_v, isp):
        return final_mass * math.expm1(delta_v / (STANDARD_GRAVITY_M_S2 * isp))

    loaded_package = spec["empty_capsule_kg"] + spec["sample_kg"]
    loaded_capsule = loaded_package
    if entry is not None:
        loaded_capsule += sum(entry["capsule_allocations_kg"].values())
    loaded_dry = loaded_capsule + spec["vehicle_hardware_excluding_capsule_kg"]
    control = spec.get("surface_departure_control_mass_kg")
    reserve = 0.0
    if control is not None:
        if entry is None or not math.isfinite(control) or control <= 0:
            raise ValueError("A positive departure control mass requires the direct-entry architecture.")
        # Carry unspent return propellant through all legs. Use the same conservative
        # pre-separation mass for diversion as the unconstrained sizing calculation.
        ratio = math.exp((
            departure_dv / spec["surface_departure_isp_s"]
            + cruise_dv / spec["cruise_isp_s"]
            + entry["carrier_diversion_delta_v_allowance_m_s"] / entry["carrier_diversion_isp_s"]
        ) / STANDARD_GRAVITY_M_S2)
        reserve = control / ratio - loaded_dry
        if reserve < -1e-8:
            raise ValueError(f"Return departure requires at least {loaded_dry * ratio:.3f} kg "
                             f"before reserves, above the {control:g} kg control mass.")
        reserve = max(0.0, reserve)
    terminal_mass = loaded_dry + reserve
    if entry is None:
        terminal_dv = 1000 * (approach_speed - math.sqrt(mu / radius))
        terminal_fuel = propellant(loaded_dry, terminal_dv, spec["earth_capture_isp_s"])
        terminal_key = "earth_capture"
        delivery = {
            "destination": "earth_circular_orbit",
            "vehicle_mass_after_earth_capture_kg": loaded_dry,
            "vehicle_mass_before_earth_capture_kg": loaded_dry + terminal_fuel,
        }
    else:
        terminal_dv = entry["carrier_diversion_delta_v_allowance_m_s"]
        terminal_key = "carrier_flyby"
        # Conservatively size the diversion allowance while still carrying the capsule.
        terminal_fuel = propellant(terminal_mass, terminal_dv, entry["carrier_diversion_isp_s"])
        delivery = {
            "destination": "earth_ground_recovery",
            "entry_interface_altitude_km": altitude,
            "entry_inertial_speed_km_s": approach_speed,
            "earth_orbit_capture_propellant_kg": 0,
            "carrier_dry_kg": spec["vehicle_hardware_excluding_capsule_kg"],
            "vehicle_mass_before_entry_separation_kg": terminal_mass + terminal_fuel,
        }
    cruise_fuel = propellant(terminal_mass + terminal_fuel, cruise_dv, spec["cruise_isp_s"])
    departure_fuel = propellant(terminal_mass + terminal_fuel + cruise_fuel, departure_dv, spec["surface_departure_isp_s"])
    wet_loaded = terminal_mass + terminal_fuel + cruise_fuel + departure_fuel
    propellants = {"surface_departure": departure_fuel, "return_cruise": cruise_fuel, terminal_key: terminal_fuel}
    if control is not None:
        propellants["held_reserve"] = reserve
        delivery["surface_departure_control_mass_kg"] = control
        delivery["minimum_departure_without_reserve_kg"] = loaded_dry * ratio
    parts = return_mount_geometry(platform, spec)
    valid_envelopes = all(0 < cargo < vehicle for cargo, vehicle in zip(
        spec["capsule_size_mm"], spec["vehicle_size_mm"], strict=True
    ))
    if not valid_envelopes:
        raise ValueError("Sample capsule must fit inside the allocated return vehicle envelope.")
    return {
        "maturity": "concept_mass_and_envelope_only",
        **delivery,
        "loaded_sample_package_kg": loaded_package,
        "loaded_capsule_kg": loaded_capsule,
        "empty_vehicle_dry_kg": loaded_dry - spec["sample_kg"],
        "vehicle_mass_at_surface_departure_kg": wet_loaded,
        "vehicle_mass_carried_outbound_kg": wet_loaded - spec["sample_kg"],
        "platform_mount_kg": spec["mount_mass_kg"],
        "delta_v_m_s": {"surface_departure": departure_dv, "return_cruise": cruise_dv, terminal_key: terminal_dv},
        "propellant_kg": propellants,
        "mount_center_mm": parts["sample_return_mount"][1],
        "vehicle_center_mm": parts["sample_return_vehicle"][1],
    }

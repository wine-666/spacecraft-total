import copy
import math
from typing import Any

from spacecraft_design.integration.product_interface_budget import set_nested


LIGHT_SPEED_M_S = 299792458.0
BOLTZMANN_DBW_K_HZ = -228.6


class TelecomLinkBudgetEvaluator:
    def derive_contract(self, mission_config: dict[str, Any]) -> dict[str, Any]:
        telecom = mission_config.get("budgets", {}).get("telecom", {})
        operations = mission_config.get("operations", {}).get("assumptions", {})
        data_rate_mbps = telecom.get(
            "downlink_information_rate_mbps",
            operations.get("downlink_effective_rate_mbps"),
        )
        required_keys = (
            "frequency_ghz",
            "distance_km",
            "transmit_power_w",
            "required_eb_n0_db",
        )
        if data_rate_mbps is None or any(key not in telecom for key in required_keys):
            return {
                "status": "not_applicable",
                "model": "legacy_received_power_threshold",
                "reason": "rate_eb_n0_link_contract_incomplete",
            }
        data_rate_bps = self._positive_value(data_rate_mbps, "data_rate_mbps") * 1.0e6
        frequency_ghz = self._positive(telecom, "frequency_ghz")
        distance_km = self._positive(telecom, "distance_km")
        transmit_power_w = self._positive(telecom, "transmit_power_w")
        required_eb_n0_db = self._positive(telecom, "required_eb_n0_db")
        required_margin_db = self._nonnegative(
            telecom, "required_margin_db", default=0.0
        )
        receiver_g_over_t_db_k = telecom.get("receiver_g_over_t_db_k")
        if receiver_g_over_t_db_k is None:
            receiver_gain_dbi = self._positive(telecom, "rx_antenna_gain_dbi")
            noise_temperature_k = self._positive(
                telecom, "receiver_system_noise_temperature_k"
            )
            receiver_g_over_t_db_k = receiver_gain_dbi - 10.0 * math.log10(
                noise_temperature_k
            )
        else:
            receiver_g_over_t_db_k = float(receiver_g_over_t_db_k)
            if not math.isfinite(receiver_g_over_t_db_k):
                raise ValueError("invalid receiver G/T")
            noise_temperature_k = telecom.get("receiver_system_noise_temperature_k")
        wavelength_m = LIGHT_SPEED_M_S / (frequency_ghz * 1.0e9)
        distance_m = distance_km * 1000.0
        free_space_loss_db = 20.0 * math.log10(
            4.0 * math.pi * distance_m / wavelength_m
        )
        atmospheric_loss_db = self._nonnegative(
            telecom, "atmospheric_loss_db", default=0.0
        )
        polarization_loss_db = self._nonnegative(
            telecom, "polarization_loss_db", default=0.0
        )
        implementation_loss_db = self._nonnegative(
            telecom, "implementation_loss_db", default=0.0
        )
        other_path_loss_db = self._nonnegative(
            telecom, "other_path_loss_db", default=0.0
        )
        weather_availability_margin_db = self._nonnegative(
            telecom, "weather_availability_margin_db", default=0.0
        )
        total_non_pointing_loss_db = (
            atmospheric_loss_db
            + polarization_loss_db
            + implementation_loss_db
            + other_path_loss_db
            + weather_availability_margin_db
        )
        transmit_power_dbw = 10.0 * math.log10(transmit_power_w)
        required_effective_tx_gain_dbi = (
            required_eb_n0_db
            + required_margin_db
            + 10.0 * math.log10(data_rate_bps)
            + free_space_loss_db
            + total_non_pointing_loss_db
            - transmit_power_dbw
            - float(receiver_g_over_t_db_k)
            + BOLTZMANN_DBW_K_HZ
        )
        return {
            "status": "derived",
            "model": "rate_eb_n0_g_over_t",
            "data_rate_mbps": round(data_rate_bps / 1.0e6, 9),
            "data_rate_db_hz": round(10.0 * math.log10(data_rate_bps), 9),
            "frequency_ghz": round(frequency_ghz, 9),
            "distance_km": round(distance_km, 9),
            "transmit_power_w": round(transmit_power_w, 9),
            "transmit_power_dbw": round(transmit_power_dbw, 9),
            "receiver_gain_dbi": telecom.get("rx_antenna_gain_dbi"),
            "receiver_system_noise_temperature_k": noise_temperature_k,
            "receiver_g_over_t_db_k": round(float(receiver_g_over_t_db_k), 9),
            "required_eb_n0_db": round(required_eb_n0_db, 9),
            "required_margin_db": round(required_margin_db, 9),
            "free_space_loss_db": round(free_space_loss_db, 9),
            "atmospheric_loss_db": round(atmospheric_loss_db, 9),
            "polarization_loss_db": round(polarization_loss_db, 9),
            "implementation_loss_db": round(implementation_loss_db, 9),
            "other_path_loss_db": round(other_path_loss_db, 9),
            "weather_availability_margin_db": round(
                weather_availability_margin_db, 9
            ),
            "total_non_pointing_loss_db": round(total_non_pointing_loss_db, 9),
            "required_effective_tx_gain_dbi": round(
                required_effective_tx_gain_dbi, 9
            ),
        }

    def evaluate(
        self, mission_config: dict[str, Any], effective_tx_gain_dbi: float
    ) -> dict[str, Any]:
        contract = self.derive_contract(mission_config)
        if contract["status"] != "derived":
            return contract
        carrier_to_noise_density_db_hz = (
            contract["transmit_power_dbw"]
            + effective_tx_gain_dbi
            - contract["free_space_loss_db"]
            - contract["total_non_pointing_loss_db"]
            + contract["receiver_g_over_t_db_k"]
            - BOLTZMANN_DBW_K_HZ
        )
        achieved_eb_n0_db = (
            carrier_to_noise_density_db_hz - contract["data_rate_db_hz"]
        )
        link_margin_db = achieved_eb_n0_db - contract["required_eb_n0_db"]
        maximum_supported_rate_mbps = 10.0 ** (
            (
                carrier_to_noise_density_db_hz
                - contract["required_eb_n0_db"]
                - contract["required_margin_db"]
            )
            / 10.0
        ) / 1.0e6
        return {
            **contract,
            "status": (
                "pass"
                if link_margin_db >= contract["required_margin_db"]
                else "fail"
            ),
            "effective_tx_gain_dbi": round(effective_tx_gain_dbi, 9),
            "carrier_to_noise_density_db_hz": round(
                carrier_to_noise_density_db_hz, 9
            ),
            "achieved_eb_n0_db": round(achieved_eb_n0_db, 9),
            "link_margin_db": round(link_margin_db, 9),
            "maximum_supported_rate_mbps": round(maximum_supported_rate_mbps, 9),
        }

    @staticmethod
    def _positive(payload: dict[str, Any], key: str) -> float:
        if key not in payload:
            raise ValueError(f"missing physical link value: {key}")
        return TelecomLinkBudgetEvaluator._positive_value(payload[key], key)

    @staticmethod
    def _positive_value(value: Any, key: str) -> float:
        if not isinstance(value, (int, float)) or not math.isfinite(float(value)) or value <= 0:
            raise ValueError(f"invalid positive physical link value: {key}")
        return float(value)

    @staticmethod
    def _nonnegative(
        payload: dict[str, Any], key: str, *, default: float
    ) -> float:
        value = payload.get(key, default)
        if not isinstance(value, (int, float)) or not math.isfinite(float(value)) or value < 0:
            raise ValueError(f"invalid nonnegative physical link value: {key}")
        return float(value)


class TelecomAntennaGeometryEvaluator:
    def evaluate(self, mission_config: dict[str, Any]) -> dict[str, Any]:
        telecom = mission_config.get("budgets", {}).get("telecom", {})
        architecture = telecom.get("antenna_architecture")
        if architecture in {None, "none", "not_applicable"}:
            return self._result(
                mission_config,
                status="not_applicable",
                gate="not_applicable",
                reason="mission_declares_no_physical_high_gain_antenna_architecture",
            )
        if architecture != "parabolic_reflector":
            return self._result(
                mission_config,
                status="rejected",
                gate="blocked",
                reason="unsupported_high_gain_antenna_architecture",
            )
        try:
            frequency_ghz = self._positive(telecom, "frequency_ghz")
            legacy_requested_gain_dbi = self._positive(
                telecom, "tx_antenna_gain_dbi"
            )
            link_contract = TelecomLinkBudgetEvaluator().derive_contract(
                mission_config
            )
            link_required_gain_dbi = float(
                link_contract.get(
                    "required_effective_tx_gain_dbi", legacy_requested_gain_dbi
                )
            )
            minimum_physical_gain = telecom.get("minimum_physical_tx_gain_dbi")
            if minimum_physical_gain is not None:
                minimum_physical_gain = self._positive(
                    telecom, "minimum_physical_tx_gain_dbi"
                )
                requested_gain_dbi = max(
                    link_required_gain_dbi, minimum_physical_gain
                )
                gain_requirement_source = (
                    "rate_eb_n0_link_contract_with_physical_gain_floor"
                )
            else:
                requested_gain_dbi = link_required_gain_dbi
                gain_requirement_source = (
                    "rate_eb_n0_link_contract"
                    if link_contract["status"] == "derived"
                    else "declared_tx_antenna_gain"
                )
            robustness_gain_reserve_db = self._nonnegative_optional(
                telecom, "antenna_robustness_gain_reserve_db", 0.0
            )
            requested_gain_dbi += robustness_gain_reserve_db
            aperture_efficiency = self._fraction(telecom, "antenna_aperture_efficiency")
            diameter_margin_fraction = self._nonnegative(
                telecom, "antenna_diameter_margin_fraction"
            )
            diameter_increment_mm = self._positive(
                telecom, "antenna_diameter_increment_mm"
            )
            focal_ratio = self._positive(telecom, "antenna_focal_ratio")
            pointing_error_deg = self._positive(
                telecom, "maximum_antenna_pointing_error_deg"
            )
            pointing_safety_factor = self._positive(
                telecom, "antenna_pointing_safety_factor"
            )
            reflector_areal_density = self._positive(
                telecom, "reflector_areal_density_kg_m2"
            )
            feed_and_gimbal_mass_kg = self._positive(
                telecom, "feed_and_gimbal_mass_kg"
            )
            maximum_stowed_protrusion_mm = self._positive(
                telecom, "maximum_stowed_antenna_protrusion_mm"
            )
            deployment_mode = telecom.get(
                "antenna_deployment_mode", "body_mounted_gimbal_parked"
            )
            source_ids = telecom.get("antenna_assumption_source_ids")
            if not isinstance(source_ids, list) or not source_ids or not all(
                isinstance(source, str) and source.strip() for source in source_ids
            ):
                raise ValueError("antenna sizing assumptions require source identifiers")
            wavelength_m = LIGHT_SPEED_M_S / (frequency_ghz * 1.0e9)
            requested_gain_linear = 10.0 ** (requested_gain_dbi / 10.0)
            required_diameter_m = wavelength_m / math.pi * math.sqrt(
                requested_gain_linear / aperture_efficiency
            )
            selected_diameter_mm = math.ceil(
                required_diameter_m
                * 1000.0
                * (1.0 + diameter_margin_fraction)
                / diameter_increment_mm
            ) * diameter_increment_mm
            required_pointing_allowance_deg = (
                pointing_error_deg * pointing_safety_factor
            )
            adcs_pointing_estimate_deg = float(
                mission_config.get("budgets", {})
                .get("adcs", {})
                .get("antenna_pointing_estimate_deg", pointing_error_deg)
            )
            if (
                not math.isfinite(adcs_pointing_estimate_deg)
                or adcs_pointing_estimate_deg < 0.0
            ):
                raise ValueError("invalid ADCS antenna pointing estimate")
            design_pointing_offset_deg = (
                max(pointing_error_deg, adcs_pointing_estimate_deg)
                * pointing_safety_factor
            )
            fixed_rf_loss_db = self._nonnegative_optional(
                telecom, "antenna_fixed_rf_loss_db", 0.0
            )
            for _ in range(1000):
                selected_diameter_m = selected_diameter_mm / 1000.0
                achieved_gain_linear = aperture_efficiency * (
                    math.pi * selected_diameter_m / wavelength_m
                ) ** 2
                achieved_gain_dbi = 10.0 * math.log10(achieved_gain_linear)
                half_power_beamwidth_deg = (
                    70.0 * wavelength_m / selected_diameter_m
                )
                pointing_allowance_deg = half_power_beamwidth_deg / 2.0
                pointing_loss_db = 12.0 * (
                    design_pointing_offset_deg / half_power_beamwidth_deg
                ) ** 2
                effective_tx_gain_dbi = (
                    achieved_gain_dbi - pointing_loss_db - fixed_rf_loss_db
                )
                if (
                    effective_tx_gain_dbi >= requested_gain_dbi
                    and pointing_allowance_deg >= required_pointing_allowance_deg
                ):
                    break
                selected_diameter_mm += diameter_increment_mm
            else:
                raise ValueError("antenna diameter iteration did not converge")
            effective_eirp_dbw = (
                10.0 * math.log10(self._positive(telecom, "transmit_power_w"))
                + effective_tx_gain_dbi
            )
            focal_length_mm = focal_ratio * selected_diameter_mm
            reflector_depth_mm = selected_diameter_mm**2 / (
                16.0 * focal_length_mm
            )
            projected_area_m2 = math.pi * selected_diameter_m**2 / 4.0
            estimated_mass_kg = (
                projected_area_m2 * reflector_areal_density
                + feed_and_gimbal_mass_kg
            )
            allocated_telecom_mass_kg = self._positive(
                mission_config["budgets"]["mass"]["subsystems_kg"], "telecom"
            )
            feed_envelope_length_mm = max(
                28.0, min(60.0, 0.16 * selected_diameter_mm)
            )
            deployed_protrusion_mm = (
                focal_length_mm
                + float(telecom.get("gimbal_stack_depth_mm", 30.0))
                + feed_envelope_length_mm / 2.0
            )
            if deployment_mode == "deployable_dual_axis_reflector":
                estimated_stowed_protrusion_mm = self._positive(
                    telecom, "stowed_reflector_stack_depth_mm"
                )
            else:
                estimated_stowed_protrusion_mm = deployed_protrusion_mm
            checks = [
                self._check(
                    "antenna_gain",
                    achieved_gain_dbi >= requested_gain_dbi,
                    achieved_gain_dbi,
                    requested_gain_dbi,
                    "dBi",
                    "minimum",
                ),
                self._check(
                    "antenna_pointing_beamwidth",
                    pointing_allowance_deg >= required_pointing_allowance_deg,
                    pointing_allowance_deg,
                    required_pointing_allowance_deg,
                    "deg",
                    "minimum",
                ),
                self._check(
                    "antenna_adcs_pointing_consistency",
                    adcs_pointing_estimate_deg <= pointing_error_deg,
                    adcs_pointing_estimate_deg,
                    pointing_error_deg,
                    "deg",
                    "maximum",
                ),
                self._check(
                    "antenna_effective_gain_after_pointing_loss",
                    effective_tx_gain_dbi >= requested_gain_dbi,
                    effective_tx_gain_dbi,
                    requested_gain_dbi,
                    "dBi",
                    "minimum",
                ),
                self._check(
                    "antenna_mass_allocation",
                    estimated_mass_kg <= allocated_telecom_mass_kg,
                    estimated_mass_kg,
                    allocated_telecom_mass_kg,
                    "kg",
                    "maximum",
                ),
                self._check(
                    "antenna_stowed_protrusion",
                    estimated_stowed_protrusion_mm <= maximum_stowed_protrusion_mm,
                    estimated_stowed_protrusion_mm,
                    maximum_stowed_protrusion_mm,
                    "mm",
                    "maximum",
                ),
            ]
            failed = [item for item in checks if item["status"] == "fail"]
            if failed:
                return {
                    **self._result(
                        mission_config,
                        status="rejected",
                        gate="blocked",
                        reason="high_gain_antenna_physics_gate_failed",
                    ),
                    "checks": checks,
                    "failed_checks": failed,
                }
            geometry = {
                "geometry_id": (
                    f"parabolic_reflector_{selected_diameter_mm:.0f}mm_"
                    f"{frequency_ghz:g}ghz"
                ),
                "architecture": architecture,
                "frequency_ghz": round(frequency_ghz, 9),
                "wavelength_mm": round(wavelength_m * 1000.0, 9),
                "requested_gain_dbi": round(requested_gain_dbi, 9),
                "robustness_gain_reserve_db": round(
                    robustness_gain_reserve_db, 9
                ),
                "legacy_requested_gain_dbi": round(legacy_requested_gain_dbi, 9),
                "link_required_gain_dbi": round(link_required_gain_dbi, 9),
                "minimum_physical_tx_gain_dbi": minimum_physical_gain,
                "gain_requirement_source": gain_requirement_source,
                "link_contract": link_contract,
                "achieved_gain_dbi": round(achieved_gain_dbi, 9),
                "aperture_efficiency": aperture_efficiency,
                "required_diameter_mm": round(required_diameter_m * 1000.0, 9),
                "selected_diameter_mm": round(selected_diameter_mm, 9),
                "focal_ratio": focal_ratio,
                "focal_length_mm": round(focal_length_mm, 9),
                "reflector_depth_mm": round(reflector_depth_mm, 9),
                "half_power_beamwidth_deg": round(half_power_beamwidth_deg, 9),
                "pointing_allowance_deg": round(pointing_allowance_deg, 9),
                "required_pointing_allowance_deg": round(
                    required_pointing_allowance_deg, 9
                ),
                "adcs_pointing_estimate_deg": round(adcs_pointing_estimate_deg, 9),
                "design_pointing_offset_deg": round(design_pointing_offset_deg, 9),
                "pointing_loss_model": "12_times_normalized_hpbw_offset_squared",
                "pointing_loss_db": round(pointing_loss_db, 9),
                "fixed_rf_loss_db": round(fixed_rf_loss_db, 9),
                "effective_tx_gain_dbi": round(effective_tx_gain_dbi, 9),
                "effective_eirp_dbw": round(effective_eirp_dbw, 9),
                "projected_area_m2": round(projected_area_m2, 9),
                "estimated_mass_kg": round(estimated_mass_kg, 9),
                "allocated_telecom_mass_kg": round(allocated_telecom_mass_kg, 9),
                "estimated_stowed_protrusion_mm": round(
                    estimated_stowed_protrusion_mm, 9
                ),
                "deployed_protrusion_mm": round(deployed_protrusion_mm, 9),
                "feed_envelope_length_mm": round(feed_envelope_length_mm, 9),
                "maximum_stowed_protrusion_mm": maximum_stowed_protrusion_mm,
                "reflector_material": telecom.get(
                    "reflector_material",
                    "cfrp_aluminum_honeycomb_rf_reflector",
                ),
                "feed_material": telecom.get(
                    "feed_material", "aluminum_copper_ka_band_feed"
                ),
                "mounting_face": telecom.get("antenna_mounting_face", "negative_y"),
                "deployment_mode": deployment_mode,
                "source_ids": list(source_ids),
                "checks": checks,
            }
            candidate = copy.deepcopy(mission_config)
            set_nested(candidate, "telecom_antenna_geometry", geometry)
            return {
                **self._result(
                    candidate,
                    status="applied",
                    gate="pass",
                    reason="high_gain_antenna_aperture_pointing_mass_and_stowage_closed",
                ),
                **geometry,
                "failed_checks": [],
                "transaction_status": "committed_pending_cad_verification",
            }
        except (KeyError, TypeError, ValueError, ZeroDivisionError) as exc:
            return {
                **self._result(
                    mission_config,
                    status="rejected",
                    gate="blocked",
                    reason="invalid_high_gain_antenna_contract",
                ),
                "finding": str(exc),
            }

    @staticmethod
    def _positive(payload: dict[str, Any], key: str) -> float:
        value = payload.get(key)
        if not isinstance(value, (int, float)) or not math.isfinite(float(value)) or value <= 0:
            raise ValueError(f"invalid positive antenna value: {key}")
        return float(value)

    @staticmethod
    def _nonnegative(payload: dict[str, Any], key: str) -> float:
        value = payload.get(key)
        if not isinstance(value, (int, float)) or not math.isfinite(float(value)) or value < 0:
            raise ValueError(f"invalid nonnegative antenna value: {key}")
        return float(value)

    @staticmethod
    def _nonnegative_optional(
        payload: dict[str, Any], key: str, default: float
    ) -> float:
        value = payload.get(key, default)
        if (
            not isinstance(value, (int, float))
            or not math.isfinite(float(value))
            or value < 0
        ):
            raise ValueError(f"invalid optional nonnegative antenna value: {key}")
        return float(value)

    @classmethod
    def _fraction(cls, payload: dict[str, Any], key: str) -> float:
        value = cls._positive(payload, key)
        if value > 1.0:
            raise ValueError(f"antenna fraction exceeds one: {key}")
        return value

    @staticmethod
    def _check(
        check_id: str,
        passed: bool,
        actual: float,
        limit: float,
        unit: str,
        comparison: str,
    ) -> dict[str, Any]:
        return {
            "check_id": check_id,
            "status": "pass" if passed else "fail",
            "actual": round(float(actual), 9),
            "limit": round(float(limit), 9),
            "unit": unit,
            "comparison": comparison,
        }

    @staticmethod
    def _result(
        selected_config: dict[str, Any], *, status: str, gate: str, reason: str
    ) -> dict[str, Any]:
        return {
            "agent": "TelecomAntennaAgent",
            "status": status,
            "release_gate_status": gate,
            "reason": reason,
            "transaction_status": "noop",
            "checks": [],
            "failed_checks": [],
            "selected_config": copy.deepcopy(selected_config),
            "policy": (
                "High-gain antenna aperture, beamwidth, pointing, mass allocation, "
                "focal geometry, and stowed protrusion must close before CAD release."
            ),
        }

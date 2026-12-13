import math
from typing import Any

from spacecraft_design.engineering.celestial_environment import REGISTRY, get_celestial_body

BODY_DEFAULTS = REGISTRY.orbit_defaults()


class AnalyticalOrbitEnvironment:
    def generate(self, mission_config: dict[str, Any]) -> dict[str, Any]:
        scenario = mission_config["scenario"]
        operations = mission_config["operations"]
        environment = operations["environment"]
        body = {
            **get_celestial_body(scenario["central_body"]),
            **environment.get("body", {}),
        }
        orbit = environment["orbit"]
        radius_km = float(body["radius_km"]) + float(orbit["altitude_km"])
        computed_period_min = (
            2.0 * math.pi * math.sqrt(radius_km**3 / float(body["mu_km3_s2"])) / 60.0
        )
        period_min = int(operations["assumptions"]["orbit_period_min"])
        samples = [
            self._position_eci(radius_km, orbit, minute, computed_period_min)
            for minute in range(period_min)
        ]
        eclipse_mask = [
            self._in_cylindrical_shadow(
                position,
                environment.get("sun_direction_eci", [1.0, 0.0, 0.0]),
                float(body["radius_km"]),
            )
            for position in samples
        ]
        window_sets: dict[str, list[list[int]]] = {}
        for target in environment.get("surface_targets", []):
            mask = [
                self._surface_visible(
                    position,
                    minute,
                    target,
                    body,
                )
                for minute, position in enumerate(samples)
            ]
            window_sets[target["id"]] = self._mask_to_windows(mask)
        for observer in environment.get("external_observers", []):
            mask = [
                self._external_visible(
                    position,
                    observer["position_eci_km"],
                    float(body["radius_km"]),
                )
                for position in samples
            ]
            window_sets[observer["id"]] = self._mask_to_windows(mask)

        opportunities = []
        for request in operations["schedule"].get("opportunity_sources", []):
            opportunities.append(
                {
                    "mode": request["mode"],
                    "duration_min": int(request["duration_min"]),
                    "priority": int(request.get("priority", 0)),
                    "windows": window_sets.get(request["source_id"], []),
                    "source_id": request["source_id"],
                    **(
                        {"after_mode": request["after_mode"]}
                        if request.get("after_mode")
                        else {}
                    ),
                }
            )
        return {
            "model": "analytical_circular_two_body",
            "maturity": "analysis_assumption",
            "central_body": scenario["central_body"],
            "computed_orbit_period_min": round(computed_period_min, 3),
            "configured_orbit_period_min": period_min,
            "period_error_percent": round(
                (period_min - computed_period_min) / computed_period_min * 100.0, 3
            ),
            "period_error_abs_percent": round(
                abs(period_min - computed_period_min) / computed_period_min * 100.0,
                3,
            ),
            "window_sets": window_sets,
            "eclipse_windows": self._mask_to_windows(eclipse_mask),
            "eclipse_mask": eclipse_mask,
            "opportunities": opportunities,
        }

    @staticmethod
    def _position_eci(
        radius_km: float,
        orbit: dict[str, Any],
        minute: int,
        period_min: float,
    ) -> tuple[float, float, float]:
        inclination = math.radians(float(orbit["inclination_deg"]))
        raan = math.radians(float(orbit.get("raan_deg", 0.0)))
        argument = math.radians(float(orbit.get("argument_latitude_deg", 0.0)))
        argument += 2.0 * math.pi * minute / period_min
        orbital = (radius_km * math.cos(argument), radius_km * math.sin(argument), 0.0)
        x1 = orbital[0]
        y1 = orbital[1] * math.cos(inclination)
        z1 = orbital[1] * math.sin(inclination)
        return (
            x1 * math.cos(raan) - y1 * math.sin(raan),
            x1 * math.sin(raan) + y1 * math.cos(raan),
            z1,
        )

    @staticmethod
    def _surface_visible(
        satellite: tuple[float, float, float],
        minute: int,
        target: dict[str, Any],
        body: dict[str, Any],
    ) -> bool:
        latitude = math.radians(float(target["latitude_deg"]))
        longitude = math.radians(float(target["longitude_deg"]))
        longitude += 2.0 * math.pi * minute / float(body["rotation_period_min"])
        radius = float(body["radius_km"])
        surface = (
            radius * math.cos(latitude) * math.cos(longitude),
            radius * math.cos(latitude) * math.sin(longitude),
            radius * math.sin(latitude),
        )
        line = tuple(satellite[index] - surface[index] for index in range(3))
        elevation_sine = AnalyticalOrbitEnvironment._dot(line, surface) / (
            AnalyticalOrbitEnvironment._norm(line) * radius
        )
        minimum = math.sin(math.radians(float(target.get("minimum_elevation_deg", 0.0))))
        return elevation_sine >= minimum

    @staticmethod
    def _external_visible(
        satellite: tuple[float, float, float],
        observer: list[float],
        body_radius_km: float,
    ) -> bool:
        direction = tuple(float(observer[index]) - satellite[index] for index in range(3))
        length_squared = AnalyticalOrbitEnvironment._dot(direction, direction)
        projection = -AnalyticalOrbitEnvironment._dot(satellite, direction) / length_squared
        projection = min(1.0, max(0.0, projection))
        closest = tuple(
            satellite[index] + projection * direction[index] for index in range(3)
        )
        return AnalyticalOrbitEnvironment._norm(closest) > body_radius_km

    @staticmethod
    def _in_cylindrical_shadow(
        position: tuple[float, float, float],
        sun_direction: list[float],
        body_radius_km: float,
    ) -> bool:
        norm = math.sqrt(sum(float(value) ** 2 for value in sun_direction))
        sun = tuple(float(value) / norm for value in sun_direction)
        parallel = AnalyticalOrbitEnvironment._dot(position, sun)
        perpendicular = tuple(position[index] - parallel * sun[index] for index in range(3))
        return parallel < 0.0 and AnalyticalOrbitEnvironment._norm(perpendicular) < body_radius_km

    @staticmethod
    def _mask_to_windows(mask: list[bool]) -> list[list[int]]:
        windows = []
        start = None
        for index, active in enumerate(mask + [False]):
            if active and start is None:
                start = index
            elif not active and start is not None:
                windows.append([start, index])
                start = None
        return windows

    @staticmethod
    def _dot(left: tuple[float, ...], right: tuple[float, ...]) -> float:
        return sum(a * b for a, b in zip(left, right))

    @staticmethod
    def _norm(vector: tuple[float, ...]) -> float:
        return math.sqrt(AnalyticalOrbitEnvironment._dot(vector, vector))

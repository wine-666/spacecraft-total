from pathlib import Path
from typing import Any

import yaml

from spacecraft_design.integration.settings import PROJECT_ROOT
from spacecraft_design.integration.config_registry import config_by_id


DEFAULT_BODY_CONFIG = config_by_id("integration.celestial_bodies")


class CelestialBodyRegistry:
    def __init__(self, config_path: Path = DEFAULT_BODY_CONFIG) -> None:
        payload = yaml.safe_load(config_path.read_text(encoding="utf-8"))
        self.bodies = payload["celestial_bodies"]
        self._validate()

    def get(self, body_id: str) -> dict[str, Any]:
        if body_id not in self.bodies:
            raise ValueError(
                f"Unsupported central body: {body_id}; "
                f"available={sorted(self.bodies)}"
            )
        return dict(self.bodies[body_id])

    def orbit_defaults(self) -> dict[str, dict[str, float]]:
        keys = ("radius_km", "mu_km3_s2", "rotation_period_min")
        return {
            body_id: {key: float(body[key]) for key in keys}
            for body_id, body in self.bodies.items()
        }

    def _validate(self) -> None:
        positive_fields = (
            "radius_km",
            "mu_km3_s2",
            "rotation_period_min",
            "minimum_concept_orbit_altitude_km",
        )
        for body_id, body in self.bodies.items():
            missing = [field for field in positive_fields if field not in body]
            if missing:
                raise ValueError(f"Celestial body {body_id} missing {missing}")
            if any(float(body[field]) <= 0.0 for field in positive_fields):
                raise ValueError(
                    f"Celestial body {body_id} has non-positive physical data"
                )
            if not body.get("gmat_body_name") or not body.get(
                "gmat_coordinate_system"
            ):
                raise ValueError(f"Celestial body {body_id} lacks GMAT mapping")


REGISTRY = CelestialBodyRegistry()


def get_celestial_body(body_id: str) -> dict[str, Any]:
    return REGISTRY.get(body_id)

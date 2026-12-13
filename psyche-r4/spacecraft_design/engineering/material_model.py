import math
from pathlib import Path
from typing import Any

import yaml

from spacecraft_design.integration.settings import PROJECT_ROOT
from spacecraft_design.integration.config_registry import config_by_id


MATERIAL_LIBRARY_PATH = config_by_id("integration.materials")


class MaterialModelEvaluator:
    def evaluate(
        self,
        mission_config: dict[str, Any],
        fallback_modulus_gpa: float,
        fallback_allowable_mpa: float,
    ) -> dict[str, Any]:
        model = mission_config.get("platform", {}).get("material_model", {})
        if not model:
            return {
                "mode": "single_material_fallback",
                "primary_material": "configured_baseline",
                "base_elastic_modulus_gpa": fallback_modulus_gpa,
                "base_allowable_stress_mpa": fallback_allowable_mpa,
                "base_yield_strength_mpa": fallback_allowable_mpa,
                "base_ultimate_strength_mpa": 1.15 * fallback_allowable_mpa,
                "base_compressive_allowable_mpa": fallback_allowable_mpa,
                "base_shear_allowable_mpa": fallback_allowable_mpa / math.sqrt(3.0),
                "poisson_ratio": 0.33,
                "stiffness_retention": 1.0,
                "strength_retention": 1.0,
                "equivalent_elastic_modulus_gpa": fallback_modulus_gpa,
                "equivalent_allowable_stress_mpa": fallback_allowable_mpa,
                "equivalent_yield_strength_mpa": fallback_allowable_mpa,
                "equivalent_ultimate_strength_mpa": 1.15 * fallback_allowable_mpa,
                "equivalent_compressive_allowable_mpa": fallback_allowable_mpa,
                "equivalent_shear_allowable_mpa": fallback_allowable_mpa / math.sqrt(3.0),
                "stiffness_factors": {},
                "strength_factors": {},
                "component_material_properties": {},
            }

        library = yaml.safe_load(
            Path(MATERIAL_LIBRARY_PATH).read_text(encoding="utf-8")
        )["materials"]
        assignments = model["component_materials"]
        missing = sorted(set(assignments.values()) - set(library))
        if missing:
            raise ValueError(f"Unknown component materials: {missing}")
        primary_material = assignments["structure"]
        primary = library[primary_material]
        stiffness_factors = {
            name: float(value)
            for name, value in model["stiffness_factors"].items()
        }
        strength_factors = {
            name: float(value)
            for name, value in model["strength_factors"].items()
        }
        for name, value in {**stiffness_factors, **strength_factors}.items():
            if not 0.0 < value <= 1.0:
                raise ValueError(
                    f"Material retention factor must be in (0, 1]: {name}={value}"
                )
        stiffness_retention = math.prod(stiffness_factors.values())
        strength_retention = math.prod(strength_factors.values())
        component_properties = {
            category: {
                "material": material,
                **library[material],
            }
            for category, material in assignments.items()
        }
        base_yield_strength_mpa = float(
            primary.get("yield_strength_mpa", primary["allowable_stress_mpa"])
        )
        base_ultimate_strength_mpa = float(
            primary.get(
                "ultimate_strength_mpa", 1.15 * base_yield_strength_mpa
            )
        )
        base_compressive_allowable_mpa = float(
            primary.get("compressive_allowable_mpa", base_yield_strength_mpa)
        )
        base_shear_allowable_mpa = float(
            primary.get(
                "shear_allowable_mpa",
                base_yield_strength_mpa / math.sqrt(3.0),
            )
        )
        return {
            "mode": "traceable_mixed_material_equivalent",
            "library_path": str(MATERIAL_LIBRARY_PATH),
            "primary_material": primary_material,
            "base_elastic_modulus_gpa": float(primary["elastic_modulus_gpa"]),
            "base_allowable_stress_mpa": float(
                primary["allowable_stress_mpa"]
            ),
            "base_yield_strength_mpa": base_yield_strength_mpa,
            "base_ultimate_strength_mpa": base_ultimate_strength_mpa,
            "base_compressive_allowable_mpa": base_compressive_allowable_mpa,
            "base_shear_allowable_mpa": base_shear_allowable_mpa,
            "poisson_ratio": float(primary.get("poisson_ratio", 0.33)),
            "stiffness_retention": round(stiffness_retention, 9),
            "strength_retention": round(strength_retention, 9),
            "equivalent_elastic_modulus_gpa": round(
                float(primary["elastic_modulus_gpa"]) * stiffness_retention,
                9,
            ),
            "equivalent_allowable_stress_mpa": round(
                float(primary["allowable_stress_mpa"]) * strength_retention,
                9,
            ),
            "equivalent_yield_strength_mpa": round(
                base_yield_strength_mpa * strength_retention, 9
            ),
            "equivalent_ultimate_strength_mpa": round(
                base_ultimate_strength_mpa * strength_retention, 9
            ),
            "equivalent_compressive_allowable_mpa": round(
                base_compressive_allowable_mpa * strength_retention, 9
            ),
            "equivalent_shear_allowable_mpa": round(
                base_shear_allowable_mpa * strength_retention, 9
            ),
            "stiffness_factors": stiffness_factors,
            "strength_factors": strength_factors,
            "component_material_properties": component_properties,
            "minimum_material_confidence": min(
                float(value["confidence"])
                for value in component_properties.values()
            ),
        }

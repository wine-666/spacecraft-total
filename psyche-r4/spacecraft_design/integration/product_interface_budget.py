import copy
from typing import Any


def get_nested(data: dict[str, Any], path: str) -> Any:
    current: Any = data
    for part in path.split("."):
        if not isinstance(current, dict) or part not in current:
            return None
        current = current[part]
    return current


def set_nested(data: dict[str, Any], path: str, value: Any) -> None:
    current = data
    parts = path.split(".")
    for part in parts[:-1]:
        current = current.setdefault(part, {})
        if not isinstance(current, dict):
            raise ValueError(f"Cannot set nested path through scalar: {path}")
    current[parts[-1]] = value


class ProductInterfaceBudgetReconciler:
    def reconcile(
        self,
        mission_config: dict[str, Any],
        promotion: dict[str, Any],
        assembly_integration: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        contract = mission_config.get("product_evidence")
        if not contract:
            return self._result(
                mission_config,
                status="not_applicable",
                gate="not_applicable",
                transaction_status="noop",
                reason="mission_declares_no_product_evidence_contract",
            )
        approved_patches = list(promotion.get("approved_patches", []))
        if not approved_patches:
            return self._result(
                mission_config,
                status="hold",
                gate="pass_with_gaps",
                transaction_status="noop",
                reason="no_evidence_approved_product_parameters",
            )

        candidate = copy.deepcopy(mission_config)
        findings = []
        interface_patches = []
        for patch in approved_patches:
            path = patch.get("path", "")
            if not path.startswith("product_interfaces."):
                findings.append(
                    {"type": "invalid_interface_target", "path": path}
                )
                continue
            set_nested(candidate, path, patch["value"])
            interface_patches.append(dict(patch))

        allowed_prefixes = tuple(
            contract.get(
                "budget_reconciliation_allowed_target_prefixes",
                ["budgets.mass.", "budgets.power."],
            )
        )
        item_contracts = {
            item["evidence_id"]: item for item in contract.get("items", [])
        }
        approved_by_key = {
            (patch.get("evidence_id"), patch.get("attribute")): patch
            for patch in approved_patches
        }
        assemblies_by_id = {
            item["evidence_id"]: item
            for item in (assembly_integration or {}).get("assemblies", [])
            if item.get("status") == "pass"
        }
        budget_patches = []
        for evidence_id, item in item_contracts.items():
            for impact in item.get("budget_reconciliation", []):
                assembly_attribute = impact.get("assembly_attribute")
                if assembly_attribute:
                    assembly = assemblies_by_id.get(evidence_id)
                    source_value = (
                        assembly.get("aggregate_attributes", {}).get(assembly_attribute)
                        if assembly
                        else None
                    )
                    source_id = (
                        assembly.get("source_ids", [None])[0]
                        if assembly and assembly.get("source_ids")
                        else None
                    )
                    source_attribute = assembly_attribute
                else:
                    source_patch = approved_by_key.get(
                        (evidence_id, impact["attribute"])
                    )
                    if source_patch is None:
                        continue
                    source_value = source_patch.get("value")
                    source_id = source_patch.get("source_id")
                    source_attribute = impact["attribute"]
                if source_value is None:
                    continue
                target_path = impact["target_path"]
                if not target_path.startswith(allowed_prefixes):
                    findings.append(
                        {
                            "type": "budget_target_not_allowed",
                            "evidence_id": evidence_id,
                            "target_path": target_path,
                        }
                    )
                    continue
                if impact.get("mode", "minimum") != "minimum":
                    findings.append(
                        {
                            "type": "unsupported_budget_reconciliation_mode",
                            "evidence_id": evidence_id,
                            "mode": impact.get("mode"),
                        }
                    )
                    continue
                current_value = get_nested(candidate, target_path)
                factor = float(impact.get("factor", 1.0))
                fixed_allowance = float(impact.get("fixed_allowance", 0.0))
                if (
                    not isinstance(source_value, (int, float))
                    or not isinstance(current_value, (int, float))
                    or factor <= 0
                    or fixed_allowance < 0
                ):
                    findings.append(
                        {
                            "type": "invalid_budget_reconciliation_value",
                            "evidence_id": evidence_id,
                            "attribute": source_attribute,
                            "target_path": target_path,
                        }
                    )
                    continue
                required_value = float(source_value) * factor + fixed_allowance
                reconciled_value = max(float(current_value), required_value)
                set_nested(candidate, target_path, reconciled_value)
                candidate.setdefault("product_budget_minima", {})[
                    target_path
                ] = reconciled_value
                budget_patches.append(
                    {
                        "path": target_path,
                        "previous_value": current_value,
                        "value": reconciled_value,
                        "minimum_required_value": required_value,
                        "source_evidence_id": evidence_id,
                        "source_attribute": source_attribute,
                        "source_id": source_id,
                    }
                )

        mass = candidate.get("budgets", {}).get("mass", {})
        system_limit = mass.get("system_limit_kg")
        total_mass = sum(mass.get("subsystems_kg", {}).values())
        if system_limit is not None and total_mass > float(system_limit):
            findings.append(
                {
                    "type": "explicit_mass_limit_exceeded",
                    "total_mass_kg": total_mass,
                    "system_limit_kg": float(system_limit),
                }
            )

        if findings:
            return {
                **self._result(
                    mission_config,
                    status="rejected",
                    gate="blocked",
                    transaction_status="rolled_back",
                    reason="product_interface_budget_transaction_failed",
                ),
                "findings": findings,
                "attempted_interface_patches": interface_patches,
                "attempted_budget_patches": budget_patches,
            }
        return {
            **self._result(
                candidate,
                status="applied",
                gate="pass",
                transaction_status="committed_pending_downstream_verification",
                reason="approved_product_interfaces_reconciled_as_budget_minima",
            ),
            "findings": [],
            "interface_patches": interface_patches,
            "budget_patches": budget_patches,
            "downstream_reverification_required": True,
        }

    @staticmethod
    def _result(
        selected_config: dict[str, Any],
        *,
        status: str,
        gate: str,
        transaction_status: str,
        reason: str,
    ) -> dict[str, Any]:
        return {
            "agent": "ProductInterfaceBudgetAgent",
            "status": status,
            "release_gate_status": gate,
            "transaction_status": transaction_status,
            "reason": reason,
            "selected_config": copy.deepcopy(selected_config),
            "interface_patches": [],
            "budget_patches": [],
            "findings": [],
            "downstream_reverification_required": False,
            "policy": (
                "Product values enter isolated interfaces first. Budget reconciliation "
                "may only raise declared minima, never reduce allocations, and any local "
                "gate failure rolls back the complete transaction. Final physics and "
                "verification agents retain publication veto authority."
            ),
        }

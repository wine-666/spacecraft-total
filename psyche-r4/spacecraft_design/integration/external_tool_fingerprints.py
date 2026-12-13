from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any


class ExternalToolFingerprinter:
    def inspect(self, simulation_config: dict[str, Any]) -> dict[str, Any]:
        tools = self._configured_tools(simulation_config)
        records = {
            name: self._fingerprint(name, config)
            for name, config in tools.items()
        }
        active_payload = {
            name: record["sha256"]
            for name, record in records.items()
            if record["affects_results"]
        }
        inventory_payload = {
            name: {
                "path": record["path"],
                "exists": record["exists"],
                "sha256": record["sha256"],
                "declared_version": record["declared_version"],
            }
            for name, record in records.items()
        }
        return {
            "policy": (
                "Full executable hashes provide solver provenance; only enabled "
                "result-producing tools invalidate engineering simulation caches."
            ),
            "tools": records,
            "active_result_fingerprint": self._mapping_hash(active_payload),
            "inventory_fingerprint": self._mapping_hash(inventory_payload),
            "active_tool_count": sum(
                record["affects_results"] for record in records.values()
            ),
            "configured_tool_count": len(records),
        }

    @staticmethod
    def _configured_tools(
        simulation_config: dict[str, Any],
    ) -> dict[str, dict[str, Any]]:
        backends = simulation_config.get("backends", {})
        gmat = backends.get("orbit", {}).get("gmat", {})
        fem = backends.get("structure", {}).get("fem", {})
        ansys = backends.get("multiphysics", {}).get("ansys_2024_r2", {})
        tools: dict[str, dict[str, Any]] = {
            "gmat": {
                "path": gmat.get("executable"),
                "declared_version": gmat.get("declared_version"),
                "affects_results": bool(gmat.get("enabled", False)),
            },
            "gmsh": {
                "path": fem.get("gmsh_executable"),
                "declared_version": fem.get("gmsh_declared_version"),
                "affects_results": bool(fem.get("enabled", False)),
            },
            "calculix": {
                "path": fem.get("calculix_executable"),
                "declared_version": fem.get("calculix_declared_version"),
                "affects_results": bool(fem.get("enabled", False)),
            },
            "prepomax": {
                "path": fem.get("prepomax_executable"),
                "declared_version": fem.get("prepomax_declared_version"),
                "affects_results": False,
            },
        }
        ansys_enabled = bool(ansys.get("enabled", False))
        for name, key in (
            ("ansys_workbench", "workbench_executable"),
            ("ansys_mapdl", "mapdl_executable"),
            ("ansys_fluent", "fluent_executable"),
            ("ansys_spaceclaim", "spaceclaim_executable"),
        ):
            tools[name] = {
                "path": ansys.get(key),
                "declared_version": ansys.get("declared_version"),
                "affects_results": ansys_enabled,
            }
        return {
            name: config
            for name, config in tools.items()
            if config.get("path")
        }

    @staticmethod
    def _fingerprint(name: str, config: dict[str, Any]) -> dict[str, Any]:
        path = Path(str(config["path"]))
        exists = path.is_file()
        stat = path.stat() if exists else None
        return {
            "name": name,
            "path": str(path),
            "exists": exists,
            "size_bytes": stat.st_size if stat else None,
            "modified_time_ns": stat.st_mtime_ns if stat else None,
            "sha256": ExternalToolFingerprinter._file_hash(path) if exists else None,
            "declared_version": config.get("declared_version"),
            "affects_results": bool(config.get("affects_results", False)),
        }

    @staticmethod
    def _file_hash(path: Path) -> str:
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            while chunk := handle.read(1024 * 1024):
                digest.update(chunk)
        return digest.hexdigest()

    @staticmethod
    def _mapping_hash(value: Any) -> str:
        import json

        payload = json.dumps(
            value,
            ensure_ascii=True,
            sort_keys=True,
            separators=(",", ":"),
        ).encode("utf-8")
        return hashlib.sha256(payload).hexdigest()

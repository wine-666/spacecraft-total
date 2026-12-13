from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

from spacecraft_design.paths import CONFIG_ROOT, PROJECT_ROOT


DEFAULT_REGISTRY_PATH = CONFIG_ROOT / "configuration_registry.yaml"


@dataclass(frozen=True)
class ConfigurationRecord:
    config_id: str
    aliases: tuple[str, ...]
    category: str
    path: Path
    required_root_keys: tuple[str, ...]
    frozen_interface_id: str | None


class ConfigurationRegistry:
    def __init__(
        self,
        registry_path: Path = DEFAULT_REGISTRY_PATH,
        project_root: Path = PROJECT_ROOT,
    ) -> None:
        self.project_root = project_root.resolve()
        self.config_root = (self.project_root / "configs").resolve()
        self.registry_path = registry_path.resolve()
        payload = yaml.safe_load(self.registry_path.read_text(encoding="utf-8"))
        registry = payload.get("registry", {}) if isinstance(payload, dict) else {}
        self.schema_version = str(registry.get("schema_version", ""))
        if self.schema_version != "1.0":
            raise ValueError(
                f"Unsupported configuration registry schema: {self.schema_version}"
            )
        self._records: dict[str, ConfigurationRecord] = {}
        self._aliases: dict[str, str] = {}
        self._paths: dict[Path, str] = {}
        for source in registry.get("records", []):
            self._register(source)
        self._validate_coverage()
        self._validate_frozen_interfaces()

    def resolve(self, config_id_or_alias: str) -> Path:
        config_id = self._aliases.get(config_id_or_alias, config_id_or_alias)
        if config_id not in self._records:
            raise KeyError(f"Unknown configuration ID: {config_id_or_alias}")
        return self._records[config_id].path

    def record(self, config_id_or_alias: str) -> ConfigurationRecord:
        config_id = self._aliases.get(config_id_or_alias, config_id_or_alias)
        if config_id not in self._records:
            raise KeyError(f"Unknown configuration ID: {config_id_or_alias}")
        return self._records[config_id]

    def load(self, config_id_or_alias: str) -> dict[str, Any]:
        record = self.record(config_id_or_alias)
        payload = yaml.safe_load(record.path.read_text(encoding="utf-8"))
        if not isinstance(payload, dict):
            raise ValueError(f"Configuration must contain a mapping: {record.path}")
        missing = [key for key in record.required_root_keys if key not in payload]
        if missing:
            raise ValueError(
                f"Configuration {record.config_id} is missing root keys: {missing}"
            )
        return payload

    def records(self) -> tuple[ConfigurationRecord, ...]:
        return tuple(self._records[key] for key in sorted(self._records))

    def audit(self) -> dict[str, Any]:
        categories: dict[str, int] = {}
        for record in self._records.values():
            categories[record.category] = categories.get(record.category, 0) + 1
        return {
            "status": "pass",
            "schema_version": self.schema_version,
            "config_count": len(self._records),
            "alias_count": len(self._aliases),
            "categories": dict(sorted(categories.items())),
            "registered_paths": [
                record.path.relative_to(self.project_root).as_posix()
                for record in self.records()
            ],
        }

    def _register(self, source: dict[str, Any]) -> None:
        config_id = str(source.get("id", "")).strip()
        if not config_id or config_id in self._records or config_id in self._aliases:
            raise ValueError(f"Duplicate or empty configuration ID: {config_id}")
        relative_path = Path(str(source.get("path", "")))
        path = (self.project_root / relative_path).resolve()
        try:
            path.relative_to(self.config_root)
        except ValueError as error:
            raise ValueError(
                f"Configuration path escapes configs root: {relative_path}"
            ) from error
        if path == self.registry_path:
            raise ValueError("Configuration registry must not register itself")
        if path.suffix.lower() not in {".yaml", ".yml"} or not path.is_file():
            raise ValueError(f"Registered configuration file is missing: {relative_path}")
        if path in self._paths:
            raise ValueError(
                f"Configuration path is registered twice: {relative_path}"
            )
        aliases = tuple(str(value).strip() for value in source.get("aliases", []))
        for alias in aliases:
            if not alias or alias in self._aliases or alias in self._records:
                raise ValueError(f"Duplicate or empty configuration alias: {alias}")
        required_root_keys = tuple(
            str(value) for value in source.get("required_root_keys", [])
        )
        if not required_root_keys:
            raise ValueError(f"Configuration has no root-key contract: {config_id}")
        record = ConfigurationRecord(
            config_id=config_id,
            aliases=aliases,
            category=str(source.get("category", "")).strip(),
            path=path,
            required_root_keys=required_root_keys,
            frozen_interface_id=source.get("frozen_interface_id"),
        )
        if not record.category:
            raise ValueError(f"Configuration has no category: {config_id}")
        self._records[config_id] = record
        self._paths[path] = config_id
        for alias in aliases:
            self._aliases[alias] = config_id
        self.load(config_id)

    def _validate_coverage(self) -> None:
        actual = {
            path.resolve()
            for pattern in ("*.yaml", "*.yml")
            for path in self.config_root.rglob(pattern)
            if path.resolve() != self.registry_path
        }
        registered = set(self._paths)
        if actual != registered:
            missing = sorted(path.as_posix() for path in actual - registered)
            extra = sorted(path.as_posix() for path in registered - actual)
            raise ValueError(
                f"Configuration registry coverage mismatch: missing={missing}, extra={extra}"
            )

    def _validate_frozen_interfaces(self) -> None:
        freeze_record = self._records.get("validation.release_freeze")
        if freeze_record is None:
            raise ValueError("Release-freeze configuration is not registered")
        release = yaml.safe_load(
            freeze_record.path.read_text(encoding="utf-8")
        )["release"]
        frozen = {
            item["id"]: (self.project_root / item["path"]).resolve()
            for item in release.get("frozen_interfaces", [])
        }
        for record in self._records.values():
            if record.frozen_interface_id is None:
                continue
            expected_path = frozen.get(record.frozen_interface_id)
            if expected_path != record.path:
                raise ValueError(
                    "Frozen configuration interface mismatch: "
                    f"{record.config_id} -> {record.frozen_interface_id}"
                )


_DEFAULT_REGISTRY: ConfigurationRegistry | None = None


def get_configuration_registry() -> ConfigurationRegistry:
    global _DEFAULT_REGISTRY
    if _DEFAULT_REGISTRY is None:
        _DEFAULT_REGISTRY = ConfigurationRegistry()
    return _DEFAULT_REGISTRY


def config_by_id(config_id_or_alias: str) -> Path:
    return get_configuration_registry().resolve(config_id_or_alias)


def load_config(config_id_or_alias: str) -> dict[str, Any]:
    return get_configuration_registry().load(config_id_or_alias)

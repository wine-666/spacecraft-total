import os
from dataclasses import dataclass, field
from pathlib import Path

from spacecraft_design.paths import PROJECT_ROOT

from dotenv import load_dotenv


ENV_FILE = PROJECT_ROOT / ".env"


def _load_env() -> None:
    load_dotenv(ENV_FILE)


def _clean_env(name: str, default: str | None = None) -> str | None:
    value = os.getenv(name, default)
    if value and value.startswith("your_"):
        return default
    return value


def first_available_env(*names: str) -> str | None:
    for name in names:
        value = _clean_env(name)
        if value:
            return value
    return None


@dataclass(frozen=True)
class ModelSettings:
    chat_provider: str
    chat_model: str
    chat_base_url: str
    chat_api_key: str | None = field(repr=False)
    embedding_provider: str
    embedding_model: str
    embedding_base_url: str
    embedding_api_key: str | None = field(repr=False)


@dataclass(frozen=True)
class SearchSettings:
    provider: str
    endpoint: str
    api_key: str | None = field(repr=False)


def get_model_settings() -> ModelSettings:
    _load_env()
    base_url = _clean_env(
        "OPENAI_BASE_URL",
        "https://ws-akif11h92szegba8.cn-beijing.maas.aliyuncs.com/compatible-mode/v1",
    )
    chat_api_key = first_available_env("MONI_API_KEY", "OPENAI_API_KEY")
    embedding_api_key = first_available_env("MONI_API_KEY", "OPENAI_API_KEY")
    return ModelSettings(
        chat_provider=_clean_env("CHAT_PROVIDER", "openai_compatible")
        or "openai_compatible",
        chat_model=_clean_env("OPENAI_MODEL", "deepseek-v4-pro") or "deepseek-v4-pro",
        chat_base_url=base_url or "",
        chat_api_key=chat_api_key,
        embedding_provider=_clean_env("EMBEDDING_PROVIDER", "openai_compatible")
        or "openai_compatible",
        embedding_model=_clean_env("OPENAI_EMBEDDING_MODEL", "text-embedding-v4")
        or "text-embedding-v4",
        embedding_base_url=base_url or "",
        embedding_api_key=embedding_api_key,
    )


def get_search_settings() -> SearchSettings:
    _load_env()
    return SearchSettings(
        provider=_clean_env("SEARCH_PROVIDER", "dashscope_websearch")
        or "dashscope_websearch",
        endpoint=_clean_env(
            "SEARCH_ENDPOINT",
            "https://dashscope.aliyuncs.com/api/v1/mcps/WebSearch/mcp",
        )
        or "https://dashscope.aliyuncs.com/api/v1/mcps/WebSearch/mcp",
        api_key=first_available_env(
            "DASHSCOPE_API_KEY",
            "MONI_API_KEY",
            "SEARCH_API_KEY",
        ),
    )

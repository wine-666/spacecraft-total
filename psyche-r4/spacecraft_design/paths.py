from pathlib import Path


PACKAGE_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = PACKAGE_ROOT.parent
CONFIG_ROOT = PROJECT_ROOT / "configs"
DOC_ROOT = PROJECT_ROOT / "doc"
TASK_ROOT = PROJECT_ROOT / "tasks"
SCRIPT_ROOT = PROJECT_ROOT / "scripts"
TEST_ROOT = PROJECT_ROOT / "tests"
RAG_ROOT = PROJECT_ROOT / "rag"


def config_path(*parts: str) -> Path:
    return CONFIG_ROOT.joinpath(*parts)


def task_path(*parts: str) -> Path:
    return TASK_ROOT.joinpath(*parts)


def document_path(*parts: str) -> Path:
    return DOC_ROOT.joinpath(*parts)

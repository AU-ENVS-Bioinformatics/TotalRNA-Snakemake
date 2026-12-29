"""Centralised database workflow paths."""

from pathlib import Path
from typing import Dict


def build_paths(
    database_root: str,
    workflow_dir: str,
) -> Dict[str, Path]:
    """Return database workflow resource and output paths."""

    workflow_dir = Path(workflow_dir).resolve()
    database_root = Path(database_root).expanduser().resolve()

    return {
        "DATABASE_ROOT": database_root,
        "DATABASE_WORKFLOW_DIR": workflow_dir,
        "DATABASE_ENVS_DIR": workflow_dir / "envs",
        "DATABASE_SCRIPTS_DIR": workflow_dir / "scripts",
        "DATABASE_RULES_DIR": workflow_dir / "rules",
    }
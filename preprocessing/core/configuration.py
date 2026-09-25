"""Load direct raw-input paths from the root-level JSON configuration."""

from __future__ import annotations

import json
from pathlib import Path

from cohorts.specs import CohortSpec


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = PROJECT_ROOT / "pipeline_config.json"

_EXPECTED_FIELDS = {
    "wu2021": {"data_root": ("DATA_ROOT", "directory")},
    "pal2021": {
        "data_root": ("DATA_ROOT", "directory"),
        "samples_csv_path": ("SAMPLES_CSV_PATH", "file"),
    },
    "bassez2021": {
        "data_root": ("DATA_ROOT", "directory"),
        "samples_csv_path": ("SAMPLES_CSV_PATH", "file"),
        "cells_csv_path": ("CELLS_CSV_PATH", "file"),
    },
}


class InputConfigurationError(RuntimeError):
    """Raised when direct raw-input configuration is absent or invalid."""


def resolve_input_paths(spec: CohortSpec, config_path: Path | None = None) -> dict[str, str]:
    """Return validated adapter paths from the JSON configuration."""
    path = (config_path or DEFAULT_CONFIG_PATH).expanduser().resolve()
    if not path.is_file():
        raise InputConfigurationError(f"Pipeline configuration was not found: {path}")
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise InputConfigurationError(f"Pipeline configuration is not valid JSON: {path}") from exc

    if not isinstance(config, dict) or config.get("schema_version") != 2:
        raise InputConfigurationError(
            "pipeline_config.json must be an object with schema_version equal to 2."
        )
    cohorts = config.get("cohorts")
    if not isinstance(cohorts, dict) or not isinstance(cohorts.get(spec.key), dict):
        raise InputConfigurationError(
            f"Pipeline configuration has no object for cohort '{spec.key}'."
        )

    resolved: dict[str, str] = {}
    cohort_config = cohorts[spec.key]
    for field, (adapter_name, required_kind) in _EXPECTED_FIELDS[spec.key].items():
        raw_path = _read_direct_path(cohort_config, field, spec.key)
        candidate = Path(raw_path).expanduser()
        if required_kind == "directory" and not candidate.is_dir():
            raise InputConfigurationError(
                f"{spec.display_name} {field} must name an existing directory: {candidate}"
            )
        if required_kind == "file" and not candidate.is_file():
            raise InputConfigurationError(
                f"{spec.display_name} {field} must name an existing file: {candidate}"
            )
        resolved[adapter_name] = str(candidate.resolve())
    return resolved


def _read_direct_path(cohort_config: dict, field: str, cohort_key: str) -> str:
    raw_path = cohort_config.get(field)
    if not isinstance(raw_path, str) or not raw_path.strip():
        raise InputConfigurationError(
            f"Configuration for {cohort_key}.{field} must be a nonempty path string."
        )
    return raw_path.strip()

"""Dataset facts only; no shared analytical threshold is configurable here."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
SOURCE_ROOT = PROJECT_ROOT / "cohort_sources"
OUTPUT_ROOT = PROJECT_ROOT / "output"


@dataclass(frozen=True)
class CohortSpec:
    key: str
    display_name: str
    source_script: Path
    scope_function: str | None
    raw_metadata_validator: str | None
    skip_harmony_layout: str | None

    @property
    def output_dir(self) -> Path:
        return OUTPUT_ROOT / self.display_name


SPECS = {
    "wu2021": CohortSpec(
        key="wu2021",
        display_name="Wu2021",
        source_script=SOURCE_ROOT / "wu2021.py",
        scope_function=None,
        raw_metadata_validator=None,
        skip_harmony_layout="pca_harmony",
    ),
    "pal2021": CohortSpec(
        key="pal2021",
        display_name="Pal2021",
        source_script=SOURCE_ROOT / "pal2021.py",
        scope_function="filter_pal2021_sample_scope",
        raw_metadata_validator=None,
        skip_harmony_layout="pca_harmony",
    ),
    "bassez2021": CohortSpec(
        key="bassez2021",
        display_name="Bassez2021",
        source_script=SOURCE_ROOT / "bassez2021.py",
        scope_function="filter_bassez2021_sample_scope",
        raw_metadata_validator="_validate_bassez_raw_metadata",
        skip_harmony_layout="pca",
    ),
}


def get_spec(key: str) -> CohortSpec:
    try:
        return SPECS[key.lower()]
    except KeyError as exc:
        choices = ", ".join(sorted(SPECS))
        raise ValueError(f"Unknown cohort '{key}'. Choose one of: {choices}.") from exc

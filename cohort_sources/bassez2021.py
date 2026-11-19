"""Bassez2021 single-cell RNA-seq preprocessing adapter for CoGAPS only.

The adapter preserves the frozen Bassez2021 scope: primary breast samples,
``treatment_naive`` cells at the exact ``Pre`` timepoint, and the exact 3CA
curated ``Malignant`` label. Required metadata fields are validated explicitly
and no identity is inferred from expression, cell labels, or file names.
"""

# ════════════════════════════════════════════════════════════════════════════
#  SECTION 0 — COHORT CONFIGURATION DEFAULTS
# ════════════════════════════════════════════════════════════════════════════

# ── Paths ─────────────────────────────────────────────────────────────────
# Raw-input paths are injected by preprocessing/run_preprocessing.py from
# pipeline_config.json. No machine paths belong here.
DATA_ROOT   = ""
OUTPUT_DIR  = ""
QC_PLOT_DIR = ""

# ── Bassez 2021 sample-scope filter ────────────────────────────────────────
# Samples.csv remains the source of truth. Column resolution is restricted to
# the explicitly configured names below. If none is present, preprocessing
# stops and reports both the configured mapping and all available columns.
SAMPLES_CSV_PATH = ""
CELLS_CSV_PATH   = ""

# Cell-level biopsy/sample key used to join Cells.csv to Samples.csv. This
# is not inferred from expression or directory names.
CELL_SAMPLE_ID_COL = "sample"

# Standardized patient field used downstream. It is populated only from the
# explicit Samples.csv patient column in filter_bassez2021_sample_scope().
# It is never defaulted from the cell-level sample identifier.
PATIENT_ID_COL = "patient_id"

# Frozen Bassez 2021 metadata contract. These exact source columns and values
# are used for every sample/cell; there is no dataset-dependent mode, fallback
# mapping, subtype-specific rule, or expression-derived replacement.
SAMPLES_ID_COL = "sample"
SAMPLES_PATIENT_ID_COL = "patient"
SAMPLE_ORIGIN_COL = "sample_primary_met"
SAMPLE_SITE_COL = "site"
SAMPLE_SUBTYPE_COL = "mutation_hormonal_subtype"  # descriptive only
CELL_COHORT_COL = "cohort"
CELL_TIMEPOINT_COL = "timepoint"

# Frozen inclusion values after trimming whitespace and case-folding only.
# Sample scope = primary breast. Cell scope = treatment_naive AND anti-PD1
# pre-treatment (``Pre``). Neither clinical subtype nor expression is used.
PRIMARY_TUMOUR_VALUE = "primary"
PRIMARY_BREAST_SITE_VALUE = "breast"
TREATMENT_NAIVE_COHORT_VALUE = "treatment_naive"
PRE_TREATMENT_TIMEPOINT_VALUES = ("Pre",)

# Existing output column retained so downstream file structure stays unchanged.
SUBTYPE_COL = "subtype_IHC"
SAMPLE_SUBTYPE_OUT_COL = "sample_subtype_IHC"

# ── Malignant cell identification strategy ─────────────────────────────────
MALIGNANT_MODE  = "annotation"     # 3CA-only

# Track A — 3CA curated annotation already stored in obs.
ANNOT_CSV_PATH  = ""               # Not used; annotation arrives with the matrix.
BARCODE_COL     = "cell_name"      # Unused by _read_3ca, which selects the barcode column independently.
CELLTYPE_COL    = "cell_type"      # Must match the exact Cells.csv column name.
# Preserve the v15/3CA controlled annotation exactly. Do not broaden this
# label using sample origin, epithelial identity, expression, clustering, or CNV.
MALIGNANT_LABEL = "Malignant"

# ── Quality control ────────────────────────────────────────────────────────
MIN_GENES  = 500     # remove empty droplets / debris （rf:Luecken & Theis 2019)
MAX_GENES  = 7500    # remove doublets / multiplets
MAX_MT_PCT = 20.0    # remove dead / stressed cells; Frontiers Genet 2024

# Every subdirectory under DATA_ROOT is treated as an intended sample.
# Formal runs fail if any intended sample cannot be read.
ALLOW_SAMPLE_SKIPS = False

# ── Harmony batch correction ───────────────────────────────────────────────
SKIP_HARMONY = True
# Frozen study design: no sample-level Harmony correction.
# Multi-patient samples within one cohort are not treated as technical batches
# by default; preserve inter-patient biological heterogeneity.
HARMONY_BATCH_KEY = "sample_id"
N_PCS             = 50

# ── Feature selection ──────────────────────────────────────────────────────
# CoGAPS (main): apply the detection threshold and exclude technical genes
# before computing multinomial deviance. Rank the eligible genes and take the
# top 3,000. The 0.05% and 0.5% detection thresholds are for auditing only.
N_COGAPS_GENES             = 3000
MAIN_DETECTION_FRACTION    = 0.001
AUDIT_DETECTION_FRACTIONS  = (0.0005, 0.001, 0.005)

# Optional two-column table: gene, category. This augments the built-in
# MT/RPL/RPS/immunoglobulin/hemoglobin category flags for composition audits.
GENE_CATEGORY_FILE = ""
GENE_CATEGORY_GENE_COL = "gene"
GENE_CATEGORY_COL = "category"

# ── Output filenames ───────────────────────────────────────────────────────
COGAPS_OUTPUT  = "cogaps_input.h5ad"
GENE_LIST_FILE = "cogaps_top3000_genes.txt"
GENE_MANIFEST_FILE = "cogaps_gene_selection_manifest.tsv"
DETECTION_AUDIT_FILE = "detection_threshold_input_audit.tsv"
GENE_CATEGORY_FILE_OUT = "gene_category_composition.tsv"
COGAPS_EXCLUDED_CELLS_FILE = "cogaps_excluded_cells.tsv"
METADATA_FILE  = "cell_metadata.csv"

# ── Reproducibility ────────────────────────────────────────────────────────
RANDOM_SEED = 42

# ════════════════════════════════════════════════════════════════════════════
#  IMPORTS
# ════════════════════════════════════════════════════════════════════════════
import sys
import platform
import warnings
import textwrap
from pathlib import Path
import scipy.io as sio
import numpy as np
import pandas as pd
import scipy.sparse as sp
import h5py
import matplotlib
matplotlib.use("Agg")          # non-interactive backend; safe on headless servers
import matplotlib.pyplot as plt

import scanpy as sc
import anndata

warnings.filterwarnings("ignore", category=FutureWarning)
sc.settings.verbosity = 1      # errors + warnings only

# ════════════════════════════════════════════════════════════════════════════
#  UTILITIES
# ════════════════════════════════════════════════════════════════════════════

_RETENTION: dict = {}          # global stage ledger


def _banner(text: str) -> None:
    width = 70
    print("\n" + "=" * width)
    print(f"  {text}")
    print("=" * width)


def _info(text: str) -> None:
    print(f"  [INFO]  {text}")


def _warn(text: str) -> None:
    border = "!" * 66
    print(f"\n  {border}")
    for line in textwrap.wrap(text, width=62):
        print(f"  ! {line:<62} !")
    print(f"  {border}\n")


def _error(text: str) -> None:
    print(f"\n  [ERROR] {text}", file=sys.stderr)


def _record(stage: str, n_cells: int, n_genes: int) -> None:
    _RETENTION[stage] = (n_cells, n_genes)


def _is_windows() -> bool:
    return platform.system() == "Windows"


def _ensure_dir(path: str) -> None:
    Path(path).mkdir(parents=True, exist_ok=True)


def _matrix_data(X) -> np.ndarray:
    """Return stored values without densifying a sparse matrix."""
    if sp.issparse(X):
        return X.data
    return np.asarray(X).ravel()


def _validate_raw_counts(X, source: str) -> None:
    """Fail before casting if the input is not a finite non-negative count matrix."""
    values = _matrix_data(X)
    if values.size == 0:
        raise ValueError(f"{source}: expression matrix contains no stored counts.")
    if not np.isfinite(values).all():
        raise ValueError(f"{source}: raw-count matrix contains NaN or infinity.")
    if values.min() < 0:
        raise ValueError(f"{source}: raw-count matrix contains negative values.")
    if not np.all(values == np.floor(values)):
        raise ValueError(
            f"{source}: matrix contains non-integer values; UMI raw counts are required."
        )
    if values.max() > np.iinfo(np.int32).max:
        raise OverflowError(f"{source}: a count exceeds int32 capacity.")


def _as_int32_counts(X):
    """Validate and convert a count matrix without silently truncating values."""
    _validate_raw_counts(X, "Input")
    if sp.issparse(X):
        out = X.tocsr(copy=True)
        out.eliminate_zeros()
        out.data = out.data.astype(np.int32, copy=False)
        return out
    return np.asarray(X, dtype=np.int32)


def _read_table(path: str) -> pd.DataFrame:
    """Read a configured TSV/CSV annotation table."""
    suffixes = "".join(Path(path).suffixes).lower()
    sep = "," if suffixes.endswith((".csv", ".csv.gz")) else "\t"
    return pd.read_csv(path, sep=sep, dtype=str)


def _normalise_metadata_value(value: object) -> str:
    """Trim and case-fold a source annotation without biological inference."""
    if pd.isna(value):
        return ""
    return " ".join(str(value).strip().casefold().split())


def _require_bassez_metadata_columns(table: pd.DataFrame) -> None:
    """Require the frozen Bassez 2021 sample-level metadata contract."""
    required = [
        SAMPLES_ID_COL,
        SAMPLES_PATIENT_ID_COL,
        SAMPLE_ORIGIN_COL,
        SAMPLE_SITE_COL,
    ]
    missing = [column for column in required if column not in table.columns]
    if missing:
        raise ValueError(
            "Samples metadata cannot execute the frozen Bassez 2021 scope "
            f"filter: missing required columns={missing}; available columns="
            f"{list(table.columns)}. Do not infer patient, origin, or site "
            "from expression, sample names, subtype, or another field."
        )


def _validate_bassez_raw_metadata() -> None:
    """Print and fail-fast validate the raw Bassez metadata literals."""
    samples_path = Path(SAMPLES_CSV_PATH)
    cells_path = Path(CELLS_CSV_PATH)
    if not samples_path.is_file():
        raise FileNotFoundError(f"Samples metadata file not found: {samples_path}")
    if not cells_path.is_file():
        raise FileNotFoundError(f"Cells metadata file not found: {cells_path}")

    samples = pd.read_csv(samples_path, dtype=str, keep_default_na=False)
    cells_required = [
        CELL_SAMPLE_ID_COL,
        CELL_COHORT_COL,
        CELL_TIMEPOINT_COL,
        CELLTYPE_COL,
    ]
    cells = pd.read_csv(
        cells_path,
        dtype=str,
        keep_default_na=False,
        usecols=lambda column: column in cells_required,
    )
    _require_bassez_metadata_columns(samples)
    missing_cells = [column for column in cells_required if column not in cells.columns]
    if missing_cells:
        raise ValueError(
            "Cells metadata cannot execute the frozen Bassez 2021 contract: "
            f"missing required columns={missing_cells}; available columns="
            f"{list(cells.columns)}."
        )

    def literal_values(table: pd.DataFrame, column: str) -> list[str]:
        return sorted(table[column].astype(str).str.strip().drop_duplicates().tolist())

    observed_origin = literal_values(samples, SAMPLE_ORIGIN_COL)
    observed_site = literal_values(samples, SAMPLE_SITE_COL)
    observed_cohort = literal_values(cells, CELL_COHORT_COL)
    observed_timepoint = literal_values(cells, CELL_TIMEPOINT_COL)
    observed_celltype = literal_values(cells, CELLTYPE_COL)
    _info(f"Raw Bassez Samples.csv unique {SAMPLE_ORIGIN_COL}: {observed_origin}")
    _info(f"Raw Bassez Samples.csv unique {SAMPLE_SITE_COL}: {observed_site}")
    _info(f"Raw Bassez Cells.csv unique {CELL_COHORT_COL}: {observed_cohort}")
    _info(f"Raw Bassez Cells.csv unique {CELL_TIMEPOINT_COL}: {observed_timepoint}")
    _info(f"Raw Bassez Cells.csv unique {CELLTYPE_COL}: {observed_celltype}")
    _info(
        f"Raw Bassez metadata rows: Samples.csv={len(samples):,}, "
        f"Cells.csv={len(cells):,}; unique cell samples="
        f"{cells[CELL_SAMPLE_ID_COL].astype(str).str.strip().nunique():,}"
    )

    normalised_origin = {
        _normalise_metadata_value(value) for value in observed_origin
    }
    normalised_site = {
        _normalise_metadata_value(value) for value in observed_site
    }
    normalised_cohort = {
        _normalise_metadata_value(value) for value in observed_cohort
    }
    normalised_timepoint = {
        _normalise_metadata_value(value) for value in observed_timepoint
    }
    expected_cohorts = {
        _normalise_metadata_value(TREATMENT_NAIVE_COHORT_VALUE),
        "neoadjuvant_chemo",
    }
    expected_timepoints = {"pre", "on"}
    configured_pre = {
        _normalise_metadata_value(value)
        for value in PRE_TREATMENT_TIMEPOINT_VALUES
    }
    if _normalise_metadata_value(PRIMARY_TUMOUR_VALUE) not in normalised_origin:
        raise ValueError(
            f"Bassez raw metadata does not contain configured primary literal "
            f"{PRIMARY_TUMOUR_VALUE!r}; observed={observed_origin}."
        )
    if _normalise_metadata_value(PRIMARY_BREAST_SITE_VALUE) not in normalised_site:
        raise ValueError(
            f"Bassez raw metadata does not contain configured breast site literal "
            f"{PRIMARY_BREAST_SITE_VALUE!r}; observed={observed_site}."
        )
    if normalised_cohort != expected_cohorts:
        raise ValueError(
            "Unexpected Bassez raw cohort unique values; expected normalized "
            f"{sorted(expected_cohorts)}, observed={observed_cohort}."
        )
    if normalised_timepoint != expected_timepoints:
        raise ValueError(
            "Unexpected Bassez raw timepoint unique values; expected normalized "
            f"{sorted(expected_timepoints)}, observed={observed_timepoint}."
        )
    if not configured_pre.issubset(normalised_timepoint):
        raise ValueError(
            "Configured PRE_TREATMENT_TIMEPOINT_VALUES are not present as raw "
            f"Bassez literals: configured={PRE_TREATMENT_TIMEPOINT_VALUES}, "
            f"observed={observed_timepoint}."
        )
    if MALIGNANT_LABEL not in observed_celltype:
        raise ValueError(
            f"Raw Bassez {CELLTYPE_COL} metadata lacks exact malignant label "
            f"{MALIGNANT_LABEL!r}; observed={observed_celltype}."
        )
    _info(
        "Raw Bassez metadata validation: configured literals are present; "
        "pre-treatment gate uses literal 'Pre' only."
    )


def _load_bassez2021_sample_scope() -> pd.DataFrame:
    """Load verified Bassez sample metadata for the primary-breast gate.

    Treatment is intentionally gated at cell level from the explicit Bassez
    ``cohort`` and anti-PD1 ``timepoint`` annotations. Clinical subtype is
    retained only as descriptive metadata and never affects inclusion.
    """
    path = Path(SAMPLES_CSV_PATH)
    if not path.is_file():
        raise FileNotFoundError(f"Samples metadata file not found: {path}")

    table = pd.read_csv(path, dtype=str, keep_default_na=False)
    if table.empty:
        raise ValueError(f"Samples metadata file is empty: {path}")
    _require_bassez_metadata_columns(table)

    selected_columns = [
        SAMPLES_ID_COL,
        SAMPLES_PATIENT_ID_COL,
        SAMPLE_ORIGIN_COL,
        SAMPLE_SITE_COL,
    ]
    subtype_available = SAMPLE_SUBTYPE_COL in table.columns
    if subtype_available:
        selected_columns.append(SAMPLE_SUBTYPE_COL)
    else:
        _warn(
            f"Descriptive subtype column '{SAMPLE_SUBTYPE_COL}' is absent; "
            "subtype will be recorded as NA and will not affect inclusion."
        )

    scope = table[selected_columns].copy().rename(columns={
        SAMPLES_ID_COL: "sample_id",
        SAMPLES_PATIENT_ID_COL: "patient_id",
        SAMPLE_ORIGIN_COL: "sample_origin",
        SAMPLE_SITE_COL: "sample_site",
        **({SAMPLE_SUBTYPE_COL: "clinical_subtype"} if subtype_available else {}),
    })
    if "clinical_subtype" not in scope.columns:
        scope["clinical_subtype"] = "NA"

    for column in (
        "sample_id", "patient_id", "sample_origin", "sample_site",
        "clinical_subtype",
    ):
        scope[column] = scope[column].astype(str).str.strip()

    scope = scope[scope["sample_id"] != ""].copy()
    missing_patient_ids = scope.loc[
        scope["patient_id"] == "", "sample_id"
    ].unique().tolist()
    if missing_patient_ids:
        raise ValueError(
            "Samples metadata has no explicit patient identifier for sample(s) "
            f"{missing_patient_ids}. Do not default patient_id to sample_id."
        )
    duplicate_ids = scope.loc[
        scope["sample_id"].duplicated(keep=False), "sample_id"
    ].unique().tolist()
    if duplicate_ids:
        raise ValueError(
            "Samples metadata contains duplicate sample IDs; refusing an "
            f"ambiguous Bassez scope mapping: {duplicate_ids}"
        )

    scope["_origin_ok"] = scope["sample_origin"].map(
        _normalise_metadata_value
    ).eq(_normalise_metadata_value(PRIMARY_TUMOUR_VALUE))
    scope["_site_ok"] = scope["sample_site"].map(
        _normalise_metadata_value
    ).eq(_normalise_metadata_value(PRIMARY_BREAST_SITE_VALUE))
    scope["_sample_scope_ok"] = scope["_origin_ok"] & scope["_site_ok"]

    if not bool(scope["_sample_scope_ok"].any()):
        observed = {
            SAMPLE_ORIGIN_COL: sorted(scope["sample_origin"].unique().tolist()),
            SAMPLE_SITE_COL: sorted(scope["sample_site"].unique().tolist()),
        }
        raise ValueError(
            "No sample satisfies the frozen Bassez 2021 primary-breast scope "
            f"{SAMPLE_ORIGIN_COL}='primary' AND {SAMPLE_SITE_COL}='breast'. "
            f"Observed values={observed}."
        )

    counts = scope.groupby(["_origin_ok", "_site_ok"], dropna=False).size()
    _info(
        "Bassez sample-metadata audit (origin_ok, site_ok -> samples): "
        f"{counts.to_dict()}"
    )
    subtype_counts = scope.loc[
        scope["_sample_scope_ok"], "clinical_subtype"
    ].value_counts(dropna=False).to_dict()
    _info(
        "Clinical subtype distribution among primary-breast samples "
        f"(descriptive only): {subtype_counts}"
    )
    return scope.set_index("sample_id", drop=True)


def filter_bassez2021_sample_scope(
    adata: anndata.AnnData,
) -> anndata.AnnData:
    """Keep primary breast, treatment-naive, pre-treatment Bassez cells.

    The double treatment gate is exact after whitespace/case normalisation:
    ``cohort == treatment_naive`` AND anti-PD1 ``timepoint`` in
    ``{Pre}``. Thus all neoadjuvant-chemo and on-treatment cells are
    excluded. Clinical subtype is descriptive only; no downsampling or subtype
    balancing occurs.
    """
    _banner("MODULE 1B — BASSEZ 2021 SAMPLE-SCOPE FILTER")

    required_cell_columns = [
        CELL_SAMPLE_ID_COL,
        CELL_COHORT_COL,
        CELL_TIMEPOINT_COL,
    ]
    missing = [column for column in required_cell_columns
               if column not in adata.obs.columns]
    if missing:
        raise ValueError(
            "Cells metadata cannot execute the frozen Bassez 2021 treatment "
            f"gate: missing required columns={missing}; available columns="
            f"{list(adata.obs.columns)}. Do not infer sample, cohort, or "
            "timepoint from expression, sample names, subtype, or another field."
        )

    scope = _load_bassez2021_sample_scope()
    cell_sample_ids = adata.obs[CELL_SAMPLE_ID_COL].astype(str).str.strip()
    joined = scope.reindex(cell_sample_ids.to_numpy())
    joined.index = adata.obs_names

    missing_sample_annotation = joined["_sample_scope_ok"].isna()
    sample_ok = joined["_sample_scope_ok"].fillna(False)
    cohort_ok = adata.obs[CELL_COHORT_COL].map(
        _normalise_metadata_value
    ).eq(_normalise_metadata_value(TREATMENT_NAIVE_COHORT_VALUE))
    pre_treatment_values = {
        _normalise_metadata_value(value)
        for value in PRE_TREATMENT_TIMEPOINT_VALUES
    }
    timepoint_ok = adata.obs[CELL_TIMEPOINT_COL].map(
        _normalise_metadata_value
    ).isin(pre_treatment_values)
    keep = (sample_ok & cohort_ok & timepoint_ok).to_numpy(dtype=bool)
    n_keep = int(keep.sum())
    n_drop = int((~keep).sum())
    if n_keep == 0:
        missing_ids = sorted(
            cell_sample_ids[missing_sample_annotation.to_numpy()].unique().tolist()
        )
        observed = {
            CELL_COHORT_COL: sorted(
                adata.obs[CELL_COHORT_COL].astype(str).str.strip().unique().tolist()
            ),
            CELL_TIMEPOINT_COL: sorted(
                adata.obs[CELL_TIMEPOINT_COL].astype(str).str.strip().unique().tolist()
            ),
        }
        raise RuntimeError(
            "No loaded cell satisfies the verified Bassez 2021 primary-breast, "
            "treatment_naive, anti-PD1 pre-treatment (Pre) scope. "
            f"Sample IDs missing from Samples.csv={missing_ids}; "
            f"observed cell metadata={observed}."
        )

    filtered = adata[keep].copy()
    filtered.obs[PATIENT_ID_COL] = joined.loc[
        filtered.obs_names, "patient_id"
    ].to_numpy()
    filtered.obs[SAMPLE_SUBTYPE_OUT_COL] = joined.loc[
        filtered.obs_names, "clinical_subtype"
    ].to_numpy()

    if int(missing_sample_annotation.sum()):
        missing_ids = sorted(
            cell_sample_ids[missing_sample_annotation.to_numpy()].unique().tolist()
        )
        _warn(
            f"Excluded {int(missing_sample_annotation.sum()):,} cells because "
            f"their sample IDs lacked verified Samples.csv annotations: {missing_ids}"
        )

    audit = pd.DataFrame({
        "primary_breast": sample_ok.to_numpy(dtype=bool),
        "treatment_naive": cohort_ok.to_numpy(dtype=bool),
        "pre_treatment": timepoint_ok.to_numpy(dtype=bool),
    }).groupby(
        ["primary_breast", "treatment_naive", "pre_treatment"],
        dropna=False,
    ).size().to_dict()
    _info(
        "Bassez cell-scope audit "
        "(primary_breast, treatment_naive, pre_treatment -> cells): "
        f"{audit}"
    )
    _info(
        f"Retained {n_keep:,} cells from "
        f"{filtered.obs[PATIENT_ID_COL].nunique():,} verified patients and "
        f"{filtered.obs['sample_id'].nunique():,} biopsy/sample IDs; excluded "
        f"{n_drop:,} cells. No subtype filtering, downsampling, or balancing used."
    )
    subtype_counts = filtered.obs[SAMPLE_SUBTYPE_OUT_COL].value_counts(
        dropna=False
    ).to_dict()
    _info(f"Retained subtype cell counts (descriptive only): {subtype_counts}")
    _record("After Bassez sample scope", filtered.n_obs, filtered.n_vars)
    return filtered


def _validate_configuration() -> None:
    frozen_scope_values = {
        "PRIMARY_TUMOUR_VALUE": PRIMARY_TUMOUR_VALUE,
        "PRIMARY_BREAST_SITE_VALUE": PRIMARY_BREAST_SITE_VALUE,
        "TREATMENT_NAIVE_COHORT_VALUE": TREATMENT_NAIVE_COHORT_VALUE,
    }
    empty_scope_values = [
        name for name, value in frozen_scope_values.items()
        if not str(value).strip()
    ]
    if empty_scope_values:
        raise ValueError(
            f"Frozen Bassez scope values must not be empty: {empty_scope_values}"
        )
    if not PRE_TREATMENT_TIMEPOINT_VALUES or any(
        not str(value).strip() for value in PRE_TREATMENT_TIMEPOINT_VALUES
    ):
        raise ValueError(
            "PRE_TREATMENT_TIMEPOINT_VALUES must contain explicit non-empty "
            "Bassez timepoint labels."
        )
    if MALIGNANT_LABEL != "Malignant":
        raise ValueError(
            "MALIGNANT_LABEL must remain the exact 3CA controlled label "
            "'Malignant'. Do not broaden malignancy using epithelial labels."
        )
    if N_COGAPS_GENES <= 0:
        raise ValueError("N_COGAPS_GENES must be positive.")
    fractions = (MAIN_DETECTION_FRACTION,) + tuple(
        AUDIT_DETECTION_FRACTIONS
    )
    if any((f <= 0 or f > 1) for f in fractions):
        raise ValueError("All detection fractions must lie in (0, 1].")
    if MAIN_DETECTION_FRACTION not in AUDIT_DETECTION_FRACTIONS:
        raise ValueError(
            "The main detection fraction must also appear in audit fractions."
        )
#  MODULE 1 — DATA INGESTION
# ════════════════════════════════════════════════════════════════════════════

def _detect_format(sample_dir: Path, shared_gene_path: Path | None = None):
    """Return one of the three supported input formats.

    1. ``standard_10x`` — matrix.mtx + barcodes.tsv + features.tsv.
    2. ``wu_2021`` — the original special Wu format, using an unnumbered
       UMIcounts.mtx with local Genes.txt and Cells.csv.  The legacy
       count_matrix_* spelling is also retained here.
    3. ``grouped_umi`` — the new format with numbered UMIcounts matrices and
       Cells files in Group* directories plus a shared DATA_ROOT/Genes.txt.
    """
    files = {f.name for f in sample_dir.iterdir()}
    has = lambda stem: any(f.startswith(stem) for f in files)

    if has("matrix.mtx") and has("barcodes.tsv") and has("features.tsv"):
        return "standard_10x"

    has_cells = has("Cells")
    has_local_genes = has("Genes")
    has_legacy_umi = any("UMIcounts.mtx" in f for f in files)
    has_numbered_umi = any(
        "UMIcounts" in f
        and ".mtx" in f
        and f.split("UMIcounts", 1)[1][:1].isdigit()
        for f in files
    )
    has_legacy_gse = (
        has("count_matrix_sparse")
        and has("count_matrix_barcodes")
        and has("count_matrix_genes")
    )

    if (has_legacy_umi and has_local_genes and has_cells) or has_legacy_gse:
        return "wu_2021"

    has_shared_genes = (
        shared_gene_path is not None and shared_gene_path.is_file()
    )
    if has_numbered_umi and has_cells and (has_shared_genes or has_local_genes):
        return "grouped_umi"

    return None


def _read_standard_10x(sample_dir: Path) -> anndata.AnnData:
    """Read the original standard 10x directory layout."""
    return sc.read_10x_mtx(
        str(sample_dir),
        var_names="gene_symbols",
        cache=False,
    )


def _read_gse_sparse(sample_dir: Path) -> anndata.AnnData:
    """Read the legacy special count_matrix_* layout used by Wu inputs."""
    mtx_path = next(sample_dir.glob("count_matrix_sparse.mtx*"))
    barcode_path = next(sample_dir.glob("count_matrix_barcodes.tsv*"))
    gene_path = next(sample_dir.glob("count_matrix_genes.tsv*"))

    matrix = sio.mmread(str(mtx_path)).T.tocsr()
    barcodes = pd.read_csv(barcode_path, header=None, sep="\t")[0].tolist()
    genes = pd.read_csv(gene_path, header=None, sep="\t")[0].tolist()

    return anndata.AnnData(
        X=matrix,
        obs=pd.DataFrame(index=barcodes),
        var=pd.DataFrame(index=genes),
    )


def _read_wu_2021(sample_dir: Path) -> anndata.AnnData:
    """Read the original Wu_2021 special format."""
    if any(sample_dir.glob("count_matrix_sparse.mtx*")):
        return _read_gse_sparse(sample_dir)
    return _read_3ca(sample_dir)


def _read_grouped_umi(
    sample_dir: Path, shared_gene_path: Path | None
) -> anndata.AnnData:
    """Read the new numbered Group*/UMIcounts format."""
    if shared_gene_path is None and not any(sample_dir.glob("*Genes.txt*")):
        raise FileNotFoundError(
            "grouped_umi: shared DATA_ROOT/Genes.txt was not found."
        )
    return _read_3ca(sample_dir, shared_gene_path)

def _read_3ca(
    sample_dir: Path, shared_gene_path: Path | None = None
) -> anndata.AnnData:
    """
    Read a 3CA (Curated Cancer Cell Atlas) study folder.
    Mirrors load_data() in CoGAPS11.R.

    Layout:
        UMIcounts.mtx[.gz]   raw UMI counts, MatrixMarket, GENES x CELLS
        Genes.txt            gene symbols (1 or 2 columns); may be shared in
                             DATA_ROOT for all sample directories
        Cells.csv            per-cell metadata; row order == matrix columns

    Returns AnnData (cells x genes), X = raw int counts, obs.index = barcodes,
    var.index = gene symbols — structurally identical to _read_gse_sparse,
    so the rest of the pipeline is unchanged.

    3CA stores genes x cells, hence the .T (same as _read_gse_sparse).
    UMIcounts is required for multinomial-deviance selection. TPM or other
    normalised matrices are rejected.
    """

    def _first(patterns):
        for pat in patterns:
            hits = sorted(sample_dir.glob(pat))
            if hits:
                return hits[0]
        return None

    expr_path = _first(["*UMIcounts*.mtx*"])
    gene_path = _first(["*Genes.txt*", "*features.tsv*"])
    if gene_path is None and shared_gene_path is not None:
        gene_path = shared_gene_path if shared_gene_path.is_file() else None
    cell_path = _first(["*Cells*.csv*", "*Cells*.txt*", "*barcodes*"])

    if expr_path is None:
        alternatives = _first(["*TPM.mtx*", "*matrix.mtx*"])
        detail = f" Found non-raw alternative '{alternatives.name}'." if alternatives else ""
        raise FileNotFoundError(
            "3CA: UMIcounts.mtx(.gz) is required for deviance selection." + detail
        )
    if gene_path is None:
        raise FileNotFoundError("3CA: no gene file (Genes.txt) found.")
    if cell_path is None:
        raise FileNotFoundError("3CA: no cell file (Cells.csv) found.")

    # Convert genes x cells to cells x genes.
    matrix = sio.mmread(str(expr_path)).T.tocsr()
    _validate_raw_counts(matrix, str(expr_path))
    n_cells, n_genes = matrix.shape

    # >=2 columns: first=source ID, second=symbol; otherwise the sole column
    # is used as both ID and symbol. Keep both for identifier provenance.
    genes_df = pd.read_csv(gene_path, sep="\t", header=None, dtype=str)
    gene_col = 1 if genes_df.shape[1] >= 2 else 0
    gene_ids = genes_df.iloc[:, 0].fillna("").astype(str).str.strip().tolist()
    genes = genes_df.iloc[:, gene_col].fillna("").astype(str).str.strip().tolist()
    if len(genes) != n_genes:
        raise ValueError(f"3CA: {gene_path.name} has {len(genes)} genes, "
                         f"matrix has {n_genes}.")

    # Detect the cell-metadata and barcode columns (mirrors the R implementation).
    if cell_path.name.endswith((".csv", ".csv.gz")):
        cell_meta = pd.read_csv(cell_path, dtype=str)
    else:
        cell_meta = pd.read_csv(cell_path, sep="\t", dtype=str)

    # Metadata rows must match matrix columns in both order and count.
    if cell_meta.shape[0] != n_cells:
        raise ValueError(f"3CA: Cells file has {cell_meta.shape[0]} rows, "
                         f"matrix has {n_cells} cells.")

    barcode_candidates = ["cell_name", "cell", "barcode", "CellID", "Barcode"]
    barcode_col = next((c for c in barcode_candidates
                        if c in cell_meta.columns), cell_meta.columns[0])
    barcodes = cell_meta[barcode_col].astype(str).tolist()

    # Copy the complete curated 3CA metadata into obs; construction guarantees alignment.
    cell_meta = cell_meta.copy()
    cell_meta.index = barcodes
    adata = anndata.AnnData(
        X   = matrix,
        obs = cell_meta,                     
        var = pd.DataFrame(
            {"gene_id": gene_ids, "gene_symbol": genes},
            index=pd.Index(genes, name="gene"),
        ),
    )

    return adata

def _filter_invalid_or_duplicate_genes(
    adata: anndata.AnnData, sample_id: str
) -> tuple[anndata.AnnData, set[str]]:
    """Remove unusable or duplicate symbols and report duplicated symbols."""
    symbols = pd.Index(adata.var_names.astype(str))
    upper = symbols.str.strip().str.upper()
    invalid_tokens = {"", "NA", "N/A", "NAN", "NONE", "NULL"}
    invalid = np.asarray(upper.isin(invalid_tokens))
    duplicated = np.asarray(symbols.duplicated(keep=False))
    keep = ~(invalid | duplicated)

    n_removed = int((~keep).sum())
    if n_removed:
        _info(
            f"  [{sample_id}] Excluded {n_removed} unusable or duplicated "
            "gene-symbol rows."
        )
    return adata[:, keep].copy(), set(symbols[duplicated].astype(str))

def load_samples() -> anndata.AnnData:
    """
    Module 1: Auto-detect and load sample directories or a flat 3CA bundle.

    Barcode prefixes come from the input directory name. For a flat bundle,
    obs.sample_id retains the source sample ID from each cell's metadata.
    When combining input units, validate their gene sets before concatenation.
    """
    _banner("MODULE 1 — DATA INGESTION")

    root    = Path(DATA_ROOT)
    adatas  = []
    skipped = []
    globally_excluded_symbols: set[str] = set()

    # This input stores one shared gene list at DATA_ROOT/Genes.txt.  Keep
    # support for a per-sample gene file as well; the downstream preprocessing
    # and validation logic is unchanged.
    shared_gene_path = root / "Genes.txt"
    if not shared_gene_path.is_file():
        shared_gene_path = None

    subdirs = sorted([d for d in root.iterdir() if d.is_dir()])
    # Bassez is supplied as one flat 3CA bundle. Treat DATA_ROOT itself as the
    # input unit only when it satisfies an existing supported raw-count format;
    # preserve its cell-level source sample IDs instead of replacing them with
    # the directory name.
    if not subdirs and _detect_format(root, shared_gene_path) is not None:
        sample_dirs = [root]
        _info("Found flat Bassez 3CA bundle at DATA_ROOT")
    else:
        sample_dirs = subdirs
        _info(f"Found {len(subdirs)} subdirectories under {DATA_ROOT}")

    for sample_dir in sample_dirs:
        sid = sample_dir.name
        fmt = _detect_format(sample_dir, shared_gene_path)

        if fmt is None:
            _warn(f"[{sid}] No supported input format was detected.")
            skipped.append(sid)
            continue

        try:
            if fmt == "standard_10x":
                adata = _read_standard_10x(sample_dir)
            elif fmt == "wu_2021":
                adata = _read_wu_2021(sample_dir)
            elif fmt == "grouped_umi":
                adata = _read_grouped_umi(sample_dir, shared_gene_path)
            else:
                raise ValueError(f"Unsupported detected format: {fmt}")
        except Exception as exc:
            _warn(f"[{sid}] Read failed ({exc}) -- skipping.")
            skipped.append(sid)
            continue

        # Validation precedes conversion: never silently truncate TPM/floats.
        _validate_raw_counts(adata.X, f"sample {sid}")
        adata.X = _as_int32_counts(adata.X)

        adata, duplicate_symbols = _filter_invalid_or_duplicate_genes(adata, sid)
        globally_excluded_symbols.update(duplicate_symbols)

        # Prefix barcodes to guarantee uniqueness across samples
        adata.obs_names = [f"{sid}_{bc}" for bc in adata.obs_names]
        if sample_dir == root and CELL_SAMPLE_ID_COL in adata.obs.columns:
            source_sample_ids = adata.obs[CELL_SAMPLE_ID_COL].astype(str).str.strip()
            if (source_sample_ids == "").any():
                raise ValueError(
                    "Flat Bassez Cells.csv contains an empty explicit sample "
                    "identifier; do not replace it with the directory name."
                )
            adata.obs["sample_id"] = source_sample_ids.to_numpy()
        else:
            adata.obs["sample_id"] = sid

        adatas.append(adata)
        _info(f"  [{sid}] {adata.n_obs:>6,} cells  "
              f"{adata.n_vars:>6,} genes  (fmt={fmt})")

    if skipped and not ALLOW_SAMPLE_SKIPS:
        raise RuntimeError(
            "Formal preprocessing aborted because intended sample(s) failed "
            f"ingestion: {', '.join(skipped)}. Set ALLOW_SAMPLE_SKIPS=True only "
            "for a predeclared, documented sample exclusion."
        )

    if not adatas:
        _error("No samples loaded. Check DATA_ROOT and directory structure.")
        sys.exit(1)

    if skipped:
        _warn(
            f"Explicitly allowed sample skips ({len(skipped)}): "
            f"{', '.join(skipped)}"
        )

    # Remove any symbol duplicated in at least one sample from every sample.
    if globally_excluded_symbols:
        adatas = [
            a[:, ~a.var_names.isin(globally_excluded_symbols)].copy()
            for a in adatas
        ]

    # Do not let an inner join silently redefine the measured gene universe.
    reference_genes = set(adatas[0].var_names.astype(str))
    gene_set_mismatches = []
    for a in adatas[1:]:
        current = set(a.var_names.astype(str))
        if current != reference_genes:
            gene_set_mismatches.append({
                "sample": str(a.obs["sample_id"].iloc[0]),
                "missing_vs_reference": len(reference_genes - current),
                "extra_vs_reference": len(current - reference_genes),
            })
    if gene_set_mismatches:
        raise ValueError(
            "Gene universes differ across samples after identifier QC; "
            "refusing a silent inner join. Diagnostics: "
            f"{gene_set_mismatches}"
        )

    # inner join: keep only genes present in ALL samples. A single flat Bassez
    # bundle already carries source sample IDs in obs and must not be relabelled
    # by anndata.concat's batch label.
    if len(adatas) == 1:
        combined = adatas[0].copy()
    else:
        combined = anndata.concat(
            adatas, join="inner", label="sample_id",
            keys=[a.obs["sample_id"].iloc[0] for a in adatas],
            merge="same",
        )
    combined.obs_names_make_unique()
    _validate_raw_counts(combined.X, "combined raw-count matrix")

    _info(f"\nCombined: {combined.n_obs:,} cells  x  {combined.n_vars:,} genes"
          f"  ({len(adatas)} samples loaded,  {len(skipped)} skipped)")

    print("\n  Per-sample cell counts:")
    counts = combined.obs["sample_id"].value_counts().sort_index()
    for sid, n in counts.items():
        print(f"    {sid:<30} {n:>7,}")

    _record("After load", combined.n_obs, combined.n_vars)
    return combined


# ════════════════════════════════════════════════════════════════════════════
#  MODULE 2 — QUALITY CONTROL
# ════════════════════════════════════════════════════════════════════════════

def run_qc(adata: anndata.AnnData) -> anndata.AnnData:
    """
    Module 2: Cell- and gene-level QC.

    Filtering order (strictly observed to allow per-step retention logging):
      1. Cell filter A : n_genes    >= MIN_GENES
      2. Cell filter B : n_genes    <= MAX_GENES
      3. Cell filter C : pct_mt     <  MAX_MT_PCT

    Genes are deliberately not filtered here. CoGAPS gene detection is
    recalculated later on the final malignant-cell raw-count matrix.
    """
    _banner("MODULE 2 — QUALITY CONTROL")
    _ensure_dir(QC_PLOT_DIR)

    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"],
        percent_top=None, log1p=False, inplace=True,
    )

    _save_violin(adata, "qc_violin_pre_filter.png",
                 "QC metrics -- before filtering")

    n0_cells = adata.n_obs

    keep = adata.obs["n_genes_by_counts"] >= MIN_GENES
    adata = adata[keep].copy()
    _info(f"After cell  filter (n_genes>={MIN_GENES}):    "
          f"{adata.n_obs:,} cells  ({100*adata.n_obs/n0_cells:.1f}% of loaded)")

    keep = adata.obs["n_genes_by_counts"] <= MAX_GENES
    adata = adata[keep].copy()
    _info(f"After cell  filter (n_genes<<={MAX_GENES}):   "
          f"{adata.n_obs:,} cells  ({100*adata.n_obs/n0_cells:.1f}% of loaded)")

    keep = adata.obs["pct_counts_mt"] < MAX_MT_PCT
    adata = adata[keep].copy()
    _info(f"After cell  filter (pct_mt<{MAX_MT_PCT}):     "
          f"{adata.n_obs:,} cells  ({100*adata.n_obs/n0_cells:.1f}% of loaded)")

    _save_violin(adata, "qc_violin_post_filter.png",
                 "QC metrics -- after filtering")
    _save_qc_scatter(adata)

    # Defensive zero-vector removal after cell QC.
    _ne = np.asarray(adata.X.sum(axis=1)).ravel() > 0
    if (~_ne).sum():
        _warn(f"Dropping {int((~_ne).sum())} zero-count cell(s) after QC")
        adata = adata[_ne].copy()

    _record("After QC", adata.n_obs, adata.n_vars)
    return adata


def _save_violin(adata: anndata.AnnData, fname: str, title: str) -> None:
    keys = [k for k in
            ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
            if k in adata.obs.columns]
    fig, axes = plt.subplots(1, len(keys), figsize=(5 * len(keys), 4))
    if len(keys) == 1:
        axes = [axes]
    for ax, key in zip(axes, keys):
        ax.violinplot(adata.obs[key].dropna(), showmedians=True)
        ax.set_title(key)
        ax.set_xticks([])
    fig.suptitle(title)
    plt.tight_layout()
    out = Path(QC_PLOT_DIR) / fname
    plt.savefig(out, dpi=300)
    plt.close(fig)
    _info(f"Saved: {out}")


def _save_qc_scatter(adata: anndata.AnnData) -> None:
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.scatter(adata.obs["n_genes_by_counts"],
               adata.obs["pct_counts_mt"],
               s=1, alpha=0.3, rasterized=True)
    ax.axhline(MAX_MT_PCT, color="red",  lw=1, ls="--",
               label=f"MT% < {MAX_MT_PCT}")
    ax.axvline(MIN_GENES,  color="blue", lw=1, ls="--",
               label=f"n_genes >= {MIN_GENES}")
    ax.axvline(MAX_GENES,  color="blue", lw=1, ls="--",
               label=f"n_genes <= {MAX_GENES}")
    ax.set_xlabel("n_genes_by_counts")
    ax.set_ylabel("pct_counts_mt")
    ax.legend(fontsize=7)
    plt.tight_layout()
    out = Path(QC_PLOT_DIR) / "qc_scatter.png"
    plt.savefig(out, dpi=300)
    plt.close(fig)
    _info(f"Saved: {out}")


# ════════════════════════════════════════════════════════════════════════════
#  MODULE 3 — NORMALISATION
# ════════════════════════════════════════════════════════════════════════════

def normalize(adata: anndata.AnnData) -> anndata.AnnData:
    """
    Module 3: CPT10k normalisation + log1p.

    Raw integer counts are preserved in adata.layers['counts'] for CoGAPS
    multinomial-deviance feature selection.

    adata.X after this step contains non-negative log1p(CPT10k)
    expression for CoGAPS.
    """
    _banner("MODULE 3 — NORMALISATION")

    # Preserve raw counts before any modification
    if sp.issparse(adata.X):
        adata.layers["counts"] = adata.X.copy()
    else:
        adata.layers["counts"] = sp.csr_matrix(
            np.asarray(adata.X, dtype=np.int32)
        )

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.uns["normalised"] = True

    xmin = (adata.X.data.min() if sp.issparse(adata.X)
            else float(adata.X.min()))
    assert xmin >= 0.0, "FATAL: negative values in adata.X after log1p."

    # X stores normalized expression. CoGAPS gene selection uses the raw UMI counts.
    _info("adata.X               : log1p(CPT10k)  -- used for all analysis")
    _info("adata.layers['counts']: raw int32      -- used for CoGAPS selection")
    _info(f"adata.X min value     : {xmin:.4f}  (must be >= 0)  OK")

    _record("After normalisation", adata.n_obs, adata.n_vars)
    return adata


# ════════════════════════════════════════════════════════════════════════════
#  MODULE 4 — MALIGNANT CELL IDENTIFICATION
# ════════════════════════════════════════════════════════════════════════════

def identify_malignant(adata: anndata.AnnData) -> anndata.AnnData:
    """Module 4 (3CA-only): malignant cells from 3CA curated annotation."""
    _banner("MODULE 4 — MALIGNANT CELL IDENTIFICATION")
    if MALIGNANT_MODE != "annotation":
        _error(f"3CA-only build supports 'annotation' only (got '{MALIGNANT_MODE}').")
        sys.exit(1)
    return _track_a(adata)

# ── Track A ───────────────────────────────────────────────────────────────

def _track_a(adata: anndata.AnnData) -> anndata.AnnData:
    """
    3CA curated annotation (Gavish et al., Nature 2023).
    Annotation already in adata.obs (ingested by _read_3ca), co-ordered with
    the matrix; alignment is guaranteed by construction — no re-matching.
    """
    _info("Track A -- 3CA curated annotation (read directly from obs)")

    if CELLTYPE_COL not in adata.obs.columns:
        _error(f"Column '{CELLTYPE_COL}' not in obs. Available: "
               f"{list(adata.obs.columns)}. Did _read_3ca ingest Cells.csv?")
        sys.exit(1)

    # Verified patient ID from Samples.csv is retained as metadata.
    if PATIENT_ID_COL in adata.obs.columns:
        adata.obs["patient_id"] = adata.obs[PATIENT_ID_COL].astype(str)
        _info(f"Patient IDs: {adata.obs['patient_id'].nunique()} unique "
              "(mapped from Samples.csv patient metadata)")
    else:
        raise RuntimeError(
            f"Verified patient metadata column '{PATIENT_ID_COL}' is missing "
            "after Bassez sample-scope filtering; do not default it from sample_id."
        )

    labels = adata.obs[CELLTYPE_COL].astype(str)
    malignant_mask = (labels == MALIGNANT_LABEL).values
    n_mal = int(malignant_mask.sum())

    _info(f"MALIGNANT_LABEL : '{MALIGNANT_LABEL}'")
    _info(f"Malignant cells : {n_mal:,} ({100*n_mal/adata.n_obs:.1f}% of QC-passed)")

    if n_mal == 0:
        _error(
            f"Zero cells matched the exact source label '{MALIGNANT_LABEL}'. "
            f"Top '{CELLTYPE_COL}' values: "
            f"{labels.value_counts().head(15).to_dict()}. Do not reinterpret "
            "Epithelial or cancer-sample epithelial labels as malignant."
        )
        sys.exit(1)

    adata = adata[malignant_mask].copy()
    adata.obs["is_malignant"]    = True
    adata.obs["cnv_available"]   = False
    adata.obs["celltype_method"] = "3ca_curated_annotation"

    _info("Malignant-cell QC summary:")
    for k, lbl in [("n_genes_by_counts", "n_genes"),
                   ("total_counts", "total_counts"),
                   ("pct_counts_mt", "MT%")]:
        q = adata.obs[k]
        _info(f"  {lbl:<13} median={q.median():.1f}  "
              f"IQR={q.quantile(.25):.1f}-{q.quantile(.75):.1f}")

    _record("After malignant selection", adata.n_obs, adata.n_vars)
    return adata

# ════════════════════════════════════════════════════════════════════════════
#  MODULE 5 — HARMONY BATCH CORRECTION
# ════════════════════════════════════════════════════════════════════════════

def run_harmony(adata: anndata.AnnData) -> anndata.AnnData:
    """
    Module 5: PCA -> Harmony batch correction.

    Backend: harmony-pytorch (Li et al., compatible with Korsunsky et al.,
    Nat Methods 2019). Uses PyTorch for core computation; GPU-accelerated
    automatically if CUDA is available.

    Harmony corrects obsm['X_pca_harmony'] only.
    adata.X (log-normalised) is NOT modified.
    """
    _banner("MODULE 5 — HARMONY BATCH CORRECTION")

    try:
        from harmony import harmonize as _harmony_run
        import torch
        device = "cuda" if torch.cuda.is_available() else "cpu"
        _info(f"harmony-pytorch backend  device={device}")
    except ImportError:
        _error("harmony-pytorch not found. "
               "Install with:  pip install harmony-pytorch")
        sys.exit(1)

    _info(f"PCA: n_comps={N_PCS}")
    sc.pp.pca(adata, n_comps=N_PCS, random_state=RANDOM_SEED)

    n_batches = adata.obs[HARMONY_BATCH_KEY].nunique()
    if n_batches < 2:
        _warn(f"Only {n_batches} batch(es) in '{HARMONY_BATCH_KEY}'. "
              "Harmony is a no-op but will proceed.")

    _info(f"Harmony: batch_key='{HARMONY_BATCH_KEY}'  ({n_batches} batches)")

    # harmony-pytorch expects numpy array + list of batch labels
    pca_matrix   = adata.obsm["X_pca"]                        # (cells, n_pcs)
    batch_labels = adata.obs[HARMONY_BATCH_KEY].tolist()

    meta_data = pd.DataFrame({HARMONY_BATCH_KEY: batch_labels})
    harmony_result = _harmony_run(
        pca_matrix,
        meta_data,
        [HARMONY_BATCH_KEY],
        random_state=RANDOM_SEED,
    )

    # Result is a numpy array (cells, n_pcs)
    adata.obsm["X_pca_harmony"] = harmony_result
    _info("Harmony complete OK")
    _info("adata.X unchanged -- Harmony modifies embedding only.")

    # UMAP for QC visualisation
    _info("Computing UMAP on Harmony coordinates")
    sc.pp.neighbors(adata, use_rep="X_pca_harmony",
                    random_state=RANDOM_SEED)
    sc.tl.umap(adata, random_state=RANDOM_SEED)

    _ensure_dir(QC_PLOT_DIR)
    fig, ax = plt.subplots(figsize=(7, 6))
    umap_coords = adata.obsm["X_umap"]
    # Colour by major cell type for one sample and by sample ID otherwise.
    umap_col = CELLTYPE_COL if (CELLTYPE_COL in adata.obs.columns
                                and adata.obs[CELLTYPE_COL].nunique() > 1) else HARMONY_BATCH_KEY
    labels      = adata.obs[umap_col].astype("category")
    for cat in labels.cat.categories:
        mask = (labels == cat).values
        ax.scatter(umap_coords[mask, 0], umap_coords[mask, 1],
                   s=1, alpha=0.4, label=cat, rasterized=True)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title(f"UMAP by {umap_col} (post-Harmony)" if umap_col == HARMONY_BATCH_KEY
                 else f"UMAP by {umap_col} (malignant cells)")
    ax.legend(markerscale=4, fontsize=6,
              bbox_to_anchor=(1.01, 1), loc="upper left")
    plt.tight_layout()
    out = Path(QC_PLOT_DIR) / "umap_samples.png"
    plt.savefig(out, dpi=120, bbox_inches="tight")
    plt.close(fig)
    _info(f"UMAP saved: {out}")

    # ── UMAP by subtype (malignant cells only) ──
    subtype_col = "subtype" if "subtype" in adata.obs.columns else CELLTYPE_COL
    if subtype_col in adata.obs.columns and adata.obs[subtype_col].nunique() > 1:
        _ensure_dir(QC_PLOT_DIR)
        fig, ax = plt.subplots(figsize=(8, 7))
        umap_coords = adata.obsm["X_umap"]
        labels = adata.obs[subtype_col].astype("category")
        for cat in labels.cat.categories:
            mask = (labels == cat).values
            ax.scatter(umap_coords[mask, 0], umap_coords[mask, 1],
                       s=2, alpha=0.5, label=cat, rasterized=True)
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
        ax.set_title(f"UMAP by {subtype_col} (malignant cells)")
        ax.legend(markerscale=3, fontsize=6,
                  bbox_to_anchor=(1.01, 1), loc="upper left")
        plt.tight_layout()
        out = Path(QC_PLOT_DIR) / "umap_malignant_subtypes.png"
        plt.savefig(out, dpi=300, bbox_inches="tight")
        plt.close(fig)
        _info(f"UMAP (subtypes) saved: {out}")

    _record("After Harmony", adata.n_obs, adata.n_vars)
    return adata

# ════════════════════════════════════════════════════════════════════════════
#  MODULE 6 — FEATURE SELECTION
# ════════════════════════════════════════════════════════════════════════════

def _technical_exclusion_reasons(genes: np.ndarray) -> np.ndarray:
    """Return explicit CoGAPS technical-exclusion reasons per gene."""
    upper = pd.Index(genes.astype(str)).str.upper()
    reasons = np.full(len(genes), "", dtype=object)

    def add(mask, reason):
        idx = np.flatnonzero(np.asarray(mask))
        for i in idx:
            reasons[i] = f"{reasons[i]};{reason}".strip(";")

    add(upper.str.startswith("MT-"), "mitochondrial")
    add(upper.str.startswith("RPL"), "ribosomal_RPL")
    add(upper.str.startswith("RPS"), "ribosomal_RPS")
    return reasons


def _multinomial_deviance(X) -> np.ndarray:
    """
    Per-gene multinomial deviance under the independence null.

    X is cells x genes and must contain raw non-negative counts. The
    calculation is sparse and only non-zero observations contribute:
      D_g = 2 sum_i y_ig log(y_ig / expected_ig)
    where expected_ig = cell_total_i * gene_total_g / grand_total.
    """
    X = X.tocsr(copy=True) if sp.issparse(X) else sp.csr_matrix(X)
    X.eliminate_zeros()
    _validate_raw_counts(X, "multinomial-deviance input")

    cell_totals = np.asarray(X.sum(axis=1), dtype=np.float64).ravel()
    gene_totals = np.asarray(X.sum(axis=0), dtype=np.float64).ravel()
    grand_total = float(gene_totals.sum())
    if grand_total <= 0:
        raise ValueError("Multinomial-deviance input has zero grand total.")

    coo = X.tocoo(copy=False)
    y = coo.data.astype(np.float64, copy=False)
    expected = (
        cell_totals[coo.row] * gene_totals[coo.col] / grand_total
    )
    if np.any(expected <= 0):
        raise ValueError("Non-positive expected count encountered in deviance.")

    contribution = 2.0 * y * np.log(y / expected)
    deviance = np.bincount(
        coo.col, weights=contribution, minlength=X.shape[1]
    ).astype(np.float64)
    # Round-off can produce tiny negative values for nearly null genes.
    deviance[(deviance < 0) & (deviance > -1e-10)] = 0.0
    if not np.isfinite(deviance).all() or np.any(deviance < 0):
        raise FloatingPointError("Invalid multinomial deviance values produced.")
    return deviance


def _rank_cogaps_genes(
    raw_counts,
    genes: np.ndarray,
    detection_fraction: float,
    technical_reasons: np.ndarray,
) -> dict:
    """Select the top 3,000 technically valid genes after detection filtering.

    This is the declared no-candidate-pool contract: technical exclusion is
    applied before multinomial-deviance ranking, with the final 3,000 selected
    directly from the eligible ranked genes.
    """
    n_cells = raw_counts.shape[0]
    min_cells = max(1, int(np.ceil(detection_fraction * n_cells)))
    n_detected = np.asarray(raw_counts.getnnz(axis=0)).ravel()
    passes_detection = n_detected >= min_cells
    eligible = passes_detection & (technical_reasons == "")
    eligible_idx = np.flatnonzero(eligible)

    if eligible_idx.size == 0:
        raise ValueError(
            f"No technically valid genes pass detection at fraction "
            f"{detection_fraction:g}."
        )

    deviance_values = _multinomial_deviance(raw_counts[:, eligible_idx])
    eligible_genes = genes[eligible_idx].astype(str)
    order = np.lexsort((eligible_genes, -deviance_values))
    ranked_idx = eligible_idx[order]
    ranked_deviance = deviance_values[order]

    n_select = min(N_COGAPS_GENES, ranked_idx.size)
    selected_idx = ranked_idx[:n_select]

    rank = np.full(len(genes), np.nan, dtype=float)
    deviance = np.full(len(genes), np.nan, dtype=float)
    selected = np.zeros(len(genes), dtype=bool)
    rank[ranked_idx] = np.arange(1, ranked_idx.size + 1, dtype=float)
    deviance[ranked_idx] = ranked_deviance
    selected[selected_idx] = True

    return {
        "fraction": float(detection_fraction),
        "min_cells": min_cells,
        "n_detected": n_detected,
        "passes_detection": passes_detection,
        "eligible": eligible,
        "deviance": deviance,
        "rank": rank,
        "selected": selected,
        "selected_genes": genes[selected_idx].astype(str).tolist(),
    }


def _rank_spearman(result_a: dict, result_b: dict) -> float:
    shared = np.isfinite(result_a["rank"]) & np.isfinite(result_b["rank"])
    if shared.sum() < 2:
        return np.nan
    return float(
        pd.Series(result_a["rank"][shared]).corr(
            pd.Series(result_b["rank"][shared]), method="spearman"
        )
    )


def _jaccard(items_a, items_b) -> float:
    a, b = set(items_a), set(items_b)
    union = a | b
    return float(len(a & b) / len(union)) if union else np.nan


def _load_extra_gene_categories() -> dict[str, set]:
    if not GENE_CATEGORY_FILE:
        return {}
    p = Path(GENE_CATEGORY_FILE)
    if not p.is_file():
        raise FileNotFoundError(f"Gene-category file not found: {p}")
    table = _read_table(GENE_CATEGORY_FILE)
    missing = [
        c for c in (GENE_CATEGORY_GENE_COL, GENE_CATEGORY_COL)
        if c not in table.columns
    ]
    if missing:
        raise ValueError(
            f"Gene-category file missing columns {missing}; "
            f"available={list(table.columns)}"
        )
    table = table[[GENE_CATEGORY_GENE_COL, GENE_CATEGORY_COL]].dropna().astype(str)
    out = {}
    for category, group in table.groupby(GENE_CATEGORY_COL):
        out[str(category)] = set(group[GENE_CATEGORY_GENE_COL].str.strip()) - {""}
    return out


def _gene_category_masks(genes: np.ndarray) -> dict[str, np.ndarray]:
    upper = pd.Index(genes.astype(str)).str.upper()
    masks = {
        "mitochondrial": np.asarray(upper.str.startswith("MT-")),
        "ribosomal_RPL": np.asarray(upper.str.startswith("RPL")),
        "ribosomal_RPS": np.asarray(upper.str.startswith("RPS")),
        "immunoglobulin": np.asarray(
            upper.str.startswith(("IGH", "IGK", "IGL"))
        ),
        "hemoglobin": np.asarray(upper.str.startswith("HB")),
    }
    for category, members in _load_extra_gene_categories().items():
        masks[category] = np.asarray([str(g) in members for g in genes])
    return masks


def _select_cogaps_features(adata: anndata.AnnData):
    """Select the fixed top-3,000 CoGAPS genes and write CoGAPS-only audits."""
    if "counts" not in adata.layers:
        raise KeyError("adata.layers['counts'] is required for deviance selection.")

    raw_counts = adata.layers["counts"]
    raw_counts = (
        raw_counts.tocsr(copy=True)
        if sp.issparse(raw_counts)
        else sp.csr_matrix(raw_counts)
    )
    raw_counts.eliminate_zeros()
    _validate_raw_counts(raw_counts, "malignant-cell raw-count matrix")

    genes = adata.var_names.to_numpy(dtype=str)
    if pd.Index(genes).has_duplicates:
        raise ValueError("Duplicate gene symbols remain before CoGAPS selection.")
    technical_reasons = _technical_exclusion_reasons(genes)

    fractions = tuple(dict.fromkeys(
        (MAIN_DETECTION_FRACTION,) + tuple(AUDIT_DETECTION_FRACTIONS)
    ))
    results = {
        fraction: _rank_cogaps_genes(
            raw_counts, genes, fraction, technical_reasons
        )
        for fraction in fractions
    }
    main = results[MAIN_DETECTION_FRACTION]
    if len(main["selected_genes"]) != N_COGAPS_GENES:
        raise ValueError(
            f"Only {len(main['selected_genes']):,} eligible genes remain at the "
            f"{100 * MAIN_DETECTION_FRACTION:g}% main detection floor; "
            f"exactly {N_COGAPS_GENES:,} are required."
        )

    manifest = pd.DataFrame({
        "gene": genes,
        "n_cells_detected": main["n_detected"].astype(int),
        "detection_fraction": main["n_detected"] / adata.n_obs,
        "technical_exclusion": technical_reasons,
        "deviance": main["deviance"],
        "deviance_rank": pd.array(main["rank"], dtype="Int64"),
        "selected_top3000": main["selected"],
    })
    for fraction, result in results.items():
        key = str(fraction).replace(".", "_")
        manifest[f"passes_detection_{key}"] = result["passes_detection"]

    main_result = results[MAIN_DETECTION_FRACTION]
    audit_rows = []
    category_rows = []
    category_masks = _gene_category_masks(genes)

    for fraction, result in results.items():
        row = {
            "detection_fraction": fraction,
            "minimum_detected_cells": result["min_cells"],
            "n_pass_detection": int(result["passes_detection"].sum()),
            "n_technical_excluded_after_detection": int(
                (result["passes_detection"] & (technical_reasons != "")).sum()
            ),
            "n_deviance_ranked": int(result["eligible"].sum()),
            "n_selected": len(result["selected_genes"]),
            "top3000_jaccard_vs_main": _jaccard(
                result["selected_genes"], main_result["selected_genes"]
            ),
            "deviance_rank_spearman_vs_main": _rank_spearman(
                result, main_result
            ),
        }
        audit_rows.append(row)

        scopes = {
            "passes_detection": result["passes_detection"],
            "deviance_candidates": result["eligible"],
            "selected_top3000": result["selected"],
        }
        for scope, scope_mask in scopes.items():
            denominator = int(scope_mask.sum())
            for category, category_mask in category_masks.items():
                count = int((scope_mask & category_mask).sum())
                category_rows.append({
                    "detection_fraction": fraction,
                    "scope": scope,
                    "category": category,
                    "n_genes": count,
                    "scope_total_genes": denominator,
                    "fraction_of_scope": (
                        count / denominator if denominator else np.nan
                    ),
                })

    audit = pd.DataFrame(audit_rows).sort_values("detection_fraction")
    categories = pd.DataFrame(category_rows).sort_values(
        ["detection_fraction", "scope", "category"]
    )

    manifest.to_csv(
        Path(OUTPUT_DIR) / GENE_MANIFEST_FILE, sep="\t", index=False, na_rep="NA"
    )
    audit.to_csv(
        Path(OUTPUT_DIR) / DETECTION_AUDIT_FILE,
        sep="\t", index=False, na_rep="NA",
    )
    categories.to_csv(
        Path(OUTPUT_DIR) / GENE_CATEGORY_FILE_OUT,
        sep="\t", index=False, na_rep="NA",
    )

    cogaps_genes = main["selected_genes"]
    gene_path = Path(OUTPUT_DIR) / GENE_LIST_FILE
    gene_path.write_text("\n".join(cogaps_genes), encoding="utf-8")
    _info(
        f"CoGAPS gene set : {len(cogaps_genes):,} top multinomial-deviance "
        f"genes at detection>={100 * MAIN_DETECTION_FRACTION:g}%"
    )
    _info(f"  Top-10 CoGAPS genes: {cogaps_genes[:10]}")
    _info(f"Saved: {gene_path}")
    return cogaps_genes

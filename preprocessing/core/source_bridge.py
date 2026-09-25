"""Load locally versioned cohort adapters and run their shared contract."""

from __future__ import annotations

import importlib.util
from pathlib import Path
from types import ModuleType

from cohorts.specs import CohortSpec


def load_cohort_source(spec: CohortSpec) -> ModuleType:
    if not spec.source_script.is_file():
        raise FileNotFoundError(f"Cohort adapter not found: {spec.source_script}")
    module_name = f"_cohort_{spec.key}"
    module_spec = importlib.util.spec_from_file_location(module_name, spec.source_script)
    if module_spec is None or module_spec.loader is None:
        raise ImportError(f"Cannot load cohort adapter: {spec.source_script}")
    module = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    return module


def configure_output(module: ModuleType, output_dir: Path) -> None:
    """Redirect every cohort artifact to the versioned project output directory."""
    output_dir.mkdir(parents=True, exist_ok=False)
    module.OUTPUT_DIR = str(output_dir)
    if hasattr(module, "QC_PLOT_DIR"):
        module.QC_PLOT_DIR = str(output_dir / "qc_plots")


def configure_inputs(module: ModuleType, input_paths: dict[str, str]) -> None:
    """Inject validated raw-input paths; adapters never own machine-specific paths."""
    for adapter_name, path in input_paths.items():
        setattr(module, adapter_name, path)


def run_to_malignant_checkpoint(module: ModuleType, spec: CohortSpec):
    """Run ingestion, scope, QC, normalisation, and malignant-cell selection."""
    if hasattr(module, "_RETENTION"):
        module._RETENTION.clear()
    if spec.raw_metadata_validator:
        getattr(module, spec.raw_metadata_validator)()
    adata = module.load_samples()
    if spec.scope_function:
        adata = getattr(module, spec.scope_function)(adata)
    adata = module.run_qc(adata)
    adata = module.normalize(adata)
    return module.identify_malignant(adata)


def run_embedding_contract(module: ModuleType, spec: CohortSpec, adata):
    """Run the configured visualisation branch without touching ``adata.X``."""
    if not module.SKIP_HARMONY:
        return module.run_harmony(adata)

    module._banner("MODULE 5 — HARMONY BATCH CORRECTION")
    module._info("SKIP_HARMONY=True — using the configured visualisation branch.")
    module.sc.pp.pca(adata, n_comps=module.N_PCS, random_state=module.RANDOM_SEED)
    if spec.skip_harmony_layout == "pca_harmony":
        adata.obsm["X_pca_harmony"] = adata.obsm["X_pca"]
        module.sc.pp.neighbors(
            adata, use_rep="X_pca_harmony", random_state=module.RANDOM_SEED
        )
    elif spec.skip_harmony_layout == "pca":
        module.sc.pp.neighbors(adata, use_rep="X_pca", random_state=module.RANDOM_SEED)
    else:
        raise ValueError(f"Unsupported skip-Harmony contract: {spec.skip_harmony_layout}")
    module.sc.tl.umap(adata, random_state=module.RANDOM_SEED)
    module._record("After Harmony", adata.n_obs, adata.n_vars)
    return adata


def select_cogaps_features(module: ModuleType, adata) -> list[str]:
    """Run the cohort adapter's direct-top-3000 CoGAPS feature selector."""
    return module._select_cogaps_features(adata)

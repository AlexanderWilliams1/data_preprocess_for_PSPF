"""Single shared runner for the final direct-top-3000 preprocessing contract."""

from __future__ import annotations

from pathlib import Path

from cohorts.specs import CohortSpec
from core.export import COGAPS_OUTPUT, export_cogaps
from core.source_bridge import (
    configure_inputs,
    configure_output,
    load_cohort_source,
    run_embedding_contract,
    run_to_malignant_checkpoint,
    select_cogaps_features,
)
from core.configuration import resolve_input_paths


def run_cohort(spec: CohortSpec, config_path: Path | None = None) -> Path:
    """Run one cohort with all artifacts under this project's ``output`` directory."""
    if spec.output_dir.exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing cohort output: {spec.output_dir}."
        )
    module = load_cohort_source(spec)
    input_paths = resolve_input_paths(spec, config_path)
    configure_inputs(module, input_paths)
    configure_output(module, spec.output_dir)
    module._banner(f"FINAL DIRECT-TOP-3000 PREPROCESSING — {spec.display_name}")
    module._info(f"Cohort adapter: {spec.source_script}")
    module._info("Raw input locations: supplied by pipeline_config.json")
    module._info(f"Output: {spec.output_dir}")

    adata = run_to_malignant_checkpoint(module, spec)
    adata = run_embedding_contract(module, spec, adata)
    cogaps_genes = select_cogaps_features(module, adata)
    shape = export_cogaps(module, adata, cogaps_genes, spec.output_dir)
    result = spec.output_dir / COGAPS_OUTPUT
    if not result.is_file():
        raise RuntimeError(f"CoGAPS export was not created: {result}")
    module._info(f"CoGAPS export complete: {shape[0]} genes x {shape[1]} cells")
    return result

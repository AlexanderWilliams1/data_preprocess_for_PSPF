# Portable unified breast scRNA-seq preprocessing

This directory contains the versioned CoGAPS-only preprocessing workflow for
Wu2021, Pal2021, and Bassez2021. Raw input paths are defined directly in the
tracked, root-level `pipeline_config.json`. Update that visible file if the
project is moved or raw data are relocated. All generated artifacts are placed
under this project's relative `output/` directory.

Use [`RUN_AND_REPRODUCE.md`](RUN_AND_REPRODUCE.md) as the supported runbook.

## Frozen analytical contract

```text
metadata-defined cohort scope
-> QC: 500 <= detected genes <= 7500 and mitochondrial fraction < 20%
-> library-size normalisation to 10,000 and log1p
-> exact cell_type == Malignant
-> raw-count detection >= 0.1%
-> remove MT-, RPL-, and RPS-prefixed genes
-> multinomial deviance on remaining eligible genes only
-> deterministic descending deviance ranking (gene symbol breaks ties)
-> direct top 3,000 genes
-> log1p(CPT10k) genes-by-cells CoGAPS HDF5
```

## Layout

```text
pipeline_config.json       direct raw-input paths
conda-explicit-lock.txt    exact Windows/Conda package lock for this release
cohort_sources/            locally versioned Wu, Pal, and Bassez adapters
preprocessing/             shared entry point and shared CoGAPS export
output/                    generated artifacts only; ignored by Git
```

# Unified breast scRNA-seq preprocessing for PSPF

This directory contains the versioned CoGAPS-only preprocessing workflow for
Wu2021, Pal2021, and Bassez2021. Raw input paths are stored in a local
`pipeline_config.json`, created from the tracked
`pipeline_config.example.json`. Each user updates only the local configuration
for their machine. All generated artifacts are placed under this project's
relative `output/` directory.

For reproducing the study, use the frozen input data archived at
[Zenodo (10.5281/zenodo.22979436)](https://doi.org/10.5281/zenodo.22979436)
in preference to re-downloading mutable copies from live source sites. These are
inputs to this preprocessing workflow, not precomputed CoGAPS outputs. Configure
`pipeline_config.json` to the extracted local paths; the resulting
`output/<cohort>/cogaps_input.h5ad` files are the inputs consumed by
PSPF-CoGAPS.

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

## Project structure

```text
data_preprocess_for_PSPF/
│
├── README.md                         # setup, execution, and reproducibility instructions
├── pipeline_config.example.json      # tracked template for local raw-data paths
├── pipeline_config.json              # created locally by each user; ignored by Git
├── conda-explicit-lock.txt           # exact Windows x86-64 Conda environment
│
├── cohort_sources/                   # locally versioned cohort-specific adapters
│   ├── wu2021.py                     # Wu2021 loading, metadata handling, and cohort logic
│   ├── pal2021.py                    # Pal2021 loading, metadata handling, and cohort logic
│   └── bassez2021.py                 # Bassez2021 loading, metadata handling, and cohort logic
│
├── preprocessing/
│   ├── run_preprocessing.py          # command-line entry point; runs one selected cohort
│   ├── runner.py                     # coordinates one cohort through the shared contract
│   │
│   ├── cohorts/
│   │   └── specs.py                  # cohort metadata, adapter mapping, and output locations
│   │
│   └── core/
│       ├── configuration.py          # loads and validates local input paths
│       ├── source_bridge.py          # connects one cohort adapter to the shared runner
│       └── export.py                 # writes CoGAPS matrix and co-ordered output artifacts
│
└── output/                            # created locally after execution; ignored by Git
    ├── Wu2021/                        # Wu2021 outputs only
    ├── Pal2021/                       # Pal2021 outputs only
    └── Bassez2021/                    # Bassez2021 outputs only
```

# Run and reproduce

This English runbook reproduces the three-cohort CoGAPS preprocessing release.

## 1. Get the project and prepare the project tree

For the first checkout:

```powershell
git clone https://github.com/AlexanderWilliams1/data_preprocess_for_PSPF.git
cd .\data_preprocess_for_PSPF
Copy-Item .\pipeline_config.example.json .\pipeline_config.json
notepad .\pipeline_config.json
```

Set the raw-data paths in `pipeline_config.json` for the local machine.

For later synchronization of an existing checkout:

```powershell
git pull --ff-only origin main
```

Run all remaining commands from the project root. The runner refuses to
overwrite an existing cohort directory. Before a clean run,
`output/Wu2021`, `output/Pal2021`, and `output/Bassez2021` must not exist.

## 2. Prepare the software environment

This repository is Python-only. No R installation is required. Keep the Conda
environment name `general`, matching the main PSPF repository and the tracked
study runners.

Two setup routes are provided. For the closest reproduction of the study
software environment, use the archived Conda environment.

### Option 1: Archived Conda environment (preferred)

The PSPF study Conda environment is archived on Zenodo:

[PSPF archived Conda environment](https://doi.org/10.5281/zenodo.23060002)

Use this archived environment in preference to reconstructing the environment
manually, especially for numerical reproduction or automated/agent-based
reproduction.

Download the environment archive from the Zenodo record and restore it so that
Conda exposes the environment as `general`. The exact extraction command
depends on the archive format distributed in the record; do not substitute a
newly solved environment for the archived one when exact software reproduction
is the goal.

After restoring the archived environment, verify it with:

```powershell
conda env list
conda run -n general python --version
conda run -n general python -c "import anndata, scanpy, h5py, numpy, pandas, scipy; print('preprocessing environment import check: PASS')"
```

### Option 2: Repository-recorded Conda lock

For a repository-local reconstruction on Windows x86-64 (`win-64`), use the
tracked `conda-explicit-lock.txt`. It records the exact package set previously
used for this preprocessing workflow.

From the repository root:

```powershell
conda create -n general --file .\conda-explicit-lock.txt
conda activate general
python --version
python -c "import anndata, scanpy, h5py, numpy, pandas, scipy; print('preprocessing environment import check: PASS')"
```

If PowerShell has not been initialised for Conda, invoke Conda through
`conda.bat` in the same command shell. This repository does not use the main
PSPF `requirements.txt` as a substitute for its own explicit Conda lock.

## 3. Verify direct input configuration

Confirm that the local `pipeline_config.json` contains the correct absolute
paths for each required raw-data directory and metadata CSV. The runner
validates each configured directory and file before loading data.

## 4. Run all cohorts

From the project root with `general` active, run:

```powershell
python .\preprocessing\run_preprocessing.py --cohort wu2021 --config .\pipeline_config.json
python .\preprocessing\run_preprocessing.py --cohort pal2021 --config .\pipeline_config.json
python .\preprocessing\run_preprocessing.py --cohort bassez2021 --config .\pipeline_config.json
```

The only supported entry point is `preprocessing/run_preprocessing.py`.
Each successful command prints `PREPROCESSING_COMPLETE`.

## 5. Expected outputs

All artifacts are written only below this versioned project's `output/`
directory:

```text
output/Wu2021/cogaps_input.h5ad
output/Pal2021/cogaps_input.h5ad
output/Bassez2021/cogaps_input.h5ad
```

Each cohort directory also contains the selected gene list, a CoGAPS-only
feature manifest, a detection-threshold audit, category-composition audit,
excluded-cell table, cell metadata, and QC plots.

## 6. Required byte-level check

Compare each generated `cogaps_input.h5ad` to the read-only reference
release using SHA-256 and a byte-wise equality test. A successful comparison
requires matching byte counts, matching SHA-256 values, and `ByteIdentical :
True` for all three cohorts. Set `$reference` to the reference output
directory before running the check.

```powershell
$reference = 'PATH_TO_REFERENCE_OUTPUT'
$current = Join-Path (Get-Location) 'output'
'Wu2021','Pal2021','Bassez2021' | ForEach-Object {
  $cohort = $_
  $left = Join-Path $reference "$cohort\cogaps_input.h5ad"
  $right = Join-Path $current "$cohort\cogaps_input.h5ad"
  [PSCustomObject]@{
    Cohort = $cohort
    ReferenceBytes = (Get-Item -LiteralPath $left).Length
    CurrentBytes = (Get-Item -LiteralPath $right).Length
    ReferenceSHA256 = (Get-FileHash -LiteralPath $left -Algorithm SHA256).Hash
    CurrentSHA256 = (Get-FileHash -LiteralPath $right -Algorithm SHA256).Hash
    ByteIdentical = [System.Linq.Enumerable]::SequenceEqual(
      [System.IO.File]::ReadAllBytes($left),
      [System.IO.File]::ReadAllBytes($right)
    )
  }
} | Format-List
```

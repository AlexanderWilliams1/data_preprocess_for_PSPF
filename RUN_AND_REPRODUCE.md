# Run and reproduce

This English runbook reproduces the three-cohort CoGAPS preprocessing release.

## 1. Prepare the project tree

Run commands from the project root. The runner refuses to overwrite an
existing cohort directory. Before a clean run, `output/Wu2021`,
`output/Pal2021`, and `output/Bassez2021` must not exist.

## 2. Activate the recorded software environment

The final results are produced with the Conda environment named `general`.
The root-level `conda-explicit-lock.txt` records the exact Windows package
set. In an Anaconda Prompt, run:

```powershell
conda activate general
python --version
python -c "import anndata, scanpy, h5py, numpy, pandas, scipy; print('dependency import: PASS')"
```

If PowerShell has not been initialised for Conda, invoke Conda through
`conda.bat` in the same command shell.

## 3. Verify direct input configuration

Open the prominent root-level [`pipeline_config.json`](pipeline_config.json).
It contains literal absolute paths for each required raw-data directory and
metadata CSV. Do not set path variables in PowerShell. The runner validates
each configured directory and file before loading data.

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
True` for all three cohorts.

```powershell
$reference = 'F:\GDC乳腺癌\3CA_standard_process\Combined\unified_preprocessing_envconfig_final_2\output'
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

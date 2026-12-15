# Raw-data walkthrough: QuPath exports to candidate typing

These notebooks start from the **raw QuPath exports** of IO60 PhenoCycler pancreas sections and
run each processing step in turn, with an explanation and plots to check the data before moving
on. They call MultiPlex5000's own Stage 03 (ingest, geometry QC, REDSEA, expression), Stage 05
(UniFORM normalization) and Stage 06 pancreas typing code; `walkthrough.py` only orchestrates,
records what ran and draws plots.

| Notebook | Runs | Check before moving on |
| --- | --- | --- |
| [00 · Raw exports and ingest](00_raw_exports_and_ingest.ipynb) | Donor subset of the QuPath manifest; ingest | Raw files present at recorded size; channel maps; unique `object_id`; only sub-minimum-area objects dropped |
| [01 · Geometry QC and REDSEA](01_geometry_qc_and_redsea.ipynb) | Geometry QC; REDSEA spillover correction | Admission reasons and where they fall; before/after REDSEA on the same cells |
| [02 · Expression and normalization](02_expression_and_normalization.ipynb) | Compartment choice, recorded exclusions, availability; UniFORM | Nucleus admission funnel; unavailable versus zero; aligned background peaks |
| [03 · Candidate typing](03_candidate_typing.ipynb) | IO60 pancreas hierarchy on this run's values | Classes, routes, same-cell marker evidence, spatial layout |
| [04 · Expression-only embedding](04_expression_embedding.ipynb) | Seeded PCA/kNN/UMAP; labels overlaid by `object_id` | Donor mixing; where candidate classes sit |

Outputs are a separate **candidate run**. They are not a `DATASET_DIR` for the processed-release
notebooks 01–07, and nothing here is a release or an accepted gate.

## Setup

1. Use the repository's Python environment with MultiPlex5000 installed from this checkout:
   `python -m pip install -e core/multiplex5000` (with the `typing` extra's packages, which the
   `.venv` already has). `make env-check` confirms the checkout.
2. Copy `walkthrough.example.json` to `walkthrough.json` in this folder (Git ignores it). Relative
   paths resolve from the repository root, and the example uses local, Git-ignored paths:
   - `run_root`: where the run's outputs go, by default `data/raw_walkthrough/runs/run-01`. A
     `run_root` inside the checkout must be ignored by Git; one outside it is also allowed.
   - `donors`: the sections to process. Normalization needs at least two; include the recorded
     reference donors to stay close to the release's units. `review_donor` is the one plotted.
   - `sources`: the private inputs. The recorded exclusions, normalization reference and
     usability records, pLN block record, pancreas annotations and the structure, islet and
     fragment exports typing reads are expected under `data/raw_walkthrough/inputs/` (see
     below). The QuPath manifest, UniFORM (pinned to MultiPlex5000's commit), typing rule
     registry and acquisition runs are already under the checkout's ignored folders. The raw
     cell exports, outlines and `.qptiff` images stay where the manifest records them.
   - `jobs`: sections processed at once on the CPU.
   - `gpu`: optional, `{"enabled": true, "device": 0}`. REDSEA then uses CuPy (identical values,
     one section at a time on the GPU); the embedding uses `rapids_singlecell` when installed.
     Without a usable GPU both fall back to the CPU and say so. The backend used is recorded in
     `run_root/steps.json`.
3. Start Jupyter from this folder, open notebook 00 and run it top to bottom; each notebook's
   first cell must run before anything else in a fresh kernel.

**Resources.** Each section's `.qptiff` is 30–170 GB and its outlines 1–6 GB. REDSEA reads the
whole image: allow tens of GB of RAM per section at once and minutes to an hour per section. A
two-section run writes about 5 GB.

### Local inputs

`data/raw_walkthrough/inputs/` (about 13 GB, never committed) holds copies of the recorded inputs:

```text
data/raw_walkthrough/inputs/
  pancreas_analysis_assignments_single_exclusions_20261005/   manifest.json, donor_id=*/data.parquet
  normalization/shifts.json, normalization/marker_donor_usability.parquet
  pln_blocks.csv
  pancreas_annotations/                                       pLN node outlines per image
  export/structures/, export/typing_islets/, export/typing_fragments/
```

The exclusion partitions are checked against the sha256 values in their `manifest.json`.

## Adjusting a step

`method_overrides` in the settings file changes geometry QC, ingest area or REDSEA settings (the
allowed names are listed by `run.effective_settings()`). A run's settings are locked when it is
first opened: for a different setting, make a second settings file with a **new `run_root`**,
rerun from the first affected step and compare the runs with `W.compare_admission` and
`W.compare_values`, which join on `object_id`. Nucleus admission, the cohort's donor exclusions
and REDSEA's mass-conserving normalization cannot be overridden.

`force=True` on a step reruns it in the same run; its old outputs move to `run_root/superseded/`
and later steps are marked stale until rerun.

| If you see… | Check… |
| --- | --- |
| `No settings file` or a `/path/to/` placeholder | Copy and fill in `walkthrough.example.json` |
| `MultiPlex5000 was already imported` | Restart the kernel and run the setup cell first |
| `made with different settings` | Use a new `run_root` for changed settings |
| `raw files missing or changed` | Mount the exports; a changed export needs a new manifest |
| `Step … is not run / stale` | Run the earlier notebook's steps in order |
| `UniFORM is at …` | Check out the UniFORM commit MultiPlex5000 pins |

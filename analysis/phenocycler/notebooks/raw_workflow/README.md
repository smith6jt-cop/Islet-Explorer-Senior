# Raw-data walkthrough: QuPath exports to candidate typing

These notebooks start from the **raw QuPath exports** of IO60 PhenoCycler sections and run each
processing step in turn, with an explanation and plots to check the data before moving on, for
either tissue:

- **Pancreas slides:** MultiPlex5000's own Stage 03 (ingest, geometry QC, REDSEA, expression),
  Stage 05 (UniFORM normalization) and Stage 06 pancreas typing code.
- **Dedicated pLN slides:** the declared pLN producers `scripts/pln/ingest_pln_cells.py`,
  `scripts/pln/cluster_pln.py --modality phenocycler` and
  `scripts/typing/build_pln_immune_pheno.py`, run unchanged with their paths redirected into the
  run (`run_root/pln/`). This route has no REDSEA or UniFORM step.

`walkthrough.py` only orchestrates, records what ran and draws plots.

### One donor, a subset or the whole run; either tissue

Processing cells run every step for all of the settings file's `donors`, once. Every view then
shows the setup cell's `DONORS` (`"all"`, one id or a list) and `TISSUE` (`"pancreas"` or
`"pln"`); change them and rerun the views, or call a `W.*` view directly, for example
`W.class_table(run, ["6450", "6539"], "pln")` or `W.sections({...}, color="class",
categorical=True)` for one panel per section. A section that does not exist for the tissue (REDSEA
for pLN) prints `Skipped: …` instead of failing. `"pancreas"` excludes cells on a pLN node of a
pancreas slide, which are counted apart; `"pln"` is the dedicated pLN slides. The embedding is
fitted per tissue over every run donor that has it, the first time it is shown.

| Notebook | Runs | Check before moving on |
| --- | --- | --- |
| [00 · Raw exports and ingest](00_raw_exports_and_ingest.ipynb) | Donor subset of the QuPath manifest; Stage 03 ingest; pLN ingest | Raw files present (pancreas: at recorded size); panels; unique `object_id`; only sub-minimum-area objects dropped |
| [01 · Geometry QC and REDSEA](01_geometry_qc_and_redsea.ipynb) | Geometry QC; REDSEA spillover correction (pancreas) | Admission reasons and where they fall, both tissues; before/after REDSEA on the same cells |
| [02 · Expression and normalization](02_expression_and_normalization.ipynb) | Compartment choice, recorded exclusions, availability; UniFORM (pancreas) | Nucleus admission funnel; unavailable versus zero; aligned background peaks; pLN within-slide scale |
| [03 · Candidate typing](03_candidate_typing.ipynb) | IO60 pancreas hierarchy; pLN clusters and immune typing | Classes, second-level calls, same-cell marker evidence, spatial layout |
| [04 · Expression-only embedding](04_expression_embedding.ipynb) | Seeded PCA/kNN/UMAP per tissue; labels overlaid by `object_id` | Donor mixing; where candidate classes sit |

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
     reference donors to stay close to the release's units. Which of them the views show is the
     notebooks' `DONORS` setting (`review_donor` is optional and no longer used).
   - `sources`: the private inputs. The recorded exclusions, normalization reference and
     usability records, pLN block record, pancreas annotations and the structure, islet and
     fragment exports typing reads are expected under `data/raw_walkthrough/inputs/` (see
     below). The QuPath manifest, UniFORM (pinned to MultiPlex5000's commit), typing rule
     registry and acquisition runs are already under the checkout's ignored folders. The raw
     cell exports, outlines and `.qptiff` images stay where the manifest records them.
   - `pln_exports` (optional): the folder of v3 per-slide pLN exports
     (`<image>_-_resolution_1.parquet`). Each run donor's slide is found through
     `core/phenocycler/data/integration/pln_node_annotations.csv` and
     `core/multiplex5000/sites/pln_qupath_exports_v3.csv`; a slide that table excludes is not
     used. Without this source the pLN views say so and are skipped. Adding it to an existing
     run is allowed (it changes no finished step); changing a recorded source is not.
   - `jobs`: sections processed at once on the CPU.
   - `gpu`: optional, `{"enabled": true, "device": 0}`. REDSEA then uses CuPy (identical values,
     one section at a time on the GPU); the embedding uses `rapids_singlecell` when installed.
     Without a usable GPU both fall back to the CPU and say so. The backend used is recorded in
     `run_root/steps.json`.
3. Start Jupyter from this folder, open notebook 00 and run it top to bottom; each notebook's
   first cell must run before anything else in a fresh kernel.

**Resources.** Each section's `.qptiff` is 30–170 GB and its outlines 1–6 GB. REDSEA reads the
whole image: allow tens of GB of RAM per section at once and minutes to an hour per section. A
two-section run writes about 5 GB. A pLN slide export is about 1.2 GB; its ingest, clustering and
typing take about a minute per slide. pLN ingest rewrites each slide in `object_id` order, as the
pancreas ingest does, because the clustering's seeded subsample is taken by row: without it, two
runs of the same slide cluster different subsamples and their class shares differ.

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
| `Skipped: … is available for …` | That section does not exist for this `TISSUE` |
| `no dedicated pLN slide` | Add `pln_exports` to the settings, or choose donors that have one |
| `UniFORM is at …` | Check out the UniFORM commit MultiPlex5000 pins |

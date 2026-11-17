# The display dataset

The display dataset is the one folder every card of the Senior app reads. It is written by
`scripts/senior/export_display_dataset.py` from pinned releases and read by the app through
`apps/R/ieCore/R/ie_release.R`. This file is the contract between the two. Plan of record:
`docs/PLAN_2026-11-14_SENIOR_ON_DEVISLET.txt`.

## Layout

```text
<staging>/<dataset_id>/data/        the folder the container mounts as $ISLET_DATA_ROOT
  manifest.json
  about/<release key>.json          the release's own descriptor, byte for byte
  tables/<table>.parquet
  images/range-probe.ome.tiff       one small synthetic image (see "The probe image")
```

`<staging>` on the workstation is `/data/io60-display/datasets`. Nothing else is in the folder.
No file name carries a donor id.

## manifest.json

```json
{
  "schema_version": 1,
  "git_commit": "<40 hex: the commit of the exporter>",
  "git_dirty": false,
  "expected_images": 1,
  "display": {
    "schema": "senior.display/1",
    "dataset_id": "<id>",
    "domain": "io60_default.yml",
    "viewer": {"backend": "none", "note": "<sentence shown on the Viewer tab>", "layers": []},
    "releases": {
      "phenocycler": {
        "release_id": "<id read from the descriptor>",
        "modality": "PhenoCycler",
        "status": "provisional",
        "status_note": "<one sentence: why it is provisional>",
        "descriptor": "about/phenocycler.json",
        "descriptor_sha256": "<64 hex>",
        "counts": {"donors": 0, "cells": 0, "islets": 0, "fitted_islets": 0, "zero_immune_islets": 0},
        "layers": []
      }
    },
    "tables": {
      "<table>": {"path": "tables/<table>.parquet", "sha256": "<64 hex>", "rows": 0,
                  "release": "phenocycler", "unit": "<what one row is>",
                  "columns": ["..."], "source": "<file in the release it was copied from>",
                  "source_sha256": "<64 hex>"}
    },
    "label_sets": {"<set>": ["<label>", "..."]},
    "files": {"images/range-probe.ome.tiff": {"sha256": "<64 hex>", "role": "range-request test file, synthetic"}}
  }
}
```

- The top four keys are the envelope the CODEX release tools read (`deploy/release-artifacts.py`
  at CODEX commit `ac2fb41`: `schema_version` 1, a clean 40-hex `git_commit`, `git_dirty` false).
  Everything of Senior's own is under `display`.
- The file holds no timestamp, host name or absolute path, so a re-export from the same sources
  at the same commit gives identical bytes.
- `status` is one of `provisional`, `candidate`, `accepted`. Nothing exported today is `accepted`.
- `label_sets` lists every label present in the tables, by set. The app refuses to start in
  production when a label is not declared in the domain file; the exporter refuses to write one.
- `releases.<key>.layers` names anything applied on top of the release (tissue masks, recorded
  exclusions), each `{"name", "path_sha256" or "sha256", "note"}`; cards print them.

## Tables of the first export (PhenoCycler)

Rows are copied from the release; nothing is re-aggregated. Columns not listed are not exported.
First-step and intermediate typing columns and pooled (cohort-wide) ordering fields never are:
`pseudotime`, `pseudotime_rank`, `burden`, `cohort_density_rank`, `composition_dpt`,
`composition_dpt_rank`, `paga_x`, `paga_y`, `leiden`, `rank_*`, `previous_*`, `source_*`,
`inflammation_score`.

| table | one row is | source in the release | columns |
|---|---|---|---|
| `pc_donors` | donor | `pancreas_manifest.csv` | `donor, disease, cells, markers, usable_markers` |
| `pc_donor_composition` | donor × level × label | `donor_counts.parquet`, `tissue == "Pancreas"` | `donor, disease, level, label, cells, parent_cells, eligible_cells, fraction_tissue, fraction_parent, assessable, comparable, availability, reason` |
| `pc_donor_markers` | donor × level × label × marker | `donor_markers.parquet`, `tissue == "Pancreas"` | `donor, disease, level, label, marker, n_measured, n_positive, mean_scaled, positive_fraction` |
| `pc_islets` | native islet | `pancreas_islets.h5ad` obs | `islet_id, islet_key, donor, disease, core_area_um2, peri_area_um2, combined_area_um2, n_core, n_peri, n_core_endocrine, n_core_immune, n_peri_immune, n_combined_immune, core_immune_per_mm2, peri_immune_per_mm2, combined_immune_per_mm2, density_eligible, within_donor_density_rank, within_donor_burden, donor_graph_exclusion` |
| `pc_islet_composition` | islet × region × class | `pancreas_islets.h5ad` `layers["counts"]` | `islet_id, donor, region, phenotype, cells` |
| `pc_trajectory_points` | islet on its donor's graph | `donor_islet_trajectory_points.parquet` | `islet_id, donor, disease, combined_immune_per_mm2, graph_exclusion, graph_cluster, graph_x, graph_y, graph_dpt, graph_root` |
| `pc_trajectory_nodes` | donor × graph cluster | `donor_islet_trajectory_nodes.parquet` | all |
| `pc_trajectory_edges` | donor × edge | `donor_islet_trajectory_edges.parquet` | all |

- The islet file's `X` is not exported: it is the release's own transformed matrix, not a
  proportion. A card that shows a class proportion computes it from `cells` within one islet
  and region and says so.
- `region` is `core` or `peri`. A `peri` count is a membership: a cell can lie in the peri-islet
  expansion of two islets, so peri counts do not add up to cells.
- `disease` is spelled as the release spells it; the domain file maps it to the app's status
  levels (`ND`, `Aab+`, `T1D`).
- Donors: the release manifest is the roster. `multiplex5000.cohort.excluded_on(donor,
  "phenocycler")` only removes rows. Donor ids are strings and are never padded or stripped; an
  alias is joined only through the cohort profile's declared `donor_aliases`.

`label_sets` of the first export: `pc_primary`, `pc_immune_class`, `pc_t_subtype`,
`pc_macrophage_profile`, `pc_detail` (the labels of each `level` in `pc_donor_composition`), and
`pc_islet_class` (the 16 classes of `pc_islet_composition`).

## The probe image

The CODEX release tools require at least one `*.ome.tiff` in a data release. No real image is
small enough (the smallest is 31.8 GB), so the export writes one synthetic 64 × 64 single-channel
OME-TIFF of zeros with the description "synthetic range-request test file; not tissue". It is
declared under `display.files` and counted in `expected_images`.

## Checks

`export_display_dataset.py verify <data folder> --source phenocycler=<folder>,<release id>,<sha256>`
re-hashes every table against the manifest, re-hashes the source descriptor against the pin, and
prints the release's own totals (donors, cells, islets, fitted islets, islets at measured zero)
beside the totals recomputed from the exported tables. A difference is an error.

# The display dataset

The display dataset is the one folder every card of the Senior app reads. It is written by
`scripts/senior/export_display_dataset.py` from pinned releases and read by the app through
`apps/R/ieCore/R/ie_release.R`. This file is the contract between the two. Plan of record:
`docs/PLAN_2026-11-14_SENIOR_ON_DEVISLET.txt`.

## Layout

```text
<staging>/<dataset_id>/data/        the folder the container mounts as $ISLET_DATA_ROOT
  manifest.json
  about/<release key>.json          the release's own descriptor, byte for byte (for an
                                    evaluation: its own receipt)
  tables/<table>.parquet
  tables/pc_cells/c-<16 hex>.parquet   one donor's cells (see "The per-cell tables")
  images/range-probe.ome.tiff       one small synthetic image (see "The probe image")
  images/t-<16 hex>/                one donor's viewer tiles, where the export was given any
                                    (see "The viewer"): <n>.dzi, <n>_files/<level>/<x>_<y>.jpg
```

`<staging>` on the workstation is `/data/io60-display/datasets`. Nothing else is in the folder.
No file or folder name carries a donor id. `images/` is the image store: the one folder the
site's web server answers by address, so it holds image files only -- the probe image, `.dzi`
and `.jpg`.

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
- `viewer` is the block above when the export was given no image tiles, and the block of
  "The viewer" when it was.
- `status` is one of `provisional`, `candidate`, `accepted` for a typing release. Nothing
  exported today is `accepted`. An evaluation (see "Evaluations") is `exploratory`, and
  nothing else is.
- `label_sets` lists every label present in the tables, by set. The app refuses to start in
  production when a label is not declared in the domain file; the exporter refuses to write one.
- `releases.<key>.counts` holds the release's own totals. Their names are the release kind's:
  the PhenoCycler ones are above; the Xenium ones are `donors, acquisitions,
  unavailable_acquisitions, cells, called_cells, broad_cells, unresolved_cells, uncalled_cells,
  unavailable_cells, excluded_by_decision`.
- `releases.<key>.layers` names anything applied on top of the release (tissue masks, recorded
  exclusions), each `{"name", "id", "file", "sha256", "note"}` plus the layer's own numbers:
  `id` is the layer folder's name, `file` the file in it whose `sha256` is the pin, `note` the
  sentence a card prints. Cards print them. An empty list means nothing was applied.
- `releases.<key>.inputs` (only where a release needed them) names the files read from outside
  the release, by role, each with a file name and a sha256 and never a path: `cohort_profile`
  (with the `donor_aliases` it declares, so a card that sets two releases side by side joins
  `112` to `0112` through the declaration and nothing else) and `donor_status`.
- `status_note` is per release.
- A table entry that also carries `partition_of`, `partition` and `bytes` is one donor's file
  of a per-cell table: `partition_of` names the table (`pc_cells`), `partition` the donor.
  Everything else about it is an ordinary entry -- its own `path`, `sha256`, `rows`, `columns`,
  `source` (that donor's cell file in the release) and `source_sha256` -- so every check of a
  table holds for it unchanged. The app reads such a table one donor at a time and refuses a
  read that names none.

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

## The per-cell tables (PhenoCycler)

The release holds one file of admitted cells per donor (`pancreas_manifest.csv` names it) and
one file of the cells of its display embedding (`pancreas_umap.h5ad`). `display_export/cells.py`
reads them one donor at a time.

**Pin.** The descriptor names the release's own list of its cell files
(`islet_inflammation_order.cell_file_manifest`) and that list's sha256; the list names each
file's sha256. The export holds the list to the descriptor and every cell file it reads to
the list, so the descriptor's pin reaches every cell. Each cell file must also declare the
pinned release id.

**Which cells.** A cell is carried only where the release marks it eligible for analysis
(`qc_analysis_eligible`); the rows of a donor's file are then exactly the cells its roster
counts. No detection without a nucleus is among them. No first-step, intermediate or
`source_*` typing column is exported.

**Key.** `object_id` is the release's own cell key, the QuPath UUID. Each is held to the
canonical lower-case spelling and to being unique within its donor, and is stored as a
16-byte UUID that reads back as the same text. No row is matched by position or by row
order anywhere; the embedding's cells are found among their donor's cells by key.

| table | one row is | source in the release | columns |
|---|---|---|---|
| `pc_cells` (one file per donor) | admitted cell | that donor's cell file: obs, `obsm["spatial"]` | `object_id, donor, x_um, y_um, signed_dist_islet_um, primary, detail, macrophage_profile, islet_region, islet_membership_count, islet_id, endocrine_object_class, endocrine_object_id` |
| `pc_cell_umap` | cell of the release's display embedding | `pancreas_umap.h5ad` | `object_id, donor, disease, primary, detail, macrophage_profile, umap_status, umap_x, umap_y` |
| `pc_neighborhood_counts` | donor × islet region × distance bin × class | counted from the cells | `donor, disease, islet_region, distance_bin, distance_from_um, distance_to_um, primary, detail, macrophage_profile, cells` |
| `pc_endocrine_objects` | donor × endocrine-object class × class of cell | counted from the cells | `donor, disease, object_class, objects, object_cells, primary, cells, objects_with_class` |
| `pc_islet_markers` | islet × region × marker | averaged over the islet's own cells (`layers["typing_scaled"]`) | `islet_id, donor, region, marker, cells, n_measured, mean_scaled` |

- `pc_cells` rows are copied, in the release's order. `x_um` / `y_um` are the release's own
  32-bit coordinates; `signed_dist_islet_um` is its distance from the nearest islet's border
  (negative inside), stored in 32 bits. `primary` is the final class, `detail` the deepest
  class the hierarchy gives, `macrophage_profile` a macrophage's profile where it has one.
  `islet_region` is the release's own: `core`, `peri`, `multiple peri-islet bands`, `outside`.
  A cell in the peri-islet expansions of two or more islets has an empty `islet_id` -- the
  release assigns it to none of them -- and `islet_membership_count` says how many.
  `endocrine_object_class` / `endocrine_object_id` name the islet, endocrine cluster or
  single endocrine cell whose core the cell lies in, and are empty elsewhere.
- The three counted tables exist so that no card has to read the cohort's cells: a card that
  shows every donor reads one of them. Their `source` in the manifest is the release's list
  of cell files, whose hash binds every file.
- `pc_neighborhood_counts`: every cell is counted exactly once. `distance_bin` is 0 inside an
  islet's border (`distance_from_um` empty), then the bins from 0, 20, 40, 60, 100, 200 and
  400 µm (the last has an empty `distance_to_um`); it is empty for a cell with no recorded
  distance. Region and distance are two different records and both are kept. Cells in an
  expansion are counted as cells here, once each, not as memberships.
- `pc_endocrine_objects`: `objects` and `object_cells` are the objects of that class holding
  at least one admitted cell, and their cells; both repeat on every row of one donor and
  class. `cells` and `objects_with_class` are the cells of one class in them and the objects
  holding such a cell. A donor with no row for a class has a measured zero.
- `pc_islet_markers`: `region` is `core` or `peri`; `cells` the islet's own cells there (a
  cell in two expansions is in no islet's `peri`); `n_measured` those with a value of the
  marker; `mean_scaled` the mean of the release's scaled values over them -- the same quantity
  as `pc_donor_markers.mean_scaled`, empty where `n_measured` is 0. A marker the donor has no
  measurement of has no row: unavailable, not zero.
- `pc_cell_umap` is the release's own embedding of a class-stratified sample; `umap_x` /
  `umap_y` are empty where `umap_status` says the cell lacks a marker the embedding uses.
  Nothing is fitted by the exporter or the app.

**Held to the release's own summaries** (a difference stops the export): each donor's rows
against the roster's cells; each islet's core cells against the islet table's `n_core`, and
each donor's memberships against its `n_peri`; every class-by-marker row of the release's
`donor_markers.parquet` at the class level (measured cells exactly, the mean to one part in
a million), recomputed from the cells' scaled layer; the counted tables against the roster
and the islet table.

More `label_sets`: `pc_islet_region`, `pc_object_class`, `pc_umap_status`; the cells' classes
join `pc_primary`, `pc_detail` and `pc_macrophage_profile`.

Measured on the export of 2026-11-18: 31,305,278 cells in 25 files, 774,251,940 bytes
(9.8 to 58.4 MB per donor), about 24.7 bytes per cell, of which the key is 16.

## Tables of the Xenium release

Release key `xenium`, modality `Xenium`. The source is one Cell Typing stage folder with a
receipt (`receipt.json`, copied to `about/xenium.json`); the receipt's sha256 is the pin, and
every output it lists is held to the copy -- present, the same size, the same sha256 -- before
anything is read. Unlike the PhenoCycler tables, these are **counted**: the release holds one
call per cell, and the display dataset holds counts of them after two layers, both arguments,
both named in `releases.xenium.layers`:

1. `tissue_masks` -- saved tissue selections (pinned by its `manifest.json`). Every cell is
   kept. In a region that carries a selection, a cell's `tissue` is the selection it lies in:
   `pancreas`, `pancreatic_lymph_node`, `unassigned` (in none of the selections the region
   carries) or `both_masks`. A cell outside the only selection a region carries is
   `unassigned`, never the other tissue. A region that carries no selection keeps the tissue of
   its acquisition, with `tissue_mask = unavailable` and a `note` that starts
   `tissue mask unavailable`.
2. `decisions` -- cells excluded by a recorded decision (pinned by its `decisions.json`, which
   must name the mask layer it was recorded on). An excluded cell is in no count of any table
   but `excluded_by_decision` and `xe_decision_exclusions`.

**Cell keys.** The release keys a cell by acquisition and cell id; the layers by a qualified
key. A region is matched through the mask layer's own unit records (`units[].source_key` is
the release's `acquisition_id`), a cell by its id within that region, and an exclusion by the
layer's qualified key on the matched row -- never by a bare cell id across regions. The match is
tested for every acquisition with per-cell calls: each cell on one side has exactly one on the
other. A region that fails the test keeps the release's tissue and says how many cells had no
counterpart; if it holds an excluded cell, or a recorded exclusion is found nowhere, the export
stops. `plan` and `export` print the reconciliation (cells in the release and in the layer,
regions matched, selections applied, exclusions found).

An acquisition the release records as unavailable has no per-cell call. It is exported as one
row with the release's own cell count and reason, `availability = unavailable`, and **empty**
call counts and fractions -- never 0. No mask is applied to it.

| table | one row is | columns |
|---|---|---|
| `xe_sections` | acquisition × tissue | `acquisition_id, sample_key, donor, disease, acquisition_tissue, tissue, roi, cells, typing_eligible, called_cells, broad_cells, unresolved_cells, uncalled_cells, unavailable_cells, excluded_by_decision, availability, reason, tissue_mask, masks_present, note` |
| `xe_section_states` | acquisition × tissue × call state | `acquisition_id, donor, disease, acquisition_tissue, tissue, state, cells, section_cells, fraction, availability, reason` |
| `xe_section_composition` | acquisition × tissue × lineage | `acquisition_id, donor, disease, acquisition_tissue, tissue, lineage, state, cells, eligible_cells, fraction, availability, reason` |
| `xe_common_composition` | donor × tissue × typed-as tissue × common lineage × call state | `donor, disease, tissue, acquisition_tissue, common_lineage, state, cells, eligible_cells, fraction, acquisitions, unavailable_acquisitions, availability, reason` |
| `xe_decision_exclusions` | acquisition × selection × lineage × decision | `acquisition_id, donor, acquisition_tissue, tissue, lineage, state, cells, decision_id, reason` |

Every table's `source` in the manifest is `receipt.json`: the receipt binds every file by hash.

- `acquisition_tissue` is the tissue the acquisition was typed as, and so which lineage names
  its cells carry (`xe_pancreas_lineage` or `xe_pln_lineage`). `tissue` is where the cell lies
  after the mask layer. They differ for a cell of a pancreas acquisition that a selection puts
  in a lymph node: it still carries a pancreas lineage name. A card that shows "lymph node"
  says which it means; `xe_common_composition` keeps the two apart for the same reason.
- `cells` are the cells kept after the decisions. `cells + excluded_by_decision`, summed over
  `xe_sections`, is the release's cell total. An acquisition's excluded cells are counted on
  its own-tissue row (`tissue == acquisition_tissue`); `xe_decision_exclusions` says which
  selection each lay in, its lineage, the decision and its recorded reason.
- `state` is the release's own state of a lineage (`rna_classes.csv`): `class`, `broad`,
  `unresolved`, `uncalled`, `unavailable`. In `xe_sections` they are the columns
  `called_cells` (`class`), `broad_cells`, `unresolved_cells`, `uncalled_cells`,
  `unavailable_cells`, and add up to `cells`. `unavailable` is a cell with no nucleus -- or,
  for an unavailable acquisition, every cell, as the release counts them.
- `typing_eligible` / `eligible_cells` is the denominator: the row's cells with a nucleus
  (`cells - unavailable_cells`) after the decisions. `fraction = cells / eligible_cells`. A
  cell with no nucleus is in no denominator, and its own row has an empty `fraction`. In
  `xe_section_states`, `fraction = cells / section_cells` (all the row's cells), so the five
  states add up to 1.
- A measured section has a row in `xe_section_composition` for every lineage the release lists
  for that acquisition; a lineage no cell of a tissue carries has `cells = 0`, a measured zero.
  An unavailable acquisition has one row with an empty `lineage`, `cells` and `fraction`.
- `xe_common_composition` sums a donor's measured acquisitions of one typed-as tissue;
  nothing is pooled across donors. `common_lineage` is the release's own per-cell column, empty
  where it gives none (a broad call, an uncalled cell, a cell with no nucleus); `state` tells
  those rows apart. `acquisitions` and `unavailable_acquisitions` say how many acquisitions the
  row stands on and how many of the donor's are unavailable; a donor with none measured has one
  row with empty counts. Endocrine is one class -- the panel resolves no hormone subtype -- and
  Exocrine is one label.
- `disease` is not in the release. It is read the way the Source Inventory stage reads it
  (`multiplex5000.stages.inventory`): the cohort profile's spellings and aliases, the donor
  metadata first, then the case export, each file pinned by hash on the command line. It is one
  of the profile's levels, or empty for a donor neither source records. Two sources that
  disagree stop the export.
- Donors: the release's acquisition table is the roster; `multiplex5000.cohort.excluded_on(
  donor, "xenium")` only removes.

`label_sets` of the Xenium release: `xe_pancreas_lineage`, `xe_pln_lineage` (the lineages of
each typed-as tissue), `xe_call_state`, `xe_common_lineage`, `xe_tissue`.

**No PhenoCycler common-lineage table is exported.** The repository holds two mappings of
PhenoCycler classes to the common names (`scripts/senior/modality_concordance.py` and
`scripts/senior/build_grid_composition.py`). They disagree on Lymphatic (one leaves it out as
an open question, one folds it into Vascular), and neither names the release's
`Endocrine (ambiguous subtype)`, `Endocrine (unresolved subtype)` or `Immune, class
unspecified`. Until that is ruled on, the side-by-side donor card has only its Xenium half.

## Evaluations

An **evaluation** is an analysis kept outside the typing releases and computed on its own
inputs: it can spell a donor differently and count other cells than a release of the same
modality. A card that reads one must not carry a release's name, so the manifest holds an
evaluation as an entry of its own under `display.releases`, shaped like a release:

```json
"<key>": {
  "kind": "evaluation",
  "release_id": "<the name of the evaluation's folder>",
  "modality": "PhenoCycler",
  "status": "exploratory",
  "status_note": "<a passage of the evaluation's own text, word for word>",
  "descriptor": "about/<key>.json",
  "descriptor_sha256": "<64 hex: the evaluation's receipt>",
  "counts": {"...": 0},
  "layers": [],
  "quoted_from": {"file": "<file of the evaluation that holds the passage>", "sha256": "<64 hex>"},
  "inputs": {"records": {"<name>": {"file": "<file name>", "sha256": "<64 hex>"}},
             "cohort_profile": {"...": "as for a release"}, "donor_status": []}
}
```

- `kind` is absent for a typing release and `evaluation` for an evaluation. `exploratory` is
  the status of an evaluation and its only one; the exporter, `verify`, the app's start-up
  and the release checker each refuse the one without the other. `--status` never applies
  to an evaluation.
- **Id and pin.** The id is the name of the evaluation's folder (the `--source` argument
  must name it). The pin is the sha256 of its receipt, copied to `about/<key>.json`.
- **Records.** A file the receipt does not bind by hash -- a summary table beside the
  receipt, or a receipt kept outside the folder -- is given with
  `--record <key>.<name>=<file>,<sha256>` and pinned by its own hash. `inputs.records` lists
  each by name with a file name and a sha256, never a path.
- **The status note is a quote.** `status_note` must be found, word for word, in one of the
  files the evaluation wrote about itself; `quoted_from` names that file and its hash. A
  note that is not a quote stops the export, and `verify` looks again. Nothing here
  characterises an evaluation in the exporter's own words.
- Every existing rule holds for an evaluation's tables: `release` names the evaluation's
  key, `source` and `source_sha256` the file the rows came from, and every label is declared
  in the domain file. Rows are copied; no cell, image or result-folder path is exported.
- `disease` is read as for the Xenium release (the evaluations record none), through the
  cohort profile's declared `donor_aliases`. A donor id is left as the evaluation spells it.
- A cluster number is a label local to one scan or region, one group and one setting. None
  is exported, only how many there are; a cluster is never a cell type.

| key | table | one row is | source | columns |
|---|---|---|---|---|
| `phenocycler_clusters` | `pc_spatial_clusters` | scan × cluster group × setting | `group_summary.csv` (record `summary`) | `unit_id, donor, disease, group, compartment, marker_count, lambda_value, cells, n_clusters, pca_components, pca_variance_explained, spatial_same_cluster_fraction` |
| `xenium_clusters` | `xe_spatial_clusters` | region × setting | each region's own receipt, through `final_receipt.json` (record `receipt`) | `unit_id, acquisition_id, donor, disease, tissue, genes_used, lambda_value, native_cells, cells, n_clusters, pca_components, pca_variance_explained` |

**`phenocycler_clusters`** (`display_export/phenocycler_clusters.py`). The receipt is
`controller_receipt.json`; it must record a complete run with no failure. Rows are the
summary's, less its `result_directory`. `group` is the evaluation's own name of a cluster
group; `compartment` is that name up to `__` (the evaluation names the group of a lymph node
annotation `pln__<annotation id>`). `cells` are the cells clustered in that group, the same
at every setting; `spatial_same_cluster_fraction` is the share of the links of the
evaluation's own spatial graph that join two cells of one cluster. Held to the receipt: the
scans, their donors, and each scan's groups adding up to the cells the receipt records as
clustered. `counts`: `donors, scans, clustered_cells`. Label set `pc_cluster_compartment`.

**`xenium_clusters`** (`display_export/xenium_clusters.py`). The receipt is the evaluation's
`final_receipt.json`, kept outside its folder of results and so given as the record
`receipt`; its `execution_inventory.json` and its own text are read from beside it. Three
levels are held to each other before a row is written: the final receipt gives the
inventory's hash; the inventory names, for every region, the receipt the evaluation selected
and its hash; that receipt must describe the same region, cells and cluster counts. A
region's superseded generation is never read. `acquisition_id` is the key the Xenium release
uses for the same region; `tissue` is the evaluation's own. `native_cells` are the region's
cells and `cells` those clustered. The evaluation reads no cell typing: it also clustered
the regions a typing release records as unavailable. `counts`: `donors, regions,
pancreas_regions, lymph_node_regions, cells, clustered_cells`; the clusters added up per
setting are held to the final receipt as well. Label set `xe_cluster_tissue`.

## The viewer

The Viewer tab shows images through the TissUUmaps page the app bundle carries
(`www/tissuumaps/`, rendered from the pinned fork at packaging and never committed). There is
no live server: the page asks the image store for Deep Zoom tiles, and the app hands it the
layer list. `display.viewer` is what the app builds that list from.

```json
"viewer": {
  "backend": "tissuumaps-static",
  "note": "<sentence shown on the Viewer tab>",
  "tile_format": {"layout": "deepzoom", "format": "jpg", "quality": 90, "tile_size": 1022, "overlap": 1},
  "images": [
    {"donor": "<id>", "release": "<release key>", "store": "t-<16 hex>",
     "width": 0, "height": 0, "pixel_size_um": 0.0, "pixel_size_source": "<file of the release>",
     "composite": "lighter", "tile_format": {"...": "as above"},
     "tiles": 0, "files": 0, "bytes": 0, "tree_sha256": "<64 hex>",
     "source": {"channel_images_sha256": "...", "project_sha256": "...",
                "qupath_manifest_sha256": "...", "qupath_manifest_sha256_named_by_release": "...",
                "viewer_fork_commit": "<40 hex>"},
     "layers": [{"name": "<shown name>", "marker": "<the release's marker name>",
                 "tiles": "<nn>.dzi", "color": "<r,g,b>", "opacity": 1.0, "visible": false,
                 "in_release": true}]}
  ],
  "layers": ["<every layer name, once>"]
}
```

- `backend` is `none` (the tab prints `note`) or `tissuumaps-static`. An unknown backend, an
  image whose folder is missing, or a layer whose name, tile file or colour is not in this
  shape stops the app at start-up (`ie_release_read`).
- **A tile set** is one donor's whole panel: every channel, JPEG quality 90, 1022-pixel tiles
  with one pixel of overlap, down to one pixel. Its folder is named after its own content
  (`t-` and the first 16 hex characters of `tree_sha256`), never after the donor, and holds
  `<nn>.dzi` and `<nn>_files/<level>/<column>_<row>.jpg` and nothing else. `tree_sha256` is
  the sha256 of one `<sha256>  <path>` line per file, in byte order of the paths.
- `tiles` must equal the number computed from `width`, `height` and the tile size, times the
  number of layers (`display_export/viewer.py: tiles_per_channel`); `files` is that plus one
  `.dzi` per layer. The exporter, `verify` and the release checker each recount.
- `pixel_size_um` is the release's own record of that donor's image (PhenoCycler:
  `islet_inflammation_method.json`, which the release descriptor pins by hash). The QuPath
  manifest given to the tile export must say the same or nothing is cut.
- A layer is tied to its channel **by name**: the workstation project's layer names a channel
  image; that image's name is the spelling the builder gave one channel of the QuPath
  manifest's channel map; `marker` is that channel's marker name as the release spells it.
  The number in a file name never picks a channel. `name` is `marker` plus the note the
  project carries (a failed stain). `in_release` says whether the release measured that
  marker for that donor; a channel it did not measure is still shown. `color`, `opacity`,
  `visible` and `composite` are the workstation project's.
- The tiles are cut from the 8-bit, contrast-stretched channel images the workstation
  builder extracts. They are for looking; no measurement is read from them.
- `expected_images` counts OME-TIFF files only, so it stays 1.
- Nothing in the block is an address or a path. The app sends the page a tile-set name and
  numbered file names over its own connection; the page rebuilds every image address under
  the image folder and refuses anything else (`www/tissuumaps/policy.js`).

Two commands make it (`scripts/senior/export_tissuumaps_static.py`):

```text
export_tissuumaps_static.py tiles --donor <id> --channels <per-channel images> --project <.tmap>
    --source phenocycler=<folder>,<id>,<sha256> --qupath-manifest <file>,<sha256>
    --store <image-store folder> --record <record.json outside the store>
export_display_dataset.py export ... --viewer-image <record.json>,<sha256> --viewer-store <folder>
```

`export` holds each tile set to its record and to the pinned release it was cut for, then puts
it into `images/` by hard link (two folder entries for one stored file) where the store and the
dataset are on one file system. `export_tissuumaps_static.py page` renders the page for
`deploy/pubapps/assemble-app-source.sh --viewer-page`; see `deploy/DEPLOY.md`.

## The probe image

The CODEX release tools require at least one `*.ome.tiff` in a data release. No real image is
small enough (the smallest is 31.8 GB), so the export writes one synthetic 64 × 64 single-channel
OME-TIFF of zeros with the description "synthetic range-request test file; not tissue". It is
declared under `display.files` and counted in `expected_images`.

## Checks

`export_display_dataset.py verify <data folder> --source phenocycler=<folder>,<release id>,<sha256>`
re-hashes every table and every viewer tile against the manifest, recounts the tiles from each
image's size, re-hashes the source descriptor against the pin, and
prints the release's own totals (donors, cells, islets, fitted islets, islets at measured zero)
beside the totals recomputed from the exported tables. A difference is an error.
A donor's per-cell file is hashed, and its rows, columns and size are read from its footer;
it is never read whole. The per-cell files must be one per donor of the roster, each with
the roster's cells.

The Xenium release takes more arguments, on `plan`, `export` and `verify` alike:

```text
--source xenium=<stage folder>,<release id>,<sha256 of receipt.json>
--layer xenium.tissue_masks=<folder>,<sha256 of its manifest.json>
--layer xenium.decisions=<folder>,<sha256 of its decisions.json>
--cohort-profile <cohort profile .yaml>
--donor-status donor_metadata=<file>,<sha256>  [--donor-status npod_cases=<file>,<sha256>]
--layer-note xenium.<layer>="<sentence>"         (plan and export)
--status-note xenium="<sentence>"                (export; a note with no key is every other release's)
```

`verify` holds every file the receipt lists to the copy again, each layer's pinned file to the
pin and to the manifest, and prints the receipt's totals and the decisions' total beside the
ones recomputed from the tables (cells left out by a decision are counted back in from
`xe_decision_exclusions`). It does not repeat the cell-for-cell match.

An evaluation, on `plan`, `export` and `verify` alike (the last two need the status source
arguments above for `disease`):

```text
--source phenocycler_clusters=<evaluation folder>,<its name>,<sha256 of controller_receipt.json>
--record phenocycler_clusters.summary=<its group_summary.csv>,<sha256>
--source xenium_clusters=<evaluation folder>,<its name>,<sha256 of final_receipt.json>
--record xenium_clusters.receipt=<its final_receipt.json>,<the same sha256>
--status-note <key>="<a passage of the evaluation's own text>"     (export)
```

`verify` checks each pin and each record again, holds the kind to the status, finds the
status note in the evaluation's text again, and prints the evaluation's own totals beside
the ones recomputed from its table.

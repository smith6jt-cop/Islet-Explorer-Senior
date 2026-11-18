# Modules waiting for their port

Nothing in this folder is sourced, served or packaged. Shiny sources `apps/islet/R/` only, and
the app bundle is assembled without `legacy/`.

These are the tabs and cards the app carried before it read the display dataset
(`docs/DISPLAY_DATASET.md`). They read data the app no longer has a source for (the September
workbook, `islets.parquet`, the layer tree under `/data/islet_layers`), and several call packages
the container image lacks (arrow, readr, rdeck, mirai, edgeR, vitessceR, Lamian).

Each comes back as a card on the display dataset, at the step the plan names
(`docs/PLAN_2026-11-14_SENIOR_ON_DEVISLET.txt`), and its file here is deleted in the same change:

| here | comes back as | with |
|---|---|---|
| `mod_plot_*`, `card_s1_size_composition.R`, `cohort_filter.R`, `mod_cohort.R` | the Plot cards | PhenoCycler additions |
| `mod_trajectory_*`, `card_s2_trajectory.R`, `data_loading.R` | Trajectory graph; each donor's own ordering | PhenoCycler additions |
| `mod_spatial_*`, `spatial_helpers.R`, `drilldown_helpers.R`, `card_x1_gradient.R`, `card_s3_compartments.R` | the per-cell cards, rebuilt 2026-11-18: Tissue Scatter Plot, Selected endocrine object, Endocrine objects per donor, Cell distribution around islets, Phenotype composition & enrichment, Distance-to-islet profile (and UMAP, Multi-Feature Heatmap) | Per-cell cards |
| `segmentation_helpers.R` | Segmentation Map: not rebuilt. The release holds each cell's centre and no outline of a cell or an object; the card waits for outlines in the dataset | — |
| `mod_viewer_*`, `viewer_helpers.R`, `tissuumaps_service.R` | Viewer | Viewer |
| `card_x2_overlay.R`, `card_x3_identity.R` | Post-Xenium IF overlay; IF hormone identity | Selected formats |
| `card_g1_grid.R`, `card_n1_sections.R` | Donor composition, two panels; Inventory | Xenium and Both cards |
| `card_n2_pln_immune.R` | Lymph node, both modalities | Late items |
| `mod_statistics_*`, `mod_inflammation_*`, `mod_ai_assistant_*`, `ai_helpers.R`, `rdeck_helpers.R` | off; no port is planned | — |
| `00_globals.R` | the old globals those modules read | goes with the last of them |

`tests/` holds the tests that exercised these modules. They do not run.

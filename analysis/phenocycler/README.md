# PhenoCycler single-cell analysis

**Two ways in.** To start from the **raw QuPath exports** and run ingest, geometry QC, REDSEA,
expression, normalization, candidate typing and an embedding yourself, step by step with plots,
use the [raw-data walkthrough](notebooks/raw_workflow/README.md). To analyse a finished private
release, use notebooks 01–07 as described below. The two do not share files: a walkthrough run is
not a `DATASET_DIR`.

## Start here: run a notebook with the private IO60 data

The Git repository gives you the notebooks, not the protein data. Ask your project data contact for the **complete private bundle** for the notebook you want to run. You do not need to rebuild it or check out another repository.

| What you want to do | Notebook | Bundle |
| --- | --- | --- |
| Inspect pancreas measurement QC or browse cell identities and proteins | [01 · Processed-release QC](notebooks/01_preprocessing.ipynb), [02 · Phenotyping](notebooks/02_phenotyping.ipynb) | November 13, `io60-phenocycler-20261113-no-epcam` |
| Compare spatial inflammation, disease groups, or pancreas versus pLN | [03 · Spatial analysis](notebooks/03_spatial_analysis.ipynb), [04 · Group comparisons](notebooks/04_group_comparisons.ipynb), [05 · Tissue comparisons](notebooks/05_tissue_comparisons.ipynb) | Same November 13 bundle |
| Explore distribution-fitted pancreas or pLN calls, or fit per-donor pancreas islet trajectories | [06 · Fitted phenotyping](notebooks/06_distribution_fitted_phenotyping.ipynb), [07 · Islet trajectories](notebooks/07_islet_trajectories.ipynb) | November 16, `io60-phenocycler-fitted-20261116` |

These are two analyses of the same IO60 study, not two sets of acquisitions. The typing methods and pancreas eligibility differ. Keep each bundle's files, labels, and denominators together.

1. Open a notebook from `analysis/phenocycler/notebooks/` in Jupyter or VS Code. Select a Python kernel with `scanpy`, `anndata`, `pandas`, `pyarrow`, `h5py`, `numpy`, `scipy`, `matplotlib`, and `scikit-learn`. If an import is missing, check the selected kernel first.
2. Edit `DATASET_DIR` in the first code cell, for example `DATASET_DIR = Path("/path/to/your/private/bundle")`. For 01–05, pick the folder that **directly contains `typing_release.json`**. For 06–07, pick the folder that **contains `scanpy/`**, not `scanpy/` itself. The relative defaults (`../scanpy` and `../releases/phenocycler_gate_calibration_20261116`, respectively) assume the kernel starts in the notebooks directory. The notebook uses the path you set, not a search result or environment variable.
3. Run the first code cell and check the result below. Then choose `DONORS`, `TISSUE` and `DISEASE` (see below) and run subsequent cells. In 07, set `RUN_SCSLIDE = False` to use the Python trajectory workflow without R; the scSLIDE option requires R, Seurat 6, `princurve`, and `destiny`.

### Choose donors and tissue

Notebooks 01–07 share three settings in their first code cell:

- `DONORS`: `"all"`, one donor ID such as `"6450"`, or a list such as `["6450", "6539"]`. An ID without data for the chosen tissue stops with the list of available donors.
- `TISSUE`: `"pancreas"` or `"pln"`. Notebook 05 compares both tissues and uses only donors with both; there `TISSUE = None` shows both and a tissue name shows one.
- `DISEASE`: `None`, or `"ND"`, `"AAb+"` or `"T1D"` to keep only that group. In 02 it adds a comparison panel instead of filtering.

The helper modules take the same choices as `donors=`, `tissue=` and `disease=` arguments (`cohort_views.py` for 01–05, `fitted_views.py` for 06–07, both built on `scope.py`). Several donors are drawn as one small panel per donor. A selection only filters what is drawn or summarized: cohort UMAPs and trajectories are never refitted for a subset. Some steps have limits and print the reason instead of a figure:

- Islet analyses (islet compartments, neighborhoods from full sections, islet inflammation and trajectories, notebook 07, and hormone conflict checks) are **pancreas only**. The November 13 bundle has no full pLN sections; pLN section views use the `pln_umap.h5ad` display sample and say so.
- Disease-group comparisons need selected donors from at least two groups.

The folders should look like this (representative files, not a download checklist):

```text
November 13 DATASET_DIR/             November 16 DATASET_DIR/
  typing_release.json                scanpy/
  pancreas_manifest.csv                release.json
  donor_counts.parquet                 section_manifest.csv
  pancreas_umap.h5ad                   release_data.py and companion helpers
  pancreas/                            sections/
                                     islet_trajectories/
```

### What is `typing_release.json`?

It is a **receipt shipped with the November 13 dataset**, not a notebook settings file. The data producer records the release ID, markers excluded from typing, the admitted pancreas cell count, markers used in the saved pancreas UMAP, and provenance for derived results. `pancreas_manifest.csv` lists the individual donor files and counts; the receipt describes the bundle as a whole. November 16 has its own `scanpy/release.json`. Neither receipt can substitute for the other. If a receipt is missing or disagrees with the files, obtain the matching bundle; do not create or edit the receipt to make the check pass.

### Check setup before running the analysis

| Notebooks | What setup checks and what success looks like |
| --- | --- |
| **01–05** | Checks the expected release ID and EpCAM exclusion, expected pancreas macrophage profile labels, the release ID and marker list stored in the pancreas UMAP, and the admitted pancreas census against the donor manifest. Look for the release ID, **25 donors**, **31,305,278 admitted pancreas cells**, and a `Verified pancreas UMAP markers:` line. |
| **06–07** | Checks for `scanpy/release.json` and the notebook's Python helpers. **06** then shows coverage and eligible cell counts for the selected tissue. **07** has no first-cell summary; the next code cell reads islet profiles and shows the feature catalog. Finding the fitted receipt does not verify every file or confirm the biological identities. |

| If you see… | Check… |
| --- | --- |
| `DATASET_DIR must contain …` | Check the selected path and which folder level the notebook expects. Make sure the private data is mounted and readable. |
| Wrong release, UMAP mismatch, or census mismatch | Use a complete copy of the expected release. Don't mix files from different runs. |
| Missing helper, `.parquet`, or `.h5ad` file | Check that the entire bundle is available, not only its receipt or previews. Keep the tracked plotting helpers beside notebooks 01–05 and the fitted helpers under the selected bundle's `scanpy/`. |
| `Restart the kernel to load …` | Restart the kernel after changing fitted bundle paths, then run from the first cell again. |

## Analysis details

Open [Cell type phenotyping and annotation](notebooks/02_phenotyping.ipynb) for the cohort UMAP, marker heatmaps, dotplots, marker-pair scatterplots and endocrine quality checks. Change `DONORS`, `TISSUE`, `DISEASE` or `LEVEL` to inspect sections or a hierarchy branch. `WEIGHTING = "donors"` averages measured donor means. Use `"cells"` to pool the measured cells. The default shows the deepest available subtype for every cell. CD68 or CD163 positivity establishes the macrophage parent. Galectin-3 (M2Gal3) separates Gal3+ from Gal3− macrophages. CD4 contributes to T-cell subtyping. The main expression plots show proteins measured in every donor in a tissue. Supplementary plots group other proteins by the exact set of donors that measured them. The marker sets are fixed across disease groups and retained for donor views. Pancreas has 52 markers shared across 25 donors and 15 subgroup markers. All 53 pLN markers are shared across 19 donors. Each group has separate figures for cell identities and assignment QC or review outcomes. The availability table lists donor IDs for every marker group. Dotplots use Scanpy’s per-marker (`standard_scale="var"`) color scale. Dot area gives the measured fraction ≥0.10. The separate cell-type and QC heatmaps share one range for each marker within the same tissue, donor selection and donor-coverage panel. The lowest and highest measured means across the two figures map to 0 and 1. Single-marker panels show calibrated means on a numeric axis, with the same limits for cell types and QC. If an entire row falls in the highest color band, a quantitative profile shows the original calibrated means. Between-donor heatmaps use the range for the displayed donors of the selected cell type. Hatching identifies a constant measured marker and solid gray tiles identify unavailable measurements. The returned tables retain calibrated means for comparisons across panels.

| Notebook | Analysis |
| --- | --- |
| [01 · Processed-release QC](notebooks/01_preprocessing.ipynb) | Marker availability, missing measurements and mapped-cell coverage |
| [02 · Phenotyping](notebooks/02_phenotyping.ipynb) | Cohort, group and donor signatures, hormone conflicts matched to named cells, and weak named-call support |
| [03 · Spatial analysis](notebooks/03_spatial_analysis.ipynb) | Native section coordinates, cell neighborhoods and independently fitted donor islet trajectories with measured core and peri-islet immune cells per mm² on a shared scale |
| [04 · Group comparisons](notebooks/04_group_comparisons.ipynb) | Donor subtype percentages, disease-group medians and individual donor points, with separate figures for low-frequency subtypes and dominant exocrine cells. Also includes disease-group signatures and a donor heatmap for a selected phenotype |
| [05 · Tissue comparisons](notebooks/05_tissue_comparisons.ipynb) | Paired pancreas and pLN sections, independent embeddings, full-panel protein profiles and a 19-donor audit of unmatched pLN candidates |
| [08 · Myeloid sub-clustering](notebooks/08_myeloid_subclustering.ipynb) | Re-clusters the release's macrophages, dendritic cells and neutrophils on proteins measured in every donor, with resolution/bootstrap stability, donor-mixing and contamination checks, donor-level markers, a macrophage second pass, donor/disease comparisons and islet-region context (November 13 bundle; tables are written to `myeloid_outputs/`) |

Notebook 04 groups pancreatic subtypes by the largest median across ND, AAb+ and T1D. Low-frequency groups have their own figures and percentage axes. Higher individual donor values appear on a labeled upper axis. A zero disease median can accompany a positive donor frequency. Per-donor plots in notebooks 04 and 05 (drawn when at most `DETAIL_DONORS` donors are selected) use each donor’s observed percentages. Every percentage uses the full admitted cell count for that donor and tissue.

The private Senior installation includes the [pancreas subtype heatmap](rendered/pancreas_subtype_marker_heatmap.png) and [assignment QC heatmap](rendered/pancreas_assignment_qc_shared_heatmap.png).

| Pancreas frequency figures | Disease-group medians and individual donors |
| --- | --- |
| Cell identities | [Exocrine](rendered/pancreas_subtype_proportions_by_disease_dominant.png) · [1% to <10%](rendered/pancreas_subtype_proportions_by_disease.png) · [0.1% to <1%](rendered/pancreas_subtype_proportions_by_disease_below_1pct.png) · [0.01% to <0.1%](rendered/pancreas_subtype_proportions_by_disease_below_0p1pct.png) · [0.001% to <0.01%](rendered/pancreas_subtype_proportions_by_disease_below_0p01pct.png) |
| Assignment QC | [Immune, class unspecified](rendered/pancreas_assignment_qc_proportions_by_disease.png) · [Competing endocrine hormones](rendered/pancreas_assignment_qc_proportions_by_disease_below_0p001pct.png) · [Zero medians with positive donors, unresolved lineage](rendered/pancreas_assignment_qc_proportions_by_disease_zero_median_common.png) · [Zero medians with positive donors, endocrine below floor](rendered/pancreas_assignment_qc_proportions_by_disease_zero_median_below_0p01pct.png) |

## Measured data

In the November 13 bundle, the pancreas hierarchy and its UMAP exclude EpCAM. The dedicated pLN candidate hierarchy also omits EpCAM. Its UMAP was refit without EpCAM using the revised candidate-stratified sample. Its marker calibration stays tissue specific.

| Input under the release folder | Contents |
| --- | --- |
| `pancreas_manifest.csv` and `pancreas/*.h5ad` | Full admitted sections with native cell IDs, routes, refinement states, raw aligned protein and calibrated measurements |
| `pancreas_umap.h5ad` and `pancreas_random.h5ad` | Stratified embedding sample and independent donor-balanced random sample |
| `pancreas_islets.h5ad` | Native islets, measured core inflammation and independently fitted donor graph coordinates and ranks |
| `donor_counts.parquet` and `donor_markers.parquet` | Full-population denominators, availability, comparability, measured cells and positive cells |
| `pancreas_refinement_qc.parquet` | Admitted donor, first-pass and final identities, refinement state/pass, and measured concordance of full-graph neighbors |
| `endocrine_conflict_qc.parquet` | Native object IDs, competing hormones, exclusive pixel counts, whole-interior median brightness and recorded decisions |
| `pln_umap.h5ad` and `pln_no_match_*.parquet` | Dedicated pLN candidate embedding, per-donor gate failures, thresholds and same-cell cluster evidence |
| `pln_lineage_review_cells.parquet` and `pln_unmatched_review_*.parquet` | Native cell IDs, supported broad immune review labels, unresolved reasons, full-section counts and 53-protein summaries |
| `pln_scimap_candidate_*.parquet` and `pln_compartment_*.parquet` | Continuous-score hierarchy, full-coverage proportions and protein summaries, and measurement-compartment sensitivity |
| `islet_inflammation_ranks.parquet`, `islet_inflammation_by_donor.csv` and `islet_inflammation_method.json` | Measured core/peri areas, immune-cell counts, absolute density, cohort and within-donor ranks, coverage and source hashes |

Notebook 05 defaults to the dedicated pLN rule candidates with separate broad review labels for previously unmatched cells whose own immune marker profile agrees with their historical cluster. `PLN_METHOD = "strict"` shows the original rule outcomes. `PLN_METHOD = "scimap"` shows the continuous-score sensitivity. Inspect the original marker evidence before interpreting these alternatives. The review applies the macrophage anchor and Gal3 subtype rule to supported pLN macrophage and myeloid candidates. The dedicated panel lacks CD38, so its five CD38-dependent B-cell and plasma-cell subtypes remain unassessable.

The endocrine quality checks in notebook 02 read three hormone columns and relevant annotations from each section. They compare cells with residual conflicts to named cells in the **same donors and same cytoplasmic measurement compartment**. A separate table reports native-interior area and brightness in conflict candidates. Named-cell summaries distinguish a subthreshold measured hormone, the direct-Single route, and an unavailable refinement bound. Raw protein intensities, calibrated scaled scores and native-interior comparisons retain their own units throughout the analysis.

See the individual trajectories in notebook 03 and the private [one-page-per-donor atlas](rendered/donor_islet_trajectories.pdf). Each donor has its own islet-composition graph, minimum-inflammation root, and measured density curves. The color and density scales are shared across the cohort.

For developers maintaining derived outputs, see the [processing and staging notes](processing/README.md).

The workflow follows the [original PhenoCycler analysis notebooks](https://github.com/smith6jt-cop/Phenocycler_Analysis/tree/ee170f13ebb892bc395bb289625df038ad0fadb1/notebooks).

"""Donor and tissue selections for the November 13 notebooks (01–05).

Every function takes ``donors=`` (one ID, a list or ``"all"``) and ``tissue=`` (``"pancreas"`` or
``"pln"``), resolves them with :mod:`scope` against the donors present in the loaded bundle, and
titles its output with :func:`scope.describe`. A selection only filters what is drawn or summarized;
cohort-fitted embeddings and trajectories are never refitted for a subset.
"""
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import h5py
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import scope
from phenotype_categories import category_panels
from phenotype_signatures import cell_subtypes, names_in_order, subtype_display_name

DISEASE_ORDER = ("ND", "AAb+", "T1D")
DISEASE_INK = {"ND": "#23699b", "AAb+": "#ab6c06", "T1D": "#ae4643"}
SECTION_SEED = 19
SECTION_COLUMNS = 5
PANELS_PER_PAGE = 15


@contextmanager
def scoped_step(what=None):
    """Run a notebook step; if the selection cannot support it, print why instead of failing."""
    try:
        yield
    except scope.ScopeError as error:
        print(f"Not shown{f' ({what})' if what else ''}: {error}")


def order_donors(table):
    """Sort donor rows ND < AAb+ < T1D, then by numeric donor ID."""
    rank = table.disease.astype(str).map({d: i for i, d in enumerate(DISEASE_ORDER)}).fillna(len(DISEASE_ORDER))
    number = pd.to_numeric(table.donor.astype(str), errors="coerce")
    return (table.assign(_rank=rank.to_numpy(), _number=number.to_numpy())
            .sort_values(["_rank", "_number", "donor"]).drop(columns=["_rank", "_number"])
            .reset_index(drop=True))


def donor_table(data, tissue):
    """Donors with admitted cells in ``tissue``: donor, disease and admitted cells, in display order."""
    label = scope.release_label(tissue)
    counts = pd.read_parquet(Path(data) / "donor_counts.parquet",
                             columns=["tissue", "level", "donor", "disease", "eligible_cells"])
    rows = counts.loc[counts.tissue.eq(label) & counts.level.eq("primary")]
    if rows.empty:
        raise scope.ScopeError(f"the bundle has no {scope.display_name(tissue)} sections")
    table = (rows.assign(donor=rows.donor.astype(str))
             .groupby("donor", observed=True).agg(disease=("disease", "first"), cells=("eligible_cells", "first"))
             .reset_index())
    return order_donors(table)


@dataclass(frozen=True)
class Selection:
    tissue: str
    donors: list
    available: list
    disease: object
    title: str
    groups: tuple = ()

    @property
    def label(self):
        """The tissue as the release tables spell it."""
        return scope.release_label(self.tissue)

    @property
    def is_all(self):
        return self.disease is None and len(self.donors) == len(self.available)


def select(table, *, donors="all", tissue=scope.PANCREAS, disease=None):
    """Resolve a donor/tissue/disease choice against ``table`` (columns donor, disease)."""
    name = scope.tissue(tissue)
    available = table.donor.astype(str).tolist()
    chosen = scope.donors(donors, available, disease=disease, metadata=table)
    title = scope.describe(chosen, available, tissue_name=name)
    if disease is not None:
        title += f" · {disease}"
    return Selection(name, chosen, available, disease, title, tuple(disease_groups(table, available)))


def disease_groups(table, chosen):
    """Disease groups represented by the chosen donors, in ND < AAb+ < T1D order."""
    present = set(table.loc[table.donor.astype(str).isin(chosen), "disease"].astype(str))
    return [g for g in DISEASE_ORDER if g in present] + sorted(present.difference(DISEASE_ORDER))


def require_groups(table, chosen, minimum, what):
    """Stop unless the chosen donors represent at least ``minimum`` disease groups."""
    groups = disease_groups(table, chosen)
    if len(groups) < minimum:
        raise scope.ScopeError(f"{what} needs donors from at least {minimum} disease groups; "
                               f"the selection has {', '.join(groups) or 'none'}")
    return groups


def sample_cells(data, selection):
    """The bundle's display cells for the selection, and a note saying what kind of sample they are.

    Pancreas: ``pancreas_random.h5ad`` (up to 4,000 randomly selected admitted cells per donor).
    pLN: ``pln_umap.h5ad``, a candidate-stratified sample that enriches rare types; it has no
    full-section counterpart in this bundle, so its density does not represent the section.
    """
    data = Path(data)
    if selection.tissue == scope.PANCREAS:
        cells = ad.read_h5ad(data / "pancreas_random.h5ad")
        note = "random sample, up to 4,000 admitted cells per donor"
    else:
        cells = ad.read_h5ad(data / "pln_umap.h5ad")
        note = "candidate-stratified pLN display sample (rare types enriched; not a section census)"
    cells = cells[cells.obs.donor.astype(str).isin(selection.donors)].copy()
    cells.obs["donor"] = cells.obs.donor.astype(str)
    cells.obs["subtype"] = cell_subtypes(cells.obs, selection.label)
    return cells, note


def default_markers(tissue):
    """Starting marker choices for the UMAP panels and the co-expression pair in each tissue."""
    if scope.tissue(tissue) == scope.PANCREAS:
        return {"umap": ["GCG", "INS", "SST", "Podoplanin", "B3TUBB", "CD56", "CD31", "Ker8_18", "CD3e"],
                "pair": ("INS", "SST")}
    return {"umap": ["CD3e", "CD4", "CD8", "CD20", "CD21", "CD68", "CD11c", "Podoplanin", "Ki67"],
            "pair": ("CD3e", "CD20")}


def umap_cells(data, tissue):
    """The tissue's cohort UMAP cells with finite coordinates, and a note saying what they are.

    The embedding was fitted once on the whole cohort; selections only choose which cells to draw.
    """
    name = scope.tissue(tissue)
    if name == scope.PANCREAS:
        cells = ad.read_h5ad(Path(data) / "pancreas_umap.h5ad")
        note = "pancreas UMAP sample (uncommon types enriched)"
    else:
        cells = ad.read_h5ad(Path(data) / "pln_umap.h5ad")
        note = "candidate-stratified pLN display sample (rare types enriched)"
    coords = np.asarray(cells.obsm["X_umap"])
    cells = cells[np.isfinite(coords).all(axis=1)].copy()
    cells.obs["donor"] = cells.obs.donor.astype(str)
    cells.obs["subtype"] = cell_subtypes(cells.obs, scope.release_label(name))
    return cells, note


def comparison_scopes(selection, disease=None):
    """Panels to compare: all donors, the ``disease`` group if given, and the selected donors.

    Each item is (title, keyword arguments for the phenotype_signatures profile functions).
    """
    scopes = [("All donors", {})]
    if disease is not None:
        if disease not in selection.groups:
            raise scope.ScopeError(f"no {scope.display_name(selection.tissue)} donors in group {disease!r}")
        scopes.append((disease, {"disease": disease}))
    if len(selection.donors) < len(selection.available):
        scopes.append((scope.describe(selection.donors, selection.available), {"donors": list(selection.donors)}))
    return scopes


def scope_views(cells, scopes):
    """Filter an AnnData to each comparison scope: a list of (view, title)."""
    obs = cells.obs
    views = []
    for title, chosen in scopes:
        keep = np.ones(cells.n_obs, dtype=bool)
        if chosen.get("disease") is not None:
            keep &= obs.disease.astype(str).eq(chosen["disease"]).to_numpy()
        if chosen.get("donors") is not None:
            keep &= obs.donor.astype(str).isin(chosen["donors"]).to_numpy()
        views.append((cells[keep], title))
    return views


def measured_values(cells):
    """Calibrated marker values: the pancreas typing layer, or the pLN section-scaled matrix."""
    return np.asarray(cells.layers["typing_scaled"] if "typing_scaled" in cells.layers else cells.X)


def _read_section(path, columns):
    with h5py.File(path, "r") as handle:
        xy = np.asarray(ad.io.read_elem(handle["obsm/spatial"]), dtype=np.float64)
        obs = pd.DataFrame({c: ad.io.read_elem(handle["obs"][c]) for c in columns})
    return xy, obs


def section_cells(data, selection, *, per_donor=None, seed=SECTION_SEED,
                  columns=("detail", "primary", "macrophage_profile", "islet_region")):
    """Native centroids (µm) and annotations from the full pancreas donor files.

    ``per_donor`` draws a uniform random subset of each section with ``seed`` (``None`` keeps every
    admitted cell). Full donor files exist for the pancreas only in this bundle.
    """
    scope.require_tissue(selection.tissue, [scope.PANCREAS], "Full-section donor files")
    manifest = pd.read_csv(Path(data) / "pancreas_manifest.csv", dtype={"donor": str}).set_index("donor")
    rng = np.random.default_rng(seed)
    parts = []
    for donor in selection.donors:
        xy, obs = _read_section(Path(data) / manifest.at[donor, "path"], columns)
        if len(obs) != manifest.at[donor, "cells"]:
            raise ValueError(f"Donor {donor}: full section and manifest disagree")
        keep = (np.sort(rng.choice(len(obs), per_donor, replace=False))
                if per_donor is not None and len(obs) > per_donor else np.arange(len(obs)))
        part = obs.iloc[keep].reset_index(drop=True)
        part["x"], part["y"] = xy[keep, 0], xy[keep, 1]
        part["donor"], part["disease"] = donor, manifest.at[donor, "disease"]
        part["subtype"] = cell_subtypes(part, "Pancreas").astype(str)
        parts.append(part)
    return pd.concat(parts, ignore_index=True)


def section_view(data, selection, *, per_donor=None, seed=SECTION_SEED):
    """Cells to draw in native section coordinates (µm), and a note saying what they are.

    Pancreas: a uniform random subset of each full section (``per_donor`` cells, default 60,000 for
    one donor and 15,000 each for several). pLN: the display sample's cells, since this bundle has
    no full pLN sections; they show where sampled cells lie, not the section's density.
    """
    if selection.tissue == scope.PANCREAS:
        if per_donor is None:
            per_donor = 60000 if len(selection.donors) == 1 else 15000
        cells = section_cells(data, selection, per_donor=per_donor, seed=seed)
        return cells, f"uniform random subset, up to {per_donor:,} cells per section (seed {seed})"
    sample, note = sample_cells(data, selection)
    xy = np.asarray(sample.obsm["spatial"], dtype=np.float64)
    cells = pd.DataFrame({"donor": sample.obs.donor.astype(str).to_numpy(),
                          "disease": sample.obs.disease.astype(str).to_numpy(),
                          "subtype": sample.obs.subtype.astype(str).to_numpy(), "x": xy[:, 0], "y": xy[:, 1]})
    cells = cells.set_index("donor", drop=False).loc[selection.donors].reset_index(drop=True)
    return cells, note


def _grid(n, columns):
    columns = max(1, min(columns, n))
    rows = int(np.ceil(n / columns))
    return rows, columns


def section_grid(cells, color, *, title, palette=None, labels=None, cmap="viridis", vmin=None,
                 vmax=None, colorbar_label=None, columns=SECTION_COLUMNS, per_page=PANELS_PER_PAGE,
                 size=None, panel_size=3.2):
    """Small multiples: one native section panel per donor, colored by ``color``.

    ``cells`` needs columns donor, disease, x, y and ``color``. Categorical colors take ``palette``
    (and optional ``labels`` to draw and order); numeric colors share one scale across panels.
    Missing values are drawn in gray. Returns a list of figures, one per page of ``per_page`` donors.
    """
    donors = list(dict.fromkeys(cells.donor.astype(str)))
    if not donors:
        raise scope.ScopeError("no cells to draw for this selection")
    categorical = palette is not None
    values = cells[color]
    if categorical:
        labels = list(labels) if labels is not None else list(dict.fromkeys(values.dropna().astype(str)))
    else:
        finite = pd.to_numeric(values, errors="coerce")
        norm = Normalize(vmin=np.nanmin(finite) if vmin is None else vmin,
                         vmax=np.nanmax(finite) if vmax is None else vmax)
    figures = []
    for start in range(0, len(donors), per_page):
        page = donors[start:start + per_page]
        rows, cols = _grid(len(page), columns)
        fig, axes = plt.subplots(rows, cols, figsize=(panel_size * cols + (1.2 if not categorical else 0),
                                                      panel_size * rows + .9),
                                 squeeze=False, layout="constrained")
        image = None
        for ax, donor in zip(axes.flat, page):
            part = cells.loc[cells.donor.astype(str).eq(donor)]
            dot = size if size is not None else float(np.clip(30000 / max(len(part), 1), .3, 6))
            if categorical:
                shown = part[color].astype(str)
                rest = ~shown.isin(labels)
                ax.scatter(part.x[rest], part.y[rest], s=dot, color="#dddddd", linewidths=0, rasterized=True)
                for label in labels:
                    hit = shown.eq(label)
                    if hit.any():
                        ax.scatter(part.x[hit], part.y[hit], s=dot, color=palette.get(label, "#777777"),
                                   linewidths=0, rasterized=True)
            else:
                v = pd.to_numeric(part[color], errors="coerce")
                missing = v.isna()
                ax.scatter(part.x[missing], part.y[missing], s=dot, color="#cecece", linewidths=0, rasterized=True)
                image = ax.scatter(part.x[~missing], part.y[~missing], c=v[~missing], s=dot, cmap=cmap,
                                   norm=norm, linewidths=0, rasterized=True)
            ax.set_aspect("equal")
            ax.invert_yaxis()
            ax.set_axis_off()
            ax.set_title(f"{donor} · {part.disease.iloc[0]} · {len(part):,}", fontsize=8)
        for ax in axes.flat[len(page):]:
            ax.set_axis_off()
        if categorical:
            handles = [Line2D([], [], marker="o", ls="", ms=5, color=palette.get(l, "#777777"),
                              label=subtype_display_name(l)) for l in labels]
            fig.legend(handles=handles, loc="outside lower center", ncol=min(4, max(1, len(handles))),
                       frameon=False, fontsize=7)
        elif image is not None:
            fig.colorbar(image, ax=axes.ravel().tolist(), shrink=.6, label=colorbar_label or color)
        pages = int(np.ceil(len(donors) / per_page))
        suffix = f" · page {start // per_page + 1}/{pages}" if pages > 1 else ""
        fig.suptitle(title + suffix, fontsize=10)
        figures.append(fig)
    return figures


def identity_section_grids(cells, *, title, palette, tissue, **options):
    """One small-multiple figure set per row group (cell identities, assignment QC)."""
    label = scope.release_label(tissue)
    out = []
    for panel, labels in category_panels(names_in_order(cells.subtype.dropna().unique(), label), label):
        if labels:
            out.extend(section_grid(cells, "subtype", palette=palette, labels=labels,
                                    title=f"{title} · {panel}", **options))
    return out


def neighborhood_enrichment(data, selection, *, k=10):
    """Per-donor log2(observed / expected) neighbor enrichment between phenotypes.

    Each donor's graph links every admitted centroid to its ``k`` nearest other cells within that
    section. Expectation is random mixing at the section's own abundance (finite population).
    Returns (mean log2 ratio over donors with a defined value, donors contributing, labels).
    """
    scope.require_tissue(selection.tissue, [scope.PANCREAS], "Full-section neighborhood enrichment")
    cells = section_cells(data, selection, columns=("detail", "primary", "macrophage_profile"))
    labels = pd.Index(names_in_order(cells.subtype.unique(), "Pancreas"))
    ratios = []
    for donor, part in cells.groupby("donor", sort=False):
        codes = labels.get_indexer(part.subtype)
        xy = part[["x", "y"]].to_numpy()
        ratios.append(_enrichment(xy, codes, len(labels), min(k, len(xy) - 1)))
    stack = np.stack(ratios)
    contributing = np.isfinite(stack).sum(axis=0)
    with np.errstate(invalid="ignore"):
        mean = np.where(contributing > 0, np.nansum(stack, axis=0) / np.maximum(contributing, 1), np.nan)
    return (pd.DataFrame(mean, index=labels, columns=labels),
            pd.DataFrame(contributing, index=labels, columns=labels), labels)


def _enrichment(xy, codes, n_groups, k):
    tree = cKDTree(xy)
    pairs = np.zeros((n_groups, n_groups), dtype=np.int64)
    for start in range(0, len(xy), 200000):
        stop = min(start + 200000, len(xy))
        _, neighbors = tree.query(xy[start:stop], k=k + 1, workers=8)
        centers = np.arange(start, stop)[:, None]
        rank = np.cumsum(neighbors != centers, axis=1)
        take = (neighbors != centers) & (rank <= k)
        edges = codes[start:stop, None] * n_groups + codes[neighbors]
        pairs += np.bincount(edges[take], minlength=n_groups ** 2).reshape(pairs.shape)
    abundance = np.bincount(codes, minlength=n_groups)
    null = (abundance[None, :] - np.eye(n_groups)) / (len(xy) - 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        observed = pairs / pairs.sum(axis=1, keepdims=True)
    return np.log2(np.divide(observed, null, out=np.full_like(observed, np.nan),
                             where=(observed > 0) & (null > 0)))


def enrichment_figures(ratio, contributing, *, title):
    """Heatmaps for identity pairs and the assignment-QC pairs, on one shared color scale."""
    groups = ratio.index
    ordered = names_in_order(groups, "Pancreas")
    (_, biological), (_, qc) = category_panels(ordered, "Pancreas")
    values = ratio.to_numpy()
    lim = max(1, float(np.nanpercentile(np.abs(values), 95))) if np.isfinite(values).any() else 1
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#dadada")
    figures = []
    for name, focal, neighbors in [("Cell identities", biological, biological),
                                   ("Assignment QC · focal cells", qc, ordered),
                                   ("Assignment QC · neighbors of named cells", biological, qc)]:
        if not focal or not neighbors:
            continue
        mat = ratio.loc[focal, neighbors].to_numpy()
        fig, ax = plt.subplots(figsize=(max(5.5, .28 * len(neighbors) + 3.5), max(3.6, .27 * len(focal) + 2.2)),
                               layout="constrained")
        image = ax.imshow(mat, cmap=cmap, norm=TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim), aspect="auto")
        ax.set(xticks=range(len(neighbors)), yticks=range(len(focal)),
               xticklabels=[subtype_display_name(v) for v in neighbors],
               yticklabels=[subtype_display_name(v) for v in focal],
               title=f"{title} · {name}", xlabel="Neighbor identity", ylabel="Focal cell identity")
        ax.tick_params(axis="both", labelsize=8)
        plt.setp(ax.get_xticklabels(), rotation=65, ha="right", rotation_mode="anchor")
        fig.colorbar(image, ax=ax, label=r"$\log_2$(observed / expected)", shrink=.72)
        figures.append(fig)
    return figures


def composition(counts, selection, *, level="subtype"):
    """Admitted-cell percentages per selected donor, and which labels are comparable.

    Returns (cells, percent, comparable), each indexed by (disease, donor) with one column per label.
    """
    rows = counts.loc[counts.tissue.eq(selection.label) & counts.level.eq(level)
                      & counts.donor.astype(str).isin(selection.donors)].copy()
    if rows.empty:
        raise scope.ScopeError(f"no {level} counts for {selection.title}")
    rows["donor"] = rows.donor.astype(str)
    wide = rows.pivot(index=["disease", "donor"], columns="label", values="cells")
    admitted = rows.groupby(["disease", "donor"], observed=True).eligible_cells.first().reindex(wide.index)
    if not (wide.sum(axis=1).eq(admitted).all() and admitted.gt(0).all()):
        raise ValueError("Subtype counts do not partition the admitted cells")
    order = names_in_order(wide.columns, selection.label)
    donor_rows = order_donors(pd.DataFrame(list(wide.index), columns=["disease", "donor"]))
    index = pd.MultiIndex.from_frame(donor_rows)
    wide = wide.loc[index, order]
    percent = 100 * wide.div(admitted.reindex(index), axis=0)
    comparable = rows.pivot(index=["disease", "donor"], columns="label", values="comparable").loc[index, order]
    return wide, percent, comparable.astype("boolean")


def pooled_review(review, review_counts, donors):
    """Pool unmatched-cell marker evidence over donors from the per-donor measured counts.

    The mean weights each donor's mean by its measured cells; the fraction is positives over
    measured cells. Rows with no measured cell stay missing.
    """
    part = review.loc[review.donor.astype(str).isin(donors)].copy()
    part["weighted"] = part.mean_scaled * part.n_measured
    grouped = part.groupby(["review_group", "marker"], observed=True)
    pooled = grouped[["n_measured", "n_positive", "weighted"]].sum(min_count=1)
    measured = pooled.n_measured.where(pooled.n_measured.gt(0))
    pooled["mean"] = pooled.weighted / measured
    pooled["fraction"] = pooled.n_positive / measured
    pooled.index = pooled.index.set_names(["label", "marker"])
    support = (review_counts.loc[review_counts.donor.astype(str).isin(donors)]
               .groupby("review_group", observed=True).cells.sum())
    return pooled.drop(columns="weighted"), support


def show(figures):
    """Display figures in order and release their memory."""
    from IPython.display import display
    for figure in figures:
        display(figure)
        plt.close(figure)

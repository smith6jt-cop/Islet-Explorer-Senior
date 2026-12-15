"""Donor and tissue selections for the November 16 fitted bundle (notebooks 06 and 07).

The notebook puts the bundle's ``scanpy/`` helpers (``release_data``, ``plots``,
``donor_map_plots``) on ``sys.path`` and sets ``rd.ROOT``/``rd.BASE`` before calling these
functions. Every function takes a selection made by :func:`select`, which resolves
``donors=`` (one ID, a list or ``"all"``), ``tissue=`` and ``disease=`` with :mod:`scope`
against the sections the bundle holds. The cohort UMAP is fitted on every section of the
tissue and is never refitted for a subset: a selection only filters which cells are drawn.
"""
from dataclasses import dataclass
import json

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

import scope

DISEASE_ORDER = ("ND", "AAb+", "T1D")
DISEASE_INK = {"ND": "#23699b", "AAb+": "#ab6c06", "T1D": "#ae4643"}
MAP_SEED = 19
COLUMNS = 5
PANELS_PER_PAGE = 15


@dataclass(frozen=True)
class FittedSelection:
    tissue: str
    donors: list
    available: list
    disease: object
    title: str
    table: pd.DataFrame

    @property
    def groups(self):
        """Disease groups of the selected donors, in ND < AAb+ < T1D order."""
        present = set(self.table.loc[self.table.donor.isin(self.donors), "disease"].astype(str))
        return [g for g in DISEASE_ORDER if g in present] + sorted(present.difference(DISEASE_ORDER))


def order_sections(table):
    """Sort section rows ND < AAb+ < T1D, then by numeric donor ID."""
    rank = table.disease.astype(str).map({d: i for i, d in enumerate(DISEASE_ORDER)}).fillna(len(DISEASE_ORDER))
    number = pd.to_numeric(table.donor.astype(str), errors="coerce")
    return (table.assign(_rank=rank.to_numpy(), _number=number.to_numpy())
            .sort_values(["_rank", "_number", "donor"]).drop(columns=["_rank", "_number"])
            .reset_index(drop=True))


def bundle_ids(selection, available):
    """Spell requested donor IDs the way the bundle does ("112" -> "0112").

    Unknown IDs pass through unchanged so that :func:`scope.donors` reports them.
    """
    if selection is None or (isinstance(selection, str) and selection.strip().lower() == "all"):
        return selection
    items = [selection] if isinstance(selection, (str, int, np.integer)) else list(selection)
    by_number = {str(d).lstrip("0"): str(d) for d in available}
    return [by_number.get(str(x).strip().lstrip("0"), str(x).strip()) for x in items]


def select(tissue, donors="all", disease=None):
    """Resolve a tissue, donor and disease choice against the bundle's section manifest."""
    import release_data as rd

    name = scope.tissue(tissue)
    manifest = pd.read_csv(rd.BASE / "section_manifest.csv", dtype={"donor": str})
    table = order_sections(manifest.loc[manifest.tissue.eq(rd.key(name))])
    if table.empty:
        raise scope.ScopeError(f"the bundle has no {scope.display_name(name)} sections")
    available = table.donor.tolist()
    chosen = scope.donors(bundle_ids(donors, available), available, disease=disease, metadata=table)
    title = scope.describe(chosen, available, tissue_name=name) + (f" · {disease}" if disease else "")
    return FittedSelection(name, chosen, available, disease, title, table)


def coverage_groups(selection):
    """Proteins measured in exactly the same selected sections; ``shared`` = every selected section."""
    import release_data as rd

    data = pd.read_parquet(rd.BASE / "coverage.parquet")
    data = data[data.tissue.eq(rd.key(selection.tissue)) & data.donor.isin(selection.donors)
                & data.n_measured.gt(0)]
    patterns = data.groupby("marker").donor.apply(lambda x: tuple(sorted(set(x))))
    panels = {}
    for group in sorted(set(patterns), key=lambda s: (-len(s), s)):
        name = "shared" if set(group) == set(selection.donors) else "donors " + " ".join(group)
        panels[name] = dict(donors=list(group), markers=patterns.index[[v == group for v in patterns]].tolist())
    return panels


def _retitle(figures, title):
    for figure in figures:
        for ax in figure.axes:
            text = ax.get_title()
            if text.endswith(" donors") or " · donor " in text:
                ax.set_title(text.rsplit(" · ", 1)[0] + f" · {title}")


def marker_figures(selection, *, panel="shared", qc=False):
    """The bundle's donor-balanced marker figures over the selected sections.

    One selected donor uses every marker that section measured. Several donors use ``panel``
    from :func:`coverage_groups`.
    """
    import plots as vis

    if len(selection.donors) == 1:
        figures = vis.marker_figures(selection.tissue, donor=selection.donors[0], qc=qc)
    else:
        original = vis.coverage_groups
        vis.coverage_groups = lambda tissue, donor=None, disease=None: coverage_groups(selection)
        try:
            figures = vis.marker_figures(selection.tissue, panel=panel, qc=qc)
        finally:
            vis.coverage_groups = original
    _retitle(figures.values(), selection.title)
    return figures


def frequency_table(frequencies, selection, *, qc=False):
    """Percent of eligible cells per selected section and label, indexed by (disease, donor).

    A label absent from a section's frequency rows has zero assigned cells there.
    """
    rows = frequencies.loc[frequencies.tissue.eq(selection.tissue) & frequencies.donor.astype(str).isin(selection.donors)]
    sections = order_sections(rows[["disease", "donor"]].drop_duplicates())
    index = pd.MultiIndex.from_frame(sections[["disease", "donor"]])
    rows = rows.loc[rows.qc.eq(qc)]
    if rows.empty:
        return pd.DataFrame(index=index)
    return 100 * rows.pivot_table(index=["disease", "donor"], columns="label", values="frequency",
                                  observed=True).reindex(index).fillna(0)


def frequency_figures(selection, *, qc=False):
    """Frequency pages: disease-group medians with donor points, or one section's bars."""
    import release_data as rd
    from proportion_plots import percent_windows, plot_percentage_pages

    percent = frequency_table(pd.read_parquet(rd.BASE / "frequencies.parquet"), selection, qc=qc)
    if percent.empty or not len(percent.columns):
        return {}
    groups = [g for g in selection.groups if g in percent.index.get_level_values("disease")]
    summary = percent.groupby(level="disease").median().reindex(groups).T
    palette = plt.colormaps["tab20"].resampled(len(summary.index))
    colors = {v: palette(i) for i, v in enumerate(summary.index)}
    single = len(selection.donors) == 1
    kind = "Assignment QC" if qc else "Cell identities"
    return plot_percentage_pages(
        summary, windows=percent_windows(np.r_[percent.to_numpy().ravel(), summary.to_numpy().ravel()]),
        title=f"{selection.title} · {kind} · proportion of all eligible cells", colors=colors, groups=groups,
        observations=None if single else percent, group_colors=DISEASE_INK)


def cohort_embedding(tissue, *, per_donor=10000):
    """The bundle's display UMAP fitted once on every section of the tissue."""
    import plots as vis
    import release_data as rd

    return vis.embedding(tissue, rd.donors(tissue), per_donor=per_donor)


def embedding_figures(embedded, selection, palette):
    """Identity and QC panels of the cohort UMAP, drawing only the selected donors' cells."""
    import scanpy as sc

    keep = embedded.obs.donor.astype(str).isin(selection.donors).to_numpy()
    part = embedded[keep]
    figures = []
    for qc, kind in [(False, "Cell identities"), (True, "Assignment QC")]:
        view = part[part.obs.qc.eq(qc).to_numpy()].copy()
        if not view.n_obs:
            continue
        with plt.rc_context({"figure.figsize": (8, 5)}):
            ax = sc.pl.umap(view, color="label", palette=palette, legend_fontsize=6, size=5, show=False,
                            frameon=False, title=f"{kind} · {selection.title}\ncohort UMAP, not refitted for subsets")
        figures.append(ax.figure)
    return figures


def map_samples(selection, *, per_donor=20000, seed=MAP_SEED):
    """A random sample of each selected section's complete profiles with both map coordinates.

    Each donor's own UMAP (fitted on that section alone) and tissue coordinates come from
    ``donor_map_plots.load_map``. ``per_donor=None`` keeps every complete cell.
    """
    import donor_map_plots as donor_maps

    rng = np.random.default_rng(seed)
    parts = []
    for donor in selection.donors:
        single = donor_maps.load_map(selection.tissue, donor, markers=())
        rows = np.arange(single.n_obs)
        if per_donor is not None and single.n_obs > per_donor:
            rows = np.sort(rng.choice(single.n_obs, per_donor, replace=False))
        umap, xy = single.obsm["X_umap"][rows], single.obsm["spatial"][rows]
        parts.append(pd.DataFrame({"donor": donor, "label": single.obs.label.astype(str).to_numpy()[rows],
                                   "qc": single.obs.qc.to_numpy(dtype=bool)[rows],
                                   "umap1": umap[:, 0], "umap2": umap[:, 1], "x": xy[:, 0], "y": xy[:, 1],
                                   "complete_cells": single.n_obs}))
    return pd.concat(parts, ignore_index=True)


def _grid(n, columns=COLUMNS):
    cols = min(columns, n)
    return cols, int(np.ceil(n / cols))


def map_pages(samples, selection, *, basis, qc, palette, note=""):
    """Small multiples, one panel per selected donor, of each donor's own map."""
    keys = ("umap1", "umap2") if basis == "umap" else ("x", "y")
    kind = "Assignment QC" if qc else "Cell identities"
    axis_name = "own protein UMAP" if basis == "umap" else "tissue coordinates"
    part = samples.loc[samples.qc.eq(qc)]
    labels = part.label.value_counts().index.tolist()
    figures = []
    for start in range(0, len(selection.donors), PANELS_PER_PAGE):
        page = selection.donors[start:start + PANELS_PER_PAGE]
        cols, rows = _grid(len(page))
        fig, axes = plt.subplots(rows, cols, figsize=(3.1 * cols + .4, 3.0 * rows + 1.9),
                                 squeeze=False, layout="constrained")
        for ax in axes.flat[len(page):]:
            ax.set_axis_off()
        for ax, donor in zip(axes.flat, page):
            cells = part.loc[part.donor.eq(donor)]
            counts = cells.label.value_counts()
            cells = cells.iloc[np.argsort(-cells.label.map(counts).to_numpy(), kind="stable")]
            ax.scatter(cells[keys[0]], cells[keys[1]], c=[palette.get(v, "#8c8c8c") for v in cells.label],
                       s=float(np.clip(12000 / max(len(cells), 1), .05, 4)), linewidths=0, rasterized=True)
            disease = selection.table.set_index("donor").at[donor, "disease"]
            ax.set_title(f"{donor} · {disease} · {len(cells):,} drawn", fontsize=9)
            ax.set_aspect("equal")
            ax.set_axis_off()
        handles = [Line2D([], [], marker="o", ls="", ms=5, color=palette.get(v, "#8c8c8c"), label=v) for v in labels]
        if handles:
            fig.legend(handles=handles, loc="outside lower center", ncol=min(5, len(handles)), fontsize=7, frameon=False)
        pages = int(np.ceil(len(selection.donors) / PANELS_PER_PAGE))
        suffix = f" · page {start // PANELS_PER_PAGE + 1}/{pages}" if pages > 1 else ""
        fig.suptitle(f"{selection.title} · {kind} · each donor's {axis_name}{suffix}"
                     + (f"\n{note}" if note else ""), fontsize=11)
        figures.append(fig)
    return figures


def islet_inflammation_pages(root, selection):
    """Pancreas only: each donor's assessed islets by core and rim immune density, with its tree.

    Returns (figures, table of islets per donor). Panels share axes and one color scale.
    """
    scope.require_tissue(selection.tissue, [scope.PANCREAS], "The islet inflammation view")
    dims = ["core_immune_per_mm2", "peri_immune_per_mm2"]
    views, missing, counts = {}, [], {}
    for donor in selection.donors:
        location = root / "islet_trajectories" / ("donor_id=" + donor)
        if not location.exists():
            missing.append(donor)
            continue
        islets = pd.read_parquet(location / "islets.parquet")
        counts[donor] = islets.groupby("assessed").size()
        view = islets[islets.assessed].set_index("islet_id")
        edges = json.loads((location / "tree.json").read_text())
        pairs = [(e["source_islet"], e["target_islet"]) for e in edges
                 if e["source_islet"] in view.index and e["target_islet"] in view.index]
        views[donor] = (view, pairs)
    if not views:
        raise scope.ScopeError(f"the companion islet_trajectories directory has no selected donor ({', '.join(missing)})")
    color = np.log1p(pd.concat([v.combined_immune_per_mm2 for v, _ in views.values()]))
    norm = plt.Normalize(float(color.min()), float(color.max()))
    donors = list(views)
    single = len(donors) == 1
    figures = []
    for start in range(0, len(donors), PANELS_PER_PAGE):
        page = donors[start:start + PANELS_PER_PAGE]
        cols, rows = _grid(len(page))
        size = (7, 5) if single else (3.1 * cols + 1.2, 2.9 * rows + 1.0)
        fig, axes = plt.subplots(rows, cols, figsize=size, squeeze=False, sharex=True, sharey=True,
                                 layout="constrained")
        for ax in axes.flat[len(page):]:
            ax.set_axis_off()
        for ax, donor in zip(axes.flat, page):
            view, pairs = views[donor]
            coordinates = view[dims].apply(np.log1p)
            if pairs:
                lines = coordinates.loc[[key for edge in pairs for key in edge]].to_numpy().reshape(-1, 2, 2)
                ax.add_collection(LineCollection(lines, colors="#666666", linewidths=.7, alpha=.6))
            points = ax.scatter(coordinates.iloc[:, 0], coordinates.iloc[:, 1], c=np.log1p(view.combined_immune_per_mm2),
                                cmap="viridis", norm=norm, s=12 if single else 5)
            root_islet = coordinates[view.tree_root]
            if len(root_islet):
                ax.scatter(root_islet.iloc[:, 0], root_islet.iloc[:, 1], s=90 if single else 40, facecolors="none",
                           edgecolors="#272727", linewidth=1.4, label="Root")
            disease = selection.table.set_index("donor").at[donor, "disease"]
            ax.set_title(f"Donor {donor} · islet inflammation" if single else f"{donor} · {disease} · {len(view):,} islets",
                         fontsize=None if single else 9)
        if single:
            axes[0, 0].legend()
        fig.supxlabel("log(1 + core immune cells/mm²)")
        fig.supylabel("log(1 + surrounding immune cells/mm²)")
        fig.colorbar(points, ax=axes, label="log(1 + combined immune cells/mm²)", shrink=.8)
        if not single:
            fig.suptitle(f"{selection.title} · islet inflammation · root circled")
        figures.append(fig)
    table = pd.DataFrame(counts).T.rename(columns={True: "assessed islets", False: "not assessed"}).fillna(0).astype(int)
    if missing:
        print(f"No islet trajectory files for {', '.join(missing)}")
    return figures, table


def trajectory_donors(islets, selection):
    """Map selected pancreas donors to the spelling used by the islet profiles."""
    native = {str(d).lstrip("0"): d for d in islets.donor.unique()}
    absent = [d for d in selection.donors if d.lstrip("0") not in native]
    if absent:
        raise scope.ScopeError(f"no islet profiles for donors {absent}")
    return [native[d.lstrip("0")] for d in selection.donors]

"""One configurable marker-profile figure for the phenotyping notebook."""
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from phenotype_categories import category_panels, draw_identity_map
from phenotype_signatures import (donor_marker_coverage, marker_panels, matched_values, measured_profiles,
                                  names_in_order, phenotype_key, subtype_display_name)


def profile_figure(counts, evidence, *, scopes, markers=None, panel=0, rows="Cell identities",
                   measure="dotplot", level="subtype", weighting="donors", tissue="Pancreas",
                   coverage=None, cell_types=None):
    """Draw one figure with a panel per scope, sharing rows, markers and a per-marker color scale.

    markers: explicit marker list, else marker set `panel` from marker_panels (0 = shared markers).
    rows: "Cell identities" or the assignment-QC row group name from phenotype_categories.
    cell_types: optional subset of row labels. Returns (figure, tidy table of plotted values).
    """
    if measure not in ("dotplot", "heatmap"):
        raise ValueError("Choose measure='dotplot' or 'heatmap'")
    if coverage is None:
        coverage = donor_marker_coverage(counts, evidence, tissue=tissue)
    profiles, donors = [], set()
    for title, selection in scopes:
        support, values, total = measured_profiles(counts, evidence, tissue=tissue, level=level,
                                                   weighting=weighting, **selection)
        donors.update(d for ids in values.measured_donor_ids for d in ids)
        profiles.append((f"{title} · {total} donor{'s' if total != 1 else ''}", support, values))

    labels = names_in_order(set().union(*(set(s.index) for _, s, _ in profiles)), tissue)
    groups = dict(category_panels(labels, tissue))
    if rows not in groups:
        raise ValueError(f"rows must be one of {list(groups)}")
    labels = [l for l in groups[rows] if cell_types is None or l in cell_types]
    if not labels:
        raise ValueError("No cell types left to draw")

    if markers is None:
        options = marker_panels(coverage, coverage.columns, donors)
        if not 0 <= panel < len(options):
            raise ValueError(f"panel must be 0..{len(options) - 1}: {[o[0] for o in options]}")
        panel_title, markers, _ = options[panel]
    else:
        panel_title = "Selected markers"
        unknown = set(markers).difference(coverage.columns)
        if unknown:
            raise ValueError(f"Unknown markers: {sorted(unknown)}")
    markers = list(markers)

    index = pd.MultiIndex.from_product([labels, markers], names=["label", "marker"])
    table = pd.concat([values.reindex(index).assign(scope=title) for title, _, values in profiles])
    table = table.reset_index().set_index(["scope", "label", "marker"])
    low = table["mean"].groupby("marker").min().reindex(markers)
    span = (table["mean"].groupby("marker").max().reindex(markers) - low).where(lambda s: s > 0)

    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#e2e2e2")
    width = max(3.2, .3 * len(markers) + 1.2)
    fig, axes = plt.subplots(len(profiles), 1, figsize=(width + 2.5, (.28 * len(labels) + 1.2) * len(profiles) + 1),
                             sharex=True, layout="constrained", squeeze=False)
    names = [subtype_display_name(l) for l in labels]
    yy, xx = np.mgrid[0:len(labels), 0:len(markers)]
    image = None
    for ax, (title, support, _) in zip(axes[:, 0], profiles):
        part = table.loc[title]
        mean = part["mean"].unstack("marker").reindex(index=labels, columns=markers)
        scaled = (mean - low).div(span, axis=1).to_numpy()
        frac = part["fraction"].unstack("marker").reindex(index=labels, columns=markers).to_numpy()
        if measure == "heatmap":
            image = ax.imshow(np.ma.masked_invalid(scaled), cmap=cmap, vmin=0, vmax=1, aspect="auto")
        else:
            ok = np.isfinite(scaled)
            image = ax.scatter(xx[ok], yy[ok], c=scaled[ok], s=15 + 185 * np.nan_to_num(frac[ok]),
                               cmap=cmap, vmin=0, vmax=1, edgecolor="none")
            ax.scatter(xx[~ok], yy[~ok], marker="x", s=12, linewidths=.7, color="#92989a")
            ax.set(xlim=(-.6, len(markers) - .4), ylim=(len(labels) - .4, -.6))
        ax.set_xticks(range(len(markers)), markers, rotation=90, fontsize=8)
        ax.tick_params(labelbottom=True)
        cells = [support.cells.get(l, np.nan) for l in labels]
        ax.set_yticks(range(len(labels)), [f"{n} ({int(c):,})" if pd.notna(c) else f"{n} (n/a)"
                                           for n, c in zip(names, cells)], fontsize=8)
        ax.set_title(title, fontsize=9)
    fig.colorbar(image, ax=axes[:, 0].tolist(), shrink=.6, label="Mean, scaled per marker")
    fig.suptitle(f"{tissue} · {rows} · {panel_title}"
                 + (" · dot area = fraction ≥ 0.10" if measure == "dotplot" else ""), fontsize=10)
    return fig, table


def _row_labels(labels, rows, tissue="Pancreas"):
    groups = dict(category_panels(names_in_order(labels, tissue), tissue))
    if rows not in groups:
        raise ValueError(f"rows must be one of {list(groups)}")
    return groups[rows]


def identity_umap_figure(mapped, views, *, rows, inks, limits, group_ink, group_order, tissue="Pancreas"):
    """One figure: disease overview plus the identity map of `rows` for each view, one shared key."""
    labels = _row_labels(mapped.obs.subtype.unique(), rows, tissue)
    legend_height = .24 * np.ceil(len(labels) / 3) + .3
    fig = plt.figure(figsize=(4.6 * (len(views) + 1), 4.4 + legend_height), layout="constrained")
    grid = fig.add_gridspec(2, len(views) + 1, height_ratios=[4.2, legend_height])
    ax = fig.add_subplot(grid[0, 0])
    sc.pl.umap(mapped, color="disease", palette=group_ink, size=3, ax=ax,
               title="Disease group · all mapped cells", legend_loc="none", show=False)
    ax.legend(handles=[Line2D([], [], marker="o", linestyle="", markersize=5, color=group_ink[g], label=g)
                       for g in group_order if g in group_ink], loc="upper center", bbox_to_anchor=(.5, 0), ncol=3,
              frameon=False, fontsize=8)
    ax.set(xlim=limits[0], ylim=limits[1], aspect="equal")
    for j, (view, title) in enumerate(views, start=1):
        ax = fig.add_subplot(grid[0, j])
        draw_identity_map(ax, view, labels=labels, palette=inks, title=title, size=3 if view.n_obs > 8000 else 8)
        ax.set(xlim=limits[0], ylim=limits[1])
    phenotype_key(fig.add_subplot(grid[1, :]), labels, inks, columns=3)
    fig.suptitle(f"{tissue} · {rows} · cohort UMAP, not refitted for subsets")
    return fig


def matched_figure(matched_by_scope, *, weighting="donors"):
    """One dotplot figure, one panel per scope, for matched competing-hormone comparisons."""
    parts = {scope: matched_values(m, weighting) for scope, m in matched_by_scope.items() if not m.empty}
    if not parts:
        raise ValueError("No residual hormone pair in any selected scope")
    markers = sorted({m for v in parts.values() for m in v[2]}, key=["GCG", "INS", "SST"].index)
    fig, axes = plt.subplots(len(parts), 1, sharex=True, layout="constrained", squeeze=False,
                             figsize=(6 + .5 * len(markers), sum(.32 * len(v[1]) + 1.2 for v in parts.values())))
    cmap = plt.get_cmap("viridis").copy()
    image = None
    for ax, (scope, (values, rows, _, captions, unit)) in zip(axes[:, 0], parts.items()):
        frame = values.reset_index()
        pos = frame.assign(y=frame.label.map({r: i for i, r in enumerate(rows)}),
                           x=frame.marker.map({m: i for i, m in enumerate(markers)}))
        scaled = pos.groupby("marker")["mean"].transform(
            lambda s: (s - s.min()) / (s.max() - s.min()) if s.max() > s.min() else 0.5)
        image = ax.scatter(pos.x, pos.y, c=scaled, s=15 + 185 * pos.fraction.fillna(0), cmap=cmap,
                           vmin=0, vmax=1, edgecolor="none")
        ax.set(xlim=(-.6, len(markers) - .4), ylim=(len(rows) - .4, -.6), title=f"{scope} · {unit}")
        ax.set_yticks(range(len(rows)), captions, fontsize=7)
        ax.set_xticks(range(len(markers)), markers)
        ax.tick_params(labelbottom=True)
    fig.colorbar(image, ax=axes[:, 0].tolist(), shrink=.6, label="Mean, scaled per hormone within panel")
    fig.suptitle("Matched endocrine comparisons · dot area = fraction ≥ 0.10")
    return fig


def coexpression_figure(pair, views, *, markers, rows, inks, tissue="Pancreas", axis_label="log1p({})"):
    """One figure: a scatter of two markers per view for the `rows` group, one shared key.

    axis_label formats each marker name for the axes, e.g. "log1p({})" or "{} (section-scaled)".
    """
    labels = _row_labels(set().union(*(set(v.obs.subtype.dropna()) for v, _ in views)), rows, tissue)
    values = np.asarray(pair.X)
    legend_height = .24 * np.ceil(len(labels) / 3) + .3
    fig = plt.figure(figsize=(6.5 * len(views), 4.9 + legend_height), layout="constrained")
    grid = fig.add_gridspec(2, len(views), height_ratios=[4, legend_height])
    support = []
    for j, (scope, title) in enumerate(views):
        view = scope[scope.obs.subtype.isin(labels)].copy()
        donors = sorted(view.obs.donor.astype(str).unique(), key=int)
        support.append({"selection": title, "panel": rows, "cells with both markers": view.n_obs,
                        "donors": len(donors), "donor IDs": ", ".join(donors)})
        ax = fig.add_subplot(grid[0, j])
        if view.n_obs:
            cats = view.obs.subtype.astype(str).value_counts().index
            view.obs["subtype"] = pd.Categorical(view.obs.subtype.astype(str), categories=cats)
            sc.pl.scatter(view, x=markers[0], y=markers[1], color="subtype",
                          palette=[inks[label] for label in cats], size=8 if view.n_obs < 8000 else 4,
                          marker="o", alpha=.78, ax=ax, show=False, use_raw=False,
                          legend_loc="none", frameon=True)
        else:
            ax.text(.5, .5, "No paired measurements", ha="center", va="center", transform=ax.transAxes)
        if len(values):
            lower, upper = values.min(axis=0), values.max(axis=0)
            margin = np.maximum((upper - lower) * .035, .01)
            ax.set(xlim=(lower[0] - margin[0], upper[0] + margin[0]),
                   ylim=(lower[1] - margin[1], upper[1] + margin[1]))
        ax.grid(False)
        ax.set(title=f"{title} · {view.n_obs:,} cells · {len(donors)} donor(s)",
               xlabel=axis_label.format(markers[0]), ylabel=axis_label.format(markers[1]))
    phenotype_key(fig.add_subplot(grid[1, :]), labels, inks, columns=3)
    fig.suptitle(f"{tissue} · marker co-expression · {rows}")
    return fig, pd.DataFrame(support).set_index(["selection", "panel"])

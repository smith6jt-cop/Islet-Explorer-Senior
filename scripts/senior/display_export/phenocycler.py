"""The PhenoCycler tables of the display dataset, copied from one pinned release.

Rows are copied. The only things derived here are a column selection, a row filter by tissue,
the removal of a centrally excluded donor, the long reshaping of the islet matrix, and totals
computed for checking against the release's own records. Column names below are the contract's
(``docs/DISPLAY_DATASET.md``); no label, donor or release is named.

The per-cell tables -- one file per donor, and the tables counted from the cells -- are read
by ``cells.py`` and held here to the release's own summaries.
"""
from __future__ import annotations

from typing import Callable

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pacsv
import pyarrow.parquet as pq

from . import cells as cell_tables
from .built import Built, BuiltTable, plain as _plain
from .sources import ExportError, PinnedSource, excluded_on_platform

MODALITY = "PhenoCycler"
PLATFORM = "phenocycler"          # the spelling multiplex5000.cohort.excluded_on takes
PREFIX = "pc"
DESCRIPTOR = "typing_release.json"
DESCRIPTOR_ID_KEY = "release_id"

MANIFEST_CSV = "pancreas_manifest.csv"
DONOR_COUNTS = "donor_counts.parquet"
DONOR_MARKERS = "donor_markers.parquet"
ISLETS_H5AD = "pancreas_islets.h5ad"
TRAJECTORY_POINTS = "donor_islet_trajectory_points.parquet"
TRAJECTORY_NODES = "donor_islet_trajectory_nodes.parquet"
TRAJECTORY_EDGES = "donor_islet_trajectory_edges.parquet"
INFLAMMATION_METHOD = "islet_inflammation_method.json"

TISSUE_COLUMN, TISSUE = "tissue", "Pancreas"

#: Where the release records each total the export is held to: (file, key).
RECORDS = {
    "donors": (DESCRIPTOR, "donors"),
    "cells": (DESCRIPTOR, "pancreas_cells"),
    "islets": (DESCRIPTOR, "islets"),
    "fitted_islets": (DESCRIPTOR, "fitted_islets"),
    "zero_immune_islets": (INFLAMMATION_METHOD, "zero_immune_islets"),
}

DONORS_COLUMNS = ("donor", "disease", "cells", "markers", "usable_markers")
COMPOSITION_COLUMNS = (
    "donor", "disease", "level", "label", "cells", "parent_cells", "eligible_cells",
    "fraction_tissue", "fraction_parent", "assessable", "comparable", "availability", "reason")
MARKERS_COLUMNS = (
    "donor", "disease", "level", "label", "marker", "n_measured", "n_positive", "mean_scaled",
    "positive_fraction")
ISLETS_COLUMNS = (
    "islet_id", "islet_key", "donor", "disease", "core_area_um2", "peri_area_um2",
    "combined_area_um2", "n_core", "n_peri", "n_core_endocrine", "n_core_immune",
    "n_peri_immune", "n_combined_immune", "core_immune_per_mm2", "peri_immune_per_mm2",
    "combined_immune_per_mm2", "density_eligible", "within_donor_density_rank",
    "within_donor_burden", "donor_graph_exclusion")
ISLET_COMPOSITION_COLUMNS = ("islet_id", "donor", "region", "phenotype", "cells")
POINTS_COLUMNS = (
    "islet_id", "donor", "disease", "combined_immune_per_mm2", "graph_exclusion",
    "graph_cluster", "graph_x", "graph_y", "graph_dpt", "graph_root")

#: First-step and intermediate typing columns and pooled (cohort-wide) ordering fields. They
#: are never exported, whatever a table specification says.
NEVER_EXPORTED = frozenset({
    "pseudotime", "pseudotime_rank", "burden", "cohort_density_rank", "composition_dpt",
    "composition_dpt_rank", "paga_x", "paga_y", "leiden", "inflammation_score",
    "cell_class", "is_endocrine", "endocrine_route"})
NEVER_EXPORTED_PREFIXES = ("rank_", "previous_", "source_")

#: The totals held to the release's own records, and the words a report uses for each.
TOTALS = ("donors", "cells", "islets", "fitted_islets", "zero_immune_islets")
TOTAL_WORDS = {
    "donors": "donors", "cells": "cells", "islets": "islets", "fitted_islets": "fitted islets",
    "zero_immune_islets": "islets at measured zero"}

UNITS = {
    "donors": "donor",
    "donor_composition": "donor x level x label",
    "donor_markers": "donor x level x label x marker",
    "islets": "native islet",
    "islet_composition": "islet x region x class; a peri count is a membership, not a cell",
    "trajectory_points": "islet on its donor's graph",
    "trajectory_nodes": "donor x graph cluster",
    "trajectory_edges": "donor x edge",
}
#: The per-cell table, written as one file per donor.
CELLS = "cells"


def never_exported(columns) -> list[str]:
    return [c for c in columns
            if c in NEVER_EXPORTED or c.startswith(NEVER_EXPORTED_PREFIXES)]


def _name(short: str) -> str:
    return f"{PREFIX}_{short}"


def _select(table: pa.Table, columns, source: str) -> pa.Table:
    if columns is None:
        refused = never_exported(table.column_names)
        if refused:
            raise ExportError(f"{source}: carries column(s) that are never exported: {refused}")
        return table
    missing = [c for c in columns if c not in table.column_names]
    if missing:
        raise ExportError(f"{source}: the release lacks the contract's column(s) {missing}")
    refused = never_exported(columns)
    if refused:
        raise ExportError(f"{source}: the specification asks for column(s) never exported: {refused}")
    return table.select(list(columns))


def _without(table: pa.Table, removed: list[str]) -> pa.Table:
    if not removed:
        return table
    keep = pc.invert(pc.is_in(table["donor"], value_set=pa.array(removed, pa.string())))
    return table.filter(keep)


def _from_parquet(source: PinnedSource, name: str, columns, removed, tissue: bool) -> pa.Table:
    table = pq.read_table(source.path(name))
    if tissue:
        if TISSUE_COLUMN not in table.column_names:
            raise ExportError(f"{name}: no `{TISSUE_COLUMN}` column to select the tissue by")
        table = table.filter(pc.equal(table[TISSUE_COLUMN], TISSUE))
    return _without(_plain(_select(table, columns, name)), removed)


def _column_from_pandas(series) -> pa.Array:
    """One obs column as an Arrow array. A missing value stays missing (null); it is never
    filled. Donor ids and every other category are read as the strings they are."""
    kind = series.dtype
    if kind.kind == "b":
        return pa.array(series.to_numpy(), pa.bool_())
    if kind.kind in "iu":
        return pa.array(series.to_numpy(), pa.int64())
    if kind.kind == "f":
        return pa.array(series.to_numpy(dtype="float64"), pa.float64(), from_pandas=True)
    values = [None if value is None or value != value else str(value)
              for value in series.astype(object).tolist()]
    return pa.array(values, pa.string())


def _islet_tables(source: PinnedSource, removed: list[str]) -> tuple[pa.Table, pa.Table, list[str]]:
    import anndata

    adata = anndata.read_h5ad(source.path(ISLETS_H5AD))
    obs = adata.obs
    missing = [c for c in ISLETS_COLUMNS if c not in obs.columns]
    if missing:
        raise ExportError(f"{ISLETS_H5AD}: obs lacks the contract's column(s) {missing}")
    if not obs.index.is_unique:
        raise ExportError(f"{ISLETS_H5AD}: obs index is not unique")
    if [str(v) for v in obs.index] != [str(v) for v in obs["islet_id"]]:
        raise ExportError(f"{ISLETS_H5AD}: obs `islet_id` is not the obs index")
    islets = pa.table({c: _column_from_pandas(obs[c]) for c in ISLETS_COLUMNS})

    var = adata.var
    for column in ("region", "phenotype"):
        if column not in var.columns:
            raise ExportError(f"{ISLETS_H5AD}: var lacks `{column}`")
    if "counts" not in adata.layers:
        raise ExportError(f"{ISLETS_H5AD}: no `counts` layer")
    regions = [str(v) for v in var["region"]]
    phenotypes = [str(v) for v in var["phenotype"]]
    if len(set(zip(regions, phenotypes))) != len(regions):
        raise ExportError(f"{ISLETS_H5AD}: a region x class column occurs twice")

    def dense(matrix) -> np.ndarray:
        return np.asarray(matrix.toarray() if hasattr(matrix, "toarray") else matrix)

    # Only the counts are exported. The file's X is the release's own transformed matrix, not
    # a proportion (measured 2026-11-17: an islet's X values do not sum to 1), so it is left out.
    counts = dense(adata.layers["counts"])
    if counts.shape != (len(obs), len(var)):
        raise ExportError(f"{ISLETS_H5AD}: the `counts` layer does not match the islets and classes")
    if not np.array_equal(counts, np.rint(counts)):
        raise ExportError(f"{ISLETS_H5AD}: the `counts` layer holds a non-integer")
    n_islets, n_columns = counts.shape
    # One row per islet x region x class, an islet's rows together, in the matrix's own order.
    composition = pa.table({
        "islet_id": pa.array(np.repeat(islets["islet_id"].to_numpy(zero_copy_only=False), n_columns),
                             pa.string()),
        "donor": pa.array(np.repeat(islets["donor"].to_numpy(zero_copy_only=False), n_columns),
                          pa.string()),
        "region": pa.array(regions * n_islets, pa.string()),
        "phenotype": pa.array(phenotypes * n_islets, pa.string()),
        "cells": pa.array(counts.reshape(-1).astype("int64"), pa.int64()),
    }).select(list(ISLET_COMPOSITION_COLUMNS))
    return _without(islets, removed), _without(composition, removed), sorted(set(phenotypes))


def read_roster(source: PinnedSource) -> pa.Table:
    """The release manifest: the roster. Donor ids are read as strings and left as written."""
    options = pacsv.ConvertOptions(
        column_types={"donor": pa.string(), "disease": pa.string()},
        include_columns=list(DONORS_COLUMNS), strings_can_be_null=False)
    try:
        table = pacsv.read_csv(source.path(MANIFEST_CSV), convert_options=options)
    except (pa.ArrowInvalid, KeyError) as error:
        raise ExportError(f"{MANIFEST_CSV}: {error}") from error
    donors = table["donor"].to_pylist()
    if len(set(donors)) != len(donors):
        raise ExportError(f"{MANIFEST_CSV}: a donor is listed twice")
    return _plain(table)


def read_records(source: PinnedSource, extras=None) -> dict[str, int]:
    """The release's own totals, each from the file that records it."""
    records = {}
    for total, (name, key) in RECORDS.items():
        document = source.json(name)
        if not isinstance(document.get(key), int):
            raise ExportError(f"{name}: no integer `{key}` to hold the export's {total} to")
        records[total] = document[key]
    return records


def build(source: PinnedSource, extras=None,
          excluded: Callable[[str, str], bool] | None = None) -> Built:
    """Read one pinned release into the contract's tables. Writes nothing."""
    excluded = excluded or excluded_on_platform
    descriptor = source.check_pin(DESCRIPTOR, DESCRIPTOR_ID_KEY)
    records = read_records(source)
    roster = read_roster(source)
    removed = [d for d in roster["donor"].to_pylist() if excluded(d, PLATFORM)]
    donors = _without(roster, removed)

    composition = _from_parquet(source, DONOR_COUNTS, COMPOSITION_COLUMNS, removed, tissue=True)
    markers = _from_parquet(source, DONOR_MARKERS, MARKERS_COLUMNS, removed, tissue=True)
    islets, islet_composition, classes = _islet_tables(source, removed)
    points = _from_parquet(source, TRAJECTORY_POINTS, POINTS_COLUMNS, removed, tissue=False)
    nodes = _from_parquet(source, TRAJECTORY_NODES, None, removed, tissue=False)
    edges = _from_parquet(source, TRAJECTORY_EDGES, None, removed, tissue=False)

    tables = {
        _name("donors"): BuiltTable(donors, UNITS["donors"], MANIFEST_CSV),
        _name("donor_composition"): BuiltTable(composition, UNITS["donor_composition"], DONOR_COUNTS),
        _name("donor_markers"): BuiltTable(markers, UNITS["donor_markers"], DONOR_MARKERS),
        _name("islets"): BuiltTable(islets, UNITS["islets"], ISLETS_H5AD),
        _name("islet_composition"): BuiltTable(islet_composition, UNITS["islet_composition"], ISLETS_H5AD),
        _name("trajectory_points"): BuiltTable(points, UNITS["trajectory_points"], TRAJECTORY_POINTS),
        _name("trajectory_nodes"): BuiltTable(nodes, UNITS["trajectory_nodes"], TRAJECTORY_NODES),
        _name("trajectory_edges"): BuiltTable(edges, UNITS["trajectory_edges"], TRAJECTORY_EDGES),
    }
    # The cells themselves, one donor at a time, held to the summaries read above.
    kept = donors.to_pydict()
    class_means: dict[str, list] = {}
    primary = markers.filter(pc.equal(markers["level"], cell_tables.PRIMARY)).to_pydict()
    for row in zip(primary["donor"], primary["label"], primary["marker"], primary["n_measured"],
                   primary["mean_scaled"]):
        class_means.setdefault(row[0], []).append(row[1:])
    islet_rows: dict[str, list] = {donor: [] for donor in kept["donor"]}
    listed = islets.to_pydict()
    for row in zip(listed["donor"], listed["islet_id"], listed["n_core"], listed["n_peri"]):
        islet_rows[row[0]].append(row[1:])
    per_cell = cell_tables.build(
        source, descriptor, PREFIX, MANIFEST_CSV,
        dict(zip(kept["donor"], zip(kept["disease"], kept["cells"]))), removed,
        class_means=class_means, islets=islet_rows)
    tables.update(per_cell.tables)
    plain = {name: built.table for name, built in tables.items() if built.table is not None}
    return Built(descriptor, records, tables, label_sets(plain), removed,
                 problems=per_cell.problems)


def label_sets(tables: dict[str, pa.Table]) -> dict[str, list[str]]:
    """Every label present in the tables, by set: one set per ``level`` of the donor tables and
    one for the classes counted in each islet."""
    found: dict[str, set[str]] = {}
    for short in ("donor_composition", "donor_markers"):
        table = tables[_name(short)]
        for level, label in set(zip(table["level"].to_pylist(), table["label"].to_pylist())):
            found.setdefault(_name(level), set()).add(label)
    found[_name("islet_class")] = set(tables[_name("islet_composition")]["phenotype"].to_pylist())
    # The labels the cells carry: the counted tables hold every one of them.
    for short, column, label_set in (
            ("neighborhood_counts", cell_tables.PRIMARY, "primary"),
            ("neighborhood_counts", cell_tables.DETAIL, "detail"),
            ("neighborhood_counts", cell_tables.PROFILE, "macrophage_profile"),
            ("neighborhood_counts", cell_tables.REGION, "islet_region"),
            ("endocrine_objects", cell_tables.PRIMARY, "primary"),
            ("endocrine_objects", "object_class", "object_class"),
            ("cell_umap", cell_tables.PRIMARY, "primary"),
            ("cell_umap", cell_tables.DETAIL, "detail"),
            ("cell_umap", cell_tables.PROFILE, "macrophage_profile"),
            ("cell_umap", cell_tables.EMBEDDING_STATUS, "umap_status")):
        if _name(short) in tables:
            values = set(tables[_name(short)][column].to_pylist()) - {None}
            if values:
                found.setdefault(_name(label_set), set()).update(values)
    return {name: sorted(labels) for name, labels in sorted(found.items())}


def _no_exclusion(column: pa.ChunkedArray) -> pa.ChunkedArray:
    """True where an islet carries no exclusion from its donor's graph: it was fitted."""
    return pc.fill_null(pc.equal(pc.fill_null(column, ""), ""), False)


def totals(tables: dict[str, pa.Table]) -> dict[str, int]:
    """The totals of the exported tables, computed only to be compared with the release's
    own records. A measured zero is an islet whose density was assessed and that holds no
    immune cell; an unassessed islet is not a zero."""
    donors, islets = tables[_name("donors")], tables[_name("islets")]
    zero = pc.and_(pc.fill_null(islets["density_eligible"], False),
                   pc.fill_null(pc.equal(islets["n_combined_immune"], 0), False))
    return {
        "donors": donors.num_rows,
        "cells": int(pc.sum(donors["cells"]).as_py() or 0),
        "islets": islets.num_rows,
        "fitted_islets": int(pc.sum(_no_exclusion(islets["donor_graph_exclusion"])).as_py() or 0),
        "zero_immune_islets": int(pc.sum(zero).as_py() or 0),
    }


def consistency(tables: dict[str, pa.Table]) -> list[str]:
    """What the tables must agree on among themselves; each string is one disagreement."""
    problems: list[str] = []
    roster = set(tables[_name("donors")]["donor"].to_pylist())
    for name, table in sorted(tables.items()):
        refused = never_exported(table.column_names)
        if refused:
            problems.append(f"{name}: holds column(s) that are never exported: {refused}")
        strangers = sorted(set(table["donor"].to_pylist()) - roster)
        if strangers:
            problems.append(f"{name}: donor(s) not on the release roster: {strangers}")
    islets = tables[_name("islets")]
    points = tables[_name("trajectory_points")]
    composition = tables[_name("islet_composition")]
    ids = islets["islet_id"].to_pylist()
    if len(set(ids)) != len(ids):
        problems.append(f"{_name('islets')}: an islet_id occurs twice")
    if sorted(points["islet_id"].to_pylist()) != sorted(ids):
        problems.append(f"{_name('trajectory_points')}: its islets are not the islet table's")
    fitted = int(pc.sum(_no_exclusion(islets["donor_graph_exclusion"])).as_py() or 0)
    on_graph = int(pc.sum(_no_exclusion(points["graph_exclusion"])).as_py() or 0)
    if fitted != on_graph:
        problems.append(f"fitted islets: {fitted} in the islet table, {on_graph} on the graphs")
    columns = len(set(zip(composition["region"].to_pylist(), composition["phenotype"].to_pylist())))
    if composition.num_rows != islets.num_rows * columns:
        problems.append(
            f"{_name('islet_composition')}: {composition.num_rows} rows for {islets.num_rows} "
            f"islets x {columns} region-class columns")
    problems += _cell_consistency(tables)
    return problems


def _sum_by(table: pa.Table, keys: list[str], value: str) -> dict:
    grouped = table.group_by(keys).aggregate([(value, "sum")]).to_pydict()
    names = [grouped[key] for key in keys]
    return dict(zip(zip(*names) if len(keys) > 1 else names[0], grouped[f"{value}_sum"]))


def _cell_consistency(tables: dict[str, pa.Table]) -> list[str]:
    """The tables counted from the cells, against the roster and the islet table."""
    problems: list[str] = []
    neighborhood = tables.get(_name("neighborhood_counts"))
    if neighborhood is None:
        return problems
    donors, islets = tables[_name("donors")], tables[_name("islets")]
    roster = dict(zip(donors["donor"].to_pylist(), donors["cells"].to_pylist()))
    counted = _sum_by(neighborhood, ["donor"], "cells")
    if counted != roster:
        problems.append(f"{_name('neighborhood_counts')}: its cells per donor are not the roster's")
    in_core = _sum_by(neighborhood.filter(pc.equal(neighborhood[cell_tables.REGION], cell_tables.CORE)),
                      ["donor"], "cells")
    listed = _sum_by(islets, ["donor"], "n_core")
    if {d: n for d, n in listed.items() if n} != in_core:
        problems.append(f"{_name('neighborhood_counts')}: its core cells per donor are not the "
                        "islet table's")
    objects = tables[_name("endocrine_objects")]
    whole = dict(zip(zip(objects["donor"].to_pylist(), objects["object_class"].to_pylist()),
                     objects["object_cells"].to_pylist()))
    if _sum_by(objects, ["donor", "object_class"], "cells") != whole:
        problems.append(f"{_name('endocrine_objects')}: an object class's cells by class do not "
                        "add up to its cells")
    means = tables[_name("islet_markers")]
    strangers = set(means["islet_id"].to_pylist()) - set(islets["islet_id"].to_pylist())
    if strangers:
        problems.append(f"{_name('islet_markers')}: {len(strangers)} islet(s) not in the islet table")
    if pc.sum(pc.greater(means["n_measured"], means["cells"])).as_py():
        problems.append(f"{_name('islet_markers')}: more measured cells than cells")
    return problems


def partition_problems(tables: dict[str, pa.Table], partitions: dict[str, dict]) -> list[str]:
    """The per-donor files of the per-cell table against the roster. ``partitions`` is
    partitioned table -> donor -> rows."""
    donors = tables[_name("donors")]
    roster = dict(zip(donors["donor"].to_pylist(), donors["cells"].to_pylist()))
    return cell_tables.partition_problems(PREFIX, roster, partitions)


def excluded_present(tables: dict[str, pa.Table],
                     excluded: Callable[[str, str], bool] | None = None) -> list[str]:
    """Donors in the tables whose data on this platform are centrally excluded."""
    excluded = excluded or excluded_on_platform
    donors = sorted({d for table in tables.values() for d in table["donor"].to_pylist()})
    return [d for d in donors if excluded(d, PLATFORM)]

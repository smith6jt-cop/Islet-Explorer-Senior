"""The per-cell part of a PhenoCycler release: one table per donor, and what is counted from it.

The release holds one file of admitted cells per donor (named by its roster) and one file of
the cells of its display embedding. This module reads them, one donor at a time, into:

  ``pc_cells``                one Parquet file per donor (a partition); rows are copied
  ``pc_cell_umap``            the release's display embedding, copied
  ``pc_neighborhood_counts``  counted: donor x islet region x distance bin x class
  ``pc_endocrine_objects``    counted: donor x endocrine-object class x class
  ``pc_islet_markers``        averaged: islet x region x marker, over that islet's own cells

A cell is carried only when the release marks it eligible for analysis; its key is the
release's own (the QuPath UUID), checked to be one canonical UUID per cell and unique within
its donor. Nothing is matched by position or by row order. A marker the donor has no
measurement of has no row; a cell without a value of a marker is in no mean.

The per-cell files are held to the release's own record of them: the descriptor names a
list of its cell files and that list's hash; the list names each file's hash.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pyarrow as pa
import pyarrow.csv as pacsv

from .built import BuiltTable
from .sources import ExportError, PinnedSource

KEY = "object_id"
ELIGIBLE = "qc_analysis_eligible"
SCALED_LAYER = "typing_scaled"
COORDINATES = "spatial"
EMBEDDING = "X_umap"
EMBEDDING_FILE = "pancreas_umap.h5ad"
EMBEDDING_STATUS = "umap_status"
DISTANCE = "signed_dist_islet_um"
MEMBERSHIPS = "islet_membership_count"
REGION, ISLET = "islet_region", "islet_id"
OBJECT_CLASS, OBJECT_ID = "endocrine_object_class", "endocrine_object_id"
PRIMARY, DETAIL, PROFILE = "primary", "detail", "macrophage_profile"
#: The release's spellings of the two regions that belong to one islet.
CORE, PERI = "core", "peri"
#: Where the descriptor records the list of its cell files: (block, file key, hash key).
CELL_FILE_RECORD = ("islet_inflammation_order", "cell_file_manifest", "cell_file_manifest_sha256")
RELEASE_ID_KEY = "release_id"

#: Distance from the nearest islet's border, in micrometres; negative is inside it. A cell
#: is in bin 0 below the first edge and in the last bin at or beyond the last edge.
DISTANCE_EDGES_UM = (0.0, 20.0, 40.0, 60.0, 100.0, 200.0, 400.0)

CELL_COLUMNS = (KEY, "donor", "x_um", "y_um", DISTANCE, PRIMARY, DETAIL, PROFILE, REGION,
                MEMBERSHIPS, ISLET, OBJECT_CLASS, OBJECT_ID)
UMAP_COLUMNS = (KEY, "donor", "disease", PRIMARY, DETAIL, PROFILE, EMBEDDING_STATUS,
                "umap_x", "umap_y")
NEIGHBORHOOD_COLUMNS = ("donor", "disease", REGION, "distance_bin", "distance_from_um",
                        "distance_to_um", PRIMARY, DETAIL, PROFILE, "cells")
OBJECTS_COLUMNS = ("donor", "disease", "object_class", "objects", "object_cells", PRIMARY,
                   "cells", "objects_with_class")
ISLET_MARKERS_COLUMNS = ("islet_id", "donor", "region", "marker", "cells", "n_measured",
                         "mean_scaled")

UNITS = {
    "cells": "admitted cell of one donor",
    "cell_umap": "cell of the release's display embedding",
    "neighborhood_counts": "donor x islet region x distance bin x class; cells are counted",
    "endocrine_objects": "donor x endocrine-object class x class; cells and objects are counted",
    "islet_markers": "islet x region x marker; a mean over that islet's own cells",
}
#: How a partition is written: the key never repeats, so it gets no dictionary; these
#: floating-point columns compress better byte-stream-split.
PLAIN_COLUMNS = (KEY,)
SPLIT_COLUMNS = ("y_um", DISTANCE)
#: Rows of the scaled layer read at a time.
CHUNK = 1 << 18
_CATEGORICAL = (PRIMARY, DETAIL, PROFILE, REGION, ISLET, OBJECT_CLASS, OBJECT_ID)
_DASHES = (8, 13, 18, 23)
_HEX_AT = [i for i in range(36) if i not in _DASHES]
_NIBBLE = np.full(256, 255, np.uint8)
for _value, _char in enumerate(b"0123456789abcdef"):
    _NIBBLE[_char] = _value


# ---------------------------------------------------------------------------------------------
# reading one file
# ---------------------------------------------------------------------------------------------

def _element(group, name: str, what: str):
    from anndata.io import read_elem

    if name not in group:
        raise ExportError(f"{what}: the release's cell file lacks `{name}`")
    return read_elem(group[name])


def _codes(values, name: str, what: str) -> tuple[list[str], np.ndarray]:
    """(categories, codes) of a categorical column; -1 is a missing value and stays one."""
    categories = getattr(values, "categories", None)
    if categories is None:
        raise ExportError(f"{what}: `{name}` is not a categorical column")
    return [str(c) for c in categories], np.asarray(values.codes).astype("int64")


def key_bytes(keys, what: str) -> np.ndarray:
    """The cell keys as 16 bytes each, after each was held to the canonical spelling of a
    UUID (lower case, hyphens in place), so the stored key reads back as the same text."""
    keys = np.asarray(keys, dtype=object)
    if keys.size and not all(isinstance(k, str) and len(k) == 36 for k in keys.tolist()):
        raise ExportError(f"{what}: a cell key is not a 36-character UUID")
    try:
        raw = np.asarray(keys.tolist(), dtype="S36")
    except UnicodeEncodeError as error:
        raise ExportError(f"{what}: a cell key is not a UUID") from error
    chars = raw.view(np.uint8).reshape(-1, 36)
    nibbles = _NIBBLE[chars[:, _HEX_AT]]
    if chars.size and (not (chars[:, _DASHES] == ord("-")).all() or int(nibbles.max()) > 15):
        raise ExportError(f"{what}: a cell key is not a canonical lower-case UUID")
    out = np.ascontiguousarray((nibbles[:, 0::2] << 4) | nibbles[:, 1::2])
    if np.unique(out.view(np.dtype((np.void, 16)))).size != len(out):
        raise ExportError(f"{what}: a cell key occurs twice")
    return out


def _key_array(keys: np.ndarray) -> pa.Array:
    storage = pa.FixedSizeBinaryArray.from_buffers(
        pa.binary(16), len(keys), [None, pa.py_buffer(keys.tobytes())])
    return pa.ExtensionArray.from_storage(pa.uuid(), storage)


def _dictionary(categories: list[str], codes: np.ndarray) -> pa.Array:
    width = pa.int8() if len(categories) < 127 else pa.int16() if len(categories) < 32767 else pa.int32()
    return pa.DictionaryArray.from_arrays(
        pa.array(codes, mask=codes < 0, type=width), pa.array(categories, pa.string()))


@dataclass
class DonorCells:
    """One donor's eligible cells, as read: the release's key and columns, nothing derived."""

    donor: str
    keys: np.ndarray                       # (n, 16) uint8
    xy: np.ndarray                         # (n, 2) float32, micrometres
    distance: np.ndarray                   # float32; NaN where the release holds none
    memberships: np.ndarray                # int
    columns: dict[str, tuple[list[str], np.ndarray]]
    kept: np.ndarray                       # which rows of the file are eligible

    def __len__(self) -> int:
        return len(self.keys)

    def table(self) -> pa.Table:
        donor = pa.DictionaryArray.from_arrays(
            pa.array(np.zeros(len(self), "int8")), pa.array([self.donor], pa.string()))
        values = {
            KEY: _key_array(self.keys), "donor": donor,
            "x_um": pa.array(self.xy[:, 0]), "y_um": pa.array(self.xy[:, 1]),
            DISTANCE: pa.array(self.distance, from_pandas=True),
            MEMBERSHIPS: pa.array(self.memberships.astype("int16")),
        }
        for name in _CATEGORICAL:
            values[name] = _dictionary(*self.columns[name])
        return pa.table({name: values[name] for name in CELL_COLUMNS})


def read_donor(path, donor: str, release_id: str) -> tuple[DonorCells, "object"]:
    """One donor's cell file -> (its eligible cells, the open file). The caller closes it."""
    import h5py

    what = f"cell file of donor {donor}"
    handle = h5py.File(path, "r")
    try:
        declared = _element(handle["uns"], RELEASE_ID_KEY, what)
        if str(declared) != release_id:
            raise ExportError(f"{what}: it declares release {declared!r}, not the pinned one")
        obs = handle["obs"]
        if obs.attrs.get("_index") != KEY:
            raise ExportError(f"{what}: its cells are not keyed by `{KEY}`")
        eligible = np.asarray(_element(obs, ELIGIBLE, what))
        if eligible.dtype != bool:
            raise ExportError(f"{what}: `{ELIGIBLE}` is not true or false for every cell")
        donors, donor_codes = _codes(_element(obs, "donor", what), "donor", what)
        if donors != [donor] or (donor_codes != 0).any():
            raise ExportError(f"{what}: it holds cells of {donors}, not of that donor alone")
        keys = np.asarray(_element(obs, KEY, what), dtype=object)[eligible]
        xy = np.asarray(handle["obsm"][COORDINATES][()])
        if xy.dtype != np.float32 or xy.shape != (len(eligible), 2):
            raise ExportError(f"{what}: `{COORDINATES}` is not two 32-bit coordinates per cell")
        if not np.isfinite(xy).all():
            raise ExportError(f"{what}: a cell has no position")
        columns = {}
        for name in _CATEGORICAL:
            categories, codes = _codes(_element(obs, name, what), name, what)
            columns[name] = (categories, codes[eligible])
        cells = DonorCells(
            donor=donor, keys=key_bytes(keys, what), xy=xy[eligible],
            distance=np.asarray(_element(obs, DISTANCE, what), dtype="float64")[eligible].astype("float32"),
            memberships=np.asarray(_element(obs, MEMBERSHIPS, what))[eligible].astype("int64"),
            columns=columns, kept=eligible)
    except BaseException:
        handle.close()
        raise
    return cells, handle


# ---------------------------------------------------------------------------------------------
# what is counted from one donor
# ---------------------------------------------------------------------------------------------

def _label(categories: list[str], code: int):
    return None if code < 0 else categories[code]


def distance_bins(distance: np.ndarray) -> np.ndarray:
    """Bin index per cell; -1 where the release holds no distance."""
    bins = np.digitize(distance, DISTANCE_EDGES_UM).astype("int64")
    bins[~np.isfinite(distance)] = -1
    return bins


def neighborhood_rows(cells: DonorCells, disease: str) -> list[dict]:
    names = (REGION, PRIMARY, DETAIL, PROFILE)
    codes = [distance_bins(cells.distance)] + [cells.columns[n][1] for n in names]
    sizes = [len(DISTANCE_EDGES_UM) + 2] + [len(cells.columns[n][0]) + 1 for n in names]
    key = np.zeros(len(cells), "int64")
    for code, size in zip(codes, sizes):
        key = key * size + (code + 1)
    found, counts = np.unique(key, return_counts=True)
    rows = []
    for value, count in zip(found.tolist(), counts.tolist()):
        parts = []
        for size in reversed(sizes):
            parts.append(value % size - 1)
            value //= size
        index, region, primary, detail, profile = reversed(parts)
        rows.append({
            "donor": cells.donor, "disease": disease,
            REGION: _label(cells.columns[REGION][0], region),
            "distance_bin": None if index < 0 else index,
            "distance_from_um": None if index <= 0 else DISTANCE_EDGES_UM[index - 1],
            "distance_to_um": None if index < 0 or index >= len(DISTANCE_EDGES_UM)
            else DISTANCE_EDGES_UM[index],
            PRIMARY: _label(cells.columns[PRIMARY][0], primary),
            DETAIL: _label(cells.columns[DETAIL][0], detail),
            PROFILE: _label(cells.columns[PROFILE][0], profile),
            "cells": count})
    return rows


def object_rows(cells: DonorCells, disease: str) -> tuple[list[dict], list[str]]:
    classes, class_codes = cells.columns[OBJECT_CLASS]
    _, object_codes = cells.columns[OBJECT_ID]
    primaries, primary_codes = cells.columns[PRIMARY]
    problems = []
    if ((class_codes >= 0) != (object_codes >= 0)).any():
        problems.append(f"donor {cells.donor}: a cell has an endocrine-object class without "
                        "an object, or an object without a class")
    rows = []
    for index, name in enumerate(classes):
        inside = class_codes == index
        if not inside.any():
            continue
        objects = int(np.unique(object_codes[inside]).size)
        for code in np.unique(primary_codes[inside]).tolist():
            mine = inside & (primary_codes == code)
            rows.append({
                "donor": cells.donor, "disease": disease, "object_class": name,
                "objects": objects, "object_cells": int(inside.sum()),
                PRIMARY: _label(primaries, code), "cells": int(mine.sum()),
                "objects_with_class": int(np.unique(object_codes[mine]).size)})
    return rows, problems


def marker_names(handle, what: str) -> tuple[list[str], np.ndarray]:
    """(marker names, which of them the donor has a measurement of)."""
    var = handle["var"]
    names = [str(v) for v in np.asarray(_element(var, var.attrs.get("_index", "marker"), what),
                                        dtype=object)]
    available = np.asarray(_element(var, "available", what))
    if available.dtype != bool or len(available) != len(names) or len(set(names)) != len(names):
        raise ExportError(f"{what}: its marker list is not one name and one availability each")
    return names, available


def marker_sums(cells: DonorCells, handle, what: str):
    """One pass over the scaled layer: per islet and region, and per class, the sum and the
    count of the values the release holds. A value it does not hold is in neither."""
    layer = handle["layers"][SCALED_LAYER] if SCALED_LAYER in handle.get("layers", {}) else None
    names, available = marker_names(handle, what)
    if layer is None or layer.shape != (len(cells.kept), len(names)):
        raise ExportError(f"{what}: no `{SCALED_LAYER}` layer of one value per cell and marker")
    islets, islet_codes = cells.columns[ISLET]
    regions, region_codes = cells.columns[REGION]
    primaries, primary_codes = cells.columns[PRIMARY]
    shape = (2, max(len(islets), 1), len(names))
    total, measured = np.zeros(shape), np.zeros(shape, "int64")
    members = np.zeros(shape[:2], "int64")
    by_class = np.zeros((len(primaries), len(names))), np.zeros((len(primaries), len(names)), "int64")
    part = np.full(len(cells), -1)
    for index, name in enumerate((CORE, PERI)):
        if name in regions:
            part[(region_codes == regions.index(name)) & (islet_codes >= 0)] = index
    np.add.at(members, (part[part >= 0], islet_codes[part >= 0]), 1)
    kept_rows = np.flatnonzero(cells.kept)
    for start in range(0, len(cells.kept), CHUNK):
        stop = min(start + CHUNK, len(cells.kept))
        low, high = np.searchsorted(kept_rows, (start, stop))
        if low == high:
            continue
        block = np.asarray(layer[start:stop])[kept_rows[low:high] - start].astype("float64")
        held = np.isfinite(block)
        block[~held] = 0.0
        for code in np.unique(primary_codes[low:high]).tolist():
            rows = primary_codes[low:high] == code
            by_class[0][code] += block[rows].sum(axis=0)
            by_class[1][code] += held[rows].sum(axis=0)
        mine = np.flatnonzero(part[low:high] >= 0)
        if mine.size:
            where = (part[low:high][mine], islet_codes[low:high][mine])
            np.add.at(total, where, block[mine])
            np.add.at(measured, where, held[mine])
    return names, available, (total, measured, members), by_class


def islet_marker_rows(cells: DonorCells, names, available, sums) -> list[dict]:
    total, measured, members = sums
    islets = cells.columns[ISLET][0]
    rows = []
    for index, region in enumerate((CORE, PERI)):
        for code in np.flatnonzero(members[index]).tolist():
            for column in np.flatnonzero(available).tolist():
                count = int(measured[index, code, column])
                rows.append({
                    "islet_id": islets[code], "donor": cells.donor, "region": region,
                    "marker": names[column], "cells": int(members[index, code]),
                    "n_measured": count,
                    "mean_scaled": total[index, code, column] / count if count else None})
    return rows


def class_marker_problems(cells: DonorCells, names, available, by_class, recorded) -> list[str]:
    """The release's own class-by-marker means, recomputed from this donor's cells. A
    difference means the layer read here is not the one the release summarised."""
    if recorded is None:
        return []
    primaries = cells.columns[PRIMARY][0]
    column = {name: index for index, name in enumerate(names)}
    problems = []
    for label, marker, count, mean in recorded:
        if label not in primaries or marker not in column or not available[column[marker]]:
            problems.append(f"donor {cells.donor}: the release summarises {label} x {marker}, "
                            "which its cell file does not hold")
            continue
        found = int(by_class[1][primaries.index(label), column[marker]])
        value = by_class[0][primaries.index(label), column[marker]] / found if found else None
        if found != count or (count and abs(value - mean) > 1e-6 * max(1.0, abs(mean))):
            problems.append(
                f"donor {cells.donor}: {label} x {marker}: the release records {count:,} "
                f"measured cells and a mean of {mean:.6g}; its cell file gives {found:,} and "
                f"{'none' if value is None else format(value, '.6g')}")
        if len(problems) > 5:
            break
    return problems


def islet_problems(cells: DonorCells, islet_rows) -> list[str]:
    """(islet id, core cells, peri memberships) of the islet table, held to the cells."""
    if islet_rows is None:
        return []
    islets, islet_codes = cells.columns[ISLET]
    regions, region_codes = cells.columns[REGION]
    core = region_codes == regions.index(CORE) if CORE in regions else np.zeros(len(cells), bool)
    counted = np.bincount(islet_codes[core & (islet_codes >= 0)], minlength=len(islets))
    mine = dict(zip(islets, counted.tolist()))
    problems = []
    different = [i for i, n_core, _ in islet_rows if mine.get(i, 0) != n_core]
    if different or (core & (islet_codes < 0)).any():
        problems.append(f"donor {cells.donor}: {len(different)} islet(s) whose core cells in "
                        "the cell file are not the islet table's n_core")
    stray = sorted(set(i for i, n in mine.items() if n) - {i for i, _, _ in islet_rows})
    if stray:
        problems.append(f"donor {cells.donor}: {len(stray)} islet(s) in the cell file that "
                        "the islet table does not list")
    memberships = int(cells.memberships[~core].sum())
    recorded = sum(n_peri for _, _, n_peri in islet_rows)
    if memberships != recorded:
        problems.append(f"donor {cells.donor}: peri-islet memberships: the islet table "
                        f"records {recorded:,}, the cell file holds {memberships:,}")
    return problems


# ---------------------------------------------------------------------------------------------
# the embedding
# ---------------------------------------------------------------------------------------------

def umap_table(path, release_id: str, removed: list[str]) -> tuple[pa.Table, dict[str, np.ndarray]]:
    """The release's display embedding -> (its table, the keys of its cells by donor)."""
    import h5py

    what = "the release's display embedding"
    with h5py.File(path, "r") as handle:
        if str(_element(handle["uns"], RELEASE_ID_KEY, what)) != release_id:
            raise ExportError(f"{what}: it declares another release than the pinned one")
        obs = handle["obs"]
        if obs.attrs.get("_index") != KEY:
            raise ExportError(f"{what}: its cells are not keyed by `{KEY}`")
        keep = np.asarray(_element(obs, ELIGIBLE, what)).astype(bool)
        donors, donor_codes = _codes(_element(obs, "donor", what), "donor", what)
        keep &= ~np.isin(np.asarray(donors + [None], dtype=object)[donor_codes], removed)
        keys = key_bytes(np.asarray(_element(obs, KEY, what), dtype=object)[keep], what)
        position = np.asarray(handle["obsm"][EMBEDDING][()], dtype="float32")[keep]
        values = {KEY: _key_array(keys)}
        for name in ("donor", "disease", PRIMARY, DETAIL, PROFILE, EMBEDDING_STATUS):
            categories, codes = _codes(_element(obs, name, what), name, what)
            values[name] = pa.array(
                np.asarray(categories + [None], dtype=object)[codes[keep]].tolist(), pa.string())
        placed = np.isfinite(position).all(axis=1)
        for index, name in enumerate(("umap_x", "umap_y")):
            values[name] = pa.array(position[:, index], mask=~placed)
    table = pa.table({name: values[name] for name in UMAP_COLUMNS})
    by_donor = {}
    owner = np.asarray(table["donor"].to_pylist(), dtype=object)
    for donor in sorted(set(owner.tolist())):
        by_donor[donor] = keys[owner == donor]
    return table, by_donor


def _missing_keys(sample: np.ndarray, cells: DonorCells) -> int:
    void = np.dtype((np.void, 16))
    return int((~np.isin(sample.view(void), cells.keys.view(void))).sum())


# ---------------------------------------------------------------------------------------------
# the whole release
# ---------------------------------------------------------------------------------------------

def cell_files(source: PinnedSource, descriptor: dict, manifest_csv: str,
               donors: list[str]) -> dict[str, str]:
    """donor -> its cell file, after every cell file (and the embedding's) was held to the
    hash the release records for it."""
    block, file_key, hash_key = CELL_FILE_RECORD
    record = descriptor.get(block) or {}
    listing, pinned = record.get(file_key), record.get(hash_key)
    if not isinstance(listing, str) or not isinstance(pinned, str):
        raise ExportError(f"the descriptor does not record a list of its cell files ({block})")
    if source.sha256(listing) != pinned:
        raise ExportError(f"{listing}: not the list of cell files the descriptor pins")
    listed = pacsv.read_csv(source.path(listing), convert_options=pacsv.ConvertOptions(
        column_types={"file": pa.string(), "sha256": pa.string()}, include_columns=["file", "sha256"]))
    expected = dict(zip(listed["file"].to_pylist(), listed["sha256"].to_pylist()))
    roster = pacsv.read_csv(source.path(manifest_csv), convert_options=pacsv.ConvertOptions(
        column_types={"donor": pa.string(), "path": pa.string()}, include_columns=["donor", "path"]))
    paths = dict(zip(roster["donor"].to_pylist(), roster["path"].to_pylist()))
    for name in [paths[d] for d in donors] + [EMBEDDING_FILE]:
        if name not in expected:
            raise ExportError(f"{listing}: does not list {name}")
        if source.sha256(name) != expected[name]:
            raise ExportError(f"{name}: not the file the release's list of cell files records")
    return {donor: paths[donor] for donor in donors}


@dataclass
class CellTables:
    tables: dict[str, BuiltTable] = field(default_factory=dict)
    problems: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


def _typed(rows: list[dict], columns, kinds: dict) -> pa.Table:
    return pa.table({name: pa.array([row[name] for row in rows], kinds[name]) for name in columns})


_STRING, _COUNT = pa.string(), pa.int64()
_NEIGHBORHOOD_TYPES = {"donor": _STRING, "disease": _STRING, REGION: _STRING,
                       "distance_bin": pa.int8(), "distance_from_um": pa.float64(),
                       "distance_to_um": pa.float64(), PRIMARY: _STRING, DETAIL: _STRING,
                       PROFILE: _STRING, "cells": _COUNT}
_OBJECTS_TYPES = {"donor": _STRING, "disease": _STRING, "object_class": _STRING,
                  "objects": _COUNT, "object_cells": _COUNT, PRIMARY: _STRING, "cells": _COUNT,
                  "objects_with_class": _COUNT}
_ISLET_MARKERS_TYPES = {"islet_id": _STRING, "donor": _STRING, "region": _STRING,
                        "marker": _STRING, "cells": _COUNT, "n_measured": _COUNT,
                        "mean_scaled": pa.float64()}


def build(source: PinnedSource, descriptor: dict, prefix: str, manifest_csv: str,
          donors: dict[str, tuple[str, int]], removed: list[str], *,
          class_means: dict[str, list] | None = None,
          islets: dict[str, list] | None = None) -> CellTables:
    """Read every donor's cells once. ``donors`` is donor -> (disease, cells the roster
    records); ``class_means`` and ``islets`` are the release's own summaries, by donor, that
    the cells are held to."""
    out = CellTables()
    release_id = source.spec.release_id
    files = cell_files(source, descriptor, manifest_csv, list(donors))
    umap, sampled = umap_table(source.path(EMBEDDING_FILE), release_id, removed)
    strangers = sorted(set(sampled) - set(donors))
    if strangers:
        out.problems.append(f"the display embedding holds donor(s) not on the roster: {strangers}")
    neighborhood, objects, islet_markers = [], [], []
    for donor, (disease, recorded) in donors.items():
        what = f"cell file of donor {donor}"
        cells, handle = read_donor(source.path(files[donor]), donor, release_id)
        try:
            if len(cells) != recorded:
                out.problems.append(f"donor {donor}: the roster records {recorded:,} cells, "
                                    f"its cell file holds {len(cells):,} eligible ones")
            lost = _missing_keys(sampled[donor], cells) if donor in sampled else 0
            if lost:
                out.problems.append(f"donor {donor}: {lost:,} cell(s) of the display embedding "
                                    "are not among its cells, by key")
            neighborhood += neighborhood_rows(cells, disease)
            rows, problems = object_rows(cells, disease)
            objects += rows
            out.problems += problems
            names, available, sums, by_class = marker_sums(cells, handle, what)
            islet_markers += islet_marker_rows(cells, names, available, sums)
            out.problems += class_marker_problems(
                cells, names, available, by_class, (class_means or {}).get(donor))
            out.problems += islet_problems(cells, (islets or {}).get(donor))
        finally:
            handle.close()
        out.tables[f"{prefix}_cells.{len(out.tables):04d}"] = BuiltTable(
            None, UNITS["cells"], files[donor], rows=len(cells), columns=list(CELL_COLUMNS),
            partition_of=f"{prefix}_cells", partition=donor,
            load=_loader(source, files[donor], donor, release_id))
        del cells
    # What the counted tables are counted from: the release's list of its cell files, whose
    # hash the descriptor pins and which names the hash of every one of them.
    cell_source = descriptor[CELL_FILE_RECORD[0]][CELL_FILE_RECORD[1]]
    out.tables[f"{prefix}_cell_umap"] = BuiltTable(umap, UNITS["cell_umap"], EMBEDDING_FILE)
    out.tables[f"{prefix}_neighborhood_counts"] = BuiltTable(
        _typed(neighborhood, NEIGHBORHOOD_COLUMNS, _NEIGHBORHOOD_TYPES),
        UNITS["neighborhood_counts"], cell_source)
    out.tables[f"{prefix}_endocrine_objects"] = BuiltTable(
        _typed(objects, OBJECTS_COLUMNS, _OBJECTS_TYPES), UNITS["endocrine_objects"], cell_source)
    out.tables[f"{prefix}_islet_markers"] = BuiltTable(
        _typed(islet_markers, ISLET_MARKERS_COLUMNS, _ISLET_MARKERS_TYPES),
        UNITS["islet_markers"], cell_source)
    return out


def _loader(source: PinnedSource, name: str, donor: str, release_id: str):
    def load() -> pa.Table:
        cells, handle = read_donor(source.path(name), donor, release_id)
        handle.close()
        return cells.table()
    return load


def partition_problems(prefix: str, donors: dict[str, int], partitions: dict[str, dict]) -> list[str]:
    """The partitions of the per-cell table against the roster: one per donor, with the
    roster's cells. ``partitions`` is partitioned table -> partition -> rows."""
    found = partitions.get(f"{prefix}_cells", {})
    problems = []
    if sorted(found) != sorted(donors):
        problems.append(f"{prefix}_cells: its partitions are not one per donor of the roster")
    for donor in sorted(set(found) & set(donors)):
        if found[donor] != donors[donor]:
            problems.append(f"{prefix}_cells: donor {donor}: {found[donor]:,} rows, the roster "
                            f"records {donors[donor]:,} cells")
    return problems


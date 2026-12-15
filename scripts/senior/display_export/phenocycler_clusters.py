"""The spatial-cluster summary of one PhenoCycler evaluation: scan x cluster group x setting.

The evaluation clustered the cells of each scan, one recorded compartment at a time, at
several settings, and wrote one summary row per scan, cluster group and setting. Those rows
are copied; nothing is re-aggregated and no cell, image or result-folder path is exported.
What is added to a row: the donor's disease status (the evaluation records none) and the
compartment its group belongs to, which is the group's own name up to ``__`` -- the
evaluation names the group of a lymph node annotation after the annotation.

The receipt is the pin. It does not bind the summary table by hash, so the table is given
with ``--record <key>.summary=<file>,<sha256>`` and pinned by its own hash; it is also held
to the receipt, scan by scan. A cluster number is a label local to one scan, one group and
one setting: none is exported, only how many there are.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from typing import Callable

import pyarrow as pa

from . import evaluation
from .built import Built, BuiltTable
from .donors import read_statuses
from .sources import ExportError, Extras, PinnedSource, excluded_on_platform

MODALITY = "PhenoCycler"
PLATFORM = "phenocycler"          # the spelling multiplex5000.cohort.excluded_on takes
KIND, STATUS = evaluation.KIND, evaluation.STATUS
DESCRIPTOR = "controller_receipt.json"
SUMMARY = "group_summary.csv"
#: record name (``--record <key>.<name>``) -> the file it pins.
RECORDS = {"summary": SUMMARY}
#: The evaluation's own text; a status note is a passage of one of these.
STATEMENTS = ("producer_snapshot/README.md", "REPORT.md")

TABLE = "pc_spatial_clusters"
LABEL_SET = "pc_cluster_compartment"
UNIT = "scan x cluster group x setting"
GROUP_SEPARATOR = "__"            # the evaluation's own: <compartment>__<annotation id>

_S, _I, _F = pa.string(), pa.int64(), pa.float64()
SCHEMA = pa.schema([
    ("unit_id", _S), ("donor", _S), ("disease", _S), ("group", _S), ("compartment", _S),
    ("marker_count", _I), ("lambda_value", _F), ("cells", _I), ("n_clusters", _I),
    ("pca_components", _I), ("pca_variance_explained", _F),
    ("spatial_same_cluster_fraction", _F)])
#: summary column -> how it is read. ``result_directory`` is a path and is never read.
SUMMARY_COLUMNS = {
    "unit_id": str, "donor_id": str, "group": str, "marker_count": int, "lambda_value": float,
    "cells": int, "n_clusters": int, "pca_components": int, "pca_variance_explained": float,
    "spatial_same_cluster_fraction": float}

TOTALS = ("donors", "scans", "clustered_cells")
TOTAL_WORDS = {"donors": "donors", "scans": "scans", "clustered_cells": "cells clustered"}


# ---------------------------------------------------------------------------------------------
# the evaluation
# ---------------------------------------------------------------------------------------------

def check_pin(source: PinnedSource, extras: Extras | None = None) -> dict:
    """The receipt, after the pin, the summary's own pin and the receipt's own state were
    checked: the run is complete, every scan of it is, and none failed."""
    receipt = evaluation.pinned_receipt(source, DESCRIPTOR)
    evaluation.adopt(source, extras or Extras(), RECORDS)
    units = receipt.get("units")
    if receipt.get("status") != "complete" or receipt.get("failures") or not isinstance(units, dict):
        raise ExportError(f"source {source.spec.key}: the receipt's status is "
                          f"{receipt.get('status')!r} with {len(receipt.get('failures') or [])} "
                          "failure(s), not a complete run")
    if receipt.get("total_scans") != len(units) or not units:
        raise ExportError(f"source {source.spec.key}: the receipt counts "
                          f"{receipt.get('total_scans')} scans and lists {len(units)}")
    for unit_id, unit in units.items():
        counts = unit.get("clustering_status_counts") or {}
        if unit.get("status") != "complete" or not isinstance(counts.get("clustered"), int) \
                or not unit.get("donor_id"):
            raise ExportError(f"source {source.spec.key}: the receipt does not record scan "
                              f"{unit_id} as complete with its clustered cells and its donor")
        evaluation.inside(source, unit.get("completion", ""), f"the completion of {unit_id}")
    return receipt


def release_records(receipt: dict) -> dict[str, int]:
    """The evaluation's own totals, from its receipt."""
    units = receipt["units"].values()
    return {"donors": len({str(unit["donor_id"]) for unit in units}),
            "scans": receipt["total_scans"],
            "clustered_cells": sum(unit["clustering_status_counts"]["clustered"] for unit in units)}


def read_records(source: PinnedSource, extras: Extras | None = None) -> dict[str, int]:
    return release_records(source.json(DESCRIPTOR))


def read_summary(source: PinnedSource) -> list[dict]:
    """The summary's rows, in its order. An id is read as the text it is."""
    with open(source.path(SUMMARY), newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    missing = [c for c in SUMMARY_COLUMNS if not rows or c not in rows[0]]
    if missing:
        raise ExportError(f"{SUMMARY}: lacks the column(s) {missing}")
    out = []
    for row in rows:
        read = {}
        for column, kind in SUMMARY_COLUMNS.items():
            try:
                read[column] = kind(row[column])
            except (TypeError, ValueError) as error:
                raise ExportError(f"{SUMMARY}: `{column}` is not a {kind.__name__}: "
                                  f"{row[column]!r}") from error
        if not read["unit_id"] or not read["donor_id"] or not read["group"]:
            raise ExportError(f"{SUMMARY}: a row lacks its scan, its donor or its group")
        out.append(read)
    return out


def held_to_receipt(rows: list[dict], receipt: dict) -> list[str]:
    """The summary against the receipt it comes with, scan by scan; each string is one
    disagreement."""
    problems: list[str] = []
    units = receipt["units"]
    cells: dict[str, dict[float, int]] = defaultdict(lambda: defaultdict(int))
    for row in rows:
        unit = units.get(row["unit_id"])
        if unit is None:
            problems.append(f"{SUMMARY}: scan {row['unit_id']} is not in the receipt")
        elif str(unit["donor_id"]) != row["donor_id"]:
            problems.append(f"{SUMMARY}: scan {row['unit_id']} has another donor than the receipt's")
        cells[row["unit_id"]][row["lambda_value"]] += row["cells"]
    for unit_id in sorted(set(units) - set(cells)):
        problems.append(f"{SUMMARY}: no row for scan {unit_id} of the receipt")
    for unit_id, by_setting in sorted(cells.items()):
        if unit_id not in units:
            continue
        recorded = units[unit_id]["clustering_status_counts"]["clustered"]
        if set(by_setting.values()) != {recorded}:
            problems.append(f"{SUMMARY}: scan {unit_id}: its groups' cells do not add up to the "
                            f"{recorded:,} cells the receipt records as clustered")
    return list(dict.fromkeys(problems))


# ---------------------------------------------------------------------------------------------
# the table
# ---------------------------------------------------------------------------------------------

def build_table(rows: list[dict], disease: dict[str, str]) -> pa.Table:
    return pa.Table.from_pylist([{
        "unit_id": row["unit_id"], "donor": row["donor_id"], "disease": disease.get(row["donor_id"]),
        "group": row["group"], "compartment": row["group"].split(GROUP_SEPARATOR, 1)[0],
        **{column: row[column] for column in SCHEMA.names
           if column in SUMMARY_COLUMNS and column not in ("unit_id", "group")},
    } for row in rows], schema=SCHEMA)


def build(source: PinnedSource, extras: Extras | None = None,
          excluded: Callable[[str, str], bool] | None = None) -> Built:
    """Read one pinned evaluation into the contract's table. Writes nothing."""
    extras, excluded = extras or Extras(), excluded or excluded_on_platform
    receipt = check_pin(source, extras)
    every = read_summary(source)
    problems = held_to_receipt(every, receipt)
    removed = sorted({row["donor_id"] for row in every if excluded(row["donor_id"], PLATFORM)})
    rows = [row for row in every if row["donor_id"] not in removed]
    donors = sorted({row["donor_id"] for row in rows})
    disease, inputs, watched = read_statuses(extras, donors, source.spec.key)
    table = build_table(rows, disease)
    settings = sorted({row["lambda_value"] for row in rows})
    notes = [f"{len(every)} rows of {SUMMARY}; {len(rows)} exported: "
             f"{len({(r['unit_id'], r['group']) for r in rows})} cluster groups of "
             f"{len({r['unit_id'] for r in rows})} scans at {len(settings)} settings",
             f"status: {STATUS} (an evaluation, not a typing release)"]
    missing = sorted(set(donors) - set(disease))
    if missing:
        notes.append("no recorded disease status: " + ", ".join(missing))
    return Built(
        receipt, release_records(receipt), {TABLE: BuiltTable(table, UNIT, SUMMARY)},
        label_sets({TABLE: table}), removed,
        inputs={"records": evaluation.records_block(source, RECORDS), **inputs},
        notes=notes, watched=watched, problems=problems)


def quoted_from(source: PinnedSource, note: str) -> dict:
    return evaluation.quoted_from(source, STATEMENTS, note)


# ---------------------------------------------------------------------------------------------
# what a written dataset is held to
# ---------------------------------------------------------------------------------------------

def label_sets(tables: dict[str, pa.Table]) -> dict[str, list[str]]:
    return {LABEL_SET: sorted(set(tables[TABLE]["compartment"].to_pylist()))}


def _groups(table: pa.Table) -> dict[tuple, dict[float, dict]]:
    groups: dict[tuple, dict[float, dict]] = defaultdict(dict)
    for row in table.to_pylist():
        groups[(row["unit_id"], row["group"])][row["lambda_value"]] = row
    return groups


def totals(tables: dict[str, pa.Table]) -> dict[str, int]:
    """The totals of the exported table, computed only to be compared with the evaluation's
    own records. A group's cells are the same at every setting and are counted once."""
    table = tables[TABLE]
    return {"donors": len(set(table["donor"].to_pylist())),
            "scans": len(set(table["unit_id"].to_pylist())),
            "clustered_cells": sum(min(row["cells"] for row in by_setting.values())
                                   for by_setting in _groups(table).values())}


def consistency(tables: dict[str, pa.Table]) -> list[str]:
    """What the table must agree on with itself; each string is one disagreement."""
    problems: list[str] = []
    table = tables[TABLE]
    groups = _groups(table)
    settings = {tuple(sorted(by_setting)) for by_setting in groups.values()}
    if sum(len(by_setting) for by_setting in groups.values()) != table.num_rows:
        problems.append(f"{TABLE}: a scan, group and setting occur twice")
    if len(settings) > 1:
        problems.append(f"{TABLE}: its groups were not all clustered at the same settings")
    donor_of: dict[str, set] = defaultdict(set)
    for (unit_id, group), by_setting in sorted(groups.items()):
        rows = list(by_setting.values())
        donor_of[unit_id] |= {row["donor"] for row in rows}
        if len({row["cells"] for row in rows}) != 1:
            problems.append(f"{TABLE}: {unit_id} {group}: its cells differ between settings")
        for row in rows:
            if row["compartment"] != group.split(GROUP_SEPARATOR, 1)[0]:
                problems.append(f"{TABLE}: {unit_id} {group}: its compartment is not its group's")
            if row["cells"] < 1 or not 1 <= row["n_clusters"] <= row["cells"]:
                problems.append(f"{TABLE}: {unit_id} {group}: a count of cells or clusters "
                                "that cannot be")
            for column in ("pca_variance_explained", "spatial_same_cluster_fraction"):
                if row[column] is None or not 0 <= row[column] <= 1:
                    problems.append(f"{TABLE}: {unit_id} {group}: `{column}` is not a proportion")
    if any(len(found) != 1 for found in donor_of.values()):
        problems.append(f"{TABLE}: a scan carries two donors")
    return list(dict.fromkeys(problems))


def excluded_present(tables: dict[str, pa.Table],
                     excluded: Callable[[str, str], bool] | None = None) -> list[str]:
    """Donors in the table whose data on this platform are centrally excluded."""
    excluded = excluded or excluded_on_platform
    return [d for d in sorted(set(tables[TABLE]["donor"].to_pylist())) if excluded(d, PLATFORM)]

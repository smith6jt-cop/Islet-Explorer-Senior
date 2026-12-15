"""The spatial-cluster summary of one Xenium evaluation: region x setting.

The evaluation clustered each native Xenium region by itself, at several settings, and wrote
one receipt per region. Its own final receipt binds its execution inventory by hash; the
inventory names, for every region, the receipt the evaluation selected and that receipt's
hash. Those three levels are read and held to each other, and one row is written per region
and setting from the region's own receipt. Nothing is re-aggregated; no cell, image or
result-folder path is exported; the evaluation reads no cell typing and neither does this.

The final receipt is the pin. It is kept outside the folder of results, so it is given with
``--record <key>.receipt=<file>,<sha256>``; the inventory and the evaluation's own text are
read from beside it. A cluster number is a label local to one region and one setting: none
is exported, only how many there are.
"""
from __future__ import annotations

from typing import Callable

import pyarrow as pa

from . import evaluation
from .built import Built, BuiltTable
from .donors import read_statuses
from .sources import ExportError, Extras, PinnedSource, core_package, excluded_on_platform

core_package()
from multiplex5000.integration.tissues import LYMPH_NODE, PANCREAS  # noqa: E402

MODALITY = "Xenium"
PLATFORM = "xenium"               # the spelling multiplex5000.cohort.excluded_on takes
KIND, STATUS = evaluation.KIND, evaluation.STATUS
DESCRIPTOR = "final_receipt.json"
INVENTORY = "execution_inventory.json"
#: record name (``--record <key>.<name>``) -> the file it pins.
RECORDS = {"receipt": DESCRIPTOR}
#: The evaluation's own text, kept beside its receipt; a status note is a passage of it.
STATEMENTS = ("README.md",)
BESIDE = (INVENTORY, *STATEMENTS)

TABLE = "xe_spatial_clusters"
LABEL_SET = "xe_cluster_tissue"
UNIT = "region x setting"
#: total -> the tissue (as the evaluation spells it) whose regions it counts.
TISSUE_TOTALS = {"pancreas_regions": PANCREAS, "lymph_node_regions": LYMPH_NODE}
#: total -> where the final receipt records it.
RECEIPT_TOTALS = {"regions": ("native_units",), "pancreas_regions": ("pancreas_regions",),
                  "lymph_node_regions": ("pln_regions",), "cells": ("totals", "native_cells"),
                  "clustered_cells": ("totals", "eligible_cells")}
SETTING_SUMS = "sum_of_unit_local_cluster_counts"

_S, _I, _F = pa.string(), pa.int64(), pa.float64()
SCHEMA = pa.schema([
    ("unit_id", _S), ("acquisition_id", _S), ("donor", _S), ("disease", _S), ("tissue", _S),
    ("genes_used", _I), ("lambda_value", _F), ("native_cells", _I), ("cells", _I),
    ("n_clusters", _I), ("pca_components", _I), ("pca_variance_explained", _F)])

TOTALS = ("donors", "regions", "pancreas_regions", "lymph_node_regions", "cells",
          "clustered_cells")
TOTAL_WORDS = {
    "donors": "donors", "regions": "regions", "pancreas_regions": "pancreas regions",
    "lymph_node_regions": "lymph node regions", "cells": "cells",
    "clustered_cells": "cells clustered"}


# ---------------------------------------------------------------------------------------------
# the evaluation
# ---------------------------------------------------------------------------------------------

def _dig(document: dict, keys: tuple[str, ...]):
    for key in keys:
        document = document.get(key) if isinstance(document, dict) else None
    return document


def check_pin(source: PinnedSource, extras: Extras | None = None) -> dict:
    """The final receipt, after the pin and the receipt's own state were checked, with the
    inventory beside it held to the hash the receipt gives."""
    evaluation.adopt(source, extras or Extras(), RECORDS)
    for name in BESIDE:
        source.outside[name] = source.outside[DESCRIPTOR].parent / name
    receipt = evaluation.pinned_receipt(source, DESCRIPTOR)
    if receipt.get("complete") is not True:
        raise ExportError(f"source {source.spec.key}: its final receipt does not record a "
                          "complete run")
    recorded = _dig(receipt, ("evidence", INVENTORY, "sha256"))
    if source.sha256(INVENTORY) != recorded:
        raise ExportError(f"source {source.spec.key}: {INVENTORY} does not have the hash the "
                          "final receipt records for it; nothing was written.")
    return receipt


def read_inventory(source: PinnedSource, receipt: dict) -> list[dict]:
    """The regions the evaluation lists, each complete and naming its selected receipt."""
    units = source.json(INVENTORY).get("units")
    if not isinstance(units, list) or len(units) != receipt.get("native_units"):
        raise ExportError(f"source {source.spec.key}: {INVENTORY} does not list the "
                          f"{receipt.get('native_units')} regions the final receipt counts")
    ids = [str(unit.get("unit_id")) for unit in units]
    if len(set(ids)) != len(ids):
        raise ExportError(f"{INVENTORY}: a region is listed twice")
    for unit in units:
        if unit.get("status") != "complete" or not _dig(unit, ("processing_receipt", "sha256")):
            raise ExportError(f"{INVENTORY}: region {unit.get('unit_id')} is not recorded as "
                              "complete with its receipt")
    return units


def release_records(receipt: dict, units: list[dict]) -> dict[str, int]:
    """The evaluation's own totals: the final receipt's, and its inventory's donors."""
    records = {"donors": len({str(unit["donor_id"]) for unit in units})}
    for total, keys in RECEIPT_TOTALS.items():
        value = _dig(receipt, keys)
        if not isinstance(value, int):
            raise ExportError(f"{DESCRIPTOR}: no integer `{'.'.join(keys)}` to hold the "
                              f"export's {TOTAL_WORDS[total]} to")
        records[total] = value
    return records


def read_records(source: PinnedSource, extras: Extras | None = None) -> dict[str, int]:
    receipt = source.json(DESCRIPTOR)
    return release_records(receipt, read_inventory(source, receipt))


def read_region(source: PinnedSource, unit: dict) -> list[dict]:
    """One region's rows, from the receipt the inventory selected for it, after that receipt
    was held to the inventory: its hash, its identity, its cells and its cluster counts."""
    unit_id = str(unit["unit_id"])
    name = evaluation.inside(source, _dig(unit, ("processing_receipt", "path")) or "",
                             f"the receipt of {unit_id}")
    if source.sha256(name) != unit["processing_receipt"]["sha256"]:
        raise ExportError(f"source {source.spec.key}: {name} does not have the hash "
                          f"{INVENTORY} records for it; nothing was written.")
    receipt = source.json(name)
    own, counts, settings = receipt.get("unit") or {}, receipt.get("counts") or {}, \
        receipt.get("lambdas") or {}
    same = receipt.get("status") == "complete" and all(
        own.get(key) == unit.get(key) for key in ("unit_id", "source_key", "donor_id", "tissue"))
    same = same and counts.get("native_cells") == unit.get("native_cells") \
        and counts.get("eligible_cells") == unit.get("eligible_cells") \
        and {key: _dig(value, ("cluster_count",)) for key, value in settings.items()} \
        == unit.get("cluster_counts") \
        and all(_dig(value, ("cells",)) == counts.get("eligible_cells")
                for value in settings.values())
    if not same or not settings:
        raise ExportError(f"source {source.spec.key}: {name} is not the region {INVENTORY} "
                          "describes (identity, cells or cluster counts differ)")
    rows = []
    for key, setting in settings.items():
        try:
            value = float(key)
        except ValueError as error:
            raise ExportError(f"{name}: setting {key!r} is not a number") from error
        rows.append({
            "unit_id": unit_id, "acquisition_id": str(unit["source_key"]),
            "donor": str(unit["donor_id"]), "tissue": str(unit["tissue"]),
            "genes_used": counts.get("used_genes"), "lambda_value": value,
            "native_cells": counts["native_cells"], "cells": setting.get("cells"),
            "n_clusters": setting["cluster_count"],
            "pca_components": _dig(receipt, ("config", "pca_components")),
            "pca_variance_explained": setting.get("pca_variance_explained")})
    return sorted(rows, key=lambda row: row["lambda_value"])


def setting_problems(rows: list[dict], receipt: dict) -> list[str]:
    """The clusters of every region, added up per setting, against the final receipt."""
    recorded = receipt.get(SETTING_SUMS)
    if not isinstance(recorded, dict):
        return [f"{DESCRIPTOR}: no `{SETTING_SUMS}` to hold the cluster counts to"]
    found: dict[float, int] = {}
    for row in rows:
        found[row["lambda_value"]] = found.get(row["lambda_value"], 0) + row["n_clusters"]
    try:
        wanted = {float(key): value for key, value in recorded.items()}
    except ValueError:
        return [f"{DESCRIPTOR}: `{SETTING_SUMS}` names a setting that is not a number"]
    if found != wanted:
        return [f"{TABLE}: clusters per setting {dict(sorted(found.items()))}, the final "
                f"receipt records {dict(sorted(wanted.items()))}"]
    return []


# ---------------------------------------------------------------------------------------------
# the table
# ---------------------------------------------------------------------------------------------

def build(source: PinnedSource, extras: Extras | None = None,
          excluded: Callable[[str, str], bool] | None = None) -> Built:
    """Read one pinned evaluation into the contract's table. Writes nothing."""
    extras, excluded = extras or Extras(), excluded or excluded_on_platform
    receipt = check_pin(source, extras)
    units = read_inventory(source, receipt)
    every = [row for unit in units for row in read_region(source, unit)]
    problems = setting_problems(every, receipt)
    removed = sorted({row["donor"] for row in every if excluded(row["donor"], PLATFORM)})
    rows = [row for row in every if row["donor"] not in removed]
    donors = sorted({row["donor"] for row in rows})
    disease, inputs, watched = read_statuses(extras, donors, source.spec.key)
    table = pa.Table.from_pylist(
        [{**row, "disease": disease.get(row["donor"])} for row in rows], schema=SCHEMA)
    notes = [f"{len(units)} regions in {INVENTORY}, each receipt held to it; "
             f"{table.num_rows} rows exported at "
             f"{len(set(table['lambda_value'].to_pylist()))} settings",
             f"status: {STATUS} (an evaluation, not a typing release)"]
    missing = sorted(set(donors) - set(disease))
    if missing:
        notes.append("no recorded disease status: " + ", ".join(missing))
    return Built(
        receipt, release_records(receipt, units), {TABLE: BuiltTable(table, UNIT, DESCRIPTOR)},
        label_sets({TABLE: table}), removed,
        inputs={"records": evaluation.records_block(
            source, {**RECORDS, "inventory": INVENTORY}), **inputs},
        notes=notes, watched=watched, problems=problems)


def quoted_from(source: PinnedSource, note: str) -> dict:
    return evaluation.quoted_from(source, STATEMENTS, note)


# ---------------------------------------------------------------------------------------------
# what a written dataset is held to
# ---------------------------------------------------------------------------------------------

def label_sets(tables: dict[str, pa.Table]) -> dict[str, list[str]]:
    return {LABEL_SET: sorted(set(tables[TABLE]["tissue"].to_pylist()))}


def _regions(table: pa.Table) -> dict[str, dict[float, dict]]:
    regions: dict[str, dict[float, dict]] = {}
    for row in table.to_pylist():
        regions.setdefault(row["unit_id"], {})[row["lambda_value"]] = row
    return regions


def totals(tables: dict[str, pa.Table]) -> dict[str, int]:
    """The totals of the exported table, computed only to be compared with the evaluation's
    own records. A region's cells are the same at every setting and are counted once."""
    table = tables[TABLE]
    first = [min(by_setting.items())[1] for by_setting in _regions(table).values()]
    found = {"donors": len(set(table["donor"].to_pylist())), "regions": len(first),
             "cells": sum(row["native_cells"] for row in first),
             "clustered_cells": sum(row["cells"] for row in first)}
    for total, tissue in TISSUE_TOTALS.items():
        found[total] = sum(row["tissue"] == tissue for row in first)
    return found


def consistency(tables: dict[str, pa.Table]) -> list[str]:
    """What the table must agree on with itself; each string is one disagreement."""
    problems: list[str] = []
    table = tables[TABLE]
    regions = _regions(table)
    if sum(len(by_setting) for by_setting in regions.values()) != table.num_rows:
        problems.append(f"{TABLE}: a region and setting occur twice")
    if len({tuple(sorted(by_setting)) for by_setting in regions.values()}) > 1:
        problems.append(f"{TABLE}: its regions were not all clustered at the same settings")
    acquisitions = [min(by_setting.items())[1]["acquisition_id"] for by_setting in regions.values()]
    if len(set(acquisitions)) != len(acquisitions):
        problems.append(f"{TABLE}: two regions carry one acquisition id")
    for unit_id, by_setting in sorted(regions.items()):
        rows = list(by_setting.values())
        for column in ("acquisition_id", "donor", "tissue", "native_cells", "cells"):
            if len({row[column] for row in rows}) != 1:
                problems.append(f"{TABLE}: {unit_id}: its `{column}` differs between settings")
        for row in rows:
            if row["cells"] is None or not 1 <= row["n_clusters"] <= row["cells"] <= row["native_cells"]:
                problems.append(f"{TABLE}: {unit_id}: a count of cells or clusters that cannot be")
            share = row["pca_variance_explained"]
            if share is not None and not 0 <= share <= 1:
                problems.append(f"{TABLE}: {unit_id}: `pca_variance_explained` is not a proportion")
    return list(dict.fromkeys(problems))


def excluded_present(tables: dict[str, pa.Table],
                     excluded: Callable[[str, str], bool] | None = None) -> list[str]:
    """Donors in the table whose data on this platform are centrally excluded."""
    excluded = excluded or excluded_on_platform
    return [d for d in sorted(set(tables[TABLE]["donor"].to_pylist())) if excluded(d, PLATFORM)]

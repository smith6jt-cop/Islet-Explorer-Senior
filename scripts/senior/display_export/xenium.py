"""The Xenium tables of the display dataset, counted from one pinned Cell Typing release.

The release is a stage folder with a receipt: the receipt lists every output with its size and
sha256, and every one is held to the copy before anything is read. Cells are counted from the
release's per-cell calls, after two layers named on the command line:

* ``tissue_masks`` -- a folder of saved tissue selections, one membership table per region.
  Every cell is kept; where a region carries a selection, a cell's tissue is the selection it
  lies in. Where it carries none, the cell keeps the tissue of its acquisition.
* ``decisions`` -- a recorded list of cells excluded from analysis.

The release and the layers key a cell differently. A region is matched through the layer's own
unit records (``source_key`` is the release's acquisition id), a cell by its id within that
region, and the match is tested -- every cell of the region on one side has exactly one on the
other -- before a selection or an exclusion is applied. A region that does not match exactly
keeps the release's own tissue and says so; an excluded cell that cannot be found stops the
export.

No label, donor or release is named here. A lineage's state (class, broad, unresolved,
uncalled, unavailable) is the release's own (``rna_classes.csv``).
"""
from __future__ import annotations

import csv
from collections import Counter, defaultdict
from types import SimpleNamespace
from typing import Callable

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from .built import Built, BuiltTable
from .sources import (
    ExportError, Extras, Layer, PinnedSource, SourceSpec, core_package, excluded_on_platform,
    sha256_file)

MODALITY = "Xenium"
PLATFORM = "xenium"               # the spelling multiplex5000.cohort.excluded_on takes
PREFIX = "xe"
DESCRIPTOR = "receipt.json"
DESCRIPTOR_ID_KEY = "release"

ACQUISITIONS = "rna_acquisitions.csv"
CLASSES = "rna_classes.csv"
CALLS = "rna/{key}/{key}.calls.parquet"
CALL_COLUMNS = ("cell_id", "acquisition_id", "donor_id", "lineage", "common_lineage")

LAYER_MASKS, LAYER_DECISIONS = "tissue_masks", "decisions"
MASKS_PIN = "manifest.json"       # the file of the mask layer whose hash is the pin
DECISIONS_PIN = "decisions.json"
DECISIONS_POLICY = "analysis_policy.json"
MEMBERSHIP = "memberships/{unit}.parquet"
#: membership column -> the tissue a selected cell is given, spelled as the release spells it.
MASK_COLUMNS = (("pancreas_selected", "pancreas"), ("pln_selected", "pancreatic_lymph_node"))
UNASSIGNED, BOTH = "unassigned", "both_masks"
TISSUE_ORDER = (*(tissue for _, tissue in MASK_COLUMNS), UNASSIGNED, BOTH)
#: tissue an acquisition was typed as -> the short name in its label set.
TISSUE_SET = {"pancreas": "pancreas", "pancreatic_lymph_node": "pln"}

MEASURED, UNAVAILABLE = "measured", "unavailable"
APPLIED = "applied"
NO_MASK = "tissue mask unavailable"
#: state of a lineage (the release's spelling) -> the column of the acquisition table.
STATE_COLUMNS = (
    ("class", "called_cells"), ("broad", "broad_cells"), ("unresolved", "unresolved_cells"),
    ("uncalled", "uncalled_cells"), ("unavailable", "unavailable_cells"))
STATES = tuple(state for state, _ in STATE_COLUMNS)
NOT_ELIGIBLE = "unavailable"      # the state of a cell with no nucleus: in no denominator

TOTALS = ("donors", "acquisitions", "unavailable_acquisitions", "cells", "called_cells",
          "broad_cells", "unresolved_cells", "uncalled_cells", "unavailable_cells",
          "excluded_by_decision")
TOTAL_WORDS = {
    "donors": "donors", "acquisitions": "acquisitions",
    "unavailable_acquisitions": "unavailable acquisitions", "cells": "cells",
    "called_cells": "cells called", "broad_cells": "cells with a broad call",
    "unresolved_cells": "cells unresolved", "uncalled_cells": "cells uncalled",
    "unavailable_cells": "cells unavailable", "excluded_by_decision": "cells excluded by decision"}

_S, _I, _F = pa.string(), pa.int64(), pa.float64()
SECTIONS = pa.schema([
    ("acquisition_id", _S), ("sample_key", _S), ("donor", _S), ("disease", _S),
    ("acquisition_tissue", _S), ("tissue", _S), ("roi", _S), ("cells", _I),
    ("typing_eligible", _I), ("called_cells", _I), ("broad_cells", _I),
    ("unresolved_cells", _I), ("uncalled_cells", _I), ("unavailable_cells", _I),
    ("excluded_by_decision", _I), ("availability", _S), ("reason", _S), ("tissue_mask", _S),
    ("masks_present", _S), ("note", _S)])
SECTION_STATES = pa.schema([
    ("acquisition_id", _S), ("donor", _S), ("disease", _S), ("acquisition_tissue", _S),
    ("tissue", _S), ("state", _S), ("cells", _I), ("section_cells", _I), ("fraction", _F),
    ("availability", _S), ("reason", _S)])
SECTION_COMPOSITION = pa.schema([
    ("acquisition_id", _S), ("donor", _S), ("disease", _S), ("acquisition_tissue", _S),
    ("tissue", _S), ("lineage", _S), ("state", _S), ("cells", _I), ("eligible_cells", _I),
    ("fraction", _F), ("availability", _S), ("reason", _S)])
COMMON_COMPOSITION = pa.schema([
    ("donor", _S), ("disease", _S), ("tissue", _S), ("acquisition_tissue", _S),
    ("common_lineage", _S), ("state", _S), ("cells", _I), ("eligible_cells", _I),
    ("fraction", _F), ("acquisitions", _I), ("unavailable_acquisitions", _I),
    ("availability", _S), ("reason", _S)])
DECISION_EXCLUSIONS = pa.schema([
    ("acquisition_id", _S), ("donor", _S), ("acquisition_tissue", _S), ("tissue", _S),
    ("lineage", _S), ("state", _S), ("cells", _I), ("decision_id", _S), ("reason", _S)])

UNITS = {
    "sections": "acquisition x tissue (the tissue after the mask layer)",
    "section_states": "acquisition x tissue x call state",
    "section_composition": "acquisition x tissue x lineage",
    "common_composition": "donor x tissue x typed-as tissue x common lineage x call state",
    "decision_exclusions": "acquisition x selection x lineage x decision: cells left out",
}


def _name(short: str) -> str:
    return f"{PREFIX}_{short}"


def _rows(rows: list[dict], schema: pa.Schema) -> pa.Table:
    return pa.Table.from_pylist(rows, schema=schema)


def _fraction(cells, denominator):
    """A proportion, or nothing where there is no count or nothing to divide by. Never 0 for
    a measurement that was not made."""
    if cells is None or not denominator:
        return None
    return cells / denominator


# ---------------------------------------------------------------------------------------------
# the release
# ---------------------------------------------------------------------------------------------

def check_outputs(source: PinnedSource, receipt: dict) -> int:
    """Hold every output the receipt lists to the copy: present, the same size, the same hash."""
    outputs = receipt.get("outputs")
    if not isinstance(outputs, list) or not outputs:
        raise ExportError(f"source {source.spec.key}: {DESCRIPTOR} lists no outputs")
    wrong = []
    for item in outputs:
        name = str(item.get("path", ""))
        target = source.spec.folder / name
        if not name or not target.is_file():
            wrong.append(f"{name}: missing")
        elif target.stat().st_size != item.get("bytes"):
            wrong.append(f"{name}: {target.stat().st_size} bytes, the receipt says {item.get('bytes')}")
        elif source.sha256(name) != item.get("sha256"):
            wrong.append(f"{name}: sha256 differs from the receipt")
    if wrong:
        shown = "; ".join(wrong[:5]) + (f"; and {len(wrong) - 5} more" if len(wrong) > 5 else "")
        raise ExportError(f"source {source.spec.key}: {len(wrong)} of {len(outputs)} files the "
                          f"receipt lists do not match the copy ({shown}); nothing was written.")
    return len(outputs)


def _listed(source: PinnedSource, receipt: dict, name: str) -> None:
    if name not in {str(item.get("path")) for item in receipt["outputs"]}:
        raise ExportError(f"source {source.spec.key}: {name} is not an output the receipt lists")


def _csv(source: PinnedSource, name: str, required: tuple[str, ...]) -> list[dict]:
    """A table of the release as text rows: an id is never read as a number."""
    with open(source.path(name), newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    missing = [c for c in required if not rows or c not in rows[0]]
    if missing:
        raise ExportError(f"{name}: lacks the column(s) {missing}")
    return rows


def _int(row: dict, column: str, name: str) -> int:
    try:
        return int(row[column])
    except (TypeError, ValueError) as error:
        raise ExportError(f"{name}: `{column}` is not a whole number: {row[column]!r}") from error


def read_acquisitions(source: PinnedSource) -> list[dict]:
    numbers = ("cells", "typing_eligible", *(column for _, column in STATE_COLUMNS))
    rows = _csv(source, ACQUISITIONS, (
        "acquisition_id", "sample_key", "donor_id", "tissue", "roi", "status", "reason", *numbers))
    for row in rows:
        for column in numbers:
            row[column] = _int(row, column, ACQUISITIONS)
    ids = [row["acquisition_id"] for row in rows]
    if len(set(ids)) != len(ids):
        raise ExportError(f"{ACQUISITIONS}: an acquisition is listed twice")
    return rows


def read_classes(source: PinnedSource) -> tuple[dict, dict]:
    """(acquisition -> lineage -> cells, (tissue, lineage) -> state), as the release records them."""
    counts: dict[str, dict[str, int]] = defaultdict(dict)
    states: dict[tuple[str, str], str] = {}
    for row in _csv(source, CLASSES, ("acquisition_id", "tissue", "lineage", "state", "cells")):
        key = (row["tissue"], row["lineage"])
        if states.setdefault(key, row["state"]) != row["state"]:
            raise ExportError(f"{CLASSES}: lineage {row['lineage']!r} has two states in one tissue")
        if row["state"] not in STATES:
            raise ExportError(f"{CLASSES}: state {row['state']!r} is not one the contract knows")
        if row["lineage"] in counts[row["acquisition_id"]]:
            raise ExportError(f"{CLASSES}: a lineage is listed twice for one acquisition")
        counts[row["acquisition_id"]][row["lineage"]] = _int(row, "cells", CLASSES)
    return counts, states


def release_records(receipt: dict, acquisitions: list[dict]) -> dict[str, int]:
    """The release's own totals: the receipt's summary, and its acquisition table's donors."""
    summary = receipt.get("summary") or {}
    records = {"donors": len({row["donor_id"] for row in acquisitions})}
    for total in TOTALS:
        if total in ("donors", "excluded_by_decision"):
            continue
        value = summary.get("unavailable" if total == "unavailable_acquisitions" else total)
        value = len(value) if isinstance(value, list) else value
        if not isinstance(value, int):
            raise ExportError(f"{DESCRIPTOR}: its summary has no `{total}` to hold the export to")
        records[total] = value
    return records


# ---------------------------------------------------------------------------------------------
# the two layers
# ---------------------------------------------------------------------------------------------

def _layer_source(layer: Layer, pin_file: str) -> PinnedSource:
    source = PinnedSource(SourceSpec(f"{layer.release}.{layer.name}", layer.folder, "", layer.sha256))
    if not layer.folder.is_dir():
        raise ExportError(f"layer {source.spec.key}: the folder does not exist")
    found = source.sha256(pin_file)
    if found != layer.sha256:
        raise ExportError(f"layer {source.spec.key}: {pin_file} has sha256 {found}, but the pin "
                          f"is {layer.sha256}; nothing was written.")
    return source


class Masks:
    """The tissue selections: the layer's unit records and one membership table per region."""

    def __init__(self, layer: Layer):
        self.layer = layer
        self.source = _layer_source(layer, MASKS_PIN)
        document = self.source.json(MASKS_PIN)
        self.units: dict[str, list[str]] = defaultdict(list)
        for unit in document.get("units") or []:
            if unit.get("source_key") and unit.get("unit_id"):
                self.units[str(unit["source_key"])].append(str(unit["unit_id"]))
        self.evidence = {str(item["unit_id"]): item for item in document.get("tissue_evidence") or []}
        if not self.evidence:
            raise ExportError(f"layer {self.source.spec.key}: {MASKS_PIN} records no region")

    def region(self, acquisition_id: str) -> dict | None:
        """The layer's record of one acquisition, or nothing when it has not exactly one."""
        units = self.units.get(acquisition_id, [])
        return self.evidence.get(units[0]) if len(units) == 1 else None

    def membership(self, evidence: dict) -> pa.Table:
        name = MEMBERSHIP.format(unit=evidence["unit_id"])
        if self.source.sha256(name) != evidence.get("membership_sha256"):
            raise ExportError(f"layer {self.source.spec.key}: {name} does not have the hash the "
                              "layer records for it; nothing was written.")
        present = set(pq.read_schema(self.source.path(name)).names)
        columns = ["cell_id", self.key, *(c for c, _ in MASK_COLUMNS if c in present)]
        missing = [c for c in columns[:2] if c not in present]
        if missing:
            raise ExportError(f"layer {self.source.spec.key}: {name} lacks {missing}")
        return pq.read_table(self.source.path(name), columns=columns)

    key = "qualified_cell_key"


class Decisions:
    """The recorded exclusions: one row per excluded cell, keyed as the mask layer keys cells."""

    def __init__(self, layer: Layer, masks: Masks):
        self.layer = layer
        self.source = _layer_source(layer, DECISIONS_PIN)
        document = self.source.json(DECISIONS_PIN)
        policy = self.source.json(DECISIONS_POLICY)
        if policy.get("base_manifest_sha256") != masks.layer.sha256:
            raise ExportError(
                f"layer {self.source.spec.key}: its decisions were recorded on a mask layer whose "
                f"{MASKS_PIN} has sha256 {policy.get('base_manifest_sha256')}, not the one given")
        if policy.get("join_key") != masks.key:
            raise ExportError(f"layer {self.source.spec.key}: it joins on {policy.get('join_key')!r}, "
                              f"not on {masks.key}")
        recorded = document.get("excluded_memberships") or {}
        name = str(recorded.get("path", "")).rsplit("/", 1)[-1]
        if not name or self.source.sha256(name) != recorded.get("sha256"):
            raise ExportError(f"layer {self.source.spec.key}: its list of excluded cells does not "
                              "have the hash the decision records; nothing was written.")
        table = pq.read_table(self.source.path(name),
                              columns=[masks.key, "decision_id", "exclusion_reason"])
        self.keys = table[masks.key].combine_chunks().cast(pa.string())
        self.decision = [str(v) for v in table["decision_id"].to_pylist()]
        self.reason = [str(v) for v in table["exclusion_reason"].to_pylist()]
        self.total = document.get("total_distinct_excluded_cells")
        if not isinstance(self.total, int):
            raise ExportError(f"layer {self.source.spec.key}: {DECISIONS_PIN} records no total")
        if len(self.keys) != self.total or pc.count_distinct(self.keys).as_py() != self.total:
            raise ExportError(f"layer {self.source.spec.key}: {len(self.keys):,} listed cells, "
                              f"{self.total:,} recorded as excluded")
        self.status = str(document.get("status", ""))


def decisions_total(layer: Layer) -> int:
    """The number of cells the decisions record as excluded, after the pin was checked."""
    document = _layer_source(layer, DECISIONS_PIN).json(DECISIONS_PIN)
    if not isinstance(document.get("total_distinct_excluded_cells"), int):
        raise ExportError(f"layer {layer.release}.{layer.name}: {DECISIONS_PIN} records no total")
    return document["total_distinct_excluded_cells"]


# ---------------------------------------------------------------------------------------------
# counting one acquisition
# ---------------------------------------------------------------------------------------------

def _unique(column: pa.ChunkedArray) -> bool:
    return pc.count_distinct(column).as_py() == len(column) and column.null_count == 0


def _grouped(table: pa.Table, keys: list[str]) -> dict[tuple, int]:
    counted = table.group_by(keys).aggregate([([], "count_all")])
    return {tuple(row[k] for k in keys): row["count_all"] for row in counted.to_pylist()}


def count_region(source: PinnedSource, acquisition: dict, listed: dict[str, int],
                 masks: Masks, decisions: Decisions) -> dict:
    """One acquisition's cells, counted by tissue and lineage after the two layers.

    Returns ``kept`` ((tissue, lineage) -> cells), ``excluded`` ((tissue, lineage, decision id,
    reason) -> cells), ``common`` (lineage -> common lineage), ``mask`` (applied or unavailable),
    ``why`` (the reason a mask is unavailable), ``masks_present``, ``matched`` (whether every
    cell met exactly one cell of the layer) and ``found`` (how many recorded exclusions were
    found here)."""
    name = CALLS.format(key=acquisition["sample_key"])
    calls = pq.read_table(source.path(name), columns=list(CALL_COLUMNS))
    acquisition_id, own = acquisition["acquisition_id"], acquisition["tissue"]
    if calls.num_rows != acquisition["cells"]:
        raise ExportError(f"{name}: {calls.num_rows:,} cells, {ACQUISITIONS} records "
                          f"{acquisition['cells']:,}")
    for column, value in (("acquisition_id", acquisition_id), ("donor_id", acquisition["donor_id"])):
        if pc.unique(calls[column]).to_pylist() != [value]:
            raise ExportError(f"{name}: its `{column}` is not {value!r} on every cell")
    if not _unique(calls["cell_id"]):
        raise ExportError(f"{name}: a cell id occurs twice or is missing")
    # the release against itself, before any layer: its per-cell calls and its class table
    if {k[0]: v for k, v in _grouped(calls, ["lineage"]).items()} != listed:
        raise ExportError(f"{name}: its cells by lineage are not the counts {CLASSES} records")
    common: dict[str, str] = {}
    for lineage, value in _grouped(calls, ["lineage", "common_lineage"]):
        if common.setdefault(lineage, value or "") != (value or ""):
            raise ExportError(f"{name}: lineage {lineage!r} carries two common lineages")

    out = {"common": common, "mask": UNAVAILABLE, "masks_present": (), "found": 0,
           "excluded": {}, "why": "", "layer_cells": None, "matched": False}
    evidence = masks.region(acquisition_id)
    if evidence is None:
        out["why"] = "the mask layer has no single record of this acquisition"
        out["kept"] = {(own, lineage): cells for lineage, cells in listed.items()}
        return out
    member = masks.membership(evidence)
    out["layer_cells"] = member.num_rows
    if not _unique(member["cell_id"]) or not _unique(member[masks.key]):
        raise ExportError(f"layer {masks.source.spec.key}: a cell occurs twice in the region of "
                          f"{acquisition_id}")
    index = pc.index_in(calls["cell_id"], value_set=member["cell_id"].combine_chunks())
    index = index.combine_chunks() if isinstance(index, pa.ChunkedArray) else index
    unmatched_calls = index.null_count
    unmatched_layer = member.num_rows - (len(index) - unmatched_calls)
    recorded_here = pc.sum(pc.is_in(member[masks.key], value_set=decisions.keys)).as_py() or 0
    if unmatched_calls or unmatched_layer:
        if recorded_here:
            raise ExportError(
                f"{acquisition_id}: {unmatched_calls:,} cells of the release and "
                f"{unmatched_layer:,} of the mask layer have no counterpart, and "
                f"{recorded_here:,} cells of this region are recorded as excluded. The exclusion "
                "cannot be applied exactly; nothing was written.")
        out["why"] = (f"{unmatched_calls:,} cells of the release and {unmatched_layer:,} of the "
                      "mask layer have no counterpart, so the region was not matched")
        out["kept"] = {(own, lineage): cells for lineage, cells in listed.items()}
        return out

    out["matched"] = True
    aligned = member.take(index)
    present = tuple(tissue for column, tissue in MASK_COLUMNS
                    if column in aligned.column_names
                    and aligned[column].null_count < aligned.num_rows)
    out["masks_present"] = present
    if present:
        chosen = [pc.fill_null(aligned[column], False) if column in aligned.column_names
                  else pa.chunked_array([pa.array([False] * aligned.num_rows)])
                  for column, _ in MASK_COLUMNS]
        first, second = chosen
        tissue = pc.case_when(
            pc.make_struct(pc.and_(first, second), first, second),
            pa.scalar(BOTH), pa.scalar(MASK_COLUMNS[0][1]), pa.scalar(MASK_COLUMNS[1][1]),
            pa.scalar(UNASSIGNED))
        out["mask"] = APPLIED
    else:
        tissue = pa.array([own] * aligned.num_rows, _S)
        out["why"] = "the mask layer holds no selection for this region"
    which = pc.index_in(aligned[masks.key], value_set=decisions.keys)
    excluded = pc.is_valid(which)
    counted = pa.table({"tissue": tissue, "lineage": calls["lineage"], "which": which})
    out["kept"] = _grouped(counted.filter(pc.invert(excluded)).select(["tissue", "lineage"]),
                           ["tissue", "lineage"])
    for row in counted.filter(excluded).to_pylist():
        key = (row["tissue"], row["lineage"], decisions.decision[row["which"]],
               decisions.reason[row["which"]])
        out["excluded"][key] = out["excluded"].get(key, 0) + 1
        out["found"] += 1
    return out


# ---------------------------------------------------------------------------------------------
# disease status
# ---------------------------------------------------------------------------------------------

def read_statuses(extras: Extras, donors: list[str]) -> tuple[dict[str, str], dict, list]:
    """Each donor's disease status, read the way the Source Inventory stage reads it: the
    cohort profile's spellings and aliases, the donor metadata first, then the case export.
    Returns (donor -> status, what was read as the manifest lists it, the files to re-hash)."""
    if extras.cohort_profile is None or not extras.donor_status:
        raise ExportError(f"source {PLATFORM}: the release records no disease status; give "
                          "--cohort-profile and at least one --donor-status <name>=<file>,<sha256>")
    core_package()
    from multiplex5000 import profiles
    from multiplex5000.stages import inventory

    known = [name for name, _, _ in inventory.STATUS_SOURCES]
    paths = {}
    for item in extras.donor_status:
        if item.name not in known:
            raise ExportError(f"--donor-status {item.name}: not a status source the Source "
                              f"Inventory stage reads ({', '.join(known)})")
        paths[item.name] = item.checked()
    if not extras.cohort_profile.is_file():
        raise ExportError(f"--cohort-profile {extras.cohort_profile.name} does not exist")
    try:
        cohort = profiles.load_profile(extras.cohort_profile)
        ids = {donor: cohort.donor_aliases.get(donor, donor) for donor in donors}
        task = SimpleNamespace(inputs=paths, input=lambda name: paths[name])
        found, disagree, unknown = inventory._statuses(task, cohort, set(ids.values()))
    except (ValueError, KeyError) as error:
        raise ExportError(f"disease status could not be read: {error}") from error
    if disagree or unknown:
        raise ExportError("disease status: the recorded sources disagree or use a spelling the "
                          "cohort profile does not declare: " + "; ".join([*disagree, *unknown]))
    inputs = {
        "cohort_profile": {"file": extras.cohort_profile.name,
                           "sha256": sha256_file(extras.cohort_profile),
                           "donor_aliases": dict(sorted(cohort.donor_aliases.items()))},
        "donor_status": [{"name": item.name, "file": item.path.name, "sha256": item.sha256}
                         for item in extras.donor_status],
    }
    watched = [(extras.cohort_profile, inputs["cohort_profile"]["sha256"]),
               *((item.path, item.sha256) for item in extras.donor_status)]
    return ({donor: found[ids[donor]][0] for donor in donors if ids[donor] in found},
            inputs, watched)


# ---------------------------------------------------------------------------------------------
# the tables
# ---------------------------------------------------------------------------------------------

def _tissues(found) -> list[str]:
    return sorted(found, key=lambda t: (TISSUE_ORDER.index(t) if t in TISSUE_ORDER
                                        else len(TISSUE_ORDER), t))


def build_tables(acquisitions: list[dict], regions: dict[str, dict], listed: dict,
                 states: dict, disease: dict[str, str]) -> dict[str, pa.Table]:
    """The five tables, from the per-acquisition counts. ``regions`` holds no entry for an
    acquisition the release records as unavailable."""
    sections, section_states, composition, exclusions = [], [], [], []
    donor_cells: dict[tuple, int] = defaultdict(int)      # (donor, tissue, typed-as, common, state)
    donor_groups: dict[tuple, dict] = {}                  # (donor, typed-as) -> what it holds

    for row in acquisitions:
        acquisition_id, donor, own = row["acquisition_id"], row["donor_id"], row["tissue"]
        base = {"acquisition_id": acquisition_id, "donor": donor, "disease": disease.get(donor),
                "acquisition_tissue": own}
        group = donor_groups.setdefault((donor, own), {
            "measured": 0, "unavailable": 0, "reasons": [], "combos": set(), "tissues": set()})
        region = regions.get(acquisition_id)
        if region is None:
            # Recorded as unavailable: its numbers are the release's own, and a count that was
            # not made is empty, never 0.
            group["unavailable"] += 1
            if row["reason"] not in group["reasons"]:
                group["reasons"].append(row["reason"])
            sections.append({
                **base, "sample_key": row["sample_key"], "tissue": own, "roi": row["roi"],
                "cells": row["cells"], "typing_eligible": row["typing_eligible"],
                "called_cells": None, "broad_cells": None, "unresolved_cells": None,
                "uncalled_cells": None, "unavailable_cells": row["unavailable_cells"],
                "excluded_by_decision": 0, "availability": UNAVAILABLE, "reason": row["reason"],
                "tissue_mask": UNAVAILABLE, "masks_present": "",
                "note": f"{NO_MASK}: the release holds no per-cell call for this acquisition"})
            for state, column in STATE_COLUMNS:
                cells = row[column] if state == NOT_ELIGIBLE else None
                section_states.append({
                    **base, "tissue": own, "state": state, "cells": cells,
                    "section_cells": row["cells"], "fraction": _fraction(cells, row["cells"]),
                    "availability": UNAVAILABLE, "reason": row["reason"]})
            composition.append({
                **base, "tissue": own, "lineage": None, "state": None, "cells": None,
                "eligible_cells": None, "fraction": None, "availability": UNAVAILABLE,
                "reason": row["reason"]})
            continue

        group["measured"] += 1
        lineages = sorted(listed[acquisition_id])
        state_of = {lineage: states[(own, lineage)] for lineage in lineages}
        kept = region["kept"]
        tissues = _tissues({tissue for tissue, _ in kept} | {own})
        gone = sum(region["excluded"].values())
        for tissue in tissues:
            by_state = Counter()
            for lineage in lineages:
                by_state[state_of[lineage]] += kept.get((tissue, lineage), 0)
            cells = sum(by_state.values())
            eligible = cells - by_state[NOT_ELIGIBLE]
            note = ""
            if region["mask"] != APPLIED:
                note = f"{NO_MASK}: {region['why']}"
            elif tissue == UNASSIGNED:
                note = "in no tissue selection of the mask layer"
            elif tissue == BOTH:
                note = "in two tissue selections of the mask layer"
            sections.append({
                **base, "sample_key": row["sample_key"], "tissue": tissue, "roi": row["roi"],
                "cells": cells, "typing_eligible": eligible,
                **{column: by_state[state] for state, column in STATE_COLUMNS},
                "excluded_by_decision": gone if tissue == own else 0,
                "availability": MEASURED, "reason": "", "tissue_mask": region["mask"],
                "masks_present": "+".join(region["masks_present"]), "note": note})
            for state, _ in STATE_COLUMNS:
                section_states.append({
                    **base, "tissue": tissue, "state": state, "cells": by_state[state],
                    "section_cells": cells, "fraction": _fraction(by_state[state], cells),
                    "availability": MEASURED, "reason": ""})
            group["tissues"].add(tissue)
            for lineage in lineages:
                count, state = kept.get((tissue, lineage), 0), state_of[lineage]
                composition.append({
                    **base, "tissue": tissue, "lineage": lineage, "state": state, "cells": count,
                    "eligible_cells": eligible,
                    "fraction": None if state == NOT_ELIGIBLE else _fraction(count, eligible),
                    "availability": MEASURED, "reason": ""})
                combo = (region["common"].get(lineage) or None, state)
                group["combos"].add(combo)
                donor_cells[(donor, tissue, own, *combo)] += count
        for (tissue, lineage, decision, reason), count in sorted(region["excluded"].items()):
            exclusions.append({
                **base, "tissue": tissue, "lineage": lineage, "state": state_of[lineage],
                "cells": count, "decision_id": decision, "reason": reason})

    common = []
    for (donor, own), group in donor_groups.items():
        base = {"donor": donor, "disease": disease.get(donor), "acquisition_tissue": own,
                "acquisitions": group["measured"],
                "unavailable_acquisitions": group["unavailable"]}
        if not group["measured"]:
            common.append({**base, "tissue": own, "common_lineage": None, "state": None,
                           "cells": None, "eligible_cells": None, "fraction": None,
                           "availability": UNAVAILABLE, "reason": "; ".join(group["reasons"])})
            continue
        combos = sorted(group["combos"], key=lambda c: (c[0] is None, c[0] or "", STATES.index(c[1])))
        for tissue in _tissues(group["tissues"]):
            eligible = sum(donor_cells[(donor, tissue, own, *combo)] for combo in combos
                           if combo[1] != NOT_ELIGIBLE)
            for lineage, state in combos:
                count = donor_cells[(donor, tissue, own, lineage, state)]
                common.append({
                    **base, "tissue": tissue, "common_lineage": lineage, "state": state,
                    "cells": count, "eligible_cells": eligible,
                    "fraction": None if state == NOT_ELIGIBLE else _fraction(count, eligible),
                    "availability": MEASURED, "reason": ""})

    return {
        _name("sections"): _rows(sections, SECTIONS),
        _name("section_states"): _rows(section_states, SECTION_STATES),
        _name("section_composition"): _rows(composition, SECTION_COMPOSITION),
        _name("common_composition"): _rows(common, COMMON_COMPOSITION),
        _name("decision_exclusions"): _rows(exclusions, DECISION_EXCLUSIONS),
    }


def read_records(source: PinnedSource, extras: Extras | None = None) -> dict[str, int]:
    """The release's own totals and the decisions' own total, after every file the receipt
    lists was held to the copy."""
    receipt = source.json(DESCRIPTOR)
    check_outputs(source, receipt)
    records = release_records(receipt, read_acquisitions(source))
    records["excluded_by_decision"] = decisions_total((extras or Extras()).layer(
        source.spec.key, LAYER_DECISIONS))
    return records


def build(source: PinnedSource, extras: Extras | None = None,
          excluded: Callable[[str, str], bool] | None = None) -> Built:
    """Read one pinned release and its two layers into the contract's tables. Writes nothing."""
    extras, excluded = extras or Extras(), excluded or excluded_on_platform
    receipt = source.check_pin(DESCRIPTOR, DESCRIPTOR_ID_KEY)
    if receipt.get("status") != "complete":
        raise ExportError(f"source {source.spec.key}: the receipt's status is "
                          f"{receipt.get('status')!r}, not complete")
    files = check_outputs(source, receipt)
    for name in (ACQUISITIONS, CLASSES):
        _listed(source, receipt, name)
    every = read_acquisitions(source)
    listed, states = read_classes(source)
    records = release_records(receipt, every)
    removed = sorted({row["donor_id"] for row in every if excluded(row["donor_id"], PLATFORM)})
    acquisitions = [row for row in every if row["donor_id"] not in removed]

    masks = Masks(extras.layer(source.spec.key, LAYER_MASKS))
    decisions = Decisions(extras.layer(source.spec.key, LAYER_DECISIONS), masks)
    records["excluded_by_decision"] = decisions.total

    regions: dict[str, dict] = {}
    notes: list[str] = []
    layer_cells = matched = 0
    for row in acquisitions:
        if row["status"] == UNAVAILABLE:
            evidence = masks.region(row["acquisition_id"])
            if evidence is not None:
                layer_cells += int(evidence.get("native_cells") or 0)
                if evidence.get("native_cells") != row["cells"]:
                    notes.append(f"{row['acquisition_id']}: the release records {row['cells']:,} "
                                 f"cells, the mask layer {evidence.get('native_cells')}")
            continue
        name = CALLS.format(key=row["sample_key"])
        _listed(source, receipt, name)
        if row["cells"] - sum(cells for lineage, cells in listed[row["acquisition_id"]].items()
                              if states[(row["tissue"], lineage)] == NOT_ELIGIBLE) \
                != row["typing_eligible"]:
            raise ExportError(f"{ACQUISITIONS}: {row['acquisition_id']}: its typing-eligible "
                              "cells are not its cells less those with no nucleus")
        region = count_region(source, row, listed[row["acquisition_id"]], masks, decisions)
        regions[row["acquisition_id"]] = region
        layer_cells += region["layer_cells"] or 0
        matched += int(region["matched"])
        if not region["matched"]:
            notes.append(f"{row['acquisition_id']}: {NO_MASK}: {region['why']}")

    found = sum(region["found"] for region in regions.values())
    if found != decisions.total and not removed:
        raise ExportError(f"layer {decisions.source.spec.key}: {decisions.total:,} cells are "
                          f"recorded as excluded and {found:,} were found in the release; "
                          "nothing was written.")
    called = [row for row in acquisitions if row["status"] != UNAVAILABLE]
    applied = sum(region["mask"] == APPLIED for region in regions.values())
    with_selection = sum(1 for row in acquisitions
                         if (masks.region(row["acquisition_id"]) or {}).get(
                             "pancreas_annotation_present")
                         or (masks.region(row["acquisition_id"]) or {}).get(
                             "pln_annotation_present"))
    release_cells = sum(row["cells"] for row in acquisitions)
    notes = [
        f"cells: the release {release_cells:,}; the mask layer {layer_cells:,} in "
        f"{len(acquisitions)} regions ({'the same' if release_cells == layer_cells else 'DIFFERENT'})",
        f"cell keys: {matched} of {len(called)} acquisitions with per-cell calls matched the mask "
        "layer cell for cell; an acquisition recorded as unavailable has no per-cell call to match",
        f"tissue selections: the layer holds one for {with_selection} of {len(acquisitions)} "
        f"regions; applied to {applied}",
        f"decisions: {found:,} of {decisions.total:,} recorded exclusions found and left out",
        *notes]

    disease, inputs, watched = read_statuses(
        extras, sorted({row["donor_id"] for row in acquisitions}))
    missing = sorted({row["donor_id"] for row in acquisitions} - set(disease))
    if missing:
        notes.append("no recorded disease status: " + ", ".join(missing))
    tables = build_tables(acquisitions, regions, listed, states, disease)
    layers = [
        {"name": LAYER_MASKS, "id": masks.layer.folder.name, "file": MASKS_PIN,
         "sha256": masks.layer.sha256, "note": masks.layer.note,
         "regions": len(acquisitions), "regions_with_selection": with_selection,
         "regions_applied": applied},
        {"name": LAYER_DECISIONS, "id": decisions.layer.folder.name, "file": DECISIONS_PIN,
         "sha256": decisions.layer.sha256, "note": decisions.layer.note,
         "cells_excluded": found, "status": decisions.status},
    ]
    return Built(
        receipt, records,
        {name: BuiltTable(table, UNITS[name[len(PREFIX) + 1:]], DESCRIPTOR)
         for name, table in tables.items()},
        label_sets(tables), removed, layers=layers, inputs=inputs,
        notes=[f"{files} files the receipt lists match the copy", *notes],
        watched=[masks.source, decisions.source, *watched])


# ---------------------------------------------------------------------------------------------
# what a written dataset is held to
# ---------------------------------------------------------------------------------------------

def _present(values) -> set[str]:
    return {value for value in values if value is not None}


def label_sets(tables: dict[str, pa.Table]) -> dict[str, list[str]]:
    """Every label present in the tables, by set: the lineages of each typed-as tissue, the
    call states, the common lineages and the tissues."""
    found: dict[str, set[str]] = defaultdict(set)
    for short in ("section_composition", "decision_exclusions"):
        table = tables[_name(short)]
        for own, lineage in set(zip(table["acquisition_tissue"].to_pylist(),
                                    table["lineage"].to_pylist())):
            if lineage is not None:
                found[_name(f"{TISSUE_SET.get(own, own)}_lineage")].add(lineage)
    for short in ("section_states", "section_composition", "common_composition",
                  "decision_exclusions"):
        found[_name("call_state")] |= _present(tables[_name(short)]["state"].to_pylist())
    found[_name("common_lineage")] |= _present(
        tables[_name("common_composition")]["common_lineage"].to_pylist())
    for short in ("sections", "common_composition", "decision_exclusions"):
        for column in ("tissue", "acquisition_tissue"):
            found[_name("tissue")] |= _present(tables[_name(short)][column].to_pylist())
    return {name: sorted(labels) for name, labels in sorted(found.items()) if labels}


def _sum(table: pa.Table, column: str, where=None) -> int:
    values = table[column] if where is None else table.filter(where)[column]
    return int(pc.sum(values).as_py() or 0)


def totals(tables: dict[str, pa.Table]) -> dict[str, int]:
    """The totals of the exported tables, computed only to be compared with the release's own
    records. A cell left out by a decision is counted back in from the exclusion table, so
    each total is the release's."""
    sections, gone = tables[_name("sections")], tables[_name("decision_exclusions")]
    unavailable = sections.filter(pc.equal(sections["availability"], UNAVAILABLE))
    found = {
        "donors": len(set(sections["donor"].to_pylist())),
        "acquisitions": len(set(sections["acquisition_id"].to_pylist())),
        "unavailable_acquisitions": len(set(unavailable["acquisition_id"].to_pylist())),
        "cells": _sum(sections, "cells") + _sum(sections, "excluded_by_decision"),
        "excluded_by_decision": _sum(sections, "excluded_by_decision"),
    }
    for state, column in STATE_COLUMNS:
        found[column] = _sum(sections, column) + _sum(gone, "cells", pc.equal(gone["state"], state))
    return found


def consistency(tables: dict[str, pa.Table]) -> list[str]:
    """What the tables must agree on among themselves; each string is one disagreement."""
    problems: list[str] = []
    sections = tables[_name("sections")].to_pylist()
    key = lambda row: (row["acquisition_id"], row["tissue"])  # noqa: E731
    by_section = {key(row): row for row in sections}
    if len(by_section) != len(sections):
        problems.append(f"{_name('sections')}: an acquisition x tissue occurs twice")
    for row in sections:
        measured = row["availability"] == MEASURED
        counts = [row[column] for _, column in STATE_COLUMNS]
        if measured and (None in counts or sum(counts) != row["cells"]):
            problems.append(f"{row['acquisition_id']} {row['tissue']}: its call states do not "
                            "add up to its cells")
        if measured and row["typing_eligible"] != row["cells"] - row["unavailable_cells"]:
            problems.append(f"{row['acquisition_id']} {row['tissue']}: typing-eligible cells are "
                            "not its cells less those with no nucleus")
        if not measured and any(row[column] is not None for state, column in STATE_COLUMNS
                                if state != NOT_ELIGIBLE):
            problems.append(f"{row['acquisition_id']}: recorded as unavailable, yet it carries a "
                            "call count")
    for row in tables[_name("section_states")].to_pylist():
        section = by_section.get(key(row))
        column = dict(STATE_COLUMNS).get(row["state"])
        if section is None or column is None or section[column] != row["cells"]:
            problems.append(f"{_name('section_states')}: {row['acquisition_id']} {row['tissue']} "
                            f"{row['state']} is not the section table's count")
    composed: dict[tuple, int] = defaultdict(int)
    for row in tables[_name("section_composition")].to_pylist():
        section = by_section.get(key(row))
        if section is None:
            problems.append(f"{_name('section_composition')}: {row['acquisition_id']} "
                            f"{row['tissue']} is not in the section table")
        elif row["availability"] == MEASURED:
            composed[key(row)] += row["cells"]
            if row["eligible_cells"] != section["typing_eligible"]:
                problems.append(f"{_name('section_composition')}: {row['acquisition_id']} "
                                f"{row['tissue']}: its denominator is not the section's")
        elif row["cells"] is not None or row["fraction"] is not None:
            problems.append(f"{_name('section_composition')}: {row['acquisition_id']} is "
                            "unavailable, yet it carries a count")
    for name, row in by_section.items():
        if row["availability"] == MEASURED and composed.get(name, 0) != row["cells"]:
            problems.append(f"{_name('section_composition')}: {name[0]} {name[1]}: its lineages "
                            "do not add up to the section's cells")
    by_donor: dict[tuple, int] = defaultdict(int)
    for row in sections:
        if row["availability"] == MEASURED:
            by_donor[(row["donor"], row["tissue"], row["acquisition_tissue"])] += row["cells"]
    common: dict[tuple, int] = defaultdict(int)
    for row in tables[_name("common_composition")].to_pylist():
        if row["availability"] == MEASURED:
            common[(row["donor"], row["tissue"], row["acquisition_tissue"])] += row["cells"]
        elif row["cells"] is not None or row["fraction"] is not None:
            problems.append(f"{_name('common_composition')}: {row['donor']} is unavailable, yet "
                            "it carries a count")
    if dict(common) != dict(by_donor):
        problems.append(f"{_name('common_composition')}: its cells by donor and tissue are not "
                        "the section table's")
    gone = _sum(tables[_name("decision_exclusions")], "cells")
    if gone != sum(row["excluded_by_decision"] for row in sections):
        problems.append(f"{_name('decision_exclusions')}: {gone} cells, the section table says "
                        f"{sum(row['excluded_by_decision'] for row in sections)}")
    return problems


def excluded_present(tables: dict[str, pa.Table],
                     excluded: Callable[[str, str], bool] | None = None) -> list[str]:
    """Donors in the tables whose data on this platform are centrally excluded."""
    excluded = excluded or excluded_on_platform
    donors = sorted({d for table in tables.values() for d in table["donor"].to_pylist()})
    return [d for d in donors if excluded(d, PLATFORM)]

"""The Xenium release of the display dataset, on a synthetic four-acquisition release.

    .venv/bin/python -m pytest scripts/senior/tests/test_export_display_xenium.py -q

Nothing here reads a real release, layer or donor file, and nothing asserts a biological
number: every expected value is one the fixture wrote. The contract under test is
``docs/DISPLAY_DATASET.md`` ("Tables of the Xenium release").

The fixture, cell by cell:

* ``xenium:S1:Panc`` (donor 0112, typed as pancreas, 10 cells) carries both tissue selections:
  6 cells in the pancreas one, 2 in the lymph node one, 1 in both, 1 in neither. The cell in
  both is excluded by a recorded decision.
* ``xenium:S1:pLN`` (donor 0112, typed as lymph node, 6 cells) carries a lymph node selection
  only: 5 inside, 1 outside.
* ``xenium:S2:Panc`` (donor 9001, 5 cells) carries no selection. One cell is excluded by a
  second decision.
* ``xenium:S3:Panc`` (donor 9002, 7 cells) is recorded as unavailable: no per-cell call.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import test_export_display_dataset as base
from display_export import manifest, sources, xenium

X = base.X
REPO = base.REPO
RELEASE_ID = "synthetic-typing-b"
DATASET_ID = "synthetic-display-2"
OVERLAP = "Overlapping selections; excluded."
FRAGMENT = "Separate fragment; excluded."

PANC_STATES = {"Exocrine": "class", "Endocrine": "class", "Uncalled_low": "uncalled",
               "Unavailable_no_nucleus": "unavailable"}
PLN_STATES = {"T_CD4": "class", "Non_immune": "broad", "T_unresolved": "unresolved",
              "Unavailable_no_nucleus": "unavailable"}
COMMON = {"Exocrine": "Exocrine", "Endocrine": "Endocrine", "T_CD4": "T_NK",
          "T_unresolved": "T_NK"}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spec() -> list[dict]:
    """The acquisitions and their cells: (cell id, lineage, in pancreas selection, in lymph
    node selection). ``None`` is "this region carries no such selection"."""
    return [
        {"id": "xenium:S1:Panc", "key": "S1__panc", "donor": "0112", "tissue": "pancreas",
         "roi": "panc", "unit": "unit_a", "cells": [
             ("a1", "Exocrine", True, False), ("a2", "Exocrine", True, False),
             ("a3", "Exocrine", True, False), ("a4", "Endocrine", True, False),
             ("a5", "Uncalled_low", True, False), ("a6", "Unavailable_no_nucleus", True, False),
             ("a7", "Exocrine", False, True), ("a8", "Endocrine", False, True),
             ("a9", "Exocrine", True, True), ("a10", "Exocrine", False, False)]},
        {"id": "xenium:S1:pLN", "key": "S1__pln_1", "donor": "0112",
         "tissue": "pancreatic_lymph_node", "roi": "pln_1", "unit": "unit_b", "cells": [
             ("a1", "T_CD4", None, True), ("b2", "T_CD4", None, True),
             ("b3", "Non_immune", None, True), ("b4", "T_unresolved", None, True),
             ("b5", "Unavailable_no_nucleus", None, True), ("b6", "Non_immune", None, False)]},
        {"id": "xenium:S2:Panc", "key": "S2__panc", "donor": "9001", "tissue": "pancreas",
         "roi": "panc", "unit": "unit_c", "cells": [
             ("c1", "Exocrine", None, None), ("c2", "Exocrine", None, None),
             ("c3", "Endocrine", None, None), ("c4", "Uncalled_low", None, None),
             ("c5", "Exocrine", None, None)]},
        {"id": "xenium:S3:Panc", "key": "S3__panc", "donor": "9002", "tissue": "pancreas",
         "roi": "panc", "unit": "unit_d", "unavailable": "recorded tissue condition: damaged",
         "n": 7, "eligible": 6},
    ]


EXCLUDED = (("unit_a", "a9", "overlap_decision", OVERLAP),
            ("unit_c", "c5", "fragment_decision", FRAGMENT))


def qualified(unit: str, cell: str) -> str:
    return f"experiment/{unit}/generation/{cell}"


def states_of(tissue: str) -> dict:
    return PANC_STATES if tissue == "pancreas" else PLN_STATES


def write_release(folder: Path, acquisitions: list[dict], *, summary: dict | None = None) -> str:
    """The release folder and its receipt; returns the receipt's sha256."""
    folder.mkdir(parents=True, exist_ok=True)
    rows, classes, totals = [], [], {s: 0 for s in ("class", "broad", "unresolved", "uncalled",
                                                    "unavailable")}
    for item in acquisitions:
        if "unavailable" in item:
            rows.append({
                "acquisition_id": item["id"], "sample_key": item["key"], "donor_id": item["donor"],
                "tissue": item["tissue"], "roi": item["roi"], "cells": item["n"],
                "typing_eligible": item["eligible"], "called_cells": 0, "broad_cells": 0,
                "unresolved_cells": 0, "uncalled_cells": 0, "unavailable_cells": item["n"],
                "status": "unavailable", "reason": item["unavailable"]})
            totals["unavailable"] += item["n"]
            continue
        states, by_state, by_lineage = states_of(item["tissue"]), dict.fromkeys(totals, 0), {}
        for _, lineage, _, _ in item["cells"]:
            by_state[states[lineage]] += 1
            by_lineage[lineage] = by_lineage.get(lineage, 0) + 1
        for state, count in by_state.items():
            totals[state] += count
        n = len(item["cells"])
        rows.append({
            "acquisition_id": item["id"], "sample_key": item["key"], "donor_id": item["donor"],
            "tissue": item["tissue"], "roi": item["roi"], "cells": n,
            "typing_eligible": n - by_state["unavailable"], "called_cells": by_state["class"],
            "broad_cells": by_state["broad"], "unresolved_cells": by_state["unresolved"],
            "uncalled_cells": by_state["uncalled"], "unavailable_cells": by_state["unavailable"],
            "status": "candidate", "reason": "synthetic"})
        for lineage, count in by_lineage.items():
            classes.append({"acquisition_id": item["id"], "tissue": item["tissue"],
                            "lineage": lineage, "state": states[lineage], "cells": count})
        target = folder / "rna" / item["key"] / f"{item['key']}.calls.parquet"
        target.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({
            "cell_uid": [f"{item['id']}:cells:{c[0]}" for c in item["cells"]],
            "acquisition_id": item["id"], "cell_id": [c[0] for c in item["cells"]],
            "donor_id": item["donor"], "lineage": [c[1] for c in item["cells"]],
            "common_lineage": [COMMON.get(c[1], "") for c in item["cells"]],
            "reason": "", "depth": 9,
        }).to_parquet(target, index=False)
    pd.DataFrame(rows).to_csv(folder / "rna_acquisitions.csv", index=False)
    pd.DataFrame(classes).to_csv(folder / "rna_classes.csv", index=False)
    return write_receipt(folder, rows, totals, summary)


def write_receipt(folder: Path, rows=None, totals=None, summary=None) -> str:
    """(Re)write the receipt over the files as they now are. With no rows, the summary of the
    receipt already there is kept."""
    receipt = folder / "receipt.json"
    if rows is None:
        own = json.loads(receipt.read_text())["summary"]
    else:
        own = {"acquisitions": len(rows), "cells": sum(r["cells"] for r in rows),
               "called_cells": totals["class"], "broad_cells": totals["broad"],
               "unresolved_cells": totals["unresolved"], "uncalled_cells": totals["uncalled"],
               "unavailable_cells": totals["unavailable"],
               "unavailable": [r["acquisition_id"] for r in rows if r["status"] == "unavailable"]}
    own.update(summary or {})
    outputs = [{"path": p.relative_to(folder).as_posix(), "bytes": p.stat().st_size,
                "sha256": sha(p)}
               for p in sorted(folder.rglob("*")) if p.is_file() and p.name != "receipt.json"]
    receipt.write_text(json.dumps({
        "schema": "synthetic-receipt/1", "release": RELEASE_ID, "stage": "synthetic_typing",
        "status": "complete", "summary": own, "outputs": outputs}, indent=1))
    return sha(receipt)


def write_masks(folder: Path, acquisitions: list[dict], *, rename: dict | None = None) -> str:
    """The mask layer; returns the sha256 of its manifest. ``rename`` gives a cell of one unit
    another id in the layer, so that region no longer matches cell for cell."""
    (folder / "memberships").mkdir(parents=True, exist_ok=True)
    units, evidence = [], []
    for item in acquisitions:
        cells = item.get("cells") or [(f"d{i}", "", True, None) for i in range(item["n"])]
        ids = [(rename or {}).get((item["unit"], c[0]), c[0]) for c in cells]
        target = folder / "memberships" / f"{item['unit']}.parquet"
        pq.write_table(pa.table({
            "cell_id": pa.array(ids, pa.large_string()),
            "pancreas_selected": pa.array([c[2] for c in cells], pa.bool_()),
            "pln_selected": pa.array([c[3] for c in cells], pa.bool_()),
            "qualified_cell_key": pa.array([qualified(item["unit"], i) for i in ids],
                                           pa.large_string()),
            "nucleus_count": pa.array([1] * len(ids), pa.int64()),
        }), target)
        units.append({"unit_id": item["unit"], "source_key": item["id"], "donor_id": item["donor"]})
        evidence.append({
            "unit_id": item["unit"], "native_cells": len(ids),
            "pancreas_annotation_present": any(c[2] is not None for c in cells),
            "pln_annotation_present": any(c[3] is not None for c in cells),
            "membership_sha256": sha(target)})
    units.append({"unit_id": "unit_other_platform", "source_key": "other:scan", "donor_id": "9001"})
    (folder / "manifest.json").write_text(json.dumps(
        {"schema": "synthetic-regions/1", "units": units, "tissue_evidence": evidence}, indent=1))
    return sha(folder / "manifest.json")


def write_decisions(folder: Path, masks_sha: str, excluded=EXCLUDED) -> str:
    folder.mkdir(parents=True, exist_ok=True)
    listed = folder / "excluded_cells.parquet"
    pq.write_table(pa.table({
        "qualified_cell_key": pa.array([qualified(u, c) for u, c, _, _ in excluded], pa.large_string()),
        "unit_id": [u for u, _, _, _ in excluded],
        "decision_id": [d for _, _, d, _ in excluded],
        "exclusion_reason": [r for _, _, _, r in excluded],
    }), listed)
    (folder / "analysis_policy.json").write_text(json.dumps(
        {"base_manifest_sha256": masks_sha, "join_key": "qualified_cell_key"}))
    (folder / "decisions.json").write_text(json.dumps({
        "status": "resolved_by_analysis_exclusion",
        "total_distinct_excluded_cells": len(excluded),
        "excluded_memberships": {"path": f"/somewhere/else/{listed.name}", "sha256": sha(listed)}}))
    return sha(folder / "decisions.json")


def write_cohort(folder: Path) -> Path:
    path = folder / "cohorts" / "synthetic_cohort.yaml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "schema: multiplex5000-profile/1\nkind: cohort\nid: synthetic_cohort\n"
        "platform: xenium\ntissues: [pancreas, pancreatic_lymph_node]\n"
        "membership: core/multiplex5000/cohort-spec.json\n"
        "exclusions: multiplex5000.cohort.DONOR_EXCLUSIONS\n"
        'donor_aliases:\n  "112": "0112"\n'
        "disease_status:\n  levels: [ND, Aab+, T1D]\n"
        "  spellings: {ND: ND, AAB: Aab+, T1D: T1D, Type 1 Diabetes: T1D}\n")
    return path


def write_statuses(folder: Path, rows=(("112", "ND"), ("9001", "Type 1 Diabetes"))) -> Path:
    """The donor metadata: 0112 under its alias, 9001, and no row for 9002."""
    path = folder / "donor_metadata.xlsx"
    pd.DataFrame({"donor_id": [r[0] for r in rows], "disease.status": [r[1] for r in rows],
                  "age": 30}).to_excel(path, index=False)
    return path


class World:
    """The synthetic release, its two layers and what the command line needs for them."""

    def __init__(self, root: Path, *, acquisitions=None, rename=None, excluded=EXCLUDED,
                 summary=None):
        self.root = root
        self.acquisitions = acquisitions or spec()
        self.release = root / "typing"
        self.masks = root / "masks_layer"
        self.decisions = root / "decisions_layer"
        self.digest = write_release(self.release, self.acquisitions, summary=summary)
        self.masks_sha = write_masks(self.masks, self.acquisitions, rename=rename)
        self.decisions_sha = write_decisions(self.decisions, self.masks_sha, excluded)
        self.cohort = write_cohort(root)
        self.statuses = write_statuses(root)

    def source(self) -> list[str]:
        return ["--source", f"xenium={self.release},{RELEASE_ID},{self.digest}"]

    def extras(self) -> list[str]:
        return ["--layer", f"xenium.tissue_masks={self.masks},{self.masks_sha}",
                "--layer", f"xenium.decisions={self.decisions},{self.decisions_sha}",
                "--cohort-profile", str(self.cohort),
                "--donor-status", f"donor_metadata={self.statuses},{sha(self.statuses)}"]

    def notes(self) -> list[str]:
        return ["--layer-note", "xenium.tissue_masks=Saved selections; not a reviewed partition.",
                "--layer-note", "xenium.decisions=Cells the investigator chose to leave out."]

    def export(self, domain: Path, out: Path, *extra: str, also: list[str] | None = None) -> int:
        return X.main(["export", *self.source(), *(also or []), *self.extras(), *self.notes(),
                       "--domain", str(domain), "--dataset-id", DATASET_ID, "--out", str(out),
                       "--status-note", "xenium=synthetic: a review-only candidate",
                       "--status-note", "synthetic: nobody has accepted it",
                       "--viewer-note", "images are not on the site yet", *extra])

    def verify(self, out: Path, *extra: str, also: list[str] | None = None) -> int:
        return X.main(["verify", str(out), *self.source(), *(also or []), *self.extras(), *extra])

    def plan(self, *extra: str) -> int:
        return X.main(["plan", *self.source(), *self.extras(), *extra])

    def build(self, **kwargs):
        argv = X.parser().parse_args(["plan", *self.source(), *self.extras()])
        source = sources.PinnedSource(sources.parse_source(argv.source[0]))
        return xenium.build(source, X.extras_of(argv), **kwargs)


XENIUM_LABELS = {
    "Exocrine": ["xe_pancreas_lineage", "xe_common_lineage"],
    "Endocrine": ["xe_pancreas_lineage", "xe_common_lineage"],
    "Uncalled_low": ["xe_pancreas_lineage"],
    "Unavailable_no_nucleus": ["xe_pancreas_lineage", "xe_pln_lineage"],
    "T_CD4": ["xe_pln_lineage"], "Non_immune": ["xe_pln_lineage"],
    "T_unresolved": ["xe_pln_lineage"], "T_NK": ["xe_common_lineage"],
    "class": ["xe_call_state"], "broad": ["xe_call_state"], "unresolved": ["xe_call_state"],
    "uncalled": ["xe_call_state"], "unavailable": ["xe_call_state"],
    "pancreas": ["xe_tissue"], "pancreatic_lymph_node": ["xe_tissue"],
    "unassigned": ["xe_tissue"], "both_masks": ["xe_tissue"],
}


def write_domain(path: Path, *, drop: str | None = None, with_phenocycler: bool = False) -> Path:
    declared = dict(XENIUM_LABELS)
    if with_phenocycler:
        for name, sets in {
                "Alpha": ["pc_primary", "pc_islet_class"], "Immune": ["pc_primary"],
                "T cells": ["pc_islet_class"], "Imm-T-cell": ["pc_immune_class"],
                "Imm-asked-not-acquired": ["pc_immune_class"]}.items():
            declared[name] = sets
        declared["Exocrine"] = [*declared["Exocrine"], "pc_primary", "pc_islet_class"]
    lines = ["labels:"]
    for name, sets in declared.items():
        if name != drop:
            lines.append(f'  - {{name: "{name}", display: "{name} shown", color: "#123456", '
                         f"sets: [{', '.join(sets)}]}}")
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.fixture()
def world(tmp_path):
    return World(tmp_path / "world")


@pytest.fixture()
def domain(tmp_path):
    return write_domain(tmp_path / "synthetic_domain.yml")


@pytest.fixture(autouse=True)
def clean_commit(monkeypatch):
    monkeypatch.setattr(manifest, "git_state", lambda: (base.COMMIT, False))


def target(tmp_path: Path, name: str = "staging") -> Path:
    return tmp_path / name / DATASET_ID / "data"


def rows_of(out: Path, table: str) -> list[dict]:
    return pq.read_table(out / "tables" / f"{table}.parquet").to_pylist()


def section(out: Path, acquisition: str, tissue: str) -> dict:
    found = [r for r in rows_of(out, "xe_sections")
             if r["acquisition_id"] == acquisition and r["tissue"] == tissue]
    assert len(found) == 1, (acquisition, tissue, len(found))
    return found[0]


# ---------------------------------------------------------------------------------------------
# what is written
# ---------------------------------------------------------------------------------------------

def test_an_export_of_the_xenium_release_verifies(world, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    printed = capsys.readouterr().out
    assert "cell keys: 3 of 3 acquisitions with per-cell calls matched" in printed
    assert "decisions: 2 of 2 recorded exclusions found and left out" in printed
    assert sorted(p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file()) == [
        "about/xenium.json", "images/range-probe.ome.tiff", "manifest.json",
        "tables/xe_common_composition.parquet", "tables/xe_decision_exclusions.parquet",
        "tables/xe_section_composition.parquet", "tables/xe_section_states.parquet",
        "tables/xe_sections.parquet"]
    assert sha(out / "about/xenium.json") == world.digest

    display = json.loads((out / "manifest.json").read_text())["display"]
    release = display["releases"]["xenium"]
    assert release["release_id"] == RELEASE_ID and release["modality"] == "Xenium"
    assert release["status"] == "provisional"
    assert release["status_note"] == "synthetic: a review-only candidate"
    assert release["counts"] == {
        "donors": 3, "acquisitions": 4, "unavailable_acquisitions": 1, "cells": 28,
        "called_cells": 14, "broad_cells": 2, "unresolved_cells": 1, "uncalled_cells": 2,
        "unavailable_cells": 9, "excluded_by_decision": 2}
    masks, decisions = release["layers"]
    assert masks == {
        "name": "tissue_masks", "id": "masks_layer", "file": "manifest.json",
        "sha256": world.masks_sha, "note": "Saved selections; not a reviewed partition.",
        "regions": 4, "regions_with_selection": 3, "regions_applied": 2}
    assert decisions["name"] == "decisions" and decisions["sha256"] == world.decisions_sha
    assert decisions["cells_excluded"] == 2
    assert release["inputs"]["cohort_profile"]["donor_aliases"] == {"112": "0112"}
    assert [i["name"] for i in release["inputs"]["donor_status"]] == ["donor_metadata"]
    assert display["label_sets"] == {
        "xe_call_state": ["broad", "class", "unavailable", "uncalled", "unresolved"],
        "xe_common_lineage": ["Endocrine", "Exocrine", "T_NK"],
        "xe_pancreas_lineage": ["Endocrine", "Exocrine", "Unavailable_no_nucleus", "Uncalled_low"],
        "xe_pln_lineage": ["Non_immune", "T_CD4", "T_unresolved", "Unavailable_no_nucleus"],
        "xe_tissue": ["both_masks", "pancreas", "pancreatic_lymph_node", "unassigned"]}
    for name, entry in display["tables"].items():
        assert entry["release"] == "xenium" and entry["source"] == "receipt.json", name
        assert entry["source_sha256"] == world.digest

    assert world.verify(out, "--domain", str(domain)) == 0
    report = capsys.readouterr().out
    assert "verify: OK" in report and "DIFFERENT" not in report
    assert "cells excluded by decision" in report


def test_a_cell_takes_the_tissue_of_the_selection_it_lies_in(world, domain, tmp_path):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    own = section(out, "xenium:S1:Panc", "pancreas")
    assert (own["cells"], own["typing_eligible"], own["called_cells"], own["uncalled_cells"],
            own["unavailable_cells"]) == (6, 5, 4, 1, 1)
    assert own["tissue_mask"] == "applied" and own["note"] == ""
    assert own["masks_present"] == "pancreas+pancreatic_lymph_node"
    node = section(out, "xenium:S1:Panc", "pancreatic_lymph_node")
    assert (node["cells"], node["called_cells"], node["acquisition_tissue"]) == (2, 2, "pancreas")
    outside = section(out, "xenium:S1:Panc", "unassigned")
    assert outside["cells"] == 1 and outside["note"] == "in no tissue selection of the mask layer"
    # a region with one selection: a cell outside it is in no selection, never the other tissue
    assert section(out, "xenium:S1:pLN", "pancreatic_lymph_node")["cells"] == 5
    assert section(out, "xenium:S1:pLN", "unassigned")["cells"] == 1
    assert not [r for r in rows_of(out, "xe_sections")
                if r["acquisition_id"] == "xenium:S1:pLN" and r["tissue"] == "pancreas"]
    # the same cell id in two regions is two cells
    assert sum(r["cells"] for r in rows_of(out, "xe_sections")
               if r["donor"] == "0112") + 1 == 16


def test_a_region_with_no_selection_keeps_its_tissue_and_says_so(world, domain, tmp_path):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    rows = [r for r in rows_of(out, "xe_sections") if r["acquisition_id"] == "xenium:S2:Panc"]
    assert [(r["tissue"], r["cells"], r["tissue_mask"]) for r in rows] == [
        ("pancreas", 4, "unavailable")]
    assert rows[0]["note"] == ("tissue mask unavailable: the mask layer holds no selection for "
                               "this region")


def test_an_excluded_cell_leaves_every_count_and_is_listed(world, domain, tmp_path):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    assert section(out, "xenium:S1:Panc", "pancreas")["excluded_by_decision"] == 1
    assert section(out, "xenium:S1:Panc", "pancreatic_lymph_node")["excluded_by_decision"] == 0
    assert section(out, "xenium:S2:Panc", "pancreas")["excluded_by_decision"] == 1
    assert not [r for r in rows_of(out, "xe_sections") if r["tissue"] == "both_masks"]
    composition = rows_of(out, "xe_section_composition")
    exocrine = {(r["acquisition_id"], r["tissue"]): r for r in composition
                if r["lineage"] == "Exocrine"}
    # five of S1's six Exocrine cells are counted; four of them where a selection put them
    assert exocrine[("xenium:S1:Panc", "pancreas")]["cells"] == 3
    assert exocrine[("xenium:S1:Panc", "pancreatic_lymph_node")]["cells"] == 1
    assert exocrine[("xenium:S1:Panc", "unassigned")]["cells"] == 1
    assert exocrine[("xenium:S2:Panc", "pancreas")]["cells"] == 2
    assert exocrine[("xenium:S2:Panc", "pancreas")]["eligible_cells"] == 4
    assert rows_of(out, "xe_decision_exclusions") == [
        {"acquisition_id": "xenium:S1:Panc", "donor": "0112", "acquisition_tissue": "pancreas",
         "tissue": "both_masks", "lineage": "Exocrine", "state": "class", "cells": 1,
         "decision_id": "overlap_decision", "reason": OVERLAP},
        {"acquisition_id": "xenium:S2:Panc", "donor": "9001", "acquisition_tissue": "pancreas",
         "tissue": "pancreas", "lineage": "Exocrine", "state": "class", "cells": 1,
         "decision_id": "fragment_decision", "reason": FRAGMENT}]


def test_an_unavailable_acquisition_is_empty_never_zero(world, domain, tmp_path):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    row = section(out, "xenium:S3:Panc", "pancreas")
    assert row["availability"] == "unavailable"
    assert row["reason"] == "recorded tissue condition: damaged"
    assert (row["cells"], row["typing_eligible"], row["unavailable_cells"]) == (7, 6, 7)
    for column in ("called_cells", "broad_cells", "unresolved_cells", "uncalled_cells"):
        assert row[column] is None, column
    assert row["tissue_mask"] == "unavailable" and row["note"].startswith("tissue mask unavailable")
    states = {r["state"]: r for r in rows_of(out, "xe_section_states")
              if r["acquisition_id"] == "xenium:S3:Panc"}
    assert states["class"]["cells"] is None and states["class"]["fraction"] is None
    assert states["unavailable"]["cells"] == 7
    composition = [r for r in rows_of(out, "xe_section_composition")
                   if r["acquisition_id"] == "xenium:S3:Panc"]
    assert len(composition) == 1
    assert composition[0]["lineage"] is None and composition[0]["cells"] is None
    assert composition[0]["fraction"] is None and composition[0]["availability"] == "unavailable"
    common = [r for r in rows_of(out, "xe_common_composition") if r["donor"] == "9002"]
    assert len(common) == 1 and common[0]["cells"] is None and common[0]["fraction"] is None
    assert (common[0]["acquisitions"], common[0]["unavailable_acquisitions"]) == (0, 1)
    assert common[0]["reason"] == "recorded tissue condition: damaged"


def test_a_fraction_is_of_the_cells_with_a_nucleus(world, domain, tmp_path):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    rows = {r["lineage"]: r for r in rows_of(out, "xe_section_composition")
            if r["acquisition_id"] == "xenium:S1:Panc" and r["tissue"] == "pancreas"}
    assert rows["Exocrine"]["fraction"] == pytest.approx(3 / 5)
    assert rows["Uncalled_low"]["fraction"] == pytest.approx(1 / 5)
    assert rows["Unavailable_no_nucleus"]["cells"] == 1
    assert rows["Unavailable_no_nucleus"]["fraction"] is None
    assert sum(r["fraction"] for r in rows.values() if r["fraction"] is not None) == pytest.approx(1)
    # a lineage the release lists for the acquisition and that no cell of a tissue carries: 0
    node = {r["lineage"]: r for r in rows_of(out, "xe_section_composition")
            if r["acquisition_id"] == "xenium:S1:Panc" and r["tissue"] == "pancreatic_lymph_node"}
    assert node["Uncalled_low"]["cells"] == 0 and node["Uncalled_low"]["fraction"] == 0


def test_the_common_lineages_are_the_releases_own_by_donor(world, domain, tmp_path):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    rows = rows_of(out, "xe_common_composition")
    node = {(r["common_lineage"], r["state"]): r for r in rows
            if r["donor"] == "0112" and r["tissue"] == "pancreatic_lymph_node"
            and r["acquisition_tissue"] == "pancreatic_lymph_node"}
    assert node[("T_NK", "class")]["cells"] == 2 and node[("T_NK", "unresolved")]["cells"] == 1
    assert node[(None, "broad")]["cells"] == 1 and node[(None, "unavailable")]["cells"] == 1
    assert node[("T_NK", "class")]["eligible_cells"] == 4
    assert node[("T_NK", "class")]["fraction"] == pytest.approx(0.5)
    assert node[(None, "unavailable")]["fraction"] is None
    # cells of a pancreas acquisition that a selection puts in the lymph node stay apart:
    # they were typed as pancreas
    moved = [r for r in rows if r["donor"] == "0112" and r["tissue"] == "pancreatic_lymph_node"
             and r["acquisition_tissue"] == "pancreas" and r["cells"]]
    assert sorted((r["common_lineage"], r["cells"]) for r in moved) == [
        ("Endocrine", 1), ("Exocrine", 1)]
    assert {r["disease"] for r in rows if r["donor"] == "0112"} == {"ND"}


def test_disease_status_is_read_through_the_declared_alias(world, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    assert "no recorded disease status: 9002" in capsys.readouterr().out
    status = {r["donor"]: r["disease"] for r in rows_of(out, "xe_sections")}
    assert status == {"0112": "ND", "9001": "T1D", "9002": None}


def test_a_second_export_gives_identical_bytes(world, domain, tmp_path):
    first, second = target(tmp_path, "one"), target(tmp_path, "two")
    assert world.export(domain, first) == 0 and world.export(domain, second) == 0
    for path in sorted(p for p in first.rglob("*") if p.is_file()):
        assert path.read_bytes() == (second / path.relative_to(first)).read_bytes(), path.name


def test_two_releases_share_one_dataset(world, tmp_path, capsys):
    folder = tmp_path / "release"
    digest = base.make_release(folder)
    both = write_domain(tmp_path / "both.yml", with_phenocycler=True)
    also = ["--source", f"phenocycler={folder},{base.RELEASE_ID},{digest}"]
    out = target(tmp_path)
    assert world.export(both, out, also=also) == 0
    display = json.loads((out / "manifest.json").read_text())["display"]
    assert sorted(display["releases"]) == ["phenocycler", "xenium"]
    assert display["releases"]["phenocycler"]["status_note"] == "synthetic: nobody has accepted it"
    assert display["releases"]["xenium"]["status_note"] == "synthetic: a review-only candidate"
    assert display["releases"]["phenocycler"]["layers"] == []
    assert {e["release"] for e in display["tables"].values()} == {"phenocycler", "xenium"}
    capsys.readouterr()
    assert world.verify(out, "--domain", str(both), also=also) == 0
    assert capsys.readouterr().out.count("DIFFERENT") == 0


# ---------------------------------------------------------------------------------------------
# what stops an export
# ---------------------------------------------------------------------------------------------

def test_a_file_that_differs_from_the_receipt_is_refused(world, domain, tmp_path, capsys):
    calls = world.release / "rna" / "S2__panc" / "S2__panc.calls.parquet"
    table = pq.read_table(calls)
    pq.write_table(table.set_column(
        table.schema.get_field_index("lineage"), "lineage",
        pa.array(["Endocrine"] * table.num_rows)), calls)
    out = target(tmp_path)
    assert world.export(domain, out) == 2
    error = capsys.readouterr().err
    assert "files the receipt lists do not match the copy" in error
    assert "rna/S2__panc/S2__panc.calls.parquet" in error and not out.exists()
    calls.unlink()
    assert world.plan() == 2
    assert "rna/S2__panc/S2__panc.calls.parquet: missing" in capsys.readouterr().err


def test_a_changed_receipt_or_another_release_id_stops(world, domain, tmp_path, capsys):
    out = target(tmp_path)
    receipt = world.release / "receipt.json"
    receipt.write_text(receipt.read_text() + "\n")
    assert world.export(domain, out) == 2
    assert "but the pin is" in capsys.readouterr().err and not out.exists()


def test_calls_that_disagree_with_the_releases_class_table_stop(tmp_path, domain, capsys):
    world = World(tmp_path / "world")
    classes = world.release / "rna_classes.csv"
    frame = pd.read_csv(classes, dtype=str)
    frame.loc[(frame["acquisition_id"] == "xenium:S2:Panc") & (frame["lineage"] == "Exocrine"),
              "cells"] = "2"
    frame.loc[(frame["acquisition_id"] == "xenium:S2:Panc") & (frame["lineage"] == "Endocrine"),
              "cells"] = "2"
    frame.to_csv(classes, index=False)
    world.digest = write_receipt(world.release)
    assert world.export(domain, target(tmp_path)) == 2
    assert "are not the counts rna_classes.csv records" in capsys.readouterr().err


def test_a_region_that_does_not_match_cell_for_cell_is_reported(tmp_path, domain, capsys):
    """A layer cell with no cell of the release: that region keeps the release's own tissue,
    and the plan, the export and the table all say so."""
    world = World(tmp_path / "world", rename={("unit_b", "b6"): "zz9"})
    assert world.plan() == 0
    printed = capsys.readouterr().out
    assert "cell keys: 2 of 3 acquisitions with per-cell calls matched" in printed
    assert ("xenium:S1:pLN: tissue mask unavailable: 1 cells of the release and 1 of the mask "
            "layer have no counterpart") in printed
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    rows = [r for r in rows_of(out, "xe_sections") if r["acquisition_id"] == "xenium:S1:pLN"]
    assert [(r["tissue"], r["cells"], r["tissue_mask"]) for r in rows] == [
        ("pancreatic_lymph_node", 6, "unavailable")]
    assert "have no counterpart" in rows[0]["note"]
    display = json.loads((out / "manifest.json").read_text())["display"]
    assert display["releases"]["xenium"]["layers"][0]["regions_applied"] == 1


def test_an_exclusion_that_cannot_be_matched_stops(tmp_path, domain, capsys):
    """An excluded cell is never guessed at: a region that does not match and holds one, and
    a recorded exclusion found nowhere, both stop the export."""
    unmatched = World(tmp_path / "one", rename={("unit_a", "a2"): "zz9"})
    assert unmatched.export(domain, target(tmp_path, "one-out")) == 2
    assert "The exclusion cannot be applied exactly" in capsys.readouterr().err
    nowhere = World(tmp_path / "two", excluded=(*EXCLUDED, ("unit_c", "c99", "d", "r")))
    assert nowhere.export(domain, target(tmp_path, "two-out")) == 2
    assert "3 cells are recorded as excluded and 2 were found" in capsys.readouterr().err


def test_an_undeclared_label_is_refused(world, tmp_path, capsys):
    short = write_domain(tmp_path / "short.yml", drop="Uncalled_low")
    out = target(tmp_path)
    assert world.export(short, out) == 2
    assert "xe_pancreas_lineage: Uncalled_low" in capsys.readouterr().err and not out.exists()
    short = write_domain(tmp_path / "shorter.yml", drop="unassigned")
    assert world.export(short, out) == 2
    assert "xe_tissue: unassigned" in capsys.readouterr().err and not out.exists()


def test_a_layer_is_pinned_and_the_decisions_name_their_masks(world, domain, tmp_path, capsys):
    out = target(tmp_path)
    wrong = "0" * 64
    argv = ["plan", *world.source(), *world.extras()]
    argv[argv.index(f"xenium.tissue_masks={world.masks},{world.masks_sha}")] = \
        f"xenium.tissue_masks={world.masks},{wrong}"
    assert X.main(argv) == 2
    assert "layer xenium.tissue_masks: manifest.json has sha256" in capsys.readouterr().err
    # a membership table rewritten after the layer recorded its hash
    member = world.masks / "memberships" / "unit_c.parquet"
    pq.write_table(pq.read_table(member).slice(0, 4), member)
    assert world.export(domain, out) == 2
    assert "does not have the hash the layer records" in capsys.readouterr().err
    # decisions recorded on another generation of the masks
    other = World(tmp_path / "other")
    (other.decisions / "analysis_policy.json").write_text(json.dumps(
        {"base_manifest_sha256": wrong, "join_key": "qualified_cell_key"}))
    assert other.export(domain, out) == 2
    assert "its decisions were recorded on a mask layer" in capsys.readouterr().err
    assert not out.exists()


def test_the_release_needs_its_layers_and_a_status_source(world, domain, tmp_path, capsys):
    assert X.main(["plan", *world.source()]) == 2
    assert "needs --layer xenium.tissue_masks" in capsys.readouterr().err
    argv = ["plan", *world.source(), *world.extras()[:4]]
    assert X.main(argv) == 2
    assert "the release records no disease status" in capsys.readouterr().err
    out = target(tmp_path)
    assert X.main(["export", *world.source(), *world.extras(), "--domain", str(domain),
                   "--dataset-id", DATASET_ID, "--out", str(out), "--viewer-note", "v",
                   "--status-note", "xenium="]) == 2
    assert "--status-note is required for release xenium" in capsys.readouterr().err


def test_statuses_that_disagree_or_are_misspelled_stop(world, domain, tmp_path, capsys):
    world.statuses = write_statuses(world.root, rows=(("112", "ND"), ("9001", "Diabetic")))
    assert world.export(domain, target(tmp_path)) == 2
    assert "donor_metadata 9001: 'Diabetic'" in capsys.readouterr().err


def test_the_central_exclusion_is_asked_for_xenium(world, tmp_path, capsys):
    from multiplex5000 import cohort

    assert xenium.PLATFORM in cohort.PLATFORMS
    asked = []

    def excluded(donor, platform):
        asked.append(platform)
        return donor == "9001"

    built = world.build(excluded=excluded)
    assert set(asked) == {"xenium"} and built.removed == ["9001"]
    assert "9001" not in set(built.tables["xe_sections"].table["donor"].to_pylist())
    problems = X.held_to_records("xenium", built)
    assert problems[0].startswith("xenium: removed by the central exclusion on xenium: 9001")
    assert xenium.excluded_present({n: t.table for n, t in world.build().tables.items()},
                                   excluded) == ["9001"]


def test_totals_are_held_to_the_receipt(tmp_path, domain, capsys):
    world = World(tmp_path / "world", summary={"called_cells": 15})
    out = target(tmp_path)
    assert world.export(domain, out) == 2
    assert "cells called: the release records 15, the tables hold 14" in capsys.readouterr().err
    assert not out.exists()


# ---------------------------------------------------------------------------------------------
# verify
# ---------------------------------------------------------------------------------------------

def test_verify_holds_the_copy_and_the_layers_to_their_pins(world, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    capsys.readouterr()
    assert X.main(["verify", str(out), *world.source()]) == 1
    assert "needs --layer xenium.tissue_masks" in capsys.readouterr().err
    (world.release / "rna_controls.csv").write_text("left here after the receipt\n")
    assert world.verify(out) == 0            # a file the receipt does not list is not the release's
    capsys.readouterr()
    acquisitions = world.release / "rna_acquisitions.csv"
    acquisitions.write_text(acquisitions.read_text() + "\n")
    assert world.verify(out) == 1
    assert "rna_acquisitions.csv" in capsys.readouterr().err


def test_verify_catches_a_rewritten_count(world, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    path = out / "manifest.json"
    document = json.loads(path.read_text())
    document["display"]["releases"]["xenium"]["counts"]["cells"] += 1
    path.write_bytes(manifest.dumps(document))
    capsys.readouterr()
    assert world.verify(out) == 1
    assert "xenium: cells: release record 28, exported tables 28, manifest 29" in \
        capsys.readouterr().err

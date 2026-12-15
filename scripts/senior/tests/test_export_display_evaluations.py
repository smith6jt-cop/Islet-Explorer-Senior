"""Evaluations in the display dataset, on two synthetic ones built in a temporary folder.

    .venv/bin/python -m pytest scripts/senior/tests/test_export_display_evaluations.py -q

Nothing here reads a real evaluation or donor file, and nothing asserts a biological number:
every expected value is one the fixture wrote. The contract under test is
``docs/DISPLAY_DATASET.md`` ("Evaluations").

The fixtures:

* a scan-cluster evaluation of three scans -- ``scan_a`` (donor 0112) with a pancreas group
  of 20 cells and a lymph node annotation's group of 10, ``scan_b`` (donor 9001) a dedicated
  lymph node scan of 15 cells, ``scan_c`` (donor 9002, no recorded status) a pancreas group
  of 12 -- each clustered at two settings. Its receipt does not bind its summary table.
* a region-cluster evaluation of three regions, one of which the evaluation re-made in a
  second generation; its final receipt and inventory are kept in another folder.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import pyarrow.parquet as pq
import pytest

import test_export_display_dataset as base
import test_export_display_xenium as rna
from display_export import manifest, phenocycler_clusters, sources, xenium_clusters

X = base.X
SCAN_ID = "synthetic_scan_clusters_1"
REGION_ID = "synthetic_region_clusters_1"
DATASET_ID = "synthetic-display-3"
SCAN_QUOTE = "These are trial clusterings, not accepted cell types."
REGION_QUOTE = "Numbering restarts within each region and setting."
SETTINGS = (0.0, 0.5)

#: scan -> (donor, [(group, markers, cells, clusters at each setting)])
SCANS = {
    "scan_a": ("0112", [("pancreas_context", 9, 20, (4, 3)), ("pln__1f2e-3d4c", 7, 10, (3, 2))]),
    "scan_b": ("9001", [("dedicated_pln", 7, 15, (5, 4))]),
    "scan_c": ("9002", [("pancreas_context", 9, 12, (2, 2))]),
}
#: region -> (acquisition, donor, tissue, native cells, clustered cells, clusters, generation)
REGIONS = {
    "region_a": ("xenium:S1:Panc", "0112", "pancreas", 40, 36, (6, 4), "results"),
    "region_b": ("xenium:S1:pLN", "0112", "pancreatic_lymph_node", 30, 29, (5, 5), "combined/results"),
    "region_c": ("xenium:S2:Panc", "9001", "pancreas", 25, 20, (3, 2), "results"),
}
LABELS = {
    "pancreas_context": ["pc_cluster_compartment"], "pln": ["pc_cluster_compartment"],
    "dedicated_pln": ["pc_cluster_compartment"],
    "pancreas": ["xe_cluster_tissue"], "pancreatic_lymph_node": ["xe_cluster_tissue"],
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_scans(folder: Path, *, scans=SCANS, status: str = "complete") -> None:
    """The scan-cluster evaluation: a receipt, the summary beside it, and its own text."""
    (folder / "producer_snapshot").mkdir(parents=True)
    rows, units = [], {}
    for unit_id, (donor, groups) in scans.items():
        units[unit_id] = {
            "status": "complete", "returncode": 0, "donor_id": donor,
            "clustering_status_counts": {"clustered": sum(g[2] for g in groups),
                                         "nucleus_ineligible": 3},
            "completion": f"/somewhere/absolute/{folder.name}/results/{unit_id}/completion.json"}
        for n, (group, markers, cells, clusters) in enumerate(groups):
            for setting, count in zip(SETTINGS, clusters):
                rows.append({
                    "unit_id": unit_id, "donor_id": donor, "group": group, "marker_count": markers,
                    "result_directory": f"/somewhere/absolute/{folder.name}/results/{unit_id}/g{n}",
                    "lambda_value": setting, "cells": cells, "n_clusters": count,
                    "pca_components": 5, "pca_variance_explained": 0.5 + setting / 4,
                    "spatial_same_cluster_fraction": 0.2 + setting / 2})
    with open(folder / "group_summary.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (folder / "controller_receipt.json").write_text(json.dumps({
        "started": "t0", "status": status, "total_scans": len(units), "units": units,
        "failures": [], "producer_unchanged": True}, indent=1))
    (folder / "producer_snapshot" / "README.md").write_text(
        f"# A synthetic run\n\nSettings are choices. {SCAN_QUOTE} Nothing else follows.\n")
    (folder / "REPORT.md").write_text("Cluster IDs are local to each scan and compartment.\n")


def write_regions(folder: Path, records: Path, *, regions=REGIONS) -> None:
    """The region-cluster evaluation: one receipt per region under the results folder, and
    the final receipt, the inventory and the evaluation's text in another folder."""
    records.mkdir(parents=True)
    units, sums = [], {str(s): 0 for s in SETTINGS}
    for unit_id, (acquisition, donor, tissue, native, clustered, clusters, generation) in regions.items():
        receipt = folder / generation / unit_id / "receipt.json"
        receipt.parent.mkdir(parents=True)
        receipt.write_text(json.dumps({
            "status": "complete",
            "unit": {"unit_id": unit_id, "source_key": acquisition, "donor_id": donor,
                     "tissue": tissue, "native_header": "/somewhere/absolute/experiment.xenium"},
            "config": {"pca_components": 5, "lambda_values": list(SETTINGS)},
            "counts": {"native_cells": native, "eligible_cells": clustered, "used_genes": 50},
            "lambdas": {str(s): {"cluster_count": c, "cells": clustered,
                                 "pca_variance_explained": 0.05 + s / 10}
                        for s, c in zip(SETTINGS, clusters)}}, indent=1))
        for setting, count in zip(SETTINGS, clusters):
            sums[str(setting)] += count
        units.append({
            "unit_id": unit_id, "source_key": acquisition, "donor_id": donor, "tissue": tissue,
            "native_cells": native, "eligible_cells": clustered, "status": "complete",
            "cluster_counts": {str(s): c for s, c in zip(SETTINGS, clusters)},
            "processing_receipt": {
                "path": f"/somewhere/absolute/{folder.name}/{generation}/{unit_id}/receipt.json",
                "sha256": sha(receipt)}})
    # an earlier, superseded generation of one region: the inventory does not select it
    stale = folder / "results" / "region_b" / "receipt.json"
    stale.parent.mkdir(parents=True)
    stale.write_text(json.dumps({"status": "stopped"}))
    (records / "execution_inventory.json").write_text(json.dumps(
        {"summary": {"total_native_regions": len(units)}, "units": units}, indent=1))
    (records / "README.md").write_text(f"# Synthetic regions\n\n{REGION_QUOTE}\n")
    write_final(records, units, sums)


def write_final(records: Path, units=None, sums=None, **changed) -> None:
    """(Re)write the final receipt over the inventory as it now is."""
    final = records / "final_receipt.json"
    if units is None:
        document = json.loads(final.read_text())
    else:
        by_tissue = [u["tissue"] for u in units]
        document = {
            "complete": True, "native_units": len(units),
            "pancreas_regions": by_tissue.count("pancreas"),
            "pln_regions": by_tissue.count("pancreatic_lymph_node"),
            "totals": {"native_cells": sum(u["native_cells"] for u in units),
                       "eligible_cells": sum(u["eligible_cells"] for u in units)},
            "sum_of_unit_local_cluster_counts": sums}
    document["evidence"] = {"execution_inventory.json": {
        "path": "/somewhere/absolute/execution_inventory.json",
        "sha256": sha(records / "execution_inventory.json")}}
    document.update(changed)
    final.write_text(json.dumps(document, indent=1))


class World:
    """The two synthetic evaluations and what the command line needs for them."""

    def __init__(self, root: Path):
        self.root = root
        self.scans = root / "evaluations" / SCAN_ID
        self.regions = root / "evaluations" / REGION_ID
        self.records = root / "records"
        write_scans(self.scans)
        write_regions(self.regions, self.records)
        self.cohort = rna.write_cohort(root)
        self.statuses = rna.write_statuses(root)
        self.scan_note, self.region_note = SCAN_QUOTE, REGION_QUOTE

    @property
    def summary(self) -> Path:
        return self.scans / "group_summary.csv"

    @property
    def final(self) -> Path:
        return self.records / "final_receipt.json"

    def scan_source(self, **pins) -> list[str]:
        receipt = pins.get("receipt", sha(self.scans / "controller_receipt.json"))
        return ["--source", f"phenocycler_clusters={self.scans},{pins.get('id', SCAN_ID)},{receipt}",
                "--record", f"phenocycler_clusters.summary={self.summary},"
                            f"{pins.get('summary', sha(self.summary))}"]

    def region_source(self, **pins) -> list[str]:
        receipt = pins.get("receipt", sha(self.final))
        return ["--source", f"xenium_clusters={self.regions},{REGION_ID},{receipt}",
                "--record", f"xenium_clusters.receipt={self.final},{receipt}"]

    def common(self) -> list[str]:
        return ["--cohort-profile", str(self.cohort),
                "--donor-status", f"donor_metadata={self.statuses},{sha(self.statuses)}"]

    def export(self, domain: Path, out: Path, *extra: str, sources_: list[str] | None = None) -> int:
        given = sources_ if sources_ is not None else [*self.scan_source(), *self.region_source()]
        notes = {"phenocycler_clusters": self.scan_note, "xenium_clusters": self.region_note}
        said = [f"{key}={note}" for key, note in notes.items()
                if any(text.startswith(f"{key}=") for text in given)]
        return X.main(["export", *given, *self.common(), "--domain", str(domain),
                       "--dataset-id", DATASET_ID, "--out", str(out),
                       *(part for note in said for part in ("--status-note", note)),
                       "--status-note", "synthetic: nobody has accepted it",
                       "--viewer-note", "images are not on the site yet", *extra])

    def verify(self, out: Path, *extra: str, sources_: list[str] | None = None) -> int:
        given = sources_ if sources_ is not None else [*self.scan_source(), *self.region_source()]
        return X.main(["verify", str(out), *given, *self.common(), *extra])


def write_domain(path: Path, *, with_phenocycler: bool = False) -> Path:
    declared = dict(LABELS)
    if with_phenocycler:
        declared.update(base.PC_LABELS)
    path.write_text("labels:\n" + "".join(
        f'  - {{name: "{name}", display: "{name} shown", color: "#123456", '
        f"sets: [{', '.join(sets)}]}}\n" for name, sets in declared.items()))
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


def display_of(out: Path) -> dict:
    return json.loads((out / "manifest.json").read_text())["display"]


# ---------------------------------------------------------------------------------------------
# what is written
# ---------------------------------------------------------------------------------------------

def test_two_evaluations_are_entries_of_their_own_and_verify(world, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    assert sorted(p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file()) == [
        "about/phenocycler_clusters.json", "about/xenium_clusters.json",
        "images/range-probe.ome.tiff", "manifest.json",
        "tables/pc_spatial_clusters.parquet", "tables/xe_spatial_clusters.parquet"]
    assert sha(out / "about/phenocycler_clusters.json") == sha(world.scans / "controller_receipt.json")
    assert sha(out / "about/xenium_clusters.json") == sha(world.final)

    display = display_of(out)
    scans, regions = (display["releases"][k] for k in ("phenocycler_clusters", "xenium_clusters"))
    assert (scans["kind"], scans["release_id"], scans["modality"], scans["status"]) == (
        "evaluation", SCAN_ID, "PhenoCycler", "exploratory")
    assert (regions["kind"], regions["release_id"], regions["modality"], regions["status"]) == (
        "evaluation", REGION_ID, "Xenium", "exploratory")
    assert scans["descriptor_sha256"] == sha(world.scans / "controller_receipt.json")
    assert regions["descriptor_sha256"] == sha(world.final)
    assert scans["counts"] == {"donors": 3, "scans": 3, "clustered_cells": 57}
    assert regions["counts"] == {"donors": 2, "regions": 3, "pancreas_regions": 2,
                                 "lymph_node_regions": 1, "cells": 95, "clustered_cells": 85}
    # the status note is the evaluation's own passage, and the manifest says where it is from
    assert scans["status_note"] == SCAN_QUOTE and regions["status_note"] == REGION_QUOTE
    assert scans["quoted_from"] == {"file": "producer_snapshot/README.md",
                                    "sha256": sha(world.scans / "producer_snapshot" / "README.md")}
    assert regions["quoted_from"] == {"file": "README.md", "sha256": sha(world.records / "README.md")}
    # what was read and is not bound by the pin is pinned by its own hash, by name, never a path
    assert scans["inputs"]["records"] == {
        "summary": {"file": "group_summary.csv", "sha256": sha(world.summary)}}
    assert regions["inputs"]["records"] == {
        "receipt": {"file": "final_receipt.json", "sha256": sha(world.final)},
        "inventory": {"file": "execution_inventory.json",
                      "sha256": sha(world.records / "execution_inventory.json")}}
    assert scans["inputs"]["cohort_profile"]["donor_aliases"] == {"112": "0112"}
    assert scans["layers"] == [] and regions["layers"] == []

    tables = display["tables"]
    assert (tables["pc_spatial_clusters"]["release"], tables["pc_spatial_clusters"]["source"],
            tables["pc_spatial_clusters"]["source_sha256"]) == (
        "phenocycler_clusters", "group_summary.csv", sha(world.summary))
    assert (tables["xe_spatial_clusters"]["release"], tables["xe_spatial_clusters"]["source"],
            tables["xe_spatial_clusters"]["source_sha256"]) == (
        "xenium_clusters", "final_receipt.json", sha(world.final))
    assert display["label_sets"] == {
        "pc_cluster_compartment": ["dedicated_pln", "pancreas_context", "pln"],
        "xe_cluster_tissue": ["pancreas", "pancreatic_lymph_node"]}

    capsys.readouterr()
    assert world.verify(out, "--domain", str(domain)) == 0
    report = capsys.readouterr().out
    assert "verify: OK" in report and "DIFFERENT" not in report
    assert "evaluation phenocycler_clusters: synthetic_scan_clusters_1  status exploratory" in report


def test_summary_rows_are_copied_without_a_path_and_gain_status_and_compartment(world, domain,
                                                                                tmp_path):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    rows = rows_of(out, "pc_spatial_clusters")
    assert list(rows[0]) == [
        "unit_id", "donor", "disease", "group", "compartment", "marker_count", "lambda_value",
        "cells", "n_clusters", "pca_components", "pca_variance_explained",
        "spatial_same_cluster_fraction"]
    assert [(r["unit_id"], r["group"], r["lambda_value"], r["cells"], r["n_clusters"]) for r in rows] == [
        ("scan_a", "pancreas_context", 0.0, 20, 4), ("scan_a", "pancreas_context", 0.5, 20, 3),
        ("scan_a", "pln__1f2e-3d4c", 0.0, 10, 3), ("scan_a", "pln__1f2e-3d4c", 0.5, 10, 2),
        ("scan_b", "dedicated_pln", 0.0, 15, 5), ("scan_b", "dedicated_pln", 0.5, 15, 4),
        ("scan_c", "pancreas_context", 0.0, 12, 2), ("scan_c", "pancreas_context", 0.5, 12, 2)]
    assert {r["group"]: r["compartment"] for r in rows} == {
        "pancreas_context": "pancreas_context", "pln__1f2e-3d4c": "pln",
        "dedicated_pln": "dedicated_pln"}
    assert rows[1]["spatial_same_cluster_fraction"] == 0.45 and rows[1]["marker_count"] == 9
    # status through the declared alias; a donor no source records has none, not a guess
    assert {r["donor"]: r["disease"] for r in rows} == {"0112": "ND", "9001": "T1D", "9002": None}
    for name in ("manifest.json", "tables/pc_spatial_clusters.parquet",
                 "tables/xe_spatial_clusters.parquet"):
        data = (out / name).read_bytes()
        assert b"/somewhere/absolute" not in data and str(tmp_path).encode() not in data, name


def test_region_rows_come_from_the_receipt_the_inventory_selects(world, domain, tmp_path):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    rows = rows_of(out, "xe_spatial_clusters")
    assert list(rows[0]) == [
        "unit_id", "acquisition_id", "donor", "disease", "tissue", "genes_used", "lambda_value",
        "native_cells", "cells", "n_clusters", "pca_components", "pca_variance_explained"]
    assert [(r["unit_id"], r["acquisition_id"], r["tissue"], r["lambda_value"], r["native_cells"],
             r["cells"], r["n_clusters"]) for r in rows] == [
        ("region_a", "xenium:S1:Panc", "pancreas", 0.0, 40, 36, 6),
        ("region_a", "xenium:S1:Panc", "pancreas", 0.5, 40, 36, 4),
        ("region_b", "xenium:S1:pLN", "pancreatic_lymph_node", 0.0, 30, 29, 5),
        ("region_b", "xenium:S1:pLN", "pancreatic_lymph_node", 0.5, 30, 29, 5),
        ("region_c", "xenium:S2:Panc", "pancreas", 0.0, 25, 20, 3),
        ("region_c", "xenium:S2:Panc", "pancreas", 0.5, 25, 20, 2)]
    assert {r["donor"]: r["disease"] for r in rows} == {"0112": "ND", "9001": "T1D"}
    assert {r["genes_used"] for r in rows} == {50} and {r["pca_components"] for r in rows} == {5}


def test_a_second_export_gives_identical_bytes(world, domain, tmp_path):
    first, second = target(tmp_path, "one"), target(tmp_path, "two")
    assert world.export(domain, first) == 0 and world.export(domain, second) == 0
    for path in sorted(p for p in first.rglob("*") if p.is_file()):
        assert path.read_bytes() == (second / path.relative_to(first)).read_bytes(), path.name


def test_an_evaluation_shares_a_dataset_with_a_release_and_keeps_its_own_status(world, tmp_path,
                                                                                capsys):
    folder = tmp_path / "release"
    digest = base.make_release(folder)
    both = write_domain(tmp_path / "both.yml", with_phenocycler=True)
    given = ["--source", f"phenocycler={folder},{base.RELEASE_ID},{digest}", *world.scan_source()]
    out = target(tmp_path)
    assert world.export(both, out, sources_=given) == 0
    display = display_of(out)
    release, scans = display["releases"]["phenocycler"], display["releases"]["phenocycler_clusters"]
    assert (release["status"], release["status_note"]) == (
        "provisional", "synthetic: nobody has accepted it")
    assert "kind" not in release and "quoted_from" not in release
    assert (scans["kind"], scans["status"]) == ("evaluation", "exploratory")
    # the evaluation's table names the evaluation, never the release of the same modality
    assert display["tables"]["pc_spatial_clusters"]["release"] == "phenocycler_clusters"
    assert display["tables"]["pc_donors"]["release"] == "phenocycler"
    # the release spells one donor differently; neither spelling is rewritten
    assert "112" in pq.read_table(out / "tables/pc_donors.parquet")["donor"].to_pylist()
    assert "0112" in {r["donor"] for r in rows_of(out, "pc_spatial_clusters")}
    capsys.readouterr()
    assert world.verify(out, "--domain", str(both), sources_=given) == 0
    assert "verify: OK" in capsys.readouterr().out


# ---------------------------------------------------------------------------------------------
# what stops an export
# ---------------------------------------------------------------------------------------------

def test_a_status_note_that_is_not_the_evaluations_own_words_is_refused(world, domain, tmp_path,
                                                                       capsys):
    world.scan_note = "Exploratory clusters; not cell types."
    out = target(tmp_path)
    assert world.export(domain, out) == 2
    message = capsys.readouterr().err
    assert "the status note of an evaluation is a passage of its own text" in message
    assert "producer_snapshot/README.md, REPORT.md" in message
    assert not out.exists()


def test_an_evaluation_cannot_be_given_a_releases_status_nor_a_release_an_evaluations(
        world, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert world.export(domain, out, "--status", "accepted") == 0
    assert {r["status"] for r in display_of(out)["releases"].values()} == {"exploratory"}
    with pytest.raises(SystemExit):
        world.export(domain, target(tmp_path, "other"), "--status", "exploratory")
    assert manifest.kind_problems("k", {"kind": "evaluation", "status": "provisional"})
    assert manifest.kind_problems("k", {"status": "exploratory"})
    assert manifest.kind_problems("k", {"kind": "study", "status": "provisional"})
    assert not manifest.kind_problems("k", {"status": "candidate"})
    assert not manifest.kind_problems("k", {"kind": "evaluation", "status": "exploratory"})


def test_the_summary_is_pinned_by_its_own_hash_and_held_to_the_receipt(world, domain, tmp_path,
                                                                    capsys):
    pinned = sha(world.summary)
    text = world.summary.read_text()
    assert ",20," in text
    world.summary.write_text(text.replace(",20,", ",21,"))
    out = target(tmp_path)
    assert world.export(domain, out, sources_=[*world.scan_source(summary=pinned)]) == 2
    assert "group_summary.csv has sha256" in capsys.readouterr().err
    # pinned at its new hash, it no longer adds up to what the receipt records
    assert world.export(domain, out, sources_=world.scan_source()) == 2
    message = capsys.readouterr().err
    assert "scan scan_a: its groups' cells do not add up to the 30 cells the receipt records" in message
    assert not out.exists()
    assert X.main(["plan", "--source", world.scan_source()[1], *world.common()]) == 2
    assert "needs --record phenocycler_clusters.summary" in capsys.readouterr().err


def test_a_changed_receipt_or_another_folder_name_stops(world, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert world.export(domain, out, sources_=world.scan_source(receipt="0" * 64)) == 2
    assert "controller_receipt.json has sha256" in capsys.readouterr().err
    assert world.export(domain, out, sources_=world.scan_source(id="another_name")) == 2
    assert "the evaluation folder is named 'synthetic_scan_clusters_1'" in capsys.readouterr().err
    assert not out.exists()


def test_an_unfinished_run_is_refused(tmp_path, domain, capsys):
    world = World(tmp_path / "world")
    receipt = world.scans / "controller_receipt.json"
    document = json.loads(receipt.read_text())
    document["status"] = "running"
    receipt.write_text(json.dumps(document))
    assert world.export(domain, target(tmp_path), sources_=world.scan_source()) == 2
    assert "not a complete run" in capsys.readouterr().err
    write_final(world.records, complete=False)
    assert world.export(domain, target(tmp_path), sources_=world.region_source()) == 2
    assert "does not record a complete run" in capsys.readouterr().err


def test_every_level_of_the_region_evaluation_is_held_to_the_one_above(world, domain, tmp_path,
                                                                     capsys):
    out = target(tmp_path)
    inventory = world.records / "execution_inventory.json"
    document = json.loads(inventory.read_text())
    # a region's receipt that changed since the inventory was written
    receipt = world.regions / "results" / "region_a" / "receipt.json"
    receipt.write_text(receipt.read_text().replace('"cluster_count": 6', '"cluster_count": 7'))
    assert world.export(domain, out, sources_=world.region_source()) == 2
    assert "results/region_a/receipt.json does not have the hash" in capsys.readouterr().err
    # the inventory brought up to it, but not the final receipt
    document["units"][0]["processing_receipt"]["sha256"] = sha(receipt)
    inventory.write_text(json.dumps(document))
    assert world.export(domain, out, sources_=world.region_source()) == 2
    assert "execution_inventory.json does not have the hash the final receipt records" in \
        capsys.readouterr().err
    # the final receipt brought up to the inventory: the receipt is no longer what it describes
    write_final(world.records)
    assert world.export(domain, out, sources_=world.region_source()) == 2
    assert "is not the region execution_inventory.json describes" in capsys.readouterr().err
    # all three agree, and the final receipt's own total of clusters does not
    document["units"][0]["cluster_counts"]["0.0"] = 7
    inventory.write_text(json.dumps(document))
    write_final(world.records)
    assert world.export(domain, out, sources_=world.region_source()) == 2
    assert "clusters per setting" in capsys.readouterr().err
    assert not out.exists()


def test_a_receipt_recorded_under_another_evaluation_is_refused(world, domain, tmp_path, capsys):
    inventory = world.records / "execution_inventory.json"
    document = json.loads(inventory.read_text())
    document["units"][0]["processing_receipt"]["path"] = "/somewhere/absolute/other/results/region_a/receipt.json"
    inventory.write_text(json.dumps(document))
    write_final(world.records)
    assert world.export(domain, target(tmp_path), sources_=world.region_source()) == 2
    assert f"is recorded outside an evaluation folder named {REGION_ID}" in capsys.readouterr().err


def test_an_excluded_donor_is_removed_and_the_removal_is_named(world, domain, tmp_path,
                                                             monkeypatch, capsys):
    asked = []

    def excluded(donor, platform):
        asked.append(platform)
        return donor == "9001"

    argv = X.parser().parse_args(["plan", *world.scan_source(), *world.common()])
    source = sources.PinnedSource(sources.parse_source(argv.source[0]))
    built = phenocycler_clusters.build(source, X.extras_of(argv), excluded)
    assert built.removed == ["9001"] and set(asked) == {"phenocycler"}
    assert set(built.tables["pc_spatial_clusters"].table["donor"].to_pylist()) == {"0112", "9002"}
    monkeypatch.setattr(phenocycler_clusters, "excluded_on_platform", excluded)
    out = target(tmp_path)
    assert world.export(domain, out, sources_=world.scan_source()) == 2
    message = capsys.readouterr().err
    assert "removed by the central exclusion on phenocycler: 9001" in message
    assert "scans: the release records 3, the tables hold 2" in message
    assert not out.exists()
    assert xenium_clusters.PLATFORM == "xenium"


# ---------------------------------------------------------------------------------------------
# what verify catches
# ---------------------------------------------------------------------------------------------

def test_verify_catches_a_changed_status_note_status_or_record(world, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert world.export(domain, out) == 0

    def rewritten(change) -> int:
        original = (out / "manifest.json").read_bytes()
        document = json.loads(original)
        change(document["display"]["releases"])
        (out / "manifest.json").write_text(json.dumps(document, indent=2))
        capsys.readouterr()
        code = world.verify(out)
        (out / "manifest.json").write_bytes(original)
        return code

    def note(releases):
        releases["phenocycler_clusters"]["status_note"] = "Accepted cell types."
    assert rewritten(note) == 1
    assert "the status note of an evaluation is a passage of its own text" in capsys.readouterr().err

    def status(releases):
        releases["xenium_clusters"]["status"] = "accepted"
    assert rewritten(status) == 1
    assert "exploratory is the status of an evaluation, and its only one" in capsys.readouterr().err

    def kind(releases):
        del releases["xenium_clusters"]["kind"]
    assert rewritten(kind) == 1
    assert "is not that of the source given" in capsys.readouterr().err

    def record(releases):
        releases["phenocycler_clusters"]["inputs"]["records"]["summary"]["sha256"] = "0" * 64
    assert rewritten(record) == 1
    assert "record summary: the manifest's sha256 is not the pin given" in capsys.readouterr().err

    # the evaluation's own text rewritten after the export: the note no longer quotes it
    readme = world.records / "README.md"
    readme.write_text(readme.read_text().replace("restarts", "continues"))
    capsys.readouterr()
    assert world.verify(out) == 1
    assert "xenium_clusters" in capsys.readouterr().err


def test_verify_catches_a_summary_changed_since_the_export(world, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert world.export(domain, out) == 0
    world.summary.write_text(world.summary.read_text() + "\n")
    capsys.readouterr()
    assert world.verify(out, sources_=[*world.scan_source(), *world.region_source()]) == 1
    assert "record summary: the manifest's sha256 is not the pin given" in capsys.readouterr().err

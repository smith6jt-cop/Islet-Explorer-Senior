"""The per-cell tables of the display dataset, on the synthetic three-donor release.

    .venv/bin/python -m pytest scripts/senior/tests/test_export_display_cells.py -q

Every expected value is one the fixture wrote (``test_export_display_dataset.cell_frame``);
nothing here reads a real release or asserts a biological number.
"""
from __future__ import annotations

import json
import sys
import uuid
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import test_export_display_dataset as base  # noqa: E402
from test_export_display_dataset import (  # noqa: E402,F401
    CELLS, DONORS, X, clean_commit, domain, release, run_export, run_verify, source_argument,
    target)
from display_export import cells, manifest, phenocycler, sources  # noqa: E402


def exported(release, domain, tmp_path) -> tuple[Path, dict]:
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    return out, json.loads((out / "manifest.json").read_text())["display"]["tables"]


def partitions(tables: dict) -> dict[str, dict]:
    return {entry["partition"]: entry for entry in tables.values()
            if entry.get("partition_of") == "pc_cells"}


def key_text(value) -> str:
    """A stored key as the text the release spells it with."""
    return str(uuid.UUID(bytes=value)) if isinstance(value, bytes) else str(value)


def read(out: Path, entry: dict) -> pd.DataFrame:
    frame = pq.read_table(out / entry["path"]).to_pandas()
    frame["object_id"] = frame["object_id"].map(key_text)
    return frame


def build(release):
    return phenocycler.build(sources.PinnedSource(sources.parse_source(source_argument(release))))


# ---------------------------------------------------------------------------------------------
# the per-donor files
# ---------------------------------------------------------------------------------------------

def test_each_donor_has_one_file_of_its_eligible_cells(release, domain, tmp_path):
    out, tables = exported(release, domain, tmp_path)
    parts = partitions(tables)
    assert sorted(parts) == sorted(DONORS)
    for donor, entry in parts.items():
        source = base.cell_frame(donor)
        kept = source[source["qc_analysis_eligible"]]
        frame = read(out, entry)
        assert entry["rows"] == len(frame) == CELLS[donor] == len(kept)
        assert entry["columns"] == list(frame.columns) == list(cells.CELL_COLUMNS)
        assert entry["source"] == f"pancreas/{donor}.h5ad"
        assert entry["bytes"] == (out / entry["path"]).stat().st_size
        # the key is the release's own, and the rows are its rows
        assert frame["object_id"].tolist() == kept.index.tolist()
        assert set(frame["donor"]) == {donor}
        assert frame["x_um"].tolist() == kept["x_um"].astype("float32").tolist()
        assert frame["signed_dist_islet_um"].tolist() == kept["signed_dist_islet_um"].tolist()
        for column in ("primary", "detail", "islet_region", "islet_membership_count"):
            assert frame[column].tolist() == kept[column].tolist(), column
        for column in ("macrophage_profile", "islet_id", "endocrine_object_class",
                       "endocrine_object_id"):
            assert frame[column].isna().tolist() == kept[column].isna().tolist(), column
            assert frame[column].dropna().tolist() == kept[column].dropna().tolist(), column
        assert "first_pass" not in frame.columns and "qc_analysis_eligible" not in frame.columns


def test_no_file_name_carries_a_donor_and_the_key_is_stored_as_a_uuid(release, domain, tmp_path):
    out, tables = exported(release, domain, tmp_path)
    for donor, entry in partitions(tables).items():
        name = Path(entry["path"]).name
        assert name == f"c-{entry['sha256'][:16]}.parquet" and donor not in name
        schema = pq.ParquetFile(out / entry["path"]).schema
        assert "UUID" in str(schema.column(0).logical_type)


def test_a_cell_in_two_expansions_is_one_row_with_two_memberships(release, domain, tmp_path):
    out, tables = exported(release, domain, tmp_path)
    frame = read(out, partitions(tables)["0112"])
    shared = frame[frame["islet_region"] == "multiple peri-islet bands"]
    assert len(shared) == 2 and shared["islet_id"].isna().all()
    assert shared["islet_membership_count"].tolist() == [2, 2]
    # memberships (12) exceed the cells that lie in an expansion (10): they are not cells
    outside_core = frame[frame["islet_region"] != "core"]
    assert outside_core["islet_membership_count"].sum() == 12
    assert outside_core["islet_region"].isin(["peri", "multiple peri-islet bands"]).sum() == 10


# ---------------------------------------------------------------------------------------------
# what is counted from the cells
# ---------------------------------------------------------------------------------------------

def test_neighborhood_counts_count_every_cell_once(release, domain, tmp_path):
    out, _ = exported(release, domain, tmp_path)
    counts = pq.read_table(out / "tables/pc_neighborhood_counts.parquet").to_pandas()
    assert list(counts.columns) == list(cells.NEIGHBORHOOD_COLUMNS)
    assert counts.groupby("donor")["cells"].sum().to_dict() == CELLS
    for donor in DONORS:
        source = base.cell_frame(donor)
        kept = source[source["qc_analysis_eligible"]]
        mine = counts[counts["donor"] == donor]
        assert mine.groupby("islet_region")["cells"].sum().to_dict() == \
            kept["islet_region"].astype(str).value_counts().to_dict()
        inside = mine[mine["distance_bin"] == 0]
        assert inside["cells"].sum() == (kept["signed_dist_islet_um"] < 0).sum()
        assert inside["distance_from_um"].isna().all() and (inside["distance_to_um"] == 0).all()
        last = mine[mine["distance_bin"] == len(cells.DISTANCE_EDGES_UM)]
        assert last["cells"].sum() == (kept["signed_dist_islet_um"] >= 400).sum()
        assert last["distance_to_um"].isna().all()
        gal3 = mine[mine["macrophage_profile"].notna()]
        assert set(gal3["detail"]) == {"Imm-macrophage"}
        assert gal3["cells"].sum() == kept["macrophage_profile"].notna().sum()


def test_endocrine_objects_are_counted_by_their_cells(release, domain, tmp_path):
    out, _ = exported(release, domain, tmp_path)
    objects = pq.read_table(out / "tables/pc_endocrine_objects.parquet").to_pandas()
    whole = objects.drop_duplicates(["donor", "object_class"]).set_index(["donor", "object_class"])
    for donor in DONORS:
        assert whole.loc[(donor, "Islet"), ["objects", "object_cells"]].tolist() == [4, 14]
        assert whole.loc[(donor, "EndocrineCluster"), ["objects", "object_cells"]].tolist() == [1, 2]
        assert whole.loc[(donor, "EndocrineSingle"), ["objects", "object_cells"]].tolist() == [2, 2]
    assert objects.groupby(["donor", "object_class"])["cells"].sum().to_dict() == \
        whole["object_cells"].to_dict()
    singles = objects[objects["object_class"] == "EndocrineSingle"]
    assert (singles["cells"] == singles["objects_with_class"]).all()


def test_an_islet_mean_holds_only_measured_cells_and_no_unavailable_marker(release, domain, tmp_path):
    out, _ = exported(release, domain, tmp_path)
    means = pq.read_table(out / "tables/pc_islet_markers.parquet").to_pandas()
    assert set(means["marker"]) == {"INS", "CD3e"}          # no donor has a value of M9
    for donor in DONORS:
        source = base.cell_frame(donor)
        layer = base.cell_layer(len(source))
        for region in ("core", "peri"):
            for islet in (f"uuid-{donor}-0", f"uuid-{donor}-3"):
                rows = ((source["islet_region"] == region) & (source["islet_id"] == islet)).to_numpy()
                values = layer[rows, 0].astype("float64")
                row = means[(means["islet_id"] == islet) & (means["region"] == region) &
                            (means["marker"] == "INS")].iloc[0]
                assert row["cells"] == rows.sum()
                assert row["n_measured"] == np.isfinite(values).sum()
                if row["n_measured"]:
                    assert row["mean_scaled"] == pytest.approx(np.nanmean(values))
                else:
                    assert np.isnan(row["mean_scaled"])     # unavailable, never zero
    assert (means["n_measured"] < means["cells"]).any()
    # a cell lying in two expansions belongs to neither islet's mean
    assert means[means["region"] == "peri"]["cells"].max() == 2


def test_the_embedding_is_copied_and_a_cell_without_a_position_has_none(release, domain, tmp_path):
    out, _ = exported(release, domain, tmp_path)
    umap = pq.read_table(out / "tables/pc_cell_umap.parquet").to_pandas()
    assert list(umap.columns) == list(cells.UMAP_COLUMNS) and len(umap) == 4 * len(DONORS)
    placed = umap["umap_status"] == "complete profile"
    assert placed.sum() == 3 * len(DONORS)
    assert umap.loc[~placed, ["umap_x", "umap_y"]].isna().all().all()
    assert umap.loc[placed, ["umap_x", "umap_y"]].notna().all().all()
    assert umap.groupby("donor").size().to_dict() == {d: 4 for d in DONORS}
    for donor in DONORS:
        mine = {key_text(v) for v in umap.loc[umap["donor"] == donor, "object_id"]}
        assert mine <= set(base.cell_frame(donor).index)


# ---------------------------------------------------------------------------------------------
# what stops an export
# ---------------------------------------------------------------------------------------------

def rewrite(path: Path, change) -> None:
    import anndata

    adata = anndata.read_h5ad(path)
    change(adata)
    adata.write_h5ad(path)


def relist(folder: Path) -> str:
    """Record the cell files as they now are, as the release's producer would, and return
    the descriptor's new hash."""
    listing = folder / "islet_inflammation_cell_files.csv"
    frame = pd.read_csv(listing)
    frame["sha256"] = [base.sha(folder / name) for name in frame["file"]]
    frame.to_csv(listing, index=False)
    descriptor = json.loads((folder / "typing_release.json").read_text())
    descriptor["islet_inflammation_order"]["cell_file_manifest_sha256"] = base.sha(listing)
    (folder / "typing_release.json").write_text(json.dumps(descriptor, indent=2))
    return base.sha(folder / "typing_release.json")


def test_a_cell_file_the_release_does_not_record_stops(release, domain, tmp_path, capsys):
    folder, _ = release
    with open(folder / "pancreas" / "9001.h5ad", "ab") as handle:
        handle.write(b"x")
    out = target(tmp_path)
    assert run_export(release, domain, out) == 2
    assert "not the file the release's list of cell files records" in capsys.readouterr().err
    assert not out.exists()


def test_a_rewritten_list_of_cell_files_stops(release, domain, tmp_path, capsys):
    folder, _ = release
    with open(folder / "islet_inflammation_cell_files.csv", "a") as handle:
        handle.write("\n")
    assert run_export(release, domain, target(tmp_path)) == 2
    assert "not the list of cell files the descriptor pins" in capsys.readouterr().err


@pytest.mark.parametrize("change, message", [
    (lambda a: a.obs.rename(index={a.obs.index[1]: a.obs.index[1].upper()}, inplace=True),
     "not a canonical lower-case UUID"),
    (lambda a: a.obs.rename(index={a.obs.index[1]: "not-a-key"}, inplace=True),
     "not a 36-character UUID"),
    (lambda a: a.uns.__setitem__("release_id", "another-release"), "not the pinned one"),
])
def test_a_key_that_is_not_the_releases_stops(tmp_path, domain, capsys, change, message):
    folder = tmp_path / "release"
    base.make_release(folder)
    rewrite(folder / "pancreas" / "112.h5ad", change)
    out = target(tmp_path)
    assert run_export((folder, relist(folder)), domain, out) == 2
    assert message in capsys.readouterr().err and not out.exists()


def test_a_key_that_occurs_twice_stops():
    key = "0f8fad5b-d9cb-469f-a165-70867728950e"
    assert cells.key_bytes([key], "x").tobytes().hex() == key.replace("-", "")
    with pytest.raises(sources.ExportError, match="occurs twice"):
        cells.key_bytes([key, key], "x")


def test_cells_that_disagree_with_the_releases_summaries_stop(tmp_path, domain, capsys):
    folder = tmp_path / "release"
    base.make_release(folder)

    def drop_a_core_cell(adata):
        adata.obs.loc[adata.obs.index[1], "qc_analysis_eligible"] = False

    rewrite(folder / "pancreas" / "0112.h5ad", drop_a_core_cell)
    out = target(tmp_path)
    assert run_export((folder, relist(folder)), domain, out) == 2
    message = capsys.readouterr().err
    assert "donor 0112: the roster records 30 cells, its cell file holds 29 eligible ones" in message
    assert "core cells in the cell file are not the islet table's n_core" in message
    assert "the release records" in message and "measured cells and a mean of" in message
    assert not out.exists()


def test_the_layer_is_held_to_the_releases_class_means(release):
    built = build(release)
    assert built.problems == []
    folder, _ = release
    table = pq.read_table(folder / "donor_markers.parquet").to_pandas()
    table.loc[(table["level"] == "primary") & (table["donor"] == "9001"), "mean_scaled"] += 0.01
    table.to_parquet(folder / "donor_markers.parquet", index=False)
    problems = build(release).problems
    assert problems and all(text.startswith("donor 9001:") for text in problems)


# ---------------------------------------------------------------------------------------------
# verify
# ---------------------------------------------------------------------------------------------

def test_verify_reads_no_partition_whole_and_catches_a_changed_one(release, domain, tmp_path,
                                                                 capsys, monkeypatch):
    out, tables = exported(release, domain, tmp_path)
    whole = []
    real = manifest.read_tables
    monkeypatch.setattr(manifest, "read_tables",
                        lambda folder, entries: whole.extend(entries) or real(folder, entries))
    capsys.readouterr()
    assert run_verify(release, out, "--domain", str(domain)) == 0
    printed = capsys.readouterr().out
    assert "in 3 files, one per donor" in printed and "130 rows" in printed
    assert not any(name.startswith("pc_cells.") for name in whole)

    entry = partitions(tables)["112"]
    path = out / entry["path"]
    table = pq.read_table(path)
    manifest.write_table(table.slice(1), path, plain_columns=cells.PLAIN_COLUMNS,
                         split_columns=cells.SPLIT_COLUMNS)
    assert run_verify(release, out) == 1
    message = capsys.readouterr().err
    assert f"{entry['path']}: sha256 differs from the manifest" in message
    assert f"{entry['path']}: 39 rows, the manifest says 40" in message
    assert "pc_cells: donor 112: 39 rows, the roster records 40 cells" in message


def test_verify_catches_a_missing_partition(release, domain, tmp_path, capsys):
    out, tables = exported(release, domain, tmp_path)
    entry = partitions(tables)["9001"]
    (out / entry["path"]).unlink()
    assert run_verify(release, out) == 1
    message = capsys.readouterr().err
    assert f"{entry['path']}: in the manifest but not in the folder" in message
    assert "pc_cells: its partitions are not one per donor of the roster" in message

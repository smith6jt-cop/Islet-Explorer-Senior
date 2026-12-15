"""Tests for the walkthrough's orchestration: settings, run lock, step ledger, exclusions.

Run with ``python -m pytest analysis/phenocycler/notebooks/raw_workflow``.
"""
import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import walkthrough as W  # noqa: E402


def write_settings(path: Path, run_root: Path, **extra) -> Path:
    source = path.parent / "manifest.json"
    source.write_text("{}")
    payload = {"run_root": str(run_root), "donors": ["6450", "6539"],
               "sources": {"qupath_manifest": str(source)}, **extra}
    path.write_text(json.dumps(payload))
    return path


def test_settings_refuse_placeholders_fixed_methods_and_repo_roots(tmp_path):
    settings = write_settings(tmp_path / "s.json", tmp_path / "run")
    assert W.load_settings(settings).donors == ("6450", "6539")

    write_settings(settings, Path("/path/to/scratch/run"))
    with pytest.raises(W.WalkthroughError, match="placeholder"):
        W.load_settings(settings)

    write_settings(settings, tmp_path / "run",
                   method_overrides={"cell_qc_missing_geometry_policy": "fatal"})
    with pytest.raises(W.WalkthroughError, match="cannot change"):
        W.load_settings(settings)

    write_settings(settings, W.REPO / "analysis" / "scratch-run")
    with pytest.raises(W.WalkthroughError, match="not ignored"):
        W.load_settings(settings)

    write_settings(settings, Path("data/raw_walkthrough/runs/test"))
    assert W.load_settings(settings).run_root == W.REPO / "data/raw_walkthrough/runs/test"

    write_settings(settings, tmp_path / "run", review_donor="6623")
    with pytest.raises(W.WalkthroughError, match="review_donor"):
        W.load_settings(settings)


def test_gpu_setting_is_compute_only_and_outside_the_lock(tmp_path):
    settings = write_settings(tmp_path / "s.json", tmp_path / "run",
                              gpu={"enabled": True, "device": 1})
    loaded = W.load_settings(settings)
    assert (loaded.use_gpu, loaded.gpu_device) == (True, 1)
    assert not {"use_gpu", "gpu_device", "gpu"} & set(loaded.record())
    write_settings(settings, tmp_path / "run", gpu={"enable": True})
    with pytest.raises(W.WalkthroughError, match="gpu"):
        W.load_settings(settings)


def test_a_run_refuses_changed_method_settings(tmp_path, monkeypatch):
    monkeypatch.setenv("MPLX5K_SITE_FILE", str(tmp_path / "run" / "site.json"))
    settings = write_settings(tmp_path / "s.json", tmp_path / "run")
    run = W.open_run(settings)
    assert json.loads((run.root / "site.json").read_text())["data_root"].startswith(str(run.root))
    W.open_run(settings)  # same settings reopen
    write_settings(settings, tmp_path / "run",
                   method_overrides={"cell_qc_min_cell_solidity": 0.6})
    with pytest.raises(W.WalkthroughError, match="new run_root"):
        W.open_run(settings)
    raw = json.loads(settings.read_text())
    raw["method_overrides"] = {}
    raw["sources"]["pln_exports"] = str(tmp_path)
    settings.write_text(json.dumps(raw))
    W.open_run(settings)  # a new source is added to the lock
    assert "pln_exports" in json.loads((run.root / "run_settings.json").read_text())["sources"]
    raw["sources"]["qupath_manifest"] = str(tmp_path / "other.json")
    (tmp_path / "other.json").write_text("{}")
    settings.write_text(json.dumps(raw))
    with pytest.raises(W.WalkthroughError, match="new run_root"):
        W.open_run(settings)


def test_force_moves_outputs_aside_and_marks_later_steps_stale(tmp_path):
    settings = W.load_settings(write_settings(tmp_path / "s.json", tmp_path / "run"))
    run = W.Run(settings)
    run.root.mkdir()
    with pytest.raises(W.WalkthroughError, match="'inputs' is not run"):
        run.begin("ingest")
    for step in ("inputs", "ingest", "geometry_qc"):
        assert run.begin(step)
        run.finish(step)
    (run.data / "cells").mkdir(parents=True)
    (run.data / "cells" / "marker.txt").write_text("old")
    assert not run.begin("ingest")  # complete: skipped without force
    assert run.begin("ingest", force=True)
    assert not (run.data / "cells").exists()
    assert list((run.root / "superseded").glob("ingest-*/data/cells/marker.txt"))
    ledger = run.ledger()
    assert ledger["ingest"]["state"] == "running"
    assert ledger["geometry_qc"]["state"] == "stale"
    with pytest.raises(W.WalkthroughError, match="'ingest' is running"):
        run.require("ingest")


def test_exclusions_are_found_under_the_given_folder_and_checked(tmp_path):
    folder = tmp_path / "exclusions"
    (folder / "donor_id=112").mkdir(parents=True)
    data = folder / "donor_id=112" / "data.parquet"
    data.write_bytes(b"cells")
    digest = hashlib.sha256(b"cells").hexdigest()
    (folder / "manifest.json").write_text(json.dumps({"donors": [{
        "donor_id_native": "0112", "sha256": digest,
        "path": "/old/location/exclusions/donor_id=112/data.parquet"}]}))
    settings = write_settings(tmp_path / "s.json", tmp_path / "run")
    raw = json.loads(settings.read_text())
    raw["donors"] = ["0112", "6450"]
    raw["sources"]["analysis_exclusions"] = str(folder)
    settings.write_text(json.dumps(raw))
    run = W.Run(W.load_settings(settings))
    assert W._exclusion_paths(run) == {"0112": data, "6450": None}
    data.write_bytes(b"changed")
    with pytest.raises(W.WalkthroughError, match="sha256"):
        W._exclusion_paths(run)


def test_the_pln_route_does_not_depend_on_the_pancreas_route(tmp_path):
    assert W.dependents("ingest")[-1] == "embedding"
    assert not {"pln_ingest", "pln_clusters", "pln_typing"} & set(W.dependents("inputs"))
    assert W.dependents("pln_ingest") == ["pln_clusters", "pln_typing", "pln_embedding"]
    run = W.Run(W.load_settings(write_settings(tmp_path / "s.json", tmp_path / "run")))
    run.root.mkdir()
    with pytest.raises(W.WalkthroughError, match="'pln_ingest' is not run"):
        run.begin("pln_clusters")


def test_pln_slides_and_selection_follow_the_node_table(tmp_path):
    exports = tmp_path / "exports"
    exports.mkdir()
    settings = write_settings(tmp_path / "s.json", tmp_path / "run")
    run = W.Run(W.load_settings(settings))
    assert W.pln_slides(run) == {}  # no pln_exports source: no pLN view
    with pytest.raises(W.ScopeError, match="no dedicated pLN slide"):
        W.select(run, "all", "pLN")

    raw = json.loads(settings.read_text())
    raw["sources"]["pln_exports"] = str(exports)
    settings.write_text(json.dumps(raw))
    run = W.Run(W.load_settings(settings))
    slides = W.pln_slides(run)
    # 6539 and 6450 both have a recorded pLN slide; the file name comes from the roster.
    assert set(slides) == {"6450", "6539"}
    assert slides["6450"].parent == exports and slides["6450"].name.startswith("6450pLN")
    assert W.select(run, "6450", "lymph node") == (["6450"], "pln")
    assert W.select(run, "all", "Pancreas") == (["6450", "6539"], "pancreas")
    with pytest.raises(W.ScopeError):
        W.select(run, "6623", "pancreas")
    assert not W.applies("pln", "pancreas", what="REDSEA")


def test_pln_marker_scale_is_the_clusterings(tmp_path, monkeypatch):
    import numpy as np
    import pandas as pd

    frame = pd.DataFrame({"object_id": ["a", "b", "c", "d"],
                          "qc_analysis_eligible": [True, True, True, False],
                          "CD3e": [0.0, 1.0, 3.0, 50.0], "Nucleus__CD3e": [0.0] * 4,
                          "DAPI": [1.0] * 4, "Nucleus__DAPI": [1.0] * 4})
    monkeypatch.setattr(W, "pln_cells", lambda run, donor, columns=None: frame)
    values = W.marker_values(None, "6450", "pln")
    assert list(values.columns) == ["object_id", "CD3e"]  # DAPI is not a phenotype marker
    assert list(values.object_id) == ["a", "b", "c"]  # an ineligible cell is not scaled
    logged = np.log1p([0.0, 1.0, 3.0])
    mad = np.median(np.abs(logged - np.median(logged))) * 1.4826
    assert np.allclose(values.CD3e, np.clip((logged - np.median(logged)) / mad, -5, 10))

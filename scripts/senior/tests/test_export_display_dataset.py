"""The display-dataset exporter, on a synthetic three-donor release built in a temporary folder.

    .venv/bin/python -m pytest scripts/senior/tests/test_export_display_dataset.py -q

Nothing here reads a real release and nothing asserts a biological number: every expected
value is one the fixture wrote. The contract under test is ``docs/DISPLAY_DATASET.md``.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import sys
import uuid
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

SENIOR = Path(__file__).resolve().parents[1]
REPO = SENIOR.parents[1]
SCRIPT = SENIOR / "export_display_dataset.py"


def _load():
    spec = importlib.util.spec_from_file_location("export_display_dataset", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


X = _load()
from display_export import cells, labels, manifest, phenocycler, probe_image, sources  # noqa: E402

RELEASE_ID = "synthetic-release-a"
DATASET_ID = "synthetic-display-1"
COMMIT = "0123456789abcdef0123456789abcdef01234567"
#: Two ids that differ only by a leading zero, and a third. They are three donors.
DONORS = ("112", "0112", "9001")
DISEASE = {"112": "ND", "0112": "AAb+", "9001": "T1D"}
CELLS = {"112": 40, "0112": 30, "9001": 60}
MARKERS = ("INS", "CD3e", "M9")          # the third is one no donor has a measurement of
REGION_NAMES = ("core", "peri", "multiple peri-islet bands", "outside")
CLASSES = ("Alpha", "Exocrine", "T cells")
REGIONS = ("core", "peri")
POOLED = ("pseudotime", "pseudotime_rank", "burden", "cohort_density_rank", "composition_dpt",
          "composition_dpt_rank", "paga_x", "paga_y", "leiden", "rank_k10",
          "previous_core_density_rank", "source_pseudotime_rank", "inflammation_score")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------
# the synthetic release
# ---------------------------------------------------------------------------------------------

def islet_frame() -> pd.DataFrame:
    """Four islets per donor: two fitted, one of them at measured zero; one below the graph's
    support; one whose density was not assessed."""
    rows = []
    for donor in DONORS:
        for i in range(4):
            fitted, assessed = i < 2, i != 3
            immune = 0 if i == 1 else 3 + i
            rows.append({
                "islet_id": f"uuid-{donor}-{i}", "islet_key": f"Islet_{i}", "donor": donor,
                "disease": DISEASE[donor], "core_area_um2": 1000.0 + i, "peri_area_um2": 900.0,
                "combined_area_um2": 1900.0 + i, "n_core": 2 + i, "n_peri": 3,
                "n_core_endocrine": 1, "n_core_immune": min(immune, 2),
                "n_peri_immune": immune - min(immune, 2), "n_combined_immune": immune,
                "core_immune_per_mm2": 10.0 * i, "peri_immune_per_mm2": 5.0 * i,
                "combined_immune_per_mm2": 7.5 * i if assessed else np.nan,
                "density_eligible": assessed,
                "within_donor_density_rank": i / 3 if assessed else np.nan,
                "within_donor_burden": ("Zero" if immune == 0 else "Upper") if assessed else None,
                "donor_graph_exclusion": "" if fitted else "BELOW_SUPPORT",
                # what a release also carries and the display dataset never does
                "pseudotime": 0.1 * i, "pseudotime_rank": 0.2, "burden": "Lower",
                "cohort_density_rank": 0.3, "composition_dpt": 0.4, "composition_dpt_rank": 0.5,
                "paga_x": 1.0, "paga_y": 2.0, "leiden": "3", "rank_k10": 0.6,
                "previous_core_density_rank": 0.7, "source_pseudotime_rank": 0.8,
                "inflammation_score": 0.9,
                "tissue_reference": f"/somewhere/absolute/{donor}.geojson",
            })
    frame = pd.DataFrame(rows).set_index("islet_id", drop=False)
    frame.index.name = "native_islet_uuid"
    for column in ("donor", "disease", "islet_key", "within_donor_burden",
                   "donor_graph_exclusion", "burden", "leiden"):
        frame[column] = frame[column].astype("category")
    return frame


def islet_counts(n: int) -> np.ndarray:
    """core then peri, three classes each. The peri counts of the second donor's islets add up
    to more than that donor's cells: a cell lies in two peri-islet expansions."""
    counts = np.arange(n * 6, dtype="int32").reshape(n, 6) % 7
    second = [i for i in range(n) if i // 4 == 1]
    counts[second, 3:] = 2
    return counts


def cell_frame(donor: str) -> pd.DataFrame:
    """One donor's cells, as its cell file holds them: the cores and peri-islet expansions of
    its four islets (two cells lie in the expansions of two islets each), one endocrine
    cluster, two single endocrine cells, the cells outside every islet, and one detection
    the release does not mark eligible. The islet table's n_core and n_peri describe these."""
    rows = []

    def add(region, islet=None, memberships=0, distance=0.0, object_class=None, object_id=None,
            eligible=True):
        k = len(rows)
        primary = ("Alpha", "Exocrine", "Immune")[0 if region == "core" and k % 3 else k % 3]
        macrophage = primary == "Immune" and k % 2 == 0
        rows.append({
            "object_id": str(uuid.uuid5(uuid.NAMESPACE_OID, f"{donor}-cell-{k}")),
            "x_um": 10.0 + 3.0 * k, "y_um": 500.0 - 2.5 * k,
            "signed_dist_islet_um": distance, "islet_region": region, "islet_id": islet,
            "islet_membership_count": memberships, "endocrine_object_class": object_class,
            "endocrine_object_id": object_id, "primary": primary,
            "detail": primary if primary != "Immune" else "Imm-macrophage" if macrophage else "T-CD4-helper",
            "macrophage_profile": "Macrophage_Gal3+" if macrophage else None,
            "qc_analysis_eligible": eligible, "donor": donor, "disease": DISEASE[donor],
            "first_pass": "Exocrine"})

    for i in range(4):
        islet = f"uuid-{donor}-{i}"
        for _ in range(2 + i):
            add("core", islet, 1, -4.0 - i, "Islet", islet)
        for _ in range(2):
            add("peri", islet, 1, 6.0 + i)
    for _ in range(2):
        add("multiple peri-islet bands", None, 2, 12.0)
    for _ in range(2):
        add("outside", None, 0, 90.0, "EndocrineCluster", f"cluster-{donor}")
    for j in range(2):
        add("outside", None, 0, 150.0 + j, "EndocrineSingle", f"single-{donor}-{j}")
    far = (25.0, 45.0, 70.0, 150.0, 300.0, 450.0)
    while len(rows) < CELLS[donor]:
        add("outside", None, 0, far[len(rows) % len(far)])
    add("outside", None, 0, 33.0, eligible=False)      # never exported, never counted
    frame = pd.DataFrame(rows).set_index("object_id")
    for column in ("islet_region", "islet_id", "endocrine_object_class", "endocrine_object_id",
                   "primary", "detail", "macrophage_profile", "donor", "disease", "first_pass"):
        frame[column] = frame[column].astype("category")
    return frame


def cell_layer(n: int) -> np.ndarray:
    """Scaled values, cell by marker. Every seventh cell has no INS value; no cell has an
    M9 value."""
    k, j = np.meshgrid(np.arange(n), np.arange(len(MARKERS)), indexing="ij")
    layer = (((k * 37 + j * 11) % 100) / 100).astype("float32")
    layer[::7, 0] = np.nan
    layer[:, 2] = np.nan
    return layer


def class_means(donor: str) -> dict[str, tuple[int, int, float]]:
    """class -> (measured cells, positive cells, mean) of INS over the donor's eligible
    cells: what the release's own class-by-marker table records."""
    frame, layer = cell_frame(donor), cell_layer(CELLS[donor] + 1)
    out = {}
    for label in ("Alpha", "Exocrine", "Immune"):
        values = layer[(frame["primary"] == label).to_numpy() & frame["qc_analysis_eligible"].to_numpy(), 0]
        values = values[np.isfinite(values)].astype("float64")
        out[label] = (len(values), int((values >= 0.1).sum()), float(values.mean()))
    return out


def write_cell_files(folder: Path) -> None:
    """The per-donor cell files, the display embedding, and the release's list of them."""
    import anndata

    (folder / "pancreas").mkdir()
    var = pd.DataFrame({"available": [True, True, False]}, index=pd.Index(MARKERS, name="marker"))
    sample = []
    for donor in DONORS:
        frame = cell_frame(donor)
        layer = cell_layer(len(frame))
        adata = anndata.AnnData(X=layer.copy(), obs=frame, var=var)
        adata.layers["typing_scaled"] = layer
        adata.obsm["spatial"] = frame[["x_um", "y_um"]].to_numpy("float32")
        adata.uns["release_id"] = RELEASE_ID
        adata.write_h5ad(folder / "pancreas" / f"{donor}.h5ad")
        sample.append(frame.iloc[[0, 1, 2, len(frame) - 3]])
    obs = pd.concat(sample)
    for column in ("donor", "disease", "primary", "detail", "macrophage_profile"):
        obs[column] = obs[column].astype(str).where(obs[column].notna(), None).astype("category")
    position = np.arange(2 * len(obs), dtype="float32").reshape(-1, 2) / 4
    position[3::4] = np.nan                       # one cell per donor has no position
    obs["umap_status"] = pd.Categorical(np.where(np.isnan(position[:, 0]),
                                                 "missing marker: excluded from UMAP", "complete profile"))
    umap = anndata.AnnData(X=np.zeros((len(obs), len(MARKERS)), "float32"), obs=obs, var=var)
    umap.obsm["X_umap"] = position
    umap.uns["release_id"] = RELEASE_ID
    umap.write_h5ad(folder / "pancreas_umap.h5ad")
    files = [f"pancreas/{d}.h5ad" for d in DONORS] + ["pancreas_umap.h5ad"]
    pd.DataFrame({"file": files, "cells": [CELLS[d] + 1 for d in DONORS] + [len(obs)],
                  "sha256": [sha(folder / f) for f in files]}
                 ).to_csv(folder / "islet_inflammation_cell_files.csv", index=False)


def make_release(folder: Path, *, records: dict | None = None) -> str:
    """Write the synthetic release and return the sha256 of its descriptor."""
    import anndata

    folder.mkdir(parents=True)
    write_cell_files(folder)
    pd.DataFrame({
        "donor": list(DONORS), "disease": [DISEASE[d] for d in DONORS],
        "cells": [CELLS[d] for d in DONORS], "markers": [68, 68, 68],
        "usable_markers": [55, 67, 55], "umap_sample": [9, 9, 9],
        "path": [f"pancreas/{d}.h5ad" for d in DONORS],
    }).to_csv(folder / "pancreas_manifest.csv", index=False)

    counts, markers = [], []
    for donor in DONORS:
        for tissue in ("Pancreas", "pLN"):
            for level, names in (("primary", ("Alpha", "Exocrine", "Immune")),
                                 ("immune_class", ("Imm-T-cell", "Imm-asked-not-acquired"))):
                for label in names:
                    unasked = label == "Imm-asked-not-acquired"
                    counts.append({
                        "level": level, "label": label,
                        "cells": np.nan if unasked else float(CELLS[donor] // 4),
                        "parent_cells": CELLS[donor], "eligible_cells": CELLS[donor],
                        "fraction_tissue": np.nan if unasked else 0.25,
                        "fraction_parent": np.nan if unasked else 0.25,
                        "assessable": not unasked, "comparable": not unasked,
                        "availability": "EMPTY_rule_unavailable" if unasked else "measured",
                        "reason": "the rule names a marker this donor did not acquire" if unasked else "",
                        "tissue": tissue, "donor": donor, "disease": DISEASE[donor]})
                    measured, positive, mean = (class_means(donor)[label] if level == "primary"
                                                else (4, 1, 0.5))
                    markers.append({
                        "level": level, "label": label, "marker": "INS", "n_measured": measured,
                        "n_positive": positive, "mean_scaled": mean,
                        "positive_fraction": positive / measured,
                        "tissue": tissue, "donor": donor, "disease": DISEASE[donor]})
    pd.DataFrame(counts).to_parquet(folder / "donor_counts.parquet", index=False)
    pd.DataFrame(markers).to_parquet(folder / "donor_markers.parquet", index=False)

    obs = islet_frame()
    matrix = islet_counts(len(obs))
    fractions = matrix / np.maximum(matrix.sum(axis=1, keepdims=True), 1)
    fractions[2, :] = np.nan                      # an islet whose composition is unavailable
    var = pd.DataFrame({
        "region": pd.Categorical([r for r in REGIONS for _ in CLASSES]),
        "phenotype": pd.Categorical([c for _ in REGIONS for c in CLASSES]),
    }, index=[f"{r}_{c}" for r in REGIONS for c in CLASSES])
    adata = anndata.AnnData(X=fractions.astype("float64"), obs=obs, var=var)
    adata.layers["counts"] = matrix
    adata.write_h5ad(folder / "pancreas_islets.h5ad")

    fitted = obs["donor_graph_exclusion"].astype(str) == ""
    pd.DataFrame({
        "islet_id": obs["islet_id"].to_numpy(), "donor": obs["donor"].astype(str).to_numpy(),
        "disease": obs["disease"].astype(str).to_numpy(),
        "combined_immune_per_mm2": obs["combined_immune_per_mm2"].to_numpy(),
        "composition_dpt": 0.4,
        "graph_exclusion": obs["donor_graph_exclusion"].astype(str).to_numpy(),
        "graph_cluster": np.where(fitted, "0", None),
        "graph_x": np.where(fitted, 1.5, np.nan), "graph_y": np.where(fitted, -1.5, np.nan),
        "graph_dpt": np.where(fitted, 0.5, np.nan), "graph_root": False,
    }).to_parquet(folder / "donor_islet_trajectory_points.parquet", index=False)
    pd.DataFrame({
        "graph_cluster": ["0"] * 3, "graph_x": [0.0] * 3, "graph_y": [0.0] * 3,
        "n_islets": [2] * 3, "median_dpt": [0.5] * 3, "median_density": [1.0] * 3,
        "donor": list(DONORS), "is_root_cluster": [True] * 3,
    }).to_parquet(folder / "donor_islet_trajectory_nodes.parquet", index=False)
    pd.DataFrame({
        "donor": list(DONORS), "source": ["0"] * 3, "target": ["0"] * 3,
        "connectivity": [1.0] * 3, "in_tree": [True] * 3,
    }).to_parquet(folder / "donor_islet_trajectory_edges.parquet", index=False)

    own = {"donors": len(DONORS), "pancreas_cells": sum(CELLS.values()), "islets": len(obs),
           "fitted_islets": int(fitted.sum()), "zero_immune_islets": len(DONORS)}
    own.update(records or {})
    (folder / "islet_inflammation_method.json").write_text(
        json.dumps({"zero_immune_islets": own.pop("zero_immune_islets")}))
    listing = "islet_inflammation_cell_files.csv"
    (folder / "typing_release.json").write_text(
        json.dumps({"release_id": RELEASE_ID, "method": "synthetic", **own,
                    "islet_inflammation_order": {
                        "cell_file_manifest": listing,
                        "cell_file_manifest_sha256": sha(folder / listing)}}, indent=2))
    return sha(folder / "typing_release.json")


#: Every label the synthetic release carries -> the label sets it is declared for.
PC_LABELS = {
    "Alpha": ["pc_primary", "pc_detail", "pc_islet_class"],
    "Exocrine": ["pc_primary", "pc_detail", "pc_islet_class"],
    "Immune": ["pc_primary"], "T cells": ["pc_islet_class"],
    "Imm-T-cell": ["pc_immune_class"], "Imm-asked-not-acquired": ["pc_immune_class"],
    "T-CD4-helper": ["pc_detail"], "Imm-macrophage": ["pc_detail"],
    "Macrophage_Gal3+": ["pc_macrophage_profile"],
    "core": ["pc_islet_region"], "peri": ["pc_islet_region"],
    "multiple peri-islet bands": ["pc_islet_region"], "outside": ["pc_islet_region"],
    "Islet": ["pc_object_class"], "EndocrineCluster": ["pc_object_class"],
    "EndocrineSingle": ["pc_object_class"],
    "complete profile": ["pc_umap_status"],
    "missing marker: excluded from UMAP": ["pc_umap_status"]}


def write_domain(path: Path, *, drop: str | None = None) -> Path:
    declared = PC_LABELS
    lines = ["labels:"]
    for name, sets in declared.items():
        if name == drop:
            continue
        lines.append(f'  - {{name: "{name}", display: "{name} shown", color: "#123456", '
                     f"sets: [{', '.join(sets)}]}}")
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.fixture()
def release(tmp_path):
    folder = tmp_path / "release"
    return folder, make_release(folder)


@pytest.fixture()
def domain(tmp_path):
    return write_domain(tmp_path / "synthetic_domain.yml")


@pytest.fixture(autouse=True)
def clean_commit(monkeypatch):
    monkeypatch.setattr(manifest, "git_state", lambda: (COMMIT, False))


def source_argument(release) -> str:
    folder, digest = release
    return f"phenocycler={folder},{RELEASE_ID},{digest}"


def run_export(release, domain, out: Path, *extra: str) -> int:
    return X.main(["export", "--source", source_argument(release), "--domain", str(domain),
                   "--dataset-id", DATASET_ID, "--out", str(out),
                   "--status-note", "synthetic: nobody has accepted it",
                   "--viewer-note", "images are not on the site yet", *extra])


def run_verify(release, out: Path, *extra: str) -> int:
    return X.main(["verify", str(out), "--source", source_argument(release), *extra])


def target(tmp_path: Path, name: str = "staging") -> Path:
    return tmp_path / name / DATASET_ID / "data"


def tables_of(out: Path) -> dict[str, pa.Table]:
    return {p.stem: pq.read_table(p) for p in sorted((out / "tables").glob("*.parquet"))}


# ---------------------------------------------------------------------------------------------
# what is written
# ---------------------------------------------------------------------------------------------

def test_an_export_holds_the_contracts_layout_and_verifies(release, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    files = sorted(p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file())
    per_donor = [name for name in files if name.startswith("tables/pc_cells/")]
    assert len(per_donor) == len(DONORS)
    assert [name for name in files if name not in per_donor] == [
        "about/phenocycler.json", "images/range-probe.ome.tiff", "manifest.json",
        "tables/pc_cell_umap.parquet",
        "tables/pc_donor_composition.parquet", "tables/pc_donor_markers.parquet",
        "tables/pc_donors.parquet", "tables/pc_endocrine_objects.parquet",
        "tables/pc_islet_composition.parquet", "tables/pc_islet_markers.parquet",
        "tables/pc_islets.parquet", "tables/pc_neighborhood_counts.parquet",
        "tables/pc_trajectory_edges.parquet",
        "tables/pc_trajectory_nodes.parquet", "tables/pc_trajectory_points.parquet"]
    assert sha(out / "about/phenocycler.json") == release[1]
    document = json.loads((out / "manifest.json").read_text())
    assert list(document) == ["schema_version", "git_commit", "git_dirty", "expected_images", "display"]
    assert (document["schema_version"], document["git_commit"], document["git_dirty"],
            document["expected_images"]) == (1, COMMIT, False, 1)
    display = document["display"]
    assert list(display) == ["schema", "dataset_id", "domain", "viewer", "releases", "tables",
                             "label_sets", "files"]
    assert display["domain"] == domain.name and display["dataset_id"] == DATASET_ID
    assert display["viewer"] == {"backend": "none", "note": "images are not on the site yet",
                                 "layers": []}
    entry = display["releases"]["phenocycler"]
    assert list(entry) == ["release_id", "modality", "status", "status_note", "descriptor",
                           "descriptor_sha256", "counts", "layers"]
    assert entry["release_id"] == RELEASE_ID and entry["status"] == "provisional"
    assert entry["status_note"] == "synthetic: nobody has accepted it"
    assert entry["counts"] == {"donors": 3, "cells": 130, "islets": 12, "fitted_islets": 6,
                               "zero_immune_islets": 3}
    for name, item in display["tables"].items():
        assert list(item) == ["path", "sha256", "rows", "release", "unit", "columns", "source",
                              "source_sha256"] + (
            ["partition_of", "partition", "bytes"] if item["path"] in per_donor else [])
        assert sha(out / item["path"]) == item["sha256"]
        assert sha(release[0] / item["source"]) == item["source_sha256"]
    assert display["label_sets"] == {
        "pc_detail": ["Alpha", "Exocrine", "Imm-macrophage", "T-CD4-helper"],
        "pc_immune_class": ["Imm-T-cell", "Imm-asked-not-acquired"],
        "pc_islet_class": ["Alpha", "Exocrine", "T cells"],
        "pc_islet_region": ["core", "multiple peri-islet bands", "outside", "peri"],
        "pc_macrophage_profile": ["Macrophage_Gal3+"],
        "pc_object_class": ["EndocrineCluster", "EndocrineSingle", "Islet"],
        "pc_primary": ["Alpha", "Exocrine", "Immune"],
        "pc_umap_status": ["complete profile", "missing marker: excluded from UMAP"]}
    capsys.readouterr()
    assert run_verify(release, out, "--domain", str(domain)) == 0
    printed = capsys.readouterr().out
    assert "verify: OK" in printed
    assert re.search(r"islets at measured zero\s+3\s+3\s+3\s+same", printed)


def test_a_second_export_gives_identical_bytes(release, domain, tmp_path):
    first, second = target(tmp_path, "a"), target(tmp_path, "b")
    assert run_export(release, domain, first) == 0
    assert run_export(release, domain, second) == 0
    one = {p.relative_to(first).as_posix(): sha(p) for p in first.rglob("*") if p.is_file()}
    two = {p.relative_to(second).as_posix(): sha(p) for p in second.rglob("*") if p.is_file()}
    assert one == two and "manifest.json" in one


def test_the_output_holds_no_absolute_path_timestamp_or_host(release, domain, tmp_path):
    import socket

    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    for path in out.rglob("*"):
        if path.is_file():
            data = path.read_bytes()
            assert str(tmp_path).encode() not in data, path.name
            assert b"/somewhere/absolute" not in data, path.name
            assert socket.gethostname().encode() not in data, path.name
    assert b"pandas" not in (out / "tables/pc_islets.parquet").read_bytes()


def test_only_the_contracts_columns_are_exported(release, domain, tmp_path):
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    tables = tables_of(out)
    assert tables["pc_donors"].column_names == list(phenocycler.DONORS_COLUMNS)
    assert tables["pc_donor_composition"].column_names == list(phenocycler.COMPOSITION_COLUMNS)
    assert tables["pc_donor_markers"].column_names == list(phenocycler.MARKERS_COLUMNS)
    assert tables["pc_islets"].column_names == list(phenocycler.ISLETS_COLUMNS)
    assert tables["pc_islet_composition"].column_names == [
        "islet_id", "donor", "region", "phenotype", "cells"]
    assert tables["pc_trajectory_points"].column_names == list(phenocycler.POINTS_COLUMNS)
    for name, table in tables.items():
        assert not set(table.column_names) & set(POOLED), name
        assert not phenocycler.never_exported(table.column_names), name
        assert "tissue" not in table.column_names
    # the release's own `source` / `target` edge columns are data, not a provenance field
    assert tables["pc_trajectory_edges"].column_names == [
        "donor", "source", "target", "connectivity", "in_tree"]
    assert set(POOLED) <= set(phenocycler.NEVER_EXPORTED) | {
        c for c in POOLED if c.startswith(phenocycler.NEVER_EXPORTED_PREFIXES)}


def test_a_table_of_all_columns_refuses_a_pooled_one(release, tmp_path):
    folder, _ = release
    path = folder / "donor_islet_trajectory_nodes.parquet"
    pq.write_table(pq.read_table(path).append_column("pseudotime", pa.array([0.1] * 3)), path)
    with pytest.raises(sources.ExportError, match="never exported"):
        phenocycler.build(sources.PinnedSource(sources.parse_source(source_argument(release))))


def test_rows_are_copied_and_only_the_pancreas_rows(release, domain, tmp_path):
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    tables = tables_of(out)
    source = pd.read_parquet(release[0] / "donor_counts.parquet")
    kept = source[source["tissue"] == "Pancreas"][list(phenocycler.COMPOSITION_COLUMNS)]
    pd.testing.assert_frame_equal(
        tables["pc_donor_composition"].to_pandas().reset_index(drop=True),
        kept.reset_index(drop=True), check_dtype=False)
    assert tables["pc_donor_markers"].num_rows == 3 * 5
    points = pd.read_parquet(release[0] / "donor_islet_trajectory_points.parquet")
    pd.testing.assert_frame_equal(
        tables["pc_trajectory_points"].to_pandas(),
        points[list(phenocycler.POINTS_COLUMNS)], check_dtype=False)


def test_a_missing_measurement_stays_missing(release, domain, tmp_path):
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    tables = tables_of(out)
    composition = tables["pc_donor_composition"].to_pandas()
    unasked = composition[composition["label"] == "Imm-asked-not-acquired"]
    assert len(unasked) == 3 and unasked["cells"].isna().all()
    assert set(unasked["availability"]) == {"EMPTY_rule_unavailable"}
    assert set(unasked["reason"]) == {"the rule names a marker this donor did not acquire"}
    islets = tables["pc_islets"]
    assert islets["combined_immune_per_mm2"].null_count == 3
    assert islets["within_donor_burden"].null_count == 3
    long = tables["pc_islet_composition"]
    assert "fraction" not in long.column_names       # the file's X is not a proportion
    assert long["cells"].null_count == 0
    points = tables["pc_trajectory_points"].to_pandas()
    assert points["graph_dpt"].isna().sum() == 6 and (points["graph_dpt"] != 0).all()


def test_peri_counts_are_left_as_memberships(release, domain, tmp_path):
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    long = tables_of(out)["pc_islet_composition"].to_pandas()
    matrix = islet_counts(12)
    assert long["cells"].tolist() == matrix.reshape(-1).tolist()
    assert long["region"].tolist() == [r for r in REGIONS for _ in CLASSES] * 12
    assert long["phenotype"].tolist() == [c for _ in REGIONS for c in CLASSES] * 12
    assert long["islet_id"].tolist() == [f"uuid-{d}-{i}" for d in DONORS for i in range(4)
                                         for _ in range(6)]
    second = long[(long["donor"] == "0112") & (long["region"] == "peri")]
    assert second["cells"].sum() == 24                   # each islet's own count, never merged


def test_donor_ids_differing_by_a_leading_zero_stay_two_donors(release, domain, tmp_path):
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    for name, table in tables_of(out).items():
        assert pa.types.is_string(table.schema.field("donor").type), name
        assert set(table["donor"].to_pylist()) == set(DONORS), name
    donors = tables_of(out)["pc_donors"].to_pandas().set_index("donor")
    assert donors.loc["112", "cells"] == 40 and donors.loc["0112", "cells"] == 30


# ---------------------------------------------------------------------------------------------
# what stops an export
# ---------------------------------------------------------------------------------------------

def test_a_changed_descriptor_stops_before_anything_is_written(release, domain, tmp_path, capsys):
    folder, _ = release
    descriptor = folder / "typing_release.json"
    descriptor.write_text(descriptor.read_text() + "\n")
    out = target(tmp_path)
    assert run_export(release, domain, out) == 2
    assert "the pin is" in capsys.readouterr().err
    assert not out.exists() and not out.with_name("data.partial").exists()


def test_a_release_id_other_than_the_pinned_one_stops(release, domain, tmp_path, capsys):
    folder, digest = release
    out = target(tmp_path)
    code = X.main(["export", "--source", f"phenocycler={folder},another-release,{digest}",
                   "--domain", str(domain), "--dataset-id", DATASET_ID, "--out", str(out),
                   "--status-note", "n", "--viewer-note", "v"])
    assert code == 2 and "declares release_id" in capsys.readouterr().err and not out.exists()


def test_a_source_file_that_changes_after_it_was_read_stops(release):
    source = sources.PinnedSource(sources.parse_source(source_argument(release)))
    phenocycler.build(source)
    source.recheck()
    with open(release[0] / "donor_markers.parquet", "ab") as handle:
        handle.write(b"x")
    with pytest.raises(sources.ExportError, match="donor_markers.parquet"):
        source.recheck()


def test_a_change_during_the_export_leaves_no_folder(release, domain, tmp_path, monkeypatch):
    real = X.write_dataset

    def write_then_touch(folder, *args, **kwargs):
        document = real(folder, *args, **kwargs)
        with open(release[0] / "pancreas_manifest.csv", "a") as handle:
            handle.write("\n")
        return document

    monkeypatch.setattr(X, "write_dataset", write_then_touch)
    out = target(tmp_path)
    assert run_export(release, domain, out) == 2
    assert not out.exists() and not out.with_name("data.partial").exists()


def test_totals_are_held_to_the_releases_own_records(tmp_path, domain, capsys):
    folder = tmp_path / "release"
    digest = make_release(folder, records={"fitted_islets": 7})
    out = target(tmp_path)
    assert run_export((folder, digest), domain, out) == 2
    assert "fitted islets: the release records 7, the tables hold 6" in capsys.readouterr().err
    assert not out.exists()


def test_an_undeclared_label_fails_the_export(release, tmp_path, capsys):
    short = write_domain(tmp_path / "short_domain.yml", drop="T cells")
    out = target(tmp_path)
    assert run_export(release, short, out) == 2
    assert "pc_islet_class: T cells" in capsys.readouterr().err and not out.exists()
    assert run_export(release, short, out, "--allow-undeclared-labels", "--production") == 2
    assert "--production refuses" in capsys.readouterr().err and not out.exists()
    assert run_export(release, short, out, "--allow-undeclared-labels") == 0
    assert run_verify(release, out, "--domain", str(short)) == 1


def test_a_label_declared_for_another_set_is_not_declared_for_this_one(tmp_path):
    path = tmp_path / "d.yml"
    path.write_text('labels:\n  - {name: A, display: A, color: "#000000", sets: [one]}\n')
    assert labels.undeclared({"one": ["A"], "two": ["A"]}, labels.declared_labels(path)) == ["two: A"]
    path.write_text('labels:\n  - {name: A, display: A, sets: [one]}\n')
    with pytest.raises(sources.ExportError, match="lacks color"):
        labels.declared_labels(path)


def test_an_excluded_donor_is_removed_and_the_removal_is_named(release, domain, tmp_path,
                                                             monkeypatch, capsys):
    asked = []

    def excluded(donor, platform):
        asked.append(platform)
        return donor == "9001"

    monkeypatch.setattr(phenocycler, "excluded_on_platform", excluded)
    built = phenocycler.build(sources.PinnedSource(sources.parse_source(source_argument(release))))
    assert built.removed == ["9001"] and set(asked) == {"phenocycler"}
    for name, item in built.tables.items():
        if item.partition_of is None:
            assert set(item.table["donor"].to_pylist()) == {"112", "0112"}, name
    assert {item.partition for item in built.tables.values() if item.partition_of} == {"112", "0112"}
    assert built.tables["pc_islets"].table.num_rows == 8
    # the release's records still count the removed donor, so the export says so and stops
    out = target(tmp_path)
    assert run_export(release, domain, out) == 2
    message = capsys.readouterr().err
    assert "removed by the central exclusion on phenocycler: 9001" in message
    assert "donors: the release records 3, the tables hold 2" in message
    assert not out.exists()


def test_an_excluded_donor_in_a_written_dataset_fails_verification(release, domain, tmp_path,
                                                                 monkeypatch, capsys):
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    assert run_verify(release, out) == 0
    monkeypatch.setattr(phenocycler, "excluded_on_platform", lambda d, p: d == "0112")
    capsys.readouterr()
    assert run_verify(release, out) == 1
    assert "centrally excluded donor(s) are in the tables: 0112" in capsys.readouterr().err


def test_the_exclusion_is_asked_of_the_cohort_module_in_its_own_spelling():
    core = str(REPO / "core" / "multiplex5000")
    if core not in sys.path:
        sys.path.insert(0, core)
    from multiplex5000 import cohort

    assert phenocycler.PLATFORM in cohort.PLATFORMS
    assert sources.excluded_on_platform("not-a-donor", phenocycler.PLATFORM) is False
    for donor in cohort.DONOR_EXCLUSIONS:
        assert sources.excluded_on_platform(donor, phenocycler.PLATFORM) == \
            cohort.excluded_on(donor, phenocycler.PLATFORM)
    with pytest.raises(ValueError):
        sources.excluded_on_platform("not-a-donor", "PhenoCycler")


def test_export_refuses_a_target_that_holds_anything(release, domain, tmp_path, capsys):
    out = target(tmp_path)
    out.mkdir(parents=True)
    (out / "left-over.txt").write_text("x")
    assert run_export(release, domain, out) == 2
    assert "exists and is not empty" in capsys.readouterr().err
    assert sorted(p.name for p in out.iterdir()) == ["left-over.txt"]
    elsewhere = tmp_path / "staging" / "not-the-id" / "data"
    assert run_export(release, domain, elsewhere) == 2 and not elsewhere.exists()


def test_a_dirty_tree_is_refused_and_allow_dirty_is_marked(release, domain, tmp_path,
                                                         monkeypatch, capsys):
    monkeypatch.setattr(manifest, "git_state", lambda: (COMMIT, True))
    out = target(tmp_path)
    assert run_export(release, domain, out) == 2 and not out.exists()
    assert run_export(release, domain, out, "--allow-dirty", "--production") == 2
    assert run_export(release, domain, out, "--allow-dirty") == 0
    assert json.loads((out / "manifest.json").read_text())["git_dirty"] is True
    capsys.readouterr()
    assert run_verify(release, out) == 1
    assert "git_dirty is not false" in capsys.readouterr().err
    assert run_verify(release, out, "--allow-dirty") == 0


def test_git_state_names_a_commit_of_this_checkout(monkeypatch):
    monkeypatch.undo()
    commit, dirty = manifest.git_state()
    assert re.fullmatch(r"[0-9a-f]{40}", commit) and isinstance(dirty, bool)


def test_plan_writes_nothing(release, domain, tmp_path, capsys):
    out = target(tmp_path)
    before = sorted(p for p in tmp_path.rglob("*"))
    code = X.main(["plan", "--source", source_argument(release), "--domain", str(domain),
                   "--out", str(out)])
    printed = capsys.readouterr().out
    assert code == 0 and "nothing was written" in printed
    assert "tables/pc_islet_composition.parquet" in printed and "72 rows" in printed
    assert sorted(p for p in tmp_path.rglob("*")) == before


# ---------------------------------------------------------------------------------------------
# verify
# ---------------------------------------------------------------------------------------------

def test_verify_catches_a_modified_table(release, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    path = out / "tables/pc_islets.parquet"
    table = pq.read_table(path)
    manifest.write_table(table.slice(0, table.num_rows - 1), path)
    capsys.readouterr()
    assert run_verify(release, out) == 1
    message = capsys.readouterr().err
    assert "tables/pc_islets.parquet: sha256 differs from the manifest" in message
    assert "pc_islets: 11 rows, the manifest says 12" in message
    assert "islets: release record 12, exported tables 11" in message


def test_verify_catches_a_stray_file_a_changed_pin_and_a_changed_source(release, domain, tmp_path,
                                                                      capsys):
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    (out / "tables" / "extra.parquet").write_bytes(b"")
    assert run_verify(release, out) == 1
    assert "tables/extra.parquet: in the folder but not in the manifest" in capsys.readouterr().err
    (out / "tables" / "extra.parquet").unlink()
    with open(release[0] / "donor_counts.parquet", "ab") as handle:
        handle.write(b"x")
    assert run_verify(release, out) == 1
    assert "donor_counts.parquet changed since the export" in capsys.readouterr().err
    assert X.main(["verify", str(out), "--source",
                   f"phenocycler={release[0]},{RELEASE_ID},{'0' * 64}"]) == 1
    assert "the pin is" in capsys.readouterr().err


def test_verify_catches_a_rewritten_manifest_count(release, domain, tmp_path, capsys):
    out = target(tmp_path)
    assert run_export(release, domain, out) == 0
    path = out / "manifest.json"
    document = json.loads(path.read_text())
    document["display"]["releases"]["phenocycler"]["counts"]["cells"] += 1
    path.write_bytes(manifest.dumps(document))
    assert run_verify(release, out) == 1
    assert "cells: release record 130, exported tables 130, manifest 131" in capsys.readouterr().err


# ---------------------------------------------------------------------------------------------
# the probe image, and what the code may not name
# ---------------------------------------------------------------------------------------------

def test_the_probe_image_is_a_small_synthetic_ome_tiff_of_zeros():
    tifffile = pytest.importorskip("tifffile")
    import io

    data = probe_image.probe_bytes()
    assert data == probe_image.probe_bytes()
    with tifffile.TiffFile(io.BytesIO(data)) as tif:
        assert tif.is_ome
        assert "synthetic range-request test file; not tissue" in tif.ome_metadata
        pixels = tif.asarray()
    assert pixels.shape == (64, 64) and pixels.dtype == np.uint8 and not pixels.any()


def test_the_exporter_names_no_release_donor_or_cohort_size():
    """Sources are arguments. The ids below are the pinned release's and its roster's, kept
    here -- in the test -- precisely so they can be looked for in the code."""
    release_id = "io60-phenocycler-20261113-no-epcam"
    roster = ("112", "115", "0112", "6347", "6374", "6380", "6436", "6442", "6450", "6457",
              "6461", "6476", "6482", "6493", "6505", "6512", "6521", "6523", "6533", "6534",
              "6539", "6551", "6566", "6579", "6580", "6591", "6593", "6618", "6623")
    files = [SCRIPT, *sorted((SENIOR / "display_export").glob("*.py"))]
    assert len(files) >= 6
    for path in files:
        text = path.read_text()
        assert release_id not in text and "io60" not in text.lower(), path.name
        assert not re.search(r"(?<![0-9A-Za-z_.#])25(?![0-9A-Za-z_.])", text), \
            f"{path.name} writes the cohort size"
        for donor in roster:
            assert not re.search(rf"(?<![0-9A-Za-z_.#]){donor}(?![0-9A-Za-z_.])", text), \
                f"{path.name} names donor {donor}"
        for word in ("polygon", "ring", "arm", "bake-off"):
            assert not re.search(rf"\b{word}\b", text, re.IGNORECASE), f"{path.name}: {word}"

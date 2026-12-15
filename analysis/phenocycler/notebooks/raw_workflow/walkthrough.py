"""Shared setup for the raw QuPath -> candidate typing walkthrough notebooks.

The notebooks call MultiPlex5000's own code one step at a time, so every value they show was
made by the same functions the producers use. Each tissue has its own declared route:

* **pancreas slides**: Stage 03 (ingest, geometry QC, REDSEA, expression), Stage 05 (UniFORM
  normalization) and the Stage 06 pancreas typing runner;
* **dedicated pLN slides**: ``scripts/pln/ingest_pln_cells.py`` (ingest and geometry
  eligibility), ``scripts/pln/cluster_pln.py`` (per-section clusters) and
  ``scripts/typing/build_pln_immune_pheno.py`` (the declared pLN x PhenoCycler typing).

This module only orchestrates: it isolates a scratch run, records what each step read and
wrote, and refuses to mix outputs made under different settings. It contains no measurement or
typing rule. Every view function takes ``donors=`` (one donor, a list or ``"all"``) and
``tissue=`` (``"pancreas"`` or ``"pln"``); a choice only selects what is shown.

A run lives under one ``run_root`` that nothing else writes to::

    run_root/
      run_settings.json        donors, sources, method overrides (fixed for the run)
      steps.json               which steps finished, when, and which are stale
      site.json                the MultiPlex5000 site file this run uses (generated)
      inputs/                  the donor subset of the QuPath manifest, own-compartment registry
      data/                    cells, geometry_qc, redsea, expression, availability (Stage 03)
      normalization/           scales.csv, shifts.json, aligned/ (Stage 05)
      typing/                  geometry/, scale, pancreas/ (Stage 06 runner)
      embedding/               the pancreas expression-only UMAP sample
      pln/                     exports/, cells_pln/, clusters/, pheno/ (the pLN route)
      embedding_pln/           the pLN expression-only UMAP sample
      superseded/              outputs moved aside by ``force=True``

Changing a method setting needs a new ``run_root``; ``compare_*`` helpers then compare the two
runs on the same ``object_id`` keys.
"""
from __future__ import annotations

import contextlib
import dataclasses
import hashlib
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
PACKAGE_ROOT = REPO / "core" / "multiplex5000"
CONFIG_INI = PACKAGE_ROOT / "config.ini"
TYPING_SCRIPTS = PACKAGE_ROOT / "scripts" / "typing"
PLN_SCRIPTS = PACKAGE_ROOT / "scripts" / "pln"
#: Which donor each dedicated pLN slide belongs to (hand-recorded), and each slide's export name.
PLN_NODES = REPO / "core" / "phenocycler" / "data" / "integration" / "pln_node_annotations.csv"
PLN_EXPORT_ROSTER = PACKAGE_ROOT / "sites" / "pln_qupath_exports_v3.csv"

sys.path.insert(0, str(HERE.parent))
import scope  # noqa: E402  (analysis/phenocycler/notebooks/scope.py)

ScopeError = scope.ScopeError

STEPS = ("inputs", "ingest", "geometry_qc", "redsea", "expression", "normalization",
         "typing", "embedding", "pln_ingest", "pln_clusters", "pln_typing", "pln_embedding")
#: What each step needs finished first. The pLN route does not read the pancreas route.
DEPENDS = {
    "inputs": (), "ingest": ("inputs",), "geometry_qc": ("ingest",),
    "redsea": ("geometry_qc",), "expression": ("redsea",), "normalization": ("expression",),
    "typing": ("normalization",), "embedding": ("typing",),
    "pln_ingest": (), "pln_clusters": ("pln_ingest",), "pln_typing": ("pln_clusters",),
    "pln_embedding": ("pln_typing",),
}
STEP_OUTPUTS = {
    "inputs": ("inputs",),
    "ingest": ("data/cells", "data/panel_availability.json", "data/ingest_rejects.parquet"),
    "geometry_qc": ("data/geometry_qc",),
    "redsea": ("data/redsea", "data/scratch"),
    "expression": ("data/expression", "data/availability", "data/audit",
                   "tables/nucleus_admission.csv", "tables/markers_before_after.csv"),
    "normalization": ("normalization",),
    "typing": ("typing",),
    "embedding": ("embedding",),
    "pln_ingest": ("pln/exports", "pln/cells_pln", "pln/cells_pln_ingest_report.json",
                   "pln/tmp"),
    "pln_clusters": ("pln/clusters",),
    "pln_typing": ("pln/pheno",),
    "pln_embedding": ("embedding_pln",),
}

#: Sources each step reads, as named in the settings file.
SOURCES_BY_STEP = {
    "inputs": ("qupath_manifest",),
    "expression": ("analysis_exclusions",),
    "normalization": ("uniform_checkout", "normalization_references", "pln_blocks",
                      "pancreas_annotations"),
    "typing": ("typing_export_root", "typing_registry_log", "donor_acquisition_runs"),
    "pln_ingest": ("pln_exports",),
}
OPTIONAL_SOURCES = ("normalization_usability", "pln_exports")

#: Method settings a run may change, by ``PipelineConfig`` attribute, and the first step they
#: affect. Anything not listed (nucleus admission, cohort exclusion, REDSEA's mass-conserving
#: normalization) is fixed.
ADJUSTABLE = {
    "cells_min_cell_area": "ingest",
    "cell_qc_min_cell_area": "geometry_qc",
    "cell_qc_max_area_median_multiple": "geometry_qc",
    "cell_qc_min_cell_solidity": "geometry_qc",
    "cell_qc_min_raster_area_ratio": "geometry_qc",
    "cell_qc_max_raster_area_ratio": "geometry_qc",
    "cell_qc_no_cytoplasm_nc_ratio": "geometry_qc",
    "cell_qc_duplicate_radius_um": "geometry_qc",
    "cell_qc_duplicate_area_tol": "geometry_qc",
    "cell_qc_duplicate_policy": "geometry_qc",
    "redsea_downsample": "redsea",
    "redsea_edge_radius": "redsea",
    "redsea_comp_mode": "redsea",
    "redsea_alpha": "redsea",
    "redsea_gap_bridge": "redsea",
    "redsea_despeckle": "redsea",
    "redsea_exclude_no_spillover": "redsea",
}


class WalkthroughError(RuntimeError):
    """A setting, input or earlier step does not allow this step to run."""


def dependents(step: str) -> list[str]:
    """Every step that reads ``step``'s outputs, directly or through another step."""
    found: list[str] = []
    frontier = [step]
    while frontier:
        current = frontier.pop()
        for name in STEPS:
            if current in DEPENDS[name] and name not in found:
                found.append(name)
                frontier.append(name)
    return [s for s in STEPS if s in found]


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


# ------------------------------------------------------------------------------ settings ----
@dataclasses.dataclass(frozen=True)
class Settings:
    run_root: Path
    donors: tuple[str, ...]
    review_donor: str
    sources: dict
    method_overrides: dict
    jobs: int = 1
    seed: int = 0
    #: Optional GPU use. A compute choice, not a method setting: REDSEA's CuPy path gives the
    #: same values as NumPy (``multiplex5000.gpu``), so it is not part of the settings lock;
    #: the backend each step actually used is written to steps.json.
    use_gpu: bool = False
    gpu_device: int = 0

    def record(self) -> dict:
        return {"donors": list(self.donors), "review_donor": self.review_donor,
                "sources": {k: str(v) for k, v in sorted(self.sources.items())},
                "method_overrides": dict(sorted(self.method_overrides.items())),
                "seed": self.seed}


def _resolve(value: str) -> Path:
    """An absolute path as given; a relative one from the repository root."""
    path = Path(value).expanduser()
    return path if path.is_absolute() else (REPO / path).resolve()


def _git_ignored(path: Path) -> bool:
    result = subprocess.run(["git", "-C", str(REPO), "check-ignore", "-q", "--no-index",
                             str(path)], capture_output=True)
    return result.returncode == 0


def load_settings(path: Path | str) -> Settings:
    """Read and check a settings file made from ``walkthrough.example.json``."""
    path = Path(path).expanduser()
    if not path.is_file():
        raise WalkthroughError(
            f"No settings file at {path.resolve()}. Copy walkthrough.example.json to "
            "walkthrough.json beside the notebooks and fill in your paths.")
    raw = json.loads(path.read_text())
    missing = [k for k in ("run_root", "donors", "sources") if k not in raw]
    if missing:
        raise WalkthroughError(f"{path}: missing {missing}")
    if any("/path/to/" in str(v) for v in [raw["run_root"], *raw["sources"].values()]):
        raise WalkthroughError(f"{path}: replace every /path/to/ placeholder with a real path")
    donors = tuple(str(d) for d in raw["donors"])
    if not donors or len(donors) != len(set(donors)):
        raise WalkthroughError("donors must be a nonempty list without repeats")
    review = str(raw.get("review_donor", donors[0]))
    if review not in donors:
        raise WalkthroughError(f"review_donor {review} is not one of the run's donors")
    overrides = dict(raw.get("method_overrides", {}))
    unknown = sorted(set(overrides) - set(ADJUSTABLE))
    if unknown:
        raise WalkthroughError(f"method_overrides cannot change {unknown}; adjustable settings "
                               f"are {sorted(ADJUSTABLE)}")
    run_root = _resolve(raw["run_root"])
    if REPO in (run_root, *run_root.parents) and not _git_ignored(run_root):
        raise WalkthroughError(f"run_root {run_root} is inside the Git checkout but not ignored "
                               "by Git; outputs are private and large. Use a folder under the "
                               "checkout's data/ (for example data/raw_walkthrough/runs/run-01) "
                               "or one outside the checkout")
    sources = {k: _resolve(v) for k, v in raw["sources"].items()}
    gpu = raw.get("gpu", {})
    if not isinstance(gpu, dict) or set(gpu) - {"enabled", "device"}:
        raise WalkthroughError('gpu must look like {"enabled": false, "device": 0}')
    return Settings(run_root, donors, review, sources, overrides,
                    int(raw.get("jobs", 1)), int(raw.get("seed", 0)),
                    bool(gpu.get("enabled", False)), int(gpu.get("device", 0)))


def gpu_status(settings: Settings) -> dict:
    """What the GPU option would do in this kernel: requested, CuPy visible, devices."""
    from multiplex5000.gpu import gpu_available

    info = {"requested": settings.use_gpu, "device": settings.gpu_device,
            "cupy_gpu_available": gpu_available(), "rapids_singlecell": False}
    try:
        import rapids_singlecell  # noqa: F401

        info["rapids_singlecell"] = True
    except Exception:
        pass
    if info["cupy_gpu_available"]:
        import cupy

        count = cupy.cuda.runtime.getDeviceCount()
        info["devices"] = count
        if settings.gpu_device >= count:
            raise WalkthroughError(f"gpu.device {settings.gpu_device} does not exist; this "
                                   f"machine has {count} CUDA device(s)")
    return info


# ------------------------------------------------------------------------------------ run ----
class Run:
    """One isolated walkthrough run: its settings, paths, step ledger and config."""

    def __init__(self, settings: Settings):
        self.settings = settings
        self.root = settings.run_root
        self.data = self.root / "data"
        self.tables = self.root / "tables"
        self.inputs_dir = self.root / "inputs"
        self.manifest_path = self.inputs_dir / "qupath_manifest.json"

    # -- ledger --------------------------------------------------------------------------
    @property
    def _ledger_path(self) -> Path:
        return self.root / "steps.json"

    def ledger(self) -> dict:
        if self._ledger_path.is_file():
            return json.loads(self._ledger_path.read_text())
        return {}

    def _write_ledger(self, ledger: dict) -> None:
        tmp = self._ledger_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(ledger, indent=2, sort_keys=True) + "\n")
        tmp.replace(self._ledger_path)

    def status(self) -> pd.DataFrame:
        ledger = self.ledger()
        rows = []
        for step in STEPS:
            entry = ledger.get(step, {})
            rows.append({"step": step, "state": entry.get("state", "not run"),
                         "finished": entry.get("finished"), "note": entry.get("note", "")})
        return pd.DataFrame(rows)

    def done(self, step: str) -> bool:
        return self.ledger().get(step, {}).get("state") == "complete"

    def require(self, *steps: str) -> None:
        ledger = self.ledger()
        for step in steps:
            state = ledger.get(step, {}).get("state", "not run")
            if state != "complete":
                raise WalkthroughError(
                    f"Step {step!r} is {state}. Run it first (see the run's status table).")

    def begin(self, step: str, *, force: bool = False) -> bool:
        """True if the step should run now. A finished step is skipped unless ``force``; forcing
        moves its outputs aside and marks every step that depends on it stale."""
        self.require(*DEPENDS[step])
        for name in SOURCES_BY_STEP.get(step, ()):
            self.source(name)
        if self.done(step) and not force:
            print(f"{step}: already complete in this run; pass force=True to redo it "
                  "(its outputs are moved to superseded/, later steps become stale).")
            return False
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        for relative in STEP_OUTPUTS[step]:
            target = self.root / relative
            if target.exists():
                aside = self.root / "superseded" / f"{step}-{stamp}" / relative
                aside.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(target), str(aside))
        ledger = self.ledger()
        ledger[step] = {"state": "running", "started": _now()}
        for later in dependents(step):
            if ledger.get(later, {}).get("state") == "complete":
                ledger[later] = {**ledger[later], "state": "stale",
                                 "note": f"{step} was rerun after it"}
        self._write_ledger(ledger)
        return True

    def finish(self, step: str, **record) -> None:
        ledger = self.ledger()
        ledger[step] = {**ledger.get(step, {}), "state": "complete", "finished": _now(),
                        **record}
        self._write_ledger(ledger)

    def fail(self, step: str, error: BaseException) -> None:
        ledger = self.ledger()
        ledger[step] = {**ledger.get(step, {}), "state": "failed", "finished": _now(),
                        "note": f"{type(error).__name__}: {error}"[:500]}
        self._write_ledger(ledger)

    # -- sources and config --------------------------------------------------------------
    def source(self, name: str) -> Path:
        path = self.settings.sources.get(name)
        if path is None:
            raise WalkthroughError(f"settings.sources has no {name!r}; add it to your settings "
                                   "file (see walkthrough.example.json)")
        if not path.exists():
            raise WalkthroughError(f"source {name} does not exist: {path}")
        return path

    def config(self):
        """MultiPlex5000's PipelineConfig from the repository config.ini, pointed at this run."""
        from multiplex5000.config import load_config
        from multiplex5000.stages.measurement import REGISTRY

        return load_config(CONFIG_INI, data_dir=self.data, qupath_manifest=self.manifest_path,
                           marker_registry=REGISTRY, n_jobs=self.settings.jobs,
                           use_gpu=self.settings.use_gpu, gpu_device=self.settings.gpu_device,
                           **self.settings.method_overrides)

    def cohort(self):
        from multiplex5000.artifacts import QuPathCohortManifest

        if not self.manifest_path.is_file():
            raise WalkthroughError("Run the inputs step in notebook 00 first.")
        return QuPathCohortManifest.read_json(self.manifest_path)

    def images(self) -> dict:
        return {image.donor_id: image for image in self.cohort().images}

    def effective_settings(self) -> pd.DataFrame:
        """Every adjustable method setting, its config.ini default and its value in this run."""
        from multiplex5000.config import load_config

        default = load_config(CONFIG_INI)
        current = self.config()
        rows = [{"setting": name, "first_step": step, "config.ini": getattr(default, name),
                 "this run": getattr(current, name),
                 "changed": getattr(default, name) != getattr(current, name)}
                for name, step in ADJUSTABLE.items()]
        rows += [{"setting": name, "first_step": "geometry_qc", "config.ini":
                  getattr(default, name), "this run": getattr(current, name), "changed": False}
                 for name in ("cell_qc_missing_geometry_policy", "redsea_norm_form")]
        rows += [{"setting": name, "first_step": "redsea, embedding (compute only)",
                  "config.ini": getattr(default, name), "this run": getattr(current, name),
                  "changed": getattr(default, name) != getattr(current, name)}
                 for name in ("use_gpu", "gpu_device")]
        return pd.DataFrame(rows)


def open_run(settings_file: Path | str) -> Run:
    """Load the settings, isolate MultiPlex5000 to this run, and check the run's settings lock.

    Must run before anything imports ``multiplex5000`` in the kernel.
    """
    settings = load_settings(settings_file)
    run = Run(settings)
    site = run.root / "site.json"
    current = os.environ.get("MPLX5K_SITE_FILE")
    if "multiplex5000.roots" in sys.modules and current != str(site):
        raise WalkthroughError("MultiPlex5000 was already imported for another site or run. "
                               "Restart the kernel, then run this cell first.")
    run.root.mkdir(parents=True, exist_ok=True)
    lock = run.root / "run_settings.json"
    record = settings.record()
    if lock.is_file():
        recorded = json.loads(lock.read_text())
        # A source the run did not have (the pLN exports, say) changes no finished step: it is
        # added to the lock. Changing or removing a recorded source is a different run.
        old_sources, new_sources = recorded.get("sources", {}), record["sources"]
        if (all(new_sources.get(k) == v for k, v in old_sources.items())
                and {**recorded, "sources": new_sources} == record
                and new_sources != old_sources):
            print("Adding to this run's sources: "
                  + ", ".join(sorted(set(new_sources) - set(old_sources))))
            recorded = record
            lock.write_text(json.dumps(record, indent=2) + "\n")
        if recorded != record:
            changed = sorted(k for k in set(record) | set(recorded)
                             if record.get(k) != recorded.get(k))
            raise WalkthroughError(
                f"{run.root} was made with different settings ({', '.join(changed)}). Keep "
                "this run as it is and set a new run_root for a candidate run; then compare "
                "the two with the compare_* helpers.")
    else:
        lock.write_text(json.dumps(record, indent=2) + "\n")
    for folder in ("site_data", "tmp", "releases"):
        (run.root / folder).mkdir(exist_ok=True)
    site.write_text(json.dumps({
        "schema": "multiplex5000-site/1", "site": "raw-walkthrough",
        "note": "Generated by the raw walkthrough for this run only.",
        "data_root": str(run.root / "site_data"), "releases_root": str(run.root / "releases"),
        "tmp_dir": str(run.root / "tmp"),
        "sources": {k: str(v) for k, v in settings.sources.items()}}, indent=2) + "\n")
    os.environ["MPLX5K_SITE_FILE"] = str(site)
    import multiplex5000

    location = Path(multiplex5000.__file__).resolve()
    if PACKAGE_ROOT not in location.parents:
        raise WalkthroughError(f"multiplex5000 resolves to {location}, not this checkout's "
                               f"{PACKAGE_ROOT}. Install it with: python -m pip install -e "
                               "core/multiplex5000")
    return run


# --------------------------------------------------------------- donor and tissue choices ----
def pln_slides(run: Run) -> dict[str, Path]:
    """Each run donor's dedicated pLN slide export, from the hand-recorded node table and the
    export roster. Empty when the settings name no ``pln_exports`` folder."""
    folder = run.settings.sources.get("pln_exports")
    if folder is None:
        return {}
    nodes = pd.read_csv(PLN_NODES, comment="#", dtype=str)
    roster = pd.read_csv(PLN_EXPORT_ROSTER, dtype=str)
    export = dict(zip(roster["image_file"], roster["source_path"]))
    found = {row.donor_id: Path(folder) / export[row.image_file]
             for row in nodes.itertuples()
             if row.image_file in export and str(row.excluded).strip().lower() != "true"}
    return {d: found[d] for d in run.settings.donors if d in found}


def available(run: Run, tissue: str = "pancreas") -> list[str]:
    """The run's donors that have data for ``tissue``: every run donor for the pancreas slides;
    for pLN, the donors pLN ingest wrote (before it runs, those with a dedicated slide)."""
    if scope.tissue(tissue) == scope.PANCREAS:
        return list(run.settings.donors)
    root = run.root / "pln" / "cells_pln"
    if run.done("pln_ingest") and root.is_dir():
        written = {p.name.split("=", 1)[1] for p in root.glob("donor_id=*")}
        return [d for d in run.settings.donors if d in written]
    return list(pln_slides(run))


def select(run: Run, donors="all", tissue: str = "pancreas") -> tuple[list[str], str]:
    """Resolve a view's ``donors`` (one, a list or ``"all"``) and ``tissue`` against this run."""
    name = scope.tissue(tissue)
    pool = available(run, name)
    if not pool:
        raise ScopeError("this run has no dedicated pLN slide: add a pln_exports source to the "
                         "settings file, or choose donors that have one" if name == scope.PLN
                         else "this run has no donors")
    return scope.donors(donors, pool), name


def title(run: Run, chosen: list[str], tissue: str) -> str:
    return scope.describe(chosen, available(run, tissue), tissue_name=tissue)


def applies(tissue: str, *supported: str, what: str) -> bool:
    """True if ``what`` exists for ``tissue``; otherwise print why and return False, so a
    notebook runs top to bottom for either tissue."""
    try:
        scope.require_tissue(tissue, supported, what)
        return True
    except ScopeError as err:
        print(f"Skipped: {err}.")
        return False


# --------------------------------------------------------------------- step 0: raw inputs ----
def prepare_inputs(run: Run, *, force: bool = False) -> pd.DataFrame:
    """Write the run's donor subset of the QuPath manifest and check every raw file."""
    from multiplex5000.artifacts import QuPathCohortManifest
    from multiplex5000.cohort import excluded_on

    if run.begin("inputs", force=force):
        try:
            source = QuPathCohortManifest.read_json(run.source("qupath_manifest"))
            by_donor = {image.donor_id: image for image in source.images}
            unknown = [d for d in run.settings.donors if d not in by_donor]
            if unknown:
                raise WalkthroughError(f"donors not in the QuPath manifest: {unknown}")
            refused = [d for d in run.settings.donors if excluded_on(d, "phenocycler")]
            if refused:
                raise WalkthroughError(f"cohort.py excludes the PhenoCycler data of {refused}")
            images = [by_donor[d] for d in source.expected_donors if d in run.settings.donors]
            subset = QuPathCohortManifest.create(
                cohort_name=f"{source.cohort_name} walkthrough subset",
                expected_donors=[i.donor_id for i in images], images=images,
                validate_sources=False)
            run.inputs_dir.mkdir(parents=True, exist_ok=True)
            subset.write_json(run.manifest_path)
            run.finish("inputs", source_manifest=str(run.source("qupath_manifest")),
                       source_manifest_content_id=source.content_id,
                       subset_content_id=subset.content_id)
        except BaseException as err:
            run.fail("inputs", err)
            raise
    return raw_file_table(run)


def raw_file_table(run: Run, donors="all", tissue: str = "pancreas") -> pd.DataFrame:
    """Each raw file of each selected donor: present, and (pancreas) the size the manifest
    recorded. The dedicated pLN slides are read from their v3 per-slide exports."""
    chosen, tissue = select(run, donors, tissue)
    rows = []
    if tissue == scope.PLN:
        slides = pln_slides(run)
        for donor in chosen:
            path = slides[donor]
            rows.append({"donor": donor, "file": "measurements (cells, pLN slide)",
                         "path": path.name, "present": path.exists(),
                         "GB": round(path.stat().st_size / 1e9, 2) if path.exists() else None})
        table = pd.DataFrame(rows)
        if not table["present"].all():
            raise WalkthroughError("pLN slide exports missing:\n"
                                   + table.loc[~table.present].to_string(index=False))
        return table
    images = run.images()
    for donor in chosen:
        image = images[donor]
        files = {"measurements (cells)": image.measurement_csv,
                 "measurements (context)": image.measurement_context,
                 "cell + nucleus outlines": image.cell_geojson, "image (qptiff)": image.qptiff}
        for kind, record in files.items():
            if record is None:
                rows.append({"donor": donor, "file": kind, "path": None, "present": False})
                continue
            path = Path(record.path)
            size = path.stat().st_size if path.exists() else None
            rows.append({"donor": donor, "file": kind, "path": path.name,
                         "present": path.exists(), "GB": round((size or 0) / 1e9, 2),
                         "size matches record": size == record.size_bytes})
    table = pd.DataFrame(rows)
    if not table["present"].all() or not table["size matches record"].all():
        bad = table.loc[~(table["present"] & table["size matches record"])]
        raise WalkthroughError(f"raw files missing or changed since the manifest recorded them:"
                               f"\n{bad.to_string(index=False)}")
    return table


def _raw_path(run: Run, donor: str, tissue: str) -> Path:
    if scope.tissue(tissue) == scope.PLN:
        slides = pln_slides(run)
        if donor not in slides:
            raise ScopeError(f"{donor} has no dedicated pLN slide in this run")
        return slides[donor]
    return Path(run.images()[donor].measurement_csv.path)


def raw_cells(run: Run, donor: str, columns: list[str], tissue: str = "pancreas") -> pd.DataFrame:
    """Columns of one donor's raw QuPath cell export, exactly as exported."""
    import pyarrow.parquet as pq

    path = _raw_path(run, donor, tissue)
    names = set(pq.ParquetFile(path).schema_arrow.names)
    missing = [c for c in columns if c not in names]
    if missing:
        raise WalkthroughError(f"{donor}: raw export has no {missing}")
    return pq.read_table(path, columns=columns).to_pandas()


def raw_columns(run: Run, donor: str, tissue: str = "pancreas") -> list[str]:
    import pyarrow.parquet as pq

    return pq.ParquetFile(_raw_path(run, donor, tissue)).schema_arrow.names


def raw_row_count(run: Run, donor: str, tissue: str = "pancreas") -> int:
    import pyarrow.parquet as pq

    return pq.ParquetFile(_raw_path(run, donor, tissue)).metadata.num_rows


def raw_overview(run: Run, donors="all", tissue: str = "pancreas") -> pd.DataFrame:
    """Exported objects and columns of each selected donor's raw cell export."""
    chosen, tissue = select(run, donors, tissue)
    rows = []
    for donor in chosen:
        columns = raw_columns(run, donor, tissue)
        groups = pd.Series([c.split(":")[0] if ":" in c else "identity / position"
                            for c in columns]).value_counts()
        rows.append({"donor": donor, "exported objects": raw_row_count(run, donor, tissue),
                     "columns": len(columns), **groups.to_dict()})
    return pd.DataFrame(rows).fillna(0)


def channel_table(run: Run, donors="all", tissue: str = "pancreas") -> pd.DataFrame:
    """Marker of every channel of every selected donor's image. Pancreas: from each image's
    recorded channel map; pLN: the markers whose cell and nucleus means the export carries."""
    chosen, tissue = select(run, donors, tissue)
    rows = []
    if tissue == scope.PLN:
        for donor in chosen:
            names = set(raw_columns(run, donor, tissue))
            markers = sorted({c.split(": ")[1] for c in names
                              if c.startswith("Cell: ") and c.endswith(": Mean")
                              and c.replace("Cell: ", "Nucleus: ", 1) in names})
            rows += [{"donor": donor, "panel": "pLN slide", "marker": m} for m in markers]
        return pd.DataFrame(rows)
    images = run.images()
    for donor in chosen:
        image = images[donor]
        for channel in image.channel_map:
            rows.append({"donor": donor, "panel": image.panel_id,
                         "channel": channel.channel_index, "channel_name": channel.channel_name,
                         "marker": channel.marker})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------- step 1: ingest ----
def run_ingest(run: Run, *, force: bool = False) -> pd.DataFrame:
    """Stage 03's ingest: each raw export into one donor partition, in object_id order."""
    from multiplex5000.cells_parquet import build_cells_parquet
    from multiplex5000.stages.measurement import in_object_id_order

    if run.begin("ingest", force=force):
        try:
            cfg = run.config()
            build_cells_parquet(cfg)
            for donor in run.settings.donors:
                in_object_id_order(cfg.cells_dir / f"donor_id={donor}")
            run.finish("ingest", min_cell_area_um2=cfg.cells_min_cell_area)
        except BaseException as err:
            run.fail("ingest", err)
            raise
    return ingest_accounting(run)


def read_partition(run: Run, table: str, donor: str, columns=None) -> pd.DataFrame:
    import pyarrow.parquet as pq

    folder = run.data / table / f"donor_id={donor}"
    files = sorted(folder.glob("*.parquet"))
    if not files:
        raise WalkthroughError(f"no {table} partition for {donor} under {run.data}")
    return pd.concat([pq.read_table(f, columns=columns, partitioning=None).to_pandas()
                      for f in files], ignore_index=True)


def ingest_accounting(run: Run, donors="all", tissue: str = "pancreas") -> pd.DataFrame:
    """Exported objects against ingested cells, by donor, keyed by object_id."""
    chosen, tissue = select(run, donors, tissue)
    rows = []
    for donor in chosen:
        exported = raw_row_count(run, donor, tissue)
        ingested = cells(run, donor, tissue, ["object_id"])
        rows.append({"donor": donor, "exported objects": exported,
                     "ingested cells": len(ingested),
                     "not ingested": exported - len(ingested),
                     "object_id unique": bool(ingested["object_id"].is_unique)})
    return pd.DataFrame(rows)


def cells(run: Run, donor: str, tissue: str = "pancreas", columns=None) -> pd.DataFrame:
    """One donor's ingested cells: Stage 03's ``data/cells`` for a pancreas slide, the pLN
    ingest's ``pln/cells_pln`` for a dedicated pLN slide. Same column spellings in both."""
    if scope.tissue(tissue) == scope.PLN:
        return pln_cells(run, donor, columns)
    return read_partition(run, "cells", donor, columns)


def admission(run: Run, donor: str, tissue: str = "pancreas") -> pd.DataFrame:
    """Each ingested cell's position and analysis admission with its reason ("" = admitted).

    Pancreas: Stage 03 geometry QC. pLN: the pLN ingest's own eligibility, which applies every
    geometry rule that needs no label raster (area, solidity, a nucleus); it has no spillover
    context because the pLN route runs no REDSEA."""
    position = ["object_id", "X_centroid", "Y_centroid"]
    if scope.tissue(tissue) == scope.PLN:
        frame = pln_cells(run, donor, [*position, "qc_analysis_eligible", "analysis_reason",
                                       "qc_estimation_eligible", "estimation_reason",
                                       "cell_area", "cell_solidity", "nucleus_cell_area_ratio"])
        frame = frame.rename(columns={"qc_analysis_eligible": "analysis_eligible",
                                      "qc_estimation_eligible": "estimation_eligible"})
        frame["cell_region"] = "pLN slide"
        return frame
    qc = read_partition(run, "geometry_qc", donor)
    where = read_partition(run, "cells", donor, [*position, "cell_area", "cell_solidity",
                                                 "cell_region"])
    return qc.merge(where, on="object_id", validate="one_to_one")


# --------------------------------------------------------------------- step 2: geometry QC ----
def run_geometry_qc(run: Run, *, force: bool = False) -> pd.DataFrame:
    from multiplex5000.stages.measurement import _geometry

    if run.begin("geometry_qc", force=force):
        try:
            cfg, images = run.config(), run.images()
            for donor in run.settings.donors:
                print(f"geometry QC {donor}", flush=True)
                _geometry(cfg, images, donor)
            run.finish("geometry_qc")
        except BaseException as err:
            run.fail("geometry_qc", err)
            raise
    return geometry_summary(run)


def geometry_summary(run: Run, donors="all", tissue: str = "pancreas") -> pd.DataFrame:
    chosen, tissue = select(run, donors, tissue)
    rows = []
    for donor in chosen:
        qc = admission(run, donor, tissue)
        rows.append({"donor": donor, "cells": len(qc),
                     "analysis eligible": int(qc["analysis_eligible"].sum()),
                     "estimation eligible": int(qc["estimation_eligible"].sum()),
                     "spillover context": int(qc["spillover_context_eligible"].sum())
                     if "spillover_context_eligible" in qc else None})
    return pd.DataFrame(rows)


def admission_reasons(run: Run, donors="all", tissue: str = "pancreas",
                      role: str = "analysis") -> pd.DataFrame:
    """Cells per reason (rows) and donor (columns) for one role: analysis or estimation (both
    tissues) or spillover_context (pancreas)."""
    chosen, tissue = select(run, donors, tissue)
    columns = {}
    for donor in chosen:
        qc = admission(run, donor, tissue)
        if f"{role}_reason" not in qc:
            raise ScopeError(f"{role} admission is not decided on the {tissue} route")
        columns[donor] = qc[f"{role}_reason"].fillna("").replace("", "admitted").value_counts()
    return pd.DataFrame(columns).fillna(0).astype(int)


# -------------------------------------------------------------------------- step 3: REDSEA ----
@contextlib.contextmanager
def _gpu_vector_shim():
    """Move REDSEA's per-channel ``comp_mode``/``alpha`` vectors onto the GPU.

    Senior's frozen MultiPlex5000 (``redsea.compensate``) multiplies these NumPy vectors with CuPy
    arrays on its GPU branch, which CuPy refuses. IO60 always has pass-through channels, so the
    vectors are always present. This shim only converts them with ``backend.xp.asarray``; the
    arithmetic is unchanged. Remove it once the standalone package carries the fix.
    """
    from multiplex5000 import redsea

    original = redsea.compensate

    def compensate(data, edge, sizes, M, comp_mode, alpha, backend=None, norm_form="donor"):
        if backend is not None and backend.on_gpu:
            if np.ndim(comp_mode):
                comp_mode = backend.xp.asarray(comp_mode)[None, :]
            if np.ndim(alpha):
                alpha = backend.xp.asarray(alpha)[None, :]
        return original(data, edge, sizes, M, comp_mode, alpha, backend=backend,
                        norm_form=norm_form)

    redsea.compensate = compensate
    try:
        yield
    finally:
        redsea.compensate = original


def run_redsea(run: Run, *, force: bool = False, keep_scratch: bool = False) -> None:
    from multiplex5000.redsea import RedseaParams, run_redsea as _run

    if run.begin("redsea", force=force):
        try:
            cfg = run.config()
            params = RedseaParams.from_config(cfg)
            backend, jobs = "cpu", run.settings.jobs
            if run.settings.use_gpu:
                if gpu_status(run.settings)["cupy_gpu_available"]:
                    # One GPU slot, as MultiPlex5000's own donor scheduler allots: donors run
                    # one at a time so two workers never share the device's memory.
                    backend, jobs = f"cuda:{run.settings.gpu_device}", 1
                else:
                    print("GPU requested but CuPy sees no CUDA device; REDSEA runs on the CPU "
                          "(same values, slower).", flush=True)
                    params.use_gpu = False
                    backend = "cpu (GPU requested, unavailable)"
            print(f"REDSEA backend: {backend}; donors at once: {jobs}", flush=True)
            shim = _gpu_vector_shim() if params.use_gpu else contextlib.nullcontext()
            with shim:
                _run(cfg, list(run.settings.donors), params, n_jobs=jobs)
            if not keep_scratch and cfg.redsea_scratch.exists():
                shutil.rmtree(cfg.redsea_scratch)
            run.finish("redsea", params=dataclasses.asdict(params), backend=backend)
        except BaseException as err:
            run.fail("redsea", err)
            raise


# ---------------------------------------------------------------------- step 4: expression ----
def _exclusion_paths(run: Run) -> dict[str, Path | None]:
    """Each donor's recorded exclusion partition, found in the folder the settings name.

    The folder's manifest records absolute paths from where it was written; the file is looked
    up by its own folder name under the folder given here, and its sha256 must match.
    """
    folder = run.source("analysis_exclusions")
    record = json.loads((folder / "manifest.json").read_text())
    out: dict[str, Path | None] = {d: None for d in run.settings.donors}
    for entry in record.get("donors", []):
        donor = str(entry["donor_id_native"])
        if donor not in out:
            continue
        path = folder / Path(entry["path"]).parent.name / Path(entry["path"]).name
        if not path.is_file():
            raise WalkthroughError(f"{donor}: exclusion partition missing at {path}")
        if entry.get("sha256") and sha256_file(path) != entry["sha256"]:
            raise WalkthroughError(f"{donor}: {path} does not match its recorded sha256")
        out[donor] = path
    return out


def run_expression(run: Run, *, force: bool = False) -> pd.DataFrame:
    """Stage 03's expression step: each marker from its ruled compartment, recorded exclusions
    applied after REDSEA, never a cell without a nucleus."""
    from multiplex5000.stages import measurement as M

    if run.begin("expression", force=force):
        try:
            cfg, images = run.config(), run.images()
            payload = json.loads(M.REGISTRY.read_text())
            ruling = M._ruling(M.RULING)
            problems = M.ruling_problems(payload, ruling)
            if problems:
                raise WalkthroughError(f"compartment ruling: {problems}")
            own = M.own_compartment_registry(payload, ruling)
            (run.inputs_dir / "registry_own_compartment.json").write_text(
                json.dumps(own, indent=2) + "\n")
            exclusions = _exclusion_paths(run)
            sources = {d: {"export": images[d].measurement_csv.path,
                           "exclusions": str(exclusions[d]) if exclusions[d] else None}
                       for d in run.settings.donors}
            admission, markers, problems = [], [], []
            for donor in run.settings.donors:
                print(f"expression {donor}", flush=True)
                result = M._expression(cfg, own, images, sources, donor)
                admission.append(result["admission"])
                markers.extend(result["markers"])
                problems += result["problems"] + result["unmatched"]
            if problems:
                raise WalkthroughError("; ".join(problems))
            run.tables.mkdir(exist_ok=True)
            pd.DataFrame(admission).fillna(0).to_csv(run.tables / "nucleus_admission.csv",
                                                     index=False)
            pd.DataFrame(markers).to_csv(run.tables / "markers_before_after.csv", index=False)
            bad = [a["donor_id"] for a in admission if a["admitted_without_nucleus"]]
            if bad:
                raise WalkthroughError(f"cells without a nucleus were admitted for {bad}")
            run.finish("expression",
                       exclusions={d: str(p) if p else None for d, p in exclusions.items()})
        except BaseException as err:
            run.fail("expression", err)
            raise
    return pd.read_csv(run.tables / "nucleus_admission.csv", dtype={"donor_id": str})


def own_registry(run: Run) -> pd.DataFrame:
    payload = json.loads((run.inputs_dir / "registry_own_compartment.json").read_text())
    return pd.DataFrame([{"marker": m["name"], "compartment": m["compartment"],
                          "spillover_policy": m.get("spillover_policy")}
                         for m in payload["markers"]])


# ------------------------------------------------------------------- step 5: normalization ----
NORMALIZATION_META = ("donor_id", "object_id", "qc_analysis_eligible", "X_centroid",
                      "Y_centroid", "cell_region", "islet_num")


def run_normalization(run: Run, *, force: bool = False) -> pd.DataFrame:
    """Stage 05's UniFORM shift per marker, fitted across this run's donors on the pancreas
    block (tissue plus same-block pLN). The recorded reference donor is used where it is one of
    this run's donors; otherwise UniFORM chooses one among them, which the table says."""
    import contextlib
    import io

    import matplotlib
    import pyarrow.parquet as pq
    from multiplex5000 import normalization_block, normalize
    from multiplex5000.stages.io60_normalization import ACQ_RATIO_FLAG, MODE_SD_BAR

    if run.begin("normalization", force=force):
        try:
            out = run.root / "normalization"
            sidecars = out / "alignment_block"
            sidecars.mkdir(parents=True, exist_ok=True)
            donors = list(run.settings.donors)
            images = run.images()
            reference_record = json.loads(run.source("normalization_references").read_text())
            markers = list(reference_record["markers"])
            frozen_reference = {m: reference_record["shifts"][m]["reference_donor"]
                                for m in markers}
            ratios = {}
            usability = run.settings.sources.get("normalization_usability")
            if usability is not None and Path(usability).is_file():
                table = pq.read_table(usability, columns=["marker", "acq_ratio"]).to_pandas()
                for marker, group in table.groupby("marker"):
                    values = group["acq_ratio"].dropna().unique()
                    ratios[str(marker)] = float(values[0]) if len(values) else None
            blocks = normalization_block.read_blocks(run.source("pln_blocks"))
            paths = {}
            block_rows = []
            for donor in donors:
                path = run.data / "expression" / f"donor_id={donor}" / "data.parquet"
                if not path.is_file():
                    files = sorted(path.parent.glob("*.parquet"))
                    path = files[0]
                paths[donor] = path
                image = images[donor].image_id
                geojson = (run.source("pancreas_annotations")
                           / f"{normalization_block.image_tag(image)}.geojson")
                side = normalization_block.build_donor(donor, image, path, geojson,
                                                       blocks.get(image, {}))
                if side is not None:
                    side.to_parquet(sidecars / f"donor_id={donor}.parquet", index=False)
                    block_rows += [{"donor": donor, "block": k, "cells": int(v)}
                                   for k, v in side["block"].value_counts().items()]
            masks = {}
            for donor, path in paths.items():
                frame = pq.ParquetFile(path).read(
                    columns=["object_id", "qc_analysis_eligible", "cell_region"]).to_pandas()
                masks[donor] = (frame["qc_analysis_eligible"].to_numpy(bool)
                                & normalization_block.population(
                                    donor, frame["object_id"], frame["cell_region"],
                                    root=sidecars))
            registration, normalization = normalize.load_uniform(
                run.source("uniform_checkout"))
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt

            records, scales = [], {}
            for marker in markers:
                sample = {}
                for donor, path in paths.items():
                    names = pq.ParquetFile(path).schema_arrow.names
                    if marker not in names:
                        continue
                    column = pq.ParquetFile(path).read(columns=[marker]).to_pandas()[marker]
                    values = column.to_numpy("float64")[masks[donor]]
                    if np.any(np.isfinite(values) & (values >= 1.0)):
                        sample[donor] = values
                wanted = frozen_reference[marker]
                reference = wanted if wanted in sample else None
                result = None
                if len(sample) >= 2:
                    with contextlib.redirect_stdout(io.StringIO()):
                        result = normalize.fit_marker(marker, sample, registration,
                                                      normalization, reference=reference)
                    plt.close("all")
                ratio = ratios.get(marker)
                flagged = bool(ratio is not None and ratio >= ACQ_RATIO_FLAG)
                rejected = bool(result and flagged and result.mode_sd_after > MODE_SD_BAR)
                scales[marker] = {}
                for donor in donors:
                    scale = (result.scale.get(donor) if result and not rejected else
                             1.0 if donor in sample and result is None else None)
                    status = ("refused" if rejected and donor in sample else
                              "aligned" if result and donor in sample else
                              "single_sample" if donor in sample else "unavailable")
                    scales[marker][donor] = scale
                    records.append({
                        "donor_id": donor, "marker": marker,
                        "reference_donor": result.reference if result else
                        (next(iter(sample)) if sample else None),
                        "recorded_reference": wanted,
                        "reference_source": ("recorded" if reference else
                                             "chosen by UniFORM among this run's donors"
                                             if result else "none"),
                        "scale": scale,
                        "shift_log": result.shift_log.get(donor) if result else None,
                        "n_fit_cells": result.n_cells.get(donor, 0) if result else 0,
                        "status": status, "acq_ratio": ratio,
                        "mode_sd_before": result.mode_sd_before if result else None,
                        "mode_sd_after": result.mode_sd_after if result else None})
            table = pd.DataFrame(records)
            table.to_csv(out / "scales.csv", index=False)
            pd.DataFrame(block_rows).to_csv(out / "alignment_block_counts.csv", index=False)
            shifts = {"donors": donors, "markers": markers,
                      "shifts": {m: {"reference_donor": next(
                          (r["reference_donor"] for r in records if r["marker"] == m), None),
                          "scale": {d: s for d, s in scales[m].items() if s is not None}}
                          for m in markers},
                      "note": "fitted by the raw walkthrough across this run's donors only"}
            (out / "shifts.json").write_text(json.dumps(shifts, indent=2) + "\n")
            for donor, path in paths.items():
                frame = pq.ParquetFile(path).read(
                    columns=[*NORMALIZATION_META,
                             *[m for m in markers if m in pq.ParquetFile(path).schema_arrow.names]]
                ).to_pandas()
                block = normalization_block.population(donor, frame["object_id"],
                                                       frame["cell_region"], root=sidecars)
                for marker in markers:
                    scale = scales[marker].get(donor)
                    raw = (frame[marker].to_numpy("float64") if marker in frame
                           else np.full(len(frame), np.nan))
                    frame[marker] = raw * scale if scale is not None else np.nan
                    frame.loc[~block, marker] = np.nan
                frame["in_alignment_block"] = block
                target = out / "aligned" / f"donor_id={donor}"
                target.mkdir(parents=True, exist_ok=True)
                frame.to_parquet(target / "data.parquet", index=False, compression="zstd")
            run.finish("normalization", uniform_commit=normalize.UNIFORM_COMMIT,
                       mode_sd_bar=MODE_SD_BAR, acq_ratio_flag=ACQ_RATIO_FLAG)
        except BaseException as err:
            run.fail("normalization", err)
            raise
    return pd.read_csv(run.root / "normalization" / "scales.csv", dtype={"donor_id": str})


def aligned(run: Run, donor: str, columns=None) -> pd.DataFrame:
    import pyarrow.parquet as pq

    path = run.root / "normalization" / "aligned" / f"donor_id={donor}" / "data.parquet"
    return pq.read_table(path, columns=columns).to_pandas()


# ------------------------------------------------------------------------- step 6: typing ----
def _typing_env(run: Run) -> dict:
    typing = run.root / "typing"
    env = os.environ.copy()
    env.update({
        "IO60_ALIGNED_ROOT": str(run.root / "normalization" / "aligned"),
        "IO60_SCALE_PATH": str(typing / "pancreas_scale.parquet"),
        "IO60_TYPING_ROOT": str(typing / "pancreas"),
        "IO60_GEOMETRY_ROOT": str(typing / "geometry"),
        "IO60_EXPORT_ROOT": str(run.source("typing_export_root")),
        "IO60_QUPATH_MANIFEST": str(run.manifest_path),
        "IO60_SUBPANEL_LOG": str(run.source("typing_registry_log")),
        "IO60_SHIFTS_PATH": str(run.root / "normalization" / "shifts.json"),
        "IO60_PIXEL_ALIGNMENT_SCALES": str(run.root / "normalization" / "scales.csv"),
        "IO60_DONOR_ACQUISITION_RUNS": str(run.source("donor_acquisition_runs")),
        "MPLX5K_SITE_FILE": str(run.root / "site.json"),
        "PYTHONPATH": os.pathsep.join(filter(None, [str(PACKAGE_ROOT),
                                                     env.get("PYTHONPATH")])),
    })
    return env


#: The two geometry producers read a fixed, older manifest path for each image's export, pixel
#: size and file stem. These replacements read the same fields from the manifest the run declares
#: (``subpanel_io.QUPATH_MANIFEST``, set by IO60_QUPATH_MANIFEST); the producers are unchanged.
_MANIFEST_PATCHES = {
    "extract_qupath_fundamentals": '''
def source_files():
    raw = json.loads(S.QUPATH_MANIFEST.read_text())
    mapping, stems = {}, {}
    for r in raw["images"]:
        mapping.setdefault(r["measurement_csv"]["path"], []).append(r["donor_id"])
        stems[r["image_id"]] = r["donor_id"]
    return mapping, stems
module.source_files = source_files
''',
    "build_crossed_fraction": '''
def _manifest():
    raw = json.loads(S.QUPATH_MANIFEST.read_text())
    return ({r["donor_id"]: r["pixel_size_um_x"] for r in raw["images"]},
            {r["donor_id"]: r["image_id"].split(" - ")[0].replace(".qptiff", "")
             for r in raw["images"]})
module._manifest = _manifest
''',
}


def _script(run: Run, name: str, args: list[str], log: Path) -> None:
    module = name.removesuffix(".py")
    driver = "\n".join([
        "import importlib, json, sys",
        f"sys.path.insert(0, {str(TYPING_SCRIPTS)!r})",
        "import subpanel_io as S",
        f"module = importlib.import_module({module!r})",
        _MANIFEST_PATCHES.get(module, ""),
        f"sys.argv = [{name!r}, *{args!r}]",
        "raise SystemExit(module.main())",
    ])
    command = [sys.executable, "-c", driver]
    print("$", name, " ".join(args), flush=True)
    with log.open("w") as handle:
        result = subprocess.run(command, cwd=REPO, env=_typing_env(run), stdout=handle,
                                stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        tail = log.read_text()[-3000:]
        raise WalkthroughError(f"{name} exited {result.returncode}; see {log}\n{tail}")


def build_typing_geometry(run: Run) -> pd.DataFrame:
    """The per-cell geometry the pancreas typing reads, made from this run's own tables:
    centroids, region, islet number and signed islet distance from ingest; QC from geometry
    QC; morphometry and structure overlaps from the raw export and outlines."""
    geometry = run.root / "typing" / "geometry"
    rows = []
    for donor in run.settings.donors:
        cells = read_partition(run, "cells", donor)
        qc = read_partition(run, "geometry_qc", donor)
        qc = qc.rename(columns={"analysis_eligible": "qc_analysis_eligible",
                                "estimation_eligible": "qc_estimation_eligible",
                                "estimation_reason": "estimation_reason"})
        keep_qc = ["object_id", "qc_analysis_eligible", "analysis_reason",
                   "qc_estimation_eligible", "estimation_reason", "nucleus_cell_area_ratio"]
        frame = cells.merge(qc[[c for c in keep_qc if c in qc]], on="object_id",
                            how="left", validate="one_to_one")
        # Admission as Stage 03's expression decided it: geometry QC plus the recorded analysis
        # exclusions, which geometry QC alone does not apply.
        admitted = read_partition(run, "expression", donor, ["object_id", "qc_analysis_eligible"])
        admitted = admitted.set_index("object_id")["qc_analysis_eligible"].astype(bool)
        by_ruling = (frame["qc_analysis_eligible"].fillna(False).astype(bool)
                     & ~frame["object_id"].map(admitted).fillna(False).astype(bool))
        frame["qc_analysis_eligible"] = frame["object_id"].map(admitted).fillna(False).astype(bool)
        frame.loc[by_ruling, "analysis_reason"] = "recorded_analysis_exclusion"
        values = aligned(run, donor)
        markers = [c for c in values.columns
                   if c not in NORMALIZATION_META and c != "in_alignment_block"]
        frame = frame.drop(columns=[c for c in markers if c in frame])
        frame = frame.merge(values[["object_id", *markers]], on="object_id", how="left",
                            validate="one_to_one")
        if "donor_id" not in frame:
            frame.insert(0, "donor_id", donor)
        # From the raw exports, keyed by QuPath's Object ID: the signed distance to the islet
        # annotation (context export) and QuPath's own classification and nucleus area.
        import pyarrow.parquet as pq

        image = run.images()[donor]
        context = pq.read_table(image.measurement_context.path, columns=[
            "Object ID", "Signed distance to annotation with Islet µm"]).to_pandas()
        context.columns = ["object_id", "signed_dist_islet_um"]
        raw_names = set(raw_columns(run, donor))
        wanted = {"Object ID": "object_id", "Classification": "qupath_classification",
                  "Nucleus: Area µm^2": "nucleus_area_um2"}
        raw = raw_cells(run, donor, [c for c in wanted if c in raw_names]).rename(columns=wanted)
        for extra in (context, raw):
            extra["object_id"] = extra["object_id"].astype(str)
            frame = frame.drop(columns=[c for c in extra if c != "object_id" and c in frame])
            frame = frame.merge(extra, on="object_id", how="left", validate="one_to_one")
        target = geometry / "revised_cells" / f"donor_id={donor}"
        target.mkdir(parents=True, exist_ok=True)
        frame.to_parquet(target / "data.parquet", index=False)
        rows.append({"donor": donor, "cells": len(frame),
                     "analysis eligible": int(frame["qc_analysis_eligible"].sum())})
    donors = list(run.settings.donors)
    _script(run, "extract_qupath_fundamentals.py", ["--donors", *donors],
            run.root / "typing" / "fundamentals.log")
    _script(run, "build_crossed_fraction.py", ["--donors", *donors],
            run.root / "typing" / "crossed.log")
    return pd.DataFrame(rows)


def run_typing(run: Run, *, force: bool = False, threads: int = 6) -> pd.DataFrame:
    """The Stage 06 IO60 pancreas hierarchy (subpanel -> cells -> refinement -> immune
    subtypes) on this run's aligned values, with the scale fitted on this run's donors."""
    from multiplex5000 import cohort_scale
    from multiplex5000.tissues import io60_pancreas_markers

    if run.begin("typing", force=force):
        try:
            typing = run.root / "typing"
            typing.mkdir(parents=True, exist_ok=True)
            build_typing_geometry(run)
            scales = pd.read_csv(run.root / "normalization" / "scales.csv",
                                 dtype={"donor_id": str})
            markers = sorted(set(scales.loc[scales.status.eq("aligned"), "marker"])
                             - io60_pancreas_markers.EXCLUDED_FROM_TYPING)
            paths = {d: run.root / "normalization" / "aligned" / f"donor_id={d}" / "data.parquet"
                     for d in run.settings.donors}
            scale = cohort_scale.build_scale(paths, markers, seed=run.settings.seed)
            scale.reset_index().to_parquet(typing / "pancreas_scale.parquet", index=False)
            donors = list(run.settings.donors)
            command = [sys.executable, str(TYPING_SCRIPTS / "run_calibration_arm.py"),
                       "--aligned", str(run.root / "normalization" / "aligned"),
                       "--scale", str(typing / "pancreas_scale.parquet"),
                       "--geometry-root", str(typing / "geometry"),
                       "--registry-log", str(run.source("typing_registry_log")),
                       "--shifts", str(run.root / "normalization" / "shifts.json"),
                       "--availability-root", str(run.data / "availability"),
                       "--normalization-scales", str(run.root / "normalization" / "scales.csv"),
                       "--donors", *donors, "--representation-donors", *donors,
                       "--threads", str(threads), "--out", str(typing / "pancreas")]
            log = typing / "pancreas_runner.log"
            print("$", " ".join(command[1:]), flush=True)
            with log.open("w") as handle:
                result = subprocess.run(command, cwd=REPO, env=_typing_env(run),
                                        stdout=handle, stderr=subprocess.STDOUT, text=True)
            if result.returncode:
                raise WalkthroughError(f"typing exited {result.returncode}; see {log} and the "
                                       f"step logs beside it\n{log.read_text()[-3000:]}")
            for donor in donors:
                typed = typing_cells(run, donor, ["object_id"])["object_id"].astype(str)
                admitted = read_partition(run, "expression", donor,
                                          ["object_id", "qc_analysis_eligible"])
                admitted = set(admitted.loc[admitted.qc_analysis_eligible.astype(bool),
                                            "object_id"].astype(str))
                if not typed.is_unique or set(typed) != admitted:
                    raise WalkthroughError(
                        f"{donor}: typed cells ({len(typed):,}) are not exactly the cells "
                        f"expression admitted ({len(admitted):,})")
            run.finish("typing", markers=markers)
        except BaseException as err:
            run.fail("typing", err)
            raise
    return typing_cells(run)


def typing_cells(run: Run, donor: str | None = None, columns=None) -> pd.DataFrame:
    """Typed cells. ``cell_region`` here is the typing's own islet-outline region (tissue or
    core); join ``ingest_region`` (from ingest, which also marks pLN) with ``with_ingest_region``."""
    import pyarrow.parquet as pq

    donors = [donor] if donor else list(run.settings.donors)
    frames = []
    for d in donors:
        path = run.root / "typing" / "pancreas" / "cells" / f"donor_id={d}" / "data.parquet"
        frame = pq.read_table(path, columns=columns).to_pandas()
        frame["donor_id"] = d
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def with_ingest_region(run: Run, typed: pd.DataFrame) -> pd.DataFrame:
    """Add ``ingest_region`` (tissue, core, cluster, single, pLN) by donor and object_id."""
    parts = []
    for donor, group in typed.groupby("donor_id", sort=False):
        region = read_partition(run, "cells", donor, ["object_id", "cell_region"]).rename(
            columns={"cell_region": "ingest_region"})
        parts.append(group.merge(region, on="object_id", how="left", validate="one_to_one"))
    return pd.concat(parts, ignore_index=True)


# ------------------------------------------------------------- the pLN route (pLN slides) ----
def _env(run: Run) -> dict:
    env = os.environ.copy()
    env["MPLX5K_SITE_FILE"] = str(run.root / "site.json")
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(PACKAGE_ROOT), env.get("PYTHONPATH")]))
    return env


def _driver(run: Run, label: str, code: str, log: Path) -> None:
    """Run a declared producer in a fresh interpreter with its path constants redirected into
    this run; the producer's own code is unchanged."""
    log.parent.mkdir(parents=True, exist_ok=True)
    print(f"$ {label}", flush=True)
    with log.open("w") as handle:
        result = subprocess.run([sys.executable, "-c", code], cwd=REPO, env=_env(run),
                                stdout=handle, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        raise WalkthroughError(f"{label} exited {result.returncode}; see {log}\n"
                               f"{log.read_text()[-3000:]}")


def _load(path: Path, name: str) -> str:
    return "\n".join([
        "import importlib.util, sys",
        "from pathlib import Path",
        f"spec = importlib.util.spec_from_file_location({name!r}, {str(path)!r})",
        "module = importlib.util.module_from_spec(spec)",
        f"sys.modules[{name!r}] = module",
        "spec.loader.exec_module(module)",
    ])


def run_pln_ingest(run: Run, *, force: bool = False, threads: int = 8,
                   memory_limit: str = "32GB") -> pd.DataFrame:
    """``ingest_pln_cells.py`` on this run's dedicated pLN slides: each export into one donor
    partition with the ingest's geometry eligibility. The donor of each slide comes from the
    hand-recorded node table; a donor cohort.py or that table withholds is not written."""
    slides = pln_slides(run)
    if not slides:
        print("No dedicated pLN slide among this run's donors (or no pln_exports source); "
              "the pLN route is skipped.")
        return pd.DataFrame()
    if run.begin("pln_ingest", force=force):
        try:
            pln = run.root / "pln"
            exports = pln / "exports"
            exports.mkdir(parents=True, exist_ok=True)
            for donor, path in slides.items():
                if not path.is_file():
                    raise WalkthroughError(f"{donor}: pLN slide export missing at {path}")
                (exports / path.name).symlink_to(path)
            args = ["--source", str(exports), "--out", str(pln / "cells_pln"),
                    "--threads", str(threads), "--memory-limit", memory_limit,
                    "--temp-dir", str(pln / "tmp")]
            _driver(run, "ingest_pln_cells.py " + " ".join(args),
                    "\n".join([_load(PLN_SCRIPTS / "ingest_pln_cells.py", "ingest_pln_cells"),
                               f"raise SystemExit(module.main({args!r}))"]),
                    pln / "ingest.log")
            shutil.rmtree(pln / "tmp", ignore_errors=True)
            # As on the pancreas route: DuckDB writes rows in thread order, and the clustering's
            # seeded subsample is taken by row, so a fixed order makes a rerun cluster the same.
            from multiplex5000.stages.measurement import in_object_id_order

            for partition in sorted((pln / "cells_pln").glob("donor_id=*/roi=*")):
                in_object_id_order(partition)
            run.finish("pln_ingest", slides={d: str(p) for d, p in slides.items()})
        except BaseException as err:
            run.fail("pln_ingest", err)
            raise
    return ingest_accounting(run, tissue="pln")


def run_pln_clusters(run: Run, *, force: bool = False) -> pd.DataFrame:
    """``cluster_pln.py --modality phenocycler --stage cluster``: Leiden clusters per section on
    the eligible cells (log1p, robust z within the section). Uses the producer's own seed."""
    if not run.done("pln_ingest") and not pln_slides(run):
        print("No pLN slides in this run; skipped.")
        return pd.DataFrame()
    if run.begin("pln_clusters", force=force):
        try:
            pln = run.root / "pln"
            args = ["cluster_pln.py", "--modality", "phenocycler", "--stage", "cluster",
                    "--out-root", str(pln / "clusters")]
            _driver(run, " ".join(args), "\n".join([
                _load(PLN_SCRIPTS / "cluster_pln.py", "cluster_pln"),
                f"module.PHENO_CELLS = Path({str(pln / 'cells_pln')!r})",
                f"sys.argv = {args!r}",
                "module.main()"]), pln / "clusters.log")
            run.finish("pln_clusters")
        except BaseException as err:
            run.fail("pln_clusters", err)
            raise
    report = json.loads((run.root / "pln" / "clusters" / "phenocycler" / "cluster_report.json")
                        .read_text())
    rows = [{**{k: v for k, v in r.items() if not isinstance(v, (list, dict))},
             "markers used": len(r.get("markers_used", []))} for r in report["per_donor"]]
    return pd.DataFrame(rows)


def run_pln_typing(run: Run, *, force: bool = False) -> pd.DataFrame:
    """``build_pln_immune_pheno.py``, the declared pLN x PhenoCycler typing, on this run's pLN
    cells and clusters: ``immune_class``, ``immune_subtype`` and ``t_nk_class`` per cell."""
    if not run.done("pln_clusters") and not pln_slides(run):
        print("No pLN slides in this run; skipped.")
        return pd.DataFrame()
    if run.begin("pln_typing", force=force):
        try:
            pln = run.root / "pln"
            _driver(run, "build_pln_immune_pheno.py", "\n".join([
                "import sys",
                f"sys.path.insert(0, {str(TYPING_SCRIPTS)!r})",
                _load(TYPING_SCRIPTS / "build_pln_immune_pheno.py", "build_pln_immune_pheno"),
                f"root = Path({str(pln)!r})",
                # Provenance is recorded relative to REPO; inside a run it is the run's pln/.
                "module.REPO = root",
                "module.PLN_CELLS = root / 'cells_pln'",
                "module.INGEST_REPORT = root / 'cells_pln_ingest_report.json'",
                "module.CLUSTERS = root / 'clusters' / 'phenocycler'",
                "module.OUT = root / 'pheno'",
                "module.REF = module.OUT / '_reference'",
                "sys.argv = ['build_pln_immune_pheno.py']",
                "raise SystemExit(module.main())"]), pln / "typing.log")
            for donor in available(run, "pln"):
                typed = pln_typed(run, donor, ["object_id"])["object_id"].astype(str)
                eligible = pln_cells(run, donor, ["object_id", "qc_analysis_eligible"])
                eligible = set(eligible.loc[eligible.qc_analysis_eligible.astype(bool),
                                            "object_id"].astype(str))
                if not typed.is_unique or set(typed) != eligible:
                    raise WalkthroughError(
                        f"{donor}: typed pLN cells ({len(typed):,}) are not exactly the "
                        f"eligible cells ({len(eligible):,})")
            run.finish("pln_typing")
        except BaseException as err:
            run.fail("pln_typing", err)
            raise
    return pd.read_csv(run.root / "pln" / "pheno" / "per_donor_counts.csv",
                       dtype={"donor_id": str})


def _pln_partition(run: Run, table: str, donor: str) -> list[Path]:
    folder = run.root / "pln" / table / f"donor_id={donor}" / "roi=pln_1"
    files = sorted(folder.glob("*.parquet"))
    if not files:
        raise WalkthroughError(f"no pLN {table} partition for {donor} under {folder.parent}")
    return files


def pln_cells(run: Run, donor: str, columns=None) -> pd.DataFrame:
    import pyarrow.parquet as pq

    frame = pd.concat([pq.read_table(f, columns=columns, partitioning=None).to_pandas()
                       for f in _pln_partition(run, "cells_pln", donor)], ignore_index=True)
    if "object_id" in frame:
        frame["object_id"] = frame["object_id"].astype(str)
    return frame


def pln_typed(run: Run, donor: str, columns=None) -> pd.DataFrame:
    import pyarrow.parquet as pq

    frame = pd.concat([pq.read_table(f, columns=columns, partitioning=None).to_pandas()
                       for f in _pln_partition(run, "pheno", donor)], ignore_index=True)
    if "object_id" in frame:
        frame["object_id"] = frame["object_id"].astype(str)
    return frame


# ------------------------------------------------------------- typed cells, either tissue ----
#: The class column each route's typing writes, and how an empty value reads.
CLASS_COLUMN = {scope.PANCREAS: "refined_class", scope.PLN: "immune_class"}
EMPTY_CLASS = {scope.PANCREAS: "(no class)", scope.PLN: "Not immune"}


def typed(run: Run, donors="all", tissue: str = "pancreas", columns=None) -> pd.DataFrame:
    """Typed cells of the selected donors with position and a ``class`` column.

    Pancreas: the Stage 06 cells off pLN nodes (``ingest_region`` != pLN); ``class`` is
    ``refined_class``. pLN: the declared pLN typing; ``class`` is ``immune_class``, and a cell
    the typing did not call immune reads "Not immune"."""
    chosen, tissue = select(run, donors, tissue)
    frames = []
    for donor in chosen:
        if tissue == scope.PLN:
            frame = pln_typed(run, donor, columns)
            where = pln_cells(run, donor, ["object_id", "X_centroid", "Y_centroid"])
        else:
            frame = with_ingest_region(run, typing_cells(run, donor, columns))
            frame = frame.loc[frame.ingest_region.ne("pLN")].drop(columns="donor_id")
            where = read_partition(run, "cells", donor, ["object_id", "X_centroid",
                                                         "Y_centroid"])
        where = where[["object_id", *[c for c in where.columns if c not in frame]]]
        frame = frame.merge(where, on="object_id", how="left", validate="one_to_one")
        column = CLASS_COLUMN[tissue]
        if column in frame:
            frame["class"] = (frame[column].astype("string").fillna("")
                              .replace("", EMPTY_CLASS[tissue]).astype(str))
        frame.insert(0, "donor_id", donor)
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def class_table(run: Run, donors="all", tissue: str = "pancreas",
                column: str = "class") -> pd.DataFrame:
    """Percent of each donor's typed cells in each class, with the cell count over the
    selection. The denominator is the donor's typed cells of that tissue."""
    frame = typed(run, donors, tissue)
    counts = pd.crosstab(frame[column].fillna("(none)"), frame["donor_id"])
    table = (100 * counts / counts.sum()).round(2)
    table["cells"] = counts.sum(axis=1)
    return table.sort_values("cells", ascending=False)


def marker_values(run: Run, donor: str, tissue: str = "pancreas", markers=None) -> pd.DataFrame:
    """Per-cell marker values on a scale that can be compared across the selected donors.

    Pancreas: Stage 05's aligned values (one scale across sections). pLN: the pLN route aligns
    nothing between sections, so values are put on the clustering's within-section scale
    (log1p, robust z with median and MAD, clipped to [-5, 10])."""
    if scope.tissue(tissue) == scope.PANCREAS:
        frame = aligned(run, donor)
        keep = [m for m in (markers or frame.columns) if m in frame
                and m not in NORMALIZATION_META and m != "in_alignment_block"]
        return frame[["object_id", *keep]]
    module = _cluster_module()
    frame = pln_cells(run, donor)
    names = set(frame.columns)
    channels = [c for c in frame.columns if not c.startswith("Nucleus__")
                and f"Nucleus__{c}" in names and c not in module.PHENO_FEATURE_EXCLUDE
                and frame[c].notna().any()]
    keep = [m for m in (markers or channels) if m in channels]
    # The clustering's population: eligible cells with every chosen value measured.
    frame = frame.loc[frame.qc_analysis_eligible.astype(bool)].dropna(subset=keep)
    values = frame[keep].to_numpy(np.float64)
    z, _, _ = module.robust_z(np.log1p(np.clip(values, 0.0, None)))
    out = pd.DataFrame(np.clip(z, -5.0, 10.0), columns=keep)
    out.insert(0, "object_id", frame["object_id"].to_numpy())
    return out


def marker_evidence(run: Run, donors="all", tissue: str = "pancreas",
                    markers=None) -> pd.DataFrame:
    """Median value of each marker (columns) in each class (rows) over the selected donors'
    typed cells, on the scale ``marker_values`` describes; NaN = unavailable."""
    chosen, tissue = select(run, donors, tissue)
    parts = []
    for donor in chosen:
        calls = typed(run, donor, tissue)[["object_id", "class"]]
        parts.append(calls.merge(marker_values(run, donor, tissue, markers), on="object_id",
                                 how="inner", validate="one_to_one"))
    joined = pd.concat(parts, ignore_index=True)
    present = [c for c in joined.columns if c not in ("object_id", "class")]
    if markers:
        present = [m for m in markers if m in present]
    medians = joined.groupby("class")[present].median()
    return medians.loc[joined["class"].value_counts().index]


def _cluster_module():
    import importlib.util

    if "cluster_pln" not in sys.modules:
        spec = importlib.util.spec_from_file_location("cluster_pln",
                                                      PLN_SCRIPTS / "cluster_pln.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules["cluster_pln"] = module
        spec.loader.exec_module(module)
    return sys.modules["cluster_pln"]


# ---------------------------------------------------------------------- step 7: embedding ----
def embedding_markers(run: Run) -> tuple[list[str], pd.DataFrame]:
    """Markers aligned for every donor of the run and used for typing; the rest with a reason."""
    from multiplex5000.tissues import io60_pancreas_markers

    scales = pd.read_csv(run.root / "normalization" / "scales.csv", dtype={"donor_id": str})
    rows, keep = [], []
    for marker, group in scales.groupby("marker"):
        if marker in io60_pancreas_markers.EXCLUDED_FROM_TYPING:
            reason = "excluded from IO60 pancreas typing"
        elif marker == "DAPI":
            reason = "nuclear stain, not a phenotype marker"
        elif not group["status"].eq("aligned").all():
            reason = "not aligned for every donor: " + ", ".join(
                f"{d}={s}" for d, s in zip(group.donor_id, group.status) if s != "aligned")
        else:
            keep.append(marker)
            continue
        rows.append({"marker": marker, "omitted because": reason})
    return sorted(keep), pd.DataFrame(rows)


def _fit_umap(run: Run, adata, *, n_pcs: int, n_neighbors: int) -> str:
    """PCA -> kNN -> UMAP in place, on the GPU when asked for and present; returns the backend."""
    import scanpy as sc

    gpu = gpu_status(run.settings) if run.settings.use_gpu else {}
    if gpu.get("cupy_gpu_available") and gpu.get("rapids_singlecell"):
        import cupy
        import rapids_singlecell as rsc

        with cupy.cuda.Device(run.settings.gpu_device):
            rsc.get.anndata_to_GPU(adata)
            rsc.pp.pca(adata, n_comps=n_pcs, random_state=run.settings.seed)
            rsc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=n_pcs,
                             random_state=run.settings.seed)
            rsc.tl.umap(adata, random_state=run.settings.seed)
            rsc.get.anndata_to_CPU(adata)
        return f"cuda:{run.settings.gpu_device} (rapids_singlecell)"
    backend = "cpu (scanpy)"
    if run.settings.use_gpu:
        print("GPU requested but rapids_singlecell or a CUDA device is missing; "
              "fitting on the CPU with scanpy.", flush=True)
        backend = "cpu (scanpy; GPU requested, unavailable)"
    sc.pp.pca(adata, n_comps=n_pcs, random_state=run.settings.seed)
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=n_pcs, random_state=run.settings.seed)
    sc.tl.umap(adata, random_state=run.settings.seed)
    return backend


EMBEDDING_STEP = {scope.PANCREAS: "embedding", scope.PLN: "pln_embedding"}


def _pancreas_sample(run: Run, cells_per_donor: int):
    markers, omitted = embedding_markers(run)
    if len(markers) < 3:
        raise WalkthroughError(f"only {len(markers)} markers are aligned in every donor")
    frames, accounting = [], []
    for i, donor in enumerate(run.settings.donors):
        frame = aligned(run, donor, ["object_id", "qc_analysis_eligible", "in_alignment_block",
                                     "X_centroid", "Y_centroid", "cell_region", *markers])
        block = frame.loc[frame.qc_analysis_eligible.astype(bool)
                          & frame.in_alignment_block.astype(bool)]
        admitted = block.loc[block.cell_region.ne("pLN")]
        complete = admitted.dropna(subset=markers)
        sample = sample_rows(complete.sort_values("object_id"), cells_per_donor,
                             run.settings.seed + i).assign(donor_id=donor)
        frames.append(sample)
        accounting.append({"donor": donor, "admitted (pancreas block)": len(block),
                           "on a pLN node, left to the pLN view": len(block) - len(admitted),
                           "with every chosen marker": len(complete),
                           "unavailable value, left out": len(admitted) - len(complete),
                           "sampled": len(sample)})
    cells = pd.concat(frames, ignore_index=True)
    logged = np.log1p(cells[markers].to_numpy(float))
    spread = logged.std(0)
    spread[spread == 0] = 1.0
    X = np.clip((logged - logged.mean(0)) / spread, -10, 10)
    return (cells, X, markers, omitted, pd.DataFrame(accounting),
            "Stage 05 aligned values: log1p, z-score per marker over the sample, clip ±10")


def _pln_sample(run: Run, cells_per_donor: int):
    donors = available(run, "pln")
    if not donors:
        raise WalkthroughError("this run has no pLN cells; run the pLN steps first")
    module = _cluster_module()
    per_donor = {}
    for donor in donors:
        frame = pln_cells(run, donor)
        names = set(frame.columns)
        per_donor[donor] = (frame, {c for c in frame.columns if not c.startswith("Nucleus__")
                                    and f"Nucleus__{c}" in names
                                    and frame[c].notna().any()})
    shared = set.intersection(*(m for _, m in per_donor.values()))
    markers = sorted(shared - set(module.PHENO_FEATURE_EXCLUDE))
    every = set.union(*(m for _, m in per_donor.values()))
    omitted = pd.DataFrame(
        [{"marker": m, "omitted because": "excluded from clustering (stain or reference)"}
         for m in sorted(every & set(module.PHENO_FEATURE_EXCLUDE))]
        + [{"marker": m, "omitted because": "not measured on every selected pLN slide"}
           for m in sorted(every - shared - set(module.PHENO_FEATURE_EXCLUDE))])
    frames, blocks, accounting = [], [], []
    for i, donor in enumerate(donors):
        frame, _ = per_donor[donor]
        eligible = frame.loc[frame.qc_analysis_eligible.astype(bool)]
        complete = eligible.dropna(subset=markers).sort_values("object_id")
        z, _, _ = module.robust_z(np.log1p(np.clip(complete[markers].to_numpy(np.float64),
                                                   0.0, None)))
        z = np.clip(z, -5.0, 10.0)
        pick = sample_rows(complete.assign(_row=np.arange(len(complete))), cells_per_donor,
                           run.settings.seed + i)
        frames.append(pick.assign(donor_id=donor, cell_region="pLN slide"))
        blocks.append(z[pick["_row"].to_numpy()])
        accounting.append({"donor": donor, "admitted (pLN slide)": len(eligible),
                           "with every chosen marker": len(complete),
                           "unavailable value, left out": len(eligible) - len(complete),
                           "sampled": len(pick)})
    cells = pd.concat(frames, ignore_index=True)
    return (cells, np.vstack(blocks), markers, omitted, pd.DataFrame(accounting),
            "pLN clustering's scale: log1p, robust z within each slide, clip [-5, 10]")


def run_embedding(run: Run, *, tissue: str = "pancreas", cells_per_donor: int = 20_000,
                  n_pcs: int = 20, n_neighbors: int = 15, force: bool = False):
    """PCA -> kNN -> UMAP on a seeded per-donor sample of admitted cells of one tissue.

    Pancreas: Stage 05 aligned values of the pancreas-block cells off pLN nodes. pLN: the
    dedicated pLN slides' eligible cells on the pLN clustering's within-slide scale. Each
    tissue is fitted on its own, over every run donor that has it; views then choose donors.
    Identity labels are joined afterwards by object_id and never enter the fit. A cell with an
    unavailable value for a chosen marker is left out, not imputed; the counts are recorded.
    """
    import anndata as ad

    tissue = scope.tissue(tissue)
    step = EMBEDDING_STEP[tissue]
    out = run.root / STEP_OUTPUTS[step][0]
    if run.begin(step, force=force):
        try:
            sample = _pln_sample if tissue == scope.PLN else _pancreas_sample
            cells, X, markers, omitted, accounting, transform = sample(run, cells_per_donor)
            adata = ad.AnnData(X.astype(np.float32),
                               obs=cells[["donor_id", "object_id", "cell_region"]]
                               .astype(str).reset_index(drop=True),
                               var=pd.DataFrame(index=markers))
            adata.obs.index = adata.obs.index.astype(str)
            adata.obsm["spatial"] = cells[["X_centroid", "Y_centroid"]].to_numpy(float)
            n_pcs = min(n_pcs, len(markers) - 1)
            backend = _fit_umap(run, adata, n_pcs=n_pcs, n_neighbors=n_neighbors)
            adata.uns["walkthrough"] = {
                "tissue": tissue, "markers": markers, "transform": transform,
                "cells_per_donor": cells_per_donor, "n_pcs": n_pcs,
                "n_neighbors": n_neighbors, "seed": run.settings.seed, "backend": backend,
                "fit_uses_labels": False}
            out.mkdir(parents=True, exist_ok=True)
            adata.write_h5ad(out / "embedding.h5ad")
            accounting.to_csv(out / "sample_accounting.csv", index=False)
            omitted.to_csv(out / "omitted_markers.csv", index=False)
            run.finish(step, backend=backend, markers=len(markers), cells=int(adata.n_obs))
        except BaseException as err:
            run.fail(step, err)
            raise
    return ad.read_h5ad(out / "embedding.h5ad")


def embedding(run: Run, donors="all", tissue: str = "pancreas"):
    """The tissue's embedding restricted to the selected donors, with each cell's class."""
    import anndata as ad

    chosen, tissue = select(run, donors, tissue)
    run.require(EMBEDDING_STEP[tissue])
    adata = ad.read_h5ad(run.root / STEP_OUTPUTS[EMBEDDING_STEP[tissue]][0] / "embedding.h5ad")
    adata = adata[adata.obs.donor_id.isin(chosen)].copy()
    calls = typed(run, chosen, tissue, ["object_id", CLASS_COLUMN[tissue]])
    calls = calls[["donor_id", "object_id", "class"]]
    obs = adata.obs.reset_index().merge(calls, on=["donor_id", "object_id"], how="left",
                                        validate="one_to_one").set_index("index")
    adata.obs["class"] = obs.loc[adata.obs.index, "class"].fillna("(not typed)").astype(str)
    return adata


# ------------------------------------------------------------------------ comparisons ----
def compare_admission(base: Run, candidate: Run, donor: str) -> pd.DataFrame:
    """Cells whose analysis admission differs between two runs, keyed by object_id."""
    a = read_partition(base, "geometry_qc", donor,
                       ["object_id", "analysis_eligible", "analysis_reason"])
    b = read_partition(candidate, "geometry_qc", donor,
                       ["object_id", "analysis_eligible", "analysis_reason"])
    merged = a.merge(b, on="object_id", how="outer", suffixes=(" (base)", " (candidate)"),
                     indicator=True)
    return (merged.groupby(["_merge", "analysis_eligible (base)",
                            "analysis_eligible (candidate)"], dropna=False, observed=True)
            .size().rename("cells").reset_index())


def compare_values(base: Run, candidate: Run, donor: str, marker: str,
                   table: str = "expression") -> pd.DataFrame:
    """One marker's value in both runs for the cells admitted in both, keyed by object_id."""
    columns = ["object_id", "qc_analysis_eligible", marker]
    a = read_partition(base, table, donor, columns)
    b = read_partition(candidate, table, donor, columns)
    merged = a.merge(b, on="object_id", suffixes=(" (base)", " (candidate)"))
    both = (merged["qc_analysis_eligible (base)"].astype(bool)
            & merged["qc_analysis_eligible (candidate)"].astype(bool))
    return merged.loc[both, ["object_id", f"{marker} (base)", f"{marker} (candidate)"]]


# ----------------------------------------------------------------------------- plots ----
def sample_rows(frame: pd.DataFrame, n: int, seed: int) -> pd.DataFrame:
    """A seeded sample for display only; it never feeds a computation."""
    return frame if len(frame) <= n else frame.sample(n=n, random_state=seed)


def spatial(ax, x, y, values=None, *, categorical=None, s=0.3, title=""):
    """Section coordinates in micrometres, y down as on the slide."""
    import matplotlib.pyplot as plt

    if categorical is not None:
        cats = pd.Categorical(categorical)
        cmap = plt.get_cmap("tab20")
        for i, name in enumerate(cats.categories):
            hit = cats == name
            ax.scatter(np.asarray(x)[hit], np.asarray(y)[hit], s=s, color=cmap(i % 20),
                       label=f"{name} ({int(hit.sum()):,})", rasterized=True)
        ax.legend(markerscale=12, fontsize=7, loc="upper right", frameon=False)
    else:
        sc = ax.scatter(x, y, c=values, s=s, cmap="viridis", rasterized=True)
        plt.colorbar(sc, ax=ax, shrink=0.6)
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("y (µm)")
    ax.set_title(title)


def sections(frames: dict[str, pd.DataFrame], *, color: str | None = None,
             categorical: bool = False, order=None, points: int = 150_000, seed: int = 0,
             ncols: int = 3, s: float = 0.3, title: str = "", vmax_quantile: float = 0.99):
    """One panel per donor section (small multiples), coloured by ``color``.

    ``frames`` maps donor -> a frame with ``X_centroid``/``Y_centroid`` (µm). Categories keep
    the same colour in every panel and share one legend; a continuous colour shares one scale,
    capped at ``vmax_quantile`` over every shown cell so one bright section does not flatten
    the rest. Each panel shows a seeded display sample of at most ``points`` cells."""
    import matplotlib.pyplot as plt

    if not frames:
        raise ScopeError("no section to draw")
    shown = {d: sample_rows(f, points, seed + i) for i, (d, f) in enumerate(frames.items())}
    n = len(shown)
    ncols = min(ncols, n)
    nrows = -(-n // ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.2 * ncols, 5.0 * nrows), squeeze=False)
    handles = {}
    if color and categorical:
        seen = pd.concat([f[color].astype(str) for f in shown.values()])
        names = list(order) if order else seen.value_counts().index.tolist()
        names += [c for c in seen.unique() if c not in names]
        cmap = plt.get_cmap("tab20")
        palette = {c: cmap(i % 20) for i, c in enumerate(names)}
    elif color:
        every = np.concatenate([f[color].to_numpy(float) for f in shown.values()])
        every = every[np.isfinite(every)]
        vmin, vmax = (np.quantile(every, [0.0, vmax_quantile]) if every.size else (0, 1))
    for ax, (donor, frame) in zip(axes.flat, shown.items()):
        x, y = frame["X_centroid"].to_numpy(), frame["Y_centroid"].to_numpy()
        label = f"{donor} ({len(frames[donor]):,} cells)"
        if color is None:
            ax.scatter(x, y, s=s, color="0.3", rasterized=True)
        elif categorical:
            # One layer in a seeded random order, so no class is painted over another.
            values = frame[color].astype(str).to_numpy()
            order_ = np.random.default_rng(seed).permutation(len(values))
            ax.scatter(x[order_], y[order_], s=s, c=[palette[v] for v in values[order_]],
                       rasterized=True)
            for name in palette:
                if name in handles or not (values == name).any():
                    continue
                handles[name] = plt.Line2D([], [], marker="o", linestyle="",
                                           color=palette[name], markersize=5)
        else:
            mappable = ax.scatter(x, y, c=frame[color].to_numpy(float), s=s, cmap="viridis",
                                  vmin=vmin, vmax=vmax, rasterized=True)
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.set_title(label, fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    if handles:
        fig.legend([handles[k] for k in palette if k in handles],
                   [k for k in palette if k in handles], loc="center left",
                   bbox_to_anchor=(1.0, 0.5), fontsize=8, frameon=False)
    elif color:
        fig.colorbar(mappable, ax=axes.ravel().tolist(), shrink=0.6, label=color)
    fig.suptitle(title)
    return fig

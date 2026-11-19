"""The manifest, the deterministic table writer and the state of the exporter's own commit.

The manifest's shape is the contract's (``docs/DISPLAY_DATASET.md``). It holds no timestamp,
host name or absolute path, so the same sources at the same commit give the same bytes.
"""
from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from .sources import REPO, ExportError

SCHEMA_VERSION = 1
DISPLAY_SCHEMA = "senior.display/1"
#: What a typing release can be. Nothing exported today is ``accepted``.
RELEASE_STATUSES = ("provisional", "candidate", "accepted")
#: An evaluation -- an analysis kept outside the typing releases, computed on its own inputs
#: -- has one status, and only an evaluation has it.
KIND_EVALUATION = "evaluation"
EVALUATION_STATUS = "exploratory"
STATUSES = (*RELEASE_STATUSES, EVALUATION_STATUS)
MANIFEST_NAME = "manifest.json"
#: What the commit named in the manifest must hold unchanged: the exporter and the domain files.
WATCHED = ("scripts/senior", "apps/islet/config")
#: Untracked files here would be read by an export without being in the commit it names.
WATCHED_UNTRACKED = ("scripts/senior/export_display_dataset.py", "scripts/senior/display_export",
                     "apps/islet/config")
_HEX40 = re.compile(r"^[0-9a-f]{40}$")


def _git(*arguments: str) -> str:
    done = subprocess.run(["git", "-C", str(REPO), *arguments], capture_output=True, text=True)
    if done.returncode != 0:
        raise ExportError(f"git {' '.join(arguments)} failed: {done.stderr.strip()}")
    return done.stdout


def git_state() -> tuple[str, bool]:
    """(commit, dirty). Dirty means a tracked file under the watched paths differs from the
    commit, or a file the export reads there is not tracked at all. Other paths of the
    checkout are not looked at."""
    commit = _git("rev-parse", "HEAD").strip()
    if not _HEX40.match(commit):
        raise ExportError(f"git rev-parse HEAD did not give a commit: {commit!r}")
    tracked = _git("status", "--porcelain", "--untracked-files=no", "--", *WATCHED)
    untracked = _git("status", "--porcelain", "--untracked-files=all", "--", *WATCHED_UNTRACKED)
    return commit, bool(tracked.strip() or untracked.strip())


def write_table(table: pa.Table, path: Path, *, plain_columns: tuple[str, ...] = (),
                split_columns: tuple[str, ...] = ()) -> None:
    """One table as one Parquet file whose bytes depend only on its values. ``plain_columns``
    are written without a dictionary (a key that never repeats); ``split_columns`` are
    floating-point columns written byte-stream-split, which compresses them better."""
    path.parent.mkdir(parents=True, exist_ok=True)
    apart = set(plain_columns) | set(split_columns)
    pq.write_table(
        table.replace_schema_metadata(None), path,
        compression="zstd", compression_level=9,
        use_dictionary=[name for name in table.column_names if name not in apart] if apart else True,
        use_byte_stream_split=list(split_columns) if split_columns else False,
        write_statistics=True,
        row_group_size=1 << 20, version="2.6", data_page_version="1.0", store_schema=False)


def table_shape(path: Path) -> tuple[int, list[str]]:
    """(rows, column names) of a written table, from its footer alone."""
    meta = pq.ParquetFile(path)
    return meta.metadata.num_rows, list(meta.schema_arrow.names)


def read_tables(folder: Path, entries: dict) -> dict[str, pa.Table]:
    return {name: pq.read_table(folder / entry["path"]) for name, entry in entries.items()}


def build(*, git_commit: str, git_dirty: bool, dataset_id: str, domain: str, viewer: dict,
          releases: dict, tables: dict, label_sets: dict, files: dict,
          expected_images: int) -> dict:
    return {
        "schema_version": SCHEMA_VERSION,
        "git_commit": git_commit,
        "git_dirty": git_dirty,
        "expected_images": expected_images,
        "display": {
            "schema": DISPLAY_SCHEMA,
            "dataset_id": dataset_id,
            "domain": domain,
            "viewer": viewer,
            "releases": releases,
            "tables": tables,
            "label_sets": label_sets,
            "files": files,
        },
    }


def dumps(manifest: dict) -> bytes:
    return (json.dumps(manifest, indent=2, ensure_ascii=False) + "\n").encode("utf-8")


def load(folder: Path) -> dict:
    path = folder / MANIFEST_NAME
    if not path.is_file():
        raise ExportError(f"{folder.name}: no {MANIFEST_NAME}")
    return json.loads(path.read_bytes())


def kind_problems(key: str, release: dict) -> list[str]:
    """A source's kind and status, held to each other: an evaluation is exploratory and
    nothing else is."""
    kind, status = release.get("kind"), release.get("status")
    if status not in STATUSES:
        return [f"{key}: status {status!r} is not one of the contract's"]
    if kind not in (None, KIND_EVALUATION):
        return [f"{key}: kind {kind!r} is not one of the contract's"]
    if (kind == KIND_EVALUATION) != (status == EVALUATION_STATUS):
        return [f"{key}: {EVALUATION_STATUS} is the status of an evaluation, and its only one"]
    return []


def envelope_problems(manifest: dict, allow_dirty: bool = False) -> list[str]:
    """The four keys the release tools read, held to what those tools accept."""
    problems = []
    if manifest.get("schema_version") != SCHEMA_VERSION:
        problems.append(f"schema_version is {manifest.get('schema_version')!r}, not {SCHEMA_VERSION}")
    if not _HEX40.match(str(manifest.get("git_commit", ""))):
        problems.append("git_commit is not a 40-hex commit")
    if manifest.get("git_dirty") is not False and not allow_dirty:
        problems.append("git_dirty is not false: this export cannot be a release")
    display = manifest.get("display")
    if not isinstance(display, dict) or display.get("schema") != DISPLAY_SCHEMA:
        problems.append(f"display.schema is not {DISPLAY_SCHEMA}")
    return problems

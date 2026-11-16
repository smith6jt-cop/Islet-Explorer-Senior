"""Pinned sources: a release folder, the id it must declare and the hash its descriptor must have.

A source is given on the command line as ``<key>=<folder>,<expected release id>,<expected
descriptor sha256>``. The folder is only ever read. Every file read from it is hashed before it
is read and hashed again when the export has finished; a difference stops the run.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
_HEX64 = re.compile(r"^[0-9a-f]{64}$")
_KEY = re.compile(r"^[a-z][a-z0-9_]*$")


class ExportError(RuntimeError):
    """A condition that stops the export or fails the verification."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


@dataclass(frozen=True)
class SourceSpec:
    key: str
    folder: Path
    release_id: str
    descriptor_sha256: str


def parse_source(text: str) -> SourceSpec:
    """``key=folder,release id,sha256`` -> :class:`SourceSpec`. The folder may hold commas; the
    id and the hash may not, so the split is taken from the right."""
    key, sep, rest = text.partition("=")
    parts = rest.rsplit(",", 2)
    if not sep or len(parts) != 3 or not all(parts):
        raise ExportError(
            f"--source {text!r}: expected <key>=<folder>,<release id>,<descriptor sha256>")
    folder, release_id, digest = parts
    if not _KEY.match(key):
        raise ExportError(f"--source {text!r}: the key {key!r} is not a lower-case name")
    digest = digest.strip().lower()
    if not _HEX64.match(digest):
        raise ExportError(f"--source {text!r}: the descriptor sha256 is not 64 hex characters")
    return SourceSpec(key, Path(folder), release_id.strip(), digest)


@dataclass
class PinnedSource:
    """A source folder whose every read is recorded with the hash the file had when read."""

    spec: SourceSpec
    hashes: dict[str, str] = field(default_factory=dict)

    def path(self, name: str) -> Path:
        """The path of one file of the release, hashed on its first use."""
        target = self.spec.folder / name
        if not target.is_file():
            raise ExportError(f"source {self.spec.key}: {name} is not in the release folder")
        if name not in self.hashes:
            self.hashes[name] = sha256_file(target)
        return target

    def sha256(self, name: str) -> str:
        self.path(name)
        return self.hashes[name]

    def json(self, name: str) -> dict:
        return json.loads(self.path(name).read_bytes())

    def check_pin(self, descriptor: str, id_key: str) -> dict:
        """The descriptor, after its hash and the id it declares were held to the pin."""
        if not self.spec.folder.is_dir():
            raise ExportError(f"source {self.spec.key}: the release folder does not exist")
        found = self.sha256(descriptor)
        if found != self.spec.descriptor_sha256:
            raise ExportError(
                f"source {self.spec.key}: {descriptor} has sha256 {found}, but the pin is "
                f"{self.spec.descriptor_sha256}. The release was rewritten or the pin is wrong; "
                "nothing was written.")
        record = self.json(descriptor)
        declared = record.get(id_key)
        if declared != self.spec.release_id:
            raise ExportError(
                f"source {self.spec.key}: {descriptor} declares {id_key} {declared!r}, but the "
                f"pin names {self.spec.release_id!r}; nothing was written.")
        return record

    def recheck(self) -> None:
        """Hash every file that was read once more; a change since the read stops the run."""
        changed = [name for name, digest in sorted(self.hashes.items())
                   if sha256_file(self.spec.folder / name) != digest]
        if changed:
            raise ExportError(
                f"source {self.spec.key}: changed while it was being read: {', '.join(changed)}")


def excluded_on_platform(donor: str, platform: str) -> bool:
    """The central exclusion, asked of this checkout's ``multiplex5000.cohort``. It can only
    remove a donor; the list itself is never restated here."""
    core = str(REPO / "core" / "multiplex5000")
    if core not in sys.path:
        sys.path.insert(0, core)
    from multiplex5000 import cohort

    return bool(cohort.excluded_on(donor, platform))

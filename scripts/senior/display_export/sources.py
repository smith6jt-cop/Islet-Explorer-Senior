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


def parse_pinned(text: str, flag: str) -> tuple[str, Path, str]:
    """``name=path,sha256`` -> (name, path, sha256). The path may hold commas; the hash may not."""
    name, sep, rest = text.partition("=")
    parts = rest.rsplit(",", 1)
    if not sep or not name or len(parts) != 2 or not all(parts):
        raise ExportError(f"{flag} {text!r}: expected <name>=<path>,<sha256>")
    digest = parts[1].strip().lower()
    if not _HEX64.match(digest):
        raise ExportError(f"{flag} {text!r}: the sha256 is not 64 hex characters")
    return name.strip(), Path(parts[0]), digest


@dataclass(frozen=True)
class PinnedFile:
    """One file outside the release that an export reads, and the hash it must have."""

    name: str
    path: Path
    sha256: str

    def checked(self) -> Path:
        if not self.path.is_file():
            raise ExportError(f"{self.name}: the file {self.path.name} does not exist")
        found = sha256_file(self.path)
        if found != self.sha256:
            raise ExportError(f"{self.name}: {self.path.name} has sha256 {found}, but the pin is "
                              f"{self.sha256}; nothing was written.")
        return self.path


@dataclass(frozen=True)
class Layer:
    """Something applied on top of a release: a folder, the hash its pinned file must have and
    the sentence a card prints about it."""

    release: str
    name: str
    folder: Path
    sha256: str
    note: str = ""


@dataclass
class Extras:
    """What a release needs beyond its own folder. Every item is an argument."""

    layers: dict[str, dict[str, Layer]] = field(default_factory=dict)
    cohort_profile: Path | None = None
    donor_status: list[PinnedFile] = field(default_factory=list)
    #: source key -> name -> a file of that source its ``--source`` pin does not bind.
    records: dict[str, dict[str, PinnedFile]] = field(default_factory=dict)

    def layer(self, release: str, name: str) -> Layer:
        found = self.layers.get(release, {}).get(name)
        if found is None:
            raise ExportError(f"source {release}: needs --layer {release}.{name}=<folder>,<sha256>")
        return found

    def record(self, release: str, name: str) -> PinnedFile:
        found = self.records.get(release, {}).get(name)
        if found is None:
            raise ExportError(f"source {release}: needs --record {release}.{name}=<file>,<sha256>")
        return found


def parse_extras(layers: list[str], notes: list[str], cohort_profile: Path | None,
                 donor_status: list[str], records: list[str] | tuple = ()) -> Extras:
    """The ``--layer``, ``--layer-note``, ``--cohort-profile``, ``--donor-status`` and
    ``--record`` arguments."""
    said: dict[str, str] = {}
    for text in notes:
        key, sep, note = text.partition("=")
        if not sep or not note.strip():
            raise ExportError(f"--layer-note {text!r}: expected <release>.<layer>=<sentence>")
        said[key.strip()] = note.strip()
    extras = Extras(cohort_profile=cohort_profile)
    for text in layers:
        key, folder, digest = parse_pinned(text, "--layer")
        release, dot, name = key.partition(".")
        if not dot or not _KEY.match(release) or not _KEY.match(name):
            raise ExportError(f"--layer {text!r}: expected <release>.<layer>=<folder>,<sha256>")
        if name in extras.layers.setdefault(release, {}):
            raise ExportError(f"--layer {key} was given twice")
        extras.layers[release][name] = Layer(release, name, folder, digest, said.pop(key, ""))
    if said:
        raise ExportError(f"--layer-note names layer(s) that were not given: {sorted(said)}")
    seen = set()
    for text in donor_status:
        name, path, digest = parse_pinned(text, "--donor-status")
        if name in seen:
            raise ExportError(f"--donor-status {name} was given twice")
        seen.add(name)
        extras.donor_status.append(PinnedFile(name, path, digest))
    for text in records:
        key, path, digest = parse_pinned(text, "--record")
        release, dot, name = key.partition(".")
        if not dot or not _KEY.match(release) or not _KEY.match(name):
            raise ExportError(f"--record {text!r}: expected <source>.<name>=<file>,<sha256>")
        if name in extras.records.setdefault(release, {}):
            raise ExportError(f"--record {key} was given twice")
        extras.records[release][name] = PinnedFile(key, path, digest)
    return extras


@dataclass
class PinnedSource:
    """A source folder whose every read is recorded with the hash the file had when read."""

    spec: SourceSpec
    hashes: dict[str, str] = field(default_factory=dict)
    #: name -> where a file of the source is kept when it was given by ``--record`` (or lies
    #: beside one that was). It is read, hashed and re-hashed like a file of the folder.
    outside: dict[str, Path] = field(default_factory=dict)

    def _target(self, name: str) -> Path:
        return self.outside.get(name) or self.spec.folder / name

    def path(self, name: str) -> Path:
        """The path of one file of the release, hashed on its first use."""
        target = self._target(name)
        if not target.is_file():
            raise ExportError(f"source {self.spec.key}: {name} is not in the release folder"
                              if name not in self.outside else
                              f"source {self.spec.key}: {name} is not where it was said to be kept")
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
                   if sha256_file(self._target(name)) != digest]
        if changed:
            raise ExportError(
                f"source {self.spec.key}: changed while it was being read: {', '.join(changed)}")


def core_package() -> None:
    """Make this checkout's ``multiplex5000`` importable."""
    core = str(REPO / "core" / "multiplex5000")
    if core not in sys.path:
        sys.path.insert(0, core)


def excluded_on_platform(donor: str, platform: str) -> bool:
    """The central exclusion, asked of this checkout's ``multiplex5000.cohort``. It can only
    remove a donor; the list itself is never restated here."""
    core_package()
    from multiplex5000 import cohort

    return bool(cohort.excluded_on(donor, platform))

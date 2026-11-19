"""What every evaluation source shares.

An evaluation is an analysis kept outside the typing releases and computed on its own inputs.
The manifest holds it as an entry of its own beside the releases, so a card that reads it
names it and never a release:

* its id is the name of its folder; the pin's hash is the hash of its receipt;
* its status is the one an evaluation has (``manifest.EVALUATION_STATUS``), never a release's;
* its status note is a passage of the evaluation's own text, word for word: a note that is
  not found in one of the files the evaluation wrote about itself stops the export;
* a file its receipt does not bind by hash -- a summary table beside the receipt, or a
  receipt kept outside the folder -- is given with ``--record`` and pinned by its own hash.

Nothing here names an evaluation, a donor or a label.
"""
from __future__ import annotations

from pathlib import Path

from . import manifest
from .sources import ExportError, Extras, PinnedSource

KIND = manifest.KIND_EVALUATION
STATUS = manifest.EVALUATION_STATUS


def adopt(source: PinnedSource, extras: Extras, records: dict[str, str]) -> None:
    """Take the files given with ``--record`` into the source, each after its hash was held
    to its pin. ``records`` is record name -> the name the source knows the file by."""
    for name, known_as in records.items():
        source.outside[known_as] = extras.record(source.spec.key, name).checked()


def pinned_receipt(source: PinnedSource, descriptor: str) -> dict:
    """The evaluation's receipt, after its folder's name was held to the pinned id and the
    receipt's hash to the pin."""
    spec = source.spec
    if not spec.folder.is_dir():
        raise ExportError(f"source {spec.key}: the evaluation folder does not exist")
    if spec.folder.name != spec.release_id:
        raise ExportError(
            f"source {spec.key}: the evaluation folder is named {spec.folder.name!r}, but the "
            f"pin names {spec.release_id!r}; nothing was written.")
    found = source.sha256(descriptor)
    if found != spec.descriptor_sha256:
        raise ExportError(
            f"source {spec.key}: {descriptor} has sha256 {found}, but the pin is "
            f"{spec.descriptor_sha256}. The evaluation was rewritten or the pin is wrong; "
            "nothing was written.")
    return source.json(descriptor)


def inside(source: PinnedSource, recorded: str, what: str) -> str:
    """A path the evaluation recorded for one of its own files, as a name inside the folder
    given. The recorded path must pass through a folder named as the evaluation is."""
    parts = Path(str(recorded)).parts
    if source.spec.release_id not in parts:
        raise ExportError(f"source {source.spec.key}: {what} is recorded outside an evaluation "
                          f"folder named {source.spec.release_id}; nothing was written.")
    rest = parts[parts.index(source.spec.release_id) + 1:]
    if not rest or ".." in rest:
        raise ExportError(f"source {source.spec.key}: {what} is not a file of the evaluation")
    return Path(*rest).as_posix()


def records_block(source: PinnedSource, names: dict[str, str]) -> dict:
    """The pinned records as the manifest lists them: a file name and a hash, never a path."""
    return {name: {"file": Path(known_as).name, "sha256": source.sha256(known_as)}
            for name, known_as in names.items()}


def quoted_from(source: PinnedSource, statements: tuple[str, ...], note: str) -> dict:
    """The file of the evaluation's own text that holds ``note`` word for word."""
    note = (note or "").strip()
    for name in statements:
        if note and note in source.path(name).read_text(encoding="utf-8"):
            return {"file": name, "sha256": source.sha256(name)}
    raise ExportError(
        f"source {source.spec.key}: the status note of an evaluation is a passage of its own "
        f"text, word for word; the note given is not found in {', '.join(statements)}")

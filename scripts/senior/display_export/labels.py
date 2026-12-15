"""Labels: every label a table carries must be declared in the domain file.

The domain file declares each label once, under ``labels:``, as a mapping with ``name``,
``sets`` (the label sets it belongs to), ``display``, ``color`` and an optional ``parent``. A
label set of the manifest passes when each of its labels has a declaration whose ``sets``
holds that set. The exporter never renames a label and never supplies a display name.
"""
from __future__ import annotations

from pathlib import Path

import yaml

from .sources import ExportError

REQUIRED_KEYS = ("name", "sets", "display", "color")


def declared_labels(domain_file: Path) -> dict[str, set[str]]:
    """label set -> the label names declared for it."""
    if not domain_file.is_file():
        raise ExportError(f"the domain file {domain_file.name} does not exist")
    document = yaml.safe_load(domain_file.read_text(encoding="utf-8")) or {}
    entries = document.get("labels")
    if not isinstance(entries, list):
        raise ExportError(f"{domain_file.name}: `labels:` is not a list of label declarations")
    declared: dict[str, set[str]] = {}
    seen: set[str] = set()
    for entry in entries:
        if not isinstance(entry, dict):
            raise ExportError(f"{domain_file.name}: a `labels:` entry is not a mapping: {entry!r}")
        missing = [key for key in REQUIRED_KEYS if entry.get(key) in (None, "", [])]
        if missing:
            raise ExportError(
                f"{domain_file.name}: label {entry.get('name')!r} lacks {', '.join(missing)}")
        name = str(entry["name"])
        if name in seen:
            raise ExportError(f"{domain_file.name}: label {name!r} is declared more than once")
        seen.add(name)
        if not isinstance(entry["sets"], list):
            raise ExportError(f"{domain_file.name}: label {name!r}: `sets` is not a list")
        for label_set in entry["sets"]:
            declared.setdefault(str(label_set), set()).add(name)
    return declared


def undeclared(label_sets: dict[str, list[str]], declared: dict[str, set[str]]) -> list[str]:
    """``set: label`` for every label of the tables that the domain file does not declare."""
    return [f"{label_set}: {label}"
            for label_set, labels in sorted(label_sets.items())
            for label in labels
            if label not in declared.get(label_set, set())]


def check(label_sets: dict[str, list[str]], domain_file: Path) -> None:
    missing = undeclared(label_sets, declared_labels(domain_file))
    if missing:
        raise ExportError(
            f"{len(missing)} label(s) in the tables are not declared in {domain_file.name} "
            "(declare each with a display name, a colour and its sets): " + "; ".join(missing))

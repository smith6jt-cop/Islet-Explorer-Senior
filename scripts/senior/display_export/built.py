"""What an adapter hands back: one release read into the contract's tables, nothing written."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import pyarrow as pa


@dataclass
class BuiltTable:
    """One table of the dataset. A partition -- one donor's file of a per-cell table -- is
    not held in memory: it names the table it is a part of and the donor, knows its rows and
    columns, and is read again by ``load`` when it is written."""

    table: pa.Table | None
    unit: str
    source: str
    rows: int | None = None
    columns: list[str] | None = None
    partition_of: str | None = None
    partition: str | None = None
    load: Callable[[], pa.Table] | None = None

    def __post_init__(self) -> None:
        if self.table is not None:
            self.rows, self.columns = self.table.num_rows, self.table.column_names


@dataclass
class Built:
    """One release, read and held in memory; nothing has been written."""

    descriptor: dict
    records: dict[str, int]
    tables: dict[str, BuiltTable]
    label_sets: dict[str, list[str]]
    removed: list[str] = field(default_factory=list)
    #: What was applied on top of the release, as the manifest lists it.
    layers: list[dict] = field(default_factory=list)
    #: Files outside the release that were read, by role: name and sha256, never a path.
    inputs: dict = field(default_factory=dict)
    #: Lines a plan and an export print: what was reconciled, and what could not be applied.
    notes: list[str] = field(default_factory=list)
    #: Everything read from outside the release folder, hashed again when the export ends.
    watched: list = field(default_factory=list)
    #: Disagreements found while the release was read (a per-cell file against the
    #: release's own summaries). Any of them stops an export.
    problems: list[str] = field(default_factory=list)


def plain(table: pa.Table) -> pa.Table:
    """The same rows with ordinary string columns and no schema metadata, so the written file
    depends on nothing but its values."""
    fields = []
    for item in table.schema:
        kind = item.type
        if pa.types.is_large_string(kind) or pa.types.is_dictionary(kind):
            kind = pa.string()
        fields.append(pa.field(item.name, kind))
    return table.cast(pa.schema(fields)).replace_schema_metadata(None).combine_chunks()

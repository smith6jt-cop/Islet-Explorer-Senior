#!/usr/bin/env python
"""Write, plan or verify the display dataset: the one folder every card of the Senior app reads.

    export_display_dataset.py plan   --source <key>=<folder>,<release id>,<descriptor sha256> ...
    export_display_dataset.py export --source ... --domain apps/islet/config/<domain>.yml \\
        --dataset-id <id> --out <staging>/<id>/data --status-note "<why it is provisional>" \\
        --viewer-note "<sentence shown on the Viewer tab>"
    export_display_dataset.py verify <data folder> --source ... [--domain ...]

Image tiles for the Viewer tab (cut by ``export_tissuumaps_static.py tiles``) are named by their
record; ``export`` links each tile set into ``images/`` and lists it under ``display.viewer``:

    --viewer-image <record.json>,<sha256 of the record>   --viewer-store <image-store folder>

A release that needs more than its own folder takes it as arguments too (the Xenium release):

    --layer <key>.<layer>=<folder>,<sha256 of the layer's pinned file>
    --layer-note <key>.<layer>="<the sentence a card prints about it>"
    --cohort-profile <the profile that declares donor aliases and status spellings>
    --donor-status <name>=<file>,<sha256>
    --status-note <key>="<why that release has its status>"

An evaluation -- an analysis kept outside the typing releases -- is a source too, held in the
manifest as an entry of its own. Its id is its folder's name, its pin the hash of its receipt,
its status the one an evaluation has, and its status note a passage of its own text:

    --source <key>=<evaluation folder>,<its name>,<sha256 of its receipt>
    --record <key>.<name>=<file>,<sha256>      a file the receipt does not bind by hash
    --status-note <key>="<a passage of the evaluation's own text, word for word>"

The contract is ``docs/DISPLAY_DATASET.md``. Sources are arguments: no release id, donor,
cohort size or label is written in this code. A source whose descriptor hash or id differs
from its pin stops the run; so does a source file that changes while it is read. Rows are
copied, never re-aggregated, and the totals of what was copied are held to the release's own
records. ``plan`` writes nothing; ``export`` refuses a target that already holds anything.
"""
from __future__ import annotations

import argparse
import os
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from display_export import (  # noqa: E402
    cells, labels, manifest, phenocycler, phenocycler_clusters, probe_image, viewer, xenium,
    xenium_clusters)
from display_export.sources import (  # noqa: E402
    ExportError, Extras, PinnedSource, parse_extras, parse_source, sha256_bytes, sha256_file)

#: source key -> the module that knows that kind of source. Each names its own totals. The
#: last two are evaluations: they declare ``KIND`` and ``STATUS`` and check their own pin.
ADAPTERS = {"phenocycler": phenocycler, "xenium": xenium,
            "phenocycler_clusters": phenocycler_clusters, "xenium_clusters": xenium_clusters}
_DATASET_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_ABSOLUTE = re.compile(r"(?:^|[\s\"'=(])(?:/[^\s/]+/|[A-Za-z]:\\)")


# ---------------------------------------------------------------------------------------------
# reading the sources
# ---------------------------------------------------------------------------------------------

def extras_of(args) -> Extras:
    return parse_extras(args.layer, getattr(args, "layer_note", []), args.cohort_profile,
                        args.donor_status, args.record)


def status_of(adapter, args) -> str:
    """An evaluation has its own status; a release has the one given."""
    return getattr(adapter, "STATUS", None) or args.status


def pinned_descriptor(adapter, source: PinnedSource, extras: Extras) -> dict:
    """The source's descriptor after its pin was checked, the way that kind of source checks it."""
    if hasattr(adapter, "check_pin"):
        return adapter.check_pin(source, extras)
    return source.check_pin(adapter.DESCRIPTOR, adapter.DESCRIPTOR_ID_KEY)


def read_sources(arguments: list[str],
                 extras: Extras | None = None) -> dict[str, tuple[PinnedSource, object]]:
    """source key -> (the pinned source, what its adapter built from it). Nothing is written."""
    if not arguments:
        raise ExportError("no --source was given")
    out: dict[str, tuple[PinnedSource, object]] = {}
    for text in arguments:
        spec = parse_source(text)
        if spec.key in out:
            raise ExportError(f"--source {spec.key} was given twice")
        if spec.key not in ADAPTERS:
            raise ExportError(f"--source {spec.key}: no exporter for that kind of release; "
                              f"known: {', '.join(sorted(ADAPTERS))}")
        source = PinnedSource(spec)
        out[spec.key] = (source, ADAPTERS[spec.key].build(source, extras))
    unused = sorted(set((extras or Extras()).layers) - set(out))
    if unused:
        raise ExportError(f"--layer names release(s) that were not given as a --source: {unused}")
    unused = sorted(set((extras or Extras()).records) - set(out))
    if unused:
        raise ExportError(f"--record names source(s) that were not given as a --source: {unused}")
    return out


def viewer_records(args, sources) -> list[dict]:
    """The tile sets named on the command line, each held to its folder in the image store and
    to the pinned release it was cut for."""
    releases = {}
    for key, (source, built) in sources.items():
        donors = {d for item in built.tables.values()
                  if item.table is not None and "donor" in item.table.column_names
                  for d in item.table["donor"].to_pylist()}
        releases[key] = (source.spec.release_id, source.spec.descriptor_sha256, donors)
    return viewer.read_arguments(getattr(args, "viewer_image", []) or [],
                                 getattr(args, "viewer_store", None), releases)


def recheck(sources) -> None:
    """Hash once more everything that was read: the release folders and what lies outside them."""
    for source, built in sources.values():
        source.recheck()
        for item in built.watched:
            if isinstance(item, PinnedSource):
                item.recheck()
            elif sha256_file(item[0]) != item[1]:
                raise ExportError(f"{item[0].name} changed while it was being read")


def held_to_records(key: str, built) -> list[str]:
    """Differences between the built tables and the release's own records, and among the
    tables. A removed donor is named, so a total that moved is never unexplained."""
    adapter = ADAPTERS[key]
    tables = {name: item.table for name, item in built.tables.items() if item.table is not None}
    problems = [f"{key}: {text}" for text in [*built.problems, *adapter.consistency(tables)]]
    parts: dict[str, dict] = {}
    for item in built.tables.values():
        if item.partition_of is not None:
            parts.setdefault(item.partition_of, {})[item.partition] = item.rows
    if hasattr(adapter, "partition_problems"):
        problems += [f"{key}: {text}" for text in adapter.partition_problems(tables, parts)]
    found = adapter.totals(tables)
    for total in adapter.TOTALS:
        if found[total] != built.records[total]:
            problems.append(
                f"{key}: {adapter.TOTAL_WORDS[total]}: the release records {built.records[total]:,}, "
                f"the tables hold {found[total]:,}")
    if built.removed and problems:
        problems.insert(0, f"{key}: removed by the central exclusion on "
                           f"{adapter.PLATFORM}: {', '.join(built.removed)}. The release's "
                           "records include them, so its totals cannot be confirmed.")
    return problems


def all_label_sets(sources) -> dict[str, list[str]]:
    merged: dict[str, list[str]] = {}
    for _, built in sources.values():
        for name, values in built.label_sets.items():
            if name in merged:
                raise ExportError(f"label set {name} comes from two releases")
            merged[name] = values
    return dict(sorted(merged.items()))


def check_labels(label_sets, domain: Path | None, allow_undeclared: bool) -> str:
    if allow_undeclared:
        return "labels: NOT checked against a domain file (--allow-undeclared-labels)"
    if domain is None:
        raise ExportError("--domain is required: every label must be declared in the domain file")
    labels.check(label_sets, domain)
    count = sum(len(values) for values in label_sets.values())
    return f"labels: {count} in {len(label_sets)} sets, all declared in {domain.name}"


# ---------------------------------------------------------------------------------------------
# plan
# ---------------------------------------------------------------------------------------------

def describe(sources, out: Path | None, records: list[dict] | None = None) -> list[str]:
    lines = [f"target folder: {out if out is not None else '(none given)'}"]
    for key, (source, built) in sources.items():
        lines.append(f"{getattr(ADAPTERS[key], 'KIND', None) or 'release'} {key}: "
                     f"{source.spec.release_id}  descriptor sha256 "
                     f"{source.spec.descriptor_sha256} (matches the pin)")
        if built.removed:
            lines.append(f"  removed by the central exclusion: {', '.join(built.removed)}")
        lines.append(f"  about/{key}.json  <- {ADAPTERS[key].DESCRIPTOR}, byte for byte")
        for name, item in built.tables.items():
            if item.partition_of is not None:
                continue
            lines.append(f"  {f'tables/{name}.parquet':<40} {item.rows:>9,} rows  "
                         f"{len(item.columns):>2} columns  <- {item.source}")
        for whole in sorted({item.partition_of for item in built.tables.values()
                             if item.partition_of is not None}):
            parts = [item for item in built.tables.values() if item.partition_of == whole]
            lines.append(f"  {f'tables/{whole}/':<40} {sum(p.rows for p in parts):>9,} rows  "
                         f"{len(parts[0].columns):>2} columns  in {len(parts)} files, one per "
                         "donor  <- each donor's cell file")
        for total in ADAPTERS[key].TOTALS:
            lines.append(f"  {ADAPTERS[key].TOTAL_WORDS[total]:<26} release records "
                         f"{built.records[total]:>12,}")
        for layer in built.layers:
            lines.append(f"  layer {layer['name']}: {layer['id']}  sha256 {layer['sha256']} "
                         "(matches the pin)")
        for note in built.notes:
            lines.append(f"  {note}")
    lines.append(f"{probe_image.RELATIVE_PATH}  synthetic, {len(probe_image.probe_bytes()):,} bytes")
    for record in records or []:
        lines.append(f"images/{record['store']}/  viewer tiles of one donor of release "
                     f"{record['release']}: {len(record['layers'])} channels, "
                     f"{record['tiles']:,} tile files (as computed from "
                     f"{record['width']} x {record['height']} pixels), {record['bytes']:,} bytes")
    lines.append(manifest.MANIFEST_NAME)
    return lines


def command_plan(args) -> int:
    sources = read_sources(args.source, extras_of(args))
    problems = [p for key, (_, built) in sources.items() for p in held_to_records(key, built)]
    try:
        records = viewer_records(args, sources)
    except ExportError as error:
        records = []
        problems.append(str(error))
    print("\n".join(describe(sources, args.out, records)))
    if args.domain is not None or args.allow_undeclared_labels:
        try:
            print(check_labels(all_label_sets(sources), args.domain, args.allow_undeclared_labels))
        except ExportError as error:
            problems.append(str(error))
    recheck(sources)
    for problem in problems:
        print(f"WOULD STOP: {problem}", file=sys.stderr)
    print("plan: nothing was written" + ("" if not problems else "; an export would stop"))
    return 1 if problems else 0


# ---------------------------------------------------------------------------------------------
# export
# ---------------------------------------------------------------------------------------------

def _refuse_flags(args) -> None:
    if args.production and (args.allow_dirty or args.allow_undeclared_labels):
        raise ExportError("--production refuses --allow-dirty and --allow-undeclared-labels")
    if args.status not in manifest.RELEASE_STATUSES:
        raise ExportError(f"--status must be one of {', '.join(manifest.RELEASE_STATUSES)}")
    for name in ("viewer_note", "dataset_id"):
        if not (getattr(args, name) or "").strip():
            raise ExportError(f"--{name.replace('_', '-')} is required and may not be empty")
    if not _DATASET_ID.match(args.dataset_id):
        raise ExportError(f"--dataset-id {args.dataset_id!r} is not a plain name")
    if args.out.name != "data" or args.out.parent.name != args.dataset_id:
        raise ExportError("--out must be <staging>/<dataset id>/data, as the contract lays it out")
    if args.out.exists() and (not args.out.is_dir() or any(args.out.iterdir())):
        raise ExportError(f"refusing: {args.out} exists and is not empty")


def status_notes(arguments: list[str], keys: list[str]) -> dict[str, str]:
    """release key -> its status note. ``<key>=<sentence>`` is that release's; a sentence with
    no release key in front is the note of every release that has none of its own."""
    own: dict[str, str] = {}
    general = None
    for text in arguments:
        key, sep, note = text.partition("=")
        if sep and key.strip() in keys:
            if key.strip() in own:
                raise ExportError(f"--status-note {key.strip()} was given twice")
            own[key.strip()] = note.strip()
        elif general is not None:
            raise ExportError("--status-note was given twice without a release key")
        else:
            general = text.strip()
    for key in keys:
        own.setdefault(key, general or "")
        if not own[key]:
            raise ExportError(f"--status-note is required for release {key} and may not be empty")
    return own


def write_dataset(folder: Path, sources, args, commit: str, dirty: bool,
                  records: list[dict] | None = None) -> dict:
    """Write the whole dataset into ``folder`` (which must be new) and return its manifest."""
    releases, tables, files = {}, {}, {}
    notes = status_notes(args.status_note, list(sources))
    for key, (source, built) in sources.items():
        adapter = ADAPTERS[key]
        about = f"about/{key}.json"
        (folder / "about").mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source.path(adapter.DESCRIPTOR), folder / about)
        if sha256_file(folder / about) != source.spec.descriptor_sha256:
            raise ExportError(f"{about}: the copy of the descriptor does not have the pinned hash")
        releases[key] = {
            "release_id": source.spec.release_id,
            "modality": adapter.MODALITY,
            "status": status_of(adapter, args),
            "status_note": notes[key],
            "descriptor": about,
            "descriptor_sha256": source.spec.descriptor_sha256,
            "counts": {total: built.records[total] for total in adapter.TOTALS},
            "layers": built.layers,
        }
        if getattr(adapter, "KIND", None):
            # An evaluation: marked as one, and its note is a passage of its own text.
            releases[key] = {"kind": adapter.KIND, **releases[key],
                             "quoted_from": adapter.quoted_from(source, notes[key])}
        if built.inputs:
            releases[key]["inputs"] = built.inputs
        for name, item in built.tables.items():
            if name in tables:
                raise ExportError(f"table {name} comes from two releases")
            if item.partition_of is not None:
                tables[name] = write_partition(folder, key, source, item)
                continue
            relative = f"tables/{name}.parquet"
            manifest.write_table(item.table, folder / relative)
            tables[name] = {
                "path": relative,
                "sha256": sha256_file(folder / relative),
                "rows": item.table.num_rows,
                "release": key,
                "unit": item.unit,
                "columns": item.table.column_names,
                "source": item.source,
                "source_sha256": source.sha256(item.source),
            }
    probe = probe_image.probe_bytes()
    target = folder / probe_image.RELATIVE_PATH
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(probe)
    files[probe_image.RELATIVE_PATH] = {"sha256": sha256_bytes(probe), "role": probe_image.ROLE}
    for record in records or []:
        # A tile set goes into the image folder under its opaque name, file for file.
        how = viewer.link_tree(args.viewer_store / record["store"],
                               folder / "images" / record["store"])
        problems = viewer.folder_problems(folder / "images" / record["store"], record,
                                          hash_files=how != "linked")
        if problems:
            raise ExportError("the tile set in the dataset is not its record:\n  "
                              + "\n  ".join(problems))
    document = manifest.build(
        git_commit=commit, git_dirty=dirty, dataset_id=args.dataset_id,
        domain=args.domain.name if args.domain is not None else "",
        viewer=viewer.block(args.viewer_note.strip(), records or []), releases=releases,
        tables=tables,
        label_sets=all_label_sets(sources), files=files,
        expected_images=sum(1 for name in files if name.endswith(".ome.tiff")))
    (folder / manifest.MANIFEST_NAME).write_bytes(manifest.dumps(document))
    return document


def write_partition(folder: Path, key: str, source, item) -> dict:
    """One donor's file of a per-cell table, read again and written under a name taken from
    its own content, never from the donor. Returns its manifest entry."""
    table = item.load()
    if table.num_rows != item.rows or table.column_names != item.columns:
        raise ExportError(f"{item.source}: its cells changed while the export ran")
    scratch = folder / "tables" / item.partition_of / "writing.parquet"
    manifest.write_table(table, scratch, plain_columns=cells.PLAIN_COLUMNS,
                         split_columns=cells.SPLIT_COLUMNS)
    del table
    digest = sha256_file(scratch)
    relative = f"tables/{item.partition_of}/c-{digest[:16]}.parquet"
    os.rename(scratch, folder / relative)
    return {
        "path": relative, "sha256": digest, "rows": item.rows, "release": key,
        "unit": item.unit, "columns": item.columns, "source": item.source,
        "source_sha256": source.sha256(item.source),
        "partition_of": item.partition_of, "partition": item.partition,
        "bytes": (folder / relative).stat().st_size,
    }


def command_export(args) -> int:
    _refuse_flags(args)
    commit, dirty = manifest.git_state()
    if dirty and not args.allow_dirty:
        raise ExportError(
            "refusing: the exporter or a domain file differs from the commit the manifest would "
            f"name ({', '.join(manifest.WATCHED)}). Commit first; --allow-dirty writes "
            "git_dirty: true, which no release accepts.")
    extras = extras_of(args)
    notes = status_notes(args.status_note, [parse_source(text).key for text in args.source])
    sources = read_sources(args.source, extras)
    problems = [p for key, (_, built) in sources.items() for p in held_to_records(key, built)]
    if problems:
        raise ExportError("nothing was written:\n  " + "\n  ".join(problems))
    for key, (source, _) in sources.items():
        if getattr(ADAPTERS[key], "KIND", None):
            ADAPTERS[key].quoted_from(source, notes[key])     # refuses a note that is not a quote
    label_line = check_labels(all_label_sets(sources), args.domain, args.allow_undeclared_labels)
    records = viewer_records(args, sources)

    partial = args.out.with_name(args.out.name + ".partial")
    if partial.exists():
        raise ExportError(f"refusing: {partial} is left from an export that did not finish")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    partial.mkdir()
    try:
        document = write_dataset(partial, sources, args, commit, dirty, records)
        recheck(sources)
        if args.out.exists():
            args.out.rmdir()            # empty, checked above; anything else fails here
        os.rename(partial, args.out)
    except BaseException:
        shutil.rmtree(partial, ignore_errors=True)
        raise
    print("\n".join(describe(sources, args.out, records)))
    print(label_line)
    print(f"exported {document['display']['dataset_id']} at commit {commit}"
          + ("  (git_dirty: true -- not usable for a release)" if dirty else ""))
    return 0


# ---------------------------------------------------------------------------------------------
# verify
# ---------------------------------------------------------------------------------------------

def _strings(value):
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for item in value.values():
            yield from _strings(item)
    elif isinstance(value, list):
        for item in value:
            yield from _strings(item)


def verify_viewer(folder: Path, display: dict, present: set[str]) -> tuple[set[str], list[str], list[str]]:
    """(the files that are viewer tiles, problems, lines). Every tile set the manifest lists
    is held to its entry: only tiles, the count computed from the image's size, the recorded
    bytes and content hash. A tile's name is coordinates, so it is not held to the donor-id
    rule; its folder's name is."""
    block = display.get("viewer")
    if not isinstance(block, dict) or block.get("backend") not in (viewer.BACKEND_NONE, viewer.BACKEND):
        return set(), ["display.viewer is missing or names an unknown backend"], []
    if not isinstance(block.get("note"), str) or not block["note"].strip():
        return set(), ["display.viewer.note is missing"], []
    images = block.get("images") or []
    if block["backend"] == viewer.BACKEND_NONE:
        return set(), (["display.viewer: backend none but images are listed"] if images else []), []
    problems, lines, tiles, stores, names = [], [], set(), set(), []
    releases = display.get("releases", {})
    if block.get("tile_format") != viewer.TILE_FORMAT:
        problems.append("display.viewer.tile_format is not the contract's")
    if not images:
        problems.append(f"display.viewer: backend {viewer.BACKEND} with no image")
    for entry in images:
        release = releases.get(entry.get("release") if isinstance(entry, dict) else None)
        if release is None:
            problems.append("display.viewer: an image names a release the manifest does not hold")
            continue
        record = dict(entry, release_id=release.get("release_id"),
                      release_descriptor_sha256=release.get("descriptor_sha256"))
        found = viewer.folder_problems(folder / "images" / str(entry.get("store")), record)
        problems += [f"display.viewer: {text}" for text in found]
        if found:
            continue
        if entry["store"] in stores:
            problems.append("display.viewer: two images name one tile set")
        stores.add(entry["store"])
        prefix = f"images/{entry['store']}/"
        tiles |= {name for name in present if name.startswith(prefix)}
        for layer in entry["layers"]:
            if layer["name"] not in names:
                names.append(layer["name"])
        lines.append(f"viewer tiles {entry['store']}: {len(entry['layers'])} channels, "
                     f"{entry['tiles']:,} tile files (computed and present), "
                     f"{entry['bytes']:,} bytes, content hash matches")
    if not problems and block.get("layers") != names:
        problems.append("display.viewer.layers is not the layer names of its images")
    return tiles, problems, lines


def verify(folder: Path, source_arguments: list[str], domain: Path | None,
           allow_dirty: bool = False, extras: Extras | None = None) -> tuple[list[str], list[str]]:
    """(lines to print, problems). Re-hashes every table and file against the manifest and the
    source descriptor against the pin, and sets the release's own totals beside the totals
    recomputed from the exported tables."""
    lines: list[str] = []
    extras = extras or Extras()
    document = manifest.load(folder)
    problems = manifest.envelope_problems(document, allow_dirty)
    display = document.get("display") or {}
    lines.append(f"display dataset {display.get('dataset_id')}  commit {document.get('git_commit')}"
                 f"  git_dirty {str(document.get('git_dirty')).lower()}")
    specs = {spec.key: spec for spec in map(parse_source, source_arguments)}
    releases, entries = display.get("releases", {}), display.get("tables", {})
    files = display.get("files", {})
    if sorted(specs) != sorted(releases):
        problems.append(f"releases in the manifest {sorted(releases)} are not the sources given "
                        f"{sorted(specs)}")

    # every file of the folder is one the manifest names, and the reverse
    expected = {manifest.MANIFEST_NAME, *(r["descriptor"] for r in releases.values()),
                *(e["path"] for e in entries.values()), *files}
    present = {p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()}
    tiles, tile_problems, tile_lines = verify_viewer(folder, display, present)
    problems += tile_problems
    lines += tile_lines
    present -= tiles
    for name in sorted(present - expected):
        problems.append(f"{name}: in the folder but not in the manifest")
    for name in sorted(expected - present):
        problems.append(f"{name}: in the manifest but not in the folder")

    matched = 0
    for name, entry in sorted(entries.items()):
        path = folder / entry["path"]
        if not path.is_file():
            continue
        if sha256_file(path) == entry["sha256"]:
            matched += 1
        else:
            problems.append(f"{entry['path']}: sha256 differs from the manifest")
    lines.append(f"tables: {len(entries)} in the manifest, {matched} match their sha256")
    for name, entry in sorted(files.items()):
        if (folder / name).is_file() and sha256_file(folder / name) != entry["sha256"]:
            problems.append(f"{name}: sha256 differs from the manifest")
    images = sorted(name for name in present if name.endswith(".ome.tiff"))
    if len(images) != document.get("expected_images"):
        problems.append(f"expected_images is {document.get('expected_images')}, the folder holds "
                        f"{len(images)}")
    for text in _strings(document):
        if _ABSOLUTE.search(text):
            problems.append(f"the manifest holds an absolute path: {text!r}")

    # A partition (one donor's file of a per-cell table) is never read whole: its hash was
    # checked above, and its rows and columns are read from its footer.
    partitions = {n: e for n, e in entries.items() if e.get("partition_of")}
    try:
        on_disk = manifest.read_tables(
            folder, {n: e for n, e in entries.items()
                     if n not in partitions and (folder / e["path"]).is_file()})
    except Exception as error:  # an unreadable table is a finding, not a crash
        problems.append(f"a table could not be read: {error}")
        on_disk = {}
    for name, table in sorted(on_disk.items()):
        entry = entries[name]
        if table.num_rows != entry["rows"]:
            problems.append(f"{name}: {table.num_rows} rows, the manifest says {entry['rows']}")
        if table.column_names != entry["columns"]:
            problems.append(f"{name}: its columns are not the manifest's")
    parts: dict[str, dict[str, dict]] = {}
    for name, entry in sorted(partitions.items()):
        path = folder / entry["path"]
        if not path.is_file():
            continue
        try:
            rows, columns = manifest.table_shape(path)
        except Exception as error:
            problems.append(f"{entry['path']}: could not be read: {error}")
            continue
        if rows != entry["rows"]:
            problems.append(f"{entry['path']}: {rows} rows, the manifest says {entry['rows']}")
        if columns != entry["columns"]:
            problems.append(f"{entry['path']}: its columns are not the manifest's")
        if path.stat().st_size != entry.get("bytes"):
            problems.append(f"{entry['path']}: its size is not the manifest's")
        if entry["partition"] in parts.setdefault(entry["release"], {}).setdefault(
                entry["partition_of"], {}):
            problems.append(f"{entry['partition_of']}: two files for one donor")
        parts[entry["release"]][entry["partition_of"]][entry["partition"]] = {
            "rows": rows, "bytes": path.stat().st_size}

    found_labels: dict[str, list[str]] = {}
    for key, release in sorted(releases.items()):
        if key not in specs or key not in ADAPTERS:
            continue
        adapter, spec = ADAPTERS[key], specs[key]
        evaluation = getattr(adapter, "KIND", None)
        lines.append(f"{evaluation or 'release'} {key}: {release.get('release_id')}  "
                     f"status {release.get('status')}")
        problems += manifest.kind_problems(key, release)
        if release.get("kind") != evaluation:
            problems.append(f"{key}: the manifest's kind {release.get('kind')!r} is not that "
                            "of the source given")
        own = {n: t for n, t in on_disk.items() if entries[n]["release"] == key}
        try:
            source = PinnedSource(spec)
            pinned_descriptor(adapter, source, extras)
            if evaluation:
                if adapter.quoted_from(source, release.get("status_note")) != release.get("quoted_from"):
                    raise ExportError(f"{key}: its status note is not the passage the manifest "
                                      "says it quotes")
                pinned = (release.get("inputs") or {}).get("records") or {}
                for name in adapter.RECORDS:
                    if (pinned.get(name) or {}).get("sha256") != extras.record(key, name).sha256:
                        raise ExportError(f"{key}: record {name}: the manifest's sha256 is not "
                                          "the pin given")
            for layer in release.get("layers") or []:
                given = extras.layer(key, layer["name"])
                if given.sha256 != layer["sha256"]:
                    raise ExportError(f"{key}: layer {layer['name']}: the manifest's sha256 is "
                                      "not the pin given")
                lines.append(f"  layer {layer['name']}: {layer['id']}  sha256 {layer['sha256']}")
            records = adapter.read_records(source, extras)
        except ExportError as error:
            problems.append(str(error))
            continue
        lines.append(f"  source descriptor sha256 {spec.descriptor_sha256}: matches the pin")
        if release.get("descriptor_sha256") != spec.descriptor_sha256:
            problems.append(f"{key}: the manifest's descriptor_sha256 is not the pin")
        if release.get("release_id") != spec.release_id:
            problems.append(f"{key}: the manifest's release_id is not the pinned id")
        about = folder / str(release.get("descriptor"))
        if about.is_file() and sha256_file(about) != spec.descriptor_sha256:
            problems.append(f"{release.get('descriptor')}: not the pinned descriptor, byte for byte")
        for name in sorted(own):
            entry = entries[name]
            if source.sha256(entry["source"]) != entry["source_sha256"]:
                problems.append(f"{name}: its source {entry['source']} changed since the export")
        missing = [n for n, e in entries.items()
                   if e["release"] == key and n not in own and n not in partitions]
        if missing:
            problems.append(f"{key}: table(s) unreadable or absent: {sorted(missing)}")
            continue
        try:
            problems += [f"{key}: {text}" for text in adapter.consistency(own)]
            if hasattr(adapter, "partition_problems"):
                problems += [f"{key}: {text}" for text in adapter.partition_problems(
                    own, {whole: {donor: part["rows"] for donor, part in by_donor.items()}
                          for whole, by_donor in parts.get(key, {}).items()})]
            found = adapter.totals(own)
            present_excluded = adapter.excluded_present(own)
            found_labels.update(adapter.label_sets(own))
            donors = sorted({d for t in own.values() for d in t["donor"].to_pylist()})
        except Exception as error:
            problems.append(f"{key}: the tables could not be totalled: {error!r}")
            continue
        if present_excluded:
            problems.append(f"{key}: centrally excluded donor(s) are in the tables: "
                            f"{', '.join(present_excluded)}")
        lines.append(f"  {'total':<26} {'release record':>14} {'exported tables':>16} {'manifest':>12}")
        for total in adapter.TOTALS:
            listed = (release.get("counts") or {}).get(total)
            same = found[total] == records[total] == listed
            shown = f"{listed:,}" if isinstance(listed, int) else "absent"
            lines.append(f"  {adapter.TOTAL_WORDS[total]:<26} {records[total]:>14,} {found[total]:>16,} "
                         f"{shown:>12}  {'same' if same else 'DIFFERENT'}")
            if not same:
                problems.append(f"{key}: {adapter.TOTAL_WORDS[total]}: release record {records[total]}, "
                                f"exported tables {found[total]}, manifest {listed}")
        for name in sorted(present):
            stem = Path(name).name
            if any(re.search(rf"(?<![0-9A-Za-z]){re.escape(d)}(?![0-9A-Za-z])", stem) for d in donors):
                problems.append(f"{name}: the file name carries a donor id")
        for name, table in sorted(own.items()):
            lines.append(f"  {name:<24} {table.num_rows:>10,} rows")
        for whole, by_donor in sorted(parts.get(key, {}).items()):
            sizes = [part["bytes"] for part in by_donor.values()]
            lines.append(f"  {whole:<24} {sum(part['rows'] for part in by_donor.values()):>10,} rows  "
                         f"in {len(by_donor)} files, one per donor: {sum(sizes):,} bytes "
                         f"({min(sizes):,} to {max(sizes):,} per donor)")

    listed_labels = display.get("label_sets", {})
    if found_labels and found_labels != listed_labels:
        problems.append("label_sets in the manifest are not the labels present in the tables")
    if domain is not None:
        if display.get("domain") != domain.name:
            problems.append(f"the manifest names domain {display.get('domain')!r}, not {domain.name}")
        missing = labels.undeclared(listed_labels, labels.declared_labels(domain))
        if missing:
            problems.append(f"labels not declared in {domain.name}: " + "; ".join(missing))
        else:
            lines.append(f"labels: {sum(map(len, listed_labels.values()))} in {len(listed_labels)} "
                         f"sets, all declared in {domain.name}")
    return lines, problems


def command_verify(args) -> int:
    lines, problems = verify(args.folder, args.source, args.domain, args.allow_dirty,
                             extras_of(args))
    print("\n".join(lines))
    for problem in problems:
        print(f"ERROR: {problem}", file=sys.stderr)
    print("verify: OK" if not problems else f"verify: FAILED ({len(problems)} problem(s))")
    return 1 if problems else 0


# ---------------------------------------------------------------------------------------------

def parser() -> argparse.ArgumentParser:
    top = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = top.add_subparsers(dest="command", required=True)

    def extra(sub):
        sub.add_argument("--layer", action="append", default=[], metavar="KEY.LAYER=FOLDER,SHA256",
                         help="something applied on top of a release, pinned by one file's hash")
        sub.add_argument("--record", action="append", default=[], metavar="KEY.NAME=FILE,SHA256",
                         help="a file of a source that its --source pin does not bind by hash: "
                              "a summary beside the receipt, or a receipt kept outside the folder")
        sub.add_argument("--cohort-profile", type=Path,
                         help="the profile that declares donor aliases and status spellings")
        sub.add_argument("--donor-status", action="append", default=[], metavar="NAME=FILE,SHA256",
                         help="a recorded source of disease status; repeat for each")

    def common(sub, out_required: bool):
        sub.add_argument("--source", action="append", default=[], metavar="KEY=FOLDER,ID,SHA256",
                         help="a pinned release; repeat for each")
        sub.add_argument("--domain", type=Path, help="the domain file that declares every label")
        extra(sub)
        sub.add_argument("--layer-note", action="append", default=[], metavar="KEY.LAYER=SENTENCE",
                         help="the sentence a card prints about a layer")
        sub.add_argument("--out", type=Path, required=out_required,
                         help="<staging>/<dataset id>/data")
        sub.add_argument("--viewer-image", action="append", default=[], metavar="RECORD,SHA256",
                         help="a tile set's record (export_tissuumaps_static.py tiles); repeat")
        sub.add_argument("--viewer-store", type=Path,
                         help="the image-store folder that holds the tile sets")
        sub.add_argument("--allow-undeclared-labels", action="store_true",
                         help="skip the label check; refused with --production")

    plan = commands.add_parser("plan", help="print what an export would write; writes nothing")
    common(plan, out_required=False)
    plan.set_defaults(run=command_plan)

    export = commands.add_parser("export", help="write the dataset into a new folder")
    common(export, out_required=True)
    export.add_argument("--dataset-id", required=True)
    export.add_argument("--status", default=manifest.RELEASE_STATUSES[0],
                        choices=manifest.RELEASE_STATUSES,
                        help="the status of every typing release; an evaluation has its own")
    export.add_argument("--status-note", required=True, action="append", metavar="[KEY=]SENTENCE",
                        help="one sentence: why a release has that status; repeat with "
                             "<key>= in front for a release with a note of its own")
    export.add_argument("--viewer-note", required=True, help="the sentence the Viewer tab shows")
    export.add_argument("--allow-dirty", action="store_true",
                        help="write git_dirty: true; refused with --production")
    export.add_argument("--production", action="store_true",
                        help="refuse every --allow-* flag")
    export.set_defaults(run=command_export)

    check = commands.add_parser("verify", help="re-hash a written dataset and re-total it")
    check.add_argument("folder", type=Path)
    check.add_argument("--source", action="append", default=[], metavar="KEY=FOLDER,ID,SHA256")
    check.add_argument("--domain", type=Path)
    extra(check)
    check.add_argument("--allow-dirty", action="store_true",
                       help="do not fail on git_dirty: true (a test export)")
    check.set_defaults(run=command_verify)
    return top


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    try:
        return args.run(args)
    except ExportError as error:
        print(f"export_display_dataset: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

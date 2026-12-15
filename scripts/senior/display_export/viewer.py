"""The viewer block of the display dataset: image tiles in the image store.

A *tile set* is one donor's image cut into Deep Zoom tiles, one pyramid per channel, in one
folder of the image store whose name says nothing about the donor (``t-`` and 16 hex
characters of the folder's own content hash). The folder holds ``<n>.dzi`` and
``<n>_files/<level>/<column>_<row>.jpg`` and nothing else. ``export_tissuumaps_static.py
tiles`` writes it together with a *record* (a JSON file kept outside the image store); the
dataset exporter reads the record, checks the folder against it, links the folder into
``images/`` and writes the record into ``display.viewer``.

Nothing here names a donor, a release or a marker; the contract is ``docs/DISPLAY_DATASET.md``.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
from pathlib import Path

from .sources import ExportError, sha256_file

BACKEND_NONE = "none"
BACKEND = "tissuumaps-static"
RECORD_SCHEMA = "senior.viewer-tiles/1"
#: What the plan fixed: whole panel, JPEG quality 90, 1022-pixel tiles (1024 with the overlap).
TILE_FORMAT = {"layout": "deepzoom", "format": "jpg", "quality": 90, "tile_size": 1022, "overlap": 1}

STORE_NAME = re.compile(r"^t-[0-9a-f]{16}$")
DZI_NAME = re.compile(r"^[0-9]{2,4}\.dzi$")
_TILE_PATH = re.compile(r"^([0-9]{2,4})_files/([0-9]{1,2})/([0-9]{1,5})_([0-9]{1,5})\.jpg$")
LAYER_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9 _.+()\[\]/-]{0,79}$")
COLOR = re.compile(r"^[0-9]{1,3},[0-9]{1,3},[0-9]{1,3}$")
COMPOSITES = ("lighter", "source-over")
_HEX64 = re.compile(r"^[0-9a-f]{64}$")


# ---------------------------------------------------------------------------------------------
# the tile count, computed from the image's size
# ---------------------------------------------------------------------------------------------

def pyramid_levels(width: int, height: int) -> list[tuple[int, int]]:
    """(width, height) of every Deep Zoom level, level 0 (one pixel) first.

    The last level is the image itself; each level before it is half the size, rounded up,
    down to one pixel by one pixel.
    """
    if width < 1 or height < 1:
        raise ExportError(f"an image of {width} x {height} pixels has no tiles")
    top = math.ceil(math.log2(max(width, height))) if max(width, height) > 1 else 0
    return [(math.ceil(width / 2 ** (top - level)), math.ceil(height / 2 ** (top - level)))
            for level in range(top + 1)]


def tiles_per_channel(width: int, height: int, tile_size: int = TILE_FORMAT["tile_size"]) -> int:
    """The number of tile files one channel of that size has. The overlap adds pixels to a
    tile, never a tile."""
    return sum(math.ceil(w / tile_size) * math.ceil(h / tile_size)
               for w, h in pyramid_levels(width, height))


def expected_tile_paths(index_name: str, width: int, height: int,
                        tile_size: int = TILE_FORMAT["tile_size"]) -> set[str]:
    """Every tile file of one channel, relative to the tile set's folder."""
    stem = index_name[:-len(".dzi")]
    out = set()
    for level, (w, h) in enumerate(pyramid_levels(width, height)):
        for column in range(math.ceil(w / tile_size)):
            for row in range(math.ceil(h / tile_size)):
                out.add(f"{stem}_files/{level}/{column}_{row}.jpg")
    return out


def first_and_last_tile(index_name: str, width: int, height: int,
                        tile_size: int = TILE_FORMAT["tile_size"]) -> tuple[str, str]:
    """The one-pixel tile and the bottom-right tile at full size: the two a check asks for."""
    stem = index_name[:-len(".dzi")]
    levels = pyramid_levels(width, height)
    w, h = levels[-1]
    return (f"{stem}_files/0/0_0.jpg",
            f"{stem}_files/{len(levels) - 1}/{math.ceil(w / tile_size) - 1}_{math.ceil(h / tile_size) - 1}.jpg")


# ---------------------------------------------------------------------------------------------
# a tile set on disk
# ---------------------------------------------------------------------------------------------

def tree_files(folder: Path) -> list[str]:
    """Every file under ``folder``, relative, sorted by byte order. A link stops the run."""
    out = []
    for current, directories, files in os.walk(folder):
        for name in directories + files:
            if os.path.islink(os.path.join(current, name)):
                raise ExportError(f"{folder.name}: holds a link: {name}")
        for name in files:
            out.append(os.path.relpath(os.path.join(current, name), folder).replace(os.sep, "/"))
    return sorted(out, key=lambda text: text.encode("utf-8"))


def tree_digest(folder: Path, files: list[str] | None = None) -> tuple[str, int]:
    """(sha256, bytes) of a folder: the hash of one ``<sha256>  <path>`` line per file, in
    byte order of the paths -- what ``sha256sum`` over a sorted list would print."""
    total, lines = 0, hashlib.sha256()
    for relative in files if files is not None else tree_files(folder):
        path = folder / relative
        total += path.stat().st_size
        lines.update(f"{sha256_file(path)}  {relative}\n".encode("utf-8"))
    return lines.hexdigest(), total


def store_name(tree_sha256: str) -> str:
    return "t-" + tree_sha256[:16]


def layer_problems(layer: dict, position: int) -> list[str]:
    what = f"layer {position}"
    problems = []
    if not isinstance(layer, dict):
        return [f"{what}: not an object"]
    if not isinstance(layer.get("name"), str) or not LAYER_NAME.match(layer["name"]):
        problems.append(f"{what}: its name is missing or holds a character a layer name may not")
    if not isinstance(layer.get("tiles"), str) or not DZI_NAME.match(layer["tiles"]):
        problems.append(f"{what}: tiles must be <digits>.dzi")
    if not isinstance(layer.get("color"), str) or not COLOR.match(layer["color"]):
        problems.append(f"{what}: color must be three whole numbers")
    opacity = layer.get("opacity")
    if isinstance(opacity, bool) or not isinstance(opacity, (int, float)) or not 0 <= opacity <= 1:
        problems.append(f"{what}: opacity must be between 0 and 1")
    if not isinstance(layer.get("visible"), bool):
        problems.append(f"{what}: visible must be true or false")
    if not isinstance(layer.get("in_release"), bool):
        problems.append(f"{what}: in_release must be true or false")
    return problems


def record_problems(record: dict) -> list[str]:
    """What is wrong with a tile-set record (or an entry of ``display.viewer.images``)."""
    if not isinstance(record, dict):
        return ["the record is not an object"]
    problems = []
    for field in ("donor", "release", "release_id"):
        if not isinstance(record.get(field), str) or not record[field]:
            problems.append(f"{field} is missing")
    if not isinstance(record.get("store"), str) or not STORE_NAME.match(record["store"]):
        problems.append("store must be t- and 16 hex characters")
    for field in ("width", "height", "tiles", "files", "bytes"):
        value = record.get(field)
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            problems.append(f"{field} must be a positive whole number")
    size = record.get("pixel_size_um")
    if isinstance(size, bool) or not isinstance(size, (int, float)) or not 0 < size < 100:
        problems.append("pixel_size_um must be a positive number of micrometres")
    for field in ("tree_sha256", "release_descriptor_sha256"):
        if not isinstance(record.get(field), str) or not _HEX64.match(record[field]):
            problems.append(f"{field} must be 64 hex characters")
    if record.get("composite") not in COMPOSITES:
        problems.append(f"composite must be one of {', '.join(COMPOSITES)}")
    if record.get("tile_format") != TILE_FORMAT:
        problems.append(f"tile_format is not the contract's {TILE_FORMAT}")
    layers = record.get("layers")
    if not isinstance(layers, list) or not layers:
        problems.append("no layer is listed")
        return problems
    for position, layer in enumerate(layers):
        problems += layer_problems(layer, position)
    if problems:
        return problems
    names = [layer["name"] for layer in layers]
    indexes = [layer["tiles"] for layer in layers]
    if len(set(names)) != len(names):
        problems.append("two layers have the same name")
    if len(set(indexes)) != len(indexes):
        problems.append("two layers name the same tiles")
    if isinstance(record.get("store"), str) and STORE_NAME.match(record["store"]) \
            and record["store"] != store_name(record["tree_sha256"]):
        problems.append("store is not named after tree_sha256")
    if not problems:
        per_channel = tiles_per_channel(record["width"], record["height"])
        if record["tiles"] != per_channel * len(layers):
            problems.append(f"tiles is {record['tiles']:,}; {len(layers)} channels of "
                            f"{record['width']} x {record['height']} pixels have "
                            f"{per_channel * len(layers):,}")
        if record["files"] != record["tiles"] + len(layers):
            problems.append("files is not the tiles plus one .dzi per channel")
    return problems


def folder_problems(folder: Path, record: dict, *, hash_files: bool = True) -> list[str]:
    """A tile set's folder held to its record: only ``.dzi`` and ``.jpg``; exactly the tile
    files the image's size gives, no more and no fewer; the recorded bytes; and, with
    ``hash_files``, the recorded content hash."""
    problems = record_problems(record)
    if problems:
        return problems
    if not folder.is_dir() or folder.is_symlink():
        return [f"{record['store']}: the tile folder is missing"]
    present = tree_files(folder)
    expected = set()
    for layer in record["layers"]:
        expected.add(layer["tiles"])
        expected |= expected_tile_paths(layer["tiles"], record["width"], record["height"])
    extra = sorted(set(present) - expected)
    missing = sorted(expected - set(present))
    for name in extra[:5]:
        problems.append(f"{record['store']}: a file that is not a tile of this image: {name}")
    for name in missing[:5]:
        problems.append(f"{record['store']}: a tile is missing: {name}")
    if len(extra) > 5 or len(missing) > 5:
        problems.append(f"{record['store']}: {len(extra):,} file(s) too many, {len(missing):,} missing")
    tiles = sum(1 for name in present if name.endswith(".jpg"))
    if tiles != record["tiles"]:
        problems.append(f"{record['store']}: {tiles:,} tile files, {record['tiles']:,} computed "
                        "from the image's size")
    if problems:
        return problems
    if hash_files:
        digest, total = tree_digest(folder, present)
        if digest != record["tree_sha256"]:
            problems.append(f"{record['store']}: the tiles are not the ones recorded (content hash)")
    else:
        total = sum((folder / name).stat().st_size for name in present)
    if total != record["bytes"]:
        problems.append(f"{record['store']}: {total:,} bytes, the record says {record['bytes']:,}")
    return problems


def is_tile_path(relative: str) -> bool:
    """``<store>/<n>.dzi`` or ``<store>/<n>_files/<level>/<x>_<y>.jpg``."""
    store, _, rest = relative.partition("/")
    return bool(STORE_NAME.match(store) and (DZI_NAME.match(rest) or _TILE_PATH.match(rest)))


# ---------------------------------------------------------------------------------------------
# the exporter's side
# ---------------------------------------------------------------------------------------------

def parse_argument(text: str) -> tuple[Path, str]:
    """``<record.json>,<sha256>`` -> (path, sha256)."""
    path, sep, pin = text.rpartition(",")
    if not sep or not _HEX64.match(pin.strip()):
        raise ExportError(f"--viewer-image {text!r}: expected <record.json>,<sha256 of the record>")
    return Path(path.strip()), pin.strip()


def load_record(path: Path, pin: str) -> dict:
    if not path.is_file():
        raise ExportError(f"--viewer-image: no such record: {path.name}")
    if sha256_file(path) != pin:
        raise ExportError(f"--viewer-image {path.name}: its sha256 is not the pin")
    record = json.loads(path.read_bytes())
    if record.get("schema") != RECORD_SCHEMA:
        raise ExportError(f"--viewer-image {path.name}: not a {RECORD_SCHEMA} record")
    problems = record_problems(record)
    if problems:
        raise ExportError(f"--viewer-image {path.name}: " + "; ".join(problems))
    return record


#: The fields of a record that go into the manifest, in this order.
_MANIFEST_FIELDS = ("donor", "release", "store", "width", "height", "pixel_size_um",
                    "pixel_size_source", "composite", "tile_format", "tiles", "files", "bytes",
                    "tree_sha256", "source", "layers")


def manifest_entry(record: dict) -> dict:
    return {field: record[field] for field in _MANIFEST_FIELDS if field in record}


def none_block(note: str) -> dict:
    return {"backend": BACKEND_NONE, "note": note, "layers": []}


def block(note: str, records: list[dict]) -> dict:
    """``display.viewer``. With no tile set it is the contract's "none" block."""
    if not records:
        return none_block(note)
    names: list[str] = []
    for record in records:
        for layer in record["layers"]:
            if layer["name"] not in names:
                names.append(layer["name"])
    return {"backend": BACKEND, "note": note, "tile_format": dict(TILE_FORMAT),
            "images": [manifest_entry(record) for record in records], "layers": names}


def link_tree(source: Path, target: Path) -> str:
    """Put a tile set into the dataset: a hard link per file (two folder entries for one
    stored file) where both are on one file system, a copy otherwise. Returns which."""
    how = "linked"
    for relative in tree_files(source):
        destination = target / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        if how == "linked":
            try:
                os.link(source / relative, destination)
                continue
            except OSError:
                how = "copied"
        shutil.copyfile(source / relative, destination)
    return how


def read_arguments(arguments: list[str], store: Path | None, releases: dict) -> list[dict]:
    """The records named on the command line, each held to its folder and to the pinned
    release it says it was cut for. ``releases``: release key -> (release id, descriptor
    sha256, donors of that release)."""
    if not arguments:
        return []
    if store is None or not store.is_dir():
        raise ExportError("--viewer-store is required with --viewer-image and must be a folder")
    records, seen = [], set()
    for text in arguments:
        path, pin = parse_argument(text)
        record = load_record(path, pin)
        key = record["release"]
        if key not in releases:
            raise ExportError(f"--viewer-image {path.name}: cut for release {key!r}, which is "
                              "not a --source of this export")
        release_id, descriptor, donors = releases[key]
        if record["release_id"] != release_id or record["release_descriptor_sha256"] != descriptor:
            raise ExportError(f"--viewer-image {path.name}: cut for another pin of release {key}")
        if record["donor"] not in donors:
            raise ExportError(f"--viewer-image {path.name}: its donor is not in release {key}")
        if (key, record["donor"]) in seen:
            raise ExportError(f"--viewer-image: two tile sets for one donor of release {key}")
        seen.add((key, record["donor"]))
        problems = folder_problems(store / record["store"], record)
        if problems:
            raise ExportError(f"--viewer-image {path.name}:\n  " + "\n  ".join(problems))
        records.append(record)
    return records

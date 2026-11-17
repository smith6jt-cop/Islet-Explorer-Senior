#!/usr/bin/env python
"""The static viewer: the TissUUmaps page for the app bundle, and one donor's image tiles.

    export_tissuumaps_static.py page  --out <empty folder>
    export_tissuumaps_static.py check-page <page folder> [--app-www apps/islet/www/tissuumaps]
    export_tissuumaps_static.py tiles --donor <id> --channels <folder of per-channel images> \\
        --project <the workstation's .tmap for that donor> \\
        --source phenocycler=<release folder>,<release id>,<descriptor sha256> \\
        --qupath-manifest <qupath_manifest.json>,<sha256> \\
        --store <image-store folder> --record <record.json, outside the image store>
    export_tissuumaps_static.py verify-tiles --store <image-store folder> --record <record.json>

``page`` renders the pinned TissUUmaps fork's own page in read-only mode, the way its
``exportToStatic`` does (``tissuumaps/views.py``), and copies its scripts unchanged. Three
things differ from that export, and ``check-page`` holds the result to them:

* the page's inline start-up code is taken out; ``startup.js`` (committed in the app,
  ``apps/islet/www/tissuumaps/``) does the same steps after it has checked what it was handed;
* the page carries a same-origin content policy, and the one inline handler the fork's own
  script writes (a dialog's close button) is allowed by its hash; the slider label's inline
  handler is removed and ``startup.js`` listens instead;
* links that leave the site are removed. The fork's JavaScript is not changed.

The folder is handed to ``deploy/pubapps/assemble-app-source.sh --viewer-page`` and is never
committed. ``tiles`` cuts every channel of one donor's image into Deep Zoom tiles (JPEG quality
90, 1022-pixel tiles) in a folder with an opaque name, and writes the record the dataset
exporter reads (``export_display_dataset.py export --viewer-image``). Contract:
``docs/DISPLAY_DATASET.md``, "The viewer".
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import importlib.metadata
import json
import os
import re
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from display_export import viewer  # noqa: E402
from display_export.sources import (  # noqa: E402
    ExportError, PinnedSource, excluded_on_platform, parse_pinned, parse_source, sha256_bytes,
    sha256_file)

#: The fork the page is rendered from. Another commit is refused: ``startup.js`` repeats the
#: steps of this commit's inline start-up code, and the allowed handler is this commit's.
FORK_COMMIT = "b9a186c398fb444f14ff5c201b61cc64c6441d6e"
FORK_DISTRIBUTION = "tissuumaps"
STATIC_FOLDERS = ("css", "js", "misc", "vendor")
#: The files the app commits beside the rendered page (never written by ``page``).
COMMITTED = ("policy.js", "startup.js", "policy.css")
INDEX = "index.html"
PROVENANCE = "page.json"

#: The inline start-up block of the fork's template as rendered read-only with no project.
INLINE_BLOCK = re.compile(r"<script>\s*//Workaround JQuery Issue 2292.*?</script>", re.DOTALL)
#: Its sha256 at the pinned commit. startup.js repeats exactly this block's steps.
INLINE_BLOCK_SHA256 = "4a744a951f17d9287a79afa389a8f3d3ac31de6e82d4f5f88ae5eb04941df833"
SLIDER_HANDLER = ("""oninput="document.getElementById('ISS_globalmarkersize_label')"""
                  """.innerHTML = this.value;\"""")
#: The close button the fork's interfaceUtils.js writes into every dialog it makes.
CLOSE_HANDLER_SOURCE = """onclick="$('#${uid}_modal').modal('hide');;\""""
CLOSE_HANDLER = "$('#{uid}_modal').modal('hide');;"
MODAL_UID = re.compile(r"""modalUID\s*=\s*["']([A-Za-z_]+)["']""")
OUTSIDE = re.compile(r"""(?:src|href|action)\s*=\s*["']\s*(?:[a-z][a-z0-9+.-]*:)?//""", re.I)
INLINE_HANDLER = re.compile(r"""<[^>]*\son[a-z]+\s*=""", re.I)
INLINE_SCRIPT = re.compile(r"<script(?![^>]*\ssrc\s*=)[^>]*>", re.I)

POLICY_BASE = (
    "default-src 'self'", "connect-src 'self'", "script-src 'self'{hashes}",
    "style-src 'self' 'unsafe-inline'", "img-src 'self' data: blob:", "font-src 'self' data:",
    "worker-src 'self' blob:", "frame-src 'none'", "object-src 'none'", "base-uri 'none'",
    "form-action 'none'")


def log(text: str) -> None:
    print(text, flush=True)


# ---------------------------------------------------------------------------------------------
# the fork
# ---------------------------------------------------------------------------------------------

def fork_commit() -> str:
    """The commit the installed fork was built from, as its own install record states it."""
    try:
        distribution = importlib.metadata.distribution(FORK_DISTRIBUTION)
    except importlib.metadata.PackageNotFoundError as error:
        raise ExportError("the TissUUmaps fork is not installed in this environment") from error
    text = distribution.read_text("direct_url.json")
    if not text:
        raise ExportError("the installed TissUUmaps has no direct_url.json: it is not the fork "
                          "installed from its repository")
    return str(json.loads(text).get("vcs_info", {}).get("commit_id", ""))


def require_fork() -> None:
    found = fork_commit()
    if found != FORK_COMMIT:
        raise ExportError(f"the installed TissUUmaps is commit {found or 'unknown'}, not the "
                          f"pinned fork {FORK_COMMIT}; nothing was written. It is never "
                          "reinstalled from here.")


def fork_static() -> Path:
    import tissuumaps

    return Path(tissuumaps.__file__).resolve().parent / "static"


def render_fork_page() -> tuple[str, str, str]:
    """(html, version, schema version): the fork's template, read-only, no project, no plugin."""
    from flask import render_template
    from tissuumaps import app, views

    version = str(app.config["VERSION"])
    schema = str(views.current_schema_module.VERSION)
    with app.app_context():
        html = render_template("tissuumaps.html", plugins=[], jsonProject=None,
                               isStandalone=False, readOnly=True, version=version,
                               schema_version=schema)
    return html, version, schema


# ---------------------------------------------------------------------------------------------
# the page
# ---------------------------------------------------------------------------------------------

def close_handler_hashes(static: Path) -> list[str]:
    """One CSP hash per dialog the fork's scripts can make: its close button's handler text."""
    scripts = sorted((static / "js").rglob("*.js"))
    source = "\n".join(path.read_text(encoding="utf-8") for path in scripts)
    if source.count(CLOSE_HANDLER_SOURCE) != 1:
        raise ExportError("the fork's scripts do not write the one close-button handler this "
                          "page allows; the fork changed")
    uids = sorted(set(MODAL_UID.findall(source)) | {"default"})
    return ["sha256-" + base64.b64encode(
        hashlib.sha256(CLOSE_HANDLER.replace("{uid}", uid).encode("utf-8")).digest()).decode("ascii")
        for uid in uids]


def content_policy(hashes: list[str]) -> str:
    allowed = "".join(f" '{value}'" for value in hashes)
    script = " 'unsafe-hashes'" + allowed if hashes else ""
    return "; ".join(part.replace("{hashes}", script) for part in POLICY_BASE)


def _replace(html: str, old, new: str, what: str, count: int | None = 1) -> str:
    found = len(old.findall(html)) if hasattr(old, "findall") else html.count(old)
    if (count is not None and found != count) or found == 0:
        raise ExportError(f"the fork's page does not hold {what} as expected "
                          f"(found {found}); the fork changed")
    return old.sub(lambda _match: new, html) if hasattr(old, "sub") else html.replace(old, new)


def harden(html: str, policy: str, version: str, schema: str) -> tuple[str, str]:
    """The rendered page with the inline start-up code and handlers taken out, the policy put
    in and the outside links removed. Returns (page, sha256 of the removed inline block)."""
    block = INLINE_BLOCK.findall(html)
    if len(block) != 1:
        raise ExportError("the fork's page does not hold its one inline start-up block")
    removed = sha256_bytes(block[0].encode("utf-8"))
    if removed != INLINE_BLOCK_SHA256:
        raise ExportError("the fork's inline start-up code is not the one startup.js repeats "
                          f"(sha256 {removed}); the fork changed")
    html = _replace(html, INLINE_BLOCK, '<script src="startup.js"></script>', "the start-up block")
    html = _replace(html, SLIDER_HANDLER, "", "the slider label's inline handler")
    html = _replace(html, re.compile(r"""href="https?://[^"]*\""""), 'data-outside-link="removed"',
                    "its outside links", count=None)
    html = html.replace('"/static/', '"static/')
    head = ("<head>\n"
            f'    <meta http-equiv="Content-Security-Policy" content="{policy}" />\n'
            f'    <meta name="ie-tissuumaps-version" content="{version}" />\n'
            f'    <meta name="ie-tissuumaps-schema" content="{schema}" />\n'
            '    <script src="policy.js"></script>')
    html = _replace(html, "<head>", head, "its head")
    html = _replace(html, "</head>", '    <link rel="stylesheet" href="policy.css" />\n  </head>',
                    "the end of its head")
    return html, removed


def packaging_drops(name: str) -> bool:
    """The rule of the release tools' ``forbidden()`` (CODEX ``deploy/release-artifacts.py``):
    a file with such a name is left out of an app bundle without a word."""
    parts = Path(name).parts
    leaf = parts[-1]
    return (any(part in (".git", "__pycache__", "node_modules", "local_images") for part in parts)
            or leaf in (".Renviron", ".Rhistory", "APP_LOADED_FLAG", "restart.txt")
            or leaf == ".env" or leaf.startswith(".env.")
            or leaf.endswith((".pem", ".key", ".bak", ".pyc", ".pyo", "~")))


def page_problems(folder: Path, app_www: Path | None = None) -> list[str]:
    """What is wrong with a rendered page folder. ``app_www``: the committed files the page
    loads beside itself; given, they must exist and must not be in the folder."""
    index = folder / INDEX
    if not index.is_file():
        return [f"{INDEX} is missing"]
    html = index.read_text(encoding="utf-8")
    problems = []
    head = html.split("</head>")[0]
    policy = re.search(r'<meta http-equiv="Content-Security-Policy" content="([^"]*)"', head)
    first_script = re.search(r"<script", head)
    if policy is None:
        problems.append("the page carries no content policy")
    else:
        if first_script is not None and first_script.start() < policy.start():
            problems.append("a script comes before the content policy")
        rules = {part.split()[0]: part.split()[1:] for part in policy.group(1).split("; ") if part}
        for name in ("default-src", "connect-src", "img-src", "font-src", "style-src",
                     "script-src", "worker-src"):
            sources = rules.get(name, [])
            if "'self'" not in sources:
                problems.append(f"content policy: {name} does not start from 'self'")
            for value in sources:
                if value.startswith(("http:", "https:", "*", "ws:", "wss:")) or value == "'unsafe-eval'":
                    problems.append(f"content policy: {name} allows {value}")
        if "'unsafe-inline'" in rules.get("script-src", []):
            problems.append("content policy: script-src allows inline scripts")
        for name in ("object-src", "base-uri", "form-action", "frame-src"):
            if rules.get(name) != ["'none'"]:
                problems.append(f"content policy: {name} is not 'none'")
    if INLINE_SCRIPT.search(html):
        problems.append("the page holds an inline script")
    if INLINE_HANDLER.search(html):
        problems.append("the page holds an inline event handler")
    if OUTSIDE.search(html):
        problems.append("the page names an address outside the site")
    scripts = re.findall(r"""<script[^>]*\ssrc\s*=\s*["']([^"']+)["']""", html)
    styles = re.findall(r"""<link[^>]*\shref\s*=\s*["']([^"']+)["']""", html)
    if not scripts or scripts[0] != "policy.js":
        problems.append("policy.js is not the first script of the page")
    if "startup.js" not in scripts or scripts.index("startup.js") != len(scripts) - 1:
        problems.append("startup.js is not the last script of the page")
    for name in scripts + styles:
        if name.startswith("/") or ".." in Path(name).parts:
            problems.append(f"the page loads a file outside its own folder: {name}")
        elif name in COMMITTED:
            if (folder / name).exists():
                problems.append(f"{name} is in the page folder; it is the app's committed file")
            if app_www is not None and not (app_www / name).is_file():
                problems.append(f"{name} is not committed in {app_www.name}")
        elif not (folder / name).is_file():
            problems.append(f"the page loads a file that is not in the folder: {name}")
    for path in sorted(folder.rglob("*")):
        relative = path.relative_to(folder).as_posix()
        if path.is_symlink():
            problems.append(f"the folder holds a link: {relative}")
        elif path.is_file() and packaging_drops(relative):
            problems.append(f"the packaging tools would drop this file: {relative}")
    record = folder / PROVENANCE
    if not record.is_file():
        problems.append(f"{PROVENANCE} is missing")
    else:
        said = json.loads(record.read_bytes())
        if said.get("fork_commit") != FORK_COMMIT:
            problems.append("the page was not rendered from the pinned fork")
        if said.get("index_sha256") != sha256_file(index):
            problems.append(f"{INDEX} is not the one {PROVENANCE} records")
        digest, _ = viewer.tree_digest(folder / "static")
        if said.get("static_sha256") != digest:
            problems.append(f"the scripts are not the ones {PROVENANCE} records")
    return problems


def command_page(args) -> int:
    require_fork()
    out = args.out
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ExportError(f"refusing: {out} exists and is not empty")
    static = fork_static()
    html, version, schema = render_fork_page()
    hashes = close_handler_hashes(static)
    policy = content_policy(hashes)
    page, removed = harden(html, policy, version, schema)
    out.mkdir(parents=True, exist_ok=True)
    for name in STATIC_FOLDERS:
        shutil.copytree(static / name, out / "static" / name,
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    (out / INDEX).write_text(page, encoding="utf-8")
    digest, size = viewer.tree_digest(out / "static")
    files = len(viewer.tree_files(out / "static"))
    record = {
        "fork_commit": FORK_COMMIT, "fork_version": version, "schema_version": schema,
        "index_sha256": sha256_file(out / INDEX), "static_sha256": digest,
        "static_files": files, "static_bytes": size,
        "removed_inline_startup_sha256": removed, "content_policy": policy,
        "inline_handlers": {"slider_label": "removed; startup.js listens",
                            "dialog_close_button": f"allowed by hash ({len(hashes)} dialogs)"},
    }
    (out / PROVENANCE).write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    problems = page_problems(out, args.app_www)
    for problem in problems:
        print(f"ERROR: {problem}", file=sys.stderr)
    total = sum(path.stat().st_size for path in out.rglob("*") if path.is_file())
    count = sum(1 for path in out.rglob("*") if path.is_file())
    log(f"page: {count:,} files, {total:,} bytes in {out}")
    log(f"fork {FORK_COMMIT} version {version}; inline start-up block sha256 {removed}")
    log(f"content policy: {policy}")
    log("page: OK" if not problems else f"page: FAILED ({len(problems)} problem(s))")
    return 1 if problems else 0


def command_check_page(args) -> int:
    problems = page_problems(args.folder, args.app_www)
    for problem in problems:
        print(f"ERROR: {problem}", file=sys.stderr)
    print("check-page: OK" if not problems else f"check-page: FAILED ({len(problems)} problem(s))")
    return 1 if problems else 0


# ---------------------------------------------------------------------------------------------
# what the release says about one donor's image
# ---------------------------------------------------------------------------------------------

#: PhenoCycler release: the descriptor, the roster, the file that records each image's pixel
#: size (pinned by the descriptor), and the table that lists each donor's measured markers.
PC_DESCRIPTOR, PC_DESCRIPTOR_ID = "typing_release.json", "release_id"
PC_ROSTER = "pancreas_manifest.csv"
PC_GEOMETRY = "islet_inflammation_method.json"
PC_GEOMETRY_PIN = ("islet_inflammation_order", "method_sha256")
PC_MARKERS = "donor_markers.parquet"
PLATFORM = "phenocycler"


def release_facts(source: PinnedSource, donor: str, excluded=None) -> dict:
    """The donor's pixel size and measured markers, as the pinned release records them."""
    import csv

    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    descriptor = source.check_pin(PC_DESCRIPTOR, PC_DESCRIPTOR_ID)
    with open(source.path(PC_ROSTER), newline="", encoding="utf-8") as handle:
        roster = [row["donor"] for row in csv.DictReader(handle)]
    if donor not in roster:
        raise ExportError(f"donor {donor} is not in the release's roster ({PC_ROSTER})")
    if (excluded or excluded_on_platform)(donor, PLATFORM):
        raise ExportError(f"donor {donor} is centrally excluded on {PLATFORM}; no tiles are cut")
    pinned = descriptor.get(PC_GEOMETRY_PIN[0], {}).get(PC_GEOMETRY_PIN[1])
    if source.sha256(PC_GEOMETRY) != pinned:
        raise ExportError(f"{PC_GEOMETRY} is not the file the release descriptor pins")
    geometry = source.json(PC_GEOMETRY)
    entry = geometry.get("sources", {}).get(donor)
    if not isinstance(entry, dict) or not isinstance(entry.get("pixel_um"), (int, float)):
        raise ExportError(f"{PC_GEOMETRY} records no pixel size for donor {donor}")
    table = pq.read_table(source.path(PC_MARKERS))
    keep = pc.equal(table["donor"], donor)
    if "tissue" in table.column_names:
        keep = pc.and_(keep, pc.equal(table["tissue"], "Pancreas"))
    markers = sorted(set(table.filter(keep)["marker"].to_pylist()))
    return {"pixel_size_um": float(entry["pixel_um"]), "pixel_size_source": PC_GEOMETRY,
            "markers": markers,
            "qupath_manifest_sha256_named_by_release": geometry.get("manifest_sha256")}


def qupath_image(manifest_path: Path, donor: str) -> dict:
    """The one image the QuPath manifest lists for the donor: its channel map and pixel size."""
    manifest = json.loads(manifest_path.read_bytes())
    found = [image for image in manifest.get("images", []) if str(image.get("donor_id")) == donor]
    if len(found) != 1:
        raise ExportError(f"the QuPath manifest lists {len(found)} images for donor {donor}; "
                          "one is needed")
    image = found[0]
    if not image.get("channel_map"):
        raise ExportError(f"the QuPath manifest has no channel map for donor {donor}")
    return image


def layers_by_name(project: dict, channel_map: list[dict], channel_files: list[str],
                   measured: list[str]) -> list[dict]:
    """The layer list: one entry per layer of the workstation's project, in its order, named
    with the release's marker name.

    A layer is tied to its channel by NAME: the project's tile source names a channel file;
    that file's name (after its number) is the spelling the workstation builder gave a channel
    of the image; exactly one channel of the QuPath manifest's channel map must have that
    spelling. The number in the file name is never used to pick a channel.
    """
    from build_tissuumaps_project import normalize_name, safe_stem

    by_spelling: dict[str, dict] = {}
    for position, channel in enumerate(channel_map):
        spelling = safe_stem(normalize_name(str(channel.get("channel_name", "")), position))
        if spelling in by_spelling:
            raise ExportError(f"two channels of the image are spelled {spelling!r}")
        by_spelling[spelling] = channel
    files = {name: re.sub(r"^[0-9]+_", "", name[:-len(".tif")]) for name in channel_files}
    filters = project.get("layerFilters", {})
    layers, used = [], set()
    for position, layer in enumerate(project.get("layers", [])):
        source_name = Path(str(layer.get("tileSource", ""))).name
        if not source_name.endswith(".tif.dzi") or source_name[:-len(".dzi")] not in files:
            raise ExportError(f"project layer {position}: its tile source is not one of the "
                              "channel images")
        file_name = source_name[:-len(".dzi")]
        channel = by_spelling.get(files[file_name])
        if channel is None:
            raise ExportError(f"channel image {file_name}: no channel of the QuPath manifest's "
                              "channel map has that name")
        marker = str(channel["marker"])
        if marker in used:
            raise ExportError(f"marker {marker} would be shown twice")
        used.add(marker)
        label = str(layer.get("name", ""))
        note = label[label.index(" ["):] if " [" in label else ""
        color = next((str(item.get("value")) for item in filters.get(str(position), [])
                      if item.get("name") == "Color"), None)
        if color is None:
            raise ExportError(f"project layer {position}: no colour")
        layers.append({
            "name": marker + note, "marker": marker, "tiles": f"{position:02d}.dzi",
            "color": color,
            "opacity": float(project.get("layerOpacities", {}).get(str(position), 1.0)),
            "visible": bool(project.get("layerVisibilities", {}).get(str(position), False)),
            "in_release": marker in measured, "source_file": file_name,
        })
    unused = sorted(set(files) - {layer["source_file"] for layer in layers})
    if unused:
        raise ExportError(f"channel image(s) the project does not show: {', '.join(unused)}")
    return layers


# ---------------------------------------------------------------------------------------------
# the tiles
# ---------------------------------------------------------------------------------------------

def image_size(path: Path) -> tuple[int, int, int, str]:
    import pyvips

    image = pyvips.Image.new_from_file(str(path), page=0, access="sequential")
    return image.width, image.height, image.bands, image.format


def cut_channel(source: Path, target_stem: Path) -> None:
    """One channel image -> ``<stem>.dzi`` and ``<stem>_files/``: Deep Zoom, JPEG at the
    contract's quality, the contract's tile size and overlap, down to one pixel."""
    import pyvips

    form = viewer.TILE_FORMAT
    image = pyvips.Image.new_from_file(str(source), page=0, access="sequential")
    image.dzsave(str(target_stem), layout="dz", suffix=f".jpg[Q={form['quality']},strip=true]",
                 tile_size=form["tile_size"], overlap=form["overlap"], depth="onepixel")
    # libvips writes a properties file with the date into the tile folder; the image store
    # holds tiles only.
    properties = Path(str(target_stem) + "_files") / "vips-properties.xml"
    if properties.exists():
        properties.unlink()


def cut_tiles(channel_dir: Path, layers: list[dict], store: Path, workers: int) -> dict:
    """Cut every layer into a new folder of ``store`` and name the folder after its content.
    Returns the measured part of the record."""
    sizes = {layer["source_file"]: image_size(channel_dir / layer["source_file"]) for layer in layers}
    if len(set(sizes.values())) != 1:
        raise ExportError("the channel images do not all have one size and pixel type")
    width, height, bands, pixel_type = next(iter(sizes.values()))
    if bands != 1 or pixel_type != "uchar":
        raise ExportError(f"the channel images are {bands}-band {pixel_type}; one-band 8-bit "
                          "images are what the tiles are cut from")
    store.mkdir(parents=True, exist_ok=True)
    partial = store / f".partial-{os.getpid()}"
    if partial.exists():
        raise ExportError(f"refusing: {partial} is left from a run that did not finish")
    partial.mkdir()
    try:
        started = time.monotonic()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            jobs = [pool.submit(cut_channel, channel_dir / layer["source_file"],
                                partial / layer["tiles"][:-len(".dzi")]) for layer in layers]
            for job in jobs:
                job.result()
        cut_seconds = time.monotonic() - started
        started = time.monotonic()
        files = viewer.tree_files(partial)
        digest, size = viewer.tree_digest(partial, files)
        hash_seconds = time.monotonic() - started
        tiles = sum(1 for name in files if name.endswith(".jpg"))
        computed = viewer.tiles_per_channel(width, height) * len(layers)
        if tiles != computed:
            raise ExportError(f"{tiles:,} tile files were written; {computed:,} were computed "
                              f"from {len(layers)} channels of {width} x {height} pixels")
        name = viewer.store_name(digest)
        final = store / name
        if final.exists():
            shutil.rmtree(partial)
            reused = True
        else:
            os.rename(partial, final)
            reused = False
    except BaseException:
        shutil.rmtree(partial, ignore_errors=True)
        raise
    return {"store": name, "width": width, "height": height, "tiles": tiles, "files": len(files),
            "bytes": size, "tree_sha256": digest, "_cut_seconds": cut_seconds,
            "_hash_seconds": hash_seconds, "_reused": reused, "_computed": computed}


def command_tiles(args) -> int:
    started = time.monotonic()
    spec = parse_source(args.source)
    if spec.key != PLATFORM:
        raise ExportError("--source: tiles are cut for a phenocycler release")
    source = PinnedSource(spec)
    facts = release_facts(source, args.donor)
    _, manifest_path, manifest_pin = parse_pinned("qupath_manifest=" + args.qupath_manifest,
                                                  "--qupath-manifest")
    if sha256_file(manifest_path) != manifest_pin:
        raise ExportError("--qupath-manifest: its sha256 is not the pin")
    image = qupath_image(manifest_path, args.donor)
    for axis in ("pixel_size_um_x", "pixel_size_um_y"):
        if abs(float(image.get(axis, 0)) - facts["pixel_size_um"]) > 1e-9:
            raise ExportError(f"the QuPath manifest's {axis} ({image.get(axis)}) is not the "
                              f"release's pixel size ({facts['pixel_size_um']})")
    if args.record.exists():
        raise ExportError(f"refusing: {args.record} exists")
    if args.store.resolve() in args.record.resolve().parents:
        raise ExportError("--record must be outside the image store: the store holds tiles only")
    project = json.loads(args.project.read_bytes())
    channel_files = sorted(path.name for path in args.channels.glob("*.tif"))
    layers = layers_by_name(project, image["channel_map"], channel_files, facts["markers"])
    log(f"donor {args.donor}: {len(layers)} channels; pixel size {facts['pixel_size_um']} µm "
        f"({facts['pixel_size_source']}); {sum(layer['in_release'] for layer in layers)} are "
        "markers the release measured for this donor")
    inputs = hashlib.sha256()
    for layer in layers:
        inputs.update(f"{sha256_file(args.channels / layer['source_file'])}  "
                      f"{layer['source_file']}\n".encode("utf-8"))
    measured = cut_tiles(args.channels, layers, args.store, args.workers)
    record = {
        "schema": viewer.RECORD_SCHEMA, "donor": args.donor, "release": spec.key,
        "release_id": spec.release_id, "release_descriptor_sha256": spec.descriptor_sha256,
        "store": measured["store"], "width": measured["width"], "height": measured["height"],
        "pixel_size_um": facts["pixel_size_um"], "pixel_size_source": facts["pixel_size_source"],
        "composite": project.get("compositeMode", "lighter"),
        "tile_format": dict(viewer.TILE_FORMAT),
        "tiles": measured["tiles"], "files": measured["files"], "bytes": measured["bytes"],
        "tree_sha256": measured["tree_sha256"],
        "source": {
            "channel_images_sha256": inputs.hexdigest(),
            "project_sha256": sha256_file(args.project),
            "qupath_manifest_sha256": manifest_pin,
            "qupath_manifest_sha256_named_by_release":
                facts["qupath_manifest_sha256_named_by_release"],
            "viewer_fork_commit": FORK_COMMIT,
        },
        "layers": [{key: value for key, value in layer.items() if key != "source_file"}
                   for layer in layers],
    }
    problems = viewer.folder_problems(args.store / record["store"], record, hash_files=False)
    if problems:
        raise ExportError("the tiles do not match their record:\n  " + "\n  ".join(problems))
    source.recheck()
    args.record.parent.mkdir(parents=True, exist_ok=True)
    args.record.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    log(f"tile files: {measured['_computed']:,} computed from the image's size, "
        f"{measured['tiles']:,} written; with one .dzi per channel {measured['files']:,} files")
    log(f"bytes: {measured['bytes']:,} ({measured['bytes'] / 1e9:.2f} GB) in "
        f"{args.store / record['store']}" + ("  (already there: same content)" if measured["_reused"] else ""))
    log(f"time: cutting {measured['_cut_seconds']:.1f} s, hashing {measured['_hash_seconds']:.1f} s, "
        f"all {time.monotonic() - started:.1f} s")
    log(f"record: {args.record}  sha256 {sha256_file(args.record)}")
    return 0


def command_verify_tiles(args) -> int:
    record = json.loads(args.record.read_bytes())
    started = time.monotonic()
    problems = viewer.folder_problems(args.store / str(record.get("store")), record)
    for problem in problems:
        print(f"ERROR: {problem}", file=sys.stderr)
    if not problems:
        first, last = viewer.first_and_last_tile(record["layers"][0]["tiles"], record["width"],
                                                 record["height"])
        print(f"{record['store']}: {record['tiles']:,} tiles, {record['bytes']:,} bytes, content "
              f"hash matches ({time.monotonic() - started:.1f} s); first tile {first}, last {last}")
    print("verify-tiles: OK" if not problems else f"verify-tiles: FAILED ({len(problems)} problem(s))")
    return 1 if problems else 0


# ---------------------------------------------------------------------------------------------

def parser() -> argparse.ArgumentParser:
    top = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = top.add_subparsers(dest="command", required=True)
    committed = Path(__file__).resolve().parents[2] / "apps" / "islet" / "www" / "tissuumaps"

    page = commands.add_parser("page", help="render the fork's read-only page into a new folder")
    page.add_argument("--out", type=Path, required=True)
    page.add_argument("--app-www", type=Path, default=committed)
    page.set_defaults(run=command_page)

    check = commands.add_parser("check-page", help="hold a rendered page folder to the policy")
    check.add_argument("folder", type=Path)
    check.add_argument("--app-www", type=Path, default=committed)
    check.set_defaults(run=command_check_page)

    tiles = commands.add_parser("tiles", help="cut one donor's channels into tiles")
    tiles.add_argument("--donor", required=True)
    tiles.add_argument("--channels", type=Path, required=True,
                       help="the folder of per-channel 8-bit images (read only)")
    tiles.add_argument("--project", type=Path, required=True,
                       help="the workstation's .tmap: layer order, colours, what opens first")
    tiles.add_argument("--source", required=True, metavar="phenocycler=FOLDER,ID,SHA256")
    tiles.add_argument("--qupath-manifest", required=True, metavar="FILE,SHA256")
    tiles.add_argument("--store", type=Path, required=True, help="the image-store folder")
    tiles.add_argument("--record", type=Path, required=True)
    tiles.add_argument("--workers", type=int, default=8)
    tiles.set_defaults(run=command_tiles)

    verify = commands.add_parser("verify-tiles", help="re-count and re-hash a tile set")
    verify.add_argument("--store", type=Path, required=True)
    verify.add_argument("--record", type=Path, required=True)
    verify.set_defaults(run=command_verify_tiles)
    return top


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    try:
        return args.run(args)
    except ExportError as error:
        print(f"export_tissuumaps_static: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

"""The static viewer export: the tile count, a tile set held to its record, layer names taken
by name, the rendered page held to its policy, and the dataset's viewer block.

    .venv/bin/python -m pytest scripts/senior/tests/test_export_tissuumaps_static.py -q

Every image, donor, marker and release here is made up. The page tests render the pinned
TissUUmaps fork that is installed in the environment and are skipped where it is not; the
policy tests run ``apps/islet/www/tissuumaps/policy.js`` under Node and are skipped without it.
"""
from __future__ import annotations

import importlib.util
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import test_export_display_dataset as base
from display_export import manifest, viewer
from display_export.sources import ExportError, PinnedSource, parse_source, sha256_file

SENIOR = base.SENIOR
REPO = base.REPO
X = base.X
SCRIPT = SENIOR / "export_tissuumaps_static.py"
WWW = REPO / "apps" / "islet" / "www" / "tissuumaps"


def _load():
    spec = importlib.util.spec_from_file_location("export_tissuumaps_static", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


T = _load()
SIZE = viewer.TILE_FORMAT["tile_size"]


@pytest.fixture(autouse=True)
def clean_commit(monkeypatch):
    monkeypatch.setattr(manifest, "git_state", lambda: (base.COMMIT, False))


# ---------------------------------------------------------------------------------------------
# the tile count
# ---------------------------------------------------------------------------------------------

def test_the_tile_count_follows_from_the_image_size():
    assert viewer.pyramid_levels(1, 1) == [(1, 1)]
    assert viewer.tiles_per_channel(1, 1) == 1
    assert viewer.pyramid_levels(5, 3) == [(1, 1), (2, 1), (3, 2), (5, 3)]
    # One tile per level until a level is wider than a tile.
    levels = viewer.pyramid_levels(SIZE, SIZE)
    assert levels[-1] == (SIZE, SIZE) and levels[0] == (1, 1)
    assert viewer.tiles_per_channel(SIZE, SIZE) == len(levels)
    assert viewer.tiles_per_channel(SIZE + 1, SIZE) == len(viewer.pyramid_levels(SIZE + 1, SIZE)) + 1
    # The overlap adds pixels to a tile, never a tile: the count depends on the tile size alone.
    assert viewer.tiles_per_channel(4 * SIZE, 2 * SIZE) == sum(
        -(-w // SIZE) * -(-h // SIZE) for w, h in viewer.pyramid_levels(4 * SIZE, 2 * SIZE))
    with pytest.raises(ExportError):
        viewer.pyramid_levels(0, 4)


def test_the_first_and_last_tile_are_the_one_pixel_tile_and_the_bottom_right_one():
    first, last = viewer.first_and_last_tile("07.dzi", 2 * SIZE + 5, SIZE + 1)
    top = len(viewer.pyramid_levels(2 * SIZE + 5, SIZE + 1)) - 1
    assert first == "07_files/0/0_0.jpg" and last == f"07_files/{top}/2_1.jpg"
    assert {first, last} <= viewer.expected_tile_paths("07.dzi", 2 * SIZE + 5, SIZE + 1)


# ---------------------------------------------------------------------------------------------
# a made-up image: three channels, a project that orders them, a channel map that names them
# ---------------------------------------------------------------------------------------------

WIDTH, HEIGHT = 2300, 1100
#: (file name, the image's channel name, the release's marker name). The numbers in the file
#: names are deliberately NOT the order of the channel map.
CHANNELS = (("07_NUC.tif", "NUC", "NUC"), ("00_Mk-One.tif", "Mk-One", "Mk_One"),
            ("03_MkTwo.tif", "MkTwo", "MkTwo"))
DONOR = "9001"


def make_channels(folder: Path) -> Path:
    pyvips = pytest.importorskip("pyvips")
    folder.mkdir(parents=True)
    rng = np.random.default_rng(7)
    for name, _, _ in CHANNELS:
        pixels = rng.integers(0, 255, size=(HEIGHT, WIDTH), dtype=np.uint8)
        pyvips.Image.new_from_memory(pixels.tobytes(), WIDTH, HEIGHT, 1, "uchar").write_to_file(
            str(folder / name), compression="deflate")
    return folder


def make_project(path: Path, order=(0, 1, 2)) -> Path:
    layers = [{"name": CHANNELS[i][1] + (" [NOT READABLE]" if i == 2 else ""),
               "tileSource": f"channels/x/{CHANNELS[i][0]}.dzi"} for i in order]
    count = len(layers)
    path.write_text(json.dumps({
        "layers": layers, "compositeMode": "lighter",
        "layerOpacities": {str(i): 0.5 if i == 0 else 1.0 for i in range(count)},
        "layerVisibilities": {str(i): i == 0 for i in range(count)},
        "layerFilters": {str(i): [{"name": "Color", "value": f"{i * 10},100,0"},
                                  {"name": "Gamma", "value": 1}] for i in range(count)}}))
    return path


def channel_map() -> list[dict]:
    # In an order of its own: the map is matched by name.
    return [{"channel_index": i, "channel_name": CHANNELS[j][1], "marker": CHANNELS[j][2]}
            for i, j in enumerate((1, 2, 0))]


def make_record(tmp_path: Path, release) -> tuple[Path, Path, dict]:
    """Cut the made-up channels and write their record. Returns (store, record path, record)."""
    channels = make_channels(tmp_path / "channels")
    project = json.loads(make_project(tmp_path / "project.tmap").read_bytes())
    layers = T.layers_by_name(project, channel_map(), sorted(p.name for p in channels.glob("*.tif")),
                              measured=["Mk_One", "MkTwo"])
    store = tmp_path / "store"
    measured = T.cut_tiles(channels, layers, store, workers=2)
    folder, digest = release
    record = {
        "schema": viewer.RECORD_SCHEMA, "donor": DONOR, "release": "phenocycler",
        "release_id": base.RELEASE_ID, "release_descriptor_sha256": digest,
        "store": measured["store"], "width": measured["width"], "height": measured["height"],
        "pixel_size_um": 0.5, "pixel_size_source": "made-up.json", "composite": "lighter",
        "tile_format": dict(viewer.TILE_FORMAT), "tiles": measured["tiles"],
        "files": measured["files"], "bytes": measured["bytes"],
        "tree_sha256": measured["tree_sha256"], "source": {"project_sha256": "0" * 64},
        "layers": [{k: v for k, v in layer.items() if k != "source_file"} for layer in layers]}
    path = tmp_path / "records" / "tiles.json"
    path.parent.mkdir()
    path.write_text(json.dumps(record, indent=2) + "\n")
    return store, path, record


@pytest.fixture()
def tiles(tmp_path, release):
    return make_record(tmp_path, release)


@pytest.fixture()
def release(tmp_path):
    folder = tmp_path / "release"
    return folder, base.make_release(folder)


@pytest.fixture()
def domain(tmp_path):
    return base.write_domain(tmp_path / "synthetic_domain.yml")


# ---------------------------------------------------------------------------------------------
# layers are named by name
# ---------------------------------------------------------------------------------------------

def test_a_layer_takes_its_name_from_the_channel_map_by_name_not_by_its_number(tmp_path):
    project = json.loads(make_project(tmp_path / "p.tmap", order=(2, 0, 1)).read_bytes())
    layers = T.layers_by_name(project, channel_map(), [c[0] for c in CHANNELS], measured=["MkTwo"])
    assert [layer["marker"] for layer in layers] == ["MkTwo", "NUC", "Mk_One"]
    assert [layer["tiles"] for layer in layers] == ["00.dzi", "01.dzi", "02.dzi"]
    assert layers[0]["name"] == "MkTwo [NOT READABLE]"       # the project's note is carried
    assert [layer["in_release"] for layer in layers] == [True, False, False]
    assert layers[0]["visible"] is True and layers[0]["opacity"] == 0.5
    assert all(not viewer.layer_problems(
        {k: v for k, v in layer.items() if k != "source_file"}, i) for i, layer in enumerate(layers))


def test_a_channel_file_no_channel_is_named_like_is_refused(tmp_path):
    project = json.loads(make_project(tmp_path / "p.tmap").read_bytes())
    renamed = [dict(c, channel_name="Other") if c["marker"] == "MkTwo" else c for c in channel_map()]
    with pytest.raises(ExportError, match="no channel of the QuPath manifest"):
        T.layers_by_name(project, renamed, [c[0] for c in CHANNELS], measured=[])
    with pytest.raises(ExportError, match="does not show"):
        T.layers_by_name(project, channel_map(), [c[0] for c in CHANNELS] + ["09_Extra.tif"], [])


# ---------------------------------------------------------------------------------------------
# a tile set and its record
# ---------------------------------------------------------------------------------------------

def test_the_tiles_written_are_exactly_the_tiles_computed(tiles):
    store, _, record = tiles
    folder = store / record["store"]
    per_channel = viewer.tiles_per_channel(WIDTH, HEIGHT)
    assert record["tiles"] == per_channel * len(CHANNELS)
    assert record["files"] == record["tiles"] + len(CHANNELS)
    present = set(viewer.tree_files(folder))
    assert {Path(name).suffix for name in present} == {".dzi", ".jpg"}
    for layer in record["layers"]:
        assert viewer.expected_tile_paths(layer["tiles"], WIDTH, HEIGHT) <= present
        text = (folder / layer["tiles"]).read_text()
        assert f'TileSize="{SIZE}"' in text and 'Overlap="1"' in text and 'Format="jpg"' in text
        assert f'Width="{WIDTH}"' in text and f'Height="{HEIGHT}"' in text
    assert viewer.STORE_NAME.match(record["store"]) and DONOR not in record["store"]
    assert record["store"] == viewer.store_name(record["tree_sha256"])
    assert record["bytes"] == sum((folder / name).stat().st_size for name in present)
    assert viewer.folder_problems(folder, record) == []
    assert not list(store.glob(".partial-*"))


def test_cutting_the_same_channels_twice_gives_the_same_tile_set(tmp_path, release):
    store, _, record = make_record(tmp_path / "a", release)
    again, _, second = make_record(tmp_path / "b", release)
    assert second["tree_sha256"] == record["tree_sha256"] and second["store"] == record["store"]


def test_a_tile_set_that_is_not_its_record_is_named(tiles):
    store, _, record = tiles
    folder = store / record["store"]
    first, last = viewer.first_and_last_tile("00.dzi", WIDTH, HEIGHT)
    (folder / "00_files" / "notes.txt").write_text("x")
    assert any("not a tile of this image" in p for p in viewer.folder_problems(folder, record))
    (folder / "00_files" / "notes.txt").unlink()
    saved = (folder / last).read_bytes()
    (folder / last).unlink()
    assert any("a tile is missing" in p for p in viewer.folder_problems(folder, record))
    (folder / last).write_bytes(saved[:-1] + bytes([saved[-1] ^ 1]))
    assert any("content hash" in p for p in viewer.folder_problems(folder, record))
    assert viewer.folder_problems(folder, record, hash_files=False) == []   # same size: only the hash sees it
    (folder / last).write_bytes(saved)
    assert viewer.folder_problems(folder, record) == []
    wrong = dict(record, width=WIDTH + SIZE)
    assert any("tiles is" in p for p in viewer.record_problems(wrong))
    assert any("store" in p for p in viewer.record_problems(dict(record, store="t-" + "0" * 16)))
    assert any("store" in p for p in viewer.record_problems(dict(record, store=DONOR)))
    bad = dict(record, layers=[dict(record["layers"][0], tiles="../00.dzi")] + record["layers"][1:])
    assert any("tiles must be" in p for p in viewer.record_problems(bad))


def test_the_channel_images_must_be_one_size_and_eight_bit(tmp_path):
    pyvips = pytest.importorskip("pyvips")
    folder = tmp_path / "channels"
    folder.mkdir()
    for name, side in (("00_A.tif", 40), ("01_B.tif", 41)):
        pyvips.Image.black(side, side).write_to_file(str(folder / name))
    layers = [{"source_file": "00_A.tif", "tiles": "00.dzi"}, {"source_file": "01_B.tif", "tiles": "01.dzi"}]
    with pytest.raises(ExportError, match="one size"):
        T.cut_tiles(folder, layers, tmp_path / "store", workers=1)
    assert not (tmp_path / "store").exists() or not any((tmp_path / "store").iterdir())


# ---------------------------------------------------------------------------------------------
# what the release says about a donor's image
# ---------------------------------------------------------------------------------------------

def test_the_pixel_size_and_the_measured_markers_come_from_the_pinned_release(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq

    folder = tmp_path / "release"
    folder.mkdir()
    (folder / T.PC_GEOMETRY).write_text(json.dumps(
        {"manifest_sha256": "1" * 64, "sources": {DONOR: {"pixel_um": 0.75}}}))
    (folder / T.PC_ROSTER).write_text(f"donor,disease\n{DONOR},ND\n9002,T1D\n")
    pq.write_table(pa.table({"donor": [DONOR, DONOR, "9002"], "tissue": ["Pancreas", "pLN", "Pancreas"],
                             "marker": ["Mk_One", "Mk_Node", "Mk_Other"]}), folder / T.PC_MARKERS)
    (folder / T.PC_DESCRIPTOR).write_text(json.dumps({
        "release_id": "made-up-release",
        T.PC_GEOMETRY_PIN[0]: {T.PC_GEOMETRY_PIN[1]: sha256_file(folder / T.PC_GEOMETRY)}}))
    pin = sha256_file(folder / T.PC_DESCRIPTOR)

    def source():
        return PinnedSource(parse_source(f"phenocycler={folder},made-up-release,{pin}"))

    facts = T.release_facts(source(), DONOR, excluded=lambda donor, platform: False)
    assert facts["pixel_size_um"] == 0.75 and facts["markers"] == ["Mk_One"]
    assert facts["pixel_size_source"] == T.PC_GEOMETRY
    with pytest.raises(ExportError, match="not in the release's roster"):
        T.release_facts(source(), "9999", excluded=lambda donor, platform: False)
    with pytest.raises(ExportError, match="centrally excluded"):
        T.release_facts(source(), DONOR, excluded=lambda donor, platform: True)
    with pytest.raises(ExportError, match="no pixel size"):
        T.release_facts(source(), "9002", excluded=lambda donor, platform: False)
    (folder / T.PC_GEOMETRY).write_text(json.dumps({"sources": {DONOR: {"pixel_um": 0.25}}}))
    with pytest.raises(ExportError, match="not the file the release descriptor pins"):
        T.release_facts(source(), DONOR, excluded=lambda donor, platform: False)


# ---------------------------------------------------------------------------------------------
# the dataset's viewer block
# ---------------------------------------------------------------------------------------------

def viewer_arguments(store: Path, record_path: Path) -> list[str]:
    return ["--viewer-image", f"{record_path},{sha256_file(record_path)}", "--viewer-store", str(store)]


def test_an_export_lists_the_tile_set_and_links_it_into_the_image_folder(release, domain, tiles,
                                                                         tmp_path, capsys):
    store, record_path, record = tiles
    out = base.target(tmp_path)
    assert base.run_export(release, domain, out, *viewer_arguments(store, record_path)) == 0
    document = json.loads((out / "manifest.json").read_bytes())
    block = document["display"]["viewer"]
    assert block["backend"] == viewer.BACKEND and block["tile_format"] == viewer.TILE_FORMAT
    assert block["note"] == "images are not on the site yet"
    assert block["layers"] == ["NUC", "Mk_One", "MkTwo [NOT READABLE]"]
    (entry,) = block["images"]
    assert entry["donor"] == DONOR and entry["store"] == record["store"]
    assert entry["tiles"] == record["tiles"] and entry["bytes"] == record["bytes"]
    assert "release_id" not in entry and "schema" not in entry
    assert document["expected_images"] == 1                     # tiles are not OME-TIFF files
    folder = out / "images" / record["store"]
    assert set(viewer.tree_files(folder)) == set(viewer.tree_files(store / record["store"]))
    first, _ = viewer.first_and_last_tile("00.dzi", WIDTH, HEIGHT)
    assert (folder / first).stat().st_ino == (store / record["store"] / first).stat().st_ino
    assert sorted(p.name for p in (out / "images").iterdir()) == ["range-probe.ome.tiff", record["store"]]
    assert DONOR not in "".join(viewer.tree_files(out / "images"))
    capsys.readouterr()
    assert base.run_verify(release, out, "--domain", str(domain)) == 0
    assert "tile files (computed and present)" in capsys.readouterr().out


def test_an_export_with_no_tile_set_keeps_the_none_block(release, domain, tmp_path):
    out = base.target(tmp_path)
    assert base.run_export(release, domain, out) == 0
    block = json.loads((out / "manifest.json").read_bytes())["display"]["viewer"]
    assert block == {"backend": "none", "note": "images are not on the site yet", "layers": []}


def test_verify_catches_a_changed_missing_or_stray_tile(release, domain, tiles, tmp_path, capsys):
    store, record_path, record = tiles
    out = base.target(tmp_path)
    assert base.run_export(release, domain, out, *viewer_arguments(store, record_path)) == 0
    folder = out / "images" / record["store"]
    _, last = viewer.first_and_last_tile("01.dzi", WIDTH, HEIGHT)
    saved = (folder / last).read_bytes()
    (folder / last).unlink()                                    # unlink: the store's copy stays
    (folder / last).write_bytes(saved[:-1] + bytes([saved[-1] ^ 1]))
    assert base.run_verify(release, out) == 1
    assert "content hash" in capsys.readouterr().err
    (folder / last).unlink()
    assert base.run_verify(release, out) == 1
    assert "a tile is missing" in capsys.readouterr().err
    (folder / last).write_bytes(saved)
    (folder / "01_files" / "extra.jpg").write_bytes(b"x")
    assert base.run_verify(release, out) == 1
    assert "not a tile of this image" in capsys.readouterr().err
    (folder / "01_files" / "extra.jpg").unlink()
    assert base.run_verify(release, out) == 0


def test_an_export_refuses_a_tile_set_cut_for_another_release_or_donor(release, domain, tiles,
                                                                       tmp_path, capsys):
    store, record_path, record = tiles
    for change, words in (({"release_descriptor_sha256": "f" * 64}, "another pin"),
                          ({"donor": "8888"}, "not in release"),
                          ({"release": "other"}, "not a --source")):
        other = record_path.with_name("changed.json")
        other.write_text(json.dumps(dict(record, **change)))
        out = base.target(tmp_path, "refused")
        assert base.run_export(release, domain, out, *viewer_arguments(store, other)) == 2
        assert words in capsys.readouterr().err and not out.exists()
    out = base.target(tmp_path, "pin")
    assert base.run_export(release, domain, out, "--viewer-image", f"{record_path},{'0' * 64}",
                           "--viewer-store", str(store)) == 2
    assert "not the pin" in capsys.readouterr().err


# ---------------------------------------------------------------------------------------------
# the rendered page
# ---------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def page(tmp_path_factory):
    pytest.importorskip("tissuumaps")
    if T.fork_commit() != T.FORK_COMMIT:
        pytest.skip("the installed TissUUmaps is not the pinned fork")
    out = tmp_path_factory.mktemp("page") / "viewer"
    assert T.main(["page", "--out", str(out)]) == 0
    return out


def copy_of(page: Path, tmp_path: Path) -> Path:
    target = tmp_path / "copy"
    shutil.copytree(page, target)
    return target


def test_the_rendered_page_holds_the_policy_and_no_inline_code(page):
    assert T.page_problems(page, WWW) == []
    html = (page / "index.html").read_text()
    head = html.split("</head>")[0]
    assert head.index("Content-Security-Policy") < head.index("<script")
    assert not T.INLINE_SCRIPT.search(html) and not T.INLINE_HANDLER.search(html)
    assert not T.OUTSIDE.search(html) and "tissuumaps.github.io" not in html
    scripts = re.findall(r'<script[^>]*\ssrc="([^"]+)"', html)
    assert scripts[0] == "policy.js" and scripts[-1] == "startup.js"
    assert not any((page / name).exists() for name in T.COMMITTED)   # the app commits those
    record = json.loads((page / "page.json").read_bytes())
    assert record["fork_commit"] == T.FORK_COMMIT
    assert record["removed_inline_startup_sha256"] == T.INLINE_BLOCK_SHA256
    policy = record["content_policy"]
    assert "script-src 'self' 'unsafe-hashes' 'sha256-" in policy and "'unsafe-inline'" not in \
        policy.split("script-src")[1].split(";")[0]
    assert "connect-src 'self';" in policy and "http" not in policy


def test_the_forks_scripts_are_copied_unchanged(page):
    static = T.fork_static()
    for name in ("js/tmapp.js", "js/utils/interfaceUtils.js", "js/flask.js",
                 "vendor/openseadragon-bin-4.1.0/openseadragon.min.js"):
        assert (page / "static" / name).read_bytes() == (static / name).read_bytes()
    assert not [p for p in page.rglob("*") if T.packaging_drops(p.relative_to(page).as_posix())]


@pytest.mark.parametrize("change, words", [
    (lambda html: html.replace("</body>", "<script>window.x = 1</script></body>"), "inline script"),
    (lambda html: html.replace("<body>", '<body onload="x()">'), "inline event handler"),
    (lambda html: html.replace("</body>", '<img src="https://example.org/a.png"></body>'), "outside the site"),
    (lambda html: html.replace("connect-src 'self'", "connect-src 'self' https:"), "connect-src allows"),
    (lambda html: html.replace("script-src 'self'", "script-src 'self' 'unsafe-inline'"), "inline scripts"),
    (lambda html: html.replace("frame-src 'none'", "frame-src 'self'"), "frame-src is not"),
    (lambda html: html.replace('<script src="policy.js"></script>', ""), "policy.js is not the first"),
    (lambda html: html.replace('src="startup.js"', 'src="static/js/missing.js"'), "not in the folder"),
])
def test_a_page_that_breaks_the_policy_is_named(page, tmp_path, change, words):
    folder = copy_of(page, tmp_path)
    index = folder / "index.html"
    index.write_text(change(index.read_text()))
    problems = T.page_problems(folder, WWW)
    assert any(words in problem for problem in problems), problems


def test_a_page_folder_with_a_file_the_packaging_would_drop_or_a_changed_script_is_named(page, tmp_path):
    folder = copy_of(page, tmp_path)
    (folder / "static" / "js" / "server.key").write_text("x")
    assert any("would drop" in p for p in T.page_problems(folder, WWW))
    (folder / "static" / "js" / "server.key").unlink()
    with open(folder / "static" / "js" / "tmapp.js", "a") as handle:
        handle.write("\n// changed\n")
    assert any("scripts are not the ones" in p for p in T.page_problems(folder, WWW))
    (folder / "startup.js").write_text("// a second copy")
    assert any("the app's committed file" in p for p in T.page_problems(folder, WWW))


def test_another_fork_commit_is_refused(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(T, "fork_commit", lambda: "0" * 40)
    assert T.main(["page", "--out", str(tmp_path / "out")]) == 2
    assert "not the" in capsys.readouterr().err and not (tmp_path / "out").exists()


# ---------------------------------------------------------------------------------------------
# what the page accepts (policy.js, under Node)
# ---------------------------------------------------------------------------------------------

PAGE = "https://site.example/islet-explorer/tissuumaps/index.html"
GOOD = {"title": "Donor A1", "base": "local_images", "store": "t-0123456789abcdef",
        "composite": "lighter", "pixel_size_um": 0.5,
        "layers": [{"name": "NUC", "tiles": "00.dzi", "color": "50,50,50", "opacity": 0.35, "visible": True},
                   {"name": "Mk [NOT READABLE]", "tiles": "01.dzi", "color": "0,100,0", "opacity": 1,
                    "visible": False}]}


def policy(payload, href: str = PAGE) -> dict:
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed")
    code = ("const p = require(process.argv[1]); const [payload, href] = JSON.parse(process.argv[2]);"
            "try { console.log(JSON.stringify({ok: p.checkedProject(payload, href)})); }"
            "catch (e) { console.log(JSON.stringify({error: e.message})); }")
    done = subprocess.run([node, "-e", code, str(WWW / "policy.js"), json.dumps([payload, href])],
                          capture_output=True, text=True, check=True)
    return json.loads(done.stdout)


def test_the_page_builds_image_addresses_only_under_the_image_folder():
    state = policy(GOOD)["ok"]
    assert [layer["tileSource"] for layer in state["layers"]] == [
        "/islet-explorer/local_images/t-0123456789abcdef/00.dzi",
        "/islet-explorer/local_images/t-0123456789abcdef/01.dzi"]
    assert state["mpp"] == 0.5 and state["compositeMode"] == "lighter"
    assert state["layerVisibilities"] == {"0": True, "1": False}
    assert state["layerFilters"]["1"][0] == {"name": "Color", "value": "0,100,0"}
    assert state["markerFiles"] == [] and state["regionFiles"] == []


@pytest.mark.parametrize("change, code", [
    ({"store": "../tables"}, "viewer_store_invalid"),
    ({"store": "t-0123456789abcdef/../.."}, "viewer_store_invalid"),
    ({"base": "https://example.org"}, "viewer_image_address_invalid"),
    ({"base": "data"}, "viewer_image_address_invalid"),
    ({"composite": "difference"}, "viewer_composite_invalid"),
    ({"pixel_size_um": "0.5"}, "viewer_pixel_size_invalid"),
    ({"title": "<img src=x onerror=alert(1)>"}, "viewer_title_invalid"),
    ({"layers": []}, "viewer_layers_invalid"),
    ({"layers": [dict(GOOD["layers"][0], tiles="../../manifest.json")]}, "viewer_layer_tiles_invalid"),
    ({"layers": [dict(GOOD["layers"][0], tiles="//example.org/00.dzi")]}, "viewer_layer_tiles_invalid"),
    ({"layers": [dict(GOOD["layers"][0], name="<b>x</b>")]}, "viewer_layer_name_invalid"),
    ({"layers": [dict(GOOD["layers"][0], color="red")]}, "viewer_layer_color_invalid"),
    ({"layers": [dict(GOOD["layers"][0], opacity=2)]}, "viewer_layer_opacity_invalid"),
    ({"layers": [GOOD["layers"][0], GOOD["layers"][0]]}, "viewer_layer_name_invalid"),
])
def test_the_page_refuses_anything_else(change, code):
    assert policy(dict(GOOD, **change)) == {"error": code}


@pytest.mark.parametrize("href, code", [
    (PAGE + "?tmap=https://example.org/p.tmap", "viewer_address_carries_data"),
    (PAGE + "?path=..", "viewer_address_carries_data"),
    (PAGE + "#x", "viewer_address_carries_data"),
    ("https://site.example/islet-explorer/other/index.html", "viewer_location_invalid"),
    ("file:///srv/tissuumaps/index.html", "viewer_location_invalid"),
])
def test_the_page_refuses_an_address_that_carries_anything(href, code):
    assert policy(GOOD, href) == {"error": code}


def test_the_layer_names_the_exporter_accepts_are_the_ones_the_page_accepts():
    """One pattern on both sides: a name the manifest may hold is a name the page takes."""
    text = (WWW / "policy.js").read_text()
    name = re.search(r"var NAME = /(.+)/;", text).group(1)
    assert name.replace("\\/", "/") == viewer.LAYER_NAME.pattern
    assert re.search(r"var STORE = /(.+)/;", text).group(1) == viewer.STORE_NAME.pattern
    assert re.search(r"var TILES = /(.+)/;", text).group(1) == viewer.DZI_NAME.pattern


def test_the_viewer_code_names_no_release_donor_or_cohort_size():
    release_id = "io60-phenocycler-20261113-no-epcam"
    roster = ("112", "115", "0112", "6347", "6374", "6380", "6436", "6442", "6450", "6457",
              "6461", "6476", "6482", "6493", "6505", "6512", "6521", "6523", "6533", "6534",
              "6539", "6551", "6566", "6579", "6580", "6591", "6593", "6618", "6623")
    files = [SCRIPT, SENIOR / "display_export" / "viewer.py", WWW / "policy.js", WWW / "startup.js",
             WWW / "policy.css", WWW.parent / "viewer-frame.js"]
    for path in files:
        text = path.read_text()
        assert release_id not in text and "io60" not in text.lower(), path.name
        for donor in roster:
            assert not re.search(rf"(?<![0-9A-Za-z_.#-]){donor}(?![0-9A-Za-z_.])", text), \
                f"{path.name} names donor {donor}"

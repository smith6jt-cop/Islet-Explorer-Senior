#!/usr/bin/env bash
# verify_release_data.R on a synthetic dataset: the good one passes; each defect fails
# with a line that names it.  Usage: test_verify_release_data.sh PUBAPPS_DIR WORK_DIR RSCRIPT
set -uo pipefail
pubapps="$1"; work="$2"; rscript="$3"
tests="${pubapps}/tests"
mkdir -p "${work}"
status=0
fresh() { rm -rf "${work}/case"; "${rscript}" --vanilla "${tests}/make_stub_dataset.R" "${work}/case/data" "${work}/case/config" >/dev/null || exit 1; }
verify() { "${rscript}" --vanilla "${pubapps}/verify_release_data.R" --root "${work}/case/data" --domain-dir "${work}/case/config" "$@" 2>&1; }
edit_manifest() { python3 - "${work}/case/data/manifest.json" "$1" <<'PY'
import json, sys
path, code = sys.argv[1:]
m = json.load(open(path)); d = m["display"]
exec(code)
json.dump(m, open(path, "w"), indent=2)
PY
}
# A made-up tile set of two channels of a 5 x 3 pixel image cut at 2-pixel tiles, listed in
# the manifest the way the exporter lists one. Prints its folder.
add_tiles() { python3 - "${work}/case/data" <<'PY'
import hashlib, json, math, os, sys
root = sys.argv[1]
width, height, size, layers = 5, 3, 2, ["00.dzi", "01.dzi"]
top = math.ceil(math.log2(max(width, height)))
stage = os.path.join(root, "images", "stage")
names = []
for index in layers:
    names.append(index)
    for level in range(top + 1):
        w, h = math.ceil(width / 2 ** (top - level)), math.ceil(height / 2 ** (top - level))
        for x in range(math.ceil(w / size)):
            for y in range(math.ceil(h / size)):
                names.append(f"{index[:-4]}_files/{level}/{x}_{y}.jpg")
lines, total = hashlib.sha256(), 0
for name in sorted(names, key=str.encode):
    path = os.path.join(stage, name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    data = ("tile " + name).encode()
    open(path, "wb").write(data)
    total += len(data)
    lines.update(f"{hashlib.sha256(data).hexdigest()}  {name}\n".encode())
digest = lines.hexdigest()
store = "t-" + digest[:16]
os.rename(stage, os.path.join(root, "images", store))
m = json.load(open(os.path.join(root, "manifest.json")))
m["display"]["viewer"] = {
    "backend": "tissuumaps-static", "note": "Stub tiles.",
    "tile_format": {"layout": "deepzoom", "format": "jpg", "quality": 90, "tile_size": size, "overlap": 1},
    "images": [{"donor": "S1", "release": "phenocycler", "store": store, "width": width, "height": height,
                "pixel_size_um": 0.5, "composite": "lighter", "tiles": len(names) - len(layers),
                "files": len(names), "bytes": total, "tree_sha256": digest,
                "layers": [{"name": f"M{i}", "tiles": t, "color": "0,100,0", "opacity": 1.0, "visible": i == 0,
                            "in_release": True} for i, t in enumerate(layers)]}],
    "layers": ["M0", "M1"]}
json.dump(m, open(os.path.join(root, "manifest.json"), "w"), indent=2)
print(os.path.join(root, "images", store))
PY
}
expect_fail() {  # name, pattern, then the defect has already been made
  local out; out="$(verify)"
  if [[ $? -eq 0 ]]; then echo "NOT CAUGHT: $1"; status=1
  elif ! grep -q -- "$2" <<< "${out}"; then echo "caught without the expected line ($2): $1"; echo "${out}"; status=1; fi
}

fresh
for mode in core full; do
  out="$(ISLET_DATA_SCHEMA=1 verify --mode "${mode}")" || { echo "good dataset failed (${mode}): ${out}"; status=1; }
done
before="$(python3 "${tests}/tree-state.py" "${work}/case")"
verify >/dev/null; [[ "$(python3 "${tests}/tree-state.py" "${work}/case")" == "${before}" ]] || { echo "the checker wrote into the dataset"; status=1; }
out="$(ISLET_DATA_SCHEMA=5 verify)" && { echo "NOT CAUGHT: schema requested 5"; status=1; }

fresh; printf 'x' >> "${work}/case/data/tables/pc_donors.parquet";      expect_fail "table bytes changed" "sha256 differs for tables/pc_donors.parquet"
fresh; edit_manifest 'd["tables"]["pc_donors"]["rows"] = 3';            expect_fail "row count" "row count differs"
fresh; edit_manifest 'd["tables"]["pc_donors"]["columns"] = ["donor"]'; expect_fail "columns" "columns differ"
fresh; edit_manifest 'd["tables"]["pc_donors"]["path"] = "../case/data/tables/pc_donors.parquet"'; expect_fail "path with .." "not a plain relative path"
fresh; edit_manifest 'd["tables"]["pc_donors"]["path"] = "/etc/hostname"'; expect_fail "absolute path" "not a plain relative path"
fresh; mv "${work}/case/data/tables" "${work}/case/elsewhere"; ln -s ../elsewhere "${work}/case/data/tables"; expect_fail "link out of the folder" "passes through a link"
fresh; echo stray > "${work}/case/data/tables/extra.csv";               expect_fail "unlisted file" "unlisted file in the data folder: tables/extra.csv"
fresh; edit_manifest 'd["label_sets"]["pc_primary"].append("Mystery")'; expect_fail "undeclared label" "label not declared for set pc_primary in stub_domain.yml: Mystery"
fresh; edit_manifest 'd["label_sets"]["pc_islet_class"].append("Endocrine")'; expect_fail "label declared, but not for this set" "label not declared for set pc_islet_class"
fresh; edit_manifest 'm["git_dirty"] = True';                           expect_fail "dirty producer" "git_dirty must be false"
fresh; edit_manifest 'm["schema_version"] = 2';                         expect_fail "schema id" "schema_version must be 1"
fresh; edit_manifest 'm["git_commit"] = "abc"';                         expect_fail "commit" "git_commit must be 40 hex"
fresh; edit_manifest 'm["expected_images"] = 2';                        expect_fail "image count" "expected_images is 2"
fresh; edit_manifest 'd["releases"]["phenocycler"]["descriptor_sha256"] = "0"*64'; expect_fail "descriptor hash" "sha256 differs for about/phenocycler.json"
# An evaluation is an entry of its own among the releases: exploratory, and nothing else is.
fresh; edit_manifest 'd["releases"]["phenocycler"].update(kind="evaluation", status="exploratory")'
out="$(verify)" || { echo "an exploratory evaluation failed: ${out}"; status=1; }
fresh; edit_manifest 'd["releases"]["phenocycler"]["status"] = "exploratory"'; expect_fail "a release given an evaluation's status" "exploratory is the status of an evaluation"
fresh; edit_manifest 'd["releases"]["phenocycler"]["kind"] = "evaluation"'; expect_fail "an evaluation given a release's status" "exploratory is the status of an evaluation"
fresh; edit_manifest 'd["releases"]["phenocycler"]["kind"] = "study"';   expect_fail "unknown kind" "kind must be absent or evaluation"
fresh; edit_manifest 'd["releases"]["phenocycler"]["status"] = "verified"'; expect_fail "unknown status" "status must be provisional, candidate, accepted or exploratory"
fresh; edit_manifest 'd["domain"] = "../stub_domain.yml"';              expect_fail "domain path" "domain must be a bare YAML file name"
fresh; rm "${work}/case/config/stub_domain.yml";                        expect_fail "domain file absent" "domain file not found"
fresh; printf 'x' >> "${work}/case/data/images/range-probe.ome.tiff"
out="$(verify --mode core)" || { echo "core mode hashed an image-store file: ${out}"; status=1; }
out="$(verify --mode full)" && { echo "NOT CAUGHT: probe image bytes changed (full)"; status=1; }

# ---- viewer tile sets ------------------------------------------------------------------
fresh; tiles="$(add_tiles)"
for mode in core full; do
  out="$(verify --mode "${mode}")" || { echo "dataset with a tile set failed (${mode}): ${out}"; status=1; }
done
fresh; tiles="$(add_tiles)"; echo x > "${tiles}/00_files/notes.txt";      expect_fail "a file that is not a tile" "holds a file that is not a tile: 00_files/notes.txt"
fresh; tiles="$(add_tiles)"; rm "${tiles}/01_files/0/0_0.jpg";            expect_fail "a missing tile" "19 tile files, 20 computed from the image's size"
fresh; tiles="$(add_tiles)"; cp "${tiles}/00_files/0/0_0.jpg" "${tiles}/00_files/0/1_0.jpg"; expect_fail "one tile too many" "computed from the image's size"
fresh; tiles="$(add_tiles)"; mv "${tiles}" "${work}/case/data/images/6539";  expect_fail "tile set under a readable name" "folder missing or a link"
fresh; tiles="$(add_tiles)"; edit_manifest 'd["viewer"]["images"][0]["width"] = 9'; expect_fail "size that gives another count" "computed from the image's size"
fresh; tiles="$(add_tiles)"; edit_manifest 'd["viewer"]["images"][0]["layers"][1]["tiles"] = "07.dzi"'; expect_fail "a layer without its tiles" ".dzi files are not its layers'"
fresh; tiles="$(add_tiles)"; edit_manifest 'd["viewer"]["backend"] = "live-server"'; expect_fail "unknown viewer backend" "names an unknown backend"
fresh; tiles="$(add_tiles)"; printf 'TILE' | dd of="${tiles}/00_files/0/0_0.jpg" conv=notrunc status=none
out="$(verify --mode core)" || { echo "core mode hashed a tile: ${out}"; status=1; }
out="$(verify --mode full)"; grep -q "content hash" <<< "${out}" || { echo "NOT CAUGHT: tile bytes changed (full)"; status=1; }
exit "${status}"

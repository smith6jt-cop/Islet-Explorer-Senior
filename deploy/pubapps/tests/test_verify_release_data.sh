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
fresh; edit_manifest 'd["domain"] = "../stub_domain.yml"';              expect_fail "domain path" "domain must be a bare YAML file name"
fresh; rm "${work}/case/config/stub_domain.yml";                        expect_fail "domain file absent" "domain file not found"
fresh; printf 'x' >> "${work}/case/data/images/range-probe.ome.tiff"
out="$(verify --mode core)" || { echo "core mode hashed an image-store file: ${out}"; status=1; }
out="$(verify --mode full)" && { echo "NOT CAUGHT: probe image bytes changed (full)"; status=1; }
exit "${status}"

#!/usr/bin/env bash
# Workstation rehearsal of the packaging: run CODEX's release tools, unmodified, from an
# assembled source repository (assemble-app-source.sh) on a display dataset, into a scratch
# project folder laid out like the VM's.
#
#   package-local.sh --project EMPTY_DIR --source-repo DIR --revision COMMIT --data DIR --scan-dir DIR
#
#   --source-repo / --revision   the throw-away repository and its ASSEMBLY_COMMIT
#   --data                       the display dataset's data folder (copied, never changed)
#   --scan-dir                   the scan record of the registered image: published-image.txt and
#                                the *.scan.txt with its evidence files (the 2026-11-05 record)
# Prints the app bundle folder, the sealed data folder and candidate.env (the tools' own
# resolve-candidate output). Nothing is written outside --project.
set -euo pipefail
project=""; repo=""; revision=""; data=""; scan=""
while (($#)); do
  case "$1" in
    --project) project="${2:?}"; shift 2 ;;
    --source-repo) repo="${2:?}"; shift 2 ;;
    --revision) revision="${2:?}"; shift 2 ;;
    --data) data="${2:?}"; shift 2 ;;
    --scan-dir) scan="${2:?}"; shift 2 ;;
    *) echo "ERROR: unknown argument: $1" >&2; exit 64 ;;
  esac
done
[[ -n "${project}" && -n "${repo}" && -n "${revision}" && -n "${data}" && -n "${scan}" ]] || { sed -n '2,13p' "${BASH_SOURCE[0]}" >&2; exit 64; }
mkdir -p -- "${project}"; project="$(cd -- "${project}" && pwd -P)"
[[ -z "$(ls -A -- "${project}")" ]] || { echo "ERROR: --project must be empty: ${project}" >&2; exit 65; }
tools="${repo}/deploy/release-artifacts.py"
APP="${APP_ID:-senior-app-rehearsal}"; SOURCE="${DATA_SOURCE_ID:-senior-data-rehearsal}"
DATASET="${DATASET_ID:-senior-dataset-rehearsal}"; RUNTIME="${RUNTIME_ID:-senior-runtime-rehearsal}"

python3 "${tools}" package-app --project-root "${project}" --app "${APP}" --revision "${revision}" --repo "${repo}"
mkdir -p -- "${project}/releases/${SOURCE}"
cp -a -- "${data}" "${project}/releases/${SOURCE}/data"
images="$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["expected_images"])' "${data}/manifest.json")"
schema="$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["schema_version"])' "${data}/manifest.json")"
python3 "${tools}" seal-data --project-root "${project}" --source-release "${SOURCE}" --data-schema "${schema}" --expected-images "${images}"
python3 "${tools}" register-data --project-root "${project}" --data "${DATASET}" --source-release "${SOURCE}"
image_ref="$(sed -n 's/^LOCAL_IMAGE_ID=//p' "${scan}/published-image.txt")"
inputs="$(podman image inspect --format '{{ index .Labels "io.islet-explorer.runtime-inputs-sha256" }}' "${image_ref}")"
python3 "${tools}" register-runtime --project-root "${project}" --runtime "${RUNTIME}" --scan-dir "${scan}" --runtime-input-sha256 "${inputs}"
python3 "${tools}" resolve-candidate --project-root "${project}" --app "${APP}" --data "${DATASET}" --runtime "${RUNTIME}" > "${project}/candidate.env"
echo "APP_BUNDLE=${project}/apps/${APP}"
echo "DATA=${project}/releases/${SOURCE}/data"
echo "CANDIDATE_ENV=${project}/candidate.env"

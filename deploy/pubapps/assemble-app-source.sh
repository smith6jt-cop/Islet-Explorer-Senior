#!/usr/bin/env bash
# Build the throw-away repository the CODEX release tools package the Senior app from.
#
#   assemble-app-source.sh --out EMPTY_DIR --senior-commit REV
#       [--senior-repo DIR] [--codex-repo DIR] [--codex-commit REV]
#       [--viewer-page DIR] [--expected-fingerprint SHA256]
#
# The repository holds, and nothing else:
#   deploy/ and scripts/install_shiny_deps.R   CODEX's, exactly as committed at --codex-commit
#   app/shiny_app/                             Senior's committed apps/islet at --senior-commit
#   app/R/ieCore/                              Senior's committed apps/R/ieCore
#   scripts/verify_release_data.R              Senior's committed deploy/pubapps/verify_release_data.R
#                                              (where the tools expect their data checker)
#   app/shiny_app/www/tissuumaps/              --viewer-page, when given (never committed to Senior)
#   app/senior-source.json                     which commits and which viewer page went in
# It commits once with a fixed author and the Senior commit's date, so the same inputs give
# the same commit, prints that commit, and STOPS (exit 65) unless the tools' own fingerprint
# of the container inputs (deploy/runtime-inputs.py) equals --expected-fingerprint.
#
# Nothing is written outside --out; neither source repository is changed.
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
# The fingerprint of the registered runtime image sha256:e14329ba52d8…: "runtime_inputs_sha256"
# in CODEX docs/evidence/split_release_20261105.json (the 2026-11-05 registration record) and
# the image's own label io.islet-explorer.runtime-inputs-sha256. Override with
# --expected-fingerprint only when a different registered image is meant.
REGISTERED_FINGERPRINT_20261105="6f1183acc45c571261aedcc124b4eaa82647cbbf764d4ac0cf7d4f1d4e1eab50"

out=""; senior_commit=""; viewer_page=""
senior_repo="$(git -C "${here}" rev-parse --show-toplevel)"
codex_repo="/data/panc_CODEX/Islet-Explorer"
codex_commit="ac2fb41"
expected="${REGISTERED_FINGERPRINT_20261105}"
while (($#)); do
  case "$1" in
    --out) out="${2:?}"; shift 2 ;;
    --senior-commit) senior_commit="${2:?}"; shift 2 ;;
    --senior-repo) senior_repo="${2:?}"; shift 2 ;;
    --codex-repo) codex_repo="${2:?}"; shift 2 ;;
    --codex-commit) codex_commit="${2:?}"; shift 2 ;;
    --viewer-page) viewer_page="${2:?}"; shift 2 ;;
    --expected-fingerprint) expected="${2:?}"; shift 2 ;;
    -h|--help) sed -n '2,20p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "ERROR: unknown argument: $1" >&2; exit 64 ;;
  esac
done
[[ -n "${out}" && -n "${senior_commit}" ]] || { echo "ERROR: --out and --senior-commit are required." >&2; exit 64; }
[[ "${expected}" =~ ^[0-9a-f]{64}$ ]] || { echo "ERROR: --expected-fingerprint must be 64 hex characters." >&2; exit 64; }
mkdir -p -- "${out}"
out="$(cd -- "${out}" && pwd -P)"
[[ -z "$(ls -A -- "${out}")" ]] || { echo "ERROR: --out must be an empty folder: ${out}" >&2; exit 65; }

senior_full="$(git -C "${senior_repo}" rev-parse --verify "${senior_commit}^{commit}")"
codex_full="$(git -C "${codex_repo}" rev-parse --verify "${codex_commit}^{commit}")"
senior_date="$(git -C "${senior_repo}" show -s --format=%cI "${senior_full}")"

# CODEX's tools, unmodified.
git -C "${codex_repo}" archive --format=tar "${codex_full}" deploy scripts/install_shiny_deps.R | tar -x -C "${out}"

# Senior's committed app, re-rooted.
staging="${out}/.senior-staging"
mkdir -- "${staging}"
git -C "${senior_repo}" archive --format=tar "${senior_full}" apps/islet apps/R/ieCore | tar -x -C "${staging}"
mkdir -p -- "${out}/app/R"
mv -- "${staging}/apps/islet" "${out}/app/shiny_app"
mv -- "${staging}/apps/R/ieCore" "${out}/app/R/ieCore"
# apps/islet/legacy holds modules waiting for their port. Nothing sources them and they call
# packages the image lacks, so they are not packaged.
rm -rf -- "${out}/app/shiny_app/legacy"
rmdir -- "${staging}/apps/R" "${staging}/apps" "${staging}"
[[ -f "${out}/app/shiny_app/app.R" ]] || { echo "ERROR: ${senior_full} has no apps/islet/app.R." >&2; exit 65; }
[[ ! -e "${out}/scripts/verify_release_data.R" ]] || { echo "ERROR: CODEX's archive already holds scripts/verify_release_data.R." >&2; exit 65; }
git -C "${senior_repo}" show "${senior_full}:deploy/pubapps/verify_release_data.R" > "${out}/scripts/verify_release_data.R"

# The rendered viewer page, if given: added beside what Senior commits, never over it.
viewer_digest="none"
if [[ -n "${viewer_page}" ]]; then
  [[ -d "${viewer_page}" && ! -L "${viewer_page}" ]] || { echo "ERROR: --viewer-page is not a folder: ${viewer_page}" >&2; exit 66; }
  viewer_page="$(cd -- "${viewer_page}" && pwd -P)"
  target="${out}/app/shiny_app/www/tissuumaps"
  [[ -z "$(find "${viewer_page}" -type l -print -quit)" ]] || { echo "ERROR: the viewer page holds a link." >&2; exit 65; }
  while IFS= read -r -d '' file; do
    relative="${file#"${viewer_page}"/}"
    if [[ -e "${target}/${relative}" ]]; then
      cmp -s -- "${file}" "${target}/${relative}" ||
        { echo "ERROR: the viewer page would replace a committed app file: ${relative}" >&2; exit 65; }
    else
      mkdir -p -- "$(dirname -- "${target}/${relative}")"
      cp -p -- "${file}" "${target}/${relative}"
    fi
  done < <(find "${viewer_page}" -type f -print0)
  viewer_digest="$(cd -- "${viewer_page}" && find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum | sha256sum | cut -d' ' -f1)"
fi

printf '{\n  "senior_commit": "%s",\n  "codex_tools_commit": "%s",\n  "viewer_page_sha256": "%s"\n}\n' \
  "${senior_full}" "${codex_full}" "${viewer_digest}" > "${out}/app/senior-source.json"

identity=(-c user.name="Senior app assembly" -c user.email="senior-assembly@localhost"
          -c commit.gpgsign=false -c core.autocrlf=false -c core.fileMode=true -c init.defaultBranch=assembly)
git "${identity[@]}" -C "${out}" init --quiet
git "${identity[@]}" -C "${out}" add --all --force
GIT_AUTHOR_DATE="${senior_date}" GIT_COMMITTER_DATE="${senior_date}" \
  git "${identity[@]}" -C "${out}" commit --quiet --no-verify \
  -m "Senior app ${senior_full} with CODEX release tools ${codex_full}" \
  -m "Throw-away packaging repository. Viewer page: ${viewer_digest}."
commit="$(git -C "${out}" rev-parse HEAD)"

fingerprint="$(python3 "${out}/deploy/runtime-inputs.py" "${out}" "${commit}")"
base_image="$(python3 "${out}/deploy/runtime-inputs.py" --base-image "${out}" "${commit}")"
echo "SENIOR_COMMIT=${senior_full}"
echo "CODEX_TOOLS_COMMIT=${codex_full}"
echo "VIEWER_PAGE_SHA256=${viewer_digest}"
echo "BASE_IMAGE=${base_image}"
echo "RUNTIME_INPUTS_SHA256=${fingerprint}"
if [[ "${fingerprint}" != "${expected}" ]]; then
  echo "STOP: the container-input fingerprint differs from the registered one (${expected})." >&2
  echo "The registered image cannot run this source; do not package it." >&2
  exit 65
fi
echo "ASSEMBLY_COMMIT=${commit}"
echo "Package with: python3 ${out}/deploy/release-artifacts.py package-app --project-root <project> --app <id> --revision ${commit} --repo ${out}"

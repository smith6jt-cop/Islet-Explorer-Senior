#!/usr/bin/env bash
# Read-only inspection of the PubApps VM, to be run ON the VM as the service account.
#
# THIS SCRIPT CHANGES NOTHING. It writes only to standard output, creates no file (no
# temporary file either), never uses sudo, starts or stops nothing, and never prints the
# content of a sign-in file. Every command it runs is one of these classes:
#
#   df                         free space of the data disk and the image store
#   ls -ld, ls -l, stat        folder modes, owners, sizes; sign-in files are stat'ed only
#   readlink                   what the image links in each web folder point to
#   cat, sha256sum, grep       unit files, deployment state files, landing pages
#   systemctl --user  list-units | list-unit-files | is-active | show     (queries only)
#   loginctl show-user         whether the account lingers
#   podman  images | ps | system df | inspect | info                      (queries only)
#   id, hostname, date, uname  who and where
#
# Paths and unit names are CODEX's, from its deploy/README.md at commit ac2fb41, and can be
# overridden from the environment. `--self-test` runs the same command set against the stub
# tree under tests/ and checks that every section printed; it also writes nothing.
#
#   deploy/pubapps/vm-inspect.sh            on the VM
#   deploy/pubapps/vm-inspect.sh --self-test   anywhere
set -u

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]:-$0}")" && pwd -P)"

if [[ "${1:-}" == --self-test ]]; then
  stub="${here}/tests/stub-vm"
  [[ -d "${stub}" ]] || { echo "ERROR: stub tree missing: ${stub}" >&2; exit 66; }
  out="$(PATH="${here}/tests/stub-bin:${PATH}" \
    PUBAPPS_HOME="${stub}/pubapps/maigan" \
    IMAGE_STORE="${stub}/local/maigan/podman/storage" \
    LOCAL_DATA="${stub}/local/maigan/releases" \
    UNIT_DIR="${stub}/config/containers/systemd" \
    PROXY_LOG_DIR="${stub}/pubapps/proxy-records/maigan" \
    bash "${here}/vm-inspect.sh" 2>&1)"
  status=0
  for section in "WHO AND WHERE" "FREE SPACE" "USER UNITS" "UNIT FILES" "MEMORY CAP" \
    "STATE FILES" "WEB FOLDERS" "FOLDER MODES" "CONTAINER IMAGES" "SENIOR FOLDER" "END"; do
    printf '%s\n' "${out}" | grep -q "^== ${section}" || { echo "self-test: section missing: ${section}" >&2; status=1; }
  done
  printf '%s\n' "${out}" | grep -q 'STUB-AUTH-CONTENT' && { echo "self-test: a sign-in file was printed" >&2; status=1; }
  printf '%s\n' "${out}" | grep -q -- '--memory=4g' || { echo "self-test: dev memory cap not reported" >&2; status=1; }
  printf '%s\n' "${out}" | grep -q 'local_images -> ' || { echo "self-test: image links not reported" >&2; status=1; }
  ((status == 0)) && echo "vm-inspect self-test passed ($(printf '%s\n' "${out}" | wc -l) lines; nothing written)."
  exit "${status}"
fi
[[ $# -eq 0 ]] || { echo "Usage: vm-inspect.sh [--self-test]" >&2; exit 64; }

# ---- what is inspected (override from the environment) ---------------------------------
PUBAPPS_HOME="${PUBAPPS_HOME:-/pubapps/maigan}"
CODEX_ROOT="${CODEX_ROOT:-${PUBAPPS_HOME}/islet-explorer}"
SENIOR_ROOT="${SENIOR_ROOT:-${PUBAPPS_HOME}/islet-senior}"
IMAGE_STORE="${IMAGE_STORE:-/local/maigan/podman/storage}"
LOCAL_DATA="${LOCAL_DATA:-/local/maigan/releases}"
UNIT_DIR="${UNIT_DIR:-${XDG_CONFIG_HOME:-${HOME}/.config}/containers/systemd}"
PROXY_LOG_DIR="${PROXY_LOG_DIR:-/pubapps/logs/maigan}"
PROD_UNIT="${PROD_UNIT:-islet-explorer}"
DEV_UNIT="${DEV_UNIT:-islet-explorer-dev}"
SENIOR_UNIT="${SENIOR_UNIT:-islet-senior-dev}"
ALIASES=(local_images images img_data)

section() { printf '\n== %s\n' "$1"; }
run() { printf '$ %s\n' "$*"; "$@" 2>&1 || printf '(exit %s)\n' "$?"; }
show_file() {  # print a small text file with its hash; never used on a sign-in file
  if [[ -f "$1" ]]; then run sha256sum "$1"; run cat "$1"; else echo "absent: $1"; fi
}

section "WHO AND WHERE"
run date -u +%Y-%m-%dT%H:%M:%SZ
run hostname
run id
run uname -r
run loginctl show-user "$(id -un)" -p Linger

section "FREE SPACE (data disk, image store, local data copies)"
run df -h "${PUBAPPS_HOME}" "${IMAGE_STORE}"
run df -h "${LOCAL_DATA}"
run podman system df

section "USER UNITS and their states"
run systemctl --user list-units --all --no-pager 'islet-*'
run systemctl --user list-unit-files --no-pager 'islet-*'
for unit in "${PROD_UNIT}" "${DEV_UNIT}" "${SENIOR_UNIT}"; do
  run systemctl --user is-active "${unit}.service"
done

section "UNIT FILES (every file in the unit folder, held ones included)"
run ls -l "${UNIT_DIR}"
for unit in "${DEV_UNIT}" "${SENIOR_UNIT}"; do show_file "${UNIT_DIR}/${unit}.container"; done
if [[ -f "${UNIT_DIR}/${PROD_UNIT}.container" ]]; then run sha256sum "${UNIT_DIR}/${PROD_UNIT}.container"; fi

section "MEMORY CAP of the dev unit, and of production for comparison"
for unit in "${DEV_UNIT}" "${PROD_UNIT}" "${SENIOR_UNIT}"; do
  run grep -H -E '^(PodmanArgs|PublishPort|Image|Volume)=' "${UNIT_DIR}/${unit}.container"
  run systemctl --user show "${unit}.service" -p MemoryMax -p MemoryCurrent -p ActiveState -p SubState
  run podman inspect --format '{{.Name}} memory={{.HostConfig.Memory}} image={{.Image}}' "${unit}"
done

section "STATE FILES"
run ls -l "${CODEX_ROOT}/runtime/deployments"
for state in "${CODEX_ROOT}"/runtime/deployments/*.state "${SENIOR_ROOT}"/runtime/deployments/*.state; do
  show_file "${state}"
done
run ls -l "${SENIOR_ROOT}/runtime/dev-slot"

section "WEB FOLDERS: image links and what they point to, landing pages"
for site in dev prod; do
  docroot="${CODEX_ROOT}/${site}/html"
  run ls -l "${docroot}" "${docroot}/islet-explorer"
  for alias in "${ALIASES[@]}"; do
    link="${docroot}/islet-explorer/${alias}"
    if [[ -L "${link}" ]]; then
      target="$(readlink -- "${link}")"
      printf '%s/%s -> %s\n' "${site}" "${alias}" "${target}"
      run ls -ld "${link}/"
    else
      printf '%s/%s is not a link\n' "${site}" "${alias}"; run ls -ld "${link}"
    fi
  done
  run sha256sum "${docroot}/index.html"
  run stat -c '%A %U:%G %s bytes %n (sign-in file: not printed)' "${CODEX_ROOT}/${site}/auth"
done

section "FOLDER MODES and owners under ${PUBAPPS_HOME}"
run ls -ld "${PUBAPPS_HOME}" "${CODEX_ROOT}" "${CODEX_ROOT}"/* "${PROXY_LOG_DIR}"
run ls -l "${CODEX_ROOT}/releases" "${CODEX_ROOT}/apps" "${CODEX_ROOT}/datasets" \
  "${CODEX_ROOT}/runtimes" "${CODEX_ROOT}/tooling" "${CODEX_ROOT}/tooling/releases" "${LOCAL_DATA}"
run ls -l "${PROXY_LOG_DIR}"

section "CONTAINER IMAGES and containers"
run podman images --no-trunc --format '{{.ID}} {{.Repository}}:{{.Tag}} {{.Size}} {{.CreatedAt}}'
run podman ps --all --no-trunc --format '{{.Names}} {{.Image}} {{.Status}} {{.Ports}}'
run podman info --format 'cgroups={{.Host.CgroupsVersion}} controllers={{.Host.CgroupControllers}} graphroot={{.Store.GraphRoot}}'

section "SENIOR FOLDER (expected absent before the first switch)"
run ls -ld "${SENIOR_ROOT}"
run ls -l "${SENIOR_ROOT}" "${SENIOR_ROOT}/releases" "${SENIOR_ROOT}/apps" "${SENIOR_ROOT}/datasets" "${SENIOR_ROOT}/runtimes"

section "END (nothing was changed)"

#!/usr/bin/env bash
# All deploy/pubapps tests, with stubbed systemctl/podman and a copy of the stub VM tree.
#   bash deploy/pubapps/tests/run.sh
# Nothing here contacts another host. Parts that need the workstation's R (4.5.1 with
# duckdb), podman or the CODEX checkout are skipped, by name, where those are absent.
set -uo pipefail
tests="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
pubapps="$(dirname -- "${tests}")"
work="$(mktemp -d "${TMPDIR:-/tmp}/senior-deploy-tests.XXXXXX")"
trap 'chmod -R u+w "${work}" 2>/dev/null; rm -rf -- "${work}"' EXIT
passed=0; failed=0; skipped=0
ok() { passed=$((passed + 1)); echo "ok    $1"; }
bad() { failed=$((failed + 1)); echo "FAIL  $1"; }
skip() { skipped=$((skipped + 1)); echo "skip  $1"; }
check() { local name="$1"; shift; if "$@" >"${work}/last.out" 2>&1; then ok "${name}"; else bad "${name}"; sed 's/^/      /' "${work}/last.out" | tail -15; fi; }
state() { python3 "${tests}/tree-state.py" "$@"; }

new_vm() {  # a fresh copy of the stub VM; sets the environment dev-slot.sh reads
  vm="${work}/vm-$1"; rm -rf -- "${vm}"; cp -a -- "${tests}/stub-vm" "${vm}"
  export CODEX_ROOT="${vm}/pubapps/maigan/islet-explorer" SENIOR_ROOT="${vm}/pubapps/maigan/islet-senior"
  export UNIT_DIR="${vm}/config/containers/systemd" STUB_UNIT_DIR="${vm}/config/containers/systemd"
  export STUB_SYSTEMD_STATE="${vm}/systemd-state" STUB_LOG="${vm}/stub.log"
  export SENIOR_IMAGES_DIR="${SENIOR_ROOT}/releases/senior-data/data/images"
  unset CODEX_DEV_DOCROOT SENIOR_INSTANCE CODEX_DEV_INSTANCE SENIOR_STATE_DIR STUB_FAIL SENIOR_DEV_SLOT_GO
  mkdir -p "${STUB_SYSTEMD_STATE}" "${SENIOR_IMAGES_DIR}"
  echo "stub senior image" > "${SENIOR_IMAGES_DIR}/senior-image.txt"
  printf '[Container]\nContainerName=islet-senior-dev\nPublishPort=10.13.41.21:3839:3838\n' > "${UNIT_DIR}/islet-senior-dev.container"
  : > "${STUB_SYSTEMD_STATE}/islet-explorer-dev.service.active"
  : > "${STUB_SYSTEMD_STATE}/islet-explorer.service.active"
  codex_area() { state "${CODEX_ROOT}" "${UNIT_DIR}"; ls "${STUB_SYSTEMD_STATE}"; }
  production() { state "${CODEX_ROOT}/prod"; sha256sum < "${UNIT_DIR}/islet-explorer.container"; ls "${STUB_SYSTEMD_STATE}" | grep -x 'islet-explorer.service.active'; }
}
slot() { PATH="${tests}/stub-bin:${PATH}" bash "${pubapps}/dev-slot.sh" "$@"; }

# ---- vm-inspect.sh ---------------------------------------------------------------------
t_inspect() {
  local before after empty="${work}/empty-tmp"; mkdir -p "${empty}" "${work}/empty-home"
  before="$(state "${pubapps}")"
  TMPDIR="${empty}" HOME="${work}/empty-home" bash "${pubapps}/vm-inspect.sh" --self-test || return 1
  after="$(state "${pubapps}")"
  [[ "${before}" == "${after}" ]] || { echo "vm-inspect changed its own tree"; return 1; }
  [[ -z "$(ls -A "${empty}")" && -z "$(ls -A "${work}/empty-home")" ]] || { echo "vm-inspect wrote a file"; return 1; }
  ! grep -n -E '(^|[^-[:alnum:]])(sudo|rm|mv|cp|mkdir|touch|ln|chmod|chown|tee|mktemp) ' "${pubapps}/vm-inspect.sh" | grep -v '^[0-9]*:#' || { echo "vm-inspect.sh names a writing command"; return 1; }
  ! grep -n -E 'systemctl[^|]*(start|stop|restart|reload|enable|disable|mask)' "${pubapps}/vm-inspect.sh" | grep -v '^[0-9]*:#'
}
check "vm-inspect --self-test passes and writes nothing" t_inspect

# ---- dev-slot.sh -----------------------------------------------------------------------
t_no_go() {
  new_vm nogo; local before; before="$(state "${vm}")"
  local sub; for sub in take give probe "probe --remove"; do
    # shellcheck disable=SC2086
    slot ${sub}; [[ $? -eq 64 ]] || { echo "${sub} did not refuse without the go variable"; return 1; }
  done
  slot status >/dev/null || return 1
  [[ "$(state "${vm}" | grep -v ' stub.log$')" == "$(echo "${before}" | grep -v ' stub.log$')" ]] || { echo "tree changed without the go variable"; return 1; }
  ! grep -E 'systemctl --user (start|stop|restart|daemon-reload)' "${STUB_LOG}"
}
check "without the go variable nothing changes" t_no_go

t_take_give() {
  new_vm takegive; local before prod_before a
  before="$(codex_area)"; prod_before="$(production)"
  SENIOR_DEV_SLOT_GO=1 slot take || { echo "take failed"; return 1; }
  [[ ! -e "${UNIT_DIR}/islet-explorer-dev.container" ]] || { echo "dev unit still visible"; return 1; }
  cmp "${UNIT_DIR}/islet-explorer-dev.container.held-by-senior" "${tests}/stub-vm/config/containers/systemd/islet-explorer-dev.container" || return 1
  for a in local_images images img_data; do
    [[ "$(readlink "${CODEX_ROOT}/dev/html/islet-explorer/${a}")" == "${SENIOR_IMAGES_DIR}" ]] || { echo "link ${a} not re-pointed"; return 1; }
  done
  cmp "${CODEX_ROOT}/dev/html/index.html" "${pubapps}/docroot/index.html" || return 1
  [[ -e "${STUB_SYSTEMD_STATE}/islet-senior-dev.service.active" && ! -e "${STUB_SYSTEMD_STATE}/islet-explorer-dev.service.active" ]] || { echo "service states wrong while held"; return 1; }
  [[ "$(production)" == "${prod_before}" ]] || { echo "production changed during take"; return 1; }
  SENIOR_DEV_SLOT_GO=1 slot take; [[ $? -eq 65 ]] || { echo "a second take was not refused"; return 1; }
  [[ "$(slot status)" == *"holder: SENIOR"* ]] || { echo "status does not name Senior"; return 1; }
  SENIOR_DEV_SLOT_GO=1 slot give || { echo "give failed"; return 1; }
  [[ "$(codex_area | grep -v 'islet-senior-dev')" == "$(echo "${before}" | grep -v 'islet-senior-dev')" ]] || { echo "CODEX's dev area differs after give"; diff <(echo "${before}") <(codex_area); return 1; }
  [[ "$(production)" == "${prod_before}" ]] || { echo "production changed"; return 1; }
  [[ ! -e "${SENIOR_ROOT}/runtime/dev-slot/snapshot" && -n "$(ls -d "${SENIOR_ROOT}"/runtime/dev-slot/returned-* 2>/dev/null)" ]] || { echo "snapshot not filed"; return 1; }
  [[ "$(slot status)" == *"holder: CODEX"* ]] || { echo "status does not name CODEX"; return 1; }
  SENIOR_DEV_SLOT_GO=1 slot give; [[ $? -eq 71 ]] || { echo "give without a snapshot should fail"; return 1; }
  # Senior's unit file is parked outside the unit folder, and the next take puts it back.
  [[ ! -e "${UNIT_DIR}/islet-senior-dev.container" && -f "${SENIOR_ROOT}/runtime/dev-slot/islet-senior-dev.container.parked" ]] || { echo "Senior's unit file was not parked"; return 1; }
  ! grep -l 'PublishPort=.*:3839:' "${UNIT_DIR}"/*.container | grep -v 'islet-explorer-dev.container$' || { echo "another unit file still publishes the dev port"; return 1; }
  SENIOR_DEV_SLOT_GO=1 slot take || { echo "second take (parked unit) failed"; return 1; }
  [[ -f "${UNIT_DIR}/islet-senior-dev.container" && -e "${STUB_SYSTEMD_STATE}/islet-senior-dev.service.active" ]] || { echo "parked unit not restored"; return 1; }
  SENIOR_DEV_SLOT_GO=1 slot give || return 1
  [[ "$(codex_area | grep -v 'islet-senior-dev')" == "$(echo "${before}" | grep -v 'islet-senior-dev')" ]] || { echo "CODEX's dev area differs after the second give"; return 1; }
}
check "take then give restores unit, links and landing page byte for byte" t_take_give

t_take_fails() {  # $1 = description, rest = how to make a step fail
  local before prod_before code
  new_vm "fail-$1"; before="$(codex_area)"; prod_before="$(production)"
  shift
  SENIOR_DEV_SLOT_GO=1 "$@"; code=$?
  [[ ${code} -eq 70 ]] || { echo "expected exit 70 (handed back), got ${code}"; return 1; }
  [[ "$(codex_area | grep -v 'islet-senior-dev')" == "$(echo "${before}" | grep -v 'islet-senior-dev')" ]] || { echo "CODEX's dev area differs after the failed take"; diff <(echo "${before}") <(codex_area); return 1; }
  [[ "$(production)" == "${prod_before}" ]] || { echo "production changed"; return 1; }
  [[ ! -e "${STUB_SYSTEMD_STATE}/islet-senior-dev.service.active" ]] || { echo "Senior still active"; return 1; }
  grep -q 'handing the address back now' "${work}/last.out"
}
start_fails() { STUB_FAIL="start islet-senior-dev.service" slot take; }
command_fails() { slot take -- false; }
landing_fails() { chmod a-w "${CODEX_ROOT}/dev/html"; slot take; local code=$?; chmod u+w "${CODEX_ROOT}/dev/html"; return "${code}"; }
check "a failing Senior start inside take triggers give" t_take_fails start start_fails
check "a failing step in the middle of take (landing page) triggers give" t_take_fails landing landing_fails
check "a failing start command (take -- COMMAND) triggers give" t_take_fails command command_fails

t_first_switch_command() {  # the command after -- replaces the plain start
  new_vm cmd; rm "${UNIT_DIR}/islet-senior-dev.container"
  SENIOR_DEV_SLOT_GO=1 slot take -- bash -c 'printf "[Container]\n" > "$UNIT_DIR/islet-senior-dev.container"; : > "$STUB_SYSTEMD_STATE/islet-senior-dev.service.active"' || return 1
  SENIOR_DEV_SLOT_GO=1 slot give
}
check "take -- COMMAND starts Senior with that command" t_first_switch_command

t_production_refused() {
  new_vm prod; local before code; before="$(state "${vm}" | grep -v ' stub.log$')"
  CODEX_DEV_DOCROOT="${CODEX_ROOT}/prod/html" SENIOR_DEV_SLOT_GO=1 slot take; code=$?; [[ ${code} -eq 64 ]] || { echo "production web folder accepted (${code})"; return 1; }
  SENIOR_INSTANCE=islet-explorer SENIOR_DEV_SLOT_GO=1 slot take; [[ $? -eq 64 ]] || { echo "production unit accepted as Senior's"; return 1; }
  CODEX_DEV_INSTANCE=islet-explorer SENIOR_DEV_SLOT_GO=1 slot take; [[ $? -eq 64 ]] || { echo "production unit accepted as the dev unit"; return 1; }
  CODEX_DEV_INSTANCE=islet-explorer SENIOR_DEV_SLOT_GO=1 slot give; [[ $? -eq 64 ]] || { echo "give accepted production's unit"; return 1; }
  SENIOR_IMAGES_DIR="${CODEX_ROOT}/releases/prod-data/data/images" SENIOR_DEV_SLOT_GO=1 slot take; [[ $? -eq 64 ]] || { echo "images outside Senior's folder accepted"; return 1; }
  SENIOR_STATE_DIR="${CODEX_ROOT}/runtime/deployments" SENIOR_DEV_SLOT_GO=1 slot take; [[ $? -eq 64 ]] || { echo "state folder outside Senior's folder accepted"; return 1; }
  CODEX_DEV_DOCROOT="${CODEX_ROOT}/prod/html" SENIOR_DEV_SLOT_GO=1 slot probe; [[ $? -eq 64 ]] || { echo "probe accepted production's web folder"; return 1; }
  [[ "$(state "${vm}" | grep -v ' stub.log$')" == "${before}" ]] || { echo "tree changed by a refused call"; return 1; }
  ! grep -E 'systemctl --user (start|stop|restart|daemon-reload)' "${STUB_LOG}"
}
check "production paths and units are refused" t_production_refused

t_probe() {
  new_vm probe; local before; before="$(state "${CODEX_ROOT}")"
  SENIOR_DEV_SLOT_GO=1 slot probe || return 1
  [[ "$(readlink "${CODEX_ROOT}/dev/html/senior-probe")" == "${SENIOR_ROOT}/probe" && -f "${CODEX_ROOT}/dev/html/senior-probe/probe.txt" ]] || return 1
  SENIOR_DEV_SLOT_GO=1 slot probe; [[ $? -eq 65 ]] || { echo "second probe not refused"; return 1; }
  SENIOR_DEV_SLOT_GO=1 slot probe --remove || return 1
  [[ "$(state "${CODEX_ROOT}")" == "${before}" && ! -e "${SENIOR_ROOT}/probe" ]]
}
check "probe link is created and removed, leaving CODEX's folder as it was" t_probe

# ---- write-validation.py ---------------------------------------------------------------
check "write-validation.py: record shape, accommodations, refusals" python3 "${tests}/test_write_validation.py" "${pubapps}" "${work}/validation"

# ---- verify_release_data.R -------------------------------------------------------------
RSCRIPT="${RSCRIPT:-/opt/R/4.5.1/bin/Rscript}"
if [[ -x "${RSCRIPT}" ]] && "${RSCRIPT}" --vanilla -e 'for (p in c("DBI","duckdb","yaml","jsonlite","digest")) loadNamespace(p)' >/dev/null 2>&1; then
  check "verify_release_data.R: a good dataset passes, each defect fails with its line" \
    bash "${tests}/test_verify_release_data.sh" "${pubapps}" "${work}/release-data" "${RSCRIPT}"
else
  skip "verify_release_data.R (needs ${RSCRIPT} with DBI, duckdb, yaml, jsonlite, digest)"
fi

# ---- assemble-app-source.sh ------------------------------------------------------------
CODEX_REPO="${CODEX_REPO:-/data/panc_CODEX/Islet-Explorer}"
if git -C "${CODEX_REPO}" cat-file -e 'ac2fb41^{commit}' 2>/dev/null; then
  check "assemble-app-source.sh: reproducible commit, fingerprint gate, CODEX tools byte for byte" \
    bash "${tests}/test_assemble.sh" "${pubapps}" "${work}/assemble" "${CODEX_REPO}"
else
  skip "assemble-app-source.sh (needs the CODEX checkout with commit ac2fb41 at ${CODEX_REPO})"
fi

for script in "${pubapps}"/*.sh "${pubapps}"/rehearsal/*.sh "${tests}"/*.sh "${tests}"/stub-bin/*; do
  [[ -f "${script}" ]] && check "bash -n $(basename "${script}")" bash -n "${script}"
done
if command -v shellcheck >/dev/null; then
  check "shellcheck" shellcheck -x "${pubapps}"/*.sh "${pubapps}"/rehearsal/*.sh
else
  skip "shellcheck (not installed)"
fi

echo "deploy tests: ${passed} passed, ${failed} failed, ${skipped} skipped"
((failed == 0))

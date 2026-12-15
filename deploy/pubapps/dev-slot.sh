#!/usr/bin/env bash
# Take, give back, or inspect the dev address for the Senior app.
#
#   dev-slot.sh status                    read-only
#   dev-slot.sh take [-- COMMAND ARGS...] Senior takes the dev address
#   dev-slot.sh give                      CODEX gets the dev address back
#   dev-slot.sh probe | probe --remove    temporary link: does UFRC's web server follow a
#                                         link into Senior's folder?
#
# take, give and probe change the VM, so each refuses to run unless SENIOR_DEV_SLOT_GO=1 is
# set: the maintainer's go comes before every change. Without it they print what they would
# do and change nothing.
#
# While Senior holds the address it changes three things in CODEX's dev area, and `take`
# snapshots all three into Senior's own state folder first:
#   1. CODEX's dev unit file is renamed (bytes unchanged) so the service manager no longer
#      sees it;
#   2. the three image links in CODEX's dev web folder are re-pointed to Senior's images;
#   3. the dev landing page is replaced.
# Then Senior's unit is started: by default with the service manager, or by the COMMAND
# given after `--` (the first switch passes CODEX's activate-release.sh there, because
# Senior's unit file does not exist yet). If ANY step of take fails, give runs at once.
# `give` restores all three from the snapshot, starts CODEX's dev unit again and checks each
# against the snapshot: files byte for byte, links by target. It also parks Senior's own
# unit file in Senior's state folder, because two unit files may not publish the dev port
# (CODEX's activation refuses, and a reboot would start both); the next take puts it back.
#
# Production is never touched: any path or unit that is production's is refused.
# Every path, unit name and the service-manager command is a variable, so the script runs
# against stubs (deploy/pubapps/tests/). Defaults are CODEX's documented VM layout
# (deploy/README.md at CODEX commit ac2fb41) and are confirmed by vm-inspect.sh.
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"

CODEX_ROOT="${CODEX_ROOT:-/pubapps/maigan/islet-explorer}"
SENIOR_ROOT="${SENIOR_ROOT:-/pubapps/maigan/islet-senior}"
UNIT_DIR="${UNIT_DIR:-${XDG_CONFIG_HOME:-${HOME}/.config}/containers/systemd}"
CODEX_DEV_INSTANCE="${CODEX_DEV_INSTANCE:-islet-explorer-dev}"
SENIOR_INSTANCE="${SENIOR_INSTANCE:-islet-senior-dev}"
PRODUCTION_INSTANCE="${PRODUCTION_INSTANCE:-islet-explorer}"
CODEX_DEV_DOCROOT="${CODEX_DEV_DOCROOT:-${CODEX_ROOT}/dev/html}"
PRODUCTION_DOCROOT="${PRODUCTION_DOCROOT:-${CODEX_ROOT}/prod/html}"
SENIOR_STATE_DIR="${SENIOR_STATE_DIR:-${SENIOR_ROOT}/runtime/dev-slot}"
SENIOR_LANDING_PAGE="${SENIOR_LANDING_PAGE:-${here}/docroot/index.html}"
# Senior's image folder (the data release's data/images). Required by take.
SENIOR_IMAGES_DIR="${SENIOR_IMAGES_DIR:-}"
# The service-manager command, split on spaces (no shell evaluation).
read -r -a SYSTEMCTL <<< "${SYSTEMCTL:-systemctl --user}"
HELD_SUFFIX=".held-by-senior"
ALIASES=(local_images images img_data)

codex_unit="${UNIT_DIR}/${CODEX_DEV_INSTANCE}.container"
held_unit="${codex_unit}${HELD_SUFFIX}"
landing="${CODEX_DEV_DOCROOT}/index.html"
alias_dir="${CODEX_DEV_DOCROOT}/islet-explorer"
snapshot="${SENIOR_STATE_DIR}/snapshot"
senior_unit="${UNIT_DIR}/${SENIOR_INSTANCE}.container"
parked_unit="${SENIOR_STATE_DIR}/${SENIOR_INSTANCE}.container.parked"
probe_link="${CODEX_DEV_DOCROOT}/senior-probe"
probe_dir="${SENIOR_ROOT}/probe"

die() { echo "ERROR: $1" >&2; exit "${2:-65}"; }
say() { echo "dev-slot: $*"; }

refuse_production() {
  local value
  [[ "${CODEX_DEV_INSTANCE}" != "${PRODUCTION_INSTANCE}" && "${SENIOR_INSTANCE}" != "${PRODUCTION_INSTANCE}" ]] ||
    die "refused: a unit name is production's (${PRODUCTION_INSTANCE})." 64
  [[ "${SENIOR_INSTANCE}" != "${CODEX_DEV_INSTANCE}" ]] || die "refused: Senior's unit has CODEX's dev unit name." 64
  [[ "${SENIOR_INSTANCE}" =~ ^[a-z][a-z0-9-]{0,40}$ && "${CODEX_DEV_INSTANCE}" =~ ^[a-z][a-z0-9-]{0,40}$ ]] ||
    die "refused: invalid unit name." 64
  for value in "${CODEX_DEV_DOCROOT}" "${SENIOR_STATE_DIR}" "${SENIOR_IMAGES_DIR}" "${SENIOR_LANDING_PAGE}" "${SENIOR_ROOT}"; do
    [[ -z "${value}" ]] && continue
    [[ "${value}" == /* && "${value}" =~ ^[A-Za-z0-9._/-]+$ && "${value}" != *..* ]] ||
      die "refused: path must be absolute, without whitespace or '..': ${value}" 64
    [[ "${value}/" != "${PRODUCTION_DOCROOT}/"* && "${value}/" != */prod/* ]] ||
      die "refused: production path: ${value}" 64
  done
  [[ "${SENIOR_STATE_DIR}/" == "${SENIOR_ROOT}/"* ]] || die "refused: the state folder must be inside Senior's folder." 64
}

need_go() {
  [[ "${SENIOR_DEV_SLOT_GO:-}" == 1 ]] && return 0
  echo "Nothing was changed. Set SENIOR_DEV_SLOT_GO=1 (the maintainer's go) to run: $1" >&2
  exit 64
}

replace_link() {  # atomically make LINK point to TARGET
  local target="$1" link="$2" temporary="$2.senior-tmp"
  ln -sfn -- "${target}" "${temporary}" && mv -Tf -- "${temporary}" "${link}"
}

is_active() { "${SYSTEMCTL[@]}" is-active --quiet "$1.service" >/dev/null 2>&1; }

plan_take() {
  cat <<EOF
take will, in this order:
  snapshot into ${snapshot}: ${codex_unit}, the links ${alias_dir}/{${ALIASES[*]}}, ${landing}
  stop ${CODEX_DEV_INSTANCE}.service
  rename ${codex_unit} -> ${held_unit} (bytes unchanged)
  point the three links to ${SENIOR_IMAGES_DIR:-<SENIOR_IMAGES_DIR not set>}
  replace ${landing} with ${SENIOR_LANDING_PAGE}
  start Senior: ${start_command[*]:-${SYSTEMCTL[*]} start ${SENIOR_INSTANCE}.service}
If any step fails, give runs at once.
EOF
}

plan_give() {
  cat <<EOF
give will, in this order:
  stop ${SENIOR_INSTANCE}.service and park its unit file at ${parked_unit}
  restore ${codex_unit}, the three links under ${alias_dir} and ${landing} from ${snapshot}
  start ${CODEX_DEV_INSTANCE}.service if it was running when the address was taken
  check each against the snapshot, then file the snapshot under ${SENIOR_STATE_DIR}/returned-<time>
EOF
}

do_status() {
  local alias
  if [[ -d "${snapshot}" ]]; then say "holder: SENIOR (snapshot taken $(cat "${snapshot}/taken_at" 2>/dev/null || echo '?'))"
  else say "holder: CODEX (no snapshot in ${SENIOR_STATE_DIR})"; fi
  for unit in "${codex_unit}" "${held_unit}" "${senior_unit}" "${parked_unit}"; do
    if [[ -f "${unit}" ]]; then say "unit file present: ${unit} sha256=$(sha256sum < "${unit}" | cut -d' ' -f1)"
    else say "unit file absent:  ${unit}"; fi
  done
  for unit in "${CODEX_DEV_INSTANCE}" "${SENIOR_INSTANCE}"; do
    if is_active "${unit}"; then say "service ${unit}: active"; else say "service ${unit}: not active"; fi
  done
  for alias in "${ALIASES[@]}"; do
    if [[ -L "${alias_dir}/${alias}" ]]; then say "link ${alias} -> $(readlink -- "${alias_dir}/${alias}")"
    else say "link ${alias}: not a link"; fi
  done
  if [[ -f "${landing}" ]]; then say "landing page sha256=$(sha256sum < "${landing}" | cut -d' ' -f1)"; else say "landing page absent"; fi
  if [[ -L "${probe_link}" ]]; then say "probe link present -> $(readlink -- "${probe_link}")"; else say "probe link absent"; fi
}

do_give() {
  local alias target failed=0 was_active
  [[ -d "${snapshot}" ]] || { echo "ERROR: no snapshot in ${SENIOR_STATE_DIR}: Senior does not hold the address; nothing to restore." >&2; return 66; }
  say "giving the dev address back to CODEX"
  "${SYSTEMCTL[@]}" stop "${SENIOR_INSTANCE}.service" || say "note: stopping ${SENIOR_INSTANCE} reported an error (it may never have started)"
  if [[ -f "${senior_unit}" ]]; then mv -f -- "${senior_unit}" "${parked_unit}"; fi

  # 1. the unit file: prefer moving the held file back; fall back to the snapshot copy.
  if [[ -f "${snapshot}/unit.absent" ]]; then
    rm -f -- "${codex_unit}" "${held_unit}"
  else
    if [[ -f "${held_unit}" ]]; then mv -f -- "${held_unit}" "${codex_unit}"; fi
    if ! cmp -s -- "${snapshot}/unit.container" "${codex_unit}" 2>/dev/null; then
      cp -p -- "${snapshot}/unit.container" "${codex_unit}.senior-tmp" && mv -f -- "${codex_unit}.senior-tmp" "${codex_unit}"
    fi
  fi
  # 2. the three links.
  while IFS=$'\t' read -r alias target; do
    if [[ "${target}" == ABSENT ]]; then rm -f -- "${alias_dir}/${alias}"
    else replace_link "${target}" "${alias_dir}/${alias}"; fi
  done < "${snapshot}/links.tsv"
  # 3. the landing page.
  if [[ -f "${snapshot}/landing.absent" ]]; then rm -f -- "${landing}"
  else cp -p -- "${snapshot}/index.html" "${landing}.senior-tmp" && mv -f -- "${landing}.senior-tmp" "${landing}"; fi

  "${SYSTEMCTL[@]}" daemon-reload || failed=1
  was_active="$(cat "${snapshot}/was_active")"
  if [[ "${was_active}" == yes ]]; then
    "${SYSTEMCTL[@]}" start "${CODEX_DEV_INSTANCE}.service" || failed=1
  fi

  # Check each against the snapshot.
  if [[ -f "${snapshot}/unit.absent" ]]; then [[ ! -e "${codex_unit}" ]] || { say "CHECK FAILED: unit file should be absent"; failed=1; }
  else cmp -s -- "${snapshot}/unit.container" "${codex_unit}" || { say "CHECK FAILED: unit file differs from the snapshot"; failed=1; }; fi
  [[ ! -e "${held_unit}" ]] || { say "CHECK FAILED: held unit file still present"; failed=1; }
  [[ ! -e "${senior_unit}" ]] || { say "CHECK FAILED: Senior's unit file is still in the unit folder"; failed=1; }
  while IFS=$'\t' read -r alias target; do
    if [[ "${target}" == ABSENT ]]; then [[ ! -e "${alias_dir}/${alias}" && ! -L "${alias_dir}/${alias}" ]] || { say "CHECK FAILED: link ${alias} should be absent"; failed=1; }
    else [[ "$(readlink -- "${alias_dir}/${alias}" 2>/dev/null)" == "${target}" ]] || { say "CHECK FAILED: link ${alias} target differs"; failed=1; }; fi
  done < "${snapshot}/links.tsv"
  if [[ -f "${snapshot}/landing.absent" ]]; then [[ ! -e "${landing}" ]] || { say "CHECK FAILED: landing page should be absent"; failed=1; }
  else cmp -s -- "${snapshot}/index.html" "${landing}" || { say "CHECK FAILED: landing page differs from the snapshot"; failed=1; }; fi
  if [[ "${was_active}" == yes ]] && ! is_active "${CODEX_DEV_INSTANCE}"; then say "CHECK FAILED: ${CODEX_DEV_INSTANCE} is not active"; failed=1; fi

  if ((failed)); then
    say "the snapshot is kept at ${snapshot}; fix the cause and run give again."
    return 71
  fi
  mv -- "${snapshot}" "${SENIOR_STATE_DIR}/returned-$(date -u +%Y%m%dT%H%M%SZ)-$$"
  say "CODEX holds the dev address again; unit, links and landing page equal the snapshot."
}

do_take() {
  local alias
  [[ -n "${SENIOR_IMAGES_DIR}" ]] || die "set SENIOR_IMAGES_DIR to the data/images folder of Senior's data release." 64
  [[ -d "${SENIOR_IMAGES_DIR}" && ! -L "${SENIOR_IMAGES_DIR}" ]] || die "Senior's image folder is not a real folder: ${SENIOR_IMAGES_DIR}" 66
  [[ "${SENIOR_IMAGES_DIR}/" == "${SENIOR_ROOT}/"* || "${SENIOR_IMAGES_DIR}/" == "${CODEX_ROOT}/releases/senior-"* ]] ||
    die "refused: Senior's images must be inside ${SENIOR_ROOT} or ${CODEX_ROOT}/releases/senior-*." 64
  [[ -f "${SENIOR_LANDING_PAGE}" ]] || die "landing page not found: ${SENIOR_LANDING_PAGE}" 66
  [[ ! -e "${snapshot}" ]] || die "a snapshot already exists: Senior already holds the address (run give first)." 65
  [[ ! -e "${held_unit}" ]] || die "a held unit file exists without a snapshot: ${held_unit}; inspect by hand." 65
  [[ -d "${alias_dir}" ]] || die "CODEX's dev web folder has no islet-explorer folder: ${alias_dir}" 66
  for alias in "${ALIASES[@]}"; do
    [[ -L "${alias_dir}/${alias}" || ! -e "${alias_dir}/${alias}" ]] || die "refused: ${alias_dir}/${alias} is not a link." 65
  done

  say "snapshot"
  mkdir -p -- "${SENIOR_STATE_DIR}"
  local staging="${SENIOR_STATE_DIR}/.snapshot-$$"
  mkdir -- "${staging}"
  if [[ -f "${codex_unit}" ]]; then cp -p -- "${codex_unit}" "${staging}/unit.container"; else : > "${staging}/unit.absent"; fi
  for alias in "${ALIASES[@]}"; do
    if [[ -L "${alias_dir}/${alias}" ]]; then printf '%s\t%s\n' "${alias}" "$(readlink -- "${alias_dir}/${alias}")"
    else printf '%s\tABSENT\n' "${alias}"; fi
  done > "${staging}/links.tsv"
  if [[ -f "${landing}" ]]; then cp -p -- "${landing}" "${staging}/index.html"; else : > "${staging}/landing.absent"; fi
  if is_active "${CODEX_DEV_INSTANCE}"; then echo yes; else echo no; fi > "${staging}/was_active"
  date -u +%Y-%m-%dT%H:%M:%SZ > "${staging}/taken_at"
  mv -- "${staging}" "${snapshot}"

  # From here on, any failure hands the address back at once.
  trap 'status=$?; trap - ERR EXIT; say "take FAILED (exit ${status}); handing the address back now"; if do_give; then exit 70; else exit 71; fi' ERR EXIT
  say "stop ${CODEX_DEV_INSTANCE} and hide its unit file"
  "${SYSTEMCTL[@]}" stop "${CODEX_DEV_INSTANCE}.service"
  if [[ -f "${codex_unit}" ]]; then mv -- "${codex_unit}" "${held_unit}"; cmp -s -- "${snapshot}/unit.container" "${held_unit}"; fi
  "${SYSTEMCTL[@]}" daemon-reload
  say "point the image links to ${SENIOR_IMAGES_DIR}"
  for alias in "${ALIASES[@]}"; do replace_link "${SENIOR_IMAGES_DIR}" "${alias_dir}/${alias}"; done
  say "replace the landing page"
  cp -- "${SENIOR_LANDING_PAGE}" "${landing}.senior-tmp"
  mv -f -- "${landing}.senior-tmp" "${landing}"
  say "start Senior"
  if ((${#start_command[@]})); then
    "${start_command[@]}"
  else
    if [[ ! -f "${senior_unit}" && -f "${parked_unit}" ]]; then mv -- "${parked_unit}" "${senior_unit}"; "${SYSTEMCTL[@]}" daemon-reload; fi
    "${SYSTEMCTL[@]}" start "${SENIOR_INSTANCE}.service"
  fi
  is_active "${SENIOR_INSTANCE}"
  trap - ERR EXIT
  say "Senior holds the dev address. Hand back with: SENIOR_DEV_SLOT_GO=1 $0 give"
}

do_probe() {
  if [[ "${1:-}" == --remove ]]; then
    need_go "probe --remove (deletes ${probe_link} and ${probe_dir})"
    [[ ! -e "${probe_link}" || -L "${probe_link}" ]] || die "refused: ${probe_link} is not a link."
    rm -f -- "${probe_link}"
    rm -f -- "${probe_dir}/probe.txt"
    if [[ -d "${probe_dir}" ]]; then rmdir -- "${probe_dir}"; fi
    say "probe link removed."
    return 0
  fi
  [[ $# -eq 0 ]] || die "Usage: dev-slot.sh probe [--remove]" 64
  need_go "probe (creates ${probe_dir}/probe.txt and the link ${probe_link} -> ${probe_dir})"
  [[ -d "${CODEX_DEV_DOCROOT}" ]] || die "CODEX's dev web folder not found: ${CODEX_DEV_DOCROOT}" 66
  [[ ! -e "${probe_link}" && ! -L "${probe_link}" ]] || die "the probe link already exists: ${probe_link}"
  mkdir -p -- "${probe_dir}"
  echo "senior probe file; not data" > "${probe_dir}/probe.txt"
  ln -s -- "${probe_dir}" "${probe_link}"
  say "probe link created. With the dev sign-in, request the path  /senior-probe/probe.txt"
  say "on the dev address. 200 with the text 'senior probe file; not data' = the web server follows"
  say "a link into Senior's folder. 403 or 404 = it does not: Senior's releases then go under"
  say "${CODEX_ROOT}/releases/senior-<name>. Remove with: SENIOR_DEV_SLOT_GO=1 $0 probe --remove"
}

command="${1:-}"
shift || true
start_command=()
refuse_production
case "${command}" in
  status) [[ $# -eq 0 ]] || die "Usage: dev-slot.sh status" 64; do_status ;;
  take)
    if [[ "${1:-}" == -- ]]; then shift; start_command=("$@"); elif [[ $# -ne 0 ]]; then die "Usage: dev-slot.sh take [-- COMMAND ARGS...]" 64; fi
    plan_take; need_go take; do_take ;;
  give)
    [[ $# -eq 0 ]] || die "Usage: dev-slot.sh give" 64
    plan_give; need_go give
    # Run as a condition so every restore step is attempted and then checked.
    if do_give; then exit 0; else exit 71; fi ;;
  probe) do_probe "$@" ;;
  *) echo "Usage: dev-slot.sh {status|take [-- COMMAND...]|give|probe [--remove]}" >&2; exit 64 ;;
esac

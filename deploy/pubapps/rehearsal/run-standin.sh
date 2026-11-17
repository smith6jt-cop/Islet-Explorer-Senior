#!/usr/bin/env bash
# Start, check or stop the local stand-in for UFRC's web server (standin-nginx.conf).
#
#   run-standin.sh start --scratch DIR --data DIR [--backend-port 3845] [--port 8845]
#   run-standin.sh check --scratch DIR
#   run-standin.sh stop  --scratch DIR
#
# start writes everything it needs into --scratch, which must be outside the repository: the
# filled-in configuration, a throw-away sign-in generated at that moment (user `rehearsal`,
# a random password kept in DIR/password, mode 600, never printed), logs and the pid file.
# check asks the stand-in the questions the plan lists and prints one line per answer.
# It never touches the system nginx, and listens on the loopback address only.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
action="${1:-}"; shift || true
scratch=""; data=""; backend_port=3845; port=8845
while (($#)); do
  case "$1" in
    --scratch) scratch="${2:?}"; shift 2 ;;
    --data) data="${2:?}"; shift 2 ;;
    --backend-port) backend_port="${2:?}"; shift 2 ;;
    --port) port="${2:?}"; shift 2 ;;
    *) echo "ERROR: unknown argument: $1" >&2; exit 64 ;;
  esac
done
[[ -n "${scratch}" ]] || { sed -n '2,12p' "${BASH_SOURCE[0]}" >&2; exit 64; }
mkdir -p -- "${scratch}"; scratch="$(cd -- "${scratch}" && pwd -P)"
repo_root="$(git -C "${here}" rev-parse --show-toplevel)"
[[ "${scratch}/" != "${repo_root}/"* ]] || { echo "ERROR: --scratch must be outside the repository." >&2; exit 64; }
[[ "${scratch}" =~ ^[A-Za-z0-9._/-]+$ && "${port}" =~ ^[0-9]{1,5}$ && "${backend_port}" =~ ^[0-9]{1,5}$ ]] || { echo "ERROR: invalid scratch path or port." >&2; exit 64; }
conf="${scratch}/nginx.conf"

case "${action}" in
  start)
    [[ -n "${data}" && -d "${data}/images" ]] || { echo "ERROR: --data must be a display dataset data folder with images/." >&2; exit 66; }
    data="$(cd -- "${data}" && pwd -P)"
    [[ ! -f "${scratch}/nginx.pid" ]] || { echo "ERROR: a stand-in already runs from ${scratch} (stop it first)." >&2; exit 65; }
    (umask 077; openssl rand -hex 16 > "${scratch}/password")
    htpasswd -i -B -c "${scratch}/htpasswd" rehearsal < "${scratch}/password" 2>/dev/null
    chmod 600 "${scratch}/htpasswd"
    printf '%s\n%s\n' "${port}" "${data}" > "${scratch}/standin.settings"
    sed -e "s|@@SCRATCH@@|${scratch}|g" -e "s|@@LISTEN_PORT@@|${port}|g" -e "s|@@BACKEND_PORT@@|${backend_port}|g" \
        -e "s|@@IMAGES@@|${data}/images|g" -e "s|@@DOCROOT@@|$(dirname -- "${here}")/docroot|g" \
        "${here}/standin-nginx.conf" > "${conf}"
    nginx -e "${scratch}/error.log" -p "${scratch}" -c "${conf}" -t >/dev/null 2>&1 || { nginx -e "${scratch}/error.log" -p "${scratch}" -c "${conf}" -t; exit 70; }
    nginx -e "${scratch}/error.log" -p "${scratch}" -c "${conf}"
    echo "Stand-in listening on http://127.0.0.1:${port}/ (sign-in in ${scratch}/password)." ;;
  stop)
    if [[ -f "${scratch}/nginx.pid" ]]; then
      pid="$(cat "${scratch}/nginx.pid")"
      [[ "${pid}" =~ ^[0-9]+$ && "$(cat "/proc/${pid}/comm" 2>/dev/null)" == nginx ]] && kill -QUIT "${pid}"
      for _ in {1..20}; do [[ -e "/proc/${pid}" ]] || break; sleep 0.25; done
      rm -f -- "${scratch}/nginx.pid" "${scratch}/htpasswd" "${scratch}/password"
      echo "Stand-in stopped; its sign-in was deleted."
    else
      echo "No stand-in runs from ${scratch}."
    fi ;;
  check)
    { read -r port; read -r data; } < "${scratch}/standin.settings"
    base="http://127.0.0.1:${port}"; failed=0
    code() { curl --silent --output /dev/null --max-time 30 --write-out '%{http_code}' "$@"; }
    # The sign-in goes to curl through a config on standard input, never on a command line.
    signed() { printf 'user = "rehearsal:%s"\n' "$(cat "${scratch}/password")" | curl --config - "$@"; }
    signed_code() { signed --silent --output /dev/null --max-time 30 --write-out '%{http_code}' "$@"; }
    expect() { if [[ "$2" == "$3" ]]; then echo "ok    $1 ($2)"; else echo "FAIL  $1 (got $2, wanted $3)"; failed=1; fi; }
    probe="$(cd -- "${data}/images" && ls | grep -i -m1 -E '[.]ome[.]tiff?$' || true)"
    expect "landing page without sign-in" "$(code "${base}/")" 401
    expect "app without sign-in" "$(code "${base}/islet-explorer/")" 401
    expect "image address without sign-in" "$(code "${base}/islet-explorer/images/${probe}")" 401
    expect "landing page with sign-in" "$(signed_code "${base}/")" 200
    expect "app with sign-in (through to the container)" "$(signed_code "${base}/islet-explorer/")" 200
    for alias in local_images images img_data; do
      headers="$(signed --silent --max-time 30 --range 0-15 --output /dev/null --dump-header - "${base}/islet-explorer/${alias}/${probe}")"
      status="$(awk 'toupper($1) ~ /^HTTP\// {code=$2} END {print code}' <<< "${headers}")"
      range="$(awk 'tolower($1) == "content-range:" {gsub("\r", ""); print $2 " " $3}' <<< "${headers}")"
      expect "Range on ${alias}/${probe}" "${status} ${range%%/*}" "206 bytes 0-15"
    done
    expect "image folder listing refused" "$(signed_code "${base}/islet-explorer/images/")" 403
    expect "writing to an image address refused" "$(signed_code --request PUT --data x "${base}/islet-explorer/images/new.txt")" 403
    # Viewer tiles, where the dataset holds a tile set: answered by sign-in only, on each
    # image address, and no folder of it is listed.
    store="$(cd -- "${data}/images" && ls -d t-* 2>/dev/null | head -n1 || true)"
    if [[ -n "${store}" ]]; then
      index="$(cd -- "${data}/images/${store}" && ls | grep -m1 -E '^[0-9]+[.]dzi$' || true)"
      expect "tile index without sign-in" "$(code "${base}/islet-explorer/images/${store}/${index}")" 401
      for alias in local_images images img_data; do
        expect "tile index on ${alias}" "$(signed_code "${base}/islet-explorer/${alias}/${store}/${index}")" 200
      done
      expect "one-pixel tile" "$(signed_code "${base}/islet-explorer/local_images/${store}/${index%.dzi}_files/0/0_0.jpg")" 200
      expect "tile-set folder listing refused" "$(signed_code "${base}/islet-explorer/images/${store}/")" 403
      expect "tile folder listing refused" "$(signed_code "${base}/islet-explorer/images/${store}/${index%.dzi}_files/")" 403
    fi
    for path in manifest.json tables/pc_donors.parquet "images/../manifest.json" "local_images/..%2fmanifest.json" data/manifest.json; do
      got="$(signed_code --path-as-is "${base}/islet-explorer/${path}")"
      if [[ "${got}" == 200 ]]; then echo "FAIL  data file reachable by address: ${path}"; failed=1; else echo "ok    no data file at /islet-explorer/${path} (${got})"; fi
    done
    signed --silent --output /dev/null --max-time 30 "${base}/islet-explorer/?token=SHOULD-NOT-BE-LOGGED" || true
    sleep 0.3
    if grep -q -e 'SHOULD-NOT-BE-LOGGED' -e '?' "${scratch}/access.log"; then echo "FAIL  the access log holds a query string"; failed=1
    else echo "ok    access log carries no query string ($(wc -l < "${scratch}/access.log") lines)"; fi
    exit "${failed}" ;;
  *) sed -n '2,12p' "${BASH_SOURCE[0]}" >&2; exit 64 ;;
esac

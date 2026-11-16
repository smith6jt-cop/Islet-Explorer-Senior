#!/usr/bin/env bash
# Workstation rehearsal: start the registered container image on an app bundle and a display
# dataset, with the mounts, environment and read-only flags of CODEX's deploy/run.sh (commit
# ac2fb41). Only the name, the port and the paths differ.
#
#   run-local.sh --app-bundle DIR --data DIR --runtime-dir DIR [--port 3845] [--image REF] [--memory 4g]
#
#   --app-bundle   a packaged bundle: DIR/app/shiny_app/app.R and DIR/scripts/verify_release_data.R
#   --data         the display dataset's data folder (manifest.json, tables/, images/)
#   --runtime-dir  an empty or reusable scratch folder for the container's logs and temporary files
#
# It waits for the app to answer, prints whether the memory cap is enforced on this machine,
# and leaves the container running; stop it with stop-local.sh. Nothing is published beyond
# the loopback address, and no other host is contacted.
set -euo pipefail

REGISTERED_IMAGE="sha256:e14329ba52d81dc85f65e6fd13023a8bb0ac47cbfd9ee37c04ad8681ea4068c2"
CONTAINER_NAME="${CONTAINER_NAME:-islet-senior-rehearsal}"
app_bundle=""; data_dir=""; runtime_dir=""; port=3845; image_ref="${REGISTERED_IMAGE}"; memory=4g
while (($#)); do
  case "$1" in
    --app-bundle) app_bundle="${2:?}"; shift 2 ;;
    --data) data_dir="${2:?}"; shift 2 ;;
    --runtime-dir) runtime_dir="${2:?}"; shift 2 ;;
    --port) port="${2:?}"; shift 2 ;;
    --image) image_ref="${2:?}"; shift 2 ;;
    --memory) memory="${2:?}"; shift 2 ;;
    *) echo "ERROR: unknown argument: $1" >&2; exit 64 ;;
  esac
done
[[ -n "${app_bundle}" && -n "${data_dir}" && -n "${runtime_dir}" ]] || { sed -n '2,16p' "${BASH_SOURCE[0]}" >&2; exit 64; }
[[ "${port}" =~ ^[0-9]{1,5}$ && "${memory}" =~ ^[1-9][0-9]*[mg]$ && "${CONTAINER_NAME}" =~ ^[a-z][a-z0-9-]{0,60}$ ]] || { echo "ERROR: invalid port, memory or name." >&2; exit 64; }
[[ "${image_ref}" =~ ^sha256:[0-9a-f]{64}$ ]] || { echo "ERROR: --image must be an immutable sha256: image id." >&2; exit 64; }
app_bundle="$(cd -- "${app_bundle}" && pwd -P)"; data_dir="$(cd -- "${data_dir}" && pwd -P)"
mkdir -p -- "${runtime_dir}/logs" "${runtime_dir}/tmp"
runtime_dir="$(cd -- "${runtime_dir}" && pwd -P)"
chmod 0750 "${runtime_dir}/logs" "${runtime_dir}/tmp"
[[ -f "${app_bundle}/app/shiny_app/app.R" && -f "${app_bundle}/scripts/verify_release_data.R" ]] || { echo "ERROR: not an app bundle: ${app_bundle}" >&2; exit 66; }
[[ -d "${app_bundle}/app/shiny_app/www/local_images" ]] || { echo "ERROR: the bundle lacks the image mount point app/shiny_app/www/local_images (package it with the tools)." >&2; exit 66; }
[[ -f "${data_dir}/manifest.json" && -d "${data_dir}/images" ]] || { echo "ERROR: not a display dataset data folder: ${data_dir}" >&2; exit 66; }
podman image exists "${image_ref}" || { echo "ERROR: the registered image is not present: ${image_ref}" >&2; exit 66; }
if podman container exists "${CONTAINER_NAME}"; then echo "ERROR: container already exists: ${CONTAINER_NAME} (run stop-local.sh)" >&2; exit 65; fi

container_uid="$(podman run --rm --entrypoint /usr/bin/id "${image_ref}" -u shiny)"
container_gid="$(podman run --rm --entrypoint /usr/bin/id "${image_ref}" -g shiny)"
data_schema="$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["schema_version"])' "${data_dir}/manifest.json")"

# The release checker first, exactly as activate-release.sh runs it.
podman run --rm --pull=never --network none \
  --userns="keep-id:uid=${container_uid},gid=${container_gid}" --user "${container_uid}:${container_gid}" \
  --entrypoint Rscript \
  --volume "${app_bundle}/app:/srv/islet-explorer/app:ro" \
  --volume "${app_bundle}/scripts:/srv/islet-explorer/scripts:ro" \
  --volume "${data_dir}:/srv/islet-explorer/data:ro" \
  --env "ISLET_DATA_SCHEMA=${data_schema}" \
  "${image_ref}" /srv/islet-explorer/scripts/verify_release_data.R --root /srv/islet-explorer/data --mode core

cpu_limit=()
controllers_file="/sys/fs/cgroup/user.slice/user-$(id -u).slice/user@$(id -u).service/cgroup.controllers"
if [[ -r "${controllers_file}" ]] && grep -qw cpu "${controllers_file}"; then cpu_limit=(--cpus=2); fi

# Options below are those of CODEX deploy/run.sh, in its order.
container_id="$(podman run --detach --rm \
  --name "${CONTAINER_NAME}" \
  --pull=never \
  --userns="keep-id:uid=${container_uid},gid=${container_gid}" \
  --user "${container_uid}:${container_gid}" \
  --publish "127.0.0.1:${port}:3838" \
  --read-only \
  --cap-drop=ALL \
  --security-opt=no-new-privileges \
  "${cpu_limit[@]}" --memory="${memory}" --pids-limit=2048 \
  --health-cmd='curl --fail --silent --show-error --max-time 8 http://127.0.0.1:3838/islet-explorer/' \
  --health-interval=30s --health-timeout=10s \
  --health-start-period=180s --health-retries=5 \
  --volume "${app_bundle}/app:/srv/islet-explorer/app:ro" \
  --volume "${app_bundle}/scripts:/srv/islet-explorer/scripts:ro" \
  --volume "${data_dir}:/srv/islet-explorer/data:ro" \
  --volume "${data_dir}/images:/srv/islet-explorer/app/shiny_app/www/local_images:ro" \
  --volume "${runtime_dir}/logs:/var/log/shiny-server:rw" \
  --volume "${runtime_dir}/tmp:/tmp/islet-explorer:rw" \
  --tmpfs "/run:rw,size=16m,mode=0755,U" \
  --tmpfs "/var/lib/shiny-server:rw,size=64m,mode=0755,U" \
  --env "ISLET_RELEASE=rehearsal" \
  --env ISLET_RUNTIME_MODE=production \
  --env ISLET_DATA_ROOT=/srv/islet-explorer/data \
  --env "ISLET_DATA_SCHEMA=${data_schema}" \
  --env LOCAL_IMAGE_ROOT=/srv/islet-explorer/app/shiny_app/www/local_images \
  --env RETICULATE_PYTHON=/opt/islet-explorer-py/bin/python \
  --env ISLET_ENABLE_AI=FALSE \
  --env SHOW_STATISTICS_TAB=0 \
  --env SHOW_INFLAMMATION_TAB=0 \
  --env DEBUG_CREDENTIALS=0 \
  --env VIEWER_DEBUG=0 \
  --env TMPDIR=/tmp/islet-explorer \
  --env R_USER=/tmp/islet-explorer/r-user \
  --env XDG_CACHE_HOME=/tmp/islet-explorer/cache \
  --env MPLCONFIGDIR=/tmp/islet-explorer/matplotlib \
  --env NUMBA_CACHE_DIR=/tmp/islet-explorer/numba \
  --env OMP_NUM_THREADS=1 \
  --env OPENBLAS_NUM_THREADS=1 \
  --env MKL_NUM_THREADS=1 \
  --env NUMEXPR_NUM_THREADS=1 \
  "${image_ref}")"
echo "Started ${CONTAINER_NAME}: ${container_id}"

url="http://127.0.0.1:${port}/islet-explorer/"
started=${SECONDS}; deadline=$((SECONDS + 210))
until curl --fail --location --silent --show-error --max-time 15 --output /dev/null "${url}" 2>/dev/null; do
  if ((SECONDS >= deadline)) || ! podman container exists "${CONTAINER_NAME}"; then
    echo "ERROR: the app did not answer at ${url}" >&2
    podman logs --tail 60 "${CONTAINER_NAME}" >&2 || true
    tail -n 40 "${runtime_dir}"/logs/*.log >&2 2>/dev/null || true
    podman stop "${CONTAINER_NAME}" >/dev/null 2>&1 || true
    exit 70
  fi
  sleep 3
done
echo "First response after $((SECONDS - started)) s: ${url}"

podman exec "${CONTAINER_NAME}" /bin/sh -ceu '
  test "${ISLET_RUNTIME_MODE}" = production
  test ! -w /srv/islet-explorer/app/shiny_app/app.R
  test ! -w /srv/islet-explorer/app
  test ! -w /srv/islet-explorer/scripts
  test ! -w /srv/islet-explorer/data
  test ! -w /srv/islet-explorer/app/shiny_app/www/local_images
  test -w /tmp/islet-explorer
  test -w /var/log/shiny-server
  ! touch /srv/islet-explorer/probe 2>/dev/null
'
echo "Read-only mounts and writable runtime folders verified inside the container."

requested="$(podman inspect --format '{{.HostConfig.Memory}}' "${CONTAINER_NAME}")"
seen="$(podman exec "${CONTAINER_NAME}" /bin/sh -c 'cat /sys/fs/cgroup/memory.max 2>/dev/null || cat /sys/fs/cgroup/memory/memory.limit_in_bytes 2>/dev/null || echo unknown')"
if [[ "${requested}" != 0 && "${seen}" == "${requested}" ]]; then
  echo "Memory cap ENFORCED here: ${seen} bytes."
else
  echo "Memory cap NOT enforced on this machine (asked for ${memory}; podman recorded ${requested}; the container sees ${seen})."
  echo "The trial under the real 4 GiB cap can only be run on the VM."
fi
echo "Stop with: $(dirname -- "${BASH_SOURCE[0]}")/stop-local.sh"

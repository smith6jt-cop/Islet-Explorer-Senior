#!/usr/bin/env bash
# Stop the rehearsal container started by run-local.sh (it was started with --rm).
set -euo pipefail
CONTAINER_NAME="${CONTAINER_NAME:-islet-senior-rehearsal}"
[[ "${CONTAINER_NAME}" == islet-senior-rehearsal* ]] || { echo "ERROR: refusing to stop a container that is not a rehearsal: ${CONTAINER_NAME}" >&2; exit 64; }
if podman container exists "${CONTAINER_NAME}"; then
  podman stop "${CONTAINER_NAME}" >/dev/null
  echo "Stopped ${CONTAINER_NAME}."
else
  echo "No container named ${CONTAINER_NAME}."
fi

#!/usr/bin/env bash
# Run check-packages.R inside the registered image on an app bundle (no network, read-only).
#   check-packages.sh APP_BUNDLE_DIR [ALLOW_FILE] [IMAGE_REF]
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
bundle="$(cd -- "${1:?app bundle folder}" && pwd -P)"
allow="${2:-${here}/packages-allow.txt}"
image_ref="${3:-sha256:e14329ba52d81dc85f65e6fd13023a8bb0ac47cbfd9ee37c04ad8681ea4068c2}"
allow="$(cd -- "$(dirname -- "${allow}")" && pwd -P)/$(basename -- "${allow}")"
exec podman run --rm --pull=never --network none --read-only --cap-drop=ALL --security-opt=no-new-privileges \
  --tmpfs /tmp:rw,size=64m \
  --volume "${bundle}/app:/srv/islet-explorer/app:ro" \
  --volume "${here}/check-packages.R:/check/check-packages.R:ro" \
  --volume "${allow}:/check/allow.txt:ro" \
  --entrypoint Rscript "${image_ref}" --vanilla /check/check-packages.R /srv/islet-explorer/app /check/allow.txt

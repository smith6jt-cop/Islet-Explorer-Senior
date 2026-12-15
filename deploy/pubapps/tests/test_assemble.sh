#!/usr/bin/env bash
# assemble-app-source.sh against a small stand-in Senior repository and the real CODEX
# checkout (read only).  Usage: test_assemble.sh PUBAPPS_DIR WORK_DIR CODEX_REPO
set -uo pipefail
pubapps="$1"; work="$2"; codex="$3"
mkdir -p "${work}"; status=0
git_q() { git -c user.name=test -c user.email=test@localhost -c commit.gpgsign=false -c init.defaultBranch=main "$@"; }

senior="${work}/senior"; mkdir -p "${senior}/apps/islet/www/tissuumaps" "${senior}/apps/R/ieCore/R" "${senior}/deploy/pubapps"
echo 'shiny::shinyApp(shiny::fluidPage("stub"), function(input, output) {})' > "${senior}/apps/islet/app.R"
echo '// committed start-up script' > "${senior}/apps/islet/www/tissuumaps/startup.js"
echo 'ie_stub <- function() TRUE' > "${senior}/apps/R/ieCore/R/stub.R"
cp "${pubapps}/verify_release_data.R" "${senior}/deploy/pubapps/"
echo "not part of the app" > "${senior}/README.md"
git_q -C "${senior}" init -q && git_q -C "${senior}" add -A && GIT_AUTHOR_DATE=2026-11-16T00:00:00Z GIT_COMMITTER_DATE=2026-11-16T00:00:00Z git_q -C "${senior}" commit -q -m stub || exit 1
viewer="${work}/viewer"; mkdir -p "${viewer}/js"; echo '<html></html>' > "${viewer}/index.html"; echo '// vendor' > "${viewer}/js/vendor.js"

assemble() { bash "${pubapps}/assemble-app-source.sh" --senior-repo "${senior}" --senior-commit HEAD --codex-repo "${codex}" "$@"; }
codex_before="$(git -C "${codex}" status --porcelain | sha256sum)"

one="$(assemble --out "${work}/one" --viewer-page "${viewer}")" || { echo "assembly failed: ${one}"; exit 1; }
two="$(assemble --out "${work}/two" --viewer-page "${viewer}")" || exit 1
c1="$(sed -n 's/^ASSEMBLY_COMMIT=//p' <<< "${one}")"; c2="$(sed -n 's/^ASSEMBLY_COMMIT=//p' <<< "${two}")"
[[ "${c1}" =~ ^[0-9a-f]{40}$ && "${c1}" == "${c2}" ]] || { echo "commit not reproducible: ${c1} vs ${c2}"; status=1; }
grep -q '^RUNTIME_INPUTS_SHA256=6f1183acc45c571261aedcc124b4eaa82647cbbf764d4ac0cf7d4f1d4e1eab50$' <<< "${one}" || { echo "fingerprint not the registered one"; status=1; }
[[ -z "$(git -C "${work}/one" status --porcelain)" ]] || { echo "assembly repository is not clean"; status=1; }

# CODEX's tools byte for byte: the same Git tree objects as at ac2fb41.
[[ "$(git -C "${work}/one" rev-parse HEAD:deploy)" == "$(git -C "${codex}" rev-parse ac2fb41:deploy)" ]] || { echo "deploy/ differs from CODEX ac2fb41"; status=1; }
[[ "$(git -C "${work}/one" rev-parse HEAD:scripts/install_shiny_deps.R)" == "$(git -C "${codex}" rev-parse ac2fb41:scripts/install_shiny_deps.R)" ]] || { echo "install_shiny_deps.R differs"; status=1; }
[[ "$(git -C "${work}/one" rev-parse HEAD:app/shiny_app/app.R)" == "$(git -C "${senior}" rev-parse HEAD:apps/islet/app.R)" ]] || { echo "app.R differs"; status=1; }
[[ "$(git -C "${work}/one" rev-parse HEAD:app/R/ieCore)" == "$(git -C "${senior}" rev-parse HEAD:apps/R/ieCore)" ]] || { echo "ieCore differs"; status=1; }
cmp -s "${work}/one/scripts/verify_release_data.R" "${pubapps}/verify_release_data.R" || { echo "release checker differs"; status=1; }
for f in index.html js/vendor.js startup.js; do [[ -f "${work}/one/app/shiny_app/www/tissuumaps/${f}" ]] || { echo "viewer file missing: ${f}"; status=1; }; done
[[ ! -e "${work}/one/README.md" && ! -e "${work}/one/apps" ]] || { echo "something else of Senior's went in"; status=1; }
[[ "$(git -C "${work}/one" ls-tree --name-only HEAD | tr '\n' ' ')" == "app deploy scripts " ]] || { echo "unexpected top-level entries"; status=1; }

# The tools' own packaging accepts the repository.
project="${work}/project"; mkdir -p "${project}"
python3 "${work}/one/deploy/release-artifacts.py" package-app --project-root "${project}" --app app-test --revision "${c1}" --repo "${work}/one" >/dev/null || { echo "package-app refused the assembled repository"; status=1; }
[[ -f "${project}/apps/app-test/app/shiny_app/app.R" && -f "${project}/apps/app-test/scripts/verify_release_data.R" && -f "${project}/apps/app-test/app/R/ieCore/R/stub.R" ]] || { echo "bundle layout wrong"; status=1; }

# Gates.
assemble --out "${work}/three" --expected-fingerprint "$(printf '0%.0s' {1..64})" >/dev/null 2>&1; [[ $? -eq 65 ]] || { echo "a differing fingerprint did not stop the assembly"; status=1; }
assemble --out "${work}/one" >/dev/null 2>&1; [[ $? -eq 65 ]] || { echo "a non-empty --out was accepted"; status=1; }
echo '// replaced' > "${viewer}/startup.js"
assemble --out "${work}/four" --viewer-page "${viewer}" >/dev/null 2>&1; [[ $? -eq 65 ]] || { echo "a viewer page replacing a committed file was accepted"; status=1; }
[[ "$(git -C "${codex}" status --porcelain | sha256sum)" == "${codex_before}" ]] || { echo "the CODEX checkout changed"; status=1; }
chmod -R u+w "${project}" 2>/dev/null
exit "${status}"

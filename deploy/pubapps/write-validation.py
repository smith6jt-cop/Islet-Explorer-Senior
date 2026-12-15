#!/usr/bin/env python3
"""Write the validation record the CODEX release tools' `assemble` step requires.

The tools (deploy/release-artifacts.py at CODEX commit ac2fb41, `check_validation`) read:
app_manifest_sha256, image_ref, data_receipt_sha256, change_kind and
checks.{app_tests, smoke[, scientific]} == "pass". This script writes those, the sha256 of
every evidence file, and the three accommodations under which Senior uses the tools
unmodified, so they are in the receipt. It records checks that were run; it runs none, and
it refuses to write "pass" for a check without a result of "pass" and an evidence file.

  write-validation.py --candidate-env candidate.env --change-kind data \\
      --check app_tests=pass:app-tests.log --check smoke=pass:smoke.log \\
      --check scientific=pass:dataset-verify.log \\
      --source app/senior-source.json --data-manifest data/manifest.json --output validation.json

candidate.env is the output of `release-artifacts.py resolve-candidate`. For Senior,
`scientific` is the display dataset's own check (export_display_dataset.py verify and
verify_release_data.R), not a statement that any typing is accepted.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys

REQUIRED = {"app": ("app_tests", "smoke"), "science": ("app_tests", "smoke", "scientific"),
            "data": ("app_tests", "smoke", "scientific"), "runtime": ("app_tests", "smoke", "scientific")}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def fail(message):
    raise SystemExit(f"ERROR: {message}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--candidate-env", required=True, type=Path)
    parser.add_argument("--change-kind", required=True, choices=sorted(REQUIRED))
    parser.add_argument("--check", action="append", default=[], metavar="NAME=RESULT:EVIDENCE_FILE")
    parser.add_argument("--source", required=True, type=Path, help="app/senior-source.json of the app bundle")
    parser.add_argument("--data-manifest", required=True, type=Path, help="manifest.json of the data release")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    values = {}
    for line in args.candidate_env.read_text().splitlines():
        key, sep, value = line.partition("=")
        if not sep or key in values:
            fail(f"malformed or duplicate line in {args.candidate_env}")
        values[key] = value
    for key, pattern in (("APP_MANIFEST_SHA256", r"[0-9a-f]{64}"), ("DATA_RECEIPT_SHA256", r"[0-9a-f]{64}"),
                         ("IMAGE_REF", r"(sha256:[0-9a-f]{64}|[A-Za-z0-9._:/-]+@sha256:[0-9a-f]{64})")):
        if not re.fullmatch(pattern, values.get(key, "")):
            fail(f"{key} missing or malformed in {args.candidate_env}")

    checks, evidence = {}, {}
    for item in args.check:
        match = re.fullmatch(r"([a-z_]+)=([a-z]+):(.+)", item)
        if not match:
            fail(f"--check must be NAME=RESULT:EVIDENCE_FILE, got {item}")
        name, result, path = match.group(1), match.group(2), Path(match.group(3))
        if name in checks:
            fail(f"check given twice: {name}")
        if not path.is_file():
            fail(f"evidence file for {name} not found: {path}")
        checks[name] = result
        evidence[str(path)] = sha256(path)
    for name in REQUIRED[args.change_kind]:
        if checks.get(name) != "pass":
            fail(f"a {args.change_kind} release needs a passing {name} check with its evidence file")
    not_passed = sorted(name for name, result in checks.items() if result != "pass")
    if not_passed:
        fail("checks that did not pass: " + ", ".join(not_passed))

    source = json.loads(args.source.read_text())
    manifest = json.loads(args.data_manifest.read_text())
    display = manifest.get("display", {})
    probes = sorted(name for name, entry in display.get("files", {}).items()
                    if re.search(r"[.]ome[.]tiff?$", name, re.I) and "synthetic" in str(entry.get("role", "")))
    if manifest.get("schema_version") != 1 or display.get("schema") != "senior.display/1":
        fail("the data manifest is not a schema-1 envelope around senior.display/1")
    if not probes:
        fail("the data manifest declares no synthetic range-request test file")
    for key in ("senior_commit", "codex_tools_commit", "viewer_page_sha256"):
        if not isinstance(source.get(key), str) or not source[key]:
            fail(f"{args.source} lacks {key}")

    record = {
        "app_manifest_sha256": values["APP_MANIFEST_SHA256"],
        "image_ref": values["IMAGE_REF"],
        "data_receipt_sha256": values["DATA_RECEIPT_SHA256"],
        "change_kind": args.change_kind,
        "checks": checks,
        "evidence": evidence,
        "senior": {
            "app_commit": source["senior_commit"],
            "codex_tools_commit": source["codex_tools_commit"],
            "viewer_page_sha256": source["viewer_page_sha256"],
            "packaging_commit": values.get("APP_COMMIT", ""),
            "dataset_id": display.get("dataset_id", ""),
            "data_manifest_sha256": sha256(args.data_manifest),
            "releases": {key: {"release_id": entry.get("release_id"), "status": entry.get("status")}
                         for key, entry in sorted(display.get("releases", {}).items())},
        },
        "accommodations": [
            {"id": "schema-1-envelope",
             "statement": "The data manifest carries schema id 1, the id the CODEX tools accept, as an envelope. "
                          "Senior's own schema is display.schema = senior.display/1; the data are not CODEX schema-1 data."},
            {"id": "synthetic-range-test-image",
             "statement": "The CODEX tools require at least one OME-TIFF in a data release. This release holds "
                          "synthetic file(s) declared as range-request test files, not tissue: " + ", ".join(probes) + "."},
            {"id": "throw-away-packaging-repository",
             "statement": "The app bundle was packaged from a throw-away repository holding CODEX's deploy/ and "
                          "scripts/install_shiny_deps.R exactly as committed, Senior's committed app, Senior's release "
                          "checker and the rendered viewer page. app.json's git_commit is that repository's commit; "
                          "the Senior commit is senior.app_commit here and in app/senior-source.json."},
        ],
    }
    if args.output.exists():
        fail(f"refusing to overwrite {args.output}")
    args.output.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    print(args.output)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as exc:
        sys.exit(f"ERROR: {exc}")

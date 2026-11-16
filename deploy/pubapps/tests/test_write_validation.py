#!/usr/bin/env python3
"""write-validation.py: the record passes the CODEX tools' own check_validation when the
CODEX checkout is present; refusals are refusals.  Usage: test_write_validation.py PUBAPPS WORK"""
import json, pathlib, runpy, subprocess, sys

pubapps, work = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
work.mkdir(parents=True, exist_ok=True)
script = pubapps / "write-validation.py"
resolved = {"APP_MANIFEST_SHA256": "a" * 64, "IMAGE_REF": "sha256:" + "b" * 64, "DATA_RECEIPT_SHA256": "c" * 64, "APP_COMMIT": "d" * 40}
(work / "candidate.env").write_text("".join(f"{k}={v}\n" for k, v in resolved.items()))
(work / "source.json").write_text(json.dumps({"senior_commit": "e" * 40, "codex_tools_commit": "f" * 40, "viewer_page_sha256": "none"}))
manifest = {"schema_version": 1, "display": {"schema": "senior.display/1", "dataset_id": "stub",
            "releases": {"phenocycler": {"release_id": "r", "status": "provisional"}},
            "files": {"images/range-probe.ome.tiff": {"sha256": "0" * 64, "role": "range-request test file, synthetic"}}}}
(work / "manifest.json").write_text(json.dumps(manifest))
for name in ("tests.log", "smoke.log", "science.log"):
    (work / name).write_text(name)


def run(output, kind, *checks, manifest_name="manifest.json"):
    command = [sys.executable, str(script), "--candidate-env", str(work / "candidate.env"), "--change-kind", kind,
               "--source", str(work / "source.json"), "--data-manifest", str(work / manifest_name), "--output", str(work / output)]
    for check in checks:
        command += ["--check", check]
    return subprocess.run(command, capture_output=True, text=True)


t, s, c = (f"{n}=pass:{work / f}" for n, f in (("app_tests", "tests.log"), ("smoke", "smoke.log"), ("scientific", "science.log")))
assert run("data.json", "data", t, s, c).returncode == 0
record = json.loads((work / "data.json").read_text())
assert [a["id"] for a in record["accommodations"]] == ["schema-1-envelope", "synthetic-range-test-image", "throw-away-packaging-repository"]
assert "images/range-probe.ome.tiff" in record["accommodations"][1]["statement"]
assert record["senior"]["app_commit"] == "e" * 40 and record["senior"]["releases"]["phenocycler"]["status"] == "provisional"
assert len(record["evidence"]) == 3 and record["checks"] == {"app_tests": "pass", "smoke": "pass", "scientific": "pass"}
assert run("app.json", "app", t, s).returncode == 0

assert run("data.json", "data", t, s, c).returncode != 0, "overwrote a record"
assert run("x1.json", "data", t, s).returncode != 0, "data release without the scientific check"
assert run("x2.json", "app", t, s.replace("=pass:", "=fail:")).returncode != 0, "a failed check was written"
assert run("x3.json", "app", t, f"smoke=pass:{work / 'absent.log'}").returncode != 0, "evidence file absent"
manifest["display"]["files"] = {}
(work / "no-probe.json").write_text(json.dumps(manifest))
assert run("x4.json", "app", t, s, manifest_name="no-probe.json").returncode != 0, "no synthetic test file declared"
assert not any((work / f"x{i}.json").exists() for i in range(1, 5))

tools = pathlib.Path("/data/panc_CODEX/Islet-Explorer")
shown = subprocess.run(["git", "-C", str(tools), "show", "ac2fb41:deploy/release-artifacts.py"], capture_output=True, text=True)
if shown.returncode == 0:
    (work / "release_artifacts.py").write_text(shown.stdout)
    module = runpy.run_path(str(work / "release_artifacts.py"))
    module["check_validation"](module["load_json"](work / "data.json"), resolved, "data")
    module["check_validation"](module["load_json"](work / "app.json"), resolved, "app")
    print("accepted by CODEX check_validation at ac2fb41")
else:
    print("CODEX checkout absent: check_validation not exercised")

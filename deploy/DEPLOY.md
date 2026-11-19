# Deploying the Senior app: the one runbook

The Senior app (`apps/islet`) runs on the workstation. Its deployment target is the dev address
`https://devislet-explorer.rc.ufl.edu/islet-explorer/` on the UF Research Computing PubApps VM
under ticket 83810. The CODEX app holds the production address, `islet-explorer.rc.ufl.edu`.

Plan of record: `docs/PLAN_2026-11-14_SENIOR_ON_DEVISLET.txt`. Dataset layout:
`docs/DISPLAY_DATASET.md`. Everything this runbook runs is under `deploy/pubapps/`; the
release tools themselves are CODEX's, used unmodified as at CODEX commit `ac2fb41`.

**State, 2026-11-16:** nothing has been transferred and nothing on the VM has been changed.
The workstation rehearsal runs end to end. Every VM step below waits for its gate.
**2026-11-17:** the viewer trial -- the images of one donor, as tiles in the image store,
shown by the bundled TissUUmaps page -- passed the workstation rehearsal and the browser
check. No viewer file or tile has been transferred.
**2026-11-18:** the per-cell tables and the cards that read them (Spatial, Neighborhoods,
UMAP, Multi-Feature Heatmap) passed the workstation rehearsal at `f6c292b` on dataset
`senior-display-20261118-f6c292ba`: 0.77 GB of per-cell tables, one file per donor. In the
container, with the largest donor (2,334,447 cells) in the Tissue Scatter Plot and three
browser sessions that each opened every tab, the app's R process peaked at 0.52 GiB
resident and every process in the container together held 0.73 GiB. The workstation cannot
enforce the cap; the trial under the real 4 GiB cap is still a VM step. Nothing has been
transferred.
The images of three donors (18.2 GB of tiles: 6.44, 5.21 and 6.55 GB) and the per-cell
tables together, dataset `senior-display-20261118-f9ef63fc`, passed the workstation
rehearsal at `f9ef63f`: packaging and sealing took 77 s, and both browser checks passed
through the stand-in (`check-viewer.mjs` on each of the three images, `check-senior.mjs`
on every tab with the sign-in). The VM's data disk had 27 GB free at the inspection of
2026-11-16; measure it again before any transfer.
The two Spatial clusters summary cards passed the workstation rehearsal at `28bf54a` on
dataset `senior-display-20261118-40b43475`: the dataset above plus two evaluations, each an
entry of its own in the manifest (`docs/DISPLAY_DATASET.md`, "Evaluations") with one small
table. The 42 earlier tables and the three tile sets are byte for byte those of
`senior-display-20261118-f9ef63fc`. The container-input fingerprint equalled the registered
one; the release checker in the container counted 44 tables and 4 entries; the package
check, the stand-in's 23 answers, the deployment verification, `tab_smoke.R --url` (22
cards), `check-viewer.mjs` (three images) and `check-senior.mjs --expect-sign-in` passed.
A first run at `40b4347` passed the same checks and its screenshots showed marks drawn in
two colours; that was fixed before the run recorded here. Nothing has been transferred.

## November 19 workstation handoff

The local MultiPlex5000 app is on `senior/devislet-display`. The tested app commit is
`ced2c673ac0368044b76e52396edab047a217b01` and its assembly commit is
`a3e664ddb4fc5adc7beeb8fc681133744bf3da08`. It uses dataset
`senior-display-20261118-40b43475` (manifest SHA-256
`7fb48e8e5e5e1d50dd7d67c177b6c18cc434cb3d649240a83d7b100e021d61ae`).
The November 18 viewer page, CODEX tools, and registered image pins are recorded in
the [app README](../apps/islet/README.md#reproduce-the-november-18-baseline).

The retained [handoff evidence](/data/io60-display/takeover-20261119-local/README.md)
includes the final browser reports, screenshots, CSV, input hashes, and command scripts.
To launch the tested image on the workstation, run the following from this worktree's root.
Open `http://127.0.0.1:3845/islet-explorer/` after the health check. When finished,
run `deploy/pubapps/rehearsal/stop-local.sh`.

```bash
ev=/data/io60-display/takeover-20261119-local
deploy/pubapps/rehearsal/run-local.sh \
    --app-bundle "$ev/project/apps/senior-app-browser-compat" \
    --data "$ev/project/releases/senior-data-rehearsal/data" \
    --runtime-dir "$ev/manual-preview"
```

To check the corrected profile, open **Neighborhoods** and choose donor **112** on
**Cell distribution around islets**. On **Distance-to-islet profile**, choose
**Where each class lies**, **Detail**, **Cells**, and select only **Regulatory T cell**
under **Include classes**. The line stays at zero across the 17 bins from 65 to
150 µm, with one cell in each bordering bin. The CSV contains all classes. Filter its
`class` column to `T-regulatory` to compare the same 60 bin counts. Missing measurements
and proportions with zero denominators are recorded as `NA`.

For a complete repeat from fresh scratch, use this worktree at the tested revision
or its documentation-only handoff commit. These workstation commands verify the
original data, test the code, assemble the app in the pinned image, run the signed-in
browser checks, and stop the local services.

```bash
ev=/data/io60-display/takeover-20261119-local
scratch=$(mktemp -d /data/io60-display/repeat-local.XXXXXX)
bash "$ev/verify-inputs.sh" "$scratch"
bash "$ev/test-app.sh" "$scratch"
bash "$ev/rehearse.sh" "$scratch" ced2c673ac0368044b76e52396edab047a217b01
```

Chrome 158 requires a document-level opt-in for the registered Shiny Server's
SockJS unload handler. The app sets `Permissions-Policy: unload=(self)` on its root
HTML response in that runtime and preserves any existing permission policy. Retire
the compatibility hook when the registered client stops using `unload`.
[Chrome guidance](https://developer.chrome.com/docs/web-platform/deprecating-unload#permissions_policy)

## Words

- **Container image** — the scanned package of R and its libraries, registered for CODEX:
  `sha256:e14329ba52d8…68c2`. Senior uses the same one; no image is built.
- **App bundle** — the app's code as one sealed folder. **Data release** — the display
  dataset as one sealed folder. **Descriptor** — the file binding one app bundle, one data
  release and the image, with its validation record.
- **Unit** — the service file that starts the container. Senior's is `islet-senior-dev`.
- **Image links** — the three links in the dev web folder
  (`local_images`, `images`, `img_data`) that UFRC's web server answers itself.

## What is never done

- Nothing goes to the VM before the PI / data-owner confirmation and UFRC's answer on the
  ticket note (`pubapps/TICKET_83810_NOTE_DRAFT.md`; sending it is the maintainer's).
- No change on the VM without the maintainer's go for that change. `dev-slot.sh` refuses to
  change anything unless `SENIOR_DEV_SLOT_GO=1` is set.
- Production's unit, state files, web folder, image links and sign-in file are not touched.
  `dev-slot.sh` refuses any path or unit that is production's.
- No second container, process, port, proxy route or sign-in change. No live TissUUmaps
  server on the VM. No new container image.
- Only image files go in the image folder. No data file is linked into a web folder.
- The CODEX repository is never edited; its tools are copied out of it, not changed.
- Sign-in files are never read into a chat, a log or a repository.
- At least 7 GiB stays free on the VM's data disk after any transfer. The dev memory cap
  stays 4 GiB: if the app exceeds it, the app is reduced, the cap is not raised.
- Nothing is activated on September data or from an uncommitted app.

## Tests

```bash
bash deploy/pubapps/tests/run.sh
```

Stubbed service manager and container tool, a stub VM tree; no other host is contacted.

## Workstation rehearsal

Everything here stays on the workstation, in scratch folders outside the repository.

```bash
P=deploy/pubapps
SCRATCH=<an empty scratch folder>
DATA=/data/io60-display/datasets/<dataset id>/data        # written by the exporter
SCAN=/data/panc_CODEX/Islet-Explorer/tmp/split-pubapps-20261105/runtimes/runtime-v2/attestations

# 0. Only for a dataset with viewer images: render the viewer page from the pinned
#    TissUUmaps fork (never committed; about 27 MB, 1,560 files) and hold it to its policy.
python scripts/senior/export_tissuumaps_static.py page --out $SCRATCH/viewer-page

# 1. The throw-away packaging repository. Stops unless the container-input fingerprint
#    equals the registered one (6f1183ac…).
$P/assemble-app-source.sh --out $SCRATCH/source --senior-commit <committed app revision> \
    [--viewer-page $SCRATCH/viewer-page]

# 2. CODEX's tools, unmodified: app bundle, sealed data release, registered image.
$P/rehearsal/package-local.sh --project $SCRATCH/project --source-repo $SCRATCH/source \
    --revision <ASSEMBLY_COMMIT printed above> --data $DATA --scan-dir $SCAN

# 3. Every package call resolves in the image (features that are off: packages-allow.txt).
$P/rehearsal/check-packages.sh $SCRATCH/project/apps/senior-app-rehearsal

# 4. The app in the exact image, with the mounts and flags of CODEX's run.sh; then the
#    stand-in for UFRC's web server; then stop both.
$P/rehearsal/run-local.sh --app-bundle $SCRATCH/project/apps/senior-app-rehearsal \
    --data $SCRATCH/project/releases/senior-data-rehearsal/data --runtime-dir $SCRATCH/runtime
$P/rehearsal/run-standin.sh start --scratch $SCRATCH/standin \
    --data $SCRATCH/project/releases/senior-data-rehearsal/data
$P/rehearsal/run-standin.sh check --scratch $SCRATCH/standin
$SCRATCH/source/deploy/verify-deployment.sh --url http://127.0.0.1:3845/islet-explorer/ \
    --container islet-senior-rehearsal --range-path local_images/range-probe.ome.tiff
#    app tests run against http://127.0.0.1:3845/islet-explorer/ here; the viewer check
#    goes through the stand-in, as a browser on the site would:
node $P/browser/check-viewer.mjs --url http://127.0.0.1:8845/islet-explorer/ \
    --password-file $SCRATCH/standin/password --manifest $DATA/manifest.json --out $SCRATCH/viewer-check
#    every tab as a signed-in visitor: 401 without the sign-in, no data file by address,
#    every card drawn or carrying a named note, release labels equal to the manifest:
node $P/browser/check-senior.mjs --url http://127.0.0.1:8845/islet-explorer/ --expect-sign-in \
    --password-file $SCRATCH/standin/password --manifest $DATA/manifest.json --out $SCRATCH/senior-check
$P/rehearsal/run-standin.sh stop --scratch $SCRATCH/standin
$P/rehearsal/stop-local.sh
```

With viewer images the data folder is several GB per donor: keep `$SCRATCH` on `/data`
(`package-local.sh` copies the dataset, and the tools hash every tile when they seal it).

The workstation cannot enforce the memory cap (rootless podman on cgroups v1 ignores it;
`run-local.sh` prints this). The trial under the real 4 GiB cap is a VM step.

## Gates — only the maintainer opens these

| Gate | Blocks |
|---|---|
| PI / data-owner confirmation of the IO60 display list in writing, and UFRC's answer to the ticket note | every transfer |
| The read-only inspection: `deploy/pubapps/vm-inspect.sh` run on the VM, output kept | everything on the VM |
| A go before each VM change: creating Senior's folder, the probe link, the trial run, taking the address, each activation | that change |
| The maintainer's view of the rehearsal screenshots | the first switch |
| Allocation `RC83797` after 2026-11-30 | taking the address; staying on the site |
| The notice relayed to the CODEX session (`pubapps/NOTICE_TO_CODEX_SESSION.md`) | taking the address |
| A sign-in file for public checks (kept by the maintainer, mode 600) | public checks |

## First switch

On the VM as the service account. `S=/pubapps/maigan/islet-senior`,
`C=/pubapps/maigan/islet-explorer`. Names in capitals are the ids chosen at packaging.
The paths, unit names and the private address `10.13.41.21` are CODEX's documented ones;
the inspection confirms them first.

1. **Inspect.** `vm-inspect.sh` (changes nothing). Check free space against the 7 GiB rule
   and that the dev unit, its state files and the three image links are as documented.
2. **Package** on the workstation (the rehearsal's assembly and packaging, with release ids). This gives
   `apps/APP`, `runtimes/RUNTIME` and `releases/DATA_SOURCE/data`.
3. **Transfer** (go): create `$S`; copy `apps/APP`, `runtimes/RUNTIME`,
   `releases/DATA_SOURCE/data`; copy the throw-away repository's `deploy/` to
   `$S/tooling/releases/ASSEMBLY_COMMIT/deploy` (`T` below) and `deploy/pubapps` to
   `$S/tooling/senior/SENIOR_COMMIT/pubapps` (`P` below). Measure free space again.
4. **Seal and register the data** (full hash pass, once):
   `python3 $T/release-artifacts.py seal-data --project-root $S --source-release DATA_SOURCE --data-schema 1 --expected-images N`,
   then `register-data --project-root $S --data DATASET --source-release DATA_SOURCE`.
5. **Probe link** (go): `SENIOR_DEV_SLOT_GO=1 $P/dev-slot.sh probe`; request
   `/senior-probe/probe.txt` on the dev address with the dev sign-in; then
   `SENIOR_DEV_SLOT_GO=1 $P/dev-slot.sh probe --remove`. If the web server does not follow
   the link, stop: Senior's data release then goes under `$C/releases/senior-<name>` and
   this runbook's `SENIOR_IMAGES_DIR` changes with it.
6. **Trial run under the real cap** (go). CODEX's dev stays the holder; it is stopped only
   for the trial and started again whatever happens:
   ```bash
   systemctl --user stop islet-explorer-dev.service
   trap 'podman stop islet-senior-trial; systemctl --user start islet-explorer-dev.service' EXIT
   PROJECT_ROOT=$S APP_BUNDLE=APP DATA_RELEASE=DATASET RUNTIME=RUNTIME \
     CONTAINER_NAME=islet-senior-trial PORT=3839 MEMORY=4g $T/run.sh > $EVIDENCE/smoke.log 2>&1
   ```
   Pass: first response within 120 s; memory at most 3.2 GiB after three sessions; no
   out-of-memory event. A failure ends here with CODEX's dev running again.
7. **Descriptor.** `resolve-candidate > $EVIDENCE/candidate.env`; then
   `$P/write-validation.py --candidate-env … --change-kind data --check app_tests=pass:… --check smoke=pass:… --check scientific=pass:… --source $S/apps/APP/app/senior-source.json --data-manifest $S/releases/DATA_SOURCE/data/manifest.json --output $EVIDENCE/validation.json`;
   then the tools' `assemble --release RELEASE … --change-kind data --validation …` and
   `verify --release-dir $S/releases/RELEASE`.
8. **Take the address and activate** (go). One command; if any step fails, the address goes
   back to CODEX at once:
   ```bash
   SENIOR_IMAGES_DIR=$S/releases/DATA_SOURCE/data/images SENIOR_DEV_SLOT_GO=1 \
   $P/dev-slot.sh take -- $T/activate-release.sh --project-root $S --release RELEASE \
     --instance islet-senior-dev --port 3839 --memory 4g --publish-address 10.13.41.21
   ```
9. **Check.** `$T/verify-deployment.sh --url http://10.13.41.21:3839/islet-explorer/ --container islet-senior-dev --publish-address 10.13.41.21 --range-path local_images/range-probe.ome.tiff`;
   the public address with and without sign-in
   (`node $P/browser/check-senior.mjs --url https://devislet-explorer.rc.ufl.edu/islet-explorer/ --expect-sign-in --password-file <the maintainer's sign-in file> --user <its user> --manifest <data>/manifest.json --out <folder>`,
   and `check-viewer.mjs` the same way where the dataset holds images); `vm-inspect.sh` again:
   production's unit hash, state, links and container unchanged.
10. **Hand back and take again once, timed.** `time SENIOR_DEV_SLOT_GO=1 $P/dev-slot.sh give`,
    check CODEX's dev, then `dev-slot.sh take` again (no command after it: Senior's unit
    now exists).

Order differs from the plan's sentence in one place: the trial run comes before taking the
address, not after, because the descriptor needs the trial's evidence before activation,
and the address stays CODEX's until the trial has passed.

## Updates

Senior holds the address; each is a new id, never an edit of a published folder.

- **App only.** Assemble and package a new `APP`; transfer `apps/APP`; smoke; validation with
  `--change-kind app`; `assemble … --base-release PREVIOUS_RELEASE`; then (go)
  `$T/activate-release.sh --project-root $S --release RELEASE --instance islet-senior-dev --port 3839 --memory 4g --publish-address 10.13.41.21`.
  A failed activation restores Senior's previous unit by itself.
- **Data.** New `DATA_SOURCE`: transfer, `seal-data`, `register-data`; `--change-kind data`.
  Activate with `--docroot $C/dev/html` added, so the three image links follow the new data
  release (and go back if activation fails). The snapshot still holds CODEX's own targets.
  A later data release may reuse the previous one's image files through hard links.
- **Back one release.** `$T/rollback-release.sh --project-root $S --instance islet-senior-dev`.

## Hand-back

At any time, one command; Senior's files stay in its folder:

```bash
SENIOR_DEV_SLOT_GO=1 $P/dev-slot.sh give      # then: $P/dev-slot.sh status
```

It stops Senior's unit and parks its unit file in Senior's state folder (two unit files may
not publish the dev port), restores CODEX's dev unit file, the three image links and the
landing page from the snapshot, starts CODEX's dev unit and checks each against the
snapshot. If a check fails it says which, keeps the snapshot, and can be run again.

## The workstation's own viewer server

The workstation keeps a live TissUUmaps server for local work
(`deploy/islet-tissuumaps-workstation.service`, `deploy/tissuumaps.cfg`, and the local
web-server notes in `deploy/local/`). It is not part of any deployment, and production code
cannot start one.

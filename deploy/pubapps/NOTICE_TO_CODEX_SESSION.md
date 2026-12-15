# Notice to the CODEX Islet Explorer session

From the Senior session, 2026-11-16. The maintainer relays this; nothing below has been done
on the VM. Plan of record: `docs/PLAN_2026-11-14_SENIOR_ON_DEVISLET.txt` in the Senior
repository (approved 2026-11-16).

## What this is about

The maintainer asked for the Senior app (the IO60 PhenoCycler/Xenium app) on the dev address
`devislet-explorer.rc.ufl.edu`. Production stays on the CODEX app and is not touched. While
Senior holds the dev address, CODEX cannot stage there; CODEX gets it back with one command.

## What Senior reads from CODEX (read only; the CODEX repository is never edited)

- The release tools **as at commit `ac2fb41`**: `deploy/` and `scripts/install_shiny_deps.R`,
  copied unmodified (`git archive`) into a throw-away packaging repository. The tools are
  run, not changed: `release-artifacts.py`, `runtime-inputs.py`, `release-layout.sh`,
  `activate-release.sh`, `rollback-release.sh`, `run.sh`, `verify-deployment.sh`,
  `verify-reviewer-access.py`.
  CODEX `HEAD` was `b0f1381` on 2026-11-16. Between `ac2fb41` and it, `deploy/README.md`,
  four `deploy/browser/*.mjs` checks and `deploy/tests/check-raster-fonts.R` changed.
  `check-raster-fonts.R` is copied into the image, so **CODEX's container-input fingerprint
  at `b0f1381` is `08f03508…2d3798`, not the registered `6f1183ac…`** (see "Two measurements").
  Senior stays on `ac2fb41`.
- The registered runtime image `sha256:e14329ba52d81dc85f65e6fd13023a8bb0ac47cbfd9ee37c04ad8681ea4068c2`
  (runtime artifact `split-runtime-20261105-v2`, build commit `663cc2a`) and its 2026-11-05
  scan record. Senior registers the same image in its own folder from that record. No new
  image is built or loaded; the image store grows by 0 bytes.
- The container-input fingerprint
  `6f1183acc45c571261aedcc124b4eaa82647cbbf764d4ac0cf7d4f1d4e1eab50`
  (`docs/evidence/split_release_20261105.json`, `runtime.runtime_inputs_sha256`; also the
  image's label). Senior's assembly script stops unless the tools compute the same value.
- At `20baef5`: card helper code and the hardened Avivator copy, copied into Senior with
  their tests (the Senior app's concern; listed in the plan).

Three accommodations let the tools run unmodified; each is written into Senior's validation
record: (1) Senior's data manifest carries `schema_version: 1` as an envelope around its own
schema `senior.display/1`; (2) the data release holds one small synthetic OME-TIFF declared as
a range-request test file, because the tools require one; (3) the app is packaged from the
throw-away repository, so `app.json`'s commit is that repository's and the Senior commit is
recorded beside it.

## Where Senior lives on the VM

Its own project folder `/pubapps/maigan/islet-senior` (apps, datasets, runtimes, releases,
runtime, state files), its own unit `islet-senior-dev` on the dev port, its own state files.
Nothing of Senior's is written under `/pubapps/maigan/islet-explorer` except the three
changes below. (If UFRC's web server does not follow a link into Senior's folder, Senior's
data releases go under `/pubapps/maigan/islet-explorer/releases/senior-<name>` instead; a
temporary probe link `dev/html/senior-probe` tests this first and is removed.)

## The three changes Senior makes in CODEX's dev area while it holds the address

1. **The dev unit file is renamed, bytes unchanged**:
   `~/.config/containers/systemd/islet-explorer-dev.container` becomes
   `islet-explorer-dev.container.held-by-senior`, so the service manager no longer sees it
   (the dev port can be published by one unit only). `islet-explorer-dev.service` is stopped
   first.
2. **The three image links in CODEX's dev web folder are re-pointed**:
   `dev/html/islet-explorer/{local_images,images,img_data}` point to Senior's image folder.
3. **The dev landing page is replaced**: `dev/html/index.html`.

All three are snapshotted into `/pubapps/maigan/islet-senior/runtime/dev-slot/snapshot`
before anything changes. Not touched: production's unit, state, web folder and links; both
sign-in files; CODEX's releases, apps, datasets, runtimes, tooling and deployment state
files (`runtime/deployments/islet-explorer-dev.*.state` stay as they are, so
`rollback-release.sh --instance islet-explorer-dev` still knows its previous release).

## The one restore command

On the VM, as the service account, from Senior's deploy folder:

```bash
SENIOR_DEV_SLOT_GO=1 deploy/pubapps/dev-slot.sh give
```

It stops Senior's unit and moves Senior's own unit file out of the unit folder (so no second
unit file publishes the dev port), restores the unit file, the three links and the landing page from the
snapshot, starts `islet-explorer-dev.service` if it was running when the address was taken,
and checks each against the snapshot (files byte for byte, links by target). If any step of
taking the address fails, the same restore runs at once without asking.
`deploy/pubapps/dev-slot.sh status` is read-only and says who holds the address.

While Senior holds the address, do not run `activate-release.sh --instance islet-explorer-dev`
or `rollback-release.sh --instance islet-explorer-dev`: both would write a new
`islet-explorer-dev.container` beside the held one and re-point the links. Ask for the
address back first.

## Read from the VM, 2026-11-16 22:22 UTC (read-only inspection; nothing was changed)

- Both CODEX units were active and healthy on release `split-macrophage-gal3-20261116-9591704a`
  (dev activated 17:00:30Z, production 17:03:00Z), both on the registered image.
- **The dev container was using 4,082,352,128 bytes of its 4,294,967,296-byte cap (95 %)**
  five hours after activation (`systemctl --user show islet-explorer-dev.service -p
  MemoryCurrent`). Production was at 3,358,576,640 of 9,663,676,416. The VM runs cgroups v2
  with the memory controller, so the cap is enforced; see the DuckDB measurement below.
- Free space: 27 GiB of 932 on the data disk, 2.0 GiB of 40 on the local disk; five app images
  are stored (24.5 GB, 19.9 GB reclaimable).
- The dev unit file is `/pubapps/maigan/.config/containers/systemd/islet-explorer-dev.container`
  (sha256 `d36b7dd2…e711`), publishing `10.13.41.21:3839`; the three dev image links point to
  `releases/pubapps-2026-11-dev-duckdb-v1/data/images`; `dev/html/index.html` is a regular file.
  These are the three things Senior would snapshot and restore.
- No Senior folder, unit or state file exists on the VM.

## Two measurements to pass on

**1. CODEX passes its DuckDB limits in a form that leaves 64 threads and 402.5 GiB**
(measured on the workstation, duckdb 1.5.2; reproduced 2026-11-16 in the registered image
and with the workstation's R 4.5.1).

`app/shiny_app/R/01_runtime_data_backend.R` (`islet_duckdb_connection`, at `ac2fb41`) passes
`threads`, `memory_limit`, `temp_directory` and `preserve_insertion_order` as `config =` to
`DBI::dbConnect(duckdb::duckdb(), ...)`. In that position duckdb 1.5.2 does not apply them.
What was run (the same script in both places):

```r
q <- "SELECT current_setting('threads') AS threads, current_setting('memory_limit') AS memory_limit"
con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:", bigint = "numeric",
  config = list(threads = "2", memory_limit = "1GB", temp_directory = tempdir(),
                preserve_insertion_order = "false"))        # CODEX's form
DBI::dbGetQuery(con, q)
con <- DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", config = list(threads = "2", memory_limit = "1GB")))
DBI::dbGetQuery(con, q)
con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
DBI::dbExecute(con, "SET threads = 2"); DBI::dbExecute(con, "SET memory_limit = '1GB'")
DBI::dbGetQuery(con, q)
```

```bash
podman run --rm --pull=never --network none --read-only --tmpfs /tmp:rw,size=256m \
  --entrypoint Rscript -v <script>:/duck.R:ro \
  sha256:e14329ba52d81dc85f65e6fd13023a8bb0ac47cbfd9ee37c04ad8681ea4068c2 --vanilla /duck.R
/opt/R/4.5.1/bin/Rscript --vanilla <script>
```

Both printed the same (workstation: 64 CPUs, 503 GiB):

| form | `threads` | `memory_limit` |
|---|---|---|
| `config =` on `dbConnect()` (CODEX's form) | 64 | 402.5 GiB |
| `config =` on `duckdb::duckdb()` | 2 | 953.6 MiB |
| `SET` statements after connecting | 2 | 953.6 MiB |

64 and 402.5 GiB are DuckDB's defaults for this machine (every CPU; 80 % of memory), so the
limits are not in effect. Not measured on the VM: there the same defaults would be its CPU
count and 80 % of its memory, which is above the dev instance's 4 GiB cap. Whether the other
two settings (`temp_directory`, `preserve_insertion_order`) are also dropped was not measured.
Senior sets its limits with `SET` statements.

**2. CODEX's tools at `HEAD` give a different container-input fingerprint.**
`python3 deploy/runtime-inputs.py /data/panc_CODEX/Islet-Explorer ac2fb41` prints the
registered `6f1183acc45c571261aedcc124b4eaa82647cbbf764d4ac0cf7d4f1d4e1eab50`; with `b0f1381`
it prints `08f03508b5e36b34672db184d05df55933c7c84e9a17827661159cc78b2d3798`, because
`deploy/tests/check-raster-fonts.R` (a `COPY` source in `deploy/Containerfile`) changed in
commit `d191459`. `resolve-candidate` refuses an app bundle whose fingerprint differs from
its runtime's ("App runtime inputs differ"), so a bundle packaged from `d191459` or later
needs a runtime registered with the new value. Whether CODEX has one was not looked at; this
is CODEX's to decide. Senior is unaffected while it pins `ac2fb41`.

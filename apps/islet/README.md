# MultiPlex5000 Shiny app

MultiPlex5000 reads one display dataset. Its manifest supplies the typing releases, exploratory evaluations, table hashes, viewer tile sets, and display domain. The November 18 IO60 dataset exposes 22 cards across Cohort, Plot, Trajectory, Spatial, Neighborhoods, Xenium, and Viewer. Both typing releases carry provisional status. The two spatial-cluster summaries each cite their own exploratory evaluation. [Display dataset contract](../../docs/DISPLAY_DATASET.md)

## Start on the workstation

Open a shell on the workstation and run the following commands. The app lives on the `senior/devislet-display` branch in its own worktree. Point `ISLET_DATA_ROOT` at the folder containing `manifest.json`.

```bash
cd /home/smith6jt/IO60panc2nd/Islet-Explorer-Senior.worktrees/devislet-display/apps/islet
export ISLET_DATA_ROOT=/data/io60-display/datasets/senior-display-20261118-40b43475/data
/opt/R/4.5.1/bin/Rscript -e 'shiny::runApp(".", host = "127.0.0.1", port = 7777)'
```

Open `http://127.0.0.1:7777/`. Stop with Ctrl-C. This starts the analysis cards directly from source. The Viewer needs the rendered TissUUmaps page and image mounts supplied by the packaged workstation rehearsal. September-era tabs are archived under `legacy/`. [Workstation rehearsal](../../deploy/DEPLOY.md#workstation-rehearsal) · [Legacy tab inventory](legacy/README.md)

## Check the app and its data

From a fresh workstation shell, run the app, export, and stub deployment tests. The Python interpreter lives in the sibling checkout. The Makefile puts this worktree’s MultiPlex5000 sources first for the exporter tests.

```bash
cd /home/smith6jt/IO60panc2nd/Islet-Explorer-Senior.worktrees/devislet-display
make PY=/home/smith6jt/IO60panc2nd/Islet-Explorer-Senior/.venv/bin/python \
     RSCRIPT=/opt/R/4.5.1/bin/Rscript test-r-parse test-r-app test-display test-deploy

/opt/R/4.5.1/bin/Rscript deploy/pubapps/verify_release_data.R \
    --root /data/io60-display/datasets/senior-display-20261118-40b43475/data \
    --domain-dir apps/islet/config --mode full
```

Full verification rehashes the image tiles along with the tables. For the signed-in browser and three-donor Viewer checks, follow the container rehearsal in the runbook. It also records the app revision and evidence directory for each run. [Deployment runbook](../../deploy/DEPLOY.md)

## Reproduce the November 18 baseline

| Input | Recorded value |
|---|---|
| App revision exercised in the container | `28bf54ac3d4e116f4d81ec6740d94c273a992ce9` |
| Handoff revision recording that rehearsal | `0013f071df9078139bcb22ff6dc2ef895cd3cdcc` |
| IO60 display dataset | `senior-display-20261118-40b43475` |
| CODEX packaging tools commit | `ac2fb41043bfa097e1901bc272978f882f07755c` |
| Rendered viewer page tree SHA-256 | `6e5d89f1d7ed5f7591b6e3be01d246ca8a47f386dc0a33e5ed68c75e36cb150c` |
| Registered runtime inputs SHA-256 | `6f1183acc45c571261aedcc124b4eaa82647cbbf764d4ac0cf7d4f1d4e1eab50` |
| Registered container image ID | `sha256:e14329ba52d81dc85f65e6fd13023a8bb0ac47cbfd9ee37c04ad8681ea4068c2` |

The retained viewer page is in `/data/io60-display/viewer-trial-20261117/page`. The assembly script computes its tree digest. The November 18 assembly log, browser reports, and screenshots are in `/data/io60-display/rehearsal-20261118-clusters-b`. Reassemble the app from the chosen commit in a fresh scratch directory on `/data`. [Assembly script](../../deploy/pubapps/assemble-app-source.sh)

## Follow-up work

For the next viewer overlay, match cell IDs and geometry against the release-pinned QuPath manifest at `/home/smith6jt/IO60panc2nd/Islet-Explorer-Senior/core/multiplex5000/data/qupath_manifest_v3.json`. The image and channel records match for the three tiled donors, but their trial and release segmentation hashes differ. Cross-platform “Both” cards remain paused at the maintainer’s request. Selected Xenium reruns, post-Xenium IF, and the source and countable states for a lymph-node card await separate decisions. The UFRC dev-site switch has its own approval and resource requirements. [Card conventions](CLAUDE.md) · [Deployment requirements](../../deploy/DEPLOY.md#gates--only-the-maintainer-opens-these)

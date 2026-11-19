# CLAUDE.md — Shiny app (`apps/islet`)

Read the repo-root `CLAUDE.md` first. Plan of record for this app:
`docs/PLAN_2026-11-14_SENIOR_ON_DEVISLET.txt`. Dataset contract: `docs/DISPLAY_DATASET.md`.
Deployment: `deploy/DEPLOY.md`.

## One dataset, or no start

The app reads one **display dataset**: the folder the container mounts as `$ISLET_DATA_ROOT`,
written by `scripts/senior/export_display_dataset.py`. Its `manifest.json` names the releases,
their status, a hash per table, and the domain file (`config/io60_default.yml`).

- `R/00_00_iecore.R` calls `ie_release_boot()` before anything else. A missing manifest, table,
  domain file or label declaration stops start-up with one line saying which. There is no
  fallback folder, no second domain and no search path. `config/islet_default.yml` is a test
  fixture for the shared package; a manifest that names it is refused.
- Tables are read only through `ie_release_table()`, which uses the one bounded DuckDB connection
  (`ie_duckdb_connect()`: 2 threads, 1 GB, 2 GiB spill, limits set in code). No `arrow`, `readr`,
  `readxl`, `reticulate`: the container image lacks them and a test fails on a call.
- The per-cell table (`pc_cells`) is one file per donor and is read **one donor at a time**:
  `ie_release_table("pc_cells", partition = <donor>, ...)`. A read without a donor is refused
  and a test greps for one. Count or bin a donor's cells in the database (`select`,
  `group_by`, values through `?`) rather than pulling its rows into R, and never keep a
  donor's cells in memory. A card that shows every donor reads a table the exporter counted
  (`pc_neighborhood_counts`, `pc_endocrine_objects`, `pc_islet_markers`), never the cells.
- The environment is read only through `ie_env()` / `ie_flag()`. In production a variable outside
  the container worker's list returns its default. A direct read of the environment fails a test.
- No release id, donor id or cohort size is written in app code or in the domain file; a test
  greps for them. Counts and names come from the manifest and the tables.

## Rail, tabs, cards

`R/card_registry.R` declares the four rail groups (PhenoCycler, Xenium, Both, Images), the tabs
and the cards. A card lists the tables it `requires`; it appears only when the dataset holds
them, a tab only when it has a card, a group only when it has a tab. The Viewer tab is always
there and says what the dataset's manifest says about images.

To add a card: one `R/card_<id>.R` defining `card_<id>_ui(ns, card)` (built with `ie_card()`) and
`card_<id>_server(input, output, session, card, ctx)`, plus one entry in `IE_CARDS`. Input ids are
prefixed with the card id. `ctx` carries `status_colors()` and `active_tab()`.

Every view names its release and its status (`R/ui_release.R`): `ie_release_line()` per tab,
the chip in `ie_card()`, `ie_release_csv_header()` in every CSV, `ie_release_stamp()` on every
figure, and "About this data" from the release's own descriptor.

An **evaluation** -- an analysis kept outside the typing releases and computed on its own
inputs (the spatial-cluster summaries) -- is an entry of its own in the manifest
(`kind: evaluation`, status `exploratory`, and only an evaluation has that status;
`docs/DISPLAY_DATASET.md`, "Evaluations"). A card that reads one names that entry as its
`release`, never a release of the same modality, and the same five mechanisms then name the
evaluation. Its status note is a passage of the evaluation's own text: print it as a quote
(`tags$q(ie_release_info(card$release)$status_note)`), and do not describe an evaluation's
status in the card's own words. Its clusters are numbered labels local to one clustering:
never name one, never call one a cell type, pool nothing across donors.

## The Viewer tab

`R/mod_viewer.R`. The manifest's `display.viewer` lists the donors with an image, each with a
tile set in the image store and its layers (`docs/DISPLAY_DATASET.md`, "The viewer"). The tab
frames `www/tissuumaps/index.html` -- the TissUUmaps fork's page, rendered at packaging by
`scripts/senior/export_tissuumaps_static.py page` and handed to the assembly script; it is
never committed -- and sends it one donor's layer list over the app's own connection
(`www/viewer-frame.js`). No address carries a donor, a layer or a tile-set name.

Committed in `www/tissuumaps/`: `policy.js` (the page's first script: refuses an address that
carries anything, and rebuilds every image address under the image folder from checked
names), `startup.js` (the fork's inline start-up steps, run only after a layer list was
accepted) and `policy.css` (hides the controls that fetch from outside, download the project
or import local files). The fork's own scripts are not changed. Without a viewer in the
manifest, or without the page in the bundle, the tab says which. There is no live TissUUmaps
server in the app, and no production code may start one.

## Artwork

The MultiPlex5000 logo (`www/multiplex5000-*.svg`) and the round icons (`www/retro/*.svg`) are
made by `design/retro/make_logo.py` and `make_icons.py`. `R/ui_art.R` names each one once:
`ie_art()` draws it, a tab's `icon` in `IE_TABS` puts it on the rail, `ie_status_stamp()` puts a
release's status stamp on its line. Artwork never states a measurement by itself; the words
beside it do.

## Labels

Each release label is declared once in `config/io60_default.yml` under `labels:` with a display
name, a colour, a parent and the label sets it belongs to. The export refuses an undeclared label
and so does start-up. Cards take names and colours from `domain_label_set()` /
`domain_label_display()`; a card never spells a label to decide something except where the
release's own hierarchy is the question (the endocrine parent, `Exocrine`).

## Rules for a card

- A measurement the release records as unavailable is drawn as unavailable and named. It is never
  a zero. A measured zero is a value.
- The donor is the unit of comparison. Islets are shown within their donor; no pooled ordering
  across donors is exported or drawn.
- Peri-islet expansion counts are memberships; say so wherever they are shown.
- No test output on cards. Donor metadata shown: status only.
- Standing explanation goes inside `ie_explain()` (collapsed by default); measured state stays
  visible. `core/multiplex5000/tests/current/test_app_text_is_collapsed_by_default.py` counts.
- Validate every browser-supplied choice with `islet_valid_scalar_choice()` /
  `islet_valid_choice_vector()` before using it.
- Build a figure in one function that both the renderer and any download use.
- A figure of more marks than a browser can draw is reduced on the server, and the card says
  what is drawn: every cell counted into an image (Tissue Scatter Plot) or into bins
  (Distance-to-islet profile). Nothing is sampled silently. A card whose figure is an image
  says so in `data-drawn-as`, and the browser checks then require the image.
- The release holds no outline of a cell or of an object, so none is drawn (there is no
  Segmentation Map). It holds one embedding, of sampled cells; the app fits none.
- Typography is `ISLET_FONT_SIZES` / `theme_islet()` / `plotly_islet_fonts()` /
  `plotly_islet_config()`.

## `legacy/`

The tabs that read September data are in `legacy/`, unsourced and unpackaged, each until its
card is rebuilt on the display dataset. `legacy/README.md` says which comes back as what.

## Running and testing

```bash
cd apps/islet && ISLET_DATA_ROOT=/data/io60-display/datasets/<dataset id>/data \
  /opt/R/4.5.1/bin/Rscript -e 'shiny::runApp(".", port = 7777)'

make test-r                                   # parse check, testthat
cd apps/islet && NOT_CRAN=true ISLET_DATA_ROOT=<data folder> \
  /opt/R/4.5.1/bin/Rscript tests/tab_smoke.R <out dir> [--url <address>]
```

`tests/tab_smoke.R` drives every tab in Chrome: each card draws or carries a named note, no R or
JavaScript error, and every chip names a release the manifest holds. With `--url` it drives an
app that is already running (the rehearsal container). The development server is not a
deployment test; the rehearsal in the exact container image is (`deploy/DEPLOY.md`).

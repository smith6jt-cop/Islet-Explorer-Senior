#!/usr/bin/env Rscript
# Drive every tab in Chrome and inspect what is visible: each card either draws or carries a
# named note, the page raises no R or JavaScript error, and the release named on the page is
# the one in the dataset's manifest.
#
#   NOT_CRAN=true ISLET_DATA_ROOT=<data folder> Rscript tests/tab_smoke.R <out dir>
#   NOT_CRAN=true Rscript tests/tab_smoke.R <out dir> --url http://127.0.0.1:3838/islet-explorer/ \
#       [--manifest <data folder>/manifest.json]
#
# Without --url it starts the app from this folder; with --url it drives an app that is
# already running (the rehearsal container, the stand-in web server). Saves one screenshot
# per tab, the browser log and report.json; exits non-zero on any failure.
# NOT_CRAN is required by AppDriver$new(); otherwise it skips without running.

suppressMessages(library(shinytest2))

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) NULL else args[[i + 1L]]
}
out_dir <- if (length(args) && !startsWith(args[[1]], "--")) args[[1]] else file.path(tempdir(), "tab-smoke")
url <- arg_value("--url")
manifest_path <- arg_value("--manifest")
if (is.null(manifest_path) && nzchar(Sys.getenv("ISLET_DATA_ROOT"))) {
  manifest_path <- file.path(Sys.getenv("ISLET_DATA_ROOT"), "manifest.json")
}

INSPECT_JS <- "
(function() {
  const visible = el => el.getClientRects().length > 0 && getComputedStyle(el).visibility !== 'hidden';
  const pane = Array.from(document.querySelectorAll('.tab-pane')).find(el => el.classList.contains('active') && visible(el));
  if (!pane) return {visible: false, cards: [], errors: ['no visible tab pane'], release: ''};
  const cards = Array.from(pane.querySelectorAll('.ie-card-stack > .ie-card')).map(card => {
    const plotly = Array.from(card.querySelectorAll('.plotly.html-widget')).filter(visible);
    const drawn = plotly.filter(el => el.querySelector('.main-svg') && el.querySelectorAll('.trace, .plot .points, .barlayer .point, .heatmaplayer image, .imagelayer image').length > 0);
    const plots = Array.from(card.querySelectorAll('.shiny-plot-output img')).filter(img => visible(img) && img.naturalWidth > 0);
    const notes = Array.from(card.querySelectorAll('.ie-callout, .ie-guard-note, .ie-card-note')).filter(visible);
    const errors = Array.from(card.querySelectorAll('.shiny-output-error')).filter(visible).map(el => el.textContent.trim());
    const chip = card.querySelector('.ie-release-chip');
    // The Viewer's framed page: drawn once the page says its layers are shown.
    const host = card.querySelector('.ie-viewer-host');
    const viewer = host ? (host.getAttribute('data-viewer-state') || '') : '';
    // A card that says its figure is an image (a window of too many cells to mark one by
    // one) must hold that image: a PNG the server drew, in the figure's image layer.
    const asImage = Array.from(card.querySelectorAll('[data-drawn-as=\"image\"]')).filter(visible).length > 0;
    const images = Array.from(card.querySelectorAll('.imagelayer image')).filter(img =>
      (img.getAttribute('href') || img.getAttribute('xlink:href') || '').startsWith('data:image/png')).length;
    return {id: card.dataset.cardId || '', widgets: plotly.length, asImage: asImage, images: images,
            drawn: drawn.length + plots.length + (viewer === 'shown' ? 1 : 0), viewer: viewer,
            notes: notes.length, errors: errors, chip: chip ? chip.textContent.trim() : ''};
  });
  const line = pane.querySelector('.ie-release-line');
  return {visible: true, cards: cards, errors: [], release: line ? line.textContent.trim() : ''};
})()"

run_smoke <- function() {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  app <- AppDriver$new(if (is.null(url)) "." else url, name = "tab-smoke", seed = 20261116,
                       load_timeout = 300000, timeout = 120000, height = 5200, width = 1600,
                       options = list(shiny.autoreload = FALSE))
  on.exit(try(app$stop(), silent = TRUE), add = TRUE)
  tabs <- unlist(app$get_js("Array.from(document.querySelectorAll('.ie-rail input[type=radio]')).map(el => el.value)"))
  groups <- unlist(app$get_js("Array.from(document.querySelectorAll('.ie-rail-heading')).map(el => el.textContent.trim())"))
  expected <- if (!is.null(manifest_path) && file.exists(manifest_path)) {
    display <- jsonlite::fromJSON(manifest_path, simplifyVector = FALSE)$display
    vapply(display$releases, function(release) release$release_id, "")
  } else character(0)
  failures <- character(0)
  report <- list(tabs = list(), groups = groups)
  if (!length(tabs)) failures <- c(failures, "the rail lists no tab")
  for (tab in tabs) {
    app$set_inputs(`rail-tab` = tab, wait_ = FALSE)
    app$wait_for_idle(timeout = 120000)
    Sys.sleep(2)
    # A framed viewer page loads after the tab is shown: wait until it says how it ended.
    for (i in seq_len(90)) {
      pending <- app$get_js("(function(){const h=document.querySelector('.tab-pane.active .ie-viewer-host');return h?(h.getAttribute('data-viewer-state')||''):'none';})()")
      if (!pending %in% c("idle", "loading")) break
      Sys.sleep(1)
    }
    state <- app$get_js(INSPECT_JS)
    shot <- file.path(out_dir, paste0(tab, ".png"))
    unlink(shot)
    app$get_screenshot(shot)
    report$tabs[[tab]] <- state
    if (!isTRUE(state$visible)) { failures <- c(failures, paste0(tab, ": not visible")); next }
    if (!length(state$cards)) failures <- c(failures, paste0(tab, ": no card"))
    for (card in state$cards) {
      if (length(card$errors)) failures <- c(failures, paste0(tab, "/", card$id, ": ", paste(card$errors, collapse = " | ")))
      if (card$drawn < 1L && card$notes < 1L) failures <- c(failures, paste0(tab, "/", card$id, ": neither drawn nor a named note"))
      if (card$widgets > card$drawn && card$notes < 1L) failures <- c(failures, paste0(tab, "/", card$id, ": a figure did not draw"))
      if (isTRUE(card$asImage) && card$images < 1L) failures <- c(failures, paste0(tab, "/", card$id, ": the card says its figure is an image, and no image was drawn"))
      if (nzchar(card$viewer %||% "") && !identical(card$viewer, "shown")) failures <- c(failures, paste0(tab, "/", card$id, ": the viewer page ended as '", card$viewer, "', not shown"))
      if (!identical(card$id, "viewer_note") && !nzchar(card$chip)) failures <- c(failures, paste0(tab, "/", card$id, ": no release chip"))
      if (length(expected) && nzchar(card$chip) && !any(vapply(expected, grepl, logical(1), x = card$chip, fixed = TRUE))) {
        failures <- c(failures, paste0(tab, "/", card$id, ": chip names a release the manifest does not hold"))
      }
    }
  }
  logs <- tryCatch(app$get_logs(), error = function(e) NULL)
  if (!is.null(logs)) {
    writeLines(capture.output(print(logs)), file.path(out_dir, "app.log"))
    js_errors <- logs[logs$location == "chromote" & logs$level %in% c("error", "throw"), , drop = FALSE]
    if (nrow(js_errors)) failures <- c(failures, paste0("JavaScript: ", unique(js_errors$message)))
    r_errors <- logs[logs$location == "shiny" & grepl("^(Error|Warning: Error)", logs$message), , drop = FALSE]
    if (nrow(r_errors)) failures <- c(failures, paste0("R: ", unique(r_errors$message)))
  }
  report$failures <- failures
  jsonlite::write_json(report, file.path(out_dir, "report.json"), auto_unbox = TRUE, pretty = TRUE)
  cat("tabs:", paste(tabs, collapse = ", "), "\ngroups:", paste(groups, collapse = ", "), "\n")
  for (tab in names(report$tabs)) for (card in report$tabs[[tab]]$cards) {
    cat(sprintf("  %-8s %-28s drawn=%d notes=%d\n", tab, card$id, card$drawn, card$notes))
  }
  if (length(failures)) { cat("FAILURES:\n", paste0("  ", failures, collapse = "\n"), "\n", sep = ""); quit(status = 1L) }
  cat("tab smoke: all cards drawn or carrying a named note; no R or JavaScript error\n")
}

run_smoke()

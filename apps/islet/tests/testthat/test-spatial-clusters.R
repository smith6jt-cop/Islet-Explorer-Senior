# Evaluations in the dataset and the two Spatial clusters summary cards, on the synthetic
# dataset. Every expected value is one the fixture wrote (helper-setup.R); none is real.

skip_if_not_installed("duckdb")
skip_if_not_installed("shiny")
skip_if_not_installed("plotly")

app <- .source_app(.fixture_dataset())
withr::defer(ie_set_domain(.islet_domain), teardown_env())
colours <- c(ND = "#111111", "Aab+" = "#222222", T1D = "#333333")

card_of <- function(id) Filter(function(card) identical(card$id, id), app$IE_CARDS)[[1]]
marks <- function(figure) Filter(function(trace) identical(trace$mode, "markers"),
                                 plotly::plotly_build(figure)$x$data)
card_html <- function(id) as.character(get(paste0("card_", id, "_ui"), envir = app)(shiny::NS("t"), card_of(id)))

test_that("an evaluation is an entry of its own, exploratory, and nothing else is", {
  on.exit(ie_release_boot(.fixture_dataset(), config_dir = .app_config_dir))
  info <- ie_release_info("phenocycler_clusters")
  expect_true(ie_release_is_evaluation(info))
  expect_false(ie_release_is_evaluation(ie_release_info("phenocycler")))
  expect_identical(info$status, "exploratory")
  expect_identical(domain_release_status("exploratory")$display, "Exploratory")
  expect_identical(ie_release_table_entry("pc_spatial_clusters")$release, "phenocycler_clusters")
  # an evaluation given a release's status, and a release given an evaluation's
  promoted <- .fixture_dataset(mutate = function(m) { m$display$releases$xenium_clusters$status <- "accepted"; m })
  expect_error(ie_release_boot(promoted, config_dir = .app_config_dir), "status of an evaluation, and its only one")
  demoted <- .fixture_dataset(mutate = function(m) { m$display$releases$phenocycler$status <- "exploratory"; m })
  expect_error(ie_release_boot(demoted, config_dir = .app_config_dir), "status of an evaluation, and its only one")
  other <- .fixture_dataset(mutate = function(m) { m$display$releases$phenocycler$kind <- "study"; m })
  expect_error(ie_release_boot(other, config_dir = .app_config_dir), "unknown kind")
})

test_that("each card names its evaluation and never a release", {
  expect_identical(card_of("pc_spatial_clusters")[c("tab", "release")], list(tab = "Spatial", release = "phenocycler_clusters"))
  expect_identical(card_of("xe_spatial_clusters")[c("tab", "release")], list(tab = "Xenium", release = "xenium_clusters"))
  html <- card_html("pc_spatial_clusters")
  expect_match(html, "PhenoCycler · fixture-scan-clusters-1 · Exploratory", fixed = TRUE)
  expect_false(grepl("fixture-release-1", html, fixed = TRUE))
  expect_false(grepl("Provisional", html, fixed = TRUE))
  # the status is said in the evaluation's own words, as the manifest quotes them
  expect_match(html, "<q>These are made-up clusterings, not cell types.</q>", fixed = TRUE)
  html <- card_html("xe_spatial_clusters")
  expect_match(html, "Xenium · fixture-region-clusters-1 · Exploratory", fixed = TRUE)
  expect_false(grepl("fixture-rna-1", html, fixed = TRUE))
  expect_match(html, "<q>Numbering restarts within each made-up region.</q>", fixed = TRUE)
  # the tab's line names the release and the evaluation apart, each with its own status
  expect_identical(evalq(ie_tab_release_keys("Spatial"), app), c("phenocycler", "phenocycler_clusters"))
  line <- as.character(app$ie_release_line(c("phenocycler", "phenocycler_clusters")))
  expect_match(line, "ie-release-status-provisional", fixed = TRUE)
  expect_match(line, "ie-release-status-exploratory", fixed = TRUE)
  expect_match(line, "It is not a typing release.", fixed = TRUE)
  expect_match(line, "<q>These are made-up clusterings, not cell types.</q>", fixed = TRUE)
  expect_match(as.character(app$ie_release_about_modal()), "fixture-region-clusters-1", fixed = TRUE)
})

test_that("the CSV header says evaluation, with its status and its receipt's hash", {
  header <- app$ie_release_csv_header(card_of("pc_spatial_clusters"))
  expect_true("Evaluation: fixture-scan-clusters-1 (PhenoCycler)" %in% header)
  expect_true("Status: Exploratory — These are made-up clusterings, not cell types." %in% header)
  expect_true(paste0("Evaluation receipt sha256: ", strrep("c", 64)) %in% header)
  expect_false(any(grepl("^Release", header)))
  expect_true(any(grepl("^Release: fixture-release-1", app$ie_release_csv_header(app$IE_CARDS[[1]]))))
})

test_that("a row is one cluster group of one scan, or one region, and a donor's rows are told apart", {
  pc <- app$SC_SOURCES$pc_spatial_clusters
  rows <- app$sc_rows(pc)
  expect_identical(nrow(rows), 18L)
  expect_identical(unname(app$sc_by_choices(rows, pc)), c("pancreas_context", "dedicated_pln", "pln"))
  nodes <- app$sc_units(rows[rows$by == "pln", ], pc)
  expect_identical(nodes$name, c("A1 (ND) · cluster group 1", "A1 (ND) · cluster group 2"))
  expect_identical(app$sc_units(rows[rows$by == "pancreas_context", ], pc)$name, c("A1 (ND)", "B2 (Aab+)"))
  xe <- app$SC_SOURCES$xe_spatial_clusters
  regions <- app$sc_rows(xe)
  expect_identical(unname(app$sc_by_choices(regions, xe)), c("pancreas", "pancreatic_lymph_node"))
  expect_identical(app$sc_units(regions[regions$by == "pancreas", ], xe)$name,
                   c("A1 (ND)", "B2 (Aab+) · S2:Panc", "B2 (Aab+) · S2:Region_2"))
  # a measure the evaluation did not write is not offered
  expect_identical(vapply(app$sc_measures(rows), `[[`, "", "key"),
                   c("n_clusters", "spatial_same_cluster_fraction", "cells"))
  expect_identical(vapply(app$sc_measures(regions), `[[`, "", "key"), c("n_clusters", "cells"))
  # the card opens on the lowest setting that uses the neighbourhood at all
  expect_identical(app$sc_settings(rows), c(0, 0.2, 0.8))
  expect_identical(app$sc_default_setting(c(0, 0.2, 0.8)), 0.2)
  expect_identical(app$sc_default_setting(0), 0)
})

test_that("one mark is one clustering at one setting; nothing is pooled and no cluster is named", {
  pc <- app$SC_SOURCES$pc_spatial_clusters
  rows <- app$sc_rows(pc)
  shown <- rows[rows$by == "pancreas_context", ]
  measure <- app$sc_measures(rows)[[1]]
  drawn <- marks(app$sc_figure(shown, measure, 0.2, pc, colours, "phenocycler_clusters"))
  # two scans of two donors of two statuses: two marks, each the fixture's own count
  expect_identical(sum(lengths(lapply(drawn, `[[`, "x"))), 2L)
  expect_setequal(unlist(lapply(drawn, `[[`, "x")), shown$n_clusters[shown$lambda_value == 0.2])
  expect_setequal(vapply(drawn, `[[`, "", "name"), c("ND", "Aab+"))
  # a mark is one colour, its donor's status colour, outline and all
  for (trace in drawn) {
    expect_identical(trace$marker$color, unname(colours[trace$name]))
    expect_identical(trace$marker$line$color, trace$marker$color)
  }
  text <- unlist(lapply(drawn, `[[`, "text"))
  expect_true(all(grepl("pancreas_context", text, fixed = TRUE)))
  expect_false(any(grepl("mean|median|p =|cell type", text, ignore.case = TRUE)))
  # at another setting the marks are that setting's
  other <- marks(app$sc_figure(shown, measure, 0, pc, colours, "phenocycler_clusters"))
  expect_setequal(unlist(lapply(other, `[[`, "x")), shown$n_clusters[shown$lambda_value == 0])
  share <- app$sc_measures(rows)[[2]]
  percent <- marks(app$sc_figure(shown, share, 0.8, pc, colours, "phenocycler_clusters"))
  expect_equal(sort(unlist(lapply(percent, `[[`, "x"))),
               sort(100 * shown$spatial_same_cluster_fraction[shown$lambda_value == 0.8]))
  built <- plotly::plotly_build(app$sc_figure(shown, measure, 0.2, pc, colours, "phenocycler_clusters"))
  stamp <- vapply(built$x$layout$annotations, function(a) a$text %||% "", "")
  expect_true(any(grepl("fixture-scan-clusters-1 · Exploratory", stamp, fixed = TRUE)))
  expect_s3_class(app$sc_figure(shown[0, ], measure, 0.2, pc, colours, "phenocycler_clusters"), "plotly")
  line <- app$sc_state_line(shown, 0.2, measure, pc, "Pancreas context")
  expect_match(line, "Pancreas context at λ 0.2: 2 cluster groups of 2 scans, from 2 donors.", fixed = TRUE)
  expect_match(line, "Each was clustered on 400 to 900 cells.", fixed = TRUE)
})

test_that("a value the evaluation did not write has no mark and is never a zero", {
  pc <- app$SC_SOURCES$pc_spatial_clusters
  rows <- app$sc_rows(pc)
  shown <- rows[rows$by == "pancreas_context", ]
  share <- app$sc_measures(rows)[[2]]
  shown$spatial_same_cluster_fraction[shown$donor == "B2"] <- NA
  drawn <- marks(app$sc_figure(shown, share, 0.2, pc, colours, "phenocycler_clusters"))
  values <- unlist(lapply(drawn, `[[`, "x"))
  expect_length(values, 1L)
  expect_false(any(values == 0))
  expect_match(app$sc_state_line(shown, 0.2, share, pc, "Pancreas context"),
               "1 have no value of this measure: unavailable, not zero.", fixed = TRUE)
})

test_that("a region the typing release records as unavailable is said to be one", {
  xe <- app$SC_SOURCES$xe_spatial_clusters
  regions <- app$sc_rows(xe)
  shown <- regions[regions$by == "pancreas", ]
  # the fixture's Xenium release holds no section table: nothing to say
  expect_identical(nrow(app$sc_recorded_unavailable(shown)), 0L)
  sections <- data.frame(acquisition_id = c("xenium:S2:Panc", "xenium:S1:Panc", "xenium:S9:Panc"),
                         donor = c("B2", "A1", "Z9"), availability = c("unavailable", "measured", "unavailable"),
                         reason = c("recorded tissue condition: damaged", "", "elsewhere"), stringsAsFactors = FALSE)
  # Stand-ins in the app's own environment, where the card looks first: a dataset whose
  # Xenium release does hold its section table.
  stand_ins <- list(
    ie_release_has = function(tables) TRUE,
    ie_release_table = function(name, ...) if (identical(name, "xe_sections")) sections else stop("unexpected read"),
    ie_release_table_entry = function(name) list(release = "xenium"))
  for (name in names(stand_ins)) assign(name, stand_ins[[name]], envir = app)
  on.exit(rm(list = names(stand_ins), envir = app))
  gone <- app$sc_recorded_unavailable(shown)
  expect_identical(gone$acquisition_id, "xenium:S2:Panc")
  expect_identical(gone$release_id, "fixture-rna-1")
  measure <- app$sc_measures(regions)[[1]]
  text <- unlist(lapply(marks(app$sc_figure(shown, measure, 0.2, xe, colours, "xenium_clusters", gone)), `[[`, "text"))
  expect_identical(sum(grepl("records this acquisition as unavailable: recorded tissue condition: damaged", text, fixed = TRUE)), 1L)
  # it is still drawn, as an open mark: the evaluation clustered it, and the card does not
  # hide what it holds
  expect_length(text, 3L)
  symbols <- unlist(lapply(marks(app$sc_figure(shown, measure, 0.2, xe, colours, "xenium_clusters", gone)),
                           function(trace) trace$marker$symbol))
  expect_identical(sort(symbols), c("circle", "circle", "circle-open"))
})

test_that("the card's server draws its state, figure and CSV from the evaluation's table", {
  card <- card_of("xe_spatial_clusters")
  ctx <- list(status_colors = function() colours, theme = function() "light")
  server <- function(input, output, session) app$card_xe_spatial_clusters_server(input, output, session, card, ctx)
  shiny::testServer(server, {
    session$setInputs(xe_spatial_clusters_by = "pancreatic_lymph_node", xe_spatial_clusters_setting = "0.8",
                      xe_spatial_clusters_measure = "cells")
    state <- as.character(output$xe_spatial_clusters_state$html)
    expect_match(state, "Lymph node at λ 0.8: 2 regions, from 2 donors.", fixed = TRUE)
    expect_match(state, "Cells clustered, each region by itself: 290 to 350.", fixed = TRUE)
    lines <- readLines(output$xe_spatial_clusters_csv)
    expect_true("# Evaluation: fixture-region-clusters-1 (Xenium)" %in% lines)
    expect_true(any(grepl("no cluster is a cell type", lines, fixed = TRUE)))
    table <- utils::read.csv(text = lines[!grepl("^#", lines) & nzchar(lines)])
    expect_identical(nrow(table), 6L)                       # two regions at three settings
    expect_identical(unique(table$tissue), "pancreatic_lymph_node")
    expect_true(all(c("donor_status", "lambda_value", "n_clusters", "native_cells") %in% names(table)))
    expect_false(any(c("disease", "unit", "by", "tag") %in% names(table)))
    # a choice the browser makes up falls back to the first one the table holds
    session$setInputs(xe_spatial_clusters_by = "liver", xe_spatial_clusters_setting = "7",
                      xe_spatial_clusters_measure = "donor")
    expect_match(as.character(output$xe_spatial_clusters_state$html), "Pancreas at λ 0.2: 3 regions, from 2 donors.",
                 fixed = TRUE)
  })
})

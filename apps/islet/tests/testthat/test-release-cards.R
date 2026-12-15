# The registry and the first cards, on the synthetic dataset.

skip_if_not_installed("duckdb")
skip_if_not_installed("shiny")
skip_if_not_installed("plotly")

app <- .source_app(.fixture_dataset())
withr::defer(ie_set_domain(.islet_domain), teardown_env())

test_that("the registry is consistent and every card has its two functions", {
  expect_true(evalq(.ie_registry_check(), app))
  ids <- vapply(app$IE_CARDS, `[[`, "", "id")
  expect_false(anyDuplicated(ids) > 0L)
  for (card in app$IE_CARDS) expect_true(card$release %in% names(ie_release()$releases))
})

test_that("a tab appears only when the dataset holds its tables", {
  groups <- evalq(ie_rail_groups(), app)
  expect_identical(vapply(groups, `[[`, "", "label"), c("PhenoCycler", "Xenium", "Images"))
  expect_identical(vapply(evalq(ie_tabs_available(), app), `[[`, "", "key"),
                   c("Cohort", "Plot", "Trajectory", "Spatial", "Neighborhoods", "Xenium", "Viewer"))
  # The Xenium tab is there for the one card whose table the dataset holds: the Xenium
  # release has no table, so none of its cards is.
  expect_identical(vapply(evalq(ie_cards_available("Xenium"), app), `[[`, "", "id"), "xe_spatial_clusters")
  ie_release_boot(.fixture_dataset(tables = c("pc_donors", "pc_islets")), config_dir = .app_config_dir)
  expect_identical(vapply(evalq(ie_rail_groups(), app), `[[`, "", "label"), c("PhenoCycler", "Images"))
  ie_release_boot(.fixture_dataset(tables = "pc_donors"), config_dir = .app_config_dir)
  expect_identical(vapply(evalq(ie_tabs_available(), app), `[[`, "", "key"), "Viewer")
  expect_length(evalq(ie_cards_available(), app), 0L)
  ie_release_boot(.fixture_dataset(), config_dir = .app_config_dir)
})

test_that("Composition draws an unavailable proportion as unavailable, never as zero", {
  rows <- app$pc_composition_rows("immune_class")
  plasma <- rows[rows$label == "Imm-plasma-cell", ]
  expect_true(all(is.na(plasma$percent)))
  expect_true(all(plasma$state == "Unavailable"))
  zero <- rows[rows$label == "Imm-B-cell", ]
  expect_true(all(zero$percent == 0))
  expect_true(all(zero$state == "Measured zero"))
  level <- Filter(function(l) l$level == "immune_class", domain_label_levels("phenocycler"))[[1]]
  figure <- app$pc_composition_figure(rows, level, app$get_donor_color_palette(), "phenocycler")
  expect_s3_class(figure, "plotly")
  built <- plotly::plotly_build(figure)
  names <- unlist(lapply(built$x$data, `[[`, "name"))
  expect_true(any(grepl("Unavailable", names)))
})

test_that("Islet immune density counts measured zero apart from not assessed", {
  by_donor <- app$pc_islet_density_by_donor(ie_release_table("pc_islets"))
  expect_identical(by_donor$donor, c("A1", "B2", "C3"))
  expect_identical(by_donor$zero, c(1L, 2L, 0L))
  expect_identical(by_donor$not_assessed, c(0L, 0L, 1L))
  expect_identical(by_donor$assessed, c(3L, 3L, 2L))
  expect_equal(by_donor$median_per_mm2[1], 210)
  expect_s3_class(app$pc_islet_density_figure(ie_release_table("pc_islets"), by_donor,
                                              app$get_donor_color_palette(), "phenocycler"), "plotly")
})

test_that("Composition By Donor pools counts per donor and renormalises to the ticked classes", {
  composition <- ie_release_table("pc_islet_composition")
  donors <- ie_release_table("pc_donors")
  core <- app$pc_composition_by_donor_table(composition, donors, "core")
  expect_equal(sum(core$cells), sum(composition$cells[composition$region == "core"]))
  expect_true(all(abs(tapply(core$proportion, core$donor, sum) - 100) < 1e-9))
  both <- app$pc_composition_by_donor_table(composition, donors, "both")
  expect_equal(sum(both$cells), sum(composition$cells))
  expect_identical(sort(unique(core$donor_status)), c("Aab+", "ND", "T1D"))
  include <- app$pc_composition_default_include("core")
  expect_false(any(c("Beta", "Alpha", "Delta") %in% include))
  expect_true("Exocrine" %in% include)
  expect_false("Exocrine" %in% app$pc_composition_default_include("peri"))
  shown <- app$pc_composition_shown(core, c("T cells", "Macrophages"))
  expect_true(all(abs(tapply(shown$proportion, shown$donor, sum) - 100) < 1e-9))
  expect_true(all(shown$proportion_all < shown$proportion))
  expect_identical(nrow(app$pc_composition_shown(core, character(0))), 0L)
  order <- app$pc_composition_donor_order(core, "id")
  expect_identical(order, c("A1", "B2", "C3"))
})

test_that("every trajectory view holds one donor", {
  expect_identical(unname(app$pc_trajectory_donors()), c("A1", "B2", "C3"))
  for (donor in c("A1", "B2", "C3")) {
    g <- app$pc_trajectory_donor(donor)
    expect_identical(unique(g$fitted$donor), donor)
    expect_true(all(g$nodes$donor == donor))
    expect_true(all(g$edges$donor == donor))
    expect_s3_class(app$pc_trajectory_figure(g, "phenocycler"), "plotly")
    expect_s3_class(app$pc_ordering_figure(g, "#000000", "phenocycler"), "plotly")
  }
  last <- app$pc_trajectory_donor("C3")
  expect_identical(nrow(last$fitted), 2L)
  expect_identical(as.integer(last$not_fitted), 1L)
  # No pooled ordering field reaches the app: the table holds only each donor's own.
  expect_false(any(c("pseudotime", "pseudotime_rank", "composition_dpt", "paga_x", "leiden") %in%
                     names(ie_release_table("pc_trajectory_points"))))
  expect_equal(app$.pc_density_scale(0), 0)
})

test_that("marker cards hold one donor per signature and never draw a missing marker as zero", {
  entry <- app$.pc_marker_levels(list(release = "phenocycler"))[[1]]
  expect_identical(entry$level, "primary")
  full <- app$pc_marker_rows("A1", entry)
  expect_identical(unique(full$donor), "A1")
  expect_identical(levels(full$marker), c("M1", "M2", "M3"))
  expect_true(all(full$mean_within_marker >= 0 & full$mean_within_marker <= 1))
  expect_equal(as.numeric(tapply(full$mean_within_marker, full$marker, max)), c(1, 1, 1))
  short <- app$pc_marker_rows("C3", entry)
  expect_identical(levels(short$marker), c("M1", "M2"))
  for (measure in c("dotplot", "heatmap")) {
    expect_s3_class(app$pc_marker_signature_figure(short, "C3", measure, "phenocycler"), "plotly")
  }
  grid <- app$pc_marker_availability()
  expect_identical(nrow(grid), 9L)
  expect_false(grid$measured[grid$donor == "C3" & grid$marker == "M3"])
  expect_identical(sum(grid$measured), 8L)
  expect_false(any(grid$shared_by_all[grid$marker == "M3"]))
  expect_true(all(grid$shared_by_all[grid$marker != "M3"]))
  expect_s3_class(app$pc_marker_availability_figure(grid, c(ND = "#1", "Aab+" = "#2", T1D = "#3"),
                                                    "phenocycler"), "plotly")
})

test_that("plot cards keep islets within their donor and never draw a missing value as zero", {
  choices <- app$pc_plot_measure_choices()
  expect_identical(names(choices), c("Islet", "Core proportion", "Peri-islet proportion"))
  expect_true("core::Beta" %in% choices[["Core proportion"]])
  rows <- app$pc_plot_rows("combined_immune_per_mm2", "diameter_um")
  expect_identical(nrow(rows), 9L)
  expect_true(is.na(rows$value[9]))                 # not density-eligible: unavailable
  expect_identical(sum(rows$value == 0, na.rm = TRUE), 3L)   # measured zeros stay values
  expect_equal(rows$diameter[1], 2 * sqrt(400 / pi))
  share <- app$pc_plot_rows("core::Beta")
  totals <- app$pc_plot_rows("core::Alpha")$value + share$value + app$pc_plot_rows("core::Exocrine")$value +
    app$pc_plot_rows("core::T cells")$value + app$pc_plot_rows("core::Macrophages")$value
  expect_equal(totals, rep(100, 9))
  medians <- app$pc_plot_donor_medians(rows)
  expect_identical(medians$donor, c("A1", "B2", "C3"))
  expect_identical(medians$n_islets, c(3L, 3L, 2L))
  expect_equal(medians$median, c(120, 0, 650))
  colours <- c(ND = "#111111", "Aab+" = "#222222", T1D = "#333333")
  for (type in unname(app$PC_PLOT_TYPES)) for (scale in c("linear", "pseudo_log")) {
    expect_s3_class(app$pc_plot_figure(rows, type, "Immune density", colours, "phenocycler",
                                       scale = scale, xlab = "Diameter"), "plotly")
  }
  none <- rows; none$value <- NA_real_
  expect_s3_class(app$pc_plot_figure(none, "diameter", "x", colours, "phenocycler"), "plotly")
  expect_equal(app$.pc_plot_squash(0), 0)
})

test_that("xenium cards draw sections of their own tissue and leave unavailable ones out", {
  expect_false(any(vapply(evalq(ie_cards_available(), app), `[[`, "", "release") == "xenium"))
  composition <- data.frame(
    acquisition_id = c("a", "a", "b", "b"), donor = c("A1", "A1", "C3", "C3"), status = c("ND", "ND", "T1D", "T1D"),
    lineage = rep(c("Endocrine", "Exocrine"), 2), state = "class", cells = c(10, 90, 0, 50),
    eligible_cells = c(100, 100, 50, 50), fraction = c(.1, .9, 0, 1), stringsAsFactors = FALSE)
  entry <- list(level = "pancreas", set = "xe_pancreas_lineage", of = "cells with a nucleus")
  colours <- c(ND = "#111111", "Aab+" = "#222222", T1D = "#333333")
  expect_s3_class(app$xe_composition_figure(composition, entry, colours, "xenium"), "plotly")
  expect_s3_class(app$xe_composition_figure(composition[0, ], entry, colours, "xenium"), "plotly")
  states <- data.frame(
    acquisition_id = rep(c("a", "b"), each = 2), donor = rep(c("A1", "A1"), each = 2), status = "ND",
    state = rep(c("class", "uncalled"), 2), cells = c(80, 20, 60, 40), section_cells = 100,
    fraction = c(.8, .2, .6, .4), stringsAsFactors = FALSE)
  figure <- plotly::plotly_build(app$xe_call_states_figure(states, "xenium"))
  # Two sections of one donor stay two bars.
  expect_length(unique(unlist(lapply(figure$x$data, `[[`, "y"))), 2L)
})

test_that("every CSV header and every card frame names the release and its status", {
  card <- app$IE_CARDS[[1]]
  header <- app$ie_release_csv_header(card)
  expect_true(any(grepl("fixture-release-1", header, fixed = TRUE)))
  expect_true(any(grepl("Provisional", header, fixed = TRUE)))
  expect_true(any(grepl("fixture-dataset", header, fixed = TRUE)))
  for (card in evalq(ie_cards_available(), app)) {
    html <- as.character(get(paste0("card_", card$id, "_ui"), envir = app)(shiny::NS("t"), card))
    # its own release (or evaluation) and that one's status, whichever it reads
    info <- ie_release_info(card$release)
    expect_match(html, info$release_id, fixed = TRUE)
    expect_match(html, domain_release_status(info$status)$display, fixed = TRUE)
    expect_match(html, paste0('data-card-id="', card$id, '"'), fixed = TRUE)
  }
  expect_match(as.character(app$ie_release_line("phenocycler")), "A fixture.", fixed = TRUE)
  expect_match(as.character(app$ie_release_about_modal()), "A made-up method sentence.", fixed = TRUE)
})

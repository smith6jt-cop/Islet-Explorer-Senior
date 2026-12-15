# The per-cell tables and the cards that read them, on the synthetic dataset. Every expected
# value is one the fixture wrote (helper-setup.R); none is a real count.

skip_if_not_installed("duckdb")
skip_if_not_installed("shiny")
skip_if_not_installed("plotly")
skip_if_not_installed("png")
skip_if_not_installed("base64enc")

app <- .source_app(.fixture_dataset())
withr::defer(ie_set_domain(.islet_domain), teardown_env())
colours <- c(ND = "#111111", "Aab+" = "#222222", T1D = "#333333")

traces <- function(figure) plotly::plotly_build(figure)$x$data

test_that("a per-cell table is read one donor at a time and never as a whole", {
  expect_true(ie_release_has("pc_cells"))
  expect_identical(sort(ie_release_partitions("pc_cells")), c("A1", "B2", "C3"))
  expect_error(ie_release_table("pc_cells"), "one donor at a time")
  expect_error(ie_release_table("pc_cells", partition = "Z9"), "one donor at a time")
  expect_error(ie_release_table("pc_cells", partition = c("A1", "B2")), "one donor at a time")
  expect_error(ie_release_table("pc_donors", partition = "A1"), "not a per-donor table")
  one <- ie_release_table("pc_cells", partition = "B2", columns = c("object_id", "donor"))
  expect_identical(unique(one$donor), "B2")
  # the release's key comes back as the text the release spells it with, and is unique
  expect_true(all(grepl("^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$", one$object_id)))
  expect_false(anyDuplicated(one$object_id) > 0L)
  # a donor's read is not kept in memory
  expect_null(get(".ie_release_state")$cache[["pc_cells"]])
  counted <- ie_release_table("pc_cells", partition = "B2", select = "islet_region, count(*) AS n",
                              where = "signed_dist_islet_um < ?", params = list(0), group_by = "1")
  expect_identical(counted$islet_region, "core")
  expect_equal(counted$n, sum(c(11, 30, 80)))
  binned <- ie_release_table("pc_cells", partition = "A1", group_by = "1", order_by = "1", limit = 2,
                             select = "CAST(floor(x_um / ?) AS INTEGER) AS ix, count(*) AS n", select_params = list(100))
  expect_identical(nrow(binned), 2L)
  expect_error(ie_read_parquet(ie_release_table_entry("pc_donors")$full_path, columns = "donor", select = "donor"),
               "not both")
})

test_that("a manifest with two files for one donor is refused", {
  twice <- .fixture_dataset(mutate = function(manifest) {
    manifest$display$tables[["pc_cells.B2"]]$partition <- "A1"
    manifest
  })
  expect_error(ie_release_read(twice), "two files for one donor")
  half <- .fixture_dataset(mutate = function(manifest) {
    manifest$display$tables[["pc_cells.B2"]]$partition <- NULL
    manifest
  })
  expect_error(ie_release_read(half), "partition without its table or its donor")
})

test_that("the tissue view counts every cell of the window and samples none", {
  extent <- app$pc_tissue_extent("A1")
  cells <- ie_release_table("pc_cells", partition = "A1")
  expect_equal(extent$cells, nrow(cells))
  whole <- app$pc_tissue_view("A1", "primary", "all")
  expect_identical(whole$kind, "cells")              # the fixture's donors are small
  expect_identical(nrow(whole$cells), nrow(cells))
  expect_equal(sum(whole$by_label$cells), nrow(cells))
  core <- app$pc_tissue_view("A1", "primary", "core")
  expect_equal(core$n, sum(cells$islet_region == "core"))
  around <- app$pc_tissue_view("A1", "detail", "core_peri")
  expect_equal(around$n, sum(cells$islet_region != "outside"))
  expect_true("Macrophage_Gal3+" %in% around$by_label$label)   # the deepest assignment
  window <- app$pc_tissue_view("A1", "primary", "all", c(380, 500, 280, 420))
  inside <- cells$x_um >= 380 & cells$x_um <= 500 & cells$y_um >= 280 & cells$y_um <= 420
  expect_equal(window$n, sum(inside))
  expect_false(window$whole)
  for (view in list(whole, core, window)) {
    expect_s3_class(app$pc_tissue_figure(view, "phenocycler"), "plotly")
  }
  # a window larger than the mark limit is an image in which every cell is counted
  local({
    old <- app$PC_TISSUE_MARKS
    assign("PC_TISSUE_MARKS", 50L, envir = app)
    on.exit(assign("PC_TISSUE_MARKS", old, envir = app))
    image <- app$pc_tissue_view("A1", "primary", "all")
    expect_identical(image$kind, "image")
    expect_equal(sum(image$bins$cells), nrow(cells))
    labels <- app$pc_cell_labels("primary", image$by_label$label)
    pixels <- app$pc_tissue_pixels(image$bins, labels)
    expect_false(anyDuplicated(paste(pixels$ix, pixels$iy)) > 0L)
    # a pixel shows the class with the most cells in it; a tie goes to a class other than Exocrine
    bins <- image$bins
    most <- tapply(bins$cells, paste(bins$ix, bins$iy), max)[paste(bins$ix, bins$iy)]
    top <- bins[bins$cells == most, ]
    shown <- pixels$label[match(paste(top$ix, top$iy), paste(pixels$ix, pixels$iy))]
    tied <- ave(top$cells, paste(top$ix, top$iy), FUN = length) > 1
    expect_true(all(shown[!tied] == top$label[!tied]))
    expect_false(any(shown[tied] == "Exocrine"))
    drawn <- app$pc_tissue_image(image, labels)
    expect_match(drawn$uri, "^data:image/png;base64,")
    figure <- plotly::plotly_build(app$pc_tissue_figure(image, "phenocycler"))
    expect_length(figure$x$layout$images, 1L)
  })
  expect_s3_class(app$pc_tissue_figure(app$pc_tissue_view("A1", "primary", "core", c(0, 1, 0, 1)), "phenocycler"),
                  "plotly")
})

test_that("a zoom is taken only from numbers and stays inside the donor's cells", {
  current <- c(0, 100, 0, 50)
  expect_identical(app$pc_tissue_zoom(NULL, current), NA)
  expect_null(app$pc_tissue_zoom(list(`xaxis.autorange` = TRUE), current))
  zoom <- app$pc_tissue_zoom(list(`xaxis.range[0]` = 10, `xaxis.range[1]` = 20, `yaxis.range[0]` = 40,
                                  `yaxis.range[1]` = 30), current)
  expect_equal(zoom, c(10, 20, 30, 40))
  expect_identical(suppressMessages(app$pc_tissue_zoom(list(`xaxis.range[0]` = "1; DROP", dragmode = "pan"), current)), NA)
  partial <- app$pc_tissue_zoom(list(`xaxis.range[0]` = 5, `xaxis.range[1]` = 9), current)
  expect_equal(partial, c(5, 9, 0, 50))
  extent <- data.frame(x0 = 0, x1 = 100, y0 = 0, y1 = 50)
  expect_equal(app$.pc_tissue_window(extent, c(-500, 9999, 10, 20)), c(0, 100, 10, 20))
  expect_equal(app$.pc_tissue_window(extent, c(NA, 1, 2, 3)), c(0, 100, 0, 50))
})

test_that("a selected object is drawn from its own donor, by the release's key", {
  objects <- app$pc_objects_of("B2")
  expect_identical(unname(app$pc_object_classes(objects)), c("Islet", "EndocrineCluster", "EndocrineSingle"))
  islets <- objects[objects$object_class == "Islet", ]
  expect_identical(islets$object[[1]], "islet-06")            # the largest first
  expect_identical(islets$name[[1]], "Islet 6")
  expect_equal(islets$cells, c(80, 30, 11))
  expect_match(names(app$pc_object_choices(objects, "EndocrineSingle"))[[1]], "1 cell$")
  cells <- app$pc_object_cells("B2", islets[1, ], "primary")
  parts <- table(cells$role)
  expect_equal(parts[["object"]], 80)
  expect_equal(parts[["expansion"]], 8)
  expect_true(all(cells$islet_id[cells$role == "object"] == "islet-06"))
  expect_false(anyDuplicated(cells$object_id) > 0L)
  # a cell in two expansions is assigned to neither islet
  shared <- ie_release_table("pc_cells", partition = "B2", where = "islet_membership_count > 1")
  expect_true(all(is.na(shared$islet_id)))
  state <- app$pc_object_state("B2", islets[1, ], cells)
  expect_match(state[[1]], "Donor B2 (Aab+), Islet 6: 80 cells.", fixed = TRUE)
  expect_match(state[[2]], "9 memberships in its peri-islet expansion", fixed = TRUE)
  expect_match(state[[3]], "Drawn: 8 cells in this islet's expansion alone", fixed = TRUE)
  expect_s3_class(app$pc_object_figure(cells, islets[1, ], "primary", "phenocycler"), "plotly")
  single <- objects[objects$object_class == "EndocrineSingle", ][1, ]
  expect_length(app$pc_object_state("B2", single, app$pc_object_cells("B2", single, "detail")), 2L)
  expect_s3_class(app$.pc_state_lines(state), "shiny.tag.list")
  # an islet whose density was not assessed says so
  last <- app$pc_objects_of("C3")
  unassessed <- last[last$object == "islet-09", ]
  expect_match(app$pc_object_state("C3", unassessed, app$pc_object_cells("C3", unassessed, "primary"))[[2]],
               "not assessed: unavailable, not zero", fixed = TRUE)
})

test_that("endocrine objects are counts per donor, with a measured zero and no line across donors", {
  counts <- app$pc_object_counts()
  expect_identical(nrow(counts), 9L)
  islets <- counts[counts$object_class == "Islet", ]
  expect_identical(islets$donor, c("A1", "B2", "C3"))
  expect_equal(islets$objects, c(3, 3, 3))
  expect_equal(islets$cells, c(92, 121, 117))
  expect_equal(counts$objects[counts$object_class == "EndocrineSingle"], c(2, 2, 2))
  by_class <- app$pc_object_cells_by_class("Islet")
  expect_equal(sum(by_class$cells), sum(islets$cells))
  for (view in unname(app$PC_OBJECT_VIEWS)) {
    figure <- app$pc_object_counts_figure(counts, by_class, "Islet", view, colours, "phenocycler")
    expect_s3_class(figure, "plotly")
    modes <- unlist(lapply(traces(figure), function(trace) trace$mode))
    expect_false(any(grepl("lines", modes)))
  }
  # a donor with no object of a class has a measured zero, not a missing row
  none <- counts
  none$objects[1] <- 0
  expect_s3_class(app$pc_object_counts_figure(none, by_class, "Islet", "objects", colours, "phenocycler"), "plotly")
})

test_that("the UMAP card places only the cells the release placed, one donor at a time", {
  expect_identical(unname(app$pc_umap_donors()), c("A1", "B2", "C3"))
  cells <- app$pc_umap_cells("C3", "detail")
  expect_identical(unique(cells$donor), "C3")
  expect_identical(nrow(cells), 12L)
  expect_identical(sum(cells$placed), 11L)
  limits <- app$pc_umap_limits()
  expect_equal(limits$cells, 33)
  expect_lt(limits$x[1], -3); expect_gt(limits$x[2], 3)
  figure <- plotly::plotly_build(app$pc_umap_figure(cells, "detail", limits, "phenocycler"))
  drawn <- sum(vapply(figure$x$data, function(trace) length(trace$x), 1L))
  expect_identical(drawn, 11L)                       # the cell with no position is not placed
  expect_equal(unlist(figure$x$layout$xaxis$range), limits$x)
  none <- cells; none$placed <- FALSE
  expect_s3_class(app$pc_umap_figure(none, "detail", limits, "phenocycler"), "plotly")
})

test_that("cell distribution divides each donor by its own tissue and never pools donors", {
  choices <- app$pc_neighborhood_class_choices()
  expect_identical(names(choices), c("Classes", "Detail"))
  expect_identical(app$pc_neighborhood_default_class(choices), "primary::Immune")
  bins <- app$pc_distance_bins()
  expect_identical(bins$name[c(1, 2, nrow(bins))], c("Inside an islet", "0–20 µm", "≥ 400 µm"))
  values <- app$pc_cell_distribution("primary::Immune")
  cells <- ie_release_table("pc_cells", partition = "B2")
  bin <- findInterval(cells$signed_dist_islet_um, c(0, 20, 40, 60, 100, 200, 400))
  mine <- values[values$donor == "B2", ]
  expect_equal(mine$cells, as.numeric(table(bin)))
  expect_equal(mine$class_cells, as.numeric(tapply(cells$primary == "Immune", bin, sum)))
  tissue <- cells$islet_region == "outside"
  expect_equal(unique(mine$tissue_share), mean(cells$primary[tissue] == "Immune"))
  expect_equal(mine$ratio, mine$share / mine$tissue_share)
  figure <- app$pc_cell_distribution_figure(values, bins, "Immune", "B2", colours, "phenocycler")
  expect_s3_class(figure, "plotly")
  names <- unlist(lapply(traces(figure), function(trace) trace$name))
  expect_true("Donor B2" %in% names)
  expect_true(any(grepl("median of its donors", names)))
  # a donor with none of the class in its own tissue has no ratio: unavailable, not zero
  rows <- ie_release_table("pc_neighborhood_counts")
  rows <- rows[!(rows$donor == "A1" & rows$islet_region == "outside" & rows$primary == "Immune"), ]
  without <- app$pc_cell_distribution("primary::Immune", rows)
  expect_true(all(is.na(without$ratio[without$donor == "A1"])))
  expect_true(all(is.finite(without$ratio[without$donor == "B2"])))
  expect_s3_class(app$pc_cell_distribution_figure(without[0, ], bins, "Immune", "B2", colours, "phenocycler"), "plotly")
})

test_that("composition and enrichment count an expansion cell once and keep a missing ratio missing", {
  cells <- ie_release_table("pc_cells", partition = "A1")
  for (measure in unname(app$PC_ENRICHMENT_MEASURES)) {
    table <- app$pc_enrichment_table("primary", measure)
    expect_identical(sort(unique(table$donor)), c("A1", "B2", "C3"))
    mine <- table[table$donor == "A1", ]
    expansion <- cells$islet_region %in% c("peri", "multiple peri-islet bands")
    expect_equal(unique(mine$peri_all), sum(expansion))          # cells, each once
    expect_equal(unique(mine$core_all), sum(cells$islet_region == "core"))
    immune <- mine[mine$label == "Immune", ]
    share <- function(keep) mean(cells$primary[keep] == "Immune")
    expected <- switch(measure, core = share(cells$islet_region == "core"), peri = share(expansion),
                       ratio = share(expansion) / share(cells$islet_region == "outside"))
    expect_equal(immune$value, expected)
    labels <- app$pc_cell_labels("primary", unique(table$label))
    for (view in unname(app$PC_ENRICHMENT_VIEWS)) for (scale in c("linear", "pseudo_log")) {
      expect_s3_class(app$pc_enrichment_figure(table, labels, measure, view, colours, "phenocycler", scale = scale),
                      "plotly")
    }
  }
  labels <- app$pc_cell_labels("primary", c("Alpha", "Beta", "Exocrine", "Immune"))
  expect_identical(app$pc_enrichment_default_include(labels), "Immune")
  detail <- app$pc_enrichment_table("detail", "ratio")
  expect_true("Macrophage_Gal3+" %in% detail$label)
  rows <- ie_release_table("pc_neighborhood_counts")
  rows <- rows[!(rows$donor == "C3" & rows$islet_region == "outside" & rows$primary == "Immune"), ]
  missing <- app$pc_enrichment_table("primary", "ratio", rows)
  expect_true(is.na(missing$value[missing$donor == "C3" & missing$label == "Immune"]))
  expect_s3_class(app$pc_enrichment_figure(missing[0, ], labels, "ratio", "donors", colours, "phenocycler"), "plotly")
})

test_that("the distance profile counts one donor's cells in its span and names the rest", {
  profile <- app$pc_distance_profile("C3", "primary")
  cells <- ie_release_table("pc_cells", partition = "C3")
  inside <- cells$signed_dist_islet_um >= app$PC_PROFILE_FROM_UM & cells$signed_dist_islet_um < app$PC_PROFILE_TO_UM
  expect_equal(sum(profile$bins$cells), sum(inside))
  expect_equal(profile$beyond$cells, nrow(cells))
  expect_equal(profile$beyond$outside, sum(cells$signed_dist_islet_um >= app$PC_PROFILE_TO_UM))
  expect_equal(profile$beyond$inside, 0)
  first <- profile$bins[profile$bins$bin == -2, ]
  expect_equal(unique(first$bin_cells), sum(floor(cells$signed_dist_islet_um / 5) == -2))
  labels <- app$pc_cell_labels("primary", unique(profile$bins$label))
  for (view in unname(app$PC_PROFILE_VIEWS)) for (unit in unname(app$PC_PROFILE_UNITS)) {
    expect_s3_class(app$pc_distance_profile_figure(profile, labels, view, unit, "phenocycler"), "plotly")
  }
  expect_s3_class(app$pc_distance_profile_figure(profile, labels[0, ], "composition", "proportion", "phenocycler"),
                  "plotly")
})

test_that("distance profiles distinguish measured zeros, missing distances, and undefined shares", {
  previous <- ie_release()
  withr::defer(ie_release_set(previous))
  root <- .fixture_dataset(tables = c("pc_donors", "pc_donor_composition", "pc_cells"), prepare_tables = function(frames) {
    cells <- frames[["pc_cells.A1"]][1:5, ]
    cells$primary <- c("Alpha", "Beta", "Alpha", "Immune", "Exocrine")
    cells$signed_dist_islet_um <- c(1, 6, 11, 300, NA)
    frames[["pc_cells.A1"]] <- cells
    frames[["pc_cells.B2"]]$signed_dist_islet_um <- NA_real_
    comp <- frames$pc_donor_composition
    states <- comp[comp$donor == "A1" & comp$level == "primary", ][1:2, ]
    states$label <- c("Delta", "Lymphatic")
    states$cells <- c(0, NA)
    states$assessable <- c(TRUE, FALSE)
    frames$pc_donor_composition <- rbind(comp, states)
    frames
  })
  ie_release_boot(data_root = root, config_dir = .app_config_dir)
  profile <- app$pc_distance_profile("A1", "primary")
  bins <- profile$bins
  expect_equal(profile$beyond$measured, 4)
  expect_match(app$pc_distance_profile_state(profile), "Of 4 cells with recorded distances, 3 lie in the displayed span", fixed = TRUE)
  expect_match(app$pc_distance_profile_state(profile), "Cells without a recorded distance: 1.", fixed = TRUE)
  expect_equal(profile$beyond$outside, 1)
  expect_setequal(profile$unavailable, c("Exocrine", "Lymphatic"))
  expect_true(all(is.na(bins$cells[bins$label %in% profile$unavailable])))
  outside <- bins[bins$label %in% c("Immune", "Delta"), ]
  expect_true(all(outside$cells == 0))
  expect_true(all(is.na(outside$class_share_per_um)))
  alpha <- bins[bins$label == "Alpha", ]
  expect_equal(alpha$from_um, seq(-100, 195, by = 5))
  expect_equal(alpha$cells[alpha$bin %in% 0:2], c(1, 0, 1))
  expect_equal(alpha$share_at_distance[alpha$bin %in% 0:2], c(1, 0, 1))
  expect_true(is.na(alpha$share_at_distance[alpha$bin == 3]))
  expect_equal(alpha$class_share_per_um[alpha$bin %in% 0:2], c(0.1, 0, 0.1))
  expect_equal(sum(alpha$class_share_per_um) * app$PC_PROFILE_STEP_UM, 1)
  shown <- traces(app$pc_distance_profile_figure(profile, app$pc_cell_labels("primary", "Alpha"),
                                                 "density", "count", "phenocycler"))[[1]]
  expect_equal(as.numeric(shown$y[shown$x %in% c(2.5, 7.5, 12.5)]), c(1, 0, 1))
  expect_match(shown$text[shown$x == 7.5], "0 of 1 cells")
  none <- app$pc_distance_profile("B2", "primary")
  expect_equal(none$beyond$measured, 0)
  expect_identical(app$pc_distance_profile_state(none), "Donor B2 (Aab+). Distance profile unavailable. No cell has a recorded distance.")
  expect_true(all(is.na(none$bins$cells)))
  expect_true(all(is.na(none$bins$bin_cells)))
})

test_that("the feature heatmap holds one donor's fitted islets and leaves an unavailable feature out", {
  found <- app$pc_feature_values("A1", "marker::core")
  expect_identical(found$islets, 3L)
  expect_identical(sort(unique(found$values$feature)), c("M1", "M2", "M3"))
  expect_true(is.na(found$values$value[found$values$islet_id == "islet-02" & found$values$feature == "M2"]))
  matrix <- app$pc_feature_matrix(found, 10L)
  expect_identical(matrix$features, c("M1", "M2", "M3"))
  expect_identical(nrow(matrix$grid), 30L)
  expect_equal(sum(matrix$grid$islets[matrix$grid$feature == "M1"]), 3)
  expect_equal(sum(matrix$grid$islets[matrix$grid$feature == "M2"]), 2)   # the unmeasured islet is in no mean
  expect_true(all(abs(matrix$grid$z[is.finite(matrix$grid$z)]) <= app$PC_HEATMAP_CLIP))
  expect_true(all(is.na(matrix$grid$mean[matrix$grid$islets == 0])))
  expect_s3_class(app$pc_feature_heatmap_figure(found, matrix, matrix$features, "phenocycler"), "plotly")
  expect_s3_class(app$pc_feature_heatmap_figure(found, matrix, character(0), "phenocycler"), "plotly")
  # donor C3 has no measurement of M3: it is not a row, and its unfitted islet is not binned
  last <- app$pc_feature_values("C3", "marker::peri")
  expect_identical(last$islets, 2L)
  expect_identical(sort(unique(last$values$feature)), c("M1", "M2"))
  classes <- app$pc_feature_values("B2", "class::core")
  shares <- tapply(classes$values$value, classes$values$islet_id, sum)
  expect_equal(as.numeric(shares), rep(1, 3))
  expect_s3_class(app$pc_feature_heatmap_figure(classes, app$pc_feature_matrix(classes, 20L),
                                                unique(classes$values$feature), "phenocycler"), "plotly")
  expect_s3_class(app$pc_feature_heatmap_figure(found, NULL, "M1", "phenocycler"), "plotly")
})

test_that("no per-cell card reads the whole per-cell table or names a donor", {
  files <- list.files(dirname(.find_source("R/00_globals.R")), pattern = "[.]R$", full.names = TRUE)
  for (file in files) {
    code <- paste(sub("#.*$", "", readLines(file, warn = FALSE)), collapse = "\n")
    calls <- regmatches(code, gregexpr("ie_release_table\\(\\s*\"pc_cells\"[^)]*", code))[[1]]
    for (call in calls) expect_match(call, "partition = ", fixed = TRUE, info = basename(file))
  }
})

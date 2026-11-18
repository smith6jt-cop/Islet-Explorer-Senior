# Card: Multi-Feature Heatmap -- features along ONE donor's own ordering of its islets.
#
# The donor is the one chosen on the Trajectory graph card. Its fitted islets are cut into
# equal steps of the donor's own ordering; each row is one feature's mean over the islets of
# each step, standardised across the steps (the Islet Explorer card's method). A feature is
# a marker's mean scaled value over an islet's own cells (`pc_islet_markers`, averaged by
# the exporter from the release's cells) or a class's share of an islet's cells.
# Nothing is pooled across donors and no cohort-wide ordering is read.

PC_HEATMAP_FEATURES <- c(
  "Markers, islet core" = "marker::core", "Markers, peri-islet expansion" = "marker::peri",
  "Classes, islet core" = "class::core", "Classes, peri-islet expansion" = "class::peri")
PC_HEATMAP_BINS <- c("10" = "10", "20" = "20", "30" = "30")
PC_HEATMAP_CLIP <- 2.5

#' One row per fitted islet and feature of one donor: the islet's place in the donor's own
#' ordering and the feature's value (NA where the release holds none).
pc_feature_values <- function(donor, features) {
  part <- strsplit(features, "::", fixed = TRUE)[[1]]
  points <- ie_release_table("pc_trajectory_points", columns = c("islet_id", "donor", "graph_dpt", "graph_exclusion"),
                             where = "donor = ?", params = list(donor))
  stopifnot("a feature heatmap holds one donor" = length(unique(points$donor)) <= 1L)
  fitted <- points[(is.na(points$graph_exclusion) | !nzchar(points$graph_exclusion)) & is.finite(points$graph_dpt), ]
  if (identical(part[[1]], "marker")) {
    rows <- ie_release_table("pc_islet_markers", columns = c("islet_id", "marker", "n_measured", "mean_scaled"),
                             where = "donor = ? AND region = ?", params = list(donor, part[[2]]))
    values <- data.frame(islet_id = rows$islet_id, feature = rows$marker, value = rows$mean_scaled,
                         stringsAsFactors = FALSE)
  } else {
    rows <- ie_release_table("pc_islet_composition", columns = c("islet_id", "phenotype", "cells"),
                             where = "donor = ? AND region = ?", params = list(donor, part[[2]]))
    total <- tapply(rows$cells, rows$islet_id, sum)[rows$islet_id]
    values <- data.frame(islet_id = rows$islet_id, feature = rows$phenotype,
                         value = ifelse(total > 0, rows$cells / total, NA_real_), stringsAsFactors = FALSE)
  }
  values <- values[values$islet_id %in% fitted$islet_id, , drop = FALSE]
  values$ordering <- fitted$graph_dpt[match(values$islet_id, fitted$islet_id)]
  list(donor = donor, kind = part[[1]], region = part[[2]], values = values, islets = nrow(fitted))
}

#' The feature-by-step table behind the figure: each feature's mean over the islets of each
#' step of the ordering, and that mean standardised across the feature's steps and clipped.
pc_feature_matrix <- function(found, n_bins) {
  values <- found$values[is.finite(found$values$value), , drop = FALSE]
  if (!nrow(values)) return(NULL)
  breaks <- seq(0, 1, length.out = n_bins + 1L)
  span <- range(found$values$ordering)
  position <- if (diff(span) > 0) (values$ordering - span[1]) / diff(span) else rep(0, nrow(values))
  values$bin <- findInterval(position, breaks, rightmost.closed = TRUE)
  key <- paste(values$feature, values$bin, sep = "\r")
  mean_of <- tapply(values$value, key, mean)
  n_of <- tapply(values$value, key, length)
  features <- sort(unique(values$feature))
  grid <- expand.grid(bin = seq_len(n_bins), feature = features, stringsAsFactors = FALSE)
  at <- paste(grid$feature, grid$bin, sep = "\r")
  grid$mean <- as.numeric(mean_of[at])
  grid$islets <- as.integer(n_of[at])
  grid$islets[is.na(grid$islets)] <- 0L
  grid$z <- stats::ave(grid$mean, grid$feature, FUN = function(v) {
    ok <- is.finite(v)
    if (sum(ok) < 2L) return(rep(NA_real_, length(v)))
    spread <- stats::sd(v[ok])
    if (!is.finite(spread) || spread == 0) spread <- 1
    pmax(-PC_HEATMAP_CLIP, pmin(PC_HEATMAP_CLIP, (v - mean(v[ok])) / spread))
  })
  grid$from <- span[1] + breaks[grid$bin] * diff(span)
  grid$to <- span[1] + breaks[grid$bin + 1L] * diff(span)
  list(grid = grid, features = features, n_bins = n_bins, span = span)
}

pc_feature_heatmap_figure <- function(found, matrix, shown, release_key) {
  if (is.null(matrix)) return(plotly_islet_empty("The release holds no value of these features for this donor's fitted islets"))
  features <- intersect(matrix$features, shown)
  if (!length(features)) return(plotly_islet_empty("No feature is ticked"))
  grid <- matrix$grid[matrix$grid$feature %in% features, , drop = FALSE]
  display <- if (identical(found$kind, "class")) domain_label_display(features) else features
  cell <- function(v) matrix(v[order(match(grid$feature, features), grid$bin)], nrow = length(features), byrow = TRUE)
  value <- if (identical(found$kind, "class")) {
    paste0(formatC(100 * grid$mean, format = "fg", digits = 3), "% of the islet's cells")
  } else paste0("mean scaled value ", formatC(grid$mean, format = "fg", digits = 3))
  hover <- paste0(rep(display, each = 1L)[match(grid$feature, features)], "<br>ordering ",
                  formatC(grid$from, format = "f", digits = 2), " to ", formatC(grid$to, format = "f", digits = 2),
                  ": ", grid$islets, ifelse(grid$islets == 1L, " islet", " islets"), "<br>",
                  ifelse(grid$islets > 0L, paste0(value, "<br>standardised across the steps: ",
                                                  formatC(grid$z, format = "f", digits = 2)),
                         "no islet with a value in this step: unavailable"))
  x <- (matrix$grid$from[seq_len(matrix$n_bins)] + matrix$grid$to[seq_len(matrix$n_bins)]) / 2
  p <- plotly::plot_ly(
    x = x, y = display, z = cell(grid$z), type = "heatmap", text = cell(hover), hoverinfo = "text",
    zmin = -PC_HEATMAP_CLIP, zmax = PC_HEATMAP_CLIP, xgap = 1, ygap = 1,
    colorscale = list(list(0, "#2166ac"), list(0.5, "#f7f7f7"), list(1, "#b2182b")),
    colorbar = list(len = 0.6, thickness = 10, tickfont = list(size = 10),
                    title = list(text = "Standardised<br>across steps", font = list(size = 11))))
  fonts <- plotly_islet_fonts()
  p$x$layout$height <- 190 + 17 * length(features)
  p <- plotly::layout(
    p, font = list(size = 12, family = fonts$global$family),
    xaxis = list(title = paste0("Donor ", found$donor, ": its own ordering (0 = its root islet)"),
                 tickfont = list(size = 11), showgrid = FALSE, zeroline = FALSE, fixedrange = TRUE),
    yaxis = list(title = "", categoryorder = "array", categoryarray = rev(display), tickfont = list(size = 10),
                 automargin = TRUE, showgrid = FALSE, fixedrange = TRUE),
    margin = list(t = 20, b = 100, l = 60, r = 20))
  ie_release_stamp(plotly_islet_config(p, "multi_feature_heatmap"), release_key, below = 82)
}

card_pc_feature_heatmap_ui <- function(ns, card) {
  id <- "pc_feature_heatmap"
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Features", selectInput(ns(paste0(id, "_features")), NULL, choices = PC_HEATMAP_FEATURES)),
        ie_field("Steps of the ordering", ie_segmented(ns(paste0(id, "_bins")), PC_HEATMAP_BINS, selected = "20"))),
    tags$details(class = "ie-card-include", tags$summary("Include features"),
                 uiOutput(ns(paste0(id, "_include_ui")))),
    uiOutput(ns(paste0(id, "_state"))),
    plotlyOutput(ns(paste0(id, "_plot")), height = "auto"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("The donor chosen on the Trajectory graph card. Its fitted islets are cut into equal steps",
            "of the donor's own ordering. Each row is one feature: its mean over the islets of each",
            "step, standardised across the row's steps and clipped at ±2.5. A row shows where along",
            "the ordering the feature is above or below its own average; rows cannot be compared in size."),
      paste("A marker feature is the mean of the release's scaled values over the admitted cells of an",
            "islet's core, or of its peri-islet expansion, that have a value. A cell without a value is",
            "in no mean, and a marker the donor has no measurement of is not a row: unavailable, not",
            "zero. A cell in the expansions of two or more islets is in no islet's expansion mean."),
      paste("A class feature is the class's share of the islet's cells in that region, from the",
            "release's counts; expansion counts are memberships."),
      paste("A step with no islet is blank. The classes of an islet's cells are what the ordering was",
            "fitted on, so a class row following the ordering is expected and is not a finding."),
      domain_glossary("trajectory_reading"),
      domain_glossary("fitted_islet")
    ), tags$p))
  )
}

card_pc_feature_heatmap_server <- function(input, output, session, card, ctx) {
  id <- "pc_feature_heatmap"
  donor <- reactive({
    choices <- unname(pc_trajectory_donors())
    chosen <- ctx$shared$trajectory_donor
    if (is.null(chosen) || !(chosen %in% choices)) choices[[1]] else chosen
  })
  features <- reactive(.pc_pick(input[[paste0(id, "_features")]], unname(PC_HEATMAP_FEATURES)))
  n_bins <- reactive(as.integer(.pc_pick(input[[paste0(id, "_bins")]], unname(PC_HEATMAP_BINS), "20")))
  found <- reactive(pc_feature_values(donor(), features()))
  matrix <- reactive(pc_feature_matrix(found(), n_bins()))
  available <- reactive(if (is.null(matrix())) character(0) else matrix()$features)
  output[[paste0(id, "_include_ui")]] <- renderUI({
    names <- available()
    shown <- if (identical(found()$kind, "class")) domain_label_display(names) else names
    checkboxGroupInput(session$ns(paste0(id, "_include")), NULL, inline = TRUE,
                       choices = stats::setNames(names, shown), selected = names)
  })
  outputOptions(output, paste0(id, "_include_ui"), suspendWhenHidden = FALSE)
  shown <- reactive({
    chosen <- input[[paste0(id, "_include")]]
    if (is.null(chosen) || !islet_valid_choice_vector(chosen, available(), "card_choice_invalid")) available() else chosen
  })

  output[[paste0(id, "_state")]] <- renderUI({
    f <- found()
    tags$p(class = "ie-card-sub", paste0(
      "Donor ", f$donor, " (", pc_donor_status(f$donor), "): ", .pc_count(f$islets), " fitted islets in ",
      n_bins(), " steps of its own ordering; ", length(intersect(available(), shown())), " of ",
      length(available()), " features shown.",
      if (identical(f$kind, "marker")) " A marker this donor has no measurement of is not listed." else ""))
  })
  output[[paste0(id, "_plot")]] <- renderPlotly({
    ie_plot_theme(pc_feature_heatmap_figure(found(), matrix(), shown(), card$release), ctx$theme())
  })
  output[[paste0(id, "_csv")]] <- downloadHandler(
    filename = function() "multi_feature_heatmap_one_donor.csv",
    content = function(file) {
      m <- matrix()
      out <- if (is.null(m)) NULL else {
        g <- m$grid[m$grid$feature %in% shown(), , drop = FALSE]
        data.frame(donor = found()$donor, feature = g$feature, ordering_from = g$from, ordering_to = g$to,
                   islets = g$islets, mean = g$mean, standardised = g$z, stringsAsFactors = FALSE)
      }
      write_islet_csv(file, out, ie_release_csv_header(
        utils::modifyList(card, list(unit = "step of one donor's own ordering x feature")),
        paste0("Features: ", names(PC_HEATMAP_FEATURES)[match(features(), PC_HEATMAP_FEATURES)]),
        "standardised: the mean, standardised across the feature's steps and clipped at ±2.5.",
        "An empty mean: no islet with a value in that step. Unavailable, not zero."))
    }
  )
}

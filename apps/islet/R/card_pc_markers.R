# Cards: Marker signatures, and Marker availability.
#
# Marker signatures: ONE donor per view. Rows are the classes of one level of the release's
# hierarchy, columns the markers the release holds for that donor. Dot plot: dot size is the
# fraction of the class's cells positive, colour the mean scaled intensity. Heatmap: the mean
# scaled intensity, each marker scaled across the classes shown, so a dim marker and a bright
# one are both readable. A marker the donor has no measurement of is not a column: it is
# unavailable, never a zero.
#
# Marker availability: donor by marker, which markers the release holds a measurement of in
# each donor. A marker not shared by every donor carries no comparison between donors.

.pc_marker_levels <- function(card) {
  declared <- domain_label_levels(card$release)
  present <- unique(ie_release_table("pc_donor_markers", columns = "level")$level)
  Filter(function(level) level$level %in% present, declared)
}

pc_marker_donors <- function() {
  donors <- ie_release_table("pc_donors")
  ids <- ie_donor_order(donors$donor, donors$disease)
  status <- as.character(domain_status_level(donors$disease[match(ids, donors$donor)]))
  stats::setNames(ids, paste0(ids, " (", status, ")"))
}

#' One donor's class-by-marker rows at one level, in the level's declared class order.
pc_marker_rows <- function(donor, level_entry) {
  rows <- ie_release_table("pc_donor_markers", where = "donor = ? AND level = ?",
                           params = list(donor, level_entry$level))
  stopifnot("a marker signature view holds one donor" = length(unique(rows$donor)) <= 1L)
  labels <- intersect(domain_label_set(level_entry$set)$name, unique(rows$label))
  rows <- rows[rows$label %in% labels, , drop = FALSE]
  rows$label <- factor(rows$label, levels = labels)
  rows$marker <- factor(rows$marker, levels = sort(unique(rows$marker)))
  rows <- rows[order(rows$label, rows$marker), , drop = FALSE]
  # Each marker on its own scale across the classes shown.
  span <- function(v) {
    r <- range(v, na.rm = TRUE)
    if (!all(is.finite(r)) || r[2] <= r[1]) return(rep(0, length(v)))
    (v - r[1]) / (r[2] - r[1])
  }
  rows$mean_within_marker <- stats::ave(rows$mean_scaled, rows$marker, FUN = span)
  rows
}

.pc_marker_hover <- function(rows, donor) {
  paste0("Donor ", donor, "<br>", domain_label_display(as.character(rows$label)), " · ", rows$marker,
         "<br>Positive: ", formatC(100 * rows$positive_fraction, format = "f", digits = 1), "% (",
         format(rows$n_positive, big.mark = ","), " of ", format(rows$n_measured, big.mark = ","),
         " measured cells)<br>Mean scaled intensity: ", formatC(rows$mean_scaled, format = "f", digits = 3))
}

pc_marker_signature_figure <- function(rows, donor, measure, release_key) {
  if (!nrow(rows)) return(plotly_islet_empty("The release holds no marker row for this donor at this level"))
  labels <- levels(rows$label)
  markers <- levels(rows$marker)
  display <- domain_label_display(labels)
  hover <- .pc_marker_hover(rows, donor)
  bar <- list(len = 0.8, thickness = 10, tickfont = list(size = 10))
  if (identical(measure, "heatmap")) {
    grid <- function(v) matrix(v[match(paste(rep(labels, each = length(markers)), rep(markers, length(labels))),
                                       paste(rows$label, rows$marker))],
                               nrow = length(labels), byrow = TRUE)
    p <- plotly::plot_ly(
      x = markers, y = display, z = grid(rows$mean_within_marker), type = "heatmap",
      text = grid(hover), hoverinfo = "text", colorscale = "Viridis", zmin = 0, zmax = 1,
      xgap = 1, ygap = 1,
      colorbar = c(bar, list(title = list(text = "Mean,<br>per marker", font = list(size = 11)),
                             tickmode = "array", tickvals = c(0, 1), ticktext = c("lowest", "highest"))))
  } else {
    p <- plotly::plot_ly(
      x = as.character(rows$marker), y = domain_label_display(as.character(rows$label)),
      type = "scatter", mode = "markers", text = hover, hoverinfo = "text",
      marker = list(size = 3 + 13 * sqrt(pmax(rows$positive_fraction, 0)), color = rows$mean_scaled,
                    colorscale = "Viridis", cmin = 0, showscale = TRUE, line = list(width = 0),
                    colorbar = c(bar, list(title = list(text = "Mean scaled<br>intensity",
                                                        font = list(size = 11))))))
  }
  fonts <- plotly_islet_fonts()
  p$x$layout$height <- 170 + 26 * length(labels)
  p <- plotly::layout(
    p, font = list(size = 12, family = fonts$global$family),
    xaxis = list(title = "", categoryorder = "array", categoryarray = markers, tickangle = -90,
                 tickfont = list(size = 10), showgrid = FALSE, fixedrange = TRUE),
    yaxis = list(title = "", categoryorder = "array", categoryarray = rev(display),
                 tickfont = list(size = 11), automargin = TRUE, showgrid = FALSE, fixedrange = TRUE),
    margin = list(t = 20, b = 130, l = 60, r = 20))
  ie_release_stamp(plotly_islet_config(p, "marker_signatures"), release_key, below = 112)
}

card_pc_marker_signatures_ui <- function(ns, card) {
  levels <- .pc_marker_levels(card)
  choices <- stats::setNames(vapply(levels, `[[`, "", "level"), vapply(levels, `[[`, "", "display"))
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Donor", selectInput(ns("pc_marker_signatures_donor"), NULL, choices = pc_marker_donors())),
        ie_field("Level", ie_segmented(ns("pc_marker_signatures_level"), choices)),
        ie_field("Show", ie_segmented(ns("pc_marker_signatures_measure"),
                                      c("Dot plot" = "dotplot", "Heatmap" = "heatmap")))),
    uiOutput(ns("pc_marker_signatures_state")),
    plotlyOutput(ns("pc_marker_signatures_plot"), height = "auto"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("One donor at a time. Rows are that donor's classes at the chosen level; columns are the",
            "markers the release holds a measurement of in that donor. A marker the donor has no",
            "measurement of is not a column: it is unavailable, not a zero."),
      paste("Dot plot: the dot grows with the fraction of the class's cells that are positive for the",
            "marker; its colour is the mean scaled intensity. Heatmap: the mean scaled intensity, each",
            "marker scaled from its lowest to its highest class among the classes shown."),
      paste("A class is named by the release's typing, which uses these markers. The card describes",
            "the classes; it does not test them."),
      domain_glossary("admitted_cell")
    ), tags$p))
  )
}

card_pc_marker_signatures_server <- function(input, output, session, card, ctx) {
  levels <- .pc_marker_levels(card)
  level_keys <- vapply(levels, `[[`, "", "level")
  donors <- pc_marker_donors()
  pick <- function(value, allowed) {
    if (!islet_valid_scalar_choice(value, allowed, "card_choice_invalid")) allowed[[1]] else value
  }
  donor <- reactive(pick(input$pc_marker_signatures_donor, unname(donors)))
  entry <- reactive(levels[[match(pick(input$pc_marker_signatures_level, level_keys), level_keys)]])
  measure <- reactive(pick(input$pc_marker_signatures_measure, c("dotplot", "heatmap")))
  rows <- reactive(pc_marker_rows(donor(), entry()))

  output$pc_marker_signatures_state <- renderUI({
    r <- rows()
    all_markers <- length(unique(ie_release_table("pc_donor_markers", columns = "marker")$marker))
    tags$p(class = "ie-card-sub", paste0(
      "Donor ", donor(), ": ", nlevels(r$label), " classes, ", nlevels(r$marker), " of the release's ",
      all_markers, " markers measured in this donor."))
  })

  output$pc_marker_signatures_plot <- renderPlotly({
    ie_plot_theme(pc_marker_signature_figure(rows(), donor(), measure(), card$release), ctx$theme())
  })

  output$pc_marker_signatures_csv <- downloadHandler(
    filename = function() paste0("marker_signatures_", entry()$level, "_one_donor.csv"),
    content = function(file) {
      r <- rows()
      out <- data.frame(
        donor = r$donor, donor_status = as.character(domain_status_level(r$disease)), level = r$level,
        label = as.character(r$label), label_display = domain_label_display(as.character(r$label)),
        marker = as.character(r$marker), n_measured = r$n_measured, n_positive = r$n_positive,
        positive_fraction = r$positive_fraction, mean_scaled = r$mean_scaled, stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        card, paste0("One donor; level: ", entry()$display),
        "A marker with no row for this donor is unavailable, not zero."))
    }
  )
}

# ---- Marker availability ---------------------------------------------------

#' Donor by marker: TRUE where the release holds a measurement of the marker in the donor.
pc_marker_availability <- function() {
  pairs <- unique(ie_release_table("pc_donor_markers", columns = c("donor", "marker")))
  donors <- ie_release_table("pc_donors")
  ids <- ie_donor_order(donors$donor, donors$disease)
  markers <- sort(unique(pairs$marker))
  grid <- expand.grid(donor = ids, marker = markers, stringsAsFactors = FALSE)
  grid$measured <- paste(grid$donor, grid$marker) %in% paste(pairs$donor, pairs$marker)
  grid$status <- as.character(domain_status_level(donors$disease[match(grid$donor, donors$donor)]))
  shared <- tapply(grid$measured, grid$marker, all)
  grid$shared_by_all <- unname(shared[grid$marker])
  grid
}

pc_marker_availability_figure <- function(grid, status_colors, release_key) {
  if (!nrow(grid)) return(plotly_islet_empty("The release holds no marker row"))
  donors <- unique(grid$donor)
  # Markers every donor has first, then the rest, each alphabetical.
  markers <- unique(grid$marker[order(!grid$shared_by_all, grid$marker)])
  row_names <- paste0(donors, " (", grid$status[match(donors, grid$donor)], ")")
  grid$y <- row_names[match(grid$donor, donors)]
  p <- plotly::plot_ly()
  for (status in domain_group_levels()) {
    part <- grid[grid$measured & grid$status == status, , drop = FALSE]
    if (!nrow(part)) next
    p <- plotly::add_trace(
      p, x = part$marker, y = part$y, type = "scatter", mode = "markers", name = status,
      hoverinfo = "text", text = paste0("Donor ", part$donor, " · ", part$marker, "<br>measured"),
      marker = list(symbol = "square", size = 9, color = unname(status_colors[status])))
  }
  missing <- grid[!grid$measured, , drop = FALSE]
  if (nrow(missing)) {
    p <- plotly::add_trace(
      p, x = missing$marker, y = missing$y, type = "scatter", mode = "markers",
      name = "Unavailable — not a zero", hoverinfo = "text",
      text = paste0("Donor ", missing$donor, " · ", missing$marker,
                    "<br>the release holds no measurement: unavailable, not a zero"),
      marker = list(symbol = "x-thin-open", size = 6, color = IE_MUTED, line = list(width = 1)))
  }
  n_shared <- sum(tapply(grid$shared_by_all, grid$marker, all))
  shapes <- if (n_shared > 0 && n_shared < length(markers)) list(list(
    type = "line", xref = "x", yref = "paper", x0 = n_shared - 0.5, x1 = n_shared - 0.5, y0 = 0, y1 = 1,
    line = list(color = IE_RULE, width = 1, dash = "dot"))) else list()
  fonts <- plotly_islet_fonts()
  p$x$layout$height <- 210 + 17 * length(donors)
  p <- plotly::layout(
    p, shapes = shapes, font = list(size = 12, family = fonts$global$family),
    xaxis = list(title = "", categoryorder = "array", categoryarray = markers, tickangle = -90,
                 tickfont = list(size = 10), showgrid = FALSE, fixedrange = TRUE),
    yaxis = list(title = "", categoryorder = "array", categoryarray = rev(row_names),
                 tickfont = list(size = 10), automargin = TRUE, showgrid = FALSE, fixedrange = TRUE),
    legend = list(orientation = "h", y = 1.02, yanchor = "bottom", title = list(text = "")),
    margin = list(t = 40, b = 130, l = 60, r = 20))
  ie_release_stamp(plotly_islet_config(p, "marker_availability"), release_key, below = 112)
}

card_pc_marker_availability_ui <- function(ns, card) {
  ie_card(
    card, ns,
    uiOutput(ns("pc_marker_availability_state")),
    plotlyOutput(ns("pc_marker_availability_plot"), height = "auto"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("A square: the release holds a measurement of that marker in that donor. A cross: it holds",
            "none, so the marker is unavailable for the donor. That is not a zero and not a negative."),
      paste("Markers every donor has are to the left of the dotted line. A marker to its right is not",
            "shared by the whole cohort; it describes the donors that have it and carries no comparison",
            "between donors.")
    ), tags$p))
  )
}

card_pc_marker_availability_server <- function(input, output, session, card, ctx) {
  grid <- reactive(pc_marker_availability())
  output$pc_marker_availability_state <- renderUI({
    g <- grid()
    per_donor <- tapply(g$measured, g$donor, sum)
    n_shared <- sum(tapply(g$shared_by_all, g$marker, all))
    tags$p(class = "ie-card-sub", paste0(
      length(unique(g$marker)), " markers in the release; ", n_shared, " are measured in every one of the ",
      length(per_donor), " donors. A donor has between ", min(per_donor), " and ", max(per_donor), "."))
  })
  output$pc_marker_availability_plot <- renderPlotly({
    ie_plot_theme(pc_marker_availability_figure(grid(), ctx$status_colors(), card$release), ctx$theme())
  })
  output$pc_marker_availability_csv <- downloadHandler(
    filename = function() "marker_availability.csv",
    content = function(file) {
      g <- grid()
      out <- data.frame(donor = g$donor, donor_status = g$status, marker = g$marker,
                        state = ifelse(g$measured, "measured", "unavailable"),
                        measured_in_every_donor = g$shared_by_all, stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        card, "One row per donor and marker.", "unavailable is not zero."))
    }
  )
}

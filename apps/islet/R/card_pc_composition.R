# Card: Composition -- the proportion of each class in each donor, by donor status.
#
# One mark is one donor. Each class has its own panel and its own scale, starting at zero, so
# a class that is 0.03 % of cells and one that is 86 % are both readable. The level selector
# walks the release's own hierarchy; the denominator is the level's parent and is printed.
# A proportion the release records as unavailable is drawn as a cross on the baseline and
# named in the hover text. It is never drawn as a zero.

.pc_composition_levels <- function(card) {
  declared <- domain_label_levels(card$release)
  present <- unique(ie_release_table("pc_donor_composition")$level)
  Filter(function(level) level$level %in% present, declared)
}

card_pc_composition_ui <- function(ns, card) {
  levels <- .pc_composition_levels(card)
  choices <- stats::setNames(vapply(levels, `[[`, "", "level"), vapply(levels, `[[`, "", "display"))
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Level", ie_segmented(ns("pc_composition_level"), choices))),
    uiOutput(ns("pc_composition_denominator")),
    plotlyOutput(ns("pc_composition_plot"), height = "auto"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      domain_glossary("donor_unit"),
      paste("Each panel has its own scale, starting at zero. A cross on the baseline is a proportion",
            "the release records as unavailable for that donor, with the reason in the hover text; it",
            "is not a zero. An open circle is a measurement the release records as not comparable",
            "across donors."),
      domain_glossary("admitted_cell")
    ), tags$p))
  )
}

#' Rows of one level, ready to draw: one per donor and label.
pc_composition_rows <- function(level) {
  rows <- ie_release_table("pc_donor_composition")
  rows <- rows[rows$level == level, , drop = FALSE]
  rows$status <- domain_status_level(rows$disease)
  measured <- rows$assessable & is.finite(rows$cells) & is.finite(rows$fraction_parent)
  rows$state <- ifelse(!measured, "Unavailable",
                       ifelse(!rows$comparable, "Measured, not comparable across donors",
                              ifelse(rows$cells == 0, "Measured zero", "Measured")))
  rows$percent <- ifelse(measured, 100 * rows$fraction_parent, NA_real_)
  rows
}

# Where a donor sits inside its status column: a fixed spread by donor order, so the same
# donor is in the same place at every level and after every redraw.
.pc_spread <- function(n) if (n <= 1L) 0 else seq(-0.22, 0.22, length.out = n)

pc_composition_figure <- function(rows, level_entry, status_colors, release_key) {
  if (!nrow(rows)) return(plotly_islet_empty("The release holds no row at this level"))
  set <- domain_label_set(level_entry$set)
  labels <- intersect(set$name, unique(rows$label))
  statuses <- domain_group_levels()
  rows$status <- as.character(rows$status)
  rows <- rows[rows$label %in% labels & rows$status %in% statuses, , drop = FALSE]
  rows <- rows[order(rows$status, rows$donor), , drop = FALSE]
  rows$x <- match(rows$status, statuses) +
    stats::ave(seq_len(nrow(rows)), rows$label, rows$status, FUN = function(i) .pc_spread(length(i)))
  rows$text <- paste0(
    "Donor ", rows$donor, " (", rows$status, ")<br>", domain_label_display(rows$label), ": ",
    ifelse(is.na(rows$percent), "unavailable — not a zero",
           paste0(formatC(rows$percent, format = "g", digits = 3), "% of ", level_entry$of,
                  " (", format(round(rows$cells), big.mark = ","), " of ",
                  format(rows$parent_cells, big.mark = ","), ")")),
    ifelse(rows$state %in% c("Measured", "Unavailable"), "", paste0("<br>", rows$state)),
    ifelse(nzchar(rows$reason), paste0("<br>", vapply(rows$reason, function(r)
      paste(strwrap(r, 70), collapse = "<br>"), "")), "")
  )
  legend_seen <- character(0)
  panels <- lapply(labels, function(label) {
    part <- rows[rows$label == label, , drop = FALSE]
    p <- plotly::plot_ly()
    add <- function(p, data, name, group, marker) {
      if (!nrow(data)) return(p)
      first <- !(group %in% legend_seen)
      legend_seen <<- union(legend_seen, group)
      plotly::add_trace(p, data = data, x = ~x, y = ~y, type = "scatter", mode = "markers",
                        name = name, legendgroup = group, showlegend = first, marker = marker,
                        text = ~text, hoverinfo = "text")
    }
    measured <- part[!is.na(part$percent), , drop = FALSE]
    measured$y <- measured$percent
    for (status in statuses) {
      colour <- unname(status_colors[status])
      comparable <- measured$status == status & measured$state != "Measured, not comparable across donors"
      p <- add(p, measured[comparable, , drop = FALSE], status, status,
               list(size = 8, color = colour, opacity = 0.9))
    }
    odd <- measured[measured$state == "Measured, not comparable across donors", , drop = FALSE]
    p <- add(p, odd, "Measured, not comparable across donors", "not_comparable",
             list(size = 9, symbol = "circle-open", color = IE_INK, line = list(width = 1.5)))
    missing <- part[is.na(part$percent), , drop = FALSE]
    missing$y <- rep(0, nrow(missing))
    p <- add(p, missing, "Unavailable — not a zero", "unavailable",
             list(size = 8, symbol = "x-thin-open", color = IE_MUTED, line = list(width = 1.5)))
    medians <- if (nrow(measured)) tapply(measured$percent, measured$status, stats::median) else numeric(0)
    segments <- lapply(names(medians), function(status) {
      at <- match(status, statuses)
      list(type = "line", x0 = at - 0.32, x1 = at + 0.32, y0 = medians[[status]], y1 = medians[[status]],
           xref = "x", yref = "y", line = list(color = IE_INK, width = 1.5))
    })
    plotly::layout(
      p, shapes = segments,
      xaxis = list(tickmode = "array", tickvals = seq_along(statuses), ticktext = statuses,
                   range = c(0.4, length(statuses) + 0.6), zeroline = FALSE, showgrid = FALSE,
                   tickfont = list(size = 11), fixedrange = TRUE),
      yaxis = list(rangemode = "tozero", ticksuffix = "%", tickformat = "~g", zeroline = TRUE,
                   tickfont = list(size = 11), automargin = TRUE),
      annotations = list(list(text = domain_label_display(label), x = 0.5, y = 1, xref = "paper",
                              yref = "paper", xanchor = "center", yanchor = "bottom",
                              showarrow = FALSE, font = list(size = 13))))
  })
  ncol <- min(4L, length(panels))
  nrow <- ceiling(length(panels) / ncol)
  p <- plotly::subplot(panels, nrows = nrow, margin = c(0.035, 0.035, 0.07, 0.07))
  fonts <- plotly_islet_fonts()
  p$x$layout$height <- 90 + 240 * nrow
  p <- plotly::layout(p, font = list(size = 12, family = fonts$global$family),
                      legend = list(orientation = "h", y = -0.08, title = list(text = "")),
                      margin = list(t = 40, b = 80, l = 50, r = 20))
  ie_release_stamp(plotly_islet_config(p, "composition"), release_key, below = 58)
}

card_pc_composition_server <- function(input, output, session, card, ctx) {
  levels <- .pc_composition_levels(card)
  level_keys <- vapply(levels, `[[`, "", "level")
  level <- reactive({
    value <- input$pc_composition_level
    if (!islet_valid_scalar_choice(value, level_keys, "card_choice_invalid")) return(level_keys[[1]])
    value
  })
  entry <- reactive(levels[[match(level(), level_keys)]])
  rows <- reactive(pc_composition_rows(level()))

  output$pc_composition_denominator <- renderUI({
    r <- rows()
    n_donors <- length(unique(r$donor))
    n_unavailable <- sum(r$state == "Unavailable")
    tags$p(class = "ie-card-sub",
           paste0("Each point is one donor (", n_donors, " donors). Proportion of ", entry()$of,
                  "; the line is the median of the donors with a measurement."),
           if (n_unavailable) paste0(" ", n_unavailable, " donor × class proportions are unavailable."))
  })

  output$pc_composition_plot <- renderPlotly({
    ie_plot_theme(pc_composition_figure(rows(), entry(), ctx$status_colors(), card$release), ctx$theme())
  })

  output$pc_composition_csv <- downloadHandler(
    filename = function() paste0("composition_", level(), ".csv"),
    content = function(file) {
      r <- rows()
      out <- data.frame(
        donor = r$donor, donor_status = as.character(r$status), level = r$level, label = r$label,
        label_display = domain_label_display(r$label), cells = r$cells, parent_cells = r$parent_cells,
        percent_of_parent = r$percent, state = as.character(r$state), availability = r$availability,
        reason = r$reason, stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        card, paste0("Level: ", entry()$display, "; percent_of_parent is the proportion of ", entry()$of),
        "An empty percent_of_parent is unavailable, not zero."))
    }
  )
}

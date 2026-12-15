# Cards: Plot, left and right -- one islet measure, seven ways of looking at it.
#
# The plot types are those of the Islet Explorer Plot cards (CODEX app/shiny_app/R/plot_types.R
# and plot_figures.R), rebuilt on the display dataset. What changed with the data and the rules
# of this app:
#   - every type shows islets within their donor, or one mark per donor; the cumulative
#     distribution is one curve per donor, and the density contours give each donor equal weight;
#   - no test output is drawn;
#   - an islet with no value for the measure is counted and named as unavailable, never drawn
#     as a zero.
# A class proportion is that class's cells over the cells of all classes in the same region of
# the same islet, from the release's counts. Peri-islet counts are memberships.

PC_PLOT_TYPES <- c(
  "Against diameter"         = "diameter",
  "By donor"                 = "status",
  "Donor medians"            = "donor_medians",
  "Cumulative distribution"  = "ecdf",
  "One curve per donor"      = "donor_curves",
  "Against another measure"  = "xy",
  "Density against diameter" = "density"
)

PC_PLOT_OBJECT_MEASURES <- list(
  list(key = "combined_immune_per_mm2", label = "Immune density, core + peri-islet (per mm²)", density = TRUE),
  list(key = "core_immune_per_mm2",     label = "Immune density, core (per mm²)",              density = TRUE),
  list(key = "peri_immune_per_mm2",     label = "Immune density, peri-islet expansion (per mm²)", density = TRUE),
  list(key = "diameter_um",             label = "Diameter (µm)",                               density = FALSE),
  list(key = "n_core",                  label = "Core cells",                                  density = FALSE),
  list(key = "n_peri",                  label = "Peri-islet cell memberships",                 density = FALSE)
)

#' The diameter of a circle with the islet core's area.
pc_plot_diameter <- function(area_um2) 2 * sqrt(area_um2 / pi)

#' The measures a Plot card offers, as option groups for a select input.
pc_plot_measure_choices <- function() {
  islets <- names(ie_release_table("pc_islets"))
  object <- Filter(function(m) m$key %in% c(islets, "diameter_um"), PC_PLOT_OBJECT_MEASURES)
  classes <- domain_label_set("pc_islet_class")$name
  classes <- intersect(classes, unique(ie_release_table("pc_islet_composition", columns = "phenotype")$phenotype))
  display <- domain_label_display(classes)
  list(
    "Islet" = stats::setNames(vapply(object, `[[`, "", "key"), vapply(object, `[[`, "", "label")),
    "Core proportion" = stats::setNames(paste0("core::", classes), paste0(display, " (% of core cells)")),
    "Peri-islet proportion" = stats::setNames(paste0("peri::", classes),
                                              paste0(display, " (% of peri-islet memberships)"))
  )
}

pc_plot_measure_label <- function(key) {
  choices <- unlist(unname(pc_plot_measure_choices()))
  names(choices)[match(key, choices)]
}

#' One value per islet for `measure` (NA where the release holds none), in pc_islets row order.
pc_plot_values <- function(islets, measure) {
  if (identical(measure, "diameter_um")) return(pc_plot_diameter(islets$core_area_um2))
  if (!grepl("::", measure, fixed = TRUE)) {
    value <- as.numeric(islets[[measure]])
    if (grepl("_immune_per_mm2$", measure) && "density_eligible" %in% names(islets)) {
      value[!islets$density_eligible] <- NA_real_
    }
    return(value)
  }
  part <- strsplit(measure, "::", fixed = TRUE)[[1]]
  rows <- ie_release_table("pc_islet_composition", columns = c("islet_id", "phenotype", "cells"),
                           where = "region = ?", params = list(part[[1]]))
  total <- tapply(rows$cells, rows$islet_id, sum)
  mine <- rows[rows$phenotype == part[[2]], , drop = FALSE]
  cells <- mine$cells[match(islets$islet_id, mine$islet_id)]
  all_cells <- unname(total[islets$islet_id])
  ifelse(is.finite(all_cells) & all_cells > 0 & is.finite(cells), 100 * cells / all_cells, NA_real_)
}

#' The rows a Plot card draws: one per islet, with its donor, status, diameter and value.
pc_plot_rows <- function(measure, x_measure = NULL) {
  islets <- ie_release_table("pc_islets")
  rows <- data.frame(
    islet_id = islets$islet_id, donor = islets$donor,
    status = as.character(domain_status_level(islets$disease)),
    diameter = pc_plot_diameter(islets$core_area_um2), value = pc_plot_values(islets, measure),
    stringsAsFactors = FALSE)
  if (!is.null(x_measure)) rows$x <- pc_plot_values(islets, x_measure)
  rows
}

#' One row per donor: status, islets with a value, and the median and quartiles over them.
pc_plot_donor_medians <- function(rows) {
  rows <- rows[is.finite(rows$value), , drop = FALSE]
  if (!nrow(rows)) return(data.frame())
  out <- do.call(rbind, lapply(split(rows, rows$donor), function(part) {
    q <- stats::quantile(part$value, c(0.25, 0.5, 0.75), names = FALSE)
    data.frame(donor = part$donor[[1]], status = part$status[[1]], n_islets = nrow(part),
               median = q[[2]], q1 = q[[1]], q3 = q[[3]], stringsAsFactors = FALSE)
  }))
  order <- ie_donor_order(out$donor, out$status)
  out <- out[match(order, out$donor), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# A scale that keeps zero visible: asinh, labelled in the measure's own units.
.pc_plot_squash <- function(v) asinh(v / 2) / log(10)
.pc_plot_axis <- function(values, scale) {
  if (!identical(scale, "pseudo_log")) return(list(f = identity, axis = list(rangemode = "tozero")))
  top <- max(c(1, values[is.finite(values)]))
  ticks <- c(0, 1, 10, 100, 1000, 10000, 100000, 1000000)
  ticks <- ticks[ticks <= top * 3]
  list(f = .pc_plot_squash,
       axis = list(tickmode = "array", tickvals = .pc_plot_squash(ticks),
                   ticktext = format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE)))
}

.pc_plot_layout <- function(p, xaxis, yaxis, release_key, name, height = 520, legend = TRUE) {
  fonts <- plotly_islet_fonts()
  small <- list(tickfont = list(size = 11), automargin = TRUE)
  p$x$layout$height <- height
  p <- plotly::layout(
    p, font = list(size = 12, family = fonts$global$family),
    xaxis = utils::modifyList(small, xaxis), yaxis = utils::modifyList(small, yaxis),
    showlegend = legend, legend = list(orientation = "h", y = 1.02, yanchor = "bottom", title = list(text = "")),
    margin = list(t = 40, b = 90, l = 60, r = 20))
  ie_release_stamp(plotly_islet_config(p, name), release_key, below = 72)
}

.pc_plot_hover <- function(rows, ylab) {
  paste0("Donor ", rows$donor, " (", rows$status, ")<br>", ylab, ": ",
         formatC(rows$value, format = "fg", digits = 4, big.mark = ","),
         "<br>Diameter: ", formatC(rows$diameter, format = "f", digits = 0), " µm")
}

.pc_plot_status_points <- function(p, rows, x, y, status_colors, ylab, size = 4, opacity = 0.55) {
  for (status in domain_group_levels()) {
    keep <- rows$status == status
    if (!any(keep)) next
    p <- plotly::add_trace(p, x = x[keep], y = y[keep], type = "scatter", mode = "markers", name = status,
                           legendgroup = status, text = .pc_plot_hover(rows[keep, , drop = FALSE], ylab),
                           hoverinfo = "text",
                           marker = list(size = size, opacity = opacity, color = unname(status_colors[status])))
  }
  p
}

pc_plot_figure <- function(rows, type, ylab, status_colors, release_key, scale = "linear", xlab = NULL) {
  rows <- rows[is.finite(rows$value) & !is.na(rows$status), , drop = FALSE]
  if (identical(type, "xy")) rows <- rows[is.finite(rows$x), , drop = FALSE]
  if (!nrow(rows)) return(plotly_islet_empty("The release holds no value of this measure: unavailable, not zero"))
  ax <- .pc_plot_axis(rows$value, scale)
  y <- ax$f(rows$value)
  yaxis <- c(list(title = ylab), ax$axis)
  diameter_ticks <- c(20, 50, 100, 200, 500, 1000)
  diameter_axis <- list(title = "Islet diameter (µm), from the core area", type = "log",
                        tickmode = "array", tickvals = diameter_ticks, ticktext = as.character(diameter_ticks))
  statuses <- domain_group_levels()
  medians <- pc_plot_donor_medians(rows)
  donor_names <- paste0(medians$donor, " (", medians$status, ")")
  p <- plotly::plot_ly()

  if (identical(type, "diameter")) {
    p <- .pc_plot_status_points(p, rows, rows$diameter, y, status_colors, ylab)
    return(.pc_plot_layout(p, diameter_axis, yaxis, release_key, "plot_against_diameter"))
  }
  if (identical(type, "xy")) {
    xax <- .pc_plot_axis(rows$x, scale)
    p <- .pc_plot_status_points(p, rows, xax$f(rows$x), y, status_colors, ylab)
    return(.pc_plot_layout(p, c(list(title = xlab), xax$axis), yaxis, release_key, "plot_against_measure"))
  }
  if (identical(type, "status")) {
    seen <- character(0)
    for (k in seq_len(nrow(medians))) {
      keep <- rows$donor == medians$donor[k]
      status <- medians$status[k]
      p <- plotly::add_trace(p, y = y[keep], x = rep(donor_names[k], sum(keep)), type = "box", name = status,
                             legendgroup = status, showlegend = !(status %in% seen), boxpoints = FALSE,
                             line = list(width = 1.2, color = unname(status_colors[status])),
                             fillcolor = "rgba(0,0,0,0)",
                             hoverinfo = "y+x")
      seen <- union(seen, status)
    }
    xaxis <- list(title = "Donor", categoryorder = "array", categoryarray = donor_names, tickangle = -90)
    return(.pc_plot_layout(p, xaxis, yaxis, release_key, "plot_by_donor", height = 560))
  }
  if (identical(type, "donor_medians")) {
    medians$x <- match(medians$status, statuses) +
      stats::ave(seq_len(nrow(medians)), medians$status, FUN = function(i)
        if (length(i) <= 1L) 0 else seq(-0.25, 0.25, length.out = length(i)))
    for (status in statuses) {
      part <- medians[medians$status == status, , drop = FALSE]
      if (!nrow(part)) next
      p <- plotly::add_trace(
        p, x = part$x, y = ax$f(part$median), type = "scatter", mode = "markers", name = status,
        marker = list(size = 9, color = unname(status_colors[status])),
        error_y = list(type = "data", symmetric = FALSE, array = ax$f(part$q3) - ax$f(part$median),
                       arrayminus = ax$f(part$median) - ax$f(part$q1), width = 0, thickness = 1,
                       color = unname(status_colors[status])),
        hoverinfo = "text",
        text = paste0("Donor ", part$donor, " (", status, ")<br>median ",
                      formatC(part$median, format = "fg", digits = 4, big.mark = ","), " (quartiles ",
                      formatC(part$q1, format = "fg", digits = 4, big.mark = ","), " to ",
                      formatC(part$q3, format = "fg", digits = 4, big.mark = ","), ")<br>",
                      format(part$n_islets, big.mark = ","), " islets"))
    }
    centre <- tapply(medians$median, medians$status, stats::median)
    shapes <- lapply(names(centre), function(status) {
      at <- match(status, statuses)
      list(type = "line", x0 = at - 0.35, x1 = at + 0.35, y0 = ax$f(centre[[status]]), y1 = ax$f(centre[[status]]),
           xref = "x", yref = "y", line = list(color = IE_INK, width = 1.5))
    })
    p <- plotly::layout(p, shapes = shapes)
    xaxis <- list(title = "", tickmode = "array", tickvals = seq_along(statuses), ticktext = statuses,
                  range = c(0.4, length(statuses) + 0.6), showgrid = FALSE, zeroline = FALSE)
    return(.pc_plot_layout(p, xaxis, yaxis, release_key, "plot_donor_medians"))
  }
  if (identical(type, "ecdf")) {
    seen <- character(0)
    for (k in seq_len(nrow(medians))) {
      v <- sort(rows$value[rows$donor == medians$donor[k]])
      status <- medians$status[k]
      p <- plotly::add_trace(p, x = ax$f(v), y = seq_along(v) / length(v), type = "scatter", mode = "lines",
                             name = status, legendgroup = status, showlegend = !(status %in% seen),
                             line = list(shape = "hv", width = 1.3, color = unname(status_colors[status])),
                             hoverinfo = "text",
                             text = paste0("Donor ", medians$donor[k], " (", status, ")<br>",
                                           formatC(100 * seq_along(v) / length(v), format = "f", digits = 0),
                                           "% of its islets at or below ",
                                           formatC(v, format = "fg", digits = 4, big.mark = ",")))
      seen <- union(seen, status)
    }
    return(.pc_plot_layout(p, c(list(title = ylab), ax$axis),
                           list(title = "Proportion of the donor's islets", tickformat = ".0%", range = c(0, 1.02)),
                           release_key, "plot_cumulative"))
  }
  if (identical(type, "donor_curves")) {
    lim <- range(y)
    if (diff(lim) == 0) lim <- lim + c(-0.5, 0.5)
    n <- nrow(medians)
    seen <- character(0)
    for (k in seq_len(n)) {
      v <- y[rows$donor == medians$donor[k]]
      status <- medians$status[k]
      colour <- unname(status_colors[status])
      base <- n - k
      if (length(v) >= 3 && length(unique(v)) > 1) {
        d <- stats::density(v, from = lim[1], to = lim[2], n = 160, adjust = 0.5)
        p <- plotly::add_trace(p, x = d$x, y = base + 0.9 * d$y / max(d$y), type = "scatter", mode = "lines",
                               name = status, legendgroup = status, showlegend = !(status %in% seen),
                               line = list(width = 1.3, color = colour), hoverinfo = "text",
                               text = paste0("Donor ", medians$donor[k], " (", status, "), ",
                                             format(length(v), big.mark = ","), " islets"))
        seen <- union(seen, status)
      } else {
        p <- plotly::add_trace(p, x = v, y = rep(base + 0.1, length(v)), type = "scatter", mode = "markers",
                               showlegend = FALSE, marker = list(size = 6, color = colour), hoverinfo = "text",
                               text = paste0("Donor ", medians$donor[k], " (", status, "): too few distinct values for a curve"))
      }
      p <- plotly::add_trace(p, x = rep(ax$f(medians$median[k]), 2), y = c(base, base + 0.35), type = "scatter",
                             mode = "lines", showlegend = FALSE, hoverinfo = "none",
                             line = list(width = 2, color = IE_INK))
    }
    yax <- list(title = "", tickmode = "array", tickvals = (n - seq_len(n)) + 0.1, ticktext = donor_names,
                showgrid = FALSE, zeroline = FALSE, tickfont = list(size = 10))
    return(.pc_plot_layout(p, c(list(title = ylab), ax$axis), yax, release_key, "plot_one_curve_per_donor",
                           height = 150 + 24 * n))
  }
  # density: contour lines per status; each islet weighs 1 / its donor's islets, so a donor
  # with many islets does not outweigh one with few.
  weight <- 1 / as.numeric(table(rows$donor)[rows$donor])
  for (status in statuses) {
    keep <- rows$status == status
    if (sum(keep) < 10) next
    colour <- unname(status_colors[status])
    p <- plotly::add_trace(p, x = log10(rows$diameter[keep]), y = y[keep], z = weight[keep], histfunc = "sum",
                           type = "histogram2dcontour", name = status, showscale = FALSE, showlegend = TRUE,
                           ncontours = 8, nbinsx = 40, nbinsy = 40, hoverinfo = "name",
                           contours = list(coloring = "lines"), line = list(width = 1.3),
                           colorscale = list(list(0, colour), list(1, colour)))
  }
  ticks <- c(20, 50, 100, 200, 500, 1000)
  xaxis <- list(title = "Islet diameter (µm), from the core area", tickmode = "array",
                tickvals = log10(ticks), ticktext = as.character(ticks))
  .pc_plot_layout(p, xaxis, yaxis, release_key, "plot_density_against_diameter")
}

.pc_plot_ui <- function(ns, card, default_type) {
  id <- card$id
  measures <- pc_plot_measure_choices()
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Measure", selectInput(ns(paste0(id, "_measure")), NULL, choices = measures)),
        ie_field("Plot type", selectInput(ns(paste0(id, "_type")), NULL, choices = PC_PLOT_TYPES,
                                          selected = default_type)),
        ie_field("Scale", ie_segmented(ns(paste0(id, "_scale")),
                                       c("Linear" = "linear", "Keeps zero visible" = "pseudo_log"))),
        conditionalPanel(
          sprintf("input['%s'] == 'xy'", ns(paste0(id, "_type"))),
          ie_field("Against", selectInput(ns(paste0(id, "_x")), NULL, choices = measures,
                                          selected = "diameter_um")))),
    uiOutput(ns(paste0(id, "_state"))),
    plotlyOutput(ns(paste0(id, "_plot")), height = "auto"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      domain_glossary("donor_unit"),
      paste("Against diameter, Against another measure: one point per islet, coloured by its donor's",
            "status. By donor: one box per donor over its islets. Donor medians: one point per donor,",
            "bars its quartiles, the line the median of the donors. Cumulative distribution and One",
            "curve per donor: one curve per donor over its own islets. Density against diameter:",
            "contour lines per status in which every donor weighs the same."),
      paste("An islet with no value for the measure is unavailable and is left out, with the count",
            "printed above the figure; it is not drawn as a zero. A class proportion is that class's",
            "cells over the cells of every class in the same region of the same islet."),
      domain_glossary("peri_islet_expansion"),
      domain_glossary("immune_density")
    ), tags$p))
  )
}

.pc_plot_server <- function(input, output, session, card, ctx, default_type) {
  id <- card$id
  measure_keys <- unname(unlist(pc_plot_measure_choices()))
  pick <- function(value, allowed, fallback) {
    if (!islet_valid_scalar_choice(value, allowed, "card_choice_invalid")) fallback else value
  }
  measure <- reactive(pick(input[[paste0(id, "_measure")]], measure_keys, measure_keys[[1]]))
  type <- reactive(pick(input[[paste0(id, "_type")]], unname(PC_PLOT_TYPES), default_type))
  scale <- reactive(pick(input[[paste0(id, "_scale")]], c("linear", "pseudo_log"), "linear"))
  x_measure <- reactive(pick(input[[paste0(id, "_x")]], measure_keys, "diameter_um"))
  rows <- reactive(pc_plot_rows(measure(), if (identical(type(), "xy")) x_measure() else NULL))

  output[[paste0(id, "_state")]] <- renderUI({
    r <- rows()
    have <- is.finite(r$value) & (if (identical(type(), "xy")) is.finite(r$x) else TRUE)
    tags$p(class = "ie-card-sub", paste0(
      format(sum(have), big.mark = ","), " islets of ", length(unique(r$donor[have])), " donors have a value.",
      if (any(!have)) paste0(" ", format(sum(!have), big.mark = ","),
                             if (sum(!have) == 1L) " islet has" else " islets have",
                             " none: unavailable, not zero.") else ""))
  })

  output[[paste0(id, "_plot")]] <- renderPlotly({
    ie_plot_theme(pc_plot_figure(rows(), type(), pc_plot_measure_label(measure()), ctx$status_colors(),
                                 card$release, scale = scale(),
                                 xlab = pc_plot_measure_label(x_measure())), ctx$theme())
  })

  output[[paste0(id, "_csv")]] <- downloadHandler(
    filename = function() paste0("plot_", gsub("[^A-Za-z0-9]+", "_", measure()), ".csv"),
    content = function(file) {
      r <- rows()
      out <- data.frame(islet_id = r$islet_id, donor = r$donor, donor_status = r$status,
                        diameter_um = r$diameter, value = r$value, stringsAsFactors = FALSE)
      if (!is.null(r$x)) out$against <- r$x
      write_islet_csv(file, out, ie_release_csv_header(
        card, paste0("value: ", pc_plot_measure_label(measure())),
        if (!is.null(r$x)) paste0("against: ", pc_plot_measure_label(x_measure())),
        "An empty value is unavailable, not zero."))
    }
  )
}

card_pc_plot_left_ui <- function(ns, card) .pc_plot_ui(ns, card, "diameter")
card_pc_plot_left_server <- function(input, output, session, card, ctx) {
  .pc_plot_server(input, output, session, card, ctx, "diameter")
}
card_pc_plot_right_ui <- function(ns, card) .pc_plot_ui(ns, card, "status")
card_pc_plot_right_server <- function(input, output, session, card, ctx) {
  .pc_plot_server(input, output, session, card, ctx, "status")
}

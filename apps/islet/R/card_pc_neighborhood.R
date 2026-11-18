# Cards: Cell distribution around islets, and Phenotype composition & enrichment.
#
# Both read `pc_neighborhood_counts`: every donor's cells counted by the exporter by islet
# region, distance from the nearest islet's border and class. No card reads the cells of two
# donors. Every value is one donor's: a class's share of that donor's cells somewhere,
# alone or divided by its share in the donor's own tissue outside every islet and expansion.
# The donor is the unit; a line across donors is the median of the donors, each counted once.
# No test is run.

.pc_neighborhood <- function() ie_release_table("pc_neighborhood_counts")

#' "level::label" choices, grouped by level, for a single class.
pc_neighborhood_class_choices <- function() {
  rows <- .pc_neighborhood()
  lapply(stats::setNames(unname(PC_CELL_LEVELS), names(PC_CELL_LEVELS)), function(level) {
    labels <- pc_cell_labels(level, unique(pc_cell_label(rows, level)))
    stats::setNames(paste0(level, "::", labels$name), labels$display)
  })
}

#' The class shown first: the parent the release's immune classes share.
pc_neighborhood_default_class <- function(choices = pc_neighborhood_class_choices()) {
  parent <- unique(stats::na.omit(domain_label_set("pc_immune_class")$parent))
  hit <- intersect(paste0("primary::", parent), unlist(choices, use.names = FALSE))
  if (length(hit)) hit[[1]] else unlist(choices, use.names = FALSE)[[1]]
}

.pc_donor_frame <- function() {
  donors <- ie_release_table("pc_donors")
  ids <- ie_donor_order(donors$donor, donors$disease)
  data.frame(donor = ids, status = as.character(domain_status_level(donors$disease[match(ids, donors$donor)])),
             stringsAsFactors = FALSE)
}

# ---- Cell distribution around islets ---------------------------------------

#' The distance bins of the counted table, in order, with the words a figure uses.
pc_distance_bins <- function(rows = .pc_neighborhood()) {
  bins <- unique(rows[!is.na(rows$distance_bin), c("distance_bin", "distance_from_um", "distance_to_um")])
  bins <- bins[order(bins$distance_bin), , drop = FALSE]
  bins$name <- ifelse(is.na(bins$distance_from_um), "Inside an islet",
               ifelse(is.na(bins$distance_to_um), paste0("≥ ", bins$distance_from_um, " µm"),
                      paste0(bins$distance_from_um, "–", bins$distance_to_um, " µm")))
  rownames(bins) <- NULL
  bins
}

#' One row per donor and distance bin: the chosen class's cells and all cells there, its
#' share, its share in the donor's own tissue, and the ratio of the two. A donor with none of
#' the class in its own tissue has no ratio: unavailable, not zero.
pc_cell_distribution <- function(choice, rows = .pc_neighborhood()) {
  part <- strsplit(choice, "::", fixed = TRUE)[[1]]
  mine <- pc_cell_label(rows, part[[1]]) == part[[2]]
  measured <- !is.na(rows$distance_bin)
  sum_by <- function(keep, by) {
    out <- tapply(rows$cells[keep], by[keep], sum)
    out[is.na(out)] <- 0
    out
  }
  key <- paste(rows$donor, rows$distance_bin, sep = "\r")
  all_cells <- sum_by(measured, key)
  class_cells <- sum_by(measured & mine, key)
  tissue <- rows$islet_region == PC_REGION$outside
  tissue_all <- sum_by(tissue, rows$donor)
  tissue_class <- sum_by(tissue & mine, rows$donor)
  parts <- do.call(rbind, strsplit(names(all_cells), "\r", fixed = TRUE))
  out <- data.frame(donor = parts[, 1], distance_bin = as.integer(parts[, 2]), cells = as.numeric(all_cells),
                    stringsAsFactors = FALSE)
  out$class_cells <- as.numeric(class_cells[names(all_cells)])
  out$class_cells[is.na(out$class_cells)] <- 0
  out$share <- out$class_cells / out$cells
  reference <- as.numeric(tissue_class[out$donor]) / as.numeric(tissue_all[out$donor])
  out$tissue_share <- ifelse(is.finite(reference), reference, NA_real_)
  out$ratio <- ifelse(!is.na(out$tissue_share) & out$tissue_share > 0, out$share / out$tissue_share, NA_real_)
  frame <- .pc_donor_frame()
  out$status <- frame$status[match(out$donor, frame$donor)]
  out[order(match(out$donor, frame$donor), out$distance_bin), , drop = FALSE]
}

pc_cell_distribution_figure <- function(values, bins, class_name, chosen, status_colors, release_key) {
  values <- values[is.finite(values$ratio), , drop = FALSE]
  if (!nrow(values)) return(plotly_islet_empty("No donor has this class in its own tissue: no ratio, unavailable"))
  hover <- function(part) paste0(
    "Donor ", part$donor, " (", part$status, ")<br>", bins$name[match(part$distance_bin, bins$distance_bin)],
    "<br>", class_name, ": ", .pc_count(part$class_cells), " of ", .pc_count(part$cells), " cells (",
    formatC(100 * part$share, format = "fg", digits = 3), "%)<br>in its own tissue: ",
    formatC(100 * part$tissue_share, format = "fg", digits = 3), "%<br>ratio ",
    formatC(part$ratio, format = "fg", digits = 3))
  p <- plotly::plot_ly()
  seen <- character(0)
  for (donor in unique(values$donor)) {
    part <- values[values$donor == donor, , drop = FALSE]
    status <- part$status[[1]]
    p <- plotly::add_trace(
      p, x = part$distance_bin, y = part$ratio, type = "scatter", mode = "lines", name = status,
      legendgroup = status, showlegend = !(status %in% seen), opacity = 0.45, hoverinfo = "text",
      text = hover(part), line = list(width = 1, color = unname(status_colors[status])))
    seen <- union(seen, status)
  }
  for (status in intersect(domain_group_levels(), values$status)) {
    part <- values[values$status == status, , drop = FALSE]
    centre <- tapply(part$ratio, part$distance_bin, stats::median)
    donors <- tapply(part$ratio, part$distance_bin, length)
    p <- plotly::add_trace(
      p, x = as.integer(names(centre)), y = as.numeric(centre), type = "scatter", mode = "lines+markers",
      name = paste0(status, ": median of its donors"), hoverinfo = "text",
      text = paste0(status, ": median of ", as.integer(donors), " donors, ",
                    formatC(as.numeric(centre), format = "fg", digits = 3)),
      line = list(width = 3, color = unname(status_colors[status])),
      marker = list(size = 7, color = unname(status_colors[status])))
  }
  one <- values[values$donor == chosen, , drop = FALSE]
  if (nrow(one)) {
    p <- plotly::add_trace(
      p, x = one$distance_bin, y = one$ratio, type = "scatter", mode = "lines+markers",
      name = paste0("Donor ", chosen), hoverinfo = "text", text = hover(one),
      line = list(width = 2, dash = "dot", color = IE_INK),
      marker = list(size = 9, color = IE_INK, symbol = ifelse(one$class_cells < 20, "circle-open", "circle")))
  }
  fonts <- plotly_islet_fonts()
  p <- plotly::layout(
    p, font = list(size = 12, family = fonts$global$family),
    shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1, yref = "y", y0 = 1, y1 = 1,
                       line = list(color = IE_MUTED, width = 1, dash = "dash"))),
    xaxis = list(title = "Distance from the nearest islet's border", tickmode = "array",
                 tickvals = bins$distance_bin, ticktext = bins$name, tickfont = list(size = 11), showgrid = FALSE,
                 zeroline = FALSE),
    yaxis = list(title = paste0(class_name, ": share of the cells there ÷ its share in the donor's own tissue"),
                 rangemode = "tozero", tickfont = list(size = 11), titlefont = list(size = 12)),
    legend = list(orientation = "h", y = 1.02, yanchor = "bottom", title = list(text = ""), font = list(size = 11)),
    margin = list(t = 60, b = 100, l = 70, r = 20))
  ie_release_stamp(plotly_islet_config(p, "cell_distribution_around_islets"), release_key, below = 82)
}

card_pc_cell_distribution_ui <- function(ns, card) {
  choices <- pc_neighborhood_class_choices()
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Cells", selectInput(ns("pc_cell_distribution_class"), NULL, choices = choices,
                                      selected = pc_neighborhood_default_class(choices))),
        ie_field("Donor", selectInput(ns("pc_cell_distribution_donor"), NULL, choices = pc_cell_donors()))),
    uiOutput(ns("pc_cell_distribution_state")),
    plotlyOutput(ns("pc_cell_distribution_plot"), height = "540px"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("For each donor and each distance from the nearest islet's border: the chosen class's share",
            "of all the donor's cells at that distance, divided by its share in the donor's own tissue",
            "(its cells outside every islet and every peri-islet expansion). 1, the dashed line, is the",
            "donor's own tissue level; above 1 the class is more frequent there than in its tissue."),
      paste("Thin lines are donors, coloured by status. A thick line is the median of the donors of one",
            "status, each donor counted once. The dotted line is the chosen donor; an open mark rests",
            "on a count of the class below 20. Hover gives the counts."),
      paste("Dividing by each donor's own tissue separates gathering near islets from a donor having",
            "more of the class everywhere. A donor with none of the class in its own tissue has no",
            "ratio: unavailable, not zero. Nothing is tested."),
      paste("Distance is to the nearest islet; endocrine clusters and single endocrine cells are not",
            "islets and lie in the tissue. Inside an islet holds every cell within an islet's border."),
      domain_glossary("donor_unit")
    ), tags$p))
  )
}

card_pc_cell_distribution_server <- function(input, output, session, card, ctx) {
  choices <- pc_neighborhood_class_choices()
  keys <- unlist(choices, use.names = FALSE)
  choice <- reactive(.pc_pick(input$pc_cell_distribution_class, keys, pc_neighborhood_default_class(choices)))
  donor <- .pc_cell_donor(input, ctx, "pc_cell_distribution_donor", "neighborhood_donor")
  values <- reactive(pc_cell_distribution(choice()))
  class_name <- reactive(names(unlist(unname(choices)))[match(choice(), keys)])

  output$pc_cell_distribution_state <- renderUI({
    v <- values()
    donors <- unique(v$donor)
    none <- setdiff(donors, unique(v$donor[is.finite(v$ratio)]))
    unplaced <- sum(.pc_neighborhood()$cells[is.na(.pc_neighborhood()$distance_bin)])
    tags$p(class = "ie-card-sub", paste0(
      class_name(), ": ", length(donors) - length(none), " of ", length(donors), " donors have a ratio.",
      if (length(none)) paste0(" ", length(none), if (length(none) == 1) " has" else " have",
                               " none of the class in the donor's own tissue: unavailable, not zero.") else "",
      if (unplaced) paste0(" ", .pc_count(unplaced), " cells have no recorded distance and are in no bin.") else ""))
  })
  output$pc_cell_distribution_plot <- renderPlotly({
    ie_plot_theme(pc_cell_distribution_figure(values(), pc_distance_bins(), class_name(), donor(),
                                              ctx$status_colors(), card$release), ctx$theme())
  })
  output$pc_cell_distribution_csv <- downloadHandler(
    filename = function() "cell_distribution_around_islets.csv",
    content = function(file) {
      v <- values()
      bins <- pc_distance_bins()
      at <- match(v$distance_bin, bins$distance_bin)
      out <- data.frame(donor = v$donor, donor_status = v$status, distance = bins$name[at],
                        distance_from_um = bins$distance_from_um[at], distance_to_um = bins$distance_to_um[at],
                        cells = v$cells, class_cells = v$class_cells, share = v$share,
                        share_in_own_tissue = v$tissue_share, ratio = v$ratio, stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        utils::modifyList(card, list(unit = "donor x distance from the nearest islet's border")),
        paste0("Class: ", class_name()),
        "ratio = share / share_in_own_tissue. An empty ratio is unavailable, not zero."))
    }
  )
}

# ---- Phenotype composition & enrichment ------------------------------------

PC_ENRICHMENT_MEASURES <- c(
  "Peri-islet expansion ÷ own tissue" = "ratio",
  "Peri-islet expansion (proportion)" = "peri",
  "Islet core (proportion)" = "core")
PC_ENRICHMENT_VIEWS <- c("Donors by class" = "donors", "Heatmap" = "heatmap")

#' One row per donor and class: its cells in the core, in a peri-islet expansion (each cell
#' once) and in the donor's own tissue, each region's cells of every class, and the value of
#' `measure`. A proportion is over all the region's cells, whatever classes are shown.
pc_enrichment_table <- function(level, measure, rows = .pc_neighborhood()) {
  label <- pc_cell_label(rows, level)
  region <- ifelse(rows$islet_region == PC_REGION$core, "core",
            ifelse(rows$islet_region == PC_REGION$outside, "tissue", "peri"))
  cells <- tapply(rows$cells, list(paste(rows$donor, label, sep = "\r"), region), sum)
  cells[is.na(cells)] <- 0
  for (name in setdiff(c("core", "peri", "tissue"), colnames(cells))) {
    cells <- cbind(cells, 0)
    colnames(cells)[ncol(cells)] <- name
  }
  parts <- do.call(rbind, strsplit(rownames(cells), "\r", fixed = TRUE))
  out <- data.frame(donor = parts[, 1], label = parts[, 2], core = as.numeric(cells[, "core"]),
                    peri = as.numeric(cells[, "peri"]), tissue = as.numeric(cells[, "tissue"]),
                    stringsAsFactors = FALSE)
  for (name in c("core", "peri", "tissue")) {
    out[[paste0(name, "_all")]] <- as.numeric(tapply(out[[name]], out$donor, sum)[out$donor])
  }
  share <- function(name) ifelse(out[[paste0(name, "_all")]] > 0, out[[name]] / out[[paste0(name, "_all")]], NA_real_)
  out$value <- switch(
    measure,
    core = share("core"), peri = share("peri"),
    ratio = { tissue <- share("tissue"); ifelse(!is.na(tissue) & tissue > 0, share("peri") / tissue, NA_real_) })
  frame <- .pc_donor_frame()
  out$status <- frame$status[match(out$donor, frame$donor)]
  out[order(match(out$donor, frame$donor)), , drop = FALSE]
}

#' Classes ticked when the card opens: every class but the endocrine ones, Exocrine and the
#' recorded states that are not an identity -- the card is about the cells around islets.
pc_enrichment_default_include <- function(labels) {
  setdiff(labels$name, c(pc_cell_endocrine(labels), pc_cell_ground(labels)))
}

pc_enrichment_figure <- function(table, labels, measure, view, status_colors, release_key, scale = "linear") {
  table <- table[table$label %in% labels$name & is.finite(table$value), , drop = FALSE]
  if (!nrow(table)) return(plotly_islet_empty("No value for the ticked classes: unavailable, not zero"))
  ratio <- identical(measure, "ratio")
  ylab <- names(PC_ENRICHMENT_MEASURES)[match(measure, PC_ENRICHMENT_MEASURES)]
  shown <- function(v) if (ratio) formatC(v, format = "fg", digits = 3) else paste0(formatC(100 * v, format = "fg", digits = 3), "%")
  hover <- paste0("Donor ", table$donor, " (", table$status, ")<br>", domain_label_display(table$label), ": ",
                  shown(table$value), "<br>expansion ", .pc_count(table$peri), " of ", .pc_count(table$peri_all),
                  " cells · core ", .pc_count(table$core), " of ", .pc_count(table$core_all),
                  " · own tissue ", .pc_count(table$tissue), " of ", .pc_count(table$tissue_all))
  fonts <- plotly_islet_fonts()
  display <- labels$display
  if (identical(view, "heatmap")) {
    frame <- .pc_donor_frame()
    frame <- frame[frame$donor %in% table$donor, , drop = FALSE]
    rows <- paste0(frame$donor, " (", frame$status, ")")
    at <- match(paste(rep(frame$donor, each = nrow(labels)), rep(labels$name, nrow(frame))),
                paste(table$donor, table$label))
    grid <- function(v) matrix(v[at], nrow = nrow(frame), byrow = TRUE)
    # Each class on its own scale across the donors, so a rare class is as readable as a common one.
    span <- function(v) {
      r <- range(v, na.rm = TRUE)
      if (!all(is.finite(r)) || r[2] <= r[1]) return(ifelse(is.na(v), NA_real_, 0.5))
      (v - r[1]) / (r[2] - r[1])
    }
    z <- apply(grid(table$value), 2, span)
    p <- plotly::plot_ly(
      x = display, y = rows, z = matrix(z, nrow = nrow(frame)), type = "heatmap", text = grid(hover),
      hoverinfo = "text", colorscale = "Viridis", zmin = 0, zmax = 1, xgap = 1, ygap = 1,
      colorbar = list(len = 0.8, thickness = 10, tickmode = "array", tickvals = c(0, 1),
                      ticktext = c("lowest donor", "highest donor"), tickfont = list(size = 10),
                      title = list(text = "Per class", font = list(size = 11))))
    p$x$layout$height <- 200 + 17 * nrow(frame)
    p <- plotly::layout(
      p, font = list(size = 12, family = fonts$global$family),
      xaxis = list(title = "", categoryorder = "array", categoryarray = display, tickangle = -90,
                   tickfont = list(size = 10), showgrid = FALSE, fixedrange = TRUE),
      yaxis = list(title = "", categoryorder = "array", categoryarray = rev(rows), tickfont = list(size = 10),
                   automargin = TRUE, showgrid = FALSE, fixedrange = TRUE),
      margin = list(t = 20, b = 170, l = 60, r = 20))
    return(ie_release_stamp(plotly_islet_config(p, "composition_enrichment_heatmap"), release_key, below = 152))
  }
  # A proportion is drawn in percent; a ratio as it is.
  drawn <- if (ratio) table$value else 100 * table$value
  ax <- .pc_plot_axis(drawn, scale)
  statuses <- intersect(domain_group_levels(), table$status)
  step <- 0.8 / length(statuses)
  position <- match(table$label, labels$name) + (match(table$status, statuses) - (length(statuses) + 1) / 2) * step
  p <- plotly::plot_ly()
  shapes <- if (ratio) list(list(type = "line", xref = "paper", x0 = 0, x1 = 1, yref = "y", y0 = ax$f(1), y1 = ax$f(1),
                                 line = list(color = IE_MUTED, width = 1, dash = "dash"))) else list()
  for (status in statuses) {
    mine <- table$status == status
    colour <- unname(status_colors[status])
    p <- plotly::add_trace(p, x = position[mine], y = ax$f(drawn[mine]), type = "scatter", mode = "markers",
                           name = status, hoverinfo = "text", text = hover[mine],
                           marker = list(size = 6, opacity = 0.7, color = colour))
    centre <- tapply(drawn[mine], position[mine], stats::median)
    for (k in seq_along(centre)) {
      x <- as.numeric(names(centre)[k])
      shapes[[length(shapes) + 1L]] <- list(type = "line", xref = "x", yref = "y", x0 = x - step / 2.4,
                                            x1 = x + step / 2.4, y0 = ax$f(centre[[k]]), y1 = ax$f(centre[[k]]),
                                            line = list(color = colour, width = 2.5))
    }
  }
  p$x$layout$height <- 540
  p <- plotly::layout(
    p, shapes = shapes, font = list(size = 12, family = fonts$global$family),
    xaxis = list(title = "", tickmode = "array", tickvals = seq_len(nrow(labels)), ticktext = display,
                 tickangle = -40, tickfont = list(size = 11), showgrid = FALSE, zeroline = FALSE,
                 range = c(0.4, nrow(labels) + 0.6)),
    yaxis = c(list(title = if (ratio) ylab else paste0(ylab, ", %"), tickfont = list(size = 11)), ax$axis),
    legend = list(orientation = "h", y = 1.02, yanchor = "bottom", title = list(text = "")),
    margin = list(t = 40, b = 150, l = 70, r = 20))
  ie_release_stamp(plotly_islet_config(p, "composition_enrichment"), release_key, below = 132)
}

card_pc_composition_enrichment_ui <- function(ns, card) {
  id <- "pc_composition_enrichment"
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Measure", selectInput(ns(paste0(id, "_measure")), NULL, choices = PC_ENRICHMENT_MEASURES)),
        ie_field("Level", ie_segmented(ns(paste0(id, "_level")), PC_CELL_LEVELS)),
        ie_field("Show", ie_segmented(ns(paste0(id, "_view")), PC_ENRICHMENT_VIEWS)),
        ie_field("Scale", ie_segmented(ns(paste0(id, "_scale")),
                                       c("Linear" = "linear", "Keeps zero visible" = "pseudo_log")))),
    tags$details(class = "ie-card-include", tags$summary("Include classes"),
                 uiOutput(ns(paste0(id, "_include_ui")))),
    uiOutput(ns(paste0(id, "_state"))),
    plotlyOutput(ns(paste0(id, "_plot")), height = "auto"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("One value per donor and class, from that donor's own cells. Proportion: the class's share",
            "of all the donor's cells in its islet cores, or in its peri-islet expansions. Expansion ÷",
            "own tissue: its share in the expansions divided by its share in the donor's own tissue",
            "(the cells outside every islet and expansion); above 1, the dashed line, the class is more",
            "frequent around the donor's islets than in its tissue."),
      paste("Donors by class: one point per donor, coloured by status; the short line is the median of",
            "the donors of one status, each donor counted once. Heatmap: one row per donor; each class",
            "is scaled from its lowest to its highest donor, and hover gives the value."),
      paste("Here a cell in a peri-islet expansion is counted once, even when it lies in the expansions",
            "of two islets; these are cells, not memberships. A proportion is over all cells of the",
            "region, whichever classes are ticked. The endocrine classes, Exocrine and the recorded",
            "states that are not an identity start unticked."),
      paste("A donor with none of a class in its own tissue has no ratio for it: unavailable, not zero.",
            "Nothing is tested, and a marker-defined class that not every donor's panel can resolve",
            "carries no comparison between donors."),
      domain_glossary("peri_islet_expansion"),
      domain_glossary("donor_unit")
    ), tags$p))
  )
}

card_pc_composition_enrichment_server <- function(input, output, session, card, ctx) {
  id <- "pc_composition_enrichment"
  measure <- reactive(.pc_pick(input[[paste0(id, "_measure")]], unname(PC_ENRICHMENT_MEASURES)))
  level <- reactive(.pc_pick(input[[paste0(id, "_level")]], unname(PC_CELL_LEVELS)))
  view <- reactive(.pc_pick(input[[paste0(id, "_view")]], unname(PC_ENRICHMENT_VIEWS)))
  scale <- reactive(.pc_pick(input[[paste0(id, "_scale")]], c("linear", "pseudo_log")))
  table <- reactive(pc_enrichment_table(level(), measure()))
  all_labels <- reactive(pc_cell_labels(level(), unique(table()$label)))
  output[[paste0(id, "_include_ui")]] <- renderUI({
    labels <- all_labels()
    checkboxGroupInput(session$ns(paste0(id, "_include")), NULL, inline = TRUE,
                       choices = stats::setNames(labels$name, labels$display),
                       selected = pc_enrichment_default_include(labels))
  })
  outputOptions(output, paste0(id, "_include_ui"), suspendWhenHidden = FALSE)
  labels <- reactive({
    all <- all_labels()
    chosen <- input[[paste0(id, "_include")]]
    if (is.null(chosen) || !islet_valid_choice_vector(chosen, all$name, "card_choice_invalid")) {
      chosen <- pc_enrichment_default_include(all)
    }
    all[all$name %in% chosen, , drop = FALSE]
  })

  output[[paste0(id, "_state")]] <- renderUI({
    t <- table()[table()$label %in% labels()$name, , drop = FALSE]
    missing <- sum(!is.finite(t$value))
    tags$p(class = "ie-card-sub", paste0(
      nrow(labels()), " classes, ", length(unique(t$donor)), " donors: ", .pc_count(sum(is.finite(t$value))),
      " values.", if (missing) paste0(" ", .pc_count(missing), " donor and class pairs have none: unavailable, not zero.") else ""))
  })
  output[[paste0(id, "_plot")]] <- renderPlotly({
    ie_plot_theme(pc_enrichment_figure(table(), labels(), measure(), view(), ctx$status_colors(), card$release,
                                       scale = scale()), ctx$theme())
  })
  output[[paste0(id, "_csv")]] <- downloadHandler(
    filename = function() paste0("composition_enrichment_", measure(), ".csv"),
    content = function(file) {
      t <- table()[table()$label %in% labels()$name, , drop = FALSE]
      out <- data.frame(donor = t$donor, donor_status = t$status, class = t$label,
                        class_display = domain_label_display(t$label), value = t$value,
                        expansion_cells = t$peri, expansion_cells_all_classes = t$peri_all,
                        core_cells = t$core, core_cells_all_classes = t$core_all,
                        own_tissue_cells = t$tissue, own_tissue_cells_all_classes = t$tissue_all,
                        stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        utils::modifyList(card, list(unit = "donor x class")),
        paste0("value: ", names(PC_ENRICHMENT_MEASURES)[match(measure(), PC_ENRICHMENT_MEASURES)]),
        "Expansion cells are cells, each counted once, not memberships.",
        "An empty value is unavailable, not zero."))
    }
  )
}

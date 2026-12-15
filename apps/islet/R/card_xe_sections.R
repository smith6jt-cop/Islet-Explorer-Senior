# Cards: Xenium composition, and Xenium call states. One mark is one section (acquisition).
#
# A section is shown under the tissue it was typed as, and only its cells that lie in that
# tissue after the mask layer (tissue == acquisition_tissue). Endocrine is one class and
# Exocrine one label. An acquisition the release records as unavailable is listed with its
# recorded reason; it has no point and no bar, and is never a zero.

.xe_levels <- function(card) {
  declared <- domain_label_levels(card$release)
  present <- unique(ie_release_table("xe_sections")$acquisition_tissue)
  Filter(function(level) level$level %in% present, declared)
}

.xe_own_tissue <- function(rows, tissue) {
  rows <- rows[rows$acquisition_tissue == tissue & rows$tissue == tissue, , drop = FALSE]
  rows$status <- as.character(domain_status_level(rows$disease))
  rows
}

#' The layers applied on top of the release, as the manifest names them.
.xe_layers_note <- function(release_key) {
  layers <- ie_release_info(release_key)$layers
  if (!length(layers)) return(NULL)
  tags$p(class = "ie-card-sub", "Applied on top of the release: ",
         paste(vapply(layers, function(l) paste0(gsub("_", " ", l$name), " — ", l$note), ""), collapse = " "))
}

#' Sections of one tissue: measured ones, and the unavailable ones with their reason.
xe_sections_of <- function(tissue) {
  rows <- .xe_own_tissue(ie_release_table("xe_sections"), tissue)
  list(measured = rows[rows$availability == "measured", , drop = FALSE],
       unavailable = rows[rows$availability != "measured", , drop = FALSE])
}

.xe_state_line <- function(sections, what) {
  measured <- sections$measured
  missing <- sections$unavailable
  no_mask <- sum(measured$tissue_mask != "applied")
  tags$p(class = "ie-card-sub", paste0(
    what, " ", nrow(measured), " sections of ", length(unique(measured$donor)), " donors.",
    if (no_mask) paste0(" ", no_mask, " of them have no tissue mask and keep the tissue of their acquisition.") else "",
    if (nrow(missing)) paste0(
      " Unavailable, not zero (", nrow(missing), "): ",
      paste0("donor ", missing$donor, " — ", missing$reason, collapse = "; "), ".") else ""))
}

# ---- Composition -----------------------------------------------------------

xe_composition_rows <- function(tissue) {
  rows <- .xe_own_tissue(ie_release_table("xe_section_composition"), tissue)
  rows[rows$availability == "measured" & !is.na(rows$lineage) & is.finite(rows$fraction), , drop = FALSE]
}

xe_composition_figure <- function(rows, level_entry, status_colors, release_key) {
  set <- domain_label_set(level_entry$set)
  labels <- intersect(set$name, unique(rows$lineage[rows$state %in% c("class", "broad", "unresolved")]))
  rows <- rows[rows$lineage %in% labels & !is.na(rows$status), , drop = FALSE]
  if (!nrow(rows)) return(plotly_islet_empty("The release holds no measured section of this tissue"))
  statuses <- domain_group_levels()
  rows <- rows[order(rows$status, rows$donor, rows$acquisition_id), , drop = FALSE]
  rows$x <- match(rows$status, statuses) +
    stats::ave(seq_len(nrow(rows)), rows$lineage, rows$status, FUN = function(i)
      if (length(i) <= 1L) 0 else seq(-0.25, 0.25, length.out = length(i)))
  rows$percent <- 100 * rows$fraction
  rows$text <- paste0(
    "Donor ", rows$donor, " (", rows$status, ")<br>", rows$acquisition_id, "<br>",
    domain_label_display(rows$lineage), ": ", formatC(rows$percent, format = "g", digits = 3), "% of ",
    level_entry$of, " (", format(rows$cells, big.mark = ","), " of ",
    format(rows$eligible_cells, big.mark = ","), ")",
    ifelse(rows$state == "class", "", paste0("<br>call state: ", domain_label_display(rows$state))))
  seen <- character(0)
  panels <- lapply(labels, function(label) {
    part <- rows[rows$lineage == label, , drop = FALSE]
    p <- plotly::plot_ly()
    for (status in statuses) {
      data <- part[part$status == status, , drop = FALSE]
      if (!nrow(data)) next
      p <- plotly::add_trace(p, x = data$x, y = data$percent, type = "scatter", mode = "markers",
                             name = status, legendgroup = status, showlegend = !(status %in% seen),
                             text = data$text, hoverinfo = "text",
                             marker = list(size = 8, opacity = 0.9, color = unname(status_colors[status])))
      seen <<- union(seen, status)
    }
    plotly::layout(
      p,
      xaxis = list(tickmode = "array", tickvals = seq_along(statuses), ticktext = statuses,
                   range = c(0.4, length(statuses) + 0.6), zeroline = FALSE, showgrid = FALSE,
                   tickfont = list(size = 11), fixedrange = TRUE),
      yaxis = list(rangemode = "tozero", ticksuffix = "%", tickformat = "~g", tickfont = list(size = 11),
                   automargin = TRUE),
      annotations = list(list(text = domain_label_display(label), x = 0.5, y = 1, xref = "paper",
                              yref = "paper", xanchor = "center", yanchor = "bottom", showarrow = FALSE,
                              font = list(size = 13))))
  })
  ncol <- min(4L, length(panels))
  nrow <- ceiling(length(panels) / ncol)
  p <- plotly::subplot(panels, nrows = nrow, margin = c(0.035, 0.035, 0.07, 0.07))
  fonts <- plotly_islet_fonts()
  p$x$layout$height <- 90 + 240 * nrow
  p <- plotly::layout(p, font = list(size = 12, family = fonts$global$family),
                      legend = list(orientation = "h", y = -0.08, title = list(text = "")),
                      margin = list(t = 40, b = 80, l = 50, r = 20))
  ie_release_stamp(plotly_islet_config(p, "xenium_composition"), release_key, below = 58)
}

.xe_tissue_control <- function(ns, id, levels) {
  choices <- stats::setNames(vapply(levels, `[[`, "", "level"),
                             domain_label_display(vapply(levels, `[[`, "", "level")))
  div(class = "ie-card-controls", ie_field("Tissue", ie_segmented(ns(id), choices)))
}

.xe_tissue_choice <- function(input, id, levels) {
  keys <- vapply(levels, `[[`, "", "level")
  reactive({
    value <- input[[id]]
    if (!islet_valid_scalar_choice(value, keys, "card_choice_invalid")) value <- keys[[1]]
    levels[[match(value, keys)]]
  })
}

card_xe_composition_ui <- function(ns, card) {
  ie_card(
    card, ns,
    .xe_tissue_control(ns, "xe_composition_tissue", .xe_levels(card)),
    uiOutput(ns("xe_composition_state")),
    plotlyOutput(ns("xe_composition_plot"), height = "auto"),
    notes = ie_explain(label = "How to read this card", list(
      tags$p(paste("Each point is one Xenium section, placed under its donor's status. A donor with two",
                   "sections has two points. The proportion is over the section's cells that have a",
                   "nucleus; cells with no nucleus are in no calculation.")),
      tags$p(paste("Endocrine is one class: this typing names no hormone subtype. Exocrine is one label.",
                   "Each panel has its own scale, starting at zero.")),
      tags$p(paste("Pancreas sections and lymph node sections are typed with different class lists, so",
                   "the two tissues are never drawn on one panel.")),
      tags$p(domain_glossary("donor_unit"))))
  )
}

card_xe_composition_server <- function(input, output, session, card, ctx) {
  entry <- .xe_tissue_choice(input, "xe_composition_tissue", .xe_levels(card))
  rows <- reactive(xe_composition_rows(entry()$level))
  output$xe_composition_state <- renderUI(tagList(
    .xe_state_line(xe_sections_of(entry()$level), "Each point is one section:"),
    .xe_layers_note(card$release)))
  output$xe_composition_plot <- renderPlotly({
    ie_plot_theme(xe_composition_figure(rows(), entry(), ctx$status_colors(), card$release), ctx$theme())
  })
  output$xe_composition_csv <- downloadHandler(
    filename = function() paste0("xenium_composition_", entry()$level, ".csv"),
    content = function(file) {
      r <- rows()
      out <- data.frame(acquisition_id = r$acquisition_id, donor = r$donor, donor_status = r$status,
                        tissue = r$tissue, lineage = r$lineage, lineage_display = domain_label_display(r$lineage),
                        call_state = r$state, cells = r$cells, cells_with_nucleus = r$eligible_cells,
                        percent = 100 * r$fraction, stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        card, paste0("One row per section and lineage; percent is of ", entry()$of, "."),
        "Unavailable acquisitions have no row; they are not zeros."))
    }
  )
}

# ---- Call states -----------------------------------------------------------

xe_call_state_rows <- function(tissue) {
  rows <- .xe_own_tissue(ie_release_table("xe_section_states"), tissue)
  rows[rows$availability == "measured" & is.finite(rows$fraction), , drop = FALSE]
}

xe_call_states_figure <- function(rows, release_key) {
  if (!nrow(rows)) return(plotly_islet_empty("The release holds no measured section of this tissue"))
  set <- domain_label_set("xe_call_state")
  rows <- rows[!is.na(rows$status), , drop = FALSE]
  sections <- unique(rows[, c("acquisition_id", "donor", "status")])
  sections <- sections[order(match(sections$status, domain_group_levels()), sections$donor,
                             sections$acquisition_id), , drop = FALSE]
  # A donor with two sections: each bar also carries the region name its acquisition records.
  several <- sections$donor %in% sections$donor[duplicated(sections$donor)]
  sections$name <- paste0(sections$donor, " (", sections$status, ")",
                          ifelse(several, paste0(" · ", sub("^.*:", "", sections$acquisition_id)), ""))
  sections$name <- make.unique(sections$name, sep = " · ")
  rows$name <- sections$name[match(rows$acquisition_id, sections$acquisition_id)]
  p <- plotly::plot_ly()
  for (state in intersect(set$name, unique(rows$state))) {
    part <- rows[rows$state == state, , drop = FALSE]
    p <- plotly::add_trace(
      p, y = part$name, x = 100 * part$fraction, type = "bar", orientation = "h",
      name = domain_label_display(state), marker = list(color = set$color[match(state, set$name)]),
      hoverinfo = "text",
      text = paste0("Donor ", part$donor, " (", part$status, ")<br>", part$acquisition_id, "<br>",
                    domain_label_display(state), ": ", formatC(100 * part$fraction, format = "f", digits = 1),
                    "% (", format(part$cells, big.mark = ","), " of ",
                    format(part$section_cells, big.mark = ","), " cells)"),
      textposition = "none")
  }
  fonts <- plotly_islet_fonts()
  p$x$layout$height <- 170 + 19 * nrow(sections)
  p <- plotly::layout(
    p, barmode = "stack", font = list(size = 12, family = fonts$global$family),
    xaxis = list(title = "Share of the section's cells (%)", range = c(0, 100), ticksuffix = "%",
                 tickfont = list(size = 11)),
    yaxis = list(title = "", categoryorder = "array", categoryarray = rev(sections$name),
                 tickfont = list(size = 10), automargin = TRUE),
    legend = list(orientation = "h", y = 1.02, yanchor = "bottom", title = list(text = ""),
                  traceorder = "normal"),
    margin = list(t = 40, b = 90, l = 60, r = 20))
  ie_release_stamp(plotly_islet_config(p, "xenium_call_states"), release_key, below = 72)
}

card_xe_call_states_ui <- function(ns, card) {
  ie_card(
    card, ns,
    .xe_tissue_control(ns, "xe_call_states_tissue", .xe_levels(card)),
    uiOutput(ns("xe_call_states_state")),
    plotlyOutput(ns("xe_call_states_plot"), height = "auto"),
    notes = ie_explain(label = "How to read this card", list(
      tags$p(paste("One bar is one section; its parts are the share of the section's cells in each call",
                   "state. Called: the cell has a class. Broad call only: a coarse group and no class.",
                   "Unresolved: between classes the typing could not tell apart. Uncalled: no class, with",
                   "the release's recorded reason. Unavailable: the cell has no nucleus and is in no",
                   "calculation.")),
      tags$p(paste("An acquisition the release records as unavailable has no bar; it is listed above the",
                   "figure with its recorded reason."))))
  )
}

card_xe_call_states_server <- function(input, output, session, card, ctx) {
  entry <- .xe_tissue_choice(input, "xe_call_states_tissue", .xe_levels(card))
  rows <- reactive(xe_call_state_rows(entry()$level))
  output$xe_call_states_state <- renderUI(
    .xe_state_line(xe_sections_of(entry()$level), "Each bar is one section:"))
  output$xe_call_states_plot <- renderPlotly({
    ie_plot_theme(xe_call_states_figure(rows(), card$release), ctx$theme())
  })
  output$xe_call_states_csv <- downloadHandler(
    filename = function() paste0("xenium_call_states_", entry()$level, ".csv"),
    content = function(file) {
      r <- rows()
      out <- data.frame(acquisition_id = r$acquisition_id, donor = r$donor, donor_status = r$status,
                        tissue = r$tissue, call_state = r$state, cells = r$cells,
                        section_cells = r$section_cells, percent = 100 * r$fraction, stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        card, "One row per section and call state; percent is of the section's cells.",
        "Unavailable acquisitions have no row; they are not zeros."))
    }
  )
}

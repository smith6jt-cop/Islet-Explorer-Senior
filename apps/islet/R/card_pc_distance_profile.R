# Card: Distance-to-islet profile -- one donor's cells by distance from the nearest islet.
#
# The donor is the one chosen on the Cell distribution around islets card. The database
# counts that donor's cells in bins of PC_PROFILE_STEP_UM micrometres, from
# PC_PROFILE_FROM_UM inside the border to PC_PROFILE_TO_UM outside it; every cell in that
# span is counted, none is sampled, and the cells beyond it are counted and named.
#   Composition: of all the cells at a distance, the share that is of each class.
#   Where a class lies: of all the class's cells in the span, the share at each distance.
# Cells are not independent within a donor; the card describes one donor and tests nothing.

PC_PROFILE_FROM_UM <- -100
PC_PROFILE_TO_UM <- 200
PC_PROFILE_STEP_UM <- 5
PC_PROFILE_VIEWS <- c("Composition at each distance" = "composition", "Where each class lies" = "density")
PC_PROFILE_UNITS <- c("Proportion" = "proportion", "Cells" = "count")

#' One row per distance bin and class of one donor, and the donor's cells outside the span.
pc_distance_profile <- function(donor, level) {
  label <- .pc_cell_label_sql(level)
  occupied <- ie_release_table(
    "pc_cells", partition = donor, group_by = "1, 2",
    where = "signed_dist_islet_um >= ? AND signed_dist_islet_um < ?",
    params = list(PC_PROFILE_FROM_UM, PC_PROFILE_TO_UM),
    select = paste0("CAST(floor(signed_dist_islet_um / ?) AS INTEGER) AS bin, ", label, " AS label, count(*) AS cells"),
    select_params = list(PC_PROFILE_STEP_UM))
  by_class <- ie_release_table(
    "pc_cells", partition = donor, group_by = "1",
    select = paste(label, "AS label, count(*) AS cells, count(signed_dist_islet_um) AS measured,",
                   "count(*) FILTER (WHERE signed_dist_islet_um < ?) AS inside,",
                   "count(*) FILTER (WHERE signed_dist_islet_um >= ?) AS outside"),
    select_params = list(PC_PROFILE_FROM_UM, PC_PROFILE_TO_UM))
  beyond <- as.list(colSums(by_class[c("cells", "measured", "inside", "outside")]))
  measured <- by_class$label[by_class$measured > 0]
  unavailable <- by_class$label[by_class$measured == 0]

  # The composition table can establish an assessed zero for a class with no cells.
  # Positive counts for broader detail labels may already be split into macrophage profiles.
  if (ie_release_has("pc_donor_composition")) {
    composition <- ie_release_table("pc_donor_composition", where = "donor = ?", params = list(donor))
    levels <- if (identical(level, "detail")) c("detail", "macrophage_profile") else "primary"
    absent <- composition[composition$level %in% levels & !(composition$label %in% by_class$label), ]
    zero <- absent$assessable & is.finite(absent$cells) & absent$cells == 0
    measured <- c(measured, absent$label[zero])
    unavailable <- c(unavailable, absent$label[!absent$assessable | !is.finite(absent$cells)])
  }
  labels <- unique(c(measured, unavailable))
  steps <- seq(PC_PROFILE_FROM_UM, PC_PROFILE_TO_UM - PC_PROFILE_STEP_UM, by = PC_PROFILE_STEP_UM)
  grid <- expand.grid(bin = as.integer(steps / PC_PROFILE_STEP_UM), label = labels,
                      stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  bins <- merge(grid, occupied, by = c("bin", "label"), all.x = TRUE)
  bins$cells <- as.numeric(bins$cells)
  bins$cells[is.na(bins$cells)] <- 0
  if (beyond$measured == 0) unavailable <- labels
  bins$cells[bins$label %in% unavailable] <- NA_real_
  bins$from_um <- bins$bin * PC_PROFILE_STEP_UM
  bins$bin_cells <- ave(bins$cells, bins$bin, FUN = function(n) sum(n, na.rm = TRUE))
  if (beyond$measured == 0) bins$bin_cells[] <- NA_real_
  bins$class_cells <- ave(bins$cells, bins$label, FUN = sum)
  bins$share_at_distance <- ifelse(bins$bin_cells > 0, bins$cells / bins$bin_cells, NA_real_)
  bins$class_share_per_um <- ifelse(bins$class_cells > 0, bins$cells / bins$class_cells / PC_PROFILE_STEP_UM, NA_real_)
  list(donor = donor, level = level, bins = bins, beyond = beyond, unavailable = unique(unavailable))
}

pc_distance_profile_figure <- function(profile, labels, view, unit, release_key) {
  bins <- profile$bins[profile$bins$label %in% labels$name, , drop = FALSE]
  composition <- identical(view, "composition")
  count <- identical(unit, "count")
  bins$value <- if (count) bins$cells else if (composition) bins$share_at_distance else bins$class_share_per_um
  if (!any(is.finite(bins$value))) return(plotly_islet_empty("No measured value for the selected classes and units"))
  percent <- function(x) ifelse(is.finite(x), paste0(formatC(100 * x, format = "fg", digits = 3), "%"), "unavailable")
  centre <- bins$from_um + PC_PROFILE_STEP_UM / 2
  p <- plotly::plot_ly()
  for (i in seq_len(nrow(labels))) {
    mine <- bins$label == labels$name[i]
    if (!any(is.finite(bins$value[mine]))) next
    hover <- paste0(labels$display[i], "<br>", bins$from_um[mine], " to ", bins$from_um[mine] + PC_PROFILE_STEP_UM,
                    " µm: ", .pc_count(bins$cells[mine]), " of ", .pc_count(bins$bin_cells[mine]),
                    " cells there (", percent(bins$share_at_distance[mine]), ")<br>",
                    "Share of the class's cells in the span: ", percent(bins$class_share_per_um[mine] * PC_PROFILE_STEP_UM))
    p <- if (composition) {
      plotly::add_bars(p, x = centre[mine], y = bins$value[mine], name = labels$display[i], hoverinfo = "text",
                       text = hover, textposition = "none", width = PC_PROFILE_STEP_UM,
                       marker = list(color = labels$color[i], line = list(width = 0)))
    } else {
      plotly::add_trace(p, x = centre[mine], y = bins$value[mine], type = "scatter", mode = "lines",
                        name = labels$display[i], hoverinfo = "text", text = hover,
                        line = list(width = 1.6, color = labels$color[i]))
    }
  }
  ylab <- if (count) paste0("Cells in each ", PC_PROFILE_STEP_UM, " µm of distance") else if (composition) {
    "Share of all cells at that distance"
  } else "Share of the class's cells, per µm"
  mark <- function(x, dash) list(type = "line", xref = "x", yref = "paper", x0 = x, x1 = x, y0 = 0, y1 = 1,
                                 line = list(color = IE_MUTED, width = 1, dash = dash))
  fonts <- plotly_islet_fonts()
  p <- plotly::layout(
    p, barmode = "stack", bargap = 0, font = list(size = 12, family = fonts$global$family),
    shapes = list(mark(0, "dash"), mark(20, "dot")),
    xaxis = list(title = "Distance from the nearest islet's border, µm (negative: inside the islet)",
                 range = c(PC_PROFILE_FROM_UM, PC_PROFILE_TO_UM), tickfont = list(size = 11), zeroline = FALSE),
    yaxis = list(title = ylab, rangemode = "tozero", tickfont = list(size = 11),
                 tickformat = if (count) NULL else if (composition) ".1%" else NULL),
    legend = list(orientation = "h", y = -0.2, yanchor = "top", font = list(size = 11), title = list(text = "")),
    margin = list(t = 20, b = 170, l = 70, r = 20))
  ie_release_stamp(plotly_islet_config(p, "distance_to_islet_profile"), release_key, below = 142)
}

pc_distance_profile_state <- function(profile) {
  b <- profile$beyond
  donor <- paste0("Donor ", profile$donor, " (", pc_donor_status(profile$donor), "). ")
  if (b$measured == 0) {
    return(paste0(donor, "Distance profile unavailable. No cell has a recorded distance."))
  }
  missing <- b$cells - b$measured
  paste0(donor, "Of ", .pc_count(b$measured), " cells with recorded distances, ",
         .pc_count(sum(profile$bins$cells, na.rm = TRUE)), " lie in the displayed span. ",
         .pc_count(b$outside), " lie at least ", PC_PROFILE_TO_UM, " µm outside an islet and ",
         .pc_count(b$inside), " lie deeper than ", abs(PC_PROFILE_FROM_UM), " µm inside one.",
         if (missing > 0) paste0(" Cells without a recorded distance: ", .pc_count(missing), ".") else "",
         if (length(profile$unavailable)) paste0(" Unavailable class profiles: ",
             paste(domain_label_display(profile$unavailable), collapse = ", "), ".") else "")
}

card_pc_distance_profile_ui <- function(ns, card) {
  id <- "pc_distance_profile"
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Plot", ie_segmented(ns(paste0(id, "_view")), PC_PROFILE_VIEWS)),
        ie_field("Level", ie_segmented(ns(paste0(id, "_level")), PC_CELL_LEVELS)),
        ie_field("Y axis", ie_segmented(ns(paste0(id, "_unit")), PC_PROFILE_UNITS))),
    tags$details(class = "ie-card-include", tags$summary("Include classes"),
                 uiOutput(ns(paste0(id, "_include_ui")))),
    uiOutput(ns(paste0(id, "_state"))),
    plotlyOutput(ns(paste0(id, "_plot")), height = "560px"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste0("One donor: the donor chosen on the Cell distribution around islets card. Its cells are ",
             "counted in ", PC_PROFILE_STEP_UM, " µm steps of distance from the nearest islet's border, from ",
             abs(PC_PROFILE_FROM_UM), " µm inside to ", PC_PROFILE_TO_UM, " µm outside. Every cell in that span ",
             "is counted; none is sampled. The dashed line is the border, the dotted line the outer edge ",
             "of the 20 µm peri-islet expansion."),
      paste("Composition at each distance: of all the donor's cells at a distance, the share that is",
            "of each ticked class. The share is over every class, ticked or not, so the bars do not",
            "fill the height. A flat profile is an even mix; a peak means the class gathers there."),
      paste("Where each class lies: of a class's cells in the span, the share at each distance, per µm.",
            "It also follows how much tissue lies at each distance, so it is read beside the",
            "composition, not in its place."),
      paste("Distance is to the nearest islet; endocrine clusters and single endocrine cells are not",
            "islets. The endocrine classes, Exocrine and the recorded states that are not an identity",
            "start unticked. A donor's cells are not independent of each other, and nothing is tested."),
      domain_glossary("admitted_cell")
    ), tags$p))
  )
}

card_pc_distance_profile_server <- function(input, output, session, card, ctx) {
  id <- "pc_distance_profile"
  donor <- reactive({
    choices <- unname(pc_cell_donors())
    chosen <- ctx$shared$neighborhood_donor
    if (is.null(chosen) || !(chosen %in% choices)) choices[[1]] else chosen
  })
  view <- reactive(.pc_pick(input[[paste0(id, "_view")]], unname(PC_PROFILE_VIEWS)))
  level <- reactive(.pc_pick(input[[paste0(id, "_level")]], unname(PC_CELL_LEVELS)))
  unit <- reactive(.pc_pick(input[[paste0(id, "_unit")]], unname(PC_PROFILE_UNITS)))
  profile <- reactive(pc_distance_profile(donor(), level()))
  all_labels <- reactive(pc_cell_labels(level(), unique(profile()$bins$label)))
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
    tags$p(class = "ie-card-sub", pc_distance_profile_state(profile()))
  })
  output[[paste0(id, "_plot")]] <- renderPlotly({
    ie_plot_theme(pc_distance_profile_figure(profile(), labels(), view(), unit(), card$release), ctx$theme())
  })
  output[[paste0(id, "_csv")]] <- downloadHandler(
    filename = function() "distance_to_islet_profile_one_donor.csv",
    content = function(file) {
      b <- profile()$bins
      out <- data.frame(donor = rep(profile()$donor, nrow(b)), distance_from_um = b$from_um,
                        distance_to_um = b$from_um + PC_PROFILE_STEP_UM, class = b$label,
                        class_display = domain_label_display(b$label), cells = b$cells,
                        cells_all_classes_at_distance = b$bin_cells, class_cells_in_span = b$class_cells,
                        share_at_distance = b$share_at_distance, class_share_per_um = b$class_share_per_um,
                        stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        utils::modifyList(card, list(unit = "distance step x class, one donor")),
        "Counts use cells with recorded distances. NA marks an unavailable count or an undefined share. Negative distances are inside the nearest islet."))
    }
  )
}

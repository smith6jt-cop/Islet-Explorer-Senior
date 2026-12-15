# Card: Selected endocrine object -- one object of one donor, cell by cell.
#
# The donor is the one chosen on the Tissue Scatter Plot card. An endocrine object is an
# islet, an endocrine cluster or a single endocrine cell, as the release classes it. The card
# draws the object's own cells, the cells of its peri-islet expansion (an islet has one) and
# the cells near it, each at its centre: the release holds no outline of a cell or of an
# object, so none is drawn. A cell that lies in the expansions of two or more islets is
# assigned by the release to none of them and is drawn as such.

PC_OBJECT_MARGIN_UM <- 45
PC_OBJECT_ROLES <- c(object = "In this object", expansion = "In this islet's peri-islet expansion",
                     shared = "In the expansions of two or more islets", near = "Near it")

#' One row per endocrine object of a donor: its class, cells and the box its cells span.
pc_objects_of <- function(donor) {
  objects <- ie_release_table(
    "pc_cells", partition = donor, where = "endocrine_object_id IS NOT NULL", group_by = "1, 2",
    select = paste("endocrine_object_class AS object_class, endocrine_object_id AS object, count(*) AS cells,",
                   "min(x_um) AS x0, max(x_um) AS x1, min(y_um) AS y0, max(y_um) AS y1"))
  objects <- objects[order(-objects$cells, objects$object), , drop = FALSE]
  islets <- ie_release_table("pc_islets", columns = c("islet_id", "islet_key"), where = "donor = ?",
                             params = list(donor))
  key <- islets$islet_key[match(objects$object, islets$islet_id)]
  objects$name <- ifelse(is.na(key), substr(objects$object, 1, 8), gsub("_", " ", key, fixed = TRUE))
  rownames(objects) <- NULL
  objects
}

pc_object_classes <- function(objects) {
  declared <- domain_label_set("pc_object_class")
  declared <- declared[declared$name %in% objects$object_class, , drop = FALSE]
  stats::setNames(declared$name, declared$display)
}

pc_object_choices <- function(objects, object_class) {
  mine <- objects[objects$object_class == object_class, , drop = FALSE]
  stats::setNames(mine$object, paste0(mine$name, " · ", .pc_count(mine$cells),
                                      ifelse(mine$cells == 1, " cell", " cells")))
}

#' The cells in and around one object, each with the part it plays.
pc_object_cells <- function(donor, object, level) {
  box <- object[c("x0", "x1", "y0", "y1")]
  window <- c(box$x0 - PC_OBJECT_MARGIN_UM, box$x1 + PC_OBJECT_MARGIN_UM,
              box$y0 - PC_OBJECT_MARGIN_UM, box$y1 + PC_OBJECT_MARGIN_UM)
  cells <- ie_release_table(
    "pc_cells", partition = donor, where = "x_um >= ? AND x_um <= ? AND y_um >= ? AND y_um <= ?",
    params = as.list(window),
    select = paste0("object_id, x_um, y_um, signed_dist_islet_um, islet_region, islet_membership_count, ",
                    "islet_id, endocrine_object_id, ", .pc_cell_label_sql(level), " AS label"))
  same <- function(x) !is.na(x) & x == object$object
  cells$role <- ifelse(same(cells$endocrine_object_id), "object",
                ifelse(same(cells$islet_id) & cells$islet_region == PC_REGION$peri, "expansion",
                ifelse(cells$islet_region == PC_REGION$shared, "shared", "near")))
  cells$role <- factor(cells$role, levels = names(PC_OBJECT_ROLES))
  cells
}

pc_object_figure <- function(cells, object, level, release_key) {
  if (!nrow(cells)) return(plotly_islet_empty("The release holds no cell of this object"))
  labels <- pc_cell_labels(level, unique(cells$label))
  # The part a cell plays is its marker's size and edge; its class is the colour.
  style <- list(object = list(size = 11, opacity = 1, width = 1.6), expansion = list(size = 9, opacity = 1, width = 0.6),
                shared = list(size = 9, opacity = 1, width = 0.6), near = list(size = 5, opacity = 0.45, width = 0))
  symbol <- c(object = "circle", expansion = "circle", shared = "diamond", near = "circle")
  p <- plotly::plot_ly()
  listed <- character(0)
  # Nearby cells first, the object's own cells last, so the object is drawn on top; the
  # legend takes each class once, from the largest mark it has.
  for (role in rev(names(PC_OBJECT_ROLES))) for (i in seq_len(nrow(labels))) {
    part <- cells[cells$role == role & cells$label == labels$name[i], , drop = FALSE]
    if (!nrow(part)) next
    p <- plotly::add_trace(
      p, x = part$x_um, y = part$y_um, type = "scatter", mode = "markers", name = labels$display[i],
      legendgroup = labels$name[i], showlegend = FALSE, hoverinfo = "text",
      marker = list(size = style[[role]]$size, opacity = style[[role]]$opacity, symbol = symbol[[role]],
                    color = labels$color[i], line = list(width = style[[role]]$width, color = IE_INK)),
      text = paste0(labels$display[i], "<br>", PC_OBJECT_ROLES[[role]],
                    ifelse(part$islet_membership_count > 1,
                           paste0(" (", part$islet_membership_count, " expansions)"), ""),
                    "<br>", formatC(part$signed_dist_islet_um, format = "f", digits = 1),
                    " µm from the nearest islet's border<br>Cell ", part$object_id))
  }
  # One legend entry per class: the last trace drawn for it (its largest mark).
  for (k in rev(seq_along(p$x$attrs))) {
    group <- p$x$attrs[[k]]$legendgroup
    if (is.null(group) || group %in% listed) next
    p$x$attrs[[k]]$showlegend <- TRUE
    listed <- c(listed, group)
  }
  fonts <- plotly_islet_fonts()
  axis <- list(showgrid = FALSE, zeroline = FALSE, tickfont = list(size = 11), ticksuffix = " µm", title = "")
  p <- plotly::layout(
    p, font = list(size = 12, family = fonts$global$family),
    xaxis = c(axis, list(constrain = "domain")),
    yaxis = c(axis, list(autorange = "reversed", scaleanchor = "x", constrain = "domain")),
    legend = list(orientation = "h", y = -0.1, yanchor = "top", itemclick = FALSE, itemdoubleclick = FALSE,
                  font = list(size = 11), title = list(text = "")),
    margin = list(t = 10, b = 140, l = 60, r = 20))
  ie_release_stamp(plotly_islet_config(p, "selected_endocrine_object"), release_key, below = 112)
}

#' The sentence above the figure: what the release records for the object and what is drawn.
pc_object_state <- function(donor, object, cells) {
  n <- table(cells$role)
  class_name <- domain_label_display(object$object_class)
  # An islet's name already says what it is ("Islet 12"); another object's is part of its key.
  named <- if (startsWith(object$name, class_name)) object$name else paste0(tolower(class_name), " ", object$name)
  lines <- paste0("Donor ", donor, " (", pc_donor_status(donor), "), ", named, ": ",
                  .pc_count(n[["object"]]), if (n[["object"]] == 1) " cell." else " cells.")
  islet <- ie_release_table("pc_islets", where = "islet_id = ? AND donor = ?", params = list(object$object, donor))
  if (nrow(islet)) {
    density <- if (isTRUE(islet$density_eligible) && is.finite(islet$combined_immune_per_mm2)) {
      paste0(.pc_count(round(islet$combined_immune_per_mm2)), " immune cells per mm² in its core and expansion together")
    } else "its immune density was not assessed: unavailable, not zero"
    lines <- c(lines, paste0(
      "The release records: core ", .pc_count(round(islet$core_area_um2)), " µm², ",
      .pc_count(islet$n_core), " core cells, ", .pc_count(islet$n_peri),
      " memberships in its peri-islet expansion; ", density, "."))
  }
  c(lines, paste0("Drawn: ", .pc_count(n[["expansion"]]), " cells in this islet's expansion alone, ",
                  .pc_count(n[["shared"]]), " in the expansions of two or more islets, ",
                  .pc_count(n[["near"]]), " others within ", PC_OBJECT_MARGIN_UM, " µm."))
}

card_pc_selected_object_ui <- function(ns, card) {
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Object class", uiOutput(ns("pc_selected_object_class_ui"))),
        ie_field("Object", selectizeInput(ns("pc_selected_object_object"), NULL, choices = NULL, width = "320px")),
        ie_field("Colour by", ie_segmented(ns("pc_selected_object_level"), PC_CELL_LEVELS))),
    uiOutput(ns("pc_selected_object_state")),
    plotlyOutput(ns("pc_selected_object_plot"), height = "560px"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("The donor chosen on the Tissue Scatter Plot card. Choose one of its endocrine objects: an",
            "islet, an endocrine cluster or a single endocrine cell, as the release classes them.",
            "Objects are listed largest first."),
      paste("Each mark is one cell at its centre, coloured by its class. Large marks with a dark edge",
            "are the object's own cells; middle-sized marks are cells of this islet's peri-islet",
            "expansion; diamonds are cells that lie in the expansions of two or more islets; small",
            "faint marks are other cells nearby."),
      paste("A cell in the expansions of two or more islets is assigned by the release to none of",
            "them, so an islet's expansion as drawn can hold fewer cells than the memberships the",
            "release records for it."),
      paste("The release holds each cell's centre and not its outline, and no outline of the object,",
            "so neither is drawn. The Viewer tab shows the images themselves."),
      domain_glossary("object"),
      domain_glossary("peri_islet_expansion")
    ), tags$p))
  )
}

card_pc_selected_object_server <- function(input, output, session, card, ctx) {
  donor <- reactive({
    choices <- unname(pc_cell_donors())
    chosen <- ctx$shared$spatial_donor
    if (is.null(chosen) || !(chosen %in% choices)) choices[[1]] else chosen
  })
  objects <- reactive(pc_objects_of(donor()))
  level <- reactive(.pc_pick(input$pc_selected_object_level, unname(PC_CELL_LEVELS)))
  object_class <- reactive({
    classes <- unname(pc_object_classes(objects()))
    if (!length(classes)) return(NULL)
    .pc_pick(input$pc_selected_object_class, classes)
  })
  output$pc_selected_object_class_ui <- renderUI({
    classes <- pc_object_classes(objects())
    if (!length(classes)) return(tags$span(class = "ie-card-sub", "This donor has no endocrine object"))
    ie_segmented(session$ns("pc_selected_object_class"), classes)
  })
  observe({
    if (is.null(object_class())) return()
    updateSelectizeInput(session, "pc_selected_object_object", server = TRUE,
                         choices = pc_object_choices(objects(), object_class()))
  })
  object <- reactive({
    if (is.null(object_class())) return(NULL)
    mine <- objects()[objects()$object_class == object_class(), , drop = FALSE]
    if (!nrow(mine)) return(NULL)
    # Until the list for this donor and class has reached the browser the input is empty or
    # still names an object of the previous list: the first object stands in, unlogged.
    chosen <- input$pc_selected_object_object
    if (is.null(chosen) || !(chosen %in% mine$object)) chosen <- mine$object[[1]]
    mine[match(chosen, mine$object), , drop = FALSE]
  })
  cells <- reactive({
    if (is.null(object())) return(NULL)
    pc_object_cells(donor(), object(), level())
  })

  output$pc_selected_object_state <- renderUI({
    if (is.null(cells())) return(.pc_state_lines("This donor has no endocrine object."))
    .pc_state_lines(pc_object_state(donor(), object(), cells()))
  })
  output$pc_selected_object_plot <- renderPlotly({
    if (is.null(cells())) return(ie_plot_theme(plotly_islet_empty("This donor has no endocrine object"), ctx$theme()))
    ie_plot_theme(pc_object_figure(cells(), object(), level(), card$release), ctx$theme())
  })
  output$pc_selected_object_csv <- downloadHandler(
    filename = function() "selected_endocrine_object_cells.csv",
    content = function(file) {
      shown <- cells()
      out <- if (is.null(shown)) NULL else data.frame(
        object_id = shown$object_id, donor = donor(), part = unname(PC_OBJECT_ROLES[as.character(shown$role)]),
        class = shown$label, class_display = domain_label_display(shown$label),
        islet_region = shown$islet_region, islet_membership_count = shown$islet_membership_count,
        x_um = shown$x_um, y_um = shown$y_um, signed_dist_islet_um = shown$signed_dist_islet_um,
        stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        utils::modifyList(card, list(unit = "cell in or near the object, one donor")),
        if (!is.null(object())) paste0("Object: ", object()$object, " (", object()$object_class, ")"),
        "A membership count above 1: the cell lies in the peri-islet expansions of that many islets.",
        "signed_dist_islet_um: distance from the nearest islet's border; negative is inside it."))
    }
  )
}

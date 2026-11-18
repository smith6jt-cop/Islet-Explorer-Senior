# Card: Endocrine objects per donor -- how many islets, endocrine clusters and single
# endocrine cells each donor's section holds, and the classes of their cells.
#
# Counted by the exporter from every donor's cells (`pc_endocrine_objects`): an object is
# counted when it holds at least one admitted cell. One mark is one donor. A count is not a
# rate: sections differ in area and the release holds no tissue area, so nothing here is
# divided by one and no line joins or summarises the donors.

PC_OBJECT_VIEWS <- c("Objects" = "objects", "Their cells, by class" = "cells")

#' One row per donor and object class: objects and cells. A donor whose cells were read and
#' that has no object of a class has a measured zero.
pc_object_counts <- function() {
  rows <- ie_release_table("pc_endocrine_objects")
  donors <- ie_release_table("pc_donors")
  ids <- ie_donor_order(donors$donor, donors$disease)
  ids <- ids[ids %in% ie_release_partitions("pc_cells")]
  classes <- domain_label_set("pc_object_class")$name
  classes <- classes[classes %in% rows$object_class]
  whole <- unique(rows[, c("donor", "object_class", "objects", "object_cells")])
  grid <- expand.grid(donor = ids, object_class = classes, stringsAsFactors = FALSE)
  at <- match(paste(grid$donor, grid$object_class), paste(whole$donor, whole$object_class))
  grid$objects <- ifelse(is.na(at), 0, whole$objects[at])
  grid$cells <- ifelse(is.na(at), 0, whole$object_cells[at])
  grid$status <- as.character(domain_status_level(donors$disease[match(grid$donor, donors$donor)]))
  grid
}

#' One row per donor and class of cell, for the objects of one object class.
pc_object_cells_by_class <- function(object_class) {
  rows <- ie_release_table("pc_endocrine_objects", where = "object_class = ?", params = list(object_class))
  rows[, c("donor", "primary", "cells", "objects_with_class")]
}

pc_object_counts_figure <- function(counts, by_class, object_class, view, status_colors, release_key) {
  counts <- counts[counts$object_class == object_class, , drop = FALSE]
  if (!nrow(counts)) return(plotly_islet_empty("The release holds no endocrine object of this class"))
  name <- domain_label_display(object_class)
  fonts <- plotly_islet_fonts()
  p <- plotly::plot_ly()
  if (identical(view, "cells")) {
    donors <- paste0(counts$donor, " (", counts$status, ")")
    labels <- pc_cell_labels("primary", unique(by_class$primary))
    for (i in seq_len(nrow(labels))) {
      part <- by_class[by_class$primary == labels$name[i], , drop = FALSE]
      cells <- part$cells[match(counts$donor, part$donor)]
      cells[is.na(cells)] <- 0
      p <- plotly::add_bars(p, x = donors, y = cells, name = labels$display[i],
                            marker = list(color = labels$color[i]), hoverinfo = "text",
                            text = paste0("Donor ", donors, "<br>", labels$display[i], ": ", .pc_count(cells),
                                          " cells in its ", .pc_count(counts$objects), " objects (", name, ")"))
    }
    p <- plotly::layout(p, barmode = "stack",
                        xaxis = list(title = "", categoryorder = "array", categoryarray = donors, tickangle = -90,
                                     tickfont = list(size = 10)),
                        yaxis = list(title = paste0("Cells in objects: ", name), rangemode = "tozero"))
  } else {
    statuses <- domain_group_levels()
    offset <- stats::ave(seq_len(nrow(counts)), counts$status, FUN = function(i) {
      if (length(i) <= 1L) 0 else seq(-0.3, 0.3, length.out = length(i))
    })
    for (status in statuses) {
      part <- counts[counts$status == status, , drop = FALSE]
      if (!nrow(part)) next
      p <- plotly::add_trace(
        p, x = match(status, statuses) + offset[counts$status == status], y = part$objects,
        type = "scatter", mode = "markers", name = status, hoverinfo = "text",
        marker = list(size = 10, color = unname(status_colors[status])),
        text = paste0("Donor ", part$donor, " (", status, ")<br>", name, ": ", .pc_count(part$objects),
                      " objects, ", .pc_count(part$cells), " cells",
                      ifelse(part$objects == 0, "<br>a measured zero", "")))
    }
    p <- plotly::layout(p,
                        xaxis = list(title = "", tickmode = "array", tickvals = seq_along(statuses),
                                     ticktext = statuses, range = c(0.4, length(statuses) + 0.6),
                                     showgrid = FALSE, zeroline = FALSE),
                        yaxis = list(title = paste0("Objects in the section: ", name), rangemode = "tozero"))
  }
  p <- plotly::layout(p, font = list(size = 12, family = fonts$global$family),
                      legend = list(orientation = "h", y = 1.02, yanchor = "bottom", title = list(text = "")),
                      margin = list(t = 40, b = 110, l = 70, r = 20))
  ie_release_stamp(plotly_islet_config(p, "endocrine_objects_per_donor"), release_key, below = 96)
}

card_pc_endocrine_objects_ui <- function(ns, card) {
  classes <- domain_label_set("pc_object_class")
  classes <- classes[classes$name %in% ie_release_table("pc_endocrine_objects", columns = "object_class")$object_class, ]
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Object class", ie_segmented(ns("pc_endocrine_objects_class"),
                                              stats::setNames(classes$name, classes$display))),
        ie_field("Show", ie_segmented(ns("pc_endocrine_objects_view"), PC_OBJECT_VIEWS))),
    uiOutput(ns("pc_endocrine_objects_state")),
    plotlyOutput(ns("pc_endocrine_objects_plot"), height = "480px"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("Objects: one point per donor, the number of objects of the chosen class in its section,",
            "grouped by the donor's status. Their cells, by class: one bar per donor, the admitted",
            "cells lying in those objects, by the release's class of each cell."),
      paste("An object is counted when it holds at least one admitted cell. A donor with none of a",
            "class has a measured zero: all its cells were read."),
      paste("A count is not a rate. Sections differ in area and the release holds no tissue area, so a",
            "larger count can be a larger section. No line joins or summarises the donors, and the",
            "card makes no comparison between them."),
      domain_glossary("object"),
      domain_glossary("admitted_cell")
    ), tags$p))
  )
}

card_pc_endocrine_objects_server <- function(input, output, session, card, ctx) {
  counts <- reactive(pc_object_counts())
  object_class <- reactive(.pc_pick(input$pc_endocrine_objects_class, unique(counts()$object_class)))
  view <- reactive(.pc_pick(input$pc_endocrine_objects_view, unname(PC_OBJECT_VIEWS)))
  by_class <- reactive(pc_object_cells_by_class(object_class()))

  output$pc_endocrine_objects_state <- renderUI({
    mine <- counts()[counts()$object_class == object_class(), , drop = FALSE]
    tags$p(class = "ie-card-sub", paste0(
      domain_label_display(object_class()), ": ", .pc_count(sum(mine$objects)), " objects holding ",
      .pc_count(sum(mine$cells)), " admitted cells, in ", nrow(mine), " donors; a donor has between ",
      .pc_count(min(mine$objects)), " and ", .pc_count(max(mine$objects)), ". Counts, not rates."))
  })
  output$pc_endocrine_objects_plot <- renderPlotly({
    ie_plot_theme(pc_object_counts_figure(counts(), by_class(), object_class(), view(), ctx$status_colors(),
                                          card$release), ctx$theme())
  })
  output$pc_endocrine_objects_csv <- downloadHandler(
    filename = function() "endocrine_objects_per_donor.csv",
    content = function(file) {
      rows <- ie_release_table("pc_endocrine_objects")
      out <- data.frame(
        donor = rows$donor, donor_status = as.character(domain_status_level(rows$disease)),
        object_class = rows$object_class, objects = rows$objects, object_cells = rows$object_cells,
        cell_class = rows$primary, cells = rows$cells, objects_with_class = rows$objects_with_class,
        stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        utils::modifyList(card, list(unit = "donor x object class x class of cell")),
        "objects and object_cells repeat on every row of one donor and object class.",
        "A donor and object class with no row: a measured zero. Counts, not rates."))
    }
  )
}

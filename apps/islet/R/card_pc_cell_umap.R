# Card: UMAP -- the release's own display embedding of sampled cells, one donor at a time.
#
# The release fits one embedding on a sample of cells drawn from every donor, stratified by
# class, and holds it (`pc_cell_umap`). The app fits nothing. One donor's sampled cells are
# drawn on the axes of the whole embedding. A sampled cell that lacks a marker the embedding
# uses has no position: it is counted and named, never placed.

#' The limits of the whole embedding (every donor's placed cells), with a small margin.
pc_umap_limits <- function() {
  range <- ie_release_table(
    "pc_cell_umap", where = "umap_x IS NOT NULL AND umap_y IS NOT NULL",
    select = "min(umap_x) AS x0, max(umap_x) AS x1, min(umap_y) AS y0, max(umap_y) AS y1, count(*) AS cells")
  pad <- 0.025 * c(range$x1 - range$x0, range$y1 - range$y0)
  list(x = c(range$x0 - pad[1], range$x1 + pad[1]), y = c(range$y0 - pad[2], range$y1 + pad[2]),
       cells = range$cells)
}

pc_umap_donors <- function() {
  donors <- ie_release_table("pc_donors")
  ids <- ie_donor_order(donors$donor, donors$disease)
  ids <- ids[ids %in% ie_release_table("pc_cell_umap", columns = "donor")$donor]
  status <- as.character(domain_status_level(donors$disease[match(ids, donors$donor)]))
  stats::setNames(ids, paste0(ids, " (", status, ")"))
}

#' One donor's sampled cells, each with its label at a level and whether it has a position.
pc_umap_cells <- function(donor, level) {
  cells <- ie_release_table("pc_cell_umap", where = "donor = ?", params = list(donor))
  stopifnot("a UMAP view holds one donor" = length(unique(cells$donor)) <= 1L)
  cells$label <- pc_cell_label(cells, level)
  cells$placed <- is.finite(cells$umap_x) & is.finite(cells$umap_y)
  cells
}

pc_umap_figure <- function(cells, level, limits, release_key) {
  placed <- cells[cells$placed, , drop = FALSE]
  if (!nrow(placed)) return(plotly_islet_empty("No sampled cell of this donor has a position in the embedding"))
  labels <- pc_cell_labels(level, unique(placed$label))
  p <- plotly::plot_ly()
  for (i in seq_len(nrow(labels))) {
    mine <- placed[placed$label == labels$name[i], , drop = FALSE]
    p <- plotly::add_trace(
      p, x = mine$umap_x, y = mine$umap_y, type = "scatter", mode = "markers", name = labels$display[i],
      hoverinfo = "text", marker = list(size = 5, opacity = 0.8, color = labels$color[i]),
      text = paste0(labels$display[i], "<br>Cell ", mine$object_id))
  }
  fonts <- plotly_islet_fonts()
  axis <- list(title = "", showticklabels = FALSE, ticks = "", showgrid = FALSE, zeroline = FALSE)
  p <- plotly::layout(
    p, font = list(size = 12, family = fonts$global$family),
    xaxis = c(axis, list(range = limits$x, constrain = "domain")),
    yaxis = c(axis, list(range = limits$y, scaleanchor = "x", constrain = "domain")),
    legend = list(orientation = "h", y = -0.03, yanchor = "top", font = list(size = 11), title = list(text = ""),
                  itemsizing = "constant"),
    margin = list(t = 10, b = 130, l = 20, r = 20))
  ie_release_stamp(plotly_islet_config(p, "cell_umap"), release_key, below = 108)
}

card_pc_cell_umap_ui <- function(ns, card) {
  descriptor <- ie_release_descriptor(card$release)
  markers <- unlist(descriptor$markers_used_for_pancreas_umap %||% list(), use.names = FALSE)
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Donor", selectInput(ns("pc_cell_umap_donor"), NULL, choices = pc_umap_donors())),
        ie_field("Colour by", ie_segmented(ns("pc_cell_umap_level"), PC_CELL_LEVELS))),
    uiOutput(ns("pc_cell_umap_state")),
    plotlyOutput(ns("pc_cell_umap_plot"), height = "560px"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("The embedding is the release's own: it was fitted once, on a sample of cells from every",
            "donor, from their marker values. The app fits nothing. Each point is one sampled cell of",
            "the chosen donor, placed where the release placed it and coloured by its class."),
      paste("The sample is stratified by class, so a rare class is drawn in larger numbers than its",
            "share of the tissue. The map shows which classes have alike marker profiles; it does not",
            "show how common a class is."),
      paste("One donor is shown at a time, on the axes of the whole embedding. A class that sits in",
            "the same place in two donors has alike marker values there, and nothing more is read",
            "from it."),
      if (length(markers)) paste0(
        "The release records the ", length(markers), " markers the embedding uses: ",
        paste(markers, collapse = ", "), ". A sampled cell without a value of one of them has no ",
        "position: unavailable, not placed."),
      domain_glossary("donor_unit")
    ), tags$p))
  )
}

card_pc_cell_umap_server <- function(input, output, session, card, ctx) {
  donors <- unname(pc_umap_donors())
  donor <- reactive(.pc_pick(input$pc_cell_umap_donor, donors))
  level <- reactive(.pc_pick(input$pc_cell_umap_level, unname(PC_CELL_LEVELS)))
  cells <- reactive(pc_umap_cells(donor(), level()))
  limits <- reactive(pc_umap_limits())

  output$pc_cell_umap_state <- renderUI({
    shown <- cells()
    missing <- sum(!shown$placed)
    tags$p(class = "ie-card-sub", paste0(
      "Donor ", donor(), " (", pc_donor_status(donor()), "): ", .pc_count(sum(shown$placed)), " of its ",
      .pc_count(nrow(shown)), " sampled cells have a position. ",
      if (missing) paste0(.pc_count(missing), if (missing == 1) " has" else " have",
                          " none: a marker of the embedding is missing for them. Unavailable, not placed. ") else "",
      "The whole embedding holds ", .pc_count(limits()$cells), " placed cells of ", length(donors), " donors."))
  })
  output$pc_cell_umap_plot <- renderPlotly({
    ie_plot_theme(pc_umap_figure(cells(), level(), limits(), card$release), ctx$theme())
  })
  output$pc_cell_umap_csv <- downloadHandler(
    filename = function() "cell_umap_one_donor.csv",
    content = function(file) {
      shown <- cells()
      out <- data.frame(object_id = shown$object_id, donor = shown$donor,
                        donor_status = as.character(domain_status_level(shown$disease)),
                        class = shown$label, class_display = domain_label_display(shown$label),
                        state = domain_label_display(shown$umap_status), umap_x = shown$umap_x,
                        umap_y = shown$umap_y, stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        utils::modifyList(card, list(unit = "sampled cell, one donor")),
        "The release's own embedding of a class-stratified sample; the app fits nothing.",
        "An empty position is unavailable: the cell lacks a marker the embedding uses."))
    }
  )
}

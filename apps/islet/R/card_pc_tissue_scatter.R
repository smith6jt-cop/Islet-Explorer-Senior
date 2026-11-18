# Card: Tissue Scatter Plot -- one donor's cells at their positions.
#
# A donor has up to a few million cells, so what is drawn depends on the window, and the card
# says which it is:
#   - a window that holds at most PC_TISSUE_MARKS cells: every cell, one marker each;
#   - a larger window: an image. The database counts the window's cells per pixel and class;
#     every cell is counted, none is sampled. A pixel shows the class with the most cells in
#     it; on a tie a class other than Exocrine and the recorded states that are not an
#     identity, then the class the domain file lists first.
# Zooming asks the server for the new window. Nothing is read for a second donor.

PC_TISSUE_SHOW <- c("All cells" = "all", "Core + peri-islet expansion" = "core_peri", "Core only" = "core")
PC_TISSUE_PIXELS <- 840L
# A pixel is never smaller than this, about the width of a cell, so a cell stays visible
# when a zoomed window still holds too many cells to mark one by one.
PC_TISSUE_MIN_PIXEL_UM <- 8
PC_TISSUE_MARKS <- 6000L
PC_TISSUE_SOURCE <- "pc_tissue_scatter"

#' The extent of a donor's cells and how many there are.
pc_tissue_extent <- function(donor) {
  ie_release_table("pc_cells", partition = donor,
                   select = "min(x_um) AS x0, max(x_um) AS x1, min(y_um) AS y0, max(y_um) AS y1, count(*) AS cells")
}

.pc_tissue_regions <- function(show) {
  switch(show, core = PC_REGION$core, core_peri = unlist(PC_REGION[c("core", "peri", "shared")], use.names = FALSE),
         NULL)
}

#' A window inside the donor's extent. `window` is c(x0, x1, y0, y1) or NULL for the whole.
.pc_tissue_window <- function(extent, window = NULL) {
  whole <- c(extent$x0, extent$x1, extent$y0, extent$y1)
  if (is.null(window) || length(window) != 4L || !all(is.finite(window))) return(whole)
  x <- sort(pmin(pmax(window[1:2], whole[1]), whole[2]))
  y <- sort(pmin(pmax(window[3:4], whole[3]), whole[4]))
  if (diff(x) <= 0 || diff(y) <= 0) return(whole)
  c(x, y)
}

#' What the card draws for one donor and window: `kind` is "cells" (one row per cell) or
#' "image" (one row per pixel and class, with its count).
pc_tissue_view <- function(donor, level, show, window = NULL) {
  extent <- pc_tissue_extent(donor)
  win <- .pc_tissue_window(extent, window)
  where <- "x_um >= ? AND x_um <= ? AND y_um >= ? AND y_um <= ?"
  params <- as.list(win)
  regions <- .pc_tissue_regions(show)
  if (!is.null(regions)) {
    where <- paste0(where, " AND islet_region IN (", paste(rep("?", length(regions)), collapse = ", "), ")")
    params <- c(params, as.list(regions))
  }
  label <- .pc_cell_label_sql(level)
  by_label <- ie_release_table("pc_cells", partition = donor, select = paste0(label, " AS label, count(*) AS cells"),
                               where = where, params = params, group_by = "1")
  n <- sum(by_label$cells)
  view <- list(donor = donor, level = level, show = show, window = win, whole = is.null(window),
               extent = extent, n = n, by_label = by_label)
  if (n <= PC_TISSUE_MARKS) {
    view$kind <- "cells"
    view$cells <- ie_release_table(
      "pc_cells", partition = donor, where = where, params = params,
      select = paste0("object_id, x_um, y_um, signed_dist_islet_um, islet_region, ", label, " AS label"))
    return(view)
  }
  view$kind <- "image"
  view$pixel_um <- max(max(win[2] - win[1], win[4] - win[3]) / PC_TISSUE_PIXELS, PC_TISSUE_MIN_PIXEL_UM)
  view$bins <- ie_release_table(
    "pc_cells", partition = donor, where = where, params = params, group_by = "1, 2, 3",
    select = paste0("CAST(floor((x_um - ?) / ?) AS INTEGER) AS ix, CAST(floor((y_um - ?) / ?) AS INTEGER) AS iy, ",
                    label, " AS label, count(*) AS cells"),
    select_params = list(win[1], view$pixel_um, win[3], view$pixel_um))
  view
}

#' The class each pixel shows: the one with the most cells in it; on a tie a class that is
#' not a ground class, then the domain file's order. Returns one row per pixel holding a cell.
pc_tissue_pixels <- function(bins, labels) {
  ground <- bins$label %in% pc_cell_ground(labels)
  rank <- match(bins$label, labels$name)
  pixel <- paste(bins$ix, bins$iy)
  first <- order(pixel, -bins$cells, ground, rank)
  first <- first[!duplicated(pixel[first])]
  bins[first, c("ix", "iy", "label"), drop = FALSE]
}

#' The image of a view as a PNG data address: one pixel per bin, empty pixels transparent.
pc_tissue_image <- function(view, labels) {
  pixels <- pc_tissue_pixels(view$bins, labels)
  nx <- max(1L, as.integer(ceiling((view$window[2] - view$window[1]) / view$pixel_um)))
  ny <- max(1L, as.integer(ceiling((view$window[4] - view$window[3]) / view$pixel_um)))
  ix <- pmin(pixels$ix, nx - 1L) + 1L
  iy <- pmin(pixels$iy, ny - 1L) + 1L
  rgb <- grDevices::col2rgb(labels$color[match(pixels$label, labels$name)]) / 255
  image <- array(0, dim = c(ny, nx, 4L))
  at <- cbind(iy, ix)
  for (channel in 1:3) image[cbind(at, channel)] <- rgb[channel, ]
  image[cbind(at, 4L)] <- 1
  list(uri = base64enc::dataURI(png::writePNG(image), mime = "image/png"), nx = nx, ny = ny)
}

pc_tissue_figure <- function(view, release_key) {
  if (!view$n) return(plotly_islet_empty("No cell of this donor lies in this window with this choice"))
  labels <- pc_cell_labels(view$level, view$by_label$label)
  win <- view$window
  p <- plotly::plot_ly(source = PC_TISSUE_SOURCE)
  images <- list()
  if (identical(view$kind, "image")) {
    drawn <- pc_tissue_image(view, labels)
    images <- list(list(source = drawn$uri, xref = "x", yref = "y", x = win[1], y = win[3],
                        sizex = drawn$nx * view$pixel_um, sizey = drawn$ny * view$pixel_um,
                        xanchor = "left", yanchor = "top", sizing = "stretch", layer = "below"))
    # Two unseen marks give the axes their window; the cells are in the image.
    p <- plotly::add_trace(p, x = win[1:2], y = win[3:4], type = "scatter", mode = "markers",
                           marker = list(size = 1, opacity = 0), hoverinfo = "none", showlegend = FALSE)
    p <- .pc_legend_traces(p, labels, at = c(win[1] - 10 * (win[2] - win[1]), win[3]))
  } else {
    cells <- view$cells
    regions <- domain_label_display(cells$islet_region)
    for (i in seq_len(nrow(labels))) {
      mine <- cells$label == labels$name[i]
      if (!any(mine)) next
      p <- plotly::add_trace(
        p, x = cells$x_um[mine], y = cells$y_um[mine], type = "scatter", mode = "markers",
        name = labels$display[i], hoverinfo = "text",
        marker = list(size = 6, color = labels$color[i], line = list(width = 0)),
        text = paste0(labels$display[i], "<br>", regions[mine], "<br>",
                      formatC(cells$signed_dist_islet_um[mine], format = "f", digits = 1),
                      " µm from the nearest islet's border (negative: inside)<br>Cell ", cells$object_id[mine]))
    }
  }
  fonts <- plotly_islet_fonts()
  axis <- list(showgrid = FALSE, zeroline = FALSE, tickfont = list(size = 11), ticksuffix = " µm")
  p <- plotly::layout(
    p, images = images, font = list(size = 12, family = fonts$global$family), dragmode = "zoom",
    xaxis = c(axis, list(title = "", range = win[1:2], constrain = "domain")),
    yaxis = c(axis, list(title = "", range = win[4:3], scaleanchor = "x", constrain = "domain")),
    legend = list(orientation = "h", y = -0.08, yanchor = "top", itemclick = FALSE, itemdoubleclick = FALSE,
                  font = list(size = 11), title = list(text = "")),
    margin = list(t = 10, b = 140, l = 60, r = 20))
  p <- plotly::event_register(p, "plotly_relayout")
  ie_release_stamp(plotly_islet_config(p, "tissue_scatter"), release_key, below = 112)
}

#' The window a zoom asks for, from plotly's relayout message; NULL to show the whole donor,
#' NA to leave the window as it is.
pc_tissue_zoom <- function(event, current) {
  if (is.null(event) || !is.list(event)) return(NA)
  if (isTRUE(event[["xaxis.autorange"]]) || isTRUE(event[["yaxis.autorange"]])) return(NULL)
  keys <- c("xaxis.range[0]", "xaxis.range[1]", "yaxis.range[0]", "yaxis.range[1]")
  asked <- vapply(keys, function(key) {
    value <- event[[key]]
    if (islet_valid_bounded_number(value, -1e7, 1e7, "card_choice_invalid")) as.numeric(value) else NA_real_
  }, numeric(1))
  if (all(is.na(asked))) return(NA)
  window <- unname(ifelse(is.na(asked), current, asked))
  c(sort(window[1:2]), sort(window[3:4]))
}

card_pc_tissue_scatter_ui <- function(ns, card) {
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Donor", selectInput(ns("pc_tissue_scatter_donor"), NULL, choices = pc_cell_donors())),
        ie_field("Colour by", ie_segmented(ns("pc_tissue_scatter_level"), PC_CELL_LEVELS)),
        ie_field("Show cells", ie_segmented(ns("pc_tissue_scatter_show"), PC_TISSUE_SHOW)),
        ie_field("View", actionButton(ns("pc_tissue_scatter_reset"), "Whole section",
                                      class = "btn-sm btn-outline-secondary"))),
    uiOutput(ns("pc_tissue_scatter_state")),
    plotlyOutput(ns("pc_tissue_scatter_plot"), height = "680px"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("One donor's admitted cells at their positions in the section, coloured by the release's",
            "class. Drag a rectangle to zoom; the server then draws that window. Double-click, or",
            "Whole section, returns to the whole donor."),
      paste0("A window that holds more than ", .pc_count(PC_TISSUE_MARKS), " cells is drawn as an image: ",
             "every cell of the window is counted into a pixel, none is sampled. A pixel shows the ",
             "class with the most cells in it; on a tie it shows a class other than Exocrine and the ",
             "recorded states that are not a cell identity. A class that is nowhere the most frequent ",
             "in a pixel appears only when the window is zoomed. The line above the figure gives the ",
             "pixel size."),
      paste0("A window of at most ", .pc_count(PC_TISSUE_MARKS), " cells is drawn one marker per cell; ",
             "hover gives the cell's class, where it lies, its distance from the nearest islet's ",
             "border and the release's key for it."),
      paste("Show cells limits the drawing to cells in an islet core, or in a core or a peri-islet",
            "expansion. It does not change any count elsewhere."),
      domain_glossary("admitted_cell"),
      domain_glossary("peri_islet_expansion")
    ), tags$p))
  )
}

card_pc_tissue_scatter_server <- function(input, output, session, card, ctx) {
  donor <- .pc_cell_donor(input, ctx, "pc_tissue_scatter_donor", "spatial_donor")
  level <- reactive(.pc_pick(input$pc_tissue_scatter_level, unname(PC_CELL_LEVELS)))
  show <- reactive(.pc_pick(input$pc_tissue_scatter_show, unname(PC_TISSUE_SHOW)))
  window <- reactiveVal(NULL)
  observeEvent(list(donor(), input$pc_tissue_scatter_reset), window(NULL))
  # The figure's zoom message, read where plotly puts it. (plotly::event_data() reads the
  # same value, and warns on every session in which the tab has not been opened yet.)
  zoom <- reactive({
    message <- session$rootScope()$input[[paste0("plotly_relayout-", PC_TISSUE_SOURCE)]]
    if (!is.character(message) || length(message) != 1L || is.na(message) || !nzchar(message)) return(NULL)
    tryCatch(jsonlite::parse_json(message, simplifyVector = TRUE), error = function(e) NULL)
  })
  observeEvent(zoom(), {
    asked <- pc_tissue_zoom(zoom(), isolate(view())$window)
    if (is.null(asked)) window(NULL) else if (!anyNA(asked)) window(asked)
  })
  view <- reactive(pc_tissue_view(donor(), level(), show(), window()))

  output$pc_tissue_scatter_state <- renderUI({
    v <- view()
    drawn <- if (identical(v$kind, "cells")) {
      paste0("Drawn: every one of the ", .pc_count(v$n), " cells in this window, one marker each.")
    } else {
      paste0("Drawn: all ", .pc_count(v$n), " cells of this window, counted into an image of ",
             formatC(v$pixel_um, format = "f", digits = 1), " µm pixels (no cell is sampled). ",
             "Zoom in to a window of at most ", .pc_count(PC_TISSUE_MARKS), " cells to see each cell.")
    }
    # `data-drawn-as` says what the figure holds, so a check can look for exactly that.
    tags$p(class = "ie-card-sub", `data-drawn-as` = v$kind, paste0(
      "Donor ", v$donor, " (", pc_donor_status(v$donor), "): ", .pc_count(v$extent$cells),
      " admitted cells. ", if (!v$whole) "A zoomed window. " else "", drawn))
  })

  output$pc_tissue_scatter_plot <- renderPlotly({
    ie_plot_theme(pc_tissue_figure(view(), card$release), ctx$theme())
  })

  output$pc_tissue_scatter_csv <- downloadHandler(
    filename = function() "tissue_scatter_one_donor_window.csv",
    content = function(file) {
      v <- view()
      window_line <- paste0("Window (µm): x ", paste(formatC(v$window[1:2], format = "f", digits = 1), collapse = " to "),
                            ", y ", paste(formatC(v$window[3:4], format = "f", digits = 1), collapse = " to "),
                            "; show: ", names(PC_TISSUE_SHOW)[match(v$show, PC_TISSUE_SHOW)])
      if (identical(v$kind, "cells")) {
        out <- data.frame(object_id = v$cells$object_id, donor = v$donor, x_um = v$cells$x_um, y_um = v$cells$y_um,
                          class = v$cells$label, class_display = domain_label_display(v$cells$label),
                          islet_region = v$cells$islet_region,
                          signed_dist_islet_um = v$cells$signed_dist_islet_um, stringsAsFactors = FALSE)
        write_islet_csv(file, out, ie_release_csv_header(
          utils::modifyList(card, list(unit = "cell in the window, one donor")), window_line,
          "signed_dist_islet_um: distance from the nearest islet's border; negative is inside it."))
      } else {
        out <- data.frame(donor = v$donor, class = v$by_label$label,
                          class_display = domain_label_display(v$by_label$label), cells = v$by_label$cells,
                          stringsAsFactors = FALSE)
        write_islet_csv(file, out[order(-out$cells), ], ie_release_csv_header(
          utils::modifyList(card, list(unit = "class in the window, one donor")), window_line,
          "The window holds too many cells to list one by one; zoom in for one row per cell."))
      }
    }
  )
}

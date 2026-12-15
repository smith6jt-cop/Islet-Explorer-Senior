# The Viewer tab: the images at full resolution, in the TissUUmaps page the app bundle carries.
#
# The dataset's manifest says what there is to show (`display.viewer`, docs/DISPLAY_DATASET.md):
# which donors have an image, the tile set of each and its layers. The app frames the page
# (www/tissuumaps/, rendered from the pinned fork at packaging and never committed) and hands
# it one donor's layer list over the app's own connection: no address carries a donor, a layer
# or a tile-set name. The page checks what it is handed before it starts (www/tissuumaps/
# policy.js). With no viewer in the manifest, or no page in the bundle, the tab says so.

IE_VIEWER_PAGE <- "tissuumaps/index.html"
# The image address the tiles are asked from: the image folder, as the container mounts it
# and as the site's web server answers it.
IE_VIEWER_IMAGE_ADDRESS <- "local_images"

ie_viewer_block <- function() ie_release()$viewer %||% list(backend = "none")

#' The images the manifest lists, in its order.
ie_viewer_images <- function() {
  viewer <- ie_viewer_block()
  if (identical(viewer$backend, "none")) return(list())
  viewer$images %||% list()
}

#' TRUE when the app folder holds the rendered viewer page.
ie_viewer_page_present <- function(app_dir = ".") {
  file.exists(file.path(app_dir, "www", IE_VIEWER_PAGE))
}

#' What is handed to the page for one image: names only, every one checked at start-up
#' (`.ie_viewer_checked`). No path, no address, no measurement.
ie_viewer_payload <- function(image) {
  list(
    title = paste("Donor", image$donor),
    base = IE_VIEWER_IMAGE_ADDRESS,
    store = image$store,
    composite = image$composite,
    pixel_size_um = as.numeric(image$pixel_size_um),
    layers = lapply(image$layers, function(layer) {
      list(name = layer$name, tiles = layer$tiles, color = layer$color,
           opacity = as.numeric(layer$opacity), visible = isTRUE(layer$visible))
    })
  )
}

#' The measured facts of one image, as one line.
ie_viewer_facts <- function(image) {
  shown <- vapply(Filter(function(layer) isTRUE(layer$visible), image$layers), `[[`, "", "name")
  paste0(
    length(image$layers), " channels · ",
    format(image$width, big.mark = ",", scientific = FALSE), " × ",
    format(image$height, big.mark = ",", scientific = FALSE), " pixels · ",
    format(round(as.numeric(image$pixel_size_um), 4), nsmall = 4), " µm per pixel",
    if (length(shown)) paste0(" · opens with ", paste(shown, collapse = ", ")) else ""
  )
}

.ie_viewer_note_card <- function(tone, ...) {
  div(class = "ie-card-stack",
      div(class = "ie-card", `data-card-id` = "viewer_note",
          tags$h3(class = "ie-card-title", "Viewer"),
          ie_art_row("tab-viewer", ie_callout(tone = tone, ...))))
}

ie_viewer_ui <- function(id, page_present = ie_viewer_page_present()) {
  ns <- NS(id)
  viewer <- ie_viewer_block()
  images <- ie_viewer_images()
  if (!length(images)) {
    return(.ie_viewer_note_card("note", tags$p(viewer$note %||% "The images are not on this site yet.")))
  }
  if (!isTRUE(page_present)) {
    return(.ie_viewer_note_card(
      "warn",
      tags$p(sprintf("This dataset lists images for %d donor(s). This build of the app does not carry the viewer page, so none can be shown.",
                     length(images)))))
  }
  donors <- vapply(images, `[[`, "", "donor")
  card <- list(id = "viewer", title = "Viewer", release = images[[1]]$release)
  div(
    class = "ie-card-stack",
    ie_card(
      card, ns, csv = FALSE,
      div(class = "ie-viewer-controls",
          selectInput(ns("donor"), "Donor", choices = donors, selected = donors[[1]], selectize = FALSE)),
      div(class = "ie-card-note", role = "note", textOutput(ns("facts"), inline = TRUE)),
      ie_explain(
        label = "What these images are",
        tags$p(viewer$note),
        tags$p("Each channel is the image as scanned, contrast-stretched for viewing and saved as",
               " 8-bit JPEG tiles (quality 90). A JPEG is not exact: the tiles are for looking,",
               " and no measurement in this app is read from them."),
        tags$p("A channel the release did not measure for this donor is still shown, and its name",
               " says so where the marker registry records a reason.")
      ),
      div(id = ns("frame_host"), class = "ie-viewer-host", `data-viewer-state` = "idle",
          `data-viewer-title` = "Tissue image with selectable marker channels"),
      div(id = ns("frame_status"), class = "ie-viewer-status", role = "status", `aria-live` = "polite")
    )
  )
}

ie_viewer_server <- function(id, ctx, page_present = ie_viewer_page_present()) {
  moduleServer(id, function(input, output, session) {
    images <- ie_viewer_images()
    if (!length(images) || !isTRUE(page_present)) return(invisible(NULL))
    donors <- vapply(images, `[[`, "", "donor")
    chosen <- reactive({
      donor <- input$donor
      if (!islet_valid_scalar_choice(donor, donors, "viewer_image_invalid")) return(NULL)
      images[[match(donor, donors)]]
    })
    output$facts <- renderText({
      image <- chosen()
      if (is.null(image)) "No image is chosen." else ie_viewer_facts(image)
    })
    # The frame is made when the tab is first shown, and again when the donor changes.
    observe({
      if (!identical(ctx$active_tab(), "Viewer")) return()
      image <- chosen()
      if (is.null(image)) return()
      session$sendCustomMessage("ie-viewer-open", list(
        host = session$ns("frame_host"), status = session$ns("frame_status"),
        page = IE_VIEWER_PAGE, payload = ie_viewer_payload(image)))
    })
    invisible(NULL)
  })
}

# Every view names its release and says what its status is.
#
#   a line per tab      ie_release_line()
#   a chip per card     ie_release_chip()
#   lines in every CSV  ie_release_csv_header()
#   a stamp per figure  ie_release_stamp()
#   "About this data"   ie_release_about_modal()
#
# All of it is read from the dataset's manifest and the release's own descriptor. Nothing
# here spells a release id.

.ie_status_display <- function(status) {
  as.character(domain_release_status(status)$display %||% status)
}

#' "PhenoCycler: <release id> · Provisional" -- the short form used on chips and stamps.
ie_release_text <- function(key) {
  info <- ie_release_info(key)
  paste0(info$modality, ": ", info$release_id, " · ", .ie_status_display(info$status))
}

#' The sentence beside a status. A release gives its own reason. An evaluation gets the
#' domain file's sentence for what an evaluation is, then its own words about itself, quoted.
.ie_release_note <- function(info) {
  status <- domain_release_status(info$status)
  if (!ie_release_is_evaluation(info)) return(info$status_note %||% status$note %||% "")
  tagList(status$note %||% "", " In its own words: ", tags$q(info$status_note %||% ""))
}

#' The line at the top of a tab: each release its cards read, with its status sentence.
ie_release_line <- function(keys) {
  if (!length(keys)) return(NULL)
  div(
    class = "ie-release-line", role = "note",
    lapply(keys, function(key) {
      info <- ie_release_info(key)
      div(
        class = "ie-release-line-item",
        tags$span(class = "ie-release-modality", info$modality),
        tags$span(class = "ie-release-id", info$release_id),
        tags$span(class = paste0("ie-release-status ie-release-status-", info$status),
                  .ie_status_display(info$status)),
        tags$span(class = "ie-release-note", .ie_release_note(info)),
        ie_status_stamp(info$status)
      )
    })
  )
}

#' The chip under a card's title.
ie_release_chip <- function(key) {
  info <- ie_release_info(key)
  tags$span(
    class = paste0("ie-release-chip ie-release-status-", info$status),
    title = paste0(info$release_id, " — ", info$status_note %||% ""),
    paste0(info$modality, " · ", info$release_id, " · ", .ie_status_display(info$status))
  )
}

#' Comment lines for the top of a CSV: the card, its unit, the release and the dataset.
ie_release_csv_header <- function(card, ...) {
  info <- ie_release_info(card$release)
  release <- ie_release()
  layers <- vapply(info$layers %||% list(), function(layer) as.character(layer$name %||% ""), "")
  # An evaluation is named as one: it is not a typing release.
  evaluation <- ie_release_is_evaluation(info)
  c(
    paste0(card$title, " — one row per ", card$unit),
    paste0(if (evaluation) "Evaluation: " else "Release: ", info$release_id, " (", info$modality, ")"),
    paste0("Status: ", .ie_status_display(info$status),
           if (nzchar(info$status_note %||% "")) paste0(" — ", info$status_note) else ""),
    paste0(if (evaluation) "Evaluation receipt sha256: " else "Release descriptor sha256: ",
           info$descriptor_sha256),
    if (length(layers)) paste0("Layers applied: ", paste(layers, collapse = "; ")),
    paste0("Display dataset: ", release$dataset_id),
    ...
  )
}

# Figure colours for each page theme (www/pubapp-theme.css). A figure is built once in the
# light inks (IE_INK, IE_RULE, IE_MUTED) and re-inked here, so no card carries theme logic.
IE_PLOT_THEMES <- list(
  dark  = list(ink = "#cccccc", strong = "#e8e8e8", rule = "#5a5a5a", grid = "#2b2b2b", muted = "#9d9d9d"),
  light = list(ink = "#333333", strong = "#111111", rule = "#c9c5c2", grid = "#e6e6e6", muted = "#595959")
)

#' Draw a plotly figure in the page theme: transparent ground, themed text, axes and inks.
ie_plot_theme <- function(p, theme = "dark") {
  colours <- IE_PLOT_THEMES[[theme]] %||% IE_PLOT_THEMES$dark
  p <- plotly::plotly_build(p)
  swap <- c(stats::setNames(colours$strong, IE_INK), stats::setNames(colours$rule, IE_RULE),
            stats::setNames(colours$muted, IE_MUTED))
  reink <- function(x) {
    if (is.list(x)) return(lapply(x, reink))
    if (is.character(x)) { hit <- x %in% names(swap); x[hit] <- unname(swap[x[hit]]) }
    x
  }
  p$x$data <- reink(p$x$data)
  p$x$layout <- reink(p$x$layout)
  layout <- p$x$layout
  layout$paper_bgcolor <- "rgba(0,0,0,0)"
  layout$plot_bgcolor <- "rgba(0,0,0,0)"
  layout$font$color <- colours$ink
  for (name in grep("^[xy]axis[0-9]*$", names(layout), value = TRUE)) {
    layout[[name]]$gridcolor <- colours$grid
    layout[[name]]$zerolinecolor <- colours$rule
    layout[[name]]$linecolor <- colours$rule
    layout[[name]]$tickcolor <- colours$rule
  }
  p$x$layout <- layout
  p
}

#' Stamp a plotly figure with its release, bottom right, so a saved image carries it.
#' `below` is how far under the plot area the line sits, in pixels; the figure's bottom
#' margin must leave room for it.
ie_release_stamp <- function(p, key, below = 62) {
  plotly::layout(p, annotations = list(list(
    text = ie_release_text(key), xref = "paper", yref = "paper",
    x = 1, y = 0, xanchor = "right", yanchor = "top", yshift = -below,
    showarrow = FALSE, font = list(size = 11, color = IE_MUTED)
  )))
}

#' The frame every card shares: title, release chip, optional CSV button, body, and the
#' standing explanation, collapsed (`notes` is an ie_explain() tag).
ie_card <- function(card, ns, ..., notes = NULL, csv = TRUE) {
  div(
    class = "ie-card", `data-card-id` = card$id,
    div(
      class = "ie-card-head",
      div(tags$h3(class = "ie-card-title", card$title), ie_release_chip(card$release)),
      if (isTRUE(csv)) downloadButton(ns(paste0(card$id, "_csv")), "CSV",
                                      class = "btn-sm btn-outline-secondary")
    ),
    ...,
    if (!is.null(notes)) div(class = "ie-card-notes", notes)
  )
}

.ie_about_counts <- function(counts) {
  if (!length(counts)) return(NULL)
  tags$ul(lapply(names(counts), function(name) {
    tags$li(paste0(gsub("_", " ", name, fixed = TRUE), ": ",
                   format(counts[[name]], big.mark = ",", scientific = FALSE)))
  }))
}

#' "About this data": each release as its own descriptor states it.
ie_release_about_modal <- function() {
  release <- ie_release()
  glossary <- .domain_path(ie_domain(), "glossary", list())
  modalDialog(
    title = "About this data", easyClose = TRUE, size = "l", footer = modalButton("Close"),
    tags$img(class = "ie-about-plate", src = "multiplex5000-nameplate.svg", alt = "MultiPlex5000"),
    tags$p(tags$strong("Display dataset: "), release$dataset_id),
    lapply(names(release$releases), function(key) {
      info <- ie_release_info(key)
      descriptor <- ie_release_descriptor(key)
      tagList(
        tags$h4(paste0(info$modality, " — ", info$release_id)),
        tags$p(tags$strong(.ie_status_display(info$status)), ". ", .ie_release_note(info)),
        if (!is.null(descriptor$method)) tags$p(tags$strong("Method, as the release records it: "),
                                                as.character(descriptor$method)),
        .ie_about_counts(info$counts),
        if (length(info$layers)) tagList(
          tags$p(tags$strong("Applied on top of the release:")),
          tags$ul(lapply(info$layers, function(layer) {
            tags$li(paste0(layer$name %||% "", if (nzchar(layer$note %||% "")) paste0(" — ", layer$note) else ""))
          }))
        ),
        tags$p(class = "ie-release-hash", "Descriptor sha256: ", tags$code(info$descriptor_sha256))
      )
    }),
    if (length(glossary)) tagList(
      tags$h4("Words used"),
      tags$ul(lapply(glossary, function(sentence) tags$li(as.character(sentence))))
    )
  )
}

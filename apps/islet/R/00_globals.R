# Packages, switches and the few helpers every card shares. Sourced after 00_00_iecore.R, so
# the dataset and its domain file are already loaded.

library(shiny)
library(shinyjs)
library(ggplot2)
library(plotly)
library(jsonlite)

# The theme is bslib's precompiled Bootstrap 5 bundle; nothing is compiled, so no Sass cache is
# kept. (The container's home folder is read-only and a cache folder could not be made there.)
options(sass.cache = FALSE)

# ---- switches ---------------------------------------------------------------
# Every optional feature is off unless its switch is on, and the container's entrypoint
# refuses to start a production container with any of them on.
AI_ENABLED            <- ie_flag("ISLET_ENABLE_AI", "FALSE")
SHOW_STATISTICS_TAB   <- ie_flag("SHOW_STATISTICS_TAB", "0")
SHOW_INFLAMMATION_TAB <- ie_flag("SHOW_INFLAMMATION_TAB", "0")
DEBUG_CREDS           <- ie_flag("DEBUG_CREDENTIALS", "0")
VIEWER_DEBUG_ENABLED  <- ie_flag("VIEWER_DEBUG", "0")
if (islet_is_production() &&
    (AI_ENABLED || SHOW_STATISTICS_TAB || SHOW_INFLAMMATION_TAB || DEBUG_CREDS || VIEWER_DEBUG_ENABLED)) {
  stop("Production keeps Statistics, Inflammation, the AI assistant and debug modes off.", call. = FALSE)
}

# ---- colours ----------------------------------------------------------------
DONOR_PALETTES <- domain_group_palettes()
DONOR_COLORS_BRIGHT <- domain_group_colors(domain_group_default_palette())
get_donor_color_palette <- function(name = domain_group_default_palette()) {
  DONOR_PALETTES[[name]] %||% DONOR_COLORS_BRIGHT
}
# Every declared release label -> its colour. Cards ask for one label set's colours with
# domain_label_colors(set); this is the whole table, for scales that take any label.
PHENOTYPE_COLORS <- local({
  table <- domain_label_table()
  stats::setNames(table$color, table$name)
})
get_phenotype_palette <- function(...) PHENOTYPE_COLORS

# ---- shared helpers ---------------------------------------------------------

#' Keep several selectInputs showing one value (the same control in two places).
ie_sync_selects <- function(input, session, rv, ids) {
  for (this_id in ids) {
    local({
      writer <- this_id
      shiny::observeEvent(input[[writer]], {
        value <- input[[writer]]
        if (is.null(value) || identical(value, rv())) return()
        rv(value)
        for (other in setdiff(ids, writer)) {
          shiny::updateSelectInput(session, other, selected = value)
        }
      }, ignoreInit = TRUE)
    })
  }
  invisible(NULL)
}

#' Write a CSV with `# ` comment lines above the table. An empty table says so.
write_islet_csv <- function(file, df, header = character(0)) {
  con <- base::file(file, open = "w", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  if (length(header) > 0) {
    writeLines(paste("#", header), con)
    writeLines("", con)
  }
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) {
    writeLines("# No data for the current selection", con)
  } else {
    utils::write.csv(df, con, row.names = FALSE)
  }
  invisible(TRUE)
}

plotly_islet_empty <- function(msg) {
  plotly::layout(plotly::plotly_empty(type = "scatter", mode = "markers"),
                 title = list(text = msg, font = list(size = ISLET_FONT_SIZES$title)))
}

#' Donor order used by every per-donor axis: status level, then donor id as text.
ie_donor_order <- function(donors, status) {
  frame <- unique(data.frame(donor = as.character(donors), status = status,
                             stringsAsFactors = FALSE))
  frame$donor[order(as.integer(domain_status_level(frame$status)), frame$donor)]
}

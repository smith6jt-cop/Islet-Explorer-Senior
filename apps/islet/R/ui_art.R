# The MultiPlex5000 artwork (www/multiplex5000-*.svg, www/retro/*.svg; made by
# design/retro/make_logo.py and make_icons.py). One place names each file and the line a
# screen reader gets for it. Artwork never carries a measured state by itself: the words
# beside it do.

IE_ART <- list(
  "tab-composition"   = "Composition",
  "tab-statistics"    = "Islet measures",
  "tab-trajectory"    = "Trajectory",
  "tab-spatial"       = "Spatial",
  "tab-neighborhoods" = "Neighborhoods",
  "tab-crossmodal"    = "PhenoCycler beside Xenium",
  "tab-viewer"        = "Image viewer",
  "help-booklet"      = "Help",
  "state-welcome"     = "Welcome",
  "state-unavailable" = "Unavailable, and that is not a zero",
  "state-whoops"      = "An error",
  "state-working"     = "Working",
  "please-stand-by"   = "Please stand by",
  "stamp-provisional" = "Provisional",
  "stamp-approved"    = "Accepted",
  "stamp-not-a-zero"  = "Not a zero",
  "divider-atomic"    = ""
)

# The stamp a release status carries. A status with no stamp of its own gets none.
IE_STATUS_STAMPS <- c(provisional = "stamp-provisional", accepted = "stamp-approved")

#' One piece of artwork as an <img>. `decorative = TRUE` hides it from screen readers, for
#' use beside text that already says the same thing.
ie_art <- function(name, class = NULL, decorative = FALSE) {
  if (!name %in% names(IE_ART)) stop("ie_art(): no artwork named ", name, call. = FALSE)
  tags$img(
    class = paste(c("ie-art", class), collapse = " "),
    src = paste0("retro/", name, ".svg"),
    alt = if (decorative) "" else IE_ART[[name]],
    `aria-hidden` = if (decorative) "true",
    loading = "lazy"
  )
}

#' The stamp for a release status, or NULL.
ie_status_stamp <- function(status) {
  status <- as.character(status %||% "")
  if (!status %in% names(IE_STATUS_STAMPS)) return(NULL)
  ie_art(IE_STATUS_STAMPS[[status]], class = "ie-art-stamp")
}

#' Artwork to the left of whatever a note says.
ie_art_row <- function(name, ...) {
  div(class = "ie-art-row", ie_art(name, class = "ie-art-state", decorative = TRUE), div(...))
}

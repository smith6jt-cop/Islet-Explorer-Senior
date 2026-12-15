# One tab: the releases its cards read, then the cards, in registry order.
#
# Every tab is this module. A card is drawn by card_<id>_ui(ns, card) and served by
# card_<id>_server(input, output, session, card, ctx) inside the tab's namespace.

ie_tab_ui <- function(id, tab_key) {
  ns <- NS(id)
  cards <- ie_cards_available(tab_key)
  tagList(
    ie_release_line(ie_tab_release_keys(tab_key)),
    div(
      class = "ie-card-stack",
      lapply(cards, function(card) get(paste0("card_", card$id, "_ui"), mode = "function")(ns, card))
    )
  )
}

#' @param ctx shared by every card: reactives `status_colors` (named by status level) and
#'   `active_tab`, and `shared`, reactiveValues for a selection more than one card reads.
ie_tab_server <- function(id, tab_key, ctx) {
  moduleServer(id, function(input, output, session) {
    for (card in ie_cards_available(tab_key)) {
      local({
        this <- card
        get(paste0("card_", this$id, "_server"), mode = "function")(input, output, session, this, ctx)
      })
    }
    invisible(NULL)
  })
}

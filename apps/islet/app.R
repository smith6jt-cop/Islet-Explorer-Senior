# Islet Explorer Senior -- entrypoint.
#
# Shiny sources R/*.R first, in name order: 00_00_iecore.R loads the display dataset and its
# domain file (and stops if a piece is missing), 00_globals.R the packages and switches,
# card_registry.R the rail and the cards. This file only assembles them.

.ie_registry_check()
IE_GROUPS <- ie_rail_groups()
IE_TAB_LIST <- ie_tabs_available()
IE_TAB_KEYS <- vapply(IE_TAB_LIST, `[[`, "", "key")

# ---------- UI ----------

ui <- bslib::page_fillable(
  padding = 0, gap = 0,
  # An UNMODIFIED Bootstrap 5 theme: bslib serves it precompiled. The design system is CSS
  # custom properties in www/styles.css and www/modernist-shiny.css, so customising the theme
  # would buy nothing and cost a Sass compile at every worker start.
  theme = bslib::bs_theme(version = 5),

  useShinyjs(),
  tags$head(
    tags$title(domain_app_name()),
    tags$link(rel = "icon", type = "image/png", sizes = "16x16",  href = "favicon-16.png"),
    tags$link(rel = "icon", type = "image/png", sizes = "32x32",  href = "favicon-32.png"),
    tags$link(rel = "icon", type = "image/png", sizes = "48x48",  href = "favicon-48.png"),
    tags$link(rel = "icon", type = "image/png", sizes = "192x192", href = "favicon-192.png"),
    tags$link(rel = "icon", type = "image/png", sizes = "512x512", href = "favicon-512.png"),
    tags$link(rel = "apple-touch-icon", sizes = "180x180", href = "apple-touch-icon.png"),
    tags$link(rel = "shortcut icon", type = "image/x-icon", href = "favicon.ico"),
    tags$link(rel = "preload", as = "font", type = "font/woff2",
              href = "fonts/Archivo-Variable.woff2", crossorigin = "anonymous"),
    tags$link(rel = "stylesheet", href = "fonts/archivo.css"),
    tags$link(rel = "stylesheet", href = "styles.css"),
    tags$link(rel = "stylesheet", href = "modernist-shiny.css"),
    tags$link(rel = "stylesheet", href = "release.css"),
    # The PubApps Islet Explorer's colours, dark by default (www/pubapp-theme.css). The script
    # is a file, not inline, and is not deferred: it sets the theme before the first paint.
    tags$link(rel = "stylesheet", href = "pubapp-theme.css"),
    tags$script(src = "theme.js"),
    # Hands the Viewer tab's layer list to the page it frames (a file, not inline).
    tags$script(src = "viewer-frame.js", defer = NA)
  ),
  tags$a(class = "skip-link", href = "#main-content", "Skip to main content"),
  # Shown only while the server is working (html.shiny-busy), bottom right.
  div(class = "ie-busy-art", ie_art("state-working")),

  div(
    class = "ie-shell",
    railUI(
      "rail", IE_GROUPS,
      brand = "MultiPlex5000", logo = "multiplex5000-mark.svg",
      help = tagList(
        rail_help_link("help_about", "About this data", "Releases · status · words used"),
        rail_help_link("help_tips", "This tab", "Its cards and how to read them")
      ),
      footer = tagList(
        rail_palette_select("rail_donor_palette", "Donor status colours",
                            names(DONOR_PALETTES), domain_group_default_palette()),
        tags$button(id = "theme_toggle", type = "button", class = "ie-theme-toggle", "Light theme")
      )
    ),
    div(
      class = "ie-main",
      div(
        class = "ie-body",
        div(
          class = "ie-panels", id = "main-content", role = "main", tabindex = "-1",
          do.call(bslib::navset_hidden, c(
            list(id = "tabs"),
            lapply(IE_TAB_LIST, function(tab) {
              bslib::nav_panel_hidden(
                tab$key,
                if (identical(tab$key, "Viewer")) ie_viewer_ui("viewer")
                else ie_tab_ui(paste0("tab_", tolower(tab$key)), tab$key))
            })
          ))
        )
      )
    )
  )
)

#' "This tab": its cards, and what a card says when it cannot show something.
ie_tab_tips_modal <- function(tab) {
  key <- if (is.null(tab) || !length(tab) || is.na(tab[[1]])) "" else as.character(tab)[[1]]
  entry <- Filter(function(item) identical(item$key, key), IE_TAB_LIST)
  entry <- if (length(entry)) entry[[1]] else NULL
  cards <- vapply(ie_cards_available(key), `[[`, "", "title")
  modalDialog(
    title = paste0(if (is.null(entry)) "This tab" else entry$label, " — how to read it"),
    easyClose = TRUE, footer = modalButton("Close"),
    if (!is.null(entry)) tags$p(tags$strong("This tab: "), entry$sub),
    if (length(cards)) tagList(
      tags$p(tags$strong("Cards on this tab, in order:")),
      tags$ul(lapply(cards, tags$li))
    ),
    tags$p(tags$strong("When a card cannot show something"),
           " it names the state and the reason, in the place the figure would have been:"),
    tags$ul(lapply(IE_STATES, function(state) tags$li(tags$code(state), " — ", ie_state_label(state)))),
    ie_art_row("state-unavailable", tags$p(domain_glossary("unavailable"))),
    tags$p("Every card names the release it reads and that release's status. “About this data”",
           " has each release as its own record states it.")
  )
}

# ---------- Server ----------

server <- function(input, output, session) {
  active_tab <- railServer("rail", "tabs")

  donor_palette_name <- reactiveVal(domain_group_default_palette())
  ie_sync_selects(input, session, donor_palette_name, c("rail_donor_palette"))
  status_colors <- reactive({
    name <- donor_palette_name()
    if (!islet_valid_scalar_choice(name, names(DONOR_PALETTES), "card_choice_invalid")) {
      name <- domain_group_default_palette()
    }
    get_donor_color_palette(name)
  })
  # `shared`: selections more than one card reads (the donor of the Trajectory tab).
  theme <- reactive({
    value <- input$app_theme
    if (islet_valid_scalar_choice(value, names(IE_PLOT_THEMES), "card_choice_invalid")) value else "dark"
  })
  ctx <- list(status_colors = status_colors, active_tab = active_tab, theme = theme,
              shared = reactiveValues())

  for (tab in IE_TAB_LIST) {
    if (identical(tab$key, "Viewer")) next
    local({
      key <- tab$key
      ie_tab_server(paste0("tab_", tolower(key)), key, ctx)
    })
  }

  ie_viewer_server("viewer", ctx)

  observeEvent(input$help_about, showModal(ie_release_about_modal()))
  observeEvent(input$help_tips, showModal(ie_tab_tips_modal(active_tab())))
}

ie_sockjs_compat(shinyApp(ui, server))

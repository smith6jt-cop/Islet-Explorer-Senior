# Card: Composition By Donor -- each donor's cell make-up in and around its islets.
#
# Ported from the Islet Explorer card of the same name (CODEX app/shiny_app/R/
# donor_composition.R): stacked bars, one per donor, of the classes counted in the donor's
# islets, pooled over the islets (a large islet counts for more cells), in the islet core, the
# peri-islet expansion, or both; an Include selector that renormalises the bar to the classes
# ticked; donors ordered by status and then by beta-cell proportion or donor id.
#
# What differs here: the classes, their order and colours come from the domain file's
# `pc_islet_class` set and the counts from the release's own islet table. The CODEX card's
# Unclassified accounting, object-class filter and palette selector belong to its data and
# are not carried over. Peri-islet expansion counts are memberships (a cell can lie in the
# expansion of two islets), and the card says so wherever the expansion is shown.

PC_COMPOSITION_REGIONS <- c("Islet core" = "core", "Peri-islet expansion" = "peri",
                            "Core + peri-islet expansion" = "both")
PC_COMPOSITION_ORDERS <- c("Donor status, then beta-cell proportion" = "beta",
                           "Donor status, then donor ID" = "id")

.pc_islet_classes <- function() domain_label_set("pc_islet_class")

#' Classes left unticked when a region is first shown, so the others stay visible: the
#' endocrine classes in the core, Exocrine in the expansion (the CODEX card's defaults).
pc_composition_default_include <- function(region, classes = .pc_islet_classes()) {
  endocrine <- classes$name[classes$parent == "Endocrine"]
  omitted <- switch(region, core = endocrine, peri = "Exocrine", both = c(endocrine, "Exocrine"),
                    character(0))
  setdiff(classes$name, omitted)
}

#' One row per donor and class: cells, the donor's total in the region, proportion (%), islets.
pc_composition_by_donor_table <- function(composition, donors, region = c("core", "peri", "both")) {
  region <- match.arg(region)
  regions <- if (region == "both") c("core", "peri") else region
  part <- composition[composition$region %in% regions, , drop = FALSE]
  empty <- data.frame(donor = character(0), donor_status = character(0), phenotype = character(0),
                      cells = numeric(0), total_cells = numeric(0), proportion = numeric(0),
                      n_islets = integer(0), stringsAsFactors = FALSE)
  if (!nrow(part)) return(empty)
  cells <- stats::aggregate(cells ~ donor + phenotype, data = part, FUN = sum)
  totals <- tapply(cells$cells, cells$donor, sum)
  islets <- tapply(part$islet_id, part$donor, function(x) length(unique(x)))
  cells$total_cells <- as.numeric(totals[cells$donor])
  cells$proportion <- ifelse(cells$total_cells > 0, 100 * cells$cells / cells$total_cells, NA_real_)
  cells$n_islets <- as.integer(islets[cells$donor])
  cells$donor_status <- as.character(domain_status_level(donors$disease[match(cells$donor, donors$donor)]))
  cells[, names(empty)]
}

#' Proportions among the ticked classes. `proportion_all` keeps the proportion of all cells.
pc_composition_shown <- function(tab, include) {
  tab$proportion_all <- tab$proportion
  tab <- tab[tab$phenotype %in% include, , drop = FALSE]
  tab$shown_cells <- numeric(nrow(tab))
  if (!nrow(tab)) return(tab)
  shown <- stats::ave(tab$cells, tab$donor, FUN = sum)
  tab$shown_cells <- shown
  tab$proportion <- ifelse(shown > 0, 100 * tab$cells / shown, NA_real_)
  tab
}

pc_composition_donor_order <- function(tab, order = c("beta", "id")) {
  order <- match.arg(order)
  donors <- unique(tab[, c("donor", "donor_status")])
  beta <- tab$proportion[tab$phenotype == "Beta"][match(donors$donor, tab$donor[tab$phenotype == "Beta"])]
  if (!length(beta)) beta <- rep(NA_real_, nrow(donors))
  beta[!is.finite(beta)] <- -1
  status_rank <- as.integer(domain_status_level(donors$donor_status))
  if (order == "beta") donors$donor[order(status_rank, -beta, donors$donor)]
  else donors$donor[order(status_rank, donors$donor)]
}

pc_composition_by_donor_figure <- function(tab, order_ids, status_colors, region_label, release_key) {
  if (!nrow(tab)) return(plotly_islet_empty("No class is ticked"))
  classes <- .pc_islet_classes()
  status <- tab$donor_status[match(order_ids, tab$donor)]
  labels <- paste0(order_ids, "<br>", status)
  tab$x <- factor(labels[match(tab$donor, order_ids)], levels = labels)
  cells_by <- tapply(tab$cells, tab$phenotype, sum)
  shown <- classes[classes$name %in% names(cells_by)[cells_by > 0], , drop = FALSE]
  p <- plotly::plot_ly()
  for (k in seq_len(nrow(shown))) {
    t <- tab[tab$phenotype == shown$name[k], , drop = FALSE]
    p <- plotly::add_trace(
      p, type = "bar", x = t$x, y = t$proportion, name = shown$display[k],
      marker = list(color = shown$color[k]), hoverinfo = "text", textposition = "none",
      text = paste0("Donor ", t$donor, " (", t$donor_status, ")<br>", shown$display[k], ": ",
                    sprintf("%.1f", t$proportion), "% of the cells shown (",
                    format(round(t$cells), big.mark = ","), " of ",
                    format(round(t$shown_cells), big.mark = ","), ")<br>",
                    sprintf("%.2f", t$proportion_all), "% of all ",
                    format(round(t$total_cells), big.mark = ","), " cells<br>Islets: ", t$n_islets))
  }
  p <- plotly::add_trace(
    p, type = "scatter", mode = "markers", x = factor(labels, levels = labels),
    y = rep(104, length(labels)), showlegend = FALSE, hoverinfo = "text",
    text = paste0("Donor ", order_ids, ": ", status),
    marker = list(symbol = "square", size = 12, color = unname(status_colors[status])))
  fonts <- plotly_islet_fonts()
  p <- plotly::layout(
    p, barmode = "stack", bargap = 0.15, font = list(size = 13, family = fonts$global$family),
    title = list(text = paste0("Cell make-up of each donor's islets (", region_label, ")"),
                 x = 0.02, xanchor = "left", font = list(size = 15)),
    xaxis = list(title = "Donor", tickfont = list(size = 11), automargin = TRUE),
    yaxis = list(title = "Proportion of the ticked classes (%)", range = c(0, 108),
                 tickvals = seq(0, 100, 25)),
    legend = list(title = list(text = "Class")), margin = list(t = 48, b = 90))
  ie_release_stamp(plotly_islet_config(p, "composition_by_donor"), release_key, below = 70)
}

card_pc_composition_by_donor_ui <- function(ns, card) {
  classes <- .pc_islet_classes()
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Region", selectInput(ns("pc_composition_by_donor_region"), NULL,
                                       choices = PC_COMPOSITION_REGIONS, selected = "core")),
        ie_field("Order donors by", selectInput(ns("pc_composition_by_donor_order"), NULL,
                                                choices = PC_COMPOSITION_ORDERS, selected = "beta"))),
    tags$details(
      class = "ie-card-include",
      tags$summary("Include classes"),
      checkboxGroupInput(ns("pc_composition_by_donor_include"), NULL, inline = TRUE,
                         choices = stats::setNames(classes$name, classes$display),
                         selected = pc_composition_default_include("core", classes))),
    uiOutput(ns("pc_composition_by_donor_sub")),
    plotlyOutput(ns("pc_composition_by_donor_plot"), height = "540px"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("Each bar is one donor: the proportion of each ticked class among the cells of the",
            "donor's islets, pooled over the islets, so a large islet counts for more cells. The",
            "squares above the bars give each donor's status."),
      paste("Include: tick the classes to compare; each bar is renormalised to the ticked classes.",
            "The endocrine classes in the core and Exocrine in the expansion start unticked because",
            "they otherwise hide the others. Changing the region restores its default."),
      domain_glossary("peri_islet_expansion"),
      paste("The CSV holds the plotted rows: cells and total_cells are the release's counts,",
            "proportion is the percentage of all cells in the region, proportion_selected the",
            "plotted percentage of the ticked classes.")
    ), tags$p))
  )
}

card_pc_composition_by_donor_server <- function(input, output, session, card, ctx) {
  classes <- .pc_islet_classes()
  region <- reactive({
    value <- input$pc_composition_by_donor_region
    if (!islet_valid_scalar_choice(value, unname(PC_COMPOSITION_REGIONS), "card_choice_invalid")) "core" else value
  })
  order <- reactive({
    value <- input$pc_composition_by_donor_order
    if (!islet_valid_scalar_choice(value, unname(PC_COMPOSITION_ORDERS), "card_choice_invalid")) "beta" else value
  })
  include <- reactive({
    value <- input$pc_composition_by_donor_include
    if (is.null(value)) return(character(0))
    if (!islet_valid_choice_vector(value, classes$name, "card_choice_invalid", allow_empty = TRUE)) {
      return(pc_composition_default_include(region(), classes))
    }
    value
  })
  observeEvent(region(), {
    updateCheckboxGroupInput(session, "pc_composition_by_donor_include",
                             selected = pc_composition_default_include(region(), classes))
  }, ignoreInit = TRUE)

  table <- reactive(pc_composition_by_donor_table(
    ie_release_table("pc_islet_composition"), ie_release_table("pc_donors"), region()))
  shown <- reactive(pc_composition_shown(table(), include()))
  region_label <- reactive(names(PC_COMPOSITION_REGIONS)[match(region(), PC_COMPOSITION_REGIONS)])

  output$pc_composition_by_donor_sub <- renderUI({
    if (region() == "core") return(NULL)
    tags$p(class = "ie-card-sub", paste(
      "Peri-islet expansion counts are memberships: a cell in the expansion of two islets is",
      "counted in both, so these totals are not counts of distinct cells."))
  })

  output$pc_composition_by_donor_plot <- renderPlotly({
    all_rows <- table()
    ids <- if (nrow(all_rows)) pc_composition_donor_order(all_rows, order()) else character(0)
    ie_plot_theme(pc_composition_by_donor_figure(shown(), ids, ctx$status_colors(), region_label(), card$release), ctx$theme())
  })

  output$pc_composition_by_donor_csv <- downloadHandler(
    filename = function() paste0("composition_by_donor_", region(), ".csv"),
    content = function(file) {
      out <- shown()
      out$proportion_selected <- out$proportion
      out$proportion <- out$proportion_all
      out$proportion_all <- NULL
      out$phenotype_display <- domain_label_display(out$phenotype)
      write_islet_csv(file, out, ie_release_csv_header(
        utils::modifyList(card, list(unit = "donor and class")),
        paste0("Region: ", region_label()),
        if (region() != "core") "Peri-islet expansion counts are memberships, not distinct cells."))
    }
  )
}

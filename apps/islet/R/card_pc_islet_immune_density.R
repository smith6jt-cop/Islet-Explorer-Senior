# Card: Islet immune density -- per donor, the islets at measured zero and the density of the
# islets above it.
#
# One mark is one islet; islets are shown within their donor and never pooled across donors.
# Density is immune cells per mm^2 of the islet and its peri-islet expansion together, as the
# release computed it. An islet at measured zero is counted in the upper panel and is not on
# the lower one, whose axis is logarithmic. No cut-off is applied and nothing is called
# insulitis: the card uses no threshold.

card_pc_islet_immune_density_ui <- function(ns, card) {
  ie_card(
    card, ns,
    uiOutput(ns("pc_islet_immune_density_sub")),
    plotlyOutput(ns("pc_islet_immune_density_plot"), height = "640px"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      domain_glossary("immune_density"),
      domain_glossary("measured_zero"),
      domain_glossary("peri_islet_expansion"),
      domain_glossary("donor_unit")
    ), tags$p))
  )
}

#' One row per donor: islets, assessed, at measured zero, and the quartiles above zero.
pc_islet_density_by_donor <- function(islets) {
  islets$status <- domain_status_level(islets$disease)
  assessed <- islets$density_eligible & is.finite(islets$combined_immune_per_mm2)
  rows <- lapply(split(seq_len(nrow(islets)), islets$donor), function(i) {
    ok <- assessed[i]
    density <- islets$combined_immune_per_mm2[i][ok]
    above <- density[density > 0]
    q <- if (length(above)) stats::quantile(above, c(.25, .5, .75), names = FALSE) else rep(NA_real_, 3)
    data.frame(donor = islets$donor[i[1]], status = islets$status[i[1]],
               islets = length(i), assessed = sum(ok), not_assessed = sum(!ok),
               zero = sum(density == 0), above_zero = length(above),
               percent_zero = if (sum(ok)) 100 * sum(density == 0) / sum(ok) else NA_real_,
               q1_per_mm2 = q[1], median_per_mm2 = q[2], q3_per_mm2 = q[3],
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out <- out[match(ie_donor_order(out$donor, out$status), out$donor), , drop = FALSE]
  rownames(out) <- NULL
  out
}

pc_islet_density_figure <- function(islets, by_donor, status_colors, release_key) {
  if (!nrow(by_donor)) return(plotly_islet_empty("The release holds no islet"))
  donors <- by_donor$donor
  status <- as.character(by_donor$status)
  bars <- plotly::plot_ly(
    by_donor, x = ~factor(donor, levels = donors), y = ~percent_zero, type = "bar",
    marker = list(color = unname(status_colors[status])), hoverinfo = "text", showlegend = FALSE,
    text = ~paste0("Donor ", donor, " (", status, ")<br>", zero, " of ", assessed,
                   " assessed islets at measured zero (", sprintf("%.1f", percent_zero), "%)",
                   ifelse(not_assessed > 0, paste0("<br>", not_assessed, " islets not assessed"), "")),
    textposition = "none")
  bars <- plotly::layout(bars, yaxis = list(title = "Islets at measured zero (%)", rangemode = "tozero"))
  assessed <- islets$density_eligible & is.finite(islets$combined_immune_per_mm2) &
    islets$combined_immune_per_mm2 > 0
  above <- islets[assessed, , drop = FALSE]
  above$status <- as.character(domain_status_level(above$disease))
  boxes <- plotly::plot_ly()
  shown <- character(0)
  for (level in domain_group_levels()) {
    part <- above[above$status == level, , drop = FALSE]
    if (!nrow(part)) next
    boxes <- plotly::add_trace(
      boxes, data = part, x = ~factor(donor, levels = donors), y = ~combined_immune_per_mm2,
      type = "box", name = level, legendgroup = level, showlegend = !(level %in% shown),
      boxpoints = "outliers", marker = list(size = 3, opacity = 0.5, color = unname(status_colors[level])),
      line = list(width = 1, color = unname(status_colors[level])),
      fillcolor = paste0(unname(status_colors[level]), "33"))
    shown <- c(shown, level)
  }
  boxes <- plotly::layout(boxes, yaxis = list(type = "log",
    title = "Immune cells per mm², islets above zero"))
  fonts <- plotly_islet_fonts()
  p <- plotly::subplot(bars, boxes, nrows = 2, shareX = TRUE, heights = c(0.3, 0.7), titleY = TRUE)
  p <- plotly::layout(
    p, font = list(size = 13, family = fonts$global$family),
    xaxis = list(title = "Donor", type = "category", categoryorder = "array", categoryarray = donors,
                 tickangle = -60),
    legend = list(title = list(text = domain_group_label()), orientation = "h", y = 1.08),
    margin = list(b = 100, l = 80))
  ie_release_stamp(plotly_islet_config(p, "islet_immune_density"), release_key, below = 80)
}

card_pc_islet_immune_density_server <- function(input, output, session, card, ctx) {
  islets <- reactive(ie_release_table("pc_islets"))
  by_donor <- reactive(pc_islet_density_by_donor(islets()))

  output$pc_islet_immune_density_sub <- renderUI({
    d <- by_donor()
    tags$p(class = "ie-card-sub", paste0(
      format(sum(d$islets), big.mark = ","), " islets in ", nrow(d), " donors; ",
      format(sum(d$zero), big.mark = ","), " at measured zero; ",
      format(sum(d$not_assessed), big.mark = ","), " not assessed. ",
      "Top: the share of each donor's assessed islets at measured zero. ",
      "Bottom: the density of each donor's islets above zero (logarithmic axis)."))
  })

  output$pc_islet_immune_density_plot <- renderPlotly({
    ie_plot_theme(pc_islet_density_figure(islets(), by_donor(), ctx$status_colors(), card$release), ctx$theme())
  })

  output$pc_islet_immune_density_csv <- downloadHandler(
    filename = function() "islet_immune_density_by_donor.csv",
    content = function(file) {
      d <- by_donor()
      d$status <- as.character(d$status)
      names(d)[names(d) == "status"] <- "donor_status"
      write_islet_csv(file, d, ie_release_csv_header(
        utils::modifyList(card, list(unit = "donor")),
        "Density: immune cells per mm2 of the islet and its peri-islet expansion together.",
        "Quartiles are over the donor's assessed islets above zero. No threshold is applied."))
    }
  )
}

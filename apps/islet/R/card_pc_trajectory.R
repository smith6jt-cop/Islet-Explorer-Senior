# Cards: Trajectory graph, and each donor's own ordering.
#
# Every view holds ONE donor. The release fits each donor's graph on that donor's islets alone;
# cluster labels, layout axes and the ordering are local to the donor, so nothing here is pooled
# or compared across donors, and no cohort-wide ordering is read (none is exported).
#
# Trajectory graph: the donor's graph twice, side by side (the paired layout of the Islet
# Explorer card) -- left coloured by the donor's own ordering, right by immune density.
# Ordering: the same islets, ordering against density.

# Density is shown on a scale that keeps zero visible: log10(1 + d), labelled in d.
.pc_density_scale <- function(d) log10(1 + d)
.pc_density_ticks <- function(max_d) {
  ticks <- c(0, 10, 100, 1000, 10000, 100000)
  ticks <- ticks[ticks <= max(10, max_d, na.rm = TRUE) * 1.5]
  list(vals = .pc_density_scale(ticks), text = format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE))
}

pc_trajectory_donors <- function() {
  donors <- ie_release_table("pc_donors")
  ids <- ie_donor_order(donors$donor, donors$disease)
  status <- as.character(domain_status_level(donors$disease[match(ids, donors$donor)]))
  stats::setNames(ids, paste0(ids, " (", status, ")"))
}

#' One donor's graph: fitted islets, islets with no place on the graph, nodes and edges.
pc_trajectory_donor <- function(donor) {
  points <- ie_release_table("pc_trajectory_points", where = "donor = ?", params = list(donor))
  nodes <- ie_release_table("pc_trajectory_nodes", where = "donor = ?", params = list(donor))
  edges <- ie_release_table("pc_trajectory_edges", where = "donor = ?", params = list(donor))
  stopifnot("a trajectory view holds one donor" = length(unique(c(points$donor, nodes$donor, edges$donor))) <= 1L)
  excluded <- !is.na(points$graph_exclusion) & nzchar(points$graph_exclusion)
  fitted <- points[!excluded & is.finite(points$graph_x) & is.finite(points$graph_y), , drop = FALSE]
  list(donor = donor, fitted = fitted, nodes = nodes, edges = edges,
       not_fitted = table(points$graph_exclusion[excluded]), n_islets = nrow(points))
}

.pc_graph_panel <- function(g, colour, colour_title, colorscale, tick = NULL, x_offset) {
  p <- plotly::plot_ly()
  at <- g$nodes[match(g$edges$source, g$nodes$graph_cluster), c("graph_x", "graph_y")]
  to <- g$nodes[match(g$edges$target, g$nodes$graph_cluster), c("graph_x", "graph_y")]
  for (tree in c(FALSE, TRUE)) {
    keep <- which(g$edges$in_tree == tree)
    if (!length(keep)) next
    p <- plotly::add_segments(p, x = at$graph_x[keep], y = at$graph_y[keep],
                              xend = to$graph_x[keep], yend = to$graph_y[keep],
                              line = list(color = if (tree) IE_INK else IE_RULE, width = if (tree) 2 else 1),
                              hoverinfo = "none", showlegend = FALSE)
  }
  bar <- list(title = list(text = colour_title, font = list(size = 11)), len = 0.8, thickness = 10,
              x = x_offset, tickfont = list(size = 10))
  if (!is.null(tick)) bar <- c(bar, list(tickmode = "array", tickvals = tick$vals, ticktext = tick$text))
  p <- plotly::add_markers(
    p, x = g$fitted$graph_x, y = g$fitted$graph_y, showlegend = FALSE, hoverinfo = "text",
    text = paste0("Donor ", g$donor, "<br>Ordering: ", sprintf("%.3f", g$fitted$graph_dpt),
                  "<br>Immune density: ", format(round(g$fitted$combined_immune_per_mm2), big.mark = ","),
                  " per mm²<br>Graph cluster ", g$fitted$graph_cluster,
                  ifelse(g$fitted$graph_root, "<br>The donor's root islet", "")),
    marker = list(size = 6, color = colour, colorscale = colorscale, showscale = TRUE, colorbar = bar,
                  line = list(width = 0)))
  p <- plotly::add_markers(
    p, x = g$nodes$graph_x, y = g$nodes$graph_y, showlegend = FALSE, hoverinfo = "text",
    text = paste0("Graph cluster ", g$nodes$graph_cluster, ": ", g$nodes$n_islets, " islets",
                  ifelse(g$nodes$is_root_cluster, "<br>holds the root islet", "")),
    marker = list(size = 8 + 2.2 * sqrt(g$nodes$n_islets), color = "rgba(0,0,0,0)",
                  line = list(color = IE_INK, width = ifelse(g$nodes$is_root_cluster, 3, 1.2))))
  root <- g$fitted[g$fitted$graph_root, , drop = FALSE]
  if (nrow(root)) {
    p <- plotly::add_markers(p, x = root$graph_x, y = root$graph_y, showlegend = FALSE,
                             hoverinfo = "text", text = "The donor's root islet",
                             marker = list(symbol = "star", size = 14, color = IE_CRIMSON,
                                           line = list(color = "#ffffff", width = 1)))
  }
  axis <- list(title = "", showticklabels = FALSE, zeroline = FALSE, showgrid = FALSE)
  plotly::layout(p, xaxis = axis, yaxis = c(axis, list(scaleanchor = "x")))
}

pc_trajectory_figure <- function(g, release_key) {
  if (!nrow(g$fitted)) return(plotly_islet_empty("This donor has no islet on a graph"))
  density <- g$fitted$combined_immune_per_mm2
  left <- .pc_graph_panel(g, g$fitted$graph_dpt, "Ordering", "Viridis", x_offset = 0.44)
  right <- .pc_graph_panel(g, .pc_density_scale(density), "Immune cells<br>per mm²", "Cividis",
                           tick = .pc_density_ticks(max(density, na.rm = TRUE)), x_offset = 1.0)
  fonts <- plotly_islet_fonts()
  p <- plotly::subplot(left, right, nrows = 1, margin = 0.08)
  p <- plotly::layout(
    p, font = list(size = 12, family = fonts$global$family), margin = list(t = 50, b = 70, r = 60),
    annotations = list(
      list(text = "Coloured by the donor's own ordering", x = 0.2, y = 1.04, xref = "paper", yref = "paper",
           showarrow = FALSE, font = list(size = 13)),
      list(text = "Coloured by immune density", x = 0.78, y = 1.04, xref = "paper", yref = "paper",
           showarrow = FALSE, font = list(size = 13))))
  ie_release_stamp(plotly_islet_config(p, "trajectory_graph"), release_key, below = 52)
}

pc_ordering_figure <- function(g, status_color, release_key) {
  if (!nrow(g$fitted)) return(plotly_islet_empty("This donor has no islet on a graph"))
  density <- g$fitted$combined_immune_per_mm2
  ticks <- .pc_density_ticks(max(density, na.rm = TRUE))
  fonts <- plotly_islet_fonts()
  p <- plotly::plot_ly(
    x = g$fitted$graph_dpt, y = .pc_density_scale(density), type = "scatter", mode = "markers",
    marker = list(size = 6, color = status_color, opacity = 0.7), hoverinfo = "text",
    text = paste0("Donor ", g$donor, "<br>Ordering: ", sprintf("%.3f", g$fitted$graph_dpt),
                  "<br>Immune density: ", format(round(density), big.mark = ","), " per mm²"))
  p <- plotly::layout(
    p, font = list(size = 13, family = fonts$global$family), margin = list(b = 90, l = 80),
    xaxis = list(title = paste0("Donor ", g$donor, ": its own ordering (0 = its root islet)"), rangemode = "tozero"),
    yaxis = list(title = "Immune cells per mm²", tickmode = "array", tickvals = ticks$vals,
                 ticktext = ticks$text, rangemode = "tozero"))
  ie_release_stamp(plotly_islet_config(p, "trajectory_ordering"), release_key, below = 72)
}

.pc_trajectory_selected <- function(input, ctx) {
  choices <- pc_trajectory_donors()
  observeEvent(input$pc_trajectory_donor, {
    if (islet_valid_scalar_choice(input$pc_trajectory_donor, unname(choices), "card_choice_invalid")) {
      ctx$shared$trajectory_donor <- input$pc_trajectory_donor
    }
  })
  reactive({
    donor <- ctx$shared$trajectory_donor
    if (is.null(donor) || !(donor %in% choices)) donor <- unname(choices)[[1]]
    pc_trajectory_donor(donor)
  })
}

.pc_trajectory_state <- function(g) {
  reasons <- if (length(g$not_fitted)) paste0(
    " ", sum(g$not_fitted), " have no place on it: ",
    paste0(as.integer(g$not_fitted), " ", tolower(gsub("_", " ", gsub(";", ", ", names(g$not_fitted)))),
           collapse = "; "), ".") else ""
  tags$p(class = "ie-card-sub", paste0(
    "Donor ", g$donor, ": ", format(nrow(g$fitted), big.mark = ","), " of ",
    format(g$n_islets, big.mark = ","), " islets are on this donor's graph.", reasons))
}

card_pc_trajectory_ui <- function(ns, card) {
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field("Donor", selectInput(ns("pc_trajectory_donor"), NULL, choices = pc_trajectory_donors()))),
    uiOutput(ns("pc_trajectory_state")),
    plotlyOutput(ns("pc_trajectory_plot"), height = "560px"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      domain_glossary("trajectory_reading"),
      paste("Each point is one islet of the selected donor, placed by how alike islets are in cell",
            "composition. Open circles are the graph's clusters, sized by their islets; dark lines are",
            "the graph's tree. The star is the donor's root islet: its fitted islet with the lowest",
            "measured immune density."),
      paste("Cluster labels, the layout and the ordering belong to this donor alone. Two donors'",
            "graphs cannot be laid over each other, and an ordering value in one donor does not mean",
            "the same in another."),
      domain_glossary("fitted_islet"),
      domain_glossary("immune_density")
    ), tags$p))
  )
}

card_pc_trajectory_server <- function(input, output, session, card, ctx) {
  graph <- .pc_trajectory_selected(input, ctx)
  output$pc_trajectory_state <- renderUI(.pc_trajectory_state(graph()))
  output$pc_trajectory_plot <- renderPlotly(ie_plot_theme(pc_trajectory_figure(graph(), card$release), ctx$theme()))
  output$pc_trajectory_csv <- downloadHandler(
    filename = function() "trajectory_graph_one_donor.csv",
    content = function(file) {
      g <- graph()
      write_islet_csv(file, g$fitted, ie_release_csv_header(
        utils::modifyList(card, list(unit = "islet on its donor's graph")),
        "One donor. graph_cluster, graph_x, graph_y and graph_dpt are local to this donor."))
    }
  )
}

card_pc_ordering_ui <- function(ns, card) {
  ie_card(
    card, ns,
    uiOutput(ns("pc_ordering_state")),
    plotlyOutput(ns("pc_ordering_plot"), height = "460px"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste("The donor chosen on the Trajectory graph card. Each point is one of its fitted islets:",
            "its place in the donor's own ordering against its immune density."),
      domain_glossary("trajectory_reading"),
      "The density axis is logarithmic above zero and keeps zero visible."
    ), tags$p))
  )
}

card_pc_ordering_server <- function(input, output, session, card, ctx) {
  graph <- .pc_trajectory_selected(input, ctx)
  output$pc_ordering_state <- renderUI(.pc_trajectory_state(graph()))
  output$pc_ordering_plot <- renderPlotly({
    g <- graph()
    donors <- ie_release_table("pc_donors")
    status <- as.character(domain_status_level(donors$disease[match(g$donor, donors$donor)]))
    ie_plot_theme(pc_ordering_figure(g, unname(ctx$status_colors()[status]), card$release), ctx$theme())
  })
  output$pc_ordering_csv <- downloadHandler(
    filename = function() "trajectory_ordering_one_donor.csv",
    content = function(file) {
      g <- graph()
      write_islet_csv(file, g$fitted[, c("islet_id", "donor", "graph_dpt", "combined_immune_per_mm2")],
                      ie_release_csv_header(utils::modifyList(card, list(unit = "islet on its donor's graph")),
                                            "One donor. graph_dpt is local to this donor."))
    }
  )
}

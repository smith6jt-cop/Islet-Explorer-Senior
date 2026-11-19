# Cards: Spatial clusters summary, PhenoCycler and Xenium. One mark is one cluster group of
# one scan (PhenoCycler) or one region (Xenium), at one setting.
#
# Both read an evaluation, not a typing release: an unsupervised clustering kept outside the
# releases and computed on its own inputs. The card says so in the evaluation's own words
# (its status note in the manifest is a passage of its own text). What is shown is how many
# clusters each clustering found and on how many cells. A cluster number is a label local to
# one scan or region and one setting, so no cluster is named, none is a cell type, nothing
# is pooled across donors and no status group is compared.

# Each card's table and the column that says where a clustering's cells lie. `tag` names
# one of several rows of a donor (a Xenium region by its slide and region, the part of its
# acquisition id after the platform); where the table has none, they are numbered.
SC_SOURCES <- list(
  pc_spatial_clusters = list(
    table = "pc_spatial_clusters", by = "compartment", set = "pc_cluster_compartment",
    by_label = "Compartment", unit_columns = c("unit_id", "group"), one = "cluster group",
    of = "scan", scan = "unit_id", features = "marker_count", features_word = "markers",
    tag = NULL, file = "phenocycler_spatial_clusters"),
  xe_spatial_clusters = list(
    table = "xe_spatial_clusters", by = "tissue", set = "xe_cluster_tissue",
    by_label = "Tissue", unit_columns = "unit_id", one = "region", of = "region",
    scan = "unit_id", features = "genes_used", features_word = "genes",
    tag = function(rows) sub("^[^:]*:", "", rows$acquisition_id), file = "xenium_spatial_clusters")
)

# What a mark can show. A measure the evaluation did not write is not offered.
SC_MEASURES <- list(
  list(key = "n_clusters", label = "Clusters", axis = "Clusters found", percent = FALSE),
  list(key = "spatial_same_cluster_fraction", label = "Neighbours in one cluster",
       axis = "Links between neighbouring cells that stay within one cluster", percent = TRUE),
  list(key = "cells", label = "Cells clustered", axis = "Cells clustered", percent = FALSE)
)

.sc_count <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
.sc_setting <- function(value) paste0("λ ", vapply(as.numeric(value), format, "", trim = TRUE))
.sc_pick <- function(value, allowed, fallback = allowed[[1]]) {
  if (!islet_valid_scalar_choice(value, allowed, "card_choice_invalid")) fallback else value
}

#' The evaluation's rows, with the app's status level, the column the card splits by and one
#' key per row of the figure (a cluster group of a scan, or a region).
sc_rows <- function(source) {
  rows <- ie_release_table(source$table)
  rows$status <- as.character(domain_status_level(rows$disease))
  rows$by <- as.character(rows[[source$by]])
  rows$unit <- do.call(paste, c(unname(as.list(rows[source$unit_columns])), sep = " "))
  rows$tag <- if (is.null(source$tag)) NA_character_ else source$tag(rows)
  rows
}

sc_measures <- function(rows) Filter(function(measure) measure$key %in% names(rows), SC_MEASURES)

#' The settings the evaluation ran, in order.
sc_settings <- function(rows) sort(unique(rows$lambda_value))

#' The setting a card opens on: the lowest that gives a cell's neighbourhood any weight. At
#' zero the neighbourhood is not used at all.
sc_default_setting <- function(settings) {
  spatial <- settings[settings > 0]
  if (length(spatial)) min(spatial) else settings[[1]]
}

#' The compartments (or tissues) the table holds, in the domain file's order.
sc_by_choices <- function(rows, source) {
  set <- domain_label_set(source$set)
  set <- set[set$name %in% rows$by, , drop = FALSE]
  stats::setNames(set$name, set$display)
}

#' One row per row of the figure, in status then donor order, each with a name that is
#' unique: a donor with several rows has each one told apart.
sc_units <- function(rows, source) {
  units <- unique(rows[, c("unit", "donor", "status", "tag")])
  units <- units[order(match(units$status, domain_group_levels()), units$donor, units$unit), , drop = FALSE]
  several <- units$donor %in% units$donor[duplicated(units$donor)]
  nth <- stats::ave(seq_len(nrow(units)), units$donor, FUN = seq_along)
  tag <- ifelse(is.na(units$tag), paste(source$one, nth), units$tag)
  units$name <- paste0(units$donor, " (", ifelse(is.na(units$status), "no recorded status", units$status), ")",
                       ifelse(several, paste0(" · ", tag), ""))
  units$name <- make.unique(units$name, sep = " · ")
  units
}

#' Regions of the shown rows that the dataset's Xenium typing release records as unavailable.
#' The evaluation reads no typing and clustered them all the same; the card says which.
sc_recorded_unavailable <- function(rows) {
  none <- data.frame(acquisition_id = character(0), donor = character(0), reason = character(0),
                     release_id = character(0), stringsAsFactors = FALSE)
  if (!("acquisition_id" %in% names(rows)) || !ie_release_has("xe_sections")) return(none)
  sections <- ie_release_table("xe_sections", columns = c("acquisition_id", "donor", "availability", "reason"))
  sections <- unique(sections[sections$availability != "measured" &
                                sections$acquisition_id %in% rows$acquisition_id, , drop = FALSE])
  if (!nrow(sections)) return(none)
  sections$release_id <- ie_release_info(ie_release_table_entry("xe_sections")$release)$release_id
  sections[, names(none)]
}

sc_figure <- function(rows, measure, setting, source, status_colors, release_key, unavailable = NULL) {
  rows <- rows[rows$lambda_value == setting, , drop = FALSE]
  if (!nrow(rows)) return(plotly_islet_empty("The evaluation holds no row for this choice"))
  units <- sc_units(rows, source)
  rows$name <- units$name[match(rows$unit, units$unit)]
  rows$shown <- (if (measure$percent) 100 else 1) * rows[[measure$key]]
  value <- function(key, percent) {
    if (!(key %in% names(rows))) return("")
    ifelse(is.na(rows[[key]]), "unavailable",
           if (percent) paste0(formatC(100 * rows[[key]], format = "f", digits = 1), "%") else .sc_count(rows[[key]]))
  }
  reason <- if (is.null(unavailable) || !nrow(unavailable)) rep(NA_character_, nrow(rows)) else
    unavailable$reason[match(rows$acquisition_id, unavailable$acquisition_id)]
  rows$text <- paste0(
    "Donor ", rows$donor, " (", ifelse(is.na(rows$status), "no recorded status", rows$status), ")<br>",
    if ("group" %in% names(rows)) rows$group else rows$acquisition_id, "<br>",
    .sc_setting(setting), ": ", value("n_clusters", FALSE), " clusters on ", value("cells", FALSE), " cells",
    if ("native_cells" %in% names(rows)) paste0(" of the region's ", .sc_count(rows$native_cells)) else "",
    "<br>", .sc_count(rows[[source$features]]), " ", source$features_word, " used",
    if ("spatial_same_cluster_fraction" %in% names(rows))
      paste0("<br>Neighbours in one cluster: ", value("spatial_same_cluster_fraction", TRUE)) else "",
    ifelse(is.na(reason), "", paste0("<br>The typing release records this acquisition as unavailable: ", reason)))
  # A value the evaluation did not write has no mark: it is unavailable, not a zero.
  # A region the typing release records as unavailable was clustered and is drawn, open.
  rows$symbol <- ifelse(is.na(reason), "circle", "circle-open")
  drawn <- rows[is.finite(rows$shown), , drop = FALSE]
  p <- plotly::plot_ly()
  p <- plotly::add_segments(p, x = 0, xend = drawn$shown, y = drawn$name, yend = drawn$name,
                            line = list(color = IE_RULE, width = 1), hoverinfo = "none", showlegend = FALSE)
  statuses <- c(domain_group_levels(), NA)
  for (status in statuses) {
    part <- drawn[if (is.na(status)) is.na(drawn$status) else drawn$status %in% status, , drop = FALSE]
    if (!nrow(part)) next
    # The outline is given the mark's own colour: left to the figure it takes another.
    colour <- if (is.na(status)) IE_MUTED else unname(status_colors[status])
    p <- plotly::add_trace(
      p, x = part$shown, y = part$name, type = "scatter", mode = "markers",
      name = if (is.na(status)) "No recorded status" else status, text = part$text, hoverinfo = "text",
      marker = list(size = 10, symbol = part$symbol, color = colour, line = list(width = 2, color = colour)))
  }
  fonts <- plotly_islet_fonts()
  p$x$layout$height <- 190 + 19 * nrow(units)
  p <- plotly::layout(
    p, font = list(size = 12, family = fonts$global$family),
    xaxis = list(title = paste0(measure$axis, if (measure$percent) " (%)" else "", " — ", .sc_setting(setting)),
                 rangemode = "tozero", ticksuffix = if (measure$percent) "%" else "",
                 tickformat = if (measure$percent) "~g" else ",d", tickfont = list(size = 11)),
    yaxis = list(title = "", categoryorder = "array", categoryarray = rev(units$name),
                 tickfont = list(size = 10), automargin = TRUE),
    legend = list(orientation = "h", y = 1.02, yanchor = "bottom", title = list(text = "")),
    margin = list(t = 40, b = 95, l = 60, r = 20))
  ie_release_stamp(plotly_islet_config(p, source$file), release_key, below = 76)
}

#' What is drawn, in numbers: the rows, their scans and donors, and the range of the measure.
sc_state_line <- function(rows, setting, measure, source, by_display) {
  rows <- rows[rows$lambda_value == setting, , drop = FALSE]
  if (!nrow(rows)) return(paste0(by_display, " at ", .sc_setting(setting), ": the evaluation holds no row."))
  values <- rows[[measure$key]]
  missing <- sum(!is.finite(values))
  values <- values[is.finite(values)]
  shown <- function(x) if (measure$percent) paste0(formatC(100 * x, format = "f", digits = 1), "%") else .sc_count(x)
  groups <- if (identical(source$one, source$of)) "" else
    paste0(" of ", .sc_count(length(unique(rows[[source$scan]]))), " ", source$of, "s")
  paste0(
    by_display, " at ", .sc_setting(setting), ": ", .sc_count(nrow(rows)), " ", source$one, "s", groups,
    ", from ", length(unique(rows$donor)), " donors. ",
    if (length(values)) paste0(measure$label, ", each ", source$one, " by itself: ", shown(min(values)), " to ",
                               shown(max(values)), ". ") else "",
    if (missing) paste0(missing, " have no value of this measure: unavailable, not zero. ") else "",
    "Each was clustered on ", .sc_count(min(rows$cells)), " to ", .sc_count(max(rows$cells)), " cells.")
}

.sc_ui <- function(ns, card) {
  source <- SC_SOURCES[[card$id]]
  rows <- sc_rows(source)
  settings <- sc_settings(rows)
  measures <- sc_measures(rows)
  id <- function(suffix) ns(paste0(card$id, "_", suffix))
  ie_card(
    card, ns,
    div(class = "ie-card-controls",
        ie_field(source$by_label, ie_segmented(id("by"), sc_by_choices(rows, source))),
        ie_field("Setting", ie_segmented(id("setting"), stats::setNames(as.character(settings), .sc_setting(settings)),
                                         selected = as.character(sc_default_setting(settings)))),
        ie_field("Show", ie_segmented(id("measure"), stats::setNames(vapply(measures, `[[`, "", "key"),
                                                                     vapply(measures, `[[`, "", "label"))))),
    tags$p(class = "ie-card-sub", "In the evaluation's own words: ",
           tags$q(ie_release_info(card$release)$status_note %||% "")),
    uiOutput(id("state")),
    plotlyOutput(id("plot"), height = "auto"),
    notes = ie_explain(label = "How to read this card", lapply(list(
      paste0("Each row is one ", source$one, if (identical(source$one, source$of)) "" else paste0(" of one ", source$of),
             ": its cells were clustered by themselves, apart from every other ", source$one,
             ". The mark is that clustering at the chosen setting. Rows are in order of donor status, then donor."),
      if ("group" %in% names(rows))
        paste("A cluster group is one recorded compartment of one scan: the pancreas context (the cells of a",
              "pancreas slide that lie in no lymph node annotation), one lymph node annotation on that slide, or",
              "a dedicated lymph node slide. The annotations are used as they were recorded."),
      paste("The setting (λ) is the weight the method gives to a cell's neighbourhood. At zero the neighbourhood",
            "is not used and cells are grouped by their own measurements alone; a larger value gives the",
            "neighbourhood more weight."),
      domain_glossary("banksy"),
      domain_glossary("cluster_label"),
      paste("The number of clusters depends on how many cells were clustered and on the settings chosen for",
            "this run. It is shown for each clustering by itself. Nothing is pooled across donors, no status",
            "group is compared, and no test is computed."),
      paste("Cells clustered: the cells the evaluation admitted to its clustering by its own checks. It ran on",
            "its own inputs, so its cell counts are its own and not a typing release's."),
      if ("spatial_same_cluster_fraction" %in% names(rows))
        paste("Neighbours in one cluster: of the links between a cell and its nearest neighbours in space, the",
              "share that join two cells of the same cluster."),
      domain_glossary("donor_unit")
    ), function(sentence) if (!is.null(sentence)) tags$p(sentence)))
  )
}

.sc_server <- function(input, output, session, card, ctx) {
  source <- SC_SOURCES[[card$id]]
  id <- function(suffix) paste0(card$id, "_", suffix)
  rows <- reactive(sc_rows(source))
  chosen <- reactive(.sc_pick(input[[id("by")]], unname(sc_by_choices(rows(), source))))
  setting <- reactive({
    settings <- sc_settings(rows())
    as.numeric(.sc_pick(input[[id("setting")]], as.character(settings), as.character(sc_default_setting(settings))))
  })
  measure <- reactive({
    measures <- sc_measures(rows())
    keys <- vapply(measures, `[[`, "", "key")
    measures[[match(.sc_pick(input[[id("measure")]], keys), keys)]]
  })
  shown <- reactive(rows()[rows()$by == chosen(), , drop = FALSE])
  unavailable <- reactive(sc_recorded_unavailable(shown()))

  output[[id("state")]] <- renderUI({
    lines <- list(sc_state_line(shown(), setting(), measure(), source, domain_label_display(chosen())))
    gone <- unavailable()
    if (nrow(gone)) lines <- c(lines, list(paste0(
      "The evaluation reads no cell typing. ", nrow(gone), " of these regions are ones the Xenium typing ",
      "release (", gone$release_id[[1]], ") records as unavailable, and they were clustered all the same ",
      "(open marks): ", paste0("donor ", gone$donor, " — ", gone$reason, collapse = "; "), ".")))
    tagList(lapply(lines, function(line) tags$p(class = "ie-card-sub", line)))
  })
  output[[id("plot")]] <- renderPlotly({
    ie_plot_theme(sc_figure(shown(), measure(), setting(), source, ctx$status_colors(), card$release,
                            unavailable()), ctx$theme())
  })
  output[[id("csv")]] <- downloadHandler(
    filename = function() paste0(source$file, "_", chosen(), ".csv"),
    content = function(file) {
      r <- shown()
      keep <- setdiff(names(r), c("disease", "by", "unit", "tag", "status"))
      out <- cbind(r[, intersect(c("unit_id", "acquisition_id", "donor"), keep), drop = FALSE],
                   donor_status = r$status,
                   r[, setdiff(keep, c("unit_id", "acquisition_id", "donor")), drop = FALSE],
                   stringsAsFactors = FALSE)
      write_islet_csv(file, out, ie_release_csv_header(
        card, paste0(domain_label_display(chosen()), ": one row per ", source$one, " and setting (lambda_value)."),
        "A cluster number is a label local to one clustering; no cluster is a cell type.",
        "Each row is one clustering by itself: nothing is pooled across donors."))
    }
  )
}

card_pc_spatial_clusters_ui <- function(ns, card) .sc_ui(ns, card)
card_pc_spatial_clusters_server <- function(input, output, session, card, ctx) .sc_server(input, output, session, card, ctx)
card_xe_spatial_clusters_ui <- function(ns, card) .sc_ui(ns, card)
card_xe_spatial_clusters_server <- function(input, output, session, card, ctx) .sc_server(input, output, session, card, ctx)

# What the per-cell cards share (Spatial, Neighborhoods, the UMAP card).
#
# The per-cell table (`pc_cells`) is one file per donor. Every read names one donor
# (`ie_release_table(..., partition = donor)`), and wherever a donor's cells are only counted
# or binned the database does it, so R never holds a donor's two million rows. Nothing here
# reads two donors' cells together; a card that shows every donor reads a counted table.

# The two levels a cell can be coloured or counted at. `Detail` is the release's deepest
# assignment: the macrophage profile where a macrophage has one, else `detail`.
PC_CELL_LEVELS <- c("Classes" = "primary", "Detail" = "detail")

# The release's own region names (label set `pc_islet_region`), by the part each plays.
PC_REGION <- list(core = "core", peri = "peri", shared = "multiple peri-islet bands", outside = "outside")

pc_cell_donors <- function() {
  donors <- ie_release_table("pc_donors")
  ids <- ie_donor_order(donors$donor, donors$disease)
  ids <- ids[ids %in% ie_release_partitions("pc_cells")]
  status <- as.character(domain_status_level(donors$disease[match(ids, donors$donor)]))
  stats::setNames(ids, paste0(ids, " (", status, ")"))
}

pc_donor_status <- function(donor) {
  donors <- ie_release_table("pc_donors")
  as.character(domain_status_level(donors$disease[match(donor, donors$donor)]))
}

#' The label of a cell at a level, as SQL over the columns of a per-cell table.
.pc_cell_label_sql <- function(level) {
  if (identical(level, "detail")) "coalesce(macrophage_profile, detail)" else '"primary"'
}

#' The label of each row of a counted table at a level.
pc_cell_label <- function(rows, level) {
  if (!identical(level, "detail")) return(as.character(rows$primary))
  ifelse(is.na(rows$macrophage_profile), as.character(rows$detail), as.character(rows$macrophage_profile))
}

#' The labels of a level in the domain file's order: name, display, colour, kind.
pc_cell_labels <- function(level, present = NULL) {
  sets <- if (identical(level, "detail")) c("pc_detail", "pc_macrophage_profile") else "pc_primary"
  table <- do.call(rbind, lapply(sets, function(set) {
    domain_label_set(set)[, c("name", "display", "color", "parent", "kind")]
  }))
  table <- table[!duplicated(table$name), , drop = FALSE]
  if (!is.null(present)) table <- table[table$name %in% present, , drop = FALSE]
  rownames(table) <- NULL
  table
}

#' Labels that are drawn underneath the others and left out of an "around islets" view by
#' default: Exocrine (the tissue's ground) and recorded states that are not an identity.
pc_cell_ground <- function(labels) labels$name[labels$name == "Exocrine" | labels$kind == "qc"]

#' The endocrine classes of a label table (the release's own hierarchy).
pc_cell_endocrine <- function(labels) labels$name[!is.na(labels$parent) & labels$parent == "Endocrine"]

#' A donor chosen on one card of a tab and followed by its other cards.
.pc_cell_donor <- function(input, ctx, input_id, key) {
  choices <- unname(pc_cell_donors())
  observeEvent(input[[input_id]], {
    if (islet_valid_scalar_choice(input[[input_id]], choices, "card_choice_invalid")) {
      ctx$shared[[key]] <- input[[input_id]]
    }
  })
  reactive({
    donor <- ctx$shared[[key]]
    if (is.null(donor) || !(donor %in% choices)) choices[[1]] else donor
  })
}

.pc_pick <- function(value, allowed, fallback = allowed[[1]]) {
  if (!islet_valid_scalar_choice(value, allowed, "card_choice_invalid")) fallback else value
}

.pc_count <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)

#' The measured state above a figure, one paragraph per sentence.
.pc_state_lines <- function(lines) {
  out <- vector("list", length(lines))
  for (i in seq_along(lines)) out[[i]] <- tags$p(class = "ie-card-sub", lines[[i]])
  tagList(out)
}

#' One legend entry per label for a figure whose marks are an image. Each entry needs a
#' point; `at` is a place outside the figure's fixed axes, so the point is never seen.
.pc_legend_traces <- function(p, labels, at, symbol = "square") {
  for (i in seq_len(nrow(labels))) {
    p <- plotly::add_trace(p, x = at[1], y = at[2], type = "scatter", mode = "markers",
                           name = labels$display[i], hoverinfo = "none", showlegend = TRUE,
                           marker = list(size = 10, symbol = symbol, color = labels$color[i]))
  }
  p
}

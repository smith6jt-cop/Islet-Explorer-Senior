# The rail and every card, declared once.
#
# A card names the tables it reads. A card appears only when the dataset holds all of them;
# a tab appears only when it has a card; a rail group appears only when it has a tab. Nothing
# is shown on data the dataset does not hold, and nothing here names a release or a donor.

IE_RAIL_GROUPS <- list(
  list(key = "phenocycler", label = "PhenoCycler"),
  list(key = "xenium",      label = "Xenium"),
  list(key = "both",        label = "Both"),
  list(key = "images",      label = "Images")
)

# `icon`: the destination's mark in the rail (R/ui_art.R).
# `always = TRUE`: the tab is a destination even with no card (the Viewer says what it lacks).
IE_TABS <- list(
  list(key = "Cohort",        group = "phenocycler", label = "Cohort", icon = "tab-composition",
       sub = "Donors · composition · islets"),
  list(key = "Plot",          group = "phenocycler", label = "Plot", icon = "tab-statistics",
       sub = "Islet measures"),
  list(key = "Trajectory",    group = "phenocycler", label = "Trajectory", icon = "tab-trajectory",
       sub = "Each donor's own graph"),
  list(key = "Spatial",       group = "phenocycler", label = "Spatial", icon = "tab-spatial",
       sub = "Tissue map · objects"),
  list(key = "Neighborhoods", group = "phenocycler", label = "Neighborhoods", icon = "tab-neighborhoods",
       sub = "Around islets"),
  list(key = "Xenium",        group = "xenium",      label = "Xenium", icon = "tab-composition",
       sub = "RNA typing · sections"),
  list(key = "Both",          group = "both",        label = "Both", icon = "tab-crossmodal",
       sub = "PhenoCycler beside Xenium"),
  list(key = "Viewer",        group = "images",      label = "Viewer", icon = "tab-viewer",
       sub = "The images at full resolution", always = TRUE)
)

# id        -> card_<id>_ui(ns, card) and card_<id>_server(input, output, session, card, ctx)
# release   -> the manifest release the card names on its chip, CSV and figure. A card that
#              reads an evaluation names the evaluation's own entry, never a release.
# requires  -> the dataset tables the card reads
# unit      -> what one plotted mark is
IE_CARDS <- list(
  list(id = "pc_composition", tab = "Cohort", title = "Composition",
       release = "phenocycler", requires = c("pc_donors", "pc_donor_composition"),
       unit = "donor"),
  list(id = "pc_islet_immune_density", tab = "Cohort", title = "Islet immune density",
       release = "phenocycler", requires = c("pc_donors", "pc_islets"),
       unit = "islet, per donor"),
  list(id = "pc_composition_by_donor", tab = "Cohort", title = "Composition By Donor",
       release = "phenocycler", requires = c("pc_donors", "pc_islet_composition"),
       unit = "donor"),
  list(id = "pc_marker_signatures", tab = "Cohort", title = "Marker signatures",
       release = "phenocycler", requires = c("pc_donors", "pc_donor_markers"),
       unit = "class, one donor"),
  list(id = "pc_marker_availability", tab = "Cohort", title = "Marker availability",
       release = "phenocycler", requires = c("pc_donors", "pc_donor_markers"),
       unit = "donor × marker"),
  list(id = "pc_cell_umap", tab = "Cohort", title = "UMAP",
       release = "phenocycler", requires = c("pc_donors", "pc_cell_umap"),
       unit = "sampled cell, one donor"),
  list(id = "pc_plot_left", tab = "Plot", title = "Islet measure",
       release = "phenocycler", requires = c("pc_donors", "pc_islets", "pc_islet_composition"),
       unit = "islet, within its donor"),
  list(id = "pc_plot_right", tab = "Plot", title = "Islet measure, second view",
       release = "phenocycler", requires = c("pc_donors", "pc_islets", "pc_islet_composition"),
       unit = "islet, within its donor"),
  list(id = "pc_trajectory", tab = "Trajectory", title = "Trajectory graph",
       release = "phenocycler",
       requires = c("pc_donors", "pc_trajectory_points", "pc_trajectory_nodes", "pc_trajectory_edges"),
       unit = "islet, one donor"),
  list(id = "pc_ordering", tab = "Trajectory", title = "Each donor's own ordering",
       release = "phenocycler",
       requires = c("pc_donors", "pc_trajectory_points", "pc_trajectory_nodes", "pc_trajectory_edges"),
       unit = "islet, one donor"),
  list(id = "pc_feature_heatmap", tab = "Trajectory", title = "Multi-Feature Heatmap",
       release = "phenocycler",
       requires = c("pc_donors", "pc_trajectory_points", "pc_islet_markers", "pc_islet_composition"),
       unit = "step of one donor's own ordering × feature"),
  # The per-cell cards. `pc_cells` is one file per donor; each of these reads one donor's
  # cells at a time, or a table the exporter counted from every donor's cells.
  list(id = "pc_tissue_scatter", tab = "Spatial", title = "Tissue Scatter Plot",
       release = "phenocycler", requires = c("pc_donors", "pc_cells"),
       unit = "cell, one donor"),
  list(id = "pc_selected_object", tab = "Spatial", title = "Selected endocrine object",
       release = "phenocycler", requires = c("pc_donors", "pc_cells", "pc_islets"),
       unit = "cell in or near one object, one donor"),
  list(id = "pc_endocrine_objects", tab = "Spatial", title = "Endocrine objects per donor",
       release = "phenocycler", requires = c("pc_donors", "pc_cells", "pc_endocrine_objects"),
       unit = "donor"),
  # An evaluation outside the typing releases: unsupervised spatial clusters, per scan.
  list(id = "pc_spatial_clusters", tab = "Spatial", title = "Spatial clusters summary",
       release = "phenocycler_clusters", requires = "pc_spatial_clusters",
       unit = "scan × cluster group, at one setting"),
  list(id = "pc_cell_distribution", tab = "Neighborhoods", title = "Cell distribution around islets",
       release = "phenocycler", requires = c("pc_donors", "pc_cells", "pc_neighborhood_counts"),
       unit = "donor × distance from the nearest islet"),
  list(id = "pc_composition_enrichment", tab = "Neighborhoods", title = "Phenotype composition & enrichment",
       release = "phenocycler", requires = c("pc_donors", "pc_neighborhood_counts"),
       unit = "donor × class"),
  list(id = "pc_distance_profile", tab = "Neighborhoods", title = "Distance-to-islet profile",
       release = "phenocycler", requires = c("pc_donors", "pc_cells"),
       unit = "distance step × class, one donor"),
  list(id = "xe_composition", tab = "Xenium", title = "Composition, pancreas and lymph node",
       release = "xenium", requires = c("xe_sections", "xe_section_composition"),
       unit = "section"),
  list(id = "xe_call_states", tab = "Xenium", title = "Call states",
       release = "xenium", requires = c("xe_sections", "xe_section_states"),
       unit = "section"),
  # An evaluation outside the typing releases: unsupervised spatial clusters, per region.
  # It reads no cell typing.
  list(id = "xe_spatial_clusters", tab = "Xenium", title = "Spatial clusters summary",
       release = "xenium_clusters", requires = "xe_spatial_clusters",
       unit = "region, at one setting")
)

.ie_registry_check <- function() {
  ids <- vapply(IE_CARDS, `[[`, "", "id")
  tabs <- vapply(IE_TABS, `[[`, "", "key")
  groups <- vapply(IE_RAIL_GROUPS, `[[`, "", "key")
  stopifnot(
    "card ids must be unique" = !anyDuplicated(ids),
    "tab keys must be unique" = !anyDuplicated(tabs),
    "every card names a declared tab" = all(vapply(IE_CARDS, `[[`, "", "tab") %in% tabs),
    "every tab names a declared rail group" = all(vapply(IE_TABS, `[[`, "", "group") %in% groups)
  )
  for (card in IE_CARDS) {
    for (suffix in c("_ui", "_server")) {
      fn <- paste0("card_", card$id, suffix)
      if (!exists(fn, mode = "function")) stop("card registry: ", fn, "() is not defined", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Cards whose tables the dataset holds, optionally for one tab.
ie_cards_available <- function(tab = NULL) {
  cards <- Filter(function(card) ie_release_has(card$requires), IE_CARDS)
  if (!is.null(tab)) cards <- Filter(function(card) identical(card$tab, tab), cards)
  cards
}

#' Tabs to show: those with an available card, and those declared `always`.
ie_tabs_available <- function() {
  with_cards <- unique(vapply(ie_cards_available(), `[[`, "", "tab"))
  Filter(function(tab) tab$key %in% with_cards || isTRUE(tab$always), IE_TABS)
}

#' Rail groups with their tabs, empty groups dropped.
ie_rail_groups <- function() {
  tabs <- ie_tabs_available()
  groups <- lapply(IE_RAIL_GROUPS, function(group) {
    group$items <- Filter(function(tab) identical(tab$group, group$key), tabs)
    group
  })
  Filter(function(group) length(group$items) > 0L, groups)
}

#' The releases a tab's cards read, in card order.
ie_tab_release_keys <- function(tab) {
  unique(vapply(ie_cards_available(tab), `[[`, "", "release"))
}

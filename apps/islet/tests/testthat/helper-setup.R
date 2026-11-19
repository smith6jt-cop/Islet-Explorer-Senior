# testthat helper — sourced automatically before any test-*.R file. It loads
# the shared ieCore sources exactly as the Shiny bootstrap does, without
# loading the heavy app or scientific data.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

# base R >= 4.4 ships `%||%`; utils_stats.R's summarize_outlier_filter() uses it.
# Define a fallback on the global environment (where source() places utils_stats.R
# functions) so the suite runs under older R too.
if (!exists("%||%", mode = "function")) {
  assign("%||%", function(a, b) if (is.null(a)) b else a, envir = globalenv())
}

# Locate a repository file regardless of the working directory test_dir() uses.
.find_repo_file <- function(rel) {
  cands <- c(rel,
             file.path("apps", "islet", rel),
             file.path("..", rel),
             file.path("../..", rel),
             file.path("../../..", rel),
             file.path("../../../..", rel))
  hit <- cands[file.exists(cands)]
  if (length(hit) == 0) {
    stop(sprintf("Could not locate %s from wd=%s", rel, getwd()))
  }
  normalizePath(hit[1])
}

.find_source <- function(rel) .find_repo_file(file.path("apps", "islet", rel))

.iecore_dir <- dirname(.find_repo_file("apps/R/ieCore/R/domain_config.R"))
for (.file in sort(list.files(.iecore_dir, pattern = "[.]R$", full.names = TRUE))) {
  sys.source(.file, envir = globalenv())
}

.islet_domain <- ie_load_domain(.find_repo_file("apps/islet/config/islet_default.yml"))
ie_set_domain(.islet_domain)

sys.source(.find_source("R/00_audit.R"), envir = globalenv())

# ---- a small synthetic display dataset --------------------------------------
# Three made-up donors, written with DuckDB so the fixture needs nothing the container image
# lacks. Donor ids, the release id and every count are invented; none is a real one.
.fixture_dataset <- function(dir = tempfile("display-"), mutate = identity, tables = NULL, prepare_tables = identity) {
  data_root <- file.path(dir, "data")
  dir.create(file.path(data_root, "tables"), recursive = TRUE)
  dir.create(file.path(data_root, "about"))
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  donors <- data.frame(donor = c("A1", "B2", "C3"), disease = c("ND", "AAb+", "T1D"),
                       cells = c(1000L, 2000L, 1500L), markers = 60L, usable_markers = 55L)
  composition <- do.call(rbind, lapply(seq_len(nrow(donors)), function(i) {
    primary <- data.frame(level = "primary", label = c("Alpha", "Beta", "Exocrine", "Immune"),
                          cells = c(30, 20, 900, 50) * i, parent_cells = donors$cells[i],
                          assessable = TRUE, comparable = TRUE, availability = "measured", reason = "")
    immune <- data.frame(level = "immune_class", label = c("Imm-T-cell", "Imm-B-cell", "Imm-plasma-cell"),
                         cells = c(40 * i, 0, NA), parent_cells = 50L * i,
                         assessable = c(TRUE, TRUE, FALSE), comparable = c(TRUE, TRUE, FALSE),
                         availability = c("measured", "measured", "EMPTY_rule_unavailable"),
                         reason = c("", "", "the rule names a marker this donor did not acquire"))
    out <- rbind(primary, immune)
    out$donor <- donors$donor[i]; out$disease <- donors$disease[i]
    out$eligible_cells <- donors$cells[i]
    out$fraction_parent <- out$cells / out$parent_cells
    out$fraction_tissue <- out$cells / donors$cells[i]
    out
  }))
  islets <- data.frame(
    islet_id = sprintf("islet-%02d", 1:9), islet_key = sprintf("Islet_%d", 1:9),
    donor = rep(donors$donor, each = 3), disease = rep(donors$disease, each = 3),
    combined_immune_per_mm2 = c(0, 120, 300, 0, 0, 80, 400, 900, NA),
    core_immune_per_mm2 = c(0, 100, 200, 0, 0, 60, 300, 800, NA),
    peri_immune_per_mm2 = c(0, 140, 400, 0, 0, 100, 500, 1000, NA),
    core_area_um2 = c(400, 900, 2500, 400, 1600, 3600, 900, 4900, 400),
    n_core = c(12L, 20L, 60L, 11L, 30L, 80L, 22L, 90L, 5L), n_peri = 9L,
    density_eligible = c(rep(TRUE, 8), FALSE), stringsAsFactors = FALSE)
  classes <- c("Beta", "Alpha", "Exocrine", "T cells", "Macrophages")
  islet_composition <- expand.grid(islet_id = islets$islet_id, region = c("core", "peri"),
                                   phenotype = classes, stringsAsFactors = FALSE)
  islet_composition$donor <- islets$donor[match(islet_composition$islet_id, islets$islet_id)]
  islet_composition$cells <- as.integer(1 + (seq_len(nrow(islet_composition)) * 7) %% 23)
  points <- data.frame(
    islet_id = islets$islet_id, donor = islets$donor, disease = islets$disease,
    combined_immune_per_mm2 = islets$combined_immune_per_mm2,
    graph_exclusion = c(rep("", 8), "BELOW_10_ELIGIBLE_CORE_CELLS"),
    graph_cluster = c("0", "0", "1", "0", "1", "1", "0", "0", NA),
    graph_x = c(0, 1, 2, 0, 1, 2, 0, 1, NA), graph_y = c(0, 1, 0, 0, 2, 0, 1, 1, NA),
    graph_dpt = c(0, .4, 1, 0, .5, 1, 0, 1, NA),
    graph_root = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE), stringsAsFactors = FALSE)
  nodes <- data.frame(graph_cluster = c("0", "1", "0", "1", "0"), graph_x = c(.5, 2, 0, 1.5, .5),
                      graph_y = c(.5, 0, 0, 1, 1), n_islets = c(2L, 1L, 1L, 2L, 2L),
                      median_dpt = 0, median_density = 0, donor = c("A1", "A1", "B2", "B2", "C3"),
                      is_root_cluster = c(TRUE, FALSE, TRUE, FALSE, TRUE), stringsAsFactors = FALSE)
  edges <- data.frame(donor = c("A1", "B2"), source = "0", target = "1", connectivity = 0.5,
                      in_tree = TRUE, stringsAsFactors = FALSE)
  # Donor C3 has no measurement of marker M3: unavailable for it, not a zero.
  donor_markers <- expand.grid(donor = donors$donor, label = c("Alpha", "Beta", "Exocrine", "Immune"),
                               marker = c("M1", "M2", "M3"), stringsAsFactors = FALSE)
  donor_markers <- donor_markers[!(donor_markers$donor == "C3" & donor_markers$marker == "M3"), ]
  donor_markers$disease <- donors$disease[match(donor_markers$donor, donors$donor)]
  donor_markers$level <- "primary"
  donor_markers$n_measured <- 100L
  donor_markers$n_positive <- as.integer((seq_len(nrow(donor_markers)) * 13) %% 101)
  donor_markers$positive_fraction <- donor_markers$n_positive / donor_markers$n_measured
  donor_markers$mean_scaled <- donor_markers$positive_fraction / 2
  # The per-cell tables: one file per donor, and what the exporter counts from the cells.
  cells <- .fixture_cells(donors, islets)
  bin <- findInterval(cells$signed_dist_islet_um, c(0, 20, 40, 60, 100, 200, 400))
  edges_um <- c(NA, 0, 20, 40, 60, 100, 200, 400, NA)
  neighborhood <- stats::aggregate(
    cells ~ donor + islet_region + distance_bin + primary + detail + macrophage_profile,
    data = transform(cells, cells = 1L, distance_bin = bin,
                     macrophage_profile = ifelse(is.na(macrophage_profile), "", macrophage_profile)), FUN = sum)
  neighborhood$macrophage_profile[neighborhood$macrophage_profile == ""] <- NA
  neighborhood$disease <- donors$disease[match(neighborhood$donor, donors$donor)]
  neighborhood$distance_from_um <- edges_um[neighborhood$distance_bin + 1L]
  neighborhood$distance_to_um <- edges_um[neighborhood$distance_bin + 2L]
  in_object <- cells[!is.na(cells$endocrine_object_id), ]
  objects <- do.call(rbind, lapply(split(in_object, list(in_object$donor, in_object$endocrine_object_class), drop = TRUE), function(part) {
    by <- split(part, part$primary)
    data.frame(donor = part$donor[[1]], disease = donors$disease[match(part$donor[[1]], donors$donor)],
               object_class = part$endocrine_object_class[[1]], objects = length(unique(part$endocrine_object_id)),
               object_cells = nrow(part), primary = names(by), cells = vapply(by, nrow, 1L),
               objects_with_class = vapply(by, function(x) length(unique(x$endocrine_object_id)), 1L),
               stringsAsFactors = FALSE)
  }))
  # Donor C3 has no measurement of marker M3; islet-02 has no measured cell of M2.
  islet_markers <- expand.grid(islet_id = islets$islet_id, region = c("core", "peri"),
                               marker = c("M1", "M2", "M3"), stringsAsFactors = FALSE)
  islet_markers$donor <- islets$donor[match(islet_markers$islet_id, islets$islet_id)]
  islet_markers <- islet_markers[!(islet_markers$donor == "C3" & islet_markers$marker == "M3"), ]
  islet_markers$cells <- 8L
  islet_markers$n_measured <- ifelse(islet_markers$islet_id == "islet-02" & islet_markers$marker == "M2", 0L, 7L)
  islet_markers$mean_scaled <- ifelse(islet_markers$n_measured > 0,
                                      ((seq_len(nrow(islet_markers)) * 17) %% 50) / 100, NA_real_)
  umap <- do.call(rbind, lapply(split(cells, cells$donor), function(part) {
    part <- part[seq(1, nrow(part), length.out = 12), ]
    data.frame(object_id = part$object_id, donor = part$donor,
               disease = donors$disease[match(part$donor, donors$donor)], primary = part$primary,
               detail = part$detail, macrophage_profile = part$macrophage_profile,
               umap_status = c(rep("complete profile", 11), "missing marker: excluded from UMAP"),
               umap_x = c(seq(-3, 3, length.out = 11), NA), umap_y = c(sin(seq_len(11)), NA),
               stringsAsFactors = FALSE)
  }))
  # Two evaluations: clusterings kept outside the releases. A scan's cluster groups and a
  # region are each clustered at three settings. Donor A1 has two lymph node annotation
  # groups on one scan and donor B2 two pancreas regions; ids and counts are made up.
  groups <- data.frame(
    unit_id = c("scan-1", "scan-1", "scan-1", "scan-2", "scan-3", "scan-4"),
    donor = c("A1", "A1", "A1", "B2", "C3", "A1"), disease = c("ND", "ND", "ND", "Aab+", "T1D", "ND"),
    group = c("pancreas_context", "pln__n-1", "pln__n-2", "pancreas_context", "dedicated_pln", "dedicated_pln"),
    compartment = c("pancreas_context", "pln", "pln", "pancreas_context", "dedicated_pln", "dedicated_pln"),
    marker_count = c(9L, 7L, 7L, 9L, 8L, 8L), cells = c(400L, 120L, 80L, 900L, 300L, 250L),
    stringsAsFactors = FALSE)
  spatial_clusters <- do.call(rbind, lapply(c(0, 0.2, 0.8), function(setting) {
    transform(groups, lambda_value = setting, n_clusters = as.integer(4 + seq_len(nrow(groups)) + 10 * (setting == 0)),
              pca_components = 5L, pca_variance_explained = 0.6 + setting / 4,
              spatial_same_cluster_fraction = 0.1 + setting / 2 + seq_len(nrow(groups)) / 100)
  }))
  regions <- data.frame(
    unit_id = sprintf("region-%d", 1:5),
    acquisition_id = c("xenium:S1:Panc", "xenium:S1:pLN", "xenium:S2:Panc", "xenium:S2:Region_2", "xenium:S3:pLN"),
    donor = c("A1", "A1", "B2", "B2", "C3"), disease = c("ND", "ND", "Aab+", "Aab+", "T1D"),
    tissue = c("pancreas", "pancreatic_lymph_node", "pancreas", "pancreas", "pancreatic_lymph_node"),
    genes_used = 50L, native_cells = c(500L, 300L, 800L, 200L, 400L), cells = c(480L, 290L, 760L, 190L, 350L),
    stringsAsFactors = FALSE)
  region_clusters <- do.call(rbind, lapply(c(0, 0.2, 0.8), function(setting) {
    transform(regions, lambda_value = setting, n_clusters = as.integer(6 + seq_len(nrow(regions)) + 40 * (setting == 0)),
              pca_components = 5L, pca_variance_explained = 0.05 + setting / 10)
  }))
  evaluation_tables <- c(pc_spatial_clusters = "phenocycler_clusters", xe_spatial_clusters = "xenium_clusters")
  frames <- list(pc_donors = donors, pc_donor_markers = donor_markers, pc_donor_composition = composition, pc_islets = islets,
                 pc_islet_composition = islet_composition, pc_trajectory_points = points,
                 pc_trajectory_nodes = nodes, pc_trajectory_edges = edges, pc_cell_umap = umap,
                 pc_neighborhood_counts = neighborhood, pc_endocrine_objects = objects,
                 pc_islet_markers = islet_markers, pc_spatial_clusters = spatial_clusters,
                 xe_spatial_clusters = region_clusters)
  for (donor in donors$donor) frames[[paste0("pc_cells.", donor)]] <- cells[cells$donor == donor, ]
  if (!is.null(tables)) frames <- frames[grepl(paste0("^(", paste(tables, collapse = "|"), ")([.]|$)"), names(frames))]
  frames <- prepare_tables(frames)
  entries <- list()
  for (name in names(frames)) {
    part <- startsWith(name, "pc_cells.")
    # A donor's file is named after nothing that identifies the donor.
    relative <- if (part) sprintf("tables/pc_cells/c-%016d.parquet", length(entries)) else paste0("tables/", name, ".parquet")
    path <- file.path(data_root, relative)
    dir.create(dirname(path), showWarnings = FALSE)
    DBI::dbWriteTable(con, "staged", frames[[name]], overwrite = TRUE)
    keyed <- if ("object_id" %in% names(frames[[name]])) "SELECT * REPLACE (CAST(object_id AS UUID) AS object_id) FROM staged" else "SELECT * FROM staged"
    DBI::dbExecute(con, sprintf("COPY (%s) TO '%s' (FORMAT PARQUET)", keyed, path))
    entries[[name]] <- list(path = relative,
                            sha256 = unname(tools::sha256sum(path)), rows = nrow(frames[[name]]),
                            release = if (name %in% names(evaluation_tables)) evaluation_tables[[name]] else "phenocycler",
                            unit = "row", columns = names(frames[[name]]))
    if (part) entries[[name]] <- c(entries[[name]], list(partition_of = "pc_cells",
                                                         partition = sub("^pc_cells[.]", "", name)))
  }
  writeLines('{"release_id": "fixture-release-1", "method": "A made-up method sentence."}',
             file.path(data_root, "about", "phenocycler.json"))
  manifest <- list(
    schema_version = 1L, git_commit = strrep("0", 40), git_dirty = FALSE, expected_images = 1L,
    display = list(
      schema = "senior.display/1", dataset_id = "fixture-dataset", domain = "io60_default.yml",
      viewer = list(backend = "none", note = "Fixture: no images.", layers = list()),
      releases = list(phenocycler = list(
        release_id = "fixture-release-1", modality = "PhenoCycler", status = "provisional",
        status_note = "A fixture.", descriptor = "about/phenocycler.json",
        descriptor_sha256 = strrep("a", 64), counts = list(donors = 3L), layers = list()),
        # A second release with no table: its cards must not appear.
        xenium = list(
          release_id = "fixture-rna-1", modality = "Xenium", status = "provisional",
          status_note = "A fixture.", descriptor = "about/phenocycler.json",
          descriptor_sha256 = strrep("b", 64), counts = list(donors = 3L),
          layers = list(list(name = "tissue_masks", note = "A made-up layer."))),
        # Two evaluations: entries of their own, exploratory, each note a passage of its text.
        phenocycler_clusters = list(
          kind = "evaluation", release_id = "fixture-scan-clusters-1", modality = "PhenoCycler",
          status = "exploratory", status_note = "These are made-up clusterings, not cell types.",
          descriptor = "about/phenocycler.json", descriptor_sha256 = strrep("c", 64),
          counts = list(donors = 3L, scans = 4L), layers = list(),
          quoted_from = list(file = "README.md", sha256 = strrep("e", 64))),
        xenium_clusters = list(
          kind = "evaluation", release_id = "fixture-region-clusters-1", modality = "Xenium",
          status = "exploratory", status_note = "Numbering restarts within each made-up region.",
          descriptor = "about/phenocycler.json", descriptor_sha256 = strrep("d", 64),
          counts = list(donors = 3L, regions = 5L), layers = list(),
          quoted_from = list(file = "README.md", sha256 = strrep("f", 64)))),
      tables = entries,
      label_sets = list(pc_primary = list("Alpha", "Beta", "Exocrine", "Immune"),
                        pc_immune_class = list("Imm-T-cell", "Imm-B-cell", "Imm-plasma-cell"),
                        pc_detail = list("Alpha", "Beta", "Exocrine", "T-CD8", "Imm-macrophage"),
                        pc_macrophage_profile = list("Macrophage_Gal3+"),
                        pc_islet_region = list("core", "peri", "multiple peri-islet bands", "outside"),
                        pc_object_class = list("Islet", "EndocrineCluster", "EndocrineSingle"),
                        pc_umap_status = list("complete profile", "missing marker: excluded from UMAP"),
                        pc_cluster_compartment = list("pancreas_context", "pln", "dedicated_pln"),
                        xe_cluster_tissue = list("pancreas", "pancreatic_lymph_node"),
                        pc_islet_class = as.list(classes))))
  manifest <- mutate(manifest)
  jsonlite::write_json(manifest, file.path(data_root, "manifest.json"), auto_unbox = TRUE, pretty = TRUE)
  data_root
}

# Made-up cells for the fixture's three donors: each islet's core cells (as many as the islet
# table's n_core), eight cells of its peri-islet expansion, one cell per donor in the
# expansions of two islets, one endocrine cluster of three cells, two single endocrine cells,
# and cells outside every islet at distances up to 600 micrometres. Keys are made-up UUIDs.
.fixture_cells <- function(donors, islets) {
  rows <- list()
  add <- function(donor, n, region, islet = NA, memberships = 0L, distance = 0, object_class = NA,
                  object = NA, origin = c(0, 0)) {
    k <- length(rows)
    i <- seq_len(n)
    primary <- c("Exocrine", "Immune", "Alpha", "Beta")[1 + (i + k) %% 4]
    macrophage <- primary == "Immune" & (i + k) %% 3 == 0
    rows[[k + 1L]] <<- data.frame(
      donor = donor, x_um = origin[1] + 9 * (i %% 9), y_um = origin[2] + 7 * (i %/% 9),
      signed_dist_islet_um = distance + (i %% 5), primary = primary,
      detail = ifelse(primary != "Immune", primary, ifelse(macrophage, "Imm-macrophage", "T-CD8")),
      macrophage_profile = ifelse(macrophage, "Macrophage_Gal3+", NA), islet_region = region,
      islet_membership_count = memberships, islet_id = islet, endocrine_object_class = object_class,
      endocrine_object_id = object, stringsAsFactors = FALSE)
  }
  for (d in seq_len(nrow(donors))) {
    donor <- donors$donor[d]
    mine <- islets[islets$donor == donor, ]
    for (j in seq_len(nrow(mine))) {
      at <- c(400 * j, 300 * d)
      add(donor, mine$n_core[j], "core", mine$islet_id[j], 1L, -9, "Islet", mine$islet_id[j], at)
      add(donor, 8L, "peri", mine$islet_id[j], 1L, 4, origin = at + c(0, 80))
    }
    add(donor, 1L, "multiple peri-islet bands", NA, 2L, 12, origin = c(600, 300 * d + 90))
    add(donor, 3L, "outside", NA, 0L, 70, "EndocrineCluster", paste0("cluster-", donor), c(100, 300 * d))
    for (s in 1:2) add(donor, 1L, "outside", NA, 0L, 150, "EndocrineSingle", paste0("single-", donor, "-", s),
                       c(150 + 20 * s, 300 * d))
    for (far in c(25, 45, 70, 150, 300, 600)) add(donor, 30L, "outside", distance = far, origin = c(far * 3, 300 * d + 150))
  }
  cells <- do.call(rbind, rows)
  hex <- sprintf("%012x", seq_len(nrow(cells)))
  cells$object_id <- paste0("0f8fad5b-d9cb-469f-a165-", hex)
  cells[, c("object_id", setdiff(names(cells), "object_id"))]
}

.app_dir <- dirname(dirname(.find_source("app.R")))
.app_config_dir <- file.path(dirname(.find_source("app.R")), "config")

# Source the app's own R files (not app.R) into a fresh environment, after a fixture dataset
# has been booted. Returns the environment.
.source_app <- function(data_root) {
  ie_release_boot(data_root = data_root, config_dir = .app_config_dir, verify_hashes = TRUE)
  env <- new.env(parent = globalenv())
  files <- sort(list.files(dirname(.find_source("R/00_globals.R")), pattern = "[.]R$", full.names = TRUE))
  files <- files[!basename(files) %in% c("00_00_iecore.R", "00_audit.R")]
  old <- setwd(dirname(.find_source("app.R"))); on.exit(setwd(old), add = TRUE)
  for (file in files) sys.source(file, envir = env)
  env
}

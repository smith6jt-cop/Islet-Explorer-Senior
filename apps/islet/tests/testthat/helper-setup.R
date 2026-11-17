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
.fixture_dataset <- function(dir = tempfile("display-"), mutate = identity, tables = NULL) {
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
  frames <- list(pc_donors = donors, pc_donor_markers = donor_markers, pc_donor_composition = composition, pc_islets = islets,
                 pc_islet_composition = islet_composition, pc_trajectory_points = points,
                 pc_trajectory_nodes = nodes, pc_trajectory_edges = edges)
  if (!is.null(tables)) frames <- frames[tables]
  entries <- list()
  for (name in names(frames)) {
    path <- file.path(data_root, "tables", paste0(name, ".parquet"))
    DBI::dbWriteTable(con, name, frames[[name]], overwrite = TRUE)
    DBI::dbExecute(con, sprintf("COPY %s TO '%s' (FORMAT PARQUET)", name, path))
    entries[[name]] <- list(path = paste0("tables/", name, ".parquet"),
                            sha256 = unname(tools::sha256sum(path)), rows = nrow(frames[[name]]),
                            release = "phenocycler", unit = "row", columns = names(frames[[name]]))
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
          layers = list(list(name = "tissue_masks", note = "A made-up layer.")))),
      tables = entries,
      label_sets = list(pc_primary = list("Alpha", "Beta", "Exocrine", "Immune"),
                        pc_immune_class = list("Imm-T-cell", "Imm-B-cell", "Imm-plasma-cell"),
                        pc_islet_class = as.list(classes))))
  manifest <- mutate(manifest)
  jsonlite::write_json(manifest, file.path(data_root, "manifest.json"), auto_unbox = TRUE, pretty = TRUE)
  data_root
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

#!/usr/bin/env Rscript
# Write a tiny synthetic display dataset (docs/DISPLAY_DATASET.md) for the tests and the
# rehearsal harness:  Rscript make_stub_dataset.R <data folder> <config folder>
# Synthetic donors "A" and "B"; nothing here is tissue or a result.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
data <- args[1]; config <- args[2]
for (d in c(file.path(data, c("about", "tables", "images")), config)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
sha <- function(path) digest::digest(path, algo = "sha256", file = TRUE)

descriptor <- file.path(data, "about", "phenocycler.json")
writeLines('{"release_id": "stub-release", "note": "synthetic"}', descriptor)

con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
table <- file.path(data, "tables", "pc_donors.parquet")
DBI::dbExecute(con, paste0(
  "COPY (SELECT * FROM (VALUES ('A', 'ND', 10, 3, 3), ('B', 'T1D', 12, 3, 2)) ",
  "AS t(donor, disease, cells, markers, usable_markers)) TO ", DBI::dbQuoteString(con, table), " (FORMAT PARQUET)"))
DBI::dbDisconnect(con, shutdown = TRUE)

probe <- file.path(data, "images", "range-probe.ome.tiff")
writeBin(c(as.raw(c(0x49, 0x49, 0x2a, 0x00, 0x08, 0x00, 0x00, 0x00)), raw(248)), probe)  # header + zeros; not a full image

manifest <- list(
  schema_version = 1L, git_commit = strrep("0", 40), git_dirty = FALSE, expected_images = 1L,
  display = list(
    schema = "senior.display/1", dataset_id = "stub-dataset", domain = "stub_domain.yml",
    viewer = list(backend = "none", note = "No images in the stub.", layers = list()),
    releases = list(phenocycler = list(
      release_id = "stub-release", modality = "PhenoCycler", status = "provisional",
      status_note = "Synthetic.", descriptor = "about/phenocycler.json", descriptor_sha256 = sha(descriptor),
      counts = list(donors = 2L, cells = 22L, islets = 0L, fitted_islets = 0L, zero_immune_islets = 0L), layers = list())),
    tables = list(pc_donors = list(
      path = "tables/pc_donors.parquet", sha256 = sha(table), rows = 2L, release = "phenocycler", unit = "donor",
      columns = list("donor", "disease", "cells", "markers", "usable_markers"),
      source = "synthetic", source_sha256 = strrep("0", 64))),
    label_sets = list(pc_primary = list("Endocrine", "Immune"), pc_islet_class = list("Immune")),
    files = setNames(list(list(sha256 = sha(probe), role = "range-request test file, synthetic")), "images/range-probe.ome.tiff")))
writeLines(jsonlite::toJSON(manifest, auto_unbox = TRUE, pretty = TRUE), file.path(data, "manifest.json"))

writeLines(c(
  "labels:",
  "  - {name: Endocrine, sets: [pc_primary], display: Endocrine, color: '#1b9e77'}",
  "  - {name: Immune, sets: [pc_primary, pc_islet_class], display: Immune, color: '#d95f02'}"),
  file.path(config, "stub_domain.yml"))

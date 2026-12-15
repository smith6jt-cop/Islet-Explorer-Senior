# Start-up: the app reads one display dataset, stops on a missing piece, and in production
# reads only what the container passes.

skip_if_not_installed("duckdb")
skip_if_not_installed("jsonlite")

.restore_domain <- function() ie_set_domain(.islet_domain)
.app_r_files <- function() {
  c(list.files(dirname(.find_source("R/00_globals.R")), pattern = "[.]R$", full.names = TRUE),
    .find_source("app.R"),
    list.files(.iecore_dir, pattern = "[.]R$", full.names = TRUE))
}
.code_lines <- function(files) {
  unlist(lapply(files, function(file) {
    lines <- readLines(file, warn = FALSE)
    lines <- lines[!grepl("^\\s*#", lines)]
    if (length(lines)) paste0(basename(file), ": ", lines) else character(0)
  }))
}

test_that("a dataset boots, and the domain file it names is the one loaded", {
  on.exit(.restore_domain())
  release <- ie_release_boot(.fixture_dataset(), config_dir = .app_config_dir, verify_hashes = TRUE)
  expect_identical(release$dataset_id, "fixture-dataset")
  expect_true(ie_release_has(c("pc_donors", "pc_islets")))
  expect_false(ie_release_has("xe_sections"))
  expect_identical(nrow(ie_release_table("pc_donors")), 3L)
  expect_identical(ie_release_info("phenocycler")$status, "provisional")
  expect_match(domain_config_path(), "io60_default.yml", fixed = TRUE)
})

test_that("start-up stops on a missing piece instead of falling back", {
  on.exit(.restore_domain())
  expect_error(ie_release_boot("", config_dir = .app_config_dir), "ISLET_DATA_ROOT is not set")
  expect_error(ie_release_boot(tempfile("absent-"), config_dir = .app_config_dir), "data folder not found")
  empty <- tempfile("empty-"); dir.create(empty)
  expect_error(ie_release_boot(empty, config_dir = .app_config_dir), "manifest.json not found")
  root <- .fixture_dataset()
  unlink(file.path(root, "tables", "pc_islets.parquet"))
  expect_error(ie_release_boot(root, config_dir = .app_config_dir), "pc_islets.*is missing")
})

test_that("a manifest cannot name the legacy domain, another folder, or an unknown status", {
  on.exit(.restore_domain())
  legacy <- .fixture_dataset(mutate = function(m) { m$display$domain <- "islet_default.yml"; m })
  expect_error(ie_release_boot(legacy, config_dir = .app_config_dir), "declares no release labels")
  outside <- .fixture_dataset(mutate = function(m) { m$display$domain <- "../config/io60_default.yml"; m })
  expect_error(ie_release_boot(outside, config_dir = .app_config_dir), "plain file name")
  escape <- .fixture_dataset(mutate = function(m) { m$display$tables$pc_donors$path <- "../x.parquet"; m })
  expect_error(ie_release_boot(escape, config_dir = .app_config_dir), "unsafe path")
  status <- .fixture_dataset(mutate = function(m) { m$display$releases$phenocycler$status <- "verified"; m })
  expect_error(ie_release_boot(status, config_dir = .app_config_dir), "unknown status")
})

test_that("an undeclared label and a changed table both stop start-up", {
  on.exit(.restore_domain())
  undeclared <- .fixture_dataset(mutate = function(m) {
    m$display$label_sets$pc_primary <- c(m$display$label_sets$pc_primary, list("Acinar")); m })
  expect_error(ie_release_boot(undeclared, config_dir = .app_config_dir), "not declared in the domain file: Acinar")
  wrong_set <- .fixture_dataset(mutate = function(m) {
    m$display$label_sets$pc_primary <- c(m$display$label_sets$pc_primary, list("T cells")); m })
  expect_error(ie_release_boot(wrong_set, config_dir = .app_config_dir), "pc_primary")
  changed <- .fixture_dataset(mutate = function(m) { m$display$tables$pc_donors$sha256 <- strrep("b", 64); m })
  expect_error(ie_release_boot(changed, config_dir = .app_config_dir, verify_hashes = TRUE), "does not match the hash")
})

test_that("every release label is declared once, with a colour and a set", {
  domain <- ie_load_domain(file.path(.app_config_dir, "io60_default.yml"))
  labels <- domain_label_table(domain)
  expect_gt(nrow(labels), 0L)
  expect_false(anyDuplicated(labels$name) > 0L)
  expect_true(all(lengths(labels$sets) > 0L))
  expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", labels$color)))
  expect_false("Acinar" %in% labels$name)
  expect_false("Ductal" %in% labels$name)
  expect_identical(as.character(domain_status_level(c("AAb+", "ND", "T1D", "?"), domain)),
                   c("Aab+", "ND", "T1D", NA))
})

test_that("the DuckDB connection carries the limits set in code", {
  on.exit(ie_duckdb_disconnect())
  ie_duckdb_disconnect()
  con <- ie_duckdb_connect()
  settings <- DBI::dbGetQuery(con, paste(
    "SELECT current_setting('threads') AS threads, current_setting('memory_limit') AS memory,",
    "current_setting('max_temp_directory_size') AS spill"))
  expect_identical(as.integer(settings$threads), 2L)
  expect_match(settings$memory, "MiB$")
  expect_lte(as.numeric(sub(" MiB$", "", settings$memory)), 1024)
  expect_match(settings$spill, "^2[.]0 GiB$")
  expect_identical(ie_duckdb_connect(), con)
})

test_that("production reads only the variables the container passes", {
  old <- Sys.getenv(c("ISLET_RUNTIME_MODE", "ISLET_LAYERS_DIR", "ISLET_DATA_ROOT"), unset = NA)
  on.exit(for (name in names(old)) if (is.na(old[[name]])) Sys.unsetenv(name) else
    do.call(Sys.setenv, stats::setNames(list(old[[name]]), name)))
  Sys.setenv(ISLET_RUNTIME_MODE = "production", ISLET_LAYERS_DIR = "/somewhere/else",
             ISLET_DATA_ROOT = "/srv/data")
  expect_identical(ie_env("ISLET_LAYERS_DIR", "fallback"), "fallback")
  expect_identical(ie_env("ISLET_DATA_ROOT"), "/srv/data")
  Sys.setenv(ISLET_RUNTIME_MODE = "development")
  expect_identical(ie_env("ISLET_LAYERS_DIR", "fallback"), "/somewhere/else")
  # No file the app sources reads the environment except through ie_env().
  direct <- grep("Sys[.]getenv|Sys[.]setenv", .code_lines(.app_r_files()), value = TRUE)
  direct <- direct[!grepl("^ie_release[.]R: [.]ie_getenv <- function", direct)]
  expect_identical(direct, character(0))
})

test_that("app code calls no package the container image lacks", {
  lines <- .code_lines(.app_r_files())
  absent <- c("arrow", "readr", "rdeck", "mirai", "edgeR", "vitessceR", "Lamian", "readxl", "reticulate")
  pattern <- paste0("\\b(", paste(absent, collapse = "|"), ")::|library\\((", paste(absent, collapse = "|"),
                    ")\\)|requireNamespace\\(\"(", paste(absent, collapse = "|"), ")\"")
  expect_identical(grep(pattern, lines, value = TRUE), character(0))
})

test_that("app code names no release, donor or cohort size", {
  files <- c(.app_r_files(), file.path(.app_config_dir, "io60_default.yml"))
  lines <- .code_lines(files)
  expect_identical(grep("io60-|candidate-[0-9]|-no-epcam", lines, value = TRUE), character(0))
  expect_identical(grep("[0-9]+ (donors|islets|cells)\\b", lines, value = TRUE), character(0))
  # A quoted number of three or four digits is how a donor id would be written.
  expect_identical(grep("[\"'][0-9]{3,4}[\"']", lines, value = TRUE), character(0))
})

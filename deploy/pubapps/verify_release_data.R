#!/usr/bin/env Rscript
# Senior's release checker for a display dataset (docs/DISPLAY_DATASET.md).
#
# The CODEX release tools run it, in the container image, in place of CODEX's data checker:
#   Rscript /srv/islet-explorer/scripts/verify_release_data.R --root /srv/islet-explorer/data --mode core
# with the app bundle mounted at /srv/islet-explorer/app. It can be run by hand too:
#   Rscript verify_release_data.R --root <data folder> [--mode core|full] [--domain-dir <folder>]
#
# It checks: the envelope the tools read; every table's sha256, row count and columns;
# every descriptor and declared file; that every path is relative and inside the data
# folder; that every label in display.label_sets is declared for that set in the domain
# file named by display.domain; and that nothing unlisted is in the folder.
# `core` does not hash files under images/ (the tools' own release manifest covers them,
# and tiles are many); `full` hashes them as well.
# One line per failure on standard error; exit status 1 if there is any.
# Needs only jsonlite, yaml, digest, DBI and duckdb (no arrow, no readr).

args <- commandArgs(trailingOnly = TRUE)
option <- function(name, default = NULL) {
  at <- which(args == name)
  if (!length(at)) return(default)
  if (at[1] == length(args)) stop("missing value for ", name, call. = FALSE)
  args[at[1] + 1L]
}
root <- option("--root")
mode <- option("--mode", "core")
domain_dir <- option("--domain-dir", Sys.getenv("ISLET_DOMAIN_DIR", "/srv/islet-explorer/app/shiny_app/config"))
if (is.null(root) || !mode %in% c("core", "full")) {
  cat("Usage: verify_release_data.R --root DIR [--mode core|full] [--domain-dir DIR]\n", file = stderr())
  quit(status = 64L)
}

failures <- character()
fail <- function(...) failures[[length(failures) + 1L]] <<- paste0(...)
finish <- function() {
  if (length(failures)) {
    cat(paste0("FAIL: ", failures, "\n"), sep = "", file = stderr())
    cat(sprintf("Release data check failed: %d problem(s) in %s\n", length(failures), root), file = stderr())
    quit(status = 1L)
  }
}
`%||%` <- function(a, b) if (is.null(a)) b else a
is_string <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
is_hash <- function(x) is_string(x) && grepl("^[0-9a-f]{64}$", x)
sha256 <- function(path) digest::digest(path, algo = "sha256", file = TRUE)

if (!dir.exists(root)) { fail("data folder not found: ", root); finish() }
root <- normalizePath(root, mustWork = TRUE)

# A path from the manifest: relative, no "..", inside the folder, a regular file, no link.
safe_file <- function(relative, what) {
  if (!is_string(relative)) { fail(what, ": path missing"); return(NULL) }
  parts <- strsplit(relative, "/", fixed = TRUE)[[1]]
  if (startsWith(relative, "/") || grepl("\\\\", relative) || grepl("^[A-Za-z]:", relative) ||
      any(parts %in% c("", ".", ".."))) {
    fail(what, ": path is not a plain relative path: ", relative); return(NULL)
  }
  full <- file.path(root, relative)
  walk <- root
  for (part in parts) {
    walk <- file.path(walk, part)
    if (nzchar(Sys.readlink(walk))) { fail(what, ": path passes through a link: ", relative); return(NULL) }
  }
  if (!file.exists(full) || dir.exists(full)) { fail(what, ": file missing: ", relative); return(NULL) }
  if (!startsWith(normalizePath(full), paste0(root, "/"))) { fail(what, ": path leaves the data folder: ", relative); return(NULL) }
  full
}
check_hash <- function(relative, expected, what) {
  full <- safe_file(relative, what)
  if (is.null(full)) return(invisible(NULL))
  if (!is_hash(expected)) { fail(what, ": sha256 missing or malformed for ", relative); return(invisible(full)) }
  actual <- sha256(full)
  if (!identical(actual, expected)) fail(what, ": sha256 differs for ", relative, " (manifest ", expected, ", file ", actual, ")")
  invisible(full)
}

manifest_path <- file.path(root, "manifest.json")
if (!file.exists(manifest_path) || nzchar(Sys.readlink(manifest_path))) { fail("manifest.json missing or a link"); finish() }
manifest <- tryCatch(jsonlite::fromJSON(manifest_path, simplifyVector = FALSE),
                     error = function(e) { fail("manifest.json is not valid JSON: ", conditionMessage(e)); NULL })
finish()

# ---- the envelope the CODEX tools read ---------------------------------------------------
if (!identical(as.character(manifest$schema_version), "1")) fail("envelope: schema_version must be 1")
wanted_schema <- Sys.getenv("ISLET_DATA_SCHEMA", "")
if (nzchar(wanted_schema) && !identical(wanted_schema, as.character(manifest$schema_version))) {
  fail("envelope: ISLET_DATA_SCHEMA=", wanted_schema, " but the manifest says ", as.character(manifest$schema_version))
}
if (!is_string(manifest$git_commit) || !grepl("^[0-9a-f]{40}$", manifest$git_commit)) fail("envelope: git_commit must be 40 hex characters")
if (!identical(manifest$git_dirty, FALSE)) fail("envelope: git_dirty must be false")
expected_images <- manifest$expected_images
if (!is.numeric(expected_images) || length(expected_images) != 1L || expected_images < 1 || expected_images != floor(expected_images)) {
  fail("envelope: expected_images must be a positive whole number")
}

display <- manifest$display
if (!is.list(display)) { fail("display: section missing"); finish() }
if (!identical(display$schema, "senior.display/1")) fail("display: schema must be senior.display/1")
if (!is_string(display$dataset_id)) fail("display: dataset_id missing")

listed <- "manifest.json"

# ---- releases and their descriptors ------------------------------------------------------
releases <- display$releases %||% list()
if (!length(releases)) fail("display: no release listed")
for (key in names(releases)) {
  release <- releases[[key]]
  what <- paste0("release ", key)
  if (!is_string(release$release_id)) fail(what, ": release_id missing")
  if (!isTRUE(release$status %in% c("provisional", "candidate", "accepted"))) fail(what, ": status must be provisional, candidate or accepted")
  check_hash(release$descriptor, release$descriptor_sha256, what)
  if (is_string(release$descriptor)) listed <- c(listed, release$descriptor)
}

# ---- tables: hash, row count, columns ----------------------------------------------------
tables <- display$tables %||% list()
if (!length(tables)) fail("display: no table listed")
con <- NULL
connect <- function() {
  if (is.null(con)) {
    con <<- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
    spill <- file.path(tempdir(), "verify-release-duckdb")
    dir.create(spill, showWarnings = FALSE)
    # SET statements: limits passed as dbConnect(config=) are not applied by duckdb 1.5.2.
    DBI::dbExecute(con, "SET threads = 2")
    DBI::dbExecute(con, "SET memory_limit = '1GB'")
    DBI::dbExecute(con, paste0("SET temp_directory = ", DBI::dbQuoteString(con, spill)))
  }
  con
}
for (name in names(tables)) {
  table <- tables[[name]]
  what <- paste0("table ", name)
  if (is_string(table$path)) listed <- c(listed, table$path)
  if (!isTRUE(table$release %in% names(releases))) fail(what, ": names a release that is not listed")
  full <- check_hash(table$path, table$sha256, what)
  if (is.null(full)) next
  quoted <- DBI::dbQuoteString(connect(), full)
  rows <- tryCatch(DBI::dbGetQuery(connect(), paste0("SELECT count(*) AS n FROM read_parquet(", quoted, ")"))$n,
                   error = function(e) { fail(what, ": cannot be read as Parquet: ", conditionMessage(e)); NA })
  if (is.na(rows)) next
  if (!is.numeric(table$rows) || length(table$rows) != 1L || as.numeric(rows) != table$rows) {
    fail(what, ": row count differs (manifest ", format(table$rows %||% NA, scientific = FALSE), ", file ", format(as.numeric(rows), scientific = FALSE), ")")
  }
  columns <- DBI::dbGetQuery(connect(), paste0("DESCRIBE SELECT * FROM read_parquet(", quoted, ")"))$column_name
  declared <- unlist(table$columns %||% list())
  if (!identical(as.character(columns), as.character(declared))) {
    fail(what, ": columns differ (manifest: ", paste(declared, collapse = ","), "; file: ", paste(columns, collapse = ","), ")")
  }
}
if (!is.null(con)) DBI::dbDisconnect(con, shutdown = TRUE)

# ---- other declared files (the probe image, later the tiles) -----------------------------
files <- display$files %||% list()
for (relative in names(files)) {
  listed <- c(listed, relative)
  what <- paste0("file ", relative)
  if (mode == "core" && startsWith(relative, "images/")) {
    full <- safe_file(relative, what)
    if (!is_hash(files[[relative]]$sha256)) fail(what, ": sha256 missing or malformed")
  } else {
    check_hash(relative, files[[relative]]$sha256, what)
  }
}

# ---- nothing unlisted; the image count the tools were told -------------------------------
present <- list.files(root, recursive = TRUE, all.files = TRUE, include.dirs = FALSE, no.. = TRUE)
for (extra in setdiff(present, listed)) fail("unlisted file in the data folder: ", extra)
directories <- list.dirs(root, recursive = TRUE, full.names = TRUE)
for (directory in directories[nzchar(Sys.readlink(directories))]) fail("folder is a link: ", sub(paste0(root, "/"), "", directory, fixed = TRUE))
images <- sum(grepl("[.]ome[.]tiff?$", present, ignore.case = TRUE))
if (is.numeric(expected_images) && length(expected_images) == 1L && images != expected_images) {
  fail("envelope: expected_images is ", expected_images, " but the folder holds ", images, " OME-TIFF file(s)")
}

# ---- every label declared for its set in the domain file ---------------------------------
domain_name <- display$domain
if (!is_string(domain_name) || basename(domain_name) != domain_name || !grepl("^[A-Za-z0-9._-]+[.]ya?ml$", domain_name)) {
  fail("display: domain must be a bare YAML file name")
} else {
  domain_path <- file.path(domain_dir, domain_name)
  if (!file.exists(domain_path)) {
    fail("domain file not found: ", domain_path, " (pass --domain-dir)")
  } else {
    domain <- tryCatch(yaml::read_yaml(domain_path), error = function(e) { fail("domain file unreadable: ", conditionMessage(e)); NULL })
    declared <- list()  # set -> label names
    seen <- character()
    for (entry in domain$labels %||% list()) {
      if (!is_string(entry$name)) { fail("domain file: a label without a name"); next }
      if (entry$name %in% seen) fail("domain file: label declared more than once: ", entry$name)
      seen <- c(seen, entry$name)
      for (set in unlist(entry$sets %||% list())) declared[[set]] <- c(declared[[set]], entry$name)
    }
    if (!is.null(domain) && !length(seen)) fail("domain file: no labels declared under `labels:`")
    label_sets <- display$label_sets %||% list()
    if (!length(label_sets)) fail("display: label_sets missing")
    for (set in names(label_sets)) {
      for (label in setdiff(unlist(label_sets[[set]]), declared[[set]])) {
        fail("label not declared for set ", set, " in ", domain_name, ": ", label)
      }
    }
  }
}

finish()
cat(sprintf("Release data check passed (%s): dataset %s, %d table(s), %d release(s), %d image file(s), domain %s\n",
            mode, display$dataset_id, length(tables), length(releases), images, domain_name))

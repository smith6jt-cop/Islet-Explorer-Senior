# The display dataset: the one folder every card reads (contract: docs/DISPLAY_DATASET.md).
#
# Start-up stops rather than falling back. A missing manifest, a table that is not where the
# manifest says, a label the domain file does not declare: each is an error with one line
# saying which. Nothing here searches for a second place to read from.

# ---- the environment the container passes ----------------------------------

# The variables the container's worker hands to R (CODEX deploy/r-worker.py, ALLOWED). In
# production nothing else is read: a variable outside this list returns its default without
# the environment being consulted. apps/islet/tests/testthat/test-release-startup.R holds the
# app to it: no file under apps/islet/R or apps/R/ieCore/R may read the environment directly.
IE_ENV_ALLOWED <- c(
  "ISLET_RELEASE", "ISLET_RUNTIME_MODE", "ISLET_DATA_ROOT", "ISLET_DATA_SCHEMA",
  "LOCAL_IMAGE_ROOT", "RETICULATE_PYTHON", "PYTHONNOUSERSITE", "ISLET_ENABLE_AI",
  "SHOW_STATISTICS_TAB", "SHOW_INFLAMMATION_TAB", "DEBUG_CREDENTIALS", "VIEWER_DEBUG",
  "TMPDIR", "R_USER", "XDG_CACHE_HOME", "MPLCONFIGDIR", "NUMBA_CACHE_DIR",
  "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
  "ISLET_DUCKDB_THREADS", "ISLET_DUCKDB_MEMORY_LIMIT", "ISLET_DUCKDB_TEMP_DIR",
  "ISLET_VERIFY_RELEASE_HASHES"
)

.ie_getenv <- function(name, unset = "") base::Sys.getenv(name, unset = unset)

#' TRUE when the container says this is production.
ie_is_production <- function() {
  identical(tolower(trimws(.ie_getenv("ISLET_RUNTIME_MODE", "development"))), "production")
}

#' Read one environment variable. In production only the container's list is read.
ie_env <- function(name, default = "") {
  if (length(name) != 1L || is.na(name) || !nzchar(name)) {
    stop("ie_env(): name must be one non-empty string", call. = FALSE)
  }
  if (ie_is_production() && !(name %in% IE_ENV_ALLOWED)) return(default)
  .ie_getenv(name, unset = default)
}

ie_flag <- function(name, default = "0") {
  tolower(trimws(ie_env(name, default))) %in% c("1", "true", "yes", "on")
}

# ---- reading and checking the manifest -------------------------------------

.ie_release_state <- new.env(parent = emptyenv())

.ie_release_stop <- function(...) stop("Display dataset: ", ..., call. = FALSE)

.ie_safe_relative <- function(path) {
  is.character(path) && length(path) == 1L && !is.na(path) && nzchar(path) &&
    !startsWith(path, "/") && !grepl("\\\\", path) &&
    !any(strsplit(path, "/", fixed = TRUE)[[1]] %in% c("", ".", ".."))
}

.ie_sha256 <- function(path) {
  if (exists("sha256sum", envir = asNamespace("tools"), inherits = FALSE)) {
    return(unname(get("sha256sum", envir = asNamespace("tools"))(path)))
  }
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(path, algo = "sha256", file = TRUE))
  }
  .ie_release_stop("no SHA-256 implementation available to check ", basename(path))
}

IE_RELEASE_STATUSES <- c("provisional", "candidate", "accepted", "exploratory")
# An evaluation -- an analysis kept outside the typing releases -- is an entry of its own
# among the releases. It is exploratory, and nothing else is.
IE_EVALUATION_KIND <- "evaluation"
IE_EVALUATION_STATUS <- "exploratory"

#' Read `<data_root>/manifest.json` and check it against the contract.
#'
#' @param data_root the folder the container mounts as `$ISLET_DATA_ROOT`
#' @param verify_hashes re-hash every table against the manifest (slow on large tables)
#' @return the manifest's `display` block, with `root`, `git_commit` and resolved table paths
ie_release_read <- function(data_root, verify_hashes = FALSE) {
  if (length(data_root) != 1L || is.na(data_root) || !nzchar(data_root)) {
    .ie_release_stop("ISLET_DATA_ROOT is not set; the app reads one display dataset and has no other source")
  }
  if (!dir.exists(data_root)) .ie_release_stop("data folder not found: ", data_root)
  root <- normalizePath(data_root, mustWork = TRUE)
  manifest_path <- file.path(root, "manifest.json")
  if (!file.exists(manifest_path)) .ie_release_stop("manifest.json not found in ", root)
  manifest <- tryCatch(
    jsonlite::fromJSON(manifest_path, simplifyVector = FALSE),
    error = function(e) .ie_release_stop("manifest.json is not valid JSON")
  )
  display <- manifest$display
  if (!is.list(display) || !identical(display$schema, "senior.display/1")) {
    .ie_release_stop("manifest.json does not carry a senior.display/1 block")
  }
  for (field in c("dataset_id", "domain")) {
    value <- display[[field]]
    if (!is.character(value) || length(value) != 1L || !nzchar(value)) {
      .ie_release_stop("manifest field display.", field, " is missing")
    }
  }
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9._-]*[.]yml$", display$domain)) {
    .ie_release_stop("display.domain must be a plain file name ending in .yml")
  }
  releases <- display$releases
  if (!is.list(releases) || !length(releases) || is.null(names(releases))) {
    .ie_release_stop("manifest names no release")
  }
  for (key in names(releases)) {
    release <- releases[[key]]
    for (field in c("release_id", "modality", "status", "descriptor_sha256")) {
      if (!is.character(release[[field]]) || !nzchar(release[[field]])) {
        .ie_release_stop("release '", key, "' has no ", field)
      }
    }
    if (!(release$status %in% IE_RELEASE_STATUSES)) {
      .ie_release_stop("release '", key, "' has an unknown status: ", release$status)
    }
    kind <- release[["kind"]]
    if (!is.null(kind) && !identical(kind, IE_EVALUATION_KIND)) {
      .ie_release_stop("release '", key, "' has an unknown kind")
    }
    if (identical(kind, IE_EVALUATION_KIND) != identical(release$status, IE_EVALUATION_STATUS)) {
      .ie_release_stop("release '", key, "': ", IE_EVALUATION_STATUS,
                       " is the status of an evaluation, and its only one")
    }
  }
  tables <- display$tables
  if (!is.list(tables) || !length(tables) || is.null(names(tables))) {
    .ie_release_stop("manifest lists no table")
  }
  for (name in names(tables)) {
    entry <- tables[[name]]
    if (!.ie_safe_relative(entry$path)) .ie_release_stop("table '", name, "' has an unsafe path")
    if (is.null(entry$release) || !(entry$release %in% names(releases))) {
      .ie_release_stop("table '", name, "' names a release the manifest does not hold")
    }
    full <- file.path(root, entry$path)
    if (!file.exists(full)) .ie_release_stop("table '", name, "' is missing: ", entry$path)
    resolved <- normalizePath(full, mustWork = TRUE)
    if (!startsWith(resolved, paste0(root, .Platform$file.sep))) {
      .ie_release_stop("table '", name, "' resolves outside the data folder")
    }
    if (isTRUE(verify_hashes) && !identical(.ie_sha256(resolved), entry$sha256)) {
      .ie_release_stop("table '", name, "' does not match the hash in the manifest")
    }
    tables[[name]]$full_path <- resolved
  }
  display$tables <- tables
  display$partitions <- .ie_partitions_checked(tables)
  display$viewer <- .ie_viewer_checked(display$viewer, releases, root)
  display$root <- root
  display$git_commit <- manifest$git_commit
  display
}

#' The per-donor files of a per-cell table. A partition is an ordinary table entry that also
#' names the table it is a part of (`partition_of`) and the donor it holds (`partition`).
#' @return partitioned table -> donor -> the name of that donor's entry
.ie_partitions_checked <- function(tables) {
  one <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  partitions <- list()
  for (name in names(tables)) {
    # `[[`, not `$`: `$partition` would match `partition_of` when `partition` is absent.
    whole <- tables[[name]][["partition_of"]]
    donor <- tables[[name]][["partition"]]
    if (is.null(whole) && is.null(donor)) next
    if (!one(whole) || !one(donor)) {
      .ie_release_stop("table '", name, "' is a partition without its table or its donor")
    }
    if (whole %in% names(tables)) {
      .ie_release_stop("table '", whole, "' is both one table and a partitioned one")
    }
    if (!is.null(partitions[[whole]][[donor]])) {
      .ie_release_stop("table '", whole, "' has two files for one donor")
    }
    partitions[[whole]][[donor]] <- name
  }
  partitions
}

IE_VIEWER_BACKENDS <- c("none", "tissuumaps-static")
IE_VIEWER_STORE <- "^t-[0-9a-f]{16}$"
IE_VIEWER_TILES <- "^[0-9]{2,4}[.]dzi$"
IE_VIEWER_LAYER_NAME <- "^[A-Za-z0-9][A-Za-z0-9 _.+()\\[\\]/-]{0,79}$"
IE_VIEWER_COLOR <- "^[0-9]{1,3},[0-9]{1,3},[0-9]{1,3}$"

#' `display.viewer`, held to the contract. A dataset with no viewer block has none.
#'
#' With the static backend every image names a release of the manifest, a tile-set folder
#' with an opaque name that exists under `images/`, and layers whose names, tile files and
#' colours have the contract's shape. Anything else stops start-up: the layer list is handed
#' to the browser, so it is checked here once and never built from an unchecked string.
.ie_viewer_checked <- function(viewer, releases, root) {
  if (is.null(viewer)) return(list(backend = "none", note = NULL, layers = list(), images = list()))
  one <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  num <- function(x, low, high) is.numeric(x) && length(x) == 1L && !is.na(x) && x >= low && x <= high
  if (!is.list(viewer) || !one(viewer$backend) || !(viewer$backend %in% IE_VIEWER_BACKENDS)) {
    .ie_release_stop("display.viewer names an unknown backend")
  }
  images <- viewer$images %||% list()
  if (identical(viewer$backend, "none")) {
    if (length(images)) .ie_release_stop("display.viewer: backend none, yet images are listed")
    viewer$images <- list()
    return(viewer)
  }
  if (!length(images)) .ie_release_stop("display.viewer lists no image")
  donors <- character(0)
  for (image in images) {
    if (!is.list(image) || !one(image$donor)) .ie_release_stop("display.viewer: an image has no donor")
    what <- paste0("display.viewer image ", length(donors) + 1L)
    if (!one(image$release) || !(image$release %in% names(releases))) {
      .ie_release_stop(what, " names a release the manifest does not hold")
    }
    if (paste(image$release, image$donor) %in% donors) .ie_release_stop(what, " repeats a donor")
    donors <- c(donors, paste(image$release, image$donor))
    if (!one(image$store) || !grepl(IE_VIEWER_STORE, image$store)) {
      .ie_release_stop(what, " has no opaque tile-set name")
    }
    folder <- file.path(root, "images", image$store)
    if (!dir.exists(folder) || nzchar(Sys.readlink(folder))) {
      .ie_release_stop(what, ": its tile set is not in the image folder")
    }
    if (!num(image$width, 1, 1e7) || !num(image$height, 1, 1e7) || !num(image$pixel_size_um, 1e-3, 100)) {
      .ie_release_stop(what, " has no size or pixel size")
    }
    if (!one(image$composite) || !(image$composite %in% c("lighter", "source-over"))) {
      .ie_release_stop(what, " has an unknown composite")
    }
    layers <- image$layers
    if (!is.list(layers) || !length(layers)) .ie_release_stop(what, " lists no layer")
    names_seen <- character(0); tiles_seen <- character(0)
    for (layer in layers) {
      ok <- is.list(layer) && one(layer$name) && grepl(IE_VIEWER_LAYER_NAME, layer$name, perl = TRUE) &&
        one(layer$tiles) && grepl(IE_VIEWER_TILES, layer$tiles) &&
        one(layer$color) && grepl(IE_VIEWER_COLOR, layer$color) &&
        num(layer$opacity, 0, 1) && is.logical(layer$visible) && length(layer$visible) == 1L &&
        !is.na(layer$visible) && !(layer$name %in% names_seen) && !(layer$tiles %in% tiles_seen)
      if (!ok) .ie_release_stop(what, " has a layer that is not in the contract's shape")
      names_seen <- c(names_seen, layer$name); tiles_seen <- c(tiles_seen, layer$tiles)
    }
  }
  viewer
}

#' Every label the dataset carries must be declared, with its set, in the domain file.
#' @return character vector of problems; empty when all are declared
ie_release_undeclared_labels <- function(release, domain = NULL) {
  declared <- domain_label_table(domain)
  problems <- character(0)
  for (set in names(release$label_sets)) {
    labels <- unlist(release$label_sets[[set]], use.names = FALSE)
    in_set <- declared$name[vapply(declared$sets, function(s) set %in% s, logical(1))]
    missing <- setdiff(labels, in_set)
    if (length(missing)) {
      problems <- c(problems, sprintf("label set '%s': not declared in the domain file: %s",
                                      set, paste(missing, collapse = ", ")))
    }
  }
  problems
}

#' Make a release the one the app reads.
ie_release_set <- function(release) {
  .ie_release_state$release <- release
  .ie_release_state$cache <- new.env(parent = emptyenv())
  invisible(release)
}

#' The active display dataset.
ie_release <- function() {
  release <- .ie_release_state$release
  if (is.null(release)) .ie_release_stop("no dataset is loaded")
  release
}

ie_release_loaded <- function() !is.null(.ie_release_state$release)

#' TRUE when the dataset holds every one of `tables` (a per-cell table counts when it has a
#' file for at least one donor).
ie_release_has <- function(tables) {
  if (!ie_release_loaded()) return(FALSE)
  release <- ie_release()
  all(tables %in% c(names(release$tables), names(release$partitions)))
}

#' The donors a per-cell table has a file for.
ie_release_partitions <- function(name) {
  names(ie_release()$partitions[[name]]) %||% character(0)
}

#' One release's block of the manifest (`release_id`, `status`, `modality`, `counts`, ...).
ie_release_info <- function(key) {
  info <- ie_release()$releases[[key]]
  if (is.null(info)) .ie_release_stop("the dataset holds no release '", key, "'")
  info$key <- key
  info
}

#' TRUE when a release block is an evaluation's: an analysis kept outside the typing
#' releases, named on a card in place of a release.
ie_release_is_evaluation <- function(info) identical(info[["kind"]], IE_EVALUATION_KIND)

#' The manifest entry of one table.
ie_release_table_entry <- function(name) {
  entry <- ie_release()$tables[[name]]
  if (is.null(entry)) .ie_release_stop("the dataset holds no table '", name, "'")
  entry
}

#' Read one table of the dataset as a data frame.
#'
#' Whole small tables are kept in memory after the first read. `where` is a SQL condition with
#' `?` placeholders bound from `params`; a filtered read is never cached.
#'
#' A per-cell table is one file per donor and is read ONE donor at a time: `partition` names
#' the donor, and a read without it is refused, so no card can pull the cohort's cells. Such
#' a read is never cached. `select`, `group_by`, `order_by` and `limit` let the database
#' count or bin a donor's cells instead of handing every row to R; they are SQL written in
#' the card's code (never text from the browser), and their values go through `?`
#' placeholders in `select_params` and `params`.
ie_release_table <- function(name, columns = NULL, where = NULL, params = list(), partition = NULL,
                             select = NULL, select_params = list(), group_by = NULL,
                             order_by = NULL, limit = NULL) {
  parts <- ie_release()$partitions[[name]]
  if (!is.null(parts)) {
    if (!is.character(partition) || length(partition) != 1L || is.na(partition) ||
        is.null(parts[[partition]])) {
      .ie_release_stop("table '", name, "' is read one donor at a time; no file for the donor asked")
    }
    entry <- ie_release_table_entry(parts[[partition]])
  } else {
    if (!is.null(partition)) .ie_release_stop("table '", name, "' is not a per-donor table")
    entry <- ie_release_table_entry(name)
  }
  cacheable <- is.null(parts) && is.null(columns) && is.null(where) && is.null(select) &&
    is.null(group_by) && is.null(order_by) && is.null(limit)
  cache <- .ie_release_state$cache
  if (cacheable && !is.null(cache[[name]])) return(cache[[name]])
  frame <- ie_read_parquet(entry$full_path, columns = columns, where = where, params = params,
                           select = select, select_params = select_params, group_by = group_by,
                           order_by = order_by, limit = limit)
  if (cacheable) assign(name, frame, envir = cache)
  frame
}

#' The release's own descriptor (the file under `about/`), parsed. NULL when it is not shipped.
ie_release_descriptor <- function(key) {
  info <- ie_release_info(key)
  if (!.ie_safe_relative(info$descriptor %||% "")) return(NULL)
  path <- file.path(ie_release()$root, info$descriptor)
  if (!file.exists(path)) return(NULL)
  tryCatch(jsonlite::fromJSON(path, simplifyVector = FALSE), error = function(e) NULL)
}

#' Load the dataset at start-up: read the manifest, load the domain file it names from
#' `config_dir`, and refuse an undeclared label. Stops on any missing piece.
ie_release_boot <- function(data_root = ie_env("ISLET_DATA_ROOT"), config_dir = "config",
                            verify_hashes = ie_flag("ISLET_VERIFY_RELEASE_HASHES")) {
  release <- ie_release_read(data_root, verify_hashes = verify_hashes)
  domain_path <- file.path(config_dir, release$domain)
  if (!file.exists(domain_path)) {
    .ie_release_stop("the manifest names domain file '", release$domain,
                     "', which this app does not ship")
  }
  domain <- ie_load_domain(domain_path)
  # A domain file written for another dataset declares no release labels. It is refused
  # here, so the legacy CODEX domain cannot be loaded by naming it in a manifest.
  if (!length(domain$labels)) {
    .ie_release_stop("domain file '", release$domain, "' declares no release labels; it is not a display-dataset domain")
  }
  ie_set_domain(domain)
  problems <- ie_release_undeclared_labels(release, domain)
  if (length(problems)) .ie_release_stop(paste(problems, collapse = "; "))
  ie_release_set(release)
  invisible(release)
}

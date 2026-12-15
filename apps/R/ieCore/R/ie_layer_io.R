# Reading layer artifacts -- the small, pre-aggregated parquet a builder writes under
# `$ISLET_LAYERS_DIR`, so a card never scans the big source trees at render time.
#
# The layer tree is NOT empty any more. Measured on this workstation 2026-09-18,
# `/data/islet_layers` holds availability, compartments, distance_profiles, grid_composition,
# islet_summary, pln, restain, sections and trajectory (see docs/ISLET_LAYERS_SPEC.md for what
# each contains). The earlier note here said nothing under `$ISLET_LAYERS_DIR` existed yet;
# that was true when it was written and is not now, and a card written against it would have
# treated every present layer as impossible.
#
# What has NOT changed is the rule: a layer may still be absent on any other machine, for any
# donor, so the repo rule for a missing measurement applies -- a card that cannot find its
# artifact renders a NAMED NOTE, never a blank panel. This file is the one place that turns
# "directory absent" into that note, so no card re-derives the absence logic itself.

#' The root builders write layer artifacts under
#'
#' `$ISLET_LAYERS_DIR`, defaulting to `/data/islet_layers`. There is deliberately no other
#' default and no search path: a layer root is configuration, not something to discover by
#' walking the filesystem.
#' @export
ie_layers_dir <- function() {
  d <- ie_env("ISLET_LAYERS_DIR", "/data/islet_layers")
  if (is.na(d) || !nzchar(d)) d <- "/data/islet_layers"
  d
}

#' Path to one named layer directory under [ie_layers_dir()]
#' @export
ie_layer_path <- function(layer) {
  if (length(layer) != 1L || is.na(layer) || !nzchar(layer)) {
    stop("ie_layer_path(): layer must be one non-empty string", call. = FALSE)
  }
  file.path(ie_layers_dir(), layer)
}

#' Availability state for a layer directory
#'
#' `measured` only when the directory exists AND holds at least one file. An existing-but-empty
#' directory is not a measurement -- it is what `mkdir -p` leaves behind before a builder has
#' written anything -- so it reports the same `unavailable` state as a directory that was never
#' created, with a reason that says which.
#' @export
ie_layer_state <- function(layer) {
  path <- ie_layer_path(layer)
  if (!dir.exists(path)) {
    return(ie_avail("unavailable",
                     reason = paste0("layer directory not found: ", path),
                     source = path))
  }
  files <- list.files(path, recursive = TRUE, all.files = FALSE, no.. = TRUE)
  if (length(files) == 0L) {
    return(ie_avail("unavailable",
                     reason = paste0("layer directory is empty: ", path),
                     source = path))
  }
  ie_avail("measured", n = length(files), source = path)
}

#' Guard a card on a layer directory existing and holding files
#'
#' Returns `NULL` when the layer is present, otherwise a named [ie_guard_note] built by
#' [ie_require_measured()] -- never `NULL` for a missing layer. `guard` and `builder` are
#' passed straight through so the note names both the check that failed and the command that
#' would fix it.
#' @export
ie_require_layer <- function(layer, guard, builder = NULL) {
  state <- ie_layer_state(layer)
  ie_require_measured(state, guard = guard, artifact = ie_layer_path(layer), builder = builder)
}

# ---- one bounded DuckDB connection, one reader ------------------------------

# The limits are set here, in code, and nowhere else. A DuckDB connection opened without them
# takes every core and most of the machine's memory; the container's memory cap would then be
# the first thing to notice. apps/islet/tests/testthat/test-release-startup.R reads them back
# from a live connection.
IE_DUCKDB_LIMITS <- list(threads = 2L, memory_limit = "1GB", max_temp_directory_size = "2GiB")

.ie_duckdb_state <- new.env(parent = emptyenv())

#' The app's one DuckDB connection: in-memory, bounded, opened on first use.
#' @export
ie_duckdb_connect <- function() {
  if (!requireNamespace("DBI", quietly = TRUE) || !requireNamespace("duckdb", quietly = TRUE)) {
    stop("ie_duckdb_connect(): install the DBI and duckdb packages to read display-dataset tables",
         call. = FALSE)
  }
  con <- .ie_duckdb_state$con
  if (!is.null(con) && DBI::dbIsValid(con)) return(con)
  spill <- file.path(tempdir(), "duckdb-spill")
  dir.create(spill, recursive = TRUE, showWarnings = FALSE)
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  DBI::dbExecute(con, sprintf("SET threads = %d", IE_DUCKDB_LIMITS$threads))
  DBI::dbExecute(con, sprintf("SET memory_limit = '%s'", IE_DUCKDB_LIMITS$memory_limit))
  DBI::dbExecute(con, sprintf("SET temp_directory = '%s'", gsub("'", "''", spill, fixed = TRUE)))
  DBI::dbExecute(con, sprintf("SET max_temp_directory_size = '%s'",
                              IE_DUCKDB_LIMITS$max_temp_directory_size))
  # Nothing is fetched from outside and no extension is installed at run time.
  DBI::dbExecute(con, "SET autoinstall_known_extensions = false")
  DBI::dbExecute(con, "SET autoload_known_extensions = false")
  .ie_duckdb_state$con <- con
  con
}

#' Close the connection (tests; the end of the R process).
#' @export
ie_duckdb_disconnect <- function() {
  con <- .ie_duckdb_state$con
  if (!is.null(con)) try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE)
  .ie_duckdb_state$con <- NULL
  invisible(NULL)
}

.ie_sql_ident <- function(x) paste0('"', gsub('"', '""', x, fixed = TRUE), '"')

#' Read a Parquet file as a data frame through the bounded connection.
#'
#' The app's only table reader. `columns` are quoted as identifiers; `where` is a SQL condition
#' whose values come only through `?` placeholders in `params`.
#'
#' `select` (in place of `columns`), `group_by` and `order_by` are SQL written in the calling
#' code -- never text from the browser -- so a large table can be counted or binned in the
#' database and only the result handed to R. Values in `select` go through `?` placeholders
#' bound from `select_params`; `limit` is a whole number.
#' @export
ie_read_parquet <- function(path, columns = NULL, where = NULL, params = list(), select = NULL,
                            select_params = list(), group_by = NULL, order_by = NULL, limit = NULL) {
  if (length(path) != 1L || is.na(path) || !file.exists(path)) {
    stop("ie_read_parquet(): file not found: ", paste(path, collapse = ""), call. = FALSE)
  }
  if (!is.null(select) && !is.null(columns)) {
    stop("ie_read_parquet(): give columns or select, not both", call. = FALSE)
  }
  if (is.null(select)) {
    select <- if (is.null(columns)) "*" else paste(.ie_sql_ident(columns), collapse = ", ")
    select_params <- list()
  }
  sql <- sprintf("SELECT %s FROM read_parquet(?)", select)
  if (!is.null(where)) sql <- paste(sql, "WHERE", where)
  if (!is.null(group_by)) sql <- paste(sql, "GROUP BY", group_by)
  if (!is.null(order_by)) sql <- paste(sql, "ORDER BY", order_by)
  if (!is.null(limit)) {
    if (!is.numeric(limit) || length(limit) != 1L || !is.finite(limit) || limit < 0) {
      stop("ie_read_parquet(): limit must be one whole number", call. = FALSE)
    }
    sql <- paste(sql, "LIMIT", format(floor(limit), scientific = FALSE))
  }
  # Placeholders are bound in the order they appear: the select list, the file, the condition.
  frame <- DBI::dbGetQuery(ie_duckdb_connect(), sql,
                           params = c(select_params, list(normalizePath(path, mustWork = TRUE)), params))
  as.data.frame(frame, stringsAsFactors = FALSE)
}

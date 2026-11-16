#!/usr/bin/env Rscript
# Prove, inside the container image, that every package call of an app bundle resolves.
#
#   Rscript check-packages.R <app folder> [<allow file>]
# run in the image with the bundle mounted read-only (check-packages.sh does that).
#
# Every R file under the app folder is parsed (tests/ folders are left out: the image has no
# testthat by design). Each `pkg::fn`, `pkg:::fn`, and each library(), require(),
# requireNamespace() or loadNamespace() with a literal name must resolve in the image's own
# library. A call of a feature that is switched off in production may be listed in the allow
# file, one per line:  `pkg  reason`  or  `pkg::fn  reason`  (a reason is required).
# Exit status 1 when anything is unresolved and not allowed, or a file does not parse.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) { cat("Usage: check-packages.R APP_DIR [ALLOW_FILE]\n", file = stderr()); quit(status = 64L) }
root <- normalizePath(args[1], mustWork = TRUE)

allow <- character()
if (length(args) > 1L) {
  lines <- trimws(readLines(args[2], warn = FALSE))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  parts <- regmatches(lines, regexec("^(\\S+)\\s+(.+)$", lines))
  if (any(lengths(parts) != 3L)) stop("allow file: every line needs a name and a reason", call. = FALSE)
  allow <- setNames(vapply(parts, `[`, "", 3L), vapply(parts, `[`, "", 2L))
}

files <- list.files(root, pattern = "[.][Rr]$", recursive = TRUE, full.names = TRUE)
files <- files[!grepl("(^|/)tests/", sub(paste0(root, "/"), "", files, fixed = TRUE))]
uses <- list(); problems <- character()
for (file in files) {
  short <- sub(paste0(root, "/"), "", file, fixed = TRUE)
  parsed <- tryCatch(parse(file, keep.source = TRUE), error = function(e) e)
  if (inherits(parsed, "error")) { problems <- c(problems, sprintf("%s: does not parse: %s", short, conditionMessage(parsed))); next }
  tokens <- utils::getParseData(parsed)
  if (is.null(tokens)) next
  tokens <- tokens[tokens$terminal, ]
  n <- nrow(tokens)
  for (i in which(tokens$token %in% c("NS_GET", "NS_GET_INT"))) {
    if (i < 2L || i >= n) next
    uses[[length(uses) + 1L]] <- data.frame(file = short, line = tokens$line1[i], pkg = tokens$text[i - 1L],
      fn = gsub("^`|`$", "", tokens$text[i + 1L]), internal = tokens$token[i] == "NS_GET_INT")
  }
  loaders <- which(tokens$token == "SYMBOL_FUNCTION_CALL" & tokens$text %in% c("library", "require", "requireNamespace", "loadNamespace"))
  for (i in loaders) {
    if (i + 2L > n || tokens$token[i + 1L] != "'('") next
    arg <- tokens[i + 2L, ]
    name <- if (arg$token == "STR_CONST") gsub("^[\"']|[\"']$", "", arg$text)
            else if (arg$token == "SYMBOL" && tokens$text[i] %in% c("library", "require")) arg$text else NA
    if (!is.na(name)) uses[[length(uses) + 1L]] <- data.frame(file = short, line = arg$line1, pkg = name, fn = NA, internal = FALSE)
  }
}
uses <- if (length(uses)) do.call(rbind, uses) else data.frame(file = character(), line = integer(), pkg = character(), fn = character(), internal = logical())

installed <- function(pkg) nzchar(system.file(package = pkg))
exports <- new.env()
resolves <- function(pkg, fn, internal) {
  if (!installed(pkg)) return(FALSE)
  if (is.na(fn)) return(TRUE)
  ns <- tryCatch(asNamespace(pkg), error = function(e) NULL)
  if (is.null(ns)) return(FALSE)
  if (internal) return(exists(fn, envir = ns, inherits = FALSE))
  if (is.null(exports[[pkg]])) exports[[pkg]] <- c(getNamespaceExports(ns), tryCatch(utils::data(package = pkg)$results[, "Item"], error = function(e) character()))
  fn %in% exports[[pkg]] || (pkg == "base" && exists(fn, envir = baseenv(), inherits = FALSE))
}

unresolved <- character(); allowed <- character(); used_allow <- character()
keys <- unique(uses[, c("pkg", "fn", "internal")])
for (k in seq_len(nrow(keys))) {
  pkg <- keys$pkg[k]; fn <- keys$fn[k]
  if (resolves(pkg, fn, keys$internal[k])) next
  label <- if (is.na(fn)) pkg else paste0(pkg, if (keys$internal[k]) ":::" else "::", fn)
  where <- uses[uses$pkg == pkg & (is.na(uses$fn) & is.na(fn) | (!is.na(uses$fn) & !is.na(fn) & uses$fn == fn)), ]
  place <- paste(unique(paste0(where$file, ":", where$line)), collapse = " ")
  reason <- if (label %in% names(allow)) label else if (pkg %in% names(allow)) pkg else NA
  why <- if (installed(pkg)) "not in the package" else "package not installed"
  if (is.na(reason)) unresolved <- c(unresolved, sprintf("UNRESOLVED %s (%s) at %s", label, why, place))
  else { allowed <- c(allowed, sprintf("allowed    %s (%s): %s", label, why, allow[[reason]])); used_allow <- c(used_allow, reason) }
}
cat(sprintf("%d R file(s), %d distinct package call(s), %d package(s) named.\n", length(files), nrow(keys), length(unique(uses$pkg))))
if (length(allowed)) cat(sort(allowed), sep = "\n")
for (stale in setdiff(names(allow), used_allow)) cat("note: allow entry not needed:", stale, "\n")
if (length(problems)) cat(paste0("PROBLEM ", problems), sep = "\n")
if (length(unresolved)) cat(sort(unresolved), sep = "\n")
if (length(problems) || length(unresolved)) {
  cat(sprintf("Package check FAILED: %d unresolved, %d file(s) not parsed.\n", length(unresolved), length(problems)))
  quit(status = 1L)
}
cat("Package check passed: every call resolves in this image or is allowed with a reason.\n")

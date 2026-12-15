# Start-up, first file Shiny sources: the shared package, then the one display dataset.
#
# The app reads one dataset -- the folder the container mounts as $ISLET_DATA_ROOT -- and the
# domain file that dataset's manifest names. A missing piece stops start-up with one line
# saying which; there is no second domain, no default data folder and no search path.

.iecore_candidates <- c(
  file.path("..", "R", "ieCore", "R"),
  file.path("apps", "R", "ieCore", "R"),
  file.path("..", "..", "apps", "R", "ieCore", "R")
)
.iecore_hits <- .iecore_candidates[dir.exists(.iecore_candidates)]
if (!length(.iecore_hits)) stop("Cannot locate the shared ieCore sources beside the app", call. = FALSE)
for (.iecore_file in sort(list.files(.iecore_hits[[1L]], pattern = "[.]R$", full.names = TRUE))) {
  sys.source(.iecore_file, envir = globalenv())
}
rm(.iecore_candidates, .iecore_hits, .iecore_file)

IE_RELEASE <- ie_release_boot(config_dir = "config")
message("[RELEASE] dataset ", IE_RELEASE$dataset_id, " | domain ", IE_RELEASE$domain, " | ",
        paste(vapply(names(IE_RELEASE$releases), function(key) {
          paste0(key, "=", IE_RELEASE$releases[[key]]$release_id, " (",
                 IE_RELEASE$releases[[key]]$status, ")")
        }, ""), collapse = "; "))

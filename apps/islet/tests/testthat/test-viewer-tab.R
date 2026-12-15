# The Viewer tab on the synthetic dataset: what it says with no viewer, what it offers with
# one, and what it hands to the page it frames. Donors, the tile-set name and every layer are
# made up.

skip_if_not_installed("duckdb")
skip_if_not_installed("shiny")

.viewer_store <- "t-0123456789abcdef"
.viewer_image <- function(donor, store = .viewer_store, layers = NULL) {
  list(donor = donor, release = "phenocycler", store = store, width = 2300L, height = 1100L,
       pixel_size_um = 0.5, composite = "lighter", tiles = 12L, files = 14L, bytes = 100L,
       tree_sha256 = strrep("0", 64),
       layers = layers %||% list(
         list(name = "NUC", tiles = "00.dzi", color = "50,50,50", opacity = 0.35, visible = TRUE, in_release = FALSE),
         list(name = "Mk [NOT READABLE]", tiles = "01.dzi", color = "0,100,0", opacity = 1, visible = FALSE, in_release = TRUE)))
}
.with_viewer <- function(images, backend = "tissuumaps-static") {
  function(manifest) {
    manifest$display$viewer <- list(
      backend = backend, note = "Fixture: two made-up images.",
      tile_format = list(layout = "deepzoom", format = "jpg", quality = 90L, tile_size = 1022L, overlap = 1L),
      images = images, layers = list("NUC", "Mk [NOT READABLE]"))
    manifest
  }
}
.viewer_dataset <- function(images = list(.viewer_image("A1"), .viewer_image("C3", "t-fedcba9876543210")),
                            backend = "tissuumaps-static", folders = TRUE) {
  root <- .fixture_dataset(mutate = .with_viewer(images, backend))
  if (folders) for (image in images) {
    if (grepl("^t-[0-9a-f]{16}$", image$store %||% "")) dir.create(file.path(root, "images", image$store), recursive = TRUE)
  }
  root
}

app <- .source_app(.fixture_dataset())
withr::defer({
  ie_release_boot(.fixture_dataset(), config_dir = .app_config_dir)
  ie_set_domain(.islet_domain)
}, teardown_env())

test_that("with no viewer in the manifest the tab says so in the manifest's sentence", {
  ie_release_boot(.fixture_dataset(), config_dir = .app_config_dir)
  html <- as.character(app$ie_viewer_ui("viewer", page_present = TRUE))
  expect_match(html, "Fixture: no images.", fixed = TRUE)
  expect_match(html, 'data-card-id="viewer_note"', fixed = TRUE)
  expect_false(grepl("iframe|ie-viewer-host|<select", html))
  expect_length(app$ie_viewer_images(), 0L)
})

test_that("with images and the page, the tab offers only the manifest's donors and frames nothing by address", {
  ie_release_boot(.viewer_dataset(), config_dir = .app_config_dir)
  html <- as.character(app$ie_viewer_ui("viewer", page_present = TRUE))
  options <- regmatches(html, gregexpr('<option value="[^"]*"', html))[[1]]
  expect_identical(sub('<option value="([^"]*)"', "\\1", options), c("A1", "C3"))
  expect_match(html, 'class="ie-viewer-host"', fixed = TRUE)
  expect_match(html, 'data-card-id="viewer"', fixed = TRUE)
  expect_match(html, "fixture-release-1", fixed = TRUE)             # the release chip
  # The page's address, the tile-set name and the layers travel over the app's connection.
  expect_false(grepl("<iframe", html, fixed = TRUE))
  expect_false(grepl(.viewer_store, html, fixed = TRUE))
  expect_false(grepl("[?&](donor|store|tmap|path)=", html))
  expect_false(grepl("00.dzi", html, fixed = TRUE))
})

test_that("images in the manifest and no page in the bundle is said plainly", {
  ie_release_boot(.viewer_dataset(), config_dir = .app_config_dir)
  html <- as.character(app$ie_viewer_ui("viewer", page_present = FALSE))
  expect_match(html, "lists images for 2 donor(s)", fixed = TRUE)
  expect_match(html, "does not carry the viewer page", fixed = TRUE)
  expect_false(grepl("ie-viewer-host|<select", html))
  expect_false(app$ie_viewer_page_present(tempfile()))
})

test_that("the page is handed names only: the image address, the opaque folder, numbered files", {
  ie_release_boot(.viewer_dataset(), config_dir = .app_config_dir)
  payload <- app$ie_viewer_payload(app$ie_viewer_images()[[2]])
  expect_identical(sort(names(payload)), sort(c("title", "base", "store", "composite", "pixel_size_um", "layers")))
  expect_identical(payload$base, "local_images")
  expect_identical(payload$store, "t-fedcba9876543210")
  expect_identical(payload$title, "Donor C3")
  expect_identical(vapply(payload$layers, `[[`, "", "tiles"), c("00.dzi", "01.dzi"))
  expect_identical(sort(names(payload$layers[[1]])), sort(c("name", "tiles", "color", "opacity", "visible")))
  flat <- unlist(payload)
  expect_false(any(grepl("/|\\\\|[.][.]|://", flat[names(flat) != "layers.name"])))
  expect_match(app$ie_viewer_facts(app$ie_viewer_images()[[1]]), "2 channels · 2,300 × 1,100 pixels · 0.5000 µm per pixel · opens with NUC", fixed = TRUE)
})

test_that("a donor the manifest does not list is refused and nothing is chosen", {
  ie_release_boot(.viewer_dataset(), config_dir = .app_config_dir)
  tab <- shiny::reactiveVal("Viewer")
  shiny::testServer(app$ie_viewer_server, args = list(id = "viewer", ctx = list(active_tab = tab), page_present = TRUE), {
    session$setInputs(donor = "C3")
    expect_identical(chosen()$store, "t-fedcba9876543210")
    expect_match(output$facts, "2 channels", fixed = TRUE)
    for (bad in list("B2", "../A1", "A1/../C3", "t-0123456789abcdef", "")) {
      suppressMessages(session$setInputs(donor = bad))
      expect_null(chosen())
      expect_identical(output$facts, "No image is chosen.")
    }
    suppressMessages(session$setInputs(donor = c("A1", "C3")))
    expect_null(chosen())
  })
})

test_that("a viewer block that is not in the contract's shape stops start-up", {
  boot <- function(...) ie_release_boot(.viewer_dataset(...), config_dir = .app_config_dir)
  layer <- function(...) utils::modifyList(.viewer_image("A1")$layers[[1]], list(...))
  expect_error(boot(backend = "live-server"), "unknown backend")
  expect_error(boot(images = list(.viewer_image("A1", "../tables"))), "opaque tile-set name")
  expect_error(boot(images = list(.viewer_image("A1", "A1"))), "opaque tile-set name")
  expect_error(boot(folders = FALSE), "not in the image folder")
  expect_error(boot(images = list(.viewer_image("A1", layers = list(layer(tiles = "../../manifest.json"))))), "contract's shape")
  expect_error(boot(images = list(.viewer_image("A1", layers = list(layer(name = "<script>x</script>"))))), "contract's shape")
  expect_error(boot(images = list(.viewer_image("A1", layers = list(layer(color = "red"))))), "contract's shape")
  expect_error(boot(images = list(.viewer_image("A1", layers = list(layer(), layer())))), "contract's shape")
  expect_error(boot(images = list(.viewer_image("A1"), .viewer_image("A1", "t-fedcba9876543210"))), "repeats a donor")
  expect_error(boot(images = list(utils::modifyList(.viewer_image("A1"), list(release = "other")))), "release the manifest does not hold")
  expect_error(boot(images = list()), "lists no image")
  expect_error(boot(images = list(.viewer_image("A1")), backend = "none"), "backend none")
  expect_silent(boot())
})

test_that("the page's own files are committed, and the page itself is not", {
  www <- file.path(dirname(.find_source("app.R")), "www")
  for (name in c("policy.js", "startup.js", "policy.css")) expect_true(file.exists(file.path(www, "tissuumaps", name)))
  expect_true(file.exists(file.path(www, "viewer-frame.js")))
  tracked <- tryCatch(system2("git", c("-C", www, "ls-files", "tissuumaps"), stdout = TRUE, stderr = FALSE),
                      error = function(e) character(0))
  skip_if(!length(tracked), "not a git checkout")
  expect_false(any(grepl("index[.]html$|/static/", tracked)))
  startup <- paste(readLines(file.path(www, "tissuumaps", "startup.js"), warn = FALSE), collapse = "\n")
  expect_false(grepl("location[.]search|URLSearchParams|[.]hash\\b", startup))
  expect_false(grepl("addEventListener('message'", startup, fixed = TRUE))   # only through policy.js
  policy <- paste(readLines(file.path(www, "tissuumaps", "policy.js"), warn = FALSE), collapse = "\n")
  expect_match(policy, "event.stopImmediatePropagation();", fixed = TRUE)
  expect_match(policy, "event.origin !== root.location.origin || event.source !== root.parent", fixed = TRUE)
})

source(.find_source("R/sockjs_response.R"), local = TRUE)

test_that("only the registered runtime's root HTML document opts in to unload", {
  html <- shiny::httpResponse(200L, content = "<html></html>", headers = list("Cache-Control" = "no-store"))
  app <- list(httpHandler = function(req) html)
  root <- list(REQUEST_METHOD = "GET", PATH_INFO = "/", HTTP_SEC_FETCH_DEST = "document")
  filter_before <- getOption("shiny.http.response.filter")
  expect_identical(ie_sockjs_compat(app, enabled = FALSE), app)
  live <- ie_sockjs_compat(app, enabled = TRUE)
  expect_identical(ie_sockjs_compat(live, enabled = TRUE), live)
  got <- live$httpHandler(root)
  expect_identical(got$headers[["Permissions-Policy"]], "unload=(self)")
  expect_identical(got$headers[["Cache-Control"]], "no-store")
  expect_identical(got$content, html$content)
  expect_identical(getOption("shiny.http.response.filter"), filter_before)
  # Clients without Fetch Metadata can still request the top-level document.
  expect_identical(live$httpHandler(root[c("REQUEST_METHOD", "PATH_INFO")]), got)
  for (path in c("/tissuumaps/index.html", "/tables/file", "/session/x/download/file")) {
    expect_identical(live$httpHandler(modifyList(root, list(PATH_INFO = path))), html)
  }
  for (dest in c("iframe", "script", "empty")) {
    expect_identical(live$httpHandler(modifyList(root, list(HTTP_SEC_FETCH_DEST = dest))), html)
  }
  expect_identical(live$httpHandler(modifyList(root, list(REQUEST_METHOD = "POST"))), html)
})

test_that("the SockJS compatibility header preserves existing policies, errors and non-HTML", {
  root <- list(REQUEST_METHOD = "GET", PATH_INFO = "/")
  for (result in list(NULL, shiny::httpResponse(403L),
                      shiny::httpResponse(200L, "application/json", "{}"),
                      shiny::httpResponse(headers = list("permissions-POLICY" = "unload=()")),
                      shiny::httpResponse(headers = list("Permissions-Policy" = "camera=()")),
                      shiny::httpResponse(headers = list("FEATURE-POLICY" = "unload 'none'")))) {
    app <- list(httpHandler = function(req) result)
    expect_identical(ie_sockjs_compat(app, enabled = TRUE)$httpHandler(root), result)
  }
})

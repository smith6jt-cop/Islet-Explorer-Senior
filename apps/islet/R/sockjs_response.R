# The registered Shiny Server injects its legacy SockJS client in the app page.
# That client registers an unload handler to close the socket. The document opts
# in using Chrome's Permissions Policy until the runtime supplies a newer client.
# https://developer.chrome.com/docs/web-platform/deprecating-unload#permissions_policy
ie_sockjs_compat <- function(app, enabled = islet_is_production() && isTRUE(shiny::serverInfo()$shinyServer)) {
  if (!enabled || isTRUE(attr(app$httpHandler, "ie_sockjs_compat"))) return(app)
  handler <- app$httpHandler
  app$httpHandler <- function(req) {
    response <- handler(req)
    # Shiny normalizes the app root to "/" and HEAD to GET. In 1.11.1 it copies
    # these headers before the server's usual response filter injects SockJS.
    dest <- req$HTTP_SEC_FETCH_DEST
    if (!identical(req$REQUEST_METHOD, "GET") || !identical(req$PATH_INFO, "/") ||
        (!is.null(dest) && !identical(dest, "document")) ||
        !inherits(response, "httpResponse") || !identical(as.integer(response$status), 200L) ||
        !isTRUE(grepl("^text/html(?:\\s*;|$)", response$content_type, perl = TRUE, ignore.case = TRUE))) {
      return(response)
    }
    # A previously declared policy takes precedence, including any stricter one.
    if (!any(tolower(names(response$headers)) %in% c("permissions-policy", "feature-policy"))) {
      response$headers[["Permissions-Policy"]] <- "unload=(self)"
    }
    response
  }
  attr(app$httpHandler, "ie_sockjs_compat") <- TRUE
  app
}

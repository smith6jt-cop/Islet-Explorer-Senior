.capture_validation_messages <- function(expr) {
  messages <- character(0)
  withCallingHandlers(
    invisible(force(expr)),
    message = function(cnd) {
      messages <<- c(messages, sub("\n$", "", conditionMessage(cnd)))
      invokeRestart("muffleMessage")
    }
  )
  messages
}

test_that("validation logs use one fixed-schema line without rejected values", {
  malicious <- "../donor\nforged-log-line"
  lines <- .capture_validation_messages(
    islet_valid_scalar_choice(
      malicious, "safe", "spatial_donor_invalid"
    )
  )

  expect_length(lines, 1L)
  event <- jsonlite::fromJSON(lines[[1]])
  expect_identical(event$event, "input_validation_failed")
  expect_identical(event$result, "rejected")
  expect_identical(event$error_code, "spatial_donor_invalid")
  expect_false(grepl("../donor", lines[[1]], fixed = TRUE))
  expect_false(grepl("forged-log-line", lines[[1]], fixed = TRUE))
  expect_false(grepl("[\r\n]", lines[[1]]))
})

test_that("unknown validation codes fail closed", {
  lines <- .capture_validation_messages(
    islet_log_validation_failure("attacker-controlled")
  )
  expect_identical(jsonlite::fromJSON(lines[[1]])$error_code, "invalid_input")
  expect_false(grepl("attacker-controlled", lines[[1]], fixed = TRUE))
})

test_that("security flags and runtime mode are explicit", {
  expect_true(islet_flag_enabled("1"))
  expect_true(islet_flag_enabled("TRUE"))
  expect_true(islet_flag_enabled(" yes "))
  expect_false(islet_flag_enabled("0"))
  expect_false(islet_flag_enabled("unexpected"))

  old <- Sys.getenv("ISLET_RUNTIME_MODE", unset = NA_character_)
  on.exit({
    if (is.na(old)) Sys.unsetenv("ISLET_RUNTIME_MODE") else Sys.setenv(ISLET_RUNTIME_MODE = old)
  }, add = TRUE)
  Sys.setenv(ISLET_RUNTIME_MODE = " production ")
  expect_true(islet_is_production())
})

test_that("browser choices require exact authoritative membership", {
  expect_true(islet_valid_scalar_choice(
    "6505", c("112", "6505"), "spatial_donor_invalid"
  ))
  expect_true(islet_valid_choice_vector(
    c("ND", "T1D"), domain_group_levels(), "plot_groups_invalid"
  ))
  expect_false(suppressMessages(islet_valid_choice_vector(
    c("ND", "bogus"), domain_group_levels(), "plot_groups_invalid"
  )))
})

test_that("numeric browser controls require a finite bounded scalar", {
  expect_true(islet_valid_bounded_number(25, 1, 200, "plot_min_cells_invalid"))
  expect_false(suppressMessages(islet_valid_bounded_number(
    Inf, 1, 200, "plot_min_cells_invalid"
  )))
  expect_false(suppressMessages(islet_valid_bounded_number(
    c(10, 20), 1, 200, "plot_min_cells_invalid"
  )))
})

test_that("viewer selections cannot traverse outside an image root", {
  images <- c("sample_0112.ome.tif", "sample 6505.ome.tiff")
  expect_true(islet_valid_asset_basename(images[[1]], images))
  expect_true(islet_valid_asset_basename(images[[2]], images))
  expect_false(suppressMessages(islet_valid_asset_basename(
    "../sample_0112.ome.tif", images
  )))
  expect_false(suppressMessages(islet_valid_asset_basename(
    "folder\\sample_0112.ome.tif", images
  )))
  expect_false(suppressMessages(islet_valid_asset_basename(
    "not-listed.ome.tif", images
  )))
})

test_that("path segments reject separators and dot traversal", {
  expect_true(islet_safe_path_segment("Islet_284"))
  expect_true(islet_safe_path_segment("6505"))
  expect_false(islet_safe_path_segment("../6505"))
  expect_false(islet_safe_path_segment("6505/part"))
  expect_false(islet_safe_path_segment("6505\\part"))
})


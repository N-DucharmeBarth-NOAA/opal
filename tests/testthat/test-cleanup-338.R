# Milestone 1 cleanup (#338): worker tests with no spec counterpart. The rest of
# the cleanup's tests are the spec tests (test-spec-338-*.R).

test_that("opal_data_weights() stops when the objective or its terms are not finite (#246 review 5)", {
  fit <- opal_fit(small_opal_object(), check = FALSE)
  runtime <- list(report = function(par) list(lp_prior_w = NaN, lp_cpue_w = 1),
                  fn = function(par) NaN, env = list(parList = function(par) list()))
  testthat::local_mocked_bindings(opal_rtmb = function(...) runtime)
  err <- expect_error(opal_data_weights(fit), class = "opal_weights_fit")
  expect_match(conditionMessage(err), "not finite at the fitted values", fixed = TRUE)
  # A finite objective whose terms are not finite fails the same way.
  runtime$fn <- function(par) 1
  expect_error(opal_data_weights(fit), "not finite at the fitted values", fixed = TRUE)
})

test_that("the recovery advice names each entry it drops beyond the unsupported ones (#338)", {
  x <- small_opal_object()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  write_args <- function(args) {
    y <- unclass(x)
    y$makeadfun_args <- args
    y$identity <- opal:::.opal_obj_identity(y)
    y <- structure(y, class = class(x))
    saveRDS(list(format = "opal_obj", version = 1L, object = y,
                 checksum = opal:::.opal_obj_hash(y)), file)
  }
  # r and ri both name ridge.correct: the later one is dropped, and said.
  write_args(list(r = TRUE, ri = FALSE, intern = TRUE))
  message <- conditionMessage(expect_error(opal_read(file), "cannot set intern"))
  expect_match(message, "`ri` names `ridge.correct`, which `r` already names", fixed = TRUE)
  expect_match(message, "`ri` is dropped and `r` stays", fixed = TRUE)
  # An inert entry that would match the dropped argument.
  write_args(list(intern = TRUE, inter = TRUE))
  message <- conditionMessage(expect_error(opal_read(file), "cannot set intern"))
  expect_match(message, "`inter` matched no argument of MakeADFun(), so it is inert now", fixed = TRUE)
  expect_match(message, "would match `intern` once that is dropped", fixed = TRUE)
})

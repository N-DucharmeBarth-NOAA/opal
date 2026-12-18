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

# Review fixes (pre-PR review of 1394dc2) -----------------------------------------------

stored_inf_fit <- function() {
  x <- opal_fit(small_opal_object(), check = FALSE)
  y <- unclass(x)
  y$data$catch_obs_ysf[2, 1, 2] <- -Inf
  y$identity <- opal:::.opal_obj_identity(y)
  structure(y, class = class(x))
}

test_that("the q length is compared with the engine's index count, not n_index alone (S1)", {
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  expect_gte(length(inputs$parameters$log_cpue_q), 2L)
  # n_index is advisory: the CPUE data hold index 2, so the engine has two.
  data$n_index <- 1L
  expect_s3_class(opal_obj(data, inputs$parameters, inputs$map), "opal_obj")
  x <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  expect_s3_class(opal_update(x, data = data), "opal_obj")
  # A length that is not the engine's count is still an error, saying so.
  p <- inputs$parameters
  p$log_cpue_q <- rep(0, 3L)
  err <- expect_error(opal_obj(data, p, inputs$map), class = "opal_obj_index_q_length")
  expect_match(conditionMessage(err), "the model has 2 indices", fixed = TRUE)
  expect_match(conditionMessage(err), "go up to index 2", fixed = TRUE)
})

test_that("the catch remedy names a route that works for the object (S2)", {
  x <- stored_inf_fit()
  err <- expect_error(opal_build(x), class = "opal_data_catch_invalid")
  expect_match(conditionMessage(err), "opal_update(x, data = )", fixed = TRUE)
  # opal_obj() and opal_update(data = ) are given new data: no stored-object remedy.
  data <- x$data
  err <- expect_error(opal_obj(data, x$parameters, x$map), class = "opal_data_catch_invalid")
  expect_false(grepl("opal_update(x, data", conditionMessage(err), fixed = TRUE))
  # A legacy fit: opal_update() does not take it; the route is edit, save, read.
  fit <- make_opal_fit_fixture()
  clean <- fit$data
  bad <- fit
  bad$data$catch_obs_ysf[1, 1, 1] <- -Inf
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  save_opal_fit(bad, file)
  for (call in list(quote(opal_read(file)), quote(opal_from_fit(bad)),
                    quote(opal_save(bad, tempfile(fileext = ".rds"))))) {
    err <- expect_error(eval(call), class = "opal_data_catch_invalid")
    expect_match(conditionMessage(err), "save_opal_fit()", fixed = TRUE)
    expect_false(grepl("opal_update(x, data", conditionMessage(err), fixed = TRUE))
  }
  # The printed route runs.
  bad$data$catch_obs_ysf[1, 1, 1] <- clean$catch_obs_ysf[1, 1, 1]
  save_opal_fit(bad, file, overwrite = TRUE)
  expect_s3_class(opal_read(file), "opal_obj")
})

test_that("plots of a stored -Inf fit work; builders, projections and jitter refuse (S3)", {
  x <- stored_inf_fit()
  expect_s3_class(plot_catch(x), "ggplot")
  # project_selectivity() uses selectivity only: it does not refuse.
  expect_true(is.array(project_selectivity(x)))
  expect_error(opal_jitter(x, 1), class = "opal_data_catch_invalid")
  expect_error(opal_project(x), class = "opal_data_catch_invalid")
  # Inspection keeps working.
  expect_type(opal_report(x), "list")
  expect_false(opal_diagnose(x)$checks[["catch_observations_valid"]])
})

test_that("bounds in another order are a classed layout error too (N1)", {
  inputs <- opaka_quickstart_inputs()
  x <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
  b <- data.frame(parameter = names(x$bounds$lower), lower = unname(x$bounds$lower),
                  upper = unname(x$bounds$upper))
  expect_gt(nrow(b), 1L)
  err <- expect_error(opal_build(opal_obj(x$data, x$parameters, x$map,
                                          bounds = b[rev(seq_len(nrow(b))), ])),
                      class = "opal_bounds_layout")
  expect_match(conditionMessage(err), "not ordered like the estimated parameters", fixed = TRUE)
})

test_that("the failure line labels its fallback gradient as the max gradient (N3)", {
  record <- list(passes = FALSE, metrics = list(max_gradient = 2))
  x <- list(validation = list(fit = record))
  out <- capture.output(opal:::.opal_optimise_report_end(x, TRUE, 1, 1L), type = "message")
  expect_match(paste(out, collapse = " "), "check failed (max gradient 2.00e+00)", fixed = TRUE)
})

test_that("a full baseline run names only its own CPU models (N5)", {
  previous <- list(git_sha = "full", measurement_runs = list(list(git_sha = "older", cpu = "AMD")))
  full <- benchmark_updated_metadata(previous, list(git_sha = "new", cpu = "Intel"), subset = FALSE)
  expect_identical(full$cpu_models, "Intel")
})

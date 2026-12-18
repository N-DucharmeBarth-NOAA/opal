# Milestone 1 cleanup (#338): catch message and recovery follow-ups, the
# renamed reserved distribution, classed errors and messages.

# An object as an earlier version stored it: the catch edited after building
# and the identity resealed.
stored_catch_object <- function(value, cell = c(2L, 1L, 2L), build = TRUE) {
  data <- make_opal_fit_data()
  data$sel_fa_external <- matrix(1, data$n_fishery, data$n_age)
  data$cpue_data$value <- c(1.005, 0.995)
  parameters <- make_opal_fit_parameters(data)
  parameters$log_h <- log(0.75)
  parameters$log_B0 <- 15
  x <- opal_obj(data, parameters, make_opal_fit_map(parameters),
                bounds = list(lower = c(log_B0 = 13), upper = c(log_B0 = 22)))
  if (build) x <- opal_build(x)
  y <- unclass(x)
  y$data$catch_obs_ysf[matrix(cell, 1L)] <- value
  y$identity <- opal:::.opal_obj_identity(y)
  structure(y, class = class(x))
}

test_that("the non-finite catch message is worded per value (A1)", {
  cells <- function(value) {
    a <- array(5, c(2, 1, 1))
    a[1] <- value
    opal:::.opal_catch_observation_issues(a)
  }
  for (value in c(NA, NaN, Inf)) {
    w <- opal:::.opal_catch_observation_warning(cells(value))
    expect_length(w, 1L)
    expect_match(w, "The model cannot be evaluated with this value.", fixed = TRUE)
    expect_false(grepl("no catch for the whole fleet", w, fixed = TRUE))
    expect_match(w, "fails `catch_observations_valid`", fixed = TRUE)
  }
  w <- opal:::.opal_catch_observation_warning(cells(-Inf))
  expect_length(w, 1L)
  expect_match(w, "-Inf is treated as no catch for the whole fleet, which changes the model.",
               fixed = TRUE)
  expect_false(grepl("cannot be evaluated", w, fixed = TRUE))
  # Both groups: two warnings, the evaluated-not first.
  both <- array(5, c(3, 1, 1))
  both[1:2] <- c(-Inf, NA)
  w <- opal:::.opal_catch_observation_warning(opal:::.opal_catch_observation_issues(both))
  expect_length(w, 2L)
  expect_match(w[[1L]], "cannot be evaluated", fixed = TRUE)
  expect_match(w[[2L]], "treated as no catch", fixed = TRUE)
  # The error carries the same sentences.
  err <- expect_error(opal:::.opal_validate_catch_observations(list(catch_obs_ysf = both)),
                      class = "opal_data_catch_invalid")
  expect_match(conditionMessage(err), "cannot be evaluated", fixed = TRUE)
  expect_match(conditionMessage(err), "-Inf is treated as no catch for the whole fleet", fixed = TRUE)
  expect_match(conditionMessage(err), "opal_update(x, data = )", fixed = TRUE)
  err <- expect_error(opal:::.opal_validate_catch_observations(
    list(catch_obs_ysf = replace(array(5, c(2, 1, 1)), 1L, -Inf))), class = "opal_data_catch_invalid")
  expect_false(grepl("cannot be evaluated", conditionMessage(err), fixed = TRUE))
})

test_that("duplicate makeadfun_args abbreviations are dropped by index (A2)", {
  x <- small_opal_object()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  write_old <- function(args) {
    y <- unclass(x)
    y$makeadfun_args <- args
    y$identity <- opal:::.opal_obj_identity(y)
    y <- structure(y, class = class(x))
    saveRDS(list(format = "opal_obj", version = 1L, object = y,
                 checksum = opal:::.opal_obj_hash(y)), file)
  }
  for (args in list(list(p = NULL, prof = "log_B0"),
                    list(r = TRUE, ri = FALSE, intern = TRUE),
                    list(p = NULL, intern = TRUE, prof = "log_B0"))) {
    write_old(args)
    message <- conditionMessage(expect_error(opal_read(file), "cannot set"))
    code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", message)
    expect_false(identical(code, message))
    env <- new.env()
    env$file <- file
    eval(parse(text = code), envir = env)
    expect_s3_class(env$x, "opal_obj")
    expect_false(any(c("intern", "profile", "integrate") %in% names(env$x$makeadfun_args)) &&
                   !is.null(env$x$makeadfun_args$profile))
  }
})

test_that("a legacy fit gets the recovery advice from opal_from_fit() and opal_save() (A3)", {
  fit <- make_opal_fit_fixture()
  fit$makeadfun_args <- list(intern = TRUE)
  fit$runtime_id <- opal:::.opal_fit_runtime_id(fit)
  for (call in list(quote(opal_from_fit(fit)),
                    quote(opal_save(fit, tempfile(fileext = ".rds"))))) {
    message <- conditionMessage(expect_error(eval(call), "cannot set intern"))
    expect_false(grepl("Rebuild the object without it", message, fixed = TRUE))
    expect_match(message, "opal_from_fit() or saved with opal_save()", fixed = TRUE)
    code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", message)
    expect_false(identical(code, message))
    env <- new.env()
    env$x <- fit
    eval(parse(text = code), envir = env)
    expect_s3_class(opal_build(env$x), "opal_obj")
    expect_length(env$x$makeadfun_args, 0L)
  }
  # From a file, the advice is unchanged.
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(fit, path)
  expect_match(conditionMessage(expect_error(opal_read(path), "cannot set intern")),
               "The file cannot be read with opal_read()", fixed = TRUE)
})

test_that("the recovery hint resolves model labels with the alias table (C)", {
  x <- small_opal_object()
  y <- unclass(x)
  y$makeadfun_args <- list(intern = TRUE)
  y$configuration$model <- "OPAL_BASELINE"
  y$identity <- opal:::.opal_obj_identity(y)
  y <- structure(y, class = class(x))
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(list(format = "opal_obj", version = 1L, object = y,
               checksum = opal:::.opal_obj_hash(y)), file)
  message <- conditionMessage(expect_error(opal_read(file), "cannot set intern"))
  expect_false(grepl("bundled <- c(", message, fixed = TRUE))
  expect_match(message, ".opal_stored_model(m)", fixed = TRUE)
  expect_false(is.na(opal:::.opal_stored_model("WCPO-BET")))
  expect_false(is.na(opal:::.opal_stored_model("OPAL_BASELINE")))
})

test_that("a stored object with -Inf catch reads and diagnoses but is rejected where it is evaluated (A4)", {
  stored <- stored_catch_object(-Inf)
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(list(format = "opal_obj", version = 1L, object = stored,
               checksum = opal:::.opal_obj_hash(stored)), file)
  x <- opal_read(file)
  expect_s3_class(x, "opal_obj")
  d <- opal_diagnose(x)
  expect_false(d$checks[["catch_observations_valid"]])
  expect_match(d$warnings, "-Inf is treated as no catch", fixed = TRUE)
  expect_s3_class(opal_update(x, lambdas = get_lambdas(x$data)), "opal_obj")
  expect_error(opal_read(file, rebuild = TRUE), class = "opal_data_catch_invalid")
  expect_error(opal_build(stored_catch_object(-Inf, build = FALSE)), class = "opal_data_catch_invalid")
  expect_error(opal_build(x), class = "opal_data_catch_invalid")
  expect_error(opal_fit(x, check = FALSE), class = "opal_data_catch_invalid")
  # The remedy works for a stored object: correct the cell with opal_update().
  data <- x$data
  data$catch_obs_ysf[is.infinite(data$catch_obs_ysf)] <- 0
  fixed <- opal_update(x, data = data)
  expect_s3_class(opal_build(fixed), "opal_obj")
})

test_that("opal_profile() rejects -Inf catch once, on every path (A4)", {
  x <- opal_fit(small_opal_object(), check = FALSE)
  y <- unclass(x)
  y$data$catch_obs_ysf[2, 1, 2] <- -Inf
  y$identity <- opal:::.opal_obj_identity(y)
  y <- structure(y, class = class(x))
  value <- x$fit$opt$par[["log_B0"]]
  for (mapped_only in c(TRUE, FALSE)) {
    z <- y
    z$data$lambdas$prior_mapped_only <- mapped_only
    z$identity <- opal:::.opal_obj_identity(unclass(z))
    expect_error(opal_profile(z, "log_B0", value + c(-0.1, 0.1)), class = "opal_data_catch_invalid")
  }
})

test_that("negative-changes-fleet cells are compared with 0 (A5)", {
  x <- opal_obj(get_data("baseline"), model = "baseline")
  data <- x$data
  catch <- data$catch_obs_ysf
  f <- which(apply(catch, 3L, function(z) any(z > 0)))[1L]
  catch[, , f] <- 0
  at <- c(1L, 1L, f)
  catch[at[1], at[2], at[3]] <- 1e-4
  catch[2, 1, f] <- -1
  expect_equal(opal:::.opal_catch_observation_issues(catch)$kind, "negative-changes-fleet")
  report <- list(catch_pred_ysf = replace(array(0, dim(catch)), 1L, 0))
  report$lp_init_penalty <- report$lp_penalty <- 0
  d <- opal:::.opal_diagnose_report(list(catch_obs_ysf = catch), list(log_h = log(0.75)), report)
  # The prediction is 0 where the cell is negative: no error from that cell.
  expect_false(d$checks[["catch_observations_valid"]])
  expect_true(is.finite(d$metrics$max_relative_catch_error))
  bad <- report
  bad$catch_pred_ysf[2, 1, f] <- 5
  d <- opal:::.opal_diagnose_report(list(catch_obs_ysf = catch), list(log_h = log(0.75)), bad)
  expect_gte(d$metrics$max_relative_catch_error, 5 / 5)
  expect_false(d$checks[["catch_reconstruction"]])
})

test_that("bundled models without invalid catch beside wcpo_bet's -1 (A6)", {
  # opal_baseline (#324) and opakapaka have none; io_yft's data list neither;
  # wcpo_bet keeps its -1 (the biology check test in test-biological-validation.R).
  for (data in list(opaka_quickstart_inputs()$data, io_yft_data, get_data("opal_baseline"),
                    get_data("opakapaka"))) {
    issues <- opal:::.opal_catch_observation_issues(data$catch_obs_ysf)
    expect_equal(nrow(issues), 0L)
    expect_identical(opal:::.opal_catch_observation_warning(issues), character())
  }
  inputs <- opaka_quickstart_inputs()
  d <- opal_diagnose(opal_obj(inputs$data, inputs$parameters, inputs$map))
  expect_true(d$checks[["catch_observations_valid"]])
  expect_equal(nrow(d$invalid_catch), 0L)
  expect_identical(d$warnings, character())
  issues <- opal:::.opal_catch_observation_issues(get_data("wcpo_bet")$catch_obs_ysf)
  expect_true(any(issues$value == -1))
  expect_true(all(issues$kind == "negative"))
})

test_that("the reserved composition distribution is the linear form (B)", {
  expect_true("dirichlet_multinomial_linear" %in% names(opal:::.opal_reserved_distributions))
  expect_false("dirichlet_multinomial_saturating" %in% names(opal:::.opal_reserved_distributions))
  expect_false(is.null(opal:::.opal_reserved_distributions$dirichlet_multinomial_linear))
  expect_true("dirichlet_multinomial" %in% opal:::.opal_option_codes$distribution)
})

test_that("opal_obj() gives a classed error for a log_cpue_q of the wrong length (C)", {
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  n <- data$n_index
  expect_true(is.numeric(n) && n >= 1L)
  parameters <- inputs$parameters
  parameters$log_cpue_q <- rep(0, n + 1L)
  err <- expect_error(opal_obj(data, parameters, inputs$map), class = "opal_obj_index_q_length")
  expect_match(conditionMessage(err), sprintf("has length %d but `data$n_index` is %d", n + 1L, n),
               fixed = TRUE)
  parameters$log_cpue_q <- numeric(0)
  expect_error(opal_obj(data, parameters, inputs$map), class = "opal_obj_index_q_length")
  # The right length builds.
  parameters$log_cpue_q <- rep(0, n)
  expect_s3_class(opal_obj(data, parameters, inputs$map), "opal_obj")
  # One value is recycled by the likelihood: not an error here.
  expect_null(opal:::.opal_validate_index_q_length(data, list(log_cpue_q = 0)))
})

test_that("bounds that do not match the parameters give a classed error naming them (C)", {
  x <- small_opal_object()
  n <- length(opal_build(x)$bounds$lower)
  bad <- list(lower = rep(-5, n + 2L), upper = rep(5, n + 2L))
  err <- expect_error(opal_build(opal_update(x, bounds = bad)), class = "opal_bounds_layout")
  expect_match(conditionMessage(err), sprintf("%d estimated parameters", n), fixed = TRUE)
  expect_match(conditionMessage(err), "log_B0", fixed = TRUE)
  expect_error(opal_obj(x$data, x$parameters, x$map, bounds = bad) |> opal_build(),
               class = "opal_bounds_layout")
})

test_that("a failed fit check names the free parameters' gradient (C)", {
  record <- list(passes = FALSE, metrics = list(max_gradient = 2, max_gradient_kkt = 0.5))
  x <- list(validation = list(fit = record))
  out <- capture.output(opal:::.opal_optimise_report_end(x, TRUE, 1, 1L), type = "message")
  expect_match(paste(out, collapse = " "), "check failed (max gradient of the free parameters 5.00e-01",
               fixed = TRUE)
})

test_that("opal_read(rebuild = TRUE) builds the runtime once at a cache size of 0 (C)", {
  withr::local_options(opal.runtime_cache_size = 0)
  x <- small_opal_object()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  opal_save(opal_build(x), file)
  builds <- 0L
  original <- opal:::.opal_obj_make_runtime
  testthat::local_mocked_bindings(.opal_obj_make_runtime = function(...) {
    builds <<- builds + 1L
    original(...)
  })
  expect_s3_class(opal_read(file, rebuild = TRUE), "opal_obj")
  expect_identical(builds, 1L)
})

test_that("weights() with a zero-length vector no longer shows c(ll = NA) (C)", {
  cfg <- opal_config(opal_data(
    catch = data.frame(fleet = "longline", year = 2001:2003, value = c(120, 135, 110), units = "t"),
    indices = data.frame(index = "cpue", fleet = "longline", year = 2001:2003, month = 5,
                         value = c(1.2, 1, 0.9), sd_log = 0.2)), dt = 1)
  err <- expect_error(weights(cfg, "index", "cpue", lambda = numeric()), class = "opal_verb_value")
  expect_false(grepl("ll = NA", conditionMessage(err), fixed = TRUE))
})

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

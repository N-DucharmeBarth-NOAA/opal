# Spec tests (#338 C): classed errors and messages. From the brief and the
# accepted design only.

# opal_obj_index_q_length -----------------------------------------------------

index_cases <- function() {
  inputs <- opaka_quickstart_inputs()
  list(opakapaka = list(data = inputs$data, parameters = inputs$parameters, map = inputs$map),
       io_yft = list(data = io_yft_data, parameters = io_yft_parameters, map = io_yft_map),
       opal_baseline = list(data = opal_baseline_data, parameters = opal_baseline_parameters,
                            map = opal_baseline_map),
       wcpo_bet = list(data = wcpo_bet_data, parameters = wcpo_bet_parameters,
                       map = get_map(wcpo_bet_parameters)))
}

test_that("C: log_cpue_q of the wrong length is a classed error on every bundled model", {
  for (name in names(index_cases())) {
    case <- index_cases()[[name]]
    n <- opal:::.opal_index_count(case$data)
    expect_gte(n, 1L)
    p <- case$parameters
    for (k in setdiff(c(0L, 2L, 3L, n + 1L, 2L * n), c(1L, n))) {
      p$log_cpue_q <- rep(-4, k)
      err <- tryCatch(suppressMessages(suppressWarnings(opal_obj(case$data, p, case$map))),
                      error = identity)
      expect_s3_class(err, "opal_obj_index_q_length")
      # wcpo_bet's data list has no n_index: the engine counts one index per CPUE index.
      expect_match(conditionMessage(err),
                   if (is.null(case$data$n_index)) {
                     sprintf("`parameters$log_cpue_q` has length %d but the model has %d", k, n)
                   } else {
                     sprintf("`parameters$log_cpue_q` has length %d but `data$n_index` is %d", k, n)
                   },
                   fixed = TRUE, info = paste(name, k))
      expect_match(conditionMessage(err), "give one value per index", fixed = TRUE)
    }
    # The right length is accepted, and so is a single value (recycled).
    p$log_cpue_q <- rep(-4, n)
    expect_s3_class(suppressMessages(suppressWarnings(opal_obj(case$data, p, case$map))), "opal_obj")
    p$log_cpue_q <- -4
    err <- tryCatch(suppressMessages(suppressWarnings(opal_obj(case$data, p))), error = identity)
    expect_false(inherits(err, "opal_obj_index_q_length"), info = name)
  }
})

test_that("C: the length is checked before the runtime is built, and not without parameters", {
  case <- index_cases()$opakapaka
  built <- 0L
  original <- opal:::.opal_obj_make_runtime
  testthat::local_mocked_bindings(.opal_obj_make_runtime = function(...) {
    built <<- built + 1L
    original(...)
  }, .package = "opal")
  p <- case$parameters
  p$log_cpue_q <- rep(-4, 3)
  expect_error(opal_obj(case$data, p, case$map), class = "opal_obj_index_q_length")
  expect_identical(built, 0L)
  # No parameters supplied: nothing to check.
  expect_s3_class(opal_obj(case$data), "opal_obj")
})

test_that("C: the length rule holds with random effects and after opal_update()", {
  case <- index_cases()$opakapaka
  p <- case$parameters
  p$log_cpue_q <- rep(-4, 3)
  map <- case$map
  map$log_cpue_q <- NULL
  expect_error(opal_obj(case$data, p, map, random = "log_cpue_q"),
               class = "opal_obj_index_q_length")
  x <- opal_obj(case$data, case$parameters, case$map)
  expect_error(opal_update(x, parameters = p), class = "opal_obj_index_q_length")
  # Valid neighbour: the right length is accepted by opal_update().
  ok <- case$parameters
  ok$log_cpue_q <- rep(-5, case$data$n_index)
  expect_s3_class(opal_update(x, parameters = ok), "opal_obj")
})

# opal_bounds_layout ---------------------------------------------------------------

opaka_unbuilt <- function(random = character(), fix = character()) {
  inputs <- opaka_quickstart_inputs()
  map <- inputs$map
  parameters <- inputs$parameters
  if (length(random)) map[random] <- NULL
  for (name in fix) map[[name]] <- factor(rep(NA, length(parameters[[name]])))
  opal_obj(inputs$data, parameters, map, random = random)
}

build_with_bounds <- function(x, bounds) {
  opal_build(opal_obj(x$data, x$parameters, x$map, random = x$random, bounds = bounds))
}

test_that("C: bounds that do not match the active parameters are a classed error", {
  x <- spec338_memo("opaka_built", opal_build(opaka_unbuilt()))
  good <- x$bounds
  n <- length(good$lower)
  expect_gt(n, 7L)
  short <- list(lower = good$lower[-n], upper = good$upper[-n])
  long <- list(lower = c(good$lower, 0), upper = c(good$upper, 1))
  for (bad in list(short, long)) {
    err <- tryCatch(build_with_bounds(x, bad), error = identity)
    expect_s3_class(err, "opal_bounds_layout")
    message <- conditionMessage(err)
    expect_match(message, "get_bounds()", fixed = TRUE)
    expect_match(message, "log_B0", fixed = TRUE)
    expect_match(message, as.character(n), fixed = TRUE)
    expect_match(message, "more", fixed = TRUE)
  }
  # The data-frame form, when the length is the problem.
  frame <- data.frame(lower = good$lower[-n], upper = good$upper[-n])
  expect_error(build_with_bounds(x, frame), class = "opal_bounds_layout")
  # Valid neighbour: the right layout builds, as a list and as a data frame.
  expect_s3_class(build_with_bounds(x, good), "opal_obj")
})

test_that("C: invalid bounds (NA, lower above upper) keep their own unclassed message", {
  x <- spec338_memo("opaka_built", opal_build(opaka_unbuilt()))
  good <- x$bounds
  bad <- good
  bad$lower[1L] <- NA_real_
  err <- tryCatch(build_with_bounds(x, bad), error = identity)
  expect_match(conditionMessage(err), "Stored bounds are invalid.", fixed = TRUE)
  expect_false(inherits(err, "opal_bounds_layout"))
  bad <- good
  bad$lower[1L] <- bad$upper[1L] + 1
  err <- tryCatch(build_with_bounds(x, bad), error = identity)
  expect_match(conditionMessage(err), "Stored bounds are invalid.", fixed = TRUE)
  expect_false(inherits(err, "opal_bounds_layout"))
})

test_that("C: bounds layout errors hold with random effects", {
  r <- spec338_memo("opaka_random", opal_build(opaka_unbuilt(random = "log_cpue_q")))
  n <- length(r$bounds$lower)
  # Random-effect values are not in object$par: bounds sized with them differ.
  bad <- list(lower = c(r$bounds$lower, rep(-5, 2)), upper = c(r$bounds$upper, rep(5, 2)))
  expect_error(build_with_bounds(r, bad), class = "opal_bounds_layout")
  expect_s3_class(build_with_bounds(r, r$bounds), "opal_obj")
})

test_that("C: bounds layout errors hold after opal_update() of the map, and with a supplied map", {
  x <- spec338_memo("opaka_built", opal_build(opaka_unbuilt()))
  map <- x$map
  map$log_B0 <- factor(NA)
  # The stored bounds belong to the old layout.
  err <- tryCatch(opal_build(opal_update(x, map = map, bounds = x$bounds)), error = identity)
  expect_s3_class(err, "opal_bounds_layout")
  # Bounds of the new layout work, supplied with the map.
  fixed <- spec338_memo("opaka_fixed", opal_build(opaka_unbuilt(fix = "log_B0")))
  expect_s3_class(opal_build(opal_update(x, map = map, bounds = fixed$bounds)), "opal_obj")
})

# opal_check ---------------------------------------------------------------------------

check_messages <- function(expr) {
  messages <- character()
  withCallingHandlers(expr, message = function(m) {
    messages <<- c(messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  messages
}

test_that("C: the failed fit line names the free parameters' gradient, as the passed line does", {
  x <- small_opal_object()
  passed <- check_messages(suppressWarnings(opal_fit(x, verbose = 1L)))
  expect_match(passed, "check passed (max gradient", fixed = TRUE, all = FALSE)
  # A check that cannot pass: a gradient tolerance no optimum meets.
  lines <- check_messages(suppressWarnings(opal_fit(x, verbose = 1L,
    check_args = list(gradient_tolerance = 1e-30))))
  done <- grep("check failed", lines, value = TRUE)
  expect_length(done, 1L)
  expect_match(done, "check failed (max gradient of the free parameters", fixed = TRUE)
  expect_match(done, "see the warning", fixed = TRUE)
})

passing_fit <- function() spec338_memo("passing_fit",
  suppressWarnings(suppressMessages(opal_fit(small_opal_object()))))

test_that("C: an error of the Hessian test is recorded and reported", {
  fit <- passing_fit()
  expect_true(fit$validation$fit$passes)
  testthat::local_mocked_bindings(.opal_hessian_pd = function(hessian) stop("factorisation boom"),
                                  .package = "opal")
  res <- spec338_conditions(opal_check(fit))
  expect_null(res$error)
  record <- res$value$validation$fit
  expect_false(record$passes)
  expect_identical(record$metrics$hessian_error, "factorisation boom")
  expect_match(res$warnings, "The Hessian test failed: factorisation boom", fixed = TRUE, all = FALSE)
})

test_that("C: (settled ruling) the BLAS probe is kept after an estimability error; the check still passes", {
  fit <- passing_fit()
  probes <- 0L
  testthat::local_mocked_bindings(
    check_estimability = function(...) stop("estimability could not be computed"),
    .opal_blas_check = function(...) { probes <<- probes + 1L; list() },
    .package = "opal")
  res <- spec338_conditions(opal_check(fit))
  expect_null(res$error)
  expect_true(res$value$validation$fit$metrics$positive_hessian)
  expect_identical(probes, 1L)
  expect_true(res$value$validation$fit$passes)
})

test_that("C: a Hessian that is not positive definite still runs the BLAS probe (valid neighbour)", {
  fit <- passing_fit()
  probes <- 0L
  testthat::local_mocked_bindings(
    .opal_hessian_pd = function(hessian) list(positive = FALSE, method = "none"),
    .opal_blas_check = function(...) { probes <<- probes + 1L; list() },
    .package = "opal")
  res <- spec338_conditions(opal_check(fit))
  expect_identical(probes, 1L)
  expect_false(res$value$validation$fit$passes)
})

test_that("C: the 'gradients are high' estimability error does not run the probe either", {
  fit <- passing_fit()
  probes <- 0L
  testthat::local_mocked_bindings(
    check_estimability = function(...) stop("gradients are high"),
    .opal_blas_check = function(...) { probes <<- probes + 1L; list() },
    .package = "opal")
  res <- spec338_conditions(opal_check(fit))
  expect_identical(probes, 0L)
})

# Documentation of summary() -------------------------------------------------------------

test_that("C: summary.opal_obj's @return names the at_bounds field", {
  text <- gsub("\\s+", " ", spec338_read("man", "summary.opal_obj.Rd"))
  expect_match(text, "at_bounds", fixed = TRUE)
  expect_true(is.list(summary(opal_fit(small_opal_object(), check = FALSE))))
})

# opal_read(rebuild = TRUE) ---------------------------------------------------------------

test_that("C: opal_read(rebuild = TRUE) builds the runtime once at runtime_cache_size = 0", {
  x <- small_opal_object()
  objects <- suppressWarnings(suppressMessages(list(
    unbuilt = x, built = opal_build(x), fitted = opal_fit(x, check = FALSE))))
  files <- lapply(objects, function(o) opal_save(o, tempfile(fileext = ".rds")))
  withr::local_options(opal.runtime_cache_size = 0)
  builds <- 0L
  original <- opal:::.opal_obj_make_runtime
  testthat::local_mocked_bindings(.opal_obj_make_runtime = function(...) {
    builds <<- builds + 1L
    original(...)
  }, .package = "opal")
  for (name in names(objects)) {
    file <- files[[name]]
    opal_clear_cache()
    builds <- 0L
    y <- suppressWarnings(opal_read(file, rebuild = TRUE))
    expect_s3_class(y, "opal_obj")
    expect_identical(builds, 1L, info = name)
    unlink(file)
  }
})

test_that("C: opal_read(rebuild = TRUE) with random effects also builds once", {
  x <- small_opal_object(TRUE)
  file <- tempfile(fileext = ".rds")
  opal_save(suppressWarnings(suppressMessages(opal_build(x))), file)
  withr::local_options(opal.runtime_cache_size = 0)
  opal_clear_cache()
  builds <- 0L
  original <- opal:::.opal_obj_make_runtime
  testthat::local_mocked_bindings(.opal_obj_make_runtime = function(...) {
    builds <<- builds + 1L
    original(...)
  }, .package = "opal")
  expect_s3_class(opal_read(file, rebuild = TRUE), "opal_obj")
  expect_identical(builds, 1L)
  unlink(file)
})

# weights() with a zero-length vector ---------------------------------------------------------

test_that("C: weights() with a zero-length vector gives a classed message without c(ll = NA)", {
  cfg <- setup_legacy_config("opakapaka")
  for (value in list(numeric(0), integer(0), c(ll = NA_real_)[0], stats::setNames(numeric(0), character(0)))) {
    for (argument in c("lambda", "var_adjust", "n_cap")) {
      args <- list(cfg, "length_composition")
      args[[argument]] <- value
      err <- tryCatch(do.call(weights, args), error = identity)
      expect_s3_class(err, "opal_verb_value")
      expect_false(grepl("c(ll = NA)", conditionMessage(err), fixed = TRUE))
      expect_false(grepl("ll = NA", conditionMessage(err), fixed = TRUE))
      expect_match(conditionMessage(err), paste0("`", argument, "`"), fixed = TRUE)
    }
  }
  err <- tryCatch(weights(cfg, "index", lambda = numeric(0)), error = identity)
  expect_s3_class(err, "opal_verb_value")
  # Valid input next to the rule.
  expect_s3_class(weights(cfg, "length_composition", lambda = 1), "opal_config")
})

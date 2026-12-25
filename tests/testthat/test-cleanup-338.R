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
  # A legacy fit optimised with -Inf catch: its estimates belong to the invalid
  # data, so the printed route rebuilds the model unfitted and fits it again.
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  cell <- c(3L, 1L, 1L)
  expect_gt(data$catch_obs_ysf[matrix(cell, 1L)], 0)
  good <- data$catch_obs_ysf[matrix(cell, 1L)]
  data$catch_obs_ysf[matrix(cell, 1L)] <- -Inf
  obj <- suppressWarnings(RTMB::MakeADFun(cmb(opal_model, data), inputs$parameters,
                                          map = inputs$map, silent = TRUE))
  opt <- list(par = obj$par, objective = obj$fn(obj$par), convergence = 0L, message = "")
  fit <- opal_fit(data = data, obj = obj, opt = opt,
                  bounds = list(lower = stats::setNames(rep(-Inf, length(obj$par)), names(obj$par)),
                                upper = stats::setNames(rep(Inf, length(obj$par)), names(obj$par))))
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  save_opal_fit(fit, file)
  for (call in list(quote(opal_read(file)), quote(opal_from_fit(fit)),
                    quote(opal_save(fit, tempfile(fileext = ".rds"))))) {
    err <- expect_error(eval(call), class = "opal_data_catch_invalid")
    message <- conditionMessage(err)
    expect_false(grepl("opal_update(x, data", message, fixed = TRUE))
    expect_false(grepl("save_opal_fit", message, fixed = TRUE))
    expect_match(message, "estimates belong to the invalid catch", fixed = TRUE)
    # From a file, `x` is what readRDS() gives.
    expect_identical(grepl("where `x` is `readRDS(file)`", message, fixed = TRUE),
                     identical(call, quote(opal_read(file))))
  }
  # The printed code runs on the fit with the cell corrected (not to its old
  # value: a different catch), and the model fits again.
  code <- sub("^.*e\\.g\\. `(.*)`, and fit it again.*$", "\\1", message)
  expect_false(identical(code, message))
  x <- fit
  x$data$catch_obs_ysf[matrix(cell, 1L)] <- good * 0.5
  env <- new.env()
  env$x <- x
  eval(parse(text = code), envir = env)
  expect_s3_class(env$obj, "opal_obj")
  refit <- suppressWarnings(suppressMessages(opal_fit(env$obj, check = FALSE)))
  expect_identical(refit$fit$opt$convergence, 0L)
  expect_false(isTRUE(all.equal(refit$fit$opt$objective, fit$opt$objective)))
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

test_that("cpu_models follows the last full run and the subset runs after it (round 2, S3)", {
  full <- benchmark_updated_metadata(
    list(git_sha = "older", cpu = "AMD", measurement_runs = list(list(git_sha = "older", cpu = "AMD"))),
    list(git_sha = "full", cpu = "Intel"), subset = FALSE)
  expect_identical(full$cpu_models, "Intel")
  sub <- benchmark_updated_metadata(full, list(git_sha = "sub", cpu = "Intel", cases = "opaka_fn"),
                                    subset = TRUE)
  expect_identical(sub$cpu_models, "Intel")
  mixed <- benchmark_updated_metadata(sub, list(git_sha = "sub2", cpu = "AMD", cases = "opaka_fn"),
                                      subset = TRUE)
  expect_identical(mixed$cpu_models, c("Intel", "AMD"))
  # No run records a CPU: a stale entry is dropped by a full run, kept by none.
  stale <- list(git_sha = "old", cpu_models = "AMD", measurement_runs = list(list(git_sha = "old")))
  expect_null(benchmark_updated_metadata(stale, list(git_sha = "full"), subset = FALSE)$cpu_models)
})

test_that("default parameters are resolved after opal_update(data = ) and sized to the data (round 2 S2; Gemini S1)", {
  x <- opal_obj(opal_baseline_data, model = "baseline")
  d <- x$data
  expect_gt(d$n_index, 1L)
  d$cpue_data <- d$cpue_data[d$cpue_data$index == 1L, ]
  d$n_index <- 1L
  # Default parameters are discarded by the update, not checked against the data.
  y <- opal_update(x, data = d)
  expect_null(y$parameters)
  # Resolved at build, they are sized to the engine's index count (the first
  # value recycled); supplied parameters are checked as before.
  p <- get_parameters(data = opal_baseline_data, model = "baseline")
  expect_gt(length(p$log_cpue_q), 1L)
  sized <- opal:::.opal_size_default_index_q(d, p)
  expect_identical(sized$log_cpue_q, rep(p$log_cpue_q[[1L]], 1L))
  longer <- opal:::.opal_size_default_index_q(list(n_index = 3L), list(log_cpue_q = c(-1, -2)))
  expect_identical(longer$log_cpue_q, rep(-1, 3L))
  same <- list(log_cpue_q = c(-1, -2))
  expect_identical(opal:::.opal_size_default_index_q(list(n_index = 2L), same), same)
  expect_error(opal_update(x, parameters = within(p, log_cpue_q <- rep(0, 3L))),
               class = "opal_obj_index_q_length")
})

test_that("the default parameters of a data list cut to one index build with one q, each with a gradient (Gemini S1)", {
  skip_unless_extended() # builds the baseline runtime (about 20 s)
  x <- opal_obj(opal_baseline_data, model = "baseline")
  d <- x$data
  d$cpue_data <- d$cpue_data[d$cpue_data$index == 1L, ]
  d$n_index <- 1L
  built <- opal_build(opal_update(x, data = d))
  expect_length(built$parameters$log_cpue_q, 1L)
  runtime <- opal_rtmb(built, fresh = TRUE)
  gradient <- runtime$gr(runtime$par)
  expect_true(all(abs(gradient[grepl("log_cpue_q", names(runtime$par))]) > 0))
})

test_that("a data list without n_index counts one index, as the engine does (Gemini B2)", {
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  data$n_index <- NULL
  data$cpue_data <- data$cpue_data[data$cpue_data$index == 1L, ]
  p <- inputs$parameters
  p$log_cpue_q <- numeric(0)
  err <- expect_error(opal_obj(data, p, inputs$map), class = "opal_obj_index_q_length")
  expect_match(conditionMessage(err), "the model has 1 index (`data$n_index` is not set)", fixed = TRUE)
  p$log_cpue_q <- rep(0, 3L)
  expect_error(opal_obj(data, p, inputs$map), class = "opal_obj_index_q_length")
  # One value is fine, and so is a bundled model's wcpo_bet layout.
  p$log_cpue_q <- 0
  expect_s3_class(opal_obj(data, p, inputs$map), "opal_obj")
  w <- wcpo_bet_parameters
  w$log_cpue_q <- rep(0, length(w$log_cpue_q) + 2L)
  expect_error(suppressMessages(suppressWarnings(
    opal_obj(wcpo_bet_data, w, get_map(wcpo_bet_parameters)))), class = "opal_obj_index_q_length")
})

test_that("bounds whose upper names are reversed are a classed layout error (Gemini S2)", {
  inputs <- opaka_quickstart_inputs()
  x <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
  lower <- x$bounds$lower
  upper <- x$bounds$upper
  expect_gt(length(upper), 1L)
  err <- expect_error(opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map,
                                          bounds = list(lower = lower, upper = rev(upper)))),
                      class = "opal_bounds_layout")
  expect_match(conditionMessage(err), "not ordered like the estimated parameters", fixed = TRUE)
  # No parentheses when there is nothing to list.
  empty <- tryCatch(opal:::.opal_normalize_bounds(list(lower = 1, upper = 2), numeric(0)),
                    error = identity)
  expect_s3_class(empty, "opal_bounds_layout")
  expect_match(conditionMessage(empty), "has 0 estimated parameters\\. Give bounds")
})

test_that("a plot of an unbuilt object still refuses NA and +Inf catch, and only lets -Inf through (Gemini DQ1)", {
  x <- stored_inf_fit()
  y <- unclass(x)
  edited <- function(value) {
    y$data$catch_obs_ysf[2, 1, 2] <- value
    y$identity <- opal:::.opal_obj_identity(y)
    structure(y, class = class(x))
  }
  for (value in c(NA, NaN, Inf)) {
    expect_error(opal:::.opal_build(edited(value), catch = FALSE), class = "opal_data_catch_invalid")
  }
  expect_s3_class(opal:::.opal_build(x, catch = FALSE), "opal_obj")
})

test_that("the legacy remedy offers your own starting parameters (Gemini DQ2)", {
  text <- opal:::.opal_catch_remedies[["fit"]]
  expect_match(text, "use your own starting parameters", fixed = TRUE)
})

test_that("two entries naming one supported argument are refused by opal_obj() (Gemini DQ3)", {
  x <- small_opal_object()
  err <- expect_error(opal_obj(x$data, x$parameters, x$map, makeadfun_args = list(r = TRUE, ri = FALSE)),
                      "names `ridge.correct` more than once (r, ri)", fixed = TRUE)
})

test_that("an inert entry that is a prefix of several dropped arguments says so in the plural (Gemini N4)", {
  x <- small_opal_object()
  y <- unclass(x)
  y$makeadfun_args <- list(intern = TRUE, integrate = list(), i = 1)
  y$identity <- opal:::.opal_obj_identity(y)
  y <- structure(y, class = class(x))
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(list(format = "opal_obj", version = 1L, object = y,
               checksum = opal:::.opal_obj_hash(y)), file)
  message <- conditionMessage(expect_error(opal_read(file), "cannot set"))
  expect_match(message, "once those are dropped", fixed = TRUE)
})

test_that("a first baseline run starts its history and names its CPU (Gemini S4)", {
  first <- benchmark_updated_metadata(NULL, list(git_sha = "a", cpu = "AMD"), subset = TRUE)
  expect_identical(first$cpu_models, "AMD")
  expect_identical(vapply(first$measurement_runs, `[[`, "", "git_sha"), "a")
})

test_that("a full baseline run names only its own CPU models (N5)", {
  previous <- list(git_sha = "full", measurement_runs = list(list(git_sha = "older", cpu = "AMD")))
  full <- benchmark_updated_metadata(previous, list(git_sha = "new", cpu = "Intel"), subset = FALSE)
  expect_identical(full$cpu_models, "Intel")
})

test_that("a stored object or legacy fit with duplicate abbreviations still reads and gets the advice (round 3, F1)", {
  # r and ri both name ridge.correct and no entry is unsupported: reading works
  # (a warning carries the recovery advice), inspection works, the printed
  # snippet runs; only a build would fail.
  x <- small_opal_object()
  y <- unclass(x)
  y$makeadfun_args <- list(r = TRUE, ri = FALSE)
  y$identity <- opal:::.opal_obj_identity(y)
  y <- structure(y, class = class(x))
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(list(format = "opal_obj", version = 1L, object = y,
               checksum = opal:::.opal_obj_hash(y)), file)
  warned <- character()
  read <- withCallingHandlers(opal_read(file), warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_s3_class(read, "opal_obj")
  expect_s3_class(summary(read), "summary.opal_obj")
  expect_length(warned, 1L)
  expect_match(warned, "names `ridge.correct` more than once (r, ri)", fixed = TRUE)
  expect_match(warned, "reads, but its runtime cannot be built", fixed = TRUE)
  expect_warning(opal_read(file), class = "opal_makeadfun_args_duplicate")
  expect_no_warning(suppressWarnings(opal_read(file), classes = "opal_makeadfun_args_duplicate"))
  code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", warned)
  expect_false(identical(code, warned))
  env <- new.env()
  env$file <- file
  eval(parse(text = code), envir = env)
  expect_s3_class(env$x, "opal_obj")
  expect_false(any(c("r", "ri") %in% names(env$x$makeadfun_args)))
  # A legacy fit is rebuilt on conversion, which fails as before: the advice
  # comes first, as a warning, and its snippet runs.
  fit <- make_opal_fit_fixture()
  fit$makeadfun_args <- list(r = TRUE, ri = FALSE)
  fit$runtime_id <- opal:::.opal_fit_runtime_id(fit)
  warned <- character()
  err <- withCallingHandlers(
    expect_error(opal_from_fit(fit), "matched by multiple actual arguments"),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_length(warned, 1L)
  expect_match(warned, "The fit cannot be converted with opal_from_fit()", fixed = TRUE)
  code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", warned)
  env <- new.env()
  env$x <- fit
  eval(parse(text = code), envir = env)
  expect_s3_class(env$x, "opal_obj")
  # New objects are still refused.
  expect_error(opal_obj(x$data, x$parameters, x$map, makeadfun_args = list(r = TRUE, ri = FALSE)),
               "more than once", fixed = TRUE)
  expect_error(opal_update(x, makeadfun_args = list(r = TRUE, ri = FALSE)),
               "more than once", fixed = TRUE)
})

test_that("a supplied map for default parameters sized to fewer indices is a classed error naming the map (round 3, F2)", {
  d <- opal_baseline_data
  d$cpue_data <- d$cpue_data[d$cpue_data$index == 1L, ]
  d$n_index <- 1L
  x <- opal_obj(d, map = opal_baseline_map, model = "baseline")
  err <- expect_error(opal_build(x), class = "opal_obj_index_q_length")
  expect_match(conditionMessage(err), "`map$log_cpue_q` has length", fixed = TRUE)
  expect_match(conditionMessage(err), "sized to the model's 1 index", fixed = TRUE)
})

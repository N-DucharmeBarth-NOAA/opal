# The object of the new engine (#301, R/opal-object-v7.R), beside the tests from the
# specification (test-spec-301-*.R, whose helper has the models).

v7_config <- function(...) s301_config(estimate = c("B0", "catchability"), ...)

# Bounds ---------------------------------------------------------------------------------

test_that("the bounds are those of the first element of each level, in the tape's order (#301)", {
  inputs <- list(
    parameters = list(a = 1:2, r = 1:3, b = c(10, 20, 30, 40, 30), z = 5),
    # The levels of `b` are out of order, one is shared by elements 3 and 5, element 2 is fixed.
    map = list(b = factor(c("2", NA, "1", "3", "1"), levels = c("1", "2", "3")), z = factor(NA)),
    random = "r")
  n <- lengths(inputs$parameters)
  bounds <- data.frame(parameter = rep(names(n), n), position = sequence(n), lower = 0, upper = 0)
  bounds$lower <- as.numeric(-seq_len(nrow(bounds)))
  bounds$upper <- seq_len(nrow(bounds)) + 100
  # Nothing may depend on the order of the rows.
  inputs$bounds <- bounds[rev(seq_len(nrow(bounds))), ]
  row <- function(parameter, position) which(bounds$parameter == parameter &
                                               bounds$position == position)
  k <- c(row("a", 1), row("a", 2), row("b", 3), row("b", 1), row("b", 4))
  got <- .opal_optimiser_bounds(inputs)
  expect_identical(unname(got$lower), as.numeric(-k))
  expect_identical(unname(got$upper), as.numeric(k + 100))
  # The tape's own order, from RTMB.
  tape <- RTMB::MakeADFun(function(p) sum(p$a^2) + sum(p$r^2) + sum(p$b^2) + p$z,
                          inputs$parameters, map = inputs$map, random = "r", silent = TRUE)
  expect_identical(names(got$lower), .opal_expand_parameter_names(names(tape$par)))
  expect_equal(unname(tape$par), c(1, 2, 30, 10, 40))
})

test_that("a start outside its bounds is an error of the build (#301)", {
  x <- s301_object(v7_config())
  expect_identical(names(x$bounds$lower), c("log_B0", "log_cpue_q"))
  x$bounds$lower[["log_cpue_q"]] <- 0.5
  x <- .opal_obj_seal(x)
  expect_error(s301_quiet(opal_build(x)), "outside the bounds")
})

test_that("a start that is not finite is an error that names the start (#301)", {
  x <- s301_object(v7_config())
  # The square of the residual is too large for a number.
  x$parameters$log_cpue_q <- 1e200
  x$bounds$upper[["log_cpue_q"]] <- 1e201
  error <- expect_error(s301_quiet(opal_build(.opal_obj_seal(x))), class = "opal_start_not_finite")
  expect_match(conditionMessage(error), "B0")
  # The calendar for such messages is that of the configuration.
  expect_identical(.opal_plot_meta(x)$calendar$step, x$config$calendar$step)
})

# Tape -----------------------------------------------------------------------------------

test_that("a tape with another map keeps the constants of the object (R9)", {
  cfg <- s301_lognormal(s301_lognormal(v7_config(), "B0", 800, 0.5), "catchability", 2, 0.3)
  x <- s301_object(setting(cfg, "prior_mapped_only", TRUE))
  # B0 is held, as by a phase or a profile. Its prior still counts.
  map <- x$map
  map$log_B0 <- factor(NA)
  tape <- .opal_make_tape(x, x$parameters, map, character(), silent = TRUE)
  expect_identical(names(tape$par), "log_cpue_q")
  prior <- -dnorm(log(660), log(800), 0.5, log = TRUE) - dnorm(0.2, log(2), 0.3, log = TRUE)
  expect_equal(tape$report(0.2)$objective_terms$prior, prior, tolerance = 1e-12)
  # The map in the inputs is that of the tape: simulate() reads it.
  inputs <- .opal_engine_inputs_at(x, x$parameters, map, character())
  expect_identical(inputs$map, map)
  expect_identical(inputs$priors, x$engine_inputs$priors)
})

test_that("an imported model gives 0.2.0's objective and gradient through the object (#301)", {
  cfg <- setup_legacy_config("opakapaka")
  build <- function(engine) engine_quiet(opal_build(opal_obj(opal_setup(cfg, engine = engine))))
  old <- build("0.2.0")
  new <- build("event_walk")
  r_old <- opal_rtmb(old)
  r_new <- opal_rtmb(new)
  # Matched by name and element, never by position (design section 2).
  at <- match(names(new$bounds$lower), names(old$bounds$lower))
  expect_false(anyNA(at))
  expect_length(at, length(r_old$par))
  expect_equal(unname(r_new$par), unname(r_old$par[at]), tolerance = 1e-12)
  expect_equal(unname(new$bounds$lower), unname(old$bounds$lower[at]), tolerance = 1e-12)
  expect_equal(unname(new$bounds$upper), unname(old$bounds$upper[at]), tolerance = 1e-12)
  set.seed(301)
  for (p in list(r_old$par, r_old$par + runif(length(r_old$par), -0.02, 0.02))) {
    expect_equal(as.numeric(r_new$fn(p[at])), as.numeric(r_old$fn(p)), tolerance = 1e-10)
    expect_equal(as.numeric(r_new$gr(p[at])), as.numeric(r_old$gr(p))[at], tolerance = 1e-7)
  }
})

# Identity -------------------------------------------------------------------------------

test_that("a hash that was kept is that of the value (#301)", {
  a <- list(x = c(0, 1), y = "a")
  hash <- function(x) .opal_obj_hash(.opal_one_form(x))
  expect_identical(.opal_obj_hash_kept(a), hash(a))
  # What is asked for after another value, and values that `==` calls equal.
  for (b in list(list(x = c(0, 1), y = "b"), list(x = c(-0, 1), y = "a"), list(x = 0:1, y = "a"),
                 list(y = "a", x = c(0, 1)), a)) {
    expect_identical(.opal_obj_hash_kept(b), hash(b))
  }
  expect_false(identical(.opal_obj_hash_kept(list(-0)), .opal_obj_hash_kept(list(0))))
  for (i in 1:10) .opal_obj_hash_kept(i)
  expect_lte(length(.opal_hash_state$kept), 4L)
})

test_that("values that identical() calls equal have one hash (#301)", {
  # Else a kept hash could be another than the one that a new session finds.
  a <- data.frame(x = c(1, 2, 3), name = "caf\u00e9")
  rows <- a
  attr(rows, "row.names") <- c(1L, 2L, 3L)
  text <- a
  text$name <- iconv(a$name, "UTF-8", "latin1")
  expect_identical(Encoding(text$name[1]), "latin1")
  for (b in list(rows, text)) {
    expect_true(identical(a, b))
    expect_identical(.opal_obj_hash(.opal_one_form(list(b))), .opal_obj_hash(.opal_one_form(list(a))))
  }
  expect_identical(.opal_one_form(list(a = NULL, b = factor("x"), m = diag(2))),
                   list(a = NULL, b = factor("x"), m = diag(2)))
})

test_that("the table of outputs, the phases and the import's record are outside the identity (R5)", {
  x <- s301_object(v7_config())
  target <- function(x) .opal_obj_identity(x)$target
  y <- x
  y$config$outputs <- y$config$outputs[-1, ]
  expect_identical(target(y), target(x))
  # The hash of the table is beside the identity and does see it.
  expect_identical(x$configuration$outputs_id, .opal_obj_hash(x$config$outputs))
  expect_false(identical(.opal_obj_hash(y$config$outputs), x$configuration$outputs_id))
  y$config$legacy <- list(anything = 1)
  y$config$parameters$origin <- "user"
  y$config$parameters$phase <- 1L
  expect_identical(target(y), target(x))
  y$config$settings$value[[1]] <- "another"
  expect_false(identical(target(y), target(x)))
})

test_that("changed arguments of MakeADFun() are another model, which is not built (#301)", {
  x <- s301_quiet(opal_build(s301_object(v7_config())))
  y <- opal_update(x, makeadfun_args = list(inner.method = "BFGS"))
  expect_false(identical(y$identity$target, x$identity$target))
  expect_null(y$build)
  # What else can change leaves the object built, and in place in the cache.
  z <- opal_update(x, control = list(iter.max = 5), metadata = list(label = "a"),
                   phases = list(log_B0 = 2))
  expect_identical(z$identity, x$identity)
  expect_identical(z$build, x$build)
  expect_identical(z$config, x$config)
})

test_that("an update that is refused names every argument (R6)", {
  x <- s301_object(v7_config())
  error <- tryCatch(opal_update(x, map = NULL, bounds = NULL), error = identity)
  expect_s3_class(error, "opal_update_configured")
  expect_setequal(error$argument, c("map", "bounds"))
  expect_match(conditionMessage(error), "estimate = ", fixed = TRUE)
  expect_match(conditionMessage(error), "upper = ", fixed = TRUE)
})

# Signature ------------------------------------------------------------------------------

test_that("a change of any function of the engine changes the signature (#301)", {
  signature <- .opal_engine_signature_now()
  expect_identical(.opal_engine_signature(), signature)
  expect_identical(s301_object(v7_config())$model$signature, signature)
  changed <- function(...) {
    testthat::local_mocked_bindings(..., .package = "opal")
    !identical(.opal_engine_signature_now(), signature)
  }
  other <- function(f) {
    body(f) <- call("{", body(f), 1)
    f
  }
  # Reached by calls, by the registry of forms, and passed to another function.
  expect_true(changed(.opal_harvest_cap = other(.opal_harvest_cap)))
  expect_true(changed(sel_logistic = other(sel_logistic)))
  expect_true(changed(.growth_richards = other(.growth_richards)))
  # From the table of likelihoods, which holds the functions themselves.
  likelihoods <- .opal_composition_likelihoods
  likelihoods$dirichlet$density <- other(likelihoods$dirichlet$density)
  expect_true(changed(.opal_composition_likelihoods = likelihoods))
  # A form that is given as a function, as a user's will be (#384).
  forms <- .opal_forms
  forms$selectivity_length$forms$logistic$engine <- other(sel_logistic)
  expect_true(changed(.opal_forms = forms))
  # Not by code that the engine does not use, nor by how R writes numbers.
  expect_false(changed(opal_model = other(opal_model), priors = other(priors)))
  withr::local_options(scipen = 9, digits = 3, width = 40, OutDec = ",")
  expect_identical(.opal_engine_signature_now(), signature)
})

test_that("the signature finds what codetools finds, and knows every table (#301)", {
  skip_if_not_installed("codetools")
  opal <- asNamespace("opal")
  code <- .opal_reached_functions(c(list(.opal_engine_objective = .opal_engine_objective),
                                    .opal_engine_form_functions(),
                                    .opal_engine_density_functions()))
  own <- function(names) names[vapply(names, exists, TRUE, envir = opal, inherits = FALSE)]
  used <- lapply(code, codetools::findGlobals, merge = FALSE)
  names <- own(unique(unlist(used)))
  is_function <- vapply(names, exists, TRUE, envir = opal, mode = "function", inherits = FALSE)
  expect_identical(setdiff(names[is_function], names(code)), character())
  # Objects that are no functions. A new table with functions needs a line in
  # .opal_engine_signature_now(); .opal_index_shift is for residuals only.
  expect_setequal(names[!is_function],
                  c(".opal_forms", ".opal_composition_likelihoods", ".opal_index_shift"))
})

test_that("an object that was made with another version of the engine warns (#301)", {
  x <- s301_object(v7_config())
  x$model$signature <- "another"
  x <- .opal_obj_seal(x)
  expect_warning(.opal_obj_compatible(x), "checksum differs")
  x$model$scientific_version <- "opal_model_contract_v8"
  expect_error(.opal_obj_compatible(x), "different scientific model contract")
})

# Saving and reading ---------------------------------------------------------------------

# `x`, built, with `par` as a stored optimum: opal_fit() comes with part B2.
v7_fitted <- function(x, par) {
  r <- opal_rtmb(x, fresh = TRUE)
  # `par` is the best point, whatever was evaluated before.
  r$env$value.best <- Inf
  names(par) <- names(r$par)
  objective <- as.numeric(r$fn(par))
  x$fit$opt <- list(par = par, objective = objective,
                    convergence = 0L)
  x$fit$last_par_best <- r$env$last.par.best
  x$fit$parameters <- r$env$parList(par = r$env$last.par.best)
  .opal_obj_seal(x)
}

test_that("a stored fit is rebuilt and compared, as a fit of 0.2.0 (#301)", {
  x <- v7_fitted(s301_quiet(opal_build(s301_object(v7_config()))), c(log(700), 0.1))
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  opal_clear_cache()
  y <- opal_read(file, rebuild = TRUE)
  expect_identical(y$fit, x$fit)
  by_hand <- s301_joint(rec_lambda = 0)(list(log_B0 = log(700), log_cpue_q = 0.1,
                                             rdev_y = rep(0, 5)))
  expect_equal(y$fit$opt$objective, by_hand, tolerance = 1e-9)
  expect_equal(as.numeric(opal_rtmb(y)$fn(c(log(700), 0.1))), by_hand, tolerance = 1e-9)
  # Another stored objective is not that of the model.
  x$fit$opt$objective <- by_hand + 0.1
  opal_save(.opal_obj_seal(x), file, overwrite = TRUE)
  expect_error(opal_read(file, rebuild = TRUE), "differs from the saved fitted objective")
})

test_that("an inner optimisation that fails at a stored optimum is named (#301)", {
  x <- s301_object(v7_config())
  x$fit$opt <- list(par = 1)
  runtime <- list(env = list(random = 1L), fn = function(p) {
    try(stop("Newton dropout", call. = FALSE), silent = TRUE)
    NaN
  })
  error <- expect_error(.opal_stored_objective(runtime, x), class = "opal_inner_failed")
  expect_match(conditionMessage(error), "Newton dropout", fixed = TRUE)
  # 0.2.0's objects keep their path.
  expect_identical(.opal_stored_objective(runtime, list(fit = x$fit)), NaN)
})

test_that("an import whose record holds a pointer can be stored (#301)", {
  cfg <- v7_config()
  cfg$legacy <- list(a = 1, layout = list(names = "b", problems = new.env()))
  x <- s301_object(cfg)
  expect_identical(x$config$legacy, list(a = 1, layout = list(names = "b")))
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  expect_identical(opal_read(file)$config, x$config)
})

# Setup ----------------------------------------------------------------------------------

test_that("with the new engine setup says what that engine does (#301)", {
  # Two prior rows on one value that three deviations share: 0.2.0 counts both.
  cfg <- s301_config(estimate = c("B0", "recruitment_deviation"))
  k <- which(cfg$parameters$parameter == "recruitment_deviation")[1:2]
  cfg$parameters$share[k] <- "tied"
  cfg$parameters$prior[k[1]] <- "normal"
  cfg$parameters$prior_par1[k[1]] <- 0
  cfg$parameters$prior_par2[k[1]] <- 1
  expect_no_error(s301_setup(cfg, "0.2.0"))
  expect_error(s301_setup(cfg), class = "opal_setup_share_conflict")
})

test_that("a penalty that counts less than 1 is warned about, as on 0.2.0's engine (#301)", {
  cfg <- weights(v7_config(), "penalty", lambda = 0.5)
  for (engine in c("0.2.0", "event_walk")) {
    setup <- s301_setup(cfg, engine)
    expect_warning(opal_obj(setup), "penalty lambda below 1")
  }
})

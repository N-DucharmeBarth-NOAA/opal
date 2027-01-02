# The object of the new engine (#301, R/opal-object-v7.R), beside the tests from the
# specification (test-spec-301-*.R, whose helper has the models).

v7_config <- function(...) s301_config(estimate = c("B0", "catchability"), ...)

# `x`, built, with `par` as a stored optimum, which need not be one.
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

# The texts of the messages of class opal_<id> that `opal_setup(cfg, engine)` gives.
# The messages of a configuration are kept: many tests ask for them more than once.
v7_said <- local({
  kept <- list()
  function(cfg, id, engine) {
    key <- .opal_obj_hash(list(cfg, engine))
    if (is.null(kept[[key]])) {
      kept[[key]] <<- engine_quiet(opal_setup(cfg, engine = engine))$messages
    }
    kept[[key]]$text[kept[[key]]$id %in% id]
  }
})
# A few years of the samples of a configuration, which its setup reads much faster.
v7_few_samples <- function(cfg, years = c(1985, 1990, 1995, 2000)) {
  cfg$data$compositions <- cfg$data$compositions[cfg$data$compositions$year %in% years, ]
  cfg$data <- engine_quiet(opal_data(cfg$data))
  cfg
}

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

test_that("bounds of another layout than the tape's stop the build (#301)", {
  x <- s301_object(v7_config())
  x$bounds <- lapply(x$bounds, rev)
  expect_error(s301_quiet(opal_build(.opal_obj_seal(x))), class = "opal_bounds_layout")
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
  # What is not finite, by the names of the new engine's terms.
  expect_match(conditionMessage(error), "Not finite at the start: index.", fixed = TRUE)
  # The start of the configuration, 660 t.
  expect_identical(x$configuration$setup$b0_init, 660)
  expect_match(conditionMessage(error), "B0.*660")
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

test_that("a tape has the parameters and random effects that it is given (#301)", {
  # B0 is held at another value than the start of the object, as by a profile or a fit.
  x <- s301_object(v7_config())
  parameters <- x$parameters
  parameters$log_B0 <- log(900)
  map <- x$map
  map$log_B0 <- factor(NA)
  tape <- .opal_make_tape(x, parameters, map, character(), silent = TRUE)
  by_hand <- s301_joint(rec_lambda = 0)(list(log_B0 = log(900), log_cpue_q = 0.2, rdev_y = rep(0, 5)))
  expect_equal(as.numeric(tape$fn(0.2)), by_hand, tolerance = 1e-9)
  # The joint density of a model with random deviations, as the phases and MCMC use it.
  cfg <- s301_random(s301_config(rec_lambda = 1, estimate = c("catchability",
                                                              "recruitment_deviation")))
  x <- s301_object(cfg)
  expect_length(.opal_make_tape(x, x$parameters, x$map, x$random, silent = TRUE)$par, 1L)
  joint <- .opal_make_tape(x, x$parameters, x$map, character(), silent = TRUE)
  expect_length(joint$par, 6L)
  expect_null(joint$env$random)
})

test_that("the arguments of opal_obj() reach the object and the tape (#301)", {
  x <- s301_quiet(opal_obj(s301_setup(v7_config()), control = list(iter.max = 7),
                           metadata = list(label = "a"),
                           makeadfun_args = list(inner.method = "BFGS")))
  expect_identical(x$control, list(iter.max = 7))
  expect_identical(x$provenance$metadata, list(label = "a"))
  expect_identical(x$makeadfun_args, list(inner.method = "BFGS"))
  expect_identical(opal_rtmb(x, fresh = TRUE)$env$inner.method, "BFGS")
  expect_error(opal_obj(s301_setup(v7_config()), metadata = list("a")), "metadata")
  # Two names that R matches to one argument.
  twice <- list(r = TRUE, ri = TRUE)
  expect_error(opal_obj(s301_setup(v7_config()), makeadfun_args = twice), "ridge.correct")
})

test_that("an imported model gives 0.2.0's objective and gradient through the object (#301)", {
  cfg <- setup_legacy_config("opakapaka")
  build <- function(engine) engine_quiet(opal_build(opal_obj(opal_setup(cfg, engine = engine))))
  old <- build("0.2.0")
  new <- build("event_walk")
  r_old <- opal_rtmb(old)
  r_new <- opal_rtmb(new)
  # Matched by name and element, never by position (design section 2).
  at <- match(names(new$bounds$lower), sub("^rdev_y", "rdev_est", names(old$bounds$lower)))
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

test_that("the kept parts of an identity do not depend on the form in memory (#301)", {
  cfg <- v7_config()
  x <- s301_object(cfg)
  # The table of outputs with row names that `[` leaves behind.
  n <- nrow(cfg$outputs)
  again <- cfg
  again$outputs <- rbind(cfg$outputs, cfg$outputs)[n + seq_len(n), ]
  expect_false(identical(rownames(again$outputs), rownames(cfg$outputs)))
  expect_identical(s301_object(again)$configuration$outputs_id, x$configuration$outputs_id)
  # Text in another encoding in the elements beside the configuration and the inputs.
  text <- function(encoding) {
    x$makeadfun_args <- list(inner.method = iconv("caf\u00e9", "UTF-8", encoding))
    .opal_obj_identity(x)$target
  }
  expect_identical(text("latin1"), text("UTF-8"))
})

test_that("the table of outputs, the phases and the import's record are outside the identity (R5)", {
  x <- s301_object(v7_config())
  target <- function(x) .opal_obj_identity(x)$target
  y <- x
  y$config$outputs <- y$config$outputs[-1, ]
  expect_identical(target(y), target(x))
  # The hash of the table is beside the identity and does see it.
  id <- function(x) .opal_obj_hash(.opal_one_form(.opal_plain_tables(x$config$outputs)))
  expect_identical(id(x), x$configuration$outputs_id)
  expect_false(identical(id(y), x$configuration$outputs_id))
  y$config$legacy <- list(anything = 1)
  y$config$parameters$origin <- "user"
  y$config$parameters$phase <- 1L
  expect_identical(target(y), target(x))
  # Row names, which `[` leaves behind, say nothing of the model.
  y$config$parameters <- rbind(y$config$parameters, y$config$parameters)[
    nrow(y$config$parameters) + seq_len(nrow(y$config$parameters)), ]
  rownames(y$config$data$catch) <- paste("row", seq_len(nrow(y$config$data$catch)))
  expect_false(identical(rownames(y$config$parameters), rownames(x$config$parameters)))
  expect_identical(target(y), target(x))
  y$config$settings$value[[1]] <- "another"
  expect_false(identical(target(y), target(x)))
})

test_that("the class of a table is outside the identity, its columns are not (R5)", {
  plain <- v7_config()
  as_class <- function(cfg, change) {
    tables <- function(x) {
      if (is.data.frame(x)) return(change(x))
      x[] <- lapply(x, function(y) if (is.list(y)) tables(y) else y)
      x
    }
    # The calendar has a class of its own to check.
    for (part in setdiff(names(cfg), c("calendar", "legacy"))) cfg[[part]] <- tables(cfg[[part]])
    cfg$data <- engine_quiet(opal_data(cfg$data))
    cfg
  }
  tibble <- function(x) structure(x, class = c("tbl_df", "tbl", "data.frame"))
  # As the package tibble makes one: with another order of the attributes.
  ordered <- function(x) {
    attributes(x) <- list(class = c("tbl_df", "tbl", "data.frame"),
                          row.names = seq_len(nrow(x)), names = names(x))
    x
  }
  readr <- function(x) {
    x <- tibble(x)
    attr(x, "spec") <- list(cols = list())
    attr(x, "problems") <- new.env()
    class(x) <- c("spec_tbl_df", class(x))
    x
  }
  x <- s301_object(plain)
  for (change in list(tibble, ordered, readr)) {
    y <- s301_object(as_class(plain, change))
    expect_s3_class(y$config$parameters, "tbl_df")
    expect_identical(.opal_obj_identity(y)$target, .opal_obj_identity(x)$target)
    expect_identical(y$configuration$outputs_id, x$configuration$outputs_id)
  }
  # The type of a column, a value, and the order and names of columns are still seen.
  hash <- function(cfg) .opal_obj_hash_kept(.opal_identity_config(cfg))
  changes <- list(
    type = function(x) { x$year <- as.character(x$year); x },
    number = function(x) { x$year <- as.double(x$year); x },
    whole = function(x) { x$year <- as.integer(x$year); x },
    factor = function(x) { x$fleet <- factor(x$fleet); x },
    value = function(x) { x$value[1] <- x$value[1] * (1 + 1e-15); x },
    order = function(x) x[rev(names(x))],
    name = function(x) { names(x)[1] <- "other"; x },
    row = function(x) x[-1, ])
  changed <- vapply(changes, function(change) {
    cfg <- plain
    cfg$data$catch <- change(cfg$data$catch)
    hash(cfg)
  }, "")
  changed <- c(changed, plain = hash(plain))
  # The years are whole or double numbers before, so one of the two changes is none.
  same <- if (is.integer(plain$data$catch$year)) "whole" else "number"
  expect_identical(changed[[same]], changed[["plain"]])
  expect_identical(anyDuplicated(changed[names(changed) != same]), 0L)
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
  # Another start needs no other model; a changed start value can be one.
  text <- tryCatch(opal_update(x, parameters = x$parameters), error = conditionMessage)
  expect_match(text, "opal_fit(x, start = )", fixed = TRUE)
  expect_match(text, "also moves the default prior", fixed = TRUE)
  expect_no_match(conditionMessage(error), "opal_fit(x, start = )", fixed = TRUE)
  expect_error(opal_update(x, data = list()), "Instead, make the configuration again with opal_config()",
               fixed = TRUE)
})

test_that("phases that do not fit the model are refused, as with 0.2.0's engine (#301)", {
  x <- s301_object(v7_config())
  expect_error(opal_update(x, phases = list(nothing = 2)), "phases")
})

test_that("an object changed by hand is refused, with advice that works on it (#301)", {
  x <- s301_object(v7_config())
  x$parameters$log_B0 <- log(700)
  file <- withr::local_tempfile(fileext = ".rds")
  expect_error(opal_save(x, file), "opal_setup()", fixed = TRUE)
  expect_false(file.exists(file))
  expect_error(validate_opal_obj(x), "was modified directly")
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
  # The other properties in that table, and a table without functions.
  likelihoods <- .opal_composition_likelihoods
  likelihoods$dirichlet_multinomial$weighted <- TRUE
  expect_true(changed(.opal_composition_likelihoods = likelihoods))
  spec <- .opal_parameter_spec
  spec$engine_lower[1] <- -99
  expect_true(changed(.opal_parameter_spec = spec))
  # What makes the inputs of a configuration, and what the object takes of them.
  expect_true(changed(.opal_engine_inputs = other(.opal_engine_inputs)))
  expect_true(changed(.opal_engine_scheme = other(.opal_engine_scheme)))
  expect_true(changed(.opal_optimiser_bounds = other(.opal_optimiser_bounds)))
  # Not by code that the engine does not use, nor by how R writes numbers.
  expect_false(changed(opal_model = other(opal_model), priors = other(priors)))
  withr::local_options(scipen = 9, digits = 3, width = 40, OutDec = ",")
  expect_identical(.opal_engine_signature_now(), signature)
})

test_that("the signature finds what codetools finds, and knows every table (#301)", {
  skip_if_not_installed("codetools")
  opal <- asNamespace("opal")
  code <- .opal_reached_code(.opal_engine_code_roots())
  used <- lapply(Filter(is.function, code), codetools::findGlobals, merge = FALSE)
  names <- unique(unlist(used))
  names <- names[vapply(names, exists, TRUE, envir = opal, inherits = FALSE)]
  expect_identical(setdiff(names, names(code)), character())
  # A new table with functions needs a line in .opal_engine_code_roots(). (`.opal_forms`
  # has names of functions, and its line there.)
  has_functions <- function(x) {
    is.function(x) || (is.list(x) && any(vapply(x, has_functions, TRUE)))
  }
  tables <- Filter(function(n) !is.function(opal[[n]]) && has_functions(opal[[n]]), names)
  expect_identical(tables, ".opal_composition_likelihoods")
})

test_that("an object that was made with another version of the engine warns (#301)", {
  x <- s301_object(v7_config())
  x$model$signature <- "another"
  x <- .opal_obj_seal(x)
  expect_warning(.opal_obj_compatible(x), "checksum differs")
})

# An object of a contract that this version of opal does not have.
v7_other_contract <- function() {
  x <- s301_object(v7_config())
  x$model$scientific_version <- "opal_model_contract_v8"
  x$identity <- .opal_obj_identity(x)
  x
}

test_that("another contract is an error that names both (#301)", {
  x <- v7_other_contract()
  both <- "opal_model_contract_v8.*opal_model_contract_v7"
  expect_error(opal_build(x), both)
  # Also when it has other elements than this version knows.
  y <- x
  y$engine_inputs <- NULL
  expect_error(validate_opal_obj(y), both)
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  expect_error(opal_read(file), both)
  expect_warning(z <- opal_read(file, strict = FALSE), both)
  expect_identical(z$config, x$config)
  expect_error(opal_read(file, strict = FALSE, rebuild = TRUE), both)
  # Also when its number has two digits.
  for (version in c("v7", "v8", "v10")) {
    expect_true(.opal_is_v7(list(model = list(
      scientific_version = paste0("opal_model_contract_", version)))))
  }
  expect_false(.opal_is_v7(list(model = list(scientific_version = "opal_model_contract_v6"))))
  # It is of the new engine: no function of 0.2.0's reads it.
  expect_error(project_dynamics(x), class = "opal_engine_unsupported")
  expect_error(plot_cpue(x), both)
  expect_error(opal_fit(x), both)
})

# As written by another version of the engine: the signature differs, and `change` was made to
# the inputs.
v7_of_another_version <- function(change = identity, x = s301_object(v7_config())) {
  x$engine_inputs <- change(x$engine_inputs)
  x$model$signature <- "another"
  .opal_obj_seal(x)
}

test_that("inputs that the engine would make differently now are not used (#301)", {
  changes <- list(
    option_missing = function(e) { e$options$catchability_unit <- NULL; e },
    table_missing = function(e) { e$priors <- NULL; e },
    option_new = function(e) { e$options$added <- TRUE; e },
    value = function(e) { e$options$lambda_penalty <- 1 + 1e-6; e })
  file <- withr::local_tempfile(fileext = ".rds")
  for (name in names(changes)) {
    y <- v7_of_another_version(changes[[name]])
    error <- suppressWarnings(expect_error(opal_build(y), class = "opal_engine_inputs_changed",
                                           info = name))
    expect_match(conditionMessage(error), "opal_setup(x$config, engine = \"event_walk\")",
                 fixed = TRUE)
    # The object can be read without a runtime, and what the message says works.
    opal_save(y, file, overwrite = TRUE)
    expect_warning(z <- opal_read(file), "checksum differs")
    expect_error(suppressWarnings(opal_read(file, rebuild = TRUE)),
                 class = "opal_engine_inputs_changed")
    again <- s301_quiet(opal_build(opal_obj(opal_setup(z$config, engine = "event_walk"))))
    expect_identical(again$identity$target, s301_object(v7_config())$identity$target)
  }
  # The same for a fitted object, and for a start that would be another.
  x <- v7_fitted(s301_quiet(opal_build(s301_object(v7_config()))), c(log(700), 0.1))
  y <- v7_of_another_version(changes$table_missing, x)
  expect_error(suppressWarnings(opal_rtmb(y)), class = "opal_engine_inputs_changed")
  y <- s301_object(v7_config())
  y$parameters$log_B0 <- log(700)
  expect_error(suppressWarnings(opal_build(v7_of_another_version(x = y))),
               class = "opal_engine_inputs_changed")
})

test_that("an object stored without the mark on its parameter list still works (#301)", {
  fit <- v7_fitted(s301_quiet(opal_build(s301_object(v7_config()))), c(log(700), 0.1))
  expect_identical(attr(fit$parameters, "engine"), "event_walk")
  old <- fit
  attr(old$parameters, "engine") <- attr(old$fit$parameters, "engine") <- NULL
  # It is the same model.
  expect_identical(.opal_identity_target_v7(old), .opal_identity_target_v7(fit))
  # As stored by the version before the mark, whose code had another signature.
  old <- v7_of_another_version(x = old)
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(old, file)
  back <- suppressWarnings(opal_read(file, rebuild = TRUE))
  expect_equal(suppressWarnings(opal_report(back)), opal_report(fit))
})

test_that("a corrected builder of the inputs is noticed (#301)", {
  x <- s301_object(v7_config())
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  builder <- .opal_engine_inputs
  with_builder <- function(f, code) {
    testthat::local_mocked_bindings(.opal_engine_inputs = f, .package = "opal")
    # As in a new session, which makes the signature again.
    kept <- .opal_signature_state$value
    on.exit(.opal_signature_state$value <- kept)
    .opal_signature_state$value <- NULL
    opal_clear_cache()
    force(code)
  }
  corrected <- function(cfg) {
    inputs <- builder(cfg)
    inputs$index_obs <- inputs$index_obs + 0.1
    inputs
  }
  suppressWarnings(expect_error(with_builder(corrected, opal_read(file, rebuild = TRUE)),
                                class = "opal_engine_inputs_changed"))
  # Other code with the same result.
  said <- character()
  same <- withCallingHandlers(
    with_builder(function(cfg) c(builder(cfg)), opal_read(file, rebuild = TRUE)),
    warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_identical(unique(said), "The model implementation checksum differs from the saved object.")
  expect_equal(same$build$objective, s301_quiet(opal_build(x))$build$objective)
})

test_that("inputs are compared number by number (#301)", {
  same <- .opal_same_values
  x <- list(a = c(1e6, 1e-9, 0, NA, Inf, -Inf, NaN), b = 1:3, c = factor(c("u", NA)), d = "a",
            e = data.frame(v = c(0.1, 2)), f = NULL)
  expect_true(same(x, x))
  change <- function(name, i, value) {
    x[[name]][i] <- value
    x
  }
  expect_true(same(x, change("a", 1:2, c(1e6, 1e-9) * (1 + 1e-14))))
  # Rounding where the value should be 0, which differs between computers.
  expect_true(same(c(2, 1.7e-16), c(2, 0)))
  expect_true(same(c(2, 1.7e-16), c(2, -4.4e-16)))
  # Also when all numbers of the vector are such rounding, so that the largest is rounding too.
  expect_true(same(0, 1e-30))
  expect_true(same(c(0, 1.7e-16), c(4.4e-16, 0)))
  expect_false(same(0, 1e-13))
  # The smallest scale does not hide a change of a small number.
  expect_false(same(1e-6, 1.00001e-6))
  # A small number next to large ones, and a zero that is no longer one.
  expect_false(same(x, change("a", 2, 1e-5)))
  expect_false(same(x, change("a", 3, 1e-5)))
  # One changed number among many that differ in the last digit, which an average loses.
  many <- rep(1, 1e5)
  last_digit <- many + 4e-16
  expect_true(same(many, last_digit))
  changed <- replace(last_digit, 7L, 1 + 1e-8)
  expect_true(isTRUE(all.equal(many, changed, tolerance = 1e-12)))
  expect_false(same(many, changed))
  # Special values, on either side.
  for (y in list(change("a", 4, NaN), change("a", 4, 0), change("a", 5, 1e300),
                 change("a", 5, -Inf), change("a", 1, Inf), change("a", 1, NA))) {
    expect_false(same(x, y))
    expect_false(same(y, x))
  }
  expect_false(same(x, change("b", 2, 5L)))
  expect_false(same(x, change("c", 2, "u")))
  expect_false(same(factor("u"), factor("u", levels = c("u", "w"))))
  expect_false(same(x, change("d", 1, "b")))
  expect_false(same(x$e, data.frame(w = c(0.1, 2))))
  expect_false(same(x$e, data.frame(v = c(0.1, 2 + 1e-9))))
  expect_false(same(x, x[c("a", "b")]))
  expect_false(same(1:2, c(1, 2)))
})

test_that("a check of the inputs does not repeat the messages of setup (#301)", {
  cfg <- setup_legacy_config("opakapaka")
  rows <- cfg$parameters$parameter == "recruitment_deviation"
  cfg$parameters$random[rows] <- TRUE
  cfg$parameters$lower[rows] <- -3
  expect_length(v7_said(cfg, "setup_legacy_random_bounds", "event_walk"), 1L)
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  expect_no_message(.opal_check_engine_inputs(v7_of_another_version(x = x)))
})

test_that("inputs that are the same are used, with a warning (#301)", {
  x <- s301_quiet(opal_build(s301_object(v7_config())))
  y <- v7_of_another_version()
  expect_warning(y <- opal_build(y), "checksum differs")
  expect_identical(y$build$objective, x$build$objective)
  # Phases are how a model is fitted, not the model.
  z <- opal_update(v7_of_another_version(), phases = list(log_B0 = 2))
  expect_no_error(suppressWarnings(opal_build(z)))
  # An imported model, whose record of the import is not all kept.
  cfg <- setup_legacy_config("opakapaka")
  z <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  expect_no_error(suppressWarnings(opal_build(v7_of_another_version(x = z))))
  # Another computer can have 0 where this one has the rounding of 0: here two prior locations.
  rounding <- function(e) {
    k <- which(e$priors$par1 != 0 & abs(e$priors$par1) < 1e-14)
    expect_gt(length(k), 0)
    e$priors$par1[k] <- 0
    e
  }
  expect_no_error(suppressWarnings(opal_build(v7_of_another_version(rounding, z))))
  # But one observed number changed is refused, also a small change.
  one <- function(e) {
    e$comp_obs[5L] <- e$comp_obs[5L] + 1e-8
    e
  }
  expect_error(suppressWarnings(opal_build(v7_of_another_version(one, z))),
               class = "opal_engine_inputs_changed")
})

test_that("a configuration that this version refuses is named as the cause (#301)", {
  y <- s301_object(v7_config())
  y$config$settings <- y$config$settings[0, ]
  error <- suppressWarnings(expect_error(opal_build(v7_of_another_version(x = y)),
                                         class = "opal_engine_inputs_changed"))
  expect_match(conditionMessage(error), "cannot be made")
})

test_that("inputs are not made again of tables in a later format (#301)", {
  y <- s301_object(v7_config())
  k <- y$config$settings$setting == "config_format"
  y$config$settings$value[k] <- list(.opal_config_format + 1L)
  y <- v7_of_another_version(x = y)
  text <- suppressWarnings(expect_error(opal_build(y), class = "opal_setup_config_format"))
  expect_match(conditionMessage(text), "written by a newer version of opal", fixed = TRUE)
  # As opal_setup() says it.
  setup <- expect_error(opal_setup(y$config, engine = "event_walk"),
                        class = "opal_setup_config_format")
  expect_match(conditionMessage(setup), conditionMessage(text), fixed = TRUE)
})

# Saving and reading ---------------------------------------------------------------------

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
  # Another stored objective is not that of the model. That is no failed inner optimisation.
  x$fit$opt$objective <- by_hand + 0.1
  opal_save(.opal_obj_seal(x), file, overwrite = TRUE)
  error <- expect_error(opal_read(file, rebuild = TRUE), "differs from the saved fitted objective")
  expect_false(inherits(error, "opal_read_inner_failed"))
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

test_that("only the new engine has a class for a failed inner optimisation at the start (#301)", {
  # No value of the random deviations has a finite density with an SD whose square is 0.
  cfg <- s301_random(s301_config(sd = 1e-200, rec_lambda = 1, estimate = c(
    "catchability", "recruitment_deviation")))
  error <- function(engine) {
    tryCatch(s301_quiet(opal_build(s301_object(cfg, engine = engine))), error = identity)
  }
  old <- error("0.2.0")
  new <- error("event_walk")
  expect_identical(class(old), c("simpleError", "error", "condition"))
  expect_s3_class(new, "opal_inner_failed")
  start <- "Initial objective or gradient is not finite: the start evaluation of the random effects"
  expect_match(conditionMessage(old), start, fixed = TRUE)
  expect_match(conditionMessage(new), start, fixed = TRUE)
})

test_that("opal_clear_cache() lets go of the kept hashes too (#301)", {
  s301_object(v7_config())
  expect_gt(length(.opal_hash_state$kept), 0L)
  opal_clear_cache()
  expect_length(.opal_hash_state$kept, 0L)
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

test_that("tables read with readr can be used, and setup holds what the object holds (#301)", {
  # Such a table has a pointer in the attribute "problems", which cannot be saved.
  from_file <- function(x) {
    attr(x, "problems") <- new.env()
    attr(x, "spec") <- list(cols = list())
    class(x) <- c("spec_tbl_df", "tbl_df", "tbl", "data.frame")
    x
  }
  cfg <- v7_config()
  cfg$parameters <- from_file(cfg$parameters)
  cfg$likelihood <- from_file(cfg$likelihood)
  setup <- s301_setup(cfg)
  x <- s301_quiet(opal_obj(setup))
  expect_identical(x$config, setup$config)
  expect_equal(s301_quiet(opal_build(x))$build$objective,
               s301_quiet(opal_build(s301_object(v7_config())))$build$objective)
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  expect_identical(opal_read(file)$config, x$config)
  # The setup for 0.2.0's engine is as it was, and so is one without such tables.
  expect_s3_class(s301_setup(cfg, "0.2.0")$config$parameters, "spec_tbl_df")
  expect_identical(s301_setup(v7_config())$config, s301_setup(v7_config(), "0.2.0")$config)
  # Also an import, which knows its unchanged tables by a hash that sees the order of attributes.
  cfg <- setup_legacy_config("io_yft")
  expect_true(.opal_compositions_as_imported(s301_setup(cfg)$config))
  cfg$likelihood <- from_file(cfg$likelihood)
  expect_identical(attributes(s301_setup(cfg)$config$parameters), attributes(cfg$parameters))
})

test_that("the advice for arguments that MakeADFun() cannot take makes a new object (#301)", {
  # As written by a version of opal that took them.
  x <- s301_quiet(opal_obj(s301_setup(v7_config()), control = list(iter.max = 7),
                           metadata = list(label = "a")))
  x <- opal_update(x, phases = list(log_B0 = 2))
  file <- withr::local_tempfile(fileext = ".rds")
  for (dropped in list(list(intern = TRUE), list(profile = "log_B0"))) {
    y <- x
    y$makeadfun_args <- c(list(inner.method = "BFGS"), dropped)
    y$identity <- .opal_obj_identity(y)
    saveRDS(list(format = "opal_obj", version = 1L, object = y, checksum = .opal_obj_hash(y)),
            file)
    error <- expect_error(opal_read(file), "recover its configuration", fixed = TRUE)
    # The code between the backticks, run as it is printed.
    code <- sub(".*e\\.g\\. `(.*)`\\.$", "\\1", conditionMessage(error))
    env <- list2env(list(file = file), parent = globalenv())
    s301_quiet(eval(parse(text = code), env))
    expect_identical(env$x$makeadfun_args, list(inner.method = "BFGS"))
    expect_identical(env$x$phases, x$phases)
    expect_identical(env$x[c("config", "engine_inputs", "bounds", "control")],
                     x[c("config", "engine_inputs", "bounds", "control")])
    expect_identical(env$x$provenance$metadata, list(label = "a"))
    expect_no_error(s301_quiet(opal_build(env$x)))
  }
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

test_that("bounds of random effects, which are not used, are named on both engines (#301)", {
  cfg <- setup_legacy_config("opakapaka")
  rows <- cfg$parameters$parameter == "recruitment_deviation"
  cfg$parameters$random[rows] <- TRUE
  for (engine in .opal_engine_names) {
    expect_length(v7_said(cfg, "setup_legacy_random_bounds", engine), 0L)
  }
  cfg$parameters$lower[rows] <- -3
  said <- v7_said(cfg, "setup_legacy_random_bounds", "event_walk")
  # Before the message on rounding, as with the 0.2.0 engine.
  both <- engine_quiet(weights(cfg, "length_composition",
                               distribution = "dirichlet_multinomial", n_cap = 6))
  ids <- c("setup_legacy_random_bounds", "setup_dm_integerization")
  expect_length(v7_said(both, ids, "event_walk"), 2L)
  expect_identical(v7_said(both, ids, "event_walk"), v7_said(both, ids, "0.2.0"))
  expect_match(said, "Bounds of 'recruitment_deviation' are not used", fixed = TRUE)
  expect_identical(said, v7_said(cfg, "setup_legacy_random_bounds", "0.2.0"))
})

test_that("rounding of Dirichlet-multinomial samples is named on both engines (#301)", {
  # The legacy preset rounds on both; the default one does not on the new engine (R56).
  cfg <- setup_legacy_config("opakapaka")
  cfg <- engine_quiet(weights(cfg, "length_composition", distribution = "dirichlet_multinomial"))
  id <- "setup_dm_integerization"
  # Samples cut to 6 fish, to a cap and to nothing.
  small <- engine_quiet(weights(cfg, "length_composition", n_cap = 6))
  none <- engine_quiet(weights(cfg, "length_composition", var_adjust = 1e6))
  free <- engine_quiet(parameter_values(small, "length_comp_theta", estimate = TRUE))
  for (model in list(cfg, small, none, free)) {
    expect_identical(v7_said(model, id, "event_walk"), v7_said(model, id, "0.2.0"))
  }
  expect_match(v7_said(small, id, "event_walk"), "Dirichlet-multinomial rounding")
  expect_match(v7_said(none, id, "event_walk"), "left out")
  # Length and weight samples of several fleets: two messages.
  both <- v7_few_samples(setup_legacy_config("opal_baseline"))
  samples <- grepl("_composition$", both$likelihood$component)
  both$likelihood$distribution[samples] <- "dirichlet_multinomial"
  both$likelihood$n_cap[samples] <- 3
  expect_length(v7_said(both, id, "event_walk"), 2L)
  expect_identical(v7_said(both, id, "event_walk"), v7_said(both, id, "0.2.0"))
  # An import with changed rows: what is said of combining bins depends on it.
  changed <- setup_legacy_config("io_yft")
  samples <- grepl("_composition$", changed$likelihood$component)
  changed$likelihood$distribution[samples] <- "dirichlet_multinomial"
  changed$likelihood$var_adjust[samples] <- 1
  expect_match(v7_said(changed, id, "event_walk"), "composition data (can help)", fixed = TRUE)
  expect_identical(v7_said(changed, id, "event_walk"), v7_said(changed, id, "0.2.0"))
  unused <- engine_quiet(weights(small, "length_composition", use = FALSE))
  expect_length(v7_said(unused, id, "event_walk"), 0L)
  expect_length(v7_said(setup_legacy_config("opakapaka"), id, "event_walk"), 0L)
})

test_that("samples without catch and truncated tails are named on both engines (#301)", {
  # Two conventions of 0.2.0 that the legacy preset keeps and that can bias a fit.
  ids <- c("composition_no_catch", "setup_truncate_tails")
  said <- function(cfg, engine) sort(v7_said(cfg, ids, engine))
  same <- function(cfg, n) {
    expect_length(said(cfg, "0.2.0"), n)
    expect_identical(said(cfg, "event_walk"), said(cfg, "0.2.0"))
  }
  yft <- setup_legacy_config("io_yft")
  same(yft, 1L)
  expect_match(said(yft, "event_walk"), "69 of 1114 composition samples", fixed = TRUE)
  # Weight and length samples of a few years; a fleet that is not fitted, and one with lambda 0.
  cfg <- v7_few_samples(setup_legacy_config("opal_baseline"))
  no_catch <- cfg
  no_catch$data$catch <- cfg$data$catch[cfg$data$catch$year > 1986, ]
  no_catch$data <- engine_quiet(opal_data(no_catch$data))
  cut <- engine_quiet(weights(cfg, "length_composition", min_size = 60, max_size = 120,
                              tails = "truncate"))
  cut <- engine_quiet(weights(cut, "weight_composition", min_size = 20, tails = "truncate"))
  same(no_catch, 1L)
  same(cut, 2L)
  for (part in list(no_catch, cut)) {
    fleet <- part$likelihood$target[part$likelihood$component == "length_composition" &
                                      part$likelihood$use]
    text <- said(part, "0.2.0")
    n <- length(text)
    # Two that the warnings name.
    fleet <- fleet[vapply(fleet, function(f) any(grepl(f, text, fixed = TRUE)), TRUE)]
    expect_gte(length(fleet), 2L)
    one <- engine_quiet(weights(part, "length_composition", fleet[1], lambda = 0))
    same(one, n)
    expect_false(identical(said(one, "0.2.0"), said(part, "0.2.0")))
    one <- engine_quiet(weights(part, "length_composition", fleet[2], use = FALSE))
    same(one, n)
    expect_false(identical(said(one, "0.2.0"), said(part, "0.2.0")))
  }
  both <- cut
  both$data <- no_catch$data
  same(both, 3L)
  # Accumulated tails lose nothing, and the default preset keeps neither convention.
  for (component in c("length_composition", "weight_composition")) {
    cut <- engine_quiet(weights(cut, component, tails = "accumulate"))
  }
  same(cut, 0L)
  both$settings$value[both$settings$setting == "preset"] <- list("default")
  expect_length(said(both, "event_walk"), 0L)
  # A model that only the new engine runs: with 0.2.0's engine setup says no more than before.
  only_new <- engine_config(engine_biology(n_age = 9), preset = "legacy")
  only_new <- engine_quiet(weights(engine_mortality_at_length(only_new), "length_composition",
                                   min_size = 30, tails = "truncate"))
  only_new$data$catch <- only_new$data$catch[-1, ]
  only_new$data <- engine_quiet(opal_data(only_new$data))
  expect_length(.opal_adapter_limits(only_new), 1L)
  expect_length(said(only_new, "event_walk"), 2L)
  expect_length(said(only_new, "0.2.0"), 0L)
})

test_that("a penalty that counts less than 1 is warned about, as on 0.2.0's engine (#301)", {
  cfg <- weights(v7_config(), "penalty", lambda = 0.5)
  for (engine in c("0.2.0", "event_walk")) {
    setup <- s301_setup(cfg, engine)
    expect_warning(opal_obj(setup), "penalty lambda below 1")
  }
})

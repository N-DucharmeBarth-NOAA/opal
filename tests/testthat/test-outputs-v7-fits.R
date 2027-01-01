# The table `outputs` on the new engine (#303), beside test-outputs-v7.R: what a fit costs and
# keeps, opal_update(outputs = ), the Hessian, refusals and messages.

# What a fit costs and what stays ---------------------------------------------------------------

test_that("the tape of the objective is the same with every row and with none (#303)", {
  for (random in c(FALSE, TRUE)) {
    x <- s301_quiet(opal_build(s301_object(outputs_config(random))))
    tape_of <- function(table) {
      r <- opal_rtmb(opal_update(x, outputs = table), fresh = TRUE)
      list(operations = RTMB::GetTape(r)$data.frame()[c("OpName", "Node")],
           fn = r$fn(r$par + 0.01), gr = r$gr(r$par + 0.01), terms = r$report()$objective_terms)
    }
    all <- outputs_table()
    none <- transform(all, adreport = FALSE)
    expect_identical(tape_of(all), tape_of(none))
    expect_identical(tape_of(x$config$outputs), tape_of(none))
  }
})

test_that("a bundled model fits on the tape of its objective alone (#303)", {
  # Large enough that RTMB would leave operations of the reported quantities on the tape.
  cfg <- setup_legacy_config("io_yft")
  cfg$outputs$adreport <- TRUE
  x <- s301_object(cfg)
  runtime <- .opal_make_tape(x, x$parameters, x$map, x$random, silent = TRUE)
  inputs <- .opal_object_inputs(x)
  inputs$outputs <- NULL
  alone <- .opal_with_tape_settings(
    .opal_engine_object(inputs, .opal_engine_objective, silent = TRUE))
  operations <- function(r) RTMB::GetTape(r)$data.frame()[c("OpName", "Node")]
  expect_identical(operations(runtime), operations(alone))
  par <- alone$par + 0.001 * sin(seq_along(alone$par))
  expect_identical(runtime$gr(par), alone$gr(par))
})

test_that("only a table that is not the default one makes a fit calculate more (#303)", {
  calls <- 0
  real <- .opal_store_outputs
  local_mocked_bindings(.opal_store_outputs = function(x) {
    calls <<- calls + 1
    real(x)
  })
  cfg <- outputs_config()
  expect_null(s301_fit(cfg)$derived$outputs)
  other_order <- cfg
  # Nor does a row that is not reported.
  other_order$outputs <- cfg$outputs[c(2, 1, 5, 4, 3), ]
  expect_null(s301_fit(other_order)$derived$outputs)
  expect_identical(calls, 0)
  cfg$outputs$adreport[5] <- TRUE
  # Phases and passes calculate nothing.
  phased <- opal_update(s301_object(cfg), phases = list(rdev_est = rep(2, 5)))
  fit <- s301_fit(phased)
  expect_length(fit$fit$diagnostics$optimisation$phases, 2)
  expect_identical(calls, 1)
  expect_identical(sum(opal_derived(fit, "outputs")$quantity == "recruitment"), 6L)
  unchecked <- s301_fit(cfg, check = FALSE)
  expect_null(unchecked$derived$outputs)
  expect_identical(calls, 1)
  attached <- s301_quiet(opal_attach_fit(s301_object(cfg), fit$fit$opt))
  expect_identical(calls, 2)
  expect_equal(opal_derived(attached, "outputs"), opal_derived(fit, "outputs"),
               tolerance = 1e-6)
})

test_that("another table keeps the fit, its check and the draws, and optimises nothing (#303)", {
  fit <- outputs_fit()
  fit$mcmc <- structure(list(target_id = fit$identity$target), class = "opal_mcmc")
  fit$mcmc_history <- list(list(note = "an earlier attempt"))
  fit <- .opal_obj_seal(fit)
  local_mocked_bindings(.opal_optimise_passes = function(...) stop("optimised"))
  x <- suppressMessages(opal_update(fit, outputs = outputs_table()))
  expect_identical(x$identity, fit$identity)
  for (part in c("fit", "validation", "mcmc", "mcmc_history", "engine_inputs", "build")) {
    expect_identical(x[[part]], fit[[part]], info = part)
  }
  expect_true(.opal_validation_current(x, "fit"))
  expect_equal(x$config$outputs, outputs_table())
  # The object given is as it was.
  expect_null(fit$derived$outputs)
  # The runtimes kept for the session belong each to its table.
  quantities <- function(x) unique(names(s301_quiet(RTMB::sdreport(opal_rtmb(x)))$value))
  expect_length(quantities(x), 8)
  expect_length(quantities(fit), 4)
  # Without a fit there is only another table.
  y <- s301_object(outputs_config())
  z <- opal_update(y, outputs = outputs_table())
  expect_identical(z$identity, y$identity)
  expect_length(z$derived, 0)
  # Other settings can be changed in the same call.
  both <- opal_update(y, outputs = outputs_table(), metadata = list(label = "all"))
  expect_identical(both$provenance$metadata$label, "all")
  expect_equal(both$config$outputs, outputs_table())
})

test_that("a table without a reported row gives an empty one (#303)", {
  none <- transform(outputs_table(), adreport = FALSE)
  got <- outputs_of(outputs_fit(), none)
  expect_identical(nrow(got), 0L)
  some <- outputs_of(outputs_fit(), outputs_table())
  expect_identical(vapply(got, typeof, ""), vapply(some, typeof, ""))
  # Off for a default row.
  one <- outputs_table()
  one$adreport <- one$quantity == "dynamic_depletion"
  expect_identical(unique(outputs_of(outputs_fit(), one)$quantity), "dynamic_depletion")
})

test_that("a stored table goes through a file, and one of `dev` without a Hessian too (#303)", {
  x <- suppressMessages(opal_update(outputs_fit(), outputs = outputs_table()))
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  opal_clear_cache()
  y <- opal_read(file)
  expect_identical(opal_derived(y, "outputs"), opal_derived(x, "outputs"))
  expect_equal(outputs_of(y, outputs_table()), opal_derived(x, "outputs"))
  # A fit that was saved before opal kept the Hessian.
  old <- outputs_fit()
  old$fit$hessian <- NULL
  opal_save(old, file, overwrite = TRUE)
  expect_equal(outputs_of(opal_read(file), outputs_table()), opal_derived(x, "outputs"))
})

# The Hessian ------------------------------------------------------------------------------------

test_that("the Hessian of the check is kept and used by all (#303)", {
  fits <- list(outputs_fit(), outputs_fit(random = TRUE))
  for (fit in fits) {
    expect_true(fit$fit$hessian$valid)
    expect_equal(fit$fit$hessian$hessian, unname(as.matrix(
      .opal_fit_hessian(opal_rtmb(fit, fresh = TRUE), fit$fit$opt$par))), tolerance = 1e-6)
  }
  local_mocked_bindings(.opal_fit_hessian = function(...) stop("calculated again"))
  for (fit in fits) {
    record <- fit$fit$hessian
    par <- fit$fit$opt$par
    V <- .opal_fixed_covariance(fit, "f")
    expect_equal(unname(V), solve(record$hessian))
    expect_identical(rownames(V), .opal_expand_parameter_names(names(par)))
    expect_equal(unname(.opal_estimates_sdreport(fit)$cov.fixed), unname(V))
    expect_false(anyNA(outputs_of(fit, outputs_table())$se[1:6]))
  }
})

test_that("fits of the 0.2.0 engine stay as they were (#303)", {
  old <- s301_fit(s301_object(outputs_config(), engine = "0.2.0"))
  expect_true(old$validation$fit$metrics$positive_hessian)
  expect_named(old$fit, c("opt", "parameters", "last_par_best", "diagnostics", "estimability"))
  expect_length(old$derived, 0)
})

# No standard error, but the values, and one message with `text`.
expect_no_se <- function(fit, text) {
  said <- NULL
  x <- withCallingHandlers(opal_update(fit, outputs = outputs_table()),
                           opal_outputs_no_se = function(m) {
                             said <<- c(said, conditionMessage(m))
                             invokeRestart("muffleMessage")
                           })
  got <- opal_derived(x, "outputs")
  testthat::expect_true(all(is.na(got$se)))
  testthat::expect_true(all(is.finite(got$value)))
  testthat::expect_length(said, 1)
  testthat::expect_match(said, text)
  testthat::expect_error(.opal_fixed_covariance(x, "opal_project"), text,
                         class = "opal_covariance_invalid")
  invisible(x)
}

test_that("a Hessian of another fit, or one that was changed, is not used (#303)", {
  fit <- outputs_fit()
  # The mark of another optimum, carried over with its record.
  other <- s301_attach(s301_object(outputs_config()), 0.05)
  other$fit$hessian <- fit$fit$hessian
  expect_error(.opal_fixed_covariance(other, "f"), "short of its optimum",
               class = "opal_covariance_invalid")
  expect_no_se(other, "short of its optimum")
  expect_false(isTRUE(all.equal(.opal_estimates_sdreport(other)$cov.fixed,
                                .opal_estimates_sdreport(fit)$cov.fixed)))
  # Each changes the model or the fit, whose identity is made again.
  sealed <- function(change) function(x) {
    x <- change(x)
    x$identity <- .opal_obj_identity(x)
    x
  }
  changes <- list(
    estimates = sealed(function(x) { x$fit$opt$par[1] <- x$fit$opt$par[1] + 1e-6; x }),
    fixed = sealed(function(x) { x$fit$parameters$log_h <- x$fit$parameters$log_h - 0.01; x }),
    modes = sealed(function(x) { x$fit$last_par_best[3] <- 0.1; x }),
    map = sealed(function(x) { x$map$rdev_est <- factor(c(NA, 1:4)); x }),
    random = sealed(function(x) { x$random <- "rdev_est"; x }),
    bounds = sealed(function(x) { x$bounds$upper[1] <- x$bounds$upper[1] + 1; x }),
    data = sealed(function(x) { x$engine_inputs$index_obs[1] <- 0; x }),
    weights = sealed(function(x) {
      x$engine_inputs$index_records$lambda <- 4 * x$engine_inputs$index_records$lambda
      x
    }),
    priors = sealed(function(x) { x$engine_inputs$priors$par2 <- 1; x }),
    makeadfun_args = sealed(function(x) { x$makeadfun_args <- list(inner.method = "BFGS"); x }),
    content = function(x) { x$fit$hessian$hessian <- x$fit$hessian$hessian * 4; x },
    mark = function(x) { x$fit$hessian$distance <- 0; x })
  expect_true(.opal_hessian_current(fit))
  for (name in names(changes)) {
    expect_false(.opal_hessian_current(changes[[name]](fit)), info = name)
  }
  expected <- outputs_of(fit, outputs_table())
  expect_equal(outputs_of(changes$content(fit), outputs_table()), expected)
  # The same estimates with other weights: the Hessian of the first fit copied by hand.
  heavy <- outputs_config()
  heavy$likelihood$lambda <- 4 * heavy$likelihood$lambda
  heavy <- s301_quiet(opal_build(s301_object(heavy)))
  par <- fit$fit$opt$par
  heavy <- s301_quiet(opal_attach_fit(heavy, list(
    par = par, objective = as.numeric(opal_rtmb(heavy)$fn(par)), convergence = 0L)))
  expect_equal(heavy$fit$hessian$hessian, 4 * fit$fit$hessian$hessian, tolerance = 1e-8)
  right <- outputs_of(heavy, outputs_table())
  heavy$fit$hessian <- fit$fit$hessian
  expect_equal(outputs_of(heavy, outputs_table()), right)
  expect_equal(right$se, expected$se / 2, tolerance = 1e-6)
  # Another version of the engine's code.
  local_mocked_bindings(.opal_engine_signature = function() "another")
  expect_false(.opal_hessian_current(fit))
})

test_that("who looks for the default rows is told how to get them (#303)", {
  fit <- outputs_fit()
  before <- .opal_cache_state$outputs_said
  withr::defer(.opal_cache_state$outputs_said <- before)
  .opal_cache_state$outputs_said <- NULL
  said <- expect_message(now <- opal_derived(fit, "outputs"), class = "opal_outputs_calculated")
  # Once in a session.
  expect_no_message(opal_derived(fit, "outputs"))
  code <- regmatches(conditionMessage(said),
                     regexpr("x <- opal_update\\([^)]*\\)", conditionMessage(said)))
  x <- fit
  suppressMessages(eval(parse(text = code)))
  expect_no_message(got <- opal_derived(x, "outputs"))
  # What is calculated for the call is what the object would keep.
  expect_identical(now, got)
  expect_identical(unique(got$quantity), fit$config$outputs$quantity[1:4])
  expect_gt(sum(is.finite(got$se)), 20)
  expect_error(opal_derived(s301_object(outputs_config()), "outputs"), "opal_fit",
               class = "opal_outputs_missing")
  expect_error(opal_derived(fit, "another"), "No stored analysis named 'another'")
})

test_that("no standard error where the fit is not at an inner optimum (#303, #388)", {
  # A parameter at its bound.
  cfg <- s301_quiet(parameter_values(outputs_config(), "B0", upper = 600, init = 500))
  x <- expect_no_se(s301_fit(cfg), "held at a bound: B0 \\(log_B0\\).*parameter_values\\(\\)")
  expect_false(x$fit$hessian$valid)
  # The Hessian alone would give one.
  expect_true(x$fit$hessian$positive)
  # Short of the optimum, and then with the advice of the message.
  near <- s301_attach(s301_object(outputs_config()), 0.05)
  expect_no_se(near, "standard errors short of its optimum.*opal_fit\\(x, newton_steps = 5\\)")
  there <- s301_quiet(opal_fit(near, newton_steps = 5))
  expect_true(there$fit$hessian$valid)
  # The limit is 0.01 standard errors.
  se <- sqrt(diag(solve(there$fit$hessian$hessian)))
  at <- function(distance) {
    .opal_keep_hessian(s301_attach(there, c(distance * se[1], rep(0, length(se) - 1))))
  }
  expect_equal(at(0.02)$fit$hessian$distance, 0.02, tolerance = 0.2)
  expect_no_se(at(0.02), "short of its optimum")
  expect_true(at(0.005)$fit$hessian$valid)
  # A caller can accept more, but never a parameter at a bound.
  expect_equal(diag(.opal_fixed_covariance(at(0.02), "f", max_distance = 0.05)), se^2,
               tolerance = 0.05, ignore_attr = TRUE)
  expect_error(.opal_fixed_covariance(x, "f", max_distance = Inf), "held at a bound",
               class = "opal_covariance_invalid")
  # Newton steps do nothing with random effects.
  random <- s301_attach(s301_object(outputs_config(random = TRUE)), 0.05)
  expect_no_se(random, "short of its optimum.*opal_fit\\(x, n_passes = 5\\)")
  expect_true(s301_quiet(opal_fit(random, n_passes = 5))$fit$hessian$valid)
})

test_that("no standard error where the Hessian is not positive definite (#303, #388)", {
  # Far above its optimum, where the objective bends the other way in B0.
  cfg <- s301_config(estimate = c("B0", "catchability"))
  fit <- s301_attach(s301_object(cfg), c(2, 0))
  expect_false(.opal_keep_hessian(fit)$fit$hessian$positive)
  expect_no_se(fit, "Hessian at the estimates is not positive definite.*opal_check\\(\\)")
  # One observation says nothing of B0: its Hessian is 0.
  cfg <- s301_config(estimate = c("B0", "catchability"), value = 1.3, sd = 0.1,
                     index_years = 1)
  expect_no_se(s301_attach(s301_object(cfg)), "singular.*opal_check\\(\\)")
})

test_that("a value that is 0, not finite or moved by nothing has no standard error (#303)", {
  se <- c(1, 0, 1e-17, 0.5, NaN, 1, 2)
  estimate <- c(4, 1, 1, 0, 3, NaN, -1)
  expect_identical(.opal_output_valid_se(se, estimate), c(1, NA, NA, NA, NA, NA, 2))
})

# Refusals and messages --------------------------------------------------------------------------

test_that("another table is refused when the model does not give the fit's objective (#303)", {
  fit <- outputs_fit()
  fit$fit$opt$objective <- fit$fit$opt$objective + 0.1
  fit <- .opal_obj_seal(fit)
  opal_clear_cache()
  error <- expect_error(opal_update(fit, outputs = outputs_table()),
                        class = "opal_update_outputs_objective")
  # The advice works as it is written.
  code <- regmatches(conditionMessage(error), regexpr("cfg <- .*$", conditionMessage(error)))
  env <- list2env(list(x = fit, outputs = outputs_table()), parent = globalenv())
  env$opal_setup <- opal_setup
  env$opal_obj <- opal_obj
  env$opal_fit <- function(x) opal_fit(x, newton_steps = 5)
  s301_quiet(eval(parse(text = code), env))
  expect_equal(opal_derived(env$x, "outputs")$value,
               outputs_of(outputs_fit(), outputs_table())$value, tolerance = 1e-6)
})

test_that("setup and opal_update() say what a row cannot ask for (#303)", {
  cfg <- outputs_config()
  fit <- outputs_fit()
  row <- function(quantity, target = NA, lower = NA, upper = NA) {
    new <- cfg$outputs[6, ]
    new[c("quantity", "target", "age_lower", "age_upper", "adreport")] <-
      list(quantity, as.character(target), as.numeric(lower), as.numeric(upper), TRUE)
    rbind(cfg$outputs, new)
  }
  refused <- function(table, id, text) {
    cfg$outputs <- table
    class <- paste0("opal_", id)
    expect_error(s301_quiet(opal_setup(cfg, engine = "event_walk")), text, class = class)
    expect_error(opal_update(fit, outputs = table), text, class = class)
  }
  refused(row("recruitment", lower = 1), "setup_outputs", "has ages, which only \"numbers\"")
  refused(row("spawning_biomass", upper = 2), "setup_outputs", "has ages")
  refused(row("numbers", lower = 7, upper = 9), "setup_outputs", "the ages 1 to 3 years")
  refused(row("recruitment", target = "a"), "setup_outputs", "has a target")
  refused(row("vulnerable_biomass"), "setup_outputs", "needs an index")
  refused(row("vulnerable_biomass", target = "a"), "stage_outputs", "no single time in a step")
  # In a model with one partition the parts are the total.
  parts <- cfg$outputs[c(1, 1), ]
  parts$by_partition <- c(FALSE, TRUE)
  refused(parts, "setup_outputs", "model with one partition")
  # A row of a later stage gives one message, that of the stage.
  later <- row("fishing_mortality_average", target = "a", lower = 2, upper = 3)
  error <- expect_error(opal_update(fit, outputs = later), class = "opal_stage_outputs")
  expect_identical(nrow(error$problems), 1L)
  refused(row("vulnerable_biomass", target = "nobody"), "setup_reference", "nobody")
  refused(row("fishing_mortality_apical"), "stage_outputs", "until stage 3")
  refused(row("numbers", lower = 3, upper = 2), "setup_option", "age_lower <= age_upper")
  refused(row("something"), "setup_option", "something")
  refused(rbind(cfg$outputs, cfg$outputs[6, ]), "setup_duplicate", "numbers")
  # Several problems at once name the function that was called.
  table <- rbind(row("recruitment", lower = 1), row("vulnerable_biomass")[7, ])
  expect_error(opal_update(fit, outputs = table), "^opal_update\\(\\) found 2 problems")
  expect_error(opal_update(fit, outputs = "numbers"), class = "opal_setup_errors")
  # An index whose rows are not used.
  unused <- cfg
  unused$likelihood$use[unused$likelihood$component == "index"] <- FALSE
  unused$outputs <- row("vulnerable_biomass", target = "cpue")
  expect_error(s301_quiet(opal_setup(unused, engine = "event_walk")), "does not use",
               class = "opal_setup_outputs")
})

test_that("the 0.2.0 engine keeps its four series (#303)", {
  cfg <- outputs_config()
  old <- s301_object(cfg, engine = "0.2.0")
  expect_error(opal_update(old, outputs = outputs_table()), "event_walk",
               class = "opal_update_outputs_engine")
  cfg$outputs <- outputs_table()
  expect_error(s301_quiet(opal_setup(cfg, engine = "0.2.0")), class = "opal_stage_outputs")
})

test_that("a table changed by hand is not taken for the stored one (#303)", {
  x <- outputs_fit()
  x$config$outputs$adreport[6] <- TRUE
  expect_error(validate_opal_obj(x), "opal_update(x, outputs = )", fixed = TRUE)
  expect_error(opal_update(x, metadata = list(label = "a")), "modified directly")
  # The advice works, also when the table is the changed one.
  y <- opal_update(x, outputs = x$config$outputs)
  expect_true("numbers" %in% opal_derived(y, "outputs")$quantity)
  # Any other change by hand is still found.
  x$config$settings$value[[1]] <- "another"
  expect_error(opal_update(x, outputs = x$config$outputs), "Model state was modified directly")
})

test_that("many values give a message with the time they took (#303)", {
  fit <- outputs_fit()
  expect_no_message(opal_update(fit, outputs = outputs_table()),
                    class = "opal_outputs_many_values")
  local_mocked_bindings(.opal_outputs_many = 22L)
  expect_message(opal_update(fit, outputs = outputs_table()),
                 "took [0-9.]+ s: 47 values, 23 of them",
                 class = "opal_outputs_many_values")
  local_mocked_bindings(.opal_outputs_many = 23L)
  expect_no_message(opal_update(fit, outputs = outputs_table()),
                    class = "opal_outputs_many_values")
})

test_that("a fit is kept when its outputs fail (#303)", {
  cfg <- outputs_config()
  cfg$outputs$adreport[6] <- TRUE
  local_mocked_bindings(.opal_store_outputs = function(x) stop("no memory"))
  x <- s301_object(cfg)
  expect_warning(fit <- suppressMessages(opal_fit(x, newton_steps = 5)), "no memory",
                 class = "opal_outputs_failed")
  expect_true(fit$validation$fit$passes)
})

test_that("a Hessian that cannot be calculated gives the values and says so (#303)", {
  fit <- outputs_fit()
  fit$fit$hessian <- NULL
  local_mocked_bindings(.opal_fit_hessian = function(...) stop("lapack broke"))
  expect_message(x <- opal_update(fit, outputs = outputs_table()), "lapack broke",
                 class = "opal_outputs_no_se")
  got <- opal_derived(x, "outputs")
  expect_true(all(is.na(got$se)) && all(is.finite(got$value)))
  expect_null(x$fit$hessian)
})

test_that("no standard error after a check that ended in an error (#303, #388)", {
  fit <- outputs_fit()
  local({
    local_mocked_bindings(.opal_model_diagnosis = function(...) stop("diagnosis crashed"))
    fit <<- s301_quiet(opal_check(fit))
  })
  expect_no_se(fit, "ended in an error \\(diagnosis crashed\\)")
})

test_that("standard errors that are too few or no number are not shown (#303)", {
  fit <- outputs_fit()
  says <- function(sd, text) {
    local_mocked_bindings(.opal_at_fit = function(...) sd)
    expect_message(x <- opal_update(fit, outputs = outputs_table()), text,
                   class = "opal_outputs_no_se")
    expect_true(all(is.na(opal_derived(x, "outputs")$se)))
  }
  says(rep(1, 40), "40 standard errors for 47 values")
  says(rep(NaN, 47), "no finite standard error")
})

test_that("rows with names that look alike keep their own standard errors (#303)", {
  fit <- outputs_fit()
  row <- function(upper) {
    out <- fit$config$outputs[6, ]
    out$adreport <- TRUE
    out$age_lower <- 1
    out$age_upper <- upper
    out
  }
  # Ages 1 to 2 and 1 to 3 round to one text with one digit; the others differ in the 9th.
  table <- rbind(row(2.4), row(3), row(2.00000001), row(2.00000002), fit$config$outputs[1, ])
  expected <- lapply(seq_len(nrow(table)), function(i) outputs_of(fit, table[i, ])$se)
  withr::local_options(digits = 1, OutDec = ",")
  expect_equal(outputs_of(fit, table)$se, unlist(expected))
  # The names do not depend on the user's options.
  expect_identical(.opal_output_name(table[1, ]), "numbers, ages 1 to 2.4")
  # An index whose name ends as that of another row.
  names <- function(target, by) {
    cfg <- outputs_config()
    cfg$outputs <- cfg$outputs[c(1, 1), ]
    cfg$outputs$quantity <- "vulnerable_biomass"
    cfg$outputs$target <- target
    cfg$outputs$by_partition <- by
    inputs <- fit$engine_inputs
    vapply(.opal_engine_outputs(cfg, inputs), `[[`, "", "name")
  }
  expect_identical(anyDuplicated(names(c("idx", "idx, by partition"), c(TRUE, FALSE))), 0L)
})

test_that("a stored table of another object is stale (#303)", {
  fit <- outputs_fit()
  x <- suppressMessages(opal_update(fit, outputs = outputs_table()))
  y <- suppressMessages(opal_update(fit, outputs = transform(outputs_table(), adreport = FALSE)))
  y$derived$outputs <- x$derived$outputs
  expect_error(opal_derived(y, "outputs"), "stale")
})

test_that("a table of another class is stored as a data frame (#303)", {
  # As data.table makes one, with its pointer.
  table <- structure(outputs_table(), class = c("data.table", "data.frame"),
                     .internal.selfref = methods::new("externalptr"))
  x <- suppressMessages(opal_update(outputs_fit(), outputs = table))
  expect_equal(x$config$outputs, outputs_table())
  cfg <- outputs_config()
  cfg$outputs <- table
  expect_equal(s301_object(cfg)$config$outputs, outputs_table())
})

test_that("opal_estimates() does not calculate the reported quantities (#303)", {
  x <- suppressMessages(opal_update(outputs_fit(), outputs = outputs_table()))
  expect_equal(s301_quiet(opal_estimates(x)), s301_quiet(opal_estimates(outputs_fit())))
  expect_true(all(is.na(.opal_estimates_sdreport(x)$sd)))
  expect_true(all(is.finite(opal_estimates(x)$se)))
})

test_that("a failure of sdreport() gives the values and says so (#303)", {
  fit <- .opal_keep_hessian(outputs_fit())
  local_mocked_bindings(.opal_at_fit = function(...) stop("no tape"))
  expect_message(x <- opal_update(fit, outputs = outputs_table()), "no tape",
                 class = "opal_outputs_no_se")
  expect_true(all(is.na(opal_derived(x, "outputs")$se)))
})

test_that("several starts calculate the outputs of the fit that is returned only (#301, #303)", {
  cfg <- outputs_config()
  cfg$outputs <- outputs_table(cfg)
  x <- s301_object(cfg)
  store <- .opal_store_outputs
  calls <- 0L
  local_mocked_bindings(.opal_store_outputs = function(...) {
    calls <<- calls + 1L
    store(...)
  })
  runs <- s301_quiet(opal_multistart(x, opal_jitter(x, 2, scale = 0.05, seed = 1), keep = "all"))
  expect_identical(calls, 1L)
  expect_length(runs$fits, 3L)
  for (fit in runs$fits) expect_null(fit$derived$outputs)
  expect_identical(nrow(opal_derived(runs$fit, "outputs")), nrow(outputs_of(runs$fit, cfg$outputs)))
  # And a fit after it has them again.
  calls <- 0L
  expect_false(is.null(s301_fit(x)$derived$outputs))
  expect_identical(calls, 1L)
})

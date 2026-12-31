# The table `outputs` on the new engine (#303): R/engine-outputs.R and R/opal-outputs.R. The
# numbers to compare with are worked out in helper-outputs-v7.R.

# Fits are made once.
outputs_fit <- local({
  kept <- list()
  function(random = FALSE) {
    key <- as.character(random)
    if (is.null(kept[[key]])) kept[[key]] <<- s301_fit(outputs_config(random))
    kept[[key]]
  }
})

# The estimates of a fit as outputs_by_hand() and s301_joint() take them.
outputs_start <- function(fit) {
  fit$fit$parameters[c("log_B0", "log_cpue_q", "rdev_y")]
}

outputs_joint <- function() {
  s301_joint(rec_lambda = 1, prior = list(log_B0 = c(log(700), 0.3)), b = rep(1, 5))
}

# Values and standard errors ---------------------------------------------------------------

test_that("each quantity has its value and standard error, with penalised deviations (#303)", {
  fit <- outputs_fit()
  got <- outputs_of(fit, outputs_table())
  p <- outputs_start(fit)
  by_hand <- function(x) unname(outputs_by_hand(x[1], x[3:7]))
  expect_equal(got$value, by_hand(unlist(p)), tolerance = 1e-12)
  tape <- RTMB::MakeADFun(outputs_joint(), p, silent = TRUE)
  se <- outputs_se(by_hand, unlist(p), solve(tape$he(tape$par)))
  # Nothing estimated moves the depletion of the first step.
  first <- got$step == 1 & grepl("depletion", got$quantity)
  expect_identical(which(is.na(got$se)), which(first))
  expect_equal(got$se[!first], se[!first], tolerance = 1e-7)
})

test_that("each quantity has its value and standard error, with random deviations (#303)", {
  fit <- outputs_fit(random = TRUE)
  got <- outputs_of(fit, outputs_table())
  p <- outputs_start(fit)
  by_hand <- function(x) unname(outputs_by_hand(x[1], x[3:7]))
  expect_equal(got$value, by_hand(unlist(p)), tolerance = 1e-12)
  marginal <- RTMB::MakeADFun(outputs_joint(), p, random = "rdev_y", silent = TRUE)
  V <- solve(stats::optimHess(marginal$par, marginal$fn, marginal$gr))
  joint <- RTMB::MakeADFun(outputs_joint(), p, silent = TRUE)
  se <- outputs_se(by_hand, unlist(p), V, joint$he(joint$par))
  first <- got$step == 1 & grepl("depletion", got$quantity)
  expect_equal(got$se[!first], se[!first], tolerance = 1e-6)
  # Those of the fixed effects alone would be smaller.
  fixed <- outputs_se(function(x) by_hand(c(x, p$rdev_y)), unlist(p)[1:2], V)
  expect_true(all(fixed[got$quantity == "recruitment"][-1] <
                    0.95 * got$se[got$quantity == "recruitment"][-1]))
})

test_that("on a bundled model every row is that of opal 0.2.0 (#303)", {
  cfg <- setup_legacy_config("opakapaka")
  new <- s301_fit(cfg)
  old <- s301_fit(s301_object(cfg, engine = "0.2.0"))
  tape <- opal_rtmb(old)
  par <- old$fit$opt$par
  expected <- s301_quiet(RTMB::sdreport(tape, par.fixed = par, hessian.fixed = tape$he(par)))
  # As a user asks for them.
  got <- s301_quiet(RTMB::sdreport(opal_rtmb(new)))
  expect_identical(unique(names(got$value)), cfg$outputs$quantity[1:4])
  expect_equal(unname(got$value), unname(expected$value), tolerance = 1e-9)
  expect_equal(got$sd, expected$sd, tolerance = 1e-5)
  # All rows, against the numbers at age that 0.2.0's engine makes, on a tape of their own.
  table <- cfg$outputs
  table$adreport <- TRUE
  ages <- index <- table[6, ]
  ages$age_lower <- 2
  ages$age_upper <- 5
  index$quantity <- "vulnerable_biomass"
  index$target <- cfg$data$indices$index[1]
  table <- rbind(table, ages, index)
  x <- suppressMessages(opal_update(new, outputs = table))
  stored <- opal_derived(x, "outputs")
  both <- walk_both(cfg)
  more <- RTMB::MakeADFun(function(p) {
    engine <- old_engine(p, old$data)
    N <- engine$number_ysa[, 1, ]
    # The first class has age 0, so that ages 2 to 5 are classes 3 to 6.
    V <- old_records(both, engine)$vulnerable[both$e$index_records$index == index$target]
    values <- c(N[, 1], RTMB::rowSums(N), RTMB::rowSums(N[, 3:6]), V - 1e-6)
    RTMB::ADREPORT(values)
    engine$objective
  }, old$parameters, map = old$map, silent = TRUE)
  more <- s301_quiet(RTMB::sdreport(more, par.fixed = par, hessian.fixed = tape$he(par)))
  expect_equal(stored$value, unname(c(expected$value, more$value)), tolerance = 1e-9)
  expect_equal(stored$se, c(expected$sd, more$sd), tolerance = 1e-6)
})

test_that("rows added after a fit are those of a fit that had them from the start (#303)", {
  for (random in c(FALSE, TRUE)) {
    cfg <- outputs_config(random)
    cfg$outputs <- outputs_table(cfg)
    before <- s301_fit(cfg)
    after <- suppressMessages(opal_update(outputs_fit(random), outputs = cfg$outputs))
    expect_equal(before$fit$opt$par, after$fit$opt$par, tolerance = 1e-9)
    expect_equal(opal_derived(after, "outputs"), opal_derived(before, "outputs"),
                 tolerance = 1e-7)
    expect_identical(after$configuration$outputs_id, before$configuration$outputs_id)
  }
})

# The table that is stored --------------------------------------------------------------------

test_that("the stored table names its rows by the configuration and by time (#303)", {
  got <- outputs_of(outputs_fit(), outputs_table())
  expect_named(got, c("year", "step", "t", "partition", "sex", "area", "morph", "quantity",
                      "target", "age_lower", "age_upper", "unit", "value", "se"))
  expect_identical(unique(got$partition), "all")
  numbers <- got[got$quantity == "numbers" & got$age_lower %in% 2, ]
  expect_equal(numbers$year, 2001:2006)
  expect_equal(numbers$step, 1:6)
  expect_equal(numbers$t, 2001:2006)
  expect_identical(unique(numbers$unit), "1000s")
  index <- got[got$quantity == "vulnerable_biomass", ]
  expect_identical(unique(index$target), "cpue")
  expect_equal(index$year, 2001:2005)
  # The index is in numbers.
  expect_identical(unique(index$unit), "1000s")
  # The end of a quarterly model: another year only after its last quarter.
  steps <- data.frame(step = 1:6, year = rep(2001:2002, c(4, 2)), step_in_year = c(1:4, 1:2),
                      t_start = 2001 + (0:5) / 4, dt = 0.25)
  row <- list(quantity = "numbers")
  expect_equal(utils::tail(.opal_output_times(row, list(steps = steps)), 1),
               data.frame(year = 2002L, step = 7L, t = 2002.5), ignore_attr = TRUE)
  expect_equal(utils::tail(.opal_output_times(row, list(steps = steps[1:4, ])), 1),
               data.frame(year = 2002L, step = 5L, t = 2002), ignore_attr = TRUE)
})

test_that("ages are in years, limits included (#303)", {
  row <- function(lower, upper) data.frame(age_lower = lower, age_upper = upper)
  # Quarterly classes from 0.25 years on; 0.1 steps are not exact in binary.
  age <- (1:12) * 0.25
  expect_identical(.opal_output_age_classes(row(1, 2), age), 4:8)
  expect_identical(.opal_output_age_classes(row(NA, 0.5), age), 1:2)
  expect_identical(.opal_output_age_classes(row(2.6, NA), age), 11:12)
  expect_identical(.opal_output_age_classes(row(0.3, 0.7), (1:9) * 0.1), 3:7)
  expect_identical(.opal_output_age_classes(row(2.1, 2.2), age), integer())
})

test_that("a quarterly bundled model counts its ages in quarters (#303)", {
  cfg <- setup_legacy_config("io_yft")
  inputs <- s301_setup(cfg)$engine_inputs
  cfg$outputs <- transform(cfg$outputs[6, ], adreport = TRUE, age_lower = 1, age_upper = 2)
  inputs$outputs <- .opal_engine_outputs(cfg, inputs)
  walk <- .opal_engine(inputs$parameters, inputs, keep_history = TRUE)
  first <- inputs$options$first_age
  classes <- which((first + seq_len(inputs$options$n_age) - 1) %in% 4:8)
  expect_length(classes, 5)
  expect_equal(.opal_output_value(inputs$outputs[[1]], walk, inputs),
               colSums(walk$numbers[classes, 1, ]))
})

# Partitions --------------------------------------------------------------------------------

test_that("quantities by partition are those of each partition (#303)", {
  parts_register()
  cfg <- parts_config()
  cfg$outputs <- outputs_table(cfg, ages = c(2, 4), by_partition = TRUE)
  values <- parts_values()
  e <- parts_inputs(cfg, values)
  e$outputs <- .opal_engine_outputs(cfg, e)
  r <- parts_reference(values, B0 = exp(e$parameters$log_B0))
  walk <- .opal_engine(e$parameters, e, keep_outputs = TRUE)
  got <- lapply(e$outputs, function(row) {
    matrix(.opal_output_value(row, walk, e), ncol = 4)
  })
  names(got) <- paste0(cfg$outputs$quantity, ifelse(is.na(cfg$outputs$age_lower), "", "_2_4"))
  mature <- vapply(1:4, function(p) c(0, rep(values$a50[p], 5)), numeric(6))
  by <- function(f) t(vapply(1:6, function(k) f(r$numbers[, , k]), numeric(4)))
  SB <- by(function(N) colSums(N * mature))
  # The unfished equilibrium of each partition, a quarter of the recruits in each.
  unfished <- vapply(1:4, function(p) {
    L <- exp(-values$M[p] * 0:5)
    L[6] <- L[6] / (1 - exp(-values$M[p]))
    r$R0 / 4 * sum(L * mature[, p])
  }, 1)
  expect_equal(got$spawning_biomass, SB, tolerance = 1e-9)
  expect_equal(got$static_depletion, SB / rep(unfished, each = 6), tolerance = 1e-9)
  expect_equal(got$dynamic_depletion, SB / got$dynamic_unfished_spawning_biomass)
  expect_equal(got$recruitment, by(function(N) N[1, ]), tolerance = 1e-9)
  expect_equal(got$numbers, by(colSums), tolerance = 1e-9)
  expect_equal(got$numbers_2_4, by(function(N) colSums(N[2:4, ])), tolerance = 1e-9)
  V <- t(vapply(1:5, function(y) vapply(1:4, function(p) {
    r$meets(r$numbers[, , y], "a", e$index_records$in_weight[1], partitions = p, year = y)
  }, 1), numeric(4)))
  expect_equal(got$vulnerable_biomass, V, tolerance = 1e-9)
  # The partitions differ, so that no two of them can be exchanged.
  expect_true(all(apply(V, 1, function(v) min(dist(v)) > 1e-3 * max(v))))
  # The rows that are no ratio sum to those that are not by partition.
  total <- cfg
  total$outputs$by_partition <- FALSE
  rows <- .opal_engine_outputs(total, e)
  for (k in c(1, 2, 5:8)) {
    expect_equal(.opal_output_value(rows[[k]], walk, e), rowSums(got[[k]]), tolerance = 1e-12)
  }
  # The table has the partitions in the order of the values.
  table <- .opal_output_table(cfg, e, walk)
  expect_equal(table$value, unlist(got, use.names = FALSE))
  numbers <- table[table$quantity == "numbers", ]
  expect_identical(unique(numbers$partition), e$partitions$name)
  expect_identical(numbers$sex, rep(rep(c("female", "male"), each = 12), 2))
  # Standard errors on the tape against finite differences, for a covariance given.
  free <- c("log_B0", "rdev_y")
  map <- lapply(e$parameters[setdiff(names(e$parameters), free)], function(p) {
    factor(rep(NA, length(p)))
  })
  tape <- .opal_engine_object(e, .opal_engine_objective, map = map, silent = TRUE)
  H <- crossprod(matrix(sin(1:36), 6)) + 20 * diag(6)
  report <- s301_quiet(RTMB::sdreport(tape, par.fixed = tape$par, hessian.fixed = H))
  f <- function(par) {
    walk <- .opal_engine(tape$env$parList(par), e, keep_outputs = TRUE)
    unlist(lapply(e$outputs, .opal_output_value, walk, e))
  }
  expect_equal(unname(report$value), table$value, tolerance = 1e-12)
  expect_equal(report$sd, outputs_se(f, tape$par, solve(H)), tolerance = 1e-6)
})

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
  expect_identical(calls, 0)
  cfg$outputs$adreport[5] <- TRUE
  # Phases and passes calculate nothing.
  phased <- opal_update(s301_object(cfg), phases = list(rdev_y = rep(2, 5)))
  fit <- s301_fit(phased)
  expect_length(fit$fit$diagnostics$optimisation$phases, 2)
  expect_identical(calls, 1)
  expect_identical(sum(opal_derived(fit, "outputs")$quantity == "recruitment"), 6L)
  expect_null(s301_fit(cfg, check = FALSE)$derived$outputs)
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

test_that("the Hessian says what it is of, and one of another fit is not used (#303)", {
  expect_identical(outputs_fit()$fit$hessian[c("objective", "method")],
                   list(objective = "joint", method = "exact"))
  expect_identical(outputs_fit(random = TRUE)$fit$hessian$objective, "marginal")
  expect_match(outputs_fit(random = TRUE)$fit$hessian$method, "differences")
  fit <- outputs_fit()
  # The mark of another optimum, carried over with its record.
  other <- s301_attach(s301_object(outputs_config()), 0.05)
  other$fit$hessian <- fit$fit$hessian
  expect_error(.opal_fixed_covariance(other, "f"), "short of its optimum",
               class = "opal_covariance_invalid")
  expect_no_se(other, "short of its optimum")
  expect_false(isTRUE(all.equal(.opal_estimates_sdreport(other)$cov.fixed,
                                .opal_estimates_sdreport(fit)$cov.fixed)))
  changes <- list(
    estimates = function(x) { x$fit$opt$par[1] <- x$fit$opt$par[1] + 1e-6; x },
    fixed = function(x) { x$fit$parameters$log_h <- x$fit$parameters$log_h - 0.01; x },
    map = function(x) { x$map$rdev_y <- factor(c(NA, 1:4)); x },
    random = function(x) { x$random <- "rdev_y"; x },
    bounds = function(x) { x$bounds$upper[1] <- x$bounds$upper[1] + 1; x })
  expect_true(.opal_hessian_current(fit))
  for (name in names(changes)) {
    expect_false(.opal_hessian_current(changes[[name]](fit)), info = name)
  }
})

test_that("who looks for the default rows is told how to get them (#303)", {
  fit <- outputs_fit()
  error <- expect_error(opal_derived(fit, "outputs"), class = "opal_outputs_missing")
  code <- regmatches(conditionMessage(error),
                     regexpr("x <- opal_update\\([^)]*\\)", conditionMessage(error)))
  x <- fit
  suppressMessages(eval(parse(text = code)))
  got <- opal_derived(x, "outputs")
  expect_identical(unique(got$quantity), fit$config$outputs$quantity[1:4])
  expect_gt(sum(is.finite(got$se)), 20)
  expect_error(opal_derived(s301_object(outputs_config()), "outputs"), "opal_fit",
               class = "opal_outputs_missing")
  expect_error(opal_derived(fit, "another"), "No stored analysis named 'another'")
})

test_that("no standard error where the fit is not at an inner optimum (#303, #388)", {
  # A parameter at its bound.
  cfg <- s301_quiet(parameter_values(outputs_config(), "B0", upper = 600, init = 500))
  x <- expect_no_se(s301_fit(cfg), "held at a bound: log_B0.*parameter_values\\(\\)")
  expect_false(x$fit$hessian$valid)
  # The Hessian alone would give one.
  expect_true(x$fit$hessian$positive)
  # Short of the optimum, and then with the advice of the message.
  near <- s301_attach(s301_object(outputs_config()), 0.05)
  expect_no_se(near, "standard errors short of its optimum.*opal_fit\\(x, newton_steps = 5\\)")
  there <- s301_quiet(opal_fit(near, newton_steps = 5))
  expect_true(there$fit$hessian$valid)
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

test_that("a failure of sdreport() gives the values and says so (#303)", {
  fit <- .opal_keep_hessian(outputs_fit())
  local_mocked_bindings(.opal_at_fit = function(...) stop("no tape"))
  expect_message(x <- opal_update(fit, outputs = outputs_table()), "no tape",
                 class = "opal_outputs_no_se")
  expect_true(all(is.na(opal_derived(x, "outputs")$se)))
})

# R-hat and effective sample size in the check of the draws: the limits, the quantities of interest,
# and what summary() shows. Both engines.

test_that("the table of quantities has the numbers of the draws of each, on both engines", {
  # The quantities worked out draw by draw with a runtime, apart from the check.
  reported <- function(x, name) {
    m <- x$mcmc
    draws <- matrix(m$samples[-seq_len(m$warmup), , m$par_names], ncol = length(m$par_names))
    object <- s301_quiet(opal_rtmb(x, fresh = TRUE))
    values <- apply(draws, 1L, function(p) object$report(p)[[name]])
    array(t(values), c(m$iter, m$chains, nrow(values)))
  }
  numbers <- function(a) {
    each <- function(f) apply(a, 3L, f)
    data.frame(rhat = each(posterior::rhat), ess_bulk = each(posterior::ess_bulk),
               ess_tail = each(posterior::ess_tail))
  }
  x <- mcmc_quiet(s301_object(mcmc_config(), engine = "0.2.0"), sampler = mock_opal_sampler,
                  seed = 3, num_samples = 100L, check = FALSE)
  q <- s301_quiet(opal_check(x, "mcmc"))$validation$mcmc$metrics$quantities
  expect_named(q, c("label", "quantity", "element", "finite", "rhat", "ess_bulk", "ess_tail"))
  for (name in paste0(c("spawning_biomass", "static_depletion", "dynamic_depletion"), "_y")) {
    of <- q[q$quantity == name, ]
    expect_identical(of$label, sprintf("%s[%d]", name, of$element))
    expect_equal(of[c("rhat", "ess_bulk", "ess_tail")],
                 numbers(reported(x, name)[, , of$element]), ignore_attr = TRUE)
  }
  expect_setequal(q$quantity, c("spawning_biomass_y", "static_depletion_y", "dynamic_depletion_y"))
  # The model starts unfished: both depletions are 1 there in every draw.
  expect_identical(setdiff(seq_len(6L), q$element[q$quantity == "static_depletion_y"]), 1L)
  # The new engine with the same draws, which are in another order there.
  y <- s301_object(mcmc_config())
  there <- sub("rdev_y", "rdev_est", x$mcmc$par_names)
  samples <- x$mcmc$samples[, , match(mcmc_names(y), there)]
  dimnames(samples)[[3L]] <- mcmc_names(y)
  y <- s301_quiet(opal_attach_mcmc(y, list(samples = samples, warmup = x$mcmc$warmup)))
  new <- y$validation$mcmc$metrics$quantities
  expect_named(new, c("label", "quantity", "year", "step", "t", "finite", "rhat", "ess_bulk",
                      "ess_tail"))
  expect_identical(paste0(new$quantity, "_y"), q$quantity)
  # Not exact: the two draws in the middle are as far from their median, but for rounding.
  expect_equal(new[c("rhat", "ess_bulk", "ess_tail")], q[c("rhat", "ess_bulk", "ess_tail")],
               tolerance = 2e-3)
  expect_identical(new$label, sprintf("%s[%d]", new$quantity, 2000L + q$element))
  # The same whatever the model reports.
  outputs <- y$config$outputs
  outputs$adreport <- FALSE
  z <- s301_quiet(opal_check(opal_update(y, outputs = outputs), "mcmc"))
  expect_identical(z$validation$mcmc$metrics$quantities, new)
})

test_that("a quantity outside the limits fails the check and is named", {
  for (engine in c("event_walk", "0.2.0")) {
    x <- mcmc_quiet(s301_object(mcmc_config(), engine = engine), sampler = mock_opal_sampler,
                    seed = 12, num_samples = 200L)
    expect_identical(summary(x)$checks$mcmc, "passed")
    m <- x$validation$mcmc$metrics
    smallest <- function(z) min(z$ess_bulk, z$ess_tail)
    expect_lt(smallest(m$quantities), smallest(m$parameters))
    between <- mean(c(smallest(m$quantities), smallest(m$parameters)))
    name <- m$quantities$label[which.min(pmin(m$quantities$ess_bulk, m$quantities$ess_tail))]
    expect_warning(y <- opal_check(x, "mcmc", min_ess = between), name, fixed = TRUE)
    expect_identical(summary(y)$checks$mcmc, "failed")
    # And by R-hat, with limits that the parameters are within.
    table <- data.frame(label = "a", rhat = c(1, 1.02), ess_bulk = 500, ess_tail = 500)
    expect_false(.opal_chains_within(table, 1.01, 400))
    expect_true(.opal_chains_within(table, 1.02, 400))
    expect_false(.opal_chains_within(transform(table, ess_tail = c(500, 399)), 1.02, 400))
    expect_false(.opal_chains_within(transform(table, rhat = c(1, NA)), 1.02, 400))
  }
})

test_that("a parameter outside the limits fails the check when the quantities are within them", {
  x <- s301_object(mcmc_config())
  m <- mock_opal_sampler(s301_quiet(opal_rtmb(x)), num_samples = 200L)
  # One chain elsewhere, in a parameter that the population does not depend on.
  m$samples[, 2, "log_cpue_q"] <- m$samples[, 2, "log_cpue_q"] + 1
  said <- s301_conditions(y <- opal_attach_mcmc(x, m, check_args = list(min_ess = 100)))$text
  expect_true(.opal_chains_within(y$validation$mcmc$metrics$quantities, 1.01, 100))
  expect_identical(summary(y)$checks$mcmc, "failed")
  expect_match(grep("check failed", said, value = TRUE), "('cpue:catchability'), above 1.01",
               fixed = TRUE)
})

test_that("the quantities of a model with seasons are named by year and step", {
  x <- s301_object(engine_config(dt = 0.5))
  inputs <- x[["engine_inputs"]]
  reader <- .opal_quantity_reader(x, inputs)
  pass <- .opal_numeric_pass(x$parameters, inputs)
  keys <- reader$keys(pass)
  expect_length(reader$values(pass), nrow(keys))
  years <- range(inputs$steps$year)
  by_hand <- sprintf("[%d, step %d]", rep(seq(years[1], years[2]), each = 2L), 1:2)
  expect_identical(keys$label[keys$quantity == "static_depletion"],
                   paste0("static_depletion", c(by_hand, sprintf("[%d, step 1]", years[2] + 1L))))
})

test_that("only a quantity that is the same in every draw is left out", {
  set.seed(1)
  mixed <- stats::rnorm(400)
  stuck <- rep(1:4, each = 100)
  values <- cbind(mixed, same = 1, rounding = 1 + 1e-15 * mixed, none = NA_real_, stuck = stuck,
                  broken = replace(mixed, 7, NaN), infinite = replace(mixed, 7, Inf))
  q <- .opal_quantity_diagnostics(data.frame(label = colnames(values)), values, chains = 4L)
  expect_identical(q$label, c("mixed", "stuck", "broken", "infinite"))
  expect_identical(q$rhat[1L], posterior::rhat(matrix(mixed, 100)))
  # Constant within the chains and not between them: a failure.
  expect_gt(q$rhat[2L], 2)
  expect_false(.opal_chains_within(q[2L, ], 1.01, 1))
  expect_true(all(is.na(q$rhat[3:4])))
  expect_identical(q$finite, c(TRUE, TRUE, FALSE, FALSE))
  none <- .opal_quantity_diagnostics(data.frame(label = "same"), values[, "same", drop = FALSE], 4L)
  expect_identical(dim(none), c(0L, 5L))
  expect_true(.opal_chains_within(none, 1.01, 400))
  # Of several that are not finite the message names one, and the worst is among the others.
  m <- list(parameters = data.frame(variable = "p", rhat = 1, ess_bulk = 500, ess_tail = 450),
            quantities = q, divergences = 0, treedepth_hits = 0, sampler_diagnostics_known = TRUE)
  expect_identical(.opal_chains_worst(.opal_chains_judged(m))$max_rhat_of, "stuck")
  x <- list(mcmc = list(chains = 4L, iter = 100L, warmup = 0L,
                        samples = array(mixed, c(100L, 4L, 1L), list(NULL, NULL, "p"))))
  limits <- list(max_rhat = 1.01, min_ess = 400)
  said <- .opal_mcmc_failed_text(x, list(metrics = m, settings = limits))
  expect_match(said, "'broken' is not finite in every draw", fixed = TRUE)
  expect_match(said, "the chains stand at different values of 'stuck'", fixed = TRUE)
  expect_match(said, "effective sample size down to 4 ('stuck')", fixed = TRUE)
  expect_no_match(said, "R-hat up to")
})

test_that("a draw that cannot be evaluated fails the check with its reason", {
  x <- s301_object(mcmc_config())
  m <- mock_opal_sampler(s301_quiet(opal_rtmb(x)), num_samples = 50L)
  m$samples[20, 1, "log_B0"] <- 800
  said <- s301_conditions(y <- opal_attach_mcmc(x, m))$text
  expect_match(grep("check failed", said, value = TRUE), "1 of 100 draws fail", fixed = TRUE)
  expect_match(grep("check failed", said, value = TRUE), "' is not finite in every draw", fixed = TRUE)
})

test_that("400 is the default limit of the effective sample size, and a check keeps its own", {
  expect_identical(formals(opal_check)$min_ess, 400)
  x <- s301_object(mcmc_config())
  few <- mcmc_quiet(x, sampler = mock_opal_sampler, seed = 3, chains = 2, num_samples = 120L)
  expect_identical(summary(few)$checks$mcmc, "failed")
  explored <- mcmc_quiet(x, sampler = mock_opal_sampler, seed = 3, chains = 2, num_samples = 120L,
                         check_args = list(min_ess = 100, max_rhat = 1.05))
  expect_identical(summary(explored)$checks$mcmc, "passed")
  expect_identical(summary(explored)$mcmc$diagnostics$limits$min_ess, 100)
  expect_output(print(explored), "), limit 100", fixed = TRUE)
  # A number just below the limit is not shown as the limit.
  expect_identical(.opal_ess_text(399.6, 400), "399")
  expect_identical(.opal_ess_text(400, 400), "400")
  expect_identical(.opal_ess_text(674.9, 674.5), "674.9")
  expect_identical(.opal_rhat_text(1.0102, 1.01), "1.011")
  expect_identical(.opal_rhat_text(1.01, 1.01), "1.010")
  expect_identical(.opal_rhat_text(1.01 + 5e-10, 1.01), "1.011")
  # One within a limit with more decimals is not shown beyond it, nor the other way round.
  expect_identical(.opal_rhat_text(1.00541, 1.0055), "1.0055")
  expect_identical(.opal_rhat_text(1.00551, 1.0055), "1.0056")
  expect_identical(.opal_rhat_text(Inf, 1.01), "Inf")
})

test_that("summary() shows how well the chains sampled, and no value of a quantity", {
  for (engine in c("event_walk", "0.2.0")) {
    start <- s301_object(mcmc_config(), engine = engine)
    x <- mcmc_quiet(start, sampler = mock_opal_sampler, seed = 12, num_warmup = 10L,
                    num_samples = 200L)
    m <- x$validation$mcmc$metrics
    d <- summary(x)$mcmc$diagnostics
    expect_named(d, c("min_ess", "min_ess_of", "max_rhat", "max_rhat_of", "divergences",
                      "treedepth_hits", "limits", "parameters_only"))
    of <- function(column) c(m$parameters[[column]], m$quantities[[column]])
    expect_identical(d$min_ess, min(of("ess_bulk"), of("ess_tail")))
    expect_identical(d$max_rhat, max(of("rhat")))
    names <- c(m$parameters$label %||% m$parameters$variable, m$quantities$label)
    expect_identical(d$max_rhat_of, names[which.max(of("rhat"))])
    shown <- utils::capture.output(print(x))
    expect_identical(utils::tail(shown, 3L), c(
      sprintf("Smallest effective sample size: %d ('%s'), limit 400", floor(d$min_ess), d$min_ess_of),
      sprintf("Largest R-hat: %s ('%s'), limit 1.01", .opal_rhat_text(d$max_rhat, 1.01), d$max_rhat_of),
      "Divergences: 0; iterations at the largest tree depth: 0"))
  }
  # Shown too when the check failed, and not once it is stale or was not run.
  bad <- mock_opal_sampler(s301_quiet(opal_rtmb(start)), num_samples = 50L)
  bad$sampler_params[[1]][30:32, "divergent__"] <- 1
  failed <- s301_quiet(opal_attach_mcmc(start, bad))
  expect_output(print(failed), "Divergences: 3; iterations", fixed = TRUE)
  bad$sampler_params <- NULL
  expect_output(print(s301_quiet(opal_attach_mcmc(start, bad))),
                "Divergences: not known; iterations at the largest tree depth: not known")
  unchecked <- s301_quiet(opal_attach_mcmc(start, x$mcmc, check = FALSE))
  expect_null(summary(unchecked)$mcmc$diagnostics)
  expect_no_match(utils::capture.output(print(unchecked)), "R-hat")
  expect_false(is.null(.opal_mcmc_summary(x)))
  x$validation$mcmc$identity$posterior <- "another"
  expect_null(.opal_mcmc_summary(x))
})

test_that("checks without the quantities say so", {
  # A check that an earlier version stored, with its limit.
  old <- opal_read(system.file("extdata", "assessment_example.rds", package = "opal"))
  expect_identical(summary(old)$checks$mcmc, "passed")
  shown <- utils::capture.output(print(old))
  expect_match(shown, "^Smallest effective sample size: 2585 \\('log_B0'\\), limit 100$", all = FALSE)
  expect_match(shown, "of the parameters only", all = FALSE)
  # It passes with the limits of now, its quantities too.
  new <- opal_check(old, "mcmc")
  expect_identical(summary(new)$checks$mcmc, "passed")
  expect_no_match(utils::capture.output(print(new)), "of the parameters only")
  # Draws without the random effects.
  x <- s301_object(mcmc_config(random = TRUE))
  x <- mcmc_quiet(x, sampler = mock_opal_sampler, seed = 3, laplace = TRUE,
                  metric = "unit", num_samples = 200L)
  expect_null(x$validation$mcmc$metrics$quantities)
  expect_true(summary(x)$mcmc$diagnostics$parameters_only)
  # A summary that an earlier version stored.
  s <- summary(new)
  s$mcmc$diagnostics <- NULL
  expect_output(print(s), "retained iterations")
})

# Which draws an object has after a run that failed its check, and what opal says then. What a failed
# check says of parameters that do not move.

test_that("earlier draws stay in place of a failed run only if they pass its limits (F1)", {
  limits <- function(ess) list(min_ess = ess, max_rhat = 1.05)
  chosen <- function(said) said$text[said$class == "opal_mcmc_draws_chosen"]
  run <- function(x, seed, n, ..., check_args = list()) {
    s301_conditions(y <<- opal_mcmc(x, sampler = mock_opal_sampler, seed = seed, chains = 2,
                                    num_samples = n, check_args = check_args, ...))
  }
  y <- NULL
  start <- s301_object(mcmc_config(), engine = "0.2.0")
  expect_length(chosen(run(start, 13, 120L, check_args = limits(50))), 0L)
  first <- y
  expect_identical(summary(first)$checks$mcmc, "passed")
  # A longer run that fails the default limits is better than the first, which fails them too.
  said <- chosen(run(first, 5, 160L))
  expect_identical(summary(y)$checks$mcmc, "failed")
  expect_identical(y$mcmc$iter, 160L)
  expect_identical(y$mcmc_history[[1]]$mcmc, first$mcmc)
  expect_match(said, paste("has the new draws now. The earlier ones passed their check with",
                           "min_ess = 50 and max_rhat = 1.05, but not with the limits of this one"),
               fixed = TRUE)
  expect_match(said, "are in `mcmc_history`, as its last element", fixed = TRUE)
  # After one that had failed too.
  expect_match(chosen(run(y, 6, 130L)), "new draws now. The earlier ones are in `mcmc_history`",
               fixed = TRUE)
  expect_identical(y$mcmc$iter, 130L)
  # One that fails limits that the first passes, and one without a check, are put aside.
  said <- chosen(run(first, 5, 20L, check_args = limits(60)))
  expect_match(said, paste("failed their check and are not used: the object still has the earlier",
                           "ones, which passed their check and pass with the limits of this one too"), fixed = TRUE)
  expect_identical(y$mcmc, first$mcmc)
  expect_identical(y$validation$mcmc, first$validation$mcmc)
  expect_identical(y$mcmc_history[[1]]$status, "not_selected")
  expect_identical(y$mcmc_history[[1]]$mcmc$iter, 20L)
  expect_match(chosen(run(first, 5, 20L, check = FALSE)), "were not checked and are not used",
               fixed = TRUE)
  expect_identical(y$mcmc, first$mcmc)
  # With other tolerances of biology the earlier draws are judged again: the error of the catch is
  # about 1e-8 here.
  judge <- function(x, ...) {
    .opal_draws_judged(x, utils::modifyList(first$validation$mcmc$settings, list(...)))
  }
  loose <- judge(first, catch_tolerance = 1e-5)
  expect_true(loose$passes)
  expect_identical(loose$validation$settings$catch_tolerance, 1e-5)
  expect_false(judge(first, catch_tolerance = 1e-13)$passes)
  # And so are those of a check of an earlier version, which has no quantities.
  old <- mcmc_checked_before(first)
  again <- judge(old)
  expect_true(again$passes)
  expect_identical(again$validation$metrics$quantities, first$validation$mcmc$metrics$quantities)
  smallest <- function(z) min(z$ess_bulk, z$ess_tail)
  between <- function(m) mean(c(smallest(m$parameters), smallest(m$quantities)))
  m <- first$validation$mcmc$metrics
  expect_lt(smallest(m$quantities), smallest(m$parameters))
  expect_false(judge(old, min_ess = between(m))$passes)
  expect_false(judge(first, min_ess = between(m))$passes)
  # The other way round: a parameter that was sampled worse than the quantities. Nothing is judged
  # again for what the stored numbers rule out.
  run(start, 3, 120L, check_args = limits(50))
  m <- y$validation$mcmc$metrics
  expect_lt(smallest(m$parameters), smallest(m$quantities))
  local({
    local_mocked_bindings(opal_check = function(...) stop("judged again"), .package = "opal")
    expect_false(judge(y, min_ess = between(m))$passes)
    expect_false(judge(mcmc_checked_before(y), min_ess = between(m), catch_tolerance = 1)$passes)
    expect_false(judge(first, min_ess = 400, catch_tolerance = 1)$passes)
  })
  # A run that passes says nothing.
  expect_length(chosen(run(first, 7, 130L, check_args = limits(50))), 0L)
  expect_identical(y$mcmc$iter, 130L)
})

test_that("a check that was made again stays with the draws, and the warning has its reason", {
  chosen <- function(said) said$text[said$class == "opal_mcmc_draws_chosen"]
  start <- s301_object(mcmc_config(), engine = "0.2.0")
  first <- mcmc_checked_before(mcmc_quiet(start, sampler = mock_opal_sampler, seed = 13, chains = 2,
                                          num_samples = 120L,
                                          check_args = list(min_ess = 50, max_rhat = 1.05)))
  run <- function(...) {
    s301_conditions(y <<- opal_mcmc(first, sampler = mock_opal_sampler, seed = 5, chains = 2,
                                    num_samples = 20L, check_args = list(max_rhat = 1.05, ...)))
  }
  y <- NULL
  run(min_ess = 60)
  expect_identical(y$mcmc, first$mcmc)
  expect_s3_class(y$validation$mcmc$metrics$quantities, "data.frame")
  expect_identical(summary(y)$checks$mcmc, "passed")
  # The same two limits that the parameters passed, but not the quantities (78).
  said <- chosen(run(min_ess = 100))
  expect_identical(y$mcmc$iter, 20L)
  expect_match(said, paste("passed their check, but fail it when it is made as for the new ones,",
                           "also of spawning biomass and depletion. The chains: effective sample",
                           "size down to"), fixed = TRUE)
  expect_match(said, "below 100. They are in `mcmc_history`", fixed = TRUE)
  expect_no_match(said, "limits of this one")
  expect_false(y$mcmc_history[[1]]$validation$passes)
  # Other tolerances.
  now <- opal_check(first, "mcmc", min_ess = 50, max_rhat = 1.05)
  first <- now
  said <- chosen(run(min_ess = 50, catch_tolerance = 1e-13))
  expect_match(said, "as for the new ones. 240 of 240 draws fail the checks of biology", fixed = TRUE)
  expect_match(said, "catch_reconstruction. They are in", fixed = TRUE)
})

test_that("draws without an R-hat or an effective sample size get the reason", {
  x <- s301_object(mcmc_config())
  sampled <- function(n, chains, change = identity) {
    m <- mock_opal_sampler(s301_quiet(opal_rtmb(x)), chains = chains, num_samples = n,
                           num_warmup = 0L)
    m$samples <- change(m$samples)
    y <- s301_quiet(opal_attach_mcmc(x, m))
    expect_identical(y$validation$mcmc$passes, FALSE)
    list(y = y, m = y$validation$mcmc$metrics, text = .opal_mcmc_failed_text(y, y$validation$mcmc))
  }
  # B1: nearly all draws of a parameter are the same. The low numbers of others are said too.
  few <- function(s) {
    s[, , "log_cpue_q"] <- 0
    s[c(5, 20), , "log_cpue_q"] <- -0.01
    s
  }
  r <- sampled(120L, 2L, few)
  expect_match(r$text, paste("the effective sample size of 'cpue:catchability' is not known, since",
                             "nearly all its draws are the same"), fixed = TRUE)
  expect_match(r$text, "effective sample size down to [0-9]+ .*, below 400")
  # That alone fails a check, with limits that all else is far within.
  x0 <- x
  m <- mock_opal_sampler(s301_quiet(opal_rtmb(x0)), chains = 4L, num_samples = 200L)
  m$samples[, , "log_cpue_q"] <- 0
  m$samples[c(40, 90), , "log_cpue_q"] <- -0.01
  y <- s301_quiet(opal_attach_mcmc(x0, m, check_args = list(min_ess = 100, max_rhat = 1.05)))
  expect_identical(y$validation$mcmc$passes, FALSE)
  table <- y$validation$mcmc$metrics$parameters
  expect_identical(is.na(table$ess_tail), table$label == "cpue:catchability")
  expect_true(all(table$rhat < 1.05) && all(table$ess_bulk > 100) && m$iter == 200L)
  expect_match(.opal_mcmc_failed_text(y, y$validation$mcmc), paste(
    "The chains: the effective sample size of 'cpue:catchability' is not known, since nearly all",
    "its draws are the same. See"), fixed = TRUE)
  # B2: two chains that stand at different values, and four, two at two.
  for (at in list(c(650, 670), c(650, 650, 670, 670))) {
    r <- sampled(100L, length(at), function(s) {
      s[, , "log_B0"] <- rep(log(at), each = 100L)
      s[, , grep("^rdev", dimnames(s)[[3L]])] <- 0
      s
    })
    expect_match(r$text, "the chains stand at different values of 'B0'", fixed = TRUE)
    expect_match(r$text, "'recruitment_deviation[2001]' is the same in every draw", fixed = TRUE)
    expect_no_match(r$text, "too few|not finite|not known, since|longer chains")
    expect_match(r$text, "could not move: look at the starting values and the bounds. See",
                 fixed = TRUE)
    expect_true(all(r$m$quantities$finite))
    expect_true(all(r$m$quantities$rhat == Inf))
  }
  # Each chain moves once, at the same time.
  once <- array(rep(1:2, each = 50), c(100, 2, 1))
  expect_identical(s301_quiet(.opal_draw_diagnostics(once))$rhat, Inf)
  expect_false(.opal_chains_stand(array(1, c(100, 2, 1))))
  expect_false(.opal_chains_stand(array(c(rep(1:2, each = 50), stats::rnorm(100)), c(100, 2, 1))))
  # Too few iterations: with 3 no R-hat, with 5 no effective sample size.
  for (n in c(2L, 3L, 5L)) {
    r <- sampled(n, 4L)
    expect_match(r$text, "too few iterations for an R-hat and an effective sample size", fixed = TRUE)
    expect_match(r$text, "Sample again with longer chains", fixed = TRUE)
    expect_no_match(r$text, "not finite|the same")
  }
})

test_that("the posterior package's note on the sample size comes once", {
  # Draws that alternate around the start: every parameter and quantity has more than it can have.
  x <- s301_object(mcmc_config())
  draws <- mcmc_draws(x, n = 40L)
  centre <- matrix(colMeans(draws), 40L, ncol(draws), byrow = TRUE)
  draws[] <- centre + rep(c(-1, 1), 20L) * abs(draws - centre)
  x <- mcmc_attach(x, draws)
  capped <- s301_conditions(.opal_draw_diagnostics(array(draws, c(40L, 1L, ncol(draws)))))
  expect_gt(nrow(capped), 1L)
  said <- s301_conditions(opal_check(x, "mcmc"))$text
  expect_length(grep("ESS has been capped", said), 1L)
})

test_that("a grid that an earlier version checked has to be checked again for its draws", {
  x <- mcmc_quiet(s301_object(mcmc_config()), sampler = mock_opal_sampler, seed = 12,
                  num_samples = 200L)
  grid <- structure(list(models = list(a = x, b = mcmc_checked_before(x))), class = "opal_grid")
  expect_error(opal_grid_draws(grid, 4), "the draws of scenario 'b' were checked by an earlier",
               class = "opal_grid_draws_check")
  # A member without draws, without a model or with a failed check comes first: the call would not
  # run, or not help.
  wrong <- function(model, text) {
    with <- grid
    with$models <- c(grid$models[c("b", "a")], list(c = model))
    expect_error(opal_grid_draws(with, 4), text, fixed = TRUE)
  }
  wrong(s301_object(mcmc_config()), "check; 'c' has none.")
  wrong(NULL, "check; 'c' has none.")
  failed <- s301_quiet(opal_check(x, "mcmc", min_ess = 1e5))
  wrong(failed, "check; that of 'c' failed: see summary(grid$models[[\"c\"]]).")
  # What it says.
  grid$models <- lapply(grid$models, opal_check, scope = "mcmc")
  expect_identical(nrow(opal_grid_draws(grid, 4)), 8L)
})

test_that("a parameter that never moves is named as such", {
  x <- s301_object(mcmc_config())
  m <- mock_opal_sampler(s301_quiet(opal_rtmb(x)), num_samples = 100L)
  m$samples[, , "log_cpue_q"] <- 0
  m$sampler_params[[1]][20, c("divergent__", "treedepth__")] <- c(1, 10)
  said <- s301_conditions(y <- opal_attach_mcmc(x, m, check_args = list(min_ess = 1, max_rhat = 2)))
  expect_match(grep("check failed", said$text, value = TRUE), paste(
    "The chains: 1 divergence; 1 iteration at the largest tree depth;",
    "'cpue:catchability' is the same in every draw."), fixed = TRUE)
  expect_output(print(y), "sample size: not known ('cpue:catchability')", fixed = TRUE)
  one <- mock_opal_sampler(s301_quiet(opal_rtmb(x)), chains = 1L, num_samples = 20L)
  expect_output(print(s301_quiet(opal_attach_mcmc(x, one))),
                "MCMC: 1 chain; 20 retained iterations", fixed = TRUE)
})

test_that("a failed check of the draws ends with what to do next, by what failed", {
  x <- s301_object(mcmc_config())
  good <- mock_opal_sampler(s301_quiet(opal_rtmb(x)), num_samples = 50L)
  ending <- function(m, ...) {
    text <- s301_conditions(opal_attach_mcmc(x, m, check_args = list(max_rhat = 2, ...)))$text
    sub(".*?( Sample again| See )", "\\1", grep("check failed", text, value = TRUE), perl = TRUE)
  }
  see <- " See \"When the check of the draws fails\" in ?opal_check."
  longer <- "longer chains (larger num_warmup and num_samples)"
  set <- function(m, name, value) { m$sampler_params[[1]][30, name] <- value; m }
  divergent <- set(good, "divergent__", 1)
  deep <- set(good, "treedepth__", 10)
  expect_identical(ending(good, min_ess = 400), paste0(" Sample again with ", longer, ".", see))
  # Longer chains do not remove divergences.
  expect_identical(ending(divergent, min_ess = 1), paste0(
    " Sample again with control = list(adapt_delta = 0.95), or a higher value.", see))
  expect_identical(ending(deep, min_ess = 1), paste0(
    " Sample again with control = list(max_treedepth = 12), or a higher value.", see))
  both <- set(deep, "divergent__", 1)
  expect_identical(ending(both, min_ess = 400), paste0(
    " Sample again with ", longer,
    " and control = list(adapt_delta = 0.95, max_treedepth = 12), or a higher value.", see))
  one <- mock_opal_sampler(s301_quiet(opal_rtmb(x)), chains = 1L, num_samples = 50L)
  expect_identical(ending(one, min_ess = 1), paste0(" Sample again with chains = 4.", see))
  # Only the biology of a draw: nothing about the chains.
  invalid <- good
  invalid$samples[30, 1, "log_B0"] <- log(1)
  expect_identical(ending(invalid, min_ess = 1), see)
  # opal_mcmc() passes `control` on to the sampler.
  expect_identical(mcmc_given(x, control = list(adapt_delta = 0.95))$control,
                   list(adapt_delta = 0.95))
})

test_that("with stop_on_failure the error has the object with the new draws", {
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_object(mcmc_config(), engine = engine)
    error <- expect_error(
      s301_quiet(opal_mcmc(x, sampler = mock_opal_sampler, seed = 3, num_samples = 20L,
                           check_args = list(stop_on_failure = TRUE))),
      "check failed, and `stop_on_failure` is TRUE. The chains: ", class = "opal_check_failed")
    expect_match(conditionMessage(error), "x <- rlang::last_error()$object", fixed = TRUE)
    y <- error$object
    expect_silent(validate_opal_obj(y, results = TRUE))
    expect_identical(y$mcmc$iter, 20L)
    expect_identical(summary(y)$checks$mcmc, "failed")
  }
  # A grid keeps them beside those of the others.
  cfg <- mcmc_config()
  grid <- s301_quiet(opal_grid(s301_object(cfg), list(a = cfg, b = cfg),
                               fit_args = list(newton_steps = 5L)))
  called <- 0L
  sampler <- function(...) {
    called <<- called + 1L
    do.call(mock_opal_sampler,
            utils::modifyList(list(...), list(num_samples = c(300L, 20L)[called])))
  }
  said <- s301_said(sampled <- opal_grid_mcmc(
    grid, sampler = sampler, seed = 3, check_args = list(stop_on_failure = TRUE)),
    "grid_mcmc_failed")
  expect_match(said, "the draws of scenario 'b' failed their check. They are kept: see", fixed = TRUE)
  expect_identical(sampled$summary$mcmc_passes, c(TRUE, FALSE))
  expect_identical(sampled$models$b$mcmc$iter, 20L)
  # The error of a fit, which the tables of a grid show, does not speak of draws.
  error <- expect_error(opal_check(grid$models$a, gradient_tolerance = 1e-300,
                                   stop_on_failure = TRUE), class = "opal_check_failed")
  expect_no_match(conditionMessage(error), "draws")
  expect_identical(summary(error$object)$checks$fit, "failed")
})

test_that("the object in the error of stop_on_failure has the earlier draws too", {
  start <- s301_object(mcmc_config(), engine = "0.2.0")
  first <- mcmc_quiet(start, sampler = mock_opal_sampler, seed = 13, chains = 2, num_samples = 120L,
                      check_args = list(min_ess = 50, max_rhat = 1.05))
  # The same with and without it, when the new draws are taken and when the earlier ones stay.
  for (limits in list(list(), list(min_ess = 60, max_rhat = 1.05))) {
    run <- function(...) {
      s301_conditions(y <<- opal_mcmc(first, sampler = mock_opal_sampler, seed = 5, chains = 2,
                                      num_samples = 20L, check_args = c(limits, list(...))))
    }
    chosen <- function(said) said$text[said$class == "opal_mcmc_draws_chosen"]
    y <- NULL
    expected <- chosen(run())
    kept <- y
    expect_length(expected, 1L)
    expect_identical(kept$mcmc$iter, if (length(limits)) 120L else 20L)
    y <- NULL
    error <- NULL
    said <- s301_conditions(tryCatch(opal_mcmc(
      first, sampler = mock_opal_sampler, seed = 5, chains = 2, num_samples = 20L,
      check_args = c(limits, list(stop_on_failure = TRUE))),
      opal_check_failed = function(e) error <<- e))
    expect_identical(chosen(said), expected)
    object <- error$object
    expect_silent(validate_opal_obj(object, results = TRUE))
    expect_identical(object$mcmc, kept$mcmc)
    expect_length(object$mcmc_history, 1L)
    expect_identical(object$mcmc_history[[1]][c("status", "mcmc")],
                     kept$mcmc_history[[1]][c("status", "mcmc")])
    expect_match(conditionMessage(error), "rlang::last_error()$object", fixed = TRUE)
  }
})

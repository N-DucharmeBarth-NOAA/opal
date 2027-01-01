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
                           "ones, which passed with the same limits"), fixed = TRUE)
  expect_identical(y$mcmc, first$mcmc)
  expect_identical(y$validation$mcmc, first$validation$mcmc)
  expect_identical(y$mcmc_history[[1]]$status, "not_selected")
  expect_identical(y$mcmc_history[[1]]$mcmc$iter, 20L)
  expect_match(chosen(run(first, 5, 20L, check = FALSE)), "were not checked and are not used",
               fixed = TRUE)
  expect_identical(y$mcmc, first$mcmc)
  # With other tolerances of biology the earlier draws are judged again.
  strict <- utils::modifyList(first$validation$mcmc$settings, list(catch_tolerance = 1e-5))
  expect_true(.opal_draws_pass(first, strict))
  expect_false(.opal_draws_pass(first, utils::modifyList(strict, list(min_ess = 400))))
  # And so are those of a check of an earlier version, which has no quantities.
  old <- first
  record <- old$validation$mcmc
  record$metrics$quantities <- NULL
  record$payload_id <- .opal_obj_hash(record[setdiff(names(record), "payload_id")])
  old$validation$mcmc <- record
  old <- .opal_obj_seal(old)
  expect_true(.opal_draws_pass(old, first$validation$mcmc$settings))
  m <- first$validation$mcmc$metrics
  smallest <- function(z) min(z$ess_bulk, z$ess_tail)
  between <- utils::modifyList(first$validation$mcmc$settings, list(
    min_ess = mean(c(smallest(m$parameters), smallest(m$quantities)))))
  expect_lt(smallest(m$quantities), smallest(m$parameters))
  expect_false(.opal_draws_pass(old, between))
  expect_false(.opal_draws_pass(first, between))
  # The other way round: a parameter that was sampled worse than the quantities.
  run(start, 3, 120L, check_args = limits(50))
  m <- y$validation$mcmc$metrics
  expect_lt(smallest(m$parameters), smallest(m$quantities))
  between$min_ess <- mean(c(smallest(m$parameters), smallest(m$quantities)))
  expect_false(.opal_draws_pass(y, between))
  # A run that passes says nothing.
  expect_length(chosen(run(first, 7, 130L, check_args = limits(50))), 0L)
  expect_identical(y$mcmc$iter, 130L)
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
  few <- s301_quiet(opal_attach_mcmc(x, list(samples = m$samples[1:2, , , drop = FALSE])))
  expect_match(.opal_mcmc_failed_text(few, few$validation$mcmc), "the same in every draw|too few")
  few$mcmc$samples[, , "log_cpue_q"] <- 1:4
  parameters <- few$validation$mcmc$metrics$parameters
  expect_match(.opal_no_rhat_text(few, parameters), "too few iterations")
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

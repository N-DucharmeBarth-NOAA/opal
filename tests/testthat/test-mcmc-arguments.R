# The settings of the sampler that opal_mcmc() is given, and what reaches SparseNUTS.

test_that("adapt_delta and max_treedepth reach the sampler in `control`, on both engines", {
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_object(mcmc_config(), engine = engine)
    given <- function(...) {
      seen <- NULL
      local_mocked_bindings(sample_snuts = mcmc_as_snuts(function(...) {
        seen <<- list(...)
        stop("captured")
      }), .package = "SparseNUTS")
      s301_quiet(opal_mcmc(x, seed = 1, chains = 1, ...))
      seen
    }
    seen <- given(adapt_delta = 0.95)
    expect_identical(seen$control, list(adapt_delta = 0.95))
    expect_null(seen$adapt_delta)
    seen <- given(max_treedepth = 12, control = list(adapt_delta = 0.9, adapt_window = 30))
    expect_mapequal(seen$control, list(adapt_delta = 0.9, adapt_window = 30, max_treedepth = 12))
    expect_identical(given(adapt_delta = 0.9, control = list(adapt_delta = 0.9))$control,
                     list(adapt_delta = 0.9))
    expect_null(given()$control)
    expect_identical(given(adapt_delta = NULL, control = list(adapt_delta = 0.9))$control,
                     list(adapt_delta = 0.9))
    wrong <- function(text, ...) {
      expect_error(opal_mcmc(x, ...), text, fixed = TRUE, class = "opal_mcmc_argument")
    }
    wrong("`adapt_delta` is 0.95 as an argument and 0.9 in `control`. Give it once.",
          adapt_delta = 0.95, control = list(adapt_delta = 0.9))
    wrong("the sampler has no argument 'stepsize' and 'num_sample'", stepsize = 0.1, num_sample = 5)
    wrong("`control` has no element 'stepsize'", control = list(stepsize = 0.1))
    wrong("`warmup` alone has no effect. Use `num_warmup`", warmup = 100)
  }
  # A sampler of the user gets what was given.
  own <- mcmc_given(x, adapt_delta = 0.95, mine = 1)
  expect_identical(own[c("adapt_delta", "mine")], list(adapt_delta = 0.95, mine = 1))
})

test_that("the elements of `control` are those that SparseNUTS reads", {
  read <- character()
  walk <- function(e) {
    if (is.call(e) && identical(e[[1L]], quote(`$`)) && identical(e[[2L]], quote(control))) {
      read <<- c(read, as.character(e[[3L]]))
    }
    if (is.call(e)) for (part in as.list(e)) if (!missing(part)) walk(part)
  }
  walk(body(SparseNUTS::sample_snuts))
  expect_setequal(read, .opal_snuts_control)
})

test_that("a higher adapt_delta makes smaller steps", {
  x <- s301_object(mcmc_config())
  step <- function(...) {
    y <- mcmc_quiet(x, seed = 4, chains = 1, num_warmup = 200, num_samples = 20, check = FALSE, ...)
    mean(utils::tail(y$mcmc$sampler_params[[1L]][, "stepsize__"], 20L))
  }
  high <- step(adapt_delta = 0.99)
  expect_lt(high, 0.7 * step())
  expect_identical(high, step(control = list(adapt_delta = 0.99)))
})

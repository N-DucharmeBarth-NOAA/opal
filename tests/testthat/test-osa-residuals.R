test_that("conditional composition CDFs match independent analytical cases", {
  pit <- opal:::.opal_composition_pit
  set.seed(42); u <- runif(1)
  set.seed(42); z <- pit(c(2, 3, 5), c(.2, .3, .5), 1)
  expect_equal(z[1], qnorm(pbinom(1, 10, .2) + u * dbinom(2, 10, .2)))
  expect_true(is.na(z[3]))
  z <- pit(c(.2, .3, .5), c(.3, .3, .4), 2, 10)
  expect_equal(z[1:2], qnorm(c(pbeta(.2, 3, 7), pbeta(.3/.8, 3, 4))))
  set.seed(42); z <- pit(c(2, 3, 5), c(.2, .3, .5), 3, 10)
  mass <- function(k) choose(10, k) * beta(k + 2, 10 - k + 8) / beta(2, 8)
  expect_equal(z[1], qnorm(mass(0) + mass(1) + u * mass(2)))
  expect_true(all(is.na(pit(c(10, 0, 0), c(.2, .3, .5), 1)[2:3])))
  expect_true(all(is.finite(pit(c(1000, 1, 1), c(.01, .49, .5), 1)[1:2])))
})

test_that("composition residuals calibrate for all three distributions", {
  set.seed(704)
  n <- 1500L
  p <- c(.2, .3, .5)
  for (family in 1:3) {
    z <- replicate(n, {
      obs <- if (family == 1) as.numeric(rmultinom(1, 60, p)) else {
        q <- rgamma(3, p * 30); q <- q / sum(q)
        if (family == 2) q else as.numeric(rmultinom(1, 60, q))
      }
      opal:::.opal_composition_pit(obs, p, family, 30)[1:2]
    })
    expect_lt(abs(mean(z)), .08)
    expect_lt(abs(sd(as.numeric(z)) - 1), .06)
    expect_lt(abs(cor(t(z))[1, 2]), .08)
  }
})

osa_fixture <- function(family, fractional = FALSE) {
  x <- small_opal_object()
  d <- x$data
  for (type in c("lf", "wf")) {
    fields <- list(switch = family, n_f = c(2L, 2L), fishery_f = 1:2,
      year_fi = list(1:2, 1:2), n_fi = list(c(120,120), c(120,120)),
      minbin = c(1L,1L), maxbin = c(15L,15L), obs_flat = rep(1:15,4),
      obs_ints = rep(1:15,4), obs_prop = rep((1:15)/120,4))
    names(fields) <- paste0(type, "_", names(fields))
    d[names(fields)] <- fields
    if (fractional) {
      d[[paste0(type, "_obs_flat")]] <- rep((1:15) + 0.25, 4)
      if (family == 1L) d[[paste0(type, "_n_fi")]] <- rep(list(rep(123.75, 2)), 2)
    }
    d[[paste0("n_",type)]] <- 4L
  }
  d$n_wt <- 15L
  d$wf_rebin_matrix <- diag(15L)
  x <- opal_build(opal_update(x, data = d))
  o <- opal_rtmb(x)
  opal_attach_fit(x, list(par = o$par, objective = o$fn(o$par), convergence = 0L), check = FALSE)
}

osa_refit <- function(x) {
  x <- opal_build(x)
  o <- opal_rtmb(x)
  opal_attach_fit(x, list(par = o$par, objective = o$fn(o$par),
    convergence = 0L), check = FALSE)
}

osa_messages <- function(x, seed = 3) {
  messages <- character()
  value <- withCallingHandlers(opal_osa(x, seed = seed), message = function(m) {
    messages <<- c(messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = value, messages = messages)
}

test_that("fractional multinomial PIT rounding is reported once per OSA call", {
  x <- osa_fixture(1L, fractional = TRUE)
  rounded <- osa_fixture(1L)
  baseline <- opal_derived(opal_osa(rounded, seed = 3), "osa")
  for (i in 1:2) {
    result <- osa_messages(x)
    expect_length(result$messages, 1L)
    expect_match(paste(result$messages, collapse = ""),
      "Fractional multinomial counts.*rounded.*fixed-effect.*PIT")
    residuals <- opal_derived(result$value, "osa")$residuals
    expect_identical(residuals$residual, baseline$residuals$residual)
    expect_identical(x$data$lf_obs_flat, rep((1:15) + 0.25, 4))
    expect_identical(x$data$wf_obs_flat, rep((1:15) + 0.25, 4))
  }
  for (type in c("lf", "wf")) {
    d <- rounded$data
    d[[paste0(type, "_obs_flat")]] <- x$data[[paste0(type, "_obs_flat")]]
    d[[paste0(type, "_n_fi")]] <- x$data[[paste0(type, "_n_fi")]]
    expect_length(osa_messages(osa_refit(opal_update(rounded, data = d)))$messages, 1L)
  }
})

test_that("OSA rounding notices exclude integer, other-family and inactive counts", {
  for (family in 1:3) {
    x <- osa_fixture(family, fractional = family != 1L)
    expect_length(osa_messages(x)$messages, 0L)
  }
  x <- osa_fixture(1L)
  for (exclusion in c("lambda", "removed", "zero size", "disabled")) {
    d <- x$data
    for (type in c("lf", "wf")) {
      d[[paste0(type, "_obs_flat")]][1:30] <- (1:15) + 0.25
      if (exclusion == "zero size") d[[paste0(type, "_n_fi")]][[1]][] <- 0
      if (exclusion == "disabled") d[[paste0(type, "_switch")]] <- 0L
    }
    if (exclusion == "lambda") d$lambdas <- list(lf = c(0, 1), wf = c(0, 1))
    if (exclusion == "removed") d$removal_switch_f[1] <- 1L
    result <- osa_messages(osa_refit(opal_update(x, data = d)))
    expect_length(result$messages, 0L)
  }
})

test_that("latent OSA announces multinomial rounding once, in its own words", {
  x <- osa_fixture(1L, fractional = TRUE)
  map <- x$map
  map$rdev_y <- NULL
  x <- osa_refit(opal_update(x, map = map, random = "rdev_y"))
  observations <- character()
  local_mocked_bindings(oneStepPredict = function(obj, observation.name, subset, ...) {
    observations <<- c(observations, observation.name)
    list(residual = rep(0, length(subset)))
  }, .package = "RTMB")
  result <- osa_messages(x)
  expect_length(result$messages, 1L)
  expect_match(result$messages, "Fractional multinomial counts are rounded")
  expect_no_match(result$messages, "fixed-effect")
  expect_setequal(observations, c("cpue_log_obs", "lf_obs_flat", "wf_obs_flat"))
  residuals <- opal_derived(result$value, "osa")$residuals
  expect_true(all(residuals$source == "RTMB marginal OSA"))
  expect_identical(residuals$observed[residuals$type == "lf"], x$data$lf_obs_flat)
  expect_identical(residuals$observed[residuals$type == "wf"], x$data$wf_obs_flat)
})

test_that("OSA covers both composition streams and all families with exclusions", {
  for (family in 1:3) {
    x <- osa_fixture(family)
    set.seed(100); rng <- .Random.seed
    x <- opal_osa(x, seed = 3)
    expect_identical(.Random.seed, rng)
    result <- opal_derived(x, "osa")
    expect_setequal(result$summary$dataset, c("CPUE 1", "LF 1", "LF 2", "WF 1", "WF 2"))
    expect_equal(result$summary$n, c(2L, 28L, 28L, 28L, 28L))
    expect_true(all(result$summary$failures == 0))
    expect_identical(opal_derived(opal_osa(x, seed=3), "osa"), result)
    expect_s3_class(plot_osa_sdnr(x), "ggplot")
    expect_equal(plot_osa_sdnr(x)$layers[[1]]$data$xintercept, 1)
    expect_s3_class(plot_composition(x, "wf"), "ggplot")
    expect_s3_class(plot_osa_residuals(x, type="qq"), "ggplot")
    d <- x$data; d$removal_switch_f[2] <- 1L
    x <- opal_build(opal_update(x, data=d)); o <- opal_rtmb(x)
    x <- opal_attach_fit(x,list(par=o$par,objective=o$fn(o$par),convergence=0L),check=FALSE)
    result <- opal_derived(opal_osa(x), "osa")
    expect_equal(result$summary$n[result$summary$dataset %in% c("LF 2", "WF 2")], c(0L,0L))
  }
})

test_that("OSA marks zero-lambda composition rows as excluded", {
  x <- osa_fixture(1L)
  x <- opal_update(x, lambdas = list(lf = c(0, 1)))
  x <- opal_build(x)
  object <- opal_rtmb(x)
  x <- opal_attach_fit(x, list(par = object$par,
    objective = object$fn(object$par), convergence = 0L), check = FALSE)
  result <- opal_derived(opal_osa(x), "osa")$residuals
  excluded <- result$type == "lf" & result$fishery == 1L
  expect_true(all(!result$include[excluded]))
  expect_true(all(result$reason[excluded] == "lambda = 0"))
})

test_that("OSA excludes CPUE rows with a zero lambda on fixed and latent paths", {
  for (random in c(FALSE, TRUE)) {
    x <- small_opal_object(random)
    d <- x$data
    d$n_index <- 2L
    d$cpue_data$index <- c(1L, 2L)
    d$lambdas <- list(cpue = c(0, 1))
    x <- opal_build(opal_update(x, data = d))
    o <- opal_rtmb(x)
    x <- opal_attach_fit(x, list(par = o$par, objective = o$fn(o$par),
      convergence = 0L), check = FALSE)
    cpue <- subset(opal_derived(opal_osa(x), "osa")$residuals, type == "cpue")
    expect_identical(cpue$include, c(FALSE, TRUE), label = paste("random", random))
    expect_identical(cpue$reason[1], "lambda = 0")
    expect_true(is.na(cpue$residual[1]))
    expect_true(is.finite(cpue$residual[2]))
  }
})

test_that("OSA lambda warnings depend on whether residuals are tempered", {
  x <- osa_fixture(1L)
  refit <- function(x, lambdas) {
    x <- opal_build(opal_update(x, lambdas = lambdas))
    o <- opal_rtmb(x)
    opal_attach_fit(x, list(par = o$par, objective = o$fn(o$par),
      convergence = 0L), check = FALSE)
  }
  expect_warning(opal_osa(refit(x, list(lf = 0.5))), "untempered observation model")
  expect_no_warning(opal_osa(refit(x, list(prior = 2, lf = c(0, 1)))))
  latent <- refit(small_opal_object(TRUE), list(rec = 0.5))
  expect_warning(opal_osa(latent), "not from a proper predictive")
})

test_that("SDNR intervals, cache integrity, and CPUE residuals are explicit", {
  x <- opal_osa(opal_fit(small_opal_object()))
  result <- opal_derived(x, "osa")
  r <- opal_report(x)
  expect_equal(result$residuals$residual, (log(x$data$cpue_data$value)-log(r$cpue_pred))/r$cpue_sigma)
  z <- c(-1, 0, 1)
  s <- opal:::.opal_sdnr(z, .95)
  expect_equal(s$sdnr, 1)
  expect_equal(s$lower, sqrt(2/qchisq(.975,2)))
  expect_equal(s$upper, sqrt(2/qchisq(.025,2)))
  x$derived$osa$result$summary$sdnr <- 1
  expect_error(opal_derived(x,"osa"), "modified")
})

test_that("Dirichlet-multinomial OSA agrees with conditional beta-binomial probabilities", {
  observation <- c(2L,3L,5L)
  model <- function(p) {
    observed <- RTMB::OBS(observation)
    opal:::.opal_ddirmult(observed,10,exp(p$log_alpha),log=TRUE) * -1
  }
  o <- RTMB::MakeADFun(model,list(log_alpha=log(c(2,3,5))),silent=TRUE)
  expect_equal(o$fn(o$par),-RTMBdist::ddirmult(observation,10,c(2,3,5),log=TRUE))
  res <- RTMB::oneStepPredict(o,observation.name="observation",method="oneStepGeneric",
    discrete=TRUE,range=c(0,Inf),subset=1:2,seed=44,trace=FALSE)$residual
  p <- pnorm(res[1:2])
  cdf <- function(q,n,a,b) if(q<0) 0 else sum(choose(n,0:q)*beta((0:q)+a,n-(0:q)+b)/beta(a,b))
  expect_true(p[1] >= cdf(1,10,2,8) - 1e-6 && p[1] <= cdf(2,10,2,8) + 1e-6)
  expect_true(p[2] >= cdf(2,8,3,5) - 1e-6 && p[2] <= cdf(3,8,3,5) + 1e-6)
})

test_that("marginal OSA returns residuals for every composition family", {
  for (family in 1:3) {
    x <- osa_fixture(family)
    map <- x$map; map$rdev_y <- NULL
    x <- opal_fit(opal_update(x,map=map,random="rdev_y"),check=FALSE)
    x <- opal_osa(x)
    result <- opal_derived(x,"osa")
    expect_true(all(result$summary$failures==0))
    expect_equal(result$summary$n,c(2L,28L,28L,28L,28L))
    expect_true(all(result$summary$source=="RTMB marginal OSA"))
  }
})

test_that("OSA honours the model's omitted likelihood defaults", {
  inputs <- opal_example_inputs()
  inputs$data$cpue_switch <- NULL
  x <- opal_fit(opal_obj(inputs$data,inputs$parameters,inputs$map),check=FALSE)
  expect_false(any(opal_derived(opal_osa(x),"osa")$summary$family=="lognormal"))
  inputs$data$n_lf <- NULL
  inputs$data$n_wf <- NULL
  x <- opal_build(opal_obj(inputs$data,inputs$parameters,inputs$map))
  o <- opal_rtmb(x)
  x <- opal_attach_fit(x,list(par=o$par,objective=o$fn(o$par),convergence=0L),check=FALSE)
  expect_error(opal_osa(x),"No active observation")
})

test_that("an included OSA row has a finite residual, and any other a reason (#349)", {
  check <- function(result, label) {
    r <- result$residuals
    expect_identical(r$include, is.finite(r$residual), label = label)
    expect_identical(r$include, r$reason == "", label = label)
    expect_true(all(is.na(r$residual[!r$include])), label = label)
    # The table and the summary count the same rows.
    count <- function(x) as.integer(tapply(x, factor(r$dataset, result$summary$dataset), sum))
    expect_equal(result$summary$excluded, count(!r$include), label = label)
    expect_equal(result$summary$n, count(r$include), label = label)
    r
  }
  for (family in c(1L, 3L)) {
    x <- osa_fixture(family)
    d <- x$data
    for (type in c("lf", "wf")) {
      # The counts of the first sample end at bin 10; the bins above have none left.
      counts <- c(rep(12, 10), rep(0, 5))
      d[[paste0(type, "_obs_flat")]][1:15] <- counts
      d[[paste0(type, "_obs_ints")]][1:15] <- counts
    }
    for (random in c(FALSE, TRUE)) {
      # The latent path is checked on the table's layout, not on RTMB's values.
      if (random) {
        map <- x$map
        map$rdev_y <- NULL
        y <- osa_refit(opal_update(x, data = d, map = map, random = "rdev_y"))
        local_mocked_bindings(oneStepPredict = function(obj, observation.name, subset, ...) {
          list(residual = rep(0, length(subset)))
        }, .package = "RTMB")
      } else {
        y <- osa_refit(opal_update(x, data = d))
      }
      label <- paste("family", family, "random", random)
      r <- check(opal_derived(opal_osa(y), "osa"), label)
      for (type in c("lf", "wf")) {
        z <- r[r$type == type, ]
        expect_equal(sum(z$reason == "constrained final bin"), 4L, label = label)
        expect_equal(sum(z$reason == "exhausted counts"), 4L, label = label)
        expect_false(any(z$include[z$reason != ""]), label = label)
      }
    }
  }
})

test_that("a numerical failure is not an included OSA row (#349)", {
  x <- osa_fixture(1L)
  local_mocked_bindings(.opal_composition_pit = function(observed, ...) {
    z <- rep(0.5, length(observed))
    z[2] <- Inf
    z
  }, .package = "opal")
  fail_first <- function(obj, observation.name, subset, ...) {
    list(residual = c(Inf, rep(0, length(subset) - 1L)))
  }
  map <- x$map
  map$rdev_y <- NULL
  latent <- osa_refit(opal_update(x, map = map, random = "rdev_y"))
  local_mocked_bindings(oneStepPredict = fail_first, .package = "RTMB")
  # One failure per composition row (fixed effects), or per stream, CPUE included.
  for (case in list(list(x, c(0L, 4L, 4L)), list(latent, c(1L, 1L, 1L)))) {
    expect_warning(result <- opal_derived(opal_osa(case[[1]]), "osa"), "non-finite")
    r <- result$residuals
    failed <- r$reason == "non-finite residual"
    expect_equal(as.integer(table(factor(r$type[failed], c("cpue", "lf", "wf")))), case[[2]])
    expect_identical(r$include, is.finite(r$residual))
    expect_false(any(r$include[failed]))
    expect_true(all(is.na(r$residual[failed])))
    expect_equal(sum(result$summary$failures), sum(failed))
  }
})

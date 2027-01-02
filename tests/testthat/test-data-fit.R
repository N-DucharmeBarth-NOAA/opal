# The tables of observed and expected values (#311): against calculations by hand, the terms of
# the objective, and the report of 0.2.0's engine.

# The calculation by hand leaves out the fish beyond the grid, 3e-7 of those of age 3, which opal
# counts into it: hence the tolerances of 1e-7 and 2e-7 for expected proportions.
counts <- c(2, 30, 20, 40, 7, 1)

test_that("get_composition_fit() gives the expected proportions worked out by hand", {
  x <- s301_object(fit_config(fit_samples(c(2002, 2004), cbind(counts, rev(counts))),
                              distribution = "multinomial"))
  fit <- get_composition_fit(x)
  expect_identical(names(fit), c(
    "year", "step", "t", "partition", "sex", "area", "morph", "type", "fleet", "sample",
    "bin_lower", "bin_upper", "units", "observed", "expected", "sd", "n", "theta", "distribution",
    "lambda", "flat"))
  expect_false(any(fit$flat))
  expect_identical(nrow(fit), 12L)
  for (k in 1:2) {
    s <- fit_sample(fit, k)
    p <- fit_expected(c(2, 4)[k])
    expect_within(s$expected, p, 2e-7)
    expect_within(s$observed, list(counts, rev(counts))[[k]] / 100, 2e-7)
    expect_equal(s$sd, sqrt(p * (1 - p) / 100), tolerance = 1e-6)
    expect_identical(unique(s$year), c(2002L, 2004L)[k])
    expect_identical(unique(s$step), c(2L, 4L)[k])
    expect_equal(unique(s$t), c(2002, 2004)[k])
  }
  expect_identical(fit$bin_lower, rep(seq(0, 100, by = 20), 2))
  expect_identical(fit$bin_upper, rep(seq(20, 120, by = 20), 2))
  expect_identical(unique(fit[c("partition", "sex", "area", "morph", "type", "fleet", "units",
                                "distribution")]),
                   data.frame(partition = "all", sex = NA_character_, area = NA_character_,
                              morph = NA_character_, type = "length", fleet = "a", units = "cm",
                              distribution = "multinomial"))
  expect_true(all(is.na(fit$theta)) && all(fit$n == 100) && all(fit$lambda == 1))
  # One sample.
  one <- get_composition_fit(s301_object(fit_config(fit_samples(2003, counts),
                                                    distribution = "multinomial")))
  expect_within(one$expected, fit_expected(3), 2e-7)
})

test_that("the sample size and the SD are those of the likelihood", {
  p <- fit_expected(2)
  # 100 fish, at most 60, divided by 1.5: 40.
  sized <- function(...) get_composition_fit(s301_object(fit_config(
    fit_samples(2002, counts), n_cap = 60, var_adjust = 1.5, ...)))
  dm <- sized(distribution = "dirichlet_multinomial", theta = 9)
  expect_equal(unique(dm$n), 40)
  expect_equal(unique(dm$theta), 9)
  # The variance of a beta-binomial share: p (1 - p) / n times (n + theta) / (1 + theta).
  expect_equal(dm$sd, sqrt(p * (1 - p) / 40 * 49 / 10), tolerance = 1e-6)
  # Beta with concentration n x theta.
  d <- sized(distribution = "dirichlet", theta = 0.5, add_to_comp = 1e-4)
  expect_equal(d$sd, sqrt(d$expected * (1 - d$expected) / 21), tolerance = 1e-12)
  expect_within(d$expected, (p + 1e-4) / (1 + 6e-4), 1e-7)
  expect_within(d$observed, (counts / 100 + 1e-4) / (1 + 6e-4), 1e-12)
  # The Dirichlet-multinomial has the constant on the expected side only.
  dm <- sized(distribution = "dirichlet_multinomial", add_to_comp = 1e-3)
  expect_within(dm$expected, (p + 1e-3) / (1 + 6e-3), 1e-7)
  expect_within(dm$observed, counts / 100, 1e-12)
})

test_that("the SD of a proportion is that of simulated samples", {
  skip_on_cran()
  withr::local_seed(1)
  p <- c(0.5, 0.3, 0.2)
  share <- function(a, m = 40000) {
    g <- matrix(stats::rgamma(3 * m, a), 3)
    t(g) / colSums(g)
  }
  spread <- function(x) apply(x, 2, stats::sd)
  q <- share(4 * p)
  drawn <- t(apply(q, 1, function(s) stats::rmultinom(1, 12, s))) / 12
  sd_of <- function(distribution, theta) .opal_proportion_sd(p, 12, theta, rep(distribution, 3))
  expect_equal(spread(drawn), sd_of("dirichlet_multinomial", 4), tolerance = 0.02)
  expect_equal(spread(share(12 * 0.7 * p)), sd_of("dirichlet", 0.7), tolerance = 0.02)
  expect_equal(spread(t(stats::rmultinom(40000, 12, p)) / 12), sd_of("multinomial", NA),
               tolerance = 0.02)
})

test_that("pooled and dropped tails: what is compared, and how far the end bins reach", {
  p <- fit_expected(2)
  tails <- function(tails) get_composition_fit(s301_object(fit_config(
    fit_samples(2002, counts), distribution = "multinomial", min_size = 20, max_size = 60,
    tails = tails)))
  pooled <- tails("accumulate")
  expect_identical(pooled$bin_lower, c(0, 40, 60))
  expect_identical(pooled$bin_upper, c(40, 60, 120))
  expect_within(pooled$observed, c(32, 20, 48) / 100, 1e-7)
  expect_within(pooled$expected, c(p[1] + p[2], p[3], sum(p[4:6])), 1e-7)
  kept <- tails("truncate")
  expect_identical(kept$bin_lower, c(20, 40, 60))
  expect_identical(kept$bin_upper, c(40, 60, 80))
  expect_within(kept$observed, c(30, 20, 40) / 90, 1e-7)
  expect_within(kept$expected, p[2:4] / sum(p[2:4]), 1e-7)
  expect_equal(unique(kept$n), 90)
})

test_that("bins in another unit, and bins of several sizes, are shown in the model's unit", {
  narrow <- fit_samples(2002, counts, bin_units = "cm")
  wide <- fit_samples(2004, c(32, 60, 8), edges = c(0, 400, 800, 1200), bin_units = "mm")
  x <- s301_object(fit_config(rbind(narrow, wide), distribution = "multinomial", min_size = 40))
  fit <- get_composition_fit(x)
  expect_identical(unique(fit$units), "cm")
  s <- fit_sample(fit, 2)
  expect_equal(s$bin_lower, c(0, 80))
  expect_equal(s$bin_upper, c(80, 120))
  s <- fit_sample(fit, 1)
  expect_equal(c(s$bin_lower[1], s$bin_upper), c(0, 60, 80, 100, 120))
})

test_that("weight bins in another unit, with pooled tails", {
  samples <- fit_samples(2002, counts, edges = c(0, 2, 4, 6, 8, 10, 12))
  samples$type <- "weight"
  in_kg <- get_composition_fit(s301_object(fit_config(samples)))
  expect_identical(unique(in_kg$units), "kg")
  pound <- 0.45359237
  samples$bin_units <- "lb"
  cfg <- fit_config(samples)
  k <- cfg$likelihood$component == "weight_composition"
  # In the model's unit, at edges of the sample.
  cfg$likelihood$min_size[k] <- 2 * pound
  cfg$likelihood$max_size[k] <- 6 * pound
  cfg$likelihood$tails[k] <- "accumulate"
  fit <- get_composition_fit(s301_object(cfg))
  expect_equal(c(fit$bin_lower[1], fit$bin_upper), c(0, 4, 6, 8, 12)[c(1, 2:3, 5)] * pound,
               tolerance = 1e-9)
})

test_that("get_index_fit() gives the index worked out by hand", {
  cfg <- s301_config(value = c(1.3, 0.9, 1), sd = c(0.1, 0.2, 0.4), index_years = c(1, 3, 5),
                     estimate = character())
  cfg <- s301_quiet(parameter_values(cfg, "catchability", init = 1.5))
  cfg <- s301_quiet(parameter_values(cfg, "index_extra_sd", init = 0.3))
  fit <- get_index_fit(s301_object(cfg))
  expect_identical(names(fit), c(
    "year", "step", "t", "partition", "sex", "area", "morph", "index", "fleet", "row", "observed",
    "expected", "sd_log", "sd_log_total", "lambda"))
  V <- s301_walk(cap = TRUE)$V[c(1, 3, 5)]
  expect_equal(fit$expected, 1.5 * exp(s301_log_pred(V)), tolerance = 1e-9)
  expect_equal(fit$observed, c(1.3, 0.9, 1))
  expect_identical(fit$year, c(2001L, 2003L, 2005L))
  expect_identical(fit$step, c(1L, 3L, 5L))
  expect_equal(fit$t, c(2001, 2003, 2005))
  expect_identical(fit$row, 1:3)
  expect_equal(fit$sd_log, c(0.1, 0.2, 0.4))
  expect_equal(fit$sd_log_total, sqrt(c(0.1, 0.2, 0.4)^2 + 0.09))
  expect_identical(unique(fit[c("partition", "index", "fleet")]),
                   data.frame(partition = "all", index = "cpue", fleet = "srv"))
  # One observation.
  one <- get_index_fit(s301_object(s301_config(value = 1.1, sd = 0.2, index_years = 4)))
  expect_identical(nrow(one), 1L)
  expect_identical(one$year, 2004L)
})

test_that("the tables give the terms of the objective back", {
  for (distribution in c("multinomial", "dirichlet_multinomial", "dirichlet")) {
    x <- s301_object(fit_config(fit_samples(c(2001, 2002, 2005), cbind(counts, rev(counts), 5)),
                                distribution = distribution, add_to_comp = 1e-4, lambda = 0.7))
    terms <- opal_report(x)$objective_terms
    i <- get_index_fit(x)
    expect_equal(-sum(i$lambda * dnorm(log(i$observed), log(i$expected), i$sd_log_total, log = TRUE)),
                 terms[["index"]], tolerance = 1e-10)
    each <- vapply(split(get_composition_fit(x), ~sample), function(s) {
      n <- s$n[1]
      count <- n * s$observed
      a <- s$expected * s$theta * if (distribution == "dirichlet") n else 1
      s$lambda[1] * switch(distribution,
        multinomial = lgamma(n + 1) + sum(count * log(s$expected) - lgamma(count + 1)),
        dirichlet_multinomial = lgamma(n + 1) - sum(lgamma(count + 1)) + lgamma(sum(a)) -
          lgamma(n + sum(a)) + sum(lgamma(count + a) - lgamma(a)),
        dirichlet = lgamma(sum(a)) + sum((a - 1) * log(s$observed) - lgamma(a)))
    }, 1)
    expect_equal(-sum(each), terms[["length_composition"]], tolerance = 1e-10, info = distribution)
  }
})

test_that("a weight is in the SD where it is a distribution of the data (ENGINE-SPEC section 6)", {
  p <- fit_expected(2)
  sd_of <- function(lambda, distribution = "multinomial", ...) get_composition_fit(s301_object(
    fit_config(fit_samples(2002, counts), distribution = distribution, lambda = lambda, ...)))$sd
  expect_equal(sd_of(0.25), sqrt(p * (1 - p) / 25), tolerance = 1e-6)
  # Data that are not fitted keep the SD of their own size.
  expect_equal(sd_of(0), sqrt(p * (1 - p) / 100), tolerance = 1e-6)
  for (distribution in c("dirichlet_multinomial", "dirichlet")) {
    expect_true(all(is.na(sd_of(0.25, distribution, add_to_comp = 1e-4))))
    expect_equal(sd_of(0, distribution, add_to_comp = 1e-4),
                 sd_of(1, distribution, add_to_comp = 1e-4))
  }
  index <- function(lambda) get_index_fit(s301_object(
    s301_quiet(weights(s301_config(), "index", lambda = lambda))))
  sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)
  expect_equal(index(0.25)$sd_log_total, 2 * sd)
  expect_equal(index(0.25)$sd_log, sd)
  expect_equal(index(0)$sd_log_total, sd)
  # As simulate() draws the data.
  skip_on_cran()
  x <- s301_object(fit_config(fit_samples(2002, counts), distribution = "multinomial", lambda = 0.25))
  object <- s301_quiet(opal_rtmb(x))
  withr::local_seed(3)
  drawn <- replicate(4000, {
    y <- object$simulate()$comp_obs
    y / sum(y)
  })
  expect_equal(apply(drawn, 1, stats::sd)[2:4], get_composition_fit(x)$sd[2:4], tolerance = 0.05)
})

test_that("the values are those at the fit", {
  # theta of the fit and not of the start.
  dm <- s301_attach(fit_config(fit_samples(2002:2003, counts), theta = 9,
                               distribution = "dirichlet_multinomial") |>
                      s301_free("length_comp_theta"), shift = 0.3)
  expect_equal(unique(get_composition_fit(dm)$theta), 9 * exp(0.3), tolerance = 1e-9)
  x <- s301_object(s301_config())
  fit <- s301_fit(x)
  a <- get_index_fit(x)
  b <- get_index_fit(fit)
  expect_equal(b$expected / a$expected, rep(exp(s301_par(fit, "log_cpue_q")), 5), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(a$expected, b$expected)))
})

test_that("data with a weight of 0 are in the tables, data out of use are not", {
  samples <- fit_samples(2002:2003, counts)
  x <- s301_object(fit_config(samples, distribution = "multinomial", lambda = 0))
  fit <- get_composition_fit(x)
  expect_identical(unique(fit$lambda), 0)
  expect_within(fit_sample(fit, 2)$expected, fit_expected(3), 2e-7)
  none <- s301_object(fit_config(samples, use = FALSE))
  expect_identical(nrow(get_composition_fit(none)), 0L)
  expect_identical(names(get_composition_fit(none)), names(fit))
  cfg <- s301_quiet(weights(s301_config(estimate = "B0"), "index", lambda = 0))
  expect_identical(get_index_fit(s301_object(cfg))$lambda, rep(0, 5))
  cfg$likelihood$use[cfg$likelihood$component == "index"] <- FALSE
  no_index <- get_index_fit(s301_object(cfg))
  expect_identical(dim(no_index), c(0L, 15L))
  # No compositions in the data at all.
  expect_identical(vapply(get_composition_fit(s301_object(s301_config())), class, ""),
                   vapply(fit, class, ""))
})

test_that("the time of an observation follows the calendar of the model", {
  # Model years from October: March 2001 is in the sixth month of the model year 2001.
  cfg <- engine_albacore(month = 3L)
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  for (fit in list(get_composition_fit(x), get_index_fit(x))) {
    k <- match(fit$step, cfg$calendar$step)
    expect_identical(fit$year, cfg$calendar$year[k])
    expect_true(all(fit$t >= cfg$calendar$t_start[k] &
                      fit$t < cfg$calendar$t_start[k] + cfg$calendar$dt[k]))
  }
  # The time is that at which the engine compares it: the event of each index row.
  e <- x$engine_inputs
  event <- match(e$index_records$event, e$events$event)
  i <- get_index_fit(x)
  expect_identical(i$step, e$events$step[event])
  expect_equal(i$t, cfg$calendar$t_start[i$step] + e$events$fraction[event] * cfg$calendar$dt[i$step],
               tolerance = 1e-9)
  # An observation within a step (stage 6), in a quarterly calendar.
  cfg$timing <- data.frame(process = "index", target = "cpue", step = 6L, year = 2002L, month = 5L,
                           season = NA_integer_, fraction = 0.5)
  steps <- data.frame(step = 1:8, year = rep(2001:2002, each = 4),
                      t_start = 2001 + 0:7 / 4, dt = 0.25)
  expect_equal(.opal_observed_when(cfg, list(steps = steps), "index", "cpue", cfg$timing),
               list(year = 2002L, step = 6L, t = 2002.375))
})

test_that("samples by sex are told apart by the partition columns", {
  p <- data.frame(partition = 1:4, name = c("female_n", "female_s", "male_n", "male_s"),
                  sex = rep(c("female", "male"), each = 2), area = rep(c("n", "s"), 2),
                  morph = NA_character_)
  of <- function(...) as.data.frame(.opal_covered_partitions(
    seq_along(list(...)), list(partitions = p, partition_sets = list(...))))
  expect_identical(of(1:4, 1:2, c(1L, 3L), 4L), data.frame(
    partition = c("all", "female", "n", "male_s"), sex = c(NA, "female", NA, "male"),
    area = c(NA, NA, "n", "s"), morph = NA_character_))

  # A model with two sexes, which opal_setup() does not take before stage 11a: its engine tables.
  parts_register()
  data <- engine_data()
  d <- data$compositions
  d$sex <- ifelse(d$year %% 2 == 0, "female", "male")
  d$sex[d$fleet == "b"] <- NA
  data$compositions <- d
  cfg <- parts_config(data = engine_quiet(opal_data(data)))
  e <- parts_inputs(cfg, parts_values())
  e$not_run <- character()
  x <- list(config = cfg, engine_inputs = e[setdiff(names(e), c("parameters", "map", "random"))],
            parameters = e$parameters, map = e$map, random = e$random)
  fit <- .opal_composition_fit(x)
  a <- fit[fit$fleet == "a", ]
  expect_identical(a$partition, ifelse(a$year %% 2 == 0, "female", "male"))
  expect_identical(a$sex, a$partition)
  expect_true(all(is.na(fit$morph)))
  expect_identical(unique(fit$partition[fit$fleet == "b"]), "all")
  expect_equal(as.vector(tapply(fit$expected, fit$sample, sum)), rep(1, 10))
  # Females grow larger in this model: the sexes are not expected to be alike.
  mid <- (a$bin_lower + a$bin_upper) / 2
  mean_length <- tapply(a$expected * mid, a$sex, sum) / c(2, 3)
  expect_gt(abs(diff(mean_length)), 3)
})

test_that("the tables equal the report of 0.2.0's engine", {
  skip_on_cran()
  cfg <- setup_legacy_config("opakapaka")
  new <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  old <- engine_quiet(opal_obj(opal_setup(cfg)))
  # Away from the start too.
  shift <- function(p) { p$log_B0[] <- p$log_B0 + 0.2; p$par_sel[] <- p$par_sel + 0.05; p }
  moved <- engine_quiet(opal_update(old, parameters = shift(old$parameters)))
  new_moved <- new
  new_moved$parameters <- shift(new$parameters)
  at <- list(list(new, old), list(new_moved, moved))
  for (j in 1:2) {
    report <- engine_quiet(opal_report(at[[j]][[2]]))
    d <- .opal_data_of(old)$cpue_data
    i <- engine_quiet(.opal_index_fit(at[[j]][[1]]))
    k <- match(paste(d$index, d$ts), paste(match(i$index, .opal_plot_meta(old)$index_names), i$step))
    expect_identical(anyNA(k), FALSE)
    expect_equal(i$expected[k], report$cpue_pred, tolerance = 1e-10)
    expect_equal(i$sd_log_total[k], report$cpue_sigma, tolerance = 1e-12)
    expect_equal(i$observed[k], d$value, tolerance = 1e-12)
    b <- engine_quiet(.opal_composition_fit(at[[j]][[1]]))
    a <- engine_quiet(.opal_plot_samples_old(at[[j]][[2]], "lf"))
    a <- a[order(a$step, a$fishery, a$bin_lower), ]
    expect_identical(b$step, a$step)
    for (column in list(c("expected", "predicted"), c("observed", "observed"), c("n", "n"),
                        c("bin_lower", "bin_lower"), c("bin_upper", "bin_upper"))) {
      expect_equal(b[[column[1]]], a[[column[2]]], tolerance = 1e-10, info = column[1])
    }
  }
})

test_that("samples that the legacy preset compares with equal proportions are marked", {
  m <- flat_models()
  fit <- get_composition_fit(m$new)
  expect_identical(unique(fit$year[fit$flat]), 2003L)
  expect_identical(unique(fit$fleet[fit$flat]), "a")
  flat <- fit$expected[fit$flat]
  expect_equal(flat, rep(1 / length(flat), length(flat)), tolerance = 1e-9)
  expect_gt(min(tapply(fit$expected[!fit$flat], fit$sample[!fit$flat], function(p) diff(range(p)))), 0.05)
})

test_that("only objects of the new engine are taken", {
  old <- s301_object(s301_config(), engine = "0.2.0")
  for (f in list(get_index_fit, get_composition_fit, get_mean_size_fit)) {
    for (x in list(1, NULL, s301_config(), list(s301_object(s301_config())))) {
      expect_error(f(x), "event_walk", class = "opal_new_engine_only")
    }
    expect_error(f(old), "opal_report(x)", fixed = TRUE, class = "opal_new_engine_only")
  }
})

test_that("the expected index with an uncentred catchability and hyperstability", {
  cfg <- s301_config()
  cfg <- s301_quiet(setting(cfg, "catchability_unit", "uncentred"))
  cfg <- s301_quiet(parameter_values(cfg, "catchability", init = 0.004))
  cfg <- s301_quiet(parameter_values(cfg, "index_hyperstability", init = 0.7))
  x <- s301_object(cfg)
  # Relative to the unfished stock of 280 fish (ENGINE-SPEC R37).
  V <- s301_walk(cap = TRUE)$V
  fit <- get_index_fit(x)
  expect_equal(fit$expected, 0.004 * 280 * (V / 280)^0.7, tolerance = 1e-7)
  expect_equal(-sum(dnorm(log(fit$observed), log(fit$expected), fit$sd_log_total, log = TRUE)),
               opal_report(x)$objective_terms[["index"]], tolerance = 1e-10)
})

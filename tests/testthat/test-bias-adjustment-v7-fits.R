# opal_bias_adjust(), methot_taylor_ramp() and opal_tune_sigma_r() on the new engine (#361, #373):
# R/bias-adjustment.R, R/bias-adjustment-v7.R and R/tune-sigma-r.R.

# A model with an estimated B0 and deviations that the index and compositions inform.
bias_config <- function(edit = identity, ...) deviation_config(edit, ...)
bias_fit <- function(edit = identity, ...) s301_fit(bias_config(edit, ...))
# b by the formula from a Hessian of our own: finite differences of the gradient.
bias_by_hand <- function(fit, variance, first = seq_along(fit$fit$parameters$rdev_est)) {
  obj <- opal_rtmb(fit, fresh = TRUE)
  par <- fit$fit$opt$par
  H <- vapply(seq_along(par), function(i) {
    step <- replace(0 * par, i, 1e-4)
    as.vector(obj$gr(par + step) - obj$gr(par - step)) / 2e-4
  }, 0 * par)
  se2 <- diag(solve((H + t(H)) / 2))[names(par) == "rdev_est"]
  pmin(pmax(variance - se2[first] / exp(fit$fit$parameters$log_sigma_r)^2, 0), variance)
}

test_that("both engines give the same adjusted fit, and the configuration rebuilds it (#373)", {
  skip_on_cran()
  cfg <- bias_config(preset = "legacy")
  fit <- lapply(c(old = "0.2.0", new = "event_walk"), function(engine) {
    s301_fit(s301_object(cfg, engine = engine))
  })
  adjusted <- lapply(fit, function(x) s301_quiet(opal_bias_adjust(x, max_refits = 5)))
  expect_equal(adjusted$new$fit$opt$par[["log_B0"]], adjusted$old$fit$opt$par[["log_B0"]],
               tolerance = 1e-8)
  used <- adjusted$new$fit$diagnostics$bias_adjustment
  expect_equal(used$recruitment$bias_adjustment, adjusted$old$data$bias_adj_y, tolerance = 1e-6)
  expect_equal(used$recruitment$previous, rep(1, 20))
  expect_identical(used$n_refits, adjusted$old$fit$diagnostics$bias_adjustment$n_refits)
  # The object is the one that opal_setup() makes of its configuration.
  x <- adjusted$new
  again <- s301_object(x$config)
  expect_identical(again$engine_inputs, x$engine_inputs)
  expect_identical(again$identity$target, x$identity$target)
  expect_equal(x$config$parameters$init[deviation_rows(x$config, "recruitment_bias_adjustment")],
               used$recruitment$bias_adjustment)
  expect_equal(as.numeric(opal_rtmb(again)$fn(x$fit$opt$par)), x$fit$opt$objective,
               tolerance = 1e-10)
  # The fit given is not changed.
  expect_equal(fit$new$engine_inputs$settlement$bias_adjustment, rep(1, 20))
})

test_that("shared deviations: 1 - SE^2/sigma_r^2, and 1/m - SE^2/sigma_r^2 when all count", {
  skip_on_cran()
  first <- c(1:17, 18, 18, 18)
  for (preset in c("default", "legacy")) {
    fit <- bias_fit(function(cfg) deviation_share(cfg, 18:20), preset = preset)
    said <- s301_conditions(mt <- methot_taylor_ramp(fit))
    variance <- if (preset == "legacy") rep(c(1, 1 / 3), c(17, 3)) else rep(1, 20)
    expect_equal(mt$recruitment$bias_adjustment, bias_by_hand(fit, variance, first),
                 tolerance = 1e-5)
    expect_identical(said$class, if (preset == "legacy") "opal_bias_adjust_shared_sd" else
      character(), info = preset)
    if (preset == "legacy") expect_match(said$text, "here down to 0.346", fixed = TRUE)
  }
})

test_that("a weight and deviations per year are in the adjustment", {
  skip_on_cran()
  fit <- bias_fit(weight(0.5))
  expect_equal(methot_taylor_ramp(fit)$recruitment$bias_adjustment, bias_by_hand(fit, rep(2, 20)),
               tolerance = 1e-5)
  yearly <- bias_fit(years = TRUE)
  mt <- methot_taylor_ramp(yearly)
  expect_equal(mt$recruitment$bias_adjustment, bias_by_hand(yearly, rep(1, 5)), tolerance = 1e-5)
  expect_identical(mt$recruitment$label, sprintf("recruitment_deviation[%d]", 2001:2005))
  x <- s301_quiet(opal_bias_adjust(yearly))
  expect_equal(x$engine_inputs$settlement$bias_adjustment,
               rep(mt$recruitment$bias_adjustment, each = 4))
  # Without a density there is nothing to correct for; a prior of its own is refused.
  none <- bias_fit(both_edits(weight(0), function(cfg) {
    parameter_values(cfg, "recruitment_deviation", index = 4:20, init = 0, estimate = FALSE)
  }))
  expect_identical(methot_taylor_ramp(none)$recruitment$bias_adjustment, numeric(20))
  # Without data on the last one there is no standard error; the weight is why.
  expect_error(methot_taylor_ramp(bias_fit(weight(0))), "weights(cfg, \"recruitment\", lambda = 1)",
               fixed = TRUE)
  prior <- function(cfg) priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0, par2 = 1)
  expect_error(opal_bias_adjust(bias_fit(prior)), "deviations have a prior of their own",
               class = "opal_bias_adjust_prior")
  expect_error(opal_bias_adjust(bias_fit(weight(0.5), preset = "legacy")),
               "under the legacy preset the recruitment deviations have the weight 0.5",
               class = "opal_bias_adjust_prior")
  # Each refusal prints the calls that take away its own reason.
  expect_error(opal_bias_adjust(bias_fit(weight(0.5), preset = "legacy")), fixed = TRUE,
               "again after cfg <- weights(cfg, \"recruitment\", lambda = 1).")
  ages <- function(cfg) {
    cfg <- parameter_values(initial_state(cfg, deviations = TRUE), "initial_deviation",
                            estimate = TRUE)
    priors(cfg, "initial_deviation", prior = "normal", par1 = 0, par2 = 1)
  }
  expect_error(opal_bias_adjust(bias_fit(ages)), fixed = TRUE,
               "again after cfg <- priors(cfg, \"initial_deviation\", prior = \"none\").")
})

test_that("a deviation at a bound has the SE that it has without the bound, and refits settle", {
  skip_on_cran()
  free <- bias_fit()
  z <- free$fit$parameters$rdev_est
  j <- which.max(z)
  held <- function(shared = FALSE) function(cfg) {
    if (shared) cfg <- deviation_share(cfg, 18:20)
    parameter_values(cfg, "recruitment_deviation", upper = z[j] - 0.01)
  }
  for (shared in c(FALSE, TRUE)) {
    fit <- bias_fit(held(shared))
    mt <- methot_taylor_ramp(fit)
    expect_true(mt$recruitment$at_bound[j])
    expect_gt(mt$recruitment$bias_adjustment[j], 0)
    expect_match(mt$note, "those without the bound")
    x <- s301_quiet(opal_bias_adjust(fit, max_refits = 10))
    expect_true(x$fit$diagnostics$bias_adjustment$tolerance_met)
  }
  expect_lt(abs(methot_taylor_ramp(bias_fit(held()))$recruitment$bias_adjustment[j] -
                  methot_taylor_ramp(free)$recruitment$bias_adjustment[j]), 0.05)
})

test_that("another parameter at its bound stays out of the standard errors, a deviation does not", {
  x <- s301_attach(s301_config(estimate = c("catchability", "recruitment_deviation"),
                               rec_lambda = 1))
  # By hand: the first two of three parameters are at a bound.
  H <- matrix(c(2, 1, 0, 1, 2, 1, 0, 1, 2), 3)
  point <- list(par = c(log_B0 = 1, rdev_est = 0.1, rdev_est = 0.2), held = c(TRUE, TRUE, FALSE),
                active = c(TRUE, TRUE, FALSE), object = list(he = function(par) H))
  se <- .opal_bias_se_of_deviations(x, point)
  expect_equal(as.numeric(se), c(NA, sqrt(2 / 3), sqrt(2 / 3)))
})

test_that("the ramp is in model years, and its top follows the weight", {
  skip_on_cran()
  mt <- methot_taylor_ramp(bias_fit(weight(0.25)))
  expect_gt(mt$ramp$max_bias_adj, 1)
  t <- mt$recruitment
  time <- t$year + (t$step_in_year - 1) / 4
  expect_equal(t$ramp, mt$ramp$max_bias_adj * get_bias_adj_vector(time, TRUE, mt$ramp$bias_years, 1),
               tolerance = 1e-6)
  mt <- methot_taylor_ramp(bias_fit(years = TRUE))
  expect_equal(mt$recruitment$ramp, mt$ramp$max_bias_adj *
                 get_bias_adj_vector(2001:2005, TRUE, mt$ramp$bias_years, 1), tolerance = 1e-6)
})

test_that("rows of the adjustment that are not there are added", {
  skip_on_cran()
  ages <- function(cfg) {
    cfg <- parameter_values(initial_state(cfg, deviations = TRUE), "initial_deviation",
                            estimate = TRUE)
    cfg$parameters <- cfg$parameters[!grepl("_bias_adjustment$", cfg$parameters$parameter), ]
    cfg
  }
  x <- s301_quiet(opal_bias_adjust(bias_fit(ages)))
  used <- x$fit$diagnostics$bias_adjustment
  expect_identical(nrow(used$initial), 8L)
  k <- deviation_rows(x$config, "initial_bias_adjustment")
  expect_equal(x$config$parameters$init[k], used$initial$bias_adjustment)
  expect_identical(s301_object(x$config)$engine_inputs, x$engine_inputs)
  expect_identical(unique(x$config$parameters$origin[k]), "user")
})

test_that("opal_tune_sigma_r() gives the same on both engines and writes the configuration", {
  skip_on_cran()
  cfg <- s301_free(bias_config(preset = "legacy"), "sigma_r")
  for (method in c("update", "ss3")) {
    x <- lapply(c(old = "0.2.0", new = "event_walk"), function(engine) {
      fit <- s301_fit(s301_object(cfg, engine = engine))
      tryCatch(s301_quiet(opal_tune_sigma_r(fit, method = method)),
               opal_tune_sigma_r_no_estimate = function(e) e)
    })
    expect_identical(class(x$new), class(x$old))
    a <- if (inherits(x$new, "error")) x$new$path else x$new$fit$diagnostics$sigma_r_tuning$path
    b <- if (inherits(x$old, "error")) x$old$path else x$old$fit$diagnostics$sigma_r_tuning$path
    expect_equal(a, b, tolerance = 1e-5, info = method)
    if (inherits(x$new, "error")) next
    p <- x$new$config$parameters
    expect_false(p$estimate[p$parameter == "sigma_r"])
    expect_equal(p$init[p$parameter == "sigma_r"], x$new$fit$diagnostics$sigma_r_tuning$sigma_r)
    expect_identical(s301_object(x$new$config)$engine_inputs, x$new$engine_inputs)
  }
})

test_that("a tuned fit has sigma_r fixed at the answer in its configuration", {
  skip_on_cran()
  # An index that follows known deviations with SD 0.5, over 25 years.
  set.seed(361)
  catch <- rep(5, 25)
  V <- s301_walk(rdev = stats::rnorm(25, 0, 0.5), b = rep(1, 25), catch = catch)$V
  cfg <- s301_config(catch = catch, value = V / mean(V), sd = rep(0.05, 25), rec_lambda = 1,
                     estimate = c("catchability", "recruitment_deviation", "sigma_r"))
  cfg <- engine_quiet(parameter_values(cfg, "catchability", init = 1 / mean(V), lower = 1e-6))
  fit <- s301_fit(cfg)
  for (method in c("update", "ss3")) {
    x <- s301_quiet(opal_tune_sigma_r(fit, method = method))
    found <- x$fit$diagnostics$sigma_r_tuning$sigma_r
    expect_gt(found, 0.25)
    expect_lt(found, 1)
    p <- x$config$parameters[x$config$parameters$parameter == "sigma_r", ]
    expect_false(p$estimate)
    expect_equal(p$init, found)
    expect_false("log_sigma_r" %in% names(x$fit$opt$par))
    again <- s301_object(x$config)
    expect_identical(again$engine_inputs, x$engine_inputs)
    expect_identical(again$bounds, x$bounds)
    expect_identical(again$identity$target, x$identity$target)
    # It goes into another configuration with the option for fixed values.
    to <- s301_quiet(init_from(cfg, x, fixed = "replace"))
    expect_equal(to$parameters$init[to$parameters$parameter == "sigma_r"], found)
  }
})

test_that("opal_tune_sigma_r() counts a shared deviation once, with its weight", {
  skip_on_cran()
  share <- function(cfg) deviation_share(cfg, 18:20)
  estimated <- function(fit) .opal_bias_check_fit(fit, "f")
  for (preset in c("default", "legacy")) {
    fit <- bias_fit(share, preset = preset)
    counted <- .opal_sigma_deviations(fit, .opal_bias_compute(fit, "f"), "update")
    expect_identical(nrow(counted), 18L)
    w <- c(rep(1, 17), if (preset == "legacy") 3 else 1)
    expect_equal(counted$weight, w)
    z <- fit$fit$parameters$rdev_est[1:18]
    expect_equal(.opal_sigma_update(counted),
                 sqrt(sum(w * (z - mean(z))^2) / 17 + mean(w * counted$se^2)))
    # The slope of "ss3" is that of opal's objective with sum(w b) log(sigma_r) for its own
    # count: from a tape with sigma_r free.
    sigma_r <- .opal_sigma_value(fit)
    free <- .opal_sigma_free(fit)
    own <- sum(fit$engine_inputs$deviation_terms$count)
    objective <- function(log_sigma) {
      as.numeric(free$object$fn(replace(free$par, free$position, log_sigma))) +
        (sum(w * counted$b) - own) * log_sigma
    }
    at <- log(sigma_r)
    expect_equal(.opal_sigma_ss3_slope(fit, counted, sigma_r),
                 (objective(at + 1e-4) - objective(at - 1e-4)) / 2e-4, tolerance = 1e-5)
  }
})

test_that("a penalised fit that estimates sigma_r is told so on the new engine too", {
  cfg <- s301_free(s301_config(estimate = c("catchability", "recruitment_deviation"),
                               rec_lambda = 1), "sigma_r")
  x <- s301_object(cfg)
  expect_match(s301_said(opal_fit(x), "fit_sigma_r_estimated"), "let opal_tune_sigma_r() find it",
               fixed = TRUE)
  x <- s301_object(s301_random(cfg))
  expect_length(s301_said(opal_fit(x), "fit_sigma_r_estimated"), 0L)
})

test_that("a point of a profile keeps its bias adjustment", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1)
  cfg <- engine_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 1:5 / 10))
  fit <- s301_attach(cfg)
  for (value in c(0, 0.3)) {
    point <- .opal_pin(fit, .opal_profile_estimate(fit, "recruitment_deviation[2003]", value), 1L)
    expect_equal(.opal_object_bias(point)$rdev_est, 1:5 / 10)
    expect_equal(.opal_inputs_for(point)$settlement$bias_adjustment, 1:5 / 10)
    expect_equal(.opal_inputs_for(point, sampled = TRUE)$settlement$bias_adjustment, rep(1, 5))
    expect_true(all(.opal_pinned_elements(point, "rdev_est") == (1:5 == 3)))
  }
})

test_that("the formula keeps the adjustment of a deviation that a profile holds at 0", {
  skip_on_cran()
  fit <- bias_fit()
  at <- .opal_profile_estimate(fit, "recruitment_deviation[2003, step 1]", 0)
  point <- s301_quiet(opal_fit(.opal_pin(fit, at, 1L)))
  expect_identical(methot_taylor_ramp(point)$recruitment$bias_adjustment[9], 1)
  # One that the configuration fixes at 0 has none.
  fixed <- bias_fit(function(cfg) {
    parameter_values(cfg, "recruitment_deviation", index = 9, init = 0, estimate = FALSE)
  })
  expect_identical(methot_taylor_ramp(fixed)$recruitment$bias_adjustment[9], 0)
})

test_that("a tuned model keeps phases that its configuration can be set up with", {
  tuned <- function(edit) {
    cfg <- edit(s301_quiet(parameter_values(
      deviation_config(), "sigma_r", estimate = TRUE)))
    x <- s301_object(cfg)
    par <- opal_rtmb(x)$par
    x$fit$parameters <- x$parameters
    x$fit$opt$par <- par
    .opal_sigma_fix(x)
  }
  rebuilt <- function(x) {
    y <- opal_obj(s301_setup(x$config))
    expect_identical(y$phases, x$phases)
    expect_identical(x$configuration$origins, y$configuration$origins)
    .opal_phase_sets(x$phases, x$parameters, x$map, x$random)
  }
  number <- function(...) function(cfg) {
    phase <- c(...)
    for (p in names(phase)) cfg <- s301_quiet(parameter_values(cfg, p, phase = phase[[p]]))
    cfg
  }
  # sigma_r alone in the middle, alone in the first, with another one, and the last.
  x <- tuned(number(sigma_r = 2, B0 = 3))
  expect_length(rebuilt(x), 2L)
  expect_identical(unique(x$phases$log_B0), 2L)
  every <- function(k) {
    all <- unique(deviation_config()$parameters$parameter[deviation_config()$parameters$estimate])
    stats::setNames(rep(k, length(all)), all)
  }
  expect_length(rebuilt(tuned(number(every(2), sigma_r = 1))), 1L)
  expect_length(rebuilt(tuned(number(sigma_r = 2, B0 = 2))), 2L)
  expect_length(rebuilt(tuned(number(sigma_r = 2))), 1L)
  # The table of phases: what is held (`free` FALSE) in each.
  table <- function(...) function(cfg) {
    held <- list(...)
    rows <- lapply(seq_along(held), function(k) {
      lapply(names(held[[k]]), function(p) {
        r <- cfg$parameters[cfg$parameters$parameter == p, ][1, ]
        data.frame(phase = k, r[c("quantity", "parameter", "version", "target", "group", "index")],
                   free = held[[k]][[p]])
      })
    })
    rows <- do.call(rbind, unlist(rows, recursive = FALSE))
    cfg$phases <- rows[names(cfg$phases)]
    cfg
  }
  x <- tuned(table(c(sigma_r = FALSE, B0 = FALSE), c(sigma_r = TRUE, B0 = FALSE),
                   c(sigma_r = TRUE, B0 = TRUE)))
  sets <- rebuilt(x)
  expect_length(sets, 2L)
  expect_identical(vapply(sets, `[[`, NA, "log_B0"), c(FALSE, TRUE))
  # The last phase has a row of sigma_r alone.
  sets <- rebuilt(tuned(table(c(sigma_r = FALSE, B0 = FALSE), c(sigma_r = TRUE))))
  expect_identical(vapply(sets, `[[`, NA, "log_B0"), c(FALSE, TRUE))
  # Only sigma_r was held, and the other form of phases is not read instead.
  x <- tuned(function(cfg) table(c(sigma_r = FALSE), c(sigma_r = TRUE))(number(B0 = 2)(cfg)))
  expect_length(rebuilt(x), 1L)
})

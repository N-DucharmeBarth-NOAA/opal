# opal_compare() and opal_phase_records() (#213).

compare_fits <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      inputs <- opaka_quickstart_inputs()
      x <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
      # The default start ends at the higher Opakapaka minimum, the first
      # benchmark jitter at the lower one (#199).
      start <- opal_jitter(x, n = 1L, seed = 174L, include_start = FALSE)
      phased <- opal_update(x, phases = opal_phases(x, par_sel = 2, rdev_y = 2))
      cached <<- list(
        x = x,
        high = suppressWarnings(opal_fit(x, newton_steps = 5L)),
        low = suppressWarnings(opal_fit(x, start = start, newton_steps = 5L)),
        plain = suppressWarnings(opal_fit(x, check = FALSE)),
        phased = suppressWarnings(opal_fit(phased, newton_steps = 5L)))
    }
    cached
  }
})

test_that("opal_compare() tabulates fits and their checks", {
  f <- compare_fits()
  cmp <- opal_compare(high = f$high, low = f$low)
  expect_s3_class(cmp, c("opal_comparison", "data.frame"))
  expect_identical(cmp$fit, c("high", "low"))
  expect_identical(cmp$objective, c(f$high$fit$opt$objective, f$low$fit$opt$objective))
  expect_identical(cmp$delta[[2L]], 0)
  expect_equal(cmp$delta[[1L]], 0.743, tolerance = 1e-3)
  expect_identical(cmp$n_par, c(127L, 127L))
  expect_identical(cmp$convergence, c(0L, 0L))
  expect_identical(cmp$check_passed, c(TRUE, TRUE))
  expect_identical(cmp$max_gradient,
                   c(f$high$validation$fit$metrics$max_gradient,
                     f$low$validation$fit$metrics$max_gradient))
  expect_output(print(cmp), "<opal_comparison> 2 fits; reference: high")
  expect_output(print(cmp[, c("fit", "objective")]), "<opal_comparison> 2 fits\n")
  # Unnamed fits and a list of fits.
  expect_identical(opal_compare(f$high, f$low)$fit, c("fit_1", "fit_2"))
  listed <- opal_compare(list(high = f$high, low = f$low))
  expect_identical(listed, cmp)
  # Only the fit columns; an unchecked fit has NA check columns and its
  # max_gradient from the optimisation record.
  fit_only <- opal_compare(a = f$plain, what = "fit")
  expect_named(fit_only, c("fit", "objective", "delta", "n_par", "convergence",
                           "max_gradient", "at_bounds", "positive_hessian", "check_passed"))
  expect_true(is.na(fit_only$check_passed) && is.na(fit_only$positive_hessian))
  expect_identical(fit_only$max_gradient,
                   f$plain$fit$diagnostics$optimisation$max_gradient)
  # Without a check or an optimisation record it is NA.
  attached <- opal_attach_fit(f$x, f$plain$fit$opt, check = FALSE)
  expect_true(is.na(opal_compare(a = attached, what = "fit")$max_gradient))
})

test_that("opal_compare() diagnostics are NA where a fit lacks them", {
  f <- compare_fits()
  attached <- opal_attach_fit(f$x, f$high$fit$opt, check = FALSE)
  d <- opal_compare(newton = f$high, plain = f$plain, phased = f$phased,
                    attached = attached, what = "diagnostics")
  expect_named(d, c("fit", "n_passes", "n_phases", "newton_steps", "newton_stopped",
                    "max_gradient_opt", "max_gradient_kkt", "n_kkt_masked",
                    "elapsed_build", "elapsed_total", "fn_evals", "gr_evals", "attach_retried"))
  expect_identical(d$n_passes, c(2L, 2L, 2L, NA))
  expect_identical(d$n_phases, c(1L, 1L, 2L, NA))
  expect_identical(d$newton_steps[c(2L, 4L)], c(NA_integer_, NA_integer_))
  expect_identical(d$newton_stopped[[1L]], f$high$fit$diagnostics$optimisation$newton$stopped)
  o <- f$high$fit$diagnostics$optimisation
  expect_identical(d$max_gradient_opt[[1L]], o$max_gradient)
  expect_identical(d$n_kkt_masked[[1L]], length(o$kkt_masked))
  counts <- function(passes) colSums(do.call(rbind, lapply(passes, `[[`, "evaluations")))
  expect_identical(c(d$fn_evals[[1L]], d$gr_evals[[1L]]), unname(counts(o$passes)))
  # A phased fit's counts cover every phase's passes.
  p <- f$phased$fit$diagnostics$optimisation
  all <- unlist(lapply(p$phases, `[[`, "passes"), recursive = FALSE)
  expect_identical(c(d$fn_evals[[3L]], d$gr_evals[[3L]]), unname(counts(all)))
  expect_true(all(is.na(unlist(d[4L, -1L]))))
})

test_that("opal_compare(parameters = TRUE) names the largest difference", {
  f <- compare_fits()
  cmp <- opal_compare(high = f$high, low = f$low, again = f$high, parameters = TRUE)
  expect_identical(cmp$max_abs_par_diff[c(1L, 3L)], c(0, 0))
  expect_identical(cmp$largest_diff[c(1L, 3L)], c(NA_character_, NA_character_))
  # The two minima differ most in opt$par's second selectivity parameter.
  expect_identical(cmp$largest_diff[[2L]], "par_sel[2]")
  expect_equal(cmp$max_abs_par_diff[[2L]], 0.58, tolerance = 0.01)
  expect_identical(opal_compare(high = f$high, low = f$low, parameters = TRUE,
                                reference = "low")$largest_diff[[1L]], "par_sel[2]")
  # Different layouts error.
  other <- small_opal_object()
  other <- suppressWarnings(opal_fit(other, check = FALSE))
  expect_error(opal_compare(high = f$high, other = other, parameters = TRUE),
               "`other` and the reference `high` have different parameter layouts")
})

test_that("opal_compare() rejects bad input", {
  f <- compare_fits()
  expect_error(opal_compare(), "at least one")
  expect_error(opal_compare(a = f$x), "`a` is not fitted")
  expect_error(opal_compare(a = 1), "`a` is not an opal_obj")
  expect_error(opal_compare(list(a = f$high, b = NULL)), "`b` is NULL")
  expect_error(opal_compare(a = f$high, a = f$low), "unique")
  expect_error(opal_compare(f$high, what = "other"), "`what`")
  expect_error(opal_compare(f$high, what = c("fit", "phases")), "on its own")
  expect_error(opal_compare(f$high, what = "phases", parameters = TRUE), "not used")
  expect_error(opal_compare(f$high, reference = 2L), "`reference`")
  expect_error(opal_compare(a = f$high, reference = "b"), "`reference`")
})

test_that("opal_phase_records() returns the stored phase records", {
  f <- compare_fits()
  stored <- f$phased$fit$diagnostics$optimisation$phases
  r <- opal_phase_records(f$phased)
  expect_s3_class(r, c("opal_phase_records", "data.frame"))
  expect_identical(r$phase, 1:2)
  expect_identical(r$objective, vapply(stored, `[[`, numeric(1), "objective"))
  expect_identical(r$par, lapply(stored, `[[`, "par"))
  expect_identical(r$active, lapply(stored, `[[`, "active"))
  expect_identical(r$n_free, c(47L, 127L))
  expect_identical(r$free[[1L]], "log_B0, log_cpue_q, init_rdev_a")
  expect_identical(r$n_passes, c(2L, 2L))
  held <- r$par[[1L]][!r$active[[1L]]]
  start <- opal_rtmb(f$x, fresh = TRUE)$par
  expect_identical(unname(held), unname(start[!r$active[[1L]]]))
  expect_output(print(r), "<opal_phase_records> 2 phases")
  expect_output(print(r), "list columns not shown: par, active")
  # An unphased fit is one row describing the whole fit.
  one <- opal_phase_records(f$high)
  expect_identical(nrow(one), 1L)
  expect_identical(one$objective, f$high$fit$opt$objective)
  expect_identical(one$par[[1L]], f$high$fit$opt$par)
  expect_true(all(one$active[[1L]]))
  expect_identical(one$max_gradient, f$high$fit$diagnostics$optimisation$max_gradient)
  expect_error(opal_phase_records(f$x), "not fitted")
  # opal_compare(what = "phases") stacks the records.
  stacked <- opal_compare(high = f$high, phased = f$phased, what = "phases")
  expect_identical(stacked$fit, c("high", "phased", "phased"))
  both <- rbind(one, r)
  for (name in setdiff(names(stacked), "fit")) {
    expect_identical(stacked[[name]], unclass(both)[[name]], info = name)
  }
  expect_output(print(stacked), "<opal_comparison> 2 fits")
})

test_that("opal_multistart()'s table uses the same columns as opal_compare()", {
  f <- compare_fits()
  starts <- opal_jitter(f$x, n = 1L, seed = 174L)
  ms <- suppressWarnings(opal_multistart(f$x, starts, newton_steps = 5L, keep = "all"))
  cmp <- opal_compare(ms$fits, what = "fit")
  for (name in c("objective", "convergence", "max_gradient", "at_bounds", "positive_hessian",
                 "check_passed")) {
    expect_identical(ms$table[[name]], cmp[[name]], info = name)
  }
  # Unchecked fits: opal_multistart() keeps max_gradient NA, opal_compare()
  # falls back to the optimisation record.
  unchecked <- suppressWarnings(opal_multistart(f$x, starts, check = FALSE, keep = "all"))
  expect_true(all(is.na(unchecked$table$max_gradient)))
  expect_false(anyNA(opal_compare(unchecked$fits, what = "fit")$max_gradient))
  expect_identical(names(unchecked$table)[1:8],
                   c("start", "objective", "convergence", "max_gradient", "at_bounds",
                     "positive_hessian", "check_passed", "elapsed"))
})

test_that("opal_par_index() and opal_compare() accept zero-length blocks", {
  # A zero-length parameter block made data.frame() fail (found in the review
  # of #218).
  s <- small_opal_object()
  parameters <- s$parameters
  map <- s$map
  parameters$log_wf_tau <- numeric(0)
  map$log_wf_tau <- factor(numeric(0))
  x <- opal_build(opal_obj(s$data, parameters, map, bounds = s$bounds))
  elements <- opal:::.opal_par_elements(x)
  expect_false("log_wf_tau" %in% elements$parameter)
  expect_identical(opal_par_index(x, "log_B0"), list(log_B0 = "log_B0"))
  expect_identical(opal_par_index(x, "log_B0", to = "par"), c(log_B0 = "log_B0"))
  fit <- opal_fit(x, check = FALSE)
  cmp <- opal_compare(a = fit, b = fit, parameters = TRUE)
  expect_identical(cmp$max_abs_par_diff, c(0, 0))
})

test_that("opal_par_index() converts opt$par names and array notation", {
  f <- compare_fits()
  x <- f$x
  # Opakapaka's par_sel map numbers elements 1, 3, 4, 12, 18 of the 3 x 6
  # matrix as levels 1, 3, 2, 4, 5 (#199's index confusion).
  expect_identical(
    opal_par_index(x, c("par_sel[1]", "par_sel[2]", "par_sel[3]", "log_B0",
                        "log_cpue_q[2]")),
    list(`par_sel[1]` = "par_sel[1, 1]", `par_sel[2]` = "par_sel[1, 2]",
         `par_sel[3]` = "par_sel[3, 1]", log_B0 = "log_B0",
         `log_cpue_q[2]` = "log_cpue_q[2]"))
  expect_identical(
    opal_par_index(x, c("par_sel[1, 2]", "par_sel[3,1]", "par_sel[2, 1]", "rdev_y[5]"),
                   to = "par"),
    c(`par_sel[1, 2]` = "par_sel[2]", `par_sel[3,1]` = "par_sel[3]",
      `par_sel[2, 1]` = NA, `rdev_y[5]` = "rdev_y[5]"))
  # Round trip over every estimated parameter, in opt$par order.
  active <- opal:::.opal_expand_parameter_names(names(opal_rtmb(x)$par))
  back <- opal_par_index(x, unlist(opal_par_index(x, active)), to = "par")
  expect_identical(unname(back), active)
  # The largest difference between the two minima, in array notation.
  cmp <- opal_compare(high = f$high, low = f$low, parameters = TRUE)
  expect_identical(opal_par_index(x, cmp$largest_diff[[2L]])[[1L]], "par_sel[1, 2]")
  # A shared map level stands for several elements.
  s <- small_opal_object()
  map <- s$map
  map$par_sel <- factor(c(1, 1, 2, 2, rep(NA, 8)))
  shared <- opal_obj(s$data, s$parameters, map)
  expect_identical(opal_par_index(shared, "par_sel[1]")[[1L]],
                   c("par_sel[1, 1]", "par_sel[2, 1]"))
  expect_identical(unname(opal_par_index(shared, c("par_sel[2, 1]", "par_sel[1, 2]"),
                                         to = "par")), c("par_sel[1]", "par_sel[2]"))
  # Errors.
  expect_error(opal_par_index(x, "par_sel[6]"), "Not names in opt\\$par order: par_sel\\[6\\]")
  expect_error(opal_par_index(x, "par_sel[4, 1]", to = "par"), "Not array elements")
  expect_error(opal_par_index(x, "nothing", to = "par"), "Not array elements")
  expect_error(opal_par_index(x, NA_character_), "without NA")
  expect_error(opal_par_index(opal_obj(x$data), "log_B0"), "opal_build\\(\\) first")
  r <- small_opal_object(random = TRUE)
  expect_error(opal_par_index(r, "rdev_y[1]"), "Random-effect parameters are not in opt\\$par")
})

# Review of #214 ---------------------------------------------------------------

test_that("parameters = TRUE errors when maps put the estimates on different elements", {
  s <- small_opal_object()
  fit_with <- function(levels) {
    map <- s$map
    map$par_sel <- factor(c(levels, rep(NA, 12L - length(levels))))
    suppressWarnings(opal_fit(opal_obj(s$data, s$parameters, map,
      bounds = list(lower = c(13, 1, 0.1), upper = c(22, 100, 50))), check = FALSE))
  }
  first <- fit_with(c(1, 2))           # par_sel[1, 1] and [2, 1]
  second <- fit_with(c(NA, NA, 1, 2))  # par_sel[1, 2] and [2, 2]
  reversed <- fit_with(c(2, 1))        # the same elements, levels swapped
  expect_identical(names(first$fit$opt$par), names(second$fit$opt$par))
  expect_error(opal_compare(a = first, b = second, parameters = TRUE),
               "`b` and the reference `a` have different parameter layouts")
  expect_error(opal_compare(a = first, b = reversed, parameters = TRUE),
               "different parameter layouts")
  expect_identical(opal_compare(a = first, b = first, parameters = TRUE)$max_abs_par_diff,
                   c(0, 0))
})

test_that("parameters = TRUE gives 0 for fits with no estimated fixed effects", {
  s <- suppressWarnings(opal_fit(small_opal_object(), check = FALSE))
  # Profiling the only free parameter attaches fits with nothing estimated.
  fits <- opal_profile(s, "log_B0", c(14.5, 15))$derived$profile$result$fits
  expect_length(fits[[1L]]$fit$opt$par, 0L)
  expect_no_warning(cmp <- opal_compare(a = fits[[1L]], b = fits[[2L]], parameters = TRUE))
  expect_identical(cmp$max_abs_par_diff, c(0, 0))
  expect_identical(cmp$largest_diff, c(NA_character_, NA_character_))
  expect_identical(cmp$n_par, c(0L, 0L))
})

test_that("print methods accept ordinary print options", {
  f <- compare_fits()
  cmp <- opal_compare(high = f$high, low = f$low)
  expect_output(print(cmp, digits = 3), "1832")
  expect_output(print(cmp, row.names = TRUE), "1 +high")
  expect_output(print(cmp, 3), "<opal_comparison>")
  r <- opal_phase_records(f$phased)
  expect_output(print(r, row.names = TRUE), "1 +1 ")
  expect_output(print(r, digits = 2), "<opal_phase_records> 2 phases")
})

test_that("a hand-built fit with a numeric elapsed does not break compare or phase records (#226)", {
  f <- compare_fits()
  built <- function(elapsed) {
    opal_attach_fit(f$x, f$plain$fit$opt, check = FALSE,
                    diagnostics = list(optimisation = list(elapsed = elapsed)))
  }
  # A plain number counts as the total; the build time is unknown.
  cmp <- opal_compare(a = built(12.5))
  expect_identical(cmp$elapsed_total, 12.5)
  expect_true(is.na(cmp$elapsed_build))
  expect_identical(opal_phase_records(built(12.5))$elapsed, 12.5)
  # Other shapes read as NA instead of erroring.
  for (e in list(c(1.5, 0.25), "slow", list(), NULL, list(total = TRUE),
                 list(total = "3"))) {
    cmp <- opal_compare(a = built(e))
    expect_true(is.na(cmp$elapsed_total) && is.na(cmp$elapsed_build))
    expect_true(is.na(opal_phase_records(built(e))$elapsed))
  }
  # The list shape opal_fit() stores is read as before.
  both <- opal_compare(a = built(list(build = 1, passes = 2, total = 3)))
  expect_identical(c(both$elapsed_build, both$elapsed_total), c(1, 3))
})

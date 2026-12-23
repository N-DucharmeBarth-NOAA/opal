# The checks that only inform (#338, #357, #358, #359, #368, #369, #380) never
# stop what the model or the preparation accepts, whatever the data hold, and
# are not silent on data they can read.

inputs <- opal_example_inputs()
inputs$data$catch_obs_ysf[3L, , 1L] <- 0  # fleet 1 has no catch in step 3

# The conditions of opal's own classes that `code` gives, with its value.
collect <- function(code) {
  found <- list()
  keep <- function(condition) {
    if (inherits(condition, "opal_condition")) found[[class(condition)[1L]]] <<- condition
  }
  value <- withCallingHandlers(code,
    warning = function(w) { keep(w); invokeRestart("muffleWarning") },
    message = function(m) { keep(m); invokeRestart("muffleMessage") })
  list(value = value, found = found)
}

short_fit <- function(data, map = inputs$map, random = character(), parameters = inputs$parameters) {
  x <- opal_obj(data, parameters, map, random = random)
  collect(opal_fit(x, check = FALSE, n_passes = 1L, control = list(iter.max = 2L, eval.max = 4L)))
}

# Values that no field of the data can hold.
bad_values <- list("x", NA, NULL, list(), list("a", NULL), function(x) x, -1, 1e10, 0, c(NA, 2.5),
                   TRUE, factor("a"), matrix(1:4, 2L), data.frame(a = 1), 1i, quote(a))

test_that("subscripts of the compositions are read as the likelihood reads them", {
  clean <- short_fit(inputs$data)
  text <- conditionMessage(clean$found$opal_composition_no_catch)
  expect_match(text, "in step 3", fixed = TRUE)
  same <- list(
    fraction = function(d) { d$lf_year_fi[[1L]] <- d$lf_year_fi[[1L]] + 0.5; d },
    factor = function(d) { d$lf_year_fi[[1L]] <- factor(1:12); d },
    fleet = function(d) { d$lf_fishery_f <- d$lf_fishery_f + 0.5; d },
    longer = function(d) { d$lf_year_fi[[1L]] <- c(1:12, 3L); d },
    number_of_samples = function(d) { d$lf_n_f <- d$lf_n_f + 0.4; d },
    switch = function(d) { d$lf_switch <- "1"; d },
    flags = function(d) { d$removal_switch_f <- c("0", "0"); d },
    other_names = function(d) { d$removal_switch_f_old <- "x"; d$catch_obs_ysf_old <- 1; d })
  for (name in names(same)) {
    got <- short_fit(same[[name]](inputs$data))
    expect_identical(got$value$fit$opt$objective, clean$value$fit$opt$objective, info = name)
    expect_identical(conditionMessage(got$found$opal_composition_no_catch), text, info = name)
  }
  # The last step has catch: 12.5 is step 12, not one after the catch array.
  d <- inputs$data
  d$catch_obs_ysf <- opal_example_inputs()$data$catch_obs_ysf
  d$lf_year_fi[[1L]][12L] <- 12.5
  expect_null(short_fit(d)$found$opal_composition_no_catch)
  # A real fraction in the step without catch, in the other two functions.
  d <- same$fraction(inputs$data)
  x <- opal_obj(d, inputs$parameters, inputs$map)
  starts <- list(a = opal_rtmb(opal_build(x))$par)
  runs <- collect(opal_multistart(x, starts, check = FALSE))
  expect_named(runs$found, "opal_composition_no_catch")
  expect_identical(nrow(runs$value$table), 1L)
})

test_that("data that the checks at the start of a fit cannot read do not stop them", {
  x <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
  x$random <- c("rdev_y", "init_rdev_a")
  x$map$rdev_y <- NULL
  x$map$init_rdev_a <- NULL
  fields <- c("lf_year_fi", "lf_n_fi", "lf_n_int_fi", "lf_n_f", "lf_fishery_f", "lf_switch",
              "n_lf", "removal_switch_f", "lambdas", "catch_obs_ysf", "n_season",
              "first_yr_catch", "first_yr", "bias_adj_y", "init_bias_adj_a")
  allowed <- c("opal_composition_no_catch", "opal_bias_adjust_below_one",
               "opal_init_bias_adj_default")
  for (field in fields) {
    for (value in bad_values) {
      for (absent in c(FALSE, TRUE)) {
        y <- x
        y$data[field] <- list(value)
        if (absent) y$data[[field]] <- NULL
        # Any warning that is not opal's own is an error here.
        expect_no_error(withCallingHandlers({
          .opal_warn_fit_start(y)
          .opal_warn_bias_below_one(y, sampled = TRUE)
          .opal_inform_init_bias_adj(y)
        }, condition = function(w) {
          if (inherits(w, "opal_condition")) {
            expect_true(class(w)[1L] %in% allowed)
            tryInvokeRestart(if (inherits(w, "warning")) "muffleWarning" else "muffleMessage")
          } else if (inherits(w, "warning")) stop("not opal's own: ", conditionMessage(w))
        }))
      }
    }
  }
})

test_that("bias adjustment vectors of other shapes fit as before and still warn", {
  d <- inputs$data
  d$lf_switch <- 0L
  map <- inputs$map
  map$rdev_y <- NULL
  low <- function(value) {
    d["bias_adj_y"] <- list(value)
    short_fit(d, map, "rdev_y")
  }
  clean <- low(rep(0.5, 12L))
  text <- conditionMessage(clean$found$opal_bias_adjust_below_one)
  expect_match(text, "12 of 12 recruitment deviations (`data$bias_adj_y`, mean 0.5)", fixed = TRUE)
  for (value in list(rep(0.5, 20L), matrix(0.5, 12L, 1L), stats::setNames(rep(0.5, 12L), letters[1:12]))) {
    got <- low(value)
    expect_identical(got$value$fit$opt$objective, clean$value$fit$opt$objective)
    expect_identical(conditionMessage(got$found$opal_bias_adjust_below_one), text)
  }
  # NULL in the list is the engine's default, 1, and so is a similar name.
  expect_null(low(NULL)$found$opal_bias_adjust_below_one)
  d$bias_adj_y <- NULL
  d$bias_adj_years <- rep(0.1, 12L)
  expect_null(short_fit(d, map, "rdev_y")$found$opal_bias_adjust_below_one)
})

test_that("the note on initial deviations is not silenced by a similar name", {
  x <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
  x$parameters$init_rdev_a <- rep(0, 5L)
  x$map$init_rdev_a <- NULL
  x$data$init_bias_adj_a <- NULL
  x$data$init_bias_adj_age <- rep(1, 5L)
  x$map$init_rdev_ages <- factor(rep(NA, 5L))
  expect_message(.opal_inform_init_bias_adj(x), class = "opal_init_bias_adj_default")
  x$data$init_bias_adj_a <- rep(0, 5L)
  expect_no_message(.opal_inform_init_bias_adj(x))
})

test_that("the warnings are raised outside the protected part", {
  x <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
  withr::local_options(warn = 2)
  expect_error(suppressMessages(opal_fit(x, check = FALSE)), "fleet has no catch")
  expect_s3_class(tryCatch(.opal_warn_fit_start(x), warning = identity),
                  "opal_composition_no_catch")
  # Reading bad data gives no warning of its own, here an error.
  x$data$lf_year_fi[[1L]] <- c(NA, "a")
  x$data$wf_switch <- 0L
  expect_no_condition(.opal_warn_fit_start(x))
})

test_that("a length grid or a catch that cannot be read does not stop the checks of a build", {
  x <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
  fields <- c("catch_obs_ysf", "len_lower", "len_mid", "len_bin_start", "len_bin_width", "n_len")
  allowed <- c("opal_data_length_grid_workspace", "opal_data_catch_invalid")
  for (field in fields) {
    for (value in bad_values) {
      for (absent in c(FALSE, TRUE)) {
        y <- x
        y$data[field] <- list(value)
        if (absent) y$data[[field]] <- NULL
        # Any warning that is not opal's own is an error here.
        expect_no_error(withCallingHandlers({
          .opal_warn_length_grid_workspace(y$data)
          .opal_warn_catch_observations(y$data)
        }, condition = function(w) {
          if (inherits(w, "opal_condition")) {
            expect_true(class(w)[1L] %in% allowed)
            tryInvokeRestart(if (inherits(w, "warning")) "muffleWarning" else "muffleMessage")
          } else if (inherits(w, "warning")) stop("not opal's own: ", conditionMessage(w))
        }))
      }
    }
  }
})

test_that("a length grid in the workspace is still named with odd fields in the list", {
  grid <- c("len_lower", "len_upper", "len_mid")
  assigned <- setdiff(grid, ls(globalenv()))
  for (name in assigned) assign(name, inputs$data[[name]], envir = globalenv())
  withr::defer(rm(list = assigned, envir = globalenv()))
  clean <- inputs$data
  clean$lf_switch <- 0L
  objective <- short_fit(clean)$value$fit$opt$objective
  data <- clean[setdiff(names(clean), grid)]
  for (start in list("20", NA, NULL, c(20, 40))) {
    data["len_bin_start"] <- list(start)
    data$len_lower_old <- "x"
    got <- short_fit(data)
    expect_identical(got$value$fit$opt$objective, objective)
    expect_match(conditionMessage(got$found$opal_data_length_grid_workspace),
                 "no `len_lower`, `len_upper` and `len_mid`", fixed = TRUE)
  }
})

test_that("the preparations run with flags and lambdas that cannot be read", {
  wide <- function(prefix) {
    w <- data.frame(fishery = 1:3, year = 1, month = 1, ts = 1)
    w[if (prefix == "lf") c("10", "20", "30", "40") else as.character(1:4)] <-
      list(c(0.2, 0, 1), c(0.2, 50, 2), c(4.6, 50, 3), c(0, 0, 4))
    w
  }
  grid <- list(len_bin_start = 10, len_bin_width = 10, n_len = 4L, n_fishery = 3L,
               lw_a = 0.001, lw_b = 2, wt_bin_start = 1, wt_bin_width = 1, n_wt = 4L)
  prepare <- function(prefix, data) {
    args <- list(data, wide(prefix), 3L, c(2, 2, 2), c(3, 3, 3), "truncate")
    names(args) <- c("", "", paste0(prefix, c("_switch", "_minbin", "_maxbin", "_tails")))
    collect(do.call(if (prefix == "lf") prep_lf_data else prep_wf_data, args))
  }
  both <- c("opal_setup_dm_integerization", "opal_setup_truncate_tails")
  for (prefix in c("lf", "wf")) {
    clean <- prepare(prefix, grid)
    expect_setequal(names(clean$found), both)
    bad <- list(removal_switch_f = "a", removal_switch_f = list(), removal_switch_f = mean,
                removal_switch_f = NA, removal_switch_f = 0.5, lambdas = "a",
                lambdas = list(lf = c(1, 1)), lambdas = list(other = 1), n_index = "a",
                priors = "a", cpue_data = 1)
    for (i in seq_along(bad)) {
      data <- grid
      data[names(bad)[i]] <- bad[i]
      got <- prepare(prefix, data)
      ours <- setdiff(names(clean$value), names(bad)[i])
      expect_identical(got$value[ours], clean$value[ours])
      if (names(bad)[i] != "removal_switch_f") expect_setequal(names(got$found), both)
    }
  }
})

test_that("a fishery with lambda 0 or a removal switch is not fitted, in any check", {
  grid <- list(len_bin_start = 10, len_bin_width = 10, n_len = 4L, n_fishery = 3L,
               lw_a = 0.001, lw_b = 2, wt_bin_start = 1, wt_bin_width = 1, n_wt = 4L)
  prepare <- function(prefix, ...) {
    data <- utils::modifyList(grid, list(...))
    w <- data.frame(fishery = 1:2, year = 1, month = 1, ts = 1)
    w[if (prefix == "lf") c("10", "20", "30", "40") else as.character(1:4)] <-
      list(c(0.2, 0.2), c(0.2, 0.2), c(4.6, 4.6), c(0, 0))
    args <- list(data, w, 3L, c(2, 2, 2), c(3, 3, 3), "truncate")
    names(args) <- c("", "", paste0(prefix, c("_switch", "_minbin", "_maxbin", "_tails")))
    found <- collect(do.call(if (prefix == "lf") prep_lf_data else prep_wf_data, args))$found
    vapply(found, function(w) {
      text <- conditionMessage(w)
      paste(regmatches(text, gregexpr("fishery [0-9]", text))[[1L]], collapse = ", ")
    }, character(1))
  }
  ids <- c("opal_setup_dm_integerization", "opal_setup_truncate_tails")
  only <- function(text) stats::setNames(rep(text, 2L), ids)
  for (prefix in c("lf", "wf")) {
    both <- prepare(prefix)
    expect_identical(both[ids], only("fishery 1, fishery 2"))
    one <- prepare(prefix, lambdas = stats::setNames(list(c(0, 1, 1)), prefix))
    expect_identical(one[ids], only("fishery 2"))
    expect_length(prepare(prefix, lambdas = stats::setNames(list(0), prefix)), 0L)
    # A small lambda still fits, and the other component's lambda does not count.
    expect_identical(prepare(prefix, lambdas = stats::setNames(list(1e-6), prefix))[ids], both[ids])
    expect_identical(prepare(prefix, lambdas = stats::setNames(list(0), setdiff(c("lf", "wf"), prefix)))[ids],
                     both[ids])
  }
  # prep_lf_data() sets the switches to 0; the likelihood leaves out any other value.
  for (removed in 1:2) {
    expect_identical(prepare("wf", removal_switch_f = c(removed, 0, 0))[ids], only("fishery 2"))
  }
  expect_identical(prepare("wf", removal_switch_f = c(NA, 0, 0))[ids], only("fishery 1, fishery 2"))
  expect_identical(prepare("wf", removal_switch_f_old = c(1, 1, 1))[ids], only("fishery 1, fishery 2"))
  # The check at the start of a fit (#368).
  data <- inputs$data
  n <- function(...) nrow(.opal_compositions_without_catch(utils::modifyList(data, list(...)))$samples)
  expect_identical(n(), 2L)
  expect_identical(n(lambdas = list(lf = c(0, 1))), 1L)
  expect_identical(n(lambdas = list(lf = 0, wf = 0)), 0L)
  expect_identical(n(removal_switch_f = c(2L, 0L)), 0L)
})

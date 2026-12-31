# The checks that only inform (#358, #359, #368, #369, #380) never stop what the
# model, the preparation or opal_setup() accepts, whatever the data hold, and are
# not silent on data they can read.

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
  allowed <- c("opal_composition_no_catch", "opal_bias_adjust_value",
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
  text <- conditionMessage(clean$found$opal_bias_adjust_value)
  expect_match(text, "12 of 12 recruitment deviations (`data$bias_adj_y`, mean 0.5)", fixed = TRUE)
  for (value in list(rep(0.5, 20L), matrix(0.5, 12L, 1L), stats::setNames(rep(0.5, 12L), letters[1:12]))) {
    got <- low(value)
    expect_identical(got$value$fit$opt$objective, clean$value$fit$opt$objective)
    expect_identical(conditionMessage(got$found$opal_bias_adjust_value), text)
  }
  # NULL in the list is the engine's default, 1, and so is a similar name.
  expect_null(low(NULL)$found$opal_bias_adjust_value)
  d$bias_adj_y <- NULL
  d$bias_adj_years <- rep(0.1, 12L)
  expect_null(short_fit(d, map, "rdev_y")$found$opal_bias_adjust_value)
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
    args <- list(data, wide(prefix), "dirichlet_multinomial", c(2, 2, 2), c(3, 3, 3), "truncate")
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
    args <- list(data, w, "dirichlet_multinomial", c(2, 2, 2), c(3, 3, 3), "truncate")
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

# An import on which each check of opal_setup() has something to say: fleet 1
# has no catch in step 3, small Dirichlet-multinomial samples, fish below the
# size range, and penalised deviations with an adjustment of 1.
setup_inputs <- local({
  data <- inputs$data
  data$n_season <- 1L
  data$catch_obs_ysf <- 2 * data$catch_obs_ysf[, 1L, , drop = FALSE]
  data$cpue_data <- data$cpue_data[data$cpue_data$ts <= 12, ]
  data$sel_fa_external <- data$bias_adj_y <- NULL
  data[c("wt_bin_start", "wt_bin_width", "n_wt")] <- list(1, 1, 3L)
  data[grep("^(lf|wf)_|^n_[lw]f$", names(data))] <- NULL
  samples <- expand.grid(ts = 1:12, fishery = 1:2)
  samples <- data.frame(samples, year = 2000 + samples$ts, month = 1)
  counts <- list(0.2, 0.2, 4.6)
  for (prefix in c("lf", "wf")) {
    wide <- samples
    wide[if (prefix == "lf") c("20", "40", "60") else c("1", "2", "3")] <- counts
    args <- list(data, wide, "dirichlet_multinomial", c(2, 2), c(3, 3), "truncate")
    names(args) <- c("", "", paste0(prefix, c("_switch", "_minbin", "_maxbin", "_tails")))
    data <- suppressWarnings(suppressMessages(
      do.call(if (prefix == "lf") prep_lf_data else prep_wf_data, args)))
  }
  map <- inputs$map
  map$rdev_y <- NULL
  list(data = data, parameters = inputs$parameters, map = map)
})

setup_import <- function(data, map = setup_inputs$map) {
  suppressMessages(suppressWarnings(
    opal_from_legacy(data, list(first_year = 2001, dt = 1), setup_inputs$parameters, map)))
}

setup_ids <- c("opal_composition_no_catch", "opal_setup_bias_adjustment", "opal_setup_bins_narrow",
               "opal_setup_dm_integerization", "opal_setup_truncate_tails")

test_that("opal_setup() reads fleets and steps of an import as the likelihood does", {
  clean <- collect(opal_setup(setup_import(setup_inputs$data)))
  expect_setequal(names(clean$found), setup_ids)
  text <- conditionMessage(clean$found$opal_composition_no_catch)
  expect_match(text, "2 of 48 composition samples", fixed = TRUE)
  expect_match(text, "in step 3 (model year 2003)", fixed = TRUE)
  same <- list(
    fraction = function(d) { d$lf_year_fi[[1L]] <- d$lf_year_fi[[1L]] + 0.5; d },
    factor = function(d) { d$lf_year_fi[[1L]] <- factor(1:12); d },
    fleet = function(d) { d$lf_fishery_f <- d$lf_fishery_f + 0.5; d })
  for (name in names(same)) {
    # Any warning that is not opal's own is an error here.
    got <- collect(withCallingHandlers(opal_setup(setup_import(same[[name]](setup_inputs$data))),
      simpleWarning = function(w) stop("not opal's own: ", conditionMessage(w))))
    expect_setequal(names(got$found), setup_ids)
    expect_identical(conditionMessage(got$found$opal_composition_no_catch), text, info = name)
  }
})

test_that("import fields that the checks cannot read do not stop opal_setup()", {
  fields <- c("lf_year_fi", "lf_n_fi", "lf_n_int_fi", "lf_n_f", "lf_fishery_f", "lf_minbin",
              "wf_n_f", "wf_fishery_f")
  for (field in fields) {
    for (value in list("x", NA, function(x) x, data.frame(a = 1), 1i, list("a", NULL), c(NA, 2.5))) {
      data <- setup_inputs$data
      data[field] <- list(value)
      cfg <- tryCatch(setup_import(data), error = function(e) NULL)
      if (is.null(cfg)) next  # opal_from_legacy() needs the field
      got <- NULL
      expect_no_error(got <- collect(opal_setup(cfg)))
      expect_true(all(names(got$found) %in% setup_ids), info = field)
      # The stored field reaches the model as it was.
      expect_identical(got$value$inputs$data[[field]], value, info = field)
    }
  }
})

test_that("a fleet with lambda 0 is not named by any check of opal_setup()", {
  cfg <- setup_import(setup_inputs$data)
  named <- function(cfg, id) {
    text <- conditionMessage(collect(opal_setup(cfg))$found[[id]])
    unique(regmatches(text, gregexpr("fleet_[0-9](?= \\(|':)", text, perl = TRUE))[[1L]])
  }
  # Lambda alone keeps the import's stored fields; add_to_comp prepares them again.
  off <- cfg
  off$likelihood$lambda[off$likelihood$target %in% "fleet_1" &
                          grepl("composition", off$likelihood$component)] <- 0
  again <- off
  again$likelihood$add_to_comp[!is.na(again$likelihood$add_to_comp)] <- 1e-9
  for (id in c("opal_setup_dm_integerization", "opal_setup_truncate_tails")) {
    expect_identical(named(cfg, id), c("fleet_1", "fleet_2"), info = id)
    expect_identical(named(off, id), "fleet_2", info = id)
    expect_identical(named(again, id), "fleet_2", info = id)
  }
  narrow <- function(cfg) {
    text <- conditionMessage(collect(opal_setup(cfg))$found$opal_setup_bins_narrow)
    sort(unique(regmatches(text, gregexpr("fleet_[0-9]", text))[[1L]]))
  }
  expect_identical(narrow(cfg), c("fleet_1", "fleet_2"))
  expect_identical(narrow(off), "fleet_2")
  expect_identical(narrow(again), "fleet_2")
  expect_identical(named(cfg, "opal_composition_no_catch"), "fleet_1")
  expect_null(collect(opal_setup(off))$found$opal_composition_no_catch)
})

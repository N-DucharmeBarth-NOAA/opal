# The engine's length grid is filled in when a data list has none (#357).

grid_names <- c("len_lower", "len_upper", "len_mid")

without_grid <- function(data, drop = grid_names) data[setdiff(names(data), drop)]

# The bundled wcpo_bet inputs cut to `steps`, so that they build in seconds.
# The bundled log_B0 = 12 is not a feasible start (see get_data()).
short_wcpo_bet <- function(steps = 229:252) {
  wc <- get_data("wcpo_bet", include_parameters = TRUE)
  n <- length(steps)
  wc$data$catch_obs_ysf <- wc$data$catch_obs_ysf[steps, , , drop = FALSE]
  wc$data$n_year <- n
  wc$data$last_yr <- n
  wc$data$years <- seq_len(n)
  cut <- function(x) {
    x <- x[x$ts %in% steps, ]
    x$ts <- match(x$ts, steps)
    x
  }
  wc$data$cpue_data <- cut(wc$data$cpue_data)
  wc$parameters$rdev_y <- wc$parameters$rdev_y[steps]
  wc$parameters$log_B0 <- 15
  c(wc, list(lf = cut(wcpo_bet_lf), wf = cut(wcpo_bet_wf)))
}

test_that("wcpo_bet builds from get_data() with a feasible start", {
  wc <- short_wcpo_bet()
  expect_false(any(grid_names %in% names(wc$data)))
  x <- opal_build(opal_obj(wc$data, wc$parameters))
  lower <- seq(10, by = 2, length.out = 95)
  expect_identical(x$data[grid_names],
                   list(len_lower = lower, len_upper = lower + 2, len_mid = lower + 1))
  expect_true(is.finite(x$build$objective))
})

test_that("the documented wcpo_bet route builds with compositions", {
  skip_if_not_installed("tidyr")
  wide <- function(x) {
    x <- tidyr::pivot_wider(x, id_cols = c("fishery", "year", "month", "ts"),
                            names_from = "bin", values_from = "value", values_fill = 0)
    x[order(x$fishery, x$ts), ]
  }
  wc <- short_wcpo_bet()
  data <- suppressMessages(prep_lf_data(wc$data, wide(wc$lf), lf_keep_fisheries = 8:14))
  data[c("wt_bin_start", "wt_bin_width", "n_wt")] <- list(1, 1, 200L)
  expect_warning(
    data <- prep_wf_data(data, wide(wc$wf), wf_keep_fisheries = c(1:4, 6, 7, 15)),
    "narrower than overlapping source bins")
  expect_gt(data$n_lf, 0)
  expect_gt(data$n_wf, 0)
  x <- opal_build(opal_obj(data, wc$parameters))
  expect_true(is.finite(x$build$objective))
  # The filled grid is the one prep_lf_data() writes.
  expect_identical(opal_obj(wc$data, wc$parameters)$data[grid_names], data[grid_names])
})

test_that("opal_obj() and opal_update(data = ) fill the grid without changing the objective", {
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  built <- opal_build(opal_obj(data, inputs$parameters, inputs$map))
  # A complete list is stored as given.
  expect_identical(built$data[grid_names], data[grid_names])
  bare <- without_grid(data)
  x <- opal_obj(bare, inputs$parameters, inputs$map)
  expect_equal(x$data[grid_names], data[grid_names], tolerance = 1e-12)
  expect_equal(opal_build(x)$build$objective, built$build$objective, tolerance = 1e-10)
  updated <- opal_update(built, data = bare)
  expect_identical(updated$data[grid_names], x$data[grid_names])
  expect_equal(opal_build(updated)$build$objective, built$build$objective, tolerance = 1e-10)
})

test_that("an imported list without the grid gets it through opal_setup()", {
  wc <- get_data("wcpo_bet", include_parameters = TRUE)
  cfg <- suppressWarnings(suppressMessages(opal_from_legacy(
    wc$data, list(first_year = 1952, dt = 0.25), wc$parameters, get_map(wc$parameters))))
  setup <- suppressWarnings(suppressMessages(opal_setup(cfg)))
  # The unchanged legacy record is used as stored, without the grid.
  expect_false(any(grid_names %in% names(setup$inputs$data)))
  # The same model as from the list: the same data, parameters and map.
  x <- opal_obj(setup)
  direct <- opal_obj(wc$data, wc$parameters, get_map(wc$parameters))
  expect_true(all(grid_names %in% names(x$data)))
  expect_identical(x[c("data", "parameters", "map")], direct[c("data", "parameters", "map")])
})

test_that("opal_from_legacy() imports only the uniform grid of the bin fields", {
  inputs <- opaka_quickstart_inputs()
  import <- function(data) {
    suppressWarnings(suppressMessages(opal_from_legacy(
      data, list(first_year = 1949, dt = 1), inputs$parameters, inputs$map)))
  }
  refused <- function(data, text) {
    err <- expect_error(import(data), class = "opal_legacy_not_imported")
    expect_match(conditionMessage(err), text, fixed = TRUE)
  }
  shift <- function(data, name) {
    data[[name]] <- data[[name]] + 1
    data
  }
  # Names on the fields do not matter.
  named <- inputs$data
  named$n_len <- c(bins = named$n_len)
  expect_identical(import(named)$settings, import(inputs$data)$settings)
  # Without len_mid: the last bin has another width, or the edges disagree.
  no_mid <- without_grid(inputs$data, "len_mid")
  wide <- no_mid
  wide$len_upper[wide$n_len] <- wide$len_upper[wide$n_len] + 10
  refused(wide, "`len_upper` is not the uniform grid")
  long <- no_mid
  long$len_upper <- c(long$len_upper, 100)
  refused(long, "`len_upper` is not the uniform grid")
  # Only one edge vector.
  refused(shift(without_grid(inputs$data, c("len_upper", "len_mid")), "len_lower"),
          "`len_lower` is not the uniform grid")
  # A right len_mid with other edges.
  refused(shift(shift(inputs$data, "len_lower"), "len_upper"),
          "`len_lower` and `len_upper` are not the uniform grid")
  # Fields that define no grid, with and without the vectors.
  bare <- without_grid(inputs$data)
  for (field in c("len_bin_start", "len_bin_width", "n_len")) {
    refused(without_grid(bare, field), sprintf("`%s` is missing or not valid", field))
  }
  refused(without_grid(inputs$data, "n_len"), "`n_len` is missing or not valid")
  for (bad in list(list(len_bin_width = 0), list(len_bin_width = "5"),
                   list(len_bin_start = NA_real_), list(n_len = 2.5), list(n_len = c(17, 17)))) {
    refused(utils::modifyList(bare, bad), sprintf("`%s` is missing or not valid", names(bad)))
  }
  # Part of the uniform grid is imported, and the record keeps the list as given.
  cfg <- import(no_mid)
  setup <- suppressWarnings(suppressMessages(opal_setup(cfg)))
  expect_identical(setup$inputs$data, no_mid)
})

test_that("opal_setup() reports a missing length grid", {
  dat <- opal_data(
    catch = data.frame(fleet = "f1", year = 2001:2005, value = 100, units = "t"),
    indices = data.frame(index = "idx1", fleet = "f1", year = 2001:2005, month = 6,
                         value = c(1, 0.9, 1.1, 1, 0.95), sd_log = 0.2))
  bio <- biology(
    natural_mortality = 0.2, growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 5),
    growth_cv = c(0.1, 0.1), maturity = data.frame(age = 1:5, value = c(0, 0.5, 1, 1, 1)),
    length_weight = c(a = 1e-5, b = 3), steepness = 0.8,
    weight = data.frame(age = 1:5, value = 1:5), n_age = 5)
  at_length <- suppressMessages(opal_config(dat, dt = 1, catch_method = "harvest_rate",
                                            biology = bio))
  at_age <- suppressMessages(form(at_length, "selectivity_age", form = "logistic"))
  expect_s3_class(setup_quiet(at_age), "opal_setup")
  no_grid <- function(cfg) {
    cfg$settings <- cfg$settings[!cfg$settings$setting %in%
                                   c("length_bin_start", "length_bin_width", "length_bin_count"), ]
    cfg
  }
  # Nothing of this model is at length: it needs no grid (#298), but the 0.2.0
  # engine does.
  expect_s3_class(setup_quiet(no_grid(at_age)), "opal_setup")
  # The adapter's own error is classed too.
  expect_error(opal:::.opal_setup_inputs(no_grid(at_age)), class = "opal_data_length_grid")
  # With selectivity at length, its check reports the missing grid, once,
  # whatever the form.
  double <- suppressMessages(form(at_length, "selectivity_length", form = "double_normal"))
  for (cfg in list(at_length, double)) {
    err <- setup_error(no_grid(cfg))
    expect_s3_class(err, "opal_setup_selectivity_no_grid")
    expect_false(inherits(err, "opal_setup_length_grid_missing"))
  }
})

test_that("a stored object without the grid builds after it is read back", {
  inputs <- opaka_quickstart_inputs()
  objective <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))$build$objective
  # As an earlier version stored it: not built, and without the grid.
  stored <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  stored$data <- without_grid(stored$data)
  stored$identity <- opal:::.opal_obj_identity(stored)
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(stored, file)
  read <- opal_read(file)
  expect_false(any(grid_names %in% names(read$data)))
  runtime <- opal_rtmb(read)
  expect_equal(as.numeric(runtime$fn(runtime$par)), objective, tolerance = 1e-10)
  built <- opal_build(read)
  expect_true(all(grid_names %in% names(built$data)))
  expect_equal(built$build$objective, objective, tolerance = 1e-10)
  expect_equal(opal_read(file, rebuild = TRUE)$build$objective, objective, tolerance = 1e-10)
})

test_that("a stored object that defines no grid is a classed error when it is built", {
  inputs <- opaka_quickstart_inputs()
  stored <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  stored$data <- without_grid(stored$data, c(grid_names, "len_bin_width"))
  stored$identity <- opal:::.opal_obj_identity(stored)
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(stored, file)
  read <- opal_read(file)
  err <- expect_error(opal_build(read), class = "opal_data_length_grid")
  expect_match(conditionMessage(err), "`len_bin_width`, from which", fixed = TRUE)
})

test_that("a list that defines no grid is a classed error naming the fields", {
  inputs <- opaka_quickstart_inputs()
  bare <- without_grid(inputs$data)
  no_width <- without_grid(bare, "len_bin_width")
  err <- expect_error(opal_obj(no_width, inputs$parameters, inputs$map),
                      class = "opal_data_length_grid")
  expect_match(conditionMessage(err), "no `len_lower`, `len_upper` and `len_mid`", fixed = TRUE)
  expect_match(conditionMessage(err), "and `len_bin_width`, from which", fixed = TRUE)
  expect_match(conditionMessage(err), "prep_lf_data()", fixed = TRUE)
  none <- without_grid(bare, c("len_bin_start", "len_bin_width", "n_len"))
  err <- expect_error(opal_obj(none, inputs$parameters, inputs$map),
                      class = "opal_data_length_grid")
  expect_match(conditionMessage(err), "`len_bin_start`, `len_bin_width` and `n_len`, from which",
               fixed = TRUE)
  x <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  expect_error(opal_update(x, data = no_width), class = "opal_data_length_grid")
  for (bad in list(list(len_bin_width = 0), list(len_bin_start = NA_real_),
                   list(n_len = 2.5), list(n_len = c(17, 17)))) {
    expect_error(opal_obj(utils::modifyList(bare, bad), inputs$parameters, inputs$map),
                 class = "opal_data_length_grid", label = names(bad))
  }
})

test_that("a grid with some of its vectors is completed when they agree, else refused", {
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  for (drop in list("len_lower", "len_upper", "len_mid", c("len_lower", "len_upper"),
                    c("len_upper", "len_mid"), c("len_lower", "len_mid"))) {
    x <- opal_obj(without_grid(data, drop), inputs$parameters, inputs$map)
    expect_equal(x$data[grid_names], data[grid_names], tolerance = 1e-12,
                 label = paste("without", paste(drop, collapse = ", ")))
  }
  # Both edges define the bins, uniform or not: the engine can run on such a
  # list (it reads the midpoints only for some models), so it is kept.
  uneven <- without_grid(data, "len_mid")
  n <- length(uneven$len_upper)
  uneven$len_upper[n] <- uneven$len_upper[n] + 10
  x <- opal_obj(uneven, inputs$parameters, inputs$map)
  expect_identical(x$data[c("len_lower", "len_upper")], uneven[c("len_lower", "len_upper")])
  expect_equal(x$data$len_mid, (uneven$len_lower + uneven$len_upper) / 2)
  # One edge off the uniform grid does not define the other.
  off <- without_grid(data, c("len_upper", "len_mid"))
  off$len_lower <- off$len_lower + 1
  err <- expect_error(opal_obj(off, inputs$parameters, inputs$map),
                      class = "opal_data_length_grid")
  expect_match(conditionMessage(err),
               "no `len_upper` and `len_mid`, and its `len_lower` is not on the uniform grid",
               fixed = TRUE)
})

test_that("a list without len_mid whose edges do not agree is left as it is, and still builds", {
  inputs <- opal_example_inputs()
  data <- inputs$data
  # Weight and selectivity at age are supplied: the model never reads len_mid.
  # (The length compositions read n_len, so they are switched off.)
  data$lf_switch <- 0L
  data$weight <- c(1, 2, 3, 4, 5)
  expect_false(is.null(data$sel_fa_external))
  complete <- opal_build(opal_obj(data, inputs$parameters, inputs$map))$build$objective
  long_upper <- without_grid(data, "len_mid")
  long_upper$len_upper <- c(long_upper$len_upper, 100)
  other_n_len <- without_grid(data, "len_mid")
  other_n_len$n_len <- other_n_len$n_len + 1L
  for (given in list(long_upper, other_n_len)) {
    x <- opal_build(opal_obj(given, inputs$parameters, inputs$map))
    expect_identical(x$data, given)
    expect_equal(x$build$objective, complete, tolerance = 1e-12)
    # The same data again change nothing.
    expect_identical(opal_update(x, data = given)$build, x$build)
  }
})

test_that("a list without len_mid whose n_len is not usable is left as it is", {
  inputs <- opal_example_inputs()
  data <- without_grid(inputs$data, "len_mid")
  # Not a number of bins; the last is refused later, as it always was.
  for (n_len in list(numeric(0), NA_real_, c(3, 3), list(3L), "3", identity)) {
    data["n_len"] <- list(n_len)
    expect_identical(opal:::.opal_fill_length_grid(data), data)
  }
  # Such a list builds when the model reads neither len_mid nor n_len.
  data$lf_switch <- 0L
  data$weight <- c(1, 2, 3, 4, 5)
  data["n_len"] <- list("3")
  x <- opal_build(opal_obj(data, inputs$parameters, inputs$map))
  expect_identical(x$data, data)
  expect_true(is.finite(x$build$objective))
})

test_that("a list whose len_mid cannot be worked out is refused when the model reads it (#409)", {
  example <- opal_example_inputs()
  inputs <- opaka_quickstart_inputs()
  # A variable of that name, which R would find: opal's functions look in the workspace last.
  before <- get0("len_mid", envir = globalenv(), inherits = FALSE)
  withr::defer(if (is.null(before)) rm("len_mid", envir = globalenv()) else
    assign("len_mid", before, envir = globalenv()))
  assign("len_mid", inputs$data$len_mid + 3, envir = globalenv())
  damaged <- function(data) {
    data <- without_grid(data, "len_mid")
    data$n_len <- as.character(data$n_len)
    data
  }
  refused <- function(expr) expect_error(expr, "no `len_mid`", class = "opal_data_length_grid")
  # Weight and selectivity at length.
  bad <- damaged(inputs$data)
  refused(opal_obj(bad, inputs$parameters, inputs$map))
  good <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  refused(opal_update(good, data = bad))
  # A stored object, or one changed by hand.
  stored <- good
  stored$data <- bad
  refused(opal_build(opal:::.opal_obj_seal(stored)))

  # One use is enough: weight at length, or one fleet with selectivity at length.
  data <- damaged(example$data)
  data$lf_switch <- 0L
  expect_false("weight" %in% names(data))
  refused(opal_obj(data, example$parameters, example$map))
  data$weight <- c(1, 2, 3, 4, 5)
  expect_s3_class(opal_obj(data, example$parameters, example$map), "opal_obj")
  data["sel_fa_external"] <- NULL
  refused(opal_obj(data, example$parameters, example$map))
  data$sel_basis_f <- c(2L, 1L)
  refused(opal_obj(data, example$parameters, example$map))
  # Everything at age: the model reads no length.
  data$sel_basis_f <- c(2L, 2L)
  x <- opal_build(opal_obj(data, example$parameters, example$map))
  expect_null(x$data$len_mid)
  whole <- example$data
  whole[c("lf_switch", "weight", "sel_basis_f")] <- data[c("lf_switch", "weight", "sel_basis_f")]
  whole["sel_fa_external"] <- NULL
  expect_identical(x$build$objective,
                   opal_build(opal_obj(whole, example$parameters, example$map))$build$objective)
  # `sel_basis_f` is read as get_selectivity() reads it, by the start of a longer name.
  names(data)[names(data) == "sel_basis_f"] <- "sel_basis_fleet"
  expect_identical(opal_build(opal_obj(data, example$parameters, example$map))$build$objective,
                   x$build$objective)
})

test_that("weight and selectivity at age among the parameters need no len_mid (#409)", {
  example <- opal_example_inputs()
  whole <- example$data
  whole$lf_switch <- 0L
  data <- without_grid(whole, "len_mid")
  data$n_len <- as.character(data$n_len)
  parameters <- example$parameters
  map <- example$map
  parameters$weight <- c(1, 2, 3, 4, 5)
  map$weight <- factor(rep(NA, 5))
  whole$weight <- parameters$weight
  want <- opal_build(opal_obj(whole, example$parameters, example$map))$build$objective
  x <- opal_build(opal_obj(data, parameters, map))
  expect_equal(x$build$objective, want, tolerance = 1e-12)
  # An older fit of such a model is rebuilt.
  tape <- RTMB::MakeADFun(opal:::cmb(opal_model, data), parameters, map = map, silent = TRUE)
  fit <- suppressWarnings(suppressMessages(opal_fit(data, tape, list(
    par = tape$par, objective = as.numeric(tape$fn(tape$par)), convergence = 0L))))
  rebuilt <- suppressWarnings(rebuild_opal_object(fit, cache = FALSE, silent = TRUE))
  expect_equal(as.numeric(rebuilt$fn(tape$par)), want, tolerance = 1e-12)
  refused <- function(expr) expect_error(expr, class = "opal_data_length_grid")
  refused(opal_update(x, parameters = example$parameters, map = example$map))
  # Selectivity at age as well.
  parameters$sel_fa_external <- data$sel_fa_external
  map$sel_fa_external <- factor(rep(NA, length(data$sel_fa_external)))
  data["sel_fa_external"] <- NULL
  expect_equal(opal_build(opal_obj(data, parameters, map))$build$objective, want,
               tolerance = 1e-12)
  parameters$sel_fa_external <- NULL
  map$sel_fa_external <- NULL
  refused(opal_obj(data, parameters, map))
  # The data list and the parameters changed together.
  good <- opal_obj(example$data, example$parameters, example$map)
  data$sel_fa_external <- example$data$sel_fa_external
  expect_s3_class(opal_update(good, data = data, parameters = parameters, map = map), "opal_obj")
})

test_that("a stored object without a usable len_mid stops before anything else (#409)", {
  inputs <- opaka_quickstart_inputs()
  damaged <- function(x) {
    x$data <- without_grid(x$data, "len_mid")
    x$data$n_len <- as.character(x$data$n_len)
    opal:::.opal_obj_seal(x)
  }
  # No parameters yet: the list is reported, not the parameters.
  expect_error(opal_build(damaged(opal_obj(inputs$data))), class = "opal_data_length_grid")
  # A profile stops; it does not return a table of failed points.
  x <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  runtime <- opal_rtmb(x)
  fit <- opal_attach_fit(x, list(par = runtime$par, convergence = 0L,
                                 objective = as.numeric(runtime$fn(runtime$par))), check = FALSE)
  expect_error(opal_profile(damaged(fit), "log_B0", runtime$par[["log_B0"]] + c(-0.1, 0.1)),
               class = "opal_data_length_grid")
})

test_that("an older saved fit without a usable len_mid is not rebuilt (#409)", {
  # "portable": the file was written under another R version than some check jobs run.
  fit <- suppressWarnings(read_opal_fit(
    system.file("extdata", "opaka_quickstart_fit.rds", package = "opal"), rebuild = FALSE,
    integrity = "portable"))
  before <- get0("len_mid", envir = globalenv(), inherits = FALSE)
  withr::defer(if (is.null(before)) rm("len_mid", envir = globalenv()) else
    assign("len_mid", before, envir = globalenv()))
  # The list's own values: without the check the objective would even be right.
  assign("len_mid", fit$data$len_mid, envir = globalenv())
  fit$data$len_mid <- NULL
  fit$data$n_len <- as.character(fit$data$n_len)
  # As if it had been fitted with this list.
  fit$runtime_id <- opal:::.opal_fit_runtime_id(fit)
  expect_error(suppressWarnings(rebuild_opal_object(fit, strict = FALSE)),
               "has to be made again", class = "opal_data_length_grid")
})

test_that("an older saved fit whose grid can be worked out is still rebuilt (#409)", {
  # "portable": the file was written under another R version than some check jobs run.
  fit <- suppressWarnings(read_opal_fit(
    system.file("extdata", "opaka_quickstart_fit.rds", package = "opal"), rebuild = FALSE,
    integrity = "portable"))
  for (drop in list("len_mid", grid_names)) {
    lacking <- fit
    lacking$data <- without_grid(fit$data, drop)
    lacking$runtime_id <- opal:::.opal_fit_runtime_id(lacking)
    # Compares with the stored objective itself.
    object <- suppressWarnings(rebuild_opal_object(lacking, cache = FALSE))
    expect_equal(object$fn(fit$fit$opt$par), fit$fit$opt$objective, tolerance = 1e-8)
    expect_s3_class(suppressWarnings(opal_from_fit(lacking)), "opal_obj")
  }
})

test_that("filling len_mid clears a stored fit made without it", {
  inputs <- opal_example_inputs()
  data <- inputs$data
  data$lf_switch <- 0L
  data$weight <- c(1, 2, 3, 4, 5)
  x <- opal_obj(data, inputs$parameters, inputs$map)
  runtime <- opal_rtmb(x)
  x <- opal_attach_fit(x, list(par = runtime$par, objective = runtime$fn(runtime$par),
                               convergence = 0L), check = FALSE)
  # As an earlier version stored it: fitted without len_mid.
  x$data <- without_grid(x$data, "len_mid")
  x$identity <- opal:::.opal_obj_identity(x)
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  read <- opal_read(file)
  expect_false("len_mid" %in% names(read$data))
  # Other changes keep the fit.
  expect_identical(opal_update(read, metadata = list(label = "a"))$fit, x$fit)
  updated <- opal_update(read, data = read$data)
  expect_identical(updated$data$len_mid, data$len_mid)
  expect_false(is.null(read$fit$opt))
  expect_null(updated$fit$opt)
  expect_null(updated$build)
})

test_that("a complete grid is neither checked nor changed", {
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  # Not the uniform grid of len_bin_start, len_bin_width and n_len.
  data$len_lower <- data$len_lower + 1
  x <- opal_obj(data, inputs$parameters, inputs$map)
  expect_identical(x$data[grid_names], data[grid_names])
  # The objective of the list as given, without the staged workflow.
  direct <- RTMB::MakeADFun(cmb(opal_model, data), inputs$parameters, map = inputs$map,
                            silent = TRUE)
  expect_equal(opal_build(x)$build$objective, as.numeric(direct$fn(direct$par)),
               tolerance = 1e-10)
  updated <- opal_update(opal_obj(inputs$data, inputs$parameters, inputs$map), data = data)
  expect_identical(updated$data[grid_names], data[grid_names])
})

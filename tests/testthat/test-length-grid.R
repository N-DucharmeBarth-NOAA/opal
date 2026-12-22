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

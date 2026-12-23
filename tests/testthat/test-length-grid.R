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

test_that("a grid with some of its vectors is completed when they agree, else refused by the build", {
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
  x <- opal_obj(off, inputs$parameters, inputs$map)
  expect_identical(x$data, off)
  err <- expect_error(opal_build(x), class = "opal_data_length_grid")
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

test_that("a list that defines no grid is accepted, and a classed error when it is built", {
  # opal 0.2.3 accepted such an object too, and failed when it was built.
  inputs <- opaka_quickstart_inputs()
  bare <- without_grid(inputs$data)
  no_width <- without_grid(bare, "len_bin_width")
  x <- opal_obj(no_width, inputs$parameters, inputs$map)
  expect_identical(x$data, no_width)
  err <- expect_error(opal_build(x), class = "opal_data_length_grid")
  expect_match(conditionMessage(err), "no `len_lower`, `len_upper` and `len_mid`", fixed = TRUE)
  expect_match(conditionMessage(err), "and `len_bin_width`, from which", fixed = TRUE)
  expect_match(conditionMessage(err), "prep_lf_data()", fixed = TRUE)
  expect_error(suppressWarnings(opal_fit(x)), class = "opal_data_length_grid")
  none <- without_grid(bare, c("len_bin_start", "len_bin_width", "n_len"))
  err <- expect_error(opal_build(opal_obj(none, inputs$parameters, inputs$map)),
                      class = "opal_data_length_grid")
  expect_match(conditionMessage(err), "`len_bin_start`, `len_bin_width` and `n_len`, from which",
               fixed = TRUE)
  y <- opal_update(opal_obj(inputs$data, inputs$parameters, inputs$map), data = no_width)
  expect_identical(y$data, no_width)
  expect_error(opal_build(y), class = "opal_data_length_grid")
  for (bad in list(list(len_bin_width = 0), list(len_bin_start = NA_real_),
                   list(n_len = 2.5), list(n_len = c(17, 17)))) {
    x <- opal_obj(utils::modifyList(bare, bad), inputs$parameters, inputs$map)
    expect_error(opal_build(x), class = "opal_data_length_grid", label = names(bad))
  }
})

# The value of `code` and the texts of its warnings about the workspace.
workspace_warnings <- function(code) {
  warned <- character()
  value <- withCallingHandlers(code, opal_data_length_grid_workspace = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warned = warned)
}

test_that("vectors in the workspace are used as before, with a warning at the build", {
  # The engine reads a vector missing from the list from the workspace.
  skip_if(any(vapply(grid_names, exists, logical(1), envir = globalenv())))
  inputs <- opaka_quickstart_inputs()
  bare <- without_grid(inputs$data)
  shifted <- inputs$data
  shifted$len_upper[shifted$n_len] <- shifted$len_upper[shifted$n_len] + 10
  expected <- opal_build(opal_obj(shifted, inputs$parameters, inputs$map))$build$objective
  withr::defer(rm(list = grid_names, envir = globalenv()))
  for (name in grid_names) assign(name, shifted[[name]], envir = globalenv())
  x <- opal_obj(bare, inputs$parameters, inputs$map)
  expect_identical(x$data, bare)
  built <- workspace_warnings(opal_build(x))
  expect_length(built$warned, 1L)
  expect_match(built$warned, "no `len_lower`, `len_upper` and `len_mid`, so the model reads them from your workspace",
               fixed = TRUE)
  expect_equal(built$value$build$objective, expected, tolerance = 1e-12)
})

test_that("midpoints from the workspace are used as before, with a warning too", {
  skip_if(any(vapply(grid_names, exists, logical(1), envir = globalenv())))
  inputs <- opaka_quickstart_inputs()
  shifted <- inputs$data
  shifted$len_mid <- shifted$len_mid + 3
  expected <- opal_build(opal_obj(shifted, inputs$parameters, inputs$map))$build$objective
  withr::defer(rm(list = "len_mid", envir = globalenv()))
  assign("len_mid", shifted$len_mid, envir = globalenv())
  x <- opal_obj(without_grid(inputs$data, "len_mid"), inputs$parameters, inputs$map)
  built <- workspace_warnings(opal_build(x))
  expect_length(built$warned, 1L)
  expect_match(built$warned, "no `len_mid`, so the model may read it from your workspace", fixed = TRUE)
  expect_equal(built$value$build$objective, expected, tolerance = 1e-12)
})

test_that("the workspace warning is not given where the model does not use the workspace", {
  skip_if(any(vapply(grid_names, exists, logical(1), envir = globalenv())))
  inputs <- opaka_quickstart_inputs()
  complete <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))$build$objective
  withr::defer(rm(list = grid_names, envir = globalenv()))
  for (name in grid_names) assign(name, inputs$data[[name]] + 3, envir = globalenv())
  # An element that is NULL is not looked up in the workspace: it is filled.
  for (name in grid_names) {
    data <- inputs$data
    data[name] <- list(NULL)
    built <- workspace_warnings(opal_build(opal_obj(data, inputs$parameters, inputs$map)))
    expect_length(built$warned, 0L)
    expect_equal(built$value$build$objective, complete, tolerance = 1e-12)
  }
  # A complete list ignores the workspace.
  built <- workspace_warnings(opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map)))
  expect_length(built$warned, 0L)
  # One edge in the workspace is not used: the whole grid is filled, also for
  # an object that is built already but was stored without it.
  rm(list = c("len_lower", "len_mid"), envir = globalenv())
  x <- opal_obj(without_grid(inputs$data), inputs$parameters, inputs$map)
  x <- workspace_warnings(opal_build(x))
  expect_length(x$warned, 0L)
  x$value$data <- without_grid(x$value$data)
  x$value$identity <- opal:::.opal_obj_identity(x$value)
  again <- workspace_warnings(opal_build(x$value))
  expect_length(again$warned, 0L)
  expect_null(again$value$data$len_lower)
  assign("len_lower", inputs$data$len_lower, envir = globalenv())
  # Edges in the workspace without midpoints: the build fails, as before.
  x <- opal_obj(without_grid(inputs$data), inputs$parameters, inputs$map)
  failed <- workspace_warnings(try(opal_build(x), silent = TRUE))
  expect_s3_class(failed$value, "try-error")
  expect_match(failed$value, "len_mid")
  expect_length(failed$warned, 0L)
  assign("len_mid", inputs$data$len_mid, envir = globalenv())  # for the clean-up
})

test_that("a fit with the user's own optimiser gives the workspace warning once", {
  skip_if(any(vapply(grid_names, exists, logical(1), envir = globalenv())))
  small <- small_opal_object(FALSE)
  withr::defer(rm(list = grid_names, envir = globalenv()))
  for (name in grid_names) assign(name, small$data[[name]], envir = globalenv())
  optimise <- function(x) {
    object <- opal_rtmb(x, fresh = TRUE)
    stats::nlminb(object$par, object$fn, object$gr)
  }
  for (absent in list(grid_names, "len_mid")) {
    x <- opal_obj(without_grid(small$data, absent), small$parameters, small$map)
    route <- workspace_warnings(opal_attach_fit(x, optimise(x), check = FALSE))
    expect_length(route$warned, 1L)
    # The fit is a built object: attaching to it again says nothing.
    again <- workspace_warnings(opal_attach_fit(route$value, route$value$fit$opt, check = FALSE))
    expect_length(again$warned, 0L)
    # opal_build() has warned.
    built <- workspace_warnings(opal_build(x))
    expect_length(built$warned, 1L)
    attached <- workspace_warnings(opal_attach_fit(built$value, optimise(built$value), check = FALSE))
    expect_length(attached$warned, 0L)
  }
})

test_that("the workspace warning comes once per call", {
  skip_if(any(vapply(grid_names, exists, logical(1), envir = globalenv())))
  small <- small_opal_object(FALSE)
  withr::defer(rm(list = grid_names, envir = globalenv()))
  for (name in grid_names) assign(name, small$data[[name]], envir = globalenv())
  # A free second parameter, so that each profile point is a fit.
  map <- small$map
  map$log_L1 <- NULL
  parameters <- small$parameters
  data <- small$data
  data$priors <- list(log_L1 = list(type = "normal", par1 = parameters$log_L1, par2 = 0.1,
                                    index = which(names(parameters) == "log_L1")))
  x <- opal_obj(without_grid(data), parameters, map)
  count <- function(code) length(suppressMessages(workspace_warnings(code))$warned)
  run <- suppressMessages(workspace_warnings(opal_fit(x, check = FALSE)))
  expect_length(run$warned, 1L)
  fit <- run$value
  B0 <- fit$parameters$log_B0
  expect_identical(count(opal_profile(fit, "log_B0", B0 + c(-0.1, 0, 0.1))), 1L)
  expect_identical(count(opal_grid(fit, list(a = list(), b = list()))), 1L)
  starts <- suppressWarnings(opal_jitter(fit, 2L, seed = 1L))
  expect_identical(count(opal_multistart(fit, starts)), 1L)
  expect_identical(count(opal_mcmc(fit, sampler = mock_opal_sampler, seed = 1L, check = FALSE)), 1L)
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(fit, file)
  expect_identical(count(opal_read(file, rebuild = TRUE)), 1L)
})

test_that("an object's own data given again keep a fit stored without len_mid", {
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
  expect_identical(opal_update(read, metadata = list(label = "a"))$fit, x$fit)
  updated <- opal_update(read, data = read$data)
  expect_identical(updated$data, read$data)
  expect_identical(updated$fit, x$fit)
})

test_that("converting a legacy fit gives the workspace warning once, a plot of it does not", {
  skip_if(any(vapply(grid_names, exists, logical(1), envir = globalenv())))
  small <- small_opal_object(FALSE)
  withr::defer(rm(list = grid_names, envir = globalenv()))
  for (name in grid_names) assign(name, small$data[[name]], envir = globalenv())
  fitted <- suppressWarnings(opal_fit(opal_obj(without_grid(small$data), small$parameters, small$map),
                                      check = FALSE))
  legacy <- opal_fit(fitted$data, opal_rtmb(fitted, fresh = TRUE), fitted$fit$opt,
                     bounds = fitted$bounds)
  old <- withr::local_tempfile(fileext = ".rds")
  save_opal_fit(legacy, old)
  new <- withr::local_tempfile(fileext = ".rds")
  for (call in list(function() opal_from_fit(legacy), function() opal_read(old),
                    function() opal_read(old, rebuild = TRUE), function() opal_save(legacy, new),
                    function() opal_read(new, rebuild = TRUE))) {
    expect_length(workspace_warnings(call())$warned, 1L)
  }
  expect_length(workspace_warnings(opal_read(new))$warned, 0L)
  expect_length(workspace_warnings(plot_catch(legacy))$warned, 0L)
  expect_length(workspace_warnings(.opal_projection_input(legacy, uncertainty = "mvn"))$warned, 1L)
  # With the grid in the list there is nothing to say.
  data <- small$data
  complete <- opal_fit(data, opal_rtmb(fitted, fresh = TRUE), fitted$fit$opt, bounds = fitted$bounds)
  expect_length(workspace_warnings(opal_from_fit(complete))$warned, 0L)
})

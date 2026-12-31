# The inputs of the new engine, records part (#298; dev/ENGINE-SPEC.md sections 3.1, 3.2 and
# 3.4): events, removals, settlement, accumulators, index and composition records and the
# observations. The adapter's inputs for the 0.2.0 engine are an independent way to most of
# them. The small models are in helper-engine-inputs.R.

engine_set <- function(cfg, name, value) {
  k <- which(cfg$settings$setting == name)
  if (length(k)) {
    cfg$settings$value[[k]] <- value
  } else {
    row <- cfg$settings[1, ]
    row$setting <- name
    row$value <- list(value)
    cfg$settings <- rbind(cfg$settings, row)
  }
  cfg
}

# R10 and R11: every step runs from 0 to 1 without gaps, in the order of the specification.
expect_ordered_events <- function(e) {
  v <- e$events
  n <- nrow(e$steps)
  expect_identical(v$event, seq_len(nrow(v)))
  expect_false(is.unsorted(v$step * 10 + v$fraction))
  expect_identical(as.list(v[1, c("step", "fraction", "kind", "ref")]),
                   list(step = 0L, fraction = 1, kind = "spawning", ref = 1L))
  expect_identical(v$kind[nrow(v)], "terminal")
  survival <- v[v$kind == "survival", ]
  first <- !duplicated(survival$step)
  final <- c(first[-1], TRUE)
  expect_identical(survival$step[first], seq_len(n))
  expect_true(all(survival$fraction[first] == 0) && all(survival$fraction_end[final] == 1))
  expect_identical(survival$fraction[!first], survival$fraction_end[!final])
  last <- v[v$fraction == 1 & v$step > 0 & v$kind != "terminal", ]
  expect_identical(last$kind, rep(c("ageing", "spawning", "settlement"), n))
  within <- v[v$fraction < 1, ]
  rank <- match(within$kind, c("settlement", "spawning", "index", "snapshot", "removal", "survival"))
  expect_false(is.unsorted((within$step + within$fraction) * 100 + rank))
  expect_identical(!is.na(v$fished), v$kind == "survival")
  expect_identical(is.na(v$biology), v$kind %in% c("ageing", "settlement", "terminal"))
}

# Compares the records with the adapter's inputs, field by field.
expect_equal_adapter_records <- function(cfg, tolerance = 1e-12) {
  e <- engine_quiet(.opal_engine_inputs(cfg))
  expect_ordered_events(e)
  ctx <- NULL
  data <- engine_quiet(.opal_setup_inputs(cfg, on_context = function(x) ctx <<- x))$data
  if (!is.null(data$lf_n) && is.null(data$lf_scheme)) {
    # Data prepared without schemes (io_yft) are on the model's own bins.
    data$lf_scheme <- rep(1L, length(data$lf_n))
    data$lf_nbins_i <- rep(data$n_len, length(data$lf_n))
    data$lf_scheme_edges <- list(c(data$len_lower, data$len_upper[data$n_len]))
    data$lf_rebin_s <- list(diag(data$n_len))
  }
  close <- function(x, y, label) {
    expect_equal(as.numeric(x), as.numeric(y), tolerance = tolerance, label = label)
  }
  step_of <- function(event) e$events$step[event]
  selectivity <- function(fleet, step) .opal_engine_selectivity_at(e, fleet, step)

  # Catch.
  r <- e$removals
  catch <- array(0, dim(data$catch_obs_ysf))
  catch[cbind(step_of(r$event), 1L, match(r$fleet, ctx$fleets))] <- r$catch
  old <- data$catch_obs_ysf
  old[seq_len(nrow(old)) < data$first_yr_catch - data$first_yr + 1, , ] <- 0
  old[old < 0] <- 0
  close(catch, old, "catch")
  expect_true(all(r$catch > 0))
  expect_identical(r$in_weight, data$catch_units_f[match(r$fleet, ctx$fleets)] == 1)
  expect_identical(r$selectivity, selectivity(r$fleet, step_of(r$event)))

  # Indices: 0.2.0's rows in order of index and time.
  i <- e$index_records
  if (nrow(i)) {
    expect_identical(e$events$ref[i$event], i$obs)
    cpue <- as.data.frame(data$cpue_data)
    cpue$index <- cpue$index %||% rep(1L, nrow(cpue))
    split <- ctx$index_split
    used <- cfg$likelihood$target[cfg$likelihood$component == "index" & cfg$likelihood$use]
    cpue <- cpue[split$index[cpue$index] %in% used, ]
    cpue <- cpue[order(split$index[cpue$index], cpue$ts, method = "radix"), ]
    k <- order(i$index, step_of(i$event), method = "radix")
    expect_identical(i$index[k], split$index[cpue$index])
    expect_identical(step_of(i$event)[k], as.integer(cpue$ts))
    close(e$index_obs[i$obs][k], log(cpue$value), "index_obs")
    close(i$sd_log[k], cpue$se, "sd_log")
    expect_identical(i$in_weight[k], cpue$units == 1)
    expect_identical(i$selectivity[k], selectivity(ctx$fleets[cpue$fishery], as.integer(cpue$ts)))
    expect_identical(cfg$data$indices$index[i$row], i$index)
    close(cfg$data$indices$value[i$row], exp(e$index_obs[i$obs]), "row")
    expect_identical(i$creep_step[k], unlist(lapply(rle(i$index[k])$lengths, seq_len)) - 1L)
  }

  # Compositions.
  records <- e$composition_records
  accumulators <- e$accumulators
  expect_identical(records$record, seq_len(nrow(records)))
  expect_identical(records$obs_end, cumsum(records$obs_end - records$obs_start + 1L))
  expect_identical(length(e$comp_obs), if (nrow(records)) max(records$obs_end) else 0L)
  expect_identical(accumulators$fleet[records$accumulator], records$fleet)
  legacy <- .opal_setting(cfg, "preset") == "legacy"
  tm <- cfg$timing[cfg$timing$process == "composition", ]
  key <- function(target, x) paste(target, x$year, x$month, x$season)
  record_step <- tm$step[match(key(records$fleet, records), key(tm$target, tm))]
  weights <- get_lambdas(data)
  for (type in intersect(c("length", "weight"), records$type)) {
    p <- if (type == "length") "lf" else "wf"
    f <- function(name) data[[paste0(p, "_", name)]]
    s <- records[records$type == type, ]
    step <- record_step[records$type == type]
    # 0.2.0 has the samples by fleet and time; ours are compared in that order.
    n_int <- unlist(f("n_int_fi"))
    fleet <- rep(ctx$fleets[f("fishery_f")], f("n_f"))
    old <- data.frame(fleet = fleet, step = unlist(f("year_fi")), n = unlist(f("n_fi")),
                      n_int = n_int, scheme = f("scheme"), bins = f("nbins_i"))
    old$end <- cumsum(old$bins)
    keep <- data$removal_switch_f[match(old$fleet, ctx$fleets)] == 0 &
      (f("switch") != 3 | old$n_int > 0)
    old <- old[keep, ]
    k <- match(paste(old$fleet, old$step), paste(s$fleet, step))
    expect_identical(sort(k), seq_len(nrow(s)))
    s <- s[k, ]
    rounded <- f("switch") == 3 && legacy
    close(s$n, if (rounded) old$n_int else old$n, "n")
    obs <- f(if (f("switch") == 1) "obs_flat" else if (f("switch") == 2) "obs_prop" else "obs_ints")
    new <- Map(function(a, b) e$comp_obs[a:b], s$obs_start, s$obs_end)
    if (f("switch") == 3 && !legacy) {
      close(vapply(new, sum, 1), s$n, "comp_obs")
    } else {
      given <- Map(function(end, bins) obs[(end - bins + 1L):end], old$end, old$bins)
      expect_identical(lengths(new), lengths(given))
      close(unlist(new), unlist(given), "comp_obs")
    }
    dirichlet <- f("switch") == 2
    expect_identical(s$cells, lapply(new, function(y) if (dirichlet) seq_along(y) else which(y > 0)))
    close(s$log_norm, if (dirichlet) rep(NA, nrow(s)) else
      lgamma(s$n + 1) - vapply(new, function(y) sum(lgamma(y + 1)), 1), "log_norm")
    for (j in which(!duplicated(paste(s$scheme, old$scheme)))) {
      scheme <- e$schemes[[s$scheme[j]]]
      expect_identical(scheme$type, type)
      # 0.2.0 keeps the edges as observed; here those within the tolerance are the grid's.
      expect_lte(max(abs(scheme$edges - f("scheme_edges")[[old$scheme[j]]])),
                 (f("edge_tol") %||% 0) + 1e-12)
      close(scheme$rebin, f("rebin_s")[[old$scheme[j]]], "rebin")
    }
    expect_identical(unique(s$distribution),
                     c("multinomial", "dirichlet", "dirichlet_multinomial")[f("switch")])
    close(s$constant, rep(f("addtocomp"), nrow(s)), "constant")
    close(s$lambda, rep_len(weights[[p]], length(ctx$fleets))[match(s$fleet, ctx$fleets)], "lambda")
    tau <- cfg$parameters[cfg$parameters$parameter == paste0(type, "_comp_theta"), ]
    expect_identical(s$dispersion, if (f("switch") == 1) rep(NA_integer_, nrow(s)) else
      match(s$fleet, sort(tau$target, method = "radix")))
  }
  expect_true(all(records$constant_form == if (legacy) "numbers" else "proportions"))

  # The form of the accumulators, and what adds to them.
  if (legacy) {
    fished <- ctx$fleets[apply(data$catch_obs_ysf, 3, sum) > 0]
    expect_identical(accumulators$form == "catch_weighted", accumulators$fleet %in% fished)
  }
  snapshot <- e$events[e$events$kind == "snapshot", ]
  expect_identical(snapshot$ref, which(accumulators$form == "snapshot"))
  added <- split(c(snapshot$event, r$event),
                 factor(c(snapshot$ref, r$accumulator), accumulators$accumulator))
  some <- lengths(added) > 0L
  expect_identical(is.na(accumulators$open), unname(!some))
  expect_identical(accumulators$open[some], vapply(added[some], min, 1L, USE.NAMES = FALSE))
  expect_identical(accumulators$close[some], vapply(added[some], max, 1L, USE.NAMES = FALSE))
  steps <- unique(data.frame(accumulator = records$accumulator, step = record_step))
  steps <- steps$step[order(steps$accumulator)]
  expect_identical(length(steps), nrow(accumulators))
  snapshot <- accumulators$form == "snapshot"
  expect_identical(is.na(accumulators$selectivity), !snapshot)
  expect_identical(accumulators$selectivity[snapshot], .opal_engine_selectivity_at(
    e, accumulators$fleet[snapshot], steps[snapshot]))
  expect_identical(step_of(accumulators$open[some]), steps[some])
  expect_identical(step_of(accumulators$close[some]), steps[some])

  # Recruitment.
  s <- e$settlement
  expect_identical(s$step, seq_len(nrow(e$steps)))
  expect_identical(e$events$ref[s$event], s$settlement)
  # The recruits come from the spawning output at the same end of step, just before.
  spawning <- e$events[e$events$kind == "spawning", ]
  expect_identical(s$spawning_record, s$step + 1L)
  expect_identical(spawning$event[match(s$spawning_record, spawning$ref)], s$event - 1L)
  close(s$bias_adjustment, data$bias_adj_y %||% rep(1, nrow(s)), "bias_adj_y")
  m <- e$deviation_map
  expect_identical(m$entries$column[s$deviation], s$step)
  expect_identical(m$entries$weight, rep(1, nrow(s)))
  expect_identical(m$r0, rep(0, nrow(s)))
  invisible(e)
}

test_that("the records equal the adapter's for the bundled models", {
  for (model in names(setup_legacy_sources())) {
    e <- expect_equal_adapter_records(setup_legacy_config(model))
    if (model == "opakapaka") expect_identical(nrow(e$events), 466L)
    # Samples in a step without catch: an expected catch of 0, as in 0.2.0 (R18).
    if (model == "io_yft") expect_identical(sum(is.na(e$accumulators$open)), 69L)
  }
  cfg <- engine_quiet(opal_config(
    io_yft_obs, dt = 0.25, catch_method = "harvest_rate", biology = engine_biology(
      growth = c(L1 = 40, L2 = 140, k = 0.4, A1 = 0.25, A2 = 6), n_age = 24)))
  e <- expect_equal_adapter_records(cfg)
  # Under the default preset those samples are snapshots.
  expect_false(anyNA(e$accumulators$open))
  expect_true(all(e$accumulators$form == "snapshot"))
})

test_that("the records equal the adapter's for small models and every distribution", {
  expect_equal_adapter_records(engine_swordfish())
  for (cfg in list(engine_albacore(), engine_albacore(month = NA))) {
    e <- expect_equal_adapter_records(cfg)
    expect_s3_class(setup_quiet(cfg), "opal_setup")
  }
  for (preset in c("default", "legacy")) {
    cfg <- engine_config(preset = preset)
    k <- cfg$likelihood$component == "length_composition"
    for (distribution in c("multinomial", "dirichlet", "dirichlet_multinomial")) {
      cfg$likelihood$distribution[k] <- distribution
      cfg$likelihood$add_to_comp[k] <- 1e-3
      cfg$likelihood$n_cap[k] <- 50
      cfg$likelihood$var_adjust[k] <- c(2, 5)
      cfg$likelihood$lambda[k] <- c(1, 0.5)
      if (distribution != "dirichlet" || preset == "legacy") expect_equal_adapter_records(cfg)
      e <- .opal_engine_inputs(cfg)
      expect_equal(e$composition_records$n[1:2], c(25, 10))
      p <- c(1, 4, 9, 16, 20, 14, 8, 3, 1) / 76
      with <- (p + 1e-3) / (1 + 9e-3)
      # The constant is in the data once; for the default Dirichlet-multinomial not at all, and
      # for the legacy Dirichlet twice (R54).
      expected <- switch(distribution, multinomial = with * 25,
        dirichlet = if (preset == "legacy") (with + 1e-3) / (1 + 9e-3) else with,
        dirichlet_multinomial = if (preset == "default") p * 25 else
          .opal_integerize_composition(with * 25, 25)$counts)
      expect_equal(e$comp_obs[1:9], expected, tolerance = 1e-14)
    }
  }
  # A sample whose n rounds to 0 is skipped only where the counts are rounded.
  cfg$likelihood$var_adjust[k] <- c(2, 1000)
  expect_identical(unique(.opal_engine_inputs(cfg)$composition_records$fleet), "a")
  cfg <- engine_config()
  cfg$likelihood$var_adjust[cfg$likelihood$component == "length_composition"] <- c(2, 1000)
  expect_identical(unique(.opal_engine_inputs(cfg)$composition_records$fleet), c("a", "b"))
})

test_that("data left out of the likelihood have no records", {
  cfg <- engine_config()
  cfg$likelihood$use[cfg$likelihood$component == "length_composition" &
                       cfg$likelihood$target %in% "a"] <- FALSE
  cfg$likelihood$use[cfg$likelihood$component == "index"] <- FALSE
  e <- .opal_engine_inputs(cfg)
  expect_ordered_events(e)
  expect_identical(unique(e$composition_records$fleet), "b")
  expect_identical(nrow(e$index_records), 0L)
  expect_identical(e$index_obs, numeric())
  cfg$likelihood$use <- FALSE
  e <- .opal_engine_inputs(cfg)
  expect_ordered_events(e)
  expect_identical(nrow(e$composition_records), 0L)
  expect_identical(nrow(e$accumulators), 0L)
  expect_identical(e$comp_obs, numeric())
  expect_true(all(is.na(e$removals$accumulator)))
})

test_that("a table without rows has the columns and types of one with rows", {
  types <- function(x) vapply(x, typeof, "")
  tables <- c("events", "removals", "accumulators", "index_records", "composition_records",
              "settlement")
  full <- .opal_engine_inputs(engine_config())
  cfg <- engine_config()
  cfg$likelihood$use <- FALSE
  cfg$data$catch$value <- 0
  empty <- .opal_engine_inputs(cfg)
  for (name in tables) expect_identical(types(empty[[name]]), types(full[[name]]), label = name)
  rows <- vapply(empty[tables], nrow, 1L)
  expect_identical(names(rows)[rows == 0L], tables[2:5])
  expect_identical(empty$schemes, list())
})

test_that("catch: units, first_catch_step and rows without catch", {
  data <- engine_quiet(opal_data(
    fleets = data.frame(fleet = c("tonnes", "fish", "pounds"), type = "fishery",
                        units = c("t", "n", "lb")),
    catch = rbind(data.frame(fleet = "tonnes", year = 2001:2004, value = c(5, 6, 0, 8), units = "t"),
                  data.frame(fleet = "fish", year = 2001:2004, value = 3000, units = "n"),
                  data.frame(fleet = "pounds", year = 2001:2004, value = 2000, units = "lb"))))
  cfg <- engine_config(data = data, length_bins = c(start = 10, width = 10, count = 9))
  cfg <- engine_set(cfg, "first_catch_step", 2L)
  e <- expect_equal_adapter_records(cfg)
  r <- e$removals
  # Numbers in thousands, weight in kg x thousands: tonnes.
  expect_equal(r$catch[r$fleet == "fish"], rep(3, 3))
  expect_equal(r$catch[r$fleet == "pounds"], rep(2000 * 0.45359237 / 1000, 3))
  expect_identical(e$events$step[r$event[r$fleet == "tonnes"]], c(2L, 4L))
  expect_identical(r$in_weight, r$fleet != "fish")
  expect_false("removal" %in% e$events$kind[e$events$step == 1])
})

# Model years ------------------------------------------------------------------------

# The data of engine_data() with model years from October, and the same dates written three
# months later, in years from January. Annual rows cannot be shifted: catch becomes twelve
# monthly rows, and an index or composition row the month of its midpoint.
engine_shifted_data <- function(annual) {
  data <- engine_data(fleets = c("a", "b"), month = if (annual) NA_integer_ else 5L)
  later <- function(d, month) {
    m <- month + 3L
    d$year <- d$year + (m > 12L)
    d$month <- as.integer((m - 1L) %% 12L + 1L)
    d
  }
  tables <- c("fleets", "catch", "indices", "compositions")
  shifted <- lapply(stats::setNames(nm = tables), function(x) data[[x]])
  if (annual) {
    twelfths <- do.call(rbind, lapply(1:12, function(m) {
      d <- later(shifted$catch, m)
      d$value <- d$value / 12
      d
    }))
    shifted$catch <- twelfths
  } else {
    shifted$catch <- later(shifted$catch, shifted$catch$month)
  }
  shifted$indices <- later(shifted$indices, shifted$indices$month)
  month <- shifted$compositions$month
  shifted$compositions <- later(shifted$compositions, ifelse(is.na(month), 7L, month))
  list(october = data, january = engine_quiet(do.call(opal_data, shifted)))
}

test_that("model years from October equal those from January with the dates shifted", {
  for (annual in c(FALSE, TRUE)) {
    data <- engine_shifted_data(annual)
    cfg <- list(
      engine_config(data = data$october, year_start_month = 10L, first_year = 2001, last_year = 2004),
      engine_config(data = data$january, first_year = 2001, last_year = 2004))
    setup <- lapply(cfg, setup_quiet)
    expect_s3_class(setup[[1]], "opal_setup")
    e <- lapply(cfg, .opal_engine_inputs)
    catch <- e[[1]]$removals$catch
    # Annual catch by share of the months: October to December go to the next model year.
    expect_equal(catch, if (annual) c(75, 75, rep(100, 6)) else rep(100, 8))
    for (name in setdiff(names(e[[1]]), c("steps", "index_records", "composition_records"))) {
      expect_equal(e[[1]][[name]], e[[2]][[name]], tolerance = 1e-12, label = name)
    }
    expect_equal(e[[1]]$index_records, e[[2]]$index_records)
    time <- c("year", "month", "season")
    records <- lapply(e, function(x) x$composition_records[setdiff(names(x$composition_records), time)])
    expect_equal(records[[1]], records[[2]])
    # The inputs of 0.2.0, but for the calendar labels it does not use.
    inputs <- lapply(setup, function(s) {
      s$inputs$data$cpue_data[c("year", "month")] <- NULL
      s$inputs
    })
    expect_equal(inputs[[1]], inputs[[2]], tolerance = 1e-12)
    obj <- lapply(setup, function(s) opal_rtmb(engine_quiet(opal_obj(s))))
    at <- obj[[1]]$par + 0.01 * seq_along(obj[[1]]$par)
    expect_equal(obj[[1]]$fn(at), obj[[2]]$fn(at), tolerance = 1e-10)
    expect_equal(as.vector(obj[[1]]$gr(at)), as.vector(obj[[2]]$gr(at)), tolerance = 1e-8)
  }
})

test_that("an annual row belongs to the model year of its midpoint", {
  step <- function(start) {
    cfg <- engine_config(data = engine_data(), year_start_month = start,
                         first_year = 2001, last_year = 2006)
    r <- .opal_engine_inputs(cfg)$composition_records
    tm <- cfg$timing[cfg$timing$process == "composition" & cfg$timing$target == "a", ]
    tm$step[tm$year == 2003]
  }
  # Mid-2003 is in October 2002 to September 2003; on 1 July the year that starts there.
  expect_identical(step(10L), 3L)
  expect_identical(step(7L), 4L)
  expect_identical(step(6L), 4L)
})

# Below setup --------------------------------------------------------------------------

test_that("steps shorter than a year, several partitions and other first ages", {
  quarterly <- engine_config(
    engine_biology(growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 0.25, A2 = 5), n_age = 24),
    engine_data(month = 8L), dt = 0.25)
  e <- expect_equal_adapter_records(quarterly)
  expect_identical(unique(e$events$step[e$events$kind == "removal"]), seq(3L, 19L, by = 4L))
  expect_identical(nrow(e$settlement), 20L)
  cfg <- engine_config()
  one <- .opal_engine_inputs(cfg)
  for (age in c(0, 2)) {
    e <- expect_equal_adapter_records(engine_set(cfg, "min_age", age))
    expect_identical(e$events, one$events)
  }
  cfg$partitions <- cfg$partitions[c(1, 1), ]
  cfg$partitions$partition <- c("p1", "p2")
  cfg$partitions$morph <- c("m1", "m2")
  e <- .opal_engine_inputs(cfg)
  for (name in c("events", "removals", "accumulators", "index_records", "composition_records",
                 "settlement")) {
    expect_identical(e[[name]], one[[name]], label = name)
  }
})

test_that("the biology of an event is that of its step", {
  cfg <- engine_config()
  v <- cfg$versions[cfg$versions$quantity == "natural_mortality", ]
  v$version <- "late"
  cfg$versions <- rbind(cfg$versions, v)
  p <- cfg$parameters[cfg$parameters$quantity == "natural_mortality", ]
  p$version <- "late"
  cfg$parameters <- rbind(cfg$parameters, p)
  m <- cfg$version_map[cfg$version_map$quantity == "natural_mortality", ][c(1, 1), ]
  m$version <- "late"
  m$step <- 4:5
  cfg$version_map <- rbind(cfg$version_map, m)
  e <- .opal_engine_inputs(cfg)
  has <- !is.na(e$events$biology)
  expect_identical(e$events$biology[has], ifelse(e$events$step[has] >= 4, 2L, 1L))
  expect_identical(e$composition_records$biology, rep(c(1L, 1L, 1L, 2L, 2L), each = 2))
})

test_that("a snapshot has the selectivity of its own step", {
  late <- c(60, 10, 0, 0, 0, 0)
  e <- .opal_engine_inputs(engine_late("selectivity_length", late, name = "a"))
  version <- which(e$versions$quantity == "selectivity_length" & e$versions$name == "late")
  a <- e$accumulators[e$accumulators$fleet == "a", ]
  expect_identical(a$form, rep("snapshot", 5))
  expect_identical(engine_selectivity_version(e, a$selectivity) == version,
                   c(FALSE, FALSE, TRUE, TRUE, TRUE))
})

test_that("catch over an interval: the default timing follows the catch method", {
  cfg <- engine_set(engine_config(), "catch_method", "continuous")
  e <- .opal_engine_inputs(cfg)
  expect_ordered_events(e)
  removal <- e$events[e$events$kind == "removal", ]
  expect_identical(removal$fraction, rep(0, 5))
  expect_identical(removal$fraction_end, rep(1, 5))
  expect_identical(e$events$fished[e$events$kind == "survival"], rep(FALSE, 5))
  # A composition of a fleet whose catch takes the whole step is weighted by the catch.
  expect_true(all(e$accumulators$form == "catch_weighted"))
  expect_identical(e$events$step[e$accumulators$open], rep(1:5, each = 2))

  catch <- which(cfg$timing$process == "catch")
  edited <- cfg
  edited$timing$fraction_end[catch] <- 0.5
  e <- .opal_engine_inputs(edited)
  expect_ordered_events(e)
  s <- e$events[e$events$kind == "survival" & e$events$step == 2, ]
  expect_identical(s$fraction, c(0, 0.5))
  expect_identical(s$fished, c(FALSE, TRUE))

  # An edited row stays as it is, also when its origin was not changed.
  stop_with <- function(cfg, text) {
    e <- expect_error(.opal_engine_inputs(cfg), class = "opal_setup_catch_interval")
    expect_identical(conditionMessage(e), text)
  }
  open <- paste("`timing`: catch of 'a' has no fraction_end, but catch_method \"continuous\"",
                "takes the catch over an interval. Give fraction_end.")
  user <- late <- cfg
  user$timing$origin[catch[1]] <- "user"
  late$timing$fraction[catch[1]] <- 0.25
  stop_with(user, open)
  stop_with(late, open)
  # Setup says that the method is not there yet.
  expect_s3_class(setup_error(user), "opal_stage_catch_method")

  index <- which(cfg$timing$process == "index")[1]
  inside <- edited
  inside$timing$fraction[index] <- 0.25
  stop_with(inside, paste("`timing`: index of 'cpue' at fraction 0.25 of step 1 lies inside the",
                          "interval 0 to 0.5 of the catch of 'a'. Move it to 0 or 0.5."))
  inside$timing$fraction[index] <- 0.5
  expect_ordered_events(.opal_engine_inputs(inside))
  differ <- edited
  differ$timing$fraction_end[catch[2]] <- 1
  stop_with(differ, paste("`timing`: the catch of 'a' and 'b' at fraction 0 of step 1 has",
                          "different fraction_end (0.5 and 1). Give them the same."))
})

test_that("a split annual catch row follows the catch method", {
  cfg <- engine_config(year_start_month = 10L, first_year = 2001, last_year = 2004)
  split <- cfg$timing$process == "catch" & !is.na(cfg$timing$year)
  expect_true(any(split))
  cfg <- engine_set(cfg, "catch_method", "continuous")
  e <- .opal_engine_inputs(cfg)
  expect_identical(unique(e$events$fraction_end[e$events$kind == "removal"]), 1)
  cfg$timing$fraction[which(split)[1]] <- 0.5
  expect_error(.opal_engine_inputs(cfg), "has no fraction_end", class = "opal_setup_catch_interval")
})

test_that("several pulses in a step: one accumulator over all of them", {
  cfg <- engine_config()
  k <- which(cfg$timing$process == "catch" & cfg$timing$target == "a")
  cfg$timing$share[k] <- 0.25
  second <- cfg$timing[k, ]
  second$fraction <- 0.5
  second$share <- 0.75
  cfg$timing <- rbind(cfg$timing, second)
  e <- .opal_engine_inputs(cfg)
  expect_ordered_events(e)
  a <- e$removals[e$removals$fleet == "a", ]
  expect_equal(a$catch[1:2], c(25, 75))
  expect_identical(a$accumulator[1], a$accumulator[2])
  x <- e$accumulators[a$accumulator[1], ]
  expect_identical(x$form, "catch_weighted")
  expect_identical(c(x$open, x$close), a$event[1:2])
  # The other fleet has one pulse: a snapshot.
  expect_identical(unique(e$accumulators$form[e$accumulators$fleet == "b"]), "snapshot")
})

test_that("a catch-weighted sample without catch in its step is a snapshot, with a message", {
  data <- engine_data()
  data$catch <- data$catch[!(data$catch$fleet == "b" & data$catch$year %in% c(2002, 2003)), ]
  cfg <- engine_config(data = engine_quiet(opal_data(data)))
  k <- cfg$likelihood$component == "length_composition"
  cfg$likelihood$form[k] <- "catch_weighted"
  expect_message(e <- .opal_engine_inputs(cfg), paste(
    "2 length composition samples of 'b' ask for form \"catch_weighted\" in steps where the fleet",
    "has no catch (first: step 2); they are compared with the numbers at age times the fleet's",
    "selectivity."), fixed = TRUE, class = "opal_setup_composition_snapshot")
  form <- e$accumulators$form
  expect_identical(form == "snapshot", e$accumulators$fleet == "b" & seq_along(form) %in% c(4, 6))
  expect_false(anyNA(e$accumulators$open))
  # Setup does not say so of a model that the 0.2.0 engine runs, where it is not true.
  expect_warning(m <- capture_messages(opal_setup(cfg)), class = "opal_composition_no_catch")
  expect_no_match(m, "ask for form")
  # It does for a model that waits for the new engine.
  waits <- engine_config(data = engine_quiet(opal_data(data)),
                         length_bins = c(start = 10, width = 15, count = 6))
  waits$versions$basis[waits$versions$quantity == "natural_mortality"] <- "length"
  waits$likelihood$form[k] <- "catch_weighted"
  expect_true("setup_composition_snapshot" %in% setup_quiet(waits)$messages$id)
  waits$likelihood$form[k] <- "auto"
  expect_no_message(.opal_engine_inputs(waits), class = "opal_setup_composition_snapshot")
})

# Several rows of a series in one step (review of part 2): the order is that of their
# midpoints, not of month or season numbers.
engine_series <- function(rows, ...) {
  catch <- data.frame(fleet = "longline", year = 2001:2003, value = 10, units = "t")
  indices <- data.frame(index = "cpue", fleet = "longline", rows, value = 1, sd_log = 0.2,
                        units = "t")
  quarters <- data.frame(season = rep(1:4, each = 3), month = 1:12)
  engine_config(data = engine_quiet(opal_data(catch = catch, indices = indices, seasons = quarters)),
                ...)
}

test_that("3.4: creep_step follows time within a step", {
  # Model years from July: November 2001 comes before February 2002, both in model year 2002.
  rows <- data.frame(year = c(2001, 2002, 2002, 2003), month = c(11, 2, 11, 2))
  cfg <- engine_series(rows, year_start_month = 7)
  r <- .opal_engine_inputs(cfg)$index_records
  expect_equal(r$creep_step[order(r$row)], 0:3)
  # Model years from January: the first quarter (midpoint mid-February) comes before November.
  rows <- data.frame(year = c(2001, 2001, 2002, 2002), month = c(11, NA, 11, NA),
                     season = c(NA, 1, NA, 1))
  cfg <- engine_series(rows)
  r <- .opal_engine_inputs(cfg)$index_records
  expect_equal(r$creep_step[order(r$row)], c(1, 0, 3, 2))
  # The 0.2.0 inputs count creep in the order November, first quarter (not changed before #301).
  data <- setup_quiet(cfg)$inputs$data
  expect_equal(data$cpue_data$month, c(11, NA, 11, NA))
})

# Compositions -------------------------------------------------------------------------

# One fleet's scheme and first sample when the size range is `min_size` to `max_size`.
engine_tails <- function(tails, preset = "default", min_size = 30, max_size = 60, ...) {
  cfg <- engine_config(preset = preset, ...)
  k <- cfg$likelihood$component == "length_composition"
  cfg$likelihood$tails[k] <- tails
  cfg$likelihood$min_size[k] <- min_size
  cfg$likelihood$max_size[k] <- max_size
  cfg$likelihood$distribution[k] <- "multinomial"
  cfg$likelihood$add_to_comp[k] <- 0
  cfg
}

test_that("tails: fish outside min_size and max_size, in data and prediction (#380)", {
  # Counts 1, 4 | 9, 16, 20, 14 | 8, 3, 1 in bins of 10 from 10: 60 is the last bin kept.
  first <- function(cfg) {
    e <- engine_quiet(.opal_engine_inputs(cfg))
    r <- e$composition_records[1, ]
    s <- e$schemes[[r$scheme]]
    expect_identical(length(e$schemes), 1L)
    expect_equal(s$edges, c(30, 40, 50, 60, 70))
    list(n = r$n, obs = e$comp_obs[r$obs_start:r$obs_end], tails = s$tails, rebin = s$rebin)
  }
  inner <- cbind(matrix(0, 4, 2), diag(4), matrix(0, 4, 3))
  pooled <- inner
  pooled[1, 1:2] <- 1
  pooled[4, 7:9] <- 1
  accumulate <- first(engine_tails("accumulate"))
  expect_identical(accumulate$tails, "accumulate")
  expect_equal(accumulate[c("n", "obs", "rebin")], list(n = 76, obs = c(14, 16, 20, 26), rebin = pooled))
  truncate <- first(engine_tails("truncate"))
  expect_identical(truncate$tails, "truncate")
  expect_equal(truncate[c("n", "obs", "rebin")], list(n = 59, obs = c(9, 16, 20, 14), rebin = inner))
  legacy <- engine_tails("truncate", "legacy")
  x <- first(legacy)
  expect_identical(x$tails, "truncate_predicted")
  expect_equal(x[c("n", "obs", "rebin")], list(n = 76, obs = c(14, 16, 20, 26), rebin = inner))
  expect_equal_adapter_records(legacy)
  expect_equal_adapter_records(engine_tails("accumulate", "legacy"))
  expect_equal_adapter_records(engine_tails("accumulate"))
  # n is that of the fish inside before the cap and the adjustment.
  capped <- engine_tails("truncate")
  k <- capped$likelihood$component == "length_composition"
  capped$likelihood$n_cap[k] <- 60
  capped$likelihood$var_adjust[k] <- 2
  expect_equal(first(capped)$n, 59 / 2)
  capped$likelihood$n_cap[k] <- 50
  expect_equal(first(capped)$n, 25)
})

test_that("tails: no fish inside, none outside, and the message of the legacy preset", {
  cfg <- engine_tails("truncate")
  d <- cfg$data$compositions
  cfg$data$compositions$count[d$fleet == "a" & d$year == 2002 & d$bin_lower %in% 30:60] <- 0
  r <- .opal_engine_inputs(cfg)$composition_records
  expect_identical(r$year[r$fleet == "a"], c(2001L, 2003L, 2004L, 2005L))
  # With no fish outside, the observations are the same under every rule.
  same <- lapply(c("default", "legacy"), function(preset) lapply(c("accumulate", "truncate"), function(tails) {
    cfg <- engine_tails(tails, preset)
    d <- cfg$data$compositions
    cfg$data$compositions$count[!(d$bin_lower %in% 30:60)] <- 0
    e <- .opal_engine_inputs(cfg)
    list(e$comp_obs, e$composition_records$n)
  }))
  same <- unlist(same, recursive = FALSE)
  for (x in same[-1]) expect_equal(x, same[[1]])

  # The legacy preset keeps the rule of 0.2.0, and setup warns where it matters.
  for (engine in .opal_engine_names) {
    expect_warning(suppressMessages(opal_setup(engine_tails("truncate", "legacy"), engine)),
                   "left out of the prediction", class = "opal_setup_truncate_tails")
  }
})

test_that("the size range applies to samples with other bins than the model's", {
  # Samples in bins of 10 cm on a grid of 5 cm from 0 to 120.
  on_five <- function(tails, preset = "default", min_size = 30, max_size = 65) {
    engine_tails(tails, preset, min_size, max_size, length_bins = c(start = 0, width = 5, count = 24))
  }
  e <- .opal_engine_inputs(on_five("accumulate"))
  s <- e$schemes[[1]]
  expect_equal(s$edges, c(30, 40, 50, 60, 70))
  expect_equal(e$comp_obs[1:4], c(14, 16, 20, 26))
  # Every predicted fish is in a bin, also those outside the sample's bins.
  expect_equal(colSums(s$rebin), rep(1, 24))
  expect_equal(which(s$rebin[1, ] == 1), 1:8)
  e <- .opal_engine_inputs(on_five("truncate"))
  expect_equal(colSums(e$schemes[[1]]$rebin), rep(c(0, 1, 0), c(6, 8, 10)))
  expect_equal(e$comp_obs[1:4], c(9, 16, 20, 14))
  # A bin that lies partly inside is kept whole.
  e <- .opal_engine_inputs(on_five("truncate", min_size = 35, max_size = 60))
  expect_equal(e$schemes[[1]]$edges, c(30, 40, 50, 60, 70))
  # `max_size` is the lower edge of a bin of the model, here 50 to 70 cm, which is kept.
  wide <- engine_tails("truncate", max_size = 50, length_bins = c(start = 10, width = 20, count = 5))
  expect_equal(.opal_engine_inputs(wide)$schemes[[1]]$edges, c(30, 40, 50, 60, 70))
  # A range without a bin of the sample: no fish inside, or all in the nearest bin.
  expect_identical(nrow(.opal_engine_inputs(on_five("truncate", min_size = 105, max_size = 110))$composition_records), 0L)
  e <- .opal_engine_inputs(on_five("accumulate", min_size = 105, max_size = 110))
  expect_equal(e$comp_obs[1:2], c(76, 76))
  # 0.2.0 applies the range to samples on the model's bins only; the legacy preset too.
  for (tails in c("accumulate", "truncate")) {
    e <- expect_equal_adapter_records(on_five(tails, "legacy"))
    expect_equal(e$schemes[[1]]$edges, seq(10, 100, by = 10))
  }
  # Bins that are not on the grid are split.
  expect_equal_adapter_records(engine_config(length_bins = c(start = 10, width = 15, count = 6)))
  expect_equal_adapter_records(engine_config(preset = "legacy",
                                             length_bins = c(start = 10, width = 15, count = 6)))
})

# Weight samples of fleet a in bins of 2 kg from 0 to 10, in `units`.
engine_weight_data <- function(units = NA_character_) {
  data <- engine_data()
  weight <- data.frame(fleet = "a", type = "weight", year = 2001:2005, month = NA_integer_,
                       bin_lower = rep(c(0, 2, 4, 6, 8), each = 5), bin_upper = rep(c(2, 4, 6, 8, 10), each = 5),
                       count = rep(c(5, 9, 6, 3, 1), each = 5))
  length <- as.data.frame(data$compositions)
  length <- length[setdiff(names(length), "bin_units")]
  length <- length[length$fleet == "b", intersect(names(length), names(weight))]
  if (!is.na(units)) {
    lb <- c(lb = 1 / 0.45359237, kg = 1)[[units]]
    weight[c("bin_lower", "bin_upper")] <- weight[c("bin_lower", "bin_upper")] * lb
    weight$bin_units <- units
    length$bin_units <- NA_character_
  }
  engine_quiet(opal_data(fleets = data$fleets, catch = data$catch, indices = data$indices,
                         compositions = rbind(length, weight)))
}

engine_weight_grid <- function(cfg, start = 0, width = 2, count = 5L) {
  cfg <- engine_set(cfg, "weight_bin_start", start)
  cfg <- engine_set(cfg, "weight_bin_width", width)
  engine_set(cfg, "weight_bin_count", count)
}

test_that("weight compositions map the length bins onto their own bins", {
  cfg <- engine_config(data = engine_weight_data())
  edges <- 1e-5 * seq(10, 100, by = 10)^3
  # Without a weight grid 0.2.0 cannot run the model; the new engine needs none.
  expect_message(suppressWarnings(setup <- opal_setup(cfg)), paste(
    "weight compositions without the settings weight_bin_start, weight_bin_width and",
    "weight_bin_count"), fixed = TRUE, class = "opal_setup_new_engine_only")
  expect_null(setup$inputs)
  expect_error(opal_obj(setup), class = "opal_setup_inputs_unavailable")
  # The legacy preset maps weight samples through that grid, so it still needs one.
  legacy <- engine_config(data = engine_weight_data(), preset = "legacy")
  expect_error(setup_quiet(legacy), "Weight compositions need the weight grid settings",
               class = "opal_setup_bins")
  e <- .opal_engine_inputs(cfg)
  r <- e$composition_records[e$composition_records$type == "weight", ][1, ]
  s <- e$schemes[[r$scheme]]
  expect_identical(s$type, "weight")
  expect_equal(s$rebin, rebin_matrix(edges, seq(0, 10, by = 2)))
  expect_equal(colSums(s$rebin), rep(1, 9))
  expect_equal(e$comp_obs[r$obs_start:r$obs_end], c(5, 9, 6, 3, 1))
  expect_identical(r$component, "weight_composition")
  # The samples of one fleet and step share what the walk collects for them.
  expect_identical(nrow(e$accumulators), 10L)
  # Bins in pounds are the same bins.
  pounds <- .opal_engine_inputs(engine_config(data = engine_weight_data("lb")))
  expect_equal(pounds$schemes, e$schemes)
  # With a weight grid both engines have the same records.
  for (preset in c("default", "legacy")) {
    for (grid in list(c(0, 2, 5), c(0, 1, 12), c(0, 2, 6))) {
      with_grid <- engine_weight_grid(engine_config(data = engine_weight_data(), preset = preset),
                                      grid[1], grid[2], as.integer(grid[3]))
      expect_equal_adapter_records(with_grid)
    }
  }
})

test_that("weight compositions: the size range and fish above the weight grid", {
  ranged <- function(tails, preset = "default", grid = TRUE, count = 5L) {
    cfg <- engine_config(data = engine_weight_data(), preset = preset)
    if (grid) cfg <- engine_weight_grid(cfg, count = count)
    k <- cfg$likelihood$component == "weight_composition"
    cfg$likelihood$min_size[k] <- 2
    cfg$likelihood$max_size[k] <- 6
    cfg$likelihood$tails[k] <- tails
    cfg$likelihood$distribution[k] <- "multinomial"
    cfg$likelihood$add_to_comp[k] <- 0
    cfg
  }
  weight <- function(cfg) {
    e <- .opal_engine_inputs(cfg)
    r <- e$composition_records[e$composition_records$type == "weight", ][1, ]
    list(obs = e$comp_obs[r$obs_start:r$obs_end], scheme = e$schemes[[r$scheme]])
  }
  for (grid in c(TRUE, FALSE)) {
    a <- weight(ranged("accumulate", grid = grid))
    expect_equal(a$scheme$edges, c(2, 4, 6, 8))
    expect_equal(a$obs, c(14, 6, 4))
    expect_equal(colSums(a$scheme$rebin), rep(1, 9))
    expect_equal(weight(ranged("truncate", grid = grid))$obs, c(9, 6, 3))
  }
  expect_equal_adapter_records(ranged("accumulate", "legacy"))
  expect_equal_adapter_records(ranged("truncate", "legacy"))
  # Fish above the weight grid are in no bin in 0.2.0; "accumulate" has them in the last bin.
  heavy <- function(preset) {
    cfg <- engine_config(engine_biology(length_weight = c(a = 2e-5, b = 3)),
                         engine_weight_data(), preset = preset)
    weight(engine_weight_grid(cfg))$scheme$rebin
  }
  expect_equal(colSums(heavy("default")), rep(1, 9))
  expect_lt(min(colSums(heavy("legacy"))), 0.1)
})

test_that("a model without catch timing stops in setup, with and without 0.2.0's inputs", {
  for (cfg in list(engine_config(), engine_config_at_age())) {
    expect_s3_class(setup_quiet(cfg), "opal_setup")
    cfg$timing <- cfg$timing[cfg$timing$process != "catch", ]
    e <- setup_error(cfg)
    expect_s3_class(e, "opal_setup_timing_missing")
    expect_match(conditionMessage(e), "No timing for catch of 'a' in 2001.", fixed = TRUE)
  }
})

# Checks by hand -----------------------------------------------------------------------
# What test-spec-298-records.R does not see. The values are worked out here from the
# specification, not taken from the adapter.

# Samples in bins of 10 cm from 10, one row per sample: `count` is a list.
hand_samples <- function(count, ..., edges = c(10, 20, 30, 40)) {
  n <- length(edges) - 1L
  keys <- data.frame(...)[rep(seq_along(count), each = n), , drop = FALSE]
  data.frame(keys, bin_lower = edges[-n - 1L], bin_upper = edges[-1L], count = unlist(count),
             row.names = NULL)
}

hand_config <- function(compositions, ..., distribution = "multinomial", constant = 0) {
  data <- engine_quiet(opal_data(
    fleets = data.frame(fleet = c("b", "a"), type = "fishery", units = "t"),
    catch = data.frame(fleet = rep(c("b", "a"), each = 3), year = 2001:2003, value = 1:6,
                       units = "t"),
    compositions = compositions, seasons = data.frame(season = rep(1:4, each = 3), month = 1:12)))
  cfg <- engine_config(data = data, length_bins = c(start = 10, width = 10, count = 9), ...)
  k <- grepl("composition", cfg$likelihood$component)
  cfg$likelihood$distribution[k] <- distribution
  cfg$likelihood$add_to_comp[k] <- constant
  cfg
}

test_that("by hand: the keys and constants of composition records", {
  samples <- hand_samples(list(c(1, 2, 1), c(3, 0, 1)), fleet = "a", type = "length", year = 2002,
                          season = 1L, sex = c("female", "male"))
  for (preset in c("default", "legacy")) {
    r <- .opal_engine_inputs(hand_config(samples, preset = preset))$composition_records
    expect_identical(r$sex, c("female", "male"))
    expect_identical(r$season, c(1L, 1L))
    expect_identical(r$month, c(NA_integer_, NA_integer_))
    expect_identical(r$constant_form, rep(if (preset == "legacy") "numbers" else "proportions", 2))
    # 4! / (1! 2! 1!) = 12 and 4! / (3! 0! 1!) = 4 ways to draw the fish.
    expect_equal(r$log_norm, log(c(12, 4)))
    expect_identical(r$dispersion, c(NA_integer_, NA_integer_))
  }
  r <- hand_config(samples, distribution = "dirichlet", constant = 0.1)
  r <- .opal_engine_inputs(r)$composition_records
  expect_identical(r$log_norm, c(NA_real_, NA_real_))
  expect_identical(r$cells, list(1:3, 1:3))
  expect_identical(r$dispersion, c(1L, 1L))
})

test_that("by hand: the observations of every distribution", {
  # 7 fish over 0.7 make n = 10; the constant is 0.1.
  obs <- function(distribution, preset) {
    cfg <- hand_config(hand_samples(list(c(1, 2, 4)), fleet = "a", type = "length", year = 2002),
                       distribution = distribution, constant = 0.1, preset = preset)
    cfg$likelihood$var_adjust[grepl("composition", cfg$likelihood$component)] <- 0.7
    e <- .opal_engine_inputs(cfg)
    expect_equal(e$composition_records$n, 10)
    e$comp_obs
  }
  once <- (c(1, 2, 4) / 7 + 0.1) / 1.3
  twice <- (once + 0.1) / 1.3
  for (preset in c("default", "legacy")) expect_equal(obs("multinomial", preset), 10 * once)
  expect_equal(obs("dirichlet", "default"), once)
  expect_equal(obs("dirichlet", "legacy"), twice)
  expect_equal(obs("dirichlet_multinomial", "default"), 10 * c(1, 2, 4) / 7)
  # 1.87, 2.97 and 5.16 fish as whole fish.
  expect_equal(obs("dirichlet_multinomial", "legacy"), c(2, 3, 5))
})

test_that("by hand: the order of the records and the schemes they share", {
  weights <- hand_samples(list(c(2, 2)), fleet = "a", type = "weight", year = 2002,
                          edges = c(0, 0.5, 1))
  lengths <- hand_samples(list(c(1, 2, 1), c(4, 0, 0), c(0, 1, 1)), fleet = c("b", "a", "b"),
                          type = "length", year = c(2002, 2003, 2003))
  other <- hand_samples(list(c(5, 5)), fleet = "b", type = "length", year = 2001,
                        edges = c(10, 30, 40))
  cfg <- hand_config(rbind(lengths, weights, other))
  e <- .opal_engine_inputs(cfg)
  r <- e$composition_records
  # By step, fleet and type.
  expect_identical(paste(r$year, r$fleet, r$type),
                   c("2001 b length", "2002 a weight", "2002 b length", "2003 a length",
                     "2003 b length"))
  expect_identical(r$scheme, c(1L, 2L, 3L, 3L, 3L))
  expect_equal(lapply(e$schemes, `[[`, "edges"),
               list(c(10, 30, 40), c(0, 0.5, 1), c(10, 20, 30, 40)))
  expect_equal(e$comp_obs[r$obs_start[4]:r$obs_end[4]], c(4, 0, 0))
  expect_identical(e$accumulators$fleet, c("b", "a", "b", "a", "b"))
  expect_identical(r$accumulator, 1:5)
  # A size range of "b" only: its samples of 2002 and 2003 have bins of their own.
  k <- cfg$likelihood$component == "length_composition" & cfg$likelihood$target %in% "b"
  cfg$likelihood$min_size[k] <- 20
  e <- .opal_engine_inputs(cfg)
  expect_identical(e$composition_records$scheme, c(1L, 2L, 3L, 4L, 3L))
  expect_equal(e$schemes[[3]]$edges, c(20, 30, 40))
  # A range that leaves nothing out is no difference.
  cfg$likelihood$min_size[k] <- 10
  expect_identical(.opal_engine_inputs(cfg)$composition_records$scheme, c(1L, 2L, 3L, 3L, 3L))
})

test_that("by hand: bin edges within the tolerance are those of the model", {
  cfg <- hand_config(hand_samples(list(c(1, 2, 1)), fleet = "a", type = "length", year = 2002,
                                  edges = c(10.3, 20.3, 30.3, 40.3)))
  edges <- function(cfg) .opal_engine_inputs(cfg)$schemes[[1]]$edges
  expect_equal(edges(cfg), c(10.3, 20.3, 30.3, 40.3))
  s <- .opal_engine_inputs(engine_set(cfg, "length_edge_tol", 0.5))$schemes[[1]]
  expect_equal(s$edges, c(10, 20, 30, 40))
  # The bins of 10 to 100 cm: the first two alone, the rest in the last one.
  expect_equal(s$rebin, rbind(c(1, rep(0, 8)), c(0, 1, rep(0, 7)), c(0, 0, rep(1, 7))))
})

# Two indices in the same years, `a1` later in each year than `b1`, and one that is not used.
hand_indices <- function() {
  row <- function(index, fleet, month, units, value) {
    data.frame(index = index, fleet = fleet, year = 2004:2001, month = month, value = value,
               sd_log = 0.2, units = units)
  }
  data <- engine_quiet(opal_data(
    fleets = data.frame(fleet = c("b", "a"), type = "fishery", units = "t"),
    catch = data.frame(fleet = rep(c("b", "a"), each = 4), year = 2001:2004, value = 1:8,
                       units = "t"),
    indices = rbind(row("c1", "a", 5L, "t", 1), row("b1", "b", 2L, "t", 24:21),
                    row("a1", "a", 8L, "numbers", 14:11))))
  cfg <- engine_config(data = data, length_bins = c(start = 10, width = 10, count = 9),
                       last_year = 2003)
  cfg$likelihood$use[cfg$likelihood$target %in% "c1"] <- FALSE
  cfg
}

test_that("by hand: index records of several indices, versions and times", {
  cfg <- hand_indices()
  cfg <- engine_quiet(vary(cfg, "selectivity_length", "a", by_blocks(2003)))
  cfg <- engine_quiet(vary(cfg, "catchability", "b1", by_blocks(2002)))
  cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter == "index_creep" &
                                       cfg$parameters$target %in% c("a1", "c1")), ]
  e <- .opal_engine_inputs(cfg)
  r <- e$index_records
  # At one time by name. 2004 is no model year, and "c1" is not used.
  expect_identical(r$index, rep(c("a1", "b1"), 3))
  expect_equal(exp(e$index_obs), c(11, 21, 12, 22, 13, 23))
  # The rows of the data: c1 in rows 1 to 4, b1 in 5 to 8, a1 in 9 to 12, latest year first.
  expect_identical(r$row, c(12L, 8L, 11L, 7L, 10L, 6L))
  expect_identical(r$obs, 1:6)
  expect_identical(e$events$step[r$event], rep(1:3, each = 2))
  expect_identical(r$in_weight, rep(c(FALSE, TRUE), 3))
  expect_identical(r$creep_step, rep(0:2, each = 2))
  name <- function(quantity, version) {
    if (quantity != "catchability") version <- engine_selectivity_version(e, version)
    expect_true(all(e$versions$quantity[version] == quantity))
    e$versions$name[version]
  }
  first <- name("selectivity_length", r$selectivity[c(1, 3, 5)])
  expect_identical(first[1], first[2])
  expect_false(first[3] == first[1])
  expect_identical(name("selectivity_length", r$selectivity[c(2, 4, 6)]), rep("b", 3))
  q <- name("catchability", r$catchability[c(2, 4, 6)])
  expect_identical(q[2], q[3])
  expect_false(q[1] == q[2])
  # Only "b1" has creep; the hyperstability is there for a1, b1 and c1.
  expect_identical(r$creep, rep(c(NA, 1L), 3))
  expect_identical(r$hyperstability, rep(1:2, 3))
  # The time of "b1" in 2002 moves only that record.
  cfg$timing$fraction[cfg$timing$target %in% "b1" & cfg$timing$year %in% 2002] <- 0.5
  e <- .opal_engine_inputs(cfg)
  expect_equal(e$events$fraction[e$index_records$event], c(0, 0, 0, 0.5, 0, 0))
})

test_that("by hand: removals by fleet, and the selectivity of their step", {
  cfg <- engine_quiet(vary(hand_indices(), "selectivity_length", "a", by_blocks(2003)))
  e <- .opal_engine_inputs(cfg)
  r <- e$removals
  expect_identical(r$fleet, rep(c("a", "b"), 3))
  expect_equal(r$catch, c(5, 1, 6, 2, 7, 3))
  version <- r$selectivity[r$fleet == "a"]
  expect_identical(version[1], version[2])
  expect_false(version[3] == version[2])
  expect_identical(unique(e$versions$name[
    engine_selectivity_version(e, r$selectivity[r$fleet == "b"])]), "b")
})

test_that("by hand: a legacy sample of a fleet whose catch is all before the first catch step", {
  samples <- hand_samples(list(c(1, 2, 1)), fleet = "a", type = "length", year = 2003)
  cfg <- hand_config(samples, preset = "legacy")
  cfg$data$catch <- cfg$data$catch[!(cfg$data$catch$fleet == "a" & cfg$data$catch$year > 2001), ]
  expect_warning(x <- .opal_engine_inputs(engine_set(cfg, "first_catch_step", 2L))$accumulators,
                 class = "opal_composition_no_catch")
  # R18: the fleet has catch in a step of the data, so 0.2.0 takes the sample from the catch.
  expect_identical(x, data.frame(accumulator = 1L, fleet = "a", form = "catch_weighted",
                                 selectivity = NA_integer_, open = NA_integer_, close = NA_integer_))
})

test_that("by hand: snapshots at two times of a step, and their events", {
  samples <- hand_samples(list(c(1, 2, 1), c(1, 1, 1)), fleet = "a", type = "length", year = 2002,
                          season = c(1L, 3L))
  cfg <- hand_config(samples)
  cfg$timing$fraction[cfg$timing$process == "composition" & cfg$timing$season %in% 3L] <- 0.5
  cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- "snapshot"
  # Two pulses for "a", at 0 and 0.5: "auto" would weight both samples by the catch.
  k <- which(cfg$timing$process == "catch" & cfg$timing$target == "a")
  cfg$timing$share[k] <- 0.5
  cfg$timing <- rbind(cfg$timing, within(cfg$timing[k, ], fraction <- 0.5))
  e <- .opal_engine_inputs(cfg)
  expect_identical(e$accumulators$form, c("snapshot", "snapshot"))
  expect_equal(e$events$fraction[e$accumulators$open], c(0, 0.5))
  expect_identical(e$accumulators$open, e$accumulators$close)
  s <- e$events[e$events$step == 2 & e$events$fraction < 1, ]
  expect_identical(s$kind, rep(c("snapshot", "removal", "survival"), 2))
  expect_equal(s$fraction_end, c(NA, NA, 0.5, NA, NA, 1))
  # The catch of each time belongs to its own event: 2002 has 5 t of "a" and 2 t of "b".
  r <- e$removals[e$events$step[e$removals$event] == 2, ]
  expect_equal(e$events$fraction[r$event], c(0, 0, 0.5))
  expect_equal(r$catch, c(2.5, 2, 2.5))
  cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- "auto"
  e <- .opal_engine_inputs(cfg)
  expect_identical(e$accumulators$form, "catch_weighted")
  expect_identical(e$composition_records$accumulator, c(1L, 1L))
})

test_that("by hand: settlement and the deviation map name the right rows", {
  cfg <- partition(engine_config(), sex = c("male", "female"))
  # Two spawning pools; recruits of the second one are female, half of them. Setup refuses
  # this until later stages; the pointers are the builder's.
  cfg$spawning <- cfg$spawning[c(1, 1), ]
  cfg$spawning$pool <- c("west", "east")
  cfg$recruitment$pool <- "west"
  cfg$recruitment$group <- "female"
  cfg$recruitment$share <- 0.5
  p <- cfg$parameters
  adjustment <- p$parameter == "recruitment_bias_adjustment"
  p$init[adjustment] <- p$index[adjustment] / 10
  # No deviation in step 1 and no adjustment in step 2.
  cfg$parameters <- p[!(p$parameter == "recruitment_deviation" & p$index == 1L) &
                        !(adjustment & p$index == 2L), ]
  e <- .opal_engine_inputs(cfg)
  s <- e$settlement
  expect_identical(s$step, 1:5)
  expect_identical(e$events$kind[s$event], rep("settlement", 5))
  expect_identical(e$events$step[s$event], 1:5)
  expect_identical(s$pool, rep(2L, 5))
  expect_identical(names(e$partition_sets)[s$partition_set], rep("female", 5))
  expect_equal(s$share, rep(0.5, 5))
  # Step 1 has no deviation, so nothing to correct for (R35).
  expect_equal(s$bias_adjustment, c(0, 1, 0.3, 0.4, 0.5))
  expect_identical(e$deviation_map$entries$row, 2:5)
  expect_identical(e$deviation_map$entries$column, 1:4)
  expect_equal(e$deviation_map$entries$weight, rep(1, 4))
  expect_equal(e$deviation_map$r0, rep(0, 5))
})

test_that("by hand: the dispersion, weight in the likelihood and biology of a record", {
  weights <- hand_samples(list(c(2, 2)), fleet = "b", type = "weight", year = 2002,
                          edges = c(0, 0.5, 1))
  lengths <- hand_samples(list(c(1, 2, 1), c(4, 0, 0)), fleet = c("b", "a"), type = "length",
                          year = 2002:2003)
  cfg <- hand_config(rbind(lengths, weights), distribution = "dirichlet_multinomial")
  row <- function(type, fleet) which(cfg$likelihood$component == paste0(type, "_composition") &
                                       cfg$likelihood$target %in% fleet)
  cfg$likelihood$lambda[c(row("length", "b"), row("weight", "b"), row("length", "a"))] <- 2:4
  cfg <- engine_quiet(vary(cfg, "natural_mortality", by = by_blocks(2003)))
  e <- .opal_engine_inputs(cfg)
  r <- e$composition_records
  expect_identical(paste(r$fleet, r$type), c("b length", "b weight", "a length"))
  expect_equal(r$lambda, 2:4)
  # Thetas by fleet: a and b for lengths, only b for weights.
  expect_identical(r$dispersion, c(2L, 1L, 1L))
  # Another natural mortality from 2003 on.
  expect_identical(r$biology, c(1L, 1L, 2L))
  uses <- e$events$kind %in% c("spawning", "removal", "survival")
  expect_identical(e$events$biology[uses], 1L + (e$events$step[uses] == 3L))
})

test_that("by hand: samples of two fleets on one date keep their own times", {
  samples <- hand_samples(list(c(1, 2, 1), c(1, 1, 1)), fleet = c("a", "b"), type = "length",
                          year = 2002)
  cfg <- hand_config(samples)
  k <- cfg$timing$process == "composition" & cfg$timing$target == "b"
  cfg$timing$fraction[k] <- 0.5
  e <- .opal_engine_inputs(cfg)
  expect_identical(e$accumulators$fleet, c("a", "b"))
  expect_equal(e$events$fraction[e$accumulators$open], c(0, 0.5))
  # A snapshot inside the interval of a removal is an error, as an index is (R12).
  cfg <- engine_set(cfg, "catch_method", "continuous")
  cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- "snapshot"
  expect_error(.opal_engine_inputs(cfg), paste(
    "`timing`: composition of 'b' at fraction 0.5 of step 2 lies inside the interval 0 to 1",
    "of the catch of 'a'. Move it to 0 or 1."), fixed = TRUE, class = "opal_setup_catch_interval")
})

test_that("by hand: times that are equal but for rounding are one time (R10)", {
  sum3 <- 0.1 + 0.2
  expect_false(sum3 == 0.3)
  # In 2002: a removal of "a" and snapshots of "a" and "b", each at 0.3 or at the sum.
  samples <- hand_samples(list(c(1, 2, 1), c(1, 1, 1)), fleet = c("a", "b"), type = "length",
                          year = 2002)
  cfg <- hand_config(samples)
  cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- "snapshot"
  at <- function(cfg, process, target, fraction) {
    k <- cfg$timing$process == process & cfg$timing$target == target
    cfg$timing$fraction[k] <- fraction
    cfg
  }
  for (x in list(c(0.3, sum3, 0.3), c(sum3, 0.3, sum3), c(0.3, 0.3, sum3))) {
    y <- at(at(at(cfg, "catch", "a", x[1]), "composition", "a", x[2]), "composition", "b", x[3])
    y <- at(y, "catch", "b", 0)
    e <- .opal_engine_inputs(y)
    s <- e$events[e$events$step == 2 & e$events$fraction < 1, ]
    expect_identical(s$kind, c("removal", "survival", rep("snapshot", 2), "removal", "survival"))
    expect_identical(s$fraction, c(0, 0, 0.3, 0.3, 0.3, 0.3))
    expect_identical(s$fraction_end, c(NA, 0.3, NA, NA, NA, 1))
    # The other steps have the removals of "b" at 0 and "a" at the smaller value.
    expect_identical(unique(e$events$fraction[e$events$kind == "removal"]), c(0, 0.3))
  }
  # Two pulses of one fleet at one time are one removal.
  k <- which(cfg$timing$process == "catch" & cfg$timing$target == "a")
  cfg$timing$fraction[k] <- 0.3
  cfg$timing$share[k] <- 0.5
  cfg$timing <- rbind(cfg$timing, within(cfg$timing[k, ], fraction <- sum3))
  e <- .opal_engine_inputs(cfg)
  expect_equal(e$removals$catch[e$removals$fleet == "a"], 4:6)
})

test_that("by hand: other times stay exactly as they are", {
  timing <- hand_indices()$timing
  k <- which(timing$process == "index")[1:4]
  timing$fraction[k] <- c(1 / 3, 1 / 3 + 1e-8, 2 / 3, 1 / 7)
  expect_identical(.opal_engine_times(timing), timing)
  # Beside two that agree, too: 1/3 to 12 decimals would not be 1/3.
  timing$fraction[k] <- c(1 / 3, 0.3, 0.1 + 0.2, 1 / 7)
  expect_identical(.opal_engine_times(timing)$fraction[k], c(1 / 3, 0.3, 0.3, 1 / 7))
  # The start of the step is 0. Spawning is not a time of these tables.
  timing$fraction[k] <- c(1e-12, 0, 0.5, 0.5)
  expect_identical(.opal_engine_times(timing)$fraction[k], c(0, 0, 0.5, 0.5))
})

test_that("by hand: the ends of catch intervals follow the same rule", {
  cfg <- hand_config(hand_samples(list(c(1, 2, 1)), fleet = "a", type = "length", year = 2002))
  cfg <- engine_set(cfg, "catch_method", "continuous")
  cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- "snapshot"
  catch <- cfg$timing$process == "catch"
  cfg$timing$fraction_end[catch] <- c(0.3, 0.1 + 0.2)
  # The end 0.1 + 0.2 of one fleet's catch is the 0.3 of the other's, and of the sample.
  cfg$timing$fraction[cfg$timing$process == "composition"] <- 0.1 + 0.2 - 1e-12
  e <- .opal_engine_inputs(cfg)
  s <- e$events[e$events$step == 2 & e$events$fraction < 1, ]
  expect_identical(s$kind, c("removal", "survival", "snapshot", "survival"))
  expect_identical(s$fraction_end[1], s$fraction[3])
  expect_identical(s$fished, c(NA, FALSE, NA, TRUE))
  # An end just below 1 is the end of the step: no survival is left after it.
  cfg$timing$fraction_end[catch] <- 1 - 1e-12
  cfg$timing$fraction[cfg$timing$process == "composition"] <- 0
  e <- .opal_engine_inputs(cfg)
  s <- e$events[e$events$step == 1 & e$events$fraction < 1, ]
  expect_identical(s$kind, c("removal", "survival"))
  expect_identical(s$fraction_end, c(1, 1))
  # What the rule makes invalid is the error that setup gives for the same times.
  cfg$timing$fraction_end[catch] <- 1e-12
  expect_error(.opal_engine_inputs(cfg), "has an interval from 0 to 0;", fixed = TRUE,
               class = "opal_setup_fraction")
  cfg$timing$fraction_end[catch] <- 1
  cfg$timing$fraction[cfg$timing$process == "composition"] <- 1 - 1e-12
  expect_error(.opal_engine_inputs(cfg), "Composition of 'a' has fraction 1; use [0, 1).",
               fixed = TRUE, class = "opal_setup_fraction")
})

test_that("by hand: only the survival of steps with a catch interval is not fished", {
  data <- engine_data(fleets = "a", compositions = FALSE)
  data$catch <- data$catch[data$catch$year != 2003, ]
  cfg <- engine_set(engine_config(data = data, length_bins = c(start = 10, width = 10, count = 9)),
                    "catch_method", "continuous")
  cfg$timing$fraction[cfg$timing$process == "index"] <- 0
  v <- .opal_engine_inputs(cfg)$events
  v <- v[v$kind == "survival", ]
  expect_identical(v$step, 1:5)
  expect_identical(v$fished, c(FALSE, FALSE, TRUE, FALSE, FALSE))
})

test_that("by hand: a size range of one bin, the year of the data and an n that is not whole", {
  sample <- hand_samples(list(c(1, 2, 1)), fleet = "a", type = "length", year = 2002)
  cfg <- hand_config(sample)
  k <- cfg$likelihood$component == "length_composition"
  cfg$likelihood[k, c("min_size", "max_size")] <- 20
  cfg$likelihood$tails[k] <- "truncate"
  e <- .opal_engine_inputs(cfg)
  expect_equal(e$composition_records$n, 2)
  expect_equal(e$comp_obs, 2)
  expect_equal(e$schemes[[1]]$edges, c(20, 30))
  # November 2002 is in the model year 2003, which starts in October 2002.
  sample$month <- 11L
  e <- .opal_engine_inputs(hand_config(sample, year_start_month = 10L))
  r <- e$composition_records
  expect_identical(as.integer(r$year), 2002L)
  expect_identical(r$month, 11L)
  step <- e$events$step[e$accumulators$close[r$accumulator]]
  expect_equal(e$steps$year[step], 2003)
  # 4 fish over 0.7, with a constant.
  cfg <- hand_config(sample, distribution = "dirichlet_multinomial", constant = 0.1)
  cfg$likelihood$var_adjust[cfg$likelihood$component == "length_composition"] <- 0.7
  r <- .opal_engine_inputs(cfg)$composition_records
  expect_equal(r$n, 4 / 0.7)
  expect_identical(r$constant, 0.1)
})

test_that("by hand: records keep their own distribution, constant and order in a step", {
  weights <- hand_samples(list(c(2, 2)), fleet = "a", type = "weight", year = 2003,
                          edges = c(0, 0.5, 1))
  lengths <- hand_samples(list(c(1, 2, 1), c(1, 1, 1)), fleet = "a", type = "length",
                          year = c(2002, 2002))
  lengths$season <- rep(c(1L, 3L), each = 3)
  weights$season <- NA_integer_
  cfg <- hand_config(rbind(lengths, weights))
  k <- match(c("length_composition", "weight_composition"), cfg$likelihood$component)
  cfg$likelihood$distribution[k] <- c("multinomial", "dirichlet")
  cfg$likelihood$add_to_comp[k] <- c(0.1, 0.2)
  cfg$likelihood$form[k] <- "snapshot"
  # The sample of season 3 is taken before that of season 1.
  time <- cfg$timing$process == "composition" & cfg$timing$season %in% 1L
  cfg$timing$fraction[time] <- 0.5
  e <- .opal_engine_inputs(cfg)
  r <- e$composition_records
  expect_identical(r$type, c("length", "length", "weight"))
  expect_identical(r$season, c(3L, 1L, NA))
  expect_equal(r$n, c(3, 4, 4))
  expect_equal(e$events$fraction[e$accumulators$open[r$accumulator]], c(0, 0.5, 0))
  expect_identical(r$distribution, c("multinomial", "multinomial", "dirichlet"))
  expect_identical(r$constant, c(0.1, 0.1, 0.2))
})

test_that("by hand: the SD and the extra SD of an index record are its own", {
  cfg <- hand_indices()
  # The rows of the data: c1, b1, a1, each from 2004 to 2001.
  cfg$data$indices$sd_log <- (1:12) / 100
  cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter == "index_extra_sd" &
                                       cfg$parameters$target %in% "a1"), ]
  r <- .opal_engine_inputs(cfg)$index_records
  expect_identical(r$index, rep(c("a1", "b1"), 3))
  expect_equal(r$sd_log, c(12, 8, 11, 7, 10, 6) / 100)
  # "b1" has the first extra SD and the second hyperstability.
  expect_identical(r$extra_sd, rep(c(NA, 1L), 3))
  expect_identical(r$hyperstability, rep(1:2, 3))
})

# After the Gemini review of the records ------------------------------------------------
# Limits, tolerances and units other than the defaults, compared with 0.2.0's inputs under
# the legacy preset.

# Bins of the model for lengths (10 to 50 by 10) and weights (1 to 11 by 2, mapped from
# lengths 10 to 100), in units of `u` = c(length, mass) per cm and kg.
hand_grid <- function(cfg, type, tolerance, units = c("cm", "kg", "1000s"), u = c(1, 1)) {
  grid <- if (type == "length") c(10, 10) * u[1] else c(1, 2) * u[2]
  cfg <- engine_set(cfg, "length_units", units[1])
  cfg <- engine_set(engine_set(cfg, "mass_units", units[2]), "count_units", units[3])
  cfg <- engine_set(engine_set(cfg, "length_bin_start", 10 * u[1]), "length_bin_width", 10 * u[1])
  cfg <- engine_set(cfg, "length_bin_count", if (type == "length") 4L else 9L)
  # W = a L^b in other units.
  k <- cfg$parameters$parameter == "length_weight_a"
  cfg$parameters$init[k] <- cfg$parameters$init[k] * u[2] / u[1]^3
  if (type == "weight") {
    cfg <- engine_set(engine_set(cfg, "weight_bin_start", grid[1]), "weight_bin_width", grid[2])
    cfg <- engine_set(cfg, "weight_bin_count", 5L)
  }
  engine_set(cfg, paste0(type, "_edge_tol"), tolerance * u[if (type == "length") 1 else 2])
}

hand_limits <- function(cfg, min_size, max_size, tails) {
  k <- grepl("composition", cfg$likelihood$component)
  cfg$likelihood$min_size[k] <- min_size
  cfg$likelihood$max_size[k] <- max_size
  cfg$likelihood$tails[k] <- tails
  cfg
}

test_that("edges and limits near a grid edge: as 0.2.0 under the legacy preset (B1)", {
  grids <- list(length = seq(10, 50, by = 10), weight = seq(1, 11, by = 2))
  u <- list(list(c("cm", "kg", "1000s"), c(1, 1)), list(c("mm", "lb", "n"), c(10, 1 / 0.45359237)))
  n_kept <- integer()
  for (type in names(grids)) for (tolerance in c(0.05, 0.2, 0.5)) {
    unit <- u[[if (tolerance == 0.05) 1 else 2]]
    edges <- grids[[type]]
    inner <- 2:(length(edges) - 1L)
    count <- list(seq(10, by = 10, length.out = length(edges) - 1L))
    for (part in c(-0.9, 0.9)) {
      # Every inner edge is moved by 0.9 of the tolerance, up or down.
      moved <- edges
      moved[inner] <- moved[inner] + part * tolerance
      cfg <- hand_config(hand_samples(count, fleet = "a", type = type, year = 2002, edges = moved),
                         preset = "legacy")
      cfg$data$compositions$bin_units <- if (type == "length") "cm" else "kg"
      cfg <- hand_grid(cfg, type, tolerance, unit[[1]], unit[[2]])
      scale <- unit[[2]][if (type == "length") 1 else 2]
      for (tails in c("accumulate", "truncate")) for (off in c(-0.9, 0.9)) {
        limits <- (edges[c(2, 3)] + off * tolerance) * scale
        for (x in list(c(NA, NA), limits, c(limits[1], NA), c(NA, limits[2]), limits[c(1, 1)])) {
          e <- expect_equal_adapter_records(hand_limits(cfg, x[1], x[2], tails), 1e-10)
          n_kept <- c(n_kept, length(e$comp_obs))
        }
      }
    }
  }
  # The limits did leave out bins: 1 bin, 2 bins, and all of them.
  expect_true(all(c(1, 2, 4, 5) %in% n_kept))
})

test_that("bins that are not the model's: as 0.2.0 under the legacy preset, at any tolerance", {
  for (type in c("length", "weight")) for (tolerance in c(0, 0.05, 0.5)) {
    edges <- if (type == "length") c(10, 20.3, 33, 50) else c(1, 2.3, 5.3, 8)
    cfg <- hand_config(hand_samples(list(c(5, 6, 7)), fleet = "a", type = type, year = 2002,
                                    edges = edges), preset = "legacy")
    for (tails in c("accumulate", "truncate")) {
      grid <- if (type == "length") 20 else 3
      expect_equal_adapter_records(hand_limits(hand_grid(cfg, type, tolerance), grid, grid, tails),
                                   1e-10)
    }
  }
})

test_that("the size range without model bins of the type does not depend on a tolerance of 0", {
  cfg <- hand_config(hand_samples(list(c(5, 10, 15, 20)), fleet = "a", type = "weight",
                                  year = 2002, edges = c(0, 2, 4, 6, 8)))
  records <- function(tolerance, min_size, max_size) {
    cfg <- hand_limits(cfg, min_size, max_size, "truncate")
    .opal_engine_inputs(engine_set(cfg, "weight_edge_tol", tolerance))[
      c("composition_records", "comp_obs", "schemes")]
  }
  for (x in list(c(2, 4), c(2, 2), c(0, 6), c(NA, 4), c(4, NA))) {
    expect_identical(records(0, x[1], x[2]), records(1e-6, x[1], x[2]))
    expect_identical(nrow(records(0, x[1], x[2])$composition_records), 1L)
  }
  # Limits off by less than the tolerance are the same ones.
  expect_identical(records(0.05, 2.04, 3.96), records(0.05, 2, 4))
})

test_that("weight samples: unused ones need no bins, and used ones need length_weight (B2)", {
  samples <- hand_samples(list(c(2, 2)), fleet = "a", type = "weight", year = 2002,
                          edges = c(0, 0.5, 1))
  at_age <- function(cfg, year = 2002) {
    cfg <- engine_no_grid(engine_quiet(form(cfg, "selectivity_age", form = "logistic")))
    cfg$data$compositions$year <- as.integer(year)
    cfg
  }
  data <- engine_data(compositions = FALSE)
  data <- engine_quiet(opal_data(fleets = data$fleets, catch = data$catch, compositions = samples))
  bio <- engine_biology(weight = data.frame(age = 1:6, value = 1:6))
  unused <- at_age(engine_config(bio, data))
  unused$likelihood$use[unused$likelihood$component == "weight_composition"] <- FALSE
  outside <- at_age(engine_config(bio, data), 1990)
  outside$timing <- outside$timing[outside$timing$process != "composition", ]
  for (cfg in list(unused, outside)) {
    expect_no_warning(e <- .opal_engine_inputs(cfg))
    expect_identical(nrow(e$composition_records), 0L)
    expect_false(anyNA(setup_quiet(cfg)$messages$id))
  }
  # A weight grid of 0.2.0 does not replace the length-weight relationship.
  cfg <- engine_config(bio, data, length_bins = c(start = 10, width = 10, count = 9))
  cfg <- engine_weight_grid(cfg, 0, 0.5, 2L)
  for (table in c("versions", "version_map", "parameters")) {
    cfg[[table]] <- cfg[[table]][!(cfg[[table]]$quantity %in% "length_weight"), ]
  }
  expect_s3_class(setup_error(cfg), "opal_setup_no_version")
})

test_that("the order of the samples in time changes no scheme (B4)", {
  # Further apart than the tolerance, though equal to 10 digits.
  a <- c(10, 90, 100)
  b <- c(10, 90 + 4e-9, 100)
  edges <- function(first, second) {
    samples <- rbind(hand_samples(list(c(1, 1)), fleet = "a", type = "length", year = 2001,
                                  edges = first),
                     hand_samples(list(c(1, 1)), fleet = "a", type = "length", year = 2002,
                                  edges = second))
    e <- .opal_engine_inputs(engine_set(hand_config(samples), "length_edge_tol", 1e-9))
    lapply(e$composition_records$scheme, function(k) e$schemes[[k]])
  }
  expect_identical(edges(a, b), rev(edges(b, a)))
  expect_false(identical(edges(a, b)[[1]]$rebin, edges(a, b)[[2]]$rebin))
})

test_that("size limits are checked without model bins too, and a range without fish is said (S2)", {
  samples <- hand_samples(list(c(5, 10, 15), c(1, 2, 3)), fleet = c("a", "b"), type = "weight",
                          year = 2002, edges = c(0, 2, 4, 6))
  cfg <- hand_config(samples)
  for (column in c("min_size", "max_size")) for (x in c(-5, Inf, -Inf, NaN)) {
    bad <- cfg
    bad$likelihood[[column]][bad$likelihood$component == "weight_composition"] <- x
    expect_match(conditionMessage(setup_error(bad)),
                 sprintf("%s %s; use a number >= 0, or NA for no limit", column, format(x)),
                 fixed = TRUE)
    expect_s3_class(setup_error(bad), "opal_setup_likelihood")
  }
  outside <- hand_limits(cfg, NA, NA, "truncate")
  k <- which(outside$likelihood$component == "weight_composition" &
               outside$likelihood$target == "a")
  outside$likelihood[k, c("min_size", "max_size")] <- list(100, 200)
  text <- paste("weight compositions of 'a' have no fish inside the size range",
                "(min_size 100, max_size 200):")
  expect_message(e <- .opal_engine_inputs(outside), paste(text, "they are not used."),
                 fixed = TRUE, class = "opal_setup_composition_outside")
  expect_identical(e$composition_records$fleet, "b")
  expect_true("setup_composition_outside" %in% setup_quiet(outside)$messages$id)
  outside$likelihood$tails[] <- "accumulate"
  expect_message(.opal_engine_inputs(outside), paste(text, "all fish go to the end bins."),
                 fixed = TRUE, class = "opal_setup_composition_outside")
  expect_no_message(.opal_engine_inputs(cfg), class = "opal_setup_composition_outside")
  # A model that still runs on the 0.2.0 engine does not get the message.
  waits <- hand_grid(hand_limits(hand_config(hand_samples(
    list(c(5, 0, 0, 0)), fleet = "a", type = "length", year = 2002, edges = seq(10, 50, 10))),
    30, 40, "truncate"), "length", 1e-7)
  expect_message(.opal_engine_inputs(waits), class = "opal_setup_composition_outside")
  expect_false("setup_composition_outside" %in% setup_quiet(waits)$messages$id)
})

test_that("the events of the indices do not depend on the names of the series (D1)", {
  cfg <- hand_indices()
  a <- cfg$timing$process == "index" & cfg$timing$target == "a1"
  cfg$timing$fraction[a] <- 0.5
  e <- .opal_engine_inputs(cfg)
  r <- e$index_records
  expect_identical(e$events$ref[r$event], r$obs)
  expect_identical(e$events$fraction[r$event] == 0.5, r$index == "a1")
  expect_equal(cfg$data$indices$value[r$row], exp(e$index_obs[r$obs]))
})

test_that("by hand: bins of width 0.1, whose edges are not exact numbers", {
  # 1 fish in each of 9 bins from 0.3: up to the bin with lower edge (k + 2) / 10
  # there are k, whatever the rounding of that edge.
  cfg <- hand_config(hand_samples(list(rep(1, 9)), fleet = "a", type = "length", year = 2002,
                                  edges = (3:12) / 10))
  cfg <- engine_set(engine_set(cfg, "length_bin_start", 0.3), "length_bin_width", 0.1)
  cfg <- engine_set(cfg, "length_edge_tol", 1e-9)
  for (k in 1:9) {
    e <- .opal_engine_inputs(hand_limits(cfg, NA, (k + 2) / 10, "truncate"))
    expect_identical(e$composition_records$n, as.numeric(k))
  }
})

test_that("by hand: weight samples keep their own edges under the default preset", {
  cfg <- hand_config(hand_samples(list(c(5, 6, 7)), fleet = "a", type = "weight", year = 2002,
                                  edges = c(0, 2.04, 4, 6)))
  cfg <- engine_set(engine_weight_grid(cfg, 0, 2, 3L), "weight_edge_tol", 0.05)
  # From 2 kg: the bin that starts at 2.04, within the tolerance.
  e <- .opal_engine_inputs(hand_limits(cfg, 2, NA, "truncate"))
  expect_equal(e$comp_obs, c(6, 7))
  expect_identical(e$schemes[[1]]$edges, c(2.04, 4, 6))
})

test_that("by hand: the end of the size range at an edge tolerance of 0", {
  # Bins from 0 by 0.3, one fish in each of 9. The bin that starts at 1.5 is the sixth. In
  # numbers of the computer 1.5 + 0.3 is a little less than the grid's 6 x 0.3.
  for (type in c("length", "weight")) {
    cfg <- hand_config(hand_samples(list(rep(1, 9)), fleet = "a", type = type, year = 2002,
                                    edges = (0:9) * 0.3))
    cfg <- if (type == "length") {
      engine_set(engine_set(cfg, "length_bin_start", 0), "length_bin_width", 0.3)
    } else {
      engine_weight_grid(cfg, 0, 0.3, 9L)
    }
    cfg <- engine_set(cfg, paste0(type, "_edge_tol"), 0)
    e <- .opal_engine_inputs(hand_limits(cfg, NA, 1.5, "truncate"))
    expect_identical(e$composition_records$n, 6)
    expect_length(e$schemes[[1]]$edges, 7L)
  }
})

test_that("by hand: legacy weight samples with other bins than the model's keep their edges", {
  cfg <- hand_config(hand_samples(list(c(3, 4)), fleet = "a", type = "weight", year = 2002,
                                  edges = c(0, 2.04, 6)), preset = "legacy")
  cfg <- engine_set(engine_weight_grid(cfg, 0, 2, 3L), "weight_edge_tol", 0.05)
  expect_identical(.opal_engine_inputs(cfg)$schemes[[1]]$edges, c(0, 2.04, 6))
})

test_that("by hand: a range without fish is said of a fleet and type, not of one sample", {
  outside <- "opal_setup_composition_outside"
  # From 20: nothing of 2001 (10 to 20 only), all of 2002 (30 to 40 only).
  cfg <- hand_config(hand_samples(list(c(5, 0, 0), c(0, 0, 5)), fleet = "a", type = "length",
                                  year = 2001:2002))
  cfg <- hand_limits(cfg, 20, NA, "truncate")
  expect_no_message(e <- .opal_engine_inputs(cfg), class = outside)
  expect_identical(e$composition_records$year, 2002L)
  # Samples that hold no fish at all: the range is not the reason.
  none <- cfg
  none$data$compositions$count[] <- 0
  expect_no_message(.opal_engine_inputs(none), class = outside)
  # A length sample outside its range, and a weight sample of the fleet without a range.
  cfg <- hand_config(rbind(
    hand_samples(list(c(5, 0, 0)), fleet = "a", type = "length", year = 2002),
    hand_samples(list(c(1, 1)), fleet = "a", type = "weight", year = 2002, edges = c(0, 2, 4))))
  k <- cfg$likelihood$component == "length_composition"
  cfg$likelihood$min_size[k] <- 20
  cfg$likelihood$tails[k] <- "truncate"
  said <- character()
  withCallingHandlers(.opal_engine_inputs(cfg), opal_setup_composition_outside = function(m) {
    said <<- c(said, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  expect_length(said, 1L)
  expect_match(said, "The length compositions of 'a' have no fish inside", fixed = TRUE)
})

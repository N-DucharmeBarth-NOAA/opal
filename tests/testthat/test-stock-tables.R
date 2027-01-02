# The tables of the stock (#311, ENGINE-SPEC R44): against calculations by hand, 0.2.0's engine
# and the walk of each draw.

common <- c("year", "step", "t", "partition", "sex", "area", "morph")

# Two fleets and quarterly steps, catch in numbers.
quarterly_model <- function(years = 2001:2003, catch = 60) {
  n <- 4 * length(years)
  when <- data.frame(year = rep(years, each = 4), season = rep(1:4, length(years)))
  d <- opal_data(
    fleets = data.frame(fleet = c("a", "b"), type = "fishery", units = "numbers"),
    catch = rbind(data.frame(fleet = "a", when, value = catch * (1 + seq_len(n) / n), units = "numbers"),
                  data.frame(fleet = "b", when[seq(2, n, by = 2), ], value = catch / 2, units = "numbers")),
    seasons = data.frame(season = rep(1:4, each = 3), month = 1:12))
  bio <- engine_biology(n_age = 12, growth = c(L1 = 45, L2 = 100, k = 0.3, A1 = 1, A2 = 5))
  cfg <- engine_config(bio, d, dt = 0.25)
  cfg <- engine_quiet(form(cfg, "selectivity_age", form = "logistic"))
  cfg <- engine_quiet(parameter_values(cfg, "selectivity", slot = "a50", version = "b", init = 1.5))
  engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
}

test_that("a small model by hand: biomass, numbers, catch, recruitment (R44)", {
  x <- s301_object(s301_config())
  hand <- s301_walk(cap = TRUE)
  numbers <- get_numbers(x)
  expect_identical(names(numbers), c(common, "age", "units", "value"))
  expect_equal(numbers$value[1:15], unlist(hand$N), tolerance = 1e-9)
  expect_identical(numbers$age[1:3], c(1, 2, 3))
  expect_equal(numbers$t, rep(2001:2006, each = 3))
  ssb <- get_ssb(x)
  expect_identical(names(ssb), c(common, "pool", "quantity", "units", "value"))
  of <- function(quantity) ssb$value[ssb$quantity == quantity]
  expect_equal(of("spawning_biomass"), hand$SB, tolerance = 1e-9)
  unfished <- s301_walk(catch = rep(0, 5), cap = TRUE)$SB
  expect_equal(of("dynamic_unfished_spawning_biomass"), unfished, tolerance = 1e-9)
  expect_equal(of("static_depletion"), hand$SB / 660, tolerance = 1e-9)
  expect_equal(of("dynamic_depletion"), hand$SB / unfished, tolerance = 1e-9)
  catch <- get_catch(x, by_age = TRUE)
  expect_identical(names(catch), c(common, "fleet", "age", "units", "value"))
  expect_equal(catch$value[is.na(catch$age)], c(40, 60, 80, 60, 20), tolerance = 1e-6)
  at_age <- Map(function(N, u, cap) N * u * cap, hand$N, hand$u, hand$cap)
  expect_equal(catch$value[!is.na(catch$age)], unlist(at_age), tolerance = 1e-9)
  recruits <- get_recruitment(x)
  expect_identical(names(recruits), c(common, "pool", "spawning_step", "units", "value"))
  expect_equal(recruits$value[1:5], vapply(hand$N, `[`, 1, 1), tolerance = 1e-9)
  expect_identical(recruits$spawning_step, c(NA, 1:5))
  # An annual model: by year as by step, the year after the model included.
  for (f in list(get_ssb, get_numbers, get_catch, get_recruitment)) {
    expect_equal(f(x, by = "year"), f(x))
  }
  # A catch has the unit of its data: numbers here, and weight.
  expect_identical(unique(get_catch(x)$units), "1000s")
  heavy <- s301_object(s301_config(units = "t"))
  expect_identical(unique(get_catch(heavy)$units), "t")
  # All ages are fully selected.
  s <- get_selectivity(x)
  expect_identical(unique(s$step), 1L)
  expect_equal(s$value[s$fleet == "a"], rep(1, 3), tolerance = 1e-9)
  f <- get_f(x)
  H <- f$value[f$quantity == "harvest_rate" & is.na(f$fleet)]
  expect_equal(H, rep(hand$u * hand$cap, each = 3), tolerance = 1e-9)
  expect_equal(f$value[f$quantity == "fishing_mortality" & f$fleet %in% "a"],
               -log(1 - rep(hand$u * hand$cap, each = 3)), tolerance = 1e-9)
})

test_that("fishing mortality of two fleets and two pulses in a quarter, where the cap acts", {
  x <- quarterly_model()
  cfg <- x$config
  e <- walk_two_pulses(.opal_object_inputs(x), parts = c(0.7, 0.3))
  pass <- .opal_engine(x$parameters, e, keep_history = TRUE)
  # Much more catch in step 2, the first with both fleets: the cap has to act.
  e$removals$catch[c(3, 4)] <- 1e5
  pass <- .opal_engine(x$parameters, e, keep_history = TRUE)
  expect_lt(min(pass$cap), 0.9)
  f <- .opal_table_f(pass, x$parameters, e, cfg, "step")
  times <- .opal_removal_times(e)
  A <- 12
  sel <- lapply(pass$selectivity[[1L]], as.vector)
  M <- as.vector(pass$biology[[1L]]$natural_mortality)
  for (step in 1:4) {
    N <- pass$numbers[, 1, step]
    F <- H_a <- matrix(0, A, 2)
    shown <- f[f$step == step & f$quantity == "harvest_rate", ]
    for (pulse in 1:2) {
      k <- which(times$step == step & abs(times$t - (2001 + (step - 1) / 4 + c(0, 0.125)[pulse])) < 1e-9)
      fleet <- match(e$removals$fleet[k], c("a", "b"))
      u <- vapply(k, function(i) e$removals$catch[i] / (sum(N * sel[[e$removals$selectivity[i]]]) + 1e-6), 1)
      H <- matrix(0, A, 2)
      for (j in seq_along(k)) H[, fleet[j]] <- u[j] * sel[[e$removals$selectivity[k[j]]]]
      H <- H * s301_cap(max(rowSums(H)))
      total <- rowSums(H)
      expect_equal(shown$value[is.na(shown$fleet) & abs(shown$t - times$t[k[1]]) < 1e-9], total,
                   tolerance = 1e-7)
      F <- F - log(1 - total) * H / total
      N <- N * (1 - total) * exp(-M / 2)
    }
    fm <- f[f$step == step & f$quantity == "fishing_mortality", ]
    # A rate for a year: the sum of a quarter times 4.
    expect_equal(fm$value[is.na(fm$fleet)], 4 * rowSums(F), tolerance = 1e-7)
    for (j in 1:2) expect_equal(fm$value[fm$fleet %in% c("a", "b")[j]], 4 * F[, j], tolerance = 1e-7)
  }
  # The two pulses of a quarter are one catch, at the start of the step.
  catch <- .opal_table_catch(pass, NULL, e, cfg, "step")
  expect_identical(anyDuplicated(catch[c("step", "fleet")]), 0L)
  expect_equal(catch$value[1], sum(pass$catch[times$step == 1]))
  expect_equal(catch$t, x$config$calendar$t_start[catch$step])
})

test_that("annual summaries of a quarterly model", {
  x <- quarterly_model()
  step <- list(n = get_numbers(x), s = get_ssb(x), c = get_catch(x, by_age = TRUE), f = get_f(x),
               r = get_recruitment(x))
  # Ages in years: 0.25 to 3. Classes 1 to 4 are the year of age 1.
  year_of_age <- function(age) ceiling(age)
  n <- get_numbers(x, by = "year")
  first <- step$n[step$n$step %in% c(1, 5, 9, 13), ]
  expect_equal(n$value, as.vector(tapply(first$value, list(year_of_age(first$age), first$year), sum)))
  expect_identical(n$year, rep(2001:2004, each = 3))
  expect_identical(n$age, rep(c(1, 2, 3), 4))
  s <- get_ssb(x, by = "year")
  expect_equal(s$value, step$s$value[step$s$step %in% c(1, 5, 9, 13)])
  expect_equal(s$t, rep(2001:2004, 4))
  catch <- get_catch(x, by = "year", by_age = TRUE)
  total <- catch[is.na(catch$age), ]
  all <- step$c[is.na(step$c$age), ]
  expect_equal(total$value[total$fleet == "a"],
               as.vector(tapply(all$value[all$fleet == "a"], all$year[all$fleet == "a"], sum)))
  at_age <- catch[!is.na(catch$age), ]
  expect_equal(as.vector(tapply(at_age$value, paste(at_age$fleet, at_age$year), sum)),
               as.vector(tapply(total$value, paste(total$fleet, total$year), sum)), tolerance = 1e-9)
  # Of 2004 only the first quarter of the recruits is in the model.
  r <- get_recruitment(x, by = "year")
  expect_identical(r$year, 2001:2003)
  expect_equal(r$value, as.vector(tapply(step$r$value, step$r$year, sum))[1:3])
  expect_equal(r$t, 2001:2003)
  # The mean over quarters and classes, with 0 where fleet b does not fish.
  f <- get_f(x, by = "year")
  expect_identical(unique(f$quantity), "fishing_mortality")
  fm <- step$f[step$f$quantity == "fishing_mortality" & step$f$fleet %in% "b", ]
  expect_true(all(fm$value[fm$step == 1] == 0) && all(fm$value[fm$step == 2] > 0))
  expect_equal(f$value[f$fleet %in% "b"],
               as.vector(tapply(fm$value, list(year_of_age(fm$age), fm$year), mean)))
})

test_that("age classes of a year, for a youngest fish of age 0 and above", {
  of <- function(first, n = 9, dt = 0.25) .opal_year_of_age(
    list(options = list(n_age = n, first_age = first)),
    list(settings = data.frame(setting = "dt", target = NA, value = dt)))
  expect_equal(of(1), c(1, 1, 1, 1, 2, 2, 2, 2, 3))
  expect_equal(of(0), c(0, 0, 0, 0, 1, 1, 1, 1, 2))
  expect_equal(of(1, 3, 1), 1:3)
  expect_equal(of(0, 3, 1), 0:2)
})

test_that("a model with partitions has rows for each, and sums over all", {
  parts_register()
  cfg <- parts_config(late = TRUE)
  e <- parts_inputs(cfg, parts_values(late = TRUE))
  pass <- .opal_engine(e$parameters, e, keep_history = TRUE)
  n <- .opal_table_numbers(pass, e$parameters, e, cfg, "step")
  name <- e$partitions$name
  expect_identical(unique(n$partition), name)
  for (p in 1:4) expect_equal(n$value[n$partition == name[p] & n$step == 3], pass$numbers[, p, 3])
  expect_identical(unique(n$sex[n$partition == name[1]]), e$partitions$sex[1])
  f <- .opal_table_f(pass, e$parameters, e, cfg, "step")
  H <- f[f$quantity == "harvest_rate" & f$fleet %in% "a" & f$step == 2 & f$partition == name[4], ]
  k <- which(.opal_removal_times(e)$step == 2 & e$removals$fleet == "a")
  expect_equal(H$value, pass$harvest_rate[k] * pass$selectivity[[1]][[e$removals$selectivity[k]]][, 4])
  catch <- .opal_table_catch_at_age(pass, e$parameters, e, cfg, "step")
  expect_setequal(catch$partition, c("all", name))
  expect_equal(catch$value[catch$partition == name[2] & catch$fleet == "a" & catch$step == 2],
               pass$catch_at_age[[k]][, 2])
  s <- .opal_table_selectivity(pass, e$parameters, e, cfg, "step")
  expect_equal(s$value[s$partition == name[3] & s$fleet == "b" & !is.na(s$age) & s$step == 1],
               pass$selectivity[[1]][[2]][, 3])
  # Recruits of all partitions together.
  r <- .opal_table_recruitment(pass, e$parameters, e, cfg, "step")
  expect_equal(r$value[2:3], colSums(pass$numbers[1, , 2:3]))
  expect_true(all(r$value > pass$numbers[1, 1, seq_len(nrow(r))]))
  expect_identical(unique(.opal_table_ssb(pass, e$parameters, e, cfg, "step")$partition), "all")
})

test_that("a curve at length of each partition", {
  parts_register()
  by <- utils::modifyList(parts_by, list(a = c("female", "male")))
  cfg <- parts_config(by = by)
  e <- parts_inputs(cfg, parts_values(by = by))
  pass <- .opal_engine(e$parameters, e, keep_history = TRUE)
  s <- .opal_table_selectivity(pass, e$parameters, e, cfg, "step")
  s <- s[s$fleet == "a" & !is.na(s$length), ]
  values <- parts_values(by = by)$a
  for (p in 1:4) {
    k <- s$partition == e$partitions$name[p]
    expect_equal(s$value[k], 1 / (1 + exp(-(s$length[k] - values$at[p]) / values$width[p])))
  }
  expect_gt(max(abs(s$value[1:9] - s$value[s$partition == e$partitions$name[3]])), 0.05)
})

test_that("selectivity at length, and a row where a curve changes only", {
  x <- engine_quiet(opal_obj(opal_setup(engine_config(), engine = "event_walk")))
  s <- get_selectivity(x)
  expect_identical(names(s), c(common, "fleet", "age", "length", "value"))
  expect_identical(unique(s$step), 1L)
  a <- s[s$fleet == "a" & !is.na(s$length), ]
  expect_equal(a$length, seq(15, 95, by = 10))
  pass <- .opal_object_pass(x)
  expect_equal(a$value, pass$selectivity_at_length[[1]][[1]]$value)
  # The curve at age is its mean over the lengths of an age.
  key <- pass$biology[[1]]$key[[1]]$value
  expect_equal(s$value[s$fleet == "a" & !is.na(s$age)], drop(t(key) %*% a$value))
})

test_that("the tables of draws are those of each draw", {
  skip_on_cran()
  x <- mcmc_attach(s301_object(mcmc_config()))
  values <- .opal_posterior_context(x)$values
  parameters <- .opal_draw_parameters(x)
  inputs <- .opal_draw_inputs(x)
  for (f in list(get_ssb, get_numbers, get_recruitment, get_f, get_selectivity,
                 function(x, ...) get_catch(x, by_age = TRUE, ...))) {
    d <- f(x, source = "mcmc", draws = c(3, 1))
    one <- f(x)
    expect_identical(names(d), c(names(one), "draw"))
    expect_identical(d$draw, rep(c(3L, 1L), each = nrow(one)))
    keys <- setdiff(names(one), "value")
    expect_equal(d[d$draw == 1, keys], one[keys], ignore_attr = "row.names")
  }
  p <- parameters(values[3, ])
  pass <- .opal_engine(p, inputs, keep_history = TRUE)
  d <- get_numbers(x, source = "mcmc", draws = 1:3)
  expect_equal(d$value[d$draw == 3], as.vector(pass$numbers), tolerance = 1e-10)
  d <- get_catch(x, by = "year", source = "mcmc", draws = 3, by_age = TRUE)
  expect_equal(d$value[!is.na(d$age)], unlist(pass$catch_at_age), tolerance = 1e-10)
  expect_identical(length(unique(get_ssb(x, source = "mcmc")$draw)), 20L)
  # Steps and classes of a year are added in a quarterly model, draw by draw.
  q <- mcmc_attach(quarterly_model(years = 2001:2002))
  step <- get_catch(q, source = "mcmc", draws = c(2, 5), by_age = TRUE)
  year <- get_catch(q, by = "year", source = "mcmc", draws = c(2, 5), by_age = TRUE)
  key <- function(d, age) paste(d$draw, d$year, d$fleet, age)
  sums <- tapply(step$value, key(step, ceiling(step$age)), sum)
  expect_equal(year$value, as.vector(sums[key(year, year$age)]))
  expect_lt(nrow(year), nrow(step))
})

test_that("arguments that make no table", {
  x <- s301_object(s301_config())
  expect_error(get_ssb(x, source = "forecast"), class = "opal_table_source")
  expect_error(get_ssb(x, draws = 1), class = "opal_table_source")
  expect_error(get_ssb(x, source = "mcmc"), "posterior draws")
  expect_error(get_catch(x, by_age = NA), "by_age")
  old <- s301_object(s301_config(), engine = "0.2.0")
  for (f in list(get_ssb, get_numbers, get_catch, get_f, get_recruitment, get_selectivity)) {
    expect_error(f(old), class = "opal_new_engine_only")
    expect_error(f(list(n_age = 3)), class = "opal_new_engine_only")
  }
})

test_that("the tables equal the report of 0.2.0's engine", {
  skip_on_cran()
  cfg <- setup_legacy_config("opakapaka")
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  old <- engine_quiet(opal_obj(opal_setup(cfg)))
  r <- engine_quiet(opal_report(old))
  fleets <- .opal_plot_meta(old)$fleets
  same <- function(a, b) expect_equal(a, as.vector(b), tolerance = 1e-10)
  s <- get_ssb(x)
  same(s$value[s$quantity == "spawning_biomass"], r$spawning_biomass_y)
  same(s$value[s$quantity == "dynamic_depletion"], r$dynamic_depletion_y)
  same(get_numbers(x)$value, t(r$number_ysa[, 1, ]))
  same(get_recruitment(x)$value, r$number_ysa[, 1, 1])
  catch <- get_catch(x)
  same(catch$value, r$catch_pred_ysf[cbind(catch$step, 1, match(catch$fleet, fleets))])
  f <- get_f(x)
  f <- f[is.na(f$fleet) & f$quantity == "harvest_rate", ]
  same(f$value, t(r$hrate_ysa[unique(f$step), 1, ]))
  curve <- get_selectivity(x)
  same(curve$value[!is.na(curve$age)], t(r$sel_fya[match(unique(curve$fleet), fleets), 1, ]))
})

test_that("selectivity of fleets and biology that the walk has no use for (#311)", {
  # A survey out of use, and a model without any catch.
  cfg <- s301_config()
  off <- s301_quiet(weights(cfg, "index", "cpue", use = FALSE))
  expect_equal(get_selectivity(s301_object(off)), get_selectivity(s301_object(cfg)))
  none <- s301_quiet(setting(cfg, "first_catch_step", 6L))
  expect_equal(get_selectivity(s301_object(none)), get_selectivity(s301_object(cfg)))
  # Another growth from step 4, in whose steps fleet "b" takes nothing.
  cfg <- engine_late("growth", c(40, 90, 0.3, 1, 5), from = 4L)
  x <- engine_quiet(opal_obj(opal_setup(engine_config(), engine = "event_walk")))
  e <- .opal_engine_inputs(cfg)
  e$removals <- e$removals[!(e$removals$fleet == "b" & e$events$step[match(e$removals$event, e$events$event)] > 3), ]
  pass <- .opal_engine(e$parameters, e, keep_history = TRUE)
  for (b in seq_along(pass$selectivity)) pass$selectivity[[b]][2] <- list(NULL)
  s <- .opal_table_selectivity(pass, e$parameters, e, cfg, "step")
  full <- .opal_table_selectivity(.opal_engine(.opal_engine_inputs(cfg)$parameters, .opal_engine_inputs(cfg),
                                               keep_history = TRUE), e$parameters, e, cfg, "step")
  expect_equal(s, full)
  expect_identical(unique(s$step[s$fleet == "b" & !is.na(s$age)]), c(1L, 4L))
})

test_that("a partition that a fleet does not fish has a selectivity of 0, also at length (#311)", {
  parts_register()
  by <- utils::modifyList(parts_by, list(a = c("female", "male")))
  cfg <- parts_config(by = by)
  e <- parts_inputs(cfg, parts_values(by = by))
  pass <- .opal_engine(e$parameters, e, keep_history = TRUE)
  number <- .opal_engine_selectivity_at(e, "a", 1L)
  rows <- which(e$selectivity$selectivity == number)
  gone <- e$partition_sets[[e$selectivity$partition_set[rows[1]]]]
  before <- .opal_table_selectivity(pass, e$parameters, e, cfg, "step")
  # Fleets and steps keep their number, and one of its rows is not there.
  e$selectivity <- e$selectivity[-rows[1], ]
  local_mocked_bindings(.opal_engine_selectivity_at = function(inputs, fleet, step) {
    rep(match(fleet, unique(before$fleet)), length(step))
  })
  s <- .opal_table_selectivity(pass, e$parameters, e, cfg, "step")
  k <- s$fleet == "a" & !is.na(s$length)
  out <- s$partition %in% e$partitions$name[gone]
  expect_true(all(s$value[k & out] == 0))
  expect_equal(s$value[k & !out], before$value[before$fleet == "a" & !is.na(before$length) &
                                                 !before$partition %in% e$partitions$name[gone]])
})

test_that("a model without any catch has tables with the same columns, without rows (#311)", {
  cfg <- s301_config()
  x <- s301_object(s301_quiet(setting(cfg, "first_catch_step", 6L)))
  types <- function(d) vapply(d, function(v) class(v)[1], "")
  for (by in c("step", "year")) for (by_age in c(FALSE, TRUE)) {
    d <- get_catch(x, by = by, by_age = by_age)
    expect_identical(nrow(d), 0L)
    expect_identical(types(d), types(get_catch(s301_object(cfg), by = by, by_age = by_age)))
  }
  f <- get_f(x)
  expect_identical(types(f), types(get_f(s301_object(cfg))))
  expect_true(all(is.na(f$fleet)) && all(f$value == 0))
  expect_error(plot_catch(x), class = "opal_plot_no_catch")
  expect_error(plot_hrate(x), class = "opal_plot_no_catch")
})

test_that("the spawning step of recruits is that of their parents (#311)", {
  x <- quarterly_model(years = 2001:2002)
  e <- .opal_object_inputs(x)
  pass <- .opal_object_pass(x)
  table <- function(e, by = "step") .opal_table_recruitment(pass, x$parameters, e, x$config, by)
  expect_identical(table(e)$spawning_step, c(NA, 1:8))
  # As with a delay of a step: the fish that settle at the end of step s + 1 are those of step s.
  late <- e
  late$settlement$step <- e$settlement$step - 1L
  late$settlement <- late$settlement[-1, ]
  expect_identical(table(late)$spawning_step, c(NA, NA, 1:7))
  # Spawning in the first quarter only.
  one <- e
  one$settlement <- e$settlement[e$settlement$step %in% c(1, 5), ]
  expect_identical(table(one)$spawning_step, c(NA, 1L, NA, NA, NA, 5L, NA, NA, NA))
  # A year has one where its recruits are of one spawning.
  expect_identical(table(one, "year")$spawning_step, c(1L, 5L))
  expect_identical(table(e, "year")$spawning_step, c(NA_integer_, NA_integer_))
  expect_equal(table(e, "year")$value, c(sum(table(e)$value[1:4]), sum(table(e)$value[5:8])))
})

test_that("a flow by step has the time at which the step begins, whoever takes it first (#311)", {
  x <- quarterly_model(years = 2001:2002)
  e <- walk_two_pulses(.opal_object_inputs(x), parts = c(0.7, 0.3))
  # Fleet "b" takes its catch in the second pulse only, fleet "a" nothing in step 4.
  times <- .opal_removal_times(e)
  late <- abs(times$t - x$config$calendar$t_start[times$step]) > 1e-9
  e$removals <- e$removals[!(e$removals$fleet == "b" & !late) & !(e$removals$fleet == "a" & times$step == 4), ]
  pass <- list(catch = e$removals$catch, catch_at_age = lapply(seq_len(nrow(e$removals)), function(i) numeric(12)))
  for (table in list(.opal_table_catch, .opal_table_catch_at_age)) {
    d <- table(pass, NULL, e, x$config, "step")
    expect_equal(d$t, x$config$calendar$t_start[d$step])
  }
  expect_true(4 %in% d$step)
})

test_that("get_f() has the fleets in the order of the data (#311)", {
  d <- engine_data()
  d$catch <- rbind(data.frame(fleet = "a", year = 2002:2005, value = 10), data.frame(
    fleet = "b", year = 2001:2005, value = 10))[c("fleet", "year", "value")]
  d$catch$units <- "t"
  d <- engine_quiet(opal_data(fleets = d$fleets, catch = d$catch, indices = d$indices))
  x <- engine_quiet(opal_obj(opal_setup(engine_config(data = d), engine = "event_walk")))
  expect_identical(x$engine_inputs$removals$fleet[1], "b")
  f <- get_f(x)
  expect_identical(unique(f$fleet[f$quantity == "fishing_mortality"]), c(NA, "a", "b"))
})

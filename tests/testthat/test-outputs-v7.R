# The table `outputs` on the new engine (#303): R/engine-outputs.R and R/opal-outputs.R. The
# numbers to compare with are worked out in helper-outputs-v7.R.

# The estimates of a fit as outputs_by_hand() and s301_joint() take them.
outputs_start <- function(fit) {
  # The deviations have another name in the model by hand.
  stats::setNames(fit$fit$parameters[c("log_B0", "log_cpue_q", "rdev_est")],
                  c("log_B0", "log_cpue_q", "rdev_y"))
}

outputs_joint <- function() {
  s301_joint(rec_lambda = 1, prior = list(log_B0 = c(log(700), 0.3)), b = rep(1, 5))
}

# Values and standard errors ---------------------------------------------------------------

test_that("each quantity has its value and standard error, with penalised deviations (#303)", {
  fit <- outputs_fit()
  got <- outputs_of(fit, outputs_table())
  p <- outputs_start(fit)
  by_hand <- function(x) unname(outputs_by_hand(x[1], x[3:7]))
  expect_equal(got$value, by_hand(unlist(p)), tolerance = 1e-12)
  tape <- RTMB::MakeADFun(outputs_joint(), p, silent = TRUE)
  se <- outputs_se(by_hand, unlist(p), solve(tape$he(tape$par)))
  # Nothing estimated moves the depletion of the first step.
  first <- got$step == 1 & grepl("depletion", got$quantity)
  expect_identical(which(is.na(got$se)), which(first))
  expect_equal(got$se[!first], se[!first], tolerance = 1e-7)
})

test_that("each quantity has its value and standard error, with random deviations (#303)", {
  fit <- outputs_fit(random = TRUE)
  got <- outputs_of(fit, outputs_table())
  p <- outputs_start(fit)
  by_hand <- function(x) unname(outputs_by_hand(x[1], x[3:7]))
  expect_equal(got$value, by_hand(unlist(p)), tolerance = 1e-12)
  marginal <- RTMB::MakeADFun(outputs_joint(), p, random = "rdev_y", silent = TRUE)
  V <- solve(stats::optimHess(marginal$par, marginal$fn, marginal$gr))
  joint <- RTMB::MakeADFun(outputs_joint(), p, silent = TRUE)
  se <- outputs_se(by_hand, unlist(p), V, joint$he(joint$par))
  first <- got$step == 1 & grepl("depletion", got$quantity)
  expect_equal(got$se[!first], se[!first], tolerance = 1e-6)
  # Those of the fixed effects alone would be smaller.
  fixed <- outputs_se(function(x) by_hand(c(x, p$rdev_y)), unlist(p)[1:2], V)
  expect_true(all(fixed[got$quantity == "recruitment"][-1] <
                    0.95 * got$se[got$quantity == "recruitment"][-1]))
})

test_that("on a bundled model every row is that of opal 0.2.0 (#303)", {
  cfg <- setup_legacy_config("opakapaka")
  new <- s301_fit(cfg)
  old <- s301_fit(s301_object(cfg, engine = "0.2.0"))
  tape <- opal_rtmb(old)
  par <- old$fit$opt$par
  expected <- s301_quiet(RTMB::sdreport(tape, par.fixed = par, hessian.fixed = tape$he(par)))
  # As a user asks for them.
  got <- s301_quiet(RTMB::sdreport(opal_rtmb(new)))
  expect_identical(unique(names(got$value)), cfg$outputs$quantity[1:4])
  expect_equal(unname(got$value), unname(expected$value), tolerance = 1e-9)
  expect_equal(got$sd, expected$sd, tolerance = 1e-5)
  # All rows, against the numbers at age that 0.2.0's engine makes, on a tape of their own.
  table <- cfg$outputs
  table$adreport <- TRUE
  ages <- index <- table[6, ]
  ages$age_lower <- 2
  ages$age_upper <- 5
  index$quantity <- "vulnerable_biomass"
  index$target <- cfg$data$indices$index[1]
  table <- rbind(table, ages, index)
  x <- suppressMessages(opal_update(new, outputs = table))
  stored <- opal_derived(x, "outputs")
  both <- walk_both(cfg)
  more <- RTMB::MakeADFun(function(p) {
    engine <- old_engine(p, old$data)
    N <- engine$number_ysa[, 1, ]
    # The first class has age 0, so that ages 2 to 5 are classes 3 to 6.
    V <- old_records(both, engine)$vulnerable[both$e$index_records$index == index$target]
    values <- c(N[, 1], RTMB::rowSums(N), RTMB::rowSums(N[, 3:6]), V - 1e-6)
    RTMB::ADREPORT(values)
    engine$objective
  }, old$parameters, map = old$map, silent = TRUE)
  more <- s301_quiet(RTMB::sdreport(more, par.fixed = par, hessian.fixed = tape$he(par)))
  expect_equal(stored$value, unname(c(expected$value, more$value)), tolerance = 1e-9)
  expect_equal(stored$se, c(expected$sd, more$sd), tolerance = 1e-6)
})

test_that("rows added after a fit are those of a fit that had them from the start (#303)", {
  for (random in c(FALSE, TRUE)) {
    cfg <- outputs_config(random)
    cfg$outputs <- outputs_table(cfg)
    before <- s301_fit(cfg)
    after <- suppressMessages(opal_update(outputs_fit(random), outputs = cfg$outputs))
    expect_equal(before$fit$opt$par, after$fit$opt$par, tolerance = 1e-9)
    expect_equal(opal_derived(after, "outputs"), opal_derived(before, "outputs"),
                 tolerance = 1e-7)
    expect_identical(after$configuration$outputs_id, before$configuration$outputs_id)
  }
})

# The table that is stored --------------------------------------------------------------------

test_that("the stored table names its rows by the configuration and by time (#303)", {
  got <- outputs_of(outputs_fit(), outputs_table())
  expect_named(got, c("year", "step", "t", "partition", "sex", "area", "morph", "quantity",
                      "target", "age_lower", "age_upper", "units", "value", "se"))
  expect_identical(unique(got$partition), "all")
  numbers <- got[got$quantity == "numbers" & got$age_lower %in% 2, ]
  expect_equal(numbers$year, 2001:2006)
  expect_equal(numbers$step, 1:6)
  expect_equal(numbers$t, 2001:2006)
  expect_identical(unique(numbers$units), "1000s")
  index <- got[got$quantity == "vulnerable_biomass", ]
  expect_identical(unique(index$target), "cpue")
  expect_equal(index$year, 2001:2005)
  # The index is in numbers.
  expect_identical(unique(index$units), "1000s")
  # Spawning output is biomass with the default fecundity only.
  expect_identical(unique(got$units[got$quantity == "spawning_biomass"]), NA_character_)
  weighed <- engine_config(engine_quiet(engine_biology(fecundity = NULL)))
  expect_true(.opal_spawning_is_biomass(weighed))
  expect_identical(.opal_output_unit(list(quantity = "spawning_biomass"), weighed, NULL), "t")
  expect_identical(.opal_output_unit(list(quantity = "static_depletion"), weighed, NULL),
                   NA_character_)
  # The end of a quarterly model: another year only after its last quarter.
  steps <- data.frame(step = 1:6, year = rep(2001:2002, c(4, 2)), step_in_year = c(1:4, 1:2),
                      t_start = 2001 + (0:5) / 4, dt = 0.25)
  row <- list(quantity = "numbers")
  expect_equal(utils::tail(.opal_output_times(row, list(steps = steps)), 1),
               data.frame(year = 2002L, step = 7L, t = 2002.5), ignore_attr = TRUE)
  expect_equal(utils::tail(.opal_output_times(row, list(steps = steps[1:4, ])), 1),
               data.frame(year = 2002L, step = 5L, t = 2002), ignore_attr = TRUE)
})

test_that("ages are in years, limits included (#303)", {
  row <- function(lower, upper) data.frame(age_lower = lower, age_upper = upper)
  # Quarterly classes from 0.25 years on; 0.1 steps are not exact in binary.
  age <- (1:12) * 0.25
  expect_identical(.opal_output_age_classes(row(1, 2), age), 4:8)
  expect_identical(.opal_output_age_classes(row(NA, 0.5), age), 1:2)
  expect_identical(.opal_output_age_classes(row(2.6, NA), age), 11:12)
  expect_identical(.opal_output_age_classes(row(0.3, 0.7), (1:9) * 0.1), 3:7)
  expect_identical(.opal_output_age_classes(row(2.1, 2.2), age), integer())
})

test_that("a quarterly bundled model counts its ages in quarters (#303)", {
  cfg <- setup_legacy_config("io_yft")
  inputs <- s301_setup(cfg)$engine_inputs
  cfg$outputs <- transform(cfg$outputs[6, ], adreport = TRUE, age_lower = 1, age_upper = 2)
  inputs$outputs <- .opal_engine_outputs(cfg, inputs)
  walk <- .opal_engine(inputs$parameters, inputs, keep_history = TRUE)
  first <- inputs$options$first_age
  classes <- which((first + seq_len(inputs$options$n_age) - 1) %in% 4:8)
  expect_length(classes, 5)
  expect_equal(.opal_output_value(inputs$outputs[[1]], walk, inputs),
               colSums(walk$numbers[classes, 1, ]))
})

# Partitions --------------------------------------------------------------------------------

test_that("quantities by partition are those of each partition (#303)", {
  parts_register()
  cfg <- parts_config()
  cfg$outputs <- outputs_table(cfg, ages = c(2, 4), by_partition = TRUE)
  values <- parts_values()
  e <- parts_inputs(cfg, values)
  e$outputs <- .opal_engine_outputs(cfg, e)
  r <- parts_reference(values, B0 = exp(e$parameters$log_B0))
  walk <- .opal_engine(e$parameters, e, keep_outputs = TRUE)
  got <- lapply(e$outputs, function(row) {
    matrix(.opal_output_value(row, walk, e), ncol = 4)
  })
  names(got) <- paste0(cfg$outputs$quantity, ifelse(is.na(cfg$outputs$age_lower), "", "_2_4"))
  mature <- vapply(1:4, function(p) c(0, rep(values$a50[p], 5)), numeric(6))
  by <- function(f) t(vapply(1:6, function(k) f(r$numbers[, , k]), numeric(4)))
  SB <- by(function(N) colSums(N * mature))
  # The unfished equilibrium of each partition, a quarter of the recruits in each.
  unfished <- vapply(1:4, function(p) {
    L <- exp(-values$M[p] * 0:5)
    L[6] <- L[6] / (1 - exp(-values$M[p]))
    r$R0 / 4 * sum(L * mature[, p])
  }, 1)
  expect_equal(got$spawning_biomass, SB, tolerance = 1e-9)
  expect_equal(got$static_depletion, SB / rep(unfished, each = 6), tolerance = 1e-9)
  expect_equal(got$dynamic_depletion, SB / got$dynamic_unfished_spawning_biomass)
  expect_equal(got$recruitment, by(function(N) N[1, ]), tolerance = 1e-9)
  expect_equal(got$numbers, by(colSums), tolerance = 1e-9)
  expect_equal(got$numbers_2_4, by(function(N) colSums(N[2:4, ])), tolerance = 1e-9)
  V <- t(vapply(1:5, function(y) vapply(1:4, function(p) {
    r$meets(r$numbers[, , y], "a", e$index_records$in_weight[1], partitions = p, year = y)
  }, 1), numeric(4)))
  expect_equal(got$vulnerable_biomass, V, tolerance = 1e-9)
  # The partitions differ, so that no two of them can be exchanged.
  expect_true(all(apply(V, 1, function(v) min(dist(v)) > 1e-3 * max(v))))
  # The rows that are no ratio sum to those that are not by partition.
  total <- cfg
  total$outputs$by_partition <- FALSE
  rows <- .opal_engine_outputs(total, e)
  for (k in c(1, 2, 5:8)) {
    expect_equal(.opal_output_value(rows[[k]], walk, e), rowSums(got[[k]]), tolerance = 1e-12)
  }
  # The table has the partitions in the order of the values.
  table <- .opal_output_table(cfg, e, walk)
  expect_equal(table$value, unlist(got, use.names = FALSE))
  # A total and its parts in one table.
  both <- cfg
  both$outputs <- rbind(cfg$outputs[6, ], transform(cfg$outputs[6, ], by_partition = FALSE))
  expect_no_error(.opal_check_structure(both))
  named_all <- both
  named_all$partition_groups$partition[
    named_all$partition_groups$partition == named_all$partitions$partition[1]] <- "all"
  named_all$partitions$partition[1] <- "all"
  expect_error(.opal_check_structure(named_all), "give it another name",
               class = "opal_setup_partition_group")
  expect_error(.opal_check_structure(within(both, outputs <- outputs[c(1, 1), ])),
               class = "opal_setup_duplicate")
  e2 <- e
  e2$outputs <- .opal_engine_outputs(both, e)
  parts <- .opal_output_table(both, e2, walk)
  expect_identical(as.vector(table(parts$partition)), rep(6L, 5))
  expect_equal(parts$value[parts$partition == "all"],
               rowSums(matrix(parts$value[parts$partition != "all"], 6)))
  numbers <- table[table$quantity == "numbers", ]
  expect_identical(unique(numbers$partition), e$partitions$name)
  expect_identical(numbers$sex, rep(rep(c("female", "male"), each = 12), 2))
  # Recruits by the step in which they enter, 0 where none do.
  fewer <- e
  fewer$settlement <- e$settlement[-2, ]
  records <- walk
  records$records$recruits <- walk$records$recruits[-2]
  recruits <- do.call(rbind, .opal_output_recruits(records, fewer))
  expect_equal(recruits[-3, ], got$recruitment[-3, ])
  expect_identical(recruits[3, ], numeric(4))
  # Partitions that do not spawn have no depletion.
  parts_without <- replace(values, "a50", list(c(values$a50[1:2], 0, 0)))
  e3 <- parts_inputs(cfg, parts_without)
  e3$outputs <- e$outputs
  males <- .opal_output_table(cfg, e3, .opal_engine(e3$parameters, e3))
  males <- males[grepl("^male", males$partition) & grepl("depletion", males$quantity), ]
  expect_true(all(is.na(males$value)) && !any(is.nan(males$value)))
  # Standard errors on the tape against finite differences, for a covariance given.
  free <- c("log_B0", "rdev_est")
  map <- lapply(e$parameters[setdiff(names(e$parameters), free)], function(p) {
    factor(rep(NA, length(p)))
  })
  tape <- .opal_engine_object(e, .opal_engine_objective, map = map, silent = TRUE)
  H <- crossprod(matrix(sin(1:36), 6)) + 20 * diag(6)
  report <- s301_quiet(RTMB::sdreport(tape, par.fixed = tape$par, hessian.fixed = H))
  f <- function(par) {
    walk <- .opal_engine(tape$env$parList(par), e, keep_outputs = TRUE)
    unlist(lapply(e$outputs, .opal_output_value, walk, e))
  }
  expect_equal(unname(report$value), table$value, tolerance = 1e-12)
  expect_equal(report$sd, outputs_se(f, tape$par, solve(H)), tolerance = 1e-6)
})

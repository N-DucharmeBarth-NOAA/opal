# The inputs of the new engine, state part (#298; dev/ENGINE-SPEC.md section 3):
# partitions, length bins, versions, biology, parameters, priors and options.
# The adapter's inputs for the 0.2.0 engine are an independent way to most of them. The
# small models are in helper-engine-inputs.R.

# Mean length at age as 0.2.0 computes it from its own inputs (opal_model()).
adapter_growth <- function(inputs) {
  x <- c(inputs$parameters, inputs$data)
  model <- x$growth_model %||% "vonB"
  if (model == "cessation") {
    return(get_growth(x$n_age, x$A1, x$A2, growth_model = model, L0 = exp(x$log_L0),
                      log_rmax = x$log_rmax, log_k_gc = x$log_k_gc, t50 = x$t50_gc,
                      age_offset = x$growth_age_offset %||% 0))
  }
  get_growth(x$n_age, x$A1, x$A2, exp(x$log_L1), exp(x$log_L2), x$log_k,
             log_k_mult = x$log_k_mult, k_mult_ages = x$k_mult_ages,
             plus_group_adjust = isTRUE(x$growth_plus_group_adjust), growth_model = model,
             b = x$richards_b)
}

# Compares the inputs with the adapter's, element by element.
expect_equal_adapter <- function(cfg, tolerance = 1e-12) {
  e <- .opal_engine_inputs(cfg)
  ctx <- NULL
  inputs <- engine_quiet(.opal_setup_inputs(cfg, on_context = function(x) ctx <<- x))
  data <- .opal_fill_length_grid(inputs$data)
  close <- function(x, y, label) {
    expect_equal(as.numeric(x), as.numeric(y), tolerance = tolerance, label = label)
  }
  # The version of a target, and where its values are.
  version <- function(quantity, target) {
    r <- e$version_index[e$version_index$quantity == quantity &
                           e$version_index$target %in% target, ]
    expect_identical(nrow(r), 1L)
    r$version
  }
  positions <- function(name) engine_positions(name, e, cfg, inputs, ctx)
  opal_names <- .opal_parameter_spec$parameter[match(names(inputs$parameters),
                                                     .opal_parameter_spec$engine)]
  given <- names(inputs$parameters)[opal_names %in% cfg$parameters$parameter]
  expect_setequal(names(e$parameters), engine_vector(given))
  bound <- list()
  for (name in names(inputs$parameters)) {
    if (!(name %in% given)) next
    vector <- engine_vector(name)
    at <- positions(name)
    has <- !is.na(at)
    value <- as.vector(inputs$parameters[[name]])
    # An infinite log scale value is 0 in the table.
    close(e$parameters[[vector]][at[has]], value[has], name)
    old <- inputs$map[[name]]
    old <- if (is.null(old)) seq_along(value) else as.integer(old)
    new <- e$map[[vector]]
    new <- if (is.null(new)) seq_along(e$parameters[[vector]]) else as.integer(new)
    new <- new[at]
    # The same elements are fixed (or have no value) and the same are one parameter.
    expect_identical(is.na(new), is.na(old), label = paste("fixed elements of", name))
    expect_identical(match(new, unique(new)), match(old, unique(old)), label = paste("map of", name))
    if (!(name %in% inputs$random)) {
      first <- match(sort(unique(old)), old)
      b <- e$bounds[e$bounds$parameter == vector, ]
      expect_identical(b$position, seq_along(e$parameters[[vector]]))
      bound[[name]] <- b[match(at[first], b$position), c("lower", "upper")]
    }
    prior <- data$priors[[name]]
    p <- e$priors[e$priors$parameter == vector & e$priors$use, ]
    if (is.null(prior)) {
      expect_identical(nrow(p), 0L, label = paste("priors of", name))
    } else {
      weight <- rep_len(if (is.null(prior$lambda)) 1 else prior$lambda, length(value))
      row <- match(at, p$position)
      # 0.2.0 has a weight of 0 where an element has no prior.
      on <- which(weight != 0 & has)
      expect_false(anyNA(row[on]), label = paste("missing priors of", name))
      expect_true(all(is.na(row[-on]) | p$lambda[row[-on]] == 0) || !length(row[-on]))
      expect_identical(unique(p$distribution[row[on]]), prior$type)
      close(p$par1[row[on]], rep_len(prior$par1, length(value))[on], paste("prior par1 of", name))
      close(p$par2[row[on]], rep_len(prior$par2, length(value))[on], paste("prior par2 of", name))
      close(p$lambda[row[on]], weight[on], paste("prior lambda of", name))
    }
  }
  # An imported model without bounds has none here; its table holds the defaults.
  if (!is.null(inputs$bounds)) {
    bound <- do.call(rbind, bound)
    close(bound$lower, inputs$bounds$lower, "lower bounds")
    close(bound$upper, inputs$bounds$upper, "upper bounds")
  }
  expect_identical(e$random, engine_vector(as.character(inputs$random)))

  # The initial F of a fleet without a value is in the code of 0.2.0, not in its data.
  for (name in setdiff(names(e$constants), "log_init_F_f")) {
    close(e$constants[[name]], data[[name]], name)
  }
  close(e$length_bins$lower, data$len_lower, "len_lower")
  close(e$length_bins$upper, data$len_upper, "len_upper")
  close(e$length_bins$mid, data$len_mid, "len_mid")
  expect_equal(e$options$n_age, data$n_age)
  expect_equal(e$options$first_age, data$min_age %||% 1)
  expect_identical(e$options$growth_plus_group == "ss3_approximation",
                   isTRUE(data$growth_plus_group_adjust))
  weights <- get_lambdas(data)
  close(e$options$lambda_recruitment, weights$rec, "lambda_recruitment")
  close(e$options$lambda_initial_recruitment, weights$init_rec, "lambda_initial_recruitment")
  close(e$options$lambda_prior, weights$prior, "lambda_prior")
  close(e$options$lambda_penalty, weights$penalty, "lambda_penalty")
  expect_identical(nrow(e$steps), as.integer(data$n_year))

  b <- e$biology
  expect_identical(nrow(b), 1L)
  form <- e$versions$form
  expect_identical(form[b$growth], c(vonB = "von_bertalanffy", richards = "richards",
                                     cessation = "cessation")[[data$growth_model %||% "vonB"]])
  expect_identical(form[b$growth_variability], data$growth_sd_model %||% "cv")
  for (f in seq_along(ctx$fleets)) {
    v <- version(ctx$sel_quantity[f], ctx$fleets[f])
    expect_identical(form[v], ctx$sel_form[f])
  }
  if (nrow(e$initial_ages)) {
    # Age classes that share an estimate read the first of them (#361).
    level <- as.integer(e$map$init_rdev_a %||% seq_along(e$parameters$init_rdev_a))
    shared <- !is.na(level)
    expected <- seq_along(level)
    expected[shared] <- match(level[shared], level)
    expect_identical(e$initial_ages$deviation, expected)
    close(e$initial_ages$bias_adjustment, data$init_bias_adj_a %||% rep(0, nrow(e$initial_ages)),
          "init_bias_adj_a")
  }
  if (!is.null(data$k_mult_ages)) {
    k <- e$version_values[e$version_values$parameter == "log_k_mult", ]
    expect_equal(k$index[order(k$position)] + e$options$first_growth_age - 1, data$k_mult_ages)
  }
  # What the message on bias adjustments reads.
  new <- .opal_bias_engine_inputs(e)
  for (block in .opal_bias_blocks) {
    expect_identical(.opal_bias_estimated(new, block$parameter),
                     .opal_bias_estimated(inputs, block$parameter))
    close(.opal_bias_values(new, block), .opal_bias_values(inputs, block), block$vector)
    expect_identical(.opal_bias_refusals(new, block), .opal_bias_refusals(inputs, block))
  }
  expect_identical(.opal_bias_random(new), as.character(.opal_bias_random(inputs)))
  close(.opal_engine_growth_at_start(e)$mean, adapter_growth(inputs), "mean length at age")
  invisible(e)
}

test_that("the inputs equal the adapter's for the bundled models", {
  for (model in names(setup_legacy_sources())) expect_equal_adapter(setup_legacy_config(model))
  expect_equal_adapter(engine_quiet(opal_config(
    io_yft_obs, dt = 0.25, catch_method = "harvest_rate", biology = engine_biology(
      growth = c(L1 = 40, L2 = 140, k = 0.4, A1 = 0.25, A2 = 6), n_age = 24))))
})

test_that("the inputs equal the adapter's for small swordfish- and albacore-like models", {
  e <- expect_equal_adapter(engine_swordfish())
  # A mirror has one version, held once.
  sel <- e$version_index[e$version_index$quantity == "selectivity_length", ]
  expect_identical(sel$version[sel$target == "taiwan"], sel$version[sel$target == "japan"])
  expect_identical(length(e$parameters$par_sel), 3L * 6L)
  e <- expect_equal_adapter(engine_albacore())
  # Initial F of the fleets that have it, by name; the deviations of ages 2 on are one.
  expect_identical(e$initial_removals$fleet, c("a", "m", "z"))
  expect_equal(exp(e$parameters$log_init_F_f[e$initial_removals$initial_f]), c(0.3, 0.2, 0.1))
  expect_identical(e$versions$name[engine_selectivity_version(e, e$initial_removals$selectivity)],
                   c("a", "z", "z"))
  expect_identical(nlevels(e$map$init_rdev_a), 2L)
  expect_identical(length(unique(e$map$init_rdev_a[2:6])), 1L)
  expect_identical(unique(e$initial_removals$source), "parameters")
  # A fleet without an initial F removes nothing; 0.2.0 needs a row for each.
  cfg <- engine_albacore()
  cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter == "initial_f" &
                                       cfg$parameters$target %in% "m"), ]
  expect_identical(.opal_engine_inputs(cfg)$initial_removals$fleet, c("a", "z"))
  # Under the legacy preset it has the 1e-8 of 0.2.0, held in the constants.
  cfg$settings$value[[which(cfg$settings$setting == "preset")]] <- "legacy"
  e <- .opal_engine_inputs(cfg)
  r <- e$initial_removals
  expect_identical(r$fleet, c("a", "z", "m"))
  expect_identical(r$source, c("parameters", "parameters", "constants"))
  expect_identical(e$versions$name[engine_selectivity_version(e, r$selectivity)],
                   c("a", "z", "z"))
  expect_identical(length(e$parameters$log_init_F_f), 2L)
  expect_identical(e$constants$log_init_F_f[r$initial_f[3]], log(1e-8))
})

test_that("the options name the catch method and what the penalty reads", {
  o <- .opal_engine_inputs(engine_config())$options
  expect_identical(o$catch_method, "harvest_rate")
  expect_identical(o$penalty_reads, "largest_rate")
  expect_identical(c(o$cap_eps, o$catch_penalty_eps), c(0.001, 0.001))
  o <- .opal_engine_inputs(setup_legacy_config("opakapaka"))$options
  expect_identical(o$catch_method, "harvest_rate")
  expect_identical(o$penalty_reads, "sum_of_rates")
})

test_that("a table without rows has columns without values", {
  e <- .opal_engine_inputs(engine_config())
  expect_identical(nrow(e$initial_removals), 0L)
  expect_identical(unique(lengths(e$initial_removals)), 0L)
})

test_that("a model with one age class is refused", {
  cfg <- engine_config()
  cfg$settings$value[[which(cfg$settings$setting == "n_age")]] <- 1L
  at_age <- c("natural_mortality", "maturity", "fecundity", "sex_ratio")
  cfg$parameters <- cfg$parameters[!(cfg$parameters$quantity %in% at_age &
                                       cfg$parameters$index %in% 2:6), ]
  expect_error(.opal_engine_inputs(cfg), "at least two age classes", class = "opal_setup_setting")
  expect_error(suppressMessages(opal_setup(cfg)), "at least two age classes")
})

test_that("ages, forms and units: other growth, dt and min_age equal the adapter's", {
  expect_equal_adapter(engine_config(engine_biology(
    growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 5, b = 1.4), growth_form = "richards")))
  expect_equal_adapter(engine_config(engine_biology(growth_form = "cessation")))
  # Quarterly: ages in steps, rates per step.
  e <- expect_equal_adapter(engine_config(
    engine_biology(growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 0.25, A2 = 5), n_age = 24),
    dt = 0.25))
  expect_equal(c(e$constants$A1, e$constants$A2), c(1, 20))
  expect_equal(e$constants$M, rep(0.05, 24))
  expect_equal(exp(e$parameters$log_k), 0.075)
  expect_equal(e$options$first_age, 1)
  # A model of 0.2.0 with min_age 0 counts the ages of growth from 1 all the same (#360).
  e <- expect_equal_adapter(engine_import(engine_config(), 0))
  expect_identical(e$options$first_age, 0)
  expect_identical(e$options$first_growth_age, 1)
  expect_identical(e$options$catchability_unit, "centred")
})

test_that("K multipliers of an import belong to the age classes, whatever min_age is", {
  # 0.2.0 counts the ages of growth from 1: its multipliers at 2 to 4 are those of the classes 2
  # to 4, also with min_age 0, where these are shown as 1 to 3 years old.
  cfg <- engine_import(engine_multipliers(engine_config()), 0)
  e <- expect_equal_adapter(cfg)
  # Multipliers add up over the ages, and Linf has K of the oldest age (SS3).
  k <- 0.3 * cumprod(c(1, 0.9, 1.1, 1.2, 1))
  linf <- 20 + 60 / (1 - exp(-k[5] * (5 - 1)))
  length <- linf + (20 - linf) * exp(-c(0, cumsum(k)))
  expect_equal(.opal_engine_growth_at_start(e)$mean, length, tolerance = 1e-10)
  # The largest fish of setup's message is the one of the model's curve, with the plus group's
  # approximation as well. The CV is on the line from 0.1 at 20 cm to 0.12 at 80 cm.
  text <- function(cfg) {
    m <- setup_quiet(cfg)$messages
    m$text[m$id == "setup_bins_grid_short"]
  }
  top <- function(L) format(signif(L * (1 + 2 * (0.1 + 0.02 * (L - 20) / 60)), 4))
  expect_match(text(cfg), sprintf("below %s cm", top(length[6])), fixed = TRUE)
  j <- 0:6
  plus <- sum(exp(-0.2 * j) * (length[6] + j / 6 * (linf - length[6]))) / sum(exp(-0.2 * j))
  expect_match(text(engine_quiet(setting(cfg, "growth_plus_group", "ss3_approximation"))),
               sprintf("below %s cm", top(plus)), fixed = TRUE)
})

# Models that 0.2.0 runs, as its users have them: nothing is shifted.
test_that("imports with min_age 0 or 3 and multipliers up to the oldest class run as in 0.2.0", {
  source <- engine_source(engine_multipliers(engine_config()), 1)
  k <- 0.3 * cumprod(c(1, 0.9, 1, 1.1, 1))
  linf <- 20 + 60 / (1 - exp(-0.3 * 0.9 * 1.1 * 1.2 * 4))
  for (min_age in c(0L, 3L)) {
    d <- source$data
    d$min_age <- min_age
    d$age_a <- min_age + 0:5
    d$k_mult_ages <- c(2L, 4L, 6L)
    direct <- engine_quiet(opal_rtmb(opal_obj(d, source$parameters, map = source$map)))
    cfg <- engine_quiet(opal_from_legacy(d, list(first_year = 2001, dt = 1), source$parameters,
                                         source$map))
    rows <- cfg$parameters[cfg$parameters$parameter == "growth_k_multiplier", , drop = FALSE]
    expect_identical(rows$index, c(2L, 4L, 6L))
    # Shown by the age of their classes.
    shown <- .opal_row_elements(rows, cfg)$age
    expect_identical(shown, as.numeric(min_age + c(1, 3, 5)))
    # From the source's record, and from the tables alone.
    tables <- cfg
    tables$legacy <- NULL
    for (x in list(cfg, tables)) {
      setup <- setup_quiet(x)
      expect_identical(as.integer(setup$inputs$data$k_mult_ages), c(2L, 4L, 6L))
      obj <- engine_quiet(opal_rtmb(opal_obj(setup)))
      expect_equal(obj$fn(obj$par), direct$fn(direct$par), tolerance = 1e-12)
      e <- engine_quiet(opal_setup(x, engine = "event_walk"))$engine_inputs
      expect_equal(.opal_engine_growth_at_start(e)$mean,
                   linf + (20 - linf) * exp(-c(0, cumsum(k))), tolerance = 1e-10)
      expect_equal(.opal_config_growth_curve(x, adjusted = TRUE),
                   .opal_engine_growth_at_start(e)$mean, tolerance = 1e-12)
    }
    # A fit without a record of its names is named by the configuration alike.
    fit <- engine_quiet(opal_obj(setup_quiet(cfg)))
    named <- .opal_element_names("log_k_mult", 3L, .opal_names_context(fit))
    expect_equal(c(named$index, named$age), c(c(2, 4, 6), shown))
  }
})

test_that("priors: prior_mapped_only marks those of fixed elements", {
  cfg <- engine_config()
  fixed <- cfg$parameters$parameter == "selectivity" & cfg$parameters$version == "a"
  cfg$parameters$estimate[fixed] <- FALSE
  expect_true(all(.opal_engine_inputs(cfg)$priors$use))
  cfg <- engine_quiet(setting(cfg, "prior_mapped_only", TRUE))
  p <- .opal_engine_inputs(cfg)$priors
  expect_true(all(1:6 %in% p$position[p$parameter == "par_sel" & !p$use]))
  expect_identical(p$position[p$parameter == "par_sel" & p$use], 7:8)
  # What depends on the map is made again with another one.
  e <- .opal_engine_inputs(cfg)
  map <- e$map
  map$par_sel <- NULL
  again <- .opal_engine_map_constants(e, cfg, map = map)
  expect_true(all(again$priors$use[again$priors$parameter == "par_sel"]))
  expect_identical(again$initial_ages, e$initial_ages)
})

test_that("the prior of a shared value has one row under the default preset (R57)", {
  tie <- function(cfg, rows, label) {
    cfg$parameters$share[rows] <- label
    cfg
  }
  cfg <- engine_config(data = engine_data(fleets = c("a", "b", "c")))
  slot <- function(fleet, i) {
    which(cfg$parameters$parameter == "selectivity" & cfg$parameters$version %in% fleet &
            cfg$parameters$index == i)
  }
  prior <- function(cfg) {
    p <- .opal_engine_inputs(cfg)$priors
    p[p$parameter == "par_sel", ]
  }
  apart <- prior(cfg)
  at <- function(fleet, i) (match(fleet, c("a", "b", "c")) - 1L) * 6L + i
  expect_true(all(c(at("a", 1:2), at("b", 1:2), at("c", 1:2)) %in% apart$position))
  # The same prior for the three fleets, so that they can share. Two labels.
  k <- c(slot(c("a", "b", "c"), 1), slot(c("a", "b", "c"), 2))
  for (i in 1:2) {
    r <- slot(c("a", "b", "c"), i)
    cfg$parameters[r, c("prior", "prior_par1", "prior_par2")] <-
      cfg$parameters[rep(r[1], 3), c("prior", "prior_par1", "prior_par2")]
  }
  shared <- prior(tie(tie(cfg, slot(c("a", "b", "c"), 1), "l50"), slot(c("a", "c"), 2), "width"))
  expect_identical(setdiff(apart$position, shared$position), c(at("b", 1L), at("c", 1:2)))
  expect_identical(shared$par2, apart$par2[match(shared$position, apart$position)])

  # Fixed elements share nothing.
  fixed <- tie(cfg, slot(c("a", "b"), 1), "l50")
  fixed$parameters$estimate[slot(c("a", "b"), 1)] <- FALSE
  expect_identical(prior(fixed)$position, apart$position)

  # A different weight, form or a missing prior is a different prior; both rows are named.
  for (change in list(list(prior_lambda = 0.5), list(prior = "none"), list(prior_par2 = 9))) {
    x <- tie(cfg, slot(c("a", "b"), 1), "l50")
    x$parameters[slot("b", 1), names(change)] <- change
    expect_error(.opal_engine_inputs(x), "'l50' .*version 'a'.*version 'b'",
                 class = "opal_setup_share_conflict")
    # On the 0.2.0 engine every prior counts, so opal_setup() goes on for that engine.
    expect_no_error(engine_quiet(opal_setup(x)))
    held <- withCallingHandlers(prior(x), opal_setup_share_conflict = function(e) {
      invokeRestart("opal_every_prior")
    })
    x$parameters$share <- NA_character_
    expect_identical(held, prior(x))
    x <- tie(x, slot(c("a", "b"), 1), "l50")
    x$settings$value[x$settings$setting == "preset"] <- list("legacy")
    expect_no_error(engine_quiet(.opal_engine_inputs(x)))
  }
  # The message has the values, which the user may not have written.
  x <- tie(cfg, slot(c("a", "b", "c"), 1), "l50")
  k <- slot(c("a", "b", "c"), 1)
  x$parameters[k, "prior"] <- c("normal", "normal", "none")
  x$parameters[k, "prior_par1"] <- c(33.5, 35.9, NA)
  x$parameters[k, "prior_par2"] <- 5
  expect_error(.opal_engine_inputs(x),
               "'a'.* has normal\\(33.5, 5\\), .*'b'.* has normal\\(35.9, 5\\) and .*'c'.* has no prior")
  x$parameters[k, "prior_lambda"] <- c(1, 0.5, 1)
  expect_error(.opal_engine_inputs(x), "normal\\(35.9, 5\\) with weight 0.5")
})

test_that("phases have the two forms of the configuration", {
  cfg <- engine_config()
  expect_null(.opal_engine_inputs(cfg)$phases)
  cfg$parameters$phase[cfg$parameters$parameter == "selectivity"] <- 2L
  slot <- c(2L, 2L, rep(NA, 4))
  expect_identical(.opal_engine_inputs(cfg)$phases, list(par_sel = c(slot, slot)))
  old <- engine_quiet(.opal_setup_inputs(cfg))$phases
  expect_identical(as.integer(t(matrix(old$par_sel, nrow = 2))), c(slot, slot))
  # The phase of a row that is not estimated is not used.
  fixed <- engine_config()
  k <- fixed$parameters$parameter == "growth_k"
  expect_false(any(fixed$parameters$estimate[k]))
  fixed$parameters$phase[k] <- 2L
  expect_null(.opal_engine_inputs(fixed)$phases)
  # The `phases` table: what is free in each phase, NA where the map fixes it.
  cfg <- engine_config()
  free <- cfg$parameters[cfg$parameters$parameter == "selectivity" & cfg$parameters$estimate, ]
  rows <- free[c("quantity", "parameter", "version", "target", "group", "index")]
  cfg$phases <- rbind(cbind(phase = 1L, rows, free = FALSE), cbind(phase = 2L, rows, free = TRUE))
  first <- c(FALSE, FALSE, rep(NA, 4))
  last <- c(TRUE, TRUE, rep(NA, 4))
  expect_identical(.opal_engine_inputs(cfg)$phases,
                   list(list(par_sel = c(first, first)), list(par_sel = c(last, last))))
})

test_that("the order of the rows of the tables changes nothing", {
  shuffle <- function(cfg) {
    turn <- function(d) if (nrow(d) > 1L) d[rev(seq_len(nrow(d))), , drop = FALSE] else d
    for (table in c("settings", "timing", "versions", "version_map", "recruitment", "spawning",
                    "parameters", "phases", "likelihood", "outputs", "partitions",
                    "partition_groups")) {
      if (is.data.frame(cfg[[table]])) cfg[[table]] <- turn(cfg[[table]])
    }
    for (table in c("fleets", "catch", "indices", "compositions")) {
      if (is.data.frame(cfg$data[[table]])) cfg$data[[table]] <- turn(cfg$data[[table]])
    }
    cfg
  }
  # Two sexes with their own mortality, by group, and a K for the "female" group only, whose
  # rows and phases differ from those of "all" in the group alone.
  sexes <- engine_quiet(vary(partition(engine_config(), sex = c("male", "female")),
                             "natural_mortality", by = by_partitions(c("female", "male"))))
  k <- sexes$parameters[sexes$parameters$parameter == "growth_k", ]
  sexes$parameters$estimate[sexes$parameters$parameter == "growth_k"] <- TRUE
  k <- within(k, { group <- "female"; init <- 0.1; estimate <- TRUE })
  sexes$parameters <- rbind(sexes$parameters, k)
  rows <- sexes$parameters[sexes$parameters$parameter == "growth_k",
                           c("quantity", "parameter", "version", "target", "group", "index")]
  sexes$phases <- rbind(cbind(phase = 1L, rows, free = c(FALSE, TRUE)),
                        cbind(phase = 2L, rows, free = TRUE))
  e <- .opal_engine_inputs(sexes)
  expect_identical(e$partitions$name, c("female", "male"))
  expect_equal(exp(e$parameters$log_k), c(0.3, 0.1))
  expect_identical(lapply(e$phases, `[[`, "log_k"), list(c(FALSE, TRUE), c(TRUE, TRUE)))
  for (cfg in list(setup_legacy_config("opakapaka"), engine_swordfish(), engine_albacore(),
                   sexes)) {
    e <- .opal_engine_inputs(cfg)
    turned <- .opal_engine_inputs(shuffle(cfg))
    # Only the rows that the index records come from have other numbers.
    expect_identical(turned$index_records$row, rev(seq_len(nrow(cfg$data$indices)))[e$index_records$row])
    turned$index_records$row <- e$index_records$row
    expect_identical(turned, e)
  }
})

test_that("a table without rows is a data frame with the columns of one with rows", {
  tables <- function(cfg) Filter(is.data.frame, .opal_engine_inputs(cfg))
  # No initial F, no initial deviations, and no priors, versions or bounds.
  empty <- engine_config()
  empty$parameters$prior <- "none"
  expect_identical(vapply(tables(empty)[c("initial_removals", "initial_ages", "priors")], nrow, 1L),
                   c(initial_removals = 0L, initial_ages = 0L, priors = 0L))
  nothing <- empty
  for (table in c("version_map", "parameters")) nothing[[table]] <- nothing[[table]][0, ]
  expect_true(all(vapply(tables(nothing)[c("versions", "version_index", "version_values",
                                           "biology", "bounds")], nrow, 1L) == 0L))
  types <- function(x) lapply(x, vapply, typeof, "")
  full <- tables(engine_albacore())
  expect_true(all(vapply(full, nrow, 1L) > 0L))
  for (cfg in list(empty, nothing)) {
    x <- tables(cfg)
    expect_identical(types(x), types(full))
    for (name in names(x)) expect_true(all(lengths(x[[name]]) == nrow(x[[name]])), label = name)
  }
  expect_error(.opal_data_frame(list(a = integer(), b = NA), 0L), "columns of other lengths")
  expect_identical(.opal_whole_steps(c(NA_real_, NA)), c(NA_real_, NA))
  expect_identical(.opal_whole_steps(numeric()), numeric())
})

test_that("partitions: two that share everything have one row of biology", {
  cfg <- engine_config()
  one <- .opal_engine_inputs(cfg)
  two <- rbind(cfg$partitions, cfg$partitions)
  two$partition <- c("p1", "p2")
  two$morph <- c("m1", "m2")
  cfg$partitions <- two
  e <- .opal_engine_inputs(cfg)
  expect_identical(e$partitions$partition, 1:2)
  expect_identical(e$partition_sets$all, 1:2)
  expect_identical(nrow(e$version_index), 2L * nrow(one$version_index))
  expect_identical(e$biology, one$biology)
  expect_identical(e$parameters, one$parameters)
  expect_identical(e$selectivity, one$selectivity)
  expect_no_error(.opal_engine_check(e))
})

test_that("partitions that part or meet: the biology of a step", {
  # Maturity "n" of area n and "other" of area s in some steps; else both have "n".
  parted <- function(steps) {
    cfg <- engine_quiet(vary(partition(engine_config(), areas = c("n", "s")), "maturity",
                             by = by_partitions(c("n", "s"))))
    m <- cfg$version_map[cfg$version_map$quantity == "maturity", ]
    n <- m$version[m$group == "n"][1]
    m <- m[match(rep(c("n", "s"), each = 5), m$group), ]
    m$step <- rep(1:5, 2)
    m$version[m$group == "s" & !(m$step %in% steps)] <- n
    cfg$version_map <- rbind(cfg$version_map[cfg$version_map$quantity != "maturity", ], m)
    .opal_engine_inputs(cfg)
  }
  e <- parted(3:5)
  # Both; then each its own, area n with the same versions as before.
  expect_identical(unname(e$partition_sets[e$biology$partition_set]), list(1:2, 1L, 2L))
  expect_identical(e$biology$maturity[1], e$biology$maturity[2])
  expect_identical(.opal_engine_biology_at(e, c(4L, 1L, 2L)), c(2L, 1L, 1L))
  # A number is the biology of both; two rows when they differ.
  expect_identical(e$biology$biology, c(1L, 2L, 2L))
  e <- parted(1:2)
  expect_identical(unname(e$partition_sets[e$biology$partition_set]), list(1L, 2L, 1:2))
  expect_identical(.opal_engine_biology_at(e, 1:5), c(1L, 1L, 2L, 2L, 2L))
  expect_identical(e$biology$biology, c(1L, 1L, 2L))
})

test_that("partitions that share a biology but are no group are a set of their own", {
  areas <- partition(engine_config(), areas = c("a", "b", "c"))
  e <- .opal_engine_inputs(engine_quiet(vary(areas, "natural_mortality",
                                             by = by_partitions("a"))))
  expect_identical(e$partitions$name, c("a", "b", "c"))
  # The groups of the configuration, then the set that only the biology needs.
  expect_identical(e$partition_sets, list(all = 1:3, a = 1L, b = 2L, c = 3L,
                                          `partitions 2 3` = 2:3))
  expect_identical(e$biology$partition_set, c(2L, 5L))
  expect_identical(e$versions$name[e$biology$natural_mortality], c("base_a", "base"))
  # A group that has the name already keeps it.
  taken <- partition(engine_config(), areas = c("a", "b", "c"), morphs = "partitions 2 3")
  e <- .opal_engine_inputs(engine_quiet(vary(taken, "natural_mortality",
                                             by = by_partitions("a"))))
  expect_identical(e$partition_sets[["partitions 2 3"]], 1:3)
  expect_identical(e$partition_sets[["partitions 2 3.1"]], 2:3)
  # Mortality by sex and maturity by area: one biology per partition, each a set.
  crossed <- partition(engine_config(), sex = c("female", "male"), areas = c("n", "s"))
  crossed <- engine_quiet(vary(crossed, "natural_mortality", by = by_partitions("female")))
  crossed <- engine_quiet(vary(crossed, "maturity", by = by_partitions("n")))
  e <- .opal_engine_inputs(crossed)
  expect_identical(e$partitions$name, c("female_n", "female_s", "male_n", "male_s"))
  expect_identical(unname(e$partition_sets[e$biology$partition_set]), list(1L, 2L, 3L, 4L))
  used <- function(column) e$versions$name[e$biology[[column]]]
  expect_identical(used("natural_mortality"), c("base_female", "base_female", "base", "base"))
  expect_identical(used("maturity"), c("base_n", "base", "base_n", "base"))
})

test_that("a version of some steps has its own rows from its first step", {
  cfg <- engine_config()
  v <- cfg$versions[cfg$versions$quantity == "natural_mortality", ]
  v$version <- "late"
  cfg$versions <- rbind(cfg$versions, v)
  p <- cfg$parameters[cfg$parameters$quantity == "natural_mortality", ]
  p$version <- "late"
  p$init <- 0.4
  cfg$parameters <- rbind(cfg$parameters, p)
  unused <- .opal_engine_inputs(cfg)
  # A version that nothing uses is not in the model.
  expect_false("late" %in% unused$versions$name)
  expect_identical(length(unused$constants$M), 6L)
  m <- cfg$version_map[cfg$version_map$quantity == "natural_mortality", ]
  m <- m[c(1, 1), ]
  m$version <- "late"
  m$step <- 4:5
  cfg$version_map <- rbind(cfg$version_map, m)
  e <- .opal_engine_inputs(cfg)
  r <- e$version_index[e$version_index$quantity == "natural_mortality", ]
  expect_identical(r$from_step, c(1L, 4L))
  expect_identical(e$versions$name[r$version], c("base", "late"))
  expect_identical(e$biology$natural_mortality, r$version)
  expect_identical(e$biology$growth[1], e$biology$growth[2])
  late <- e$version_values[e$version_values$version == r$version[2], ]
  expect_equal(e$constants$M[late$position], rep(0.4, 6))
})

test_that("setup for the 0.2.0 engine stores nothing of the new inputs", {
  setup <- setup_quiet(engine_config())
  expect_false("engine_inputs" %in% names(setup))
  expect_identical(setup$engine, "0.2.0")
})

test_that("a model with nothing at length needs no length bins", {
  cfg <- engine_config_at_age()
  expect_message(suppressWarnings(setup <- opal_setup(cfg)), paste(
    "opal_setup() accepts this configuration, but the engine of opal 0.2.0 cannot build it:",
    "it has no length bins. It needs the new engine: opal_setup(cfg, engine = \"event_walk\")."),
    fixed = TRUE, class = "opal_setup_new_engine_only")
  expect_null(setup$inputs)
  expect_true("setup_new_engine_only" %in% setup$messages$id)
  expect_identical(setup$messages$phase[setup$messages$id == "setup_new_engine_only"], "engine")
  e <- expect_error(opal_obj(setup), class = "opal_setup_inputs_unavailable")
  expect_identical(conditionMessage(e), paste(
    "opal_obj(): the engine of opal 0.2.0 cannot build this configuration: it has no length",
    "bins. Set it up for the new engine: opal_setup(cfg, engine = \"event_walk\")."))
  expect_output(print(setup), paste(
    "Needs engine = \"event_walk\"; the engine of opal 0.2.0 cannot build it: it has no length",
    "bins."), fixed = TRUE)
  # The way out that they name works.
  new <- engine_quiet(opal_setup(cfg, engine = "event_walk"))
  expect_false("setup_new_engine_only" %in% new$messages$id)
  expect_no_match(paste(capture.output(print(new)), collapse = "\n"), "Needs engine")
  expect_no_error(engine_quiet(opal_build(opal_obj(new))))
  expect_null(.opal_engine_inputs(setup$config)$length_bins)
  # A model that runs prints no such line.
  expect_no_match(paste(capture.output(print(setup_quiet(engine_config()))), collapse = "\n"),
                  "Needs engine")
})

test_that("the message on bias adjustments does not need the 0.2.0 inputs", {
  said <- function(cfg) {
    setup <- setup_quiet(cfg)
    list(inputs = !is.null(setup$inputs),
         text = setup$messages$text[setup$messages$id %in% "setup_bias_adjustment"])
  }
  one <- function(cfg) {
    cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <- 1
    cfg
  }
  with <- said(one(engine_config()))
  without <- said(one(engine_config_at_age()))
  expect_identical(c(with$inputs, without$inputs), c(TRUE, FALSE))
  expect_match(with$text, "The recruitment deviations are penalised fixed effects")
  expect_identical(without$text, with$text)
  none <- one(engine_config_at_age())
  none$parameters$init[none$parameters$parameter == "recruitment_bias_adjustment"] <- 0.5
  expect_length(said(none)$text, 0L)
})

test_that("a fleet without selectivity stops setup, with and without length bins", {
  without <- function(cfg) {
    v <- cfg$versions$quantity == "selectivity_age" &
      cfg$versions$version == cfg$version_map$version[
        cfg$version_map$quantity == "selectivity_age" & cfg$version_map$target %in% "b"]
    name <- cfg$versions$version[v]
    cfg$versions$form[v] <- "none"
    cfg$parameters <- cfg$parameters[!(cfg$parameters$quantity == "selectivity_age" &
                                         cfg$parameters$version %in% name), ]
    cfg
  }
  at_age <- engine_quiet(form(engine_config(), "selectivity_age", form = "logistic"))
  for (cfg in list(at_age, engine_config_at_age())) {
    expect_s3_class(setup_quiet(cfg), "opal_setup")
    e <- setup_error(without(cfg))
    expect_s3_class(e, "opal_setup_reference")
    expect_identical(e$phase, "inputs")
    expect_identical(e$problems$text,
                     "Fleet 'b' has neither length nor age selectivity (both forms \"none\").")
    # init_from() says the same.
    e <- tryCatch(init_from(without(cfg), list(log_B0 = 10)), error = identity)
    expect_s3_class(e, "opal_setup_reference")
    expect_identical(conditionMessage(e),
                     "Fleet 'b' has neither length nor age selectivity (both forms \"none\").")
  }
})

test_that("setup_length_grid_missing names what needs the length bins", {
  missing <- function(cfg, items, verb = "need") {
    e <- setup_error(cfg)
    expect_s3_class(e, "opal_setup_length_grid_missing")
    expect_identical(e$phase, "counts")
    expect_match(conditionMessage(e), sprintf(
      "The model has no length bins, but %s %s them. Give them with opal_config(length_bins = c(start = , width = , count = )), or give these inputs at age.",
      items, verb), fixed = TRUE)
  }
  cfg <- engine_config_at_age()
  no_weight <- cfg
  for (table in c("version_map", "versions", "parameters")) {
    no_weight[[table]] <- cfg[[table]][cfg[[table]]$quantity != "weight", ]
  }
  missing(no_weight, "weight from the length-weight relationship", "needs")
  at_length <- cfg
  at_length$versions$basis[at_length$versions$quantity == "maturity"] <- "length"
  missing(at_length, "the maturity vector at length", "needs")
  comps <- engine_config(engine_biology(weight = data.frame(age = 1:6, value = 1:6)))
  comps <- engine_no_grid(engine_quiet(form(comps, "selectivity_age", form = "logistic")))
  missing(comps, "the length compositions of 'a' and 'b'")
  both <- comps
  both$versions$basis[both$versions$quantity == "maturity"] <- "length"
  missing(both, "the length compositions of 'a' and 'b' and the maturity vector at length")
})

test_that("only what the model uses needs length bins", {
  at_age <- engine_config_at_age()
  # A length-logistic version that no fleet uses, with and without its rows.
  spare <- at_age
  spare$versions <- rbind(spare$versions, .opal_data_frame(list(
    quantity = "selectivity_length", version = "spare", form = "logistic", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user"), 1L))
  expect_s3_class(setup_quiet(spare), "opal_setup")
  rows <- engine_config()$parameters
  rows <- rows[rows$parameter == "selectivity" & rows$version == "a", ]
  rows$version <- "spare"
  spare$parameters <- rbind(spare$parameters, rows)
  expect_s3_class(setup_quiet(spare), "opal_setup")
  # Used by a fleet it needs them.
  spare$version_map$version[spare$version_map$quantity == "selectivity_length" &
                              spare$version_map$target %in% "b"] <- "spare"
  expect_s3_class(setup_error(spare), "opal_setup_selectivity_no_grid")

  # Compositions outside the calendar, or with use = FALSE.
  comps <- engine_config(engine_biology(weight = data.frame(age = 1:6, value = 1:6)))
  comps <- engine_no_grid(engine_quiet(form(comps, "selectivity_age", form = "logistic")))
  expect_s3_class(setup_error(comps), "opal_setup_length_grid_missing")
  outside <- comps
  outside$data$compositions$year <- outside$data$compositions$year - 10L
  outside$timing <- outside$timing[!grepl("composition", outside$timing$process), ]
  expect_s3_class(setup_quiet(outside), "opal_setup")
  unused <- comps
  of_a <- unused$likelihood$component == "length_composition" & unused$likelihood$target %in% "a"
  unused$likelihood$use[of_a] <- FALSE
  expect_match(conditionMessage(setup_error(unused)),
               "but the length compositions of 'b' need them.", fixed = TRUE)
  unused$likelihood$use <- unused$likelihood$component != "length_composition"
  expect_s3_class(setup_quiet(unused), "opal_setup")

  # Selectivity given per length bin.
  fixed <- at_age
  fixed$versions$form[fixed$versions$quantity == "selectivity_length" &
                        fixed$versions$version == "a"] <- "fixed"
  e <- setup_error(fixed)
  expect_s3_class(e, "opal_setup_length_grid_missing")
  expect_match(conditionMessage(e), "but the selectivity at length of 'a' needs them.", fixed = TRUE)
})

test_that("a biology vector of several values says whether it is at age or at length", {
  stops <- function(cfg, n) {
    e <- setup_error(cfg)
    expect_s3_class(e, "opal_setup_parameter_value")
    expect_identical(e$phase, "counts")
    expect_identical(e$problems$text, sprintf(
      "Parameter 'maturity' (version 'base') has %d rows, but `versions`$basis does not say whether they are at age or at length; set it to \"age\" (one row per age class) or \"length\" (one row per length bin).",
      n))
  }
  without <- function(cfg, n = 6L) {
    cfg$versions$basis[cfg$versions$quantity == "maturity"] <- NA
    i <- which(cfg$parameters$parameter == "maturity")
    rows <- cfg$parameters[rep(i[1], n), ]
    rows$index <- seq_len(n)
    cfg$parameters <- rbind(cfg$parameters[-i, ], rows)
    cfg
  }
  # Also a number of rows that fits the ages, with and without length bins.
  for (cfg in list(engine_config(), engine_config_at_age())) {
    stops(without(cfg), 6L)
    stops(without(cfg, 20L), 20L)
    expect_s3_class(setup_quiet(without(cfg, 1L)), "opal_setup")
  }
  # An import always has one: the bundled models have vectors at age and at length.
  basis <- unlist(lapply(names(setup_legacy_sources()), function(model) {
    v <- setup_legacy_config(model)$versions
    v$basis[v$form == "vector"]
  }))
  expect_setequal(basis, c("age", "length"))
})

test_that("vectors at length with as many bins as ages wait for the new engine", {
  cfg <- engine_config(length_bins = c(start = 10, width = 15, count = 6))
  q <- cfg$versions$quantity == "natural_mortality"
  cfg$versions$basis[q] <- "length"
  expect_message(suppressWarnings(setup <- opal_setup(cfg)), paste(
    "biology vectors at length (natural_mortality) on a length grid with as many bins as",
    "there are age classes (6)"), fixed = TRUE, class = "opal_setup_new_engine_only")
  expect_null(setup$inputs)
  expect_error(opal_obj(setup), "biology vectors at length (natural_mortality)", fixed = TRUE,
               class = "opal_setup_inputs_unavailable")
  # A version that nothing uses does not count.
  unused <- cfg
  unused$versions$basis[q] <- "age"
  unused$versions <- rbind(unused$versions, within(cfg$versions[q, ], version <- "other"))
  unused$parameters <- rbind(unused$parameters, within(
    cfg$parameters[cfg$parameters$parameter == "natural_mortality", ], version <- "other"))
  expect_false(is.null(setup_quiet(unused)$inputs))
  # The checks of the largest fish and of M at the last age run without `inputs`.
  expect_true("setup_bins_grid_short" %in% setup$messages$id)
  zero <- cfg
  zero$parameters$init[zero$parameters$parameter == "natural_mortality"] <- 0
  e <- setup_error(zero)
  expect_s3_class(e, "opal_setup_parameter_value")
  expect_identical(e$phase, "diagnostics")
})

test_that("an estimated parameter that the form does not use is named", {
  said <- function(cfg) {
    m <- setup_quiet(cfg)$messages
    m$text[m$id %in% "setup_parameter_unused"]
  }
  estimate <- function(cfg, parameters) {
    cfg$parameters$estimate[cfg$parameters$parameter %in% parameters] <- TRUE
    cfg
  }
  # Cessation growth keeps the rows of L1, L2 and K, which it does not use. Fixed, they are
  # in the tables and change nothing.
  cessation <- engine_config(engine_biology(growth_form = "cessation"))
  expect_length(said(cessation), 0L)
  expect_true("log_k" %in% names(.opal_engine_inputs(cessation)$parameters))
  expect_identical(said(estimate(cessation, "growth_k")),
    "'growth_k' of version 'base' is estimated, but growth form \"cessation\" does not use it: the data say nothing about it. To fix it, run cfg <- parameter_values(cfg, \"growth_k\", version = \"base\", estimate = FALSE)\n")
  expect_message(suppressWarnings(opal_setup(estimate(cessation, "growth_k"))),
                 class = "opal_setup_parameter_unused")
  expect_match(said(estimate(cessation, c("growth_L1", "growth_L2"))),
               "'growth_L1' and 'growth_L2' of version 'base' are estimated", fixed = TRUE)
  # The printed calls run, and leave nothing to say.
  cfg <- estimate(cessation, c("growth_L1", "growth_L2"))
  eval(parse(text = sub(".*, run ", "", said(cfg))))
  expect_length(said(cfg), 0L)
  expect_identical(cfg$parameters$estimate, cessation$parameters$estimate)
  # Its gradient is 0: no data and no prior.
  obj <- engine_quiet(opal_build(opal_obj(setup_quiet(estimate(cessation, "growth_k")))))
  ad <- opal_rtmb(obj)
  expect_identical(as.vector(ad$gr(ad$par))[names(ad$par) == "log_k"], 0)
  # A leftover Richards exponent under von Bertalanffy growth; the CVs under SDs.
  left <- engine_config()
  left$parameters <- rbind(left$parameters, .opal_parameter_rows(
    "growth", "growth_richards_b", 1.2, 1, version = "base", index = 1L))
  expect_length(said(left), 0L)
  expect_match(said(estimate(left, "growth_richards_b")), "form \"von_bertalanffy\"", fixed = TRUE)
  # What a form uses is not named.
  expect_length(said(estimate(engine_multipliers(engine_config()),
                              c("growth_L1", "growth_L2", "growth_k", "growth_k_multiplier"))), 0L)
  expect_length(said(estimate(engine_config(engine_biology(growth_variability = "sd")),
                              c("growth_sd_1", "growth_sd_2"))), 0L)
})

test_that("mortality at the terminal age is checked for every biology", {
  problems <- function(e) {
    out <- character()
    .opal_setup_check_terminal_mortality(e, function(id, text) out <<- c(out, text))
    out
  }
  two <- engine_quiet(vary(partition(engine_config(), areas = c("a", "b")), "natural_mortality",
                           by = by_partitions("b")))
  expect_length(problems(.opal_engine_inputs(two)), 0L)
  # Only the mortality of the second biology is 0 at the oldest age.
  two$parameters$init[two$parameters$version %in% "base_b" & two$parameters$index == 6L] <- 0
  e <- .opal_engine_inputs(two)
  text <- "Natural mortality at the terminal age is 0; the plus group needs M > 0 there"
  expect_match(problems(e), text)
  # Estimated, it is a parameter and no longer a constant.
  e$parameters$M <- e$constants$M
  e$constants$M <- NULL
  expect_match(problems(e), text)
})

test_that("M by length needs length bins where the fish are", {
  # The same M of 0.2 in every length bin.
  by_length <- function(growth_cv, ..., growth = c(L1 = 50, L2 = 70, k = 0.4, A1 = 3, A2 = 5)) {
    engine_mortality_at_length(engine_config(
      engine_biology(growth = growth, growth_cv = growth_cv), engine_data(compositions = FALSE),
      length_bins = c(...)))
  }
  # Mean length at age 1 is 50 + 20 (1 - exp(0.8)) / (1 - exp(-0.8)) = 5.5, and 32.1 at age 2.
  # Both are more than 8 SD below 60 cm; the first M was 0 at both ages.
  for (cv in list(c(0.1, 0.1), c(0.05, 0.05), c(0.1, 0.3))) {
    e <- setup_error(by_length(cv, start = 60, width = 10, count = 9))
    expect_s3_class(e, "opal_setup_mortality_length_bins")
    expect_match(conditionMessage(e), "Natural mortality is given by length, but age class 1 (mean length 5.49) has almost no fish on the length bins (60 to 150), so its mortality would come out too low. Start the length bins lower, or give M by age.", fixed = TRUE)
  }
  # Bins from 0 hold them all. With CVs of 0.1 and 0.3 on a line through both, the rule of the
  # legacy preset, the SD at age 1 is negative: 0.1 + 0.2 (5.5 - 50) / 20. The key is that of the
  # SD without its sign.
  for (cv in list(c(0.1, 0.1), c(0.1, 0.3))) {
    cfg <- by_length(cv, start = 0, width = 10, count = 15)
    expect_s3_class(setup_quiet(cfg), "opal_setup")
    e <- .opal_engine_inputs(cfg)
    for (rule in c("held", "line")) {
      e$options$growth_cv_outside <- rule
      expect_equal(.opal_engine_mortality_at_start(e)[[1]], rep(0.2, 6), tolerance = 1e-6)
    }
  }
  expect_lt(.opal_engine_growth_at_age(e$biology[1, ], e$parameters, e)$sd[1], 0)
  # Fish above bins that end at 40 cm. Age 3 (50 cm, SD 2.5) is 4 SD away, age 4 (62 cm) is 7.
  e <- setup_error(by_length(c(0.05, 0.05), start = 0, width = 10, count = 4))
  expect_match(conditionMessage(e), "age class 4 (mean length 62) has almost no fish on the length bins (0 to 40), so its mortality would come out too low. End the length bins higher, or give M by age.", fixed = TRUE)
  # The limit is a share of 1e-9, at 5.998 SD: ages 2 to 6 are on the bins, age 1 (20 cm, SD 2)
  # is below them by 5.9 SD, then by 6.1.
  outside <- function(sds) {
    cfg <- by_length(c(0.1, 0.1), start = 20 + 2 * sds, width = 20, count = 5,
                     growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 5))
    e <- .opal_engine_inputs(cfg)
    id <- character()
    .opal_setup_check_terminal_mortality(e, function(x, text) id <<- c(id, x))
    id
  }
  expect_identical(outside(5.9), character())
  expect_identical(outside(6.1), "setup_mortality_length_bins")
})

test_that("M by length off the length bins: one message, and none of the older checks (#299)", {
  problems <- function(e, legacy = FALSE) {
    id <- text <- character()
    .opal_setup_check_terminal_mortality(e, function(x, y) {
      id <<- c(id, x)
      text <<- c(text, y)
    }, legacy)
    list(id = id, text = text)
  }
  # Every age is off bins from 300 cm: M is 0 at the oldest too, which the older check would name.
  bins <- function(e, start) {
    e$length_bins$lower <- seq(start, by = 10, length.out = 9)
    e$length_bins$upper <- e$length_bins$lower + 10
    e$length_bins$mid <- e$length_bins$lower + 5
    e
  }
  one <- .opal_engine_inputs(engine_mortality_at_length(engine_config()))
  expect_identical(problems(bins(one, 300))$id, "setup_mortality_length_bins")

  # Two biologies: L1 = 20 cm at age 1, then 5 cm. Bins from 10 cm, an SD of 10%.
  # The second alone is off the bins, by its own growth: 10 SD.
  late <- function(L1) {
    cfg <- engine_mortality_at_length(engine_config(engine_biology(growth_cv = c(0.1, 0.1))))
    .opal_engine_inputs(engine_late("growth", c(L1, 80, 0.3, 1, 5), cfg = cfg))
  }
  expect_match(problems(late(5))$text, "age class 1 (mean length 5)", fixed = TRUE)
  # From 60 cm both are, each named with its own length.
  text <- problems(bins(late(5), 60))$text
  expect_length(text, 2L)
  expect_match(text[1], "(mean length 20)", fixed = TRUE)
  expect_match(text[2], "(mean length 5)", fixed = TRUE)
  # The same problem in both is said once.
  expect_length(problems(bins(late(20), 60))$text, 1L)
})

test_that("a legacy import with M by length off the length bins runs as in 0.2.0, with a warning", {
  quick <- opaka_quickstart_inputs()
  # M in 17 bins of 5 cm from 30 cm; the youngest fish are smaller.
  data <- quick$data
  data$M <- rep(0.135, 17)
  for (edge in c("len_bin_start", "len_lower", "len_upper", "len_mid")) {
    data[[edge]] <- data[[edge]] + 25
  }
  cfg <- engine_quiet(opal_from_legacy(data, list(first_year = 1949, dt = 1), quick$parameters,
                                       quick$map))
  warned <- list()
  setup <- withCallingHandlers(suppressMessages(opal_setup(cfg)), warning = function(w) {
    warned[[length(warned) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  warned <- Filter(function(w) inherits(w, "opal_setup_mortality_length_bins"), warned)
  expect_length(warned, 1L)
  expect_match(conditionMessage(warned[[1]]), "Natural mortality is given by length, but an age class with almost no fish on the length bins (30 to 115) does not get it: age class 1 (mean length 19.2) gets 0.129. opal 0.2.0 does the same. Start the length bins lower, or give M by age.", fixed = TRUE)
  expect_identical(setup$messages$kind[setup$messages$id %in% "setup_mortality_length_bins"],
                   "warning")
  objective <- function(data, parameters, map) {
    suppressWarnings(RTMB::MakeADFun(cmb(opal_model, data), parameters, map = map, silent = TRUE))
  }
  old <- objective(data, quick$parameters, quick$map)
  new <- objective(setup$inputs$data, setup$inputs$parameters, setup$inputs$map)
  expect_identical(new$par, old$par)
  expect_identical(new$fn(old$par), old$fn(old$par))
  # The new engine takes the same M.
  expect_equal(.opal_engine_mortality_at_start(.opal_engine_inputs(cfg))[[1]],
               as.vector(old$report()$M_a), tolerance = 1e-12)

  # Every class concerned is named, with its M. Mean lengths of 5.49 and 32.1 cm with an SD of a
  # tenth, on bins from 60 cm: 99 and 8.7 SD off, so an M of 0.
  text_of <- function(e) {
    conditionMessage(tryCatch(
      .opal_setup_check_terminal_mortality(e, function(x, text) NULL, legacy = TRUE),
      warning = identity))
  }
  off <- function(growth, start, n) {
    .opal_engine_inputs(engine_mortality_at_length(engine_config(
      engine_biology(growth = growth, growth_cv = c(0.1, 0.1)), engine_data(compositions = FALSE),
      length_bins = c(start = start, width = 10, count = n))))
  }
  growth <- c(L1 = 50, L2 = 70, k = 0.4, A1 = 3, A2 = 5)
  text <- text_of(off(growth, 60, 9))
  expect_match(text, "(60 to 150) does not get it: age class 1 (mean length 5.49) gets 0 and age class 2 (mean length 32.1) gets 0. opal 0.2.0 does the same.", fixed = TRUE)
  # Six classes on bins from 300 cm: five, and how many more.
  expect_match(text_of(off(growth, 300, 9)), "age class 5 (mean length 70) gets 0 and 1 more. opal",
               fixed = TRUE)

  # The default preset stops.
  cfg$settings$value[cfg$settings$setting == "preset"] <- "default"
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_setup_mortality_length_bins")
  expect_no_match(conditionMessage(e), "0.2.0", fixed = TRUE)

  # Under the legacy preset the older checks still run: M is 0 at the oldest age too.
  id <- character()
  expect_warning(.opal_setup_check_terminal_mortality(
    off(growth, 300, 9), function(x, text) id <<- c(id, x), legacy = TRUE), class = "opal_setup_mortality_length_bins")
  expect_identical(id, "setup_parameter_value")
})

test_that("setup names growth that the curves cannot take", {
  approximation <- function(cfg) engine_quiet(setting(cfg, "growth_plus_group", "ss3_approximation"))
  richards <- engine_config(engine_biology(
    growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 5, b = 1.4), growth_form = "richards"))
  cessation <- engine_config(engine_biology(growth_form = "cessation"))
  for (case in list(list(richards, "richards"), list(cessation, "cessation"))) {
    e <- setup_error(approximation(case[[1]]))
    expect_s3_class(e, "opal_setup_setting")
    expect_identical(e$phase, "values")
    expect_match(conditionMessage(e), sprintf(
      "Growth version 'base' (form \"%s\") cannot use growth_plus_group = \"ss3_approximation\": the approximation is defined for von Bertalanffy growth only. Set growth_plus_group to \"none\".",
      case[[2]]), fixed = TRUE)
  }
  expect_s3_class(setup_quiet(approximation(engine_config())), "opal_setup")

  reference <- function(cfg, value, which = 1) {
    cfg$parameters$init[cfg$parameters$parameter == paste0("growth_ref_age_", which)] <- value
    cfg
  }
  stops <- function(cfg, text) {
    e <- setup_error(cfg)
    expect_s3_class(e, "opal_setup_parameter_value")
    expect_identical(e$phase, "values")
    expect_match(conditionMessage(e), text, fixed = TRUE)
  }
  stops(reference(engine_multipliers(engine_config()), 1.5),
        "Growth version 'base' has K multipliers and growth_ref_age_1 = 1.5 years, which is not the age of an age class (1, 2, ..., 6 years); the curve is built class by class from that age. Give the age of a class.")
  # Without multipliers the curve takes any age.
  expect_s3_class(setup_quiet(reference(engine_config(), 1.5)), "opal_setup")
  stops(reference(cessation, 1.5),
        "Growth version 'base' (form \"cessation\") has growth_ref_age_1 = 1.5 years, which is not the age of an age class (1, 2, ..., 6 years). Give the age of a class.")
  stops(reference(cessation, 9, 2),
        "Growth version 'base' (form \"cessation\") has growth_ref_age_2 = 9 years")
})

test_that("setup stops on equal reference ages for every growth form", {
  # The form's words for what divides by the difference.
  divides <- c(von_bertalanffy = "the curve", richards = "the curve",
               cessation = "the spread of length at age")
  for (form in names(divides)) {
    growth <- c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 5, b = if (form == "richards") 1.4)
    cfg <- engine_config(engine_biology(growth = growth, growth_form = form))
    cfg$parameters$init[cfg$parameters$parameter == "growth_ref_age_2"] <- 1
    e <- setup_error(cfg)
    expect_s3_class(e, "opal_setup_parameter_value")
    expect_identical(e$phase, "values")
    expect_identical(e$problems$text, sprintf(
      "Growth version 'base' has the same reference age twice (growth_ref_age_1 = growth_ref_age_2 = 1); %s divides by their difference, so give two different ages.",
      divides[[form]]))
  }
  # Equal in steps, but not as numbers of years.
  bio <- engine_biology(growth = c(L1 = 40, L2 = 50, k = 0.3, A1 = 7 / 12, A2 = 10 / 12),
                        maturity = 1, n_age = 12)
  cfg <- engine_config(bio, dt = 1 / 12)
  same <- 7 * (1 / 12)
  expect_false(same == 7 / 12)
  cfg$parameters$init[cfg$parameters$parameter == "growth_ref_age_2"] <- same
  expect_match(conditionMessage(setup_error(cfg)), "has the same reference age twice")
})

test_that("setup lists the ages of the classes, however few there are", {
  shown <- c("1 year", "1 and 2 years", "1, 2 and 3 years", "1, 2, ..., 4 years",
             "1, 2, ..., 5 years")
  for (n in seq_along(shown)) {
    cfg <- engine_config(engine_biology(growth_form = "cessation", maturity = 1))
    cfg$settings$value[[which(cfg$settings$setting == "n_age")]] <- n
    issues <- character()
    cfg$parameters$init[cfg$parameters$parameter == "growth_ref_age_1"] <- 0.5
    .opal_setup_check_growth_values(cfg, function(id, text) issues <<- c(issues, text))
    expect_match(issues[1], sprintf(
      "has growth_ref_age_1 = 0.5 years, which is not the age of an age class (%s). Give",
      shown[n]), fixed = TRUE)
  }
})

test_that("a reference age that is a whole number of steps but for rounding is one", {
  # 7 / 12 years by steps of 1 / 12 is not exactly 7 steps.
  expect_false((7 / 12) / (1 / 12) == 7)
  expect_identical(.opal_whole_steps(c((7 / 12) / (1 / 12), 1.5, NA)), c(7, 1.5, NA))
  bio <- engine_biology(growth = c(L1 = 40, L2 = 50, k = 0.3, A1 = 7 / 12, A2 = 10 / 12),
                        maturity = 1, n_age = 12)
  cfg <- engine_multipliers(engine_config(bio, dt = 1 / 12), 8:10)
  setup <- setup_quiet(cfg)
  expect_identical(c(setup$inputs$data$A1, setup$inputs$data$A2), c(7, 10))
  expect_identical(.opal_engine_inputs(cfg)$constants$A1, 7)
  expect_true(is.finite(engine_quiet(opal_build(opal_obj(setup)))$build$objective))
})

# The multipliers belong to the classes 2 to 4, whatever the first age is. By steps of 1, 2 or 4 months, 5 and
# 7 steps in years are not exactly 5 and 7 steps again.
for (months in c(1, 2, 4)) {
  test_that(sprintf("K multipliers act at the right ages with steps of %g month(s)", months), {
    dt <- months / 12
    bio <- engine_biology(growth = c(L1 = 40, L2 = 50, k = 0.3, A1 = 7 * dt, A2 = 10 * dt),
                          maturity = 1, n_age = 12)
    for (first in c(5, 7)) {
      years <- first * months / 12
      expect_false(years / dt == first)
      model <- engine_multipliers(engine_config(bio, dt = dt), 2:4)
      cfg <- engine_import(model, first)
      expect_equal(.opal_setting(cfg, "min_age"), years, tolerance = 1e-15)
      e <- expect_equal_adapter(cfg)
      expect_identical(e$options$first_age, first)
      expect_equal(.opal_engine_growth_at_start(e)$mean,
                   get_growth(12, 7, 10, 40, 50, log(0.3 * dt),
                              log_k_mult = log(c(0.9, 1.1, 1.2)), k_mult_ages = 2:4),
                   tolerance = 1e-12)
      inputs <- setup_quiet(cfg)$inputs
      expect_identical(inputs$data$min_age, first)
      expect_identical(inputs$data$k_mult_ages, 2:4)
      expect_equal(exp(inputs$parameters$log_k_mult), c(0.9, 1.1, 1.2))
      # Growth has the ages of the model where it is not an import (#360).
      model$settings$value[[which(model$settings$setting == "min_age")]] <- years
      e <- .opal_engine_inputs(model)
      expect_identical(c(e$options$first_age, e$options$first_growth_age), c(first, first))
      expect_equal(.opal_engine_growth_at_start(e)$mean,
                   get_growth(12, 7, 10, 40, 50, log(0.3 * dt), min_age = first,
                              log_k_mult = log(c(0.9, 1.1, 1.2)),
                              k_mult_ages = first + 1:3), tolerance = 1e-12)
    }
  })
}

test_that("an imported model keeps the ages of its K multipliers after a verb", {
  bio <- engine_biology(growth = c(L1 = 40, L2 = 50, k = 0.3, A1 = 7 / 12, A2 = 10 / 12),
                        maturity = 1, n_age = 12)
  cfg <- engine_multipliers(engine_config(bio, dt = 1 / 12), 1:3)
  source <- setup_quiet(cfg)$inputs
  # A 0.2.0 model whose first age is 7, with multipliers at the classes 7 to 9.
  source$data$min_age <- 7L
  # Nor has 0.2.0 the CV of the default preset outside the reference ages.
  source$data$growth_cv_hold <- NULL
  source$data$age_a <- 7:18
  source$data$k_mult_ages <- 7:9
  imported <- engine_quiet(opal_from_legacy(source$data, list(first_year = 2001, dt = 1 / 12),
                                            source$parameters, source$map))
  # The import writes min_age in years: 7 steps are just below 7 again.
  expect_false(.opal_setting(imported, "min_age") / (1 / 12) == 7)
  expect_identical(.opal_adapter(imported)$data$k_mult_ages, 7:9)
  # After a verb the inputs are made from the tables, not from the source's record.
  edited <- engine_quiet(parameter_values(imported, "B0", init = 1000))
  data <- .opal_adapter(edited)$data
  expect_equal(data$min_age, 7)
  expect_identical(data$k_mult_ages, 7:9)
  expect_equal(exp(.opal_adapter(edited)$parameters$log_k_mult), c(0.9, 1.1, 1.2))
})

# Checks by hand -----------------------------------------------------------------------
# Every row of the tables that test-spec-298-tables.R checks in part only. The values are
# worked out here from the specification, not taken from the adapter.

# Fleet "a" has selectivity at length, "b" at age, both with an initial F. Mortality has
# another version from step 4 on, one that nothing uses, and `version_map` names an index
# without observations.
engine_by_hand <- function() {
  cfg <- engine_config(engine_biology(growth_variability = "sd"))
  cfg <- engine_quiet(form(cfg, "selectivity_age", "b", "logistic"))
  cfg <- engine_quiet(initial_state(cfg, initial_f = c(a = 0.3, b = 0.1)))
  version <- cfg$versions[cfg$versions$quantity == "natural_mortality", ]
  rows <- cfg$parameters[cfg$parameters$parameter == "natural_mortality", ]
  for (name in c("late", "spare")) {
    cfg$versions <- rbind(cfg$versions, within(version, version <- name))
    cfg$parameters <- rbind(cfg$parameters, within(rows, { version <- name; init <- 0.4 }))
  }
  map <- cfg$version_map[cfg$version_map$quantity == "natural_mortality", ][c(1, 1), ]
  gone <- cfg$version_map[cfg$version_map$quantity == "catchability", ]
  gone$target <- "gone"
  cfg$version_map <- rbind(cfg$version_map, within(map, { version <- "late"; step <- 4:5 }), gone)
  cfg
}

test_that("by hand: every row of versions, version_index and biology", {
  e <- .opal_engine_inputs(engine_by_hand())
  quantity <- c("catchability", "fecundity", "growth", "growth_variability", "length_weight",
                "maturity", "natural_mortality", "natural_mortality", "selectivity_age",
                "selectivity_age", "selectivity_length", "selectivity_length", "sex_ratio",
                "stock_recruit")
  expect_identical(e$versions$quantity, quantity)
  expect_identical(e$versions$name, c("cpue", "base", "base", "base", "base", "base", "base",
                                      "late", "a", "b", "a", "b", "base", "stock"))
  expect_identical(e$versions$form[9:12], c("none", "logistic", "logistic", "none"))
  # The rows are in the same order, each version once: only "late" starts after step 1.
  i <- e$version_index
  expect_identical(i$quantity, quantity)
  expect_identical(i$target, c("cpue", rep(NA, 7), "a", "b", "a", "b", NA, "stock"))
  expect_identical(i$partition, rep(1L, 14))
  expect_identical(i$from_step, c(rep(1L, 7), 4L, rep(1L, 6)))
  expect_identical(i$version, 1:14)
  # From step 4 the other mortality, with everything else as before.
  b <- e$biology
  expect_identical(b$biology, 1:2)
  expect_identical(b$natural_mortality, 7:8)
  same <- c(fecundity = 2L, growth = 3L, growth_variability = 4L, length_weight = 5L,
            maturity = 6L, sex_ratio = 13L)
  for (q in names(same)) expect_identical(b[[q]], rep(same[[q]], 2), label = q)
  # Step 1: at length for "a", at age for "b", whose version at length is "none".
  expect_identical(e$initial_removals, data.frame(
    fleet = c("a", "b"), initial_f = 1:2, source = "parameters", selectivity = 1:2))
  expect_identical(e$selectivity, data.frame(
    selectivity = 1:2, partition_set = 1L, at_length = c(11L, NA), at_age = c(NA, 10L)))
  expect_equal(e$parameters$log_init_F_f, log(c(0.3, 0.1)))
})

test_that("by hand: every value of a version, and none of a version that is not used", {
  cfg <- engine_by_hand()
  p <- cfg$parameters$parameter == "selectivity" & cfg$parameters$version == "a"
  # Length bins of 10 cm from 10: mids 15 to 95, mean 55, SD sqrt(750).
  cfg$parameters$init[p] <- c(50, 20, 0.5, 1, 2, 3)
  e <- .opal_engine_inputs(cfg)
  expect_identical(length(e$constants$M), 12L)
  expect_equal(e$constants$M, rep(c(0.2, 0.4), each = 6))
  # Growth SDs are the CV times the length: 0.1 x 20 and 0.12 x 80.
  expect_equal(exp(c(e$parameters$log_SD1, e$parameters$log_SD2)), c(2, 9.6))
  # "b" (version 10, at age) comes before "a" (version 11, at length). Slots that the
  # logistic does not use keep their values.
  expect_equal(e$parameters$par_sel[7:12],
               c((50 - 55) / sqrt(750), log(20 / sqrt(750)), 0.5, 1, 2, 3))
  v <- e$version_values
  expect_identical(v$version, sort(v$version))
  expect_identical(v$index[v$version == 11L], 1:6)
  expect_identical(v$position[v$version == 11L], 7:12)
  expect_identical(v$index[v$version == 8L], 1:6)
  expect_identical(v$position[v$version == 8L], 7:12)
  expect_identical(tail(v[v$version == 14L, ], 3)$index, rep(1L, 3))
})

test_that("by hand: a dispersion of compositions that are not used is fixed", {
  cfg <- engine_config()
  free <- .opal_engine_inputs(cfg)
  expect_null(free$map$log_lf_tau)
  cfg$likelihood$use[cfg$likelihood$component == "length_composition" &
                       cfg$likelihood$target %in% "b"] <- FALSE
  expect_identical(is.na(.opal_engine_inputs(cfg)$map$log_lf_tau), c(FALSE, TRUE))
})

test_that("by hand: partitions in another order give the same version_index", {
  cfg <- partition(engine_config(), areas = c("n", "s"))
  cfg <- engine_quiet(vary(cfg, "natural_mortality", by = by_partitions("n")))
  cfg$partitions <- cfg$partitions[2:1, ]
  e <- .opal_engine_inputs(cfg)
  expect_identical(e$partitions$name, c("n", "s"))
  i <- e$version_index[e$version_index$quantity == "natural_mortality", ]
  expect_identical(i$partition, 1:2)
  expect_identical(e$versions$name[i$version], c("base_n", "base"))
})

test_that("by hand: which elements are fixed, for every parameter", {
  cfg <- engine_config(engine_biology(growth_variability = "sd"))
  cfg <- engine_quiet(initial_state(cfg, initial_f = c(a = 0.3, b = 0.1),
                                    deviations = rep(0, 6)))
  cfg <- engine_multipliers(cfg)
  cfg$parameters$estimate <- FALSE
  estimated <- cfg$parameters$parameter %in% c("B0", "recruitment_deviation") |
    (cfg$parameters$parameter == "initial_deviation" & cfg$parameters$index > 4L)
  cfg$parameters$estimate[estimated] <- TRUE
  e <- .opal_engine_inputs(cfg)
  fixed <- lapply(names(e$parameters), function(name) {
    m <- e$map[[name]]
    if (is.null(m)) rep(FALSE, length(e$parameters[[name]])) else is.na(m)
  })
  names(fixed) <- names(e$parameters)
  expected <- lapply(e$parameters, function(x) rep(TRUE, length(x)))
  expected$log_B0 <- FALSE
  expected$rdev_est <- rep(FALSE, 5)
  expected$init_rdev_a <- rep(c(TRUE, FALSE), c(4, 2))
  expect_identical(fixed, expected)
})

test_that("by hand: phases of rows without one, of fixed rows and of a group", {
  # Slot 1 of "a" without a phase starts in phase 1, slot 2 in phase 2; slot 3 is fixed.
  cfg <- engine_config()
  a <- cfg$parameters$parameter == "selectivity" & cfg$parameters$version == "a"
  cfg$parameters$phase[cfg$parameters$parameter == "selectivity"] <- NA
  cfg$parameters$phase[a & cfg$parameters$index == 2L] <- 2L
  expect_identical(.opal_engine_inputs(cfg)$phases,
                   list(par_sel = c(1L, 2L, rep(NA, 4), 1L, 1L, rep(NA, 4))))
  # A K of the group "female" after that of "all", whatever the order of the rows; the
  # table frees it in both phases and that of "all" in the second. L1 is fixed.
  cfg <- partition(engine_config(), sex = c("male", "female"))
  k <- which(cfg$parameters$parameter == "growth_k")
  cfg$parameters$estimate[k] <- TRUE
  female <- within(cfg$parameters[k, ], { group <- "female"; init <- 0.1 })
  cfg$parameters <- rbind(female, cfg$parameters)
  rows <- cfg$parameters[cfg$parameters$parameter %in% c("growth_k", "growth_L1"),
                         c("quantity", "parameter", "version", "target", "group", "index")]
  free <- rows$group == "female"
  cfg$phases <- rbind(cbind(phase = 1L, rows, free = free), cbind(phase = 2L, rows, free = TRUE))
  e <- .opal_engine_inputs(cfg)
  expect_equal(exp(e$parameters$log_k), c(0.3, 0.1))
  expect_identical(e$phases, list(list(log_L1 = NA, log_k = c(FALSE, TRUE)),
                                  list(log_L1 = NA, log_k = c(TRUE, TRUE))))
})

test_that("by hand: the priors that count, and none on a fixed input", {
  cfg <- engine_config()
  p <- cfg$parameters
  p$prior <- "none"
  # Slots 1 (estimated) and 3 (fixed) of "a", and an age of maturity, a fixed input.
  k <- which((p$parameter == "selectivity" & p$version == "a" & p$index %in% c(1L, 3L)) |
               (p$parameter == "maturity" & p$index == 1L))
  p$prior[k] <- "normal"
  p$prior_par1[k] <- 1
  p$prior_par2[k] <- 2
  p$prior_lambda[k] <- 1
  cfg$parameters <- p
  prior <- .opal_engine_inputs(cfg)$priors
  expect_identical(prior[c("parameter", "position", "use")],
                   data.frame(parameter = "par_sel", position = c(1L, 3L), use = TRUE))
  cfg <- engine_quiet(setting(cfg, "prior_mapped_only", TRUE))
  expect_identical(.opal_engine_inputs(cfg)$priors$use, c(TRUE, FALSE))
})

test_that("by hand: the initial catch is taken with the selectivity of step 1", {
  cfg <- engine_quiet(initial_state(engine_config(), initial_f = c(a = 0.3, b = 0.1)))
  cfg <- engine_quiet(vary(cfg, "selectivity_length", "b", by_blocks(2002)))
  e <- .opal_engine_inputs(cfg)
  expect_identical(e$versions$name[engine_selectivity_version(e, e$initial_removals$selectivity)],
                   c("a", "b_2001"))
})

test_that("by hand: SDs of length at age between the reference ages", {
  bio <- engine_biology(growth = c(L1 = 40, L2 = 80, k = 0.3, A1 = 2, A2 = 5),
                        growth_variability = "sd")
  g <- .opal_engine_growth_at_start(.opal_engine_inputs(engine_config(bio)))
  # 4 cm at age 2 and 9.6 cm at age 5, linear in length between them (get_sd_at_age()'s
  # help) and constant outside. The length has gone this share of the way from 40 to 80 cm:
  share <- (1 - exp(-0.3 * c(1, 2))) / (1 - exp(-0.3 * 3))
  expect_equal(g$sd, c(4, 4, 4 + 5.6 * share, 9.6, 9.6))
})

test_that("by hand: the bounds of every element, with those of the table on their scale", {
  cfg <- engine_config()
  cfg$parameters$lower <- c(log = 0, none = -Inf)[cfg$parameters$transform]
  cfg$parameters$upper <- Inf
  bound <- function(cfg, parameter, lower, upper) {
    k <- cfg$parameters$parameter == parameter
    cfg$parameters$lower[k] <- lower
    cfg$parameters$upper[k] <- upper
    cfg
  }
  cfg <- bound(cfg, "B0", 100, 1e4)
  cfg <- bound(cfg, "recruitment_deviation", -2, 3)
  cfg <- bound(cfg, "growth_cv_2", 0.05, 0.5)
  e <- .opal_engine_inputs(cfg)
  b <- e$bounds
  n <- lengths(e$parameters)
  expect_identical(b$parameter, rep(names(n), n))
  expect_identical(b$position, unlist(lapply(n, seq_len), use.names = FALSE))
  # A row per element: the values of the others are infinite.
  expect_equal(unname(unlist(b[b$parameter == "log_B0", c("lower", "upper")])), log(c(100, 1e4)))
  expect_equal(b$lower[b$parameter == "rdev_est"], rep(-2, 5))
  expect_equal(b$upper[b$parameter == "rdev_est"], rep(3, 5))
  # The last row of the table.
  expect_identical(b$parameter[nrow(b)], "log_CV2")
  expect_equal(c(b$lower[nrow(b)], b$upper[nrow(b)]), log(c(0.05, 0.5)))
})

test_that("by hand: the bias adjustment of an initial age is that of its index", {
  # Not at 0, where a fixed deviation has none (R35).
  cfg <- engine_quiet(initial_state(engine_config(), deviations = rep(0.1, 6)))
  k <- which(cfg$parameters$parameter == "initial_bias_adjustment")
  cfg$parameters$init[k] <- cfg$parameters$index[k] / 10
  # No row for age class 3, and the others in reverse order.
  cfg$parameters[k, ] <- cfg$parameters[rev(k), ]
  cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter == "initial_bias_adjustment" &
                                       cfg$parameters$index == 3L), ]
  a <- .opal_engine_inputs(cfg)$initial_ages
  expect_identical(a$age_class, 1:6)
  expect_equal(a$bias_adjustment, c(0.1, 0.2, 0, 0.4, 0.5, 0.6))
})

test_that("by hand: the growth of each biology", {
  cfg <- engine_quiet(vary(partition(engine_config(), areas = c("n", "s")), "growth",
                           by = by_partitions("s")))
  large <- cfg$parameters$parameter == "growth_L2" & cfg$parameters$version %in% "base_s"
  cfg$parameters$init[large] <- 100
  e <- .opal_engine_inputs(cfg)
  # The mean lengths at the reference ages 1 and 5.
  expect_equal(.opal_engine_growth_at_start(e, 1L)$mean[c(1, 5)], c(20, 80))
  expect_equal(.opal_engine_growth_at_start(e, 2L)$mean[c(1, 5)], c(20, 100))
})

test_that("by hand: a prior in years is one in steps", {
  bio <- engine_biology(growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 0.25, A2 = 5),
                        growth_form = "cessation", n_age = 24)
  cfg <- engine_config(bio, dt = 0.25)
  k <- cfg$parameters$parameter == "growth_t50"
  cfg$parameters$prior[k] <- "normal"
  cfg$parameters$prior_par1[k] <- 4
  cfg$parameters$prior_par2[k] <- 1.5
  p <- .opal_engine_inputs(cfg)$priors
  p <- p[p$parameter == "t50_gc", ]
  expect_identical(p$distribution, "normal")
  expect_equal(c(p$par1, p$par2), c(16, 6))
})

test_that("options: an initial state other than the default is passed on", {
  # Setup refuses it until stage 9; the builder says which one was asked for.
  cfg <- engine_config()
  cfg$settings$value[[which(cfg$settings$setting == "initial_state")]] <- "spin_up"
  expect_identical(.opal_engine_inputs(cfg)$options$initial_state, "spin_up")
})

test_that("biology that changes by step needs no compositions", {
  cfg <- engine_late("maturity", c(0, 0, 0, 1, 1, 1), cfg = engine_config_at_age())
  e <- .opal_engine_inputs(cfg)
  expect_identical(nrow(e$biology), 2L)
  expect_identical(nrow(e$composition_records), 0L)
  expect_identical(.opal_engine_biology_at(e, integer()), integer())
  expect_identical(.opal_engine_biology_at(e, 1:5), c(1L, 1L, 2L, 2L, 2L))
})

test_that("the biology of one step is found, by its number and not its row", {
  e <- .opal_engine_inputs(engine_late_mortality())
  expect_identical(.opal_engine_biology_at(e, 4L), 2L)
  e$biology$biology <- c(10L, 20L)
  expect_identical(.opal_engine_biology_at(e, c(1L, 4L)), c(10L, 20L))
})

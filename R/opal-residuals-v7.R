# opal_osa() of the new engine (#312) ----------------------------------------------------
#
# dev/ENGINE-SPEC.md R7 and R56. The residuals are made in R/engine-objective.R (indices) and
# R/engine-likelihood.R (compositions), for models with random effects by R/engine-predict.R.
# This file chooses what is calculated, makes the table that a user reads, and says how long it
# takes.

# The reasons that are failures of the calculation, by the start of their text. The others say
# that there is nothing to calculate, or that the observation is an extreme outlier.
.opal_osa_failures <- c("could not be calculated", .opal_reason$nonfinite)

.opal_osa_v7 <- function(x, seed, conf, name, method, types, fleets, years, max_hours, progress,
                         directory = NULL) {
  if (is.null(x$fit$opt)) {
    .opal_abort("osa_argument", "opal_osa(): the model has no fit. Run x <- opal_fit(x) first.")
  }
  chosen <- .opal_osa_chosen(x[["config"]], types, fleets, years)
  # Stops where the stored fit is not that of the object.
  opal_rtmb(x)
  inputs <- .opal_object_inputs(x)
  # The quantities with standard errors are not needed, and would be on every tape.
  inputs$outputs <- NULL
  # A random effect that the map fixes everywhere is none.
  free <- vapply(inputs$random, function(name) {
    map <- inputs$map[[name]]
    is.null(map) || !all(is.na(map))
  }, NA)
  inputs$random <- inputs$random[free]
  parameters <- .opal_fit_or(x$fit$parameters, x$parameters)
  latent <- length(inputs$random) > 0L
  if (latent && method == "draw" && !is.null(directory)) {
    .opal_abort("osa_argument", paste(
      "opal_osa(): `directory` keeps the exact residuals, method = \"one_step\". The fast ones are",
      "quick enough to be calculated again."))
  }
  # Before the draw, after which nothing is random any more.
  .opal_osa_check_priors(inputs)
  source <- if (!latent) "exact conditional CDF" else if (method == "draw")
    "one draw of the random effects" else "RTMB marginal OSA"
  weak <- .opal_default_prior_catchability(x[["config"]], inputs)
  informs <- .opal_catchability_reason(inputs, weak)
  drawn <- NULL
  # The draw and the random points in the ranges of the counts from one stream of random numbers.
  .opal_with_seed(seed, {
    if (latent && method == "draw") {
      draw <- .opal_draw_random_effects(inputs, parameters)
      parameters <- draw$parameters
      drawn <- .opal_drawn_effects(inputs, parameters)
      # Given the draw there is nothing left to integrate. The first value of a catchability then has a
      # residual, but not the only one: whatever it is, the catchability is drawn around it.
      inputs$random <- character()
      informs[informs != .opal_reason$only] <- ""
    }
    walk <- .opal_engine(parameters, inputs)
    clock <- if (length(inputs$random)) {
      chosen$call <- .opal_osa_call(seed, conf, name, types, fleets, years, directory)
      .opal_osa_clock(x, inputs, parameters, walk, chosen, weak, max_hours, progress,
                      .opal_osa_store(x, directory, chosen))
    }
    parts <- list(
      index = if (nrow(inputs$index_records)) .opal_index_residuals(
        inputs, parameters, chosen$indices,
        if (is.null(types) || "index" %in% types) chosen$fleets else character(), chosen$years,
        informs = informs, clock = clock),
      composition = if (nrow(inputs$composition_records)) .opal_engine_composition_residuals(
        inputs, .opal_engine_objective, parameters, chosen$fleets, chosen$years, clock, types))
  })
  residuals <- rbind(.opal_osa_index_table(x, parts$index),
                     .opal_osa_composition_table(x, inputs, parameters, walk, parts$composition))
  if (is.null(residuals) || !nrow(residuals)) {
    .opal_abort("osa_argument", "opal_osa(): the model has no indices and no compositions.")
  }
  residuals$source <- source
  row.names(residuals) <- NULL
  .opal_osa_warn(residuals)
  if (!is.null(drawn)) {
    r <- inputs$index_records
    .opal_inform_draw(chosen$indices$year[r$row[r$lambda != 0]], draw$evaluation, max_hours)
  }
  result <- list(residuals = residuals, summary = .opal_osa_summary(residuals, conf), conf = conf,
                 conditioning = if (is.null(drawn)) {
                   "Fitted parameters; other observation streams held observed"
                 } else "Fitted fixed effects; random effects at one draw given all data",
                 random_effects = drawn)
  .opal_store_derived(x, name, result, "fit", list(seed = seed, conf = conf, method = method,
                                                   types = types, fleets = chosen$fleets, years = chosen$years))
}

# What the residuals at a draw are, in every call: they look like exact ones. `years`: those of the
# index values in the fit.
.opal_inform_draw <- function(years, evaluation, max_hours) {
  call <- "opal_osa(x, name = \"osa_exact\", method = \"one_step\""
  last <- max(years, -Inf)
  if (is.finite(last)) {
    first <- max(last - .opal_osa_late_years + 1, min(years))
    # 63 evaluations for a value; some take several times as long as the one that was timed.
    seconds <- 63 * sum(years >= first) * evaluation
    call <- sprintf("those of the indices in the last %d years first: %s, types = \"index\", years = %d:%d%s)%s",
                    .opal_osa_late_years, call, first, last,
                    if (4 * seconds > max_hours * 3600) ", max_hours = Inf, directory = \"osa_exact\"" else "",
                    if (seconds > 60) sprintf(", which will take at least %s",
                                              .opal_format_duration(seconds)) else "")
    if (grepl("directory = ", call)) {
      call <- paste0(call, ". What is finished is kept in the folder 'osa_exact' of the working directory")
    }
  } else call <- paste0(call, ")")
  .opal_inform("osa_draw", paste(
    "opal_osa(): these residuals are taken at one draw of the random effects given all data. They are",
    "quick, but a slow change that the random effects can take up, above all in an index, may not",
    "show in them. Before an assessment is final, calculate the exact ones,", paste0(call, ".")))
}

# The random effects at the draw `parameters`, one row for each estimate, with the first element that
# has it: their `value` and, for the deviations, `standard`, what it is in SDs of its density, which is
# a draw from a standard normal if the model is true. The density is that of the objective: how often it
# counts an estimate that several elements share (#361), its weight, and normal priors of its own.
.opal_drawn_effects <- function(inputs, parameters) {
  do.call(rbind, lapply(inputs$random, function(name) {
    value <- parameters[[name]]
    map <- inputs$map[[name]]
    n <- length(value)
    first <- .opal_deviation_element(map, n) == seq_len(n) & (if (is.null(map)) TRUE else !is.na(map))
    standard <- rep(NA_real_, n)
    prior <- .opal_priors_as_normal(inputs, name, n)
    if (name %in% names(.opal_deviation_vectors) && !is.null(prior) && !prior$log) {
      terms <- inputs$deviation_terms[inputs$deviation_terms$parameter == name, , drop = FALSE]
      count <- terms$count[match(seq_len(n), terms$position)]
      precision <- .opal_deviation_lambda(inputs, name) * count / exp(2 * parameters$log_sigma_r) +
        prior$precision
      standard <- ifelse(precision > 0, (value - prior$mean * prior$precision / precision) * sqrt(precision),
                         NA_real_)
    }
    .opal_data_frame(list(parameter = rep(name, sum(first)), element = which(first),
                          value = value[first], standard = standard[first]), sum(first))
  }))
}

# `types`, `fleets` and `years`, or an error that says which there are.
.opal_osa_chosen <- function(cfg, types, fleets, years) {
  d <- cfg$data
  of_data <- function(column) unique(c(d$indices[[column]], d$compositions[[column]]))
  check <- function(given, known, argument) {
    unknown <- setdiff(given, known)
    if (!is.null(given) && (!length(given) || length(unknown))) {
      .opal_abort("osa_argument", sprintf(
        "opal_osa(): `%s` must be among those with indices or compositions: %s.%s", argument,
        .opal_enumerate(sort(known), 20L), if (length(unknown)) {
          sprintf(" Not %s.", .opal_enumerate(unknown, 10L, quote = TRUE, conjunction = "or"))
        } else ""))
    }
    given
  }
  check(types, c(if (NROW(d$indices)) "index", unique(as.character(d$compositions$type))), "types")
  list(types = types, fleets = check(fleets, of_data("fleet"), "fleets"),
       years = check(.opal_osa_years(years, of_data("year")), of_data("year"), "years"),
       indices = d$indices)
}

# `years` without those that lie between the years of the data, `known`, and have none themselves, so
# that 2004:2023 also does for a survey every third year. If no year is left, all are given back.
.opal_osa_years <- function(years, known) {
  year <- suppressWarnings(as.numeric(years))
  gap <- !is.na(year) & year == round(year) & year > min(known, Inf) & year < max(known, -Inf) &
    !year %in% known
  if (all(gap)) years else years[!gap]
}

# Stops where a random effect has neither a distribution nor a prior. Before the data that inform it
# an observation then has no predictive distribution, and given all data the effect need not have a
# distribution either: a B0 without an upper end was drawn at 1e94, by chains that agreed. For catchability the first value is left out
# (.opal_informs_catchability()), because it informs nothing else; for B0, say, that does not hold.
.opal_osa_check_priors <- function(inputs) {
  o <- inputs$options
  p <- inputs$priors
  p <- p[p$use & p$lambda != 0 & o$lambda_prior != 0, , drop = FALSE]
  density <- c("log_cpue_q", if (o$lambda_recruitment != 0) "rdev_est",
               if (o$lambda_initial_recruitment != 0) "init_rdev_a")
  none <- Filter(function(name) {
    map <- inputs$map[[name]]
    free <- if (is.null(map)) rep(TRUE, length(inputs$parameters[[name]])) else !is.na(map)
    any(!which(free) %in% p$position[p$parameter == name])
  }, setdiff(inputs$random, density))
  if (length(none)) {
    .opal_abort("osa_no_prior", sprintf(paste(
      "opal_osa(): %s %s random and has no prior, or one without weight. Then observations have no",
      "predictive distribution, and the data need not keep the random effect within bounds, so there",
      "are no residuals, neither fast nor exact ones. Give a prior with priors(), or estimate it as a",
      "fixed effect (random = FALSE)."),
      .opal_enumerate(none, 10L, quote = TRUE), if (length(none) == 1L) "is" else "are"))
  }
}

# The positions in `log_cpue_q` with the wide prior that opal gives by default. It is there to
# keep a fit from running away and does not say where a first index value is expected, so that
# value has no residual either (.opal_informs_catchability()). A prior of the user counts.
.opal_default_prior_catchability <- function(cfg, inputs) {
  if (!"log_cpue_q" %in% inputs$random) return(integer())
  q <- cfg$parameters[.opal_catchability_rows(cfg), , drop = FALSE]
  q <- q[q$prior != "none", , drop = FALSE]
  if (!nrow(q)) return(integer())
  none <- data.frame(level = rep(NA_real_, nrow(q)), unfished = rep(NA_real_, nrow(q)))
  default <- .opal_default_catchability(cfg, q, none)
  if (any(default$other)) {
    known <- .opal_informing(.opal_version_centres(.opal_start_and_unfished(inputs), q))
    if (!is.null(known)) {
      default <- .opal_default_catchability(cfg, q,
                                            known[match(q$version, known$version), , drop = FALSE])
    }
  }
  v <- inputs$version_values[inputs$version_values$parameter == "log_cpue_q", , drop = FALSE]
  v$position[inputs$versions$name[v$version] %in% q$version[default$prior]]
}

# The table ------------------------------------------------------------------------------

# For the rows of `d` (indices or compositions of the data), whose target in the table `timing`
# is `target`: the model `step`, NA outside the model years, and the time `t`, in years, of the
# observation, the middle of an interval.
.opal_osa_when <- function(cfg, process, target, d) {
  tm <- cfg$timing[cfg$timing$process == process, , drop = FALSE]
  tm <- tm[match(.opal_engine_time_key(target, d), .opal_engine_time_key(tm$target, tm)), ]
  fraction <- ifelse(is.na(tm$fraction_end), tm$fraction, (tm$fraction + tm$fraction_end) / 2)
  at <- match(tm$step, cfg$calendar$step)
  list(step = as.integer(tm$step), t = cfg$calendar$t_start[at] + fraction * cfg$calendar$dt[at])
}

# Why an observation of the data is not in the engine.
.opal_osa_unused <- function(use, step) {
  ifelse(!(use %in% TRUE), "not used in the fit (use = FALSE)",
         ifelse(is.na(step), "outside the model years",
                "no fish in the size range, or a sample size of 0"))
}

# `columns` as a part of the table of residuals.
.opal_osa_rows <- function(columns) {
  n <- length(columns$dataset)
  empty <- list(dataset = NA_character_, type = NA_character_, distribution = NA_character_,
                index = NA_character_, fleet = NA_character_, sex = NA_character_, row = NA_integer_,
                sample = NA_integer_, year = NA_integer_, step = NA_integer_, t = NA_real_,
                bin = NA_integer_, bin_lower = NA_real_, bin_upper = NA_real_,
                observed = NA_real_, predicted = NA_real_, n = NA_real_, fish = NA_real_,
                residual = NA_real_, include = FALSE, reason = "")
  columns <- utils::modifyList(empty, columns)
  .opal_data_frame(lapply(columns, rep_len, n), n)
}

# One row for each index value of the data, in the order of the calculation, then those that
# the engine does not have.
.opal_osa_index_table <- function(x, residuals) {
  cfg <- x[["config"]]
  d <- cfg$data$indices
  if (!NROW(d)) return(NULL)
  row <- x[["engine_inputs"]]$index_records$row
  when <- .opal_osa_when(cfg, "index", d$index, d)
  lik <- cfg$likelihood[cfg$likelihood$component == "index", , drop = FALSE]
  left <- setdiff(seq_len(nrow(d)), row)
  k <- c(row, left)
  none <- rep(NA_real_, length(left))
  # A series with several versions of catchability is several datasets, as in opal_data_weights(). A
  # value outside the model years goes with the nearest version.
  inputs <- x[["engine_inputs"]]
  step <- ifelse(is.na(when$step), ifelse(d$year > max(inputs$steps$year), max(inputs$steps$step), 1L),
                 when$step)
  version <- .opal_engine_version_at(inputs$version_index, "catchability", d$index, step, 1L)
  used <- unique(data.frame(index = d$index, version = version))
  label <- .opal_index_label(d$index, inputs$versions$name[version],
                             d$index %in% used$index[duplicated(used$index)])
  .opal_osa_rows(list(
    dataset = paste("CPUE", label[k]), type = "index", distribution = "lognormal",
    index = as.character(d$index[k]), fleet = as.character(d$fleet[k]), row = k,
    year = as.integer(d$year[k]), step = when$step[k], t = when$t[k],
    observed = c(residuals$observed, d$value[left]), predicted = c(residuals$predicted, none),
    residual = c(residuals$residual, none),
    include = c(residuals$include, rep(FALSE, length(left))),
    reason = c(residuals$reason, .opal_osa_unused(lik$use[match(d$index[left], lik$target)],
                                                  when$step[left]))))
}

# One row for each bin of each sample: first those of the engine, whose `observed` and
# `predicted` are proportions as the likelihood has them, then the samples of the data that the
# engine does not have.
.opal_osa_composition_table <- function(x, inputs, parameters, walk, residuals) {
  cfg <- x[["config"]]
  d <- cfg$data$compositions
  if (!NROW(d)) return(NULL)
  meta <- .opal_diagnostic_names(x)
  by_sex <- any(!is.na(d$sex))
  dataset <- function(s) {
    label <- meta$fleet_labels[match(s$fleet, meta$fleets)]
    paste0(c(length = "LF ", weight = "WF ")[s$type], label,
           if (by_sex) paste0(" (", ifelse(is.na(s$sex), "all", s$sex), ")"))
  }
  id <- .opal_comp_sample(d)
  key <- c("fleet", "type", "year", "month", "season", "sex")
  samples <- d[!duplicated(id), key, drop = FALSE]
  when <- .opal_osa_when(cfg, "composition", samples$fleet, samples)
  key_of <- function(s) do.call(.opal_key, unname(as.list(s[key])))
  out <- list()
  r <- inputs$composition_records
  in_engine <- match(key_of(r), key_of(samples))
  if (nrow(r)) {
    expected <- .opal_composition_expected(r, walk, inputs)
    j <- match(residuals$record, r$record)
    cell <- r$obs_start[j] + residuals$bin - 1L
    size <- vapply(seq_len(nrow(r)), function(i) sum(inputs$comp_obs[r$obs_start[i]:r$obs_end[i]]), 1)
    edge <- function(last) {
      unlist(lapply(r$scheme, function(s) {
        edges <- inputs$schemes[[s]]$edges
        if (last) edges[-1L] else edges[-length(edges)]
      }))
    }
    at <- in_engine[j]
    out$used <- .opal_osa_rows(list(
      dataset = dataset(r)[j], type = r$type[j], distribution = r$distribution[j],
      fleet = r$fleet[j], sex = as.character(r$sex[j]), sample = at, year = as.integer(r$year[j]),
      step = when$step[at], t = when$t[at], bin = residuals$bin, bin_lower = edge(FALSE),
      bin_upper = edge(TRUE), observed = inputs$comp_obs[cell] / size[j],
      predicted = unlist(lapply(expected, `[[`, "p")), n = r$n[j],
      fish = ifelse(is.na(residuals$fish), NA, residuals$observed), residual = residuals$residual,
      include = residuals$include, reason = residuals$reason))
  }
  left <- which(!id %in% in_engine)
  left <- left[order(id[left], d$bin_lower[left])]
  if (length(left)) {
    i <- id[left]
    s <- samples[i, , drop = FALSE]
    lik <- cfg$likelihood
    lik <- lik[match(paste0(s$type, "_composition ", s$fleet),
                     paste(lik$component, lik$target)), , drop = FALSE]
    total <- stats::ave(d$count[left], i, FUN = sum)
    out$left <- .opal_osa_rows(list(
      dataset = dataset(s), type = as.character(s$type), distribution = lik$distribution,
      fleet = as.character(s$fleet), sex = as.character(s$sex), sample = i,
      year = as.integer(s$year), step = when$step[i], t = when$t[i],
      bin = as.integer(stats::ave(left, i, FUN = seq_along)), bin_lower = d$bin_lower[left],
      bin_upper = d$bin_upper[left], observed = ifelse(total > 0, d$count[left] / total, NA),
      reason = .opal_osa_unused(lik$use, when$step[i])))
  }
  out <- do.call(rbind, unname(out))
  # By type and fleet, a fleet's samples in the order of the calculation.
  out[order(out$type, match(out$fleet, meta$fleets), match(out$dataset, unique(out$dataset))), ]
}

# The SDNR and its interval by dataset, in the order of the table, and the mean with its `limit`:
# by chance a mean is nearer to 0 than that with the probability `conf`. For an index also those of
# the last 20 years that it has in the fit, as far as they were calculated: a slow drift of catchability shows there in the mean, and hardly in the SDNR
# (#312).
.opal_osa_summary <- function(residuals, conf) {
  groups <- split(residuals, factor(residuals$dataset, levels = unique(residuals$dataset)))
  out <- do.call(rbind, lapply(groups, function(z) {
    failed <- Reduce(`|`, lapply(.opal_osa_failures, function(text) startsWith(z$reason, text)))
    cbind(data.frame(dataset = z$dataset[1L], family = z$distribution[1L], source = z$source[1L],
                     excluded = sum(!z$include), failures = sum(failed)),
          .opal_sdnr(z$residual, conf), .opal_osa_means(z, conf))
  }))
  row.names(out) <- NULL
  out
}

.opal_osa_late_years <- 20L
.opal_osa_means <- function(z, conf) {
  limit <- function(n) if (n > 0L) stats::qnorm((1 + conf) / 2) / sqrt(n) else NA_real_
  fitted <- z$type == "index" & !is.na(z$step) &
    !z$reason %in% c("lambda = 0", .opal_osa_unused(FALSE, 1L))
  late <- z$residual[z$include & fitted &
                       z$year > max(z$year[fitted], -Inf) - .opal_osa_late_years]
  data.frame(mean_limit = limit(sum(z$include)),
             mean_late = if (length(late)) mean(late) else NA_real_,
             mean_late_limit = limit(length(late)))
}

# One warning for the residuals that should be there and are not, with the reasons.
.opal_osa_warn <- function(residuals) {
  reason <- residuals$reason
  starts <- c(.opal_osa_failures, "extreme outlier", "expected share almost zero",
              "concentration below 1e-4")
  lost <- reason[Reduce(`|`, lapply(starts, function(text) startsWith(reason, text)))]
  if (!length(lost)) return(invisible())
  n <- table(factor(lost, unique(lost)))
  .opal_warn("osa_blank", sprintf(paste(
    "opal_osa(): %d of %d residuals are blank. Look at them in `reason`; they are not in the SDNR,",
    "and an extreme outlier is the strongest kind of misfit. %s."), length(lost),
    length(lost) + sum(residuals$include), paste(sprintf("%d: %s", n, names(n)), collapse = "; ")))
}

# Time -----------------------------------------------------------------------------------
#
# Only for models with random effects. The time goes into evaluations of the model, each with an
# inner optimisation, and into the preparation of each residual. The number of evaluations is
# estimated from the fit, and a few residuals are calculated to see how long they take.

# What opal knows of the progress, by the name of the observations: `each`, the expected seconds of
# one call for each observation, and `left`, those still to come; and `part`, how long a call of
# RTMB should take. A call tapes the model again, which takes as long as many evaluations, so a
# part is 20 times as long as that, and at least a minute.
.opal_osa_clock <- function(x, inputs, parameters, walk, chosen, weak, max_hours, progress,
                            store = NULL) {
  evaluations <- .opal_expected_evaluations(inputs, parameters, walk, chosen, weak)
  n <- sum(unlist(evaluations$each) > 0)
  # Near the fit an evaluation is at its fastest, so this is less than it will take.
  timing <- list(store$choice, evaluations)
  quick <- .opal_checkpoint(store, c("evaluation", timing), function() .opal_time_evaluation(x))
  done <- .opal_checkpoint_done(store)
  least <- quick * sum(unlist(evaluations$all)) - done
  if (least > max_hours * 3600) .opal_osa_too_long(n, least, max_hours, "more than ", chosen$call)
  if (60 * quick > 30 && done == 0) {
    .opal_inform("osa_progress", "opal_osa(): a few residuals are calculated first, to see how long all take")
  }
  clock <- new.env(parent = emptyenv())
  clock$show <- isTRUE(progress)
  timed <- .opal_checkpoint(store, c("residuals", timing), function() {
    .opal_time_residuals(inputs, parameters, chosen, evaluations$each, quick, walk, weak)
  })
  clock$store <- store
  clock$each <- Map(`*`, evaluations$each, timed$seconds[names(evaluations$each)])
  clock$left <- Map(`*`, evaluations$all, timed$seconds[names(evaluations$all)])
  # One evaluation and one walk before each bin of the two Dirichlet distributions
  # (.opal_given_before()).
  clock$left$before <- rep(quick + .opal_checkpoint(store, c("walk", timing), function() {
    .opal_seconds(.opal_engine(parameters, inputs))
  }), evaluations$before)
  clock$part <- max(60, 20 * timed$tape)
  clock$total <- .opal_clock_left(clock)
  clock$expected <- clock$total + (2 + clock$total / clock$part) * timed$tape
  if (done > 0) {
    .opal_inform("osa_resumed", sprintf(paste(
      "opal_osa(): about %d%% of these residuals are in '%s' and are read from there."),
      as.integer(min(99, 100 * done / clock$total)), store$directory))
    clock$expected <- max(0, clock$expected - done)
  }
  clock$started <- clock$said <- proc.time()[["elapsed"]]
  if (clock$expected > max_hours * 3600) .opal_osa_too_long(n, clock$expected, max_hours, "about ", chosen$call)
  if (clock$expected > 30) {
    .opal_inform("osa_expected_time", sprintf(paste(
      "opal_osa(): %d residuals of a model with random effects, expected to take about %s. %s"), n,
      .opal_format_duration(clock$expected), .opal_osa_choose))
  }
  clock
}

.opal_osa_choose <- paste(
  "For a part of them, give `types`, `fleets` or `years`: the residuals calculated are the",
  "same numbers.")

# The call that calculates what was asked for, whatever it takes.
.opal_osa_call <- function(seed, conf, name, types, fleets, years, directory = NULL) {
  given <- list(seed = seed, conf = conf, name = name, types = types, fleets = fleets, years = years,
                directory = directory)
  usual <- list(seed = 123L, conf = 0.95, name = "osa", types = NULL, fleets = NULL, years = NULL,
                directory = NULL)
  same <- vapply(names(given), function(a) isTRUE(all.equal(given[[a]], usual[[a]])), NA)
  text <- vapply(names(given)[!same], function(a) {
    paste(a, "=", paste(deparse(given[[a]], control = NULL), collapse = ""))
  }, "")
  paste0("opal_osa(", paste(c("x", "method = \"one_step\"", text, "max_hours = Inf"), collapse = ", "), ")")
}

.opal_osa_too_long <- function(n, seconds, max_hours, about, call) {
  .opal_abort("osa_too_long", sprintf(paste(
    "opal_osa(): %d residuals of a model with random effects are expected to take %s%s, more than",
    "`max_hours` = %s, so they were not calculated. %s To calculate all of them: %s"),
    n, about, .opal_format_duration(seconds), format(max_hours), .opal_osa_choose, call))
}

# Seconds for one evaluation near the fit, on a tape of its own. Not at the fit itself, where the
# inner optimisation has nothing to do.
.opal_time_evaluation <- function(x) {
  runtime <- opal_rtmb(x, fresh = TRUE)
  fixed <- runtime$env$last.par.best[-runtime$env$random]
  .opal_seconds(for (by in c(1e-4, -1e-4)) runtime$fn(fixed + by)) / 2 + 1e-4
}
.opal_seconds <- function(code) system.time(code, gcFirst = FALSE)[["elapsed"]]

# The `seconds` of a residual for each evaluation that is expected for it, by the name of the
# observations, and the longest time to `tape` the model for a call. A call for one observation and
# one for three, from the beginning to the end of the series, differ by two residuals. The
# conditions of these residuals are not those of the real ones, so they are not kept. Series with
# fewer than three residuals are not tried: `quick` is the time of one evaluation.
.opal_time_residuals <- function(inputs, parameters, chosen, each, quick, walk = NULL, weak = integer()) {
  seconds <- lapply(each, function(x) quick)
  tape <- 0
  .opal_walks_readable()
  .opal_with_tape_settings(for (name in names(each)) {
    cells <- which(each[[name]] > 0)
    if (length(cells) < 3L) next
    ask <- .opal_trial(name, inputs, parameters, chosen, walk, weak)
    # Counts and shares need a call of their own, so only the kind that will take longer is tried.
    counts <- attr(ask, "counts")
    if (!is.null(counts)) {
      most <- sum(each[[name]][cells][counts[cells]]) >= sum(each[[name]][cells][!counts[cells]])
      cells <- cells[counts[cells] == most]
      if (length(cells) < 3L) next
    }
    three <- cells[ceiling(length(cells) * c(1, 3, 5) / 6)]
    one <- .opal_seconds(ask(three[2L]))
    # The first call is slower, which matters in a small model.
    if (one < 5) one <- .opal_seconds(ask(three[2L]))
    all <- .opal_seconds(ask(three))
    seconds[[name]] <- max(quick, (all - one) / sum(each[[name]][three[-2L]]))
    tape <- max(tape, one - seconds[[name]] * each[[name]][three[2L]])
  })
  list(seconds = seconds, tape = tape)
}

# A function of a few observations of `name` that makes the first call of RTMB for them, as
# .opal_predict_index() and .opal_predict_compositions() do. For compositions its attribute `counts` says
# which are counts, and not shares.
.opal_trial <- function(name, inputs, parameters, chosen, walk, weak) {
  if (name == "index_obs") {
    object <- .opal_engine_object(inputs, .opal_engine_objective, parameters, silent = TRUE)
    object$env$obs$index_obs <- object$env$obs$index_obs + .opal_index_shift
    r <- inputs$index_records
    expected <- .opal_index_expected(walk$vulnerable, parameters, inputs, walk$vulnerable_unfished)
    sd <- (expected$sd / sqrt(r$lambda))[order(r$obs)]
    given <- r$obs[.opal_informs_catchability(inputs, weak)]
    return(function(cells) .opal_predict(
      object, name, cells, sort(union(given, seq_len(cells[1L] - 1L))), discrete = FALSE, seed = NULL,
      adaptive = FALSE, h = min(sd[cells]) / 2, ytol = 10, maxit = 100))
  }
  data <- suppressWarnings(suppressMessages(.opal_residual_data(
    inputs$composition_records, inputs$comp_obs, chosen$fleets, chosen$years, chosen$types)))
  ytol <- .opal_expected_count_walk(data, inputs, parameters, walk)
  inputs$composition_records <- data$records
  inputs$comp_obs <- data$comp_obs
  inputs$composition_records$logit <- .opal_logits(data$records, data$comp_obs)
  object <- .opal_composition_object(inputs, .opal_engine_objective, parameters)
  fish <- .opal_composition_is(data$records$distribution, "counts")
  largest <- max(data$records$n[fish], 1)
  of <- data$table$record[match(seq_along(data$comp_obs), data$table$cell)]
  counts <- fish[match(of, data$records$record)]
  structure(function(cells) {
    if (counts[cells[1L]]) {
      .opal_predict(object, name, cells, seq_len(cells[1L] - 1L), discrete = TRUE, seed = 1L,
                    range = c(0, largest + 1), adaptive = FALSE, ytol = ytol, maxit = largest + 1)
    } else {
      .opal_predict(object, name, cells, seq_len(cells[1L] - 1L), walk = FALSE, discrete = FALSE,
                    range = c(-Inf, Inf), splineApprox = FALSE, seed = NULL)
    }
  }, counts = unname(counts))
}

# How far the sums over counts are expected to go (.opal_count_walk()), from the shapes at the fit.
.opal_expected_count_walk <- function(data, inputs, parameters, walk) {
  r <- data$records
  p <- lapply(.opal_composition_expected(r, walk, inputs), `[[`, "p")
  j <- match(data$table$record, r$record)
  k <- which(data$table$reason == "")
  k <- k[.opal_composition_is(r$distribution, "counts")[j[k]]]
  .opal_count_walk(r, data$comp_obs, data$table[k, , drop = FALSE], j[k], p,
                   .opal_composition_theta(r, parameters))
}

# The expected number of evaluations for each element of `index_obs` and of the `comp_obs` of
# whole fish, 0 for those without a residual: `each` in one call, and in `all`. `before` is the
# number of bins that .opal_given_before() works on.
#
# * A count is varied until its probability has fallen by exp(25) or more, which is known from the fit.
# * An index value is varied in steps of half and of a quarter of its SD over about 4.5 SDs of
#   its prediction on each side: 22 and 41 evaluations on three assessment models.
# * A share is integrated by integrate(), mostly with 15 x 21 x 2 points or less, and one above 1
#   in size again.
.opal_expected_evaluations <- function(inputs, parameters, walk, chosen, weak) {
  r <- inputs$index_records
  index <- rep(0, length(inputs$index_obs))
  of_index <- function(row) {
    (is.null(chosen$types) | "index" %in% chosen$types) &
      (is.null(chosen$fleets) | row$fleet %in% chosen$fleets) &
      (is.null(chosen$years) | row$year %in% chosen$years)
  }
  first <- .opal_informs_catchability(inputs, weak)
  index[r$obs[r$lambda != 0 & !first & of_index(chosen$indices[r$row, , drop = FALSE])]] <- 22
  data <- suppressWarnings(suppressMessages(.opal_residual_data(
    inputs$composition_records, inputs$comp_obs, chosen$fleets, chosen$years, chosen$types)))
  share <- rep(0, length(data$comp_obs))
  again <- rep(1, length(share))
  before <- 0
  if (nrow(data$records)) {
    expected <- .opal_composition_expected(data$records, walk, inputs)
    theta <- .opal_composition_theta(data$records, parameters)
    ytol <- .opal_expected_count_walk(data, inputs, parameters, walk)
    j <- match(data$table$record, data$records$record)
    for (i in which(data$table$reason == "")) {
      s <- j[i]
      record <- data$records[s, ]
      # One above 1 in size is integrated again: a third of them if the model is true, more if not.
      if (record$distribution == "dirichlet") again[data$table$cell[i]] <- 2
      before <- before + !is.null(theta[[s]])
      share[data$table$cell[i]] <- if (record$distribution == "dirichlet") 300 else {
        x <- data$comp_obs[record$obs_start:record$obs_end]
        1 + .opal_counts_walked(x, data$table$bin[i], expected[[s]]$p, theta[[s]],
                                record$distribution, ytol)
      }
    }
  }
  list(each = list(index_obs = index, comp_obs = share),
       all = list(index_obs = index * 63 / 22, comp_obs = share * again),
       before = before)
}

# How many counts of a bin are less than exp(ytol) times less probable than the observed one,
# with the first on each side that is not.
.opal_counts_walked <- function(x, bin, p, theta, distribution, ytol) {
  f <- if (distribution == "multinomial") .opal_multinomial_bin else .opal_dirichlet_multinomial_bin
  left <- sum(x[bin:length(x)])
  value <- f(0:left, left, p[bin], sum(p[(bin + 1L):length(p)]), theta)
  sum(value > value[x[bin] + 1] - ytol) + 2
}

# The hooks in R/engine-predict.R. Without a clock they do nothing.
.opal_clock_left <- function(clock) sum(unlist(clock$left))

# The parts into which a long run of `cells` is cut.
.opal_clock_parts <- function(object, name, cells) {
  clock <- object$env$opal_clock
  if (is.null(clock)) return(rep(1, length(cells)))
  cumsum(clock$each[[name]][cells]) %/% clock$part
}

# A call for the observations `subset` is done.
.opal_clock_tick <- function(clock, name, subset) {
  if (is.null(clock)) return(invisible())
  done <- pmin(clock$left[[name]][subset], clock$each[[name]][subset])
  clock$left[[name]][subset] <- clock$left[[name]][subset] - done
  .opal_clock_say(clock)
}

# The seconds that a call for `subset` is expected to take, and the same call when its result was read
# from a checkpoint: it counts neither as done nor as left, so that the speed stays that of the
# calculation.
.opal_clock_expected <- function(clock, name, subset) {
  if (is.null(clock)) return(0)
  sum(pmin(clock$left[[name]][subset], clock$each[[name]][subset]))
}
.opal_clock_skip <- function(clock, name, subset) {
  done <- pmin(clock$left[[name]][subset], clock$each[[name]][subset])
  clock$left[[name]][subset] <- clock$left[[name]][subset] - done
  clock$total <- clock$total - sum(done)
}

# The blocks of `n` bins in .opal_given_before(), each of about the time of a part.
.opal_clock_blocks <- function(clock, n) {
  if (is.null(clock$store)) return(rep(1, n))
  (seq_len(n) * clock$left$before[1L]) %/% clock$part
}
.opal_clock_skip_before <- function(clock, n) {
  clock$total <- clock$total - sum(clock$left$before[seq_len(n)])
  clock$left$before <- clock$left$before[-seq_len(n)]
}

# One of the evaluations before the calls of RTMB is done.
.opal_clock_before <- function(clock) {
  if (is.null(clock)) return(invisible())
  clock$left$before <- clock$left$before[-1L]
  .opal_clock_say(clock)
}

# A line at most once a minute, with what is left at the speed so far.
.opal_clock_say <- function(clock, every = 60) {
  now <- proc.time()[["elapsed"]]
  left <- .opal_clock_left(clock)
  done <- clock$total - left
  if (!clock$show || now - clock$said < every || done <= 0 || left <= 0) return(invisible())
  clock$said <- now
  .opal_inform("osa_progress", sprintf("opal_osa(): %d%% done, about %s left",
                                       as.integer(100 * done / clock$total),
                                       .opal_format_duration((now - clock$started) * left / done)))
}

# Two digits are more than an expected time deserves.
.opal_format_duration <- function(seconds) {
  unit <- c(seconds = 1, minutes = 60, hours = 3600, days = 86400)
  k <- max(1L, which(seconds >= 1.5 * unit))
  paste(format(signif(seconds / unit[[k]], 2)), names(unit)[k])
}

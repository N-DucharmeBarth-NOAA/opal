# opal_osa() of the new engine (#312) ----------------------------------------------------
#
# dev/ENGINE-SPEC.md R7 and R56. The residuals are made in R/engine-objective.R (indices) and
# R/engine-likelihood.R (compositions), for models with random effects by R/engine-predict.R.
# This file chooses what is calculated, makes the table that a user reads, and says how long it
# takes.

# The reasons that are failures of the calculation, by the start of their text. The others say
# that there is nothing to calculate, or that the observation is an extreme outlier.
.opal_osa_failures <- c("could not be calculated", .opal_reason$nonfinite)

.opal_osa_v7 <- function(x, seed, conf, name, method, types, fleets, years, max_hours, progress) {
  if (is.null(x$fit$opt)) {
    .opal_abort("osa_argument", "opal_osa(): the model has no fit. Run x <- opal_fit(x) first.")
  }
  chosen <- .opal_osa_chosen(x[["config"]], types, fleets, years)
  # Stops where the stored fit is not that of the object.
  opal_rtmb(x)
  inputs <- .opal_object_inputs(x)
  # A random effect that the map fixes everywhere is none.
  free <- vapply(inputs$random, function(name) {
    map <- inputs$map[[name]]
    is.null(map) || !all(is.na(map))
  }, NA)
  inputs$random <- inputs$random[free]
  parameters <- .opal_fit_or(x$fit$parameters, x$parameters)
  latent <- length(inputs$random) > 0L
  source <- if (!latent) "exact conditional CDF" else if (method == "draw")
    "one draw of the random effects" else "RTMB marginal OSA"
  drawn <- NULL
  if (latent && method == "draw") {
    parameters <- .opal_with_seed(seed, .opal_draw_random_effects(inputs, parameters))
    drawn <- .opal_drawn_effects(inputs, parameters)
    # Given the draw there is nothing left to integrate.
    inputs$random <- character()
  }
  walk <- .opal_engine(parameters, inputs)
  weak <- .opal_default_prior_catchability(x[["config"]], inputs)
  clock <- if (length(inputs$random)) {
    .opal_osa_clock(x, inputs, parameters, walk, chosen, weak, max_hours, progress)
  }
  parts <- .opal_with_seed(seed, list(
    index = if (nrow(inputs$index_records)) .opal_index_residuals(
      inputs, parameters, chosen$indices,
      if (is.null(types) || "index" %in% types) chosen$fleets else character(), chosen$years,
      weak = weak, clock = clock),
    composition = if (nrow(inputs$composition_records)) .opal_engine_composition_residuals(
      inputs, .opal_engine_objective, parameters, chosen$fleets, chosen$years, clock, types)))
  residuals <- rbind(.opal_osa_index_table(x, parts$index),
                     .opal_osa_composition_table(x, inputs, parameters, walk, parts$composition))
  if (is.null(residuals) || !nrow(residuals)) {
    .opal_abort("osa_argument", "opal_osa(): the model has no indices and no compositions.")
  }
  residuals$source <- source
  row.names(residuals) <- NULL
  .opal_osa_warn(residuals)
  if (!is.null(drawn)) .opal_inform_draw()
  result <- list(residuals = residuals, summary = .opal_osa_summary(residuals, conf), conf = conf,
                 conditioning = if (is.null(drawn)) {
                   "Fitted parameters; other observation streams held observed"
                 } else "Fitted fixed effects; random effects at one draw given all data",
                 random_effects = drawn)
  .opal_store_derived(x, name, result, "fit", list(seed = seed, conf = conf, method = method,
                                                   types = types, fleets = chosen$fleets, years = chosen$years))
}

# What the residuals at a draw are, in every call: they look like exact ones.
.opal_inform_draw <- function() {
  .opal_inform("osa_draw", paste(
    "opal_osa(): these residuals are taken at one draw of the random effects given all data. They are",
    "quick, but a slow change that the random effects can take up, above all in an index, may not",
    "show in them. Before an assessment is final, calculate the exact ones with",
    "opal_osa(x, method = \"one_step\"), for the indices alone with types = \"index\"."))
}

# The random effects at the draw `parameters`: their `value` and, for the deviations, `standard`,
# the value over its SD, which is a draw from a standard normal if the model is true.
.opal_drawn_effects <- function(inputs, parameters) {
  lambda <- list(rdev_est = inputs$options$lambda_recruitment,
                 init_rdev_a = inputs$options$lambda_initial_recruitment)
  do.call(rbind, lapply(inputs$random, function(name) {
    value <- parameters[[name]]
    free <- !is.na(.opal_map_level(inputs, name))
    weight <- lambda[[name]]
    sd <- if (is.null(weight) || weight == 0) NA_real_ else
      exp(parameters$log_sigma_r) / sqrt(weight)
    .opal_data_frame(list(parameter = rep(name, sum(free)), element = which(free),
                          value = value[free], standard = value[free] / sd), sum(free))
  }))
}
.opal_map_level <- function(inputs, name) {
  map <- inputs$map[[name]]
  if (is.null(map)) seq_along(inputs$parameters[[name]]) else as.integer(map)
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
       years = check(years, of_data("year"), "years"), indices = d$indices)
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
  .opal_osa_rows(list(
    dataset = paste("CPUE", d$index[k]), type = "index", distribution = "lognormal",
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

# The SDNR and its interval by dataset, in the order of the table.
.opal_osa_summary <- function(residuals, conf) {
  groups <- split(residuals, factor(residuals$dataset, levels = unique(residuals$dataset)))
  out <- do.call(rbind, lapply(groups, function(z) {
    failed <- Reduce(`|`, lapply(.opal_osa_failures, function(text) startsWith(z$reason, text)))
    cbind(data.frame(dataset = z$dataset[1L], family = z$distribution[1L], source = z$source[1L],
                     excluded = sum(!z$include), failures = sum(failed)),
          .opal_sdnr(z$residual, conf))
  }))
  row.names(out) <- NULL
  out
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
# inner optimisation. Their number for each residual is estimated from the fit, and one of them
# is timed.

# What opal knows of the progress: `each`, the expected evaluations of one call for each
# observation, and `left`, those still to come, by the name of the observations; `seconds` for
# one evaluation; and `part`, how long a call of RTMB should take. A call tapes the model again,
# which takes as long as many evaluations, so a part is 20 times as long as that, and at least a
# minute.
.opal_osa_clock <- function(x, inputs, parameters, walk, chosen, weak, max_hours, progress) {
  timed <- .opal_time_evaluation(x)
  clock <- new.env(parent = emptyenv())
  clock$seconds <- timed$evaluation
  clock$part <- max(60, 20 * timed$tape)
  clock$each <- .opal_expected_evaluations(inputs, parameters, walk, chosen, weak)
  clock$left <- clock$each
  # Two walks for an index value; a Dirichlet bin is often integrated twice.
  clock$left$index_obs <- 2 * clock$left$index_obs
  clock$show <- isTRUE(progress)
  n <- sum(lengths(lapply(clock$each, function(v) v[v > 0])))
  total <- .opal_clock_left(clock)
  calls <- 2 + total * clock$seconds / clock$part
  clock$expected <- total * clock$seconds + calls * timed$tape
  clock$total <- total
  clock$started <- clock$said <- proc.time()[["elapsed"]]
  choose <- paste("For a part of them, give `types`, `fleets` or `years`: the residuals calculated are the",
                  "same numbers.")
  if (clock$expected > max_hours * 3600) {
    .opal_abort("osa_too_long", sprintf(paste(
      "opal_osa(): %d residuals of a model with random effects are expected to take about %s, more",
      "than `max_hours` = %s. Nothing was calculated. %s To calculate all of them,",
      "give max_hours = Inf."), n, .opal_format_duration(clock$expected), format(max_hours), choose))
  }
  if (clock$expected > 30) {
    .opal_inform("osa_expected_time", sprintf(paste(
      "opal_osa(): %d residuals of a model with random effects, expected to take about %s. %s"), n,
      .opal_format_duration(clock$expected), choose))
  }
  clock
}

# Seconds for one evaluation near the fit, and for taping the model with its first evaluations,
# on a tape of its own.
.opal_time_evaluation <- function(x) {
  time <- function(code) system.time(code, gcFirst = FALSE)[["elapsed"]]
  tape <- time(runtime <- opal_rtmb(x, fresh = TRUE))
  env <- runtime$env
  fixed <- env$last.par.best[-env$random]
  # Not at the fit itself, where the inner optimisation has nothing to do.
  list(tape = tape, evaluation = time(for (by in c(1e-4, -1e-4)) runtime$fn(fixed + by)) / 2 + 1e-4)
}

# The expected number of evaluations for each element of `index_obs` and of the `comp_obs` of
# whole fish, 0 for those without a residual.
#
# * A count is varied until its probability has fallen by exp(25), which is known from the fit.
# * An index value is varied in steps of half and of a quarter of its SD over about 4.5 SDs of
#   its prediction on each side: about 20 and 40 evaluations if the random effects add little.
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
  index[r$obs[r$lambda != 0 & !first & of_index(chosen$indices[r$row, , drop = FALSE])]] <- 30
  data <- suppressWarnings(suppressMessages(.opal_residual_data(
    inputs$composition_records, inputs$comp_obs, chosen$fleets, chosen$years, chosen$types)))
  share <- rep(0, length(data$comp_obs))
  if (nrow(data$records)) {
    expected <- .opal_composition_expected(data$records, walk, inputs)
    theta <- .opal_composition_theta(data$records, parameters)
    j <- match(data$table$record, data$records$record)
    for (i in which(data$table$reason == "")) {
      s <- j[i]
      record <- data$records[s, ]
      share[data$table$cell[i]] <- if (record$distribution == "dirichlet") 300 else {
        x <- data$comp_obs[record$obs_start:record$obs_end]
        1 + .opal_counts_walked(x, data$table$bin[i], expected[[s]]$p, theta[[s]],
                                record$distribution)
      }
    }
  }
  list(index_obs = index, comp_obs = share)
}

# How many counts of a bin are less than exp(25) times less probable than the observed one,
# with the first on each side that is not.
.opal_counts_walked <- function(x, bin, p, theta, distribution, ytol = 25) {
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
  (cumsum(clock$each[[name]][cells]) * clock$seconds) %/% clock$part
}

# A call for the observations `subset` is done.
.opal_clock_tick <- function(clock, name, subset) {
  if (is.null(clock)) return(invisible())
  done <- pmin(clock$left[[name]][subset], clock$each[[name]][subset])
  clock$left[[name]][subset] <- clock$left[[name]][subset] - done
  .opal_clock_say(clock)
}

# Evaluations before the calls of RTMB, which `each` does not have: only the time passes.
.opal_clock_add <- function(clock, n) {
  if (!is.null(clock)) .opal_clock_say(clock)
  invisible()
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

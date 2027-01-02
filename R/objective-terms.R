# The terms of the objective on both engines (#301) -------------------------------------
#
# The objective is a sum of seven weighted terms (dev/ENGINE-SPEC.md section 6). This file has
# one list of them for the outputs that read a fit term by term, opal_data_weights() and
# opal_compare(): what each term is called, what it is worth at the fit, and what it is made
# of besides the estimates. The two engines hold their data in other tables, so each has a
# reader (`_v6`, `_v7`); all that is done with the tables is the same code.

# The terms by their name in opal_report()$objective_terms, with that of 0.2.0's report.
# In the order in which 0.2.0's objective is added up: another one changes its last digit.
.opal_objective_terms <- c(
  prior = "lp_prior_w", penalty = "lp_penalty_w", recruitment = "lp_rec_w",
  initial_recruitment = "lp_init_rec_w", index = "lp_cpue_w",
  length_composition = "lp_lf_w", weight_composition = "lp_wf_w")

# The engine's name of a parameter of the configuration.
.opal_engine_name <- function(parameter) {
  .opal_parameter_spec$engine[match(parameter, .opal_parameter_spec$parameter)]
}

# Values at the fit ----------------------------------------------------------------------

# The value of each term at the fit, by the names above. With random effects these are the
# terms at the fitted effects; the objective is then another number (the marginal).
.opal_term_values <- function(fit) {
  if (.opal_is_v7(fit)) {
    # A stored fit of another version of the engine stops here, as in opal_report().
    .opal_check_engine_inputs(fit)
    return(.opal_object_pass(fit)$objective_terms[names(.opal_objective_terms)])
  }
  par <- fit$fit$opt$par
  if (length(fit$random)) par <- fit$fit$last_par_best
  report <- opal_rtmb(fit)$report(par)
  vapply(.opal_objective_terms, function(name) sum(as.numeric(report[[name]] %||% 0)), 1)
}

# What a term is made of ------------------------------------------------------------------

# For each term a table of its data: what its value depends on besides the estimates and the
# model's dynamics. .opal_counted() leaves out what has no weight.
.opal_term_data <- function(fit) {
  terms <- if (.opal_is_v7(fit)) .opal_term_data_v7(fit) else .opal_term_data_v6(fit)
  terms[names(.opal_objective_terms)]
}

# The rows of a table that are part of the objective: not those with a weight (lambda) of 0.
.opal_counted <- function(d) if (is.null(d$lambda)) d else d[d$lambda != 0, , drop = FALSE]

# `n`: how many deviations the density counts, an element once for each time (R33, R36). A fixed one
# leaves the density of the default preset, so then two objectives differ by more than the fit.
.opal_deviation_data <- function(n, lambda) {
  data.frame(lambda = lambda, deviations = n)[n > 0L, , drop = FALSE]
}

# Where the data of a fit belong: `of`, the names of their series or fleets, and the model
# year and step in the year of `step`. NA where a fit of 0.2.0's engine does not say, because
# it was not made from a configuration.
.opal_data_place <- function(of, step, calendar) {
  at <- match(step, calendar$step)
  data.frame(of = as.character(of), year = as.integer(calendar$year)[at],
             step_in_year = as.integer(calendar$step_in_year)[at])
}

.opal_term_data_v7 <- function(fit) {
  inputs <- fit[["engine_inputs"]]
  o <- inputs$options
  p <- inputs$priors
  i <- inputs$index_records
  r <- inputs$composition_records
  counted <- function(name) {
    # A stored fit can have another name of the engine.
    terms <- inputs$deviation_terms
    sum(terms$count[.opal_vector_name(terms$parameter) == name])
  }
  # A sample's step is in `timing`; by its events it has none where the fleet has no catch.
  timing <- fit[["config"]]$timing
  timing <- timing[timing$process == "composition", , drop = FALSE]
  step <- timing$step[match(.opal_engine_time_key(r$fleet, r),
                            .opal_engine_time_key(timing$target, timing))]
  counts <- lapply(seq_len(nrow(r)), function(k) inputs$comp_obs[r$obs_start[k]:r$obs_end[k]])
  bins <- lapply(inputs$schemes, function(s) .opal_sample_bins(s$edges, s$rebin))[r$scheme]
  samples <- cbind(.opal_data_place(r$fleet, step, inputs$steps),
                   sex = ifelse(is.na(r$sex), "all", r$sex), tails = .opal_sample_tails(fit),
                   r[c("lambda", "distribution", "n", "constant", "constant_form")])
  of_type <- function(type) {
    k <- r$type == type
    .opal_sample_data(samples[k, , drop = FALSE], counts[k], bins[k])
  }
  list(prior = data.frame(of = .opal_prior_of(fit, p$parameter, p$position),
                          lambda = p$lambda * p$use * o$lambda_prior,
                          distribution = p$distribution, par1 = p$par1, par2 = p$par2),
       penalty = data.frame(lambda = o$lambda_penalty, reads = o$penalty_reads,
                            width = o$catch_penalty_eps),
       recruitment = .opal_deviation_data(counted("rdev_est"),
                                          o$lambda_recruitment),
       initial_recruitment = .opal_deviation_data(counted("init_rdev_a"),
                                                  o$lambda_initial_recruitment),
       index = cbind(.opal_event_place(i$index, i$event, inputs), lambda = i$lambda,
                     value = exp(inputs$index_obs[i$obs]), sd_log = i$sd_log),
       length_composition = of_type("length"), weight_composition = of_type("weight"))
}

# What the priors of a fit are of: the keys of the elements `place` of its vectors `parameter`.
# NA where the fit has no names.
.opal_prior_of <- function(fit, parameter, place) {
  if (!length(parameter)) return(character())
  e <- .opal_fit_elements(fit, .opal_names_context(fit, .opal_sel_fit_context(fit)))
  at <- match(.opal_key(parameter, place), .opal_key(e$block, sequence(rle(e$block)$lengths)))
  key <- .opal_element_key(e)
  # The prior of an uncentred catchability is on another quantity than that of the centred one.
  k <- which(e$parameter == "catchability" & !is.na(e$unit))
  key[k] <- .opal_key(key[k], e$unit[k])
  ifelse(is.na(e$parameter), NA_character_, key)[at]
}

# .opal_data_place() of the new engine's `event` numbers.
.opal_event_place <- function(of, event, inputs) {
  events <- inputs$events
  .opal_data_place(of, events$step[match(event, events$event)], inputs$steps)
}

# The bins with the `edges`, as the likelihood compares a sample in them with the model: the
# `lower` and `upper` edge of each, and whether they leave out some of the predicted fish
# (`truncated`), because this model has some that the rule, `tails`, drops. `rebin` has the share
# of each of the model's bins (columns) in them, a matrix or one for each partition.
.opal_sample_bins <- function(edges, rebin) {
  if (is.matrix(rebin)) rebin <- list(list(value = rebin))
  cut <- vapply(rebin, function(x) any(colSums(x$value) < 1 - 1e-6), NA)
  data.frame(lower = edges[-length(edges)], upper = edges[-1L], truncated = any(cut))
}

# What happens to the predicted fish outside the bins of each sample of a fit of the new engine:
# "accumulate", "truncate" or, for "accumulate" on the weight bins of the legacy preset,
# "weight_bins": the fish that are heavier or lighter than all of these are left out.
.opal_sample_tails <- function(fit) {
  cfg <- fit[["config"]]
  inputs <- fit[["engine_inputs"]]
  r <- inputs$composition_records
  # The predicted fish are what both rules named "truncate" leave out (.opal_engine_scheme()).
  tails <- sub("_predicted", "", vapply(inputs$schemes, `[[`, "", "tails"))[r$scheme]
  if (!identical(.opal_setting(cfg, "preset"), "legacy") || !any(r$type == "weight")) return(tails)
  # Only a size range leaves a part of the model's weight bins.
  own <- .opal_engine_bin_grid(cfg, inputs, "weight")$grid
  l <- cfg$likelihood
  range <- l$target[l$component == "weight_composition" & !(is.na(l$min_size) & is.na(l$max_size))]
  native <- vapply(seq_along(tails), function(i) {
    at <- match(inputs$schemes[[r$scheme[i]]]$edges, own)
    r$type[i] == "weight" && !anyNA(at) && all(diff(at) == 1L) &&
      (length(at) == length(own) || r$fleet[i] %in% range)
  }, NA)
  ifelse(native & tails == "accumulate", "weight_bins", tails)
}

# The same for the `n` samples of a data list of 0.2.0; one without bin schemes has them on the
# model's own bins.
.opal_sample_tails_v6 <- function(d, type, n) {
  tails <- rep(d[[paste0(type, "_tails")]] %||% "accumulate", n)
  own <- d[[paste0(type, "_native_i")]] %||% rep(TRUE, n)
  ifelse(type == "wf" & own & tails == "accumulate", "weight_bins", tails)
}

# A row for each bin of each composition sample: the columns of `samples`, one row per sample,
# those of its `bins` and the `proportion` of its `counts`. The size of the sample is only in
# `n`. Where the likelihood takes whole fish, a proportion is within `rounding` of the
# observed one.
.opal_sample_data <- function(samples, counts, bins) {
  row <- rep(seq_len(nrow(samples)), lengths(counts))
  whole <- samples$distribution == "dirichlet_multinomial" & samples$constant_form == "numbers"
  samples$rounding <- ifelse(whole, 1 / samples$n, 0)
  # Without a constant there is nothing to add in one form or the other.
  samples$constant_form[samples$constant == 0] <- "none"
  cbind(samples[row, , drop = FALSE], do.call(rbind, bins),
        proportion = as.numeric(unlist(lapply(counts, function(x) x / sum(x)))))
}

.opal_term_data_v6 <- function(fit) {
  d <- .opal_data_of(fit)
  ctx <- .opal_names_context(fit)
  lambda <- get_lambdas(d)
  index <- .opal_index_data_v6(d)
  samples <- lapply(c(length_composition = "lf", weight_composition = "wf"), function(type) {
    s <- .opal_samples_v6(d, type)
    if (is.null(s)) return(data.frame(lambda = numeric()))
    k <- which(s$samples$included)
    one <- s$samples[k, ]
    .opal_sample_data(
      cbind(.opal_data_place(as.character(ctx$fleets)[one$fishery], one$step, ctx$calendar),
            sex = rep("all", length(k)), tails = .opal_sample_tails_v6(d, type, nrow(s$samples))[k],
            lambda = lambda[[type]][one$fishery],
            distribution = rep(s$distribution, length(k)), n = one$n,
            constant = rep(d[[paste0(type, "_addtocomp")]] %||% 1e-8, length(k)),
            # Added to the numbers, as `constant_form` says for the new engine.
            constant_form = rep("numbers", length(k))),
      .opal_counts_v6(d, type, s$samples)[k], .opal_bins_v6(d, type, s$samples)[k])
  })
  c(list(prior = .opal_prior_data_v6(fit, d, lambda),
         # What the penalty reads and its width: do_dynamics().
         penalty = data.frame(lambda = lambda$penalty, reads = "sum_of_rates", width = 0.001),
         recruitment = .opal_deviation_data(length(fit$parameters$rdev_y), lambda$rec),
         initial_recruitment = .opal_deviation_data(length(fit$parameters$init_rdev_a),
                                                    lambda$init_rec),
         index = cbind(.opal_data_place(as.character(ctx$index_names)[index$index], index$step,
                                        ctx$calendar),
                       lambda = lambda$cpue[index$index], value = index$value,
                       sd_log = index$se)),
    samples)
}

# Data that belong to no term ---------------------------------------------------------------

# What is given to a model besides the terms and moves its objective all the same: the catches,
# `sigma_r` and the bias adjustments where they are fixed, and which parameters are random
# effects (then the objective is an integral over them). A table for each, as above.
.opal_other_data <- function(fit) {
  sigma_r <- .opal_engine_name("sigma_r")
  estimated <- !anyNA(fit$map[[sigma_r]] %||% 1L)
  value <- fit$fit$parameters[[sigma_r]]
  bias <- .opal_fit_bias(fit)
  bias <- bias[bias != 0]
  list(catch = .opal_catch_data(fit),
       sigma_r = data.frame(value = if (estimated || is.null(value)) NA_real_ else exp(value[1L])),
       bias_adjustment = data.frame(of = names(bias) %||% rep(NA_character_, length(bias)),
                                    value = unname(bias)),
       random_effects = data.frame(of = .opal_random_parameters(fit)))
}

# The random effects of a fit by the names of the configuration's `parameters`.
.opal_random_parameters <- function(fit) {
  .opal_parameter_spec$parameter[match(.opal_vector_name(fit$random, "0.2.0"),
                                       .opal_parameter_spec$engine)]
}

.opal_catch_data <- function(fit) {
  if (.opal_is_v7(fit)) {
    inputs <- fit[["engine_inputs"]]
    r <- inputs$removals
    out <- cbind(.opal_event_place(r$fleet, r$event, inputs), r[c("catch", "in_weight")])
  } else {
    d <- .opal_data_of(fit)
    ctx <- .opal_names_context(fit)
    at <- which(!is.na(d$catch_obs_ysf), arr.ind = TRUE)
    out <- cbind(.opal_data_place(as.character(ctx$fleets)[at[, 3L]], at[, 1L], ctx$calendar),
                 catch = d$catch_obs_ysf[at], in_weight = d$catch_units_f[at[, 3L]] == 1)
  }
  out[out$catch > 0, , drop = FALSE]
}

# Comparing the tables ------------------------------------------------------------------------

# Which differences keep two objectives from being compared (decided by the project lead,
# 2026-12-30): those in these columns of these tables. They are the observations, with the
# distribution that they are given, and the random effects. Every other difference, in weights,
# sample sizes, SDs, priors or what is fixed, leaves a `delta` that needs a note.
.opal_sample_columns <- c("of", "year", "step_in_year", "sex", "lower", "upper",
                          "distribution", "constant", "constant_form", "proportion", "tails")
.opal_observations <- list(
  index = c("of", "year", "step_in_year", "value"), length_composition = .opal_sample_columns,
  weight_composition = .opal_sample_columns, random_effects = "of")

# How each table of a fit, `a`, differs from that of another, `b`: "no", "note", "observations",
# or "rounding" for a note where the observations are the same only within the rounding to whole
# fish; by the names of the tables.
.opal_table_differences <- function(a, b) {
  vapply(stats::setNames(nm = names(a)), function(name) {
    x <- .opal_counted(a[[name]])
    y <- .opal_counted(b[[name]])
    if (.opal_same_data(x, y, setdiff(names(x), c("rounding", "truncated")))) return("no")
    columns <- .opal_observations[[name]]
    if (is.null(columns)) return("note")
    # A series or fleet that has a weight in only one of the fits has its observations in both.
    # Without names in one of them all are compared.
    a <- a[[name]]
    b <- b[[name]]
    of <- if (!anyNA(c(a$of, b$of))) union(x$of, y$of) else c(a$of, b$of)
    same <- function(whole_fish) {
      .opal_same_data(a[a$of %in% of, , drop = FALSE], b[b$of %in% of, , drop = FALSE], columns,
                      whole_fish = whole_fish)
    }
    if (same(FALSE)) "note" else if (same(TRUE)) "rounding" else "observations"
  }, "")
}

# The fleets or series in which two tables of .opal_term_data() differ in `columns` (NULL: in any), or
# none where all of them do, or where the tables do not name them.
.opal_differing <- function(a, b, columns = NULL) {
  if (is.null(a$of) || is.null(b$of) || is.null(a$lambda)) return(character())
  a <- .opal_counted(a)
  b <- .opal_counted(b)
  if (anyNA(c(a$of, b$of))) return(character())
  of <- union(a$of, b$of)
  columns <- columns %||% setdiff(names(a), c("rounding", "truncated"))
  differ <- !vapply(of, function(x) {
    .opal_same_data(a[a$of == x, , drop = FALSE], b[b$of == x, , drop = FALSE], columns)
  }, NA)
  if (all(differ)) character() else of[differ]
}

# Whether two tables have the same rows in `columns`, in any order. Numbers may differ by one
# in 1e6, each of them, and proportions with `whole_fish` also by the rounding to these; what one
# of the fits does not say (a column of NA) is not compared.
.opal_same_data <- function(a, b, columns = names(a), tolerance = 1e-6, whole_fish = FALSE) {
  if (identical(a, b)) return(TRUE)
  if (nrow(a) != nrow(b)) return(FALSE)
  if (!nrow(a)) return(TRUE)
  said <- columns[!vapply(columns, function(x) all(is.na(a[[x]])) || all(is.na(b[[x]])), NA)]
  if (!length(said)) return(TRUE)
  a <- .opal_in_order(a, said)
  b <- .opal_in_order(b, said)
  all(vapply(said, function(x) {
    u <- a[[x]]
    v <- b[[x]]
    if (!identical(is.na(u), is.na(v))) return(FALSE)
    same <- u == v
    # A rule for fish outside the bins is one only where a model has some that it leaves out.
    if (x == "tails") same <- same | !(a$truncated | b$truncated)
    if (is.numeric(u)) {
      # The same proportions are rounded in another way to another number of whole fish, or in
      # only one of the fits.
      rounding <- if (x == "proportion" && whole_fish) {
        ifelse(a$rounding == b$rounding, 0, a$rounding + b$rounding)
      } else {
        0
      }
      same <- same | abs(u - v) <= tolerance * pmax(abs(u), abs(v)) + 1e-10 + rounding
    }
    all(same, na.rm = TRUE)
  }, NA))
}

# The rows by `columns`, in an order that does not depend on the engine or on the last digits.
.opal_in_order <- function(d, columns = names(d)) {
  key <- lapply(unname(d[columns]), function(x) {
    if (is.numeric(x)) signif(round(x, 10), 8) else x
  })
  d[do.call(order, c(key, list(method = "radix"))), , drop = FALSE]
}

# 0.2.0's data ------------------------------------------------------------------------------

# The rows of the index data that the likelihood of 0.2.0 reads, with their `index` and `step`.
.opal_index_data_v6 <- function(d) {
  cpue <- d$cpue_data
  if (is.null(cpue) || !nrow(cpue) || !isTRUE(d$cpue_switch > 0)) {
    return(data.frame(index = integer(), step = integer(), value = numeric(), se = numeric()))
  }
  # `[[`, because a tibble warns about a missing column with `$`.
  data.frame(index = cpue[["index"]] %||% rep(1L, nrow(cpue)),
             step = cpue[["ts"]] %||% rep(NA_integer_, nrow(cpue)), value = cpue$value,
             se = cpue$se)
}

# The elements of the priors of 0.2.0's objective.
.opal_prior_data_v6 <- function(fit, d, lambda) {
  priors <- d$priors
  if (isTRUE(lambda$prior_mapped_only) &&
      !isTRUE(attr(priors, "opal_mapped_only_resolved"))) {
    priors <- .opal_resolve_prior_lambdas(priors, fit$map, fit$parameters)
  }
  rows <- lapply(priors, function(p) {
    n <- length(fit$parameters[[p$index]])
    name <- if (is.numeric(p$index)) names(fit$parameters)[p$index] else p$index
    data.frame(of = .opal_prior_of(fit, rep(name, n), seq_len(n)),
               lambda = rep_len(p$lambda %||% 1, n) * lambda$prior,
               distribution = rep(p$type, n), par1 = rep_len(as.vector(p$par1), n),
               par2 = rep_len(as.vector(p$par2), n))
  })
  none <- data.frame(of = character(), lambda = numeric(), distribution = character(),
                     par1 = numeric(), par2 = numeric())
  do.call(rbind, c(list(none), unname(rows)))
}

# The composition samples of 0.2.0's data for `type` ("lf" or "wf"), in the order of its
# likelihood, or NULL when that is off: `samples` with the `fishery`, the `step`, the size `n`
# that the distribution uses, and whether the likelihood includes it.
.opal_samples_v6 <- function(d, type) {
  field <- function(name) d[[paste0(type, "_", name)]]
  switch_ <- field("switch")
  if (is.null(switch_) || switch_ == 0) return(NULL)
  # Per sample: its fleet and input n, from the per-fleet lists that every
  # prepared data list has (prep_lf_data(), prep_wf_data()). The
  # Dirichlet-multinomial uses the integer n.
  fleets <- field("fishery_f")
  nfi <- field("n_fi")
  # The engine's fallback (opal_model()): the per-fleet lists from the
  # per-sample n and fleet (Copilot C9 on PR 289).
  if (is.null(nfi) && !is.null(field("n")) && !is.null(field("fishery"))) {
    nfi <- split(field("n"), field("fishery"))
  }
  if (!length(fleets) || length(nfi) != length(fleets)) return(NULL)
  fishery <- rep(fleets, lengths(nfi))
  n <- as.numeric(unlist(nfi, use.names = FALSE))
  if (switch_ == 3L) {
    n_int <- field("n_int_fi")
    n <- if (length(n_int) == length(fleets)) as.numeric(unlist(n_int, use.names = FALSE)) else
      floor(n + 0.5)
  }
  # Samples the likelihood uses (likelihoods.R): fleets that are not
  # removals, with a positive n.
  removal <- d$removal_switch_f
  included <- (if (is.null(removal)) TRUE else removal[fishery] == 0) & n > 0
  step <- unlist(field("year_fi"), use.names = FALSE)
  if (length(step) != length(n)) step <- rep(NA_integer_, length(n))
  list(distribution = c("multinomial", "dirichlet", "dirichlet_multinomial")[switch_],
       samples = data.frame(fishery = fishery, step = step, n = n, included = included))
}

# What the likelihood compares with its predictions, for each of the `samples` above.
.opal_counts_v6 <- function(d, type, samples) {
  field <- function(name) d[[paste0(type, "_", name)]]
  bins <- field("nbins_i") %||% (field("maxbin") - field("minbin") + 1L)[samples$fishery]
  obs <- switch(field("switch"), field("obs_flat"), field("obs_prop"), field("obs_ints"))
  unname(split(as.numeric(obs), rep(seq_len(nrow(samples)), bins)))
}

# The bins of each of the `samples` above (.opal_sample_bins()).
.opal_bins_v6 <- function(d, type, samples) {
  field <- function(name) d[[paste0(type, "_", name)]]
  schemes <- field("scheme_edges")
  if (length(field("scheme")) == nrow(samples) && length(schemes)) {
    # Length edges that are the model's but for the tolerance are the model's (rebin_matrix()).
    snap <- function(edges) {
      if (type != "lf") return(edges)
      .opal_engine_snap(edges, .opal_composition_native_edges(d, type), field("edge_tol") %||% 0)
    }
    return(Map(function(edges, rebin) .opal_sample_bins(snap(edges), rebin), schemes,
               field("rebin_s"))[field("scheme")])
  }
  # Without schemes the likelihood puts the fish outside the range, predicted ones too, in the
  # end bins. Only the table from length to weight can leave some out.
  own <- .opal_composition_native_edges(d, type)
  cut <- type == "wf" && any(colSums(d$wf_rebin_matrix) < 1 - 1e-6)
  lapply(samples$fishery, function(f) {
    k <- field("minbin")[f]:field("maxbin")[f]
    data.frame(lower = own[k], upper = own[k + 1L], truncated = cut)
  })
}

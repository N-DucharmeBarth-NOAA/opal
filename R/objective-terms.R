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
    return(.opal_object_pass(fit)$objective_terms[names(.opal_objective_terms)])
  }
  par <- fit$fit$opt$par
  if (length(fit$random)) par <- fit$fit$last_par_best
  report <- opal_rtmb(fit)$report(par)
  vapply(.opal_objective_terms, function(name) sum(as.numeric(report[[name]] %||% 0)), 1)
}

# What a term is made of ------------------------------------------------------------------

# For each term a table of its data: what its value depends on besides the estimates and the
# model's dynamics. Two fits whose tables are the same for a term can be compared by it. Rows
# with a weight (lambda) of 0 are left out, because they add nothing to the objective.
.opal_term_data <- function(fit) {
  terms <- if (.opal_is_v7(fit)) .opal_term_data_v7(fit) else .opal_term_data_v6(fit)
  lapply(terms[names(.opal_objective_terms)], function(d) {
    # A small constant changes the counts of a sample by as little in either form (1e-4 of the
    # objective in the models of the tests). The Dirichlet takes the log of it, so there it counts.
    if (!is.null(d$constant)) {
      d$constant_form[d$constant == 0 | (d$constant <= 1e-7 & d$distribution != "dirichlet")] <-
        "either"
    }
    d <- d[d$lambda != 0, , drop = FALSE]
    # In an order that does not depend on names, on the engine or on the last digits.
    d <- d[do.call(order, unname(lapply(d, function(x) {
      if (is.numeric(x)) signif(round(x, 10), 8) else x
    }))), , drop = FALSE]
    row.names(d) <- NULL
    d
  })
}

.opal_deviation_data <- function(n, lambda) data.frame(lambda = lambda, deviations = n)

.opal_term_data_v7 <- function(fit) {
  inputs <- fit[["engine_inputs"]]
  o <- inputs$options
  p <- inputs$priors
  i <- inputs$index_records
  r <- inputs$composition_records
  # Counted by the configuration's name: a stored fit can have another name of the engine.
  parameter <- unlist(lapply(.opal_names_context_v7(fit)$elements, `[[`, "parameter"))
  obs <- lapply(seq_len(nrow(r)), function(k) inputs$comp_obs[r$obs_start[k]:r$obs_end[k]])
  compositions <- .opal_sample_data(r$n, obs, r$distribution, r$lambda, r$constant,
                                    r$constant_form)
  list(prior = data.frame(lambda = p$lambda * p$use * o$lambda_prior,
                          distribution = p$distribution, par1 = p$par1, par2 = p$par2),
       penalty = data.frame(lambda = o$lambda_penalty, reads = o$penalty_reads,
                            width = o$catch_penalty_eps),
       recruitment = .opal_deviation_data(sum(parameter == "recruitment_deviation"),
                                          o$lambda_recruitment),
       initial_recruitment = .opal_deviation_data(sum(parameter == "initial_deviation"),
                                                  o$lambda_initial_recruitment),
       index = data.frame(lambda = i$lambda, value = inputs$index_obs[i$obs], sd_log = i$sd_log),
       length_composition = compositions[r$type == "length", , drop = FALSE],
       weight_composition = compositions[r$type == "weight", , drop = FALSE])
}

# One row per composition sample. Its counts are told from others by the number of bins, the
# mean bin and the sum of squares.
.opal_sample_data <- function(n, obs, distribution, lambda, constant, constant_form) {
  number <- function(f) vapply(obs, f, 1)
  data.frame(lambda = lambda, distribution = distribution, n = as.numeric(n), bins = lengths(obs),
             mean_bin = number(function(x) sum(x * seq_along(x)) / sum(x)),
             squares = number(function(x) sum(x^2)),
             constant = constant, constant_form = constant_form)
}

.opal_term_data_v6 <- function(fit) {
  d <- .opal_data_of(fit)
  lambda <- get_lambdas(d)
  index <- .opal_index_data_v6(d)
  samples <- lapply(c(length_composition = "lf", weight_composition = "wf"), function(type) {
    s <- .opal_samples_v6(d, type)
    if (is.null(s)) return(.opal_sample_data(numeric(), list(), character(), numeric(), numeric(),
                                             character()))
    k <- which(s$samples$included)
    n <- length(k)
    .opal_sample_data(s$samples$n[k], .opal_counts_v6(d, type, s$samples)[k],
                      rep(s$distribution, n), lambda[[type]][s$samples$fishery[k]],
                      rep(d[[paste0(type, "_addtocomp")]] %||% 1e-8, n),
                      # Added to the numbers, as `constant_form` says for the new engine.
                      rep("numbers", n))
  })
  c(list(prior = .opal_prior_data_v6(fit, d, lambda),
         # What the penalty reads and its width: do_dynamics().
         penalty = data.frame(lambda = lambda$penalty, reads = "sum_of_rates", width = 0.001),
         recruitment = .opal_deviation_data(length(fit$parameters$rdev_y), lambda$rec),
         initial_recruitment = .opal_deviation_data(length(fit$parameters$init_rdev_a),
                                                    lambda$init_rec),
         index = data.frame(lambda = lambda$cpue[index$index], value = log(index$value),
                            sd_log = index$se)),
    samples)
}

# The rows of the index data that the likelihood of 0.2.0 reads, with their `index`.
.opal_index_data_v6 <- function(d) {
  cpue <- d$cpue_data
  if (is.null(cpue) || !nrow(cpue) || !isTRUE(d$cpue_switch > 0)) {
    return(data.frame(index = integer(), value = numeric(), se = numeric()))
  }
  # `[[`, because a tibble warns about a missing column with `$`.
  data.frame(index = cpue[["index"]] %||% rep(1L, nrow(cpue)),
             value = cpue$value, se = cpue$se)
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
    data.frame(lambda = rep_len(p$lambda %||% 1, n) * lambda$prior,
               distribution = rep(p$type, n), par1 = rep_len(as.vector(p$par1), n),
               par2 = rep_len(as.vector(p$par2), n))
  })
  none <- data.frame(lambda = numeric(), distribution = character(), par1 = numeric(),
                     par2 = numeric())
  do.call(rbind, c(list(none), unname(rows)))
}

# The composition samples of 0.2.0's data for `type` ("lf" or "wf"), in the order of its
# likelihood, or NULL when that is off: `samples` with the `fishery`, the size `n` that the
# distribution uses, and whether the likelihood includes it.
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
  list(distribution = c("multinomial", "dirichlet", "dirichlet_multinomial")[switch_],
       samples = data.frame(fishery = fishery, n = n, included = included))
}

# What the likelihood compares with its predictions, for each of the `samples` above.
.opal_counts_v6 <- function(d, type, samples) {
  field <- function(name) d[[paste0(type, "_", name)]]
  bins <- field("nbins_i") %||% (field("maxbin") - field("minbin") + 1L)[samples$fishery]
  obs <- switch(field("switch"), field("obs_flat"), field("obs_prop"), field("obs_ints"))
  unname(split(as.numeric(obs), rep(seq_len(nrow(samples)), bins)))
}

# The names of the terms by which two fits cannot be compared, from their .opal_term_data().
.opal_terms_that_differ <- function(a, b) {
  same <- vapply(names(a), function(name) {
    isTRUE(all.equal(a[[name]], b[[name]], tolerance = 1e-6))
  }, NA)
  names(a)[!same]
}

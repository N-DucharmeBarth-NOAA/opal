# Spec tests of opal #300 (test-spec-300-likelihoods.R): the calls to the code.
#
# Every `s300_*()` calls opal's code on the arguments that its test works out by hand.
# `S300_BREAK=<name>` puts one deliberate error into the configuration wrappers at the end
# (s300_broken()); errors in the other functions have to be put into opal's code.

s300_broken <- function(name) identical(Sys.getenv("S300_BREAK"), name)

# Tables of the engine -----------------------------------------------------------------
# Indices, one per element of `index` (argument lists of s300_index()), each with its own
# version of catchability and its own creep, omega and tau.
s300_index_tables <- function(index, centred = FALSE) {
  default <- list(creep = 0, omega = 1, tau = 0, q = 1, lambda = 1)
  index <- lapply(index, function(i) utils::modifyList(default, i))
  rows <- lengths(lapply(index, `[[`, "V"))
  j <- rep(seq_along(index), rows)
  get <- function(name) as.numeric(unlist(lapply(index, `[[`, name)))
  step <- unlist(lapply(index, function(i) i$creep_step %||% (seq_along(i$V) - 1)))
  sd_log <- unlist(lapply(index, function(i) rep_len(i$sd_log, length(i$V))))
  list(records = data.frame(index = paste0("index", j), obs = seq_along(j), lambda = get("lambda")[j],
                            sd_log = sd_log, creep_step = step, creep = j,
                            hyperstability = j, extra_sd = j, catchability = j),
       versions = data.frame(quantity = "catchability", form = "estimated",
                             name = paste0("v", seq_along(index))),
       version_values = data.frame(version = seq_along(index), parameter = "log_cpue_q",
                                   position = seq_along(index), index = 1L),
       unit = if (centred) "centred" else "uncentred",
       parameters = list(cpue_creep = get("creep"), log_cpue_omega = log(get("omega")),
                         log_cpue_tau = log(get("tau")), log_cpue_q = log(get("q"))),
       vulnerable = get("V"))
}
# Composition samples as records, with the walk's results that they need: `y`, the binned
# prediction (one age class for each bin, a key of 1 on the diagonal); `obs`, `n`, `theta`,
# `distribution`, `add_to_comp`, `legacy`, `lambda`, `fleet`, `type`, `year`.
s300_engine <- function(samples) {
  get <- function(name, default) {
    unlist(lapply(samples, function(s) s[[name]] %||% default))
  }
  obs <- lapply(samples, `[[`, "obs")
  K <- lengths(obs)
  bins <- unique(K)
  end <- cumsum(K)
  n <- as.numeric(get("n", NA))
  distribution <- get("distribution", "multinomial")
  constants <- .opal_composition_constants(obs, n, distribution == "dirichlet")
  records <- data.frame(
    record = seq_along(obs), accumulator = seq_along(obs), partition_set = 1L, n = n, scheme = match(K, bins),
    obs_start = end - K + 1L, obs_end = end, distribution = distribution,
    constant = get("add_to_comp", 1e-8),
    constant_form = ifelse(get("legacy", FALSE), "numbers", "proportions"),
    dispersion = ifelse(distribution == "multinomial", NA, seq_along(obs)),
    biology = match(K, bins), lambda = get("lambda", 1), fleet = get("fleet", ""),
    type = get("type", "length"), year = get("year", 0))
  records$cells <- constants$cells
  records$log_norm <- constants$log_norm
  log_theta <- log(as.numeric(get("theta", NA)))
  list(inputs = list(composition_records = records, comp_obs = unlist(obs),
                     partition_sets = list(all = 1L),
                     schemes = lapply(bins, function(k) list(rebin = diag(k)))),
       walk = list(compositions = lapply(samples, function(s) {
         structure(s$y, dim = c(length(s$y), 1L))
       }), biology = lapply(bins, function(k) list(key = engine_key(diag(k))))),
       parameters = list(log_lf_tau = log_theta, log_wf_tau = log_theta))
}
# The records simulated `times` times: the flat vectors, one after the other.
s300_engine_draw <- function(e, times = 1L) {
  obj <- RTMB::MakeADFun(function(p) {
    comp_obs <- e$inputs$comp_obs
    comp_obs <- RTMB::OBS(comp_obs)
    sum(.opal_composition_terms(comp_obs, e$walk, e$parameters, e$inputs)) + p$a^2
  }, list(a = 0), silent = TRUE)
  unlist(lapply(seq_len(times), function(i) obj$simulate()$comp_obs))
}

# Index --------------------------------------------------------------------------------
# One row per index value of the rows that use one catchability version. `V`: vulnerable
# quantity (the 1e-6 included), `value`: observed index, `sd_log`, `creep` (c), `creep_step`,
# `omega`, `tau`, `q` on their natural scales, `lambda` of the index's likelihood row.
# Value: `pred` (log prediction) and `terms` (weighted negative log density per row).
s300_index <- function(V, value, sd_log, creep = 0, creep_step = seq_along(V) - 1,
                       omega = 1, tau = 0, q = 1, lambda = 1, centred = FALSE) {
  t <- s300_index_tables(list(list(V = V, sd_log = sd_log, creep = creep,
                                   creep_step = creep_step, omega = omega, tau = tau, q = q,
                                   lambda = lambda)), centred)
  inputs <- s300_index_inputs(t)
  one <- rep(1, length(V))
  list(pred = .opal_index_expected(V, t$parameters, inputs, one)$mean,
       terms = .opal_index_terms(log(value), V, t$parameters, inputs, one))
}
s300_index_inputs <- function(t) {
  list(index_records = t$records, versions = t$versions, version_values = t$version_values,
       options = list(catchability_unit = t$unit))
}

# Compositions: the prediction ---------------------------------------------------------
# `A`: numbers at age of the accumulator, [age, partition]; `key`: a list, one [length,
# age] matrix per partition; `rebin`: [bin, length]. `legacy` selects the constant in
# numbers. Value: p.
s300_expected <- function(A, key, rebin, add_to_comp, legacy = FALSE) {
  records <- data.frame(accumulator = 1L, partition_set = 1L, biology = 1L, scheme = 1L, constant = add_to_comp,
                        constant_form = if (legacy) "numbers" else "proportions",
                        distribution = "multinomial")
  key <- if (is.list(key)) key else rep(list(key), NCOL(A))
  keys <- lapply(seq_along(key), function(g) list(partitions = g, value = key[[g]]))
  .opal_composition_expected(records, list(compositions = list(as.matrix(A)),
                                           biology = list(list(key = keys))),
                             list(schemes = list(list(rebin = rebin)),
                                  partition_sets = list(all = seq_len(NCOL(A)))))[[1L]]$p
}

# Compositions: the density ------------------------------------------------------------
# The log density as fitted (counts `x`, proportions for the Dirichlet; `p` sums to 1),
# with all constants. The wrapper is the fitting branch: whatever cells and constants of
# the data the code passes to its density, it derives them from `x` here.
s300_logdens <- function(x, n, p, theta = NA, distribution) {
  k <- .opal_composition_constants(list(x), n, distribution == "dirichlet")
  .opal_composition_likelihoods[[distribution]]$density(
    x, p, theta, list(n = n, cells = k$cells[[1L]], log_norm = k$log_norm, lambda = 1), p)
}

# Value and gradient of minus the log density in c(log y, log theta), taped, where y is
# the binned prediction and p follows from it with the constant `a`. `scale` multiplies y
# (0 gives the all-zero prediction).
s300_comp_gradient <- function(x, y, theta, a, distribution, legacy = FALSE, scale = 1) {
  n <- sum(x)
  if (distribution == "dirichlet") n <- 10
  f <- function(par) {
    z <- exp(par[seq_along(y)]) * scale
    e <- s300_engine(list(list(y = z, obs = x, n = n, theta = 1, add_to_comp = a,
                               distribution = distribution, legacy = legacy)))
    sum(.opal_composition_terms(x, e$walk, list(log_lf_tau = par[length(y) + 1L]), e$inputs))
  }
  at <- c(log(y), log(if (is.na(theta)) 1 else theta))
  tape <- RTMB::MakeTape(f, at)
  list(value = tape(at), gradient = drop(tape$jacobian(at)))
}

# Compositions: the data ---------------------------------------------------------------
# One sample: `count` on bins `edges`, the model's length bins `model_edges`, the fields of
# its likelihood row, and `theta` aside. NULL when the sample is not used. Value: `n`, the
# effective sample size; `obs`, the counts scaled to it (proportions for the Dirichlet);
# `edges`, the bins kept; `rebin`, [bin kept, model bin].
s300_sample <- function(count, edges, model_edges = edges, distribution = "multinomial",
                        n_cap = NA, var_adjust = 1, add_to_comp = 1e-8, min_size = NA,
                        max_size = NA, tails = "accumulate", legacy = FALSE,
                        units = model_units, model_units = "cm", tol = NULL) {
  # `units` of `edges`, `model_units` of `model_edges`, `min_size` and `max_size`; edges
  # within `tol` of a model edge are on it.
  grid <- list(source = model_edges, grid = model_edges, width = min(diff(model_edges)),
               tol = tol %||% (1e-8 * min(diff(model_edges))), units = model_units)
  if (units != model_units) edges <- .opal_unit_convert(edges, units, model_units)
  if (legacy && tails == "truncate") tails <- "truncate_predicted"
  x <- .opal_engine_scheme("length", edges, grid, min_size, max_size, tails, legacy)
  if (is.null(x$scheme)) return(NULL)
  y <- .opal_engine_observed(count, x$first, x$last,
                             list(distribution = distribution, n_cap = n_cap,
                                  var_adjust = var_adjust, add_to_comp = add_to_comp),
                             tails, legacy)
  if (!is.null(y)) c(y, list(edges = x$scheme$edges, rebin = x$scheme$rebin))
}

# Whole counts for rounded fits and residuals (R56): largest remainders to `size`.
s300_whole <- function(obs, n) .opal_integerize_composition(obs, n)$counts

# Deviations, priors, penalty ----------------------------------------------------------
# The weighted term of the recruitment deviations `z` (SD `sigma_r`); `b` is the bias
# adjustment of each, `lambda` the weight of the component.
s300_recruitment <- function(z, sigma_r, b = rep(1, length(z)), lambda = 1) {
  s300_deviations("rdev_y", z, sigma_r, b, lambda)
}
s300_initial <- function(dev, sigma_r, b = rep(1, length(dev)), lambda = 1) {
  s300_deviations("init_rdev_a", dev, sigma_r, b, lambda)
}
s300_deviations <- function(name, z, sigma_r, b, lambda) {
  .opal_deviation_term(z, name, sigma_r, s300_deviation_inputs(name, b), lambda)
}
# The tables of deviations `name` with the bias adjustments `b`, each estimated by itself except
# those that `fixed` numbers (#361).
s300_deviation_inputs <- function(name, b, fixed = integer()) {
  position <- setdiff(seq_along(b), fixed)
  list(settlement = data.frame(bias_adjustment = b),
       deviation_terms = data.frame(parameter = rep(name, length(position)), position = position,
                                    count = rep(1, length(position))))
}

# Priors by element on the estimation scale, as the `priors` table: `distribution`,
# `par1`, `par2`, `lambda`, `use`; `lambda_prior` is the weight of the component.
s300_prior <- function(x, distribution, par1, par2, lambda = 1, use = TRUE, lambda_prior = 1) {
  .opal_prior_term(list(x = x), s300_priors(x, distribution, par1, par2, lambda, use),
                   lambda_prior)
}
s300_priors <- function(x, distribution, par1, par2, lambda = 1, use = TRUE) {
  data.frame(parameter = rep("x", length(x)), position = seq_along(x),
             distribution = rep_len(distribution, length(x)), par1 = rep_len(par1, length(x)),
             par2 = rep_len(par2, length(x)), lambda = rep_len(lambda, length(x)),
             use = rep_len(use, length(x)))
}
s300_penalty <- function(penalty, lambda_penalty = 1) {
  s300_objective(list(penalty = penalty, lambda = list(penalty = lambda_penalty)))$terms[[
    "penalty"]]
}

# The objective ------------------------------------------------------------------------
# `m`: `index` (list of argument lists of s300_index()), `compositions` (list of records:
# `component`, `x`, `n`, `p`, `theta`, `distribution`, `lambda`), `z`, `b`, `sigma_r`,
# `init_dev`, `prior` (argument list of s300_prior(), without lambda_prior), `penalty`,
# and `lambda`, the weights of the four scalar components. Value: `objective` and
# `terms`, the seven weighted components by name.
# opal's objective, with the walk replaced by one that returns what `m` says.
s300_objective <- function(m) {
  lambda <- utils::modifyList(list(recruitment = 1, initial_recruitment = 1, prior = 1,
                                   penalty = 1), as.list(m$lambda))
  inputs <- list(index_records = data.frame(), composition_records = data.frame(),
                 index_obs = numeric(), comp_obs = numeric(),
                 deviation_terms = rbind(
                   s300_deviation_inputs("rdev_est", 0 * m$z)$deviation_terms,
                   s300_deviation_inputs("init_rdev_a", 0 * m$init_dev)$deviation_terms))
  walk <- list(penalty = sum(m$penalty), vulnerable = numeric())
  parameters <- list(rdev_est = m$z, init_rdev_a = m$init_dev, x = m$prior$x,
                     log_sigma_r = log(m$sigma_r %||% 1))
  if (length(m$index)) {
    t <- s300_index_tables(m$index)
    inputs[c("index_records", "versions", "version_values")] <-
      t[c("records", "versions", "version_values")]
    inputs$index_obs <- log(unlist(lapply(m$index, `[[`, "value")))
    walk$vulnerable <- t$vulnerable
    walk$vulnerable_unfished <- rep(1, length(t$vulnerable))
    parameters <- c(parameters, t$parameters)
  }
  if (length(m$compositions)) {
    e <- s300_engine(lapply(m$compositions, function(r) {
      c(r, list(y = r$p, obs = r$x, add_to_comp = 0, type = sub("_composition", "", r$component)))
    }))
    tables <- c("composition_records", "comp_obs", "schemes", "partition_sets")
    inputs[tables] <- e$inputs[tables]
    walk <- c(walk, e$walk)
    parameters <- c(parameters, e$parameters)
  }
  inputs$priors <- do.call(s300_priors, m$prior %||%
                             list(x = numeric(), distribution = "normal", par1 = 0, par2 = 1))
  inputs$options <- c(stats::setNames(lambda, paste0("lambda_", names(lambda))),
                      list(catchability_unit = "uncentred"))
  testthat::local_mocked_bindings(.opal_engine = function(...) walk, .package = "opal")
  list(objective = .opal_engine_objective(parameters, inputs),
       terms = unlist(.opal_engine_terms(parameters, inputs)))
}

# Simulation ---------------------------------------------------------------------------
# `R` draws, one per row, of a sample with binned prediction `y` (before the constant),
# effective sample size `n`, dispersion `theta` and constant `add_to_comp`, under the
# preset. Value: counts (proportions for the Dirichlet). The caller sets the seed.
# `lambda`: the weight of the sample's likelihood row; `name`: its fleet, for warnings.
s300_draw <- function(R, y, n, theta = NA, add_to_comp = 1e-8, distribution, legacy = FALSE,
                      lambda = 1, name = "") {
  s <- list(y = y, obs = y * 0 + n / length(y), n = n, theta = theta, add_to_comp = add_to_comp,
            distribution = distribution, legacy = legacy, lambda = lambda, fleet = name)
  # RTMB copies the whole simulated vector for each sample: not all R at once.
  m <- min(R, 200)
  x <- matrix(s300_engine_draw(s300_engine(rep(list(s), m)), ceiling(R / m)),
              ncol = length(y), byrow = TRUE)
  x[seq_len(R), , drop = FALSE]
}
# One simulation of a whole set of compositions at once, as `simulate()` on a model
# (#403). `samples`: one list per composition sample of the data, in order: `y` (binned
# prediction), `n`, `theta`, `distribution`, `add_to_comp`, `use` (FALSE: its fleet's
# likelihood row says so, so setup makes no record). The code must run one setup and one
# simulation for the set, not one per sample. Value: `records`, a data.frame with
# `sample` (position in `samples`), `obs_start` and `obs_end`, one row per record; and
# `comp_obs`, the simulated flat vector; with `times`, that many of them from one model, one
# after the other.
s300_simulate_set <- function(samples, legacy = FALSE, times = 1L) {
  used <- which(vapply(samples, function(s) s$use, TRUE))
  e <- s300_engine(lapply(samples[used], function(s) {
    c(s, list(obs = 0 * s$y + s$n / length(s$y), legacy = legacy))
  }))
  list(records = cbind(sample = used, e$inputs$composition_records[c("obs_start", "obs_end")]),
       comp_obs = s300_engine_draw(e, times))
}
# `R` draws of the `n_z` recruitment or initial-age deviations, one per row. A model holds `m`
# copies of them, drawn one copy after the other: a call of simulate() for each draw is slow.
s300_draw_deviations <- function(R, n_z, sigma_r, b = rep(1, n_z), lambda = 1) {
  m <- min(R, 5)
  inputs <- s300_deviation_inputs("rdev_y", rep(b, m))
  obj <- RTMB::MakeADFun(function(p) {
    rdev_y <- p$rdev_y
    term <- .opal_deviation_term(rdev_y, "rdev_y", exp(p$log_sigma_r), inputs, lambda)
    term + sum(rdev_y^2) * 1e-3 + p$log_sigma_r^2
  }, list(rdev_y = numeric(n_z * m), log_sigma_r = log(sigma_r)), random = "rdev_y",
  silent = TRUE)
  x <- vapply(seq_len(ceiling(R / m)), function(i) obj$simulate()$rdev_y, numeric(n_z * m))
  matrix(x, ncol = n_z, byrow = TRUE)[seq_len(R), , drop = FALSE]
}
# `R` draws of the log index values with log predictions `pred`, `m` copies to a model as above;
# the catchability is not centred, so a copy does not move the others' predictions.
s300_draw_index <- function(R, pred, sd_log, tau = 0, lambda = 1) {
  m <- min(R, 5)
  V <- rep(exp(pred), m)
  t <- s300_index_tables(list(list(V = V, sd_log = sd_log, tau = tau, lambda = lambda)))
  inputs <- s300_index_inputs(t)
  obj <- RTMB::MakeADFun(function(p) {
    index_obs <- 0 * V
    index_obs <- RTMB::OBS(index_obs)
    sum(.opal_index_terms(index_obs, V, t$parameters, inputs, rep(1, length(V)))) + p$a^2
  }, list(a = 0), silent = TRUE)
  x <- vapply(seq_len(ceiling(R / m)), function(i) obj$simulate()$index_obs, numeric(length(V)))
  matrix(x, ncol = length(pred), byrow = TRUE)[seq_len(R), , drop = FALSE]
}

# Residuals ----------------------------------------------------------------------------
# One-step-ahead residuals of one sample, cells in bin order: whole counts `x`
# (proportions for the Dirichlet). The caller sets the seed.
s300_residual <- function(x, n, p, theta = NA, distribution) {
  e <- s300_engine(list(list(y = p, obs = x, n = n, distribution = distribution)))$inputs
  data <- .opal_residual_data(e$composition_records, e$comp_obs)
  .opal_composition_residuals(data, list(p), list(theta))$residual
}

# The composition residuals of one call, as `opal_osa()` gives them (decisions of
# 2026-12-24). `samples`: one list per sample: `type` ("length" or "weight"), `fleet`,
# `year`, `x`, the observed counts (proportions times the total for the Dirichlet), `p`
# (with the constant), `theta`, `distribution`, `n_cap`, `var_adjust`, `lambda`. The
# sample's size is min(sum(x), n_cap) / var_adjust, times lambda for the multinomial; the
# code must work that out. `fleets`, `years`: what is chosen (NULL: all). Value: a
# data.frame, one row per sample and bin, with `sample` (position in `samples`), `bin`,
# `fish` (the whole number the residual is taken with; NA for the Dirichlet and for a
# sample without residuals), `residual`, `include` and `reason`. What the user is told
# comes as a message(), a warning as a warning(). The caller sets the seed.
s300_residual_table <- function(samples, fleets = NULL, years = NULL) {
  e <- s300_engine(lapply(samples, function(s) {
    lik <- list(distribution = s$distribution, n_cap = s$n_cap, var_adjust = s$var_adjust,
                add_to_comp = s$add_to_comp %||% 1e-8)
    s[c("n", "obs")] <- .opal_engine_observed(s$x, 1L, length(s$x), lik, "accumulate",
                                              isTRUE(s$legacy))[c("n", "obs")]
    c(s, list(y = s$p))
  }))$inputs
  data <- .opal_residual_data(e$composition_records, e$comp_obs, fleets, years)
  of <- function(name) lapply(samples[data$records$record], `[[`, name)
  out <- .opal_composition_residuals(data, of("p"), of("theta"))
  names(out)[names(out) == "record"] <- "sample"
  out[c("sample", "bin", "fish", "residual", "include", "reason")]
}

# The residuals of index values as `opal_osa()` gives them, with a choice of fleets and
# years. One row per value, in the order of the observations (by time, then index). The
# model is that of s300_index_residuals(). Value: `residual`, `include`, `reason`.
s300_index_osa <- function(logvalue, sd, mu, fleet, year, fleets = NULL, years = NULL,
                           re_sd = 1, lambda = 1) {
  t <- s300_index_tables(list(list(V = rep(exp(mu), length(logvalue)), sd_log = sd,
                                   lambda = lambda)))
  inputs <- c(s300_index_inputs(t), list(index_obs = logvalue, random = "u"))
  inputs$index_records$row <- seq_along(logvalue)
  # The random effect moves the log of the vulnerable quantity.
  testthat::local_mocked_bindings(
    .opal_engine = function(parameters, inputs) {
      list(vulnerable = t$vulnerable * exp(parameters$u),
           vulnerable_unfished = rep(1, length(t$vulnerable)))
    },
    .opal_engine_check = function(...) NULL,
    .opal_engine_youngest_spawning = function(...) NULL, .package = "opal")
  objective <- function(p, inputs) {
    index_obs <- inputs$index_obs
    index_obs <- RTMB::OBS(index_obs)
    walk <- .opal_engine(p, inputs)
    terms <- .opal_index_terms(index_obs, walk$vulnerable, p, inputs, walk$vulnerable_unfished)
    sum(terms) - RTMB::dnorm(p$u, 0, re_sd, log = TRUE)
  }
  .opal_index_residuals(inputs, c(t$parameters, list(u = 0)),
                        data.frame(fleet = fleet, year = year), fleets, years,
                        objective)[c("residual", "include", "reason")]
}

# Setup's message for Dirichlet compositions with empty bins. `samples`: one list per
# sample: `fleet`, `count` on bins `edges`, `distribution`, `min_size`, `max_size`,
# `tails`, `add_to_comp`. Value: nothing; the message comes as a message().
s300_dirichlet_setup <- function(samples) {
  records <- lapply(seq_along(samples), function(i) {
    s <- samples[[i]]
    c(s300_sample(s$count, s$edges, distribution = s$distribution,
                  add_to_comp = s$add_to_comp %||% 1e-8, min_size = s$min_size,
                  max_size = s$max_size, tails = s$tails), list(sample = i))
  })
  .opal_engine_message_empty(records, data.frame(
    type = "length", fleet = vapply(samples, `[[`, "", "fleet")), data.frame(
      lambda = rep(1, length(samples)),
      add_to_comp = vapply(samples, function(s) s$add_to_comp %||% 1e-8, 1)))
}

# One-step-ahead residuals of index values whose log prediction is `mu` + u, with one
# random effect u ~ N(0, re_sd) and observation SD `sd`: the index density inside an
# RTMB model, as the engine runs it.
# `lambda`: the weight of the index; NA values at lambda 0.
s300_index_residuals <- function(logvalue, sd, mu = 0, re_sd = 1, lambda = 1) {
  s300_index_osa(logvalue, sd, mu, "index", seq_along(logvalue), re_sd = re_sd,
                 lambda = lambda)$residual
}

# Parts that a user does not call --------------------------------------------------------
# Log probability of `count` of the `left` fish for one bin of a Dirichlet-multinomial:
# `p` of this bin, `rest` of those after it.
s300_dm_bin <- function(count, left, p, rest, theta) {
  .opal_dirichlet_multinomial_bin(count, left, p, rest, theta)
}
# Simulated `comp_obs` written as data for a refit; `samples` as for s300_engine().
s300_written <- function(samples, comp_obs) {
  .opal_simulated_counts(s300_engine(samples)$inputs$composition_records, comp_obs)
}
# `R` draws of deviations built at `start`, of which the map fixes those in `fixed`; the
# configuration has `conf`. One row per draw.
s300_draw_fixed <- function(R, start, conf, fixed, sigma_r) {
  map <- factor(replace(seq_along(start), fixed, NA))
  inputs <- c(s300_deviation_inputs("rdev_y", rep(1, length(start)), fixed),
              list(map = list(rdev_y = map), parameters = list(rdev_y = conf)))
  obj <- RTMB::MakeADFun(function(p) {
    rdev_y <- p$rdev_y
    term <- .opal_deviation_term(rdev_y, "rdev_y", sigma_r, inputs, 1)
    term + sum(rdev_y^2) * 1e-3
  }, list(rdev_y = start), map = list(rdev_y = map), random = "rdev_y", silent = TRUE)
  t(vapply(seq_len(R), function(i) obj$simulate()$rdev_y, numeric(length(start))))
}
# Log predictions and SDs of several indices (argument lists of s300_index()).
s300_indices <- function(index, centred = FALSE) {
  t <- s300_index_tables(index, centred)
  .opal_index_expected(t$vulnerable, t$parameters, s300_index_inputs(t),
                       rep(1, length(t$vulnerable)))
}
# opal's index residuals of a model without random effects, its walk replaced by `V`.
s300_index_exact_residuals <- function(value, V, sd_log, q = 1, tau = 0, lambda = 1) {
  t <- s300_index_tables(list(list(V = V, sd_log = sd_log, q = q, tau = tau,
                                   lambda = lambda)))
  inputs <- c(s300_index_inputs(t), list(index_obs = log(value)))
  inputs$index_records$row <- seq_along(value)
  testthat::local_mocked_bindings(.opal_engine = function(...) {
    list(vulnerable = V, vulnerable_unfished = rep(1, length(V)))
  },
                                  .package = "opal")
  .opal_index_residuals(inputs, t$parameters,
                        data.frame(fleet = "cpue", year = 2000 + seq_along(value)))$residual
}
# The penalty term of a walk whose penalty is `total`, of which `initial` is that of the
# initial state.
s300_walk_penalty <- function(total, initial, lambda = 1) {
  inputs <- list(options = list(lambda_penalty = lambda), index_records = data.frame(),
                 composition_records = data.frame())
  .opal_sum_terms(list(penalty = total, initial_penalty = initial), numeric(), numeric(),
                  list(), inputs, list())$penalty
}
# `n` draws of simulate() of two random deviations, SD 0.6, that also have a prior with SD 1.
s300_draw_with_prior <- function(distribution = "normal", n = 1L) {
  inputs <- s300_deviation_inputs("rdev_y", c(1, 1))
  inputs$priors <- s300_priors(c(0, 0), distribution, 0, 1)
  inputs$priors$parameter <- "rdev_y"
  inputs$options$lambda_prior <- 1
  obj <- RTMB::MakeADFun(function(p) {
    rdev_y <- p$rdev_y
    term <- .opal_deviation_term(rdev_y, "rdev_y", 0.6, inputs, 1)
    # the parameter list, as the engine does
    term + .opal_prior_term(p, inputs$priors, 1) + p$a^2
  }, list(rdev_y = c(0, 0), a = 0), random = "rdev_y", silent = TRUE)
  vapply(seq_len(n), function(i) obj$simulate()$rdev_y, numeric(2))
}
# Composition residuals as the engine takes them from parameters, its walk replaced:
# `samples` as for s300_engine(), `obs` whole counts, `theta` in the parameter list that
# the sample's type reads. `other`: theta in the list of the other type.
s300_engine_thetas <- function(samples, other) {
  e <- s300_engine(samples)
  theta <- vapply(samples, function(s) s$theta %||% NA_real_, 1)
  weight <- vapply(samples, function(s) identical(s$type, "weight"), TRUE)
  e$parameters <- list(log_lf_tau = log(ifelse(weight, other, theta)),
                       log_wf_tau = log(ifelse(weight, theta, other)))
  e
}
s300_engine_residuals <- function(samples, other = 1) {
  e <- s300_engine_thetas(samples, other)
  testthat::local_mocked_bindings(.opal_engine = function(...) e$walk, .package = "opal")
  .opal_engine_composition_residuals(e$inputs, NULL, e$parameters)
}
# The weighted term of each sample, the same way.
s300_engine_terms <- function(samples, other = 1) {
  e <- s300_engine_thetas(samples, other)
  .opal_composition_terms(e$inputs$comp_obs, e$walk, e$parameters, e$inputs)
}

# Catchability versions that rows of several indices share. `rows`: data.frame with
# `index`, `version`, `V`, `creep`, `creep_step`, `omega` (creep and omega are the same on
# every row of an index); `q`, by version, named.
s300_shared_q <- function(rows, q, centred = TRUE) {
  index <- unique(rows$index)
  versions <- names(q)
  first <- match(index, rows$index)
  i <- match(rows$index, index)
  records <- data.frame(index = rows$index, lambda = 1, sd_log = 0.1,
                        creep_step = rows$creep_step, creep = i, hyperstability = i,
                        extra_sd = NA_integer_, catchability = match(rows$version, versions))
  inputs <- list(index_records = records,
                 versions = data.frame(quantity = "catchability", form = "estimated",
                                       name = versions),
                 version_values = data.frame(version = seq_along(versions),
                                             parameter = "log_cpue_q",
                                             position = seq_along(versions), index = 1L),
                 options = list(catchability_unit = if (centred) "centred" else "uncentred"))
  parameters <- list(cpue_creep = rows$creep[first], log_cpue_omega = log(rows$omega[first]),
                     log_cpue_q = log(unname(q)))
  .opal_index_expected(rows$V, parameters, inputs, rep(1, nrow(rows)))$mean
}
# The expected numbers in the bins of one sample, as numbers and on a tape on which the key
# (growth) is a variable: a list with both. `numbers` at age; `key` [length, age]; `rebin`.
s300_binned <- function(numbers, key, rebin) {
  wanted <- data.frame(accumulator = 1L, partition_set = 1L, biology = 1L, scheme = 1L)
  of <- function(k) {
    .opal_composition_binned(wanted, list(matrix(numbers, ncol = 1)), list(engine_key(k)),
                             list(list(rebin = rebin)), list(NULL), list(1L))[[1L]]
  }
  tape <- RTMB::MakeTape(function(v) of(RTMB::matrix(v, nrow(key))), as.vector(key))
  list(fixed = as.numeric(of(key)), taped = as.numeric(tape(as.vector(key))))
}
# Composition residuals of a configuration at its start values, without random effects.
s300_config_residuals <- function(cfg) {
  e <- s300_inputs(cfg)
  e$random <- character()
  s300_quiet(.opal_engine_composition_residuals(e, NULL, e$parameters))
}

# The priors left when the elements 1 and 2 of 'x' share one estimated value: `priors` as
# s300_priors() gives them.
s300_counted_once <- function(priors) {
  shared <- data.frame(name = "x", position = 1:2, share = "s", parameter = "x",
                       version = c("first", "second"), target = NA_character_,
                       group = .opal_default_group, index = 1L)
  .opal_priors_counted_once(priors, shared)
}

# Residuals of a small model with one random effect u ~ N(0, sd_u^2) that all samples
# share: the binned prediction of a sample is exp(base + load * u), so p is that over its
# sum (no constant). `samples`: `x` (whole counts; proportions for the Dirichlet), `n` (the
# size, for the Dirichlet; else sum(x)), `base`, `load`, `theta`, `distribution`. `nan`:
# NULL, or list(sample, bin, value): the model's objective is NaN when that cell is in it
# and has that value, as happens to an evaluation that fails. The caller sets the seed.
# Value: one row per sample and bin, with `sample`, `bin`, `residual`, `include`, `reason`.
# `fleets`: those whose residuals are asked for (the `fleet` of a sample), NULL for all.
s300_re_residuals <- function(samples, sd_u = 0.4, nan = NULL, fleets = NULL, at = 0) {
  e <- s300_engine(lapply(samples, function(s) {
    n <- if (s$distribution == "dirichlet") s$n else sum(s$x)
    list(y = exp(s$base), obs = s$x, n = n, theta = s$theta %||% NA,
         distribution = s$distribution, add_to_comp = 0, fleet = s$fleet %||% "")
  }))
  inputs <- e$inputs
  inputs$random <- "u"
  biology <- e$walk$biology
  engine <- function(parameters, inputs) {
    list(compositions = lapply(samples, function(s) {
      y <- exp(s$base + s$load * parameters$u)
      dim(y) <- c(length(y), 1L)
      y
    }), biology = biology)
  }
  objective <- function(parameters, inputs) {
    walk <- engine(parameters, inputs)
    comp_obs <- inputs$comp_obs
    comp_obs <- RTMB::OBS(comp_obs)
    nll <- -RTMB::dnorm(parameters$u, 0, sd_u, log = TRUE) +
      sum(.opal_composition_terms(comp_obs, walk, parameters, inputs))
    if (!is.null(nan) && inherits(comp_obs, "osa")) {
      r <- inputs$composition_records
      cell <- r$obs_start[r$record == nan$sample] + nan$bin - 1L
      # 1 at that value and all but 0 elsewhere; `keep` is 0 while the cell is left out.
      value <- nan$value
      if (samples[[nan$sample]]$distribution == "dirichlet") {
        # The code varies the logit of the bin's share of what the bins before it leave.
        value <- log(value) - log(sum(samples[[nan$sample]]$x[-seq_len(nan$bin)]))
      }
      at <- 1 / (1 + 1e12 * (comp_obs@x[cell] - value)^2)
      v <- 1 - 2 * comp_obs@keep[cell, 1L] * at
      nll <- nll + (sqrt(v) - sqrt(abs(v)))          # 0, or NaN
    }
    nll
  }
  # `at`: the random effect in the `parameters` that the caller passes.
  parameters <- c(list(u = at), e$parameters)
  # The model has no biology, which the builder checks.
  testthat::local_mocked_bindings(.opal_engine = engine,
                                  .opal_engine_check = function(...) NULL,
                                  .opal_engine_youngest_spawning = function(...) NULL,
                                  .package = "opal")
  r <- s300_quiet(.opal_engine_composition_residuals(inputs, objective, parameters, fleets))
  names(r)[names(r) == "record"] <- "sample"
  r[c("sample", "bin", "residual", "include", "reason")]
}

# Composition residuals with random effects through the whole engine: a stock with little
# spread in length at age, so that the share of the smallest bins depends strongly on the
# first recruitment deviation z (the only one free, density N(0, sigma^2)). One Dirichlet
# sample for each of `keep` ("fleet year", in the order of the records), of size `n` with
# `theta` by fleet, observed to be the prediction at z = `z_obs`. The predictions p(z) are
# opal's; the likelihood, the posterior of z and the residuals are worked out here.
# `past_concentration(j, k)`: at the mode of z given the records before j and the bins of j
# before k. `smoothed()`: the mode given everything. `exact(j, k)`: the residual, z
# integrated out. `residuals(at, fleets)`: opal's table, `at` the z of its `parameters`.
s300_stock_comps <- function(keep, theta, z_obs, n, sigma,
                             grid = seq(-12, 9, by = 0.05)) {
  data <- engine_data(fleets = c("a", "b"))
  comps <- data$compositions
  data$compositions <- comps[paste(comps$fleet, comps$year) %in% keep, ]
  cfg <- engine_config(engine_biology(growth_cv = c(0.04, 0.04)), data)
  lik <- cfg$likelihood$component == "length_composition"
  cfg$likelihood$distribution[lik] <- "dirichlet"
  cfg$likelihood$add_to_comp[lik] <- 0
  e <- s300_inputs(cfg)
  r <- e$composition_records
  stopifnot(identical(paste(r$fleet, r$year), keep))
  parameters <- e$parameters
  parameters$log_lf_tau <- log(unname(theta[c("a", "b")]))
  e$map$rdev_est <- factor(replace(rep(NA_integer_, length(parameters$rdev_est)), 1, 1L))
  e$random <- "rdev_est"
  p_of <- function(z) {
    at <- parameters
    at$rdev_est[1L] <- z
    lapply(.opal_composition_expected(r, .opal_engine(at, e), e), `[[`, "p")
  }
  obs <- lapply(seq_along(keep), function(j) p_of(z_obs[j])[[j]])
  r$n <- n
  r[c("cells", "log_norm")] <- .opal_composition_constants(obs, n, rep(TRUE, length(n)))
  e$composition_records <- r
  e$comp_obs <- unlist(obs)
  p_grid <- lapply(grid, p_of)
  concentration <- n * unname(theta[r$fleet])
  # The log density of the bins `bins` of record j at every grid point: each bin's share of
  # what the bins before it leave is a beta.
  dens <- function(j, bins) {
    x <- obs[[j]]
    vapply(p_grid, function(p) {
      p <- p[[j]]
      sum(vapply(bins, function(k) {
        stats::dbeta(x[k] / sum(x[k:length(x)]), concentration[j] * p[k],
                     concentration[j] * sum(p[-seq_len(k)]), log = TRUE)
      }, 1))
    }, 1)
  }
  whole <- lapply(seq_along(obs), function(j) dens(j, seq_len(length(obs[[j]]) - 1L)))
  prior <- stats::dnorm(grid, 0, sigma, log = TRUE)
  past <- function(j, k) {
    lw <- Reduce(`+`, whole[seq_len(j - 1L)], prior)
    if (k > 1L) lw <- lw + dens(j, seq_len(k - 1L))
    w <- exp(lw - max(lw))
    w / sum(w)
  }
  list(
    past_concentration = function(j, k) {
      concentration[j] * p_of(grid[which.max(past(j, k))])[[j]][k]
    },
    smoothed = function() grid[which.max(Reduce(`+`, whole, prior))],
    exact = function(j, k) {
      w <- past(j, k)
      x <- obs[[j]]
      share <- x[k] / sum(x[k:length(x)])
      tail <- function(lower) {
        sum(w * vapply(p_grid, function(p) {
          stats::pbeta(share, concentration[j] * p[[j]][k],
                       concentration[j] * sum(p[[j]][-seq_len(k)]), lower.tail = lower)
        }, 1))
      }
      low <- tail(TRUE)
      up <- tail(FALSE)
      if (low < up) stats::qnorm(low) else -stats::qnorm(up)
    },
    residuals = function(at = 0, fleets = NULL) {
      objective <- function(p, inputs) {
        comp_obs <- inputs$comp_obs
        comp_obs <- RTMB::OBS(comp_obs)
        walk <- .opal_engine(p, inputs)
        sum(.opal_composition_terms(comp_obs, walk, p, inputs)) + walk$penalty -
          RTMB::dnorm(p$rdev_est[1L], 0, sigma, log = TRUE)
      }
      start <- parameters
      start$rdev_est[1L] <- at
      s300_quiet(.opal_engine_composition_residuals(e, objective, start, fleets))
    })
}

# Index residuals where the mean bends ---------------------------------------------------
# One random effect u ~ N(0, 1) behind index values of observation SD `sd`, the log
# prediction of each log(vulnerable(u)). `vulnerable(u)`: one value per observation.
s300_index_bent <- function(logvalue, sd, vulnerable) {
  n <- length(logvalue)
  t <- s300_index_tables(list(list(V = rep(1, n), sd_log = sd)))
  inputs <- c(s300_index_inputs(t), list(index_obs = logvalue, random = "u"))
  inputs$index_records$row <- seq_len(n)
  testthat::local_mocked_bindings(
    .opal_engine = function(parameters, inputs) {
      list(vulnerable = vulnerable(parameters$u), vulnerable_unfished = rep(1, n))
    },
    .opal_engine_check = function(...) NULL,
    .opal_engine_youngest_spawning = function(...) NULL, .package = "opal")
  objective <- function(p, inputs) {
    index_obs <- inputs$index_obs
    index_obs <- RTMB::OBS(index_obs)
    walk <- .opal_engine(p, inputs)
    terms <- .opal_index_terms(index_obs, walk$vulnerable, p, inputs, walk$vulnerable_unfished)
    sum(terms) - RTMB::dnorm(p$u, 0, 1, log = TRUE)
  }
  .opal_index_residuals(inputs, c(t$parameters, list(u = 0)),
                        data.frame(fleet = rep("index", n), year = seq_len(n)),
                        objective = objective)$residual
}
# The same through the whole engine: a stock in which the fish that recruit in the second
# year are most of what the index of that year sees (weight at age 32 for the youngest, 1
# for the older), with sigma_R 1.4 and only their deviation free. `log_mean(z)`: the log
# prediction of the index at that deviation, from the engine's walk. `residual(y)`: the
# residual of one log index value `y`.
s300_index_stock <- function(sd) {
  bio <- engine_biology(weight = data.frame(age = 1:6, value = c(32, 1, 1, 1, 1, 1)))
  data <- engine_data(compositions = FALSE)
  data$indices <- data$indices[data$indices$year == 2002, ]
  data$indices$sd_log <- sd
  data$indices$units <- "t"                                   # in weight, not numbers
  data$catch$value <- 1
  cfg <- engine_config(bio, data)
  cfg <- s300_quiet(form(cfg, "selectivity_age", form = "logistic"))
  cfg <- engine_no_grid(cfg)
  p <- cfg$parameters
  p$init[p$quantity == "selectivity_age" & p$index == 1] <- -5   # every age is seen
  p$init[p$parameter == "sigma_r"] <- 1.4
  cfg$parameters <- p
  inputs <- s300_inputs(cfg)
  # One index value, centred, would be predicted by q alone.
  inputs$options$catchability_unit <- "uncentred"
  parameters <- inputs$parameters
  inputs$map$rdev_est <- factor(replace(rep(NA_integer_, length(parameters$rdev_est)), 1, 1L))
  inputs$random <- "rdev_est"
  list(
    log_mean = function(z) {
      vapply(z, function(v) {
        at <- parameters
        at$rdev_est[1L] <- v
        walk <- .opal_engine(at, inputs)
        stopifnot(walk$penalty == 0)
        drop(.opal_index_expected(walk$vulnerable, at, inputs, walk$vulnerable_unfished)$mean)
      }, 1)
    },
    residual = function(y) {
      inputs$index_obs <- y
      .opal_index_residuals(inputs, parameters, data$indices)$residual
    })
}

# Configurations (these call opal) -----------------------------------------------------
s300_quiet <- function(x) suppressMessages(suppressWarnings(x))

# The engine's `priors` table of a configuration and its engine parameters (opal's code).
# The breaks of R57 undo what it did.
s300_inputs <- function(cfg) {
  broken <- function(name) s300_broken(name) && .opal_setting(cfg, "preset") != "legacy"
  if (s300_broken("r57_legacy_once")) {
    cfg$settings$value[cfg$settings$setting == "preset"] <- list("default")
  }
  if (broken("r57_no_check")) {
    k <- !is.na(cfg$parameters$share)
    cfg$parameters$prior_par1[k] <- cfg$parameters$prior_par1[k][1]
  }
  if (broken("r57_default_per_element")) {
    cfg$settings$value[cfg$settings$setting == "preset"] <- list("legacy")
  }
  e <- s300_quiet(.opal_engine_inputs(cfg))
  # Errors put into what opal's setup gives, for the settings not at their defaults.
  dt <- .opal_setting(cfg, "dt")
  if (s300_broken("prior_dt_ignored")) {
    k <- e$priors$parameter %in% c("log_init_F_f", "log_k")
    e$priors$par1[k] <- e$priors$par1[k] - log(dt)
  }
  if (s300_broken("prior_mapped_only_ignored")) e$priors$use[] <- TRUE
  if (s300_broken("prior_theta_default")) {
    k <- e$priors$parameter == "log_lf_tau"
    e$priors$par1[k] <- 0
    e$priors$par2[k] <- 2
  }
  if (s300_broken("prior_length_in_cm")) {
    k <- e$priors$parameter %in% c("log_L1", "log_L2")
    e$priors$par1[k] <- e$priors$par1[k] - log(10)
  }
  if (s300_broken("theta_bounds_default")) {
    k <- e$bounds$parameter == "log_lf_tau"
    e$bounds$lower[k] <- log(exp(-9))
    e$bounds$upper[k] <- 9
  }
  e
}
# Minus the log prior of a configuration, every parameter moved by `shift` from its start.
s300_prior_of <- function(cfg, shift = 0) {
  e <- s300_inputs(cfg)
  p <- e$priors
  x <- vapply(seq_len(nrow(p)), function(i) e$parameters[[p$parameter[i]]][p$position[i]], 1)
  s300_prior(x + shift, p$distribution, p$par1, p$par2, p$lambda, p$use,
             e$options$lambda_prior)
}
# The number of prior terms of one engine parameter.
s300_prior_count <- function(cfg, parameter) {
  p <- s300_inputs(cfg)$priors
  sum(p$parameter == parameter & p$use & p$lambda > 0)
}
# Setup of a configuration, as a user runs it.
s300_setup <- function(cfg) {
  if (s300_broken("r57_no_check") || s300_broken("r57_default_per_element")) {
    return(s300_inputs(cfg))
  }
  out <- s300_quiet(opal_setup(cfg))
  # opal_setup() for 0.2.0's engine makes these tables too, but holds back the error of R57.
  s300_quiet(.opal_engine_inputs(cfg))
  out
}
# The records of the observations and the weights of the scalar components that setup
# makes (opal's code, #298).
s300_records <- function(cfg) {
  e <- s300_quiet(.opal_engine_inputs(cfg))
  names <- c("recruitment", "initial_recruitment", "prior", "penalty")
  comps <- e$composition_records
  if (s300_broken("records_theta_by_appearance")) {
    fleets <- unique(cfg$data$compositions$fleet)
    comps$dispersion <- match(comps$fleet, fleets)
  }
  obs <- e$comp_obs
  if (s300_broken("records_in_row_order")) obs <- cfg$data$compositions$count
  index_obs <- e$index_obs
  if (s300_broken("index_in_row_order")) index_obs <- log(cfg$data$indices$value)
  list(compositions = comps, index = e$index_records, comp_obs = obs, index_obs = index_obs,
       parameters = e$parameters,
       weights = setNames(e$options[paste0("lambda_", names)], names))
}

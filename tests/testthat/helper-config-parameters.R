# 0.2.0 parameter lists as rows of the parameters and likelihood tables (#240).
#
# Test helpers only: they write the rows CONFIG-SPEC sections 8.2 and 8.3 give
# for each 0.2.0 field, so the tests can check that the tables hold every
# value of the bundled models (opal_from_legacy() and the adapter are #242).

legacy_models <- function() {
  quick <- opaka_quickstart_inputs()
  wcpo <- get_data("wcpo_bet", include_parameters = TRUE)
  list(
    opal_baseline = list(data = opal_baseline_data, parameters = opal_baseline_parameters,
                         map = opal_baseline_map, dt = 0.25),
    opakapaka = list(data = quick$data, parameters = quick$parameters, map = quick$map, dt = 1),
    wcpo_bet = list(data = wcpo$data, parameters = wcpo$parameters,
                    map = get_map(wcpo$parameters), dt = 0.25),
    io_yft = list(data = io_yft_data, parameters = io_yft_parameters, map = io_yft_map,
                  dt = 0.25))
}

# Fleet names zero-padded to the widest number; index names (CONFIG-SPEC 8.2).
legacy_fleet_names <- function(n) sprintf("fleet_%0*d", nchar(n), seq_len(n))
legacy_index_count <- function(data, parameters) {
  max(c(data$n_index, length(parameters$log_cpue_q), 1L))
}
legacy_index_names <- function(n) paste0("index_", seq_len(n))

# Parameter-list name -> registry row.
legacy_spec <- function(name) {
  i <- which(.opal_parameter_spec$engine == name)
  stopifnot(length(i) == 1L)
  .opal_parameter_spec_row(.opal_parameter_spec$parameter[i])
}

# Where each element of a 0.2.0 field goes: quantity, version, target, index
# (CONFIG-SPEC section 8.3), and the values in element order.
legacy_layout <- function(name, value, data, parameters) {
  spec <- legacy_spec(name)
  n_fishery <- data$n_fishery
  fleets <- legacy_fleet_names(n_fishery)
  n <- length(value)
  out <- list(quantity = rep(spec$quantity[1], n), version = rep(NA_character_, n),
              target = rep(NA_character_, n), index = rep(1L, n), value = as.vector(value))
  p <- spec$parameter
  if (p %in% c("B0", "steepness", "sigma_r")) {
    out$version <- rep("stock", n)
  } else if (spec$quantity[1] %in% c("catchability", "index_observation")) {
    # q per index (version = index); observation terms per index (target).
    k <- legacy_index_count(data, parameters)
    q <- spec$quantity[1] == "catchability"
    out <- list(quantity = rep(spec$quantity[1], k),
                version = if (q) legacy_index_names(k) else rep(NA_character_, k),
                target = if (q) rep(NA_character_, k) else legacy_index_names(k),
                index = rep(1L, k), value = rep(as.vector(value), length.out = k))
  } else if (p %in% c("length_comp_theta", "weight_comp_theta", "initial_f")) {
    out$target <- fleets[seq_len(n)]
  } else if (p %in% c("recruitment_deviation", "initial_deviation",
                      "recruitment_bias_adjustment", "initial_bias_adjustment")) {
    out$index <- seq_len(n)
  } else if (p == "selectivity") {
    basis <- data$sel_basis_f %||% rep(1L, n_fishery)
    f <- as.vector(row(value))
    out$quantity <- ifelse(basis[f] == 2, "selectivity_age", "selectivity_length")
    out$version <- fleets[f]
    out$index <- as.vector(col(value))
  } else if (p == "growth_k_multiplier") {
    out$version <- rep("base", n)
    out$index <- as.integer(data$k_mult_ages - (data$min_age %||% 1L) + 1L)
  } else {
    # Growth, its variability and the biology vectors: version "base",
    # element = age class (or length bin) for vectors.
    out$version <- rep("base", n)
    out$index <- seq_len(n)
  }
  out
}

# Data fields that are fixed inputs (CONFIG-SPEC 8.3, biology and growth).
legacy_data_fields <- c("M", "maturity", "fecundity", "sex_ratio", "weight",
                        "spawning_potential", "lw_a", "lw_b", "A1", "A2", "bias_adj_y",
                        "init_bias_adj_a")

# Every parameter-list element and every fixed data field of a 0.2.0 model
# as parameters rows: values converted to table units, map to
# estimate/share, priors to the prior columns (NULL priors fail the test).
legacy_parameter_rows <- function(model) {
  parameters <- model$parameters
  data <- model$data
  dt <- model$dt
  rows <- list()
  priors <- data$priors
  prior_of <- function(name) {
    for (pr in priors) if (identical(names(parameters)[pr$index], name)) return(pr)
    NULL
  }
  add <- function(name, value, estimate, share, prior) {
    spec <- legacy_spec(name)
    lay <- legacy_layout(name, value, data, parameters)
    n <- length(lay$value)
    r <- .opal_parameter_rows(lay$quantity, spec$parameter,
                              .opal_parameter_from_engine(lay$value, spec$parameter, dt), dt,
                              version = lay$version, target = lay$target, index = lay$index,
                              estimate = rep_len(estimate, n), origin = "preset")
    r$quantity <- lay$quantity
    r$share <- rep_len(share, n)
    if (!is.null(prior)) {
      conv <- .opal_prior_from_engine(prior$type, rep_len(prior$par1, n),
                                      rep_len(prior$par2, n), spec$parameter, dt)
      if (is.null(conv)) stop("prior on ", name, " is not representable")
      r$prior <- rep(conv$prior, n)
      r$prior_par1 <- conv$par1
      r$prior_par2 <- conv$par2
      if (!is.null(prior$lambda)) r$prior_lambda <- rep_len(as.numeric(prior$lambda), n)
    }
    rows[[length(rows) + 1L]] <<- r
  }
  for (name in names(parameters)) {
    m <- model$map[[name]]
    value <- parameters[[name]]
    k <- if (legacy_spec(name)$quantity[1] %in% c("catchability", "index_observation")) {
      legacy_index_count(data, parameters)
    } else length(value)
    if (is.null(m)) {
      estimate <- TRUE
      share <- NA_character_
    } else {
      level <- rep_len(as.character(m), k)
      estimate <- !is.na(level)
      share <- level
    }
    add(name, value, estimate, share, prior_of(name))
  }
  for (name in intersect(legacy_data_fields, names(data))) {
    add(name, data[[name]], FALSE, NA_character_, NULL)
  }
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

# The engine values of one 0.2.0 field rebuilt from parameters rows, in the
# source's element order (the inverse of legacy_layout(); what #242's
# adapter will do).
legacy_engine_value <- function(rows, name, model) {
  spec <- legacy_spec(name)
  data <- model$data
  r <- rows[rows$parameter == spec$parameter, , drop = FALSE]
  value <- .opal_parameter_to_engine(r$init, spec$parameter, model$dt)
  source <- if (name %in% names(model$parameters)) model$parameters[[name]] else data[[name]]
  if (spec$parameter == "selectivity") {
    fleets <- legacy_fleet_names(data$n_fishery)
    out <- matrix(NA_real_, nrow(source), ncol(source))
    out[cbind(match(r$version, fleets), r$index)] <- value
    return(out)
  }
  key <- if (spec$quantity[1] == "catchability") {
    match(r$version, legacy_index_names(nrow(r)))
  } else if (spec$quantity[1] == "index_observation") {
    match(r$target, legacy_index_names(nrow(r)))
  } else if (all(!is.na(r$target))) {
    match(r$target, legacy_fleet_names(data$n_fishery))
  } else if (spec$parameter == "growth_k_multiplier") {
    match(r$index, as.integer(data$k_mult_ages - (data$min_age %||% 1L) + 1L))
  } else r$index
  out <- value[order(key)]
  if (spec$quantity[1] %in% c("catchability", "index_observation") && length(source) == 1L) {
    out <- out[1]
  }
  out
}

# The likelihood rows of a 0.2.0 data list (CONFIG-SPEC sections 7.1, 8.2
# and 8.3): one per index, per fleet with length (weight) compositions, and
# the four scalar terms.
legacy_likelihood_rows <- function(model) {
  data <- model$data
  parameters <- model$parameters
  lambdas <- get_lambdas(data)
  fleets <- legacy_fleet_names(data$n_fishery)
  dist <- c("multinomial", "dirichlet", "dirichlet_multinomial")
  k <- legacy_index_count(data, parameters)
  rows <- list(.opal_likelihood_rows("index", legacy_index_names(k),
                                     use = isTRUE(data$cpue_switch > 0),
                                     lambda = lambdas$cpue[seq_len(k)]))
  removal <- data$removal_switch_f %||% rep(0L, data$n_fishery)
  for (type in c("lf", "wf")) {
    switch_value <- data[[paste0(type, "_switch")]] %||% 0L
    used <- sort(unique(data[[paste0(type, "_fishery")]]))
    if (!length(used) || switch_value == 0) next
    component <- if (type == "lf") "length_composition" else "weight_composition"
    r <- .opal_likelihood_rows(component, fleets[used], use = removal[used] == 0,
                               lambda = lambdas[[type]][used])
    r$distribution <- dist[switch_value]
    var_adjust <- data[[paste0(type, "_var_adjust")]]
    if (!is.null(var_adjust)) r$var_adjust <- rep_len(as.numeric(var_adjust), data$n_fishery)[used]
    if (type == "lf" && !is.null(data$lf_addtocomp)) r$add_to_comp <- data$lf_addtocomp
    if (type == "lf" && !is.null(data$lf_tails)) r$tails <- data$lf_tails
    # Bin numbers to sizes: the lower edge of the model bin (CONFIG-SPEC 5.10).
    lower <- if (type == "lf") data$len_lower else data$wt_lower
    for (end in c("min", "max")) {
      bins <- data[[paste0(type, "_", end, "bin")]]
      if (!is.null(bins)) {
        r[[paste0(end, "_size")]] <- lower[rep_len(as.integer(bins), data$n_fishery)[used]]
      }
    }
    rows[[length(rows) + 1L]] <- r
  }
  for (component in c("recruitment", "initial_recruitment", "prior", "penalty")) {
    name <- c(recruitment = "rec", initial_recruitment = "init_rec", prior = "prior",
              penalty = "penalty")[[component]]
    rows[[length(rows) + 1L]] <- .opal_likelihood_rows(component, lambda = lambdas[[name]])
  }
  out <- do.call(rbind, rows)
  out$origin <- rep("preset", nrow(out))
  row.names(out) <- NULL
  out
}

config_table_key <- function(x, table) {
  key <- switch(table,
                parameters = c("quantity", "parameter", "version", "target", "group", "index"),
                likelihood = c("component", "target", "group"),
                phases = c("phase", "quantity", "parameter", "version", "target", "group",
                           "index"))
  do.call(paste, c(unname(as.list(x[key])), sep = "\r"))
}

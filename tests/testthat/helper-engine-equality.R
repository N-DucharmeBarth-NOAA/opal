# The new engine against opal 0.2.0 (#299): test-engine-equality.R.

# opal_model() of 0.2.0 with every quantity that it and its functions report, kept on the
# tape if there is one. A copy in an environment of its own: the package's stays as it is.
# `replace` are functions put in the place of the package's.
old_engine <- function(parameters, data, replace = list()) {
  reported <- new.env()
  env <- new.env(parent = asNamespace("opal"))
  env$REPORT <- function(x) assign(deparse(substitute(x)), x, envir = reported)
  env$ADREPORT <- function(x) NULL
  for (name in c("do_dynamics", "get_cpue_like", "get_length_like", "get_weight_like")) {
    f <- get(name, envir = asNamespace("opal"))
    environment(f) <- env
    env[[name]] <- f
  }
  for (name in names(replace)) env[[name]] <- replace[[name]]
  f <- opal_model
  environment(f) <- env
  nll <- suppressWarnings(f(parameters, data))
  c(list(objective = nll), as.list(reported))
}

# A configuration ready for both engines: the tables `e`, the 0.2.0 `data`, `parameters` and
# `map`, and by 0.2.0 parameter the `positions` of its elements in the new vectors.
walk_both <- function(cfg) {
  ctx <- NULL
  old <- engine_quiet(.opal_setup_inputs(cfg, on_context = function(x) ctx <<- x))
  old$data <- .opal_fill_length_grid(old$data)
  e <- engine_quiet(.opal_engine_inputs(cfg))
  names <- names(old$parameters)
  names <- names[engine_vector(names) %in% names(e$parameters)]
  positions <- lapply(stats::setNames(nm = names), engine_positions, e, cfg, old, ctx)
  step_of <- function(kind) {
    k <- e$events$kind == kind
    e$events$step[k][order(e$events$ref[k])]
  }
  removal_step <- e$events$step[match(e$removals$event, e$events$event)]
  list(e = e, data = old$data, parameters = old$parameters, map = old$map,
       positions = positions, fleets = ctx$fleets, index_step = step_of("index"),
       index_fleet = match(cfg$data$indices$fleet[e$index_records$row], ctx$fleets),
       removal_step = removal_step, removal_fleet = match(e$removals$fleet, ctx$fleets),
       accumulator_step = e$events$step[match(e$accumulators$open, e$events$event)],
       accumulator_fleet = match(e$accumulators$fleet, ctx$fleets))
}

# The parameters of the new engine with the values of a 0.2.0 list.
walk_parameters <- function(both, parameters = both$parameters) {
  "[<-" <- RTMB::ADoverload("[<-")
  out <- both$e$parameters
  for (name in names(both$positions)) {
    at <- both$positions[[name]]
    has <- !is.na(at)
    out[[engine_vector(name)]][at[has]] <- as.vector(parameters[[name]])[has]
  }
  out
}

# What the walk records, from what 0.2.0 reports: index quantities, compositions by
# accumulator, and by row of `removals` the harvest rate and the catch.
old_records <- function(both, old) {
  "c" <- RTMB::ADoverload("c")
  e <- both$e
  n <- old$number_ysa
  selected <- function(f, y) n[y, 1, ] * old$sel_fya[f, y, ]
  V <- lapply(seq_along(both$index_step), function(i) {
    f <- both$index_fleet[i]
    y <- both$index_step[i]
    x <- selected(f, y)
    if (e$index_records$in_weight[i]) x <- x * old$weight_fya_mod[f, y, ]
    sum(x) + 1e-6
  })
  A <- lapply(seq_along(both$accumulator_step), function(j) {
    f <- both$accumulator_fleet[j]
    y <- both$accumulator_step[j]
    if (is.na(y)) return(numeric(dim(n)[3]))
    if (e$accumulators$form[j] == "snapshot") selected(f, y) else old$catch_pred_fya[f, y, ]
  })
  list(vulnerable = do.call(c, V), compositions = A)
}

# One number that depends on every record of the walk, for tapes and gradients. The weights
# are fixed and differ, so that nothing cancels.
walk_scalar <- function(spawning, unfished, vulnerable, compositions, penalty) {
  A <- 0
  for (j in seq_along(compositions)) {
    x <- compositions[[j]]
    A <- A + sum(x * sin(j + seq_along(x)))
  }
  sum(sin(seq_along(spawning)) * log(spawning)) +
    sum(cos(seq_along(unfished)) * log(unfished)) +
    sum(sin(seq_along(vulnerable)) * log(vulnerable)) + 1e-3 * A + penalty
}
walk_scalar_new <- function(p, inputs) {
  w <- .opal_engine(p, inputs)
  walk_scalar(w$spawning_output, w$spawning_output_unfished, w$vulnerable, w$compositions,
              w$penalty)
}
walk_scalar_old <- function(both) function(p) {
  old <- old_engine(p, both$data)
  r <- old_records(both, old)
  walk_scalar(old$spawning_biomass_y, old$spawning_biomass0_y, r$vulnerable, r$compositions,
              old$lp_penalty)
}

# The largest relative difference, 0 where both are equal (also both 0).
walk_difference <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (length(x) != length(y)) stop("lengths ", length(x), " and ", length(y))
  if (!length(x)) return(0)
  max(ifelse(x == y, 0, abs(x - y) / pmax(abs(y), abs(x))))
}

# The largest relative difference of each quantity between the engines at 0.2.0 values
# `parameters`. The initial and total penalty and numbers are compared as they are.
walk_differences <- function(both, parameters = both$parameters) {
  e <- both$e
  new <- .opal_engine(walk_parameters(both, parameters), e, keep_history = TRUE)
  old <- old_engine(parameters, both$data)
  r <- old_records(both, old)
  n_step <- nrow(e$steps)
  by_step <- function(x) t(matrix(x, ncol = n_step + 1L))
  at <- cbind(both$removal_step, 1L, both$removal_fleet)
  hrate <- 0 * old$hrate_ysa[seq_len(n_step), 1, ]
  for (i in seq_len(nrow(e$removals))) {
    sel <- new$selectivity[[1]][[e$removals$selectivity[i]]][, 1]
    hrate[both$removal_step[i], ] <- hrate[both$removal_step[i], ] + new$harvest_rate[i] * sel
  }
  b <- new$biology[[1]]
  c(numbers = walk_difference(by_step(new$numbers), old$number_ysa[, 1, ]),
    numbers_unfished = walk_difference(by_step(new$numbers_unfished), old$number0_ysa[, 1, ]),
    spawning_output = walk_difference(new$spawning_output, old$spawning_biomass_y),
    spawning_output_unfished = walk_difference(new$spawning_output_unfished,
                                               old$spawning_biomass0_y),
    R0 = walk_difference(new$R0, old$R0), alpha = walk_difference(new$alpha, old$alpha),
    beta = walk_difference(new$beta, old$beta),
    recruits = walk_difference(new$recruits, old$number_ysa[-1, 1, 1]),
    recruits_unfished = walk_difference(new$recruits_unfished, old$number0_ysa[-1, 1, 1]),
    harvest_rate_at_age = walk_difference(hrate, old$hrate_ysa[seq_len(n_step), 1, ]),
    catch = walk_difference(new$catch, old$catch_pred_ysf[at]),
    vulnerable = walk_difference(new$vulnerable, r$vulnerable),
    compositions = walk_difference(unlist(new$compositions), unlist(r$compositions)),
    natural_mortality = walk_difference(b$natural_mortality, old$M_a),
    spawning_potential = walk_difference(b$spawning_potential, old$spawning_potential_a),
    penalty = walk_difference(new$penalty, old$lp_penalty),
    initial_penalty = walk_difference(new$initial_penalty, old$lp_init_penalty),
    cap = 1 - min(1, new$cap))
}

# The configuration of a bundled model for both engines. That of wcpo_bet needs length
# compositions and a larger stock (helper-reference.R).
walk_config <- function(model) {
  if (model != "wcpo_bet") return(setup_legacy_config(model))
  x <- reference_inputs(model)
  engine_quiet(opal_from_legacy(x$data, list(first_year = 1952, dt = 0.25),
                                parameters = x$parameters, map = x$map))
}

# 0.2.0's parameters with every element changed, fixed ones too. Elements that are one in the
# new tables (a mirrored selectivity) stay equal, and so do deviations that share an estimate:
# the new engine reads the first of them (#361).
walk_perturbed <- function(both) {
  parameters <- both$parameters
  for (i in seq_along(both$positions)) {
    name <- names(both$positions)[i]
    at <- both$positions[[i]]
    level <- if (name %in% c("rdev_y", "init_rdev_a")) both$map[[name]]
    shared <- which(!is.na(level))
    at[shared] <- at[shared][match(level[shared], level[shared])]
    has <- !is.na(at)
    parameters[[name]][has] <- parameters[[name]][has] + 0.05 * sin(7 * i + at[has])
  }
  parameters
}

# The gradients of walk_scalar_new() and walk_scalar_old() with every parameter free, by
# element of the 0.2.0 list, at each of `points` (0.2.0 lists). `estimated`: free in the
# model's map.
walk_gradients <- function(both, points) {
  names <- names(both$positions)
  free <- function(f, p) RTMB::MakeADFun(f, p, silent = TRUE)
  new <- free(function(p) walk_scalar_new(p, both$e), both$e$parameters)
  old <- free(walk_scalar_old(both), both$parameters)
  # The place of each element of a list in the vector of all parameters.
  place <- function(parameters) utils::relist(seq_along(unlist(parameters)), parameters)
  at_old <- place(both$parameters)
  at_new <- place(both$e$parameters)
  k <- do.call(rbind, lapply(names, function(name) {
    data.frame(name = name, element = seq_along(at_old[[name]]), old = as.vector(at_old[[name]]),
               new = at_new[[engine_vector(name)]][both$positions[[name]]],
               estimated = if (is.null(both$map[[name]])) TRUE else !is.na(both$map[[name]]))
  }))
  k <- k[!is.na(k$new), ]
  # Elements that share a value have one gradient in the new engine, the sum of the old.
  lapply(points, function(p) {
    a <- unlist(walk_parameters(both, p))
    b <- unlist(p)
    ga <- c(new$gr(a))
    gb <- c(old$gr(b))
    out <- k[!duplicated(k$new), ]
    out$value_new <- ga[out$new]
    out$value_old <- vapply(out$new, function(i) sum(gb[k$old[k$new == i]]), 1)
    list(new = new$fn(a), old = old$fn(b), gradient = out)
  })
}

# The largest difference of a gradient by element, named by the element. It is relative to
# the element, or to `floor` times the largest element where that is more.
walk_gradient_difference <- function(g, floor) {
  x <- abs(g$value_new - g$value_old)
  relative <- ifelse(x == 0, 0, x / pmax(abs(g$value_old), floor * max(abs(g$value_old))))
  worst <- which.max(relative)
  stats::setNames(relative[worst], paste0(g$name[worst], "[", g$element[worst], "]"))
}

# The tables `e` with every step split at its middle, for a comparison with two seasons of
# 0.2.0: the catch at the start becomes two pulses, `parts` of it at 0 and at 0.5. The index
# rows in `later` move to 0.5.
walk_two_pulses <- function(e, parts = c(0.6, 0.4), later = integer()) {
  old <- e$events
  rows <- lapply(seq_len(nrow(old)), function(i) {
    x <- old[i, ]
    if (x$kind == "survival") {
      x <- x[c(1, 1), ]
      x$fraction <- c(0, 0.5)
      x$fraction_end <- c(0.5, 1)
    }
    if (x$kind[1] == "removal") {
      x <- x[c(1, 1), ]
      x$fraction <- c(0, 0.5)
    }
    if (x$kind[1] == "index" && x$ref %in% later) x$fraction <- 0.5
    x
  })
  new <- do.call(rbind, rows)
  order_of <- c("index", "snapshot", "removal", "survival", "ageing", "spawning", "settlement",
                "terminal")
  new <- new[order(new$step, new$fraction, match(new$kind, order_of), new$ref), ]
  new$was <- new$event
  new$event <- seq_len(nrow(new))
  at <- function(event, fraction) {
    new$event[match(paste(event, fraction), paste(new$was, new$fraction))]
  }
  r <- e$removals
  e$removals <- rbind(
    transform(r, event = at(r$event, 0), catch = catch * parts[1]),
    transform(r, event = at(r$event, 0.5), catch = catch * parts[2]))
  e$settlement$event <- new$event[match(e$settlement$event, new$was)]
  new$was <- NULL
  e$events <- new
  e$options$initial_f_pulses <- 2L
  e
}

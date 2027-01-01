# Models and the long run of the engine for test-engine-equilibrium.R and test-msy-v7.R (#312).

eq_model <- function(cfg) {
  # Not through opal_setup(), which refuses partitions until stage 11a.
  inputs <- engine_quiet(.opal_engine_inputs(cfg))
  list(inputs = inputs, parameters = inputs$parameters)
}
# The steps of the model years `years`, by default the last.
eq_steps <- function(m, years = max(m$inputs$steps$year)) {
  m$inputs$steps$step[m$inputs$steps$year %in% years]
}
eq_setup <- function(m, fished = eq_steps(m), ..., rate = rep(1, nrow(m$inputs$removals))) {
  .opal_equilibrium_setup(m$parameters, m$inputs, rate, fished, ...)
}
# The same by a long run of the engine's own walk over the last model year, again and again, from
# the unfished state, with its catch taken at the rates of `inputs$removals` (`rates`, by row of the
# year) and no deviations.
eq_long_run <- function(m, rates, years = 400L) {
  inputs <- m$inputs
  steps <- eq_steps(m)
  events <- inputs$events[inputs$events$step %in% steps &
                            !inputs$events$kind %in% c("index", "snapshot", "terminal"), ]
  rows <- which(inputs$removals$event %in% events$event)
  inputs$removals$in_weight[] <- TRUE
  inputs$removals$accumulator[] <- NA
  curves <- .opal_engine_curves(m$parameters, inputs)
  inputs$removals$catch[rows] <- rates
  fixed <- function(N, catch, in_weight, selectivity, selected_weight, mortality, options) {
    H <- Reduce(`+`, Map(`*`, catch, selectivity))
    at_age <- Map(function(u, s) N * (u * s), catch, selectivity)
    list(numbers = N * (1 - H), catch_at_age = at_age, available = at_age,
         catch = unlist(Map(function(u, w) u * sum(N * w), catch, selected_weight)),
         harvest_rate = catch, cap = 1, penalty = 0)
  }
  initial <- .opal_initial_state(m$parameters, inputs, curves)
  state <- initial$state
  spawning <- inputs$events[inputs$events$kind == "spawning", ]
  state$spawning_output <- state$spawning_output_unfished <-
    rep(list(initial$stock_recruit$B0), max(spawning$ref))
  of_year <- spawning$ref[spawning$step %in% steps]
  before <- spawning$ref[spawning$step %in% (steps - length(steps))]
  for (y in seq_len(years)) {
    walk <- .opal_walk(state, events, inputs, curves, initial$stock_recruit,
                       rep(1, nrow(inputs$settlement)), fixed, keep_history = TRUE)
    state <- walk$state
    # Records of the year before, for settlement that comes after the turn of the year.
    if (length(before) == length(of_year)) state$spawning_output[before] <- state$spawning_output[of_year]
  }
  list(yield = walk$catch[rows], spawning = walk$spawning_output[of_year], numbers = state$numbers)
}

# names_late(), whose fleet "a" has another selectivity from 2004 on, with twice the natural mortality
# from 2004 on: versions of it over time come with stage 8, the engine has them.
eq_late <- function() {
  m <- eq_model(names_late())
  i <- m$inputs
  M <- i$version_values[i$version_values$parameter == "M", ]
  new <- nrow(i$versions) + 1L
  i$versions <- rbind(i$versions, transform(i$versions[M$version[1], ], version = new, name = "late"))
  i$version_values <- rbind(i$version_values, transform(M, version = new, position = position + nrow(M)))
  i$constants$M <- c(i$constants$M, 2 * i$constants$M)
  i$biology <- rbind(i$biology, transform(i$biology[1, ], biology = 2L, natural_mortality = new))
  late <- i$events$step >= 4 & !is.na(i$events$biology)
  i$events$biology[late] <- 2L
  m$inputs <- i
  m
}

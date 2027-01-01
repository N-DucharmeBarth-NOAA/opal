# Small configurations for the tests of the new engine's inputs (#298): test-engine-inputs.R
# and test-engine-records.R.

engine_quiet <- function(x) suppressMessages(suppressWarnings(x))

engine_data <- function(years = 2001:2005, fleets = c("a", "b"), compositions = TRUE,
                        month = NA_integer_) {
  edges <- seq(10, 100, by = 10)
  n <- length(edges) - 1L
  comps <- do.call(rbind, lapply(fleets, function(f) do.call(rbind, lapply(years, function(y) {
    data.frame(fleet = f, type = "length", year = y, month = month, bin_lower = edges[-n - 1L],
               bin_upper = edges[-1L], count = c(1, 4, 9, 16, 20, 14, 8, 3, 1))
  }))))
  engine_quiet(opal_data(
    fleets = data.frame(fleet = fleets, type = "fishery", units = "t"),
    catch = data.frame(fleet = rep(fleets, each = length(years)), year = years, month = month,
                       value = 100, units = "t"),
    indices = data.frame(index = "cpue", fleet = fleets[1], year = years, month = 6L,
                         value = seq(1.2, 0.8, length.out = length(years)), sd_log = 0.2),
    compositions = if (compositions) comps))
}

engine_biology <- function(...) {
  args <- utils::modifyList(list(
    natural_mortality = 0.2, growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 5),
    growth_cv = c(0.1, 0.12), maturity = c(age_50 = 2, age_95 = 4), fecundity = 1,
    length_weight = c(a = 1e-5, b = 3), steepness = 0.8, n_age = 6), list(...))
  do.call(biology, args)
}

engine_config <- function(bio = engine_biology(), data = engine_data(), dt = 1, ...) {
  engine_quiet(opal_config(data, dt = dt, catch_method = "harvest_rate", biology = bio, ...))
}

# Everything at age: no compositions, weight at age, selectivity at age.
engine_config_at_age <- function(...) {
  bio <- engine_biology(weight = data.frame(age = 1:6, value = 1:6), ...)
  cfg <- engine_config(bio, engine_data(compositions = FALSE))
  cfg <- engine_quiet(form(cfg, "selectivity_age", form = "logistic"))
  engine_no_grid(cfg)
}

engine_no_grid <- function(cfg) {
  cfg$settings <- cfg$settings[!grepl("^length_bin_|^length_edge", cfg$settings$setting), ]
  cfg
}

engine_multipliers <- function(cfg, ages = 2:4) {
  cfg$parameters <- rbind(cfg$parameters, .opal_parameter_rows(
    "growth", "growth_k_multiplier", c(0.9, 1.1, 1.2)[seq_along(ages)],
    .opal_setting(cfg, "dt"), version = "base", index = ages))
  cfg
}

# Swordfish-like: a fleet split in two, a mirror, a double normal, no initial F.
engine_swordfish <- function() {
  cfg <- engine_config(data = engine_data(fleets = c("us_early", "us_late", "japan", "taiwan")))
  cfg <- engine_quiet(form(cfg, "selectivity_length", "japan", "double_normal"))
  engine_quiet(vary(cfg, "selectivity_length", "taiwan", by_mirror("japan")))
}

# Albacore-like: model years from October, K multipliers, SD growth, shared initial
# deviations, initial F, a mirror. `month = NA`: annual catch and compositions.
engine_albacore <- function(month = 3L) {
  cfg <- engine_config(engine_biology(growth_variability = "sd"),
                       engine_data(fleets = c("z", "m", "a"), month = month),
                       year_start_month = 10L)
  cfg <- engine_multipliers(cfg, 1:3)
  cfg <- engine_quiet(vary(cfg, "selectivity_length", "m", by_mirror("z")))
  cfg <- engine_quiet(initial_state(cfg, initial_f = c(z = 0.1, a = 0.3, m = 0.2),
                                    deviations = c(0.1, 0, 0, 0, 0, 0)))
  old <- cfg$parameters$parameter == "initial_deviation" & cfg$parameters$index >= 2
  cfg$parameters$share[old] <- "ages_2_plus"
  cfg$parameters$estimate[cfg$parameters$parameter == "initial_deviation"] <- TRUE
  cfg
}

# The new engine's names of the vectors that 0.2.0 calls `name`.
engine_vector <- function(name) replace(name, name %in% "rdev_y", "rdev_est")

# The position in the new engine's vector of every element of the 0.2.0 parameter `name`
# (NA: not in the model). `inputs` and `ctx` are the adapter's.
engine_positions <- function(name, e, cfg, inputs, ctx) {
  version <- function(quantity, target) {
    e$version_index$version[e$version_index$quantity == quantity &
                              e$version_index$target %in% target]
  }
  p <- inputs$parameters[[name]]
  if (name == "par_sel") {
    at <- array(NA_integer_, dim(as.matrix(p)))
    for (f in seq_along(ctx$fleets)) {
      v <- version(ctx$sel_quantity[f], ctx$fleets[f])
      r <- e$version_values[e$version_values$version == v, ]
      at[f, r$index] <- r$position
    }
    return(as.vector(at))
  }
  if (name == "log_cpue_q") {
    return(vapply(ctx$indices, function(i) {
      e$version_values$position[e$version_values$version == version("catchability", i)]
    }, 1L, USE.NAMES = FALSE))
  }
  opal <- .opal_parameter_spec$parameter[match(name, .opal_parameter_spec$engine)]
  target <- cfg$parameters$target[cfg$parameters$parameter == opal]
  if (all(is.na(target))) return(seq_along(p))
  order <- if (length(p) == length(ctx$fleets)) ctx$fleets else ctx$indices
  match(order, sort(target, method = "radix"))
}

# engine_config(...), or `cfg`, with a second version of `quantity`, "late", from step `from`
# on. It has the form of the version `name` and the values `init`.
engine_late <- function(quantity, init, name = "base", ..., from = 3L, cfg = engine_config(...)) {
  copy <- function(table, rows = 1L) {
    x <- table[table$quantity == quantity & table$version == name, ]
    if (!missing(rows)) x <- x[rows, ]
    x$version <- "late"
    x
  }
  p <- copy(cfg$parameters)
  p$init <- init
  m <- copy(cfg$version_map, rep(1, 6L - from))
  m$step <- from:5
  cfg$versions <- rbind(cfg$versions, copy(cfg$versions))
  cfg$parameters <- rbind(cfg$parameters, p)
  cfg$version_map <- rbind(cfg$version_map, m)
  cfg
}

# M is 0.2 in steps 1 and 2 and 0.4 from step 3 on: two rows of biology with one growth.
engine_late_mortality <- function() engine_late("natural_mortality", 0.4)

# The natural mortality of a configuration at length: `value` in every length bin.
engine_mortality_at_length <- function(cfg, value = 0.2) {
  cfg$versions$basis[cfg$versions$quantity == "natural_mortality"] <- "length"
  at <- cfg$parameters$quantity == "natural_mortality"
  n <- length(.opal_engine_length_bins(cfg)$lower)
  m <- cfg$parameters[rep(which(at)[1], n), ]
  m$index <- seq_len(n)
  m$init <- value
  cfg$parameters <- rbind(cfg$parameters[!at, ], m)
  cfg
}

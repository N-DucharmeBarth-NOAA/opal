# The engine's curves by partition, for tests that write its tables or curves by hand.

# The keys of a biology when `n_partition` partitions share the key `K`, [length, age].
engine_key <- function(K, n_partition = 1L) {
  list(list(partitions = seq_len(n_partition), value = K))
}

# The version of selectivity of each number of `inputs$selectivity`, for fleets whose
# partitions all share it.
engine_selectivity_version <- function(inputs, number) {
  s <- inputs$selectivity
  row <- match(number, s$selectivity)
  stopifnot(!anyDuplicated(s$selectivity), is.na(s$at_length[row]) != is.na(s$at_age[row]))
  ifelse(is.na(s$at_length[row]), s$at_age[row], s$at_length[row])
}

# The table `selectivity` for hand-written models with one row for all partitions: a number is
# that of the version, `at_length` or `at_age`.
engine_selectivity_table <- function(at_length = integer(), at_age = integer()) {
  data.frame(selectivity = c(at_length, at_age),
             partition_set = rep(1L, length(at_length) + length(at_age)),
             at_length = c(at_length, rep(NA_integer_, length(at_age))),
             at_age = c(rep(NA_integer_, length(at_length)), at_age))
}

# A stock of partitions that differ, worked out fish by fish ----------------------------------
#
# Females and males, each of a big and a small morph: the partitions female_big, female_small,
# male_big and male_small, in this order. Fleet "a" selects at length, "b" at age; each takes
# its catch in weight at the start of the year. parts_config() writes the model with opal's
# verbs, parts_inputs() gives the engine its values, and parts_reference() works everything out
# from the equations of ENGINE-SPEC, partition by partition, age by age and length by length.
# It calls no function of opal.

# The version that each partition has when a quantity varies by `groups`.
parts_version <- function(groups, base = "base") {
  members <- list(female = 1:2, male = 3:4, big = c(1, 3), small = c(2, 4),
                  female_big = 1, female_small = 2, male_big = 3, male_small = 4)
  out <- rep(base, 4)
  for (g in groups) out[members[[g]]] <- paste0(base, "_", g)
  out
}

# `by`: the groups by which each quantity has versions of its own; selectivity by fleet.
# `late`: natural mortality changes in 2003 as well, for one morph only: with "big" or TRUE the
# big fish get that of the small ones, with "small" the other way round. "small" leaves partition
# 1 (female_big) as it was.
parts_by <- list(growth = c("female", "male"), growth_variability = "small",
                 natural_mortality = c("big", "small"), maturity = "male",
                 a = NULL, b = NULL)
parts_config <- function(by = parts_by, data = engine_data(), late = FALSE, ...) {
  cfg <- engine_config(engine_biology(...), data)
  cfg <- partition(cfg, sex = c("female", "male"), morphs = c("big", "small"))
  # Cells are groups too, so that one partition can part from the others.
  cells <- cfg$partitions$partition
  cfg$partition_groups <- rbind(cfg$partition_groups, data.frame(
    group = cells, partition = cells, origin = "user"))
  cfg <- engine_quiet(form(cfg, "selectivity_age", "b", form = "logistic"))
  for (q in setdiff(names(by), c("a", "b"))) if (length(by[[q]])) {
    cfg <- engine_quiet(vary(cfg, q, by = by_partitions(by[[q]])))
  }
  if (length(by$a)) {
    cfg <- engine_quiet(vary(cfg, "selectivity_length", "a", by = by_partitions(by$a)))
  }
  if (length(by$b)) {
    cfg <- engine_quiet(vary(cfg, "selectivity_age", "b", by = by_partitions(by$b)))
  }
  if (!isFALSE(late)) {
    changes <- if (isTRUE(late)) "big" else late
    m <- cfg$version_map
    row <- m[m$quantity == "natural_mortality" & m$version == paste0("base_", changes), ]
    row <- row[c(1, 1, 1), ]
    row$step <- 3:5
    row$version <- setdiff(c("base_big", "base_small"), row$version)
    cfg$version_map <- rbind(m, row)
  }
  engine_quiet(initial_state(cfg, initial_f = c(a = 0.1)))
}

# The values of each partition: what the reference reads.
parts_values <- function(by = parts_by, late = FALSE) {
  of <- function(quantity, values, base = "base") {
    name <- parts_version(by[[quantity]], base)
    # Versions in alphabetical order take the values one after the other.
    values[match(name, sort(unique(name)))]
  }
  list(by = by, L1 = of("growth", c(20, 26, 23)), L2 = of("growth", c(82, 66, 74)),
       k = of("growth", c(0.3, 0.4, 0.35)), cv = of("growth_variability", c(0.1, 0.16)),
       M = of("natural_mortality", c(0.2, 0.35, 0.5)), late = late,
       fecundity = 1, a50 = of("maturity", c(0.9, 0.4)),
       # 50% selected and the width of each curve, "a" in cm and "b" in years.
       a = list(at = of("a", c(45, 58, 36, 66), "a"), width = of("a", c(6, 4, 9, 5), "a")),
       b = list(at = of("b", c(2.5, 3.4, 1.8, 4.2), "b"),
                width = of("b", c(0.5, 0.8, 0.4, 0.3), "b")),
       lw_a = rep(1e-5, 4), lw_b = rep(3, 4))
}

# The selectivity form of these models: 1 / (1 + exp(-(x - at) / width)).
parts_register <- function(env = parent.frame()) {
  forms <- .opal_forms
  for (q in c("selectivity_length", "selectivity_age")) {
    forms[[q]]$forms$parts <- .opal_form_entry("selectivity", engine = function(x, par) {
      1 / (1 + exp(-(x - par[1]) / par[2]))
    })
  }
  testthat::local_mocked_bindings(.opal_forms = forms, .package = "opal", .env = env)
}

# `values` written into the inputs of `cfg`, by the names of the versions.
parts_inputs <- function(cfg, values) {
  e <- engine_quiet(.opal_engine_inputs(cfg))
  set <- function(e, quantity, version, parameter, value) {
    v <- e$versions$version[e$versions$quantity == quantity & e$versions$name == version]
    r <- e$version_values[e$version_values$version == v &
                            e$version_values$parameter == parameter, ]
    r <- r[order(r$index), ][seq_len(length(value)), ]
    part <- if (parameter %in% names(e$parameters)) "parameters" else "constants"
    e[[part]][[parameter]][r$position] <- value
    e
  }
  each <- function(quantity) parts_version(values$by[[quantity]])
  for (p in 1:4) {
    g <- each("growth")[p]
    e <- set(e, "growth", g, "log_L1", log(values$L1[p]))
    e <- set(e, "growth", g, "log_L2", log(values$L2[p]))
    e <- set(e, "growth", g, "log_k", log(values$k[p]))
    for (name in c("log_CV1", "log_CV2")) {
      e <- set(e, "growth_variability", each("growth_variability")[p], name, log(values$cv[p]))
    }
    e <- set(e, "natural_mortality", each("natural_mortality")[p], "M", rep(values$M[p], 6))
    e <- set(e, "maturity", each("maturity")[p], "maturity", c(0, rep(values$a50[p], 5)))
    lw <- each("length_weight")[p]
    e <- set(e, "length_weight", lw, "lw_a", values$lw_a[p])
    e <- set(e, "length_weight", lw, "lw_b", values$lw_b[p])
    e <- set(e, "selectivity_length", parts_version(values$by$a, "a")[p], "par_sel",
             c(values$a$at[p], values$a$width[p]))
    e <- set(e, "selectivity_age", parts_version(values$by$b, "b")[p], "par_sel",
             c(values$b$at[p], values$b$width[p]))
  }
  e$versions$form[grepl("^selectivity", e$versions$quantity) &
                    e$versions$form == "logistic"] <- "parts"
  e
}

# `values` as parts_values(), `B0`, `h`, `sigma`, `init_F` of fleet a, `catch` of each fleet and
# year; `selected` whether a fleet at length takes the selected lengths of an age (R58).
# `from_4`: the values of fleet a from year 4 on, when they change.
# `fished`: the partitions that each fleet fishes. Five years, six ages, bins of 10 cm.
parts_reference <- function(values, B0, h = 0.8, sigma = 0.6, init_F = 0.1, catch = 100,
                            selected = TRUE, index_in_weight = FALSE,
                            fished = list(a = 1:4, b = 1:4), entry = rep(1 / 4, 4),
                            from_4 = NULL) {
  lower <- seq(10, 90, by = 10)
  mid <- lower + 5
  M_of <- function(p, year) {
    late <- values$late
    if (isFALSE(late) || year < 3) return(values$M[p])
    values$M[if (identical(late, "small")) 1 else 2]
  }
  # Key and weight of a fish of each length and age, by partition.
  key <- lapply(1:4, function(p) {
    out <- matrix(0, 9, 6)
    for (age in 1:6) {
      gone <- (1 - exp(-values$k[p] * (age - 1))) / (1 - exp(-values$k[p] * 4))
      mean <- values$L1[p] + (values$L2[p] - values$L1[p]) * gone
      sd <- values$cv[p] * mean
      for (l in 1:9) {
        out[l, age] <- stats::pnorm(lower[l] + 10, mean, sd) - stats::pnorm(lower[l], mean, sd)
      }
      out[, age] <- out[, age] / sum(out[, age])
    }
    out
  })
  weight <- lapply(1:4, function(p) values$lw_a[p] * mid^values$lw_b[p])
  # The chance that fleet `f` takes a fish of partition p, bin l and age.
  chance <- function(f, p, l, age, values) {
    if (!(p %in% fished[[f]])) return(0)
    curve <- function(x) 1 / (1 + exp(-(x - values[[f]]$at[p]) / values[[f]]$width[p]))
    if (f == "b") return(curve(age))
    if (selected) curve(mid[l]) else sum(key[[p]][, age] * curve(mid))
  }
  # The fish of `partitions` that a fleet meets, summed `by` "all", "length" or "age" [age,
  # partition].
  meets <- function(N, f, in_weight, by = "all", bins = NULL, partitions = 1:4,
                    year = 1) {
    values <- if (year >= 4 && !is.null(from_4)) from_4 else values
    out <- switch(by, all = 0, length = numeric(9), age = matrix(0, 6, 4),
                  bins = numeric(nrow(bins[[1]])))
    for (p in partitions) for (age in 1:6) for (l in 1:9) {
      fish <- N[age, p] * key[[p]][l, age] * chance(f, p, l, age, values)
      if (in_weight) fish <- fish * weight[[p]][l]
      if (by == "all") out <- out + fish
      if (by == "length") out[l] <- out[l] + fish
      if (by == "age") out[age, p] <- out[age, p] + fish
      # `bins[[p]][b, l]`: the part of length bin l that is in bin b of a sample.
      if (by == "bins") out <- out + fish * bins[[p]][, l]
    }
    out
  }
  potential <- vapply(1:4, function(p) c(0, rep(values$a50[p], 5)), numeric(6))
  alone <- function(left) {
    vapply(1:4, function(p) {
      S <- exp(-M_of(p, 1)) * left[, p]
      N <- cumprod(c(1, S[1:5]))
      N[6] <- N[6] / (1 - S[6])
      N * entry[p]
    }, numeric(6))
  }
  one <- matrix(1, 6, 4)
  L0 <- alone(one)
  R0 <- B0 / sum(L0 * potential)
  alpha <- 4 * h * R0 / (5 * h - 1)
  beta <- B0 * (1 - h) / (5 * h - 1)
  L <- alone(1 - (1 - exp(-init_F)) * meets(one, "a", FALSE, "age"))
  N <- (alpha - beta / sum(L * potential)) * L
  out <- list(R0 = R0, numbers = array(0, c(6, 4, 6)), spawning = sum(N * potential),
              vulnerable = numeric(5), rate = list(), caught = list(), met = list())
  for (y in 1:5) {
    out$numbers[, , y] <- N
    out$met[[y]] <- N
    out$vulnerable[y] <- meets(N, "a", index_in_weight, year = y) + 1e-6
    taken <- matrix(0, 6, 4)
    for (f in c("a", "b")) {
      u <- catch / (meets(N, f, TRUE, year = y) + 1e-6)
      out$rate <- c(out$rate, u)
      out$caught <- c(out$caught, list(u * meets(N, f, FALSE, "age", year = y)))
      taken <- taken + u * meets(N, f, FALSE, "age", year = y)
    }
    N <- N - taken
    for (p in 1:4) N[, p] <- N[, p] * exp(-M_of(p, y))
    N <- rbind(0, N[1:4, ], N[5, ] + N[6, ])
    SB <- sum(N * potential)
    out$spawning <- c(out$spawning, SB)
    N[1, ] <- alpha * SB / (beta + SB) * exp(-sigma^2 / 2) * entry
  }
  out$numbers[, , 6] <- N
  out$rate <- unlist(out$rate)
  out$meets <- meets
  out
}

# The engine's walk of `e` against the reference `r`, and its composition samples. `bins`:
# for weight samples, by partition, the part of each length bin in each bin of the sample.
parts_expect_equal <- function(e, r, label = "", tolerance = 1e-9, bins = NULL) {
  w <- .opal_engine(e$parameters, e, keep_history = TRUE)
  same <- function(x, y, what) {
    testthat::expect_equal(as.numeric(x), as.numeric(y), tolerance = tolerance,
                           label = paste(label, what))
  }
  same(w$R0, r$R0, "R0")
  same(w$numbers, r$numbers, "numbers")
  same(w$spawning_output, r$spawning, "spawning output")
  same(w$vulnerable, r$vulnerable, "index quantity")
  same(w$harvest_rate, r$rate, "harvest rates")
  same(unlist(w$catch_at_age), unlist(r$caught), "catch at age")
  expected <- .opal_composition_expected(e$composition_records, w, e)
  records <- e$composition_records
  for (i in seq_along(expected)) {
    # Females are partitions 1 and 2.
    of_sex <- switch(records$sex[i] %||% "all", female = 1:2, male = 3:4, 1:4)
    by <- if (records$type[i] == "weight") "bins" else "length"
    year <- records$year[i] - 2000
    y <- r$meets(r$met[[year]], records$fleet[i], FALSE, by, bins, of_sex, year)
    same(expected[[i]]$p, (y / sum(y) + 1e-8) / (1 + length(y) * 1e-8), paste("sample", i))
  }
  invisible(w)
}

# Curves by partition in the new engine: tables, walk, compositions and what does not run.
# The numbers are those of parts_reference() (helper-engine-partitions.R), which works them
# out fish by fish, or are worked out here. Some checks (identical sexes, unfished numbers by
# hand, the index as a sum over sex, age and length, the gradient) started from prototype 01 of
# the design check of 2026-12.

parts_B0 <- 3000
parts_model <- function(by = parts_by, late = FALSE, values = parts_values(by, late), ...) {
  e <- parts_inputs(parts_config(by, late = late, ...), values)
  e$parameters$log_B0 <- log(parts_B0)
  e
}
with_by <- function(...) utils::modifyList(parts_by, list(...))

# Groups of sex, of morph and of both, for the fleet at length and the fleet at age.
parts_scenarios <- list(
  shared = with_by(),
  "a by sex" = with_by(a = "female"),
  "a by morph" = with_by(a = c("big", "small")),
  "a by sex, b by morph" = with_by(a = c("female", "male"), b = "small"),
  # One curve for three partitions and another for the fourth.
  "a one cell" = with_by(a = "male_big"),
  "a two cells, b one" = with_by(a = c("female_small", "male_big"), b = "female_big"),
  "each its own" = with_by(a = c("female_big", "female_small", "male_big", "male_small"),
                           b = c("female_big", "female_small", "male_big", "male_small")))

test_that("partitions with different curves: the walk and the samples fish by fish", {
  parts_register()
  for (name in names(parts_scenarios)) {
    by <- parts_scenarios[[name]]
    e <- parts_model(by)
    expect_identical(e$partitions$name, c("female_big", "female_small", "male_big", "male_small"))
    parts_expect_equal(e, parts_reference(parts_values(by), parts_B0), name)
  }
})

test_that("the same with the mean over the age, an index in weight and samples of the catch", {
  parts_register()
  by <- parts_scenarios[["a two cells, b one"]]
  e <- parts_model(by)
  e$options$length_within_age <- "average"
  e$index_records$in_weight[] <- TRUE
  r <- parts_reference(parts_values(by), parts_B0, selected = FALSE, index_in_weight = TRUE)
  parts_expect_equal(e, r, "average")
  # Catch-weighted samples of one pulse are those of a snapshot at its time.
  cfg <- parts_config(by)
  cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- "catch_weighted"
  e <- parts_inputs(cfg, parts_values(by))
  expect_identical(unique(e$accumulators$form), "catch_weighted")
  e$parameters$log_B0 <- log(parts_B0)
  parts_expect_equal(e, parts_reference(parts_values(by), parts_B0), "catch-weighted")
})

test_that("a biology that changes for some partitions: numbers of `biology` are not its rows", {
  parts_register()
  by <- with_by(a = "male_big", growth_variability = "male")
  e <- parts_model(by, late = TRUE)
  # Four partitions with a biology each; from 2003 the big fish have the small ones' mortality,
  # which leaves two biologies, of females and of males.
  expect_identical(e$biology$biology, c(1L, 1L, 1L, 1L, 2L, 2L))
  expect_identical(unname(e$partition_sets[e$biology$partition_set]),
                   list(1L, 2L, 3L, 4L, 1:2, 3:4))
  step <- e$events$step
  expect_identical(e$events$biology[step > 0 & !is.na(e$events$biology)],
                   ifelse(step >= 3, 2L, 1L)[step > 0 & !is.na(e$events$biology)])
  expect_identical(.opal_engine_biology_at(e, c(5L, 1L, 3L, 2L)), c(2L, 1L, 2L, 1L))
  r <- parts_reference(parts_values(by, late = TRUE), parts_B0)
  parts_expect_equal(e, r, "late")
  # Any numbers will do, in any order of the rows.
  other <- e
  other$biology <- other$biology[c(5, 2, 6, 4, 3, 1), ]
  other$biology$biology <- c(7L, 3L)[other$biology$biology]
  other$events$biology <- c(7L, 3L)[other$events$biology]
  other$composition_records$biology <- c(7L, 3L)[other$composition_records$biology]
  other$selectivity <- other$selectivity[rev(seq_len(nrow(other$selectivity))), ]
  parts_expect_equal(other, r, "renumbered")
  expect_identical(.opal_engine_biology_at(other, c(5L, 1L)), c(3L, 7L))
  expect_equal(.opal_engine_youngest_spawning(other), .opal_engine_youngest_spawning(e))
})

test_that("versions that change over the steps, but not for partition 1", {
  parts_register()
  # From 2003 the small fish have the big ones' mortality.
  by <- with_by(a = "male_big")
  e <- parts_model(by, late = "small")
  step <- e$events$step[e$events$kind == "index"]
  expect_identical(e$events$biology[e$events$kind == "index"], ifelse(step >= 3, 2L, 1L))
  parts_expect_equal(e, parts_reference(parts_values(by, late = "small"), parts_B0), "small")
  # From step 4 the males are taken as the females are; those keep their curve.
  cfg <- parts_config(with_by(a = c("female", "male")))
  m <- cfg$version_map
  row <- m[m$quantity == "selectivity_length" & m$target %in% "a" & m$group == "male", ][c(1, 1), ]
  row$step <- 4:5
  row$version <- m$version[m$quantity == "selectivity_length" & m$target %in% "a" &
                             m$group == "female"]
  cfg$version_map <- rbind(m, row)
  e <- .opal_engine_inputs(cfg)
  s <- .opal_engine_selectivity_at(e, "a", 1:5)
  expect_identical(s, s[1] + c(0L, 0L, 0L, 1L, 1L))
  curve <- function(number) {
    x <- e$selectivity[e$selectivity$selectivity == number, ]
    row <- vapply(1:4, function(p) {
      which(vapply(e$partition_sets[x$partition_set], function(set) p %in% set, NA))
    }, 1L)
    e$versions$name[x$at_length[row]]
  }
  expect_identical(curve(s[1]), c("a_female", "a_female", "a_male", "a_male"))
  expect_identical(curve(s[4]), rep("a_female", 4))
  # The numbers: those of the males' own curve until 2004, then those of the females' curve.
  by <- with_by(a = c("female", "male"))
  values <- parts_values(by)
  e <- parts_inputs(cfg, values)
  e$parameters$log_B0 <- log(parts_B0)
  after <- values
  after$a <- lapply(values$a, `[`, c(1, 1, 1, 1))
  parts_expect_equal(e, parts_reference(values, parts_B0, from_4 = after), "from step 4")
})

test_that("recruits that enter the partitions in unequal parts", {
  parts_register()
  e <- parts_model()
  # Three rows for each settlement: 0.6 to the females and 0.1 to the males; of the set "big",
  # 0.3. The parts of a set are equal.
  sets <- list(female = 0.6, male = 0.1, big = 0.3)
  e$settlement <- e$settlement[rep(seq_len(nrow(e$settlement)), each = 3), ]
  e$settlement$partition_set <- rep_len(match(names(sets), names(e$partition_sets)),
                                        nrow(e$settlement))
  e$settlement$share <- rep_len(unlist(sets), nrow(e$settlement))
  parts_expect_equal(e, parts_reference(parts_values(), parts_B0,
                                        entry = c(0.45, 0.3, 0.2, 0.05)), "entry")
})

test_that("weight at age and maturity at length that differ between sexes", {
  parts_register()
  by <- with_by(a = "small")
  weight <- data.frame(age = 1:6, value = c(0.5, 1, 2, 3, 4, 5))
  cfg <- parts_config(c(by, list(weight = "male")), weight = weight)
  e <- parts_inputs(cfg, parts_values(by))
  v <- e$versions$version[e$versions$quantity == "weight" & e$versions$name == "base_male"]
  at <- e$version_values$position[e$version_values$version == v]
  e$constants$weight[at] <- e$constants$weight[at] * 1.5
  x <- .opal_engine_curves(e$parameters, e)
  b <- x$biology[[1]]
  expect_equal(b$weight, cbind(1, 1, 1.5, 1.5)[c(1, 1, 1, 1, 1, 1), ] * weight$value,
               tolerance = 1e-14)
  # R58 with both weights: W(a) x sum(key s w) / sum(key w) x sum(key), each partition with its
  # own key and curve.
  s <- unique(e$removals$selectivity[e$removals$fleet == "a"])
  value <- parts_values(by)
  mid <- seq(15, 95, by = 10)
  of_partition <- function(pieces, p) {
    Filter(function(piece) p %in% piece$partitions, pieces)[[1]]$value
  }
  for (p in 1:4) {
    key <- of_partition(b$key, p)
    curve <- 1 / (1 + exp(-(mid - value$a$at[p]) / value$a$width[p]))
    expect_equal(of_partition(x$selectivity_at_length[[s]], p), curve, tolerance = 1e-14)
    w <- 1e-5 * mid^3
    expect_equal(x$selected_weight[[1]][[s]][, p], b$weight[, p] * colSums(key * curve * w) /
                   colSums(key * w) * colSums(key), tolerance = 1e-12, info = p)
  }
  # Maturity at length: 1 from 50 cm on for females, from 40 cm on for males.
  v <- e$biology$maturity[match(c(1, 3), vapply(e$partition_sets[e$biology$partition_set],
                                                `[`, 1L, 1L))]
  e$versions$basis[v] <- "length"
  e$constants$at_length <- c(rep(0:1, c(4, 5)), rep(0:1, c(3, 6)))
  e$version_values <- rbind(e$version_values[!(e$version_values$version %in% v), ], data.frame(
    version = rep(v, each = 9), index = rep(1:9, 2), parameter = "at_length", position = 1:18))
  b <- .opal_engine_curves(e$parameters, e)$biology[[1]]
  for (p in 1:4) {
    from <- if (p <= 2) 5 else 4
    expect_equal(b$spawning_potential[-1, p], colSums(of_partition(b$key, p)[from:9, ])[-1],
                 tolerance = 1e-12)
  }
})

test_that("partitions with versions of their own but one value are the model with one", {
  parts_register()
  every <- c("female_big", "female_small", "male_big", "male_small")
  by <- lapply(parts_by, function(x) every)
  same <- lapply(parts_values(), function(x) if (is.numeric(x)) rep(x[1], 4) else x)
  same$by <- by
  same$a <- list(at = rep(45, 4), width = rep(6, 4))
  same$b <- list(at = rep(2.5, 4), width = rep(0.5, 4))
  four <- parts_model(by, values = same)
  expect_identical(nrow(four$biology), 4L)
  # The same values with one version of everything: the shared path.
  none <- stats::setNames(rep(list(NULL), 6), names(parts_by))
  alone <- same
  alone$by <- none
  shared <- parts_inputs(parts_config(none), alone)
  shared$parameters$log_B0 <- log(parts_B0)
  expect_identical(nrow(shared$biology), 1L)
  expect_identical(nrow(shared$selectivity), 2L)
  # One partition, by the 0.2.0 layout.
  cfg <- engine_quiet(form(engine_config(), "selectivity_age", "b", form = "logistic"))
  cfg <- engine_quiet(initial_state(cfg, initial_f = c(a = 0.1)))
  one <- parts_inputs(cfg, alone)
  one$parameters$log_B0 <- log(parts_B0)
  expect_identical(nrow(one$partitions), 1L)
  terms <- function(e) {
    x <- .opal_engine_terms(e$parameters, e)
    # Four versions of a parameter have four priors.
    unlist(x[!grepl("prior", names(x))])
  }
  expect_equal(terms(four), terms(one), tolerance = 1e-12)
  expect_equal(terms(shared), terms(one), tolerance = 1e-12)
  walk <- lapply(list(one, shared, four), function(e) {
    .opal_engine(e$parameters, e, keep_history = TRUE)
  })
  for (w in walk[2:3]) {
    for (p in 1:4) expect_equal(w$numbers[, p, ], walk[[1]]$numbers[, 1, ] / 4,
                                tolerance = 1e-12)
    for (name in c("vulnerable", "harvest_rate", "spawning_output", "R0", "cap")) {
      expect_equal(w[[name]], walk[[1]][[name]], tolerance = 1e-12, label = name)
    }
  }
})

test_that("compositions: one curve for all, or by set, on numbers and on the tape", {
  set.seed(301)
  random <- function(n, m = 1L) matrix(stats::runif(n * m), n, m)
  # Three partitions. Keys: {1, 3} and {2}. Curves: accumulator 1 has {1, 2} and {3}, 2 has one
  # for all, 3 none, and 4 one for {2} only: the fleet does not fish 1 and 3. The samples cover
  # all partitions, {1, 3} or {2}; the last one, of partitions that are not fished, has no fish.
  A <- lapply(1:4, function(i) random(4, 3))
  K <- list(random(5, 4), random(5, 4), random(5, 4))
  s <- lapply(1:4, function(i) stats::runif(5))
  key_of <- list(c(1, 2, 1), c(3, 3, 3))
  curve_of <- list(list(s[[1]], s[[1]], s[[2]]), list(s[[3]], s[[3]], s[[3]]),
                   list(1, 1, 1), list(0, s[[4]], 0))
  piece <- function(partitions, value) list(partitions = partitions, value = value)
  keys <- function(z) list(list(piece(c(1L, 3L), K[[1]] * z), piece(2L, K[[2]] * z)),
                           list(piece(1:3, K[[3]] * z)))
  curves <- function(z) list(list(piece(1:2, s[[1]] * z), piece(3L, s[[2]] * z)),
                             list(piece(1:3, s[[3]] * z)), NULL, list(piece(2L, s[[4]] * z)))
  schemes <- list(list(rebin = diag(5)), list(rebin = random(2, 5)))
  wanted <- data.frame(
    accumulator = c(1, 2, 3, 4, 1, 2, 3, 3, 1, 1, 2, 3, 3, 3, 1, 4),
    partition_set = c(1, 1, 1, 1, 1, 1, 1, 1, 2, 3, 2, 3, 2, 2, 2, 2),
    biology = c(1, 1, 1, 1, 2, 2, 2, 1, 1, 1, 1, 1, 1, 2, 2, 1),
    scheme = c(1, 2, 2, 1, 2, 1, 1, 1, 1, 2, 1, 1, 2, 2, 1, 1))
  covered <- list(1:3, c(1L, 3L), 2L)
  # Each sample alone, fish by fish.
  plain <- unlist(lapply(seq_len(nrow(wanted)), function(i) {
    j <- wanted$accumulator[i]
    y <- numeric(5)
    for (p in covered[[wanted$partition_set[i]]]) for (a in 1:4) for (l in 1:5) {
      fish <- K[[key_of[[wanted$biology[i]]][p]]][l, a] * A[[j]][a, p]
      y[l] <- y[l] + fish * rep_len(curve_of[[j]][[p]], 5)[l]
    }
    colSums(t(schemes[[wanted$scheme[i]]]$rebin) * y)
  }))
  binned <- function(z, taped_key = TRUE) {
    "c" <- RTMB::ADoverload("c")
    do.call(c, .opal_composition_binned(wanted, lapply(A, `*`, z),
                                        keys(if (taped_key) z else 1), schemes, curves(z),
                                        covered))
  }
  expect_equal(binned(1), plain, tolerance = 1e-14)
  expect_equal(utils::tail(plain, 5), rep(0, 5))
  for (taped_key in c(FALSE, TRUE)) {
    tape <- RTMB::MakeTape(function(z) binned(z, taped_key), 1)
    size <- vapply(schemes[wanted$scheme], function(x) nrow(x$rebin), 1L)
    power <- rep(1 + (wanted$accumulator != 3) + taped_key, size)
    expect_equal(tape(2), 2^power * plain, tolerance = 1e-13)
    expect_equal(drop(tape$jacobian(2)), power * 2^(power - 1) * plain, tolerance = 1e-13)
  }
})

test_that("the gradient of a model whose partitions differ is that of differences", {
  parts_register()
  e <- parts_model(parts_scenarios[["a two cells, b one"]], late = TRUE)
  e$map <- list(log_cpue_tau = factor(NA), log_cpue_omega = factor(NA), cpue_creep = factor(NA))
  obj <- .opal_engine_object(e, .opal_engine_objective, silent = TRUE)
  expect_equal(obj$fn(obj$par), sum(unlist(.opal_engine_terms(e$parameters, e))),
               tolerance = 1e-12)
  # Read away from where the tape was made.
  at <- obj$par + 0.01 * sin(seq_along(obj$par))
  gradient <- drop(obj$gr(at))
  # Slots 3 to 6 of a curve, which start at 0, are not used: five versions read two each.
  read <- which(names(at) != "par_sel" | abs(at) > 0.1)
  expect_identical(sum(names(at)[read] == "par_sel"), 10L)
  for (i in read) {
    h <- replace(0 * at, i, 1e-4 * max(1, abs(at[i])))
    five <- 8 * (obj$fn(at + h) - obj$fn(at - h)) - (obj$fn(at + 2 * h) - obj$fn(at - 2 * h))
    expect_equal(gradient[[i]], five / (12 * sum(h)), tolerance = 1e-7, info = names(at)[i])
  }
})

test_that("a fleet does not take from a partition without a row of `selectivity`", {
  parts_register()
  by <- with_by(a = c("female", "male"), b = c("female", "male"))
  e <- parts_model(by)
  # Fleet a fishes females only, b males only.
  drop <- function(fleet, set) {
    number <- unique(e$removals$selectivity[e$removals$fleet == fleet])
    e$selectivity$selectivity == number &
      names(e$partition_sets)[e$selectivity$partition_set] == set
  }
  gone <- drop("a", "male") | drop("b", "female")
  expect_identical(sum(gone), 2L)
  e$selectivity <- e$selectivity[!gone, ]
  r <- parts_reference(parts_values(by), parts_B0, fished = list(a = 1:2, b = 3:4))
  w <- parts_expect_equal(e, r, "one sex each")
  expect_identical(w$catch_at_age[[1]][, 3:4], matrix(0, 6, 2))
})

test_that("a partition whose selectivity is \"none\" is taken alike at every age and length", {
  parts_register()
  by <- with_by(a = c("female", "male"), b = c("female", "male"))
  # 1 at every length and age.
  none_of <- function(values, fleet, partitions) {
    values[[fleet]]$at[partitions] <- -1e9
    values
  }
  number <- function(e, fleet) unique(e$removals$selectivity[e$removals$fleet == fleet])
  # The components of fleet a for the females, of a for all, and of b for the males.
  for (case in list(list("a", 1:2, "female"), list("a", 1:4, c("female", "male")),
                    list("b", 3:4, "male"))) {
    fleet <- case[[1]]
    e <- parts_model(by)
    k <- e$selectivity$selectivity == number(e, fleet) &
      names(e$partition_sets)[e$selectivity$partition_set] %in% case[[3]]
    e$selectivity[k, c("at_length", "at_age")] <- NA_integer_
    if (length(case[[2]]) == 4L) {
      # Rows with the same versions are one row.
      e$selectivity <- e$selectivity[-which(k)[2], ]
      e$selectivity$partition_set[which(k)[1]] <- 1L
    }
    values <- none_of(parts_values(by), fleet, case[[2]])
    for (within in c("selected", "average")) for (in_weight in c(FALSE, TRUE)) {
      e$options$length_within_age <- within
      e$index_records$in_weight[] <- in_weight
      r <- parts_reference(values, parts_B0, selected = within == "selected",
                           index_in_weight = in_weight)
      parts_expect_equal(e, r, paste(fleet, length(case[[2]]), within, in_weight))
    }
    # On the tape.
    obj <- .opal_engine_object(e, .opal_engine_objective, silent = TRUE)
    expect_equal(obj$fn(obj$par), sum(unlist(.opal_engine_terms(e$parameters, e))),
                 tolerance = 1e-12)
  }
  # The builder, with one partition and with several.
  for (cfg in list(engine_config(), parts_config(with_by(b = NULL)))) {
    e <- .opal_engine_inputs(engine_quiet(form(cfg, "selectivity_length", "a", form = "none")))
    s <- e$selectivity[e$selectivity$selectivity == number(e, "a"), ]
    expect_identical(c(nrow(s), s$at_length, s$at_age), c(1L, NA, NA))
    x <- .opal_engine(e$parameters, e)
    expect_equal(x$selectivity[[1]][[s$selectivity]], matrix(1, 6, nrow(e$partitions)))
  }
  cfg <- parts_config(with_by(a = c("female", "male")))
  female <- cfg$versions$quantity == "selectivity_length" & cfg$versions$version == "a_female"
  cfg$versions$form[female] <- "none"
  cfg$parameters <- cfg$parameters[!(cfg$parameters$quantity == "selectivity_length" &
                                       cfg$parameters$version %in% "a_female"), ]
  e <- .opal_engine_inputs(cfg)
  s <- e$selectivity[e$selectivity$selectivity == number(e, "a"), ]
  expect_identical(is.na(s$at_length), c(TRUE, FALSE))
  expect_identical(is.na(s$at_age), c(TRUE, TRUE))
  expect_no_error(.opal_engine(e$parameters, e))
})

test_that("the number of a table with a partition that has no row is found", {
  used <- list(at_length = rbind(c(1L, NA, 2L), c(1L, 1L, 2L)),
               at_age = rbind(c(NA, NA, 5L), c(NA, NA, 5L)))
  table <- data.frame(selectivity = c(4L, 4L, 7L, 7L), partition_set = c(1L, 2L, 3L, 2L),
                      at_length = c(1L, 2L, 1L, 2L), at_age = c(NA, 5L, NA, 5L))
  sets <- list(1L, 3L, 1:2)
  expect_identical(.opal_engine_number_of(used, table, "selectivity", sets), c(4L, 7L))
})

test_that("`selectivity`: one row when partitions share, a set for each curve when not", {
  sets <- function(e, fleet) {
    s <- e$selectivity[e$selectivity$selectivity ==
                         e$removals$selectivity[e$removals$fleet == fleet][1], ]
    unname(e$partition_sets[s$partition_set])
  }
  e <- .opal_engine_inputs(parts_config())
  expect_identical(e$selectivity$selectivity, 1:2)
  expect_identical(sets(e, "a"), list(1:4))
  name <- function(v) e$versions$name[v]
  expect_identical(name(e$selectivity$at_length), c("a", NA))
  expect_identical(name(e$selectivity$at_age), c(NA, "b"))
  e <- .opal_engine_inputs(parts_config(with_by(a = "male_big", b = c("big", "small"))))
  expect_identical(sets(e, "a"), list(c(1L, 2L, 4L), 3L))
  expect_identical(sets(e, "b"), list(c(1L, 3L), c(2L, 4L)))
  expect_identical(name(e$selectivity$at_length), c("a", "a_male_big", NA, NA))
  # A set that is no group gets a name after the groups.
  expect_identical(names(e$partition_sets)[e$selectivity$partition_set[1]], "partitions 1 2 4")
  expect_identical(e$index_records$selectivity, rep(1L, 5))
  expect_identical(e$accumulators$selectivity, rep(1:2, 5))
  expect_identical(e$initial_removals$selectivity, 1L)
})

test_that("the age-length keys and curves at length are shared as the tables say", {
  parts_register()
  e <- parts_model(with_by(a = "male_big", growth_variability = "male"))
  calls <- 0L
  key <- get_pla
  local_mocked_bindings(get_pla = function(...) {
    calls <<- calls + 1L
    key(...)
  })
  x <- .opal_engine_curves(e$parameters, e)
  # Two growth curves, by sex, though each partition has a row of `biology`.
  expect_identical(nrow(e$biology), 4L)
  expect_identical(calls, 2L)
  partitions <- function(pieces) lapply(pieces, `[[`, "partitions")
  expect_identical(partitions(x$biology[[1]]$key), list(1:2, 3:4))
  expect_identical(partitions(x$selectivity_at_length[[1]]), list(c(1L, 2L, 4L), 3L))
  expect_null(x$selectivity_at_length[[2]])
  # One partition: one element, and matrices with one column.
  one <- .opal_engine_inputs(engine_config())
  x <- .opal_engine_curves(one$parameters, one)
  expect_identical(partitions(x$biology[[1]]$key), list(1L))
  for (name in c("length", "sd", "weight", "natural_mortality", "spawning_potential")) {
    expect_identical(dim(x$biology[[1]][[name]]), c(6L, 1L), label = name)
  }
  expect_identical(dim(x$selectivity[[1]][[1]]), c(6L, 1L))
  expect_identical(dim(x$selected_weight[[1]][[1]]), c(6L, 1L))
})

test_that("the largest fish of any partition is held against the length grid", {
  cfg <- parts_config()
  e <- parts_inputs(cfg, parts_values())
  # Females reach 82 cm at age 5, CV 0.1; males 66 cm, CV 0.1 or 0.16. The grid ends at 100 cm.
  expect_error(.opal_setup_message_grid_short(cfg, e), NA)
  longest <- function(e) {
    text <- NULL
    withCallingHandlers(.opal_setup_message_grid_short(cfg, e), message = function(m) {
      text <<- conditionMessage(m)
      invokeRestart("muffleMessage")
    })
    text
  }
  v <- e$versions$version[e$versions$quantity == "growth" & e$versions$name == "base_male"]
  at <- e$version_values$position[e$version_values$version == v &
                                    e$version_values$parameter == "log_L2"]
  e$parameters$log_L2[at] <- log(200)
  expect_match(longest(e), "ends at 100")
  expect_match(longest(e), format(signif(26 + 174 * (1 - exp(-0.4 * 5)) / (1 - exp(-0.4 * 4)), 4) *
                                    1.32, digits = 2))
})

# Samples by sex --------------------------------------------------------------------------------

# engine_data() with the length samples of `sex` by year 2001 to 2005 (NA: sexes combined).
parts_sexed_data <- function(sex) {
  data <- engine_data()
  data$compositions$sex <- rep_len(sex, 5)[data$compositions$year - 2000]
  data
}

test_that("a sample of one sex is compared with the fish of that sex, over its morphs", {
  parts_register()
  by <- parts_scenarios[["a two cells, b one"]]
  e <- parts_inputs(parts_config(by, data = parts_sexed_data(c("female", NA, "male", NA, NA))),
                    parts_values(by))
  e$parameters$log_B0 <- log(parts_B0)
  records <- e$composition_records
  expect_identical(records$sex, rep(c("female", NA, "male", NA, NA), each = 2))
  expect_identical(names(e$partition_sets)[records$partition_set],
                   rep(c("female", "all", "male", "all", "all"), each = 2))
  expect_identical(e$not_run, character())
  parts_expect_equal(e, parts_reference(parts_values(by), parts_B0), "by sex")
  e$options$length_within_age <- "average"
  parts_expect_equal(e, parts_reference(parts_values(by), parts_B0, selected = FALSE), "average")
})

test_that("samples of one accumulator may cover different partitions", {
  parts_register()
  by <- with_by(a = "male_big")
  # In each year a sample of the females and one of everything, both of fleet a.
  data <- parts_sexed_data("female")
  both <- parts_sexed_data(NA)$compositions
  data$compositions <- rbind(data$compositions, both)
  e <- parts_inputs(parts_config(by, data = data), parts_values(by))
  e$parameters$log_B0 <- log(parts_B0)
  expect_identical(nrow(e$accumulators), 10L)
  expect_identical(nrow(e$composition_records), 20L)
  parts_expect_equal(e, parts_reference(parts_values(by), parts_B0), "two sets")
})

test_that("a set of a sex that is no group is added; a sample with no sex covers all", {
  p <- list(partitions = data.frame(partition = 1:3, sex = c("male", "female", "male")),
            partition_sets = list(all = 1:3, female = 2L))
  x <- .opal_engine_sample_sets(c("male", NA, "female", "male"), p)
  expect_identical(x$partition_sets, list(all = 1:3, female = 2L, `partitions 1 3` = c(1L, 3L)))
  expect_identical(x$partition_set, c(3L, 1L, 2L, 3L))
  p$partitions$sex <- c("male", "male", NA)
  expect_identical(.opal_engine_sample_sets(c("female", NA), p)$partition_set, c(NA, 1L))
})

test_that("female and male samples of one time, and a sex that no partition has, stop", {
  data <- parts_sexed_data("female")
  male <- parts_sexed_data("male")$compositions
  data$compositions <- rbind(data$compositions, male[male$year == 2003 & male$fleet == "b", ])
  e <- .opal_engine_inputs(parts_config(data = data))
  joint <- paste("joint compositions by sex: female and male samples of one fleet and type that",
                 "are compared with the same numbers")
  expect_identical(e$not_run, joint)
  expect_error(.opal_engine(e$parameters, e), joint, fixed = TRUE)
  # The same years without the second sex.
  expect_identical(.opal_engine_inputs(parts_config(data = parts_sexed_data(
    c("female", "male"))))$not_run, character())
  # A sample that has no fish says that no fish of that sex were seen: joint as well.
  none <- male[male$year == 2003 & male$fleet == "b", ]
  none$count <- 0
  cfg <- parts_config(data = parts_sexed_data("female"))
  cfg$data$compositions <- rbind(cfg$data$compositions, none)
  expect_identical(.opal_engine_inputs(cfg)$not_run, joint)

  # Samples of two months of a step that are compared with the same numbers: one time (R60).
  data <- parts_sexed_data(c("female", "male"))
  data$compositions$month <- 2L
  other <- data$compositions
  other$sex <- ifelse(other$sex == "female", "male", "female")
  other$month <- 5L
  data$compositions <- rbind(data$compositions, other)
  cfg <- parts_config(data = data)
  expect_identical(.opal_engine_inputs(cfg)$not_run, joint)
  # At fractions of their own they are samples of two times.
  k <- cfg$timing$process == "composition" & cfg$timing$month %in% 5L
  expect_true(any(k))
  cfg$timing$fraction[k] <- 0.4
  e <- .opal_engine_inputs(cfg)
  expect_identical(e$not_run, character())
  expect_identical(nrow(e$accumulators), 20L)
  expect_no_error(.opal_engine(e$parameters, e))
  # Compared with the catch of the step they are one time again, whatever their fractions.
  of_catch <- list(asked = cfg, legacy = cfg, pulses = engine_quiet(
    timing(cfg, "catch", "a", fraction = c(0, 0.5), share = c(0.5, 0.5))))
  length <- cfg$likelihood$component == "length_composition"
  of_catch$asked$likelihood$form[length] <- "catch_weighted"
  setting <- of_catch$legacy$settings$setting == "preset"
  of_catch$legacy$settings$value[setting] <- "legacy"
  for (name in names(of_catch)) {
    e <- .opal_engine_inputs(of_catch[[name]])
    expect_true("catch_weighted" %in% e$accumulators$form, label = name)
    expect_identical(e$not_run, joint, label = name)
    expect_error(.opal_engine(e$parameters, e), joint, fixed = TRUE)
  }

  one <- .opal_engine_inputs(engine_config(data = parts_sexed_data("female")))
  expect_identical(one$not_run, "samples of the sex 'female', which no partition has")
  expect_error(.opal_engine(one$parameters, one), one$not_run, fixed = TRUE)
})

# Weight samples when the length-weight relationship differs ------------------------------------

# Weight is 0.1 x length for females and 0.2 x length for males: the length bins of 10 cm from
# 10 to 100 are 1 to 10 for females and 2 to 20 for males. Weight samples of fleet a in the
# bins 0-5, 5-8 and 8-12, so that a fish of 60 cm is in the second or, a male, in the last one.
parts_weight_config <- function(sex = NA, tails = "accumulate", by = "male", a = c(0.1, 0.2),
                                b = c(1, 1)) {
  data <- parts_sexed_data(sex)
  weights <- data$compositions[data$compositions$fleet == "a" & data$compositions$bin_lower <= 30, ]
  weights$type <- "weight"
  weights$bin_lower <- rep(c(0, 5, 8), length.out = nrow(weights))
  weights$bin_upper <- rep(c(5, 8, 12), length.out = nrow(weights))
  weights$count <- rep(c(5, 3, 2), length.out = nrow(weights))
  data$compositions <- rbind(data$compositions, weights)
  cfg <- parts_config(with_by(a = "small", length_weight = by), data = data)
  p <- cfg$parameters
  male <- p$version %in% "base_male"
  for (part in c("a", "b")) {
    k <- p$parameter == paste0("length_weight_", part)
    p$init[k] <- ifelse(male[k], get(part)[2], get(part)[1])
  }
  cfg$parameters <- p
  weight <- cfg$likelihood$component == "weight_composition"
  cfg$likelihood$tails[weight] <- tails
  cfg
}
# The part of each length bin that is in each bin of the sample. 50 cm is 5 for females; for
# males it is 25 cm, the middle of a length bin. Fish of more than 12 are males above 60 cm.
parts_weight_bins <- function(tails = "accumulate") {
  female <- rbind(c(1, 1, 1, 1, 0, 0, 0, 0, 0), c(0, 0, 0, 0, 1, 1, 1, 0, 0),
                  c(0, 0, 0, 0, 0, 0, 0, 1, 1))
  male <- rbind(c(1, 0.5, 0, 0, 0, 0, 0, 0, 0), c(0, 0.5, 1, 0, 0, 0, 0, 0, 0),
                c(0, 0, 0, 1, 1, 1, 1, 1, 1))
  if (tails == "truncate") male[3, 6:9] <- 0
  list(female, female, male, male)
}

test_that("weight samples: each partition's lengths go to the bins by its own relationship", {
  parts_register()
  by <- with_by(a = "small", length_weight = "male")
  values <- parts_values(by)
  values$lw_a <- c(0.1, 0.1, 0.2, 0.2)
  values$lw_b <- rep(1, 4)
  for (tails in c("accumulate", "truncate")) for (sex in list(NA, c("female", "male", NA))) {
    e <- parts_inputs(parts_weight_config(sex, tails), values)
    e$parameters$log_B0 <- log(parts_B0)
    expect_identical(e$not_run, character())
    scheme <- Filter(function(x) x$type == "weight", e$schemes)
    # One scheme for all samples, with one set of bins and a matrix for each relationship.
    expect_length(scheme, 1L)
    expect_equal(scheme[[1]]$edges, c(0, 5, 8, 12))
    bins <- parts_weight_bins(tails)
    expect_equal(scheme[[1]]$rebin, list(list(partitions = 1:2, value = bins[[1]]),
                                         list(partitions = 3:4, value = bins[[3]])),
                 tolerance = 1e-12)
    r <- parts_reference(values, parts_B0)
    parts_expect_equal(e, r, paste(tails, sex[1]), bins = bins)
    # The observed counts do not depend on the relationships.
    k <- which(e$composition_records$type == "weight")
    for (i in k) {
      r <- e$composition_records[i, ]
      expect_equal(e$comp_obs[r$obs_start:r$obs_end] / r$n, c(0.5, 0.3, 0.2), tolerance = 1e-7)
    }
  }
})

test_that("weight samples: relationships that differ in their power", {
  parts_register()
  by <- with_by(a = "small", length_weight = "male")
  a <- c(12 / 100^2.8, 20 / 100^3.2)
  b <- c(2.8, 3.2)
  values <- parts_values(by)
  values$lw_a <- a[c(1, 1, 2, 2)]
  values$lw_b <- b[c(1, 1, 2, 2)]
  # The part of a length bin in each bin of the sample: the weights of its fish are even
  # between those at its edges. The end bins take the fish outside.
  low <- c(-Inf, 5, 8)
  high <- c(5, 8, Inf)
  bins <- lapply(1:4, function(p) {
    out <- matrix(0, 3, 9)
    for (l in 1:9) for (k in 1:3) {
      from <- values$lw_a[p] * (10 * l)^values$lw_b[p]
      to <- values$lw_a[p] * (10 * l + 10)^values$lw_b[p]
      out[k, l] <- max(0, min(to, high[k]) - max(from, low[k])) / (to - from)
    }
    out
  })
  expect_true(all(abs(colSums(bins[[3]]) - 1) < 1e-12))
  for (sex in list(NA, c("female", "male", NA))) {
    e <- parts_inputs(parts_weight_config(sex, a = a, b = b), values)
    e$parameters$log_B0 <- log(parts_B0)
    parts_expect_equal(e, parts_reference(values, parts_B0), "power", bins = bins)
  }
})

test_that("weight samples: the size range is that of the sample's bins for every partition", {
  parts_register()
  by <- with_by(a = "small", length_weight = "male")
  values <- parts_values(by)
  values$lw_a <- c(0.1, 0.1, 0.2, 0.2)
  values$lw_b <- rep(1, 4)
  cfg <- parts_weight_config()
  cfg$likelihood$min_size[cfg$likelihood$component == "weight_composition"] <- 5
  e <- parts_inputs(cfg, values)
  e$parameters$log_B0 <- log(parts_B0)
  bins <- lapply(parts_weight_bins(), function(b) rbind(b[1, ] + b[2, ], b[3, ]))
  scheme <- Filter(function(x) x$type == "weight", e$schemes)[[1]]
  expect_equal(scheme$edges, c(5, 8, 12))
  parts_expect_equal(e, parts_reference(values, parts_B0), bins = bins)
})

test_that("weight samples: one matrix when partitions share the relationship", {
  e <- .opal_engine_inputs(parts_weight_config(by = NULL))
  scheme <- Filter(function(x) x$type == "weight", e$schemes)[[1]]
  expect_equal(scheme$rebin, parts_weight_bins()[[1]], tolerance = 1e-12)
  # Length samples have one whatever the relationships.
  e <- .opal_engine_inputs(parts_weight_config())
  scheme <- Filter(function(x) x$type == "length", e$schemes)[[1]]
  expect_equal(scheme$rebin, diag(9))
})

test_that("weight samples with a relationship that changes over the steps stop", {
  cfg <- parts_weight_config()
  row <- cfg$version_map[cfg$version_map$quantity == "length_weight" &
                           cfg$version_map$group == "male", ]
  row$step <- 4L
  row$version <- "base"
  cfg$version_map <- rbind(cfg$version_map, row)
  e <- .opal_engine_inputs(cfg)
  changes <- "weight compositions with a length-weight relationship that changes over the steps"
  expect_identical(e$not_run, changes)
  # The table `biology` says so too; the error names it once.
  expect_identical(.opal_engine_tables_not_run(e), changes)
  once <- paste0("does not run ", changes, ".")
  expect_error(.opal_engine(e$parameters, e), once, fixed = TRUE)
  e$not_run <- character()
  expect_error(.opal_engine(e$parameters, e), once, fixed = TRUE)
  # Without weight samples nothing is made for all steps at once.
  cfg$data$compositions <- cfg$data$compositions[cfg$data$compositions$type == "length", ]
  expect_identical(.opal_engine_inputs(cfg)$not_run, character())
})

test_that("rebinning by partition in the batched prediction, on numbers and on the tape", {
  set.seed(302)
  random <- function(n, m = 1L) matrix(stats::runif(n * m), n, m)
  A <- list(random(4, 3), random(4, 3))
  K <- list(random(5, 4), random(5, 4))
  s <- list(stats::runif(5), stats::runif(5))
  R <- list(random(2, 5), random(2, 5), random(3, 5))
  piece <- function(partitions, value) list(partitions = partitions, value = value)
  # Keys {1, 2} and {3}; accumulator 1 has curves {1} and {2, 3}, 2 none; matrices {1, 3} and {2},
  # and one for all.
  keys <- function(z) list(list(piece(1:2, K[[1]] * z), piece(3L, K[[2]] * z)))
  curves <- function(z) list(list(piece(1L, s[[1]] * z), piece(2:3, s[[2]] * z)), NULL)
  schemes <- list(list(rebin = list(piece(c(1L, 3L), R[[1]]), piece(2L, R[[2]]))),
                  list(rebin = R[[3]]))
  covered <- list(1:3, 2:3, 1L)
  wanted <- data.frame(accumulator = c(1, 2, 1, 2, 1, 2, 1, 2),
                       partition_set = c(1, 1, 2, 2, 3, 3, 1, 2), biology = 1,
                       scheme = c(1, 1, 1, 1, 1, 1, 2, 2))
  plain <- unlist(lapply(seq_len(nrow(wanted)), function(i) {
    j <- wanted$accumulator[i]
    y <- 0
    for (p in covered[[wanted$partition_set[i]]]) {
      caught <- drop(K[[c(1, 1, 2)[p]]] %*% A[[j]][, p])
      if (j == 1) caught <- caught * s[[c(1, 2, 2)[p]]]
      y <- y + drop(R[[if (wanted$scheme[i] == 2) 3 else c(1, 2, 1)[p]]] %*% caught)
    }
    y
  }))
  binned <- function(z, taped_key) {
    "c" <- RTMB::ADoverload("c")
    do.call(c, .opal_composition_binned(wanted, lapply(A, `*`, z), keys(if (taped_key) z else 1),
                                        schemes, curves(z), covered))
  }
  expect_equal(binned(1, TRUE), plain, tolerance = 1e-14)
  for (taped_key in c(FALSE, TRUE)) {
    tape <- RTMB::MakeTape(function(z) binned(z, taped_key), 1)
    power <- rep(1 + (wanted$accumulator == 1) + taped_key, c(2, 2, 2, 2, 2, 2, 3, 3))
    expect_equal(tape(2), 2^power * plain, tolerance = 1e-13)
    expect_equal(drop(tape$jacobian(2)), power * 2^(power - 1) * plain, tolerance = 1e-13)
  }
})

# What the engine does not run ---------------------------------------------------------------

test_that("the engine stops on tables that it would read wrongly", {
  e <- .opal_engine_inputs(parts_config(with_by(a = "female")))
  stops <- function(e, message) {
    expect_error(.opal_engine(e$parameters, e), message, fixed = TRUE)
    expect_error(.opal_engine_object(e, .opal_engine_objective), message, fixed = TRUE)
  }
  expect_no_error(.opal_engine_check(e))
  change <- function(table, column, value, row = 1L) {
    e[[table]][[column]][row] <- value
    e
  }
  run <- "internal: the engine does not run"
  x <- e
  x$partitions$area <- rep(c("n", "s"), each = 2)
  stops(x, paste(run, "several areas."))
  # Selectivity at length times that at age is of stage 5.
  stops(change("selectivity", "at_age", e$selectivity$at_age[3]),
        paste(run, "selectivity at length and at age together."))
  x <- change("selectivity", "at_length", NA)
  x$selectivity$at_age[1] <- e$selectivity$at_age[3]
  stops(x, paste(run, "a fleet with selectivity at length for some partitions and at age for",
                 "others."))
  x <- e
  x$version_index$version[x$version_index$quantity == "catchability"][2] <- 99L
  stops(x, paste(run, "versions of catchability by partition."))
  # Versions that part after step 1, for some partitions only.
  later <- function(quantity) {
    row <- e$version_index[e$version_index$quantity == quantity & e$version_index$partition == 3, ]
    row$from_step <- 3L
    row$version <- 99L
    replace(e, "version_index", list(rbind(e$version_index, row)))
  }
  # A partition without a version.
  lost <- function(quantity) {
    gone <- e$version_index$quantity == quantity & e$version_index$partition == 3
    replace(e, "version_index", list(e$version_index[!gone, ]))
  }
  stops(lost("catchability"), paste(run, "versions of catchability by partition."))
  stops(lost("stock_recruit"), paste(run, "versions of the stock-recruit curve by partition."))
  stops(later("catchability"), paste(run, "versions of catchability by partition."))
  stops(later("stock_recruit"), paste(run, "versions of the stock-recruit curve by partition."))
  x <- e
  x$versions <- rbind(x$versions, x$versions[x$versions$quantity == "stock_recruit", ])
  stops(x, paste(run, "several versions of the stock-recruit curve."))
  x <- e
  x$version_values <- rbind(x$version_values, x$version_values[4, ])
  stops(x, paste(run, "values of a version for a partition group."))
  x <- e
  x$options$initial_state <- "free"
  stops(x, paste(run, "initial states other than the equilibrium."))
  # What the builder has found, together with these.
  x$not_run <- "movement"
  stops(x, paste(run, "movement and initial states other than the equilibrium."))

  # Sets of partitions.
  all <- 1L
  stops(change("selectivity", "partition_set", all),
        "internal: partition 3 has two rows of `selectivity` 1.")
  stops(change("biology", "partition_set", all),
        "internal: partition 2 has two rows of `biology` 1.")
  x <- e
  x$biology <- x$biology[-2, ]
  stops(x, "internal: partition 2 has no row of `biology` 1.")
  x <- e
  x$selectivity$at_length[1:2] <- x$selectivity$at_length[1]
  stops(x, "internal: two rows of `selectivity` 1 have the same versions.")
})

test_that("removals of one accumulator with different selectivity stop, and schemes with gaps", {
  stops <- function(e, message) {
    expect_error(.opal_engine(e$parameters, e), message, fixed = TRUE)
  }
  cfg <- parts_config()
  cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- "catch_weighted"
  e <- .opal_engine_inputs(cfg)
  # Those of fleet b, at age, now add to the accumulator of fleet a, at length.
  at <- e$removals$accumulator[1:2]
  e$removals$accumulator[2] <- at[1]
  stops(e, paste0("internal: the removals of accumulator ", at[1],
                  " have different selectivity versions."))
  # Without a curve at length in the numbers at age, all are numbers after selectivity.
  e$options$length_within_age <- "average"
  expect_no_error(.opal_engine(e$parameters, e))

  e <- .opal_engine_inputs(parts_weight_config())
  s <- which(vapply(e$schemes, function(x) is.list(x$rebin), NA))
  covers <- paste0("internal: the matrices of `schemes` ", s, " do not have every partition once.")
  change <- function(rebin) {
    e$schemes[[s]]$rebin <- rebin
    e
  }
  rebin <- e$schemes[[s]]$rebin
  stops(change(rebin[1]), covers)
  stops(change(rebin[c(1, 2, 2)]), covers)
  other <- rebin
  other[[2]]$partitions <- 3:5
  stops(change(other), covers)
  other[[2]]$partitions <- integer()
  stops(change(other), covers)
  expect_no_error(.opal_engine_check(change(rev(rebin))))
  for (number in c(9L, NA)) {
    x <- e
    x$composition_records$scheme[3] <- number
    stops(x, paste0("internal: `composition_records` names `schemes` ", number,
                    ", which has no entry."))
  }
})

test_that("a set that is none stops, for every table that names one", {
  stops <- function(e, message) {
    expect_error(.opal_engine(e$parameters, e), message, fixed = TRUE)
  }
  several <- .opal_engine_inputs(parts_config(with_by(a = "female")))
  one <- .opal_engine_inputs(engine_config())
  no_numbers <- "` has no column `partition_set` of numbers."
  for (e in list(several, one)) {
    n <- length(e$partition_sets) + 1L
    for (table in c("biology", "selectivity", "composition_records", "settlement")) {
      # `set` is added to the sets of partitions, and the last row of the table names `number`.
      with_set <- function(number, set = 1L) {
        e$partition_sets <- c(e$partition_sets, list(other = set))
        e[[table]]$partition_set[nrow(e[[table]])] <- number
        e
      }
      row <- paste0("internal: a row of `", table, "` has the `partition_set` ")
      stops(with_set(NA), paste0(row, "NA."))
      stops(with_set(0L), paste0(row, "0, which `partition_sets` does not have."))
      stops(with_set(99L), paste0(row, "99, which `partition_sets` does not have."))
      stops(with_set("1"), paste0("internal: `", table, no_numbers))
      without <- e
      without[[table]]$partition_set <- NULL
      stops(without, paste0("internal: `", table, no_numbers))
      stops(with_set(n, integer()), paste0(row, n, ", which has no partition."))
      stops(with_set(n, c(1L, 5L)),
            paste0(row, n, ", which has a partition that the model does not have."))
      stops(with_set(n, 0L),
            paste0(row, n, ", which has a partition that the model does not have."))
    }
  }
})

test_that("a number that has no row stops, for every table that names one", {
  stops <- function(e, message) {
    expect_error(.opal_engine(e$parameters, e), message, fixed = TRUE)
  }
  for (e in list(.opal_engine_inputs(parts_config(with_by(a = "female"))),
                 .opal_engine_inputs(engine_quiet(initial_state(engine_config(),
                                                                initial_f = c(a = 0.1)))))) {
    expect_no_error(.opal_engine_check(e))
    names_it <- function(by, column, value, row = nrow(e[[by]])) {
      e[[by]][[column]][row] <- value
      stops(e, sprintf("internal: `%s` names `%s` %s, which has no row.", by, column, value))
    }
    for (value in c(9L, NA)) {
      for (by in c("removals", "index_records", "accumulators", "initial_removals")) {
        names_it(by, "selectivity", value)
      }
      names_it("composition_records", "biology", value)
      for (kind in c("spawning", "index", "snapshot", "removal", "survival")) {
        names_it("events", "biology", value, which(e$events$kind == kind)[2])
      }
    }
    # NA, and the version of another quantity.
    for (value in c(NA, e$versions$version[e$versions$quantity == "growth"][1])) {
      x <- e
      x$index_records$catchability[2] <- value
      stops(x, sprintf(paste("internal: `index_records` names the version %s of catchability,",
                             "which `versions` does not have."), value))
    }
    # A table that is not there.
    x <- e
    x$selectivity <- NULL
    stops(x, "internal: `removals` names `selectivity` 1, which has no row.")
    x <- e
    x$biology <- NULL
    stops(x, "internal: `events` names `biology` 1, which has no row.")
    # NA has a meaning in events without biology and in catch-weighted accumulators.
    expect_true(anyNA(e$events$biology))
  }
  cfg <- parts_config()
  cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- "catch_weighted"
  e <- .opal_engine_inputs(cfg)
  expect_true(all(is.na(e$accumulators$selectivity)))
  expect_no_error(.opal_engine_check(e))
})

test_that("a sample of fish that its fleet does not take stops", {
  parts_register()
  by <- with_by(a = c("female", "male"))
  # `e` with fleet a fishing females only.
  females <- function(e) {
    number <- unique(e$removals$selectivity[e$removals$fleet == "a"])
    male <- match("male", names(e$partition_sets))
    e$selectivity <- e$selectivity[!(e$selectivity$selectivity == number &
                                       e$selectivity$partition_set == male), ]
    e
  }
  model <- function(sex, form = "auto") {
    cfg <- parts_config(by, data = parts_sexed_data(sex))
    cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- form
    e <- parts_inputs(cfg, parts_values(by))
    e$parameters$log_B0 <- log(parts_B0)
    e
  }
  message <- paste("internal: a composition sample covers the partitions \"male\", none of which",
                   "its fleet 'a' fishes.")
  for (form in c("auto", "catch_weighted")) {
    e <- model("male", form)
    expect_no_error(.opal_engine(e$parameters, e))
    e <- females(e)
    expect_error(.opal_engine(e$parameters, e), message, fixed = TRUE)
    # A set without a name: the numbers of its partitions.
    unnamed <- sub('"male"', "3, 4", message, fixed = TRUE)
    names(e$partition_sets)[names(e$partition_sets) == "male"] <- ""
    expect_error(.opal_engine(e$parameters, e), unnamed, fixed = TRUE)
    names(e$partition_sets) <- NULL
    expect_error(.opal_engine(e$parameters, e), unnamed, fixed = TRUE)
    # Samples of the fish that it does take.
    e <- females(model("female", form))
    expect_no_error(.opal_engine(e$parameters, e))
  }
  # A catch-weighted accumulator that no catch adds to stays 0 (R18): nothing to compare.
  e <- females(model("male", "catch_weighted"))
  e$removals$accumulator[] <- NA
  expect_no_error(.opal_engine_check(e))
  # One such sample among others is enough.
  e <- females(model(c("female", NA, "female", NA, "male")))
  expect_error(.opal_engine(e$parameters, e), message, fixed = TRUE)
  # Of a sample of both sexes the fleet takes some: it runs, and is compared with those.
  e <- females(model(c("female", NA)))
  parts_expect_equal(e, parts_reference(parts_values(by), parts_B0,
                                        fished = list(a = 1:2, b = 1:4)), "females")
})

test_that("the builder stops when a number of `selectivity` leaves a partition out", {
  build <- .opal_engine_combinations
  testthat::local_mocked_bindings(.opal_engine_combinations = function(used, partition_sets) {
    x <- build(used, partition_sets)
    if (!("at_length" %in% names(used))) return(x)
    keep <- -length(x$number)
    list(partition_sets = x$partition_sets, number = x$number[keep],
         partition_set = x$partition_set[keep], versions = lapply(x$versions, `[`, keep))
  }, .package = "opal")
  cfg <- parts_config(with_by(b = "male"))
  expect_error(.opal_engine_inputs(cfg), "internal: partition 3 has no row of `selectivity` 2.",
               fixed = TRUE)
})

test_that("the builder names what a configuration asks for and the tables do not carry", {
  cfg <- parts_config()
  # What the builder lists, which the engine stops on.
  not_run <- function(cfg) {
    e <- engine_quiet(.opal_engine_inputs(cfg))
    for (text in e$not_run) expect_error(.opal_engine(e$parameters, e), text, fixed = TRUE)
    e$not_run
  }
  expect_identical(not_run(cfg), character())
  expect_identical(not_run(engine_config()), character())
  edit <- function(table, column, value, row = 1L) {
    cfg[[table]][[column]][row] <- value
    cfg
  }
  add <- function(table, ...) {
    row <- cfg[[table]][1L, ]
    given <- list(...)
    row[names(given)] <- given
    cfg[[table]] <- rbind(cfg[[table]], row)
    cfg
  }
  expect_identical(not_run(add("timing", process = "movement")), "movement")
  spawning <- cfg$timing$process == "spawning"
  expect_identical(not_run(edit("timing", "fraction", 0.5, spawning)),
                   "spawning before the end of the step")
  shares <- "spawning shares by partition, or several spawning pools"
  expect_identical(not_run(edit("spawning", "group", "female")), shares)
  expect_identical(not_run(edit("spawning", "share", 0.5)), shares)
  expect_identical(not_run(add("spawning", pool = "other")), shares)
  expect_identical(not_run(edit("spawning", "output", "mature_biomass")),
                   "spawning output other than the spawning potential")
  settlements <- "several settlements in a step, by time or by partition group"
  expect_identical(not_run(add("recruitment", pool = "other")), settlements)
  expect_identical(not_run(recruitment(cfg, group = c("female", "male"), share = c(0.6, 0.4))),
                   settlements)
  later <- "recruits that settle later than at the end of the step of their spawning"
  expect_identical(not_run(edit("recruitment", "delay", 1L)), later)
  expect_identical(not_run(edit("recruitment", "fraction", 0.5)), later)
  expect_identical(not_run(edit("recruitment", "deviations", "per_year")),
                   "recruitment deviations other than one per step")
  x <- cfg
  x$data$fleets$area <- c("n", "s")
  expect_identical(not_run(x), "fleets in areas")
  # A stock and fleets of one area, in any order; NA is the only area.
  x$partitions$area <- "n"
  for (area in list("n", c("n", NA), c(NA, "n"), NA_character_)) {
    x$data$fleets$area <- area
    expect_identical(not_run(x), character())
  }
  x$data$fleets$area <- c("n", "s")
  expect_identical(not_run(x), "fleets in areas")
  # A stock in several, of which the tables say so too.
  x$partitions$area <- c("n", "n", "s", "s")
  for (area in list(c("n", "s"), c("s", "n"), c(NA, "s"))) {
    x$data$fleets$area <- area
    expect_identical(not_run(x), "fleets in areas")
  }
  index <- cfg$timing$process == "index"
  expect_identical(not_run(edit("timing", "fraction_end", 0.8, index)),
                   "intervals of observations, spawning or movement")
  x <- edit("timing", "fraction", 0.5, cfg$timing$process == "index")
  expect_identical(not_run(x), character())
  expect_identical(not_run(engine_quiet(setting(x, "biology_timing", "interpolated"))),
                   "biology at the time of an event")
  expect_identical(not_run(add("version_map", month = 3L)), "versions within a step")
  expect_identical(not_run(add("version_map", step = 0L)), "versions of the initial cycle")
  expect_identical(not_run(edit("versions", "deviation", "iid")), "deviations of a version")
  expect_identical(not_run(edit("versions", "effect", "random")), "random effects of a version")
  expect_identical(not_run(add("likelihood", component = "initial_catch")),
                   "the likelihood of an initial catch")
  expect_identical(not_run(edit("likelihood", "group", "female")),
                   "likelihood rows of a partition group")
  expect_identical(not_run(add("version_map", quantity = "retention", target = "a")),
                   "the quantity 'retention'")
  expect_identical(not_run(edit("parameters", "group", "female",
                                cfg$parameters$parameter == "initial_f")),
                   "the parameter 'initial_f' of a partition group")
  expect_identical(not_run(edit("parameters", "estimate", TRUE,
                                cfg$parameters$parameter == "length_weight_a")),
                   "an estimate of the parameter 'length_weight_a'")
  expect_identical(not_run(edit("likelihood", "distribution", "dirichlet_multinomial_linear",
                                cfg$likelihood$component == "length_composition")),
                   "the composition distribution 'dirichlet_multinomial_linear'")
  for (name in names(.opal_reserved_parameters)) {
    spec <- .opal_reserved_parameters[[name]]
    expect_identical(not_run(add("parameters", parameter = name, quantity = spec$quantity[1])),
                     sprintf("the parameter '%s'", name))
  }
  # A spline with an option of its own.
  spline <- edit("versions", "form", "cubic_spline")
  row <- spline$parameters[1, ]
  row[c("quantity", "parameter", "version")] <-
    c("selectivity_length", "selectivity_constant_above", spline$versions$version[1])
  spline$parameters <- rbind(spline$parameters, row)
  expect_identical(spline$versions$quantity[1], "selectivity_length")
  expect_identical(not_run(spline), c("the selectivity_length form \"cubic_spline\"",
                                      "the parameter 'selectivity_constant_above'"))
  # What this engine would leave out without a word.
  expect_identical(not_run(add("likelihood", component = "age_composition")),
                   "the likelihood component 'age_composition'")
  expect_identical(not_run(add("parameters", parameter = "initial_depletion")),
                   "the parameter 'initial_depletion'")
  expect_identical(not_run(edit("versions", "form", "analytic",
                                cfg$versions$quantity == "catchability")),
                   "the catchability form \"analytic\"")
  outputs <- "outputs other than the default"
  expect_identical(not_run(edit("outputs", "by_partition", TRUE)), outputs)
  expect_identical(not_run(edit("outputs", "adreport", FALSE)), outputs)
  expect_identical(not_run(add("outputs", quantity = "numbers")), outputs)
  # The list goes with the inputs, and the engine stops on it.
  e <- .opal_engine_inputs(edit("spawning", "group", "female"))
  expect_error(.opal_engine(e$parameters, e), shares, fixed = TRUE)
})

test_that("values of a partition group stop, for every quantity", {
  growth <- function(group, index = 2L, cfg = parts_config(list())) {
    cfg$parameters <- rbind(cfg$parameters, .opal_parameter_rows(
      "growth", "growth_k_multiplier", 0.5, 1, version = "base", group = group, index = index,
      origin = "user"))
    .opal_engine_inputs(cfg)
  }
  of_group <- function(name) sprintf("the parameter '%s' of a partition group", name)
  e <- growth("female")
  expect_identical(e$not_run, of_group("growth_k_multiplier"))
  expect_error(.opal_engine(e$parameters, e), e$not_run, fixed = TRUE)
  expect_identical(growth("all")$not_run, character())
  # Each parameter that the model has, with its rows in turn of a group.
  cfg <- parts_config()
  used <- .opal_setup_in_use(cfg)$parameters
  for (name in unique(used$parameter)) {
    x <- cfg
    x$parameters$group[x$parameters$parameter == name] <- "female"
    expect_identical(.opal_engine_not_run(x), of_group(name))
  }
  # A group with every partition is all of them, but not beside a row for all.
  stock <- cfg
  stock$partition_groups <- rbind(stock$partition_groups, data.frame(
    group = "stock", partition = stock$partitions$partition, origin = "user"))
  stock$parameters$group[] <- "stock"
  e <- .opal_engine_inputs(stock)
  plain <- .opal_engine_inputs(cfg)
  expect_identical(e$not_run, character())
  expect_identical(.opal_engine_terms(e$parameters, e),
                   .opal_engine_terms(plain$parameters, plain))
  second <- stock$parameters[stock$parameters$parameter == "initial_f", ]
  second$group <- "all"
  stock$parameters <- rbind(stock$parameters, second)
  expect_identical(.opal_engine_not_run(stock), of_group("initial_f"))
  # Those of a version that nothing uses do not count.
  row <- cfg$parameters[cfg$parameters$quantity == "growth", ][1, ]
  row[c("version", "group")] <- c("unused", "female")
  cfg$parameters <- rbind(cfg$parameters, row)
  v <- cfg$versions[cfg$versions$quantity == "growth", ][1, ]
  v$version <- "unused"
  cfg$versions <- rbind(cfg$versions, v)
  expect_identical(.opal_engine_inputs(cfg)$not_run, character())
})

test_that("versions of catchability that part after step 1 stop", {
  cfg <- engine_quiet(vary(parts_config(), "catchability", "cpue", by = by_partitions("male")))
  vm <- cfg$version_map
  male <- which(vm$quantity == "catchability" & vm$group == "male")
  rows <- vm[rep(male, 3), ]
  rows$step <- 3:5
  cfg$version_map <- rbind(vm[-male, ], rows)
  e <- .opal_engine_inputs(cfg)
  expect_error(.opal_engine(e$parameters, e),
               "the engine does not run versions of catchability by partition.", fixed = TRUE)
})

test_that("the engine runs what is written out and changes nothing", {
  # opal_setup() makes each of these models, so the engine may not refuse one.
  same <- function(cfg, plain) {
    expect_no_error(engine_quiet(opal_setup(cfg)))
    e <- .opal_engine_inputs(cfg)
    expect_identical(e$not_run, character())
    expect_identical(.opal_engine_terms(e$parameters, e), plain)
  }
  for (preset in c("default", "legacy")) {
    cfg <- engine_config(preset = preset)
    e <- .opal_engine_inputs(cfg)
    plain <- .opal_engine_terms(e$parameters, e)
    add <- function(cfg, table, row, ...) {
      row <- cfg[[table]][row, ]
      given <- list(...)
      row[names(given)] <- given
      cfg[[table]] <- rbind(cfg[[table]], row)
      cfg
    }
    # A version of retention that keeps every fish (test C10 of test-opal-setup.R).
    keep_all <- add(cfg, "versions", 1L, quantity = "retention", version = "keep_all",
                    form = "none", basis = NA_character_)
    same(keep_all, plain)
    keep_all <- add(keep_all, "version_map", 1L, quantity = "retention", target = "a",
                    version = "keep_all")
    same(keep_all, plain)
    # One more version, not of form "none", is a quantity to run.
    logistic <- add(keep_all, "versions", 1L, quantity = "retention", version = "large")
    logistic <- add(logistic, "version_map", 1L, quantity = "retention", target = "b",
                    version = "large")
    expect_identical(.opal_engine_not_run(logistic), "the quantity 'retention'")
    # A group that has every partition.
    stock <- add(cfg, "partition_groups", 1L, group = "stock")
    stock$spawning$group <- "stock"
    same(stock, plain)
    stock <- add(cfg, "partition_groups", 1L, group = "stock")
    stock$version_map$group[] <- "stock"
    same(stock, plain)
    # The version of every step once more for one step.
    for (row in seq_len(nrow(cfg$version_map))) {
      same(add(cfg, "version_map", row, step = 2L), plain)
    }
  }
})

test_that("Opakapaka with a version of retention that does nothing runs", {
  cfg <- setup_legacy_config("opakapaka")
  fleet <- cfg$data$fleets$fleet[1]
  keep_all <- cfg
  keep_all$versions <- rbind(cfg$versions, data.frame(
    quantity = "retention", version = "keep_all", form = "none", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user"))
  row <- cfg$version_map[1, ]
  row[c("quantity", "target", "version")] <- list("retention", fleet, "keep_all")
  row$step <- NA_integer_
  keep_all$version_map <- rbind(cfg$version_map, row)
  expect_no_error(setup_quiet(keep_all))
  e <- .opal_engine_inputs(cfg)
  x <- .opal_engine_inputs(keep_all)
  expect_identical(.opal_engine_terms(x$parameters, x), .opal_engine_terms(e$parameters, e))
})

# An object of a model with four partitions, from a setup written by hand: opal_setup() refuses
# such models until stage 11a.
parts_object <- function(cfg, inputs) {
  engine_quiet(opal_obj(structure(
    list(config = cfg, engine_inputs = inputs, messages = list(), engine = "event_walk"),
    class = "opal_setup")))
}

test_that("an object with four partitions is built, saved and read with the engine's numbers", {
  parts_register()
  cfg <- engine_quiet(initial_state(parts_config(), initial_f = c(a = 0.1, b = 0)))
  expect_error(engine_quiet(opal_setup(cfg, engine = "event_walk")),
               class = "opal_stage_sex")
  e <- engine_quiet(.opal_engine_inputs(cfg))
  x <- opal_build(parts_object(cfg, e))
  value <- opal_rtmb(x)$fn()
  gradient <- opal_rtmb(x)$gr()
  direct <- .opal_engine_object(e, .opal_engine_objective, silent = TRUE)
  expect_identical(value, direct$fn())
  expect_identical(gradient, direct$gr())
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  y <- opal_read(file, rebuild = TRUE)
  expect_identical(y$engine_inputs, x$engine_inputs)
  expect_identical(opal_rtmb(y)$fn(), value)
  expect_identical(opal_rtmb(y)$gr(), gradient)
})

test_that("an object of a model that the engine does not run has no tape", {
  parts_register()
  cfg <- engine_quiet(initial_state(parts_config(), initial_f = c(a = 0.1, b = 0)))
  # Something that the tables do not hold.
  cfg$recruitment$delay <- 1L
  x <- parts_object(cfg, engine_quiet(.opal_engine_inputs(cfg)))
  expect_error(opal_build(x), paste("internal: the engine does not run recruits that settle",
                                    "later than at the end of the step of their spawning"))
})

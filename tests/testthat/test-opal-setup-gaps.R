# The gaps in opal_setup()'s checks closed by #427: a missing theta row, a second set of
# parameter rows, duplicated timing rows, length-weight values of 0 or below, names the
# engine cannot sort, and observed bins narrower than the model's.

gaps_quiet <- function(x) suppressMessages(suppressWarnings(x))

# The messages and warnings of a setup.
gaps_said <- function(cfg, engine = "0.2.0") gaps_quiet(opal_setup(cfg, engine = engine))$messages

# The problems opal_setup() stops with, or none.
gaps_problems <- function(cfg, engine = "0.2.0") {
  e <- tryCatch({
    gaps_quiet(opal_setup(cfg, engine = engine))
    NULL
  }, opal_setup_errors = function(e) e)
  if (is.null(e)) return(data.frame(id = character(), text = character()))
  structure(e$problems, phase = e$phase)
}

# One problem, with this id, in this phase, on both engines.
expect_one_problem <- function(cfg, id, phase, text = NULL) {
  for (engine in c("0.2.0", "event_walk")) {
    p <- gaps_problems(cfg, engine)
    expect_identical(p$id, id, info = engine)
    expect_identical(attr(p, "phase"), phase, info = engine)
    for (t in text) expect_match(p$text, t, fixed = TRUE, info = engine)
  }
  invisible(p)
}

# A default-preset model: two fleets, Dirichlet-multinomial length compositions.
gaps_config <- function(...) engine_config(...)

# Weight compositions beside the length ones, in bins of `edges` kg; only the new engine
# builds such a model under the default preset.
gaps_weight_config <- function(edges) {
  data <- engine_data()
  comps <- data$compositions
  n <- length(edges) - 1L
  weight <- expand.grid(bin = seq_len(n), year = 2001:2005, stringsAsFactors = FALSE)
  weight <- data.frame(fleet = "a", type = "weight", year = weight$year, month = NA_integer_,
                       bin_lower = edges[weight$bin], bin_upper = edges[weight$bin + 1L],
                       count = 5)
  data <- gaps_quiet(opal_data(
    fleets = data$fleets, catch = data$catch, indices = data$indices,
    compositions = rbind(comps[names(weight)], weight)))
  engine_config(data = data)
}

# `from` replaced by `to` wherever it is a name in a configuration.
gaps_rename <- function(x, from, to) {
  if (is.character(x)) {
    x[x %in% from] <- to
    x
  } else if (is.list(x)) {
    kept <- attributes(x)
    x <- lapply(unclass(x), gaps_rename, from, to)
    attributes(x) <- kept
    x
  } else {
    x
  }
}

# The commands a message gives, run on `cfg` one at a time.
gaps_run_advice <- function(cfg, text) {
  commands <- regmatches(text, gregexpr("cfg <- weights\\((?:[^()]|\\([^()]*\\))*\\)", text,
                                        perl = TRUE))[[1]]
  lapply(commands, function(command) {
    env <- list2env(list(cfg = cfg), parent = asNamespace("opal"))
    gaps_quiet(eval(parse(text = command), env))
    env$cfg
  })
}

gaps_run <- function(cfg, command) {
  env <- list2env(list(cfg = cfg), parent = asNamespace("opal"))
  gaps_quiet(eval(parse(text = command), env))
  env$cfg
}

# The calls a message gives to write the theta rows (not the multinomial's), run in order.
gaps_run_theta_calls <- function(cfg, text) {
  call <- "cfg <- (weights|parameter_values)\\((?:[^()]|\\([^()]*\\))*\\)"
  calls <- regmatches(text, gregexpr(call, text, perl = TRUE))[[1]]
  Reduce(gaps_run, calls[!grepl("\"multinomial\")", calls, fixed = TRUE)], cfg)
}

theta <- function(cfg, fleet = c("a", "b")) {
  which(cfg$parameters$parameter == "length_comp_theta" & cfg$parameters$target %in% fleet)
}

test_that("a Dirichlet fleet without its theta row is refused, with commands that repair it", {
  cfg <- gaps_config()
  full <- gaps_quiet(opal_setup(cfg))
  one <- cfg
  one$parameters <- one$parameters[-theta(cfg, "b"), ]
  p <- expect_one_problem(one, "setup_dispersion_missing", "counts",
                          c("length_composition of 'b' is \"dirichlet_multinomial\"",
                            "Add the row with", "target = \"b\""))
  expect_error(gaps_quiet(opal_setup(one)), class = "opal_setup_dispersion_missing")
  # The default preset's row is estimated with its prior: one call, on a line of its own.
  expect_match(p$text[1], "with:\n    cfg <- weights(", fixed = TRUE)
  expect_no_match(p$text, "parameter_values|without a prior")
  expect_match(p$text[1], "removes the theta rows of these compositions", fixed = TRUE)
  # On the new engine the multinomial is for that fleet alone.
  alone <- gaps_run_advice(one, p$text)[[2]]$likelihood
  expect_identical(alone$distribution[alone$component == "length_composition"],
                   c("dirichlet_multinomial", "multinomial"))
  repaired <- gaps_run_advice(one, gaps_problems(one)$text)
  expect_length(repaired, 2L)
  # The first writes the row again, estimated: the model as it was.
  again <- gaps_quiet(opal_setup(repaired[[1]]))
  expect_identical(again$inputs$map, full$inputs$map)
  expect_identical(again$inputs$parameters, full$inputs$parameters)
  # The second takes the multinomial, for every fleet.
  multinomial <- repaired[[2]]$likelihood
  expect_identical(unique(multinomial$distribution[multinomial$component ==
                                                     "length_composition"]), "multinomial")
  expect_s3_class(gaps_quiet(opal_setup(repaired[[2]])), "opal_setup")

  # Every row gone: the command names no target.
  none <- cfg
  none$parameters <- none$parameters[-theta(cfg), ]
  p <- expect_one_problem(none, "setup_dispersion_missing", "counts",
                          c("of 'a' and 'b'", "Add the rows with",
                            "weights(cfg, \"length_composition\", distribution = \"dirichlet_mul"))
  for (x in gaps_run_advice(none, p$text)) expect_s3_class(gaps_quiet(opal_setup(x)), "opal_setup")

  # Two of three fleets: both are named in one command.
  three <- gaps_config(data = engine_data(fleets = c("a", "b", "c")))
  three$parameters <- three$parameters[-theta(three, c("a", "c")), ]
  p <- expect_one_problem(three, "setup_dispersion_missing", "counts",
                          "target = c(\"a\", \"c\")")
  expect_s3_class(gaps_quiet(opal_setup(gaps_run_advice(three, p$text)[[1]])), "opal_setup")

  # The Dirichlet needs it too.
  dirichlet <- gaps_quiet(weights(one, "length_composition", distribution = "dirichlet"))
  dirichlet$parameters <- dirichlet$parameters[-theta(dirichlet, "b"), ]
  p <- expect_one_problem(dirichlet, "setup_dispersion_missing", "counts",
                          "distribution = \"dirichlet\")")
  expect_s3_class(gaps_quiet(opal_setup(gaps_run_advice(dirichlet, p$text)[[1]])), "opal_setup")
})

test_that("no theta row is asked of a fleet that needs none", {
  cfg <- gaps_config()
  cfg$parameters <- cfg$parameters[-theta(cfg, "b"), ]
  unused <- cfg
  unused$likelihood$use[unused$likelihood$target %in% "b" &
                          unused$likelihood$component == "length_composition"] <- FALSE
  expect_identical(nrow(gaps_problems(unused)), 0L)
  multinomial <- cfg
  multinomial$likelihood$distribution[multinomial$likelihood$component ==
                                        "length_composition"] <- "multinomial"
  expect_identical(nrow(gaps_problems(multinomial)), 0L)
  # All of the fleet's samples lie before the model years.
  data <- engine_data()
  outside <- data$compositions$fleet == "b"
  data$compositions$year[outside] <- data$compositions$year[outside] - 20L
  before <- gaps_config(data = gaps_quiet(opal_data(data)), first_year = 2001)
  before$parameters <- before$parameters[-theta(before, "b"), ]
  expect_identical(nrow(gaps_problems(before)), 0L)
})

test_that("weight compositions ask for their own theta row", {
  cfg <- gaps_weight_config(c(0, 1, 2, 4, 12))
  i <- which(cfg$parameters$parameter == "weight_comp_theta")
  expect_length(i, 1L)
  cfg$parameters <- cfg$parameters[-i, ]
  p <- gaps_problems(cfg, "event_walk")
  expect_identical(p$id, "setup_dispersion_missing")
  expect_match(p$text, "weight_composition of 'a'.*'weight_comp_theta'")
  repaired <- gaps_run_advice(cfg, p$text)[[1]]
  expect_s3_class(gaps_quiet(opal_setup(repaired, engine = "event_walk")), "opal_setup")
})

test_that("an import without theta values is refused and told what its source lacks", {
  src <- setup_legacy_sources()$opakapaka
  src$data$lf_switch <- 3L
  import <- function(x) gaps_quiet(opal_from_legacy(x$data, x$calendar, x$parameters, x$map))
  src$parameters$log_lf_tau <- rep(0, src$data$n_fishery)
  src$map$log_lf_tau <- factor(seq_len(src$data$n_fishery))
  cfg <- import(src)
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "length_comp_theta", ]
  p <- gaps_problems(cfg)
  expect_identical(p$id, "setup_dispersion_missing")
  expect_no_match(p$text, "log_lf_tau", fixed = TRUE)
  src$parameters$log_lf_tau <- src$map$log_lf_tau <- NULL
  cfg <- import(src)
  p <- gaps_problems(cfg)
  expect_identical(p$id, "setup_dispersion_missing")
  expect_match(p$text, "imported from has no log_lf_tau.", fixed = TRUE)
  # The legacy preset adds rows fixed, so the advice also frees them.
  expect_match(p$text, "estimate = TRUE", fixed = TRUE)
  expect_match(p$text, "estimated from 1 without a prior (estimate = FALSE holds it)",
               fixed = TRUE)
  repaired <- gaps_run_theta_calls(cfg, p$text)
  rows <- repaired$parameters[repaired$parameters$parameter == "length_comp_theta", ]
  expect_true(all(rows$estimate))
  expect_identical(nrow(gaps_problems(repaired)), 0L)
})

test_that("the call for one fleet leaves every other value as it was", {
  for (preset in c("default", "legacy")) {
    cfg <- gaps_config(preset = preset)
    if (preset == "legacy") {
      cfg <- gaps_quiet(weights(cfg, "length_composition",
                                distribution = "dirichlet_multinomial"))
    }
    cfg <- gaps_quiet(weights(cfg, "length_composition", lambda = c(a = 3, b = 2), var_adjust = 4,
                              n_cap = 50))
    cfg <- gaps_quiet(parameter_values(cfg, "length_comp_theta", target = "a", init = 2,
                                       lower = 0.1, upper = 30, estimate = FALSE))
    cfg <- gaps_quiet(priors(cfg, "length_comp_theta", target = "a", prior = "lognormal",
                             par1 = 0.5, par2 = 1))
    one <- cfg
    one$parameters <- one$parameters[-theta(cfg, "b"), ]
    p <- gaps_problems(one)
    expect_identical(p$id, "setup_dispersion_missing", info = preset)
    repaired <- gaps_run_theta_calls(one, p$text)
    expect_identical(repaired$likelihood, cfg$likelihood, info = preset)
    expect_identical(repaired$data, cfg$data, info = preset)
    expect_identical(repaired$settings, cfg$settings, info = preset)
    other <- function(x) {
      rows <- x$parameters[-theta(x, "b"), ]
      `rownames<-`(rows, NULL)
    }
    expect_identical(other(repaired), other(cfg), info = preset)
    added <- repaired$parameters[theta(repaired, "b"), ]
    expect_identical(nrow(added), 1L, info = preset)
    expect_true(added$estimate, info = preset)
  }
})

test_that("fleets with different distributions get one call each, so neither is changed", {
  cfg <- gaps_quiet(weights(gaps_config(), "length_composition", "b",
                            distribution = "dirichlet"))
  cfg$parameters <- cfg$parameters[-theta(cfg), ]
  p <- expect_one_problem(cfg, "setup_dispersion_missing", "counts",
                          c("is \"dirichlet_multinomial\" or \"dirichlet\"", "target = \"a\"",
                            "target = \"b\", distribution = \"dirichlet\")"))
  repaired <- gaps_run_theta_calls(cfg, p$text)
  expect_identical(repaired$likelihood$distribution, cfg$likelihood$distribution)
  # That the engine takes one distribution for the component is its own problem.
  expect_identical(gaps_problems(repaired)$id, "setup_likelihood")
})

test_that("a theta row without its target can be removed and written again", {
  cfg <- gaps_config()
  lost <- cfg
  lost$parameters$target[theta(cfg, "b")] <- NA
  p <- expect_one_problem(lost, "setup_reference", "references", "Name the fleet, or remove")
  remove <- regmatches(p$text, regexpr("cfg\\$parameters <- .*?, \\]", p$text, perl = TRUE))
  lost <- gaps_run(lost, remove)
  p <- gaps_problems(lost)
  expect_identical(p$id, "setup_dispersion_missing")
  repaired <- gaps_run_theta_calls(lost, p$text)
  rows <- repaired$parameters[repaired$parameters$parameter == "length_comp_theta", ]
  expect_identical(sort(rows$target), c("a", "b"))
  expect_identical(nrow(gaps_problems(repaired)), 0L)
})

test_that("a fleet of weight 0 needs its theta row too, and is told to add it fixed", {
  for (preset in c("default", "legacy")) {
    cfg <- gaps_config(preset = preset)
    cfg <- gaps_quiet(weights(cfg, "length_composition", distribution = "dirichlet_multinomial"))
    cfg <- gaps_quiet(weights(cfg, "length_composition", lambda = c(a = 1, b = 0)))
    # One fleet of weight 0 does not excuse another, and is named beside it.
    for (absent in list("b", "a", c("a", "b"))) {
      info <- paste(preset, paste(absent, collapse = " "))
      lost <- cfg
      lost$parameters <- lost$parameters[-theta(cfg, absent), ]
      p <- expect_one_problem(lost, "setup_dispersion_missing", "counts",
                              sprintf("row for %s", if (length(absent) > 1L) "them" else "it"))
      said <- "'b' is of weight 0: not used in the fit, but simulated data need theta"
      expect_identical(grepl(said, p$text[1], fixed = TRUE), "b" %in% absent, info = info)
      free <- if (length(absent) > 1L) ", that of 'a' estimated from 1 without a prior" else
        ", estimated from 1 without a prior"
      expect_identical(grepl(free, p$text[1], fixed = TRUE),
                       preset == "legacy" && "a" %in% absent, info = info)
      repaired <- gaps_run_theta_calls(lost, p$text)
      expect_identical(repaired$likelihood$lambda, cfg$likelihood$lambda, info = info)
      rows <- repaired$parameters[theta(repaired, absent), ]
      expect_identical(rows$estimate, rows$target != "b", info = info)
      for (engine in c("0.2.0", "event_walk")) {
        object <- gaps_quiet(opal_build(opal_obj(opal_setup(repaired, engine = engine))))
        set.seed(1)
        expect_no_error(gaps_quiet(opal_rtmb(object)$simulate()))
      }
    }
    # With the rows there, weight 0 is nothing to speak of.
    expect_identical(nrow(gaps_problems(cfg)), 0L, info = preset)
  }
})

test_that("an import with weight 0 and no theta in its source is refused, and builds repaired", {
  src <- setup_legacy_sources()$opakapaka
  src$data$lf_switch <- 3L
  src$data$lambdas <- list(lf = rep(0, src$data$n_fishery))
  src$parameters$log_lf_tau <- src$map$log_lf_tau <- NULL
  cfg <- gaps_quiet(opal_from_legacy(src$data, src$calendar, src$parameters, src$map))
  p <- gaps_problems(cfg)
  expect_identical(p$id, "setup_dispersion_missing")
  expect_match(p$text, "of weight 0", fixed = TRUE)
  expect_no_match(p$text, "estimate = TRUE|without a prior")
  repaired <- gaps_run_theta_calls(cfg, p$text)
  expect_false(any(repaired$parameters$estimate[
    repaired$parameters$parameter == "length_comp_theta"]))
  object <- gaps_quiet(opal_build(opal_obj(opal_setup(repaired))))
  expect_no_error(gaps_quiet(opal_rtmb(object)$simulate()))
})

test_that("a call names its fleets when the component has a fleet that is left out", {
  cfg <- gaps_quiet(weights(gaps_config(), "length_composition", "b", use = FALSE))
  cfg$parameters <- cfg$parameters[-theta(cfg), ]
  p <- expect_one_problem(cfg, "setup_dispersion_missing", "counts", "target = \"a\"")
  repaired <- gaps_run_theta_calls(cfg, p$text)
  expect_length(theta(repaired, "b"), 0L)
  expect_identical(nrow(gaps_problems(repaired)), 0L)
})

test_that("the call that removes a weight theta without a target works", {
  cfg <- gaps_weight_config(c(0, 1, 2, 4, 12))
  cfg$parameters$target[cfg$parameters$parameter == "weight_comp_theta"] <- NA
  p <- gaps_problems(cfg, "event_walk")
  expect_identical(p$id, "setup_reference")
  remove <- regmatches(p$text, regexpr("cfg\\$parameters <- .*?, \\]", p$text, perl = TRUE))
  p <- gaps_problems(gaps_run(cfg, remove), "event_walk")
  expect_identical(p$id, "setup_dispersion_missing")
})

test_that("a row without its target is one problem for its parameter", {
  cfg <- gaps_config()
  one <- cfg
  one$parameters$target[theta(cfg, "a")] <- NA
  expect_one_problem(one, "setup_reference", "references",
                     "1 row of 'length_comp_theta' without a target")
  all <- cfg
  all$parameters$target[theta(cfg)] <- NA
  expect_one_problem(all, "setup_reference", "references",
                     c("2 rows of 'length_comp_theta'", "one row for each fleet"))
  index <- cfg
  index$parameters$target[index$parameters$parameter == "index_extra_sd"] <- NA
  expect_one_problem(index, "setup_reference", "references", "one row for each index")
})

test_that("a version on a parameter without versions is one problem", {
  cfg <- gaps_config()
  rows <- cfg$parameters[cfg$parameters$parameter == "initial_deviation", ]
  if (!nrow(rows)) {
    cfg <- gaps_quiet(initial_state(cfg, deviations = rep(0, 6)))
    rows <- cfg$parameters[cfg$parameters$parameter == "initial_deviation", ]
  }
  rows$version <- "v2"
  second <- cfg
  second$parameters <- rbind(second$parameters, rows)
  expect_one_problem(second, "setup_reference", "references",
                     c("6 rows of 'initial_deviation' a version", "Remove these rows"))
  # The rows to be removed are not also checked for their values.
  bad <- second
  bad$parameters$init[nrow(bad$parameters)] <- NA
  expect_one_problem(bad, "setup_reference", "references")
  # A phase row that no longer finds its parameter row is the same mistake.
  phased <- cfg
  pt <- phased$parameters
  k <- theta(phased, "a")
  phased$phases <- data.frame(phase = 1L, pt[k, c("quantity", "parameter", "version", "target",
                                                  "group", "index")], free = TRUE)
  expect_identical(nrow(gaps_problems(phased)), 0L)
  phased$parameters$version[k] <- "v2"
  expect_one_problem(phased, "setup_reference", "references", "1 row of 'length_comp_theta' a version")
  empty <- cfg
  empty$parameters$version[theta(cfg, "a")] <- ""
  expect_one_problem(empty, "setup_reference", "references", "must be NA, not \"\"")
  one <- cfg
  one$parameters$version[theta(cfg, "a")] <- "v2"
  expect_one_problem(one, "setup_reference", "references",
                     "1 row of 'length_comp_theta' a version")
  # Two parameters, two problems.
  two <- second
  two$parameters$version[theta(cfg, "a")] <- "v2"
  expect_identical(gaps_problems(two)$id, rep("setup_reference", 2L))
})

test_that("a second timing row of one key is refused", {
  cfg <- gaps_config()
  twice <- function(process, change = identity) {
    i <- which(cfg$timing$process == process)[1]
    cfg$timing <- rbind(cfg$timing, change(cfg$timing[i, ]))
    cfg
  }
  for (process in c("index", "composition", "catch")) {
    expect_one_problem(twice(process), "setup_duplicate", "structure",
                       sprintf("(first: (%s,", process))
  }
  # One observation time is one row, whatever its step and fraction.
  other <- twice("index", function(row) {
    row$fraction <- 0.5
    row$step <- row$step + 1L
    row
  })
  expect_one_problem(other, "setup_duplicate", "structure")
  movement <- cfg
  row <- movement$timing[1L, ]
  row$process <- "movement"
  row$target <- row$year <- row$month <- row$season <- NA
  movement$timing <- rbind(movement$timing, row, row)
  expect_one_problem(movement, "setup_duplicate", "structure", "(first: (movement,")
  # Two pulses at different fractions are not one key.
  pulses <- twice("catch", function(row) {
    row$fraction <- 0.5
    row
  })
  pulses$timing$share[pulses$timing$process == "catch" &
                        pulses$timing$target == pulses$timing$target[nrow(pulses$timing)]] <- 0.5
  # (Only the stages that add pulses have something to say.)
  expect_true(all(startsWith(gaps_problems(pulses)$id, "stage_")))
})

test_that("length-weight values of 0 or below are refused", {
  cfg <- gaps_config()
  for (parameter in c("length_weight_a", "length_weight_b")) {
    for (value in c(0, -1e-5)) {
      bad <- cfg
      bad$parameters$init[bad$parameters$parameter == parameter] <- value
      expect_one_problem(bad, "setup_parameter_value", "values",
                         c(parameter, "both must be above 0"))
    }
  }
  weight <- gaps_weight_config(c(0, 1, 2, 4, 12))
  weight$parameters$init[weight$parameters$parameter == "length_weight_b"] <- 0
  expect_identical(gaps_problems(weight, "event_walk")$id, "setup_parameter_value")
})

test_that("names the engine cannot sort are one problem each", {
  cfg <- gaps_config()
  cp1252 <- rawToChar(as.raw(c(0x63, 0x61, 0x66, 0xe9)))
  cases <- list(list("a", "`data$fleets`$fleet 'caf<e9>'"),
                list("cpue", "`data$indices`$index 'caf<e9>'"),
                list(cfg$spawning$pool[1], "`spawning`$pool 'caf<e9>'"),
                list("base", "`versions`$version 'caf<e9>'"))
  for (case in cases) {
    expect_one_problem(gaps_rename(cfg, case[[1]], cp1252), "setup_name_text", "structure",
                       case[[2]])
  }
  expect_error(gaps_quiet(opal_setup(gaps_rename(cfg, "a", cp1252))),
               class = "opal_setup_name_text")
  expect_match(gaps_problems(gaps_rename(cfg, "a", cp1252))$text,
               "read.csv(fileEncoding = \"Windows-1252\")), or use a UTF-8 session", fixed = TRUE)
  # A name marked as Latin-1 can be sorted.
  latin1 <- cp1252
  Encoding(latin1) <- "latin1"
  expect_false("setup_name_text" %in% gaps_problems(gaps_rename(cfg, "a", latin1))$id)
  # Text that read.csv() leaves unmarked is read as UTF-8 in such a session.
  if (l10n_info()$`UTF-8`) {
    accented <- rawToChar(as.raw(c(0x63, 0x61, 0x66, 0xc3, 0xa9)))
    expect_identical(nrow(gaps_problems(gaps_rename(cfg, "a", accented), "event_walk")), 0L)
  }
})

test_that("names with accents in a session with the \"C\" locale are one problem", {
  cfg <- gaps_config()
  accented <- rawToChar(as.raw(c(0x63, 0x61, 0x66, 0xc3, 0xa9)))
  renamed <- gaps_rename(cfg, "a", accented)
  old <- Sys.getlocale("LC_CTYPE")
  on.exit(Sys.setlocale("LC_CTYPE", old))
  Sys.setlocale("LC_CTYPE", "C")
  p <- gaps_problems(renamed)
  expect_identical(p$id, "setup_name_text")
  expect_match(p$text, "caf<c3><a9>", fixed = TRUE)
  expect_identical(nrow(gaps_problems(cfg)), 0L)
})

test_that("a timing row of a catch or an observation without a target is reported once", {
  cfg <- gaps_config()
  for (process in c("index", "composition", "catch")) {
    name <- if (process == "index") "name the index" else "name the fleet"
    # In place of the rows with a target, and beside them.
    lost <- cfg
    lost$timing$target[lost$timing$process == process] <- NA
    rows <- cfg$timing[cfg$timing$process == process, , drop = FALSE][c(1L, 1L), ]
    rows$target <- NA_character_
    extra <- cfg
    extra$timing <- rbind(extra$timing, rows)
    for (changed in list(lost, extra)) {
      for (engine in c("0.2.0", "event_walk")) {
        p <- gaps_problems(changed, engine)
        expect_identical(p$id, "setup_reference", info = paste(process, engine))
        expect_match(p$text, sprintf("of %s without a target", process), fixed = TRUE)
        expect_match(p$text, name, fixed = TRUE)
      }
    }
  }
})

test_that("a timing row is named with its month", {
  cfg <- gaps_config()
  rows <- cfg$timing[cfg$timing$process == "index", ][1L, ]
  rows$month <- 6L
  cfg$timing <- rbind(cfg$timing, rows, rows)
  expect_match(gaps_problems(cfg)$text[1L], "month 6)", fixed = TRUE)
})

test_that("movement rows of different steps are not duplicates", {
  cfg <- gaps_config()
  moves <- function(steps) {
    rows <- cfg$timing[c(1L, 1L), ]
    rows$process <- "movement"
    rows$target <- "stock"
    rows$step <- as.integer(steps)
    rows$year <- rows$month <- rows$season <- NA_integer_
    rows$fraction <- 0
    rows$fraction_end <- NA_real_
    out <- cfg
    out$timing <- rbind(out$timing, rows)
    out
  }
  expect_identical(gaps_problems(moves(c(2, 4)))$id, "stage_area")
  expect_identical(gaps_problems(moves(c(2, 2)))$id, "setup_duplicate")
  # A movement is one row for each step, whatever its target.
  two <- moves(c(2, 2))
  two$timing$target[nrow(two$timing)] <- "other"
  expect_identical(gaps_problems(two)$id, "setup_duplicate")
})

test_that("observed bins narrower than the model's are said once, the same on both engines", {
  narrow <- gaps_config(length_bins = c(start = 0, width = 20, count = 6))
  said <- lapply(c("0.2.0", "event_walk"), function(engine) gaps_said(narrow, engine))
  text <- lapply(said, function(m) m$text[m$id %in% "setup_bins_narrow"])
  expect_length(text[[1]], 1L)
  expect_identical(text[[1]], text[[2]])
  expect_match(text[[1]], "length compositions of 'a' and 'b' are narrower", fixed = TRUE)
  # Not also 0.2.0's own warning, which has no id.
  expect_false(any(grepl("narrower than the model grid", said[[1]]$text)))
  expect_message(suppressWarnings(opal_setup(narrow)), class = "opal_setup_bins_narrow")

  # Bins as wide as the grid's or wider are not narrow.
  expect_false("setup_bins_narrow" %in% gaps_said(gaps_config())$id)
  expect_false("setup_bins_narrow" %in%
                 gaps_said(gaps_config(length_bins = c(start = 0, width = 5, count = 24)))$id)

  # Only the fleets the model fits.
  narrow$likelihood$use[narrow$likelihood$component == "length_composition" &
                          narrow$likelihood$target %in% "b"] <- FALSE
  m <- gaps_said(narrow)
  expect_match(m$text[m$id %in% "setup_bins_narrow"], "compositions of 'a' are", fixed = TRUE)
  narrow$likelihood$use[narrow$likelihood$component == "length_composition"] <- FALSE
  expect_false("setup_bins_narrow" %in% gaps_said(narrow)$id)
})

test_that("weight bins are narrow against the length bins converted to weight", {
  # Length bins of 10 cm are up to 2.7 kg wide.
  fine <- gaps_said(gaps_weight_config(seq(0, 12, by = 0.5)), "event_walk")
  expect_match(fine$text[fine$id %in% "setup_bins_narrow"], "weight compositions of 'a'",
               fixed = TRUE)
  wide <- gaps_said(gaps_weight_config(c(0, 4, 12)), "event_walk")
  expect_false("setup_bins_narrow" %in% wide$id)
})

test_that("narrow bins of fleets that are not fitted are said by neither engine", {
  narrow <- gaps_config(length_bins = c(start = 0, width = 20, count = 6))
  narrow$likelihood$use[narrow$likelihood$component == "length_composition"] <- FALSE
  for (engine in c("0.2.0", "event_walk")) {
    expect_no_match(gaps_said(narrow, engine)$text, "narrower")
  }
  # Weight bins too, which 0.2.0 has its own warning for.
  legacy <- setup_legacy_config("opal_baseline")
  legacy$likelihood$use[grepl("composition", legacy$likelihood$component)] <- FALSE
  expect_no_match(gaps_said(legacy)$text, "narrower")
})

test_that("a weight bin is narrow against the widest model bin it overlaps", {
  # Model bins in kg: 1e-5 * length^3 for lengths 10 to 100. The bin from 3.5 to 5.5 is
  # narrower than the model bin 5.12-7.29 it reaches, and wider than the one it starts in.
  m <- gaps_said(gaps_weight_config(c(0, 3.5, 5.5, 12)), "event_walk")
  expect_true("setup_bins_narrow" %in% m$id)
  # Bins that are the converted grid up to rounding are not narrow, whichever side of the
  # edges they fall on.
  for (off in c(1 - 1e-11, 1 + .Machine$double.eps, 1 + 1e-11)) {
    edges <- 1e-5 * seq(10, 100, by = 10)^3 * off
    expect_false("setup_bins_narrow" %in% gaps_said(gaps_weight_config(edges), "event_walk")$id,
                 info = format(off - 1))
  }
})

test_that("the legacy import of opal_baseline names its narrow weight bins", {
  m <- gaps_said(setup_legacy_config("opal_baseline"))
  expect_match(m$text[m$id %in% "setup_bins_narrow"], "weight compositions of 'fleet_01'",
               fixed = TRUE)
  expect_false(any(grepl("has observed bins narrower", m$text)))
  expect_false("setup_bins_narrow" %in% gaps_said(setup_legacy_config("opakapaka"))$id)
})

test_that("bins are narrow as the model fits them, pooled or cut at min_size and max_size", {
  data <- engine_data()
  observed <- function(edges) {
    one <- data$compositions[data$compositions$fleet == "a" &
                               data$compositions$year == 2001, ][seq_along(edges[-1L]), ]
    one$bin_lower <- edges[-length(edges)]
    one$bin_upper <- edges[-1L]
    x <- gaps_quiet(opal_data(fleets = data$fleets, catch = data$catch,
                              indices = data$indices, compositions = one))
    engine_config(data = x, length_bins = c(start = 0, width = 10, count = 10))
  }
  narrow <- function(cfg, ..., engine) {
    changed <- if (...length()) gaps_quiet(weights(cfg, "length_composition", ...)) else cfg
    "setup_bins_narrow" %in% gaps_said(changed, engine)$id
  }
  # Two bins of 5 cm at one end of bins of 10 cm.
  bottom <- observed(c(0, 5, 10, 20, 30, 40, 50, 60))
  top <- observed(c(0, 10, 20, 30, 40, 50, 55, 60))
  low <- observed(c(0, 10, 15, 30, 40, 50, 60))
  high <- observed(c(0, 10, 20, 30, 45, 50, 60))
  for (engine in c("0.2.0", "event_walk")) {
    expect_true(narrow(bottom, engine = engine), info = engine)
    expect_true(narrow(top, engine = engine), info = engine)
  }
  # 0.2.0 keeps every bin of samples that are not on the model's own, whatever the limits:
  # the objective is the same with and without them. So its narrow bins stay.
  objective <- function(cfg) {
    obj <- gaps_quiet(opal_rtmb(opal_obj(opal_setup(cfg))))
    obj$fn(obj$par)
  }
  limited <- gaps_quiet(weights(bottom, "length_composition", min_size = 10))
  expect_identical(objective(limited), objective(bottom))
  for (tails in c("truncate", "accumulate")) {
    expect_true(narrow(bottom, min_size = 10, tails = tails, engine = "0.2.0"), info = tails)
    expect_true(narrow(top, max_size = 40, tails = tails, engine = "0.2.0"), info = tails)
    # The new engine pools or cuts them.
    expect_false(narrow(bottom, min_size = 10, tails = tails, engine = "event_walk"), info = tails)
    expect_false(narrow(top, max_size = 40, tails = tails, engine = "event_walk"), info = tails)
  }
  # One narrow bin kept at an end: pooled with those beyond it is wide, cut it stays narrow.
  expect_false(narrow(low, min_size = 10, tails = "accumulate", engine = "event_walk"))
  expect_true(narrow(low, min_size = 10, tails = "truncate", engine = "event_walk"))
  expect_false(narrow(high, max_size = 40, tails = "accumulate", engine = "event_walk"))
  expect_true(narrow(high, max_size = 40, tails = "truncate", engine = "event_walk"))
  # Pooled from the top, the narrow bins at the bottom stay.
  expect_true(narrow(bottom, max_size = 30, tails = "accumulate", engine = "event_walk"))
  # No bin kept: nothing to say.
  expect_false(narrow(top, min_size = 70, tails = "truncate", engine = "event_walk"))
})

test_that("an end bin short of the end of the grid is wide where it takes the fish beyond", {
  data <- engine_data()
  for (edges in list(c(5, 10, 20, 30), c(20, 30, 40, 50, 55))) {
    one <- data$compositions[data$compositions$fleet == "a" &
                               data$compositions$year == 2001, ][seq_along(edges[-1L]), ]
    one$bin_lower <- edges[-length(edges)]
    one$bin_upper <- edges[-1L]
    cfg <- engine_config(
      data = gaps_quiet(opal_data(fleets = data$fleets, catch = data$catch,
                                  indices = data$indices, compositions = one)),
      length_bins = c(start = 0, width = 10, count = 10))
    for (engine in c("0.2.0", "event_walk")) {
      expect_false("setup_bins_narrow" %in% gaps_said(cfg, engine)$id, info = engine)
      cut <- gaps_quiet(weights(cfg, "length_composition", tails = "truncate"))
      expect_true("setup_bins_narrow" %in% gaps_said(cut, engine)$id, info = engine)
    }
  }
})

test_that("invalid options of a composition are the one thing reported", {
  cfg <- gaps_config(length_bins = c(start = 0, width = 20, count = 6))
  for (wrong in list(list(column = "max_size", value = 1e6, id = "setup_likelihood"),
                     list(column = "max_size", value = 120, id = "setup_likelihood"),
                     list(column = "tails", value = NA_character_, id = "setup_option"))) {
    changed <- cfg
    changed$likelihood[[wrong$column]][changed$likelihood$component ==
                                         "length_composition"] <- wrong$value
    for (engine in c("0.2.0", "event_walk")) {
      p <- gaps_problems(changed, engine)
      expect_identical(unique(p$id), wrong$id, info = paste(wrong$column, engine))
    }
  }
})

test_that("a fleet of weight 0 is not named for narrow bins", {
  cfg <- gaps_config(length_bins = c(start = 0, width = 20, count = 6))
  cfg <- gaps_quiet(weights(cfg, "length_composition", "b", lambda = 0))
  for (engine in c("0.2.0", "event_walk")) {
    m <- gaps_said(cfg, engine)
    expect_match(m$text[m$id %in% "setup_bins_narrow"], "compositions of 'a' are", fixed = TRUE)
  }
  cfg <- gaps_quiet(weights(cfg, "length_composition", "a", lambda = 0))
  expect_false("setup_bins_narrow" %in% gaps_said(cfg)$id)
})

test_that("fleets are named in one order, whatever the order of the likelihood rows", {
  cfg <- gaps_config(length_bins = c(start = 0, width = 20, count = 6))
  cfg <- gaps_quiet(weights(cfg, "length_composition", distribution = "dirichlet_multinomial"))
  turned <- cfg
  turned$likelihood <- turned$likelihood[rev(seq_len(nrow(turned$likelihood))), ]
  narrow <- function(x) {
    m <- gaps_said(x)
    m$text[m$id %in% "setup_bins_narrow"]
  }
  expect_match(narrow(turned), "of 'a' and 'b' are", fixed = TRUE)
  turned$parameters <- turned$parameters[-theta(turned), ]
  expect_match(gaps_problems(turned)$text, "of 'a' and 'b' is", fixed = TRUE)
})

test_that("only likelihood rows in use ask for a theta row", {
  cfg <- gaps_quiet(partition(gaps_config(), sex = TRUE))
  lik <- cfg$likelihood
  i <- which(lik$component == "length_composition" & lik$target %in% "a")
  female <- male <- lik[i, ]
  female$group <- "female"
  female$use <- FALSE
  female$distribution <- "dirichlet_multinomial"
  male$group <- "male"
  male$distribution <- "multinomial"
  cfg$likelihood <- rbind(lik[-i, ], female, male)
  cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter == "length_comp_theta" &
                                       cfg$parameters$target %in% "a"), ]
  expect_false("setup_dispersion_missing" %in% gaps_problems(cfg)$id)
  # The row in use gives the distribution of the printed call.
  female$use <- TRUE
  female$distribution <- "dirichlet_multinomial"
  male$use <- FALSE
  cfg$likelihood <- rbind(lik[-i, ], male, female)
  p <- gaps_problems(cfg)
  expect_match(p$text[p$id == "setup_dispersion_missing"],
               "target = \"a\", distribution = \"dirichlet_multinomial\"", fixed = TRUE)
})

test_that("weight compositions of weight 0 need their theta row too", {
  cfg <- gaps_weight_config(c(0, 4, 12))
  cfg <- gaps_quiet(weights(cfg, "weight_composition", target = "a",
                            distribution = "dirichlet_multinomial"))
  cfg <- gaps_quiet(weights(cfg, "weight_composition", "a", lambda = 0))
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "weight_comp_theta", ]
  p <- gaps_problems(cfg, "event_walk")
  expect_identical(p$id, "setup_dispersion_missing")
  expect_match(p$text, "weight_composition of 'a'", fixed = TRUE)
  expect_match(p$text, "'a' is of weight 0", fixed = TRUE)
  repaired <- gaps_run_theta_calls(cfg, p$text)
  expect_no_error(gaps_quiet(opal_setup(repaired, engine = "event_walk")))
})

test_that("two fleets of weight 0 are named in the plural", {
  cfg <- gaps_quiet(weights(gaps_config(), "length_composition",
                            distribution = "dirichlet_multinomial"))
  cfg <- gaps_quiet(weights(cfg, "length_composition", lambda = 0))
  cfg$parameters <- cfg$parameters[-theta(cfg), ]
  expect_match(gaps_problems(cfg)$text,
               "'a' and 'b' are of weight 0: not used in the fit, but simulated data need theta, so their rows are added fixed. They can be estimated once the fleets have a weight",
               fixed = TRUE)
})

test_that("the printed multinomial call leaves no theta row of a fleet without compositions", {
  src <- setup_legacy_sources()$opakapaka
  src$data$lf_switch <- 3L
  src$parameters$log_lf_tau <- rep(0, src$data$n_fishery)
  src$map$log_lf_tau <- factor(seq_len(src$data$n_fishery))
  cfg <- gaps_quiet(opal_from_legacy(src$data, src$calendar, src$parameters, src$map))
  theta_rows <- function(x) x$parameters$target[x$parameters$parameter == "length_comp_theta"]
  fitted <- cfg$likelihood$target[cfg$likelihood$component == "length_composition"]
  expect_gt(length(setdiff(theta_rows(cfg), fitted)), 0L)
  # One fleet's call removes its own row only.
  one <- gaps_quiet(weights(cfg, "length_composition", target = fitted[1L],
                            distribution = "multinomial"))
  expect_setequal(theta_rows(one), setdiff(theta_rows(cfg), fitted[1L]))
  cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter == "length_comp_theta" &
                                       cfg$parameters$target %in% fitted[1L]), ]
  calls <- strsplit(gaps_problems(cfg)$text, "\n *")[[1L]]
  repaired <- gaps_run(cfg, grep("\"multinomial\")$", calls, value = TRUE))
  expect_length(theta_rows(repaired), 0L)
  expect_no_error(gaps_quiet(opal_setup(repaired)))
  # A row of another partition group is not this call's.
  female <- cfg$parameters[cfg$parameters$parameter == "length_comp_theta", ][1L, ]
  female$group <- "female"
  female$target <- "fleet_2"
  other <- cfg
  other$parameters <- rbind(other$parameters, female)
  other <- gaps_quiet(weights(other, "length_composition", distribution = "multinomial"))
  expect_identical(other$parameters$group[other$parameters$parameter == "length_comp_theta"],
                   "female")
})

test_that("a row of a wrong parameter or quantity without a target is one problem", {
  cfg <- gaps_config()
  i <- which(cfg$parameters$parameter == "B0")
  for (wrong in list(list(quantity = "index_observation"),
                     list(quantity = "index_observation", parameter = "zz_unknown"),
                     list(parameter = "length_comp_theta"))) {
    changed <- cfg
    changed$parameters$target[i] <- NA
    changed$parameters[i, names(wrong)] <- wrong
    p <- gaps_problems(changed)
    expect_identical(sum(grepl("row (", p$text, fixed = TRUE)), 1L)
    expect_false(any(grepl("without a target", p$text)))
  }
})

test_that("a version of \"\" is named whichever row of the parameter holds it", {
  cfg <- gaps_config()
  rows <- cfg$parameters[theta(cfg), ]
  rows$version <- c("v2", "")
  cfg$parameters <- rbind(cfg$parameters, rows)
  p <- gaps_problems(cfg)
  expect_match(p$text[grepl("have no versions|has no versions", p$text)], "gives 2 rows", fixed = TRUE)
  expect_match(p$text[grepl("has no versions", p$text)], "must be NA, not \"\"", fixed = TRUE)
})

test_that("text marked as bytes, or marked UTF-8 and not valid, is one problem", {
  cp1252 <- rawToChar(as.raw(c(0x63, 0x61, 0x66, 0xe9)))
  for (mark in c("bytes", "UTF-8")) {
    name <- cp1252
    Encoding(name) <- mark
    for (cfg in list(gaps_rename(gaps_config(), "a", name),
                     gaps_rename(setup_legacy_config("opakapaka"), "fleet_1", name))) {
      p <- gaps_problems(cfg)
      expect_identical(p$id, "setup_name_text", info = mark)
      expect_match(p$text, "'caf<e9>' is not valid text", fixed = TRUE)
    }
  }
})

test_that("a session that reads ASCII only is told by l10n_info(), on every platform", {
  info <- function(utf8 = FALSE, latin1 = FALSE, mbcs = utf8, ...) {
    list(MBCS = mbcs, `UTF-8` = utf8, `Latin-1` = latin1, ...)
  }
  # The "C" locale of Linux, macOS and Windows.
  expect_true(.opal_session_ascii_only(info(codeset = "ANSI_X3.4-1968")))
  expect_true(.opal_session_ascii_only(info(codeset = "US-ASCII")))
  expect_true(.opal_session_ascii_only(info(codepage = 0L)))
  expect_false(.opal_session_ascii_only(info(utf8 = TRUE, codeset = "UTF-8")))
  expect_false(.opal_session_ascii_only(info(latin1 = TRUE, codepage = 1252L)))
  # Cyrillic and Japanese Windows, and a KOI8-R session.
  expect_false(.opal_session_ascii_only(info(codepage = 1251L)))
  expect_false(.opal_session_ascii_only(info(mbcs = TRUE, codepage = 932L)))
  expect_false(.opal_session_ascii_only(info(codeset = "KOI8-R")))
})

test_that("in a session that reads ASCII only, unmarked accents are reported as they are", {
  # As on Windows, where iconv() then succeeds and mangles the name: it is not asked.
  testthat::local_mocked_bindings(.opal_session_ascii_only = function(...) TRUE)
  accented <- rawToChar(as.raw(c(0x63, 0x61, 0x66, 0xc3, 0xa9)))
  for (cfg in list(gaps_rename(gaps_config(), "a", accented),
                   gaps_rename(setup_legacy_config("opakapaka"), "fleet_1", accented))) {
    p <- gaps_problems(cfg)
    expect_identical(p$id, "setup_name_text")
    expect_match(p$text, "'caf<c3><a9>'", fixed = TRUE)
  }
})

test_that("a name marked Latin-1 in one table and UTF-8 in another is one name in the \"C\" locale", {
  utf8 <- "caf\u00e9"
  latin1 <- iconv(utf8, "UTF-8", "latin1")
  cfg <- gaps_rename(gaps_config(), "a", utf8)
  withr::local_locale(c(LC_CTYPE = "C"))
  for (table in c("parameters", "timing", "likelihood", "data")) {
    mixed <- cfg
    mixed[[table]] <- gaps_rename(mixed[[table]], utf8, latin1)
    for (engine in c("0.2.0", "event_walk")) {
      expect_identical(nrow(gaps_problems(mixed, engine)), 0L, info = paste(table, engine))
    }
  }
})

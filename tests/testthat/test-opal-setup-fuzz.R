# Fuzz (property) test for opal_setup() (#243).
#
# Start from valid configurations (the four bundled models through
# opal_from_legacy(), plus the default preset on io_yft_obs), apply ONE random
# edit to one table, and check the property:
#
#   opal_setup(cfg) either signals a condition inheriting from
#   "opal_setup_errors" or from an opal_* classed error, or returns a setup
#   from which opal_obj(setup) builds with a finite objective and gradient
#   (and the catch passed to the engine is the catch of the data).
#
# Anything else is a finding: an unclassed error, a NaN/Inf, an opal_obj()
# error after setup passed, silent loss of catch, or setup's safety net (an
# ordinary R error after classed problems, reported as "A later check ...").
#
# The cases are fixed (set.seed(fuzz_seed), `fuzz_n_cases`), and each carries a
# description naming the model, table, row, column and edit.
#
# Known failures: cases that fail today are listed in `fuzz_known_failures`
# (id -> reason) and are skipped with that reason, never weakened. Remove an
# entry when its fix lands. `OPAL_FUZZ_ALL=true` runs the known ones too, and
# `OPAL_FUZZ_RDS=<file>` saves every case's result (for the findings report).

# Exploratory runs may override these (OPAL_FUZZ_N, OPAL_FUZZ_SEED); the known
# failures below and the pinned cases belong to the defaults.
fuzz_n_cases <- as.integer(Sys.getenv("OPAL_FUZZ_N", "240"))
fuzz_seed <- as.integer(Sys.getenv("OPAL_FUZZ_SEED", "243"))
fuzz_defaults <- fuzz_n_cases == 240L && fuzz_seed == 243L
fuzz_models <- c("opal_baseline", "opakapaka", "wcpo_bet", "io_yft", "io_yft_obs")
# opakapaka is cheap (about 0.2 s a case); the larger models take 1-3 s a
# case, and their objectives 20 s to build, so they get few cases and each
# builds at most `fuzz_big_builds` objectives per run (all of them when
# OPAL_FUZZ_ALL=true).
fuzz_model_weights <- c(opal_baseline = 0.02, opakapaka = 0.94, wcpo_bet = 0.01,
                        io_yft = 0.01, io_yft_obs = 0.02)
fuzz_big_builds <- 0L
fuzz_tables <- c("timing", "versions", "version_map", "recruitment", "spawning",
                 "parameters", "likelihood", "outputs", "partitions", "phases")
fuzz_table_weights <- c(timing = 2, versions = 1, version_map = 1.5, recruitment = 0.5,
                        spawning = 0.5, parameters = 4, likelihood = 2, outputs = 0.5,
                        partitions = 0.3, phases = 0.3)
fuzz_kinds <- c("drop_row", "na_cell", "negate", "zero", "out_of_range", "dup_row",
                "unknown_key", "flip", "swap_transform", "fraction", "drop_all")

# Known failures: case id -> reason (filled from the run on 37cc2b9; see
# orchestration/opal-milestone-1/prs/243-setup/fuzz-findings.md). Empty: the
# eight found there (G1-G6: F026, P01-P07) are fixed by the Copilot round of
# PR 313 (C2, C3, C13, C19) and now end in classed errors.
fuzz_known_failures <- stats::setNames(character(), character())

fuzz_base_config <- function(model) {
  key <- paste0("fuzz_cfg_", model)
  if (is.null(.opal_test_cache[[key]])) {
    .opal_test_cache[[key]] <- if (model == "io_yft_obs") {
      bio <- biology(natural_mortality = 0.8, growth = c(Linf = 170, k = 0.3, t0 = -0.5),
                     growth_cv = 0.1, maturity = c(length_50 = 100, length_95 = 130),
                     length_weight = c(a = 2e-5, b = 3), steepness = 0.8)
      suppressMessages(suppressWarnings(
        opal_config(io_yft_obs, dt = 0.25, catch_method = "harvest_rate", biology = bio)))
    } else {
      setup_legacy_config(model)
    }
  }
  .opal_test_cache[[key]]
}

fuzz_row_label <- function(tb, r) {
  nm <- names(tb)
  keep <- intersect(nm, c("quantity", "process", "component", "partition", "parameter",
                          "version", "target", "group", "pool", "step", "year", "index",
                          "phase"))
  paste(vapply(keep, function(k) paste0(k, "=", format(tb[[k]][r])), ""), collapse = ",")
}

# Build one edit for a configuration: a list(table, kind, row, col, value, desc),
# or NULL if the draw is not applicable (the caller redraws).
fuzz_draw_edit <- function(cfg, table, kind) {
  tb <- cfg[[table]]
  if (!is.data.frame(tb) || nrow(tb) == 0L) return(NULL)
  r <- sample.int(nrow(tb), 1L)
  nm <- setdiff(names(tb), "origin")
  num <- nm[vapply(nm, function(k) is.numeric(tb[[k]]), TRUE)]
  chr <- intersect(nm, c("version", "target", "group", "parameter", "quantity", "component",
                         "pool", "partition", "process"))
  chr <- chr[vapply(chr, function(k) is.character(tb[[k]]), TRUE)]
  mk <- function(col = NA_character_, value = NA, what = kind) {
    list(table = table, kind = kind, row = r, col = col, value = value,
         desc = sprintf("%s row %d [%s] column %s: %s", table, r, fuzz_row_label(tb, r),
                        if (is.na(col)) "-" else col, what))
  }
  pick <- function(x) if (length(x)) x[sample.int(length(x), 1L)] else NULL
  switch(kind,
    drop_row = mk(what = "drop the row"),
    dup_row = mk(what = "duplicate the row"),
    drop_all = {
      # Every row of the same quantity and parameter, component, process and
      # target, or quantity: a required input or series left out entirely.
      key <- switch(table, parameters = c("quantity", "parameter"),
                    likelihood = "component", timing = c("process", "target"),
                    versions = "quantity", version_map = "quantity", NULL)
      if (is.null(key)) return(NULL)
      same <- rep(TRUE, nrow(tb))
      for (k in key) same <- same & (tb[[k]] == tb[[k]][r])
      e <- mk(what = sprintf("drop all %d rows with the same %s", sum(same),
                             paste(key, collapse = "/")))
      e$rows <- which(same)
      e
    },
    na_cell = {
      col <- pick(nm); if (is.null(col)) return(NULL)
      mk(col, NA, "set the cell to NA")
    },
    negate = {
      col <- pick(num[!is.na(vapply(num, function(k) tb[[k]][r], 0))])
      if (is.null(col)) return(NULL)
      mk(col, -tb[[col]][r], sprintf("negate %s", format(tb[[col]][r])))
    },
    zero = {
      col <- pick(num[!is.na(vapply(num, function(k) tb[[k]][r], 0))])
      if (is.null(col)) return(NULL)
      mk(col, 0, sprintf("set %s to zero", format(tb[[col]][r])))
    },
    out_of_range = {
      cand <- list(timing = list(step = c(9999L, -3L), month = c(13L, 0L), year = c(99999L, -5L),
                                 fraction = c(1.5, -0.2, 1), fraction_end = c(Inf, 0, 1.5), season = 99L),
                   version_map = list(step = c(9999L, 0L), month = c(13L, 0L)),
                   parameters = list(phase = c(0L, -1L, 99L), index = c(9999L, 0L, 2L),
                                     lower = 1e9, upper = -1e9),
                   recruitment = list(delay = c(-1L, 999L), fraction = c(-1, 2)),
                   likelihood = list(lambda = -1, n_cap = -5, min_size = 1e9, max_size = -1,
                                     var_adjust = -1),
                   outputs = list(age_lower = 999, age_upper = -1),
                   phases = list(phase = c(0L, -1L), index = 9999L),
                   spawning = list(share = c(1.5, -1)),
                   partitions = list())[[table]]
      cand <- cand[intersect(names(cand), nm)]
      if (!length(cand)) return(NULL)
      col <- pick(names(cand)); v <- cand[[col]]
      v <- v[sample.int(length(v), 1L)]
      mk(col, v, sprintf("out of range value %s", format(v)))
    },
    unknown_key = {
      col <- pick(chr); if (is.null(col)) return(NULL)
      mk(col, "zz_unknown", "change the key to an unknown name")
    },
    flip = {
      col <- pick(intersect(nm, c("estimate", "random", "use", "adreport", "by_partition",
                                  "free")))
      if (is.null(col)) return(NULL)
      mk(col, !tb[[col]][r], sprintf("flip %s", format(tb[[col]][r])))
    },
    swap_transform = {
      if (!"transform" %in% nm) return(NULL)
      cur <- tb$transform[r]
      v <- pick(setdiff(c("log", "identity", "logit", "bogus"), cur))
      mk("transform", v, sprintf("transform %s -> %s", format(cur), v))
    },
    fraction = {
      col <- pick(intersect(nm, c("share", "fraction", "fraction_end", "lambda")))
      if (is.null(col) || !is.numeric(tb[[col]])) return(NULL)
      v <- pick(c(0.5, 0.2, 0.9))
      mk(col, v, sprintf("set to the fraction %s", format(v)))
    })
}

fuzz_apply_edit <- function(cfg, e) {
  tb <- cfg[[e$table]]
  if (e$kind == "drop_all") {
    tb <- tb[-e$rows, , drop = FALSE]
  } else if (e$kind == "drop_row") {
    tb <- tb[-e$row, , drop = FALSE]
  } else if (e$kind == "dup_row") {
    tb <- rbind(tb[seq_len(e$row), , drop = FALSE], tb[e$row:nrow(tb), , drop = FALSE])
  } else {
    tb[e$row, e$col] <- e$value
  }
  rownames(tb) <- NULL
  cfg[[e$table]] <- tb
  cfg
}

.fuzz_state <- new.env()
.fuzz_state$built <- integer()

fuzz_cases <- function() {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(fuzz_seed)
  cases <- vector("list", fuzz_n_cases)
  for (i in seq_len(fuzz_n_cases)) {
    repeat {
      model <- sample(fuzz_models, 1L, prob = fuzz_model_weights)
      table <- sample(fuzz_tables, 1L, prob = fuzz_table_weights)
      kind <- sample(fuzz_kinds, 1L)
      e <- fuzz_draw_edit(fuzz_base_config(model), table, kind)
      if (!is.null(e)) break
    }
    e$id <- sprintf("F%03d", i)
    e$model <- model
    e$desc <- sprintf("%s %s: %s", e$id, model, e$desc)
    cases[[i]] <- e
  }
  if (fuzz_defaults) cases <- c(cases, fuzz_pinned())
  cases
}

# Pinned cases: edits that found a problem in exploratory runs (other seeds,
# 1500 cases), on opakapaka; (table, parameter/key, kind, column, value).
fuzz_pinned <- function() {
  cfg <- fuzz_base_config("opakapaka")
  tm <- cfg$timing; pa <- cfg$parameters; li <- cfg$likelihood
  row_of <- function(tb, ...) {
    k <- list(...); ok <- rep(TRUE, nrow(tb))
    for (n in names(k)) ok <- ok & (tb[[n]] == k[[n]] & !is.na(tb[[n]]))
    which(ok)[1]
  }
  mk <- function(id, table, kind, row, col, value, what) {
    tb <- cfg[[table]]
    list(id = id, model = "opakapaka", table = table, kind = kind, row = row, col = col,
         value = value, desc = sprintf("%s opakapaka: %s row %d [%s] column %s: %s", id,
                                       table, row, fuzz_row_label(tb, row),
                                       if (is.na(col)) "-" else col, what))
  }
  i1 <- row_of(tm, process = "index", target = "index_1", step = 14L)
  # Classes of the second Copilot round (R2-R7, R14-R15): one edit each.
  drop_all <- function(id, table, rows, what) {
    list(id = id, model = "opakapaka", table = table, kind = "drop_all", row = rows[1],
         rows = rows, col = NA_character_, value = NA,
         desc = sprintf("%s opakapaka: %s: %s", id, table, what))
  }
  n_age <- .opal_setting(cfg, "n_age")
  list(
    mk("P01", "timing", "negate", i1, "step", -14L, "negate the step"),
    mk("P02", "timing", "out_of_range", i1, "step", 9999L, "step 9999 beyond the calendar"),
    mk("P03", "likelihood", "na_cell", row_of(li, component = "length_composition",
                                              target = "fleet_1"), "var_adjust", NA_real_,
       "set the cell to NA"),
    mk("P04", "parameters", "na_cell", row_of(pa, parameter = "initial_bias_adjustment",
                                              index = 42L), "index", NA_integer_,
       "set the index to NA"),
    mk("P05", "parameters", "na_cell", row_of(pa, parameter = "natural_mortality", index = 29L),
       "index", NA_integer_, "set the index to NA"),
    mk("P06", "parameters", "drop_row", row_of(pa, parameter = "growth_L2"), NA_character_, NA,
       "drop the row"),
    mk("P07", "parameters", "drop_row", row_of(pa, parameter = "growth_ref_age_1"),
       NA_character_, NA, "drop the row"),
    drop_all("P08", "likelihood", which(li$component == "index"),
             "drop every index likelihood row"),
    drop_all("P09", "parameters", which(pa$parameter == "recruitment_deviation"),
             "drop every recruitment deviation row"),
    mk("P10", "parameters", "out_of_range", row_of(pa, parameter = "B0"), "index", 2L,
       "B0 with element index 2"),
    mk("P11", "timing", "na_cell", i1, "step", NA_integer_, "set the step to NA"),
    drop_all("P12", "parameters", which(pa$parameter == "fecundity"),
             "drop every fecundity row"),
    mk("P13", "parameters", "zero", row_of(pa, parameter = "natural_mortality", index = n_age),
       "init", 0, "natural mortality at the terminal age set to zero"),
    mk("P14", "parameters", "out_of_range", row_of(pa, parameter = "growth_ref_age_2"), "init",
       pa$init[row_of(pa, parameter = "growth_ref_age_1")], "equal growth reference ages"),
    mk("P15", "likelihood", "na_cell", row_of(li, component = "length_composition",
                                              target = "fleet_1"), "tails", NA_character_,
       "set the tails to NA"))
}

fuzz_is_opal_error <- function(e) {
  inherits(e, "opal_setup_errors") || any(startsWith(class(e), "opal_"))
}

# The base setup of each model: inputs and the total catch, built once.
fuzz_base_setup <- function(model) {
  key <- paste0("fuzz_base_", model)
  if (is.null(.opal_test_cache[[key]])) {
    s <- setup_quiet(fuzz_base_config(model))
    .opal_test_cache[[key]] <- list(inputs = s$inputs,
                                    catch = sum(s$inputs$data$catch_obs_ysf, na.rm = TRUE))
  }
  .opal_test_cache[[key]]
}

# NULL when the property holds, else a one-line description of the finding.
fuzz_check <- function(e) {
  out <- NULL
  res <- fuzz_check_(e, function(x) out <<- x)
  list(finding = res, outcome = if (is.null(out)) NA_character_ else out)
}

fuzz_check_ <- function(e, note) {
  cfg <- fuzz_apply_edit(fuzz_base_config(e$model), e)
  base <- fuzz_base_setup(e$model)
  setup <- tryCatch(suppressMessages(suppressWarnings(opal_setup(cfg))),
                    error = function(err) err)
  if (inherits(setup, "error")) {
    # A safety-net problem (an ordinary R error after classed problems,
    # reported as setup_errors "A later check ...") is a finding too.
    if (fuzz_is_opal_error(setup) && !is.null(setup$problems) &&
        any(startsWith(setup$problems$text, "A later check"))) {
      note("safety net")
      return(sprintf("safety net fired: %s", conditionMessage(setup)))
    }
    if (fuzz_is_opal_error(setup)) { note("classed error"); return(NULL) }
    note("unclassed error")
    return(sprintf("unclassed error [%s]: %s", paste(class(setup), collapse = "/"),
                   substr(gsub("\\s+", " ", conditionMessage(setup)), 1, 160)))
  }
  note("setup passed")
  catch <- sum(setup$inputs$data$catch_obs_ysf, na.rm = TRUE)
  if (!isTRUE(all.equal(catch, base$catch, tolerance = 1e-8))) {
    return(sprintf("silent catch loss: engine catch %.6g, data catch %.6g", catch, base$catch))
  }
  # The same inputs as the base model: the base objective is checked elsewhere.
  if (identical(setup$inputs, base$inputs)) { note("same inputs as base"); return(NULL) }
  # wcpo_bet's bundled list is not a runnable model (no len_lower; pre-existing).
  if (e$model == "wcpo_bet") { note("not built (wcpo_bet)"); return(NULL) }
  if (e$model != "opakapaka" && !identical(Sys.getenv("OPAL_FUZZ_ALL"), "true")) {
    n <- .fuzz_state$built[e$model]
    if (is.na(n)) n <- 0L
    if (n >= fuzz_big_builds) { note("not built (build cap)"); return(NULL) }
    .fuzz_state$built[e$model] <- n + 1L
  }
  note("built")
  obj <- tryCatch(suppressMessages(suppressWarnings(opal_rtmb(opal_obj(setup)))),
                  error = function(err) err)
  if (inherits(obj, "error")) {
    return(sprintf("opal_obj() failed after setup passed [%s]: %s",
                   paste(class(obj), collapse = "/"),
                   substr(gsub("\\s+", " ", conditionMessage(obj)), 1, 160)))
  }
  f <- tryCatch(suppressWarnings(obj$fn(obj$par)), error = function(err) err)
  if (inherits(f, "error")) return(paste("objective failed:", conditionMessage(f)))
  g <- tryCatch(suppressWarnings(obj$gr(obj$par)), error = function(err) err)
  if (inherits(g, "error")) return(paste("gradient failed:", conditionMessage(g)))
  if (!is.finite(f)) return(sprintf("non-finite objective: %s", format(f)))
  if (!all(is.finite(g))) return(sprintf("non-finite gradient (%d of %d)", sum(!is.finite(g)),
                                         length(g)))
  NULL
}

fuzz_run_all <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cases <- fuzz_cases()
      run_known <- identical(Sys.getenv("OPAL_FUZZ_ALL"), "true") || !fuzz_defaults
      cache <<- lapply(cases, function(e) {
        if (!run_known && e$id %in% names(fuzz_known_failures)) {
          return(list(case = e, result = NA_character_, ran = FALSE))
        }
        t0 <- Sys.time()
        r <- fuzz_check(e)
        list(case = e, result = r$finding, ran = TRUE, outcome = r$outcome,
             secs = as.numeric(Sys.time() - t0, units = "secs"))
      })
      rds <- Sys.getenv("OPAL_FUZZ_RDS")
      if (nzchar(rds)) saveRDS(cache, rds)
    }
    cache
  }
})

test_that("the fuzz cases are fixed and described", {
  skip_on_cran()
  skip_if_not(exists("biology", mode = "function"), "needs biology() (#246)")
  cases <- fuzz_cases()
  # The pinned cases are appended for the default count and seed only (R16).
  n_pinned <- if (fuzz_defaults) length(fuzz_pinned()) else 0L
  expect_length(cases, fuzz_n_cases + n_pinned)
  expect_identical(vapply(cases, `[[`, "", "id"),
                   c(sprintf("F%03d", seq_len(fuzz_n_cases)),
                     if (n_pinned) sprintf("P%02d", seq_len(n_pinned))))
  expect_true(all(nzchar(vapply(cases, `[[`, "", "desc"))))
  expect_true(all(names(fuzz_known_failures) %in% vapply(cases, `[[`, "", "id")))
  expect_true(all(nzchar(fuzz_known_failures)))
  # The configurations the edits start from set up and build.
  for (m in c("opal_baseline", "opakapaka", "io_yft_obs")) {
    expect_s3_class(setup_quiet(fuzz_base_config(m)), "opal_setup")
  }
})

test_that("opal_setup() errors are classed and passing setups build (fuzz)", {
  skip_on_cran()
  skip_if_not(exists("biology", mode = "function"), "needs biology() (#246)")
  res <- fuzz_run_all()
  for (x in res) {
    e <- x$case
    if (!x$ran) {
      next
    }
    expect(is.null(x$result), sprintf("%s -> %s", e$desc, x$result))
  }
  known <- Filter(function(x) !x$ran, res)
  if (length(known)) {
    skip(sprintf("%d known failures not run (fuzz_known_failures): %s", length(known),
                 paste(vapply(known, function(x) x$case$id, ""), collapse = " ")))
  }
})

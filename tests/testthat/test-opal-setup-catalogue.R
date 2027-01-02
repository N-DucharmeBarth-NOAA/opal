# Every setup message of the specification's catalogue is triggered by a test
# (CONFIG-SPEC section 9, stage 1a key test; #243).

# The ids of sections 9.4 and 9.5 that test-opal-setup.R (or the test file
# named) triggers. Ids marked "from stage n" in the specification cannot fire
# on the stage 1a engine and are tested with the stage that raises them.
setup_catalogue_tested <- c(
  # 9.4
  "setup_reference", "setup_integer_code", "setup_option", "setup_setting", "setup_transform",
  "setup_calendar", "setup_no_version", "setup_timing_missing", "setup_catch_shares",
  "setup_fraction", "setup_parameter_value", "setup_share_conflict", "setup_prior",
  "setup_likelihood", "setup_bins", "setup_bins_rebinned", "setup_bins_grid_short",
  "setup_duplicate", "setup_version_overlap", "setup_partition_group", "setup_pool_share",
  "setup_phases", "setup_units_converted", "setup_legacy_recomputed",
  # added by #243
  "setup_argument", "setup_config_format", "setup_phase_table", "setup_version_no_data",
  "setup_catchability_centred", "setup_defaults", "setup_composition_n", "setup_errors",
  # added by #337 (CONFIG-SPEC 5.12a)
  "setup_selectivity_value", "setup_selectivity_no_grid", "setup_selectivity_plateau",
  "setup_selectivity_implausible_width", "setup_selectivity_outside_grid",
  "setup_selectivity_grid",
  # added by #298
  "setup_length_grid_missing", "setup_new_engine_only", "setup_inputs_unavailable",
  "setup_catch_interval", "setup_composition_snapshot", "setup_composition_outside",
  # added by #299
  "setup_mortality_length_bins", "setup_spawning_youngest", "setup_spawning_youngest_only",
  # added by #303
  "setup_outputs",
  # added by #304
  "setup_length_grid_tails",
  # added by #360
  "setup_legacy_import", "setup_growth_ages", "setup_growth_length", "setup_growth_sd", "setup_bins_grid_start",
  # added by #435
  "setup_default_fecundity", "setup_fecundity_part_default", "setup_fecundity_not_weight",
  # added by #302
  "setup_catchability_unit", "setup_catchability_start", "setup_config_migrated",
  "setup_catchability_mixed",
  # 9.5
  "stage_catch_method", "stage_catch_timing", "stage_catch_interval",
  "stage_observation_timing", "stage_composition_form", "stage_biology_timing",
  "stage_spawning", "stage_recruitment", "stage_versions", "stage_selectivity_form",
  "stage_deviations", "stage_random_effects", "stage_survival_error", "stage_initial_state",
  "stage_sex", "stage_area", "stage_morph", "stage_outputs", "stage_catch_likelihood",
  "stage_catchability_form", "stage_age_data", "stage_retention",
  "stage_distribution")

# Tested in other files (the id and the file).
setup_catalogue_elsewhere <- c(
  setup_version_overlap = "test-opal-structure.R",
  setup_bias_adjustment = "test-spec-359-messages.R",
  composition_no_catch = "test-composition-no-catch.R",
  setup_legacy_random_bounds = "test-opal-legacy.R",
  setup_bins_rebinned = "test-io-yft-new-interface-part1.R",
  setup_dispersion_unused = "test-verb-gaps.R",
  setup_dispersion_missing = "test-opal-setup-gaps.R",
  setup_name_text = "test-opal-setup-gaps.R",
  setup_bins_narrow = "test-opal-setup-gaps.R",
  setup_parameter_unused = "test-engine-inputs.R",
  setup_composition_samples = "test-setup-start-messages.R",
  setup_dm_integerization = "test-setup-start-messages.R",
  setup_truncate_tails = "test-truncate-tails.R",
  config_selectivity_clamped = "test-opal-legacy.R",
  setup_bias_adjustment_fixed = "test-silent-changes.R",
  setup_bias_adjustment_unused = "test-bias-adjustment-v7.R",
  setup_deviation_prior = "test-bias-adjustment-v7.R",
  setup_deviation_weight = "test-bias-adjustment-v7.R",
  setup_deviation_weight_zero = "test-bias-adjustment-v7.R",
  setup_length_grid_missing = "test-engine-inputs.R",
  setup_new_engine_only = "test-engine-inputs.R",
  setup_inputs_unavailable = "test-engine-inputs.R",
  setup_composition_snapshot = "test-engine-records.R",
  setup_composition_outside = "test-engine-records.R",
  setup_mortality_length_bins = "test-engine-inputs.R",
  setup_dirichlet_empty = "test-engine-objective.R",
  setup_dirichlet_zero = "test-engine-objective.R",
  setup_outputs = "test-outputs-v7-fits.R",
  setup_weight_of_selected = "test-messages-v7.R",
  setup_prior_random = "test-messages-v7.R",
  setup_random_density = "test-usability-v7.R",
  setup_spawning_youngest = "test-engine-walk.R",
  setup_spawning_youngest_only = "test-engine-walk.R",
  setup_length_grid_tails = "test-length-grid-tails.R",
  setup_legacy_import = "test-min-age-imports.R",
  setup_growth_ages = "test-min-age-imports.R",
  setup_growth_length = "test-min-age-imports.R",
  setup_growth_sd = "test-min-age-imports.R",
  setup_bins_grid_start = "test-min-age-imports.R",
  setup_default_fecundity = "test-default-fecundity.R",
  setup_fecundity_not_weight = "test-default-fecundity.R",
  setup_fecundity_part_default = "test-default-fecundity.R",
  setup_catchability_unit = "test-catchability-unit.R",
  setup_catchability_start = "test-catchability-unit.R",
  setup_config_migrated = "test-catchability-unit.R",
  setup_catchability_mixed = "test-catchability-unit.R",
  setup_average_catchability = "test-average-catchability.R",
  setup_average_catchability_bounds = "test-average-catchability.R",
  setup_average_catchability_held = "test-average-catchability.R")

# The source tree: OPAL_SOURCE_ROOT (set in CI, where R CMD check and covr
# run the tests from the installed package), else the checkout the tests run
# from. dev/ is build-ignored, so neither exists in a built package alone.
source_root <- function() {
  root <- Sys.getenv("OPAL_SOURCE_ROOT")
  if (nzchar(root)) {
    if (!file.exists(file.path(root, "dev", "CONFIG-SPEC.md"))) {
      stop("OPAL_SOURCE_ROOT is set but holds no dev/CONFIG-SPEC.md: ", root)
    }
    return(root)
  }
  root <- test_path("..", "..")
  if (file.exists(file.path(root, "dev", "CONFIG-SPEC.md"))) root else NULL
}

spec_path <- function() {
  root <- source_root()
  if (is.null(root)) NULL else file.path(root, "dev", "CONFIG-SPEC.md")
}

# The ids of the rows of a section's tables: the first cell, `id` in
# backticks.
spec_ids <- function(lines, from, to) {
  a <- grep(from, lines, fixed = TRUE)[1]
  b <- grep(to, lines, fixed = TRUE)[1]
  rows <- lines[(a + 1L):(b - 1L)]
  ids <- regmatches(rows, regexpr("^\\| `[a-z0-9_]+`", rows))
  list(ids = sub("^\\| `([a-z0-9_]+)`$", "\\1", ids), rows = rows)
}

test_that("every section 9.4 and 9.5 id is tested, and every one tested is in the spec", {
  path <- spec_path()
  skip_if(is.null(path), "dev/CONFIG-SPEC.md is not in this tree (built package)")
  lines <- readLines(path, warn = FALSE)
  s94 <- spec_ids(lines, "### 9.4 `opal_setup()`: validation", "### 9.5")
  s95 <- spec_ids(lines, "### 9.5 `opal_setup()`: not available on this engine", "### 9.6")
  later <- s94$ids[vapply(s94$ids, function(id) {
    row <- s94$rows[grepl(sprintf("^\\| `%s`", id), s94$rows)][1]
    grepl("from stage [0-9]", row)
  }, logical(1))]
  spec <- setdiff(c(s94$ids, s95$ids), later)
  expect_identical(setdiff(spec, c(setup_catalogue_tested, names(setup_catalogue_elsewhere))),
                   character())
  added <- c("setup_argument", "setup_errors")
  expect_identical(setdiff(setup_catalogue_tested, c(spec, added)), character())
})

# Whether a test file asserts an id: after comments are dropped, a line with
# one of the assertion forms (expect_setup_error() or expect_setup_message()
# with the id as their second argument; expect_s3_class() with class
# "opal_<id>"; `class = "opal_<id>"` in expect_error(), expect_warning(),
# expect_message() or expect_condition()). Negative forms (expect_no_*(),
# expect_false(inherits(...))) do not count. A grep cannot prove an
# assertion; the firm check is dropping the id and watching its test fail.
id_asserted <- function(id, lines) {
  code <- sub("#.*$", "", lines)
  forms <- c(
    sprintf("expect_setup_(error|message)\\([^,]+,\\s*\"%s\"", id),
    sprintf("expect_s3_class\\([^,]+,\\s*\"opal_%s\"", id),
    sprintf("class\\s*=\\s*\"opal_%s\"", id))
  hit <- Reduce(`|`, lapply(forms, grepl, x = code))
  # class = on its own continuation line: the call it belongs to is the
  # nearest expect_*() opened above; negative calls do not count.
  ok <- vapply(which(hit), function(i) {
    if (!grepl("class\\s*=", code[i]) || grepl("expect_(setup_|s3_class)", code[i])) return(TRUE)
    above <- rev(code[seq_len(i)])
    call <- above[grepl("expect_[a-z_0-9]+\\(", above)][1]
    !is.na(call) && grepl("expect_(error|warning|message|condition)\\(", call) &&
      !grepl("expect_no_", call)
  }, logical(1))
  any(ok)
}

test_that("the assertion matcher ignores comments and negative mentions", {
  expect_true(id_asserted("setup_x", 'expect_setup_error(cfg, "setup_x", "text")'))
  expect_true(id_asserted("setup_x", 'expect_s3_class(e, "opal_setup_x")'))
  expect_true(id_asserted("setup_x", c('expect_error(f(),', '  "text", class = "opal_setup_x")')))
  expect_false(id_asserted("setup_x", '# expect_setup_error(cfg, "setup_x")'))
  expect_false(id_asserted("setup_x", 'x <- 1 # "setup_x"'))
  expect_false(id_asserted("setup_x", 'expect_false(inherits(e, "opal_setup_x"))'))
  expect_false(id_asserted("setup_x", 'expect_no_message(f(), class = "opal_setup_x")'))
  expect_false(id_asserted("setup_x", 'tryCatch(f(), opal_setup_x = function(e) e)'))
})

test_that("every id listed as tested is asserted by class in its test file", {
  # An id counts as tested only when a test asserts it, so a test that stops
  # on another id cannot pass for it.
  files <- c(setup_catalogue_elsewhere,
             stats::setNames(rep("test-opal-setup.R", length(setup_catalogue_tested)),
                             setup_catalogue_tested))
  files <- files[!duplicated(names(files))]
  text <- lapply(unique(files), function(f) readLines(test_path(f), warn = FALSE))
  names(text) <- unique(files)
  asserted <- vapply(names(files), function(id) id_asserted(id, text[[files[[id]]]]),
                     logical(1))
  expect_identical(names(files)[!asserted], character())
})

test_that("every setup_ and stage_ id the package raises is in the catalogue", {
  path <- spec_path()
  skip_if(is.null(path), "dev/CONFIG-SPEC.md is not in this tree (built package)")
  r_dir <- file.path(source_root(), "R")
  skip_if(!dir.exists(r_dir), "R/ sources are not in this tree")
  code <- unlist(lapply(list.files(r_dir, "\\.R$", full.names = TRUE), readLines, warn = FALSE))
  raised <- unique(unlist(regmatches(code, gregexpr("\"(setup|stage)_[a-z_]+\"", code))))
  raised <- gsub("\"", "", raised)
  spec <- readLines(path, warn = FALSE)
  in_spec <- vapply(raised, function(id) any(grepl(sprintf("`%s`", id), spec, fixed = TRUE)),
                    logical(1))
  expect_identical(raised[!in_spec], character())
})

# The ids given to .opal_abort(), .opal_warn(), .opal_inform() and
# .opal_condition() in R/, and the
# opal_ classes given to warningCondition(), errorCondition() and
# messageCondition(), read from the parsed code (so comments and strings
# elsewhere do not count). Ids built in a variable (the stage_ ids) are covered
# by the test above.
raised_ids <- function(r_dir) {
  ids <- character()
  strings <- function(x) {
    if (is.character(x)) return(x)
    if (!is.call(x)) return(character())
    unlist(lapply(as.list(x)[-1L], strings))
  }
  walk <- function(x) {
    if (is.call(x) && is.name(x[[1L]]) &&
        as.character(x[[1L]]) %in% c("warningCondition", "errorCondition", "messageCondition")) {
      classes <- strings(as.list(x)[["class"]])
      ids <<- c(ids, sub("^opal_", "", grep("^opal_[a-z0-9_]+$", classes, value = TRUE)))
    }
    if (is.call(x) && is.name(x[[1L]]) &&
        as.character(x[[1L]]) %in%
          c(".opal_abort", ".opal_warn", ".opal_inform", ".opal_condition") &&
        is.character(x[[2L]])) {
      ids <<- c(ids, x[[2L]])
    }
    if (is.call(x) || is.pairlist(x) || is.expression(x)) {
      parts <- as.list(x)
      for (k in seq_along(parts)) {
        if (!identical(parts[[k]], quote(expr = ))) walk(parts[[k]])
      }
    }
  }
  for (file in list.files(r_dir, "\\.R$", full.names = TRUE)) {
    for (expression in parse(file, keep.source = FALSE)) walk(expression)
  }
  sort(unique(ids))
}

# The ids in section 9's tables: the first cell of each row, which may name
# several.
catalogue_rows <- function(path) {
  lines <- readLines(path, warn = FALSE)
  section <- lines[grep("^## 9\\. ", lines)[1L]:grep("^## 10\\. ", lines)[1L]]
  first <- sub("^(\\|[^|]*\\|).*$", "\\1", section[grepl("^\\|", section)])
  unique(gsub("`", "", unlist(regmatches(first, gregexpr("`[a-z0-9_]+`", first)))))
}

test_that("every id raised in R/ has a row in section 9", {
  path <- spec_path()
  skip_if(is.null(path), "dev/CONFIG-SPEC.md is not in this tree (built package)")
  r_dir <- file.path(source_root(), "R")
  skip_if(!dir.exists(r_dir), "R/ sources are not in this tree")
  ids <- raised_ids(r_dir)
  expect_true(all(c("setup_argument", "estimates_config", "composition_argument",
                    "converged_at_bounds", "posterior_at_bounds", "attach_eval_error") %in% ids))
  expect_identical(setdiff(ids, catalogue_rows(path)), character())
})

# Rows for messages a later stage raises (section 9's text).
later_stage_ids <- c("config_catch_pulse_month", "config_catch_spread",
                     "setup_biology_interpolated", "setup_selectivity_length_partitions")

test_that("every id in section 9's tables is in R/, but for the later stages'", {
  path <- spec_path()
  skip_if(is.null(path), "dev/CONFIG-SPEC.md is not in this tree (built package)")
  r_dir <- file.path(source_root(), "R")
  skip_if(!dir.exists(r_dir), "R/ sources are not in this tree")
  code <- unlist(lapply(list.files(r_dir, "\\.R$", full.names = TRUE), function(file) {
    d <- utils::getParseData(parse(file, keep.source = TRUE))
    d$text[d$token == "STR_CONST"]
  }))
  strings <- sub("^opal_", "", gsub("^[\"']|[\"']$", "", code))
  expect_identical(setdiff(catalogue_rows(path), c(strings, later_stage_ids)), character())
})

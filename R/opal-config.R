# opal_config(): the configuration object (#239) ----------------------------------
#
# dev/CONFIG-SPEC.md sections 2, 5.1, 5.2, 5.13 and 6.1. A configuration is a
# named list of tables: the data (an opal_data), the derived calendar, the
# settings and the configuration tables of section 5. #239 writes the
# calendar, the settings and the data-determined rows of `timing` (catch
# shares and observation times); #240 (R/config-parameters.R) writes
# parameters and likelihood (phases stays empty); #241
# (R/opal-structure.R) writes the structure tables (partitions, the
# spawning row of timing, versions, version_map, recruitment, spawning,
# outputs) and the length-grid settings.

# Columns and types of each configuration table (CONFIG-SPEC section 5), in
# the object's order after `data`.
.opal_config_schema <- list(
  calendar = c(step = "int", year = "int", step_in_year = "int", t_start = "dbl", dt = "dbl"),
  settings = c(setting = "chr", target = "chr", value = "list"),
  partitions = c(partition = "chr", sex = "chr", area = "chr", morph = "chr",
                 natal_origin = "chr", origin = "chr"),
  partition_groups = c(group = "chr", partition = "chr", origin = "chr"),
  timing = c(process = "chr", target = "chr", step = "int", year = "int", month = "int",
             season = "int", fraction = "dbl", fraction_end = "dbl", share = "dbl",
             origin = "chr"),
  versions = c(quantity = "chr", version = "chr", form = "chr", basis = "chr",
               deviation = "chr", effect = "chr", origin = "chr"),
  version_map = c(quantity = "chr", target = "chr", step = "int", month = "int",
                  group = "chr", version = "chr", origin = "chr"),
  recruitment = c(pool = "chr", delay = "int", fraction = "dbl", group = "chr",
                  share = "dbl", deviations = "chr", origin = "chr"),
  spawning = c(group = "chr", pool = "chr", output = "chr", share = "dbl", origin = "chr"),
  parameters = c(quantity = "chr", parameter = "chr", version = "chr", target = "chr",
                 group = "chr", index = "int", init = "dbl", transform = "chr",
                 lower = "dbl", upper = "dbl", estimate = "lgl", share = "chr",
                 phase = "int", random = "lgl", prior = "chr", prior_par1 = "dbl",
                 prior_par2 = "dbl", prior_lambda = "dbl", origin = "chr"),
  likelihood = c(component = "chr", target = "chr", group = "chr", use = "lgl", lambda = "dbl",
                 distribution = "chr", var_adjust = "dbl", n_cap = "dbl",
                 add_to_comp = "dbl", min_size = "dbl", max_size = "dbl", tails = "chr",
                 form = "chr", length_time = "chr", origin = "chr"),
  outputs = c(quantity = "chr", target = "chr", age_lower = "dbl", age_upper = "dbl",
              adreport = "lgl", by_partition = "lgl", origin = "chr"),
  phases = c(phase = "int", quantity = "chr", parameter = "chr", version = "chr",
             target = "chr", group = "chr", index = "int", free = "lgl"))

# The settings of CONFIG-SPEC section 5.2: type and allowed values. `write`
# marks those opal_config() always writes; the others are accepted when
# present: the length grid and its edge tolerance (written by #241 when the
# data have length compositions or the grid is given, else from growth by
# #246), n_age (#246) and the weight grid (legacy preset, #242).
# `global` settings apply to the whole model and take no target. `preset`
# records opal_config()'s preset (#242 reads it); `config_format` the format
# of the tables (.opal_config_format; #285, reservation R1).
.opal_settings_spec <- list(
  config_format = list(type = "int", write = TRUE, global = TRUE),
  preset = list(type = "chr", write = TRUE, global = TRUE, options = c("default", "legacy")),
  dt = list(type = "dbl", write = TRUE, global = TRUE),
  year_start_month = list(type = "int", write = TRUE, global = TRUE),
  first_year = list(type = "int", write = TRUE, global = TRUE),
  last_year = list(type = "int", write = TRUE, global = TRUE),
  first_catch_step = list(type = "int", write = TRUE, global = TRUE),
  catch_method = list(type = "chr", write = TRUE, global = TRUE,
                      options = c("harvest_rate", "pope", "continuous")),
  catch_newton_steps = list(type = "int", write = TRUE),
  f_cap = list(type = "dbl", write = TRUE),
  catch_penalty_cv = list(type = "dbl", write = TRUE),
  catch_spread_warning = list(type = "dbl", write = TRUE),
  biology_timing = list(type = "chr", write = TRUE,
                        options = c("auto", "exact", "interpolated")),
  biology_grid_months = list(type = "int", write = TRUE),
  n_age = list(type = "int", write = FALSE),
  min_age = list(type = "dbl", write = TRUE),
  # Only in an import whose growth has other ages: .opal_first_growth_age().
  growth_first_age = list(type = "dbl", write = FALSE),
  length_units = list(type = "chr", write = TRUE, global = TRUE, dimension = "length"),
  mass_units = list(type = "chr", write = TRUE, global = TRUE, dimension = "mass"),
  count_units = list(type = "chr", write = TRUE, global = TRUE, dimension = "count"),
  length_bin_start = list(type = "dbl", write = FALSE, global = TRUE),
  length_bin_width = list(type = "dbl", write = FALSE, global = TRUE),
  length_bin_count = list(type = "int", write = FALSE, global = TRUE),
  weight_bin_start = list(type = "dbl", write = FALSE, global = TRUE),
  weight_bin_width = list(type = "dbl", write = FALSE, global = TRUE),
  weight_bin_count = list(type = "int", write = FALSE, global = TRUE),
  length_edge_tol = list(type = "dbl", write = FALSE, global = TRUE),
  weight_edge_tol = list(type = "dbl", write = FALSE, global = TRUE),
  composition_require_aligned = list(type = "lgl", write = TRUE, global = TRUE),
  growth_plus_group = list(type = "chr", write = TRUE,
                           options = c("none", "ss3_approximation")),
  # opal_config() writes it too, but a configuration written before #304 has none:
  # .opal_length_grid_tails().
  length_grid_tails = list(type = "chr", write = FALSE, global = TRUE,
                           options = c("renormalise", "accumulate")),
  # Written too; a configuration of format 2 has none (R/config-catchability.R).
  catchability_unit = list(type = "chr", write = FALSE, global = TRUE,
                           options = c("centred", "uncentred")),
  # Written too; a configuration without it is "no" (R/average-catchability.R).
  average_catchability = list(type = "chr", write = FALSE, global = TRUE,
                              options = c("auto", "yes", "no")),
  initial_state = list(type = "chr", write = TRUE,
                       options = c("equilibrium", "equilibrium_catch", "solve_initial_f",
                                   "depletion", "spin_up")),
  prior_mapped_only = list(type = "lgl", write = TRUE))

# The value of `length_grid_tails` that each preset writes (#304), the only place that says so.
# The default preset gets "accumulate" together with the new engine as the default engine (decided
# 2026-12-30), because the 0.2.0 engine cannot run it.
.opal_preset_length_grid_tails <- c(default = "renormalise", legacy = "renormalise")

# The value of `length_grid_tails` or `catchability_unit` that the preset of `cfg` writes, or
# NULL for a preset that does not exist.
.opal_setting_of_preset <- function(cfg, name) {
  values <- switch(name, length_grid_tails = .opal_preset_length_grid_tails,
                   catchability_unit = .opal_preset_catchability_unit)
  as.list(values)[[.opal_setting(cfg, "preset", "")]]
}

# How a configuration treats fish beyond its length grid. One without the setting was written
# when "renormalise" was the only rule.
.opal_length_grid_tails <- function(cfg) .opal_setting(cfg, "length_grid_tails", "renormalise")

# The configuration format this package writes and reads (CONFIG-SPEC section
# 5.2, reservation R1): a new table, a new column or a change of what a key
# means increments it. opal_setup() (#243) rejects a configuration of a
# newer format and of format 1, and reads one of format 2 as format 3, in which
# catchability has a unit (#302, .opal_migrate_config()).
.opal_config_format <- 3L

# The stage that adds each catch method (CONFIG-SPEC section 9.5).
.opal_catch_method_stage <- c(pope = "6 (Pope's approximation with data-driven pulses)",
                              continuous = "10 (continuous F)")

#' Model configuration
#'
#' `opal_config()` creates the configuration of an assessment from its data:
#' one object holding every configuration table, with defaults from the data
#' and the step length. Everything the model does that is not an
#' observation is here, in tables that can be read and edited directly
#' (`cfg$timing`, `cfg$settings`); the object is the tables, nothing is
#' hidden.
#'
#' **Calendar.** The model runs in steps of `dt` years (1 annual, 1/2, 1/3,
#' 1/4 quarterly, 1/6 or 1/12 monthly) from model year `first_year` to
#' `last_year`. A model year starts in `year_start_month` and is named by the
#' calendar year it ends in: with `year_start_month = 10`, October 2020 to
#' September 2021 is model year 2021. `cfg$calendar` has one row per step
#' (`step`, model `year`, `step_in_year`, `t_start` the calendar time of the
#' step's start in decimal years, and `dt`). It is derived from the settings
#' and not edited.
#'
#' **Time of a data row.** A row covers months: its month, its season's
#' months, or the twelve months of its calendar year (annual rows). Its
#' calendar time is the midpoint of those months. A season whose months
#' cross the year end is named by the calendar year it ends in: year 2001,
#' season December-February, is December 2000 to February 2001, with its
#' midpoint in mid-January 2001.
#'
#' * An index or composition row belongs to the step that contains its
#'   midpoint, at its exact fraction of the step.
#' * A catch row whose months fall in more than one step (annual catch in a
#'   quarterly model, a season that straddles a step or the model year's
#'   start) is split across those steps by month share (the row's months in
#'   the step / the row's months), with a message. The shares are rows of
#'   `cfg$timing` (with the row's `year`, `month` and `season`) and can be
#'   edited.
#'
#' **Timing.** `cfg$timing` holds the fraction of the step at which each
#' catch and observation is taken. On this version of the engine every
#' catch and observation is at the start of its step (`fraction = 0`), as in
#' opal 0.2.0; later stages default to the data's own times.
#'
#' **Settings.** `cfg$settings` has one row per setting (`setting`, `target`,
#' `value`), including the model's units: `length_units` (`"cm"`),
#' `mass_units` (`"kg"`) and `count_units` (`"1000s"`), so the model's
#' biomass is in tonnes. Observations in other named units are converted to
#' these when the model is set up. `config_format` records the format of the
#' tables (2 in this version; read-only): a configuration saved now can be
#' told apart from, and upgraded to, a later format.
#'
#' **Catch method.** `"harvest_rate"` (opal 0.2.0's method), `"pope"` and
#' `"continuous"` are accepted; only `"harvest_rate"` runs on this version of
#' the engine. The other two are kept in the configuration (with a message
#' naming the stage that adds them).
#'
#' **Parameters and likelihood.** `cfg$parameters` holds every estimated or
#' fixed numeric input with its value, bounds, phase and prior, and
#' `cfg$likelihood` the weight and options of each data set; both start with
#' defaults from the data (see [opal_config_parameters] and
#' [opal_config_likelihood]). `cfg$phases` is empty by default.
#'
#' **Structure.** The defaults describe what this version of the engine runs:
#' one partition (`cfg$partitions`, group `"all"` in
#' `cfg$partition_groups`); one spawning pool, `"stock"`, fed by every fish
#' (`cfg$spawning`), with spawning at the step boundary after ageing
#' (`fraction = 1`, a `"spawning"` row of `cfg$timing`) and its recruits
#' settling at that boundary in age class 1 (`cfg$recruitment`); one version
#' per fleet of length selectivity (`"logistic"`) and of age selectivity
#' (`"none"`, switched off), one catchability version per index and one
#' stock-recruit version per pool (`cfg$versions`), each applying to its
#' fleet, index or pool at every step (`cfg$version_map`; an index uses the
#' selectivity of its fleet); and the four quantities opal 0.2.0 reports with
#' standard errors (`cfg$outputs`; its `target`, `age_lower` and `age_upper`
#' are `NA`, the population at all ages; [opal_update()] says what else the new
#' engine reports). Blocks, seasons, mirrors and
#' partition-specific versions are rows of `cfg$version_map`. Each row of
#' these tables and of `cfg$timing` says who wrote it in `origin`
#' (`"default"`, `"preset"`, `"data"` or `"user"`).
#'
#' **First age class.** Age class `k` has the age `min_age + (k - 1) * dt` years.
#' With `min_age = 0` the recruits are fish of age 0, as in Stock Synthesis. All
#' ages of a model follow it: the reference ages of growth, `growth_t50`,
#' `growth_age_offset` and the K multipliers, vectors at age, selectivity at age,
#' and the ages that tables and plots show. A model with `min_age = 0` equals one
#' with `min_age = dt` whose ages are all one step higher, except for two formulas of
#' Stock Synthesis that read the age of the oldest class itself:
#' `growth_plus_group = "ss3_approximation"` and, slightly, double normal
#' selectivity at age.
#' Below the first reference age the growth curve goes on, so a fish of age 0 can
#' differ from that of Stock Synthesis, which grows it in a straight line from the
#' first length bin, and `biology()` stops when its mean length is not above 0.
#' `min_age = 0` needs the new engine (`opal_setup(cfg, engine = "event_walk")`):
#' that of opal 0.2.0 counts the ages of growth from one step. A model imported by
#' [opal_from_legacy()] keeps its growth, counted from one step.
#'
#' **CV of length.** With growth variability `"cv"`, fish younger than the first
#' reference age have its CV and those of the second and older that of the second,
#' as in Stock Synthesis. The legacy preset continues the straight line between
#' the two, as opal 0.2.0 does, and [opal_setup()] warns where that gives an SD not
#' above 0.
#'
#' **Length bins.** The model's length bins are uniform, set by the settings
#' `length_bin_start`, `length_bin_width` and `length_bin_count` (in
#' `length_units`). By default they come from the length compositions (with
#' a message): the width is the largest of the samples' most common bin
#' widths whose bins, in every sample, fall on one grid; the grid runs from
#' its point at or below the smallest lower edge to the largest upper edge.
#' An odd first or last bin does not shift the grid. `length_bins` sets the
#' bins instead; `print()` shows them.
#' Samples whose edges are off the grid are rebinned when the model is set
#' up (by fractional overlap, with a message), or rejected when the setting
#' `composition_require_aligned` is `TRUE`. Without length compositions no
#' grid is written.
#'
#' **Fish beyond the length bins.** Lengths at age are normally distributed, so
#' some fish are shorter than the first bin or longer than the last. The setting
#' `length_grid_tails` says what happens to them. `"renormalise"`, the value of
#' both presets, cuts the lengths of each age at the bins and rescales the rest
#' to sum to 1. `"accumulate"` counts them in the first and the last bin, as
#' Stock Synthesis does; it needs the new engine
#' (`opal_setup(cfg, engine = "event_walk")`). Weight, maturity, selectivity and
#' natural mortality at length are those of the middle of the bin, also for the
#' fish counted in it from beyond. The two hardly differ when the bins cover the
#' fish. Change it with `setting(cfg, "length_grid_tails", "accumulate")`;
#' the starting value of B0 that `opal_config()` has already written stays as it
#' is.
#' When the new engine becomes the default one, the default preset will change to
#' `"accumulate"`; the legacy preset keeps `"renormalise"`.
#'
#' **The unit of catchability.** The setting `catchability_unit` says what the
#' `catchability` rows of `cfg$parameters` are, with their bounds and priors.
#' `"centred"`, the value of both presets, is relative to the mean of the
#' predictions of the index, as in opal 0.2.0. `"uncentred"` is the usual
#' catchability: the prediction is that value times the vulnerable stock, in
#' biomass (`mass_units` x `count_units`) for an index in weight, else in
#' numbers (`count_units`). So with the default units a value of 0.002 for an
#' index in numbers is 0.002 index units for every 1000 vulnerable fish. With
#' `index_creep` it is the catchability at the first row of the index, which the
#' creep then raises row by row. With `index_hyperstability` other than 1 the
#' catchability changes with the stock, and the value is that of the unfished
#' stock: the index per tonne (or per 1000 fish) when the stock is unfished. So
#' estimated hyperstability, stock and predictions are those of `"centred"`, but
#' for the prior; a value that is fixed or shared by several indices ties
#' them at the unfished stock (with the selectivity and weight of the first
#' observation of each index that is used). It needs the new engine
#' (`opal_setup(cfg, engine = "event_walk")`). With one estimated value for
#' each index, both give the same penalised fit but for the prior on it and for bounds
#' that are reached. They are different models
#' * with random effects (`random` in `cfg$parameters`, as random recruitment
#'   deviations), because the mean of the predictions depends on the effects that
#'   are integrated out, so B0 and the other estimates differ. opal averages over
#'   `"uncentred"` catchability too, unless you switch that off (next section); without
#'   a prior on catchability the fit is then nearly that of `"centred"`. MCMC without a
#'   prior on catchability gives the same posterior in both;
#' * when a value is fixed, or used by several indices: only
#'   `"uncentred"` then says something about the size of the stock.
#'
#' So change it when
#' catchability is known, when indices share it or when a prior on it is meant.
#' `cfg <- setting(cfg, "catchability_unit", "uncentred")` converts the
#' rows; an edit of `cfg$settings` does not. When the new engine becomes the
#' default one, the default preset will change to `"uncentred"`; the legacy
#' preset, and every configuration already written, keeps `"centred"`.
#'
#' **Averaging over catchability.** A model with random effects, such as random
#' recruitment deviations, is fitted by averaging over all the values that the
#' deviations can have, each weighted by how well it agrees with the data. The
#' setting `average_catchability` says whether catchability is treated in the same
#' way:
#' * `"auto"`, the value of both presets: yes with `catchability_unit =
#'   "uncentred"`, no with `"centred"`;
#' * `"yes"`: in both units;
#' * `"no"`: never. Catchability is estimated like B0.
#'
#' So `cfg <- setting(cfg, "average_catchability", "no")` switches it off, and
#' `setting(cfg, "average_catchability")` shows what a configuration has. One
#' written before the setting existed does not average.
#'
#' It does nothing in a model without random effects. Why average? An uncentred
#' catchability goes up when the stock goes down, so each set of deviations has a best
#' catchability of its own. Held at one value for all of them, as with `"no"`, it
#' gives weight to the deviations that suit that value. In simulations of a small model
#' with a known `sigma_r` B0 was then less accurate, clearly so when the index covered only
#' the last years. With `sigma_r` estimated too the errors differed little, but more fits
#' found no estimate without averaging.
#' With averaging, and without a prior on catchability, both units give the same B0 with
#' the same standard error.
#'
#' In a model that averages over catchability
#' * its bounds have no effect in the fit. [opal_setup()] says so for bounds that you gave;
#'   a prior keeps catchability in a range. For example, for an index "cpue":
#'   `cfg <- priors(cfg, "catchability", version = "cpue", prior = "lognormal",
#'   par1 = 0.002, par2 = 0.5)`;
#' * [opal_mcmc()] samples catchability with everything else, within its bounds, so the
#'   posterior is the same whatever the setting. Only `opal_mcmc(x, laplace = TRUE)`
#'   averages as the fit does, without the bounds;
#' * catchability is still estimated: [opal_estimates()] and [opal_catchability()] give
#'   it, with its standard error, and a prior on it counts. A fixed value stays fixed, and
#'   a value for several indices or with a `share` label is averaged over once;
#' * a value that no observation and no prior says anything about is held at its
#'   start, with a message;
#' * with phases, catchability is estimated like B0 in the phases before the last, and the last
#'   phase starts from there;
#' * catchability has no [opal_profile()] and no jittered starts ([opal_jitter()]), and the
#'   objective cannot be compared with that of a fit that does not average;
#' * simulated data ([opal_rtmb()]) keep its value.
#'
#' The column `random` of `cfg$parameters` is another way to say that catchability is
#' averaged over, and it wins: with `TRUE` in all rows of catchability it is a random effect
#' whatever the setting, also with `"no"`. The fit is the same. Use it only when
#' catchability is a quantity that varies, with the prior as the distribution that
#' it is drawn from, for example one value for each of several blocks of years: opal then treats it
#' as it treats the recruitment deviations, so it has to wait for the last phase. In every
#' other case use the setting.
#'
#' **Defaults from the data.** Each fleet's selectivity starts from its
#' compositions (the mode and the lengths where the pooled composition is
#' half the mode), each index's catchability from its scale (geometric
#' mean), and, with `biology`, B0 from the catch (an unfished
#' population whose total biomass is 20 times the largest annual catch).
#' Under the default preset, B0, catchability, selectivity and growth
#' parameters get opal 0.2.0's prior types and SDs centred on their
#' starting values, and compositions use the Dirichlet-multinomial with the
#' dispersion estimated per fleet (see [opal_data_weights()] after a fit). A
#' message lists each default and the rule that gave it; the rules are in
#' [opal_config_parameters].
#'
#' Messages and errors are conditions with classes `opal_<id>` and
#' `opal_condition` (see [opal_data()]), for example
#' `opal_config_dt_default` or `opal_config_catch_split`.
#'
#' @param data An [opal_data()] object. An `opal_config` given on its own is
#'   checked and returned unchanged.
#' @param dt Step length in years; `1 / dt` and `12 * dt` must be whole
#'   numbers. `NULL` uses annual steps, with a message.
#' @param catch_method `"harvest_rate"`, `"pope"` or `"continuous"`; `NULL`
#'   uses the method this version of the engine runs (`"harvest_rate"`), with
#'   a message.
#' @param preset `"default"` or `"legacy"` (opal 0.2.0's structure), recorded
#'   as the `preset` setting. Both write the same structure tables. The
#'   default preset also writes the Dirichlet-multinomial for compositions,
#'   with an estimated dispersion per fleet, and default priors; the legacy
#'   preset keeps opal 0.2.0's multinomial without default priors, and gives
#'   the rows written as defaults origin `"preset"`. [opal_from_legacy()]
#'   imports an opal 0.2.0 model with the legacy preset.
#' @param biology The biological inputs of a new stock, from [biology()]:
#'   written as rows (growth, natural mortality, maturity, length-weight,
#'   stock-recruitment), with starting values derived from the data (see
#'   Defaults from the data). `NULL` writes no biology rows.
#' @param year_start_month Month (1-12) in which a model year starts.
#' @param first_year,last_year First and last model years; `NULL` for the
#'   range of the data. Data outside them are not used (with a warning).
#'   When they come from the data, and the catch starts after the first
#'   fishing month of the first year or stops before the last fishing month
#'   of the last year, a warning says so: the harvest rate of such a year is
#'   too low. Annual catch does this at both ends when model years do not
#'   start in January.
#' @param length_bins The model's length bins, `c(start = , width = , count =
#'   )` in the model's length units (`"cm"`); `NULL` derives them from the
#'   length compositions.
#' @param min_age Age in years of the first age class, the one that recruits
#'   enter: 0, or one step (`dt`, the default, `NULL`). See First age class.
#' @return An `opal_config` object: a list of `data`, `calendar`, `settings`,
#'   `partitions`, `partition_groups`, `timing`, `versions`, `version_map`,
#'   `recruitment`, `spawning`, `parameters`, `likelihood`, `outputs` and
#'   `phases`, each a data frame (except `data`).
#' @seealso [opal_data()], [opal_config_parameters], [opal_config_likelihood], [opal_from_legacy()]
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2003, month = 5, value = c(1.2, 1, 0.9),
#'                        sd_log = 0.2))
#' cfg <- opal_config(dat, dt = 0.25, catch_method = "harvest_rate")
#' cfg
#' cfg$calendar[1:5, ]
#' # Annual catch is split equally across the four quarters.
#' head(cfg$timing)
#' # The object round-trips.
#' identical(opal_config(cfg), cfg)
#' @export
opal_config <- function(data, dt = NULL, catch_method = NULL,
                        preset = c("default", "legacy"), biology = NULL,
                        year_start_month = 1L, first_year = NULL, last_year = NULL,
                        length_bins = NULL, min_age = NULL) {
  if (inherits(data, "opal_config")) {
    if (nargs() > 1L) {
      .opal_abort("config_argument",
                  "opal_config(): give an opal_config object on its own, or the data and settings.")
    }
    .opal_config_check(data)
    return(data)
  }
  if (!inherits(data, "opal_data")) {
    .opal_abort("config_argument", sprintf(
      "opal_config(): `data` must be an opal_data object (see opal_data()), not %s.",
      class(data)[1]))
  }
  preset <- .opal_config_preset(preset)
  if (!is.null(biology) && !inherits(biology, "opal_biology")) {
    .opal_abort("config_argument", sprintf(
      "opal_config(): `biology` must be made by biology(), not %s.", class(biology)[1]))
  }
  data <- opal_data(data)
  if (is.null(dt)) {
    .opal_inform("config_dt_default", "No step length given: using annual steps (dt = 1).")
    dt <- 1
  }
  dt <- .opal_config_dt(dt)
  min_age <- .opal_config_min_age(min_age, dt)
  catch_method <- .opal_config_catch_method(catch_method, preset)
  year_start_month <- .opal_config_whole(year_start_month, "year_start_month", 1L, 12L)
  years <- .opal_config_years(data, dt, year_start_month, first_year, last_year)
  calendar <- .opal_calendar(years[1], years[2], dt, year_start_month)
  if (year_start_month != 1L) .opal_config_year_start_message(data, dt, year_start_month)
  .opal_config_incomplete_years(data, years, c(is.null(first_year), is.null(last_year)),
                                year_start_month)
  timing <- .opal_config_timing(data, calendar, years, dt, year_start_month)
  .opal_config_fleets_without_data(data)

  values <- list(
    config_format = .opal_config_format, preset = preset, dt = dt,
    year_start_month = year_start_month, first_year = years[1], last_year = years[2],
    first_catch_step = 1L, catch_method = catch_method,
    catch_newton_steps = 3L, f_cap = 2, catch_penalty_cv = 0.05, catch_spread_warning = 1 / 6,
    biology_timing = "auto", biology_grid_months = 1L, min_age = min_age,
    length_units = "cm", mass_units = "kg", count_units = "1000s",
    composition_require_aligned = FALSE, growth_plus_group = "none",
    initial_state = "equilibrium", prior_mapped_only = FALSE,
    length_grid_tails = .opal_preset_length_grid_tails[[preset]],
    # .opal_config_defaults() writes that of the preset.
    catchability_unit = "centred", average_catchability = "auto")
  structure_tables <- .opal_structure_tables(data, preset, length_bins, values$length_units,
                                             years, dt, year_start_month)
  values <- c(values, structure_tables$settings)
  values <- values[intersect(names(.opal_settings_spec), names(values))]
  settings <- .opal_data_frame(list(
    setting = names(values), target = rep(NA_character_, length(values)),
    value = unname(values)), length(values))

  tables <- lapply(names(.opal_config_schema), .opal_config_empty)
  names(tables) <- names(.opal_config_schema)
  tables$calendar <- calendar
  tables$settings <- settings
  tables$timing <- rbind(timing, structure_tables$timing)
  tables[names(structure_tables$tables)] <- structure_tables$tables
  tables[c("parameters", "likelihood", "phases")] <- .opal_config_parameter_tables(data, calendar)
  # Under the legacy preset, rows opal_config() writes as defaults are the
  # preset's (origin "preset"); rows set by the data keep "data" (#242).
  if (preset == "legacy") {
    for (table in c("timing", "parameters", "likelihood")) {
      tables[[table]]$origin[tables[[table]]$origin == "default"] <- "preset"
    }
  }
  cfg <- structure(c(list(data = data), tables), class = c("opal_config", "list"))
  # Biological inputs and the values derived from the data (#246).
  .opal_config_defaults(cfg, biology)
}

# Arguments ----------------------------------------------------------------------

.opal_config_preset <- function(preset) {
  if (identical(preset, c("default", "legacy"))) return("default")
  if (!is.character(preset) || length(preset) != 1L || !(preset %in% c("default", "legacy"))) {
    .opal_abort("config_preset", sprintf(
      "preset '%s' is not known; use \"default\" or \"legacy\".",
      paste(format(preset), collapse = ", ")))
  }
  preset
}

# A step length that divides the year into whole months: 1, 1/2, 1/3, 1/4,
# 1/6 or 1/12, stored as 1 / (steps per year).
.opal_config_dt <- function(dt) {
  ok <- is.numeric(dt) && length(dt) == 1L && is.finite(dt) && dt > 0
  per_year <- if (ok) round(1 / dt) else NA
  if (!ok || per_year < 1 || abs(1 / dt - per_year) > 1e-8 * per_year ||
      12 %% per_year != 0) {
    .opal_abort("config_dt", sprintf(
      "dt = %s does not divide the year into whole months; use 1, 1/2, 1/3, 1/4, 1/6 or 1/12.",
      paste(format(dt), collapse = ", ")))
  }
  1 / per_year
}

# The age of the first age class in years: 0 or one step, as `dt` holds it.
.opal_config_min_age <- function(min_age, dt) {
  if (is.null(min_age)) return(dt)
  ok <- is.numeric(min_age) && length(min_age) == 1L && is.finite(min_age)
  if (ok && min_age == 0) return(0)
  if (ok && abs(min_age - dt) <= 1e-8) return(dt)
  .opal_abort("config_min_age", sprintf(
    "opal_config(): `min_age`, the age of the first age class in years, must be 0 or one step (%s).",
    format(dt)))
}

.opal_config_catch_method <- function(catch_method, preset) {
  if (is.null(catch_method)) {
    .opal_inform("config_catch_method_default", paste0(
      "Catch method: \"harvest_rate\", the method this version of the engine runs. ",
      "The default becomes \"pope\" at stage 6 and \"continuous\" at stage 10; ",
      "set catch_method to keep a method."))
    return("harvest_rate")
  }
  known <- .opal_settings_spec$catch_method$options
  if (!is.character(catch_method) || length(catch_method) != 1L || !(catch_method %in% known)) {
    .opal_abort("config_catch_method", sprintf(
      "catch_method '%s' is not known; use \"continuous\", \"pope\" or \"harvest_rate\".",
      paste(format(catch_method), collapse = ", ")))
  }
  if (catch_method != "harvest_rate") {
    .opal_inform("config_catch_method_stage", sprintf(
      "catch_method \"%s\" is not available on this engine until stage %s; the configuration is kept and will run then (opal_setup() stops until then).",
      catch_method, .opal_catch_method_stage[[catch_method]]))
    if (preset == "legacy") {
      .opal_inform("config_legacy_method", sprintf(
        "The legacy preset with catch_method = \"%s\" no longer reproduces opal 0.2.0.",
        catch_method))
    }
  }
  catch_method
}

.opal_config_whole <- function(x, name, lower, upper) {
  ok <- is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x) &&
    x >= lower && x <= upper
  if (!ok) {
    .opal_abort("config_calendar", sprintf(
      "opal_config(): `%s` must be one whole number in %d-%d.", name, lower, upper))
  }
  as.integer(x)
}

# First and last model years: given, else the range of the data's model
# years (a catch row's every month; an observation's midpoint).
# Catch rows with value 0 mean no catch (CONFIG-SPEC section 3.2): they set
# no model year, split, timing row or pulse.
.opal_config_years <- function(data, dt, year_start_month, first_year, last_year) {
  if (!is.null(first_year)) first_year <- .opal_config_whole(first_year, "first_year", 1L, 9999L)
  if (!is.null(last_year)) last_year <- .opal_config_whole(last_year, "last_year", 1L, 9999L)
  if (is.null(first_year) || is.null(last_year)) {
    years <- integer()
    earliest <- integer()
    for (table in c("catch", "indices", "compositions")) {
      d <- data[[table]]
      if (table == "catch") d <- d[d$value > 0, , drop = FALSE]
      if (!nrow(d)) next
      parts <- .opal_row_timing(d, data$seasons, 1L, dt, year_start_month,
                                split = table == "catch")
      years <- range(c(years, parts$year))
      earliest <- min(c(earliest, d$year))
    }
    if (!length(years)) {
      .opal_abort("config_calendar",
                  "opal_config(): the data have no rows; give first_year and last_year.")
    }
    for (k in 1:2) {
      given <- if (k == 1L) first_year else last_year
      if (is.null(given) && (years[k] < 1L || years[k] > 9999L)) {
        .opal_abort("config_calendar", sprintf(
          "opal_config(): the data reach model year %d, outside 1-9999 (a season across the year end, or year_start_month); give first_year and last_year.",
          years[k]))
      }
    }
    if (is.null(first_year)) {
      first_year <- as.integer(years[1])
      if (first_year < earliest) {
        .opal_inform("config_years_extended", sprintf(
          "Model years start in %d, before the data's first year (%d): rows of %d cover months of model year %d (a season across the year end, or year_start_month).",
          first_year, earliest, earliest, first_year))
      }
    }
    if (is.null(last_year)) last_year <- as.integer(years[2])
  }
  if (first_year > last_year) {
    .opal_abort("config_calendar", sprintf(
      "opal_config(): first_year (%d) is after last_year (%d).", first_year, last_year))
  }
  c(first_year, last_year)
}

# A warning when the catch data start inside the first model year or stop inside the last
# one, and that year comes from the data (`derived`, for each end): annual catch does so
# whenever model years do not start in January, and the harvest rate of such a year is too
# low. A month is a fishing month if at least half of the model years with catch have catch
# in it, so that a closed season is not a gap. Data that start or stop inside a year miss
# its outer months, so only the first fishing month of the first year and the last one of
# the last year are asked for; other months may be empty. A row with value 0 covers its
# months. Accepted limit: a month counts when any fleet has catch in it, so the end of one
# fleet's data is not seen while another has catch.
.opal_config_incomplete_years <- function(data, years, derived, year_start_month) {
  d <- data$catch
  if (!any(derived) || !any(d$value > 0)) return(invisible(NULL))
  part <- .opal_row_timing(d, data$seasons, years[1], 1 / 12, year_start_month, split = TRUE)
  part <- part[part$year >= years[1] & part$year <= years[2], , drop = FALSE]
  if (!any(d$value[part$row] > 0)) return(invisible(NULL))
  all_years <- years[1]:years[2]
  # Which months of each model year have rows, one row per year.
  months_with <- function(rows) {
    m <- matrix(FALSE, length(all_years), 12L)
    m[cbind(part$year - years[1] + 1L, part$step_in_year)[rows, , drop = FALSE]] <- TRUE
    m
  }
  caught <- months_with(d$value[part$row] > 0)
  covered <- months_with(TRUE)
  fished <- rowSums(caught) > 0
  # The test for the model years from y[1] to y[2]: the fishing months, whether each year
  # has the first and the last of them, and which ends are taken from the data and short.
  test <- function(y) {
    inside <- all_years >= y[1] & all_years <= y[2]
    months <- which(colMeans(caught[fished & inside, , drop = FALSE]) >= 0.5)
    if (!length(months)) return(list(short = c(FALSE, FALSE)))
    starts <- covered[, months[1L]]
    stops <- covered[, months[length(months)]]
    list(months = months, starts = starts, stops = stops,
         short = derived & !c(starts[all_years == y[1]], stops[all_years == y[2]]))
  }
  found <- test(years)
  if (!any(found$short)) return(invisible(NULL))

  # The remedy: from or to the nearest year inside with catch that has the month. Fewer
  # years can have other fishing months, so the years are tested again until they pass.
  keep <- years
  now <- found
  while (any(now$short) && keep[1] <= keep[2]) {
    first <- all_years[fished & now$starts & all_years > keep[1]]
    last <- all_years[fished & now$stops & all_years < keep[2]]
    nearest <- c(min(first, Inf), max(last, -Inf))
    keep[now$short] <- nearest[now$short]
    if (keep[1] <= keep[2]) now <- test(keep)
  }
  moved <- keep != years
  remedy <- if (keep[1] <= keep[2]) {
    sprintf("Give %s to leave %s out", paste(c("first_year", "last_year")[moved], "=",
                                             keep[moved], collapse = " and "),
            if (any(moved & !found$short)) "every incomplete year" else
              if (sum(moved) == 1L) "it" else "them")
  } else {
    "Add the missing catch, or give first_year and last_year"
  }
  n <- length(found$months)
  .opal_warn("config_years_incomplete", sprintf(
    paste("The catch covers %s. The harvest rate of a year with catch missing is too low.",
          "%s; if nothing was caught in the other months, add catch rows with value 0."),
    paste(sprintf("%d of the %d %s of model year %d",
                  as.integer(rowSums(covered[c(1L, length(all_years)), found$months, drop = FALSE])),
                  n, if (n == 12L) "months" else if (n == 1L) "fishing month" else "fishing months",
                  years)[found$short], collapse = " and "),
    remedy))
}

.opal_config_year_start_message <- function(data, dt, year_start_month) {
  moved <- 0L
  # Catch is split by month, so its rows do not move as a whole.
  for (table in c("indices", "compositions")) {
    d <- data[[table]]
    if (!nrow(d)) next
    # Composition samples count once, not once per bin.
    if (table == "compositions") d <- d[!duplicated(.opal_comp_sample(d)), , drop = FALSE]
    # Rows whose model year differs from the one they have with years
    # starting in January.
    parts <- .opal_row_timing(d, data$seasons, 1L, dt, year_start_month)
    january <- .opal_row_timing(d, data$seasons, 1L, dt, 1L)
    moved <- moved + sum(parts$year != january$year)
  }
  .opal_inform("config_year_start", sprintf(
    "Model years run from %s to %s and are named by the calendar year they end in; %d %s moved to the next model year.",
    month.name[year_start_month], month.name[year_start_month - 1L], moved,
    if (moved == 1L) "observation" else "observations"))
}

# Fleets with no catch, index or composition rows (e.g. after empty
# composition samples were dropped) stay in the configuration.
.opal_config_fleets_without_data <- function(data) {
  used <- c(data$catch$fleet, data$indices$fleet, data$compositions$fleet)
  idle <- setdiff(data$fleets$fleet, used)
  if (length(idle)) {
    .opal_inform("config_fleet_no_data", sprintf(
      "%s %s %s no catch, index or composition data; kept in the configuration.",
      if (length(idle) == 1L) "Fleet" else "Fleets", .opal_enumerate(idle, quote = TRUE),
      if (length(idle) == 1L) "has" else "have"))
  }
}

# Timing rows from the data ----------------------------------------------------

# Catch: one row per fleet with catch (`step` NA: every step, share 1); for a
# catch row split across steps, one row per step with the row's time and
# its month share. Observations: one row per index, or composition fleet,
# and observation time, with its step. Fractions are 0 on this engine
# (CONFIG-SPEC section 5.13); .opal_row_timing() holds the data's own.
.opal_config_timing <- function(data, calendar, years, dt, year_start_month) {
  n_step <- nrow(calendar)
  inside <- function(step) step >= 1L & step <= n_step
  outside <- integer()
  rows <- list()

  catch <- data$catch
  catch <- catch[catch$value > 0, , drop = FALSE]
  if (nrow(catch)) {
    parts <- .opal_row_timing(catch, data$seasons, years[1], dt, year_start_month, split = TRUE)
    used <- tapply(inside(parts$step), parts$row, any)
    whole <- tapply(inside(parts$step), parts$row, all)
    if (any(!used)) outside[["catch"]] <- sum(!used)
    partly <- sum(used & !whole)
    parts <- parts[inside(parts$step), , drop = FALSE]
    split <- parts$row %in% parts$row[duplicated(parts$row)] | parts$share < 1
    fleets <- unique(catch$fleet[parts$row])
    rows$catch <- .opal_timing_rows("catch", fleets, NA_integer_, NA_integer_, NA_integer_,
                                    NA_integer_, 0, 1, "default")
    if (any(split)) {
      p <- parts[split, , drop = FALSE]
      d <- catch[p$row, , drop = FALSE]
      o <- order(match(d$fleet, fleets), p$step, p$t, p$row)
      rows$split <- .opal_timing_rows("catch", d$fleet[o], p$step[o], d$year[o], d$month[o],
                                      d$season[o], 0, p$share[o], "data")
      split_fleets <- unique(d$fleet[o])
      .opal_inform("config_catch_split", sprintf(
        "Catch of %s is reported for periods that span more than one step; split across the steps by month share. Edit the catch shares in `timing` to change this.",
        .opal_enumerate(split_fleets, quote = TRUE)))
    }
  }
  observation <- function(d, target, process, table) {
    if (!nrow(d)) return(NULL)
    times <- d[!duplicated(d[c(target, "year", "month", "season")]),
               c(target, "year", "month", "season"), drop = FALSE]
    p <- .opal_row_timing(times, data$seasons, years[1], dt, year_start_month)
    keep <- inside(p$step)
    if (any(!keep)) {
      key <- do.call(paste, c(unname(as.list(d[c(target, "year", "month", "season")])), sep = "\r"))
      dropped <- do.call(paste, c(unname(as.list(times[!keep, , drop = FALSE])), sep = "\r"))
      outside[[table]] <<- sum(key %in% dropped)
    }
    times <- times[keep, , drop = FALSE]
    p <- p[keep, , drop = FALSE]
    o <- order(match(times[[target]], unique(times[[target]])), p$step, p$t)
    .opal_timing_rows(process, times[[target]][o], p$step[o], times$year[o], times$month[o],
                      times$season[o], 0, NA_real_, "default")
  }
  rows$index <- observation(data$indices, "index", "index", "indices")
  rows$composition <- observation(data$compositions, "fleet", "composition", "compositions")
  lines <- sprintf("%d %s of `%s` %s outside model years %d-%d and %s not used.",
                   outside, ifelse(outside == 1L, "row", "rows"), names(outside),
                   ifelse(outside == 1L, "falls", "fall"), years[1], years[2],
                   ifelse(outside == 1L, "is", "are"))
  if (nrow(catch) && partly) {
    lines <- c(lines, sprintf(
      "%d %s of `catch` %s partly outside model years %d-%d; only the months inside are used.",
      partly, if (partly == 1L) "row" else "rows", if (partly == 1L) "falls" else "fall",
      years[1], years[2]))
  }
  if (length(lines)) .opal_warn("config_outside_calendar", paste(lines, collapse = "\n"))
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (!length(rows)) return(.opal_config_empty("timing"))
  out <- do.call(rbind, unname(rows))
  row.names(out) <- NULL
  out
}

.opal_timing_rows <- function(process, target, step, year, month, season, fraction, share,
                              origin) {
  n <- length(target)
  .opal_data_frame(list(
    process = rep(process, n), target = as.character(target),
    step = rep_len(as.integer(step), n), year = rep_len(as.integer(year), n),
    month = rep_len(as.integer(month), n), season = rep_len(as.integer(season), n),
    fraction = rep_len(as.numeric(fraction), n), fraction_end = rep(NA_real_, n),
    share = rep_len(as.numeric(share), n), origin = rep(origin, n)), n)
}

.opal_config_empty <- function(table) {
  columns <- .opal_config_schema[[table]]
  .opal_data_frame(lapply(columns, .opal_na, n = 0L), 0L)
}

# Catch per fleet, step and fraction, from the data and the catch rows of
# `timing` (CONFIG-SPEC section 5.4; for opal_setup(), #243). A catch row
# with split rows in `timing` (rows carrying its year, month and season) is
# taken as those rows say: they apply to that data row only and win over
# rows without a year. Any other catch row lies in one step and goes to it
# by the fleet's rows for that step without a year, else by its row with
# step NA. Data outside the calendar are dropped. Returns `fleet`, `step`,
# `fraction` and `value` (summed over rows at the same fleet, step and
# fraction).
.opal_catch_steps <- function(cfg) {
  catch <- cfg$data$catch
  catch <- catch[catch$value > 0, , drop = FALSE]
  tm <- cfg$timing[cfg$timing$process == "catch", , drop = FALSE]
  out <- .opal_data_frame(list(fleet = character(), step = integer(), fraction = numeric(),
                               fraction_end = numeric(), value = numeric()), 0L)
  if (!nrow(catch)) return(out)
  n_step <- nrow(cfg$calendar)
  key <- function(fleet, x) paste(fleet, x$year, x$month, x$season, sep = "\r")
  row_key <- key(catch$fleet, catch)
  split <- !is.na(tm$year)
  split_key <- key(tm$target[split], tm[split, , drop = FALSE])
  s <- tm[split, , drop = FALSE]
  if (anyNA(s$step)) {
    i <- which(is.na(s$step))[1]
    .opal_abort("setup_timing_missing", sprintf(
      "No timing for catch of '%s' in %d: a split catch row in `timing` (one with a year) needs its step.",
      s$target[i], s$year[i]))
  }
  j <- match(split_key, row_key)
  keep <- !is.na(j) & s$step >= 1L & s$step <= n_step
  s <- s[keep, , drop = FALSE]
  j <- j[keep]
  pieces <- list(.opal_data_frame(list(fleet = s$target, step = s$step, fraction = s$fraction,
                                       fraction_end = s$fraction_end,
                                       value = catch$value[j] * s$share), nrow(s)))
  rest <- which(!(row_key %in% split_key))
  if (length(rest)) {
    d <- catch[rest, , drop = FALSE]
    parts <- .opal_row_timing(d, cfg$data$seasons, .opal_setting(cfg, "first_year"),
                              .opal_setting(cfg, "dt"), .opal_setting(cfg, "year_start_month"),
                              split = TRUE)
    parts <- parts[parts$step >= 1L & parts$step <= n_step, , drop = FALSE]
    spanning <- parts$share < 1
    if (any(spanning)) {
      f <- d$fleet[parts$row[spanning][1]]
      .opal_abort("setup_timing_missing", sprintf(
        "No timing for catch of '%s' in %s; a row that spans several steps needs its split rows in `timing`.",
        f, .opal_enumerate(d$year[parts$row[spanning & d$fleet[parts$row] == f]])))
    }
    # The catch of each fleet and step, and its pulses: the rows of that step,
    # else those of every step (step NA).
    fleet <- d$fleet[parts$row]
    id <- paste(fleet, parts$step, sep = "\r")
    first <- !duplicated(id)
    fleet <- fleet[first]
    step <- parts$step[first]
    total <- vapply(split(d$value[parts$row], factor(id, id[first])), sum, numeric(1),
                    USE.NAMES = FALSE)
    pulses <- which(!split)
    rows <- split(pulses, factor(paste(tm$target, tm$step, sep = "\r")[pulses],
                                 unique(c(id[first], paste(fleet, NA, sep = "\r")))))
    own <- rows[id[first]]
    general <- lengths(own) == 0L
    own[general] <- rows[paste(fleet[general], NA, sep = "\r")]
    if (any(lengths(own) == 0L)) {
      k <- which(lengths(own) == 0L)[1]
      .opal_abort("setup_timing_missing", sprintf(
        "No timing for catch of '%s' in %d.", fleet[k], cfg$calendar$year[step[k]]))
    }
    n <- lengths(own, use.names = FALSE)
    p <- unlist(own, use.names = FALSE)
    pieces[[2L]] <- .opal_data_frame(list(
      fleet = rep(fleet, n), step = rep(step, n), fraction = tm$fraction[p],
      fraction_end = tm$fraction_end[p], value = rep(total, n) * tm$share[p]), sum(n))
  }
  all <- do.call(rbind, pieces)
  id <- paste(all$fleet, all$step, all$fraction, all$fraction_end, sep = "\r")
  first <- !duplicated(id)
  out <- all[first, , drop = FALSE]
  out$value <- as.vector(rowsum(all$value, id, reorder = FALSE))
  out <- out[order(match(out$fleet, cfg$data$fleets$fleet), out$step, out$fraction), , drop = FALSE]
  row.names(out) <- NULL
  out
}

# Accessors -------------------------------------------------------------------------

# The value of a global setting (target NA), or `default` when absent.
.opal_setting <- function(cfg, setting, default = NULL) {
  s <- cfg$settings
  i <- which(s$setting == setting & is.na(s$target))
  if (!length(i)) return(default)
  s$value[[i[1]]]
}

# Structure check (the round trip) ---------------------------------------------------

# Checks the structure of an opal_config: its tables and their columns, the
# data, the settings' names and types, and that the calendar matches the
# settings. opal_setup() (#243) checks the content. `problem(id, text)` is
# called for each problem: by default it stops at the first one; opal_setup()
# passes its collector, and the checks then go on with what is still sound.
.opal_config_check <- function(cfg, problem = .opal_abort) {
  tables <- c("data", names(.opal_config_schema))
  nms <- names(cfg)
  if (!is.list(cfg) || !(identical(nms, tables) || identical(nms, c(tables, "legacy")))) {
    problem("config_structure", sprintf(
      "An opal_config must be a list of the tables %s, in this order (then `legacy`, if any).",
      .opal_enumerate(tables, max = 20L)))
    return(invisible(FALSE))
  }
  # Data that opal_data() refuses are one problem, with its class and text.
  stored <- inherits(cfg$data, "opal_data") &&
    tryCatch(identical(opal_data(cfg$data), cfg$data), error = function(e) {
      if (!inherits(e, "opal_condition")) stop(e)
      problem(e$id, conditionMessage(e))
      NA
    })
  if (isFALSE(stored)) {
    problem("config_structure", paste0(
      "The configuration's `data` is not an opal_data object as opal_data() stores it; ",
      "rebuild it with opal_data()."))
  }
  ok <- vapply(names(.opal_config_schema), function(table) {
    .opal_config_check_table(cfg[[table]], table, problem)
  }, logical(1))
  if (!ok[["settings"]]) return(invisible(FALSE))
  # The calendar is compared only when the settings it is made from are sound.
  sound <- .opal_check_settings(cfg$settings, problem, collect = !missing(problem))
  if (!ok[["calendar"]] ||
      !all(c("first_year", "last_year", "dt", "year_start_month") %in% sound)) {
    return(invisible(FALSE))
  }
  calendar <- .opal_calendar(.opal_setting(cfg, "first_year"), .opal_setting(cfg, "last_year"),
                             .opal_setting(cfg, "dt"), .opal_setting(cfg, "year_start_month"))
  if (!identical(calendar, as.data.frame(cfg$calendar))) {
    problem("setup_calendar", paste0(
      "The calendar does not match first_year, last_year, dt and year_start_month; ",
      "change those settings instead of the calendar."))
  }
  invisible(TRUE)
}

# A date, a time or a time difference is stored as a number and is none.
.opal_is_time <- function(v) inherits(v, c("Date", "POSIXct", "difftime"))

# Whether the table has the columns of its schema, with their types.
.opal_config_check_table <- function(x, table, problem = .opal_abort) {
  columns <- .opal_config_schema[[table]]
  type_ok <- function(v, type) switch(type, chr = is.character(v), int = is.integer(v) && !.opal_is_time(v),
                                      dbl = is.double(v) && !.opal_is_time(v), lgl = is.logical(v),
                                      list = is.list(v))
  ok <- is.data.frame(x) && identical(names(x), names(columns)) &&
    all(mapply(type_ok, x, columns))
  if (!ok) {
    words <- c(chr = "text", int = "integer", dbl = "double", lgl = "logical", list = "list")
    problem("config_structure", sprintf(
      "`%s` must be a data frame with columns %s.", table,
      paste(sprintf("%s (%s)", names(columns), words[columns]), collapse = ", ")))
  }
  ok
}

# Settings: known names, one value of the right type, and the allowed values
# of the settings #239 owns (CONFIG-SPEC section 5.2). Returns the global
# settings that are given and sound. `collect`: `problem` does not stop
# (opal_setup()), which reports a target on a setting that takes none itself.
.opal_check_settings <- function(settings, problem = .opal_abort, collect = FALSE) {
  broken <- character()
  report <- function(setting, text) {
    broken <<- c(broken, setting)
    problem("setup_setting", sprintf(
      "Setting '%s' %s; see the settings table in dev/CONFIG-SPEC.md.", setting, text))
  }
  key <- paste(settings$setting, settings$target, sep = "\r")
  for (name in unique(settings$setting[duplicated(key)])) report(name, "is given more than once")
  unknown <- FALSE
  for (i in seq_len(nrow(settings))) {
    name <- settings$setting[i]
    spec <- .opal_settings_spec[[name]]
    if (is.na(name) || is.null(spec)) {
      unknown <- TRUE
      report(name, "is not a setting")
      next
    }
    if (isTRUE(spec$global) && !is.na(settings$target[i])) {
      report(name, sprintf("is a global setting; its target must be NA, not '%s'",
                           settings$target[i]))
      next
    }
    v <- settings$value[[i]]
    ok <- length(v) == 1L && !is.na(v) &&
      switch(spec$type, chr = is.character(v), int = is.integer(v) && !.opal_is_time(v),
             dbl = is.double(v) && !.opal_is_time(v) && is.finite(v), lgl = is.logical(v))
    if (!ok) {
      report(name, c(chr = "must be one text value", int = "must be one integer",
                     dbl = "must be one finite number", lgl = "must be TRUE or FALSE")[[spec$type]])
      next
    }
    if (!is.null(spec$options) && !(v %in% spec$options)) {
      report(name, sprintf("is '%s'; use %s", v, .opal_enumerate(dQuote(spec$options, FALSE))))
    }
    if (!is.null(spec$dimension) && !(v %in% .opal_unit_names(spec$dimension))) {
      report(name, sprintf("is '%s'; use a %s unit: %s", v, spec$dimension,
                           .opal_enumerate(.opal_unit_names(spec$dimension))))
    }
  }
  global <- settings[is.na(settings$target), , drop = FALSE]
  value <- function(name) global$value[[match(name, global$setting)]]
  usable <- function(names) all(names %in% global$setting) && !any(names %in% broken)
  # A missing setting is not reported next to a name that is no setting (it may
  # be the missing one misspelled), nor, when collecting, for a row with a
  # target, which has its own problem.
  absent <- function(name) {
    if (!unknown && !(collect && name %in% settings$setting)) report(name, "is missing")
  }
  for (name in names(.opal_settings_spec)[vapply(.opal_settings_spec, `[[`, logical(1), "write")]) {
    if (!(name %in% global$setting)) absent(name)
  }
  if (usable("dt")) {
    dt <- value("dt")
    if (!isTRUE(all.equal(.opal_config_dt_ok(dt), dt))) {
      report("dt", "must divide the year into whole months (1, 1/2, 1/3, 1/4, 1/6 or 1/12)")
    }
  }
  if (usable("year_start_month") && !(value("year_start_month") %in% 1:12)) {
    report("year_start_month", "must be in 1-12")
  }
  if (usable(c("first_year", "last_year")) &&
      (value("first_year") > value("last_year") || value("first_year") < 1L ||
         value("last_year") > 9999L)) {
    report("first_year", "must be at most last_year, both in 1-9999")
  }
  # The model grids (#241): the three settings of a grid come together, with
  # start >= 0, width > 0, count >= 1 and 0 <= tolerance < width / 2.
  for (grid in c("length", "weight")) {
    names <- paste0(grid, c("_bin_start", "_bin_width", "_bin_count"))
    tol_name <- paste0(grid, "_edge_tol")
    given <- names %in% global$setting
    if (any(given) && !all(given) && !unknown) {
      # A setting that is there but wrong has its own problem.
      for (name in names[!given]) {
        if (collect && name %in% settings$setting) next
        report(name, sprintf("is missing; %s come together", .opal_enumerate(names)))
      }
    }
    if (usable(names[1]) && all(given) && value(names[1]) < 0) report(names[1], "must be >= 0")
    if (usable(names[2]) && all(given) && value(names[2]) <= 0) report(names[2], "must be > 0")
    if (usable(names[3]) && all(given) && value(names[3]) < 1L) report(names[3], "must be >= 1")
    if (usable(tol_name)) {
      tol <- value(tol_name)
      width <- if (all(given) && usable(names[2])) value(names[2])
      if (tol < 0 || (!is.null(width) && tol >= width / 2)) {
        report(tol_name, sprintf("must be >= 0 and below half the bin width (%s)",
                                 if (!is.null(width)) format(width / 2) else "width / 2"))
      }
    }
  }
  invisible(setdiff(global$setting, broken))
}

# dt as opal_config() stores it, or NA.
.opal_config_dt_ok <- function(dt) {
  tryCatch(.opal_config_dt(dt), opal_config_dt = function(e) NA_real_)
}

# Print ----------------------------------------------------------------------------

#' @rdname opal_config
#' @param x An `opal_config` object.
#' @param ... Unused.
#' @export
print.opal_config <- function(x, ...) {
  setting <- function(name) .opal_setting(x, name)
  dt <- setting("dt")
  per_year <- as.integer(round(1 / dt))
  first <- setting("first_year")
  last <- setting("last_year")
  ysm <- setting("year_start_month")
  cat("<opal_config>\n")
  count <- function(n, one, many = paste0(one, "s")) sprintf("%d %s", n, if (n == 1L) one else many)
  cat(sprintf("Calendar: model %s %s, %s per year (dt = %s), %s%s\n",
              if (first == last) "year" else "years",
              if (first == last) first else paste0(first, "-", last), count(per_year, "step"),
              format(dt, digits = 4), count(nrow(x$calendar), "step"),
              if (ysm != 1L) sprintf("; years run %s-%s", month.abb[ysm], month.abb[ysm - 1L]) else ""))
  cat(sprintf("Catch method: %s\n", setting("catch_method")))
  cat(sprintf("Model units: lengths %s, masses %s, numbers %s (biomass %s)\n",
              setting("length_units"), setting("mass_units"), setting("count_units"),
              .opal_biomass_unit_name(setting("mass_units"), setting("count_units"))))
  start <- setting("length_bin_start")
  width <- setting("length_bin_width")
  n_bin <- setting("length_bin_count")
  if (!is.null(start) && !is.null(width) && !is.null(n_bin)) {
    cat(sprintf("Length bins: %s-%s %s by %s (%d)\n", format(start),
                format(start + n_bin * width), setting("length_units"), format(width), n_bin))
  }
  n_age <- setting("n_age")
  if (!is.null(n_age)) {
    oldest <- setting("min_age") + (n_age - 1) * dt
    cat(sprintf("Ages: %s to %s years (%s)\n", format(setting("min_age"), digits = 4),
                format(oldest, digits = 4), count(n_age, "class", "classes")))
  }
  fecundity <- .opal_fecundity_text(x)
  if (!is.null(fecundity)) cat(sprintf("Fecundity: %s\n", fecundity))
  fleets <- x$data$fleets
  cat(sprintf("Data: %s, %s, %s, %s\n", count(nrow(fleets), "fleet"),
              count(nrow(x$data$catch), "catch row"),
              count(length(unique(x$data$indices$index)), "index series", "index series"),
              count(nrow(x$data$compositions), "composition row")))
  counts <- vapply(names(.opal_config_schema), function(t) nrow(x[[t]]), integer(1))
  cat("Tables (rows):", paste(sprintf("%s %d", names(counts), counts), collapse = ", "), "\n")
  invisible(x)
}

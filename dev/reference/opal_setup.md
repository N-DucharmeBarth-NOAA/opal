# Check a configuration and build the model's inputs

`opal_setup()` validates an
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
object and turns it into the inputs of the model, which
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
takes: `opal_obj(opal_setup(cfg))`.

## Usage

``` r
opal_setup(cfg, engine = c("0.2.0", "event_walk"))

# S3 method for class 'opal_setup'
print(x, ...)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- engine:

  The engine that runs the model: `"0.2.0"` (the default) or
  `"event_walk"`, written in full. See "Two engines".

- x:

  An `opal_setup` object.

- ...:

  Unused.

## Value

An `opal_setup` object: a list with `config` (the configuration),
`messages` (a data frame of `phase`, `id`, `kind` and `text` for every
message and warning setup issued; `id` is NA for warnings of the data
preparation of 0.2.0's engine), `engine`, and the inputs of the engine,
which are internal and may change between versions. With
`engine = "0.2.0"` they are `inputs` (`data`, `parameters`, `map`,
`bounds`, `random` and `phases`; `NULL` for a model that this engine
cannot build, such as one without length bins: a message says why, and
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
stops); with `"event_walk"` they are `engine_inputs`. Pass it to
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md).

## Details

**Two engines.** An engine is the code that calculates the model.
`"0.2.0"` is that of opal 0.2. `"event_walk"` is the new one, which will
replace it. It is still being connected: a model set up for it can be
built, updated, saved, read, fitted
([`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md),
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md))
and checked, and
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md)
and
[`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md)
give its values,
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
and
[`opal_data_weights()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data_weights.md)
its estimates and data weights;
[`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
compares it with other fits and
[`init_from()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/init_from.md)
takes start values from it.
[`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md),
[`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md),
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
and
[`opal_grid()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid.md)
work on it, and MCMC with
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
and
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md).
Projections, reference points, residuals, the bias adjustment after a
fit, most tables and all plots but that of a profile do not yet: such a
function stops with an error of class `opal_engine_unsupported`. Under
the default preset the two are not the same model in every detail, for
example in how often the prior of a shared value counts.
[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) say which one is
used, and opal never changes it by itself.

**What is checked.** The configuration's tables and settings
(`config_format`, columns and types, the calendar against its settings),
the structure tables (partitions, versions and the version map,
recruitment, spawning, timing, outputs), references between tables
(every fleet, index, pool, partition group, version and step a row
names), the number of per-step, per-age, per-bin and per-slot rows
against the calendar, the age classes and the length grid, parameter
values, bounds, transforms and priors, the likelihood rows and the
mapping of composition bins onto the model's length grid, phases, and
finally what this version of the engine runs: rows that a later stage
adds (a catch method, timing, partitions, reserved forms and quantities)
are kept in the configuration and reported with the stage that adds
them.

**Problems are collected.** The checks run in phases (format, structure,
references, row counts, parameter values, likelihood and bins, phases,
engine, inputs). Every problem of a phase is reported together (an
ordinary R error in a check after problems were found in its phase is
reported with them, as `setup_errors`), in one error of class
`opal_setup_errors` that also carries the class of each problem
(`opal_setup_reference`, `opal_stage_sex`, ...), the problems
(`problems`, a data frame of `id` and `text`) and the messages issued so
far (`messages`). A check that needs what an earlier one found broken is
not made, and later phases do not run, so a problem is not reported
twice through its consequences. Composition bins that fail are reported
once for each fleet, type (length or weight) and kind of fault, with the
number of samples.

**Messages** (unit conversions, rebinned compositions, defaults in use,
a length grid shorter than the largest fish, ...) are issued as they
arise and kept in the result's `messages` table, which
[`print()`](https://rdrr.io/r/base/print.html) shows.

Errors, warnings and messages are conditions of class `opal_<id>`, with
the ids of dev/CONFIG-SPEC.md section 9.4 and 9.5; collected errors are
also of class `opal_setup_errors`. A first argument that is not an
`opal_config`, or another `engine`, is `opal_setup_argument`.

## See also

[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md),
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)

## Examples

``` r
cfg <- opal_from_legacy(opaka_quickstart_inputs()$data,
                        list(first_year = 1949, dt = 1),
                        opaka_quickstart_inputs()$parameters,
                        opaka_quickstart_inputs()$map)
setup <- opal_setup(cfg)
#> The first age class is shown as age 0 years (min_age) and has a mean length of 19.2 cm, which growth gives to age 1 year: this model was imported from opal 0.2.0, which counts the ages of growth, and with them the reference ages A1 and A2, from one step. If the fish are too long for the age shown, A1 and A2 were meant as ages that count from min_age: cfg <- parameter_values(cfg, "growth_ref_age_1", init = 1); cfg <- parameter_values(cfg, "growth_ref_age_2", init = 44). If the length is right, the same calls with init = 0 and init = 43 end this message.
setup
#> <opal_setup> for the opal 0.2.0 engine
#> Calendar: model years 1949-2023, dt = 1 (75 steps); catch method harvest_rate
#> Fleets: fleet_1, fleet_2 and fleet_3
#> Indices: index_1 and index_2
#> Parameters: 404 rows, 127 estimated (a shared element counts once)
#> Parameter rows by origin: data 0, default 0, preset 404, user 0 
#> Messages (1):
#>   [message] setup_growth_ages: The first age class is shown as age 0 years (min_age) and has a mean length of 19.2 cm, which growth gives to age 1 year: this model was imported from opal 0.2.0, which counts the ages of growth, and with them the reference ages A1 and A2, from one step. If the fish are too long for the age shown, A1 and A2 were meant as ages that count from min_age: cfg <- parameter_values(cfg, "growth_ref_age_1", init = 1); cfg <- parameter_values(cfg, "growth_ref_age_2", init = 44). If the length is right, the same calls with init = 0 and init = 43 end this message.
obj <- opal_obj(setup)
```

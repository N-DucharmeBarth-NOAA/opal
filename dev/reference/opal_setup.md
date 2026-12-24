# Check a configuration and build the model's inputs

`opal_setup()` validates an
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
object and turns it into the inputs of the model, which
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
takes: `opal_obj(opal_setup(cfg))`.

## Usage

``` r
opal_setup(cfg)

# S3 method for class 'opal_setup'
print(x, ...)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- x:

  An `opal_setup` object.

- ...:

  Unused.

## Value

An `opal_setup` object: a list with `config` (the configuration),
`inputs` (the engine's `data`, `parameters`, `map`, `bounds`, `random`
and `phases`; internal, may change between versions; `NULL` for a model
that this version of the engine cannot build, such as one without length
bins: a message says why, and
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
stops), `messages` (a data frame of `phase`, `id`, `kind` and `text` for
every message and warning setup issued; `id` is NA for warnings of the
engine's data preparation) and `engine` (`"0.2.0"` in this version).
Pass it to
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md).

## Details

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
engine, inputs). Every problem of a phase is reported together (except
in the format and structure phases, whose checks stop at their first
problem in this version, and for composition bins and duplicated keys,
where the first failing sample or key of a table is reported; an
ordinary R error in a check after problems were found in its phase is
reported with them, as `setup_errors`), in one error of class
`opal_setup_errors` that also carries the class of each problem
(`opal_setup_reference`, `opal_stage_sex`, ...), the problems
(`problems`, a data frame of `id` and `text`) and the messages issued so
far (`messages`). Later phases do not run, so a problem is not reported
twice through its consequences.

**Messages** (unit conversions, rebinned compositions, defaults in use,
a length grid shorter than the largest fish, ...) are issued as they
arise and kept in the result's `messages` table, which
[`print()`](https://rdrr.io/r/base/print.html) shows.

Errors, warnings and messages are conditions of class `opal_<id>`, with
the ids of dev/CONFIG-SPEC.md section 9.4 and 9.5; collected errors are
also of class `opal_setup_errors`. A first argument that is not an
`opal_config` is `opal_setup_argument`.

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
setup
#> <opal_setup> for the opal 0.2.0 engine
#> Calendar: model years 1949-2023, dt = 1 (75 steps); catch method harvest_rate
#> Fleets: fleet_1, fleet_2 and fleet_3
#> Indices: index_1 and index_2
#> Parameters: 404 rows, 127 estimated (a shared element counts once)
#> Parameter rows by origin: data 0, default 0, preset 404, user 0 
#> Messages: none
obj <- opal_obj(setup)
```

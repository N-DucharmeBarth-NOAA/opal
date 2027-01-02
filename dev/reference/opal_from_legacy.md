# Import an opal 0.2.0 model as a configuration

`opal_from_legacy()` turns the inputs of an opal 0.2.0 model (the data
list, parameter list and map that
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
takes, with its bounds, random effects and phases) into an
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
object with the legacy preset: the data as
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)
tables in calendar time, and every value, bound, prior, map level and
likelihood weight as rows of the configuration tables. Setting the
configuration up gives back the same model: the inputs are reproduced
exactly, so the objective function and its gradient are those of opal
0.2.0.

## Usage

``` r
opal_from_legacy(
  data,
  calendar,
  parameters = NULL,
  map = NULL,
  bounds = NULL,
  random = character(),
  phases = NULL
)
```

## Arguments

- data:

  An opal 0.2.0 data list.

- calendar:

  `list(first_year = , dt = , year_start_month = 1)`, or a calendar
  table (as `cfg$calendar`) with one row per model step of `data`.

- parameters:

  The 0.2.0 parameter list.

- map:

  The 0.2.0 map (a list of factors); `NULL` estimates every element. A
  name that is no parameter of opal 0.2.0 is an error, here and in
  `parameters`, `random` and `phases`.

- bounds:

  `NULL` (opal 0.2.0's default bounds), or the bounds given to
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md):
  a data frame or list with `lower` and `upper` in active parameter
  order, over the fixed effects only (random effects excluded, as in
  `obj$par`).

- random:

  Names of random-effect parameters, as in opal 0.2.0's `parameters`.

- phases:

  `NULL`, or a phases setting as
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  takes it.

## Value

An
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
object with the legacy preset.

## Details

**Names.** Fleets are named `"fleet_01"`, `"fleet_02"`, ... (zero-padded
to the widest number) in the order of the data list, indices
`"index_1"`, ..., the spawning pool `"stock"`; each fleet's selectivity
version is the fleet's name, each index's catchability version the
index's name, and the biological versions are `"base"`.

**Time.** opal 0.2.0's model "year" is a step of the calendar: give the
calendar as `list(first_year = , dt = )` (for example
`list(first_year = 1952, dt = 0.25)` for a quarterly model starting in
1952), or as a calendar table with one row per step. Catch is placed at
the first month of its step, an index row at its own month when that
month lies in its step (else at the step's first month, with a message),
and a composition sample at the first month of its step. Catch and
observations are taken at the start of their step (`fraction = 0`), and
spawning and settlement at the step boundary after ageing
(`fraction = 1`), as in opal 0.2.0.

**Values.** Parameters are written in table units (annual rates, ages in
years; see
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md));
the map becomes `estimate` and `share` (elements sharing a map level
share a `share` label), the bounds `lower` and `upper` (opal 0.2.0's
[`get_bounds()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bounds.md)
values when `bounds` is `NULL`), the phases `phase` (or the `phases`
table for the explicit form), and the random effects `random`.
Composition counts are the effective sample sizes times the proportions
(`count = obs * n * var_adjust`). From a data list that has only the
prepared counts, without the observed proportions (`lf_obs_in`,
`wf_obs_in`), these are worked out, with a message; where that is not
possible and the model fits them, the import stops
(`opal_legacy_compositions_lost`).

The object also keeps an internal record (`legacy`) of what the tables
do not hold, such as the storage modes of the 0.2.0 lists, so the lists
are reproduced bit for bit. When the tables are edited, the inputs that
depend on the edited rows are recomputed from the tables, with a
message.

The import is silent apart from any warnings and these messages:
`legacy_compositions_restored` (above), `legacy_month_outside_step` (an
index row whose month is outside its step), `legacy_catch_negative`
(catches below 0, which are left out) and `legacy_creep_order` (creep of
an index whose rows are not in order of time, on which the two engines
differ). The messages
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)
and
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
give while it runs describe choices the import makes, not the user's,
and are not shown.

**First age class.** opal 0.2.0 counts the ages of growth from 1,
whatever `data$min_age` is, while selectivity at age and the ages that
are shown start at `min_age`. An import keeps this, on both engines:
when `min_age` is not 1 the setting `growth_first_age` holds the age of
growth, and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
says that the two differ. In a configuration made with
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
all ages follow its `min_age`.

## See also

[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md),
[`init_from()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/init_from.md)

## Examples

``` r
inputs <- opaka_quickstart_inputs()
cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
                        inputs$parameters, inputs$map)
cfg
#> <opal_config>
#> Calendar: model years 1949-2023, 1 step per year (dt = 1), 75 steps
#> Catch method: harvest_rate
#> Model units: lengths cm, masses kg, numbers 1000s (biomass t)
#> Length bins: 5-90 cm by 5 (17)
#> Ages: 0 to 43 years (44 classes)
#> Data: 3 fleets, 150 catch rows, 2 index series, 1394 composition rows
#> Tables (rows): calendar 75, settings 30, partitions 1, partition_groups 1, timing 167, versions 16, version_map 16, recruitment 1, spawning 1, parameters 404, likelihood 8, outputs 6, phases 0 
head(cfg$parameters[, c("quantity", "parameter", "version", "init", "estimate")])
#>            quantity    parameter version         init estimate
#> 1     stock_recruit           B0   stock 8.103084e+03     TRUE
#> 2     stock_recruit    steepness   stock 7.600000e-01    FALSE
#> 3     stock_recruit      sigma_r   stock 5.200000e-01    FALSE
#> 4      catchability catchability index_1 2.365573e-02     TRUE
#> 5      catchability catchability index_2 1.961845e-03     TRUE
#> 6 index_observation  index_creep    <NA> 0.000000e+00    FALSE
```

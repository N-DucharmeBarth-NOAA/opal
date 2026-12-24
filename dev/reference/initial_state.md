# Set the initial state of the population

`initial_state()` writes the setting `initial_state` and the parameter
rows of the initial state (CONFIG-SPEC sections 5.2, 5.9, 5.12): the
initial fishing mortality per fishery, deviations of the initial numbers
per age class, and the initial depletion.

## Usage

``` r
initial_state(
  cfg,
  method = "equilibrium",
  initial_f = NULL,
  deviations = NULL,
  depletion = NULL
)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- method:

  `"equilibrium"`, `"equilibrium_catch"`, `"solve_initial_f"`,
  `"depletion"` or `"spin_up"`.

- initial_f:

  Annual initial fishing mortality, `>= 0` (0: the unfished equilibrium;
  fixed, as
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  allows): one value, one per fishery (in `fleets` order), or a vector
  named by fishery; `NULL` leaves the rows unchanged.

- deviations:

  `TRUE`, `FALSE` or one value per age class (the setting `n_age`);
  `NULL` leaves the rows unchanged.

- depletion:

  Initial depletion (proportion of unfished), `> 0`; `NULL` leaves the
  row unchanged.

## Value

The configuration.

## Details

**Rows written** (origin `"user"`):

- `settings`: `initial_state` = `method`.

- `parameters`, `quantity = "initial_state"`:

  - `initial_f` (annual F; `target` = fishery, fixed): with `initial_f`
    given, one row per fishery, replacing the existing rows;

  - `initial_deviation` (`index` = age class, fixed) and
    `initial_bias_adjustment` (fixed): with `deviations` `TRUE` (0) or
    numbers (one per age class), replacing the existing rows; `FALSE`
    removes them. The bias adjustment is 0 where the deviation is 0 (it
    has no variance to correct for) and 1 where it is not;
    [`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
    with `estimate = TRUE` sets it to 1 again;

  - `initial_depletion` (proportion of unfished, fixed): with
    `depletion` given, one row.

Each argument replaces all rows of its parameter:
`initial_f = c(ps = 0.2)` leaves one `initial_f` row, for `ps`, and
removes the other fisheries' rows (give every fishery to keep them). A
fleet with no positive catch in the model years (an index fleet) needs
no row:
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
fills its slot with the engine's fixed 1e-8; a fishery with positive
catch in the model years and no row is reported.

Rows are fixed (`estimate = FALSE`, as opal 0.2.0's
[`get_map()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_map.md));
use
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
to estimate them. Only `"equilibrium"` runs on this version of the
engine; other methods are kept and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) reports the stage that adds them (stage 9).

## See also

Other configuration verbs:
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md),
[`move()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/move.md),
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md),
[`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md),
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md),
[`process_error()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/process_error.md),
[`recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/recruitment.md),
[`setting()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/setting.md),
[`spawning()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/spawning.md),
[`timing()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/timing.md),
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md),
[`vary-patterns`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
[`weights.opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/weights.opal_config.md)

## Examples

``` r
# `year` is the calendar year; timing within it is `month` or `season`.
dat <- opal_data(
  catch = data.frame(fleet = "longline", year = 2001:2003,
                     value = c(120, 135, 110), units = "t"))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: no selectivity rows for 'longline' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
cfg <- initial_state(cfg, "equilibrium_catch", initial_f = 0.1)
setting(cfg, "initial_state")
#> [1] "equilibrium_catch"
cfg$parameters[cfg$parameters$quantity == "initial_state", 1:9]
#>        quantity parameter version   target group index init transform lower
#> 7 initial_state initial_f    <NA> longline   all     1  0.1       log 1e-12
```

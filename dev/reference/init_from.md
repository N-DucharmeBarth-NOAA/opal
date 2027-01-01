# Starting values from a fit

`init_from()` writes the estimates of a fitted model into the `init`
column of a configuration's parameters table, so a model can be refitted
from them or changed and refitted (for example, after adding a version
of catchability). Values that the fit held fixed are taken too: where
they replace a fixed value of `cfg` (a steepness, say), a message
(`opal_init_from_fixed`) names them and gives the call that sets them
back.

## Usage

``` r
init_from(cfg, fit)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- fit:

  The fitted model: an
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  with a fit (its fitted parameter list, `fit$parameters`, is used), or
  a 0.2.0 parameter list on the engine scale (as `obj$env$parList()`
  returns it). The bare list of a fit with `engine = "event_walk"` is an
  error: give the fit.

## Value

`cfg` with `init` updated (and `origin` `"user"` on changed rows).

## Details

Call `init_from()` before changing the structure the fit was made with
(for example, before adding catchability or selectivity versions with
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)):
a version added afterwards copies the values of the version it comes
from. One that `cfg` already has but the fit does not keeps its `init`,
because the fit has no value of that name, and a message says so. The
same goes for a selectivity whose form was changed with
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md).

**Give the fitted object** (`fit`, an
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
with a fit) where you can: it says how the model was set up. A bare
parameter list (for fits made with opal 0.2.0) has no bias adjustment
and no composition distribution.

**Parameters without rows.** A value of the fit that the configuration
has no row for is not carried over, and a message names it, with the
call that adds its rows without changing anything else, or the rows to
add (unless it is the value the model takes without a row, e.g. an
initial fishing mortality of 0 or 1e-8). A fitted Dirichlet or
Dirichlet-multinomial model has every dispersion without a row named,
with the [`weights()`](https://rdrr.io/r/stats/weights.html) call that
adds them (it sets the distribution of those fleets: check it is the one
you want); a fitted multinomial model uses none. For a parameter list
the message names the dispersion values other than 0 and prints no call:
they matter only if the fitted model was Dirichlet(-multinomial). The
call for the initial state is
[`initial_state()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/initial_state.md);
other rows come from
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md),
`opal_config(biology = )` or a direct edit.

**By name.** A fitted object that was made from a configuration has
names. Its values go to the rows of the same name: the same version,
fleet or index, slot, year and step, or age. So `cfg` can have other
years, fleets, versions or length bins than the fit. Values without a
row are named (`opal_init_from_no_rows`), and so are the estimated rows
for which the fit has no value (`opal_init_from_no_values`).
Selectivities that the fit does not name, because
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
gave fleets with one version other values, are not carried over, and a
message says so. No bias adjustment is then taken from the fit; a
message (`opal_init_from_bias_kept`) says where those of the fit are
others.

**Units.** A fit that was made from a configuration with another unit of
length, mass or numbers is an error (`opal_init_from_units`): its values
are not converted. Give the values of `cfg` in the units of the fit and
set these with
[`setting()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/setting.md).
Catchability is converted where the setting `catchability_unit` of the
fit is another than that of `cfg`: at the estimates of the fit, with a
message (`opal_init_from_catchability`). That of a bare list, of a fit
without a configuration and of a fit of opal 0.2.0 with hyperstability
is converted in `cfg`, when it has the other values. Bounds and priors
of `cfg` stay.

**By position.** The values of a bare list, and of a fit without a
configuration, are placed by their position. So are those of a fit of
0.2.0's engine whose rows are the same as those of `cfg`, where the name
gives the same row. The paragraphs on the bias adjustment and on sizes
are about these.

**Bias adjustment.** A fixed deviation and its adjustment belong
together. From a fitted object, every fixed deviation that is not 0
after the call, or changed in it, takes the fit's adjustment
(`bias_adj_y` or `init_bias_adj_a`; without them, 1 for recruitment and
0 for initial ages), whatever `cfg` had; one that was 0 and stays 0
keeps its own, so a configuration given its own fit does not change.
Where `cfg` has no bias adjustment rows and the fit's differs, the
message names it. A deviation that is 0 in the fit and held at 0 in
`cfg` (fixed, or without a row) with another adjustment than the fit's
is named too: no number changes, but the starting objective can differ
from the fit's. From a parameter list, a fixed deviation that goes from
0 to another value has an adjustment of 0 replaced by 1, as
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
gives it, one that goes to 0 gets 0, and all others stay. The adjustment
of **estimated** deviations is not taken from the fit: set it with
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)`(cfg, "recruitment_bias_adjustment", init = )`
or `"initial_bias_adjustment"`. A deviation added with
`initial_state(deviations = TRUE)` is fixed. If the fit estimated it,
use `parameter_values(cfg, "initial_deviation", estimate = TRUE)`; that
turns an adjustment of 0 into 1, so if the fit used 0 (the engine's
default for initial ages) then run
`parameter_values(cfg, "initial_bias_adjustment", init = 0)`.

**Priors** stay as they are in `cfg`, so they add no difference from the
fitted model's objective only if `cfg` has the fit's priors.

The list form is the one of opal 0.2.0's engine, keyed by its parameter
names (`log_B0`, `par_sel`, ...). A form keyed by the parameters table's
columns follows with the stage 1b engine, whose parameters have no 0.2.0
names.

**Sizes.** Each element must have the size the configuration gives it
(`par_sel` a matrix of fleets x 6, or a vector of that many values read
in column order, all fleets' first slot first; `log_lf_tau`,
`log_wf_tau` and `log_init_F_f` one value per fleet; `rdev_y` one per
model step, which is one per year only when `dt = 1`; `init_rdev_a` one
per age class; the per-index elements one per catchability version,
which is one per index series unless
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
split it by season or block). The other elements are plain vectors, not
matrices. A single value is recycled to the element's whole size. Any
other size, a reshaped `par_sel`, or an element the configuration has
none of stops with an error of class `opal_legacy_shape` listing every
such element, so a fit from a model with another set of fleets (for
example, one with an index series split into mirrored fisheries) is
sliced to the configuration before it is placed, not placed into the
wrong rows.

## See also

[`opal_from_legacy()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_legacy.md),
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md)

## Examples

``` r
inputs <- opaka_quickstart_inputs()
cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
                        inputs$parameters, inputs$map)
start <- inputs$parameters
start$log_B0 <- 9.5
cfg <- init_from(cfg, start)
cfg$parameters[cfg$parameters$parameter == "B0", c("parameter", "init")]
#>   parameter     init
#> 1        B0 13359.73
```

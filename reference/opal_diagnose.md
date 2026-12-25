# Diagnose biological feasibility of an Opal model

Checks the initial-equilibrium and harvest penalties, population states,
biological inputs, catch reconstruction, and derived depletion. A
numerical optimum alone does not imply that these checks pass.

## Usage

``` r
opal_diagnose(x, penalty_tolerance = 1e-10, catch_tolerance = 1e-06)
```

## Arguments

- x:

  A configured or fitted `opal_obj`.

- penalty_tolerance:

  Maximum allowed positive continuation penalty.

- catch_tolerance:

  Maximum catch error divided by `pmax(1, observed)`.

## Value

A list with `passes`, named logical `checks`, numerical `metrics`,
`warnings` (character; messages about invalid observed catch, some of
which fail the check as the text says) and `invalid_catch` (a data frame
of the invalid observed catch cells, with `kind`).

## Details

Zero abundance is allowed, but unfished spawning output must be
positive. Catch is conditioned on, so its difference is a reconstruction
check, not an observation residual. Checks use the reported,
draw-specific biology. They do not assess identifiability or scientific
model adequacy.

Invalid observed catch is reported by cell (`invalid_catch`: fleet,
year, season, step, value, kind). The model removes catch only where it
is positive, so a negative value (such as MFCL's missing-catch code
`-1`) is removed as zero; it also lowers its fleet's total catch, and a
fleet whose total is zero or less is predicted without its catch. A
negative value only warns when setting the fleet's negative cells to 0
would not change that (`kind = "negative"`). When it would (the fleet's
positive catch is positive but its total is not), the model differs from
the one with zeros, and `catch_observations_valid` fails
(`kind = "negative-changes-fleet"`). NA, NaN and infinite values (also a
logical or other non-numeric array, whose cells are all NA) cannot be
evaluated and fail it too;
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/reference/opal_obj.md)
and
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/reference/opal_update.md)
reject them with an error of class `opal_data_catch_invalid`, so the
check meets them only in a stored or hand-edited object. `year` and
`season` in `invalid_catch` are 1-based indices into `catch_obs_ysf`.
`max_relative_catch_error` compares the finite non-negative cells with
the prediction, and the negative cells (of either kind) with 0, the
catch the model removes there; it is `Inf` only when no cell can be
compared.

## See also

Other assessment diagnostics:
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/reference/methot_taylor_ramp.md),
[`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/reference/opal_osa.md),
[`plot_composition()`](https://n-ducharmebarth-noaa.github.io/opal/reference/plot_composition.md),
[`plot_osa_residuals()`](https://n-ducharmebarth-noaa.github.io/opal/reference/plot_osa_residuals.md),
[`plot_osa_sdnr()`](https://n-ducharmebarth-noaa.github.io/opal/reference/plot_osa_sdnr.md),
[`plot_prior_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/reference/plot_prior_posterior.md)

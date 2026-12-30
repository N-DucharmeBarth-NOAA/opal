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
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
and
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
reject them with an error of class `opal_data_catch_invalid`, so the
check meets them only in a stored or hand-edited object. `year` and
`season` in `invalid_catch` are 1-based indices into `catch_obs_ysf`.
`max_relative_catch_error` compares the finite non-negative cells with
the prediction, and the negative cells (of either kind) with 0, the
catch the model removes there; it is `Inf` only when no cell can be
compared.

When the objective or gradient at the start of a fixed-effects model is
not finite (a random-effect start that fails still stops with its own
explanation), the result has `passes = FALSE`, the check `start_finite`
failing and `start`, a character vector that says why (the lines that
the error of
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
carries: the terms that are not finite, the first step whose fleets'
catches together exceed the vulnerable biomass, and the `B0` start).

A model set up with `opal_setup(engine = "event_walk")` has the same
checks and tolerances. Some read something else there.
`initial_equilibrium` is the penalty on the initial state alone and
`harvest_penalty` that on the catches alone, so that a problem of the
initial state fails one of them. `harvest` and `max_harvest` are the
largest harvest rate at age before the factor that keeps it below 1.
`catch_reconstruction` is the catch that this factor and a fleet with
almost no fish leave, so it can fail where opal 0.2.0 took more fish
than there were. Two sound fits can fail too. A fleet that finds less
than about 1 unit of vulnerable stock always leaves a small part of its
catch. And from a harvest rate at age of about 0.992 up, the penalty
that keeps the rate below 1 is above `penalty_tolerance`.
`catch_observations_valid` is always `TRUE`:
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
refuses such a catch.

## See also

Other assessment diagnostics:
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md),
[`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md),
[`plot_composition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_composition.md),
[`plot_osa_residuals()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_osa_residuals.md),
[`plot_osa_sdnr()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_osa_sdnr.md),
[`plot_prior_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_prior_posterior.md)

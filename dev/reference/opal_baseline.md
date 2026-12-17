# `opal` model regression baseline

A saved reference run of the bundled WCPO bigeye tuna model (the WCPFC
SC22 retained 15-fishery diagnostic model, see
[opal_baseline_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_baseline_data.md))
at its stored estimates. It documents the objective (4087.164083),
gradient, and RTMB report output used by the
`dev/vignettes/baseline.qmd` workflow to detect numerical regressions
and timing changes before and after refactors.

## Usage

``` r
opal_baseline
```

## Format

A named list accessible via `data(opal_baseline)` and packaged as
`data/opal_baseline.rda`.

## Source

`data-raw/generate-wcpo-bet-baseline.R`, which writes the reference run
saved to `data/opal_baseline.rda`; `dev/vignettes/baseline.qmd` compares
a build against it.

## Details

Before this change the baseline was a profiling fixture, not an
assessment (selectivities fixed at start values, unweighted
compositions). It is now the SC22 model and is written by
`data-raw/generate-wcpo-bet-baseline.R`.

### Baseline contents

- timestamp:

  Time when the baseline was created.

- description:

  Free-form label ("WCPO bigeye, SC22 retained model
  (directional_moderate)").

- opal_version:

  Version string of the installed `opal` package.

- dimensions:

  Named list with `n_year`, `n_age`, `n_fishery`, `n_season`, `n_len`,
  `n_lf`, `n_wt`, and `n_wf` from the model inputs.

- nll:

  Negative log-likelihood at the reference parameter set.

- gradient:

  Gradient vector evaluated at `obj$par` for the baseline.

- max_gr:

  Maximum absolute gradient entry.

- timing:

  List with `fn_elapsed`, `gr_elapsed`, `fn_median`, and `gr_median`
  values that summarize runtime measurements used in the comparison
  vignette.

- report:

  Sublist containing the baseline's `number_ysa`, `spawning_biomass_y`,
  catch and harvest rate predictions (`catch_pred_fya`,
  `catch_pred_ysf`, `hrate_ysa`, `hrate_ysfa`), selectivity curves
  (`sel_fya`), and log-likelihood components (`lp_prior`, `lp_penalty`,
  `lp_rec`, `lp_cpue`, `lp_lf`, `lp_wf`).

- par_values:

  Vector of `obj$par` values that produced the baseline.

## Examples

``` r
if (FALSE) { # \dontrun{
  data(opal_baseline)
  str(opal_baseline$dimensions)
  opal_baseline$timing$fn_median
} # }
```

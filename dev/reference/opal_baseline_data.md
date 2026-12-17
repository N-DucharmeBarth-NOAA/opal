# Opal Baseline Data

The data list of the bundled WCPO bigeye tuna model: the retained
15-fishery diagnostic model presented to WCPFC SC22
("directional_moderate"), rebuilt from
[wcpo_bet_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/wcpo_bet_data.md),
[wcpo_bet_lf](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/wcpo_bet_lf.md)
and
[wcpo_bet_wf](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/wcpo_bet_wf.md).

## Usage

``` r
opal_baseline_data
```

## Format

An object of class `list` of length 102.

## Source

`data-raw/generate-wcpo-bet-baseline.R`, from the WCPFC SC22 diagnostic
model results (opal-documentation).

## Details

It uses the same catch, CPUE, biology and 15 fleets as
[wcpo_bet_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/wcpo_bet_data.md).
The settings are those of the SC22 model:

- length compositions of fleets 8-14 and weight compositions of fleets
  1-4, 6, 7 and 15, with input sample sizes divided by `var_adjust`
  (length 400, fleet 8 25000, fleet 10 1600; weight 10000, fleets 3, 6
  and 7 40000);

- four seasonal CPUE indices (one per quarter), each with its own
  catchability;

- no priors (`priors` is empty).

MFCL's missing-catch code `-1` (fleet 12, step 265, 2018 Q1), which
[wcpo_bet_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/wcpo_bet_data.md)
still holds, is set to 0 here. The engine fishes it as zero, so the
objective does not change, but
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
no longer reports an invalid observed catch.

Use it with
[opal_baseline_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_baseline_parameters.md),
[opal_baseline_map](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_baseline_map.md)
and
[opal_baseline_bounds](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_baseline_bounds.md).
The refit needs the bounds: under opal's default bounds one selectivity
slot moves past the SC22 bound and the refit fails the harvest-penalty
check. `opal_obj(opal_baseline_data, model = "baseline")`, without a map
or bounds, builds this model with them.

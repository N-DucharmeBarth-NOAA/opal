# Get bundled initial parameter values

Loads the packaged initial parameter list that matches one of the
bundled opal model data sets.

## Usage

``` r
get_parameters(data = NULL, model = NULL)
```

## Arguments

- data:

  Optional model data list used to infer the bundled parameter set.

- model:

  Optional character model identifier. Supported values are
  `"opal_baseline"`, `"opakapaka"`, and `"wcpo_bet"`. Aliases
  `"baseline"`, `"opaka"`, and `"bet"` are also accepted. Supplying
  `model` is preferred when `data` has been modified after loading.

## Value

A `list` of initial parameter values.

## Details

If `data$k_mult_ages` is supplied, adds `log_k_mult` initialized to zero
(unit K multipliers).

Parameters for the alternative growth curves (see
[`get_growth`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_growth.md))
are added only when `data$growth_model` selects them:

- `growth_model = "richards"` adds `richards_b = 1`, which gives the VB
  curve.

- `growth_model = "cessation"` adds `log_L0` (initialized at `log_L1`),
  `log_rmax` (initialized at `log((L2 - L1) / (A2 - A1))`, length per
  model age step), `log_k_gc = 0` and `t50_gc` (initialized at the
  midpoint of the modeled ages, `(1 + n_age) / 2 + growth_age_offset`).

Under `growth_model = "cessation"`, `A2 > A1` and `L2 > L1` are required
for the `log_rmax` start; otherwise `get_parameters()` stops, and the
parameter list must be supplied with `log_rmax` set explicitly.

If `data$growth_sd_model = "sd"` (see
[`get_sd_at_age`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_sd_at_age.md)),
adds `log_SD1` and `log_SD2`, the log SDs of length-at-age at the
reference lengths, initialized at the SDs implied by the CVs:
`log_CV1 + log(L_ref1)` and `log_CV2 + log(L_ref2)`. The reference
lengths are those
[`opal_model`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_model.md)
uses: `L1` and `L2`, or under `growth_model = "cessation"` the starting
cessation curve at ages `A1` and `A2`. `log_CV1` and `log_CV2` are then
unused.

Under `growth_model = "cessation"` with `"sd"`, `log_SD1` and `log_SD2`
are absolute SDs (length units) at the curve's lengths at `A1` and `A2`.
[`get_map`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_map.md)
fixes them while the cessation curve is estimated, so their CV-implied
defaults come from the starting curve, and the implied CV at `A1` and
`A2` drifts as the fitted curve moves (as with SS3's
`CV_Growth_Pattern = 2`). To keep the CV relative to the fitted curve,
use `growth_sd_model = "cv"` or estimate `log_SD1` and `log_SD2` (remove
them from the map).

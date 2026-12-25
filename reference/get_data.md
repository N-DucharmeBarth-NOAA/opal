# Get bundled model data

Loads one of the packaged opal model data objects. This replaces the
legacy data-construction helper, which depended on historical raw inputs
that are no longer bundled with the package.

## Usage

``` r
get_data(
  model = c("opal_baseline", "opakapaka", "wcpo_bet"),
  include_parameters = FALSE
)
```

## Arguments

- model:

  Character model identifier. Supported values are `"opal_baseline"`,
  `"opakapaka"`, and `"wcpo_bet"`. Aliases `"baseline"`, `"opaka"`, and
  `"bet"` are also accepted.

- include_parameters:

  Logical; if `TRUE`, return a list with both `data` and matching
  initial `parameters`.

## Value

A data list, or a list with elements `data` and `parameters` when
`include_parameters = TRUE`. The data list of `"opal_baseline"` is ready
for
[`opal_obj`](https://n-ducharmebarth-noaa.github.io/opal/reference/opal_obj.md);
those of `"opakapaka"` and `"wcpo_bet"` are raw inputs (see Details).

## Details

`"opal_baseline"` is the model of opal's numerical tests: the
`"wcpo_bet"` inputs with length and weight compositions. It builds as it
is, but its parameters are test values, not estimates.

`"wcpo_bet"` is raw MFCL inputs, not a fitted or tuned model. Its data
list has catch and CPUE but no compositions: add them from
[`wcpo_bet_lf`](https://n-ducharmebarth-noaa.github.io/opal/reference/wcpo_bet_lf.md)
and
[`wcpo_bet_wf`](https://n-ducharmebarth-noaa.github.io/opal/reference/wcpo_bet_wf.md)
with
[`prep_lf_data`](https://n-ducharmebarth-noaa.github.io/opal/reference/prep_lf_data.md)
and
[`prep_wf_data`](https://n-ducharmebarth-noaa.github.io/opal/reference/prep_wf_data.md),
which also needs the weight bins (`wt_bin_start = 1`,
`wt_bin_width = 1`, `n_wt = 200`). The objective is not finite at the
bundled `log_B0` of 12, because the catches exceed the biomass: set a
larger start, for example 15, before
[`opal_build`](https://n-ducharmebarth-noaa.github.io/opal/reference/opal_build.md)
or
[`opal_fit`](https://n-ducharmebarth-noaa.github.io/opal/reference/opal_fit.md)
(see Examples).

`"opakapaka"` is raw inputs too: its lists cannot be built as they are.
[`opaka_quickstart_inputs`](https://n-ducharmebarth-noaa.github.io/opal/reference/opaka_quickstart_inputs.md)
makes the data, parameters and map of the quickstart assessment, a
fitted example, from them.

## Examples

``` r
# The raw WCPO bigeye inputs: add the compositions and raise the B0 start.
bet <- get_data("wcpo_bet", include_parameters = TRUE)
wide <- function(x) {
  x <- tidyr::pivot_wider(x, id_cols = c("fishery", "year", "month", "ts"),
                          names_from = "bin", values_from = "value",
                          values_fill = 0)
  x[order(x$fishery, x$ts), ]
}
data <- prep_lf_data(bet$data, wide(wcpo_bet_lf), lf_keep_fisheries = 8:14)
data$wt_bin_start <- 1  # 1 kg weight bins, not part of the raw inputs
data$wt_bin_width <- 1
data$n_wt <- 200L
data <- prep_wf_data(data, wide(wcpo_bet_wf),
                     wf_keep_fisheries = c(1:4, 6, 7, 15))
#> Warning: WF scheme 1 has observed bins narrower than overlapping source bins.
bet$parameters$log_B0 <- 15
x <- opal_obj(data, bet$parameters)
# \donttest{
x <- opal_build(x)
# }
```

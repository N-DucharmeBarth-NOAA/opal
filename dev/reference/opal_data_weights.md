# How much each data set weighs in a fit

`opal_data_weights()` shows, for a fitted model, the contribution of
each likelihood component and each fleet or index to the objective, and
for compositions how much each sample counts. Use it to see what the
composition weighting does, in particular the Dirichlet-multinomial that
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
uses by default, whose dispersion `theta` sets each fleet's effective
sample size.

## Usage

``` r
opal_data_weights(fit, cfg = NULL)
```

## Arguments

- fit:

  A fitted model without random effects: the result of
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md).
  A fit with random effects is an error (`weights_fit`): its objective
  is the Laplace marginal, not the sum of the terms.

- cfg:

  Optional: the
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  the fit was set up from, to name fleets and indices; otherwise they
  are named by their position (`"fleet_1"`, `"index_1"`). A fit set up
  with `engine = "event_walk"` has its own configuration and needs none;
  there a `cfg` that is not the fit's is an error
  (`opal_config_mismatch`).

## Value

A data frame (class `opal_data_weights`) with columns `component`,
`target`, `n_obs`, `nll`, `share`, `distribution`, `input_n`,
`effective_n`, `theta`, `theta_at_bound` and `sd_log`; printed as a
table.

## Details

For each index series: the number of observations, the negative
log-likelihood and its share of the objective, and the median SD of log
index (the input `sd_log` with any extra SD). For each fleet's length
and weight compositions: the number of samples, the negative
log-likelihood and its share, the median input sample size `n` (after
`var_adjust` and `n_cap`), the median effective sample size, and
`theta`:

- multinomial: effective n = n;

- Dirichlet-multinomial, `"dirichlet_multinomial"`, the saturating form
  (SS3 `CompError 2`; concentration `theta` times the predicted
  proportions): effective n = n (1 + theta) / (n + theta), at most
  `1 + theta`;

- Dirichlet (concentration n x theta x the predicted proportions):
  effective n = n x theta + 1.

`theta_at_bound` is `TRUE` when log theta is at a bound of the fit (the
dispersion rows' `lower` and `upper`; 0.2.0's -9 and 9 by default): at
the upper bound the data are no more dispersed than the multinomial
(effective n is n), at the lower bound each sample counts as about one
fish. Only the samples the likelihood uses are counted (not those of a
fleet whose catch is a removal, nor those with no fish: under the
Dirichlet-multinomial, an integer n of 0), and `input_n` is the integer
n under the Dirichlet-multinomial, as it uses. Recruitment, initial
recruitment, prior and penalty terms are rows of their own. Every term
is weighted (its likelihood weight, `lambda`), and the shares are of the
objective, the sum of the weighted terms (invariant 6).

## See also

[`weights.opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/weights.opal_config.md),
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)

## Examples

``` r
# \donttest{
inputs <- opaka_quickstart_inputs()
fit <- opal_fit(opal_obj(inputs$data, inputs$parameters, inputs$map))
#> Warning: NA/NaN function evaluation
#> Warning: The fit check failed; results are retained. The largest gradient is 0.0051, above 0.001. Try x <- opal_fit(x, newton_steps = 5), with `x` this fit.
opal_data_weights(fit)
#> Data weights (objective 1832.4121):
#>  component           target  n_obs nll     share distribution input_n
#>  index               index_1 75    -102.00 -5.6% lognormal           
#>  index               index_2  7      -9.61 -0.5% lognormal           
#>  length_composition  fleet_1 75    1640.00 89.7% multinomial  115    
#>  length_composition  fleet_3  7     180.00 9.8%  multinomial   60    
#>  recruitment                  1      41.80 2.3%                      
#>  initial_recruitment          1      12.20 0.7%                      
#>  prior                        1      66.30 3.6%                      
#>  penalty                      1       0.00 0.0%                      
#>  effective_n theta theta_at_bound sd_log
#>                                   0.1   
#>                                   0.1   
#>  115                                    
#>   60                                    
#>                                         
#>                                         
#>                                         
#>                                         
# }
```

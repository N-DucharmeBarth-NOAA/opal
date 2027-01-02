# Biological inputs of a new stock

`biology()` collects the biological inputs that cannot be estimated
reliably from fishery data: growth and its variability, natural
mortality, maturity, the length-weight relationship and the
stock-recruitment steepness, in fishery terms. Give the result to
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
(`opal_config(data, biology = biology(...))`), which writes them as rows
of the configuration tables, together with starting values derived from
the data.

## Usage

``` r
biology(
  natural_mortality,
  growth,
  growth_cv,
  maturity,
  length_weight,
  steepness,
  sigma_r = 0.6,
  fecundity = NULL,
  weight = NULL,
  spawning_potential = NULL,
  sex_ratio = NULL,
  n_age = NULL,
  growth_form = "von_bertalanffy",
  growth_variability = "cv"
)
```

## Arguments

- natural_mortality:

  Natural mortality per year (see Vectors).

- growth:

  Mean length at age: `c(L1 = , L2 = , k = , A1 = , A2 = )` or
  `c(Linf = , k = , t0 = )`, plus `b` for Richards growth.

- growth_cv:

  CV of length at the reference ages: one value, or two (at `A1` and at
  `A2`).

- maturity:

  Proportion mature (see Vectors).

- length_weight:

  `c(a = , b = )`: weight `a * length^b`, length in the model's length
  units and weight in its mass units.

- steepness:

  Beverton-Holt steepness (0.2-1).

- sigma_r:

  Standard deviation of log recruitment.

- fecundity, weight, spawning_potential, sex_ratio:

  Optional vectors (see Vectors). `weight` replaces the weight at age
  from `length_weight`; `spawning_potential` replaces sex ratio x
  maturity x fecundity.

- n_age:

  Number of age classes; `NULL` for the default (see Ages).

- growth_form:

  `"von_bertalanffy"`, `"richards"` or `"cessation"`.

- growth_variability:

  `"cv"` (CV linear in mean length) or `"sd"` (SD linear in mean length,
  constant below `A1` and above `A2`).

## Value

An `opal_biology` object: the validated inputs, for
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md).

## Details

**Units.** Lengths are in the model's length units (`"cm"` by default),
weights in its mass units (`"kg"`), ages in years and rates per year
(CONFIG-SPEC section 5.12). Age class `k` is the age
`min_age + (k - 1) * dt` years, with `min_age = dt` (one step) by
default; `opal_config(min_age = 0)` makes the first class age 0.

**Growth.** `growth` is either the reference lengths at reference ages,
`c(L1 = , L2 = , k = , A1 = , A2 = )` (the Schnute form opal uses: mean
lengths `L1` and `L2` at ages `A1` and `A2`, and the growth rate `k` per
year), or `c(Linf = , k = , t0 = )`, converted to `L1` and `L2` at the
first and last age classes. `growth_form` chooses the curve: von
Bertalanffy, Richards (`growth` also takes `b`, the shape; default 1,
the von Bertalanffy curve) or growth cessation (Maunder et al. 2018),
whose parameters start at the cessation curve closest to the von
Bertalanffy curve of `growth` (least squares at the age classes).

**Variability.** `growth_cv` is the CV of length at the first and second
reference ages (one value for both). Between these ages it is linear in
mean length; at younger and older ages it is that of the nearest
reference age, as in Stock Synthesis. Under the legacy preset the
straight line goes on outside them, as in opal 0.2.0. With
`growth_variability = "sd"`, the SDs of length at the reference ages are
written as well, at the CV times the curve's length at `A1` and `A2`
(SS3's `CV_Growth_Pattern = 2`).

**Vectors.** `natural_mortality`, `maturity`, `fecundity`, `weight`,
`spawning_potential` and `sex_ratio` each take

- one number: the same value at every age;

- a vector: one value per age class (its length sets `n_age` when
  `n_age` is not given);

- a data frame with columns `age` (years) or `length` (model length
  units) and `value`: values at those ages or lengths, interpolated
  linearly to the age classes or to the midpoints of the model length
  bins (constant beyond the first and last points);

- for `maturity` also a logistic curve, `c(length_50 = , length_95 = )`
  or `c(age_50 = , age_95 = )`: the lengths (ages) at 50% and 95%
  maturity.

Natural mortality is annual. Without `fecundity` and
`spawning_potential`, fecundity is the weight (from `weight`, else from
`length_weight`), so spawning output is mature biomass and `B0` is in
tonnes under the default units. Its rows in `cfg$parameters` have no
value (`init` is `NA`):
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
calculates the weight of the configuration as it then is, so that it
follows a change of growth, the length-weight relationship or a setting.
With as many length bins as age classes it is the weight at age of the
starting growth, also when growth is estimated.
`opal_setup(cfg)$inputs$data$fecundity` shows the values (with
`engine = "event_walk"`, `$engine_inputs$constants$fecundity`). A value
written in a row, with
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
or in the table, is used as it is;
`parameter_values(cfg, "fecundity", init = NA)` restores the default.
`sex_ratio` (the fraction of spawning output counted, e.g. 0.5 for
females only) is 1 by default.

**Ages.** `n_age` is the number of age classes; the last is a plus
group. Without `n_age` and without a vector at age, it covers the ages
at which 1% of an unfished cohort survives natural mortality
(`log(100) / M` years, with `M` the mean of `natural_mortality`).

## See also

[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md),
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md)

## Examples

``` r
bio <- biology(natural_mortality = 0.4,
               growth = c(L1 = 30, L2 = 150, k = 0.3, A1 = 1, A2 = 10),
               growth_cv = 0.1,
               maturity = c(length_50 = 100, length_95 = 120),
               length_weight = c(a = 2e-5, b = 3),
               steepness = 0.8, n_age = 12)
bio
#> <opal_biology>
#>   growth: von_bertalanffy, L1 =  30.0, L2 = 150.0, k =   0.3, A1 =   1.0, A2 =  10.0
#>   growth variability: cv, CV 0.1 and 0.1
#>   natural_mortality: 0.4
#>   maturity: logistic in length, 50% at 100, 95% at 120
#>   length-weight: a = 2e-05, b = 3
#>   steepness 0.8, sigma_r 0.6, n_age 12
dat <- opal_data(
  catch = data.frame(fleet = "longline", year = 2001:2010,
                     value = seq(100, 300, length.out = 10), units = "t"),
  indices = data.frame(index = "longline_cpue", fleet = "longline",
                       year = 2001:2010, value = seq(1.5, 0.8, length.out = 10),
                       sd_log = 0.2))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate", biology = bio)
#> Defaults from the biological inputs: length bins 0-205 cm by 5 (no length compositions: to 3 SDs above the mean length of the oldest age class, 153.9 cm); fecundity as weight at length (calculated by opal_setup(); spawning output is mature biomass); sex ratio 1 at every age (all spawning output counted).
#> Defaults derived from the data: catchability longline_cpue 1.128 (the geometric mean of the index; bounds 0.001 to 10 times it); B0 4388 (the spawning output of an unfished population of 20 times the largest annual catch, 300 t in 2010, a multiple calibrated on the bundled models).
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): B0 lognormal SD 1 (of the log), catchability lognormal SD 1.5 (of the log), selectivity normal SD 2 grid SDs (locations), lognormal SD 2 of the log (widths, shapes; 1 for the double normal's widths), logitnormal SD 2 on the logit (probabilities), growth_L1 lognormal SD 0.1 (of the log), growth_L2 lognormal SD 0.2 (of the log), growth_k lognormal SD 0.3 (of the log), growth_cv_1 lognormal SD 0.3 (of the log), growth_cv_2 lognormal SD 0.3 (of the log). Change them with priors().
cfg$parameters[cfg$parameters$quantity %in% c("growth", "stock_recruit"),
               c("quantity", "parameter", "init", "estimate", "prior", "origin")]
#>        quantity        parameter     init estimate     prior origin
#> 1 stock_recruit               B0 4388.258     TRUE lognormal   data
#> 2 stock_recruit        steepness    0.800    FALSE      none   user
#> 3 stock_recruit          sigma_r    0.600    FALSE      none   user
#> 4        growth        growth_L1   30.000    FALSE lognormal   user
#> 5        growth        growth_L2  150.000    FALSE lognormal   user
#> 6        growth         growth_k    0.300    FALSE lognormal   user
#> 7        growth growth_ref_age_1    1.000    FALSE      none   user
#> 8        growth growth_ref_age_2   10.000    FALSE      none   user
```

# Indian Ocean yellowfin tuna with the configuration interface

This article builds an assessment of the simulated Indian Ocean
yellowfin tuna stock (the data of the [cross-model
article](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/io-yft-ss3-comparison.md))
with the stage 1a configuration interface only:
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md),
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md),
the verbs, direct edits of the configuration tables and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md).
It builds the model twice.

- **A first model from the defaults** is the path of a new user: the
  observations as long tables, a configuration with the stock’s
  biological inputs, a look at what was written, a fit and its
  diagnostics. Nothing is tuned by hand.
- **A refined model** then changes the defaults one verb at a time, the
  way an assessor moves towards a Stock Synthesis (SS3) model: SS3’s
  biology at age, its composition weights, a catchability for each
  quarter, selectivity by fishery. It is close to the model opal 0.2.0
  fitted for this stock, written without the constraint of reproducing
  that fit to the last digit, and its fit is compared with it at the
  end.

Every wrapper is shown next to the rows it writes: a verb is a
convenience for an edit of the tables in `cfg`, and the tables are the
model. What the interface does not run yet is listed at the end. The
exact term-by-term reproduction of fit C2 of opal 0.2.0 is in the
[developer
article](https://github.com/N-DucharmeBarth-NOAA/opal/blob/dev/dev/vignettes/io-yft-matches-0.2.0.qmd).

``` r

library(opal)
library(ggplot2)
theme_set(theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank()))

cache <- readRDS(system.file("extdata", "io_yft_new_interface_cache.rds", package = "opal"))
```

> **Cached fits**
>
> The fits take minutes, so the article starts from estimates stored in
> `inst/extdata/io_yft_new_interface_cache.rds`, made by
> `data-raw/generate-io-yft-new-interface-cache.R`: the first model’s
> fits and the refined model’s, each from the default starting values by
> one `opal_fit(newton_steps = 5L)` call. The article attaches the
> stored optimiser results with
> [`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
> which runs the fit checks again; tests check that they are still the
> optimum of the models built here.

## A first model from the defaults

### The observations

`io_yft_obs` holds the observations of `io_yft_data` as
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)’s
long tables, in calendar time: the catch of 16 fisheries, one longline
abundance index, and length compositions (15 of the 16 fisheries;
`fishing_trol_2` has none) and the size compositions of the index fleet.

``` r

obs <- opal_data(io_yft_obs)
summary(obs)
#> <opal_data> fleets
#>            fleet    type units catch_rows catch_years catch_total index_rows length_samples
#>     fishing_gi_1 fishery 1000s        256   1952-2015   58644.842          0              7
#>     fishing_gi_4 fishery 1000s        256   1952-2015   19412.761          0             52
#>     fishing_hd_1 fishery 1000s        256   1952-2015   47115.216          0             47
#>     fishing_ll_1 fishery 1000s        248   1954-2015   47074.370          0            151
#>     fishing_ll_2 fishery 1000s        248   1954-2015    9146.365          0             81
#>     fishing_ll_3 fishery 1000s        248   1954-2015    4744.187          0             14
#>     fishing_ll_4 fishery 1000s        250   1953-2015   33189.318          0            169
#>  fishing_other_1 fishery 1000s        256   1952-2015   58433.018          0             71
#>  fishing_other_4 fishery 1000s        256   1952-2015   40323.643          0             18
#>     fishing_bb_1 fishery 1000s        220   1952-2015  138227.785          0            116
#>     fishing_ps_1 fishery 1000s        137   1981-2015  369226.871          0            100
#>     fishing_ps_2 fishery 1000s        107   1981-2015   30289.964          0            135
#>     fishing_ps_4 fishery 1000s        136   1977-2015    9416.365          0            135
#>   fishing_trol_1 fishery 1000s        256   1952-2015   37630.634          0              1
#>   fishing_trol_2 fishery 1000s        256   1952-2015   32907.518          0              0
#>   fishing_trol_4 fishery 1000s        256   1952-2015   92779.849          0             17
#>           llcpue  survey  <NA>          0        <NA>       0.000        176            127
#>  weight_samples bin_units
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0        cm
#>               0      <NA>
#>               0        cm
#>               0        cm
#> 
#> Indices
#>   index  fleet   units rows     years mean_sd_log
#>  llcpue llcpue numbers  176 1972-2015  0.08364084
```

``` r

plot(obs)
```

![](io-yft-new-interface_files/figure-html/data-plot-1.png)

The tables are plain data frames. A fleet’s catch rows, for example:

``` r

head(obs$catch, 3)
#>          fleet year month season   value units
#> 1 fishing_gi_1 1952    NA      1 13.7175 1000s
#> 2 fishing_gi_1 1952    NA      2 13.7175 1000s
#> 3 fishing_gi_1 1952    NA      3 13.7175 1000s
head(obs$compositions[obs$compositions$fleet == "llcpue", ], 3)
#>        fleet   type year month season  sex bin_lower bin_upper    count bin_units
#> 43447 llcpue length 1972    NA      1 <NA>        30        40 0.000000        cm
#> 43448 llcpue length 1972    NA      1 <NA>        40        50 0.000000        cm
#> 43449 llcpue length 1972    NA      1 <NA>        50        60 1.304084        cm
```

### The configuration

[`biology()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/biology.md)
collects what fishery data cannot estimate: natural mortality, growth,
its variability, maturity, the length-weight relationship and steepness.
The values here are round numbers close to the simulation’s, not tuned.

``` r

bio <- biology(natural_mortality = 0.6,
               growth = c(L1 = 22, L2 = 144, k = 0.5, A1 = 0.25, A2 = 7),
               growth_cv = 0.1,
               maturity = c(length_50 = 75, length_95 = 100),
               length_weight = c(a = 2.459e-05, b = 2.9667),
               steepness = 0.8)
bio
#> <opal_biology>
#>   growth: von_bertalanffy, L1 =  22.00, L2 = 144.00, k =   0.50, A1 =   0.25, A2 =   7.00
#>   growth variability: cv, CV 0.1 and 0.1
#>   natural_mortality: 0.6
#>   maturity: logistic in length, 50% at 75, 95% at 100
#>   length-weight: a = 2.459e-05, b = 2.9667
#>   steepness 0.8, sigma_r 0.6, n_age from M
```

[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
takes the data, the model step (a quarter, `dt = 0.25`), the catch
method the engine runs and the biology. Its messages say what it derived
from the data; they are shown here once.

``` r

cfg1 <- opal_config(io_yft_obs, dt = 0.25, catch_method = "harvest_rate", biology = bio)
#> Defaults derived from the data: length bins from 10 cm (the smallest lower edge), width 5 cm (the bins of every length sample's most common width fall on it), 39 bins (to 205 cm, the largest upper edge). 1114 of 1241 length samples have edges off this grid; opal_setup() rebins them (composition_require_aligned = FALSE).
#> Compositions: Dirichlet-multinomial for 'fishing_gi_1', 'fishing_gi_4', 'fishing_hd_1', 'fishing_ll_1', 'fishing_ll_2', 'fishing_ll_3', 'fishing_ll_4', 'fishing_other_1', 'fishing_other_4', 'fishing_bb_1' and 6 more, with the dispersion (theta) estimated per fleet from 1, so each fleet's samples are weighted by the data (effective n = n (1 + theta) / (n + theta)). After a fit, opal_data_weights() shows each data set's weight; weights(distribution = "multinomial") restores the multinomial.
#> Defaults from the biological inputs: n_age 31 (age classes to 7.75 years, where 1% of an unfished cohort survives M = 0.6); fecundity as weight at length (calculated by opal_setup(); spawning output is mature biomass); sex ratio 1 at every age (all spawning output counted).
#> Defaults derived from the data: catchability llcpue 42280 (the geometric mean of the index; bounds 0.001 to 10 times it); selectivity of 'fishing_gi_1', 'fishing_gi_4', 'fishing_hd_1', 'fishing_ll_1', 'fishing_ll_2' and 11 more from their compositions (50% at the lengths where the pooled composition is half its mode, full at the mode); selectivity of 'fishing_trol_2', without compositions of its own, from the compositions of all fleets; B0 15010000 (the spawning output of an unfished population of 20 times the largest annual catch, 852200 t in 2014, a multiple calibrated on the bundled models; catch in numbers weighed at the unfished mean weight).
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): B0 lognormal SD 1 (of the log), catchability lognormal SD 1.5 (of the log), selectivity normal SD 2 grid SDs (locations), lognormal SD 2 of the log (widths, shapes; 1 for the double normal's widths), logitnormal SD 2 on the logit (probabilities), growth_L1 lognormal SD 0.1 (of the log), growth_L2 lognormal SD 0.2 (of the log), growth_k lognormal SD 0.3 (of the log), growth_cv_1 lognormal SD 0.3 (of the log), growth_cv_2 lognormal SD 0.3 (of the log), length_comp_theta lognormal SD 2 (of the log). Change them with priors().
cfg1
#> <opal_config>
#> Calendar: model years 1952-2015, 4 steps per year (dt = 0.25), 256 steps
#> Catch method: harvest_rate
#> Model units: lengths cm, masses kg, numbers 1000s (biomass t)
#> Length bins: 10-205 cm by 5 (39)
#> Ages: 0.25 to 7.75 years (31 classes)
#> Fecundity: the weight of the fish, calculated by opal_setup() from length-weight
#> Data: 17 fleets, 3642 catch rows, 1 index series, 45224 composition rows
#> Tables (rows): calendar 256, settings 29, partitions 1, partition_groups 1, timing 1434, versions 43, version_map 43, recruitment 1, spawning 1, parameters 786, likelihood 21, outputs 6, phases 0
```

The messages name four defaults that matter for this stock:

- **The length grid** is 10-205 cm by 5 cm, from the data’s bin edges.
- **Compositions** are Dirichlet-multinomial, with the dispersion
  estimated per fleet (see “Composition weighting” below).
- **Starting values** come from the data: the biomass scale from the
  catch, catchability from the index, selectivity from the compositions.
- **Priors** are opal 0.2.0’s types and widths, centred on the starting
  values.

[`summary()`](https://rdrr.io/r/base/summary.html) shows what the
configuration means per fleet and index:

``` r

summary(cfg1)
#> <opal_config> summary
#> Calendar: model years 1952-2015, dt = 0.25 (256 steps)
#> Length grid: 10-205 cm by 5 (39 bins)
#> Fecundity: the weight of the fish, calculated by opal_setup() from length-weight
#> 
#> Fleets
#>            fleet    type      selectivity        versions shared_with
#>     fishing_gi_1 fishery length: logistic    fishing_gi_1        <NA>
#>     fishing_gi_4 fishery length: logistic    fishing_gi_4        <NA>
#>     fishing_hd_1 fishery length: logistic    fishing_hd_1        <NA>
#>     fishing_ll_1 fishery length: logistic    fishing_ll_1        <NA>
#>     fishing_ll_2 fishery length: logistic    fishing_ll_2        <NA>
#>     fishing_ll_3 fishery length: logistic    fishing_ll_3        <NA>
#>     fishing_ll_4 fishery length: logistic    fishing_ll_4        <NA>
#>  fishing_other_1 fishery length: logistic fishing_other_1        <NA>
#>  fishing_other_4 fishery length: logistic fishing_other_4        <NA>
#>     fishing_bb_1 fishery length: logistic    fishing_bb_1        <NA>
#>     fishing_ps_1 fishery length: logistic    fishing_ps_1        <NA>
#>     fishing_ps_2 fishery length: logistic    fishing_ps_2        <NA>
#>     fishing_ps_4 fishery length: logistic    fishing_ps_4        <NA>
#>   fishing_trol_1 fishery length: logistic  fishing_trol_1        <NA>
#>   fishing_trol_2 fishery length: logistic  fishing_trol_2        <NA>
#>   fishing_trol_4 fishery length: logistic  fishing_trol_4        <NA>
#>           llcpue  survey length: logistic          llcpue        <NA>
#>               length_composition weight_composition
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>                             <NA>               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#>  lambda 1, dirichlet_multinomial               <NA>
#> 
#> Selectivity (natural units; * estimated)
#>   fishing_gi_1 (logistic; fishing_gi_1): l50 65.61 cm* [normal 65.61 +- 114 cm], l95_minus_l50 6.891 cm* [lognormal 6.891 x/ 7.389]; L95 72.5 cm
#>   fishing_gi_4 (logistic; fishing_gi_4): l50 57.04 cm* [normal 57.04 +- 114 cm], l95_minus_l50 10.46 cm* [lognormal 10.46 x/ 7.389]; L95 67.5 cm
#>   fishing_hd_1 (logistic; fishing_hd_1): l50 56.38 cm* [normal 56.38 +- 114 cm], l95_minus_l50 11.12 cm* [lognormal 11.12 x/ 7.389]; L95 67.5 cm
#>   fishing_ll_1 (logistic; fishing_ll_1): l50 52.85 cm* [normal 52.85 +- 114 cm], l95_minus_l50 79.65 cm* [lognormal 79.65 x/ 7.389]; L95 132.5 cm
#>   fishing_ll_2 (logistic; fishing_ll_2): l50 98.79 cm* [normal 98.79 +- 114 cm], l95_minus_l50 33.71 cm* [lognormal 33.71 x/ 7.389]; L95 132.5 cm
#>   fishing_ll_3 (logistic; fishing_ll_3): l50 84.25 cm* [normal 84.25 +- 114 cm], l95_minus_l50 8.255 cm* [lognormal 8.255 x/ 7.389]; L95 92.5 cm
#>   fishing_ll_4 (logistic; fishing_ll_4): l50 78.16 cm* [normal 78.16 +- 114 cm], l95_minus_l50 39.34 cm* [lognormal 39.34 x/ 7.389]; L95 117.5 cm
#>   fishing_other_1 (logistic; fishing_other_1): l50 50 cm* [normal 50 +- 114 cm], l95_minus_l50 12.5 cm* [lognormal 12.5 x/ 7.389]; L95 62.5 cm
#>   fishing_other_4 (logistic; fishing_other_4): l50 46.8 cm* [normal 46.8 +- 114 cm], l95_minus_l50 10.7 cm* [lognormal 10.7 x/ 7.389]; L95 57.5 cm
#>   fishing_bb_1 (logistic; fishing_bb_1): l50 44.08 cm* [normal 44.08 +- 114 cm], l95_minus_l50 8.423 cm* [lognormal 8.423 x/ 7.389]; L95 52.5 cm
#>   fishing_ps_1 (logistic; fishing_ps_1): l50 52.3 cm* [normal 52.3 +- 114 cm], l95_minus_l50 15.2 cm* [lognormal 15.2 x/ 7.389]; L95 67.5 cm
#>   fishing_ps_2 (logistic; fishing_ps_2): l50 51.7 cm* [normal 51.7 +- 114 cm], l95_minus_l50 10.8 cm* [lognormal 10.8 x/ 7.389]; L95 62.5 cm
#>   fishing_ps_4 (logistic; fishing_ps_4): l50 52.14 cm* [normal 52.14 +- 114 cm], l95_minus_l50 10.36 cm* [lognormal 10.36 x/ 7.389]; L95 62.5 cm
#>   fishing_trol_1 (logistic; fishing_trol_1): l50 47.5 cm* [normal 47.5 +- 114 cm], l95_minus_l50 5 cm* [lognormal 5 x/ 7.389]; L95 52.5 cm
#>   fishing_trol_2 (logistic; fishing_trol_2): l50 50 cm* [normal 50 +- 114 cm], l95_minus_l50 12.5 cm* [lognormal 12.5 x/ 7.389]; L95 62.5 cm
#>   fishing_trol_4 (logistic; fishing_trol_4): l50 50.16 cm* [normal 50.16 +- 114 cm], l95_minus_l50 12.34 cm* [lognormal 12.34 x/ 7.389]; L95 62.5 cm
#>   llcpue (logistic; llcpue): l50 51.64 cm* [normal 51.64 +- 114 cm], l95_minus_l50 65.86 cm* [lognormal 65.86 x/ 7.389]; L95 117.5 cm
#> 
#> Indices
#>   index  fleet catchability versions          likelihood
#>  llcpue llcpue    estimated   llcpue lambda 1, lognormal
#> 
#> Estimated parameters: 308 fixed effects, 0 random effects
#> Settings changed from the defaults: none
```

#### The rows behind the defaults

Every parameter has a row in the `parameters` table, with its starting
value, bounds, prior and where the value came from (`origin`):

``` r

subset(cfg1$parameters, quantity == "stock_recruit",
       select = c(parameter, init, lower, upper, estimate, prior, prior_par1, origin))
#>   parameter       init lower      upper estimate     prior prior_par1 origin
#> 1        B0 15011401.7  1.00 3584912846     TRUE lognormal   15011402   data
#> 2 steepness        0.8  0.21          1    FALSE      none         NA   user
#> 3   sigma_r        0.6  0.10          2    FALSE      none         NA   user
```

### The setup messages

[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
validates the configuration and prepares the engine’s inputs. Its
messages are kept in the result, with the phase that raised them:

``` r

setup1 <- opal_setup(cfg1)
setup1
#> <opal_setup> for the opal 0.2.0 engine
#> Calendar: model years 1952-2015, dt = 0.25 (256 steps); catch method harvest_rate
#> Fleets: fishing_gi_1, fishing_gi_4, fishing_hd_1, fishing_ll_1, fishing_ll_2, fishing_ll_3, fishing_ll_4, fishing_other_1, fishing_other_4, fishing_bb_1 and 7 more
#> Indices: llcpue
#> Parameters: 786 rows, 308 estimated (a shared element counts once)
#> Parameter rows by origin: data 104, default 601, preset 0, user 81 
#> Messages (6):
#>   [message] setup_bins_rebinned: 1114 length samples of 'fishing_bb_1', 'fishing_gi_1', 'fishing_gi_4', 'fishing_hd_1', 'fishing_ll_1' and 10 more have bin edges off the model grid (width 5 cm from 10) and are rebinned by fractional overlap, uniform within a model bin (first: length bins of 'fishing_bb_1' in year 1983, season 1); largest share of a model bin split off: 0.4. 2 distinct bin mappings in all. Set composition_require_aligned = TRUE to make this an error.
#>   [message] setup_bins_narrow: Some observed bins of the length compositions of 'fishing_bb_1', 'fishing_gi_1', 'fishing_gi_4', 'fishing_hd_1', 'fishing_ll_1', 'fishing_ll_2', 'fishing_ll_3', 'fishing_ll_4', 'fishing_other_1', 'fishing_other_4' and 5 more are narrower than the model's bins there (the length grid; for weight, its bins converted to weight). The fish predicted in one model bin are shared among the observed bins by width, so the data cannot resolve the fit within a model bin.
#>   [message] setup_dm_integerization: LF Dirichlet-multinomial rounding: counts are rounded to whole numbers. Where bins that hold fish round to 0, the fitted distribution can be too narrow. Affected (median sample size; samples that lose more than 5% of their fish, their median loss): fishing_gi_4 (5; 46.2%, 15.7%), fishing_hd_1 (5; 72.3%, 16.3%), fishing_ll_1 (3; 96%, 40%), fishing_ll_2 (2; 77.8%, 40%), fishing_ll_3 (2; 78.6%, 40%), fishing_ll_4 (3; 98.8%, 40%), fishing_other_4 (5; 61.1%, 37.4%), fishing_bb_1 (5; 52.6%, 14%), fishing_ps_1 (6; 99%, 40%), fishing_ps_2 (6; 100%, 29%), fishing_ps_4 (7; 100%, 36.4%). Ways out:
#> * use the number of fish measured as the sample size
#> * combine length bins of the composition data (can help)
#> * or use the multinomial:
#>     cfg <- weights(cfg, "length_composition", distribution = "multinomial")
#>   [message] setup_bias_adjustment: The recruitment deviations are penalised fixed effects with a bias adjustment of 1: such a fit overstates unfished biomass (B0). After opal_fit(), opal_bias_adjust() refits with the Methot-Taylor adjustment.
#>   [warning] composition_no_catch: 69 of 1241 composition samples are in steps where their fleet has no catch, so they are compared with a flat composition: 'fishing_bb_1': 24 length samples, in step 125 (model year 1983, step 1 of 4), step 126 (model year 1983, step 2 of 4), step 127 (model year 1983, step 3 of 4) and 21 more steps; 'fishing_ps_2': 29 length samples, in step 121 (model year 1982, step 1 of 4), step 122 (model year 1982, step 2 of 4), step 124 (model year 1982, step 4 of 4) and 26 more steps; 'fishing_ps_4': 16 length samples, in step 134 (model year 1985, step 2 of 4), step 135 (model year 1985, step 3 of 4), step 138 (model year 1986, step 2 of 4) and 13 more steps. Check for missing catch or a sample in the wrong step.
#>   [message] setup_defaults: Estimated parameters starting from opal's defaults (origin "default" or "data"): stock_recruit 1, selectivity_length 34, catchability 1, composition_dispersion 16, recruitment_deviation 256. Change them with parameter_values() and priors(), or by editing cfg$parameters. Fecundity is the weight of the fish, calculated by opal_setup() from length-weight; its rows in cfg$parameters have no value (init NA).
setup1$messages[, c("phase", "kind", "id")]
#>         phase    kind                      id
#> 1  likelihood message     setup_bins_rebinned
#> 2  likelihood message       setup_bins_narrow
#> 3      inputs message setup_dm_integerization
#> 4 diagnostics message   setup_bias_adjustment
#> 5 diagnostics warning    composition_no_catch
#> 6 diagnostics message          setup_defaults
```

The `setup_bins_narrow` message is about the same bins: SS3’s 195-198 cm
bin is 3 cm wide, narrower than the 5 cm grid, so the fish predicted in
the model bin 195-200 cm are shared between it and the plus bin by
width. The `setup_bins_rebinned` message is the one to read for these
data. The fishery compositions use SS3’s data bins, whose upper edge 198
cm is the one edge that does not fall on the 5 cm grid (it ends the bin
195-198 and starts the plus bin 198-205, in the 1114 fishery samples),
so
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
rebins those samples by fractional overlap and says so. Setting
`composition_require_aligned = TRUE` would make it an error instead. The
developer article measures what the rebinning does to the fit.

The `composition_no_catch` warning is about the data, not the settings:
69 samples of `fishing_bb_1`, `fishing_ps_2` and `fishing_ps_4` are in
quarters where their fleet has no catch, so the model has nothing to
compare them with but a flat composition. In an assessment this is a
question for whoever prepared the data; here the samples stay in, as in
opal 0.2.0’s fit.

### Fit

The fit is one call from the default starting values:

``` r

fit1 <- opal_fit(opal_obj(setup1), newton_steps = 5L)
```

`newton_steps = 5L` is the setting the quickstart uses: Newton steps
with RTMB’s exact Hessian after the optimiser stops, which brings the
maximum gradient from about 8e-3 to 1e-10 here. No parameter, bound or
prior was changed, and the fit passes
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md).
It takes about 1.5 minutes, so the article attaches the optimiser result
of that call, stored in the cache, to the setup with
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md);
the checks run again.

``` r

fit1 <- opal_attach_fit(opal_obj(setup1), cache$part1$dirichlet_multinomial$opt)
opal_check(fit1)
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 308 
#> Objective: 12396.87 
#> Largest gradient: 1.5e-10 
#> Fit check: passed  | MCMC check: not run
```

The fits to the data come first:

``` r

plot_cpue(fit1)
```

![](io-yft-new-interface_files/figure-html/fit1-cpue-1.png)

A model built from the configuration plots in calendar time (the
simulated data start in 1952 by convention) with the fishery and index
names. The CPUE plot has one panel for each index and quarter, named in
its strip, with the predicted line drawn within the quarter.

[`plot_composition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_composition.md)
takes fleets by name and draws one panel for each of their samples.
`fishing_other_4` has few enough to read them all:

``` r

plot_composition(fit1, fishery = "fishing_other_4")
```

![](io-yft-new-interface_files/figure-html/fit1-composition-1.png)

The samples are small (a median of five fish), so single panels say
little; a misfit would show as the same departure in one sample after
another. The points are what the likelihood sees: the
Dirichlet-multinomial rounds the counts to whole fish, and for this
fishery the rounding drops a good part of many samples (the
`setup_dm_integerization` message above).

[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
returns every estimate under the keys of the configuration tables, in
the tables’ units, with its standard error, whether it sits at a bound
and who wrote its row. The index, the fishery just plotted and the
biomass scale:

``` r

est1 <- opal_estimates(fit1)
subset(est1, label == "B0" | grepl("^(llcpue|fishing_other_4):", label),
       c("label", "unit", "estimate", "se", "at_bound", "origin"))
#>                                 label unit     estimate           se at_bound  origin
#> 1                                  B0    t 2.459750e+06 1.417337e+05    FALSE    data
#> 2                 llcpue:catchability <NA> 4.298319e+04 2.763527e+02    FALSE    data
#> 11  fishing_other_4:length_comp_theta <NA> 1.441916e+01 6.142709e+00    FALSE default
#> 18           llcpue:length_comp_theta <NA> 2.274543e+01 2.487163e+00    FALSE default
#> 283               fishing_other_4:l50   cm 4.791497e+01 2.760369e+00    FALSE    data
#> 291                        llcpue:l50   cm 1.040391e+02 8.061217e+00    FALSE    data
#> 300     fishing_other_4:l95_minus_l50   cm 3.653877e+00 3.534029e+00    FALSE    data
#> 308              llcpue:l95_minus_l50   cm 6.125674e+01 5.553119e+00    FALSE    data
```

`catchability` here is the centred q that the engine estimates, relative
to the index’s mean prediction, so it is on the scale of the index
itself;
[`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md)
gives q in index units per unit of vulnerable biomass or numbers. With
the fit seen, the stock:

``` r

plot_biomass_spawning(fit1)
```

![](io-yft-new-interface_files/figure-html/fit1-biomass-1.png)

### Composition weighting

The default composition likelihood is the Dirichlet-multinomial in its
saturating parameterisation (SS3’s `CompError 2`, Thorson et al. 2017):
its concentration is `theta` times the predicted proportions, whatever
the sample size. Each fleet has a dispersion parameter `theta`
(`length_comp_theta`); a sample of input size `n` counts as an effective
`n (1 + theta) / (n + theta)`, which cannot exceed `1 + theta` however
large `n` is. A fleet whose compositions are more variable than a
multinomial of size `n` allows (because samples are not independent
draws of fish) is down-weighted by what the data say, instead of by a
number set by hand.
[`opal_data_weights()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data_weights.md)
shows the result for every data set after a fit: the share of the
objective, the input and effective sample sizes, and `theta`.

``` r

opal_data_weights(fit1, cfg1)
#> Data weights (objective 12396.871):
#>  component           target          n_obs nll     share distribution          input_n effective_n
#>  index               llcpue          176   -229.00 -1.9% lognormal                                
#>  length_composition  fishing_gi_1      7     66.90 0.5%  dirichlet_multinomial  5      4.33       
#>  length_composition  fishing_gi_4     52    520.00 4.2%  dirichlet_multinomial  5      4.65       
#>  length_composition  fishing_hd_1     47    429.00 3.5%  dirichlet_multinomial  5      4.79       
#>  length_composition  fishing_ll_1    151   1150.00 9.3%  dirichlet_multinomial  3      2.98       
#>  length_composition  fishing_ll_2     81    534.00 4.3%  dirichlet_multinomial  2      1.90       
#>  length_composition  fishing_ll_3     14     77.30 0.6%  dirichlet_multinomial  2      1.83       
#>  length_composition  fishing_ll_4    169   1130.00 9.1%  dirichlet_multinomial  3      2.98       
#>  length_composition  fishing_other_1  71    737.00 5.9%  dirichlet_multinomial  5      4.38       
#>  length_composition  fishing_other_4  18    197.00 1.6%  dirichlet_multinomial  5      3.97       
#>  length_composition  fishing_bb_1    116   1160.00 9.3%  dirichlet_multinomial  5      4.07       
#>  length_composition  fishing_ps_1    100    922.00 7.4%  dirichlet_multinomial  6      5.96       
#>  length_composition  fishing_ps_2    135   1530.00 12.4% dirichlet_multinomial  6      5.97       
#>  length_composition  fishing_ps_4    135   1700.00 13.7% dirichlet_multinomial  7      6.98       
#>  length_composition  fishing_trol_1    1      7.68 0.1%  dirichlet_multinomial  5      3.31       
#>  length_composition  fishing_trol_4   17    165.00 1.3%  dirichlet_multinomial  5      4.32       
#>  length_composition  llcpue          127   1920.00 15.5% dirichlet_multinomial 15      9.44       
#>  recruitment                           1    152.00 1.2%                                           
#>  initial_recruitment                   1      0.00 0.0%                                           
#>  prior                                 1    236.00 1.9%                                           
#>  penalty                               1      0.00 0.0%                                           
#>  theta   theta_at_bound sd_log
#>                         0.0748
#>    25.00                      
#>    53.00                      
#>    89.70                      
#>   270.00                      
#>    18.00                      
#>    10.10                      
#>   272.00                      
#>    27.30                      
#>    14.40                      
#>    16.60                      
#>   741.00                      
#>  1140.00                      
#>  1840.00                      
#>     6.86                      
#>    24.50                      
#>    22.70                      
#>                               
#>                               
#>                               
#> 
```

The effective sample sizes are below the nominal ones for most fleets
(the `input_n` and `effective_n` columns). The multinomial, 0.2.0’s
choice and the legacy preset’s, takes `n` at face value, and
[`weights()`](https://rdrr.io/r/stats/weights.html) switches to it in
one line, which writes the `distribution` column of every
length-composition row (`origin` becomes `"user"`) and removes the
`theta` rows the Dirichlet-multinomial needs. Editing the table by hand
the same way gives an
[`identical()`](https://rdrr.io/r/base/identical.html) configuration: a
verb is a shortcut for the edit, never a different model.

``` r

cfg1_mn <- weights(cfg1, "length_composition", distribution = "multinomial")
subset(cfg1_mn$likelihood, component == "length_composition",
       select = c(target, distribution, origin))[1:3, ]
#>         target distribution origin
#> 2 fishing_gi_1  multinomial   user
#> 3 fishing_gi_4  multinomial   user
#> 4 fishing_hd_1  multinomial   user
table(cfg1$likelihood$distribution[cfg1$likelihood$component == "length_composition"])
#> 
#> dirichlet_multinomial 
#>                    16
table(cfg1_mn$likelihood$distribution[cfg1_mn$likelihood$component == "length_composition"])
#> 
#> multinomial 
#>          16
c(theta_rows_dirichlet = sum(cfg1$parameters$quantity == "composition_dispersion"),
  theta_rows_multinomial = sum(cfg1_mn$parameters$quantity == "composition_dispersion"))
#>   theta_rows_dirichlet theta_rows_multinomial 
#>                     16                      0
```

The two weightings give different pictures of the stock. The multinomial
fit (stored in the cache, made like the first, from the default starting
values) ends at a different depletion (spawning biomass over `B0` at the
start of the last quarter):

``` r

data.frame(
  composition_likelihood = c("Dirichlet-multinomial (default)", "multinomial"),
  terminal_depletion = c(cache$part1$dirichlet_multinomial$terminal_depletion,
                         cache$part1$multinomial$terminal_depletion))
#>            composition_likelihood terminal_depletion
#> 1 Dirichlet-multinomial (default)          0.2162808
#> 2                     multinomial          0.3074687
```

The multinomial fit has the stock 0.31 of unfished, the default 0.22.
Neither is “the” answer: the weighting is a modelling choice the
interface now makes explicit, and part of the sensitivity analysis of a
real assessment. The linear parameterisation (concentration `n * theta`
times the predicted proportions, SS3’s `CompError 1`) is not offered
yet. One more column of the `likelihood` table is worth knowing:
`tails = "accumulate"`, the default, pools the model’s predicted
proportions outside a composition’s observed range into its end bins,
which is what SS3’s open first bin (“below 30 cm”) and plus bin of the
index fleet’s size compositions mean.

## A refined model, one verb at a time

The first model used round-number biology and the defaults. An assessor
moving towards an SS3 model changes them step by step. Each step below
is one call, followed by the rows it writes. The model is close to the
one opal 0.2.0 fitted for this stock (SS3’s biology and selectivity
patterns); the comparison with that fit is at the end of the section,
and its exact reproduction is in the [developer
article](https://github.com/N-DucharmeBarth-NOAA/opal/blob/dev/dev/vignettes/io-yft-matches-0.2.0.qmd).

### SS3’s biology

SS3’s biology is stored in `io_yft_data` as vectors at the 28 quarterly
age classes.
[`biology()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/biology.md)
takes them in place of the round numbers (natural mortality is per year,
SS3’s per-quarter value times four):

``` r

d <- io_yft_data                      # SS3's biology at the 28 quarterly age classes
bio_ss3 <- biology(
  natural_mortality = d$M * 4,        # SS3's value per quarter; biology() takes it per year
  growth = c(L1 = 22, L2 = 145, k = 0.455, A1 = 0.25, A2 = 7),   # mean length (cm) at the first
                                      # and last age class, K per year, ages in years
  growth_cv = 0.1,                    # CV of length at age (required: no default)
  maturity = d$maturity, fecundity = d$fecundity, weight = d$weight,
  spawning_potential = d$spawning_potential,   # SS3's maturity x fecundity at age
  length_weight = c(a = d$lw_a, b = d$lw_b),
  steepness = 0.8, sigma_r = 0.6)     # SS3: h = 0.8, sigma_R = 0.6
cfg_r <- opal_config(io_yft_obs, dt = 0.25, catch_method = "harvest_rate", biology = bio_ss3)
```

### Composition weights from SS3

The first model let the data weight each fleet’s length compositions
(Dirichlet-multinomial, `theta` estimated). The SS3 model instead used
the multinomial with a variance adjustment per fleet (SS3’s
`mult_by_lencomp_N`), and no size compositions for the longline index.
[`weights()`](https://rdrr.io/r/stats/weights.html) writes both; its
variance adjustment takes one value per fleet, named by fleet:

``` r

fisheries <- obs$fleets$fleet[obs$fleets$type == "fishery"]
var_adjust <- setNames(d$lf_var_adjust[1:16], fisheries)   # SS3's variance adjustment per fleet
# multinomial for every fleet (default: Dirichlet-multinomial); this also drops the theta rows
cfg_r <- weights(cfg_r, "length_composition", distribution = "multinomial")
# one value per fleet: the 15 fleets with compositions
cfg_r <- weights(cfg_r, "length_composition",
                 var_adjust = var_adjust[intersect(fisheries, obs$compositions$fleet)])
# the index's size compositions are not fitted here (default: fitted, tails accumulated)
cfg_r <- weights(cfg_r, "length_composition", "llcpue", use = FALSE)
subset(cfg_r$likelihood, component == "length_composition")[1:3,
       c("target", "use", "distribution", "var_adjust")]
#>         target  use distribution var_adjust
#> 2 fishing_gi_1 TRUE  multinomial  0.3787879
#> 3 fishing_gi_4 TRUE  multinomial  1.1111111
#> 4 fishing_hd_1 TRUE  multinomial  0.7812500
```

### A catchability for each quarter

The 0.2.0 model split the longline index into four quarterly series,
each with its own catchability, so that a seasonal pattern in what the
index sees does not bias the biomass scale (the default is one
catchability).
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
with
[`by_seasons()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)
writes one catchability version for each quarter of the year, and the
`version_map` row of each step:

``` r

cfg_r <- vary(cfg_r, "catchability", "llcpue", by = by_seasons())
subset(cfg_r$versions, quantity == "catchability")[, c("quantity", "version", "form")]
#>        quantity   version      form
#> 35 catchability llcpue_s1 estimated
#> 36 catchability llcpue_s2 estimated
#> 37 catchability llcpue_s3 estimated
#> 38 catchability llcpue_s4 estimated
```

### Selectivity by fishery

The default is a logistic (asymptotic) selectivity for every fleet,
started from its length compositions. SS3 used dome-shaped (double
normal) curves for most fisheries.
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md)
takes a vector of fleets; three longline fisheries and one purse seine
fishery, which catch mostly large fish and whose catch shows no decline
at the largest lengths, keep the logistic default. The parameters are
named slots in the units of the fishery (centimetres, a proportion, a
shape): the double normal’s `peak` (cm), `plateau_fraction`,
`ascending_width` and `descending_width` (cm; a half-width of the
descending limb, measured from the end of the plateau) and the end
levels `start` and `end` (rows 1 to 6 of the table, in that order), so a
slot is chosen by name with `slot =`. The length data of
`fishing_other_4` do not inform its descending width, so that slot is
fixed at its starting value (the default would estimate it):

``` r

asymptotic <- c("fishing_ll_1", "fishing_ll_2", "fishing_ll_4", "fishing_ps_4")
cfg_r <- form(cfg_r, "selectivity_length", setdiff(fisheries, asymptotic),
              form = "double_normal")
cfg_r <- parameter_values(cfg_r, "selectivity", version = "fishing_other_4",
                          slot = "descending_width", estimate = FALSE)
subset(cfg_r$parameters, parameter == "selectivity" & version == "fishing_other_4" &
         index <= 4)[, c("version", "index", "init", "estimate")]
#>             version index        init estimate
#> 201 fishing_other_4     1 57.50000000     TRUE
#> 202 fishing_other_4     2  0.01798621     TRUE
#> 203 fishing_other_4     3 10.70306464     TRUE
#> 204 fishing_other_4     4  5.98891876    FALSE
summary(cfg_r)$selectivity[summary(cfg_r)$selectivity$version == "fishing_other_4",
                           c("version", "form", "slots", "derived")]
#>           version          form
#> 9 fishing_other_4 double_normal
#>                                                                                                                                                                                                                                                                                                                     slots
#> 9 peak 57.5 cm* [normal 57.5 +- 114 cm], plateau_fraction 0.01799* [logitnormal 0.01799 +- 2 (logit)], ascending_width 10.7 cm* [lognormal 10.7 x/ 2.718], descending_width 5.989 cm [lognormal 5.989 x/ 2.718], start 0.0001234 [logitnormal 0.0001234 +- 2 (logit)], end 0.0001234 [logitnormal 0.0001234 +- 2 (logit)]
#>          derived
#> 9 peak2 64.98 cm
```

The values are in centimetres, so a prior is too: the default prior on a
location such as `peak` is normal with a standard deviation of twice the
standard deviation of the length grid (114 cm here), centred on the
starting value, which is nearly flat. It keeps opal 0.2.0’s objective;
choose a narrower one with `priors(slot = "peak", ...)` if the
compositions are not enough, until the default priors are revisited.

The three troll fisheries have one selectivity in SS3 (its pattern 15, a
mirror).
[`by_mirror()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)
points the second and third at the first and removes their own
parameters, so the shared curve is estimated once:

``` r

cfg_r <- vary(cfg_r, "selectivity_length", c("fishing_trol_2", "fishing_trol_4"),
              by = by_mirror("fishing_trol_1"))
subset(cfg_r$version_map, quantity == "selectivity_length" &
         target %in% c("fishing_trol_1", "fishing_trol_2", "fishing_trol_4"))[
  , c("target", "version")]
#>            target        version
#> 14 fishing_trol_1 fishing_trol_1
#> 15 fishing_trol_2 fishing_trol_1
#> 16 fishing_trol_4 fishing_trol_1
```

[`by_mirror()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)
removes the mirrored fleets’ rows and with them their priors, so the
shared curve carries one prior. The developer article writes the same
sharing as `share` labels on the rows, which keeps one prior per fleet:
that is how opal 0.2.0’s parameter map counts it, and it is needed there
only to reproduce 0.2.0’s objective.

### Growth: SS3’s age-specific K

SS3’s growth model 3 gives the age classes 2-10 a multiplier on K, and
approximates the plus group. No verb or
[`biology()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/biology.md)
argument writes the multipliers yet, so this step is a direct edit of
the `parameters` table: the rows are copies of the `growth_k` row with
the multiplier as `init`, fixed (the default has no multipliers,
i.e. von Bertalanffy). The plus-group approximation is a setting:

``` r

k_mult <- cfg_r$parameters[cfg_r$parameters$parameter == "growth_k", ][rep(1, 9), ]
k_mult$parameter <- "growth_k_multiplier"
k_mult$index <- 2:10                                    # age classes with a multiplier
k_mult$init <- c(0.5, 0.75, 1, 1, 1, 1.8, 1.8, 1.2, 1.2)  # SS3's K multipliers
k_mult$prior <- "none"; k_mult$prior_par1 <- k_mult$prior_par2 <- NA_real_
k_mult$origin <- "user"
cfg_r$parameters <- rbind(cfg_r$parameters, k_mult)
rownames(cfg_r$parameters) <- NULL
cfg_r <- setting(cfg_r, "growth_plus_group", "ss3_approximation")
subset(cfg_r$parameters, parameter == "growth_k_multiplier")[1:3,
       c("parameter", "index", "init", "estimate")]
#>               parameter index init estimate
#> 762 growth_k_multiplier     2 0.50    FALSE
#> 763 growth_k_multiplier     3 0.75    FALSE
#> 764 growth_k_multiplier     4 1.00    FALSE
```

### Recruitment bias adjustment

SS3 ramps its bias adjustment of the recruitment deviations up over the
years with informative data and back down at the end.
[`get_bias_adj_vector()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bias_adj_vector.md)
makes the ramp from its four break points (in model steps) and its
maximum; the default, all ones, is the full adjustment (0 is none). The
vector goes into the `recruitment_bias_adjustment` rows:

``` r

ramp <- get_bias_adj_vector(1:256, do_rec_bias_ramp = TRUE,
                            bias_years = c(-29.7273, 156.6903, 246.8297, 253.2922),
                            max_bias_adj = 0.7107)
cfg_r <- parameter_values(cfg_r, "recruitment_bias_adjustment", init = ramp)
```

### Setup, fit and comparison with C2

``` r

setup_r <- opal_setup(cfg_r)
```

The refined model fits from the default starting values in one call,
`opal_fit(opal_obj(setup_r), newton_steps = 5L)`, which passes
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
(about 3 minutes, so stored;
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md)
attaches the result and runs the checks):

``` r

fit_r <- opal_attach_fit(opal_obj(setup_r), cache$refined$opt)
opal_check(fit_r)
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 310 
#> Objective: 14125.02 
#> Largest gradient: 1.5e-11 
#> Fit check: passed  | MCMC check: not run
```

C2 is rebuilt here from its stored parameters and the 0.2.0 data,
`io_yft_data`, as a configuration of the same calendar
([`opal_from_legacy()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_legacy.md)),
with no fit: its `B0` is the one in the table below. One call overlays
the three models, and the fits to the data come first. Each model is a
coloured line named in the legend; the `colours` vector gives it one
colour in every plot, even when a plot shows only some of the models.
The CPUE of the three models, on the observations of the first (grey):

``` r

cfg_c2 <- opal_from_legacy(io_yft_data, list(first_year = 1952, dt = 0.25),
                           cache$c2$parameters, io_yft_map)
c2 <- opal_obj(opal_setup(cfg_c2))
models <- list(fit1, fit_r, c2)
labels <- c("First model", "Refined model", "C2 (opal 0.2.0)")
colours <- c("First model" = "#27A7BE", "Refined model" = "#013282", "C2 (opal 0.2.0)" = "#D92208")
plot_cpue(models, labels = labels, colours = colours)
```

![](io-yft-new-interface_files/figure-html/r-cpue-1.png)

The compositions of the same fishery in the refined model. Its
selectivity is a double normal, and its multinomial likelihood takes the
counts as they are, so the points are not those of the first model’s
figure:

``` r

plot_composition(fit_r, fishery = "fishing_other_4")
```

![](io-yft-new-interface_files/figure-html/r-composition-1.png)

Its estimates by name, with a catchability for each quarter and the
selectivity in the slots of
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md)
(`descending_width` was fixed, so it has no row):

``` r

est_r <- opal_estimates(fit_r)
subset(est_r, label == "B0" | grepl("^(llcpue_s[1-4]|fishing_other_4):", label),
       c("label", "unit", "estimate", "se", "at_bound", "origin"))
#>                                label unit     estimate           se at_bound origin
#> 1                                 B0 <NA> 4.096941e+06 2.967459e+05    FALSE   data
#> 2             llcpue_s1:catchability <NA> 4.160000e+04 4.422880e+02    FALSE   user
#> 3             llcpue_s2:catchability <NA> 4.326797e+04 5.177438e+02    FALSE   user
#> 4             llcpue_s3:catchability <NA> 4.442445e+04 5.245916e+02    FALSE   user
#> 5             llcpue_s4:catchability <NA> 4.288686e+04 5.115474e+02    FALSE   user
#> 270             fishing_other_4:peak   cm 7.018920e+01 9.033466e+00    FALSE   user
#> 285 fishing_other_4:plateau_fraction <NA> 4.939244e-01 9.138248e-02    FALSE   user
#> 297  fishing_other_4:ascending_width   cm 1.091591e+01 5.422427e+00    FALSE   user
```

`B0` has no unit in this model: it is spawning output, and SS3’s
spawning potential is not a mass. The spawning biomass of the three
models:

``` r

plot_biomass_spawning(models, labels = labels, colours = colours)
```

![](io-yft-new-interface_files/figure-html/r-plot-1.png)

The refined model and C2 overlap almost everywhere, so the first model,
the refined model and C2 show as two lines. The recruitment of the three
models:

``` r

plot_recruitment(models, labels = labels, colours = colours)
```

![](io-yft-new-interface_files/figure-html/r-recruitment-1.png)

The refined model has the 310 free parameters of C2. After the fits to
the data, its likelihood terms, `B0` and depletion are comparable with
C2’s (the objectives are not, because the priors differ):

``` r

cache$refined$comparison
#>                      B0 terminal_depletion   lp_cpue    lp_lf   lp_rec
#> C2 (opal 0.2.0) 4095647          0.3071791 -240.2550 14054.76 136.2832
#> refined model   4096941          0.3011388 -240.4205 14041.29 136.0804
```

The two are close but not the same model, deliberately:

- The default priors are centred on the data-derived starting values;
  opal 0.2.0 centres the selectivity priors on 0 and catchability on 1.
- The mirrored troll fisheries’ selectivity prior counts once, not three
  times; the index selectivity prior counts once, not four times
  (0.2.0’s four quarterly index fisheries each carried it).
- Four fisheries have a logistic selectivity, where C2 made double
  normal curves asymptotic by fixing parameters.
- The compositions are rebinned, not relabelled: the 198 cm edge of
  SS3’s last bins is off the 5 cm grid (the developer article measures
  that change alone: `B0` moves by 24 t).
- The initial state is 0.2.0’s with fixed deviations and an initial
  fishing mortality of 1e-8 on each fishery; the refined model has the
  defaults. The constant added to compositions before the likelihood is
  1e-8, against 1e-10.
- The index is not scaled per quarter, which changes only the scale of
  the catchabilities and where their prior sits.

The point of the comparison is that the interface expresses a C2-like
model in the calls above, and that the result is in C2’s neighbourhood.

## What stage 1a runs

[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
writes the whole configuration, but the engine that runs it is still
opal 0.2.0’s, and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
says so when a configuration asks for more. A configuration is never
changed to fit the engine: the rows stay and run when the stage that
adds them is built. In stage 1a:

| Not run in stage 1a | Stage that adds it |
|----|----|
| Catch methods other than `"harvest_rate"` (`"pope"`, `"continuous"`) | 6 (Pope), 10 (continuous F) |
| Catch and observation timing other than the start of the step (event fractions other than 0 within a step; several catch pulses) | 6 |
| Selectivity that varies in time ([`by_blocks()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md), [`by_seasons()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md) on selectivity) and the `"fixed"` selectivity form | 5 |
| Catchability with `form = "analytic"`, with month-level versions, or with `index_creep` across versions; natural mortality, growth or stock-recruit versions that change over time (step-level catchability versions, [`by_seasons()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md) or [`by_blocks()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md), do run: the refined model uses [`by_seasons()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)) | 8 |
| Deviations in the configuration tables (other than recruitment’s), for example on catchability | 5 |
| Catch-weighted composition forms together with other timing | 6 |
| Piecewise-constant fishing mortality (`fraction_end`) | 10 |
| Outputs other than the default rows | 1b |
| Spawning fractions other than 1, several pools, other recruitment layouts | 7 |
| Initial states other than equilibrium | 9 |
| Sex and area partitions, movement | 11a (sex), 11b (areas) |
| Random effects on part of a parameter’s elements, or `effect = "random"` on versions | not scheduled |
| Random effects freed before the last estimation phase | 1b |

Random effects on a whole deviation vector run: `random = TRUE` on every
`recruitment_deviation` row
([`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
accepts it and the object’s random effects are `rdev_y`).
`opal_obj(setup, random = )` is an error, because the random effects
come from the configuration. With this model’s 256 deviations the model
can need more than 14 GB of memory. Run
`TMB::config(tmbad.sparse_hessian_compress = 1, DLL = "RTMB")` after
[`library(opal)`](https://n-ducharmebarth-noaa.github.io/opal/); it then
needs about 1.5 GB.

Observations are evaluated at the start of the step (`f = 0`) here,
which for this quarterly model is the start of the quarter; stage 6
moves them to the quarter’s midpoint. The current setup message for a
request the engine cannot run is shown for Pope’s catch method:

``` r

cfg_pope <- opal_config(io_yft_obs, dt = 0.25, catch_method = "pope", biology = bio)
#> catch_method "pope" is not available on this engine until stage 6 (Pope's approximation with data-driven pulses); the configuration is kept and will run then (opal_setup() stops until then).
#> Defaults derived from the data: length bins from 10 cm (the smallest lower edge), width 5 cm (the bins of every length sample's most common width fall on it), 39 bins (to 205 cm, the largest upper edge). 1114 of 1241 length samples have edges off this grid; opal_setup() rebins them (composition_require_aligned = FALSE).
#> Compositions: Dirichlet-multinomial for 'fishing_gi_1', 'fishing_gi_4', 'fishing_hd_1', 'fishing_ll_1', 'fishing_ll_2', 'fishing_ll_3', 'fishing_ll_4', 'fishing_other_1', 'fishing_other_4', 'fishing_bb_1' and 6 more, with the dispersion (theta) estimated per fleet from 1, so each fleet's samples are weighted by the data (effective n = n (1 + theta) / (n + theta)). After a fit, opal_data_weights() shows each data set's weight; weights(distribution = "multinomial") restores the multinomial.
#> Defaults from the biological inputs: n_age 31 (age classes to 7.75 years, where 1% of an unfished cohort survives M = 0.6); fecundity as weight at length (calculated by opal_setup(); spawning output is mature biomass); sex ratio 1 at every age (all spawning output counted).
#> Defaults derived from the data: catchability llcpue 42280 (the geometric mean of the index; bounds 0.001 to 10 times it); selectivity of 'fishing_gi_1', 'fishing_gi_4', 'fishing_hd_1', 'fishing_ll_1', 'fishing_ll_2' and 11 more from their compositions (50% at the lengths where the pooled composition is half its mode, full at the mode); selectivity of 'fishing_trol_2', without compositions of its own, from the compositions of all fleets; B0 15010000 (the spawning output of an unfished population of 20 times the largest annual catch, 852200 t in 2014, a multiple calibrated on the bundled models; catch in numbers weighed at the unfished mean weight).
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): B0 lognormal SD 1 (of the log), catchability lognormal SD 1.5 (of the log), selectivity normal SD 2 grid SDs (locations), lognormal SD 2 of the log (widths, shapes; 1 for the double normal's widths), logitnormal SD 2 on the logit (probabilities), growth_L1 lognormal SD 0.1 (of the log), growth_L2 lognormal SD 0.2 (of the log), growth_k lognormal SD 0.3 (of the log), growth_cv_1 lognormal SD 0.3 (of the log), growth_cv_2 lognormal SD 0.3 (of the log), length_comp_theta lognormal SD 2 (of the log). Change them with priors().
tryCatch(opal_setup(cfg_pope), error = function(e) cat(conditionMessage(e), "\n"))
#> 1114 length samples of 'fishing_bb_1', 'fishing_gi_1', 'fishing_gi_4', 'fishing_hd_1', 'fishing_ll_1' and 10 more have bin edges off the model grid (width 5 cm from 10) and are rebinned by fractional overlap, uniform within a model bin (first: length bins of 'fishing_bb_1' in year 1983, season 1); largest share of a model bin split off: 0.4. 2 distinct bin mappings in all. Set composition_require_aligned = TRUE to make this an error.
#> Some observed bins of the length compositions of 'fishing_bb_1', 'fishing_gi_1', 'fishing_gi_4', 'fishing_hd_1', 'fishing_ll_1', 'fishing_ll_2', 'fishing_ll_3', 'fishing_ll_4', 'fishing_other_1', 'fishing_other_4' and 5 more are narrower than the model's bins there (the length grid; for weight, its bins converted to weight). The fish predicted in one model bin are shared among the observed bins by width, so the data cannot resolve the fit within a model bin.
#> catch_method "pope" is not available on this engine until stage 6 (Pope's approximation with data-driven pulses); the configuration is kept and will run then.
```

## Where next

The [cross-model
article](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/io-yft-ss3-comparison.md)
compares opal with the SS3 model and the simulated truth; the [developer
article](https://github.com/N-DucharmeBarth-NOAA/opal/blob/dev/dev/vignettes/io-yft-matches-0.2.0.qmd)
reproduces opal 0.2.0’s fit C2 term by term with this interface.

# Readable and internal names of parameters

A parameter has two names. The **readable** name is that of the
configuration and of
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md),
with values in a unit such as tonnes or years: `"B0"`,
`"recruitment_deviation[2003]"`, `"longline:l50"`. The **internal** name
is that of the vector that the engine estimates, with values on the
scale of the estimation: `"log_B0"`, `"rdev_est"`, `"par_sel"`.
`opal_parameter_names()` gives the table that maps one to the other, for
all parameters or for those of one model.

## Usage

``` r
opal_parameter_names(x = NULL)
```

## Arguments

- x:

  Nothing, for the table of all parameters; or a model: an
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md),
  fitted or not, the value of
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md),
  or an
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md),
  which is set up for the new engine.

## Value

A data frame. Without `x` one row for each parameter that opal can run,
and for each slot of a selectivity form, with

- `parameter` and `slot`: the readable names. The label of a slot in a
  model begins with the version, as in `"longline:l50"`;

- `meaning`, and `unit` of the readable value with the default units of
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  (no unit for ratios, exponents and values on the log scale);

- `scale`: that of the internal value (see below);

- `internal` and `internal_0.2.0`: the names of the vector on the new
  engine and on that of opal 0.2.0.

With `x` one row for each element of the vectors of that model, with

- `label`: the readable name, as in
  [`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md).
  An element that cannot be named, in a model made from a data list, has
  its internal name, with `place` as its number
  ([`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
  numbers the estimates);

- `quantity`, `parameter`, `version`, `target`, `group`, `index`,
  `slot`, `year`, `step_in_year`, `age` and `unit`, as there;

- `status`: `"estimated"`, `"random"` (a random effect), `"fixed"`, or
  `"held"` by a point of a profile;

- `shared`: the labels of the other elements with the same estimate;

- `internal` and `place`: the vector, and the place of the element in
  it, which is `element` of
  [`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md);

- `engine_name`: the name of the estimate in `opt$par` and in
  [`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md).
  Its number counts the estimates, not the elements.

Values that the engine holds as data, such as natural mortality, are
only in the first table.

## Details

[`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md),
[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md)
and
[`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md)
take readable names, and internal ones with `names = "internal"`. Models
of the engine of opal 0.2.0 have internal names only in these functions.

## All parameters

|  |  |  |  |  |  |
|----|----|----|----|----|----|
| Readable name | Meaning | Unit | Scale | Internal, new engine | Internal, 0.2.0 |
| `B0` | Unfished spawning output | t | log | `log_B0` | `log_B0` |
| `steepness` | Recruitment at 20% of the unfished spawning output, relative to unfished recruitment |  | log | `log_h` | `log_h` |
| `sigma_r` | Standard deviation of log recruitment |  | log | `log_sigma_r` | `log_sigma_r` |
| `recruitment_deviation` | Deviation of recruitment from the stock-recruitment curve (log scale) |  | none | `rdev_est` | `rdev_y` |
| `recruitment_bias_adjustment` | Bias adjustment of a recruitment deviation, from 0 (none) to 1 (full) |  | none |  | `bias_adj_y` |
| `initial_f` | Fishing mortality of a fleet before the first year | 1/yr | log, per step | `log_init_F_f` | `log_init_F_f` |
| `initial_deviation` | Deviation of the numbers at age in the first year (log scale) |  | none | `init_rdev_a` | `init_rdev_a` |
| `initial_bias_adjustment` | Bias adjustment of an initial deviation, from 0 (none) to 1 (full) |  | none |  | `init_bias_adj_a` |
| `catchability` | Catchability of an index |  | log | `log_cpue_q` | `log_cpue_q` |
| `index_creep` | Creep: increase of catchability with each value of an index, as a share of the first |  | none | `cpue_creep` | `cpue_creep` |
| `index_extra_sd` | Additional observation error of an index (SD of the log) |  | log | `log_cpue_tau` | `log_cpue_tau` |
| `index_hyperstability` | Exponent on the biomass or numbers that an index follows (1: proportional) |  | log | `log_cpue_omega` | `log_cpue_omega` |
| `length_comp_theta` | Theta of the length compositions of a fleet: the larger, the less overdispersion |  | log | `log_lf_tau` | `log_lf_tau` |
| `weight_comp_theta` | Theta of the weight compositions of a fleet: the larger, the less overdispersion |  | log | `log_wf_tau` | `log_wf_tau` |
| `selectivity` | Selectivity of a fleet: one value for each slot of its form |  | by slot | `par_sel` | `par_sel` |
| slot `l50` | Logistic: length at which half are selected | cm | (value - m) / s | `par_sel` | `par_sel` |
| slot `l95_minus_l50` | Logistic: from 50% to 95% selected | cm | log(value / s) | `par_sel` | `par_sel` |
| slot `peak` | Double normal: length or age at the peak, where the plateau begins | cm or yr | (value - m) / s | `par_sel` | `par_sel` |
| slot `plateau_fraction` | Double normal: width of the plateau, as a share of the room above the peak |  | logit | `par_sel` | `par_sel` |
| slot `ascending_width` | Double normal: half-width of the ascending normal curve, at half its height | cm or yr | log(value^2 / (s^2 \* log(2))) | `par_sel` | `par_sel` |
| slot `descending_width` | Double normal: half-width of the descending normal curve, at half its height | cm or yr | log(value^2 / (s^2 \* log(2))) | `par_sel` | `par_sel` |
| slot `start` | Double normal: selectivity at the first length or age |  | logit | `par_sel` | `par_sel` |
| slot `end` | Double normal: selectivity at the last length or age |  | logit | `par_sel` | `par_sel` |
| slot `ascending_l50` | Double Richards: length at which half are selected, ascending side | cm | (value - m) / s | `par_sel` | `par_sel` |
| slot `ascending_l95_minus_l50` | Double Richards: from 50% to 95% of the ascending side, when its shape is 1 | cm | log(value / s) | `par_sel` | `par_sel` |
| slot `ascending_shape` | Double Richards: shape of the ascending side |  | log | `par_sel` | `par_sel` |
| slot `descending_offset` | Double Richards: from the 50% point of the ascending side to that of the descending one | cm or yr | log(value / s) | `par_sel` | `par_sel` |
| slot `descending_l05_minus_l50` | Double Richards: from 50% to 5% of the descending side, when its shape is 1 | cm | log(value / s) | `par_sel` | `par_sel` |
| slot `descending_shape` | Double Richards: shape of the descending side |  | log | `par_sel` | `par_sel` |
| slot `a50` | Logistic: age at which half are selected | yr | (value - m) / s | `par_sel` | `par_sel` |
| slot `a95_minus_a50` | Logistic: from 50% to 95% selected | yr | log(value / s) | `par_sel` | `par_sel` |
| slot `ascending_a50` | Double Richards: age at which half are selected, ascending side | yr | (value - m) / s | `par_sel` | `par_sel` |
| slot `ascending_a95_minus_a50` | Double Richards: from 50% to 95% of the ascending side, when its shape is 1 | yr | log(value / s) | `par_sel` | `par_sel` |
| slot `descending_a05_minus_a50` | Double Richards: from 50% to 5% of the descending side, when its shape is 1 | yr | log(value / s) | `par_sel` | `par_sel` |
| `selectivity_at_age` | Fixed selectivity of a fleet at an age |  | none |  | `sel_fa_external` |
| `growth_L1` | Mean length at the first reference age | cm | log | `log_L1` | `log_L1` |
| `growth_L2` | Mean length at the second reference age | cm | log | `log_L2` | `log_L2` |
| `growth_L0` | Mean length at age 0, for growth with cessation | cm | log | `log_L0` | `log_L0` |
| `growth_k` | Growth coefficient K | 1/yr | log, per step | `log_k` | `log_k` |
| `growth_k_multiplier` | Factor on K at an age |  | log | `log_k_mult` | `log_k_mult` |
| `growth_rmax` | Largest growth rate, for growth with cessation | cm/yr | log, per step | `log_rmax` | `log_rmax` |
| `growth_k_cessation` | Steepness of the cessation of growth | 1/yr | log, per step | `log_k_gc` | `log_k_gc` |
| `growth_t50` | Age at the middle of the cessation of growth | yr | in steps | `t50_gc` | `t50_gc` |
| `growth_age_offset` | Offset of age in the growth curve | yr | in steps | `growth_age_offset` | `growth_age_offset` |
| `growth_ref_age_1` | First reference age of growth | yr | in steps | `A1` | `A1` |
| `growth_ref_age_2` | Second reference age of growth | yr | in steps | `A2` | `A2` |
| `growth_richards_b` | Shape of Richards growth |  | none | `richards_b` | `richards_b` |
| `growth_cv_1` | CV of length at the first reference age |  | log | `log_CV1` | `log_CV1` |
| `growth_cv_2` | CV of length at the second reference age |  | log | `log_CV2` | `log_CV2` |
| `growth_sd_1` | Standard deviation of length at the first reference age | cm | log | `log_SD1` | `log_SD1` |
| `growth_sd_2` | Standard deviation of length at the second reference age | cm | log | `log_SD2` | `log_SD2` |
| `natural_mortality` | Natural mortality at an age or length | 1/yr | per step | `M` | `M` |
| `maturity` | Share of mature fish at an age or length |  | none | `maturity` | `maturity` |
| `fecundity` | Spawning output of a mature fish at an age or length |  | none | `fecundity` | `fecundity` |
| `weight` | Weight at an age or length | kg | none | `weight` | `weight` |
| `spawning_potential` | Spawning output of a fish at an age or length |  | none | `spawning_potential` | `spawning_potential` |
| `sex_ratio` | Share of the spawning output that counts, such as 0.5 for females only |  | none | `sex_ratio` | `sex_ratio` |
| `length_weight_a` | Factor a of weight = a \* length^b |  | none | `lw_a` | `lw_a` |
| `length_weight_b` | Exponent b of weight = a \* length^b |  | none | `lw_b` | `lw_b` |

The internal names are those of the new engine
(`opal_setup(engine = "event_walk")`) and of the engine of opal 0.2.0.
Scale is what the engine does with a value: "log" takes its logarithm,
"per step" turns a rate per year into one per model step, and "in steps"
counts an age in model steps. Some rows are not estimated by any engine,
such as natural mortality and the reference ages: their internal names
are those of its data, and the three functions do not take them. In the
scales of selectivity, m and s are the mean and the standard deviation
of the middles of the length bins, or of the ages. An empty internal
name means that this engine has no vector of that name.

## See also

[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
for the values,
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
and
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md)
for the configuration.

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
[`opal_attach_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_mcmc.md),
[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md),
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
[`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md),
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md),
[`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md),
[`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md),
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md),
[`opal_example_inputs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_example_inputs.md),
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md),
[`opal_from_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_fit.md),
[`opal_io`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md),
[`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md),
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md),
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md),
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md),
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md),
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md),
[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md),
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)

## Examples

``` r
names <- opal_parameter_names()
names[1:4, c("parameter", "unit", "scale", "internal", "internal_0.2.0")]
#>               parameter unit scale    internal internal_0.2.0
#> 1                    B0    t   log      log_B0         log_B0
#> 2             steepness <NA>   log       log_h          log_h
#> 3               sigma_r <NA>   log log_sigma_r    log_sigma_r
#> 4 recruitment_deviation <NA>  none    rdev_est         rdev_y
# \donttest{
# The elements of a model, here of its configuration, and the readable name of one.
inputs <- opaka_quickstart_inputs()
cfg <- opal_from_legacy(inputs$data, list(first_year = 1, dt = 1), inputs$parameters,
                        inputs$map)
names <- opal_parameter_names(cfg)
names$label[names$internal == "rdev_est" & names$place == 3]
#> [1] "recruitment_deviation[3]"
# }
```

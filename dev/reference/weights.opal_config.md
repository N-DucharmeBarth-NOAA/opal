# Set likelihood weights and composition options

[`weights()`](https://rdrr.io/r/stats/weights.html) writes columns of
`cfg$likelihood` (CONFIG-SPEC section 5.10) for a data component, its
targets and a partition group: whether the data are used, their weight
(`lambda`), the distribution, and for compositions the sample-size
adjustments, the robustifying constant, tail pooling and the composition
form. It is the `opal_config` method of
[`stats::weights()`](https://rdrr.io/r/stats/weights.html), so loading
opal masks nothing.

## Usage

``` r
# S3 method for class 'opal_config'
weights(
  object,
  component,
  target = NULL,
  group = "all",
  lambda = NULL,
  var_adjust = NULL,
  n_cap = NULL,
  distribution = NULL,
  use = NULL,
  add_to_comp = NULL,
  min_size = NULL,
  max_size = NULL,
  tails = NULL,
  form = NULL,
  length_time = NULL,
  ...
)
```

## Arguments

- object:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- component:

  `"index"`, `"length_composition"`, `"weight_composition"`,
  `"recruitment"`, `"initial_recruitment"`, `"prior"` or `"penalty"`
  (`"catch"` is reserved).

- target:

  Index series (index) or fleets (compositions); `NULL` for every row of
  the component and group. Must be `NULL` for the scalar components.

- group:

  Partition group whose data the rows cover.

- lambda:

  Likelihood weight, `>= 0`: one value for every target, one per target
  (in `target` order), or a vector named by target (see below).

- var_adjust:

  Compositions: effective sample size divisor, `> 0`; one value per
  target as for `lambda`.

- n_cap:

  Compositions: cap on the sample size before `var_adjust` (`NA` for
  none); one value per target as for `lambda`. On this engine unequal
  caps within a component set up only when the other fleets are
  `use = FALSE`
  ([`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  reports the rest).

- distribution:

  Index `"lognormal"`; compositions `"multinomial"`, `"dirichlet"` or
  `"dirichlet_multinomial"`, the saturating Dirichlet-multinomial (SS3
  `CompError 2`: concentration theta x the predicted proportions,
  effective sample size n (1 + theta) / (n + theta), at most 1 + theta).
  The linear form (SS3 `CompError 1`) is reserved as
  `"dirichlet_multinomial_linear"` and is not available yet. Its counts
  are rounded to whole numbers, which can narrow small samples;
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  names the fitted fleets where this is noticeable
  (`opal_setup_dm_integerization`). See "Choosing a composition
  likelihood".

- use:

  `FALSE` leaves the target's data out of the likelihood.

- add_to_comp:

  Compositions: constant added to proportions, `>= 0`. On this engine
  the predicted side adds it to the predicted catch in the model's
  number unit (`count_units`) before normalising, not to proportions, so
  its effect depends on that unit; the correction is planned for stage
  1b (#352). On the new engine
  (`opal_setup(cfg, engine = "event_walk")`), under the default preset,
  it is added to proportions: observed and predicted for the multinomial
  and the Dirichlet, only predicted for the Dirichlet-multinomial, which
  reads a trace of fish in an empty bin as evidence. Stock Synthesis
  adds it to the data of that one as well.

- min_size, max_size:

  Compositions: lower edges of the first and last model bins kept (`NA`:
  the grid's ends).

- tails:

  Compositions: what the prediction does with fish outside `min_size` to
  `max_size`; `"accumulate"` (default) or `"truncate"`. See "Fish
  outside the size range".

- form:

  Compositions: `"auto"`, `"snapshot"` or `"catch_weighted"`.

- length_time:

  Compositions: `"observation"` or `"pulse"`.

- ...:

  Not used; must be empty.

## Value

The configuration.

## Details

**Rows written** (origin `"user"`):

- `likelihood`: the columns given, in the rows of (`component`, each
  target, `group`); a target with no row for the group gets one (with
  the component's defaults) after the component's last row.

- `parameters`: a composition `distribution` that needs a dispersion
  parameter (`"dirichlet"`, `"dirichlet_multinomial"`) adds the fleet's
  `composition_dispersion` row (`length_comp_theta` or
  `weight_comp_theta`, `target` the fleet, the row's `group`, `init` 1)
  when it has none, after the last `composition_dispersion` row (or at
  the end of the table); `"multinomial"` removes it, and without
  `target` also the rows of fleets that have no likelihood row for the
  component.

The row added depends on the preset. Under the default preset it is
estimated with the default prior (lognormal, median 1, SD 2 of the log:
opal 0.2.0's normal(0, 2) on log theta), for the Dirichlet and the
Dirichlet-multinomial alike: the row
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
writes for its default Dirichlet-multinomial (the saturating form,
`"dirichlet_multinomial"`), so `weights(distribution = "multinomial")`
and back restores the default model. Under the legacy preset it is fixed
at 1 with no prior, as opal 0.2.0's `log_lf_tau` and `log_wf_tau` (0 on
the log scale, fixed by
[`get_map()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_map.md)).
An existing row (a change between the two Dirichlet distributions, or
the same distribution again) is kept as it is. Change it with
`parameter_values(cfg, "length_comp_theta", target = , estimate = )` and
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md).

**One value per target.** `lambda`, `var_adjust` and `n_cap` take a
single value (every target), a vector the length of `target` (in its
order), or a vector named by target. With `target = NULL` a vector of
several values must be named (the table's row order carries no meaning).
A named vector sets those targets only and leaves the others as they
are; its names must be in `target`, or, with `target = NULL`, may be any
fleet (index series), which then gets a row when it has none. The result
is the configuration the same calls for each target in a loop give. With
`target = NULL` and a named vector, every argument of the call (`use`,
`distribution`, ...) applies to the named targets only; the others keep
their rows as they are. An unknown name, or a vector of another length,
stops with the known targets or both sizes; so do an empty vector and a
duplicated `target`. A target with no row gets one: a new composition
row takes `distribution`, `n_cap`, `add_to_comp` and `tails` (one value
per component on this engine) from the component's fitted rows, else
from any row, else the preset's defaults, and with the distribution its
dispersion row; values given in the call override them.

**Leaving a fleet out.** `use = FALSE` also leaves the fleet's
dispersion parameter (`length_comp_theta`, `weight_comp_theta`) out of
the fit: the table keeps the row as it is, and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
does not estimate it while every likelihood row of the fleet's component
is `use = FALSE` (message `setup_dispersion_unused`); `use = TRUE`
estimates it again, with no further edit.

Unequal `n_cap` values within a component, like the other composition
options below, set up on this engine only when the other fleets are
`use = FALSE`; the table holds them as written.

On this version of the engine `distribution`, `n_cap`, `add_to_comp` and
`tails` take one value per composition component (equal across fleets);
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) rejects unequal values.

**Fish outside the size range.** For samples on the model's bins, the
data's counts outside `min_size` to `max_size` are added to the end
bins, whatever `tails` is. The range does not apply to samples on bins
of their own.

- `"accumulate"` does the same in the prediction: the end bins are minus
  and plus groups. Right for most models.

- `"truncate"` leaves the fish outside out of the prediction. Use it
  only when the data hold no fish outside the range, for example when
  fish below a minimum landing size were not sampled reliably and were
  left out. With fish outside, the end bins compare different things: in
  a simulation from the Opakapaka model (100 data sets, `sigma_R` fixed
  at its true value) with 5, 15 and 30% of the fish outside, B0 was 86%,
  11% and 606% too high, against 1 to 2% with `"accumulate"`.

[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
warns (`opal_setup_truncate_tails`) when a fitted fleet has fish outside
the range under `"truncate"`, with the share of its fish. For an
[`opal_from_legacy()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_legacy.md)
import the share is of the counts in its tables, whose samples may have
been capped before the import. A prepared data list given straight to
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
is not checked.

On the new engine (`opal_setup(cfg, engine = "event_walk")`), under the
default preset, `"truncate"` leaves the fish outside the range out of
the data as well, so both sides compare the same bins and there is no
warning. The legacy preset keeps the rule above on both engines.

**Choosing a composition likelihood.** An empty bin means something else
to each distribution.

- The multinomial reads the fish that there are; with the default
  `add_to_comp` an empty bin adds next to nothing.

- The Dirichlet-multinomial reads a trace of fish in an empty bin as
  evidence. Keep the small default of `add_to_comp`: a large one biases
  the fit.

- The Dirichlet cannot have a proportion of 0. An empty bin gets
  `add_to_comp`, which then counts as a measured proportion: the smaller
  the constant, the smaller the sample size that such a sample seems to
  support. For example, with expected shares of 0.10, 0.33, 0.41, 0.155
  and 0.005 in five bins and 0.10, 0.35, 0.40, 0.15 and 0 observed, the
  sample supports a sample size of 315 with a constant of 1e-3, 81 with
  1e-5 and 37 with 1e-8, and 1,454 with the last two bins pooled. These
  are the numbers of the new engine
  (`opal_setup(cfg, engine = "event_walk")`), which adds the constant
  once; that of opal 0.2.0 adds it twice. So pool the tails (`min_size`
  and `max_size` with `tails = "accumulate"`), use wider bins when bins
  in the middle are empty, or choose the constant knowing this. With an
  empty bin and `add_to_comp = 0` the likelihood is not finite, and
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  stops.

The Dirichlet is a density of proportions, the other two are
probabilities of numbers of fish, so objective values of a model with
the one and with the other cannot be compared.

## References

The cap `n_cap` follows that of MULTIFAN-CL:

Fournier, D.A., Hampton, J. and Sibert, J.R. 1998. MULTIFAN-CL: a
length-based, age-structured model for fisheries stock assessment, with
application to South Pacific albacore, *Thunnus alalunga*. Can. J. Fish.
Aquat. Sci. 55: 2105-2116.
[doi:10.1139/f98-100](https://doi.org/10.1139/f98-100)

## See also

Other configuration verbs:
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md),
[`initial_state()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/initial_state.md),
[`move()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/move.md),
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md),
[`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md),
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md),
[`process_error()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/process_error.md),
[`recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/recruitment.md),
[`setting()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/setting.md),
[`spawning()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/spawning.md),
[`timing()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/timing.md),
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md),
[`vary-patterns`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)

## Examples

``` r
# `year` is the calendar year; timing within it is `month` or `season`.
dat <- opal_data(
  catch = data.frame(fleet = "longline", year = 2001:2003,
                     value = c(120, 135, 110), units = "t"),
  compositions = data.frame(fleet = "longline", type = "length", year = 2002,
                            bin_lower = c(50, 60, 70), bin_upper = c(60, 70, 80),
                            count = c(5, 12, 4)))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: length bins from 50 cm (the smallest lower edge), width 10 cm (the bins of every length sample's most common width fall on it), 3 bins (to 80 cm, the largest upper edge).
#> Compositions: Dirichlet-multinomial for 'longline', with the dispersion (theta) estimated per fleet from 1, so each fleet's samples are weighted by the data (effective n = n (1 + theta) / (n + theta)). After a fit, opal_data_weights() shows each data set's weight; weights(distribution = "multinomial") restores the multinomial.
#> Defaults derived from the data: selectivity of 'longline' from its compositions (50% at the lengths where the pooled composition is half its mode, full at the mode).
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): selectivity normal SD 2 grid SDs (locations), lognormal SD 2 of the log (widths, shapes; 1 for the double normal's widths), logitnormal SD 2 on the logit (probabilities), length_comp_theta lognormal SD 2 (of the log). Change them with priors().
cfg <- weights(cfg, "length_composition", "longline", var_adjust = 2,
               distribution = "dirichlet_multinomial")
cfg$likelihood[1, c("target", "distribution", "var_adjust")]
#>     target          distribution var_adjust
#> 1 longline dirichlet_multinomial          2
cfg$parameters[cfg$parameters$quantity == "composition_dispersion", 1:7]
#>                  quantity         parameter version   target group index init
#> 13 composition_dispersion length_comp_theta    <NA> longline   all     1    1
# One value per fleet: by name, or in `target` order.
dat2 <- opal_data(
  catch = data.frame(fleet = rep(c("longline", "seine"), each = 3),
                     year = rep(2001:2003, 2), value = c(120, 135, 110, 50, 60, 55),
                     units = "t"),
  compositions = data.frame(fleet = rep(c("longline", "seine"), each = 3),
                            type = "length", year = 2002,
                            bin_lower = rep(c(50, 60, 70), 2),
                            bin_upper = rep(c(60, 70, 80), 2),
                            count = c(5, 12, 4, 6, 9, 3)))
cfg2 <- opal_config(dat2, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: length bins from 50 cm (the smallest lower edge), width 10 cm (the bins of every length sample's most common width fall on it), 3 bins (to 80 cm, the largest upper edge).
#> Compositions: Dirichlet-multinomial for 'longline' and 'seine', with the dispersion (theta) estimated per fleet from 1, so each fleet's samples are weighted by the data (effective n = n (1 + theta) / (n + theta)). After a fit, opal_data_weights() shows each data set's weight; weights(distribution = "multinomial") restores the multinomial.
#> Defaults derived from the data: selectivity of 'longline' and 'seine' from their compositions (50% at the lengths where the pooled composition is half its mode, full at the mode).
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): selectivity normal SD 2 grid SDs (locations), lognormal SD 2 of the log (widths, shapes; 1 for the double normal's widths), logitnormal SD 2 on the logit (probabilities), length_comp_theta lognormal SD 2 (of the log). Change them with priors().
cfg2 <- weights(cfg2, "length_composition", var_adjust = c(longline = 0.4, seine = 1.1))
cfg2$likelihood[cfg2$likelihood$component == "length_composition",
                c("target", "var_adjust")]
#>     target var_adjust
#> 1 longline        0.4
#> 2    seine        1.1
```

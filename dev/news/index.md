# Changelog

## opal 0.2.9002 (development version)

- Development version after the pre-release 0.2.9001. Even last numbers
  are development versions, odd ones are pre-releases.
- [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  checks natural mortality at every age. It stops when it is 0 at the
  oldest age, which the plus group cannot be calculated with, or below 0
  or not finite at any age. A negative value at a younger age ran before
  (#299).
- [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  stops when natural mortality is given by length and an age has almost
  no fish on the length bins. Such an age got a mortality near 0 instead
  of the one given, without a message. Extend the length bins, or give
  natural mortality by age. A model imported from opal 0.2.0 runs as
  before, with a warning that names the ages and the mortality they get
  (#299).
- [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  stops for a Dirichlet sample with an empty bin when `add_to_comp` is 0
  (`opal_setup_dirichlet_zero`): its likelihood is not finite. Set a
  small constant, or pool empty bins at the ends with `min_size` and
  `max_size` (#300).

## opal 0.2.9001 (pre-release)

This pre-release is for trying opal’s new interface, in which you
describe a model by tables in calendar years, fleet names and natural
units. Do not use it for management advice: several defaults of the new
interface will change with 0.3.0, so refit your models then. The release
on `main` stays 0.2.4; everything in it is also here.

- Install it with
  `remotes::install_github("N-DucharmeBarth-NOAA/opal@v0.2.9001")`, and
  go back with
  `remotes::install_github("N-DucharmeBarth-NOAA/opal@v0.2.4")`.
- Code that uses
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  with a data list still works, apart from the points in the next
  section. The population model is that of 0.2.4, so the same inputs
  give the same fit. Each version reads fits that the other saved.

### What to change or expect, coming from 0.2.4

#### Inputs that are now refused

Each error says what to change.

- A data list that does not define its length grid is refused, also when
  `len_lower`, `len_upper` and `len_mid` are variables in your
  workspace. Give `len_bin_start`, `len_bin_width` and `n_len` in the
  list (#357).
- If the list defines the grid, opal uses that grid. 0.2.4 used
  workspace variables of the same names, with a warning, so results can
  differ. One rare case is left: if only `len_mid` is missing and
  `n_len` is not a valid number or does not fit the edges, a variable
  `len_mid` in the workspace is used without a message (#357, \#409).
- A stored object with `-Inf` observed catch cannot be built, fitted,
  sampled, profiled or projected; 0.2.4 only warned. Correct the cells
  with `opal_update(x, data = )`. You can still read it, check it and
  plot it. A legacy `opal_fit` with such catch must be corrected and
  fitted again (#338).
- [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  and
  [`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
  refuse a `log_cpue_q` that has neither one value nor one value for
  each index. 0.2.4 could accept a longer one, and then estimated values
  that no index uses (#338).
- [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  refuses `makeadfun_args` that name one argument twice, for example `r`
  and `ri`. 0.2.4 failed later, when it built the model (#338).
- [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  refuses a `model` that is not the name of a bundled model. To label
  your own model use `metadata = list(label = )` (#321).
- Bounds whose names are in another order than the estimated parameters
  are refused for `upper` too. 0.2.4 checked the names of `lower` only
  (#338).
- [`prep_lf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_lf_data.md),
  [`prep_wf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_wf_data.md)
  and
  [`get_bias_adj_vector()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bias_adj_vector.md)
  refuse unknown values of `lf_switch`, `wf_switch` and
  `do_rec_bias_ramp`.
  [`get_selectivity()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_selectivity.md)
  and the converters to and from SS3 need one selectivity form for each
  fishery (#245).

#### The bundled bigeye model is another model

- `opal_baseline_data`, `opal_baseline_parameters` and
  `opal_baseline_map` now hold the WCPO bigeye diagnostic model with 15
  fisheries that was presented to WCPFC SC22. The earlier one served to
  time opal and did not pass
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  (#321).
- `opal_obj(opal_baseline_data, model = "baseline")` therefore estimates
  294 parameters, not 270. Both have B0 and 268 recruitment deviations.
  The new model has four catchabilities, one for each quarter, instead
  of one, and 21 selectivity parameters that were fixed before.
- That call also uses the model’s own map and bounds when you give none.
  If you build the model from the lists yourself, set the bounds with
  `opal_update(x, bounds = opal_baseline_bounds)`.
- The parameters are the estimates (objective 4087.16), not starting
  values. `wcpo_bet_*` has not changed.

#### Outputs and plots

- [`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
  has a new column `attach_retried`, and `largest_diff_label` with
  `parameters = TRUE`. The table of
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  also has `attach_retried`, and the `at_bounds` table of a fit check
  has `label` (#337, \#348, \#350).
- [`convert_rtmb_selex_to_ss3()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/convert_rtmb_selex_to_ss3.md)
  gives the name of the form in `type`, not a number (#245).
- `plot_composition(fishery = )` takes numbers for a model made from a
  data list. The text `"1"`, accepted before, is an error (#348).
- All `plot_*()` functions use opal’s own colours and theme. CPUE panels
  have one title line. Recruitment is a solid line, with the unfished
  recruitment dotted (#342).
- [`print()`](https://rdrr.io/r/base/print.html) of a fit that failed
  its check says why, on a line “Failed on:” (#388).

#### Deprecated

- The number codes for options still work, with a warning, and will be
  removed in a later version (#245). Use names instead:
  - `sel_type` and `sel_type_f` of
    [`sel_length()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/sel_length.md)
    and of the two SS3 selectivity converters: `"logistic"`,
    `"double_normal"` or `"double_richards"`;
  - `lf_switch` and `wf_switch` of
    [`prep_lf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_lf_data.md)
    and
    [`prep_wf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_wf_data.md):
    `"multinomial"` (default), `"dirichlet"` or
    `"dirichlet_multinomial"`;
  - `do_rec_bias_ramp` of
    [`get_bias_adj_vector()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bias_adj_vector.md):
    `TRUE` or `FALSE`.

### New: the configuration interface

You give observations and biology, opal writes a complete model as
tables, and you change what you want. This example fits the simulated
Indian Ocean yellowfin data in a few minutes:

``` r

library(opal)
obs <- opal_data(io_yft_obs)        # or opal_data(catch = , indices = , ...)
plot(obs)

bio <- biology(natural_mortality = 0.6,
               growth = c(L1 = 22, L2 = 144, k = 0.5, A1 = 0.25, A2 = 7),
               growth_cv = 0.1,
               maturity = c(length_50 = 75, length_95 = 100),
               length_weight = c(a = 2.459e-05, b = 2.9667),
               steepness = 0.8)

cfg <- opal_config(obs, dt = 0.25, catch_method = "harvest_rate", biology = bio)
cfg <- vary(cfg, "catchability", "llcpue", by = by_seasons())
cfg <- form(cfg, "selectivity_length", "fishing_other_4", form = "double_normal")
cfg <- parameter_values(cfg, "selectivity", version = "fishing_other_4",
                        slot = "descending_width", estimate = FALSE)
summary(cfg)

setup <- opal_setup(cfg)            # checks the model
fit <- opal_fit(opal_obj(setup), newton_steps = 5)
head(opal_estimates(fit))
plot_cpue(fit)
```

The article `vignettes/io-yft-new-interface.qmd` explains each step
(#248, \#320).

#### Data

- [`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)
  takes tables of fleets, catch, indices and length or weight
  compositions, dated by year and, if needed, month or season. Each
  composition sample can have its own bins. Problems are reported by
  table, fleet and year (#238, \#239).
- Units have names, such as `"t"`, `"kg"`, `"1000s"` or `"cm"`;
  [`opal_units()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_units.md)
  lists them. Catch needs a unit (#255).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows which
  data there are and when, catch, indices, compositions and mean sizes
  (#256). `io_yft_obs` is an example of such data (#247).

#### Configuration

- [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  writes the tables of the model: calendar, settings, parameters,
  likelihood and structure. Model years can start in any month. Catch
  that covers several steps is split by month. A warning says when the
  catch covers only part of the first or last year (#239, \#240, \#241,
  \#298).
- [`biology()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/biology.md)
  collects growth, natural mortality, maturity, weight and steepness.
  Starting values for B0, catchability and selectivity come from the
  data. Messages name each default and its rule (#246).
- Defaults that differ from
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  with a data list: compositions are Dirichlet-multinomial, with a
  dispersion estimated for each fleet, and priors are centred on the
  starting values. `opal_config(preset = "legacy")` keeps the
  multinomial and writes no priors (#246).
- Selectivity parameters have names and natural units, such as `l50` in
  cm (#337).
- These functions change a configuration. Each does the same as editing
  the tables by hand (#244, \#336, \#347):
  - [`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
    and
    [`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md):
    values, bounds, phases and priors;
  - [`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md):
    the form of, for example, selectivity;
  - [`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
    with
    [`by_blocks()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
    [`by_seasons()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
    [`by_mirror()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
    [`by_devs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)
    or
    [`by_partitions()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
    and
    [`process_error()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/process_error.md):
    change over time and sharing;
  - [`weights()`](https://rdrr.io/r/stats/weights.html) and
    [`setting()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/setting.md):
    likelihood weights and settings;
  - [`recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/recruitment.md),
    [`spawning()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/spawning.md),
    [`initial_state()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/initial_state.md),
    [`timing()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/timing.md),
    [`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md)
    and
    [`move()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/move.md):
    structure. Few of these options can be fitted yet (see “Known
    problems”).
- opal says when one change leads to another. A default prior moves with
  a new starting value, and deviations that you fix at 0 get a bias
  adjustment of 0 (#379).
- [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  checks the configuration and reports the problems it finds together,
  by table, fleet and parameter. It keeps its messages, and
  [`print()`](https://rdrr.io/r/base/print.html) shows them. Give the
  result to
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  (#243, \#298).
- [`opal_from_legacy()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_legacy.md)
  turns a data list, parameters and map into a configuration that gives
  the same objective.
  [`init_from()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/init_from.md)
  copies the estimates of a fit into a configuration (#242).

#### Results by name

- Models made from a configuration are plotted in calendar years, with
  fleet names and units.
  [`plot_cpue()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_cpue.md)
  has a panel for each season, and
  [`plot_composition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_composition.md)
  takes fleet names. Residuals of
  [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md),
  bound warnings, [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
  use the names too (#337, \#342, \#348).
- [`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
  gives every estimate with its name, unit and standard error (#337,
  \#348). **It gives no standard errors (all are `NA`) when they would
  not be valid**, and says why: the Hessian is not positive definite, a
  parameter is held at a bound, or the fit stopped short of its optimum.
  Fix a parameter that is at its bound and refit to get the others.
  `max_distance` relaxes the last rule only (#388).

### Other new functions and checks

These also work for models made from a data list.

- [`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
  uses opal’s internal parameter names and scale there (#337).
- [`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md)
  gives the catchability of each index as the factor between vulnerable
  biomass or numbers and the index (#285).
- [`opal_data_weights()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data_weights.md)
  shows how much each data set weighs in a fit, with the effective
  sample sizes. It does not take fits with random effects (#246).
- [`plot_recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_recruitment.md)
  and
  [`plot_cpue()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_cpue.md)
  can compare several models, as
  [`plot_biomass_spawning()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_biomass_spawning.md)
  does: give a list, with `labels` and, if you like, `colours`. The
  models in one plot must all come from configurations or all from data
  lists (#342).
- When a fit without random effects cannot start, the error says which
  likelihood terms are not finite, where the catch first exceeds the
  vulnerable biomass, and where B0 starts.
  [`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md)
  reports the same (#347).

### Fixed

- [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  with random effects could stop at its very end although the optimiser
  had succeeded. It now tries again from the fitted random effects, and
  says so (#350).
- [`plot_hrate()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_hrate.md)
  and
  [`plot_initial_numbers()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_initial_numbers.md)
  stopped for data lists without `min_age` and `max_age`, such as the
  quick-start example (#342).

### Known problems

- **[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
  can start the chains in the wrong place, near a bound, when the object
  has bounds, which is the default** (#406). Runs that converged are not
  affected. Others can fail or need a longer warm-up, so check the
  convergence diagnostics of every run. This is not new. The way round
  is to remove the bounds and start from the fitted values; every
  estimated parameter then needs a proper prior:

``` r

b <- fit$bounds
b$lower[] <- -Inf
b$upper[] <- Inf
free <- opal_update(fit, bounds = b, parameters = fit$fit$parameters)
free <- opal_mcmc(free)
```

Keep `fit`: `free` holds the samples, not the fit.

- [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
  with random effects: if the inner search for the random effects fails
  while a residual is calculated, the residual can be wrong without a
  message. This is not new, and was seen in small test models only.
- Natural mortality given by length is 0, without a message, for age
  classes that are far shorter than the first length bin. This is not
  new. Start the length grid lower, or give mortality by age, which is
  not affected.
- Models with many random effects, such as 256 quarterly recruitment
  deviations, can need more than 14 GB of memory. Run
  `TMB::config(tmbad.sparse_hessian_compress = 1, DLL = "RTMB")` after
  [`library(opal)`](https://n-ducharmebarth-noaa.github.io/opal/); the
  yellowfin model then needs about 1.5 GB.
- [`project_dynamics()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/project_dynamics.md)
  and
  [`get_cor_pairs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_cor_pairs.md)
  do not yet withhold uncertainty that is not valid, for example with a
  parameter at a bound, as
  [`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
  does (#397).
- A configuration can describe more than opal can fit now.
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  then stops and names what is missing. “Until stage 6”, for example,
  refers to the plan in `dev/DESIGN.md`. Not available yet are:
  - catch methods other than `"harvest_rate"`, and catch, observations
    or spawning at another time than the default;
  - selectivity, growth or natural mortality that changes over time
    (catchability can have blocks and seasons), fixed selectivity
    curves, and deviations other than those of recruitment and initial
    numbers;
  - recruitment other than in every time step, for example one deviation
    for each year in a quarterly model;
  - length and age selectivity together for one fleet, catchability
    calculated analytically, and a choice of outputs;
  - sexes, areas and movement, several spawning pools, and an initial
    state other than equilibrium.
- [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  accepts some models that
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  cannot build yet: models without length bins, with weight compositions
  but no weight bins in the settings, or with biology at length and as
  many length bins as age classes. Both functions say so (#298).

### Internal

- The plan, the configuration format and the design of the new
  population model are in `dev/DESIGN.md`, `dev/CONFIG-SPEC.md` and
  `dev/ENGINE-SPEC.md` (#233, \#237, \#296).
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  already makes and checks the inputs of the new model, but fits do not
  use them (#298). One list in `R/opal-forms.R` defines all functional
  forms (#297).
- Tests compare opal with version 0.2.1 and with random edits of
  configurations. Pull requests report test times, and the benchmarks
  cover data, configuration and setup, with a new rule for memory (#243,
  \#307, \#319, \#329).
- Two developer articles: `dev/vignettes/io-yft-matches-0.2.0.qmd`
  reproduces a 0.2.0 fit with the new interface (#248), and
  `dev/vignettes/io-yft-random-effects.qmd` compares penalised,
  random-effect and MCMC fits (#340).
- The help pages and the README credit the methods and code that opal
  uses.

## opal 0.2.4

- 2026/12/24: Maintenance release (bug fixes) on top of 0.2.3. There is
  no change to the scientific model contract: it stays
  `opal_model_contract_v6`, and fits saved with 0.2.0 to 0.2.3 read
  unchanged. No fitted value changes, and nothing that 0.2.3 built,
  fitted or read is refused; only scripts that turn warnings into errors
  can stop at the new warnings (see “Scripts that stop at warnings”).
  New are two functions for the bias adjustment of penalised recruitment
  deviations (#359), and warnings about models that build and fit but
  may not be what you mean. The residuals that
  [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
  gives for length and weight compositions, and for index outliers,
  change for fits with random effects: they were wrong, so compute them
  again (#393; see “Bug fixes”). The changes are from the “0.2.4
  maintenance” milestone.

### Grids with stored checkpoints

`opal_grid(directory = , resume = TRUE)` fits its scenarios again after
the update when `x` is made again, because its checkpoints record the
version of the model code. The results are the same. If `x` is read from
a file that 0.2.3 saved, the checkpoints are used as before.

### New functions

- [`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md)
  and
  [`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md)
  give the Methot and Taylor
  2011. recruitment bias adjustment of a fit with penalised
        (fixed-effect) deviations (#359). With an adjustment of 1, such
        a fit tends to overstate unfished biomass.
        [`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md)
        computes the adjustment and SS3’s five-parameter ramp from a
        fit;
        [`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md)
        refits with it, once by default, and says how far the adjustment
        is from settled (`max_refits` asks for more). One refit left
        `B0` within 0.06% of the settled value on three models. Both
        need a converged fit (`newton_steps` helps), and refuse fits the
        formula does not apply to: random effects, a recruitment lambda
        other than 1, a prior with weight on the deviations, or a
        deviation shared by several steps or initial ages. A penalised
        fit underestimates `sigma_R` when it is estimated, so fix it
        where you can.

### New warnings and messages

They change no value. Those about a model are given once per call, also
by
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md),
[`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md)
and
[`opal_grid()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid.md).

- [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md),
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  and
  [`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
  warn when deviations that are integrated out (random effects) or
  sampled have a bias adjustment below 1, as with the ramp of the
  bundled opakapaka and `io_yft_data` examples (#359). They need 1, or
  1/m for a deviation that m steps or ages share. A shared deviation is
  also warned about above 1/m, which is where the default of
  `bias_adj_y`, 1, puts it: mean recruitment is then too low, for
  example by 6.5% with two steps at a `sigma_R` of 0.52.
- [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  says when initial deviations are estimated but the data have no
  `init_bias_adj_a` (#358). The model then uses 0, although an absent
  `bias_adj_y` means 1: about right for a penalised fit, not for
  random-effect or MCMC fits.
- [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  and
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  warn about length and weight composition samples in steps where their
  fleet has no catch (#368). The model compares such a sample with a
  flat composition.
- A stored object with `-Inf` observed catch (only possible in one made
  before 0.2.3) still builds, fits and samples, now with a warning of
  class `opal_data_catch_invalid` (#338). The model predicts the
  compositions of its fleet as if the fleet had no catch, although the
  fleet’s other cells still remove their catch.
- If length vectors (`len_lower`, `len_upper`, `len_mid`) are missing
  from the data list but are variables in your workspace, the model
  reads them there, as before. The functions that build a model now warn
  about it, as do those that read, convert or save a legacy `opal_fit`.
  With your own optimiser,
  [`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md)
  gives the warning (#357).
- [`opal_fit_object()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit_object.md),
  [`opal_fit_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit_report.md)
  and the other functions for fits of `opal_fit(data, obj, opt)` warn
  once when the map fixes some random deviations and the model rebuilt
  from the stored data does not agree with your RTMB object. They then
  use your object, as before; its
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) also draws the
  deviations that the map fixes (#356).
- [`prep_lf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_lf_data.md)
  and
  [`prep_wf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_wf_data.md)
  with the Dirichlet-multinomial say for which fisheries rounding to
  whole counts noticeably changes the composition samples (at least a
  quarter of the fishery’s samples lose more than 5% of their fish in
  emptied bins, or samples are left out), and how to avoid it (#369).
  This replaces the message “Dirichlet-multinomial integerization
  skipped … observations”, which 0.2.3 also printed for the multinomial
  and the Dirichlet, although these do not round and skip nothing
  (#347). Give `lf_switch` or `wf_switch` in the call: there is no
  message when you change it in the data list afterwards. The prepared
  data do not change: 0.2.4 keeps the rounding so that results stay the
  same. opal’s new engine, now in development, is planned to fit
  unrounded counts by default (#300).
- [`prep_lf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_lf_data.md)
  and
  [`prep_wf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_wf_data.md)
  warn when `lf_tails` / `wf_tails` is `"truncate"` and a fitted fishery
  has fish outside its size range (`lf_minbin` / `lf_maxbin`,
  `wf_minbin` / `wf_maxbin`) (#380). The data add these fish to the end
  bins and the prediction does not, which can bias the fit strongly. The
  warning names the fisheries, their share of fish outside and the ways
  out: `"accumulate"`, the default, or leaving these fish out of the
  data.
  [`?prep_lf_data`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_lf_data.md)
  says when to use which. The prepared data do not change. \#380 stays
  open for opal’s new engine, now in development, where `"truncate"` is
  planned to drop these fish from the data too (#300).

#### Scripts that stop at warnings

With `options(warn = 2)`, or inside `tryCatch(warning = )`, a call that
finished with 0.2.3 stops where it gives one of the new warnings, for
example
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
of a penalised fit that has a bias adjustment ramp. Each new warning has
a class of its own:

| Class | Warning about |
|----|----|
| `opal_bias_adjust_value` | an adjustment below 1, or above 1/m for one that m steps or ages share, with random or sampled deviations |
| `opal_composition_no_catch` | composition samples in steps without catch |
| `opal_data_catch_invalid` | NA, NaN or infinite observed catch |
| `opal_data_length_grid_workspace` | length vectors read from the workspace |
| `opal_fit_object_not_rebuilt` | a model that cannot be rebuilt from its data |
| `opal_makeadfun_args_duplicate` | a stored object that names one of the `makeadfun_args` twice |
| `opal_setup_truncate_tails` | fish outside the size range with `"truncate"` |

To accept one of them and keep the others, name its class:

``` r

fit <- suppressWarnings(opal_mcmc(fit), classes = "opal_bias_adjust_value")
```

The note of
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
is a message of class `opal_init_bias_adj_default`
(`suppressMessages(..., classes = )`).

The rounding message of
[`prep_lf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_lf_data.md)
and
[`prep_wf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_wf_data.md)
is a message of class `opal_setup_dm_integerization`.

### Bug fixes

- [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
  gave wrong residuals for length and weight compositions in fits with
  random effects (#393). This was so in every version with
  [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
  (since 0.1.0), for the multinomial, the Dirichlet and the
  Dirichlet-multinomial. Most of the wrong values looked normal, and
  only blank ones gave a warning. **If you have used composition
  residuals of a fit with random effects, run
  [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
  again.** Fits, estimates and standard errors are not affected. The
  residuals of fits without random effects do not change.
  - Counts were compared with a range that did not stop at the fish left
    in the sample, and with interpolated probabilities. They are now
    compared with every whole number from 0 to the fish left.
  - The Dirichlet proportions were not taken one after the other, each
    as a share of what the bins before it leave, and their probabilities
    were interpolated. The density of the logit of each share is now
    integrated.
  - Fractional multinomial counts are rounded to whole numbers for these
    residuals, with a message, as for fits without random effects. The
    fit still uses the unrounded counts.
  - Extreme outliers have a residual too: counts up to about 36 on
    either side, the Dirichlet beyond 7 where the integration succeeds.
    A count residual that is out of reach is blank, and the `reason` and
    a warning say so.
  - Dirichlet residuals of bins in which the model expects almost
    nothing often cannot be calculated. They are blank, with their own
    `reason` and a warning. Another Dirichlet residual that cannot be
    calculated is blank as well; its `reason` says that it is an extreme
    outlier or a failure of the integration.
  - [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
    no longer stops when no residual of a stream can be calculated. They
    are blank, with their `reason`.
  - The calculation can take longer. In a model with 12 random
    deviations and 120 fish in each sample, 96 residuals took 16 seconds
    for the multinomial (15 before), 25 for the
    Dirichlet-multinomial (12) and 122 for the Dirichlet (20). Large
    models need hours; see
    [`?opal_osa`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md).
- [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
  showed index outliers as too small in fits with random effects (#393):
  a residual beyond about 3.5 on either side came out near 3 to 4,
  whatever its size. It is now calculated up to about 31 on either side,
  and blank with a `reason` and a warning beyond that. Residuals below 2
  do not change, those between 2 and 3 by up to about 0.04 with a
  `sigma_R` of 1 and less with a smaller one. Each residual above 2
  takes several times as long as the others, and an extreme one up to a
  minute in a small model and possibly hours in a large one.
- With a `sigma_R` near 1, index residuals of random-effect fits can be
  off by about 1, because of the Laplace approximation that the fit uses
  too. This is not new; the help of
  [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
  gives the sizes (#393).
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) works for models
  with random recruitment or initial deviations (#356); it stopped with
  an error. The simulated observations follow the simulated deviations,
  and random deviations that the map fixes keep their values.
  [`?opal_build`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)
  describes what is simulated, and its limits.
- Data lists without the length grid (`len_lower`, `len_upper`,
  `len_mid`), such as `wcpo_bet_data`, can be built (#357):
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  and `opal_update(data = )` fill the grid from `len_bin_start`,
  `len_bin_width` and `n_len`. A list that does not define the grid
  gives an error that names what is missing when the model is built. The
  help of the bundled data says how to build each model.
- [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md):
  `include` in the residual table is `TRUE` only where there is a
  residual (#349). It was also `TRUE` for, among others, the last bin of
  each composition, which has none. This does not change the residuals.
  Stored results keep the old column until
  [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
  is run again.
- Messages about NA, NaN or infinite observed catch say what each value
  does and how to correct a stored object or a legacy fit (#338).
  `max_relative_catch_error` compares every negative catch cell with 0.
- The advice for stored objects with unsupported `makeadfun_args` gives
  code that also works when two abbreviations name one argument,
  [`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
  warns about such an object, which cannot be built, and
  [`opal_from_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_fit.md)
  and
  [`opal_save()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
  give it for legacy fits (#338).

### Documentation

- [`?opal_build`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md):
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) cuts multinomial
  sample sizes to whole numbers.

## opal 0.2.3

- 2026/12/17: Maintenance release (bug fixes) on top of 0.2.2. There is
  no change to the scientific model contract: it stays
  `opal_model_contract_v6`, and fits saved with 0.2.0, 0.2.1 or 0.2.2
  read unchanged (except a legacy `opal_fit` file with `-Inf` catch; see
  below). No fitted value changes. The fixes below are from the “0.2.3
  maintenance” milestone: the biology check of invalid observed catch
  (#322) and the failure-path messages of
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md),
  [`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
  and
  [`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
  (#328).

### Bug fixes

- The biology check no longer reports `max_relative_catch_error = Inf`
  for any invalid observed catch (#322).
  [`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md)
  and
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  list each invalid cell (fleet, year, season, step, value, kind) in
  `invalid_catch`. The model removes catch only where it is positive, so
  a negative catch (such as MFCL’s `-1` missing-catch code, which the
  bundled `opal_baseline` and `wcpo_bet` data hold at fleet 12,
  step 265) is removed as zero; it only warns when setting the fleet’s
  negative cells to 0 would not change whether the model treats the
  fleet as having catch. When it would (the fleet’s total catch becomes
  zero or less although other cells are positive), the new
  `catch_observations_valid` check fails and the message says why.
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  and `opal_update(data = )` now stop with an `opal_data_catch_invalid`
  error for NA, NaN or infinite catch, naming the cells. NA and NaN
  failed before with the engine’s unclassed error, and `+Inf` gave a
  non-finite objective that stopped
  [`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)’s
  start check; `-Inf`, which the model treated as no catch for its whole
  fleet, is now rejected too.
  [`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
  of a legacy `opal_fit` file runs the check (it goes through
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)),
  so such a file with `-Inf` catch, which read before, now stops there.
  [`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
  of an `opal_obj` file does not run it: a stored object with NA, NaN or
  `+Inf` catch still fails when it is built, and one with `-Inf` reads
  and builds, and
  [`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md)
  and
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  then fail `catch_observations_valid`. `max_relative_catch_error` uses
  the valid cells and compares warning-only negative cells with 0.
  Stored validation records, and `opal_grid(resume = TRUE)` checkpoints,
  that failed only for a negative catch stay failed until
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  is re-run. Reference points and sensitivity runs of data with only
  such a warning no longer fail the biology check.
- [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  and
  [`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md):
  failure-path messages are accurate (#328). `hessian_error` and the
  BLAS advice describe the test that decided;
  [`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
  advice for unsupported `makeadfun_args` also covers legacy fits and
  builds for objects saved with `profile` or `integrate`; a fit check
  that catches an evaluation error has `status = "check failed"`;
  [`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)’s
  at-bounds warning no longer cites a missing fit check and follows the
  argument checks. Fit-check records stored under 0.2.2 keep their old
  `status`/`hessian_error` until
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  is re-run.
- Completes the 0.2.2 entry for \#284:
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  also runs the BLAS check and, on a passing check, warns when it finds
  a fault
  ([`check_estimability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/check_estimability.md)
  erroring for a reason other than high gradients triggers the check); a
  factorisation error is recorded in the fit metric `hessian_error`;
  `opal_fit(newton_steps > 0, verbose >= 1)` prints the BLAS note when
  the Newton polish stops on a non-positive-definite Hessian.

## opal 0.2.2

- 2026/12/16: Maintenance release (bug fixes) on top of 0.2.1. There is
  no change to the scientific model contract: it stays
  `opal_model_contract_v6`, and fits saved with 0.2.0 or 0.2.1 read
  unchanged. The fixes below are from the “0.2.2 maintenance” milestone.
  No fitted values change;
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  now accepts fits that converged at a parameter bound (#288), and the
  start check of random-effect fits runs fewer times (#279).

### Bug fixes

- On some CPUs, notably the Intel Xeon 6973P-C of some GitHub-hosted
  runners, the kernels Ubuntu 22.04’s OpenBLAS 0.3.20 selects give wrong
  results, which made the random-effect start check fail with a Newton
  dropout (#274). When the start check fails in the inner optimisation
  (also when retried), opal now checks the BLAS library and, if it is
  faulty, says so and names the remedy
  (e.g. `OPENBLAS_CORETYPE=Haswell`).
- A faulty BLAS library is now also diagnosed beyond the random-effect
  start check (#284). When
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)’s
  Hessian test fails, a Hessian cannot be inverted
  ([`get_cor_pairs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_cor_pairs.md),
  the MVN projection), or a random-effect fit’s objective is not finite
  at attach, opal runs its BLAS check (under a second, only after the
  failure) and, if the library gives wrong results, names the faults and
  the remedy (`OPENBLAS_CORETYPE`, e.g. Haswell, or another BLAS
  library).
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  records the result in the fit metric `blas`.
- A random-effect fit runs the start check once:
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  no longer repeats it on the optimiser and attach runtimes (a first
  fit: 3 before, now 1;
  [`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md)
  with two values, e.g. 6 before, now 2), and
  [`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md)
  on a fitted object no longer evaluates the start (#279). Fits are
  unchanged.
- [`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
  of a file with an unsupported `makeadfun_args` value names how to
  recover its configuration (#279).
- opal’s runtime cache keeps at most
  `getOption("opal.runtime_cache_size", 4)` RTMB runtimes and drops the
  least recently used first. It kept every runtime before, which in a
  long random-effect session could take several GB (#270). A dropped
  runtime is rebuilt from the same object when needed. New
  [`opal_clear_cache()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_clear_cache.md)
  drops them all.

### Behaviour changes

- [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  accepts a fit that converged at a parameter bound, as SS3 does (#288):
  a parameter within a small tolerance of a bound (`1e-6` of the bound
  range, or `1e-8` of the bound’s magnitude when the other bound is
  infinite) with the gradient pointing out of the bounds is held. The
  gradient criterion uses the other parameters (`max_gradient_kkt`), and
  the positive-definite Hessian test leaves out the held parameters
  whose gradient exceeds `gradient_tolerance`. The check warns (class
  `opal_converged_at_bounds`) and names them,
  [`print()`](https://rdrr.io/r/base/print.html) shows them, and
  [`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
  warns that their posteriors are truncated. Fix such parameters or
  change their bounds. New fit metrics `status` (`"converged"`,
  `"converged at bounds"` or `"check failed"`, from the check’s result),
  `at_bounds` and `positive_hessian_full`;
  [`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md)
  judges conditional fits the same way (new column `max_gradient_kkt`).
  `positive_hessian` is now the result of the Hessian test that decides
  the check (as above, without the held parameters whose gradient
  exceeds `gradient_tolerance`); the full Hessian’s result is
  `positive_hessian_full`.
  [`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
  and
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  still show `max_gradient` over all parameters, so a fit that converged
  at bounds can show a large `max_gradient` with `check_passed` TRUE.
  Fit checks stored by an earlier version keep their result; run
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  again to apply this rule.

### Documentation and CI

- opal’s CI setup (`setup-opal-env`) checks the runner’s BLAS library
  and, where OpenBLAS gives wrong results, sets
  `OPENBLAS_CORETYPE=Haswell` for the later steps (#274).

## opal 0.2.1

- 2026/12/13: Maintenance release (bug fixes) on top of 0.2.0. There is
  no change to the scientific model contract: it stays
  `opal_model_contract_v6`, and fits saved with 0.2.0 read unchanged.
  The fixes below are from the “0.2.1 maintenance” milestone. Two of
  them change numbers or results in the cases described: the default
  `log_SD1` and `log_SD2` for cessation growth with SD-linear
  variability (#222), and the reports, plots and MCMC start of an
  unfitted random-effect object (#232).

### Bug fixes

- [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  no longer fails with “`obj` does not reproduce `opt$objective`” on a
  random-effect model whose start is far from the optimum. A fresh
  runtime’s check-time evaluation at the start no longer leaves the
  Laplace inner optimisation starting from that point’s random effects,
  so re-evaluating a fit no longer depends on the runtime’s evaluation
  history. A non-finite objective with random effects at attach is now
  reported as a likely inner-optimisation failure (#232; see Behaviour
  changes).
- [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  on an already-fitted object with random effects (a refit,
  e.g. `opal_fit(x, start = )` or
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  around a fit) and
  [`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md)
  on one no longer start the Laplace inner optimisations from the old
  fit’s random effects, which could make the inner optimisation fail far
  from them and lose the new fit. They start from the configured random
  effects, as a first fit does; without `phases`, a refit gives the same
  result as fitting the unfitted object from the same start. With
  `phases`, the phases before the last still hold the random effects at
  the stored fit’s values (#261).
- [`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)
  (and everything that builds the runtime of an unfitted object) now
  reports a failed start evaluation of a random-effect model as such:
  the error names the random effects and gives the inner optimiser’s
  message, or says that taping the random-effect Hessian failed (usually
  a lack of memory, with remedies), instead of only “Initial objective
  or gradient is not finite”. A failed start evaluation is retried once,
  after a garbage collection, from the configured random effects; a
  retry that succeeds is reported in a message. Rebuilds of stored fits
  and refits do not run the start check (#267).
- [`get_parameters()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_parameters.md)
  with `growth_model = "cessation"` and `growth_sd_model = "sd"` now
  sets the default `log_SD1` and `log_SD2` to the SDs implied by
  `log_CV1` and `log_CV2` at the starting cessation curve’s lengths at
  `A1` and `A2`, the reference lengths the model uses. Before, they used
  the unused `log_L1` and `log_L2`. On the bundled parameter sets, the
  default SD at `A2` falls by about 40%, and with
  `growth_age_offset = 0` the default SD at `A1` rises by 10-24%.
  Because
  [`get_map()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_map.md)
  fixes `log_SD1` and `log_SD2` by default, fits that use the default
  SDs change. Models that set these parameters themselves, and saved
  fits, are unchanged. An unbuilt object saved without parameters takes
  the new defaults when it is built (#222).
- [`get_parameters()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_parameters.md)
  with `growth_model = "cessation"` now stops with an informative error
  when `A2 <= A1` or `L2 <= L1`, instead of returning a non-finite
  `log_rmax` start (#224).
- [`plot_composition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_composition.md)
  and the
  [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
  residual table now show composition end bins that pool native tails
  with `minbin`/`maxbin` with their pooled boundaries, out to the ends
  of the native grid. Before, they used the unpooled bin edges, so
  midpoints, bin extents and densities of those bins were wrong. Fits
  and likelihoods are unchanged (#221).
- [`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
  and
  [`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md)
  no longer error on a fit whose `diagnostics$optimisation$elapsed` is a
  plain number (hand-built fits attached with
  [`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md)):
  a number counts as the total elapsed time, other shapes read as `NA`
  (#226).

### Behaviour changes

- For an unfitted random-effect object, reports, diagnostics, plots and
  the MCMC joint-sampling start are now at the configured random effects
  rather than at their inner optimum for the starting values (#232).
- [`plot_composition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_composition.md)
  with `scale = "auto"` now uses densities when pooled end bins make a
  row’s bin widths differ (#221).
- [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  and
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  reject `intern = TRUE`, `ADreport = TRUE` and non-`NULL` `integrate`
  or `profile` in `makeadfun_args` (also under abbreviated names; the
  defaults stay accepted) with an error saying opal does not support
  them (#265). The check also runs when an object is read, saved or
  updated, so an unfitted object saved with one of these values now
  errors; no fit with them can exist from 0.2.0 (it stopped at fitting).
- The default `log_SD1` and `log_SD2` for cessation growth with
  SD-linear variability change as described under Bug fixes (#222).

### Documentation and CI

- `render-rmarkdown.yaml` renders all eligible documents (`README.Rmd`
  and `vignettes/*.qmd`), and says why in the log, when the comparison
  base cannot be resolved (e.g. after a force-push) or equals the pushed
  commit; before, changed documents were skipped silently (#220).
- `data-raw/generate-opaka-quickstart-fit.R` validates the new
  quickstart fit before replacing the bundled one (#225).
- The `opakapaka-fit-review` article no longer assumes that the
  multistart finds two minima that both pass
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  (#227). The `phased-estimation` article starts its random-effect fit
  from the fixed-effect estimates (#267).

## opal 0.2.0

- 2026/12/08: Release summary for users coming from 0.1.1, the last
  release on `main`. The detailed entries for 0.1.2-0.1.5 follow below.

  **Breaking:** the scientific model contract is now
  `opal_model_contract_v6` (it was v5 in 0.1.1), changed in 0.1.3 (#155)
  because reported quantities changed. Fits saved under v5 must be
  refitted or rebuilt before reading with the new contract; their
  estimates will not change. See the 0.1.3 entry below.

  Main additions since 0.1.1:

  - Fitting API: `opal_fit(verbose = , start = , newton_steps = )`
    (#195, \#193, \#178);
    [`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md)
    for jittered starts (#193);
    [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
    to fit from several starts and find the distinct minima (#194).
  - Phased estimation: `opal_obj(phases = )` and
    `opal_update(phases = )` (#185), phase-by-phase fitting in
    [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
    (#186, \#187) and
    [`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md)
    to build phase settings (#188).
  - Fit comparison and diagnostics:
    [`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md),
    [`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md)
    and
    [`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md)
    (#213); optimisation diagnostics stored on the fit (elapsed times,
    final-point gradients, phase records; \#181, \#182, \#183); the
    [`chol()`](https://rdrr.io/r/base/chol.html) to
    [`eigen()`](https://rdrr.io/r/base/eigen.html) fallback in
    [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
    and the Newton steps (#200).
  - New articles: “Phased Estimation” (#188), the “Multiple minima”
    section of the IO yellowfin article (#192) and the Opakapaka second
    minimum (#199).
  - The development and CI environment uses R 4.6.2 (#170); object
    checksums are portable between R versions.

- 2026/12/08
  ([\#199](https://github.com/N-DucharmeBarth-NOAA/opal/issues/199)):
  The `opakapaka-fit-review` article shows that the Opakapaka quickstart
  model has a second minimum (objective worse by 0.743 at the bundled
  fit’s) and uses
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  to find it (#199).

- The detailed entries follow under 0.1.5, 0.1.4, 0.1.3 and 0.1.2 (and
  0.1.1 and earlier, as before).

- Bug fixes, found in the review of \#218:

  - [`opal_save()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
    now also migrates the identifiers of assessments nested in stored
    analyses, such as the conditional fits of
    [`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md),
    so a profile computed by opal \< 0.1.5 and re-saved under R \<= 4.5
    verifies under R \>= 4.6.
  - [`opal_globals()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_globals.md)
    includes `.opal_matmul()`, which the composition likelihoods call,
    so
    [`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
    workers can resolve it.
  - [`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md)
    and `opal_compare(parameters = TRUE)` accept zero-length parameter
    blocks (e.g. `numeric(0)`).
  - [`opal_grid()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid.md)
    checkpoints include the phase plan, so scenarios that differ only in
    `phases` no longer reuse each other’s fit.
  - The timing A/B benchmark skips, and lists in its summary, cases
    whose data sets the BASE library lacks (e.g. `io_yft_*` in opal
    0.1.1).
  - [`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md)
    with `lambdas$prior_mapped_only = TRUE` resolves the prior weights
    once against the fitted model’s map, so the profiled element keeps
    its prior and the objective difference is 0 at the fitted value (the
    conditional fits used to drop that prior).
  - [`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md)
    fits each profile point in a single phase, so profiling a phased fit
    whose plan names the profiled parameter no longer fails.
  - The
    [`opal_from_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_fit.md)
    error for legacy fits with unresolved `prior_mapped_only` priors now
    gives a route that works: set the flag to FALSE, re-save with
    [`save_opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit_io.md)
    and read with
    [`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
    (editing the fit alone breaks its runtime identity).

## opal 0.1.5

- 2026/12/07
  ([\#213](https://github.com/N-DucharmeBarth-NOAA/opal/issues/213)):
  New `opal_compare(...)` tabulates fitted `opal_obj`s side by side
  (named arguments or one list,
  e.g. `opal_multistart(keep = "all")$fits`): with `what = "fit"` the
  objective, its difference to the lowest (`delta`), the number of
  estimated parameters, the
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) code and the stored
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  results; with `what = "diagnostics"` the passes, phases, Newton steps,
  final-point and KKT-masked gradients, elapsed times and evaluation
  counts from the optimisation record (`NA` where a fit lacks them);
  `parameters = TRUE` adds the largest parameter difference from a
  `reference` fit and its name; `what = "phases"` stacks the fits’ phase
  records. New `opal_phase_records(x)` returns a fit’s phase records as
  a data frame (one row per phase, `par` and `active` as list columns;
  one row for an unphased fit). New `opal_par_index(x, names, to = )`
  converts between names in `opt$par` order (`par_sel[2]`, the second
  estimated selectivity parameter) and array notation (`par_sel[1, 2]`),
  both ways, listing every element a shared map level stands for.
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  builds its table with the same extractors; its output is unchanged
  ([`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
  alone takes `max_gradient` from the optimisation record for a fit
  without a stored check). The Phased Estimation article uses all three.

- 2026/12/06
  ([\#192](https://github.com/N-DucharmeBarth-NOAA/opal/issues/192)):
  The IO yellowfin article (`io-yft-ss3-comparison`) gains a “Multiple
  minima” section: where the multi-start fits of \#191 end for each
  model, AGE’s and AGE-SF’s two minima (AGE-SF’s second minimum, whose
  objective is worse by 23.4 than the best, nearly matches SS3’s stock
  size), what separates them (likelihood components, spawning biomass
  and depletion, recruitment deviations, selectivity), AGE-SF-NP’s end
  points along its unidentified directions, and the comparison with
  fitting the chain once. Every figure reports the optima saved in
  `io_yft_multistart.rds`; nothing is refitted.
  `generate-io-yft-vignette-cache.R` adds them to
  `io_yft_vignette_cache.rds`. Completes
  [\#171](https://github.com/N-DucharmeBarth-NOAA/opal/issues/171).

- 2026/12/05
  ([\#188](https://github.com/N-DucharmeBarth-NOAA/opal/issues/188)):
  New `opal_phases(x, ...)` builds a cumulative `phases` setting from
  parameter names (`opal_phases(x, par_sel = 2, rdev_y = 3)`): each
  named parameter’s estimated elements in that phase, map-fixed elements
  `NA`, other parameters in phase 1, checked against `x`. Pass it to
  `opal_update(x, phases = )`. New article “Phased Estimation” fits
  Opakapaka in phases: setting phases
  ([`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md)
  and the explicit form), the per-phase records, comparing phase plans
  with
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  (on Opakapaka, holding selectivity in phase 1 sends every start to the
  higher of its two minima), and random effects in the last phase with
  their hyperparameters.

- 2026/12/05
  ([\#191](https://github.com/N-DucharmeBarth-NOAA/opal/issues/191)):
  `data-raw/generate-io-yft-fits.R` fits the IO yellowfin models with
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md):
  each from SS3’s solution, AGE’s estimates (and AGE’s other minima),
  the stored AGE-SF optimum and eight
  [`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md)
  starts on `log_B0` and the free selectivity parameters, keeping the
  lowest-objective fit that passes
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md).
  Run from scratch under R 4.6.2 on hosted runners (one thread), it
  reproduces the stored AGE-SF fit (objective 15601.987153, same
  parameters to 1e-11), so `io_yft_age_sf_fit.rds`, the bridge table and
  the article cache are regenerated with unchanged values, except
  AGE-SF-NP’s bridge row (B0 4.2325 Mt, max gradient 0.02; it still
  fails
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)).
  AGE has a second minimum (objective +24.8, B0 +12%), and AGE-SF
  started from it reaches a second minimum (+23.4, B0 4.62 Mt): the
  optimum the R 4.6.2 refit of \#170 found. The new
  `inst/extdata/io_yft_multistart.rds` holds every start’s end point,
  the minima, each minimum’s optimum, and a comparison with the chain
  fitted once per model. Each fit’s polish is
  `opal_fit(newton_steps = 5L)` (`io_yft_fit_polished()` removed);
  AGE-SF-NP’s final fit takes none (its Hessian is nearly singular). The
  package data (`data/io_yft_*.rda`) and benchmark baselines are
  unchanged.

- 2026/12/05
  ([\#187](https://github.com/N-DucharmeBarth-NOAA/opal/issues/187)):
  Phased fits (#186) of models with random effects: the random effects
  are estimated in the last phase only, with the Laplace approximation
  as in a one-phase fit; in earlier phases they are held at the object’s
  values (the starting values, or a fitted object’s) on fixed-effect
  tapes, so those phases’ objectives are joint objectives at the held
  random effects. The error for phased random-effect models is removed.
  The last phase’s gradient fields are taken from the final point rather
  than from a second Laplace gradient. One-phase fits and fixed-effect
  phasing are unchanged.

- 2026/12/05
  ([\#186](https://github.com/N-DucharmeBarth-NOAA/opal/issues/186)):
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  fits an `opal_obj` with more than one phase in `phases` (#185) phase
  by phase: each phase before the last runs `n_passes`
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) passes on its free
  elements on its own fixed-effect tape, holding the others at their
  current values; the last phase estimates the full model from where the
  previous one ended, followed by the Newton polish, attachment and
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  as before. Each phase is recorded in
  `fit$diagnostics$optimisation$phases` (free parameters, the full
  parameter vector at the end of the phase and which elements were free,
  passes, objective, maximum and KKT-masked gradient, elapsed times),
  and `verbose` reports each phase. Combines with `start` and
  `newton_steps`. Phased fits of models with random effects stop with an
  error for now (#187). With one phase (the default) the fit, its
  evaluation counts and its record are unchanged.

- 2026/12/05
  ([\#194](https://github.com/N-DucharmeBarth-NOAA/opal/issues/194)):
  New
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  fits an assessment from several starts (e.g. from
  [`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md))
  with `opal_fit(start = )`, recording errors and non-convergence rather
  than throwing them. It returns a table with one row per start
  (objective, convergence, maximum gradient, Hessian and
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  results, elapsed time, minimum reached and optional `summarise()`
  columns), a table of the distinct minima (grouped by objective within
  `tolerance`, optionally also by the `summarise()` columns), the best
  fit (lowest objective passing
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md))
  and, with `keep`, the fit of each minimum or of each start. With
  `verbose >= 1` it reports one line per start. Completes
  [\#190](https://github.com/N-DucharmeBarth-NOAA/opal/issues/190).

- 2026/12/05
  ([\#182](https://github.com/N-DucharmeBarth-NOAA/opal/issues/182)):
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  stores elapsed times in seconds in
  `x$fit$diagnostics$optimisation$elapsed`: `build` (everything before
  the first pass, including building the RTMB objective), one per
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) pass (`passes`, the
  timing `verbose` already measures, \#195) and a `total` from the start
  of the call to the end of the Newton polish (build included; attaching
  and
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  not timed). The Newton record gains its own `elapsed`. Times are
  machine-dependent and not part of the fit identity; the optimiser’s
  path is unchanged.

- 2026/12/05
  ([\#183](https://github.com/N-DucharmeBarth-NOAA/opal/issues/183)):
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  stores the gradient at the final point (after any Newton steps), named
  like `fit$opt$par`, in `x$fit$diagnostics$optimisation`, with its
  maximum absolute value, a maximum that leaves out parameters held at a
  bound by the Karush-Kuhn-Tucker conditions (within `1e-8` of a bound
  with the gradient pointing outward) and the names of those parameters
  (`gradient`, `max_gradient`, `max_gradient_kkt`, `kkt_masked`; one
  extra gradient evaluation).
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  reports the same two values in its fit metrics (`max_gradient_kkt`,
  `kkt_masked`) but still passes or fails on `max_gradient`, so no check
  result changes. The optimiser’s path is unchanged.

- 2026/12/05
  ([\#181](https://github.com/N-DucharmeBarth-NOAA/opal/issues/181)):
  [`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md)
  gains `diagnostics` (a named, portable list, default
  [`list()`](https://rdrr.io/r/base/list.html)), stored as
  `x$fit$diagnostics`, so externally optimised fits can record timings,
  gradients or multi-start results there instead of in provenance
  metadata.
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  now passes its optimisation record (`n_passes`, `passes`, `start`,
  `newton`) through it rather than writing it after attaching; the
  stored object is unchanged. No numerical change.

- 2026/12/05
  ([\#193](https://github.com/N-DucharmeBarth-NOAA/opal/issues/193)):
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  gains `start` (default `NULL`, no change): the first pass starts from
  that point (a named vector matching `opal_rtmb(x)$par`, inside the
  bounds) and the fit is attached to the object itself, with its
  `parameters` and target identity unchanged; the start is recorded in
  `x$fit$diagnostics$optimisation$start`. New
  [`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md)
  draws jittered starts (uniform or normal, scale scalar or per
  parameter, optionally only some parameters, clipped to the bounds,
  seed with the caller’s RNG state restored).
  `opal_jitter(x, n = 7L, scale = 0.1, method = "uniform", seed = 174L)`
  gives the timing benchmark’s Opakapaka starts. Part of
  [\#190](https://github.com/N-DucharmeBarth-NOAA/opal/issues/190).

- 2026/12/05
  ([\#185](https://github.com/N-DucharmeBarth-NOAA/opal/issues/185)):
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  and
  [`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
  gain `phases` (default `NULL`), a phased-estimation setting stored on
  the object like `map`: either cumulative phase numbers per element
  (ADMB-style; parameters left out are in phase 1) or explicit per-phase
  sets of free elements. It is validated against the parameters, map and
  random effects (shape, map pattern, shared map levels, contiguous
  phases, a last phase that estimates everything, random effects only in
  the last phase), printed by
  [`summary()`](https://rdrr.io/r/base/summary.html), saved with the
  object, and, like `control`, not part of the model identity, so
  changing it keeps a fit. Not yet used by
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md),
  which still estimates everything at once (#184).

- 2026/12/05
  ([\#195](https://github.com/N-DucharmeBarth-NOAA/opal/issues/195)):
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  gains `verbose` (default `getOption("opal.verbose", 0L)`, silent as
  before). At `1` it reports, through
  [`message()`](https://rdrr.io/r/base/message.html), one line per
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) pass (objective,
  convergence code, maximum gradient, iterations, elapsed time), one for
  the Newton polish and a final line with the total time and the
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  result; at `2` also
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)’s iteration trace
  and, for random-effect models, RTMB’s inner-optimisation output. The
  level is not stored on the object and does not change the fit: the
  same `opt` and evaluation counts at every level. Internally,
  `.opal_optimise()` is split into named steps (start, passes, Newton
  polish, attach and check), with no change in behaviour.

- 2026/12/05
  ([\#200](https://github.com/N-DucharmeBarth-NOAA/opal/issues/200)):
  When [`chol()`](https://rdrr.io/r/base/chol.html) fails on a Hessian,
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  and the Newton steps of `opal_fit(newton_steps = )` confirm with
  [`eigen()`](https://rdrr.io/r/base/eigen.html) on its symmetric part
  before treating it as not positive definite: it is positive definite
  if the smallest eigenvalue exceeds `n * .Machine$double.eps` times the
  largest absolute eigenvalue, and the Newton step is then taken from
  the eigendecomposition. Ubuntu 22.04’s OpenBLAS 0.3.20 makes
  [`chol()`](https://rdrr.io/r/base/chol.html) fail on positive-definite
  matrices when it runs its “Cooperlake” kernels (e.g. on Intel Xeon
  6973P-C CI runners), which failed
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  on the bundled Opakapaka fit and stopped its Newton steps. Where
  [`chol()`](https://rdrr.io/r/base/chol.html) works, results are
  unchanged ([`eigen()`](https://rdrr.io/r/base/eigen.html) is not
  called).

- 2026/12/04
  ([\#178](https://github.com/N-DucharmeBarth-NOAA/opal/issues/178)):
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  gains `newton_steps` (default `0`, no change): after the
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) passes, up to that
  many Newton steps with RTMB’s exact Hessian, holding parameters at
  active bounds, staying inside the bounds and never raising the
  objective; fixed-effect models only (with random effects it warns and
  keeps the last pass). The bundled `opaka_quickstart_fit.rds` is
  regenerated with a tight pass and Newton steps, so it passes
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  with a maximum gradient below 1e-5 (previously 0.00229, above the
  0.001 tolerance) and the projections article no longer refits it; the
  quickstart uses `newton_steps = 5L`. Both articles previously failed
  pkgdown on some hosted CPUs. Same model contract; the golden reference
  is unchanged.

- 2026/12/03
  ([\#177](https://github.com/N-DucharmeBarth-NOAA/opal/issues/177)):
  The `memory` benchmark fails peak RSS against the committed baseline
  only above +20% (and 5 MiB), instead of +10%: hosted runners differ by
  about ±10% for the same tree, so unchanged code failed at random on
  the IO yellowfin cases. Same-runner A/B peak RSS is still gated at
  10%. Benchmark harness only; the package is unchanged.

- 2026/12/03
  ([\#174](https://github.com/N-DucharmeBarth-NOAA/opal/issues/174)):
  The `timing-ab` benchmark gates Opakapaka fit counts on eight paired
  starts per revision (median of the per-start HEAD/BASE ratios), plus
  where the fits end and whether they converge, instead of on one fit,
  whose counts change by more than 10% with rounding-level changes such
  as \#172. The fit’s allocation is reported, not gated. Benchmark
  harness only; the package is unchanged.

- 2026/12/03
  ([\#169](https://github.com/N-DucharmeBarth-NOAA/opal/issues/169)):
  `.github/scripts/setup-r-env.R` now runs all phases on Windows when
  called without arguments; it previously exited with status 5 after
  “Bootstrap locked renv”.

- 2026/12/02
  ([\#172](https://github.com/N-DucharmeBarth-NOAA/opal/issues/172)):
  Length and weight composition likelihoods now tape the catch-at-age ×
  PLA products as atomic RTMB matrix operations, reducing tape size and
  speeding up derivatives without changing the model. This requires RTMB
  2.0 or later.

- 2026/12/01
  ([\#170](https://github.com/N-DucharmeBarth-NOAA/opal/issues/170)):
  The development and CI environment (`renv.lock`) now uses R 4.6.2,
  with every package updated: RTMB 2.0, TMB 1.9.25, RTMBdist 1.2.1,
  Matrix 1.7-6 and renv 1.3.1; SparseNUTS stays at its current `main`
  (2f3f162). xfun (0.57) and DBI (1.3.0) keep their previous versions
  until the package mirror used by CI serves the current releases. R
  4.6.2 fixes [`nlminb()`](https://rdrr.io/r/stats/nlminb.html), and
  Matrix 1.7-6 removes the need for the Matrix 1.7-1 workaround that R
  4.6 required in the environment setup (now removed).

- Fits made under R \< 4.6.2 can take a different optimizer path and,
  for multimodal models, reach a different end point. Refitted from
  scratch under R 4.6.2, the Opakapaka quickstart, its golden reference
  and the assessment example reproduce their objectives (within 2e-9);
  the IO yellowfin AGE fit reaches a different optimum (B0 12% higher)
  and AGE-SF a worse one, so `io_yft_age_sf_fit.rds` keeps its stored
  optimum and the bridge table its values. The pull request lists every
  stored file with its old and new objective. Benchmark baselines and
  trajectories were recalibrated on hosted runners.

- Object checksums are now portable between R versions.
  [`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
  and the stored-result checks hash a canonical copy of the object: R
  4.5 and earlier serialize an internal flag that R 4.6 drops, so R 4.6
  rejected some objects saved under R 4.5 (“Invalid or modified Opal
  file payload”). Checksums written by earlier opal versions are still
  accepted where R can recompute them. An object saved under R 4.5 or
  earlier that carries the flag (for example, one holding a data frame
  from package data) cannot be verified under R 4.6 and later; read it
  and save it again with
  [`opal_save()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
  under the R version that wrote it. Reading, saving, and updating
  migrate the object’s identity, the references to it, and the stored
  payload checksums to portable hashes after verifying them.

- The package itself still supports `R (>= 3.5)`; CI now also checks R
  4.5 (`oldrel`).

## opal 0.1.4

- 2026/11/30
  ([\#166](https://github.com/N-DucharmeBarth-NOAA/opal/issues/166)):
  Remove the `compResidual` dependency from `Suggests` and `renv.lock`.
  The BET development vignette now computes composition residuals with
  [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md).
  Development setup no longer grafts OSA headers into TMB or installs
  packages outside renv. Package code and numerical results are
  unchanged.

## opal 0.1.3

- 2026/11/03
  ([\#163](https://github.com/N-DucharmeBarth-NOAA/opal/issues/163)):
  Add opt-in performance measurements and separate memory, PR timing
  A/B, and scheduled instruction-count regression checks. Model numerics
  are unchanged. Benchmark baselines are regenerated explicitly, never
  by tests.

- 2026/11/02
  ([\#155](https://github.com/N-DucharmeBarth-NOAA/opal/issues/155)):
  Reported multinomial `lp_lf` / `lp_wf` and their weighted components
  now use fractional counts unrounded, matching the fitted objective.
  Objectives, gradients and estimates are unchanged when composition
  probabilities are AD-valued, including the bundled fits. If
  probabilities are entirely fixed during taping, the previously rounded
  objective constant is now unrounded too; this does not change
  gradients or estimates. Fixed-effect multinomial OSA residuals still
  round counts for discrete binomial calculations, with one notice per
  diagnostic call; RTMB’s latent OSA and simulation methods are
  retained. The scientific model contract is now
  `opal_model_contract_v6` because reported quantities changed. Fits
  saved under v5 must be refitted or rebuilt before reading with the new
  contract; their estimates will not change.

## opal 0.1.2

- 2026/10/29: SD of length-at-age can be linear in mean length (SS3
  `CV_Growth_Pattern = 2`).
  [`get_sd_at_age()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_sd_at_age.md)
  gains `sd_model`: `"cv"` (default) is the existing CV-linear form,
  which is SS3 pattern 0 (the documentation previously called it pattern
  2), and `"sd"` makes SD linear in mean length between `log_SD1` and
  `log_SD2`, the log SDs at the reference lengths. Optional `A1` and
  `A2` hold the SD at its end values below `A1` and from `A2` on, as SS3
  does (`SS_ALK.tpl`).
  [`opal_model()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_model.md)
  reads the optional `data$growth_sd_model`; under `"sd"` it holds the
  end values, and `"cv"` objectives are unchanged.
  [`get_parameters()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_parameters.md)
  adds `log_SD1` and `log_SD2` (initialized at the SDs implied by the
  CVs),
  [`get_map()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_map.md)
  fixes them, and
  [`get_priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_priors.md)
  covers them. For the EPO bigeye SS3 model (GrowthModel 8, pattern 2),
  `"sd"` reproduces SS3’s `SD_Beg` within 0.3%; the CV form was off by
  up to 72%.
- 2026/10/28
  ([9f1260c](https://github.com/N-DucharmeBarth-NOAA/opal/commit/9f1260c)):
  The pkgdown site renders math with MathJax
  (`template: math-rendering: mathjax`), so `\deqn{}` and `\eqn{}`
  equations in the reference pages display as equations instead of raw
  LaTeX.
  [`get_growth()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_growth.md)
  gains examples that set up each growth configuration (VB, SS3
  GrowthModel 3, Richards and growth cessation) from the IO yellowfin
  inputs.
- 2026/10/28 ([PR
  \#158](https://github.com/N-DucharmeBarth-NOAA/opal/pull/158)):
  Alternative growth curves.
  [`get_growth()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_growth.md)
  gains a `growth_model` argument: `"vonB"` (default) is the existing
  Schnute VB curve, `"richards"` is the Richards curve (`L1`, `L2`,
  `log_k`, `b`) and `"cessation"` is the growth cessation model (`L0`,
  `log_rmax`, `log_k_gc`, `t50`, `age_offset`). SS3 GrowthModel 3
  (age-specific K) remains `"vonB"` with `log_k_mult`. The Richards
  parameterization and usage guidance follow the Stock Synthesis user
  manual (section 8.5.2.2.2); the growth cessation model is Eq. 2 of
  Maunder et al. (2018, Mar Biol 165:76).
  [`opal_model()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_model.md)
  reads `data$growth_model` and `data$growth_age_offset`, both optional,
  so existing objectives are unchanged.
  [`get_parameters()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_parameters.md)
  adds `richards_b` (fixed by
  [`get_map()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_map.md))
  or `log_L0`, `log_rmax`, `log_k_gc` and `t50_gc` (estimated) for the
  selected curve, and
  [`get_priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_priors.md)
  and
  [`get_bounds()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bounds.md)
  cover the new parameters. Under growth cessation, `log_CV1` and
  `log_CV2` are the CVs at the predicted lengths at `A1` and `A2`.

## opal 0.1.1

- 2026/10/27 ([PR
  \#152](https://github.com/N-DucharmeBarth-NOAA/opal/pull/152)): The
  three Indian Ocean yellowfin articles are now one, “Indian Ocean
  yellowfin tuna: Cross model comparison with simulated truth and Stock
  Synthesis estimation model” (`io-yft-ss3-comparison`). It compares the
  operating model’s truth, the IATTC team’s SS3 model and opal fit
  AGE-SF: SS3’s age-based selectivity curves and mirrors, plus SS3’s
  generalised size compositions for the index on their own bins with
  SS3’s lambda of 0.51 (row-specific composition bin schemes and `lf`
  lambdas). AGE-SF is built inline from the bundled data. The earlier
  fits appear in one bridge table under consistent names: SS3-SEL, LEN
  (formerly C2), AGE (formerly A-SS3), AGE-SF and AGE-SF-NP (AGE-SF with
  SS3’s lambda of 0 on parameter priors). `io_yft_reference$ss3` gains
  `sizefreq` and `lambdas`. `inst/extdata/` now holds only
  `io_yft_age_sf_fit.rds`, the bridge summaries and the article cache;
  the stored fits C2, A, A-SS3, S1, S2 and the start-sensitivity runs
  were removed. `data-raw/generate-io-yft-fits.R` refits every model in
  the bridge table. The likelihood-lambdas how-to moved to the
  “Assessment tools” article.
- 2026/10/26
  ([\#150](https://github.com/N-DucharmeBarth-NOAA/opal/issues/150), [PR
  \#151](https://github.com/N-DucharmeBarth-NOAA/opal/pull/151)):
  SS3-style likelihood lambdas. The optional `data$lambdas` list weights
  CPUE by index, length and weight compositions by fleet, and the
  recruitment, initial recruitment, prior and penalty terms; 0 switches
  a term off, and omitted values default to 1, so existing objectives
  are unchanged. Reports keep the raw `lp_*` terms and add weighted
  `lp_*_w` terms and `lambdas`. A prior can carry its own `lambda`, per
  block or per element (see
  [`opal_set_prior_lambda()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_set_prior_lambda.md)),
  and `lambdas$prior_mapped_only` drops priors on elements fixed by the
  map when the model is built from an `opal_obj`.
  [`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
  gains a `lambdas` argument.
  [`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md),
  [`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
  and fit checks warn about tempered objectives and about parameters a
  zero lambda leaves without data. With CPUE switched on, non-integer or
  non-positive CPUE indices are now an error; previously those rows were
  silently left out of the likelihood.
- 2026/10/26
  ([\#147](https://github.com/N-DucharmeBarth-NOAA/opal/issues/147), [PR
  \#149](https://github.com/N-DucharmeBarth-NOAA/opal/pull/149)): Length
  and weight composition observations can use row-specific, uneven bin
  schemes, supplied in long format or as a list of wide tables. Only
  model predictions are rebinned. Tail accumulation remains the default;
  truncation is optional. Misaligned length edges require an explicit
  override because proportional-overlap rebinning assumes uniform
  density within model bins. Composition residuals retain input
  ordering, and plots now show bin extents in length or weight units
  with an optional density scale. Existing grids, tail aggregation,
  objectives, and fitted-model reports remain compatible; this feature
  does not change the scientific model version.
- 2026/10/26 ([PR
  \#148](https://github.com/N-DucharmeBarth-NOAA/opal/pull/148)): Add
  optional age-based selectivity. The new data element `sel_basis_f` (1
  = length, 2 = age, one per fishery) evaluates the logistic,
  double-normal or double Richards curve directly on age, using the same
  `par_sel` parameters and map, so age-based selectivity can be
  estimated and mirrored.
  [`get_selectivity()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_selectivity.md)
  gains an `age_a` argument.
  [`convert_ss3_selex_to_rtmb()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/convert_ss3_selex_to_rtmb.md)
  and
  [`convert_rtmb_selex_to_ss3()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/convert_rtmb_selex_to_ss3.md)
  gain `basis` and `sel_ages` arguments to convert SS3 `age_selex`
  patterns 12 and 20. Without `sel_basis_f`, every fishery stays
  length-based and existing models give identical results.
  `sel_fa_external` still takes precedence.
- 2026/10/16
  ([89d97c0](https://github.com/N-DucharmeBarth-NOAA/opal/commit/89d97c0),
  [PR \#148](https://github.com/N-DucharmeBarth-NOAA/opal/pull/148)):
  New Indian Ocean yellowfin case study (simulated data, converted from
  the IATTC team’s Stock Synthesis model): bundled data `io_yft_data`,
  `io_yft_parameters`, `io_yft_map` and `io_yft_reference`, stored fits
  in `inst/extdata/`, and two articles: “Comparing opal with Stock
  Synthesis” and “Length- or age-based selectivity”, which fits the
  example with age-based selectivity started from SS3’s `age_selex`
  parameters. Both articles read outputs precomputed by
  `data-raw/generate-io-yft-vignette-cache.R`, so they render in
  seconds.
- 2026/10/15 ([PR
  \#143](https://github.com/N-DucharmeBarth-NOAA/opal/pull/143)): Fix
  fit validation for random-effect models by calculating the marginal
  Hessian with [`optimHess()`](https://rdrr.io/r/stats/optim.html)
  instead of calling RTMB’s unsupported exact Hessian. Converged,
  biologically valid random-effect fits can now pass validation and
  proceed to grid sampling. Diagnostic version v3 invalidates old checks
  and grid checkpoints; rerun
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  on existing v5 objects. This diagnostic fix does not change model
  objectives or fitted estimates.
- 2026/10/15
  ([d65126f](https://github.com/N-DucharmeBarth-NOAA/opal/commit/d65126f),
  [PR \#143](https://github.com/N-DucharmeBarth-NOAA/opal/pull/143)):
  Quantify the existing seasonal CPUE correction in reproducible paired
  simulations: maximum prediction changes at fixed parameters are 8.24%
  and 12.28%, and refitted B0 changes are +4.99% and +11.71%, for the
  specified two- and four-season examples. These are illustrative, not
  real-stock impact estimates or general correction factors.
  Full-coverage examples fail under the legacy indexing but evaluate
  under v5. The single-season control is unchanged, and all bundled
  stock inputs use one season. See the seasonal CPUE impact article for
  observation coverage, diagnostics, and instructions for rebuilding and
  refitting saved contract-v4-or-earlier assessments.
- 2026/10/13
  ([e1fbdbd](https://github.com/N-DucharmeBarth-NOAA/opal/commit/e1fbdbd78eeebff20b0a13e55cb3c8e8148408cc),
  [PR \#141](https://github.com/N-DucharmeBarth-NOAA/opal/pull/141)):
  Add optional SS3 GrowthModel 3 cumulative age-specific K multipliers
  and plus-group length adjustment, credited to Stock Synthesis (Methot
  and Wetzel 2013). Existing model configurations retain their exact
  growth calculation and numerical contract.

## opal 0.1.0

This release makes the staged `opal_obj` workflow the primary way to run
an assessment, from configuration and fitting through MCMC, diagnostics,
projections and saved results. It also adds posterior and fit-checking
tools. Scientific contract v5 changes CPUE predictions when
`n_season > 1`, so saved models from earlier contracts must be rebuilt.

- 2026/09/29
  ([0ea5022](https://github.com/N-DucharmeBarth-NOAA/opal/commit/0ea50229de2a576f7a139c39f9c46f73022c3a9f)):
  Add biological fit and posterior checks with versioned validation
  records, posterior report summaries, OSA residuals and dataset-level
  SDNR plots, composition and prior–posterior plots, objective profiles,
  resumable model grids, balanced posterior selection, and deterministic
  equilibrium MSY summaries. Include a simulated posterior and an
  assessment-tools tutorial. OSA covers lognormal indices and
  multinomial, Dirichlet, and Dirichlet–multinomial length and weight
  compositions, including latent-state integration.
  Dirichlet–multinomial OSA uses sequential beta-binomial densities;
  ordinary fitting and simulation retain the existing density
  implementation. Fix seasonal CPUE indexing, boundary diagnostics,
  invalid prior handling, and figure units. Scientific contract v5
  changes CPUE predictions when `n_season > 1`; the single-season
  Opakapaka reference is numerically unchanged. Earlier saved model
  contracts require rebuilding under the new contract. Projection
  behaviour, selectivity time blocks, and close-kin components are
  outside this change.

- 2026/09/29
  ([fba96ea](https://github.com/N-DucharmeBarth-NOAA/opal/commit/fba96ea2968f6d3016d78bb44b55c862e3a2ee57)):
  Make assessment objects the primary documentation workflow, add a
  runnable projection vignette, organise the function reference, and
  publish a separately labelled development pkgdown site with
  internal-link checks. Model numerics and function interfaces are
  unchanged.

- 2026/09/29
  ([3475a2e](https://github.com/N-DucharmeBarth-NOAA/opal/commit/3475a2ea09640ee10d8a9477b44d6227bf61a2db)):
  Expand tests for projection uncertainty, recruitment forecasts,
  selectivity, parameter diagnostics, and bundled data access. Tighten
  optimiser stopping tolerances in the Quickstart and projection
  examples while retaining the existing fit-check thresholds. Package
  model calculations are unchanged.

- 2026/09/29
  ([17ae7a6](https://github.com/N-DucharmeBarth-NOAA/opal/commit/17ae7a69e5c8450c1dd5691560dd01048708e9f4)):
  Introduce the staged `opal_obj` workflow: configuration, two-pass
  fitting, MCMC, diagnostics, direct plots, projections with source
  identities, and portable
  [`opal_save()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)/[`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
  persistence. Preserve legacy fit construction and migrate saved fits
  with objective verification. Configuration changes invalidate
  dependent results; metadata updates and same-target refits preserve
  compatible samples. Model numerics and scientific contract v4 are
  unchanged.

## opal 0.0.4

- 2026/09/22
  ([2ae7722](https://github.com/N-DucharmeBarth-NOAA/opal/commit/2ae772291b8d3deae5b3f25f172a99124d149091)):
  Use portable integrity in the bundled-fit examples so they run across
  R versions while retaining strict model compatibility and objective
  checks. Build the package website on pull requests to `dev` as well as
  `main`. Model numerics are unchanged.
- 2026/09/22
  ([06f0d7c](https://github.com/N-DucharmeBarth-NOAA/opal/commit/06f0d7ce2cc1c868fe4873b289f244a78a69a451)):
  Constrain and penalise initial seasonal survival before seasonal
  compounding when fisheries overlap, and protect equilibrium
  recruitment from becoming negative under excessive initial fishing.
  The initialisation penalty is included in the model objective and
  reported as `lp_init_penalty`. Safely positive equilibria are
  unchanged. Previously saved fits use the earlier scientific model
  contract; the current contract is v4.
- 2026/09/16
  ([c5dcdf1](https://github.com/N-DucharmeBarth-NOAA/opal/commit/c5dcdf1025e4be1647b4a0a9c200e4221df5691c)):
  Dirichlet-multinomial composition preparation now preserves half-up
  rounded effective sample sizes with largest-remainder integer counts.
  Existing saved fits use the previous scientific model contract.
- 2026/09/16
  ([bac7a99](https://github.com/N-DucharmeBarth-NOAA/opal/commit/bac7a99dd2f1a416cfca6d1d14991c3167b4e5c5)):
  Fished equilibrium initialization now uses the same seasonal
  harvest-fraction survival convention as the population dynamics,
  eliminating drift for partial selectivity.

# Assessment diagnostics and sensitivity analyses

This guide demonstrates biological checks, one-step-ahead (OSA)
residuals, posterior summaries, parameter profiles, model grids, and
equilibrium reference points. Each analysis retains its settings and
source identity in an `opal_obj`. Changing its scientific configuration
clears dependent analyses. Saving and reading the object preserves the
results.

The diagnostic design follows the [SBT assessment
examples](https://www.quantifish.co.nz/sbt/articles/sbt.html). The
combined SDNR figure places each dataset on a separate row and compares
its OSA residual dispersion with a reference value of one.

## The dataset-level OSA figure

Start with the bundled Opakapaka optimum. Reading it does not optimise
or sample. The [fit-review
article](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/opakapaka-fit-review.md)
reviews its fit checks. An observation diagnostic can be inspected even
when a fit check fails.

``` r

library(opal)
opaka <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds", package = "opal"))
opaka <- opal_osa(opaka, seed = 123)
```

``` r

plot_osa_sdnr(opaka)
```

![](assessment-tools_files/figure-html/fig-opaka-sdnr-1.png)

Figure 1: Opakapaka OSA residual SDNR by dataset. The dashed line is
one, and the horizontal intervals are approximate 95% intervals.
Parameters, including estimated recruitment deviations, are held at
their fitted values in this fixed-effects model.

``` r

knitr::kable(opal_derived(opaka, "osa")$summary[,
  c("dataset", "family", "n", "sdnr", "lower", "upper", "excluded", "failures")], digits = 3)
```

| dataset | family      |    n |  sdnr | lower | upper | excluded | failures |
|:--------|:------------|-----:|------:|------:|------:|---------:|---------:|
| CPUE 1  | lognormal   |   75 | 0.212 | 0.183 | 0.253 |        0 |        0 |
| CPUE 2  | lognormal   |    7 | 0.158 | 0.102 | 0.348 |        0 |        0 |
| LF 1    | multinomial | 1103 | 1.047 | 1.005 | 1.092 |      172 |        0 |
| LF 3    | multinomial |   94 | 1.313 | 1.148 | 1.533 |       25 |        0 |

SDNR is the standard deviation of normalised OSA residuals. Values above
one indicate more residual variation than expected under the fitted
observation model; values below one indicate less. This example has
relatively small CPUE SDNRs and a larger research-fleet composition
SDNR. These are prompts to examine variance assumptions, weighting, and
model flexibility. They are not automatic instructions to reweight the
data. The chi-squared intervals assume independent normal residuals with
known model parameters, so fitted-parameter effects make them
approximate.

Each CPUE index has its own row, even when several indices use the same
fishery. Length and weight compositions are grouped by fishery. Inspect
time patterns and normal quantiles as well as SDNR:

``` r

plot_osa_residuals(opaka, type = "qq")
```

![](assessment-tools_files/figure-html/fig-osa-qq-1.png)

Figure 2: Normal quantile plots for the same OSA residuals.

### Likelihood and conditioning conventions

| Observation likelihood | Conditional distribution used by OSA |
|----|----|
| Lognormal CPUE | Normal distribution of log CPUE, with the fitted total log-scale SD |
| Multinomial composition | Sequential binomial distributions |
| Dirichlet composition | Sequential beta distributions |
| Dirichlet–multinomial composition | Sequential beta-binomial distributions |

All three composition likelihoods work for both length and weight data.
The calculation uses the prepared observations, fitted probabilities,
effective sample sizes, and concentration parameters. It introduces no
extra pseudocounts. Multinomial counts are rounded to whole numbers for
the residuals only. Discrete residuals randomise within the observed
count’s probability mass; an explicit seed makes them reproducible
without changing the caller’s random-number state.

For fixed-effect models, residuals condition on the fitted parameters.
When the model declares random effects through `opal_obj(random = ...)`,
Opal uses RTMB’s sequential, Laplace-based integration of those latent
states. Other observation streams remain observed while each stream is
processed. This distinction matters for recruitment deviations:
estimated fixed effects and integrated random effects are different
diagnostic targets.

Within a stream, input order defines observation order, followed by
ascending composition bin. The final bin is constrained and has no
residual. Removed fisheries, zero sample sizes, exhausted counts, and
any numerical failures remain in `opal_derived(x, "osa")$residuals` with
`include = FALSE` and an explicit `reason`; filter on `include` for the
rows that have a residual. Failed residuals are reported in the summary;
they must not be mistaken for a successful check. Catch is conditioned
on, rather than modelled with an observation likelihood, so its
reconstruction differences are not OSA residuals. Recruitment priors are
also outside this observation diagnostic.

## A small, reproducible assessment

The remaining examples use simulated data for two fisheries, 12 years,
and two seasons.
[`opal_example_inputs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_example_inputs.md)
supplies CPUE and both composition streams; its `family` argument
selects any of the three composition distributions. Three parameters are
estimated, and biology and recruitment deviations are fixed. This is a
software tutorial, not an assessment of a real stock.

``` r

inputs <- opal_example_inputs("multinomial", seed = 712)
assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
assessment <- opal_fit(assessment)
summary(assessment)
```

    <opal_obj> fitted
    Engine: 0.2.0 (opal_model_contract_v6)
    Active parameters: 3
    Objective: 240.3783
    Largest gradient: 8.7e-05
    Fit check: passed  | MCMC check: not run 

`cpue_data$ts` is a one-based, flattened year/season index:
`(year_index - 1) * n_season + season_index`. The first year’s seasons
are 1 and 2; the second year’s seasons are 3 and 4. Composition years
are model-year indices because their predictions use catch accumulated
over that year. `data$years` gives display labels. Biological vectors
are at age unless the model explicitly supplies length-based biology;
weight and spawning-output units must be consistent with the supplied
inputs. `catch_units_f` distinguishes weight from numbers. Use
`plot_catch(weight_units = ...)` and
`plot_biomass_spawning(units = ..., scale = ...)` for explicit display
units.

### Biological acceptance

``` r

opal_diagnose(assessment)
```

    $passes
    [1] TRUE

    $checks
         initial_equilibrium          harvest_penalty               population
                        TRUE                     TRUE                     TRUE
                   mortality                 maturity       spawning_potential
                        TRUE                     TRUE                     TRUE
                      weight              selectivity                steepness
                        TRUE                     TRUE                     TRUE
                 recruitment          spawning_output                  harvest
                        TRUE                     TRUE                     TRUE
                   depletion catch_observations_valid     catch_reconstruction
                        TRUE                     TRUE                     TRUE

    $warnings
    character(0)

    $invalid_catch
    [1] fleet  year   season step   value  kind
    <0 rows> (or 0-length row.names)

    $metrics
    $metrics$initial_penalty
    [1] 0

    $metrics$total_penalty
    [1] 0

    $metrics$max_harvest
    [1] 0.007761013

    $metrics$max_relative_catch_error
    [1] 5.636472e-11

A passing fit requires convergence, the gradient and Hessian checks,
parameter bounds, and biological feasibility. The latter includes
initial-equilibrium and harvest penalties, abundance, mortality,
maturity, spawning potential, harvest fractions, catch reconstruction,
and depletion. Positive continuation keeps an invalid trial state
numerically evaluable; a positive penalty does not establish a valid
equilibrium.

Posterior checking evaluates **every retained joint draw**, including
its bounds and draw-specific biology, in addition to R-hat, ESS,
divergences, and tree depth. R-hat and ESS are judged for the parameters
and for spawning biomass and both depletions at every time step: R-hat
at most 1.01 and ESS at least 400 by default. Failures retain their
chain, iteration, and reason. Marginal draws that omit random effects
cannot pass the full biological posterior check. Old validation records
become stale when the validation contract changes.

### Observation-specific composition bins

Each composition observation may have its own contiguous bins. Supply
long data with `bin_lower`, `bin_upper`, and `count`, or a list of wide
tables whose bin column names are lower edges (with `lf_upper_edge` or
`wf_upper_edge` for their final upper edges). Counts stay in their
observed bins; fixed matrices map model predictions to each distinct
scheme.

For example, these illustrative observations use coarse bins in the
first year and the native length bins in the second year, for one
fishery:

``` r

coarse_lf <- data.frame(
  fishery = 1L,
  year = c(2001L, 2001L, 2002L, 2002L, 2002L),
  month = 1L,
  ts = c(1L, 1L, 2L, 2L, 2L),
  bin_lower = c(20, 60, 20, 40, 60),
  bin_upper = c(60, 80, 40, 60, 80),
  count = c(85, 35, 20, 60, 40)
)
coarse_data <- prep_lf_data(inputs$data, coarse_lf, lf_tails = "accumulate")
coarse_fit <- opal_fit(opal_obj(coarse_data, inputs$parameters, inputs$map))
plot_composition(coarse_fit, type = "lf", scale = "auto")
```

![](assessment-tools_files/figure-html/mixed-composition-bins-1.png)

The default `"accumulate"` treats the first and last observed bins as
minus and plus groups. Use `"truncate"` only when fish outside the
observed range were left out of the data, for example because they were
not sampled reliably; predictions are then conditional on that range.
Such fish must not be in the data: with `lf_minbin` or `lf_maxbin`,
their counts would be added to the end bins but not to the prediction,
and
[`prep_lf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_lf_data.md)
warns. The plot uses density for unequal bin widths, dividing each
proportion by its bin width. Choose `scale = "proportion"` to display
bin probabilities instead.

Length edges must coincide with model length edges within `lf_edge_tol`.
Otherwise preparation stops: check lower-edge labels and units, or use a
finer model grid. `lf_allow_misaligned = TRUE` permits
proportional-overlap splits with a warning. Changing the model grid also
changes the `mean(len_mid)`/`sd(len_mid)` selectivity scaling, so
`par_sel` values are not transferable between grids. Weight edges
generally do not align after the length–weight conversion, and
overlap-based rebinning remains allowed.

### Other composition distributions

These examples fit both composition streams for each likelihood, then
collect the same SDNR statistic. The seed controls independent simulated
observations and residual randomisation; results need not be identical
across distributions.

``` r

family_diagnostics <- lapply(c("multinomial", "Dirichlet", "Dirichlet-multinomial"), function(family) {
  z <- opal_example_inputs(family)
  fit <- opal_fit(opal_obj(z$data, z$parameters, z$map))
  fit <- opal_osa(fit)
  out <- opal_derived(fit, "osa")$summary
  out$composition_family <- family
  out
})
knitr::kable(do.call(rbind, family_diagnostics)[,
  c("composition_family", "dataset", "n", "sdnr", "failures")], digits = 3)
```

| composition_family    | dataset |   n |  sdnr | failures |
|:----------------------|:--------|----:|------:|---------:|
| multinomial           | CPUE 1  |  24 | 0.898 |        0 |
| multinomial           | CPUE 2  |  24 | 1.062 |        0 |
| multinomial           | LF 1    |  24 | 0.734 |        0 |
| multinomial           | LF 2    |  24 | 0.926 |        0 |
| multinomial           | WF 1    |  24 | 1.239 |        0 |
| multinomial           | WF 2    |  24 | 0.935 |        0 |
| Dirichlet             | CPUE 1  |  24 | 0.895 |        0 |
| Dirichlet             | CPUE 2  |  24 | 1.064 |        0 |
| Dirichlet             | LF 1    |  24 | 0.641 |        0 |
| Dirichlet             | LF 2    |  24 | 0.827 |        0 |
| Dirichlet             | WF 1    |  24 | 1.141 |        0 |
| Dirichlet             | WF 2    |  24 | 0.774 |        0 |
| Dirichlet-multinomial | CPUE 1  |  24 | 0.898 |        0 |
| Dirichlet-multinomial | CPUE 2  |  24 | 1.062 |        0 |
| Dirichlet-multinomial | LF 1    |  24 | 0.864 |        0 |
| Dirichlet-multinomial | LF 2    |  24 | 0.944 |        0 |
| Dirichlet-multinomial | WF 1    |  24 | 0.998 |        0 |
| Dirichlet-multinomial | WF 2    |  24 | 1.001 |        0 |

``` r

plot_composition(assessment, type = "lf", fishery = 1)
```

![](assessment-tools_files/figure-html/fig-composition-fit-1.png)

Figure 3: Observed length-composition proportions and fitted
probabilities for the first fishery in the simulated example.

### Likelihood lambdas

SS3 control files often weight likelihood components with lambdas, or
switch a fleet’s data off with a lambda of 0. opal does the same through
`data$lambdas`, a list whose entries all default to 1:

- `cpue`: one value, or one per index;
- `lf` and `wf`: one value, or one per fleet (a fleet that mixes bin
  schemes still has a single lambda);
- `rec`, `init_rec`, `prior` and `penalty`: one value each.

To drop the length compositions of fishery 2 from the simulated
assessment:

``` r

lf_lambda <- rep(1, inputs$data$n_fishery)
lf_lambda[2] <- 0
weighted <- opal_update(assessment, lambdas = list(lf = lf_lambda))
report <- opal_report(opal_build(weighted))
terms <- c("lp_prior", "lp_penalty", "lp_rec", "lp_init_rec",
           "lp_cpue", "lp_lf", "lp_wf")
data.frame(raw = vapply(report[terms], sum, numeric(1)),
           weighted = vapply(report[paste0(terms, "_w")], sum, numeric(1)))
```

                         raw     weighted
    lp_prior     -0.28503427  -0.28503427
    lp_penalty    0.00000000   0.00000000
    lp_rec        0.03177362   0.03177362
    lp_init_rec   0.00000000   0.00000000
    lp_cpue     -32.14982164 -32.14982164
    lp_lf       129.36440295  63.74266535
    lp_wf       143.56411922 143.56411922

The report keeps the raw terms (`lp_lf` and the rest) and adds the
weighted terms (`lp_lf_w` and the rest) and the resolved `lambdas`.
`opal_update(lambdas = ...)` clears any fit, because the objective has
changed. `removal_switch_f` is the broader switch: it removes a fleet’s
length and weight compositions together, whereas `lf` and `wf` lambdas
act on one data type each.

Priors can be switched off too. The `prior` lambda scales the whole
prior term, and
[`opal_set_prior_lambda()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_set_prior_lambda.md)
sets a lambda for one prior block or for a single element of it, such as
one `par_sel` cell. SS3 only evaluates priors on estimated parameters;
`data$lambdas$prior_mapped_only <- TRUE` does the same by dropping prior
terms for elements the map fixes. It changes the reported prior and
objective, not the estimates. The model function cannot see the map, so
the flag only applies when the model is built from an `opal_obj`;
[`opal_model()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_model.md)
warns if it is set on a model built directly with `RTMB::MakeADFun()`.

Lambdas other than 0 and 1 temper the objective.
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
warns that the posterior is tempered, and
[`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md)
warns that the residuals are affected. OSA rows from a fleet with a
lambda of 0 are kept, with the reason `"lambda = 0"`. A fit check warns
when a lambda of 0 leaves an estimated parameter without data, for
example an index’s catchability. Lambdas cannot change between
estimation phases, and opal has no automatic data weighting. The Indian
Ocean yellowfin article
([`vignette("io-yft-ss3-comparison", package = "opal")`](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/io-yft-ss3-comparison.md))
uses lambdas to match an SS3 configuration.

## Posterior analysis

The bundled simulated posterior was generated with four chains, 1,000
warm-up iterations, and 1,000 retained iterations per chain. Its
generation script is `data-raw/generate-assessment-example.R`. That
script requires both fit and MCMC checks to pass before saving. Website
builds read the result instead of sampling. To reproduce it yourself:

``` r

assessment <- opal_mcmc(assessment, seed = 927, chains = 4, cores = 1,
                       num_warmup = 1000, num_samples = 1000)
assessment <- opal_check(assessment, "mcmc")
opal_save(assessment, "simulated-assessment.rds")
```

``` r

sampled <- opal_read(system.file("extdata", "assessment_example.rds", package = "opal"))
# Refresh diagnostics under the current validation version without resampling.
sampled <- opal_check(sampled, "fit")
sampled <- opal_check(sampled, "mcmc")
summary(sampled)
```

    <opal_obj> sampled
    Engine: 0.2.0 (opal_model_contract_v6)
    Active parameters: 3
    Objective: 240.3783
    Largest gradient: 8.7e-05
    Fit check: passed  | MCMC check: passed
    MCMC: 4 chains; 1000 retained iterations
    Smallest effective sample size: 2585 ('log_B0'), limit 400
    Largest R-hat: 1.002 ('log_cpue_q[2]'), limit 1.01
    Divergences: 0; iterations at the largest tree depth: 0

``` r

knitr::kable(sampled$validation$mcmc$metrics$parameters, digits = 3)
```

| variable        |  rhat | ess_bulk | ess_tail |
|:----------------|------:|---------:|---------:|
| log_B0          | 1.001 | 3129.214 | 2585.671 |
| log_cpue_q\[1\] | 1.001 | 3942.172 | 2831.586 |
| log_cpue_q\[2\] | 1.001 | 3838.756 | 3207.407 |

``` r

sampled$validation$mcmc$metrics$biology[c("passes", "checked", "scope")]
```

    $passes
    [1] TRUE

    $checked
    [1] 4000

    $scope
    [1] "all retained joint draws"

Summaries use each draw’s own model report and preserve the selected
chain and iteration identifiers. Non-finite values stop the calculation
rather than being silently removed. Running summaries does not turn an
unchecked posterior into an accepted one.

``` r

sampled <- opal_posterior(sampled,
  quantities = c("B0", "spawning_biomass_y", "static_depletion_y"))
posterior <- opal_derived(sampled, "posterior")
knitr::kable(posterior$parameters, digits = 3)
```

| quantity  | element |   mean |    sd | q0.025 | q0.500 | q0.975 | parameter       |
|:----------|--------:|-------:|------:|-------:|-------:|-------:|:----------------|
| parameter |       1 | 11.474 | 0.288 | 10.926 | 11.471 | 12.046 | log_B0          |
| parameter |       2 | -0.235 | 0.026 | -0.286 | -0.235 | -0.185 | log_cpue_q\[1\] |
| parameter |       3 |  0.176 | 0.026 |  0.125 |  0.176 |  0.227 | log_cpue_q\[2\] |

``` r

depletion <- subset(posterior$reports, quantity == "static_depletion_y")
depletion$year <- c(sampled$data$years, sampled$data$last_yr + 1)
ggplot2::ggplot(depletion, ggplot2::aes(x = year, y = q0.500)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = q0.025, ymax = q0.975), alpha = 0.2) +
  ggplot2::geom_line() + ggplot2::labs(x = "Year", y = "Spawning output / unfished output") +
  ggplot2::theme_bw()
```

![](assessment-tools_files/figure-html/fig-posterior-depletion-1.png)

Figure 4: Median and 95% posterior intervals for simulated depletion.
These intervals are conditional on the model’s fixed biology and
recruitment deviations.

``` r

plot_prior_posterior(sampled)
```

![](assessment-tools_files/figure-html/fig-prior-posterior-1.png)

Figure 5: Specified log-spawning-output prior and the simulated
example’s posterior. Densities are on the stored parameter scale.

The plotted prior is its specified, untruncated density; bounds may
further restrict the target. Shared-map parameters with multiple prior
contributions are omitted with a warning rather than displayed as a
misleading single prior. SparseNUTS diagnostics can use
`opal_as_tmbfit(sampled)` for additional chain plots.

## Comparing fits and parameter positions

[`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
tabulates fits of the same model side by side, one row per fit (or per
fit and phase), for example from different starts, phase plans or
settings.
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md)
converts between opal’s printed parameter names (e.g. `par_sel[2]`, the
second *estimated* selectivity parameter) and array notation
(e.g. `par_sel[1, 2]`); which array element(s) a printed name refers to
depends on the map, and
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md)
returns them, which helps when reading gradients, the Hessian or
correlated-parameter pairs. See the function reference for their
arguments.

## Profiles and model grids

[`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md)
fixes a parameter value and re-optimises the remaining active parameters
in a single phase: the assessment’s phase plan is not used, and each
conditional fit starts from the fitted values. It profiles the
**penalised objective**, including priors, unless those terms are
absent. Do not interpret it automatically as a likelihood-ratio
confidence interval. Inspect the saved convergence, gradient, biological
checks, and component contributions for every point.

``` r

centre <- assessment$fit$parameters$log_B0
assessment <- opal_profile(assessment, "log_B0", centre + seq(-0.5, 0.5, length.out = 9))
knitr::kable(opal_derived(assessment, "profile")$table, digits = 3)
```

|  value | objective | delta | max_gradient | max_gradient_kkt | passes | error |
|-------:|----------:|------:|-------------:|-----------------:|:-------|:------|
| 10.960 |   241.965 | 1.586 |            0 |                0 | TRUE   | NA    |
| 11.085 |   241.251 | 0.873 |            0 |                0 | TRUE   | NA    |
| 11.210 |   240.759 | 0.381 |            0 |                0 | TRUE   | NA    |
| 11.335 |   240.472 | 0.094 |            0 |                0 | TRUE   | NA    |
| 11.460 |   240.378 | 0.000 |            0 |                0 | TRUE   | NA    |
| 11.585 |   240.470 | 0.091 |            0 |                0 | TRUE   | NA    |
| 11.710 |   240.740 | 0.362 |            0 |                0 | TRUE   | NA    |
| 11.835 |   241.186 | 0.807 |            0 |                0 | TRUE   | NA    |
| 11.960 |   241.803 | 1.425 |            0 |                0 | TRUE   | NA    |

``` r

plot_opal_profile(assessment)
```

![](assessment-tools_files/figure-html/profile-example-1.png)

A grid makes alternative assumptions explicit. Checkpoints are reusable
only when the scientific target, starting state, fitting controls, and
validation contract match. Failed scenarios remain in the result.

``` r

higher_mortality <- inputs$data
higher_mortality$M <- rep(0.35, inputs$data$n_age)
grid <- opal_grid(opal_obj(inputs$data, inputs$parameters, inputs$map),
  scenarios = list(base = list(), higher_M = list(data = higher_mortality)))
knitr::kable(grid$summary, digits = 3)
```

| model    | objective | passes | reused | error |
|:---------|----------:|:-------|:-------|:------|
| base     |   240.378 | TRUE   | FALSE  | NA    |
| higher_M |   257.592 | TRUE   | FALSE  | NA    |

For a larger analysis, supply `directory = "sensitivity-checkpoints"`.
Sampling and balanced model selection are explicit subsequent steps:

``` r

grid <- opal_grid_mcmc(grid, seed = 927, chains = 4, cores = 4,
                       num_warmup = 1000, num_samples = 1000)
selection <- opal_grid_draws(grid, n_per_model = 400, seed = 123)
```

Balanced selection requires a current passing posterior check for
**every** grid member. It samples without replacement, balances chains,
and attaches equal model weights. Equal model weights are a scientific
assumption, not a conclusion from comparing the fitted objectives.

## Equilibrium reference points

[`opal_msy()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_msy.md)
calculates deterministic equilibrium yield using a stated fleet
allocation, fixed reference-year selectivity, and Beverton–Holt
recruitment. Here the fleets receive equal harvest-intensity weights.
This calculation is independent of the projection engine.

``` r

assessment <- opal_msy(assessment, fleet_weights = c(0.5, 0.5))
knitr::kable(opal_derived(assessment, "msy")$draws, digits = 3)
```

| iteration | chain | draw | msy | b_msy | r_msy | u_msy | depletion_msy | terminal_b_bmsy | at_upper_bound | resolved |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|:---|
| NA | NA | 1 | 2123.885 | 27020.91 | 3509.763 | 0.16 | 0.285 | 3.329 | FALSE | TRUE |

`u_msy` is a scalar **seasonal harvest intensity**, not an instantaneous
annual fishing mortality. Fleet/age harvest fractions are
`u * fleet_weight[f] * selectivity[f,a]`. Yield uses model weight units,
while `b_msy` uses model spawning-output units. The engine matches the
historical seasonal survival and plus-group convention and solves
equilibrium recruitment without recruitment deviations or positive
continuation. Upper-bound maxima are flagged as unresolved.

``` r

# Deliberately small, balanced subset for a quick tutorial calculation.
selected <- unlist(lapply(0:3, function(chain) chain * 1000 + seq(1, 901, by = 100)))
sampled <- opal_msy(sampled, fleet_weights = c(0.5, 0.5),
                    uncertainty = "mcmc", draws = selected)
msy <- opal_derived(sampled, "msy")
knitr::kable(head(msy$draws), digits = 3)
```

|  | iteration | chain | draw | msy | b_msy | r_msy | u_msy | depletion_msy | terminal_b_bmsy | at_upper_bound | resolved |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|:---|
| 1 | 1001 | 1 | 1 | 2024.527 | 25756.85 | 3345.572 | 0.16 | 0.285 | 3.320 | FALSE | TRUE |
| 101 | 1101 | 1 | 101 | 2019.004 | 25686.58 | 3336.445 | 0.16 | 0.285 | 3.319 | FALSE | TRUE |
| 201 | 1201 | 1 | 201 | 2545.514 | 32385.04 | 4206.512 | 0.16 | 0.285 | 3.359 | FALSE | TRUE |
| 301 | 1301 | 1 | 301 | 2303.533 | 29306.47 | 3806.635 | 0.16 | 0.285 | 3.343 | FALSE | TRUE |
| 401 | 1401 | 1 | 401 | 1980.655 | 25198.68 | 3273.071 | 0.16 | 0.285 | 3.316 | FALSE | TRUE |
| 501 | 1501 | 1 | 501 | 4072.951 | 51817.71 | 6730.634 | 0.16 | 0.285 | 3.416 | FALSE | TRUE |

``` r

msy$probability_below_bmsy
```

    [1] 0

Every selected draw supplies its own biology. This 40-draw result
demonstrates the calculation; use an appropriately sized posterior
analysis for inference. These reference points are conditional on the
fleet mix, selectivity, biology, and deterministic recruitment
assumptions. They are not stochastic MSY or management advice.

Projection development, estimated selectivity time blocks, and close-kin
components are outside the scope of this tutorial and feature addition.

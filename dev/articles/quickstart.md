# Quickstart Guide

This guide fits a fixed-effects assessment for ’opakapaka
(*Pristipomoides filamentosus*) using the bundled data. It uses the same
age convention and selectivity parameterisation as its Stock Synthesis 3
(SS3) reference model.

One portable S3 class, `opal_obj`, holds the assessment from
configuration through fitting, sampling, and reporting. Its lifecycle
stage and diagnostic status are separate: a fitted object can still fail
its convergence checks. RTMB objectives live outside the saved object
and are rebuilt when needed.

## Load the model inputs

The package includes a model-input builder so this vignette and the
stored example fit use the same data preparation and fixed-effects
configuration.

``` r

library(opal)

inputs <- opaka_quickstart_inputs()
```

The input builder loads the bundled opakapaka catch, CPUE, and
length-composition data; uses biological ages 0–43 to align with SS3;
applies the SS3 recruitment bias ramps; and prepares multinomial length
compositions for the commercial and research fleets. It fixes
life-history parameters at their SS3 values and estimates biomass scale,
CPUE catchability, recruitment deviations, initial age structure, and
selectivity for fleets with length data.

``` r

data.frame(
  quantity = c("Years", "Ages", "Fisheries", "Length-composition samples"),
  value = c(
    inputs$data$n_year,
    inputs$data$n_age,
    inputs$data$n_fishery,
    length(inputs$data$lf_year)
  )
)
#>                     quantity value
#> 1                      Years    75
#> 2                       Ages    44
#> 3                  Fisheries     3
#> 4 Length-composition samples    82
```

## Fit the model

Create the assessment, then optimise twice using the existing Opal
defaults. The optimiser can return convergence code zero while the
maximum gradient still exceeds the default tolerance of `0.001`, and
where it stops depends on rounding, so it can differ between computers.
`newton_steps` continues from the second pass with up to five Newton
steps, which use the model’s exact Hessian, stay inside the bounds and
never raise the objective. The wrapper resolves bounds, stores both
optimiser passes and the Newton steps, and checks the final fit. It
retains results and warns if the checks fail.

``` r

fit <- opal_obj(
  data = inputs$data,
  parameters = inputs$parameters,
  map = inputs$map,
  metadata = list(stock = "Opakapaka", model = "Fixed-effects quickstart")
)
fit <- opal_fit(fit, newton_steps = 5L)
fit
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Objective: 1832.412 
#> Largest gradient: 7.3e-12 
#> Fit check: passed  | MCMC check: not run
fit$validation$fit
#> $passes
#> [1] TRUE
#> 
#> $metrics
#> $metrics$convergence
#> [1] 0
#> 
#> $metrics$max_gradient
#> [1] 7.327638e-12
#> 
#> $metrics$max_gradient_kkt
#> [1] 7.327638e-12
#> 
#> $metrics$kkt_masked
#> character(0)
#> 
#> $metrics$at_bounds
#> [1] parameter   value       bound       bound_value gradient    label      
#> <0 rows> (or 0-length row.names)
#> 
#> $metrics$positive_hessian
#> [1] TRUE
#> 
#> $metrics$positive_hessian_full
#> [1] TRUE
#> 
#> $metrics$inside_bounds
#> [1] TRUE
#> 
#> $metrics$valid_population
#> [1] TRUE
#> 
#> $metrics$lambda_identifiability
#> character(0)
#> 
#> $metrics$biology
#> $metrics$biology$passes
#> [1] TRUE
#> 
#> $metrics$biology$checks
#>      initial_equilibrium          harvest_penalty               population 
#>                     TRUE                     TRUE                     TRUE 
#>                mortality                 maturity       spawning_potential 
#>                     TRUE                     TRUE                     TRUE 
#>                   weight              selectivity                steepness 
#>                     TRUE                     TRUE                     TRUE 
#>              recruitment          spawning_output                  harvest 
#>                     TRUE                     TRUE                     TRUE 
#>                depletion catch_observations_valid     catch_reconstruction 
#>                     TRUE                     TRUE                     TRUE 
#> 
#> $metrics$biology$warnings
#> character(0)
#> 
#> $metrics$biology$invalid_catch
#> [1] fleet  year   season step   value  kind  
#> <0 rows> (or 0-length row.names)
#> 
#> $metrics$biology$metrics
#> $metrics$biology$metrics$initial_penalty
#> [1] 0
#> 
#> $metrics$biology$metrics$total_penalty
#> [1] 0
#> 
#> $metrics$biology$metrics$max_harvest
#> [1] 0.09746108
#> 
#> $metrics$biology$metrics$max_relative_catch_error
#> [1] 6.704799e-10
#> 
#> 
#> 
#> $metrics$status
#> [1] "converged"
#> 
#> 
#> $error
#> NULL
#> 
#> $identity
#> $identity$target
#> [1] "4a15974a5e3249bec7a4cb05de5b363e"
#> 
#> $identity$fit
#> [1] "b77459af55613d533bb83e3e6b1a97d6"
#> 
#> 
#> $version
#> [1] "opal_validation_v3"
#> 
#> $settings
#> $settings$gradient_tolerance
#> [1] 0.001
#> 
#> $settings$max_rhat
#> [1] 1.01
#> 
#> $settings$min_ess
#> [1] 400
#> 
#> $settings$penalty_tolerance
#> [1] 1e-10
#> 
#> $settings$catch_tolerance
#> [1] 1e-06
#> 
#> 
#> $checked_at
#> [1] "2027-01-02 16:28:02 UTC"
#> 
#> $payload_id
#> [1] "589f3a5e465b4eeb652c84e836b305dc"
fit$fit$diagnostics$optimisation$newton[
  c("steps", "stopped", "max_gradient_before", "max_gradient_after")
]
#> $steps
#> [1] 2
#> 
#> $stopped
#> [1] "target"
#> 
#> $max_gradient_before
#> [1] 0.005092769
#> 
#> $max_gradient_after
#> [1] 7.327638e-12
```

Inspect the recorded metrics. The Newton steps should leave a maximum
gradient far below the tolerance. If the check still fails, for example
after changing the model, continue from the stored optimum with a
tighter relative objective tolerance for the optimiser, keeping the same
model and diagnostic threshold. This example checks after each pass,
allows up to three further passes, and stops if the checks still fail;
the `fitted` stage alone is not acceptance.

``` r

for (attempt in seq_len(3L)) {
  if (isTRUE(fit$validation$fit$passes)) break
  fit <- opal_fit(
    fit, n_passes = 1L,
    control = list(eval.max = 10000L, iter.max = 10000L, rel.tol = 1e-10)
  )
}
stopifnot(isTRUE(fit$validation$fit$passes))
summary(fit)
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Objective: 1832.412 
#> Largest gradient: 7.3e-12 
#> Fit check: passed  | MCMC check: not run
```

Passing the checks shows convergence to a stationary point, not that it
is the global minimum. If the fit does not pass, or you suspect it is
not the global minimum, the next steps are
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
(refit from several jittered starts, see
[`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md))
and the [Phased
estimation](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/phased-estimation.md)
article. The [saved-fit
review](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/opakapaka-fit-review.md)
shows
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
finding a second minimum for this model.

## Save a portable fitted model

[`opal_save()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
stores ordinary R data with a payload checksum.
[`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
verifies the payload and scientific contract. Neither reading nor
rebuilding runs optimisation or MCMC. The same functions also save
unfitted objects.

``` r

fit_path <- tempfile("opaka-quickstart-", fileext = ".rds")
opal_save(fit, fit_path)
fit <- opal_read(fit_path, rebuild = TRUE)
summary(fit)
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Objective: 1832.412 
#> Largest gradient: 7.3e-12 
#> Fit check: passed  | MCMC check: not run
unlink(fit_path)
```

## Assessment diagnostics and sensitivities

Check the fit before reading the stock trajectory: the fit check above
is the first diagnostic. The [assessment-tools
guide](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/assessment-tools.md)
demonstrates biological validation, OSA residuals for every observation
likelihood, the dataset-level SDNR plot, posterior summaries, profiles,
model grids, and equilibrium reference points. All results retain their
source assessment and calculation settings.

## Inspect spawning biomass

With the fit checked, existing plots accept the assessment object
directly. Advanced callers can obtain a transient RTMB objective with
`opal_rtmb(fit, fresh = TRUE)`.

``` r

report <- opal_report(fit)
plot_biomass_spawning(fit, relative = FALSE, labels = "Fixed effects")
```

![](quickstart_files/figure-html/spawning-biomass-1.png)

## Sample and update

Sampling can start before or after fitting. The default sampler uses the
stored point, skips internal optimisation, and honours parameter bounds.
When the object has bounds, which is the default, the chains can start
far from the stored point
([\#406](https://github.com/N-DucharmeBarth-NOAA/opal/issues/406)); the
[changelog](https://n-ducharmebarth-noaa.github.io/opal/dev/news/index.md)
gives a way round. The following example is intentionally not run while
building the vignette. Sampling effort and convergence thresholds need
assessment-specific review.

``` r

fit <- opal_mcmc(fit, seed = 42, chains = 4, cores = 4,
                 num_warmup = 1000, num_samples = 500)
fit <- opal_check(fit, scope = "mcmc")
summary(fit)
```

Failed checks retain the samples. A failed or unchecked new run does not
replace a posterior that passed its check, if that one also passes the
limits of the new check. A warning says which draws the object has; the
others are in `fit$mcmc_history`. Refitting the same target preserves
its posterior and records which optimisation originally supplied it.

Use
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
for changes. Updating data, priors, parameters, maps, random effects, or
bounds clears dependent fits, samples, and projections. Metadata and
optimiser controls preserve them. Direct changes to scientific fields
are rejected by validation. An omitted map resolves defaults, whereas
`map = list()` explicitly leaves all parameters free. Custom stocks
should supply their own parameters; a bundled default requires an
explicit `model`.

``` r

labelled <- opal_update(fit, metadata = list(label = "Baseline"))
summary(labelled)
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Objective: 1832.412 
#> Largest gradient: 7.3e-12 
#> Fit check: passed  | MCMC check: not run
```

## Projections and older workflows

[`project_selectivity()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/project_selectivity.md),
[`project_rec_devs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/project_rec_devs.md),
and
[`project_dynamics()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/project_dynamics.md)
accept objects directly. Choose `uncertainty = "mcmc"` or `"mvn"` for
dynamics when posterior draws exist.
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md)
stores a projection with its source identity and settings; future
catches, selectivity, and recruitment remain explicit inputs.
Random-effect dynamics projections require complete joint posterior
draws; marginal-only draws and random-effect MVN projections are
rejected.

`opal_fit(data, obj, opt, ...)` still supports the legacy constructor.
[`opal_from_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_fit.md)
converts an existing fit, and
[`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
upgrades legacy saved fits after verifying the rebuilt objective,
without refitting. The companion [saved-fit
review](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/opakapaka-fit-review.md)
demonstrates this migration. The [projection
guide](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/projections.md)
gives a complete runnable example with future catch, recruitment,
selectivity, and saved projection provenance. These calls are unchanged
in 0.2.0; saved fits from 0.1.1 (contract v5) must be rebuilt first, as
described in the [seasonal CPUE
article](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/seasonal-cpue-impact.md).

## Configuring a new stock

This guide builds the model with the legacy preset’s inputs
([`opaka_quickstart_inputs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_quickstart_inputs.md)).
A new stock is configured with the stage 1a interface
([`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md),
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md),
the verbs and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md));
the [Indian Ocean yellowfin
article](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/io-yft-new-interface.md)
walks through it from the defaults and then refines it towards a model
fitted with 0.2.0.

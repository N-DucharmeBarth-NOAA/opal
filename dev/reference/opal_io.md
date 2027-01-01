# Save and read staged Opal objects

Every stage is portable. Saved objects contain a checksum of the
complete payload; their transient RTMB objective is never serialised.
Reads verify the checksum and scientific contract. Legacy fits are
converted with objective verification. No read operation optimises or
samples.

## Usage

``` r
opal_save(x, file, compress = "gzip", overwrite = FALSE)

opal_read(
  file,
  rebuild = FALSE,
  strict = TRUE,
  integrity = c("portable", "exact")
)
```

## Arguments

- x:

  An `opal_obj` or legacy `opal_fit` to save.

- file:

  RDS path.

- compress:

  RDS compression.

- overwrite:

  Allow replacement of an existing file.

- rebuild:

  Rebuild a configured object's runtime after reading.

- strict:

  Reject incompatible scientific contracts. FALSE permits inspection
  only; runtime access still rejects an incompatible model.

- integrity:

  Verification mode for legacy files: `"portable"` checks the rebuilt
  objective across R versions; `"exact"` also requires the original
  runtime checksum. New-format files always verify their payload
  checksum, independently of this legacy option.

## Value

Save returns the path invisibly; read returns an `opal_obj`.

## Details

Assign the return value of `opal_read()` to resume work in another
session. Use `rebuild = TRUE` to verify runtime reconstruction
immediately; it rejects observed catch that is NA, NaN or infinite with
an error of class `opal_data_catch_invalid` (see
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)),
which a plain read does not. A legacy `opal_fit` with such catch cannot
be read or converted, and its estimates belong to the invalid catch, so
they are not kept: set the cells in `x$data$catch_obs_ysf`, rebuild the
model unfitted with
`opal_obj(x$data, x$parameters, x$map, random = x$random, bounds = x$bounds, control = x$control, makeadfun_args = x$makeadfun_args, metadata = x$provenance$metadata)`
and fit it again with
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
(`x` is the fit; for a file, `readRDS(file)`). Existing files are
protected by default; set `overwrite = TRUE` deliberately when saving an
updated assessment to the same path.

For an object of the new engine with random effects, `rebuild = TRUE`
can fail because their inner optimisation fails: that is an error of
class `opal_read_inner_failed`, and a plain read still returns the
stored object. When the object was made by another version of opal, and
this version would make other inputs of its configuration,
`rebuild = TRUE` is an error of class `opal_engine_inputs_changed`,
which says how to make a new object from the stored configuration. When
the inputs are the same, a warning says that the code of the engine has
changed.

## See also

[`opal_clear_cache()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_clear_cache.md)
for the cache of rebuilt runtimes.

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
[`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md),
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md),
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md),
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md),
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md),
[`opal_parameter_names()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_parameter_names.md),
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md),
[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md),
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)

## Examples

``` r
inputs <- opaka_quickstart_inputs()
assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
path <- tempfile(fileext = ".rds")
opal_save(assessment, path)
restored <- opal_read(path, rebuild = TRUE)
summary(restored)
#> <opal_obj> built
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Fit check: not run  | MCMC check: not run 
unlink(path)
```

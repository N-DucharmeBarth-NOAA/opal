# Copilot instructions for opal

Purpose: help AI coding agents be immediately productive working on the **opal** R package — the **o**pen **p**opulation **a**ssessment **l**ibrary for fisheries stock assessment.

## Big picture

`opal` is an R package that implements age- and season-structured population dynamics models for fisheries stock assessment. It is built on [RTMB](https://github.com/kaskr/RTMB) for automatic differentiation, enabling gradient-based optimization (`nlminb`), the Laplace approximation for random effects, and MCMC sampling (`SparseNUTS`).

Two case studies drive development:

- **'Opakapaka** — the bundled quickstart model. It is the basis for `vignettes/`, the bundled example fit, the golden regression test, and the simulation self-tests. Start here.
- **WCPO bigeye tuna (BET)** — a high-dimensional quarterly model with length and weight compositions. Its workflows live in `dev/vignettes/` and are not built with the package.

The design is general and is not specific to either case study.

Where opal is going (goals, target architecture, invariants, planned
extensions and roadmap) is in [`dev/DESIGN.md`](https://github.com/N-DucharmeBarth-NOAA/opal/blob/dev/dev/DESIGN.md). It lists
further case studies, converted in the opal-sandbox repository, that set
requirements for development.

## Repo layout

| Path | Contents |
|------|----------|
| `R/` | All package source code. Core logic lives here. |
| `man/` | roxygen2-generated `.Rd` help files. **Do not edit by hand.** |
| `data/` | Bundled `.rda` datasets (`wcpo_bet_*`, `opaka_*`, and `opal_baseline*`) |
| `inst/extdata/` | Bundled portable fitted-model objects and other package files. |
| `data-raw/` | Scripts used to generate package data and test references. |
| `dev/vignettes/` | Development-only analysis and baseline workflows. |
| `tests/testthat/` | `testthat` edition 3 test suite |
| `tests/testthat/_reference/` | Numerical reference outputs. **Never write these from a test.** |
| `vignettes/` | Quarto vignettes including `quickstart.qmd` and `opakapaka-fit-review.qmd`. |
| `renv/` | `renv` lockfile and library for reproducible dependencies |
| `.github/workflows/` | CI: R CMD check, pkgdown deployment, documentation, and self-tests. |
| `.github/CONTRIBUTING.md` | Contribution guide: branches, PR requirements, numerical-change protocol. |
| `DESCRIPTION`, `NAMESPACE` | Standard R package metadata (roxygen2-managed) |

## Where to start

1. **README.md** — package overview and installation
2. **`.github/CONTRIBUTING.md`** — what a pull request must satisfy, including the numerical-change protocol
   - **`dev/DESIGN.md`** — where opal is going; read sections 2, 6 and 7 before planning a feature and sections 5 to 7 before implementing one
3. **`vignettes/quickstart.qmd`** — worked Opakapaka tutorial: inputs → model fitting → diagnostics → plots
4. **`R/example-opaka.R`** (`opaka_quickstart_inputs()`) — the shared quickstart configuration
5. **`R/model.R`** (`opal_model()`) — the central model function that orchestrates all components
6. **`R/dynamics.R`** (`do_dynamics()`) — age-season forward population simulation
7. **`R/likelihoods.R`** — CPUE, length-composition, and weight-composition likelihood components

## Architecture

### Model function: `opal_model(parameters, data)`
The core function in `R/model.R`. It is an RTMB-compatible closure that:
1. Unpacks data + parameters via `getAll(data, parameters)`
2. Runs modular steps in sequence: growth → PLA → weight-at-age → biology → selectivity → initial numbers → dynamics → priors → likelihoods
3. Aggregates NLL: `nll = lp_prior + lp_penalty + lp_rec + lp_init_rec + sum(lp_cpue) + sum(lp_lf) + sum(lp_wf)`
4. Reports derived quantities via `REPORT()` (spawning biomass, numbers-at-age, etc.)

Usage: `RTMB::MakeADFun(func = cmb(opal_model, data), parameters = params, map = map)`
where `cmb(f, d)` creates `function(p) f(p, d)`.

### Key components (each is an exported function in `R/`)

| Function | File | Role |
|----------|------|------|
| `get_growth()`, `get_sd_at_age()` | `growth.R` | Schnute VB growth + SD-at-age |
| `get_pla()` | `growth.R` | Probability-of-length-at-age matrix (age-length key) |
| `resolve_bio_vector()`, `get_maturity_at_age()`, `get_weight_at_length()` | `growth.R` | Age- or length-based biological inputs, converted on the AD tape |
| `.opal_v6_selectivity()` | `selectivity.R` | Dispatches to `sel_logistic()`, `sel_double_normal()`, `sel_double_richards()`, or `sel_length()` (length-based → age via PLA) |
| `convert_ss3_selex_to_rtmb()`, `convert_rtmb_selex_to_ss3()` | `selectivity.R` | Translate selectivity parameterizations to and from SS3 |
| `get_initial_numbers()` | `dynamics.R` | Equilibrium N-at-age, R0, BH alpha/beta |
| `do_dynamics()` | `dynamics.R` | Forward age-season simulation, conditioned on observed catch |
| `get_harvest_rate()` | `dynamics.R` | Per-fishery harvest rates (catch / vulnerable abundance) with `posfun` penalty |
| `.opal_v6_recruitment()` | `recruitment.R` | Beverton-Holt SRR with log-normal deviations |
| `get_cpue_like()` | `likelihoods.R` | Log-normal CPUE likelihood, `n_index` indices |
| `get_length_like()` | `likelihoods.R` | Multinomial / Dirichlet / Dirichlet-multinomial LF likelihood |
| `get_weight_like()` | `likelihoods.R` | Same three options for weight compositions (predicted by rebinning from length) |
| `get_priors()`, `evaluate_priors()` | `priors.R` | Prior specification and evaluation (normal, lognormal, beta, t) |
| `get_parameters()` | `parameters.R` | Default parameter list |
| `get_map()` | `parameters.R` | Default map (which params to fix) |
| `get_bounds()`, `check_bounds()` | `parameters.R` | Optimization bounds for `nlminb` |
| `opal_obj()`, `opal_fit()`, `opal_mcmc()`, `opal_save()`, `opal_read()` | `opal-*.R` | Staged assessment, fitting, sampling, and portable persistence |
| `get_data()` | `get-data.R` | Legacy data builder (BET-specific) |
| `prep_lf_data()` | `prep-lf.R` | Prepare length-frequency data for model |
| `prep_wf_data()` | `prep-wf.R` | Prepare weight-frequency data for model |
| `project_dynamics()`, `project_rec_devs()`, `project_selectivity()` | `projections.R` | Forward projections from estimated or sampled parameters |
| `plot_*()` | `plots.R` | ggplot2 visualization functions |

`NAMESPACE` is the authoritative list of exports; check it before assuming a function exists.

### Typical workflow (from `vignettes/quickstart.qmd`)

```r
library(opal)
inputs <- opaka_quickstart_inputs()
assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
assessment <- opal_fit(assessment)
summary(assessment)
plot_cpue(assessment)
plot_biomass_spawning(assessment)
opal_save(assessment, "assessment.rds")
assessment <- opal_read("assessment.rds")
```

### Portable assessment objects

`opal_obj` is the durable boundary from configuration through fitting,
sampling, and reporting. It stores ordinary R data, while transient RTMB
objectives stay in a session cache. Use `opal_update()` for configuration
changes; changing the scientific target invalidates dependent results.
`opal_mcmc()` records samples, diagnostics, and attempt history. A lifecycle
stage is separate from diagnostic status, and same-target refits preserve
compatible posterior samples with their original provenance.

Use `opal_rtmb(assessment, fresh = TRUE)` for custom optimisation, simulation,
or profiling, and `opal_attach_fit()` to retain an external optimiser result.
Use `opal_report()` for point predictions and `opal_project()` for projections
with explicit future inputs and uncertainty sources. Save and read every
stage with `opal_save()` and `opal_read()`; reading never optimises or samples.
Legacy `opal_fit(data, obj, opt, ...)` calls remain supported, and saved legacy
fits migrate with objective verification.

Object schema versions and the scientific model contract are separate.
Changing model numerics still requires the protocol below.

## AD-safe coding patterns

These patterns are **critical** — breaking them will cause silent errors or tape corruption:

- **`ADoverload` at function top**: Every function touching AD values must call `"[<-" <- ADoverload("[<-")` (and sometimes `"c" <- ADoverload("c")`) before any array subset-assignment.
- **`getAll()` unpacking**: Both `opal_model()` and `do_dynamics()` use `getAll(data, parameters, warn = FALSE)` to unpack list elements into local scope.
- **No class-stripping coercions**: Base R functions such as `matrix()` and `as.vector()` strip the `advector` class. Fix the coercion where the type is lost, not in the receiving function.
- **Pass derived biology explicitly**: `do_dynamics()` and the likelihoods take `M_a`, `spawning_potential_a`, and `weight_fya` as arguments rather than reading them from `data`, so gradients propagate when the underlying parameters are estimated.
- **`REPORT()` / `OBS()`**: RTMB's mechanisms for reporting derived quantities and marking simulation-capable observations.
- **PLA as the bridge**: The probability-of-length-at-age matrix connects age-based dynamics to length-based observations and selectivity. It sits on the AD tape when growth parameters are estimated.
- **Flat vector storage**: Length/weight composition observations are stored as flat vectors (`lf_obs_flat`, `lf_obs_ints`, `lf_obs_prop`) rather than ragged lists, for RTMB compatibility.

## Parameter structure

Key parameters returned by `get_parameters(data)`:

| Parameter | Description |
|-----------|-------------|
| `log_B0` | Log unfished spawning biomass |
| `log_h` | Log steepness (BH SRR) |
| `log_sigma_r` | Log recruitment SD |
| `log_cpue_q`, `cpue_creep`, `log_cpue_tau`, `log_cpue_omega` | CPUE observation model |
| `log_L1`, `log_L2`, `log_k` | Growth (Schnute VB) |
| `log_CV1`, `log_CV2` | Growth variability |
| `par_sel` | Selectivity matrix `[n_fishery, 6]` |
| `log_lf_tau` | LF variance adjustment per fishery |
| `log_wf_tau` | WF variance adjustment per fishery |
| `rdev_y` | Annual recruitment deviations |

All log-transformed for unconstrained optimization. `get_map()` fixes many by default (steepness, sigma_r, growth, CPUE creep/sigma/omega).

## Data structure

The `data` list contains 25+ elements defining the model dimensions and observations:

- Dimensions: `n_year`, `n_season`, `n_age`, `n_fishery`, `n_len`, `n_wt`, `n_index`
- Observations: `catch_obs_ysf`, `cpue_*`, `lf_*`, `wf_*`
- Biology: `M_a` or M parameters, `maturity_at_length`, `lw_a`, `lw_b`
- Switches: `lf_switch` (1=multinomial, 2=Dirichlet, 3=DM), `wf_switch` (0=off, or 1/2/3), `catch_units_f` (1=weight, 2=numbers), `removal_switch_f`
- Array naming convention uses dimension suffixes: `_ysf` (year-season-fishery), `_fya` (fishery-year-age), `_ysa` (year-season-age)

Composition data is prepared via `prep_lf_data()` and `prep_wf_data()`, which convert wide-format data frames to the flat vector format the model expects.

## Environment & development

- **Environment**: R, the restored `renv` library, and TMB are already set up by the shared environment bootstrap. The project `.Rprofile` activates `renv` when R starts. `renv.lock` controls R and package versions; see [Development environments](CONTRIBUTING.md#development-environments) for local setup and updates.
- **Key dependencies**: `RTMB`, `RTMBdist`, `SparseNUTS`, `ggplot2`, `dplyr`, `forecast`
- **Documentation**: roxygen2-based. After editing `R/*.R` files, regenerate with `devtools::document()`. The `document.yaml` workflow also regenerates and commits `man/` and `NAMESPACE` on pushes touching `R/`, so pull before continuing on a branch.
- **Before a PR**: run `devtools::document()` when documentation changes, `devtools::test()` for affected behavior, and `devtools::check()` where relevant (exports, dependencies, or documentation). Follow [CONTRIBUTING.md's numerical-change protocol](CONTRIBUTING.md#numerical-changes) for changes to model numerics.
- **Tests**: `testthat` edition 3, run with `devtools::test()`. Shared fixtures live in `helper-*.R` (`opaka_inputs()`, `opaka_obj()`, `synth_*()`); do not build models at the top level of test files. `tests/testthat/_reference/` holds numerical reference outputs — **never create or overwrite them from a test**; regenerate them only through the protocol below. Simulation self-tests are gated by `OPAL_SELFTEST=true` (see also `OPAL_SELFTEST_NSIM`, `OPAL_SELFTEST_START`, `OPAL_SELFTEST_OUT`) and run in `.github/workflows/selftest.yaml`. Calibration limits documented at the top of a self-test file must not be changed without rerunning the calibration and recording it there.
- **CI**: GitHub Actions run `R CMD check` on Ubuntu only and ignore vignettes; they also build pkgdown and regenerate documentation.
- **Branch workflow**: PRs go against `dev`; `main` is the stable release branch.

## Numerical changes

A change is numerical if it alters the objective, gradient, or any `REPORT()` element for an existing model configuration — for example changes to dynamics, likelihoods, priors, data preparation, parameter transformations, or defaults. `tests/testthat/test-golden-opaka.R` compares all three against a stored reference at the starting values and the MLE, and will fail when this happens.

Do **not** loosen tolerances, edit a reference file directly, or regenerate references from inside a test. If the change was not intended to alter numerics, treat the failure as a bug and find the cause.

If the change is intended, follow the regeneration protocol, all within one PR:

1. Show the golden test failing.
2. Document the change in `NEWS.md`.
3. Bump `.opal_model_scientific_version`.
4. Regenerate `tests/testthat/_reference/opaka-quickstart.rds` with `data-raw/make-test-references.R`.
5. Regenerate `inst/extdata/opaka_quickstart_fit.rds` with `data-raw/generate-opaka-quickstart-fit.R`. The script polishes the fit with Newton steps and stops unless it passes `opal_check()` with a maximum gradient below 1e-5.

The PR description must include the step 1 failure and explain why the new values are correct (comparison with a reference model, an analytical result, or a targeted test of the changed component). Adding a new `REPORT()` element does not require regeneration; removing or renaming one does. See `.github/CONTRIBUTING.md` for the full contribution guide.

## Debugging tips

- Run `check_estimability(obj)` after fitting to detect non-identifiable parameters via Hessian eigenvalue analysis.
- Run `get_cor_pairs(obj, threshold = 0.95)` to find highly correlated parameter pairs.
- Use `opal_fit_summary(x)` for one page on a fit, and `opal_estimates(x)` for its parameters: start, estimate, standard error, bounds and gradient.
- Use `obj$simulate()` with RTMB's `OBS()` mechanism for simulation-based diagnostics.

## AI edit guidance

- **AD safety first**: When adding or modifying any function that receives AD values, include `ADoverload("[<-")` at the top. Test that `obj$fn(obj$par)` returns a finite value after changes.
- **Preserve exported API signatures**: All exported functions are documented in `man/` and used in vignettes. Changing signatures requires updating roxygen docs, NAMESPACE, and vignettes.
- **Run tests after changes**: `devtools::test()` covers the core components. If adding new functionality, add corresponding tests in `tests/testthat/`.
- **Regenerate docs**: After editing roxygen comments in `R/` files, run `devtools::document()` to update `man/` and `NAMESPACE`.
- **Keep patches minimal**: Modify one `R/` file at a time, run `devtools::test()` and `devtools::check()` to validate.
- **Composition data flow**: When modifying likelihood functions, understand the full pipeline: raw data → `prep_lf_data()`/`prep_wf_data()` → flat vectors → likelihood function. The `lf_switch`/`wf_switch` controls which distribution is used.
- **Selectivity changes**: When modifying selectivity, update `par_sel` dimensions, `get_map()` (which elements are fixed), and `get_bounds()` simultaneously.
- **Forward compatibility**: Check changes against the invariants and the forward-compatibility checklist in `dev/DESIGN.md` (sections 6 and 7). Do not hard-code a single sex, area, season or time step, or a return shape that a planned partition would have to break. In review, report conflicts with the design document as design questions, not as blocking comments.
- **Usability and readability**: Check new user-facing options against the design principles in `dev/DESIGN.md` (section 2): a wrapper only writes configuration tables; a new option has a default, a name in fishery terms, a setup message for misuse, and a documentation example; an optimisation that makes code harder to read needs a benchmark showing a material gain and keeps the plain form in a comment or a reference test. Report these as non-blocking comments.
- **Flag numerical impact**: State in the PR description whether a change alters model numerics, and follow the protocol above if it does.
- **Documentation tone**: Keep documentation and vignettes factual and concise. No promotional language; state limitations and known differences from other platforms directly.
- **Version control**: Commit changes with clear messages, referencing related issues or PRs. Ensure that `.opal_model_scientific_version` is updated appropriately to reflect the changes made.
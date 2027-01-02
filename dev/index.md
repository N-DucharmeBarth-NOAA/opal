# opal

Build and coverage badges are shown for both `main` (the release,
currently 0.2.4) and `dev` (the development version; the latest
pre-release from it is 0.2.9001).

## Overview

**opal**, the **o**pen **p**opulation **a**ssessment **l**ibrary, is an
open-source, modular R package for fisheries stock assessment. It is
built on [RTMB](https://github.com/kaskr/RTMB), which provides automatic
differentiation of the objective function, gradient-based optimisation,
and the Laplace approximation for random effects. The full model is
written in R, so it can be read, modified, and extended without working
in C++.

opal builds on the `sbt` package developed by
[Quantifish](https://www.quantifish.co.nz/) for the CCSBT southern
bluefin tuna assessment, and draws on design elements from SS3,
MULTIFAN-CL, WHAM, SPoRC, and CASAL2. The first version of opal was
ported by Darcy Webber from his package sbt (quantifish/sbt). The growth
and double-normal selectivity code, the recruitment bias-adjustment ramp
and the Dirichlet-multinomial form follow SS3; the composition
sample-size cap follows MULTIFAN-CL; the help pages give the references.
opal is being developed in support of **WCPFC Project 123: Scoping the
next generation of tuna stock assessment software**.

> **Development status:** opal is under active development. Case studies
> are illustrative and are not intended to inform management advice.
> Interfaces may change between versions. The current release is 0.2.4
> (`main`, tag `v0.2.4`). Version 0.2.9001 (tag `v0.2.9001`) is a
> pre-release from `dev` for trying the new interface; see
> [Pre-release](#pre-release). Fits saved with 0.1.1 or 0.1.2 (or any
> dev build before 0.1.3; scientific model contract v5) must be refitted
> or rebuilt before they can be read: 0.2.0 uses contract v6 (see
> `NEWS.md`, entries 0.1.3 and 0.2.0, and the [rebuild
> instructions](https://n-ducharmebarth-noaa.github.io/opal/articles/seasonal-cpue-impact.html)).

## Resources

| Resource | Contents |
|----|----|
| [Project website](https://connect.fisheries.noaa.gov/opal/) | Project background, development plan and governance, the WCPFC SC22 working paper and presentation, and the ’opakapaka case study |
| [Release documentation](https://n-ducharmebarth-noaa.github.io/opal/) | Documentation for the current release (0.2.4), published from `main` |
| [Development documentation](https://n-ducharmebarth-noaa.github.io/opal/dev/) | The `dev` object workflow, function reference, vignettes, and changelog |
| [opal-documentation](https://github.com/N-DucharmeBarth-NOAA/opal-documentation) | Quarto source for the project website and WCPFC documents |
| [Issues](https://github.com/N-DucharmeBarth-NOAA/opal/issues) | Bug reports, feature requests, and development discussion |

## Features

- **Population dynamics**: Age- and season-structured dynamics
  conditioned on observed catch (in weight or numbers). Seasonal harvest
  rates are solved from catch and vulnerable abundance, with a
  [`posfun()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/posfun.md)
  penalty that keeps total harvest below one. Beverton–Holt recruitment
  with log-normal deviates and SS3-style bias-adjustment ramps, fished
  or unfished initial equilibrium, and static and dynamic depletion.
- **Growth and biology**: von Bertalanffy growth (L1/L2/k), optionally
  with SS3 GrowthModel 3 cumulative age-specific K multipliers and its
  plus-group length approximation (Methot and Wetzel 2013), or the
  alternative Richards and growth-cessation curves (`growth_model`).
  Variability in length at age is represented as a
  probability-of-length-at-age matrix, with a coefficient of variation
  or, with `growth_sd_model = "sd"`, a standard deviation that is linear
  in the mean length. Maturity, weight, and fecundity can be supplied at
  age or at length; length-based inputs are converted on the AD tape so
  gradients propagate when growth is estimated.
- **Selectivity**: Logistic, double-normal, double-Richards, and
  length-based forms, with helpers to convert between SS3 and opal
  selectivity parameterisations.
- **Data and likelihoods**: Log-normal CPUE with multiple indices;
  length and weight compositions with multinomial, Dirichlet, or
  Dirichlet-multinomial likelihoods (weight compositions are predicted
  by rebinning from length); and user-specified priors.
- **Estimation and multiple minima**:
  `opal_fit(verbose = , start = , newton_steps = )` fits from the
  supplied or a chosen start and polishes the optimum with Newton steps:
  on request or, for a model of the new engine, by itself when the
  gradient asks for it;
  [`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md)
  and
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  refit from jittered starts to look for multiple minima. Phased
  estimation
  ([`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md),
  `opal_update(phases = )`) brings parameters in step by step;
  [`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
  tabulates fits of the same model side by side,
  [`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md)
  returns the per-phase records and
  [`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md)
  converts between printed parameter names and array notation.
  Optimisation diagnostics (elapsed times, final-point gradients, Newton
  and phase records) are stored on the fit.
- **Estimation and diagnostics**: Fit an `opal_obj` with
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  and check it with
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md);
  estimability checks, correlated-parameter detection, and parameter
  tables
  ([`check_estimability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/check_estimability.md),
  [`get_cor_pairs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_cor_pairs.md),
  [`get_par_table()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_par_table.md)).
  Observations are marked with RTMB’s `OBS()`, which supports simulation
  with `obj$simulate()` and one-step-ahead residuals.
- **Bayesian inference**: No-U-turn sampling with
  [`SparseNUTS`](https://github.com/noaa-afsc/SparseNUTS) through
  `opal_mcmc(assessment)`, which manages the runtime, worker
  dependencies, bounds, and sample storage.
- **Projections**: Forward projections of dynamics, recruitment
  deviations, and selectivity
  ([`project_dynamics()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/project_dynamics.md),
  [`project_rec_devs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/project_rec_devs.md),
  [`project_selectivity()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/project_selectivity.md)).
- **Portable assessment objects**: One `opal_obj` stores configuration,
  fitted parameters, optimiser output, MCMC draws, diagnostics, derived
  results, and provenance throughout the assessment lifecycle. RTMB
  objectives are rebuilt on demand.

### Case studies

- **’Opakapaka** (*Pristipomoides filamentosus*): a fixed-effects
  assessment benchmarked against its SS3 reference model. It is the
  basis for the Quickstart vignette, the bundled example fit, and the
  package’s numerical regression and simulation self-tests. Its
  quickstart model has a second minimum, found with
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  in the [saved-fit
  review](https://n-ducharmebarth-noaa.github.io/opal/articles/opakapaka-fit-review.html).
- **Indian Ocean yellowfin tuna** (*Thunnus albacares*): an SS3 model
  converted to opal and compared with the SS3 fit, including a section
  on multiple minima. See the [IO yellowfin
  article](https://n-ducharmebarth-noaa.github.io/opal/articles/io-yft-ss3-comparison.html).
- **WCPO bigeye tuna** (*Thunnus obesus*): a high-dimensional quarterly
  assessment (15 fisheries, 40 age classes, length and weight
  compositions) compared against SS3 and MULTIFAN-CL. Development
  workflows are in `dev/vignettes/`.

The ’opakapaka and WCPO bigeye case studies are described in the SC22
working paper on the [project
website](https://connect.fisheries.noaa.gov/opal/).

## Installation

Install the current release (0.2.4) from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("N-DucharmeBarth-NOAA/opal@v0.2.4")
```

`@main` installs the latest release branch.

### Pre-release

A pre-release is a fixed, tested state of the development version. It is
meant for trying new features and commenting on them before they are
released. Do not use it for management advice. The present one is
0.2.9001. It has everything in 0.2.4 and the new interface:
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md),
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md),
shown in the [Indian Ocean yellowfin
article](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/io-yft-new-interface.html).
Its functions and defaults can still change, and results can change with
them: some defaults of the new interface will change in the next
release, 0.3.0. `main` stays at 0.2.4 until then.

Install the pre-release by its tag:

``` r

remotes::install_github("N-DucharmeBarth-NOAA/opal@v0.2.9001")
```

Install `@v0.2.4` to go back to the release. Record the version with
your results (`packageVersion("opal")`). Changes are listed in the
[changelog](https://n-ducharmebarth-noaa.github.io/opal/dev/news/index.html);
please report problems as
[issues](https://github.com/N-DucharmeBarth-NOAA/opal/issues).

The newest development version, which can change every day, is on
`@dev`:

``` r

remotes::install_github("N-DucharmeBarth-NOAA/opal@dev")
```

opal depends on [`SparseNUTS`](https://github.com/noaa-afsc/SparseNUTS),
which is not on CRAN. If installation fails because `SparseNUTS` is
unavailable, install `StanEstimators` first (preferably in a fresh R
session):

``` r

install.packages(
  "StanEstimators",
  repos = c("https://andrjohns.r-universe.dev", "https://cloud.r-project.org")
)
```

Then install `SparseNUTS` and retry the opal installation:

``` r

remotes::install_github("noaa-afsc/SparseNUTS")
```

For development, the package environment is pinned with `renv`; run
[`renv::restore()`](https://rstudio.github.io/renv/reference/restore.html)
from the repository root.

## Quick start

Fit the bundled ’opakapaka example using one portable `opal_obj`. The
full walkthrough is in the [Quickstart
guide](https://n-ducharmebarth-noaa.github.io/opal/articles/quickstart.html)
(or
[`vignette("quickstart")`](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/quickstart.md)
when installed with vignettes).

``` r

library(opal)
inputs <- opaka_quickstart_inputs()
assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map,
                       metadata = list(stock = "Opakapaka"))
assessment <- opal_fit(assessment, newton_steps = 5L)
summary(assessment)
plot_cpue(assessment)
```

The fitted stage records a completed optimisation; check
`assessment$validation$fit` for convergence, gradients, Hessian, bounds,
and population checks. Diagnostics warn and retain the results when
checks fail.

## Sampling, saving, and updating

``` r

assessment <- opal_mcmc(assessment, seed = 42)
summary(assessment)
opal_save(assessment, "assessment.rds")
assessment <- opal_read("assessment.rds")
report <- opal_report(assessment)
```

Sampling can also start without fitting. It uses an isolated runtime,
records settings and diagnostics, and preserves previous attempts in
`mcmc_history`. A failed or unchecked attempt does not replace a
posterior that passed its check, if that one also passes the limits of
the new check. Short sampler runs are useful software checks, not
evidence of convergence. When the object has bounds, which is the
default, the chains can start in the wrong place; the known problems in
`NEWS.md` give a way round. `opal_as_tmbfit(assessment)` supports
existing SparseNUTS diagnostics.

Save and read work at every lifecycle stage. Files contain portable R
data, a checksum, and scientific model metadata. Reading never optimises
or samples. `opal_rtmb(assessment, fresh = TRUE)` provides an isolated
runtime for advanced work.

Use
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
to change configuration. Data, priors, parameters, maps, random effects,
and bounds invalidate dependent results. Metadata and optimiser controls
do not. An unchanged-model refit preserves the posterior and its
original fit provenance. Projections accept assessment objects;
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md)
stores results with their source identity. Choose `mcmc` or `mvn`
uncertainty explicitly when posterior draws exist. Random-effect
projections require complete joint posterior draws.

## Existing fits

The legacy `opal_fit(data, obj, opt, ...)` constructor and two-input
plotting calls remain supported. Use `opal_from_fit(old_fit)` to adopt
the staged workflow.
[`opal_read()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md)
also upgrades saved legacy files, verifying the rebuilt objective across
R versions without refitting:

``` r

assessment <- opal_read(
  system.file("extdata", "opaka_quickstart_fit.rds", package = "opal")
)
```

See the [saved-fit
review](https://n-ducharmebarth-noaa.github.io/opal/articles/opakapaka-fit-review.html)
and [projection
guide](https://n-ducharmebarth-noaa.github.io/opal/articles/projections.html)
for complete object-based examples.

## Contributing

Contributions are welcome. Please read
[CONTRIBUTING.md](https://n-ducharmebarth-noaa.github.io/opal/dev/CONTRIBUTING.md)
before opening a pull request. In brief:

- Open an [issue](https://github.com/N-DucharmeBarth-NOAA/opal/issues)
  to discuss substantial changes before starting work.
- Submit pull requests against the `dev` branch; `main` is the stable
  release branch.
- Any change that alters model numerics must follow the regeneration
  protocol described in
  [CONTRIBUTING.md](https://n-ducharmebarth-noaa.github.io/opal/dev/CONTRIBUTING.html#numerical-changes):
  show the golden test failing, document the change in `NEWS.md`, bump
  `.opal_model_scientific_version`, and regenerate the test reference
  and bundled example fit.

## License

opal is released under the GNU General Public License, version 3 or
later. See [the GPL licence](https://www.gnu.org/licenses/gpl-3.0.html).

## Citation

Please cite the WCPFC SC22 working paper describing opal, available from
the [project website](https://connect.fisheries.noaa.gov/opal/). The
paper describes the model as it was at SC22, before 0.2.0. To cite the
software version you used, run `citation("opal")`, which is generated
from the package `DESCRIPTION`, and give the version (for example
0.2.4).

## Disclaimer

“The United States Department of Commerce (DOC) GitHub project code is
provided on an ‘as is’ basis and the user assumes responsibility for its
use. DOC has relinquished control of the information and no longer has
responsibility to protect the integrity, confidentiality, or
availability of the information. Any claims against the Department of
Commerce stemming from the use of its GitHub project will be governed by
all applicable Federal law. Any reference to specific commercial
products, processes, or services by service mark, trademark,
manufacturer, or otherwise, does not constitute or imply their
endorsement, recommendation or favoring by the Department of Commerce.
The Department of Commerce seal and logo, or the seal and logo of a DOC
bureau, shall not be used in any manner to imply endorsement of any
commercial product or activity by DOC or the United States Government.”

------------------------------------------------------------------------

[![NOAA
Fisheries](reference/figures/noaa-fisheries-rgb-2line-horizontal-small.png)](https://www.fisheries.noaa.gov/)

[U.S. Department of Commerce](https://www.commerce.gov/) \| [National
Oceanographic and Atmospheric Administration](https://www.noaa.gov) \|
[NOAA Fisheries](https://www.fisheries.noaa.gov/)

# Contributing to opal

Thank you for your interest in contributing to opal. This guide describes how to propose changes, set up a development environment, and the checks a pull request must pass. Contributions of all sizes are welcome, including bug reports, documentation fixes, tests, and new model features.

opal is under active development and interfaces may change. The goals, target architecture and roadmap are in [`dev/DESIGN.md`](https://github.com/N-DucharmeBarth-NOAA/opal/blob/dev/dev/DESIGN.md). If you are unsure whether a change fits the project, open an issue first.

## Where to contribute

| Contribution | Location |
|---|---|
| Package code, tests, vignettes, and function documentation | [N-DucharmeBarth-NOAA/opal](https://github.com/N-DucharmeBarth-NOAA/opal) |
| Project website, WCPFC documents, and case-study write-ups | [N-DucharmeBarth-NOAA/opal-documentation](https://github.com/N-DucharmeBarth-NOAA/opal-documentation) (published at <https://connect.fisheries.noaa.gov/opal/>) |
| Bug reports, feature requests, and design discussion | [opal issues](https://github.com/N-DucharmeBarth-NOAA/opal/issues) |
| Introductions and usage questions | [opal Discussions](https://github.com/N-DucharmeBarth-NOAA/opal/discussions) |

## Before your first contribution

If you have not contributed to opal before, introduce yourself in the [Introductions](https://github.com/N-DucharmeBarth-NOAA/opal/discussions/categories/introductions) discussion category before opening a pull request or pushing commits: say who you are and what you would like to work on. The maintainers will point you to a suitable issue or confirm the plan. Many open issues are already scheduled for a milestone or a planned maintenance batch (see the [milestones](https://github.com/N-DucharmeBarth-NOAA/opal/milestones)), so this avoids duplicate work.

Unsolicited pull requests from first-time contributors who have not posted an introduction, including automated or AI-generated pull requests, may be closed without review. Bug reports as issues are welcome at any time.

## Issues

Before opening an issue, search existing issues to avoid duplicates.

A **bug report** should include a minimal reproducible example, the output of `sessionInfo()`, and the opal version or commit. For numerical problems, state what you expected, what you observed, and how you checked it (for example, against an SS3 or MULTIFAN-CL reference model).

A **feature request or substantial change** should be discussed in an issue before work starts. Issues intended for implementation, including those assigned to coding agents, should be self-contained, with:

- the files and functions affected, including exact function signatures;
- acceptance criteria;
- whether the change is expected to alter model numerics (see [Numerical changes](#numerical-changes));
- backward-compatibility implications and expected effects on existing tests;
- notes on AD safety for any code that operates on estimated quantities.

## Branches and pull requests

- **`main`** is the stable release branch.
- **`dev`** is the active development branch.

Releases on `main` are numbered 0.2.4, then 0.3.0. `dev` uses 9000 and up as the third part. Even numbers are development versions, odd numbers are pre-releases tagged from `dev`: 0.2.9000 was development, 0.2.9001 the first pre-release, 0.2.9002 is development again, and 0.2.9003 would be the next pre-release. The pull request after a pre-release raises the number. So `dev` always counts as newer than a 0.2 release and older than 0.3.0. Do not change the version in a feature pull request.

Create a feature branch from `dev` and open pull requests against `dev`. Keep each pull request focused on one change. A pull request should:

1. describe what changed and why, and link the relevant issue;
2. state whether model numerics change, and if so follow the regeneration protocol below;
3. add or update tests for new or changed behaviour;
4. update roxygen documentation and vignettes when exported function signatures or behaviour change;
5. add a `NEWS.md` entry for user-visible or numerical changes;
6. if it makes engine code longer or harder to follow, give the reason: a measured gain or a modelling feature (see [Engine readability](#engine-readability));
7. credit every outside source of code, equations or design ideas (see [Credit for borrowed work](#credit-for-borrowed-work)).

## Development environments

Open a GitHub Codespace from **Code → Codespaces** to build the development environment automatically. CI, Codespaces, and the Copilot coding agent use `renv.lock` as the single source of truth for the R version and package records.

All environments run `.github/scripts/setup-r-env.R`, which restores the packages from `renv.lock`. To restore locally, first install the R version recorded in `renv.lock` and the required system libraries, then run from the repository root:

``` sh
Rscript .github/scripts/setup-r-env.R
```

In Codespaces, locked GitHub packages are downloaded from public commit archives first, avoiding API rate limits and repository-scoped token restrictions. If that fails, setup tries the original API URL. Package versions and commit SHAs still come from `renv.lock`; do not install newer GitHub versions to work around a download failure.

The Ubuntu policy and Quarto CLI version default are documented in `.github/actions/setup-opal-env/action.yml`; Codespaces must match them. Workflow-specific tools not recorded in the lockfile remain explicit installs after the shared setup.

After intentional dependency updates, run `renv::snapshot()` and commit `renv.lock`. Commit R-version updates in that lockfile too; CI, Codespaces, and Copilot follow it without separate version edits.

Once a week `newest-packages.yaml` updates every package first and then checks `main` and `dev`, because a new user installs what CRAN and GitHub have that day and not the versions in `renv.lock`. It does not run on pull requests. A failure there usually comes from another package: compare the table in the run's summary with the same day's `R-CMD-check`.

Copilot reads its thin setup-workflow wrapper from the default branch, `main`, but uses the working checkout's environment definition. Scheduled runs and manual runs on `main` with `ref: dev` warm caches for dev-based tasks. After merging environment setup changes to `main`, maintainers should run that manual setup, merge `main` into `dev`, and check that a dev-based Copilot task restores the cache.

## Development workflow

- Load the package with `devtools::load_all()` rather than `source()`.
- After editing roxygen comments, run `devtools::document()`. The `document.yaml` workflow also regenerates `man/` and `NAMESPACE` on pushes that touch `R/`, and commits the result, so pull before continuing work on a branch.
- Run `devtools::test()` before opening a pull request. Heavy end-to-end tests (for example the full refit of the bundled WCPO bigeye model) run only with `OPAL_EXTENDED_TESTS=true`, which the test-coverage workflow sets, so every pull request runs them once; set it locally to run them. Run `devtools::check()` for changes that affect exports, dependencies, or documentation.
- Prefer small, targeted changes. Refactors that touch several files or array dimensions should be proposed in an issue first, with their effect on test fixtures described.

## Test-time budget

The release `R CMD check` job should stay under about 15 minutes. At the time of writing the dev tip is already above that (about 16 minutes of tests, about 24 for the job), so the aim for a PR is: do not make it worse. The release job's test run records per-file times (`tests/testthat.R`, when `OPAL_TEST_TIMES_FILE` is set), and the job summary lists the 15 slowest files with the change against `tests/testthat/_test-times.csv`. The `test-times` artifact holds the full CSV.

- Hosted runners vary by about 25% in speed, uniformly across files. The report estimates the runner's speed from the unchanged files and compares the speed-adjusted times with the baseline.
- A warning annotation (the check never fails) appears when the adjusted suite total is more than 25% above the baseline (or the raw total more than 60%), when a file the PR adds takes more than 60 s, or when a file the PR changes takes more than 60 s and grew by more than 15 s and 25%. Put a one-line `Test-time rationale:` in the PR text when it does, as `Performance rationale:` is used for timing.
- Heavy end-to-end tests go behind `skip_unless_extended()` (see above), so every PR still runs them once.
- Prefer cached builds, direct tests of decision helpers and the smaller bundled models (opakapaka, io_yft) unless the test is about a large fixture's structure.
- Test integrity comes before test speed. A change that speeds up tests keeps every expectation and tolerance, shows with deliberate breaks of the guarded code that the old and the new tests both fail, and has a separate reviewer repeat a sample of them.
- Refreshing `_test-times.csv`: the maintainer does it with the end-of-milestone benchmark baseline refresh, from the `test-times` artifact of the latest dev push run or of the weekly scheduled run on dev (both upload it), and a PR that adds or removes test files updates its own rows from its `test-times` artifact (its release-leg run). The file has the artifact's four columns (`file`, `seconds`, `test_seconds`, `expectations`) after the `#` header lines; keep those lines and update the run ID and date in them. The report refuses a file whose rows do not all have the header's number of fields. A stale baseline only means new files are compared with nothing; the report flags only the files in the PR's diff. The extended tests (`OPAL_EXTENDED_TESTS`) are skipped in the release leg, so the baseline does not measure the test-coverage job.

## Code guidelines

### AD safety

Model code runs on RTMB's automatic-differentiation tape. Any function that may receive AD values must:

- declare the relevant overloads at the top of the function, for example `"[<-" <- ADoverload("[<-")` (and `"c" <- ADoverload("c")` where needed);
- avoid base R coercions that strip the `advector` class, such as `matrix()` or `as.vector()` on AD values. Fix type loss where it occurs, not in the receiving function;
- take derived biological quantities (for example `M_a`, `spawning_potential_a`, `weight_fya`) as explicit arguments rather than reading them from `data`, so gradients propagate when the underlying parameters are estimated.

After a change, confirm that `obj$fn(obj$par)` and `obj$gr(obj$par)` return finite values.

### Engine readability

The population dynamics engine (`opal_model()` and the process functions it calls) should read like the model it implements (`dev/DESIGN.md` section 2, principle 2):

- one function per process, with names and symbols that match the documented equations and a comment citing them;
- no logic that is not the model: validation, defaults, unit conversion and legacy handling belong in setup;
- small changes that can be reviewed on their own.

Reviewers check every pull request that touches engine files against these points and report what they find as design questions. Configuration, setup, input and output, and fitting code may be longer, but should be clear and correct, with each fact kept in one place.

### Exported functions

Exported functions are documented in `man/` and used in vignettes and tests. Changing a signature requires updating the roxygen documentation, `NAMESPACE`, affected vignettes, and tests in the same pull request.

### Model components

- **Selectivity**: changes to selectivity forms must update the `par_sel` dimensions, `get_map()`, and `get_bounds()` together.
- **Composition likelihoods**: data flow from raw data through `prep_lf_data()` or `prep_wf_data()` to flattened vectors and then to `get_length_like()` or `get_weight_like()`. `lf_switch` and `wf_switch` select the likelihood. Changes to one stage must be checked against the others.
- **Observations**: mark observed data with `OBS()` so that `obj$simulate()` and one-step-ahead residuals remain available.
- **Correctness before speed**: do not change the statistical model or bias an estimate to gain speed. If a shortcut is not exactly equivalent, say so in the pull request, with the size of the effect; the project lead decides.
- **Simulation and residuals**: every model must be able to simulate its observations and give one-step-ahead residuals. Each likelihood is one function that serves fitting, simulation and residuals. A shortcut that leaves observations off the tape is a branch of it used for fitting only. Test that simulation and residuals are unchanged when you change a likelihood or optimise its code. Known gap: `simulate()` fails for models with random recruitment deviations until #356.

### Credit for borrowed work

Code, equations and design ideas taken or adapted from another source (a repository, a paper, a manual, another assessment platform) are credited where they are used, and in the pull request.

- **Equations and methods**: cite the paper in a comment next to the code, and in the roxygen `@references` of an exported function.
- **Code**: name the repository, file and version or commit, and say whether it was copied or adapted. Check that its licence allows use in a GPL (>= 3) package, and keep any notice it requires.
- **Design ideas**: name the source in the text that describes the design (`dev/DESIGN.md`, a specification, the issue or the pull request).
- Credit the original source as well as the place where you found it. For example, a likelihood read in Stock Synthesis's code cites the paper it implements and Stock Synthesis.

### Plots

Plotting functions use the shared palette and theme in `R/plot-style.R`. Observations are black or grey and fits are coloured. When several models are drawn, a model keeps its colour in every plot.

### Documentation style

Documentation and vignettes should be factual and concise. Avoid promotional language. State limitations and known differences from other platforms directly.

## Tests

Tests use `testthat` edition 3.

- Shared fixtures are in `tests/testthat/helper-*.R` (for example `opaka_inputs()`, `opaka_obj()`, and `synth_*()` helpers). Do not build models at the top level of test files; use the cached helpers.
- Numerical reference outputs are in `tests/testthat/_reference/`. **Never create or overwrite reference files from within a test.**
- A test that compares two versions of engine code (an optimised form against its plain form, or a new engine against the old) compares the reported quantities as well as the objective and gradient: spawning biomass, the unfished trajectory, both depletions, recruitment, predicted catch and the ADREPORT values. An error in a quantity that the objective does not read passes every objective test.
- Simulation self-tests are skipped by default. Run them locally with:

  ``` r
  Sys.setenv(OPAL_SELFTEST = "true", OPAL_SELFTEST_NSIM = "30")
  devtools::test(filter = "selftest")
  ```

  `OPAL_SELFTEST_START` may be `"truth"` (default) or `"default"`, and `OPAL_SELFTEST_OUT` saves results to a directory. Self-tests also run in `.github/workflows/selftest.yaml`. Calibration limits are documented at the top of each self-test file; do not change them without rerunning the calibration and recording it there.

### Reference tests against opal 0.2.1

`tests/testthat/test-reference-*.R` compare the package with opal 0.2.1 (tag `v0.2.1`), which runs from its own library in a child R process. They compare the objective and gradient, and the reported quantities: spawning biomass, the unfished trajectory, both depletions, recruitment, predicted catch, B0 and the ADREPORT values. Install the library once:

``` sh
Rscript dev/install-reference-library.R
```

- Without the library, the bundled models are compared with stored 0.2.1 values and every such test shows as skipped, with the reason. A skip here means "not compared with 0.2.1".
- Opakapaka is always compared. The three larger bundled models, with or without the library, need `OPAL_EXTENDED_TESTS=true` (about two minutes each with it).
- `reference.yaml` runs all of them on every pull request, and fails if the library cannot be installed or a test skips.
- For a new equality test, name the file `test-reference-<topic>.R` and call `expect_matches_reference()`, or `skip_if_no_reference()` and `reference_run()` for other functions (`tests/testthat/helper-reference.R`).
- An engine with its own report gives `reference_record()` a `read` function, and `par_names` and `index` if its parameters are named or ordered differently. Values and lengths are compared, not dimensions, so arrays must keep 0.2.1's order of dimensions: year, season, fishery for `catch_predicted`.
- The stored values (`_reference/opal-0.2.1.rds`) are written only by `dev/update-reference-values.R`, needed when the inputs of a bundled model change.

### Performance benchmarks

`.github/workflows/benchmark.yaml` runs independently of the numerical and
simulation tests. Its `memory` job runs on every pull request to `dev` or
`main`, weekly against `dev`, and on manual dispatch. The PR `timing-ab`
job installs the exact PR BASE and HEAD in separate libraries outside the
checkouts and measures them interleaved on the same runner. PR timing uses five
paired rounds of nine indicative cases: objectives and gradients for Opakapaka
and IO YFT, `opal_setup()` for both (`opaka_setup`, `io_yft_setup`), and three cases of
the new engine (below). BET timing, tape
construction, reports, repeated fits, trajectories and Hessians
remain in the full weekly suite and the memory suite (43 cases, 292 baseline rows). In hosted validation the PR
timing measurement step took 13–22 minutes (the range is runner speed; the three cases of the new engine are 3–7 of them), within its
60-minute PR timeout (raised from 30 minutes for the second step of peak RSS, below); setup and uncached dependency restoration add to the job time.

**The new engine** (`opal_setup(cfg, engine = "event_walk")`, #301) is measured beside
that of opal 0.2.0: `<model>_walk_<operation>` is the case `<model>_<operation>` on the
new engine, with the same inputs. `opaka_random_walk_*` is Opakapaka with random
recruitment deviations, the only model with random effects: its build includes the
tape of their Hessian. Each measured call starts from the best random effects of a point
1e-10 away, so the inner optimisation takes few steps: a slower search for them would
hardly show, a more expensive Hessian or joint gradient does. On pull requests
`opaka_walk_gr`, `io_yft_walk_gr` and `opaka_random_walk_gr` are timed.
Left out there: the objectives (a gradient contains its objective), the set-up of the
new engine (`opal_setup()` makes its inputs for either engine, so the `*_setup` cases
cover it), the build (see "Known limitations") and BET. The full profile and the
`memory` job have all 17 cases, and the instruction counts the objective and gradient
of `opaka_walk` and `io_yft_walk`. A BASE without the engine skips the cases. The
cases of the 0.2.0 engine go with it (#309).

The R-side pipeline before `MakeADFun()` has its own cases (#319):
`io_yft_{data,config,legacy,setup,build}` and `opaka_{legacy,setup,build}`
(Opakapaka has no long tables, so no data or configuration case). They run in
the `memory` job and the weekly suite; only the two `*_setup` cases are in the
PR profile. `*_setup` also reports `adapter_seconds` (the internal adapter) and
`validation_seconds` (setup minus adapter); they are recorded, never gated, and
absent (no rows) in a library without the adapter. In every `timing-ab` profile
`io_yft_setup` is one cold run per round (no warm-up run; the memory job and
the baseline measure it warm, so a one-time cost added by a PR is gated in
`timing-ab` only) and the R-side cases skip the allocation probe: the `memory`
job gates their allocation. The harness runs from HEAD for both libraries, so
a case whose exported functions or data sets only a BASE lacks (a release
before `opal_setup()`) is skipped and listed under "Skipped cases" in the
summary; a HEAD that lacks them fails the step.
A deliberate-slowdown gate check must put its delay in `R/` (for example a
`Sys.sleep()` in `opal_setup()`), on a throwaway branch. The harness already
wraps `opal_setup()` and `.opal_setup_inputs()` with `trace()` to time the
setup split, so a second trace-based delay from the harness would interact
with that wrapper, and only a package change is what a PR would really ship.
Each measured case/round still runs in a fresh subprocess. A/B reuses one
separate, fresh idle reference per installed library across the job, rather
than reloading the same idle package before every round; this matches how the
multi-case memory runner subtracts one idle reference.

PR timing measures GitHub's test merge commit against its first parent, the
target-branch tip it merged, so target-branch changes are not attributed to the
PR. Rounds alternate whether BASE or HEAD runs first.

Optimizer-path metrics, meaning fit counts (`fn_evals`, `gr_evals`,
`iterations`) and the fit cases' `mem_alloc_bytes`, are compared BASE versus
HEAD within `timing-ab`, on the same runner, not against the committed
baseline. They are deterministic on one machine but differ between hosted CPU
models: identical code gave 1225 BET fn evaluations on an AMD EPYC 9V45 and
1651 on an Intel Xeon 8370C, and allocated 30% more on the latter. They also
move with harmless floating-point rounding: the atomic composition products
(#172), which change the Opakapaka objective by about 1e-16 relative, took one
Opakapaka fit from 205 to 241 objective calls on one runner and from 228 to 213
on another.

PRs therefore gate `opaka_fit` on eight fits per revision rather than one
(#174): from `obj$par` and seven fixed jitters (uniform ±0.1, seed 174,
clipped to the bounds), the same for BASE and HEAD. Each count fails if the
median over starts of the per-start HEAD/BASE ratios exceeds 1.10. The
outcome gate fails if HEAD ends worse than BASE (beyond 1e-6 relative) from
more starts than it ends better (the model has two optima, 1831.67 and
1832.41, so either side may land on either), and the convergence gate fails
if a HEAD fit fails where BASE converged (a fit that does not converge, ends
non-finite or errors). If HEAD changes the Opakapaka starting values the
starts cannot be paired: counts then gate on the ratio of the median counts,
convergence on the number of failed fits, and the outcome is only reported.
The per-start table is in the artifact (`fit-starts.csv`) and the job summary.
`performance-accepted` does not waive count, outcome or convergence failures.
`opaka_fit`'s `mem_alloc_bytes` comes from the start-0 fit, so it scales with
that fit's calls: it is reported, not gated. Allocation per evaluation is
gated through `opaka_fn` and `opaka_gr`. The full profile also compares
`bet_fit`, `io_yft_fit_evals`, `opaka_walk_fit` and `bet_walk_fit` (one fit each), but only warns. The committed
baseline records these metrics as trends (Opakapaka counts as medians over
the eight starts); it still gates the fit cases' peak RSS (at +20%, below)
and structural size, which do not depend on the path.
`bet_fit` is not a fit to convergence: the bundled bigeye parameters are the
estimates, so it starts from a fixed point away from them and stops after 40
`nlminb()` iterations (`benchmark_fit_bounded()`), and fails if it stops earlier.

Weekly `timing-ab` retains the full 42-case, ten-round suite, comparing two
separately installed copies of the same exact `dev` SHA. This checks
same-runner stability, not cumulative timing creep; daily instruction counts
provide the committed-baseline creep gate. Manual dispatch also compares
BASE=HEAD at the dispatched revision; select `timing_profile: smoke` for the PR
profile or `full` (default) for the weekly profile. For BASE-versus-HEAD
coverage of BET, tape construction, trajectories, reports, Hessians and the
BET/IO YFT fit counts, dispatch on the PR branch with `base_ref` set to the
target branch or SHA and `timing_profile: full`; this on-demand comparison is
not a required PR check. Each scheduled or manual run has its own concurrency
group, so queued calibration runs are never cancelled; superseded PR runs are.

The full memory suite runs on PRs and records every workload against the
committed baseline. The `instructions` job uses Valgrind on daily and manual
runs only. `OPAL_BENCHMARK_FULL_FITS` controls only the costly
`io_yft_fit_evals` case: it is enabled on scheduled and manual runs and disabled on
PRs. All jobs use the shared Ubuntu 22.04 environment and one OpenMP, OpenBLAS,
and MKL thread.

Benchmarks are opt-in locally. From the repository root, install the package
into a separate library, then run memory measurements:

``` sh
mkdir -p benchmark-out/head-lib
R CMD INSTALL --library="$PWD/benchmark-out/head-lib" .
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OPAL_BENCHMARK=true OPAL_BENCHMARK_ROOT="$PWD"
export OPAL_BENCHMARK_OUT="$PWD/benchmark-out"
export OPAL_BENCHMARK_LIBRARY="$PWD/benchmark-out/head-lib"
export OPAL_BENCHMARK_TOL=0.10
OPAL_BENCHMARK_LAYER=memory Rscript -e \
  'testthat::test_local(filter = "benchmark-models", stop_on_failure = TRUE)'
```

For instruction counts, install Valgrind and run
`OPAL_BENCHMARK_LAYER=instructions Rscript dev/run-benchmark-instructions.R`
with the same environment. To reproduce PR timing, install BASE and HEAD in
separate libraries, set `OPAL_BENCHMARK_BASE_LIBRARY` and
`OPAL_BENCHMARK_HEAD_LIBRARY` to their absolute paths, and run
`OPAL_BENCHMARK_LAYER=timing-ab OPAL_BENCHMARK_TIMING_PROFILE=smoke OPAL_BENCHMARK_ROUNDS=5 Rscript dev/run-benchmark-ab.R`
(the script sets the layer itself; without it, the R-side cases would run
the allocation probe and `io_yft_setup` its warm-up run).
For the full suite use `OPAL_BENCHMARK_TIMING_PROFILE=full` and
`OPAL_BENCHMARK_ROUNDS=10`. Both retain the 10% threshold and fail timing only
when the lower 95% ratio confidence bound exceeds 1.10. Do not reuse a loaded package between
revisions. Workflow artifacts retain measurements and environment metadata;
the job summaries report results even when a regression fails. Re-running a
workflow deletes the previous attempt's artifacts (its job summary remains), so
download them before re-running.

For the R-side cases, which run R code only, `timing-ab` fails on memory only
when **both** `peak_rss_bytes` and `peak_heap_bytes` rise beyond `tolerance` and
by 5 MiB or more. `peak_heap_bytes` is the R heap reached during the measured
runs above what was in use before them (the "max used" cells of `gc()` after
them, less the cells in use at `gc(reset = TRUE)` just before, times their size;
the maxima of the two kinds of cell are added). Each measure alone moves with
the timing of R's collections for unchanged code; an increase held by
`opal_setup()` raised both in every build tried, while PR 383 raised only the
RSS. When only one rises, both are reported and a warning names it. Both can
still jump together (`io_yft_data` has two levels of both), so read a failure
against its rounds (`rounds.csv`). `performance-accepted` waives a failure as
for any memory metric. On pull requests only `io_yft_setup` and `opaka_setup`
of these cases run in the A/B. The A/B does not cover their memory outside the
measured runs (building inputs, warm-up), and native memory in them that does
not move the R heap is checked only by the `memory` job's RSS against the
committed baseline. The other cases build tapes or fit, where native memory
shows only in RSS, and are gated on RSS alone.

Each round of the A/B holds another small amount of memory from before the case
is built (0, 0.25, 0.5, 1 and 2 MB, then again from 0; the same for BASE and
HEAD; column `held_mb` of `rounds.csv`). When R collects, or lets its heap grow,
depends on the last quarter of a megabyte in use before, so the same code has
levels of peak RSS about 10% apart. Without the held amounts each revision
stays on one level in every round, and a change that allocates nothing more can
fail: #442 measured 228 against 208 MiB on `io_yft_fn` and `io_yft_gr`, whose
peak is that of building the object, with 0.1 MB more in use after the build.
The median of the rounds is now one over several levels. Limit, medians and
metrics are as before, and the `memory` job holds nothing. To see whether a
failure is such a step, compare the rounds: a real rise shows in all of them.

Five amounts are still few. So a case gated on RSS alone (not the R-side cases)
whose median of these rounds is over the limit has a second step: both revisions
are measured at ten more amounts (0.15, 0.35, ..., 1.95 MB), and the median of all
its rounds decides, with the same limit. It is decided once; there is no third
step. The log and the summary give both medians, and `rounds.csv` has every round
(column `step`). Only peak RSS uses the second step: times, allocation and the
other metrics are those of the first. It adds 4 to 5 minutes for each such case
of IO YFT.

The gate stays a coarse one. In percent of comparisons that fail, resampled from
192 hosted measurements of `io_yft_fn` and `io_yft_gr` (186 to 238 MiB, three
revisions with the same memory), on average over the levels that BASE can have:

| rise of the peak | none | 15 MiB | 25 MiB | 35 MiB |
| --- | --- | --- | --- | --- |
| nothing held (before) | 11 | 36 | 59 | 78 |
| five rounds, and ten more over the limit | <0.1 | 7 | 57 | 93 |

So a rise below about 15% can pass. Allocation and the tape sizes of the same run
are exact, and tell more about a small one.

The default regression tolerance is `0.10` (10%). The exception is peak RSS
against the committed baseline in the `memory` job, which fails above +20%, or
above `tolerance` if that is larger (Known limitations, below); same-runner A/B
peak RSS uses `tolerance` (for the R-side cases, only together with the R heap,
above). Manual
dispatch accepts a
`tolerance` fraction and an `update_baseline` boolean. Set `update_baseline` to generate candidate
baselines, or set `OPAL_BENCHMARK_UPDATE=true` locally. Download the artifacts,
review the measured changes and metadata, and explicitly merge the memory
artifact's `baseline.rds` and instruction artifact's `instructions.rds` before
committing. The committed `tests/testthat/_benchmark/baseline.rds` stores all
layers together in its `results` table; `instructions.rds` is an intermediate
artifact, not a second tracked baseline. The workflow never commits or pushes.
Baselines are measurements,
not universal constants: refresh them on the documented Ubuntu environment
after changes to the runner image, R, dependencies, or benchmark definitions.
Do not treat measurements from another machine as calibrated hosted baselines.

With the same environment as above, explicit regeneration commands are:

``` sh
# Regenerate measured baselines (20 timing samples for the engine cases; the
# script leaves out the R-side cases, see below).
OPAL_BENCHMARK_FULL_FITS=true Rscript dev/update-benchmark-baseline.R 20
# Regenerate deterministic replay trajectories after reviewing model changes.
Rscript dev/update-benchmark-trajectories.R opaka bet io_yft
# Produce reviewable instruction measurements without gating against old values.
OPAL_BENCHMARK_UPDATE=true OPAL_BENCHMARK_LAYER=instructions \
  Rscript dev/run-benchmark-instructions.R
# Regenerate memory/timing baselines and merge reviewed instruction measurements.
OPAL_BENCHMARK_FULL_FITS=true \
  Rscript dev/update-benchmark-baseline.R 20 benchmark-out/instructions.rds
```

Dispatch a refresh with `base_ref` set to the commit of the baseline it replaces
(`git_sha` in the metadata of `baseline.rds`), so that `timing-ab` times both versions
on one runner:

``` sh
gh workflow run benchmark.yaml --repo N-DucharmeBarth-NOAA/opal --ref dev \
  -f update_baseline=true -f timing_profile=full -f base_ref=<git_sha>
```

The committed times come from whatever runner GitHub gave: a difference between two
baselines can be the machine. Report slowdowns from `timing-ab`, not from them.

`dev/update-benchmark-baseline.R` runs the harness as a plain script, and the
R-side cases (`io_yft_{data,config,legacy,setup,build}`,
`opaka_{legacy,setup,build}`) then measure a different peak RSS from the one
the `memory` job measures through `testthat::test_local()` (for example
`opaka_build` 1.2e7 against 1.2e8 bytes), so rows measured by the script fail
the +20% limit in CI. The script therefore leaves them out of its default
selection and refuses them when named in `OPAL_BENCHMARK_CASES`. Take their
rows from the `memory` job in update mode (dispatch with `update_baseline`, or
`OPAL_BENCHMARK_UPDATE=true Rscript -e 'testthat::test_local(filter =
"benchmark-models")'` on a hosted-like runner with all cases) and merge only
those rows, keeping the others as they are.

For a dispatched update, extract the reviewed `benchmark-memory` and
`benchmark-instructions` artifacts, then explicitly combine them, recording the
reviewed run/attempt/artifact URLs:

``` sh
Rscript dev/combine-benchmark-baseline.R \
  benchmark-out/memory/baseline.rds benchmark-out/instructions/instructions.rds \
  --hosted https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/<run>/attempts/<n> \
  https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/<run>/artifacts/<id>
```

The script requires all eight instruction cases and every memory, timing and
fit-count metric. A partial artifact cannot replace layer-wide provenance.

For an intentional A/B time or memory regression, explain the trade-off in a nonempty
`Performance rationale: ...` line in the PR description. A repository maintainer
with `maintain` or `admin` permission may apply `performance-accepted`.
Label additions/removals and PR description edits retrigger the workflow, so
removing acceptance re-enables the gate. Before checking out PR code, the workflow checks the live PR
label, rationale, latest label actor, and that actor's current repository
permission through the read-only GitHub API. Missing evidence or API failure
keeps the gate enabled. This exception covers the same-runner A/B comparison
only; it does not suppress measurements or waive the committed-baseline memory
gate, fit-count, fit-outcome or convergence regressions, or instruction regressions. Fork PRs use `pull_request`, not
`pull_request_target`, and receive no elevated token.

#### Hosted calibration and validation (2026-11-04)

Validation ran on the PR branch through a temporary push trigger, since
`workflow_dispatch` needs the workflow on the default branch. Each pushed
commit selected jobs and settings in its message. A temporary, opt-in
injection mechanism provided the regressions. The trigger and the injection
code were removed afterwards (`498ef62` and the following commit). All runs
used Ubuntu 22.04, R 4.5.2 and one OMP/OpenBLAS/MKL thread. Hosted runners
varied between Intel Xeon 8370C/8573C and AMD EPYC 7763/9V45/9V74.

| Scenario | Commit | Run | Result |
| --- | --- | --- | --- |
| A1 calibration (`update` mode) | `7ea4c1f` | [41895537099](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/41895537099) | `memory` and `instructions` succeeded; [memory artifact 13356907664](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/41895537099/artifacts/13356907664) (Intel Xeon 8370C), [instruction artifact 13356677878](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/41895537099/artifacts/13356677878) (AMD EPYC 7763). Combined into the committed 136-row baseline (`2ec851e`). |
| A2 noise, BASE=HEAD smoke, 5 rounds | `9db1de8` | [41904602801](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/41904602801), attempts 1–5 | 5/5 passed; see the table below. |
| B1 +15% computational slowdown on HEAD | `0c22771` | [41922666176](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/41922666176) | `instructions` failed on all four cases (ratios 1.150–1.157). `timing-ab` failed on `opaka_fn` and `opaka_gr`; IO YFT was slower but not detected (below). |
| B2 memory: hold max(15% of baseline, 6 MiB) | `4dd74b2` | [41922799259](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/41922799259) | `memory` failed only on the four injected cases. |
| B2b perturbed `opaka_fit` start on HEAD | `02b76eb` | [41922920727](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/41922920727) | `timing-ab` failed on `opaka_fit`: `fn_evals` 315→917, `gr_evals` 258→814, `iterations` 255→812, `mem_alloc_bytes` 1.84×. Timing passed. |
| B3 clean, injection removed | `ff3e082` | [42069709377](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/42069709377) | All three jobs passed: timing ratios 0.98–1.00 (highest upper bound 1.026), `opaka_fit` counts identical, instructions within 0.15%. |

PR-event runs also passed at `40b3db6` ([41891944073](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/41891944073),
first verified `pr-merge` comparison), `9db1de8`
([41904613006](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/41904613006), first with the `opaka_fit` count gate) and
`ff3e082` ([42069724617](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/42069724617)). PR runs superseded by a later push
were cancelled, as designed, and are not evidence.

A2 timing ratios (HEAD/BASE median, with 95% paired-bootstrap interval):

| Attempt | Runner | `opaka_fn` | `opaka_gr` | `io_yft_fn` | `io_yft_gr` |
| --- | --- | --- | --- | --- | --- |
| 1 | Intel Xeon 8573C | 1.000 (0.997–1.000) | 1.002 (0.993–1.002) | 0.946 (0.906–0.985) | 0.986 (0.976–1.054) |
| 2 | AMD EPYC 9V74 | 0.999 (0.994–1.000) | 0.999 (0.997–1.020) | 0.999 (0.999–1.000) | 1.000 (0.995–1.005) |
| 3 | not recovered | 0.999 (0.995–1.002) | 1.000 (0.992–1.005) | 1.004 (0.998–1.006) | 0.995 (0.990–0.998) |
| 4 | not recovered | 0.916 (0.901–1.088) | 0.997 (0.966–1.103) | 0.999 (0.929–1.094) | 1.005 (0.939–1.092) |
| 5 | AMD EPYC 9V74 | 0.999 (0.999–1.009) | 1.005 (0.996–1.008) | 0.995 (0.873–1.007) | 0.996 (0.993–1.002) |

No attempt came near a false failure (highest lower bound 1.004). Attempt 4
was noisy, with upper bounds up to 1.103. Re-running deleted the artifacts of
attempts 3 and 4, so their rows come from the retained job summaries.

B1 timing results on an AMD EPYC 9V45 (20 injected measurements, HEAD only):

| Case | Ratio | 95% interval | Gate |
| --- | --- | --- | --- |
| `opaka_fn` | 1.152 | 1.133–1.238 | failed |
| `opaka_gr` | 1.143 | 1.116–1.203 | failed |
| `io_yft_fn` | 1.134 | 1.066–1.251 | passed (warned) |
| `io_yft_gr` | 1.140 | 1.092–1.180 | passed (warned) |

In B2, `mem_alloc_bytes` and `structural_bytes` failed for all four
injected cases. Peak RSS failed for `opaka_fn` (2.12×), `opaka_gr`
(2.13×) and `io_yft_gr` (+42 MB, 1.115×). For `io_yft_fn` it rose 32 MB
(1.086×) and passed. The rise exceeded the 5 MiB floor but not 10% of the
368 MB baseline.

Unit tests (`test-performance-gates.R`, `test-benchmark-models.R`) cover
the comparison logic: the 10% threshold, the 20% committed-baseline peak-RSS
limit, the 5 MiB RSS floor, same-runner fit
counts, paired-bootstrap intervals, baseline merging and A/B provenance. The
hosted runs above show the same gates working end to end on GitHub runners.

#### R 4.6.2 recalibration (2026-12-01)

The move to R 4.6.2 with RTMB 2.0 and TMB 1.9.25 replaced the committed
baseline and the benchmark trajectories. Since only opal's own repository
can dispatch `benchmark.yaml`, the `memory` and `instructions` jobs ran in
update mode through a temporary push trigger on a mirror of the PR branch
(opal-sandbox run
[46556002290](https://github.com/N-DucharmeBarth/opal-sandbox/actions/runs/46556002290),
AMD EPYC 9V74 for both jobs). Against the 2026-11-04 baseline:

- instruction counts are unchanged (ratios 0.997–1.000), so per-call work is
  the same;
- nlminb under R 4.6.2 needs fewer evaluations: Opakapaka 259 → 128
  iterations, IO YFT 576 → 298, BET 1519 → 596;
- allocations are unchanged; peak RSS rose by about 13 MiB on the
  Opakapaka cases;
- committed wall times differ by CPU (Intel Xeon 8370C before) and remain
  reference values only.

The `benchmark` run on the PR itself is the A/B check of `dev` against the
branch on R 4.6.2.

#### Baseline refresh of 2026-12-25 (end of stage 1a)

All rows were measured again on `dev` ca85ff29 (run
[51818380145](https://github.com/N-DucharmeBarth-NOAA/opal/actions/runs/51818380145),
memory job on AMD EPYC 7763). Against the baseline before it:

- instruction counts (ratios 0.999-1.004), tape sizes, and the evaluations of
  the Opakapaka and IO YFT fits are the same;
- `bet_fit` has other counts and times, because it measures a real fit now;
- `io_yft_setup` allocates 26% less, `io_yft_config` 60% less and
  `opaka_setup` 14% less; no case allocates over 4% more;
- peak RSS is 0.82 to 1.10 times what it was;
- the committed time of `io_yft_makeadfun` is 1.58 times what it was. That is
  the runner: on one machine, opal 0.1.5 (eee199ae) and ca85ff29 both take 13 to
  17 s.

#### The cases of the new engine (#301, 2026-12-31)

Validation ran in the fork through a temporary push trigger
([53008333713](https://github.com/N-DucharmeBarth/opal/actions/runs/53008333713)), with one
library installed twice. In six runs on five types of processor every case passed, with
ratios from 0.97 to 1.03. With an engine whose tape has some 14% more operations, only the
cases of the new engine failed, with ratios of 1.31 to 1.40; the case with random effects
failed on the size of its tape alone. Its time is that of the Hessian of the random
effects: with the same operations on the recruitment deviations it failed too, at 1.21
([53015814074](https://github.com/N-DucharmeBarth/opal/actions/runs/53015814074), which also
passed the PR profile on equal code and the `memory` job against the new rows).
The rows of these cases in the baseline are from the same run (memory: Intel Xeon 8370C),
with the instruction counts of all eight cases.
The row of `opaka_setup` is from
[53028550196](https://github.com/N-DucharmeBarth/opal/actions/runs/53028550196): checks added
to set-up since ca85ff29 had raised its allocation by 9.5%.

#### Known limitations

- **PR timing sensitivity.** Timing fails only when the lower interval bound
  exceeds 1.10. Five rounds reliably catch about 15% on the Opakapaka cases,
  but on the noisier IO YFT cases only slowdowns of roughly 20–25% or more.
  Doubling the rounds would narrow intervals by about 30%: still short of
  reliable 15% detection for IO YFT, and 5 to 10 more minutes for each pull request.
  Smaller slowdowns of the `fn` and `gr` cases are caught by the instruction
  counts, which run daily (below). The instruction counts cover only the
  `fn` and `gr` cases of Opakapaka and IO YFT on either engine, not the setup cases: creep in `opal_setup()` shows only at a
  baseline refresh or in a manual `base_ref` A/B run. `io_yft_setup` has seven
  rounds in `timing-ab` (not five): with five, one noisy pair can mask a +27%
  slowdown (simulated detection 90% at 5% and 56% at 8% run-to-run noise).
- **Tape construction is not timed on pull requests.** Tried in PR 423 with
  `opaka_makeadfun`: on equal code HEAD measured 0.88 of BASE in all five rounds
  (interval 0.865 to 0.888). A process builds this tape in one of two times about 12%
  apart, so the check could fail a pull request that changes nothing. A new case for
  the smoke profile first has to pass several hosted runs on equal code.
  `io_yft_walk_makeadfun` and `opaka_walk_makeadfun` passed six such runs (#301,
  2026-12-31), but the intervals of the first reached from 0.88 to 1.10, and it adds 3
  to 5 minutes: it stays in the full profile. What grows
  with the work of a build is gated in the `memory` job for all three models:
  allocation and the sizes of the tape.
- **Peak RSS against the committed baseline.** Peak RSS of the same tree
  differs by about ±10% between hosted runners (the IO YFT cases, about
  180–200 MiB since #172, read 1.00–1.12 × one baseline in #177), so the
  `memory` job fails peak RSS only when it exceeds the committed baseline by
  both 5 MiB and 20%: a creep check, not a 10% gate. The six smoke cases
  (`opaka_fn`, `opaka_gr`, `io_yft_fn`, `io_yft_gr`, `io_yft_setup`,
  `opaka_setup`) are still gated at 10% by the same-runner A/B (median of
  five rounds; the two setup cases' memory only on RSS and R heap together).
  Other cases
  (BET, tape
  construction, reports, `sdreport`, trajectories) can rise 10–20% unnoticed,
  and a baseline refresh resets the reference. Structural size, and allocation
  outside the fit cases, still gate them at 10%. For a PR likely to change
  memory, dispatch `benchmark.yaml` on its branch with `base_ref` and
  `timing_profile: full`, which compares peak RSS BASE versus HEAD on one
  runner for every case except `io_yft_fit_evals`: that fit runs only once per
  revision, for its counts, and the A/B keeps only its counts.
  A same-runner gate on every case's peak RSS (#177's option 3) is not
  implemented. It would either install BASE in the `memory` job (about
  doubling its ~6 minutes of measurement and repeating `timing-ab`'s BASE
  selection) or add an RSS-only pass over the non-smoke cases to the smoke
  profile of `timing-ab` (reusing its libraries and waiver, but within the
  60-minute PR step limit; the step now takes 13–22 minutes). Before choosing
  its limit, measure each case's single-run HEAD/BASE spread in BASE=HEAD
  hosted runs: one run per side may be too noisy for 10% on the smaller cases
  (Opakapaka medians of five rounds reached 1.07). Revisit it if an RSS
  regression outside the smoke cases slips through.
- **Runner hardware varies.** Fit counts and fit allocations depend on the CPU,
  so they are compared BASE versus HEAD on one runner, never against the
  committed baseline. Committed timing rows are reference values, not gates.
- **The harness is part of the PR.** `timing-ab` runs the benchmark harness
  from the HEAD checkout, so a PR can change its own gate. Review changes to
  `tests/testthat/helper-benchmark.R`, `helper-performance.R` and
  `dev/run-benchmark-*.R` as changes to the gate.
- **Untested dispatch path.** `workflow_dispatch`, including `base_ref`,
  cannot run until the workflow reaches the default branch. The same jobs ran
  through the temporary push trigger, but the dispatch inputs themselves are
  not hosted-tested.

#### Required checks (maintainer handoff)

Branch protection is configured in repository settings, not by this workflow.

- Require `memory` and `timing-ab` on `dev` and `main`.
- Do not require `instructions`. It is skipped on PRs, and a skipped status
  is not evidence of a measurement. It runs daily against `dev` (all jobs run
  on Mondays; the other days run only `instructions`). For a PR expected to
  affect speed, a maintainer can dispatch the workflow on the PR branch to get
  instruction counts before merging.
- `performance-accepted` waives only A/B timing and memory failures. It never
  waives fit-count, fit-outcome, convergence or instruction regressions; those need a reviewed baseline
  refresh or a fix.
- When a daily instruction run fails, the regression is already on `dev`.
  Bisect the merges since the last passing run.

## Numerical changes

The golden test (`tests/testthat/test-golden-opaka.R`) compares the objective, gradient, and every `REPORT()` element of the 'opakapaka quickstart model against a stored reference, at both the starting values and the MLE. It also checks that the reference file was produced under the current `.opal_model_scientific_version`, and that the bundled example fit is compatible with the current model. `read_opal_fit()` uses the scientific version to identify fits created under an earlier model contract. The model's inputs are a fixed copy, already prepared (`tests/testthat/_fixtures/opaka-inputs-fixed.rds`, #433), so the golden test does not see a change in data preparation: `test-opaka-example.R` does, which compares the inputs that `opaka_quickstart_inputs()` prepares with that copy.

A numerical change is any change that alters the objective, gradient, or reported quantities for an existing model configuration. Examples include changes to dynamics, likelihoods, priors, data preparation, parameter transformations, or default values.

Any change that alters model numerics follows the regeneration protocol:

1. Show the golden test failing.
2. Document the change in `NEWS.md`.
3. Bump `.opal_model_scientific_version`.
4. Regenerate `tests/testthat/_reference/opaka-quickstart.rds` with `data-raw/make-test-references.R`.
5. Regenerate `inst/extdata/opaka_quickstart_fit.rds` with `data-raw/generate-opaka-quickstart-fit.R`. The script polishes the fit with Newton steps and stops unless it passes `opal_check()` with a maximum gradient below 1e-5.

All five steps belong in the same pull request. The pull request description should include the golden test failure from step 1 and explain why the new values are correct, for example through comparison with a reference model, an analytical result, or a targeted test of the changed component.

Additional rules:

- Do not resolve a golden test failure by loosening tolerances.
- If a change is not intended to alter numerics and the golden test fails, treat the failure as a bug.
- Adding a new `REPORT()` element does not require regeneration. Removing or renaming one does, because the golden test checks that all reference elements are still reported.
- For changes that could affect estimation performance, run the simulation self-tests and report the results in the pull request.

## NEWS.md

Add entries under the development version heading at the top of `NEWS.md`, following the existing format: the date, a link to the commit, and a short description of the change and its consequences. For numerical changes, state that previously saved fits use the earlier scientific model contract.

## Vignettes

- Package vignettes in `vignettes/` are built by pkgdown and should run quickly. Expensive computations, such as MCMC, should use pre-computed results cached in `inst/extdata/`, or be guarded with `!identical(Sys.getenv("CI"), "true")`.
- Longer development workflows, such as the WCPO bigeye tuna case study and the regression baseline, are in `dev/vignettes/` and are not built with the package. Articles that show an exact replication of an earlier opal version also go there; a user article shows the way to build a model that we recommend.
- In every article and report, show data, fits and diagnostics before stock status. Management quantities (biomass, depletion, status against reference points) come after them. A bridging analysis or a comparison with another platform may show them alongside, because matching them is the point; say so in the article, and still lead with fits and diagnostics.

## Continuous integration

GitHub Actions run `R CMD check` on Ubuntu (vignettes are not built during the check), regenerate documentation, run simulation self-tests, and build the pkgdown site. The release pkgdown site is deployed from `main`; pushes to `dev` build and
deploy development documentation under `/opal/dev/`. Both builds check local
links and retain the rendered site as a workflow artifact. Development
vignettes under `dev/vignettes/` are run deliberately, separately from the
three package vignettes.

## Coding agents

Repository conventions for coding agents are in `.github/copilot-instructions.md`, and apply to any agent used on the repository. Agents planning or reviewing work also check the work against `dev/DESIGN.md`. When assigning an issue to GitHub Copilot, select `dev` as the base branch (the default is `main`). Agent-authored pull requests are reviewed to the same standard as any other, including the numerical-change protocol.

## License

opal is released under the GNU General Public License, version 3 or later. By contributing, you agree that your contributions will be licensed under the same terms.

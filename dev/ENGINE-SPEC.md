# opal engine specification (stage 1b)

How `opal_setup()` turns the configuration tables into engine inputs, and what
the engine computes from them. `dev/CONFIG-SPEC.md` stays the contract of the
tables; this document does not repeat it. The design is `dev/DESIGN.md`
(sections 2, 5-7 and 9). This document follows the pull request that revised
it in December 2026 and is merged after it. Every stage 1b pull request is
checked against both specifications (#296).

Status: draft until merged into `dev`. Objects, fields and settings marked
**new** do not exist in the package at the time of writing. Rules are
numbered, not always in order; cite them as "ENGINE-SPEC R5" (CONFIG-SPEC
uses R1-R16 for its reservations).

*(proposed, #n)* means the same as in DESIGN.md: the project lead has not
agreed it, and issue n settles it. At the start of a rule it covers the whole
rule, at the end of a sentence that sentence, and between two sentences the
rest of the rule. Rules without it follow a decision of DESIGN.md section 9,
one of its invariants, or CONFIG-SPEC (section 13.1). Names and columns of new
objects are proposed throughout (#296).

## Contents

1. Scope and status
2. Layers and objects
3. Engine inputs
4. The walk
5. Catch and the cap
6. Observations and likelihoods
7. Recruitment deviations and bias adjustment
8. Catchability
9. Settings, migration, seasons and `min_age`
10. Outputs
11. Removal of the 0.2.0 engine and contract v7
12. Tests that define done
13. Decisions and open questions
14. Sources

## 1. Scope and status

Stage 1b runs the feature set of opal 0.2.0 from the tables, on a new engine
that walks a list of events. It adds what the tables below list and what
DESIGN.md section 8.1 moved into it: contract v7 and the rebuild of saved
fits, the `get_*()` outputs and plots, projections at 0.2.0's scope and the
deviation map. Setup hardening (#316) and Newton steps for random-effect fits
(#314) need no rule here.

**R1.** One engine. The new engine replaces `opal_model()`; the 0.2.0
engine, the adapter (`.opal_adapter()`) and the legacy record
(`cfg$legacy`) are removed at the end of the stage (#309, section 11).

**R2.** Objects built on the new engine carry the contract
`opal_model_contract_v7` (**new**; `"opal_model_contract_v6"` today) from the
first pull request that builds them, with no development label *(proposed,
#296)*. *(proposed, #301)* Until the 0.2.0 engine is removed (#309) both run side by
side: `opal_setup(cfg, engine = "0.2.0")` is the default, and
`engine = "event_walk"` chooses the new one. An exported function that does not
work on a v7 object yet stops with `opal_engine_unsupported`; one table
(`.opal_engine_functions`) says which.

Stage messages of CONFIG-SPEC section 9.5 that stage 1b lifts, in full or in
part:

| Id | What runs from 1b | What stays rejected | By |
|---|---|---|---|
| `stage_year_start` | everything it covered (R14) | | #298 |
| `stage_vector_basis` | everything it covered: the version's `basis` decides | | #298 |
| `stage_catch_timing` | several pulses per fleet and step at `(s - 1) / n`, `n` equal seasons per step | other fractions (stage 6) | #308 |
| `stage_observation_timing` | observations at those fractions | other fractions (stage 6) | #308 |
| `stage_composition_form` | catch-weighted compositions and `length_time = "pulse"` with those pulses (one age-length key, so the same as `"observation"`) | with other fractions (stage 6) | #308 |
| `stage_biology_timing` | `biology_timing = "auto"` at those fractions, with start-of-step biology | `"exact"` and `"interpolated"` there (stage 5) | #308 |
| `stage_selectivity_form` | `"fixed"` with `selectivity_at_age` rows | `selectivity_at_length`; splines (stage 5) | #308 |
| `stage_versions` | per-step versions of `"fixed"` selectivity at age | per-step versions of estimated selectivity, growth and M | #308 |
| `stage_recruitment` | `deviations = "per_year"`; `"per_event"` with one `recruitment` row | several rows, delays, other fractions (stage 7) | #361 |
| `stage_random_effects` | random rows that are free before the last phase | random effects on other parameters | #281 |
| `stage_outputs` | all but those in the next column | `fishing_mortality_*` (stage 3); `vulnerable_biomass` of a fleet *(proposed, #303)* (R45) | #303 |

The one-sample limit on compositions (#347: one sample per fleet, type and
step) goes with #300. So does the rule that `distribution`, `n_cap`,
`add_to_comp` and `tails` take one value per component (`setup_likelihood`)
*(proposed, #300)*: each fleet has its own, and its theta follows its
distribution. 0.2.0's engine keeps the rule. *(proposed, #300)* The import places several samples of
one fleet, type and step in successive months of the step, because
`data$compositions` is keyed by month; `legacy_sample_collision` stays for
more samples than the step has months. All other stage messages are unchanged.

**Precedence.** From stage 1b this document wins over CONFIG-SPEC on what the
engine does. These sentences there are superseded (a marked row, once the rule
is agreed), and are corrected by the pull requests that implement the rules:

| CONFIG-SPEC | Sentence | Now |
|---|---|---|
| 3.4 | columns of `compositions` | R54: `constant_added` *(proposed, #363)* |
| 5.3, 5.4, 5.13 | catch timing written by `opal_config()` stays when the catch method changes; `origin` is informational (for these rows setup reads it) | R12 *(proposed, #298)* |
| 5.9 | `share` "only for elements within one version" (corrected with this document) | R16 |
| 5.9 | the default catchability prior is lognormal with SD 1.5 | R38 |
| 5.10 | `distribution`, `n_cap`, `add_to_comp` and `tails` take one value per component | section 1 *(proposed, #300)* |
| 5.12 | `recruitment_deviation` is `rdev_y` in the engine | R33 (`rdev_est`, decided 2026-12-30; the map *(proposed, #361)*) |
| 5.12 | stage 1b "removes centring from the engine" | R37 |
| 5.2, 6.1, 9.3 | `min_age` followed `dt`; `opal_config()` had no argument for it | R43 (#360) |
| 6.1 | `init_from()` writes `parameters.init` only | R35 *(proposed, #373)* |
| 8.2 | `n_season > 1` and `sel_fa_external` are not imported | R42 |
| 8.2, 9.6 | two samples of one fleet and type in one step are an error (`legacy_sample_collision`) | only when the step has too few months: section 1 *(proposed, #300)* |
| 8.4, 8.5 | `cfg$legacy` keeps values the tables cannot hold | R48 |
| 9.5 | stages of the messages in the table above | section 1 |

## 2. Layers and objects

| Object | Made by | Holds |
|---|---|---|
| `opal_config` | `opal_config()`, verbs, `opal_from_legacy()` | the data and the configuration tables |
| `opal_setup` | `opal_setup(cfg)` | `config`, `messages`, `engine`, `engine_inputs` |
| `opal_obj` | `opal_obj(setup, ...)` | the engine inputs, the stored configuration, and later the fit. *(proposed, #301)* The parameters, map, random set, bounds (as the optimizer takes them) and phases are elements of the object and not of its `engine_inputs`, so each is stored once |
| runtime | the runtime builder | the RTMB tape for one set of data and settings (R7) |

**R3.** *(proposed, #296)* `setup$engine_inputs` (**new**) replaces
`setup$inputs`, and `setup$engine` becomes `"event_walk"` (**new** value).
*(proposed, #301)* Until #309 this holds for `engine = "event_walk"`; with
`"0.2.0"` the setup has `inputs` as before and no `engine_inputs`. The inputs are plain R: built and tested with no RTMB call
(invariant 3).

**R4.** The engine reads `engine_inputs` and the parameters, nothing else: no
R options *(proposed, #296)*, no configuration table. It never tests for a
preset. Where this document says "under the legacy preset", setup selects a
named form (for example the centred index prediction, or the constant in
numbers) and writes it in `options` or in the record.

**R51. Readability.** The engine reads like the model. One function per
process; names and symbols are those of the documented equations, with a
comment citing them. Validation, defaults, unit conversion and legacy
handling belong in setup. A change that makes engine code longer or harder
to follow gives its reason in the pull request, and every pull request that
touches the engine gets a readability check.

**R5.** *(proposed, #301)* The object stores its configuration tables, and the
identity hash includes them. The `outputs` table is hashed apart, so reported
quantities can be added after a fit while the rest of the configuration still
matches (#303). *(proposed, #303)* The engine's rows for them are made from
the table when a tape is made, like the parameters and the map, and are not in
the stored inputs; the runtimes kept for the session have the table in their
key. `opal_estimates()` and `opal_data_weights()` read the stored
tables when `cfg` is not given. The identity leaves out what does not change
the model: the phases, the `origin` of parameter rows, the record of an
import (`legacy`), and the class and row names of the tables (a tibble, a table
read with readr and a data frame with the same columns are one model). The object also names its engine by a checksum of the code
that the objective uses, the functions of the forms and of the composition
likelihoods included; a different one is a warning on reading, a different contract
an error.

**R6.** *(proposed, #301)* On an object made from a setup, `opal_update()` of
`data`, `parameters`, `map`, `bounds`, `random`, `priors` or `lambdas` is an
error (`opal_update_configured`) that names the verbs to
use instead: the tables would no longer describe the model. The `outputs`
table is the exception: `opal_update(x, outputs = )` puts a new one on a
fitted object, keeps the fit and the draws, and runs `sdreport()` again
(#303). *(proposed, #303)* It optimises nothing but the random effects at the
stored estimates, and is an error (`update_outputs_objective`) when the model
does not give the stored objective there. Functions that change the map themselves (`opal_profile()`) rebuild
internally (R35): a point of a profile has the fit's `config` and
`engine_inputs`, its own map and bounds, and an element `pinned`, part of the
identity, with what is held (`at`: names, value and unit of `opal_estimates()`,
and the place and value in the engine's vectors) and the parameter list that follows from the configuration
(`configured`). Its configuration alone is another model, so whatever goes back
from an object to its configuration looks at `pinned`. When the signature
differs, the inputs that are made again get the same elements held before they
are compared. A stored point (class `opal_point`) is without what describes the
configuration (`config`, `engine_inputs`, `configuration`), which it has from
its fit; `opal_derived()` puts these back, and a migration of an object migrates
its stored points as whole ones.

**R52. Simulation and residuals.** Every model can be simulated from and can
give one-step-ahead residuals. No optimisation, likelihood form or estimation
mode may remove or narrow either. Both use the function that fits the model,
with every cell (R7), and are tested on every bundled model and every
distribution.

**R55. Statistics before speed.** Statistical correctness comes before
computational gains unless the project lead decides otherwise for a named
case. An optimisation gives the same likelihood as the plain form (R30); one
that does not is a change of the model, and is proposed as one, with its
effect on estimates measured.

**R7. One function per likelihood.** (Decided 2026-12-22.) Each likelihood is
one function, used for fitting, simulation and one-step-ahead residuals. There
are no separate forms or builds for a purpose. Observations are marked with
`OBS()`, and RTMB gives simulated and residual data classes of their own
(`simref`, `osa`), so the function can tell which it is doing:

| Branch | Used by | Cells | What is particular |
|---|---|---|---|
| fitting (ordinary numbers) | fits, profiles, MCMC, standard errors | those with a count above 0 (R31) | lean (R30) |
| simulation (`simref`) | `simulate()`, `opal_simulate()` (#363) | every cell | n rounded up or down at random (R56); what is drawn: R54 |
| residuals (`osa`) | `opal_osa()`, any later residual method | every cell | whole counts for the multinomial and Dirichlet-multinomial (R56), proportions for the Dirichlet; density split into conditionals |

A shortcut is a branch used for fitting only, and exact for the objective. The
data may differ between the uses (whole counts for residuals, R56), not the
code. When they differ, the same function is taped again, and a build is kept
under a key that includes its data. No user option selects a branch. The rules
for simulated data and residuals are the same under both presets (decided
2026-12-22).

*(proposed, #296)* The observations are two flat vectors of `engine_inputs`,
`index_obs` and `comp_obs`. Each is marked once, by the objective, after the
density of the deviations and before the walk (#300), and the records hold
positions into it (section 3.4): RTMB refuses a second `OBS()` in a loop over
records.

*Residuals with random effects* (#300; the numbers are RTMB's by decision of
2026-12-24, opal has no sum of its own). `opal_osa()` calls
`oneStepPredict(method = "oneStepGeneric")` once for the index, once for the
whole-count cells and once for the Dirichlet cells, in the order of the
observations, each given all of its series before it; the other series are held
at their values. Cells that are not asked for and lie between others, by a
choice of fleets or years or because they are of the other kind, split a call.

* **A failed evaluation is a blank, never a number.** RTMB walks up and down
  from the observed value and stops where the probability has changed enough.
  TMB 1.9.25 also stops, without a warning, where the model has no finite
  value, and gives a finite but wrong residual. The only sign is a line that
  `tmbprofile()` prints when its own argument `trace` is 2. opal therefore reads
  what is printed. An observation whose walk failed at a point is blank with a
  reason, also an index value whose other walks agree. If anything else is
  printed than one walk up and one down for each observation, all residuals of
  the call are blank. Once per session a tiny model that fails on purpose shows
  whether TMB still prints this; if not, a warning says so (`osa_steps_unreadable`)
  and there are no such residuals of indices and counts. This is a workaround
  for what was reported to TMB in https://github.com/kaskr/adcomp/issues/428;
  it is replaced once TMB warns. `parallel` is never used, because the lines
  would mix.
* **What the calculation takes from the model.** The rule of 1e-4 (R56), how far
  a sum over counts goes, the scale of a logit and the reason of a blank depend
  on theta x p of the bin and of those after it. They are taken at the random
  effects found from what the residual itself is given: the compositions before
  the bin, bins of the same sample included and of every distribution, and all
  of the other series. That is one inner optimisation and one evaluation of the
  whole walk per bin of the two Dirichlet distributions, to be counted in the
  time that `opal_osa()` expects (#312); the multinomial uses none of these
  values. At the random effects
  fitted to all data a later sample decides: it blanked a residual of 0.89, and
  in a model with much stronger effects than recruitment ended a sum too early,
  0.96 where the exact value is at most 0. If they are not found the bin is
  blank with a reason. The random effects in `parameters` are only where the
  optimisations start.
* **What is not seen.** An inner optimisation that ends in a wrong but finite
  minimum prints nothing. Nor is it seen when two values of the random effects
  fit what a residual is given: the optimisation finds one of them, or the
  probabilities of the counts have two peaks and the sum ends between them, for
  the multinomial too. An ordinary residual can then be wrong and shown, -11.0
  where -1.18 is exact, and the second scale of a Dirichlet does not notice. In
  artificial models whose bins follow exp(a + b u), each with its own b, 44 of
  2,976 residuals were off by more than 0.3; with bins A + B exp(u), as for one
  recruitment deviation, none of 1,341 (at most 0.16, with an SD of 3). Several
  deviations with two solutions were not examined. A longer sum repaired 1 of
  the 30 largest errors, so the sums stay as they are.
* **The Laplace approximation.** These residuals are those of the Laplace
  approximation that the fit uses, not exact ones. Small opal models with 12
  recruitment deviations, against integration, largest error of an index
  residual: with a `sigma_R` of 0.6 0.2 for an index of all ages and 0.3 for
  one of recruits, with 1 0.8 and 1.6 (`opal_osa()`'s help: #312).
* **Counts.** The walk goes one past the largest sample of the call, where the
  density of a count above the fish left is finite and all but 0 (`exp(-1e6)`),
  so that a sum over all counts ends there and is no failure. It ends earlier
  where the probability has changed by exp(25), or for the
  Dirichlet-multinomial by up to exp(25) n / (4 max(a, b)), which passes the
  gap between 0 and n. An outlier, for which the other counts are more
  probable than that together, is summed again with exp(650); beyond it is
  blank as an extreme outlier, with the side.
* **Dirichlet.** RTMB is given the logit of each bin's share of what the bins
  before it leave, on a scale on which its SD given the random effects, as
  they are before the bin, is at least 1: `integrate()` can miss a narrower
  peak. RTMB integrates the density itself (`splineApprox = FALSE`), which gives
  no value if an evaluation fails.
  It can be finite and wrong for a far outlier with a strong random effect:
  -2.38 where -8.66 is exact. A residual above 1 in size is therefore
  calculated again with the logit on 0.6 times the scale, and is blank with a
  reason if the second is blank or differs by more than 0.01. This blanked all
  119 wrong ones of 524 cases chosen to fail, and 63 right ones, all beyond 4.
  Of 700 ordinary values, with a random effect of SD up to 2 (about 0.9 on the
  logit of the first bin), it blanked one; with stronger effects it blanks a
  few more. In a grid of 950 extreme values one wrong one is still shown: 25.1
  where 16.8 is exact.
* **Index.** RTMB integrates a spline through the points of a walk, which is
  finite and wrong, with nothing failing, if the points are too far apart. The
  steps have one length, a part of the SD of the index given the random
  effects, because the density has no finer detail than that. A residual of
  steps of SD / 4 is given if it is within 0.01 of that of SD / 2; else the
  steps are halved, up to SD / 64, until two agree, or the residual is blank
  with a reason. The walk ends where the objective has changed by 10, and for a
  residual above 2 longer ones are made, up to 650, until two agree to 1e-3. With
  a `sigma_R` of 1 the Laplace density of the index can jump or have no finite
  value beside the jump, and such values are blank, ordinary ones too. How many
  depends on the length of the series. In small opal models of 12 years: 8 of
  144 for an index of recruits and none of 144 for one of all ages, and with
  0.6 none of 288. In a toy index of recruits without carry-over, of 3 or 6
  years: 20 of 28, and with 0.6 5 of 28. The log values and their means are
  shifted by 100, because RTMB also integrates the mean, which fails near 0.
* All residuals are calculated by default; `opal_osa()` (#312) gives the
  expected time before it starts and shows its progress. *(proposed, #312)*
  Above `max_hours`, 24 by default, it stops before the calculation. The time is
  taken from four residuals of each kind, calculated first, and the expected
  number of evaluations: for a count the values whose probability at the fit is
  within exp(25) of the observed one, for an index value 63. Where the time of one
  evaluation near the fit already gives more than `max_hours`, it stops there.
* **Checkpoints** *(proposed, #312)*. With a `directory` each call of RTMB, each
  block of bins whose shapes are found beforehand, and the measured times are kept
  in files named by a hash of the fit, the engine's signature, the checksum of the
  code of the residuals, the versions of RTMB and TMB, and the arguments of the
  piece. A file has a hash of its content and is made again if it does not fit. The same call of `opal_osa()` takes
  the same way and reads them, so a run that was stopped gives the numbers of
  one that was not.
* **Fast residuals at one draw** (#312, decided 2027-01-01: the default with
  random effects; the exact ones are the recommended last step). The random
  effects are drawn once given all data, the fixed effects held at the fit, and
  the residuals are those of the fixed-effect model at the draw. If the model is
  true the draw and the data have the joint distribution of the model, so these
  residuals are independent and standard normal; at the most likely random
  effects they are too small. They are weak against a slow change that the
  random effects take up. *(proposed)* The draw is the last step of two short
  chains of SparseNUTS on the random effects alone, scaled by the Laplace
  approximation, which must reach an R-hat of 1.1 and 40 effective draws; else
  there is an error and no residual. A draw from the Laplace approximation alone
  gave an index SDNR of 0.47 for 0.32 on Opakapaka. Averaged catchability is
  drawn too, so its first value has a residual.
* **Averaged catchability, exact residuals** (#444, #312). Without a prior the first value that
  counts of each catchability in the random set has no predictive density, and
  before it is known the density of every other value has no finite integral.
  It is left out with the reason "informs catchability" and is given to all the
  others, also to those before it in time. That changes none of them: the
  integral over this catchability given its first value is the same constant
  whatever the other random effects are. *(proposed)* opal's own default prior
  counts as none here; one of the user gives the value a residual.
  Catchability as a fixed effect gives other residuals, which agree: in an index that is normal given
  the stock the n residuals have the sum of squares of the n - 1 others, and those of
  the compositions hardly change.
* **Several deviations** (#312). Against integration on a grid, with two or
  three recruitment deviations of SD 0.6 to 1.5, samples of 30 to 100 fish from
  overlapping cohorts, outliers and weak cohorts: the largest error of about
  5,800 composition residuals was 0.13. Starting from other random effects as a
  check was tried and is not used: in artificial models (bins follow
  exp(a + b u)) 15 of 516 were off by more than 0.3, most of them small
  residuals, and four other starts noticed one of them and raised two false alarms.

*(Proposed, #296.)* An internal builder (`.opal_engine_object()`:
`MakeADFun()` on the inputs) makes the tape. The tests of #299 and #300 fit with a
bare `nlminb()`; the object of #301 makes its tapes with the same builder.

**R8.** *(proposed, #296)* Tape settings belong to one build and are restored
afterwards, also after an error or an interruption; none is left as global
state. *(proposed, #301)* The function that makes the tape of an object with
random effects also tapes their Hessian, compressed (#411): RTMB would tape
it at the first value, under the setting of that moment. TMB's option cannot switch
it off; the option `opal.save_memory = FALSE` does (decided 2026-12-31 that there is
a setting; its name and place are *proposed, #411*). It is a choice of computing: no object, identity or checkpoint
has it, only the key of a runtime kept in the session. A runtime whose Hessian is not used (`opal_mcmc()`, but for the one that `laplace = TRUE` samples) is always compressed. The processes of chains that sample the marginal density tape it again, so
there each evaluation is made under the setting, which is put back after it. The settings of RTMB's `TapeConfig()` are set and put back by each
operation that needs one.

**R9.** *(proposed, #296)* Constants that setup or the builder derives from
the parameter map (which prior rows count under `prior_mapped_only`, the
deviation map, the bias adjustment) are recomputed whenever the map, the
random set or the estimation mode of the model changes. *(proposed, #301)* A
phase changes none of them: it holds elements for a while, and they keep the
constants of the fit, their priors included, as in 0.2.0. A deviation held
only by its phase counts as estimated (R33). A profile pins its parameter in
the map, but these constants stay those of the fit (R35). Posterior draws keep
the constants they were sampled with (R35). Constants of the data alone
(`log_norm`, R30) are made once, in setup.

*(proposed, #281)* In a phased fit with random effects, the penalised
estimates of the phase before are the start of the inner optimisation in the
last phase, and the values it is reset to (#232).

## 3. Engine inputs

`engine_inputs` is a named list of the tables below, all **new**. Targets,
versions and events refer to each other by integer row number, and to `biology`
and `selectivity` by the number in their first column (R59); the names
stay in the tables, for messages and outputs. Units are those of
CONFIG-SPEC section 5.12: numbers in `count_units`, weight in `mass_units`,
biomass in their product, rates per step, ages in steps.

| Table | One row (or entry) per |
|---|---|
| `steps` | step: the `calendar` columns |
| `events` | event, in the order the walk runs them |
| `removals` | fleet of a removal event |
| `index_records` | index row used |
| `accumulators` | expected composition that the walk collects |
| `composition_records` | composition sample used |
| `schemes` | way to compare a sample with the model: `type`, `edges` (the bins kept), `tails`, and `rebin`, the matrix from the model's length bins to them, tails and pooling included; for weight samples of partitions with different length-weight relationships, a list with the `partitions` and the matrix, `value`, of each relationship (section 6) |
| `partitions`, `partition_sets` | partition, sorted by name; and the row numbers of the partitions of each group, a list by name: `"all"`, the other groups sorted by name, then the sets that only `biology`, `selectivity` or the samples of a sex need (section 3.3) |
| `length_bins` | length bin: `lower`, `upper`, `mid`; NULL without a length grid |
| `versions`, `version_index` | version of a quantity that a target uses, with the `"none"` versions of selectivity; and the version of each target, step and partition (section 3.3) |
| `version_values` | value of a version: its `index` (slot, age class or bin), and the `parameter` and `position` that hold it, in `parameters` or `constants`. The `index` of a K multiplier is the number of the age class: its age of growth in steps is `index + first_growth_age - 1` (`options`) |
| `biology` | distinct biology and set of partitions that has it (section 3.3) |
| `selectivity` | distinct selectivity of a fleet and set of partitions that has it (section 3.3) |
| `not_run` | (a vector of texts) what the configuration asks for that these tables do not carry; the engine stops on it (section 3.3) |
| `initial_removals` | fleet with an initial F: its position in the `log_init_F_f` of `source` (`"parameters"` or `"constants"`), and its number of the `selectivity` table at step 1 (R23); sorted by fleet name. A fleet without an initial F has no row, except under the legacy preset (R23): those rows come last |
| `initial_ages` | initial deviation: age class, position in `init_rdev_a` and bias adjustment (0 without a row, #358); sorted by age class. No rows without initial deviations |
| `settlement` | settlement event: its `event` and `step` (that of the spawning, R34), `spawning_record` (the `ref` of the spawning record its recruits come from), the row of the deviation map, spawning pool, partition set, share and bias adjustment (1 without a row); in order of time |
| `deviation_map` | entry of M (section 7) |
| `deviation_terms` | value that the density of the deviations counts, and how often (section 7) *(proposed, #361)* |
| `parameters`, `map`, `bounds`, `priors`, `random`, `phases` | as today, from the `parameters` and `phases` tables; each parameter is a vector. `phases` is below |
| `constants` | input that 0.2.0 holds as data (M, maturity, `growth_age_offset` in steps, ...): the same shape as `parameters`, so that estimating one later only moves it |
| `index_obs`, `comp_obs` | flat vectors of the observations (R7) |
| `options` | resolved choice (R4): below |

Row numbers, positions, steps, years, age classes and bins are integers; names,
forms and bases are text; `use`, `in_weight` and `fished` are logical;
everything else is a double. A table
without rows has the same columns with the same types.

`options` is a list: `n_age` (integer); `first_age` and `first_growth_age`, in
steps; `growth_plus_group` (`"none"` or `"ss3_approximation"`);
`growth_cv_outside` (section 9.5: `"held"`; `"line"` under the legacy preset);
`length_grid_tails` (section 9.1: `"renormalise"` or `"accumulate"`);
`initial_state`; `initial_f_pulses` (integer); `catch_method`;
`penalty_reads` (R29: `"largest_rate"`; `"sum_of_rates"` under the legacy
preset); `spawning_classes` (R23: `"from_second"`; `"all"` under the legacy
preset); `length_within_age` (R58: `"selected"`; `"average"` under the legacy
preset); `cap_eps` and `catch_penalty_eps`, the `eps` of the cap and of the
penalty (section 5), both 0.001 and no settings; `catchability_unit`;
`prior_mapped_only` (logical); and the weights `lambda_recruitment`,
`lambda_initial_recruitment`, `lambda_prior` and `lambda_penalty`, each 0 when
its likelihood row has `use = FALSE`.

`phases` is NULL when every estimated element starts in phase 1. From the
`phase` column of `parameters` it is a list by parameter, of those with a later
phase, with the phase of each element. From the `phases` table it is a list with
one entry per phase, each a list by parameter of what is free in it. In both, an
element that is not estimated is NA.

A row of `parameters` that the version's form does not use (`growth_L1`,
`growth_L2` and `growth_k` under cessation growth, or a leftover
`growth_richards_b`) is in `parameters` or `constants` and in `version_values`
all the same, and no curve reads it. When it is estimated it reaches the
optimizer with gradient 0; setup names it (`setup_parameter_unused`).

*(proposed, #298)* `opal_setup()` makes these tables for every configuration, so
that what is wrong with them is reported there. With `engine = "event_walk"` it
stores them as `setup$engine_inputs` *(proposed, #301)*; for a setup of the 0.2.0
engine `.opal_engine_inputs(setup$config)` gives them.

### 3.1 Events

| Column | Type | NA | Meaning |
|---|---|---|---|
| `event` | int | no | Row number |
| `step` | int | no | Step; 0 for the records of the initial state |
| `fraction` | dbl | no | Time within the step, 0 to 1 |
| `fraction_end` | dbl | yes | End of the interval, for `survival` and for a removal that owns an interval; NA for an instant |
| `kind` | chr | no | below |
| `ref` | int | yes | Row of the kind's table, or first row when an event has several |
| `biology` | int | yes | Number of the `biology` table (R59) |
| `fished` | lgl | yes | `survival` only: FALSE when a removal has already applied this interval's M to the fished numbers |

| `kind` | Operator | What it does |
|---|---|---|
| `settlement` | inflow | recruits enter age class 1 |
| `spawning` | record | spawning output, fished and unfished |
| `index` | record | vulnerable numbers or biomass of one index row |
| `snapshot` | record | selected numbers at age into an accumulator; the numbers before selectivity for a fleet whose curve is kept (R58) |
| `removal` | survival | catch of every fleet with catch at this instant |
| `survival` | survival | natural mortality from `fraction` to `fraction_end` |
| `ageing` | transition | every class moves up one; the last is a plus group |
| `terminal` | record | the state after the last step |

**R10. Order.** Setup sorts the events; the engine never does. The order is
that of CONFIG-SPEC section 4.4. At a fraction below 1: settlement,
spawning, index and snapshot records, removal. Then `survival` to the next
fraction. At fraction 1: (movement, stage 11b), ageing, spawning,
settlement. *(proposed, #298)* Times of catch, indices and compositions,
interval ends included, that agree to 1e-9 (1e-9 itself included) are one
time: 0 or 1 when they are that near to it, else the smallest of them. All
other times stay as given.

**R11. Survival is explicit.** *(proposed, #296)* Each step's `survival` rows
cover it from 0 to 1 without gaps or overlaps, whether or not there is catch.

**R12. Removals.** The walk serves both instantaneous and continuous removals.
*(proposed, #296)* A removal is instantaneous (`fraction_end` NA) or owns the
interval to `fraction_end`. An owning removal applies that interval's natural
mortality to the fished numbers itself, and the `survival` row of the interval
has `fished = FALSE`. The unfished numbers always take the survival row.
`timing.fraction_end` already carries the difference, so the table format
does not change. All removals of one event have the same `fraction_end`, and no
event lies strictly inside an owned interval: setup rejects one in stage 1b
(splitting the interval is stage 10). Stage 1b runs instantaneous removals
only; a test exercises the owning kind (section 12).

*(proposed, #298)* The default catch timing depends on the method (CONFIG-SPEC
section 5.13), so setup derives `fraction` and `fraction_end` from
`catch_method` for a catch row that still is what `opal_config()` wrote: origin
`"default"` or `"preset"`, fraction 0 and no `fraction_end`. Any other row
counts as edited, also when its origin was not changed (tables can be edited
directly). Edited rows stay, and one that does not fit the method (a
`fraction_end` with a pulse, none with `"continuous"`) is an error naming the
fleet. The step and share of a split row (origin `"data"`) stay, and only
its fractions follow the method. Changing the catch method is then one
setting (invariant 7). In stage 1b this changes nothing: `"harvest_rate"` is
the only method that runs, at fraction 0.

The builder puts the catch of `"pope"` at the catch-weighted month from stage 6
on, with that method. Until then setup refuses `"pope"`, and the builder keeps
fraction 0.

Example: step 3 of an annual model under the legacy preset, two fleets with
catch, one index, one composition of a survey and one of longline. `ref` of a
`spawning` row is the number of the spawning record; the record at step 0 is
1.

| event | step | fraction | fraction_end | kind | ref | biology | fished |
|---|---|---|---|---|---|---|---|
| 15 | 3 | 0 | NA | `index` | 3 | 1 | NA |
| 16 | 3 | 0 | NA | `snapshot` | 7 | 1 | NA |
| 17 | 3 | 0 | NA | `removal` | 5 | 1 | NA |
| 18 | 3 | 0 | 1 | `survival` | NA | 1 | TRUE |
| 19 | 3 | 1 | NA | `ageing` | NA | NA | NA |
| 20 | 3 | 1 | NA | `spawning` | 4 | 1 | NA |
| 21 | 3 | 1 | NA | `settlement` | 3 | NA | NA |

**R13.** *(proposed, #296)* The table starts with a `spawning` record at step
0 (the initial state, 0.2.0's first spawning biomass; fraction 1, the start of
step 1) and ends with the `terminal` record. There is therefore one more
spawning record than there are steps. Which record a settlement reads stands
in `settlement$spawning_record`: setup decides it (in stage 1b the latest one,
record s + 1 in step s), so that a delay or a pool (stage 7) changes setup only.

**R14. Rows that span two model years.** With `year_start_month` other than 1,
an annual index or composition row belongs to the model year that contains its
midpoint, mid-calendar-year, and is not split (the rule of #239). Example:
with an October start, the annual row of 2020 (midpoint 2020.5) is in model
year 2020 (October 2019 to September 2020). A midpoint exactly on a model-year
start (July) belongs to the year that starts there. Annual catch is split by
month share. *Reason:* CONFIG-SPEC sections 4.2 and 4.3 give every other row
this rule, and a split would invent within-year data. A row that belongs
elsewhere is dated with a `month`.

### 3.2 Removals

| Column | Type | Unit | Meaning |
|---|---|---|---|
| `event` | int | | The removal event |
| `fleet` | chr | | |
| `catch` | dbl | biomass, or `count_units` | Catch taken here, above 0: data x `share` |
| `in_weight` | lgl | | Catch in weight (TRUE) or numbers |
| `selectivity` | int | | Number in the `selectivity` table (section 3.3) |
| `accumulator` | int | | Accumulator this catch adds to; NA = none |

| event | fleet | catch | in_weight | selectivity | accumulator |
|---|---|---|---|---|---|
| 17 | longline | 1250 | TRUE | 1 | 5 |
| 17 | purse seine | 830 | TRUE | 2 | NA |

Fleets with no catch in a step have no row. Steps before `first_catch_step`
have none.

### 3.3 Versions and biology

`versions` holds, per version of a quantity, its form (from the registry,
#297) and basis, and the form's options that are not parameters (for example
spline knots, which run after stage 1b); `version_values` holds the positions
of its values. The number of values comes from the registry and may depend
on those options; nothing assumes 6. `version_index` gives
the version for each quantity, target, step and partition, resolved as
CONFIG-SPEC section 5.6 says (`.opal_version_lookup()`). It has one row per
quantity, target and partition at step 1 and one at each step where the version
changes (`from_step`): a version holds until the next row. Setup and the
builders of the events and records resolve versions with it; the walk reads the
version numbers in those tables. It stays in the inputs for the outputs that
name what a target used at a step.

**R15.** A curve is computed once per version and looked up by row, never
copied per step or per fleet. Curves of natural mortality, maturity and the like may
read mean length at age, so they are computed once per version and growth curve; the
mean over the lengths of a class, once per version and age-length key. The walk takes the version from the event's
rows, so a curve that changes by step needs no change to the walk. The curve is
made by the function that the registry names in the form's `engine` field. Each
quantity has one set of arguments, listed at the top of `R/opal-forms.R` (#384):
`f(x, par, options)` with `par` a named list, except for selectivity, which has
`f(x, par)` with `par` the vector of its slots, and `options` only for a form that
has option rows. A new form of growth, natural mortality or recruitment is an
entry and a function. The engine stops, naming quantity, version and form, when a
function does not return a vector with one value for each `x` (a matrix is refused),
or, for growth and stock-recruit, the names that the engine uses with their types.
A selectivity form without parameters gets an empty `par`. A stock-recruit form must return `R0`, `recruits`
and `equilibrium`. `B0`, `alpha` and `beta` are only reported: when the form does
not return them, the output does not have them.

*(proposed, #299)* **Starting values of a new form** of growth or catchability:
the entry's `init` may be a list named by parameter, in the units of the table.
`form()` writes those rows and asks by name for a parameter that has none, as
it does now; it never assumes 0. This is built with the first form that needs it
(#384).

**R16. `share` across versions stays.** `parameters.share` remains valid
between rows of different versions after stage 1b: rows with one label are one
estimated parameter, one level in `map`. Verbs write new mirrors through
`version_map` (`by_mirror()`). *Reason:* in `io_yft` two groups of fleets share
their selectivity values but keep one version each, and 0.2.0 counts the prior
once per fleet; merging the versions would drop prior terms and change the
legacy objective.

**R57. The prior of a shared value** (#300). By decision (2026-12-22) the
default preset counts it once: rows with one `share` label are one estimated
parameter and have one prior term, and a mirror made by `by_mirror()` has one
version and so one term. Counted once per element, as in 0.2.0, the `par_sel`
prior of `io_yft` (SD 2), shared by 3 or 4 fleets, acts like one with SD 1.2 or
1.0. Under the legacy preset (2026-12-23) a value shared in an imported model
keeps one term per element, as in 0.2.0; sharing that comes from a user's own
verb counts once there too: the one extra SD of an index whose catchability
`vary()` splits by blocks or seasons, and a selectivity mirrored with
`by_mirror()`. Under the default preset the rows of one label must have the
same prior; the tables stop and name them, with their priors, if they differ.
With `engine = "0.2.0"`, `opal_setup()` holds this error back, because that engine counts
each of these priors. It then also holds back `setup_dirichlet_zero` (R54)
if the model runs on the 0.2.0 engine and that engine's data have no empty bin:
0.2.0 pools the tails of the observations also with `tails = "truncate"`.

`biology` has one row per distinct biology and set of partitions that has it:
its number (`biology`), fraction, partition set, and the versions of growth, its variability, M, maturity, fecundity, sex ratio,
spawning potential, weight and the length-weight relationship. Its curves are
mean length and SD at age, the age-length key, weight, M, and spawning
potential at age. In stage 1b every event uses biology at the start of the
step. NA is a quantity without a version. Maturity, fecundity
and sex ratio are named when they have a version, also beside a version of
spawning potential, which then replaces their product.
*(proposed, #298)* The partitions that share a biology at a step need not be a
group of the configuration (mortality by area for one of three areas). Such a set
is added to `partition_sets` after the groups, named by its row numbers
(`"partitions 2 3"`; with `.1` when a group has that name).
The builder stops if there are fewer than two age classes.

**R59. Curves by partition.** Every curve belongs to a partition (sex, area, growth
morph). *(proposed, #301)* An event or record names one number of `biology` and one of
`selectivity`. The number stands for all partitions at once; the rows of the table with
that number say which partitions have which versions:

| `biology` | `partition_set` | `growth` | `natural_mortality` | ... |
|---|---|---|---|---|
| 1 | female | 3 | 9 | |
| 1 | male | 4 | 10 | |

| `selectivity` | `partition_set` | `at_length` | `at_age` |
|---|---|---|---|
| 1 | all | 12 | NA |
| 2 | female | 13 | NA |
| 2 | male | 14 | NA |

* A number is not a row number. With one partition, or partitions that share everything,
  each number has one row.
* The sets of one number do not overlap, and two of its rows never have the same versions:
  partitions that share a row share its curves, and the engine sees this from the table, not
  by comparing curves. The rows of a number of `biology` cover every partition. The engine
  stops with an internal error otherwise.
* A partition without a row in a number of `selectivity` is not fished by the fleet: its
  selectivity is 0. From stage 11b on such a gap is right only for partitions outside the
  fleet's area. Until then the builder stops with an internal error when a number of
  `selectivity` does not have every partition; the engine takes gaps.
* A gap is not a mistake in the tables. The engine stops with an internal error when a row's
  `partition_set` is NA, unknown, empty or has a partition that the model does not have, and
  when a number of `biology`, `selectivity` or `partition_sets` that another table names has no
  row. The matrices of a scheme (section 6) have every partition once. The engine looks at the
  tables when it is called, not in each evaluation of the tape.
* `at_length` and `at_age` are the versions of the two components of selectivity. The
  meaning of both filled in is curve at length times curve at age, for that partition (stage
  5, "combined"); until then the engine stops there. NA in both, which is the form `"none"`,
  is 1 at every age, for every partition or for some beside others with a curve.
  `opal_setup()` refuses a fleet with neither.
* By decision (2026-12-28) a fleet has by default one curve at length for all partitions in
  its area, so one row. Two sexes or morphs of one age are then still taken at different
  rates, because their lengths differ. Curves at length may differ between any groups that
  `by_partitions()` takes, and so may curves at age (CONFIG-SPEC section 5.6).

The curves at age are matrices `[age, partition]`. Length distributions at age are kept
once for the partitions that share growth, and curves at length once for the partitions that
share the version, so a model whose partitions share them costs no more than their numbers.

*(proposed, #301)* `opal_setup()` refuses models of later stages. Behind it, nothing that the
engine would leave out, or read as if it held for every partition, may give a number: the
builder lists in `not_run` what the configuration asks for and the tables do not carry
(movement, spawning within the step, joint samples by sex, ...), and the engine stops with an
internal error that names it (`R/engine-checks.R`). A stage that adds one of them removes its
entry there. What is written out and changes nothing is not in the list: a version of form
`"none"`, a group that has every partition, or the version of every step once more for one step.
The builder makes the tables also when the list is not empty, so the engine's error is the one seen.
Nothing that `opal_setup()` makes may be refused.

*(proposed, #299)* A biological vector with one value and no `basis`, which
setup takes, is that value at every age. The model of 0.2.0 stops on it.
A vector at length is converted by the key when its version's `basis` is
`"length"`; its length is never used to guess, and setup stops on a vector of
several values without a `basis` (#298).

*(proposed, #298)* A model needs a length grid only when something that it
uses is at length: a length or weight composition, selectivity at length, weight from the
length-weight relationship, or a biological vector with basis `"length"`.
Compositions outside the calendar or with `use = FALSE`, and versions that no
target uses, do not count.
Without any of these it runs with no grid, and the mean length, SD and key are
not made (CONFIG-SPEC section 5.2 writes no grid without length compositions).
When one of them is present and the grid is missing, setup stops and names what
needs it. 0.2.x needs a grid in every model; its checks for that, in
`opal_setup()` and `opal_data_length_grid`, go with #309.

**R58. Selectivity at length keeps its curve within an age.** Decided 2026-12-26: under
the default preset the fish that a fleet with selectivity at length takes have the lengths
and the weight of the selected fish of their age, as in Stock Synthesis, and not those of
all fish of that age. The legacy preset keeps the mean over the age, as 0.2.0 (invariant 4).
`options$length_within_age` names the choice: `"selected"` or `"average"`. It is not a
setting; a curve that acts on whole ages is `selectivity_age`.

With `key[l, a]` the share of age a at length l, `s[l]` the curve and `w[l]` the weight at
length, the engine uses three values at age or length:

| Quantity | `"selected"` | `"average"` |
|---|---|---|
| Selectivity at age, for the numbers taken, the cap and indices in numbers | `sel[a] = sum_l key[l, a] s[l]` | the same |
| Selected weight at age, for catch and indices in weight | `sel_w[a] = sum_l key[l, a] s[l] w[l]` | `sel[a] * W[a]` |
| Composition of N fish at age | `s[l] * sum_a key[l, a] N[a]` | `sum_a key[l, a] sel[a] N[a]` |

*(proposed)* The rest of this rule:

* The totals agree: the composition summed over the lengths is `sum(sel * N)` under both.
* `w[l]` is the length-weight relationship, or the weight itself when it is given at
  length: then as it is, not scaled, also when the model has a length-weight relationship.
  When the model has a weight at age `W` as well as the length-weight
  relationship, `sel_w[a]` is multiplied by `W[a] sum_l key[l, a] / sum_l key[l, a] w[l]`,
  so that a fleet that takes all lengths alike has catch of weight `W`. The first sum is
  1, except, with `length_grid_tails = "renormalise"` (section 9.1), for a class with almost no
  fish on the length bins (a part near or below 1e-12), where it falls to 0 as `sel[a]` does.
  When it has `W` only,
  nothing says how weight changes with length: `sel_w[a] = sel[a] * W[a]`, the lengths
  still follow the curve, and setup says so (`setup_weight_of_selected`, *(proposed,
  #301)*).
* All of this is by partition: `key`, `s`, `w` and `W` are those of the partition (R59).
* For selectivity at age, `sel_w[a] = sel[a] * W[a]` and the composition is unchanged,
  under both values.
* Under `"selected"`, an accumulator of a fleet with selectivity at length holds numbers
  at age before selectivity (times the harvest rate, when catch-weighted), and its curve
  multiplies the product with the key, before rebinning. One of any other fleet, and every
  one under `"average"`, holds selected numbers.
* The fish that stay in the water keep the length distribution of their age, under both.
  Following the lengths that are left needs growth morphs, which opal does not have.
* The cap and its penalty read the largest rate at age (R26, R29), under both. A fleet can
  then take a larger share of one length than of any age; whether the cap should read that
  too is open (section 13.2).

### 3.4 Observation records and accumulators

`index_records`: `event`, `index`, `row` (of `data$indices`), `obs` (position
in `index_obs`, log scale), `sd_log`, `lambda`, `selectivity`
(number of the `selectivity` table), `catchability` (version), `in_weight`, `creep_step` (the row's position in its series, from
0, in order of time and not of the table), and the positions of the index's
`creep`, `hyperstability` and `extra_sd` in their parameter vectors. Creep
follows time under both presets (2026-12-23). 0.2.0 counts rows, so an imported
index with creep whose rows are out of time order changes, and the import says
so (`legacy_creep_order`, #301).

`accumulators`:

| Column | Type | Meaning |
|---|---|---|
| `accumulator` | int | Row number |
| `fleet` | chr | |
| `form` | chr | `"snapshot"` or `"catch_weighted"` |
| `selectivity` | int | Number of the `selectivity` table of a snapshot; NA for a catch-weighted one, which has that of the `removals`. *(proposed)* All its rows there name one number; if not, and one of them has a curve at length that is kept (R58), the engine stops with an internal error when it is called (R59) |
| `open`, `close` | int | First and last event that adds to it; NA when none does (a legacy sample in a step without catch, R18): the accumulator exists and stays 0 |

`composition_records`: `record`, `accumulator`, `component`, `n` (effective
sample size), `scheme` (rebinning to the sample's bins), `obs_start` and
`obs_end` (positions in `comp_obs`), `cells` (the bins above 0, R31, counted
within the sample; all bins for the Dirichlet), `log_norm` (R30; NA for the
Dirichlet), `distribution`, `constant` and `constant_form` (R32: added to
`"proportions"` or `"numbers"`), `dispersion` (position of theta, or NA),
`biology` (the number whose keys convert age to length), `partition_set` (the
partitions that the sample covers, R60), `lambda`, and the sample's key in
`data$compositions`.

**R60. Which fish a sample covers.** *(proposed, #301)* The prediction of a sample sums over
the partitions of its `partition_set` alone: those of its `sex`, over all morphs and areas
where the fleet fishes, or all partitions when `sex` is NA. The samples of one accumulator may
have different sets. The builder lists a sex that no partition has in `not_run`. A female and a
male sample of one fleet and type that the engine compares with the same numbers are there too:
CONFIG-SPEC section 5.10 (reservation R9) makes them one joint composition by default, with
proportions that sum to 1 over both, which stage 11a adds. Until then they do not become two
separate samples. The same numbers are those of one accumulator: a snapshot of one step and
fraction, or the catch of the whole step for catch-weighted samples, whatever their fractions
(R18). So samples of different months may count as one time, and two snapshots at different
fractions are two samples. A sample none of whose partitions its fleet fishes is an internal
error of the engine, by the table `selectivity` and not by the value of the prediction; of a
sample of which the fleet fishes some, those are what it is compared with.

**R17.** *(proposed, #296)* One record per sample and one per index row, each
with its row in the data. Every likelihood term, residual and simulated value
is traced to its data row through the record. Samples that share an
expectation (length and weight samples of one fleet and time) share an
accumulator.

*(proposed, #298)* `removals` are in order of time and fleet, `index_records` of
time and index name (rows of one series at one time by their own midpoint),
`accumulators` of step, fleet and time (a catch-weighted one has no time and comes
after those that have one), and `composition_records` of step, fleet,
type and time. `schemes` are numbered as the records first use them, and samples
that keep the same bins under the same rule share one. The walk and the
likelihood do not read every column. `schemes$rebin` is what the prediction needs:
`edges` are for simulated data (#363) and for residuals and plots of a sample's
own bins (#312), `type` and `tails` say how `rebin` was made. `open` and `close`
of an accumulator are for a mode that keeps it only while something adds to it.
Index and composition records name their events and accumulators by number, never
by their place in a table.

**R18. Form.** `"auto"` resolves as CONFIG-SPEC section 4.6 states: a snapshot
for a survey, or for a fleet with one pulse in the step; catch-weighted over
several pulses. In stage 1b a catch-weighted sample covers every pulse of its
fleet in the step, whatever its own fraction, so one accumulator per fleet and
step is enough *(proposed, #296)*. A sample in a step where its fleet takes no
catch is a snapshot: it is compared with the numbers at age times the fleet's
selectivity in that step. When the row asks for `"catch_weighted"`, setup says
so *(this message: proposed, #296)*. Under the legacy preset setup follows
0.2.0 instead: catch-weighted for every fleet that has catch in any step of
the data, steps before `first_catch_step` included, so that a sample in a step
without catch has an expected catch of 0, and after the constant `add_to_comp`
a uniform expectation (69 samples of `io_yft_data`).

### 3.5 Parameters

**R19.** Table values are converted to the estimation scale as in
CONFIG-SPEC section 5.12, once, in setup. Parameter names are 0.2.0's,
except the estimated recruitment deviations (R33). Row order in the tables
does not change the model (invariant 8). Under the legacy preset the estimated
parameters are 0.2.0's in number and scale, with `rdev_y` renamed, so the
reference tests (R50) compare the two at the same point, matched element by
element (R48): the order can differ.

## 4. The walk

### 4.1 State

**R20.** The working state is one step: `N[age, partition]`, the numbers in
the fished population, and `N0`, the same without fishing. There is no time
dimension. The partition axis is always present, of length 1 in every
stage 1b model.

**R21.** The unfished numbers are walked beside the fished ones and stay on
the tape: dynamic depletion is a default output with a standard error.

**R22.** *(proposed, #296, #299)* A walk starts from a state and returns one: a
list with the numbers and the spawning records so far. A random effect per step
(process error on numbers) is one more element of it when that comes; stage 1b
has no empty field for it. Operators take numbers and return numbers, so they
do not change.
A walk over some of the steps returns its records at their full length, with NA for
what it did not reach: spawning output, index quantities, compositions, recruits and
the values of removals. Only the numbers by step cover just the steps walked.

### 4.2 Pseudocode

```
engine(theta, inputs):
  # N, N0, A and every curve below are by partition; sums are over ages and partitions (R59)
  for each biology v:              length, SD, key[v], w[v], M_a[v], spawn[v]
  for each selectivity v:           sel[v], sel_w[v] (at age), s[v] (at length)   # R58
  for each distinct interval d:    S[v, d] = exp(-M_a[v] * d)
  nll  = -log density of z and of the initial-age deviations   # section 7
  rdev = M z;  b = section 7
  N, N0, alpha, beta, penalty = initial state (4.3)

  for each event e, in table order:
    spawning:    SB[k] = sum(N * spawn);  SB0[k] = sum(N0 * spawn)
    index:       V[row] = sum(N * sel_w) + 1e-6            # sel in numbers (R58)
    snapshot:    A[acc] = N * sel                          # R58: N alone, see below
    removal:     N, penalty, A = removal(N, e)             # section 5
    survival:    if (e.fished) N = N * S[v, d]
                 N0 = N0 * S[v, d]
    ageing:      N[a + 1] = N[a];  N[last] = N[last - 1] + N[last];  N[1] = 0
                 the same for N0                           # old values, right side
    settlement:  N[1]  = N[1]  + share * recruits(SB[k],  rdev[i], b[i])
                 N0[1] = N0[1] + share * recruits(SB0[k], rdev[i], b[i])
    terminal:    store N, N0

  nll += likelihoods from V and A (section 6), priors, penalties
  objective = sum of the reported weighted terms

recruits(S, r, b) = alpha * S / (beta + S) * exp(r - b * 0.5 * sigma_r^2)
```

*(proposed)* `A[acc]` of a fleet with selectivity at length under `"selected"` has no
`sel`, in a snapshot and in a removal (section 5): the curve at length follows in
section 6 (R58).

Each line is one function. Sums run over ages and partitions; `share` is the
settlement row's, by partition (1 with one partition). `M` is the deviation
map (section 7) and `M_a` natural mortality at age.

The densities of the deviations come before the walk because `simulate()`
draws a random vector where its density is evaluated; used earlier, it stops
with an error. The density is evaluated in `engine()` and z is read again
after it: a helper that is given z, evaluates its density and then uses the
same argument can stop too. Every random effect added later follows this
order.

`k` is the settlement row's `spawning_record`: in stage 1b recruits come from
the spawning output of the same step boundary, before they enter. `SB` at a step boundary is
taken after ageing, with age class 1 still empty: fish do not spawn in the step
in which they recruit. Under the default preset the spawning potential of class
1 is 0, so B0 follows the same rule (R23). Settlement adds to the class:
several settlement events in a step (stage 7) then need no other rule.

For `n_season = 1` this is the sequence of `do_dynamics()`, with its arrays
indexed by step replaced by the records.

### 4.3 Initial state

**R23.** The initial state is 0.2.0's equilibrium (`get_initial_numbers()`):
unfished survivorship gives R0 and the stock-recruit `alpha` and `beta` from
B0 and steepness; survivorship under `initial_f`, with the selectivity of step
1, gives the fished numbers; initial-age deviations multiply both. The smooth
floors on survival and equilibrium recruitment, and their penalty, are kept.
Under the default preset `initial_f` is an annual rate applied once per step
as `initial_f` x `dt` (the scale of `log_init_F_f`, R19), however many pulses
the step has *(proposed, #296)*. Under the legacy preset it acts once per
season, as in 0.2.0. The engine reads the number of applications from
`options$initial_f_pulses` (1; `n_season` under the legacy preset, each with
that share of F). A fleet with no `initial_f` row removes nothing under the
default preset. Under the legacy preset it has the initial F of 0.2.0, 1e-8,
held in `constants$log_init_F_f`: without it the spawning output of
`opal_baseline` differs from 0.2.0's by up to 1e-6.

Under the default preset age class 1 has no spawning output, neither in B0 nor
in the walk (2026-12-24, #299): its spawning potential is 0 in the curves
(`options$spawning_classes = "from_second"`), so an unfished stock stays at B0
(DESIGN.md, invariant 11). It would be odd for fish to contribute to spawning
in the step in which they recruit; the case is rare, and shorter steps deal
with it. The legacy preset keeps 0.2.0's rule (`"all"`): class 1 counts in B0,
but the walk takes spawning output before the class is filled, so an unfished
stock with spawning output there settles below B0. On the bundled models the
change would move numbers at age by up to 1.2e-7. When class 1 has more than
0.1% of the unfished spawning output at the starting values, setup says so
(`setup_spawning_youngest`), and it stops when no other class has any
(`setup_spawning_youngest_only`), both with `engine = "event_walk"` *(proposed, #301)*. Under every preset it stops when
spawning output is 0 at every age, for example with maturity and fecundity that have no
age in common.

**R24.** One survivorship function serves the initial state, the unfished
state, `opal_msy()` and projections (invariant 11).

### 4.4 Taping mode

**R25.** *(proposed, #296)* The walk has a taping mode, set by the builder. On
the tape it keeps only the current state, the records, the accumulators and
the penalty. Numbers at age by step, catch at age, harvest rates and
selectivity come from a numeric pass of the same walk at given parameters. For
a posterior draw the pass uses the bias adjustment the draw was sampled with
(R35). Both modes run the same operators. *(proposed, #303)* For the rows of
`outputs` the walk also keeps the numbers at age by step, and the recruits,
spawning output and index quantity by partition, but only on the tape that
`sdreport()` makes. On the tape of the objective RTMB would not remove all of
it (about 90 of 915,000 operations stay on IO yellowfin), and a gradient would change in its
last digit with the table.

## 5. Catch and the cap

Stage 1b has one catch method, `"harvest_rate"`: the harvest rate of each
fleet is solved from its known catch at one instant. `"pope"` and
`"continuous"` keep their stage messages; continuous F is the planned default
(DESIGN.md section 9).

```
removal(N, e):                         # every fleet r of the event, from the same N
  V[r]    = sum(N * sel_w[r])                     # what the fleet can take; sel for numbers (R58)
  u[r]    = catch[r] / (V[r] + 1e-6)             # harvest rate where sel is 1
  H       = sum_r(u[r] * sel[r])                 # harvest rate at age, uncapped
  hmax    = max(H)                               # over ages and partitions
  demand  = hmax + sum_r catch[r] * max(sel[r]) * 1e-6 / ((V[r] + 1e-24) * (V[r] + 1e-6))
                                                 # or sum(u), the legacy form (R4, R29)
  penalty = penalty + posfun(1 - demand, eps = 0.001)$penalty
                    + sum_r(lost-catch term)     # R29; not in the legacy form
  hlim    = 1 - eps * log(2)
  cap     = 1 / (1 + eps * log(1 + exp((hmax / hlim - 1) / eps)))   # logspace_add()
  u[r]    = u[r] * cap
  A[acc[r]] = A[acc[r]] + u[r] * sel[r] * N      # u[r] * N if its curve is kept (R58)
  N       = N * (1 - H * cap)
```

`u` is a fraction removed, not a rate: 0.2.0 calls it `F`. F here is always
fishing mortality (R44).

**R26. The cap.** One factor per removal event scales the rates of all its
fleets, so that the largest harvest rate at age, summed over fleets, stays
below one, under both presets. Numbers stay positive, and the objective and
gradient finite, when the catch cannot be taken. 0.2.0 adds the penalty but
discards the capped value (`posfun()$new`). With `eps` = 0.001 the factor is
1, to rounding, while `hmax` is below about 0.96, so a catch is cut only where
some age would lose more than that. Where the cap binds, every age is scaled.
The capped rate, `hmax * cap`, rises with `hmax` towards `hlim` (0.99931 at
this `eps`) and never reaches 1. The factor is computed in this reciprocal
form because it is then between 0 and 1 at every rate and every `eps`: a
difference such as `1 - excess / hmax` loses its digits at very small and very
large rates, and can be negative. How sharply the cap acts, `eps`, is open
(R29). The cap is one of two ways to lose catch: the model takes
`catch * V / (V + 1e-6) * cap` (R53).

**R27. Why the largest rate at age.** Adding each fleet's own largest rate is
cheaper (0.7% to 3.8% of the tape) but cuts catch that could be taken when
fleets fish different ages: two fleets that share no ages and each take 55% of
their fish would lose 9% of it. The maximum has a kink where two ages tie; it
matters only where the cap binds.

**R28.** The cap adds at most about 5% to the tape, a limit waived for
Opakapaka, the smallest model: +14.0% there, +4.9% on `io_yft` and +1.5% on
`opal_baseline`. It reads one event's numbers only.

**R53. Catch not taken.** The numeric pass reports, per removal event, the
factor and, per fleet, the catch not taken: the catch in the data minus the
catch that the model takes, whatever the reason. It is not `catch * (1 - cap)`:
a fleet that finds almost no vulnerable fish loses its catch to the 1e-6 in the
denominator of `u`, while the rate at age stays low and the factor 1. The
penalty on that loss (R29) is reported beside it, per fleet. When more
than 1e-6 of a fleet's catch in a removal event is not taken at the estimates,
the fit says so and names the fleet and step *(the threshold: proposed,
#351)*. A fleet with less than about 1 unit of vulnerable stock always passes
that threshold.
*(proposed, #301)* The message is the warning `opal_fit_catch_not_taken`, once
per fit or attached point, with the worst five shares and how many more there
are. `opal_check()` and `opal_diagnose()` keep the names and tolerances of
0.2.0's checks on both engines, over every version and partition in use: the
penalty of the initial state is judged apart from that of the removals, the
harvest rate before the cap (after it the check could not fail), and the catch
not taken as the error of the reconstruction. `opal_report()` gives the numeric
pass (R25) as a list, numbers at age with a dimension `partition` and the table
of the partitions beside it (R61).
*(proposed, #301)* A model without a fixed effect to estimate has no fit:
`opal_fit()` and `opal_attach_fit()` stop with the error
`opal_fit_nothing_estimated`, and `opal_report()` and `opal_diagnose()` give
its values. Such a model can still have random effects, and then its runtime
gives the Laplace objective, as long as the inner optimisation succeeds. It
fails when a deviation has neither a density nor data that inform it, as the
last one at a recruitment weight of 0; the report and the diagnosis then stop
too. A profile or grid point at which every other parameter is fixed is
therefore evaluated by `opal_profile()` and `opal_grid()` themselves, not by a
fit.

**R29. The penalty, and the sharpness of the cap.** The penalty's scale and
the cap's sharpness, `1 / eps`, are settled in #351 by an MCMC test that
varies both; no number here is final. The cap as written has sharpness 1000 on
the harvest rate; the hinge of Kim (2026) has 50, which is easier for NUTS but
cuts about 0.02% of the catch at a harvest rate of 0.9 and 0.2% at 0.95 (0.03%
and 0.3% in the form above). A softer cap also moves legacy fits: at sharpness
50 the factor differs from 1 by more than 1e-10 once `hmax` exceeds about 0.6,
so the choice has to meet invariant 4. What the penalty reads is decided
(2026-12-22): under the default preset the largest harvest rate at age, as the cap
does, but the rate that would take the whole catch (below); under the legacy preset `sum(u)`, as 0.2.0 (invariant 4). `sum(u)` adds fleets
that fish different ages, so it charges catch that can be taken: two fleets at
55% that share no ages have a cap factor of 1 and a penalty of 10.2, and
`opal_baseline` with log B0 lowered by 0.05 has a penalty of 109 (the rest of
the objective rises by 39) with a largest rate of 0.49. *(proposed, #351)* The
place of the penalty is fixed: one term per removal event, added to the
reported penalty, computed beside the cap. Its interface is a function of the
event's rates before the cap that returns one value; under the default preset
it is 0 to rounding when the catch can easily be taken.

Under the default preset the penalty also covers catch that is lost because a
fleet's selectivity finds almost no fish (decided 2026-12-24, #351). The rate at
age is then low, so `hmax` does not show it, and an optimiser could move a
selectivity off all fish for no penalty. Each fleet with a catch above 0 in the
event adds

```
  L       = log((V[r] + 1e-6) / (V[r] + 1e-24))      # -log(share found)
  excess  = max(0, L - 1e-6)
  penalty = excess^2 / eps
```

* Nothing is counted twice. The penalty on the rate says that the catch is more
  than the fish, this one that the fleet does not find them.
* It is the logarithm of the share found because the share lost goes flat at 1,
  where the selectivity most needs a push. With 740 units of weight, the gradient
  on the log of a flat selectivity is -983 at 1e-9 and -51,259 at 1e-20.
* The limit of 1e-6 is that of the message of R53. Value and gradient are exactly
  0 for a `V` of 1 or more, so a model that takes its catch does not change.
* The size of the catch does not matter, only the share of it that is lost.
* The 1e-24 keeps value and gradient finite at a `V` of exactly 0. The double
  Richards curve is a difference that can round to 0 while its derivative does
  not. From 150 such starts in a small model, `nlminb()` converged in all with
  1e-24 and in 146 with 1e-30, which gives gradients of up to 4.5e17 there
  (3.4e11 with 1e-24). A larger number would weaken the push at 1e-20.
* A curve that has underflowed at all ages, with a derivative of 0, gets no push
  from this term.
* The legacy preset has no such term. `penalty_reads` selects both rules.

The rate that the penalty reads is not the `hmax` of the cap (decided 2026-12-24,
#351). The 1e-6 in `u` makes `hmax` fall to 0 with `V`. Where a catch is also more
than the fish that the fleet can reach, moving the selectivity off the fish would
then lower the total penalty: with 100 fish and a catch of 300 from 4,004 on the
fish to 731 at a selectivity of 1e-8. The penalty therefore reads a bound on the
rate that takes the whole catch,

```
  demand = hmax + sum_r catch[r] * max(sel[r]) * 1e-6 / ((V[r] + 1e-24) * (V[r] + 1e-6))
```

with `max(sel[r])` over ages and partitions. The last factor is
`1 / (V[r] + 1e-24) - 1 / (V[r] + 1e-6)`, written so that no digits are lost. For one
fleet this demand depends on the shape of the curve and not on its height while `V` is
well above 1e-24, so only the lost-catch term acts on the height there, and it pushes
back.

* **It is a bound.** The exact rate is `max(sum_r catch[r] * sel[r] / (V[r] + 1e-24))`.
  The bound adds each fleet's missing part at that fleet's own largest age. It
  equals the exact rate for one fleet and is never below it for several. It is
  noticeably above it only where a fleet that finds almost no fish (`V` near 1e-6
  or less) fishes other ages than those with the largest rate. For a fleet with an
  ordinary `V` the missing part is about 1e-6 / `V` of its rate.
* **What remains.** Near a `V` of 1e-24 and below, the demand falls to 0 while the
  lost-catch term reaches its largest value, `(18 log(10) - 1e-6)^2 / eps` = 1,717,815.
  For one fleet with a catch of more than about 14 times what its curve can reach at full
  height (`V` with the largest selectivity set to 1), the total then falls as the curve
  leaves the fish: with 100 fish and a catch of 2,000, 361,038 on the fish, 1,820,045 at a
  selectivity of 1e-25 and 1,710,595 at 1e-27. With more than about 42 times that
  (`1 + 18 log(10)`), the total at a selectivity of exactly 0 is lower than on the fish:
  1,717,815 against 1,764,084 at a catch of 4,300. No number in place of 1e-24 in the
  demand changes the second. With several fleets the demands add: it begins where their
  sum is about 14, and beside a fleet with a very large demand at a catch below the fish.
  Beside a fleet at 43 times its fish, for example, a second fleet on the same ages is
  affected from 0.99 times its fish (instead of 14), and is cheaper off them from 17 times
  (instead of 42).
* **Why not a smaller number than 1e-24 in the demand.** With 1e-40 the total of the first
  example rises down to a selectivity of 1e-35. But a narrow curve that finds almost no
  fish has a very large demand of its own, which 1e-24 leaves out, and it can stand
  between the start and the fish. In a small model with a double Richards curve,
  `nlminb()` from 600 starts that find almost no fish (`V` below 1e-6, half of them 0)
  ended on the fish, by the catch over the fish within reach at the best fit:

  | Catch over fish | 0.01 | 2 | 5 | 15 | 30 |
  |---|---|---|---|---|---|
  | 1e-24 | 591 | 442 | 344 | 253 | 214 |
  | 1e-40 | 591 | 378 | 332 | 269 | 237 |

  So 1e-40 costs starts where the catch is a few times the fish, and gains some only
  where it is many times the fish.
* **Why not the exact rate.** It needs the rates of every fleet at every age a second
  time: +20.7% of the tape on `io_yft`, +27.7% on `wcpo_bet`, +6.5% on
  `opal_baseline` and +15.5% on Opakapaka. The bound adds +1.8%, +1.7%, +0.4% and
  +1.0%. Both are 0 to rounding for a model that takes its catch, so its estimates do
  not depend on the choice, and in a small model both bring back the same number of
  starts, to within 2 of 100.
* The cap, the harvest rates, the numbers and what is reported about the catch still
  read `u` and `hmax`.

The walk makes no assumption that only `"harvest_rate"` has. The function of
every catch method has the arguments

`f(N, catch, in_weight, selectivity, selected_weight, mortality_in_interval, options)`

with `N` the numbers `[age, partition]`; `catch` and `in_weight` one element per
fleet of the event; `selectivity` and `selected_weight` lists with a curve per fleet, the
second selectivity times weight (R58; NULL for a fleet with catch in numbers; a curve is a
vector at age, or a matrix `[age, partition]`);
`mortality_in_interval` M times the length of the interval that the removal owns,
or NULL for an instantaneous one (R12); and `options` those of the inputs. It
returns a list with

| Name | Value |
|---|---|
| `numbers` | the numbers after the removal, and after its interval |
| `catch_at_age` | a list, one element per fleet: catch at age in numbers |
| `available` | the same before selectivity: numbers at age times the harvest rate, so that `catch_at_age` is `available` times `selectivity` (R58) |
| `catch` | one value per fleet: the catch taken, in the unit of the data |
| `harvest_rate` | one value per fleet |
| `cap` | the factor on the rates; 1 when it cuts no catch (a fleet that finds almost no fish still does not take all of it, R53) |
| `penalty` | the event's penalty, both terms |
| `lost_penalty` | optional: one value per fleet, the part of `penalty` on catch that finds no fish (R29); reported by removal row as `lost_catch_penalty` |
| `largest_rate` | optional: the largest harvest rate at age, all fleets together, before the cap; reported by removal event as `largest_harvest_rate`. Without it the check of the harvest rate fails *(proposed, #301)* |

The walk checks at every removal the names other than `lost_penalty` and `largest_rate`, one element per
fleet (also of `lost_penalty` when it is there), that `numbers`, each `catch_at_age` and
each `available` have the dimensions of `N`, and one value for the cap and the penalty. A `"continuous"` removal has the same interface.

## 6. Observations and likelihoods

**R30. Definition and optimisations.** *(proposed, #296)* Each observation is
defined by a plain form that reads only its own record: the state at its own
step, its versions and its data. Nothing is normalised across observations.
These optimisations are allowed when the state is deterministic, each tested
equal to the plain form to 1e-10 relative on objective, gradient and reported
quantities:

| Optimisation | What it does | Where | Used for |
|---|---|---|---|
| Batched | one matrix product (accumulators x key) per fleet, after the walk | the prediction, all compositions | fitting, simulation, residuals |
| Constant key | the product of rebinning and key is formed once when growth is fixed | the prediction, compositions of a fleet without a kept curve at length (R58) | fitting, simulation, residuals |
| Lean | `log_norm` + sum of counts times the log prediction, with `log_norm = lgamma(n + 1) - sum(lgamma(counts + 1))` made in setup | the density, multinomial | fitting |
| Zero cells | R31: the cells to use are an argument of the density | the density, multinomial and Dirichlet-multinomial | fitting |

The plain forms are written first (#300) and stay in the tests as the
reference; the package has one density per likelihood (R7). Evaluating each
composition at its own event makes the gradient about 1.5 to 1.7 times slower,
so the batched prediction is the default. A later state-space mode predicts at
each event, with the same densities.
`catchability_unit = "centred"` is the one exception to this rule: its centre
is a mean over the series (R37), and such a mode refuses it.

**Index**, for row i of an index with catchability version q, creep c,
hyperstability omega and extra SD tau:

```
log pred_i = log(1 + c * creep_step_i) + omega * log(V_i) + (1 - omega) * log(V0) + log q
sigma_i    = sqrt(sd_log_i^2 + tau^2)
term_i     = -dnorm(log value_i, log pred_i, sigma_i, log = TRUE)
```

**Compositions**, for a record with accumulator A (numbers at age):

```
at_length = sum over partitions g of (key[g] %*% A[, g]) * s
                                               # s: the curve at length (R58); 1 if A has sel
binned    = rebin[scheme] %*% at_length        # tails and pooling included
p         = add_constant(binned)               # R32; sums to 1
term      = -log density(counts | n, p, theta)
```

| `distribution` | Density |
|---|---|
| `"multinomial"` | counts, unrounded, with probabilities p |
| `"dirichlet"` | proportions, concentration n x theta x p |
| `"dirichlet_multinomial"` | counts, unrounded, concentration theta x p: the saturating form (SS3 `CompError` 2; section 14). Legacy preset: counts rounded by largest remainders (`.opal_integerize_composition()`), and a sample whose n rounds to 0 is skipped. R56 |

*(proposed)* The sum is over the partitions that the sample covers (R60). The curve `s`
belongs to the partition, so it is inside the sum. Partitions that share the curve are summed
first and multiplied once, which gives the same.

All densities keep their constants, as in 0.2.0. For counts x and n = sum(x):

```
multinomial:            log_norm + sum(x * log(p))
dirichlet_multinomial:  log_norm + lgamma(theta) - lgamma(n + theta)
                        + sum(lgamma(x + theta * p) - lgamma(theta * p))
```

Weight compositions use the same key; `rebin[scheme]` maps length bins to
the sample's weight bins (under the legacy preset through the model's weight
grid).

*(proposed, #301)* When partitions have different length-weight relationships, each has its
own matrix, `rebin[scheme, g]`, inside the sum: a length bin holds fish of another weight. The
bins of the sample, their pooling, the size range and the observed counts are one thing for
all partitions, since a weight sample does not say whose weights they are. The rule for the
tails holds in weight too: with `"accumulate"` the first and last bin take every lighter and
heavier fish of each partition, with `"truncate"` those outside are dropped, which may be fish
of other lengths in each. The default edge tolerance comes from the narrowest length bin in
weight, over the relationships. One matrix serves the partitions that share a relationship.

**R31. Zero cells.** *(proposed, #364)* When fitting, the multinomial and
Dirichlet-multinomial terms use only the cells with a count above 0. The others
contribute exactly 0, for the Dirichlet-multinomial because the concentrations
sum to theta. This holds only while p sums to 1, so a test checks that it does.
For the Dirichlet-multinomial such cells are common: its data carry no constant
under the default preset (R54), and are rounded under the legacy preset. A cell
is skipped when its count is exactly 0, on unrounded data too. The multinomial
has such cells only when `add_to_comp` is 0; its smaller tape comes from the
lean form. The rule does not apply to the Dirichlet.

**R56. Unrounded Dirichlet-multinomial.** By decision (2026-12-22) the default
preset fits it to the counts as given, n times the observed proportions, as
Stock Synthesis does. Samples of whole fish are not affected; for samples
scaled down to a small n, rounding empties the tails and biases the fit (1,000
fish scaled to n = 5: an SD of 4.00 estimated as 1.6). The legacy preset keeps
the rounding. How whole fish are simulated (2026-12-24) and counts rounded for
residuals (2026-12-22) is decided too, for both presets; the rest is
*(proposed, #300)*:

* opal has its own density, the usual one written with `lgamma()`, because
  `RTMBdist::ddirmult()` refuses fractions outside the tape. On whole counts
  the two agree.
* Simulation draws whole fish from the same function, for the multinomial too.
  Every n that is not whole is rounded up or down at random, with its fraction
  as the probability of up: 7.4 gives 7 fish in 6 of 10 simulations and 8 in
  4, and 0.3 one fish in 3 of 10. The mean is n for every sample. The size is
  drawn in the simulation branch only, so one object can both fit and
  simulate, and the fit draws no random number.
* Residuals of both need whole counts: `.opal_integerize_composition()` of the
  data, which rounds by largest remainders to a total of `floor(n + 0.5)`. For
  a fit with random effects the same function is built again with these data.
* A multinomial or Dirichlet-multinomial sample with n below 1, after `n_cap`,
  `var_adjust` and the weight, has no residual (decided 2026-12-24): any
  distribution of proportions has a variance of at most p (1 - p), and these
  two exceed it exactly when n is below 1. Such an n is a weight, not a number
  of fish. An n within 1e-9 of 1 is 1. One message counts these samples and
  their part of the sample size. A Dirichlet sample does not count fish and
  has residuals at every n.
* A count has a range of residuals, from the probability of fewer fish to that
  of as many or fewer; the residual is a random point in it. The tests compare
  the ends of the range (2026-12-24). Only the bins of whole-fish samples draw
  a random number, one for each bin that has a residual, calculated or not. A
  Dirichlet bin draws none, and neither does a sample without residuals, so
  they do not change the residuals of the others.
* A Dirichlet bin with an expected concentration, n x theta x p, below 1e-4
  has no residual (decided 2026-12-24): the constant put there would decide
  it. With random effects it is that expected from the data before the bin (R7).
* A message says when a sample is scaled down so far that theta runs to its
  bound.

**R32. The constant `add_to_comp`, predictions** (#352). With y the binned
prediction and a the constant: default preset, added to proportions, so that
its effect does not depend on `count_units`: `p = (y / sum(y) + a) / (1 + n_bin
* a)`; legacy preset, added to numbers before normalising, `p = (y + a) / sum(y
+ a)`, as 0.2.0. When every binned prediction is 0 (a trial selectivity
outside the sample's bins with `tails = "truncate"`), `y / sum(y)` would be 0 /
0. So a guard goes wherever a prediction is divided by its sum: `(y + t /
n_bin) / (sum(y) + t)` with t = 1e-30. It changes an ordinary prediction by
less than rounding, and an empty one becomes uniform, as in 0.2.0 when a is
above 0. No branch is taped.

**R54. The constant, observations.** For the multinomial and the Dirichlet,
setup adds the same constant to the observed proportions of each sample under
both presets, by the default formula of R32 with the observed proportions in
place of `y / sum(y)`, which is what 0.2.0 does, and Stock Synthesis. A
prediction equal to the data then gives the best fit; on the predictions alone
the constant biases the fit: with 40 bins and a = 1e-3, a length SD of 4.00 is
estimated as 3.87 by the multinomial.

For the Dirichlet-multinomial the default preset adds it to the predictions
only (decided 2026-12-22). This likelihood reads a trace of fish in an empty
bin as evidence. In a test on unrounded data, a = 1e-8 on both sides gave an SD
of 4.04 to 4.13 for a true 4.00, and 3.99 to 4.01 on the predictions only. At a
= 1e-3 both are biased: up to 4.4 on both sides, with the weight of the data
overstated, and 3.86 on the predictions only. This is a difference from Stock
Synthesis, which adds `addtocomp` to the data as well. The help of `weights()`
and of the composition functions and the notes of the converters say so, and
advise keeping the small default (#300). The legacy preset is unchanged: the
constant is on both sides, and rounding to integer counts removes most of it
from the data again.

The multinomial and Dirichlet-multinomial take their proportions times n. The
Dirichlet takes them once under the default preset; the legacy preset adds the
constant to them a second time, as 0.2.0.

**Simulation and the constant** *(proposed, #363)*. Data simulated for a refit
must follow the density that is then fitted. `simulate()` on the fitted object
follows the same rules, in the simulation branch (R7).

| Distribution | Drawn from | Constant added to the simulated data by setup |
|---|---|---|
| multinomial; Dirichlet-multinomial under the legacy preset | the prediction before the constant, `y / sum(y)` | yes |
| Dirichlet-multinomial under the default preset | the density as fitted, constant included | no (it never is) |
| Dirichlet, both presets | the density as fitted, constant included | no: `opal_simulate()` marks the samples in a column `constant_added` of `data$compositions` (**new**) |

`constant_added` is logical; NA or absent means FALSE. Setup adds nothing to a
marked sample, so under the legacy preset it skips both additions. The
Dirichlet differs because it reads the logarithm of every proportion: a
constant put in place of a drawn value near 0 changes the likelihood. In a
test with 20 bins, most of them empty, and theta = 10, the refit gave theta =
18 to 23 when the draw left the constant out and setup added it, and 9 to 19
when it was in the draw and added again (a = 1e-3 and 1e-8). The rule above
gives 10.0 at a = 1e-3. A gamma draw too small for the computer is 0; it is
raised to the smallest positive number, because the density needs values above
0. The gammas are drawn on the log scale (#300), so that a Dirichlet-
multinomial with such concentrations still puts its fish in each bin with the
probability p; draws of 0 would lose that. The raised values limit the rule:
theta is recovered only when the smallest concentration, n x theta x p, is
about 0.01 or more in every bin (10.0 at 0.01, 12.2 at 0.001). At the default
constant, 1e-8, every empty bin is far below that: theta was 14.2 here, and
with a true theta of 1 the refit failed. Pooling the tails cures both, so
recovery is tested with pooled tails or a = 1e-3. `opal_simulate()` says so
when a bin is below 0.01.

A sample whose `y` is all 0 (legacy, R18) is drawn from the uniform
expectation of the guard in R32.

**Simulation, priors and weights** *(proposed, #363)*. Two limits of
`simulate()` in 0.2.4 (its help page, #356) are settled here.

* *A prior on random effects.* In 0.2.4 `simulate()` stops, because the prior
  evaluates a second density of the same random vector. In the order of section
  4.2 it would run, but the draws would ignore the prior: with SDs 0.6 and 1
  they had SD 0.60, where the two densities together imply 0.51. On this engine
  random deviations are drawn once, from the product of their density, with its
  weight, and their normal priors, which is normal too: precision `lambda *
  count / sigma_r^2 + 1 / s^2`. Other random effects, whose only density is
  their prior, are drawn from it where it is normal or lognormal, before the
  deviations, which follow a `sigma_r` that is random itself. Catchability
  that opal only averages over keeps its value (section 8, #444). A prior of an
  element that the map fixes does not count. With a prior of another form, or
  without any, simulation stops with an error that says so *(decided 2027-01-01,
  #361)*. Under the default preset setup refuses a prior beside the density of
  random deviations, as they have their distribution already, unless that has the
  weight 0: then the prior is the only one *(proposed, #301)*.
* *Weights (lambda).* In 0.2.4 the draws ignore them. By decision
  (2026-12-24) simulated data and residuals follow a weight where the weighted
  term is a known distribution of the data: indices and deviations have SD
  `sd / sqrt(lambda)`, a multinomial sample has n x lambda fish. The weight is
  applied after `n_cap` and `var_adjust` and before rounding, and may be above
  1. The two Dirichlet distributions have no such form: they are simulated,
  and have residuals, without the weight, with a warning that names the
  fleets. With a weight of 0 there is no residual, and the data are simulated
  without it, with a warning. The fit keeps lambda times the term. Data
  written for a refit carry the weight once: the configuration keeps its
  lambda and SDs, and a multinomial sample is written with n = fish / lambda,
  `n_cap` NA and `var_adjust` 1 (`.opal_simulated_counts()`).
* *Fixed and shared deviations.* `simulate()` keeps a random deviation that
  the map fixes at its value. It draws each
  estimate once: elements that share it have the same value (#361).
* *Weighted deviations* are drawn with SD `sigma_r / sqrt(lambda)`, and their bias
  adjustment follows the weight (R35; decided 2026-12-31), so that simulated mean
  recruitment lies on the curve.

**The objective** is the sum of the reported weighted terms (invariant 6).
The report keeps the seven components that `opal_data_weights()` reads
(recruitment, initial recruitment, prior, penalty, index, length
composition, weight composition), each observation term keyed to its
record. A lambda multiplies its term, as today; a lambda of 0 gives exactly 0,
also for a term that is infinite. The penalty of the walk includes that of the
initial state.

## 7. Recruitment deviations and bias adjustment

This section is the work of #361: the map and the density first, then the bias
adjustment.

**R33.** A map from the configuration says which deviation each settlement
event uses, so deviations can be per step, per year or per event. *(proposed,
#361)* They are a linear map of the estimated values, `rdev = M z`. M has
one row per settlement event; `z`,
named `rdev_est` (**new**, decided 2026-12-30) in the parameter list under both
presets, replaces `rdev_y` as the estimated vector (0.2.0's `random = "rdev_y"`
is translated on import; a fit of the new engine that was stored with `rdev_y`
gets the new name from `opal_read()`, and `rdev_y` in `phases` on the new
engine is an error that names `rdev_est`; `opal_phases()` also takes
`recruitment_deviation`). The density
is on z: independent normal, mean 0, SD `sigma_r`. Fixed means `estimate =
FALSE`; a deviation held only by its phase, or by a profile, keeps its column,
density term and b. By decision (2026-12-22) a fixed deviation is therefore
left out of the penalty and tied ones count once; counting a deviation that is
not estimated pulls an estimated `sigma_r` down.

| Configuration | M |
|---|---|
| `deviations = "per_step"` | identity |
| `deviations = "per_year"` | indicator: the steps of one model year share a column; `sigma_r` is then an annual SD |
| `deviations = "per_event"` | as `"per_step"` with one `recruitment` row |
| row with `estimate = FALSE` | a column of its own, which the density leaves out |
| no row for a step | a zero row |
| rows with one `share` label | one column |

Initial-age deviations follow R33 in the same way: under the default preset a
fixed one has no density term and tied ones count once; under the legacy
preset all are counted, as in 0.2.0 *(proposed, #361)*.

`deviation_map` stores M by its non-zero entries: `row`, `column`,
`weight`. Example, `"per_year"` on a quarterly model, steps 1 to 5:

| row | column | weight |
|---|---|---|
| 1 | 1 | 1 |
| 2 | 1 | 1 |
| 3 | 1 | 1 |
| 4 | 1 | 1 |
| 5 | 2 | 1 |

As every parameter vector, `rdev_est` has one element per row of `parameters`.
Rows that share an estimate are tied by the object's map, and M uses the first of
them only. A fixed deviation keeps an entry of M, so that its value stands in one
place, the parameter list. *(proposed, #361)*

`deviation_terms` says what the density counts, for both blocks: `parameter`
(`rdev_est` or `init_rdev_a`), `position` in it, and `count`, how often. Under the
default preset every estimate has one row with count 1. The penalty is
`-lambda * sum(count * log N(z; 0, sigma_r))`, and `simulate()` draws z with SD
`sigma_r / sqrt(lambda * count)`. *(proposed, #361)*

**R34. Index.** A recruitment deviation is indexed by its spawning step, as in
0.2.0, SS3 and MULTIFAN-CL. With the legacy timing (spawning and settlement at
fraction 1) the recruits of deviation s enter at the start of step s + 1.
`"per_year"` groups steps by the model year of spawning. *(proposed, #361)*
There `index` counts model years from 1, for the deviations and for their
`recruitment_bias_adjustment` rows, and `years = 2002` in `parameter_values()`
and `priors()` (#347) selects the deviation of that model year; `step_in_year`
stays an error. Setup gives every settlement event the b of its model year.

**R35. Bias adjustment.** The recruits of event i are multiplied by
`exp(rdev[i] - b[i] * 0.5 * sigma_r^2)` (Methot and Taylor 2011), with b from
the map and the estimation mode:

| Deviations | b |
|---|---|
| random effects (Laplace), or sampled (MCMC) | the variance of their density over `sigma_r^2`: 1; with a weight lambda `1 / lambda`; with a normal prior too, see below |
| penalised fixed effects | the `recruitment_bias_adjustment` rows (a ramp, or 1) |
| fixed at 0 | 0 |
| fixed at another value (for example `init_from()`, then `estimate = FALSE`) | the b it came with: its `recruitment_bias_adjustment` row, in every mode |

The rules one by one:

* One function gives the b of every deviation from the configuration, the set of
  random effects and whether the deviations are sampled
  (`.opal_deviation_bias_values()`); setup, `opal_mcmc()` and, later, phased
  random effects (#281) and projections (#310) call it. *(proposed, #361)*
* An imported ramp is used for penalised fits only. Setup says when a ramp is
  set aside (`setup_bias_adjustment_unused`) *(proposed, #361)*. A deviation
  without a row of its own has b = 0.
* **Weights** (decided 2026-12-31). A weight lambda above 0 on the deviations is
  the same model as the SD `sigma_r / sqrt(lambda)`, and b follows it: `1 / lambda`
  for random and sampled deviations, and the formula below for penalised ones.
  Values in the configuration are used as they are in penalised fits. Setup names
  the SD that the weight means (`setup_deviation_weight`). Under the legacy preset b does not follow a weight.
* **Normal priors on random or sampled deviations** *(proposed, #361)*. `b
  sigma_r^2` is the variance of the whole density, that of the deviations and a
  normal prior of SD s together: `b = 1 / (lambda * count + (sigma_r / s)^2)`,
  with a weight of the prior in s. Without a prior this is the rule above. With
  lambda 0 the prior is the only density, and b is `(s / sigma_r)^2`: 1 when s
  is `sigma_r`, the same model as the usual one. With b = 1 a prior with s 0.3
  at `sigma_r` 0.6 would put mean recruitment 13% below the curve. Other priors
  than normal ones are not in b. A prior mean other than 0 moves mean
  recruitment, as it says. b is a constant, right at one `sigma_r` only, so an
  estimated `sigma_r` beside such a prior is refused, on both presets, by setup
  and by `opal_mcmc()` *(decided 2027-01-01)*.
* **Without a density** (lambda 0 and no normal prior) random and sampled
  deviations are refused, and `opal_bias_adjust()` gives b = 0.
* Fixing a deviation at its own estimate leaves that recruitment unchanged
  (decided 2026-12-22); with b = 0 it would rise by `exp(0.5 * sigma_r^2)`,
  20% at SD 0.6.
* A profile over a deviation does not change its b, also at 0 (decided
  2026-12-22). It pins its parameter inside an internal rebuild: the
  parameter's column, density, prior and b stay, so the objective at the
  estimate is that of the fit *(proposed, #373)*.
* On this engine `opal_profile()` takes the name of one estimate in
  `opal_estimates()` and values in its unit, and its results show both (decided
  2026-12-31). A name of the engine is an error that gives the readable one, unless
  the user asks for internal names (`names = "internal"`, decided 2026-12-31).
* `init_from()` given a fitted object also writes the b that the fit used into the
  `recruitment_bias_adjustment` and `initial_bias_adjustment` rows, and says so,
  when both penalise the deviations. The b of random effects follows from their
  being that, so a penalised `cfg` keeps its own. Under `fixed = "keep"` it also
  keeps its own, all of it and with a message, when any of its values is other
  than 0 and 1, whoever wrote them: half a ramp is no ramp. Recruitment and the
  initial state are decided each for itself. `"replace"` takes the fit's
  *(proposed, #373)*; `opal_bias_adjust()` gives a new one. Given a plain
  parameter list it leaves those rows alone and says so. In 0.2.x it copies the
  estimates only, and so it does from a fit of that engine. Where the fit held a
  deviation at 0 and the configuration estimates it, the configuration keeps its b
  *(proposed, #373)*.
* In the first row of the table 1 stands for `diag(M M')` under the default
  preset. Under the legacy preset, whose density counts a deviation shared by m
  steps m times, its SD is `sigma_r / sqrt(m)` and b is 1/m, as the warning of
  0.2.4 says (#359); in general `diag(M C^-1 M')`, with C the diagonal matrix
  of the number of steps that use each column. It does not apply to fixed
  deviations *(proposed, #361)*.
* `opal_mcmc()` samples the deviations, so its build uses the first row
  whatever mode the fit had, and says so when the fit had another b
  (`mcmc_bias_adjustment`) *(proposed, #361)*. Draws that are attached as a list, a
  matrix or an array have the same b, whatever the fit has, unless the list gives
  theirs in `bias_adjustment`; `opal_attach_mcmc()` says so when the two differ
  (`mcmc_attached_bias`) *(proposed)*. Another program that sampled the runtime of a
  penalised fit sampled with the b of that fit, and has to give it.
* Initial-age deviations follow the same rules with `initial_bias_adjustment`.
  The mode is decided per parameter vector: recruitment deviations can be
  random while the initial-age deviations are penalised *(proposed, #361)*.

**Penalised fits: the formula** (#361). `opal_bias_adjust()` gives

    b = diag(M V M') - diag(M Cov(z) M') / sigma_r^2,   V[k] = 1 / (lambda * count[k]),

kept within 0 and its first term, with `count` from `deviation_terms` and `Cov(z)`
the block of the inverse Hessian over all estimated parameters: the variance the
density gives a deviation less the variance left after the fit. A deviation of its
own, or one that m steps share under the default preset, has
`1 - SE^2 / sigma_r^2` (Methot and Taylor 2011); one that m steps share under the
legacy preset has `1/m - SE^2 / sigma_r^2`, and a message says that its SD is
`sigma_r / sqrt(m)`. Initial-age deviations follow the same rule. The refusal of
0.2.4 for shared deviations is lifted on this engine. *(proposed, #361)*

By the law of total variance the estimates vary by the first term less the second,
so estimated recruits average the estimated curve. This is exact for data that are
linear in the deviations with normal errors, when the true deviations follow the
density. In simulations (Opakapaka, quarterly yellowfin; steps tied at the end, in
pairs, by year) the mean multiplier was 0.995 to 1.004 and B0 off by at most 3%, as
without sharing. When the data are not linear, estimated recruits were 1 to 6% too
high at `sigma_r` 0.6 in one-deviation cases. When the fit shares deviations that are
independent in truth, the formula does not hold: with four quarters sharing one, B0
was 9% too high; with the last three steps of a series it made no difference. A short
series with an unknown B0 can be worse: with an index of five years alone, estimated
recruits were 12% above the curve, and on it with B0 and catchability known.

**Deviations at a bound** *(proposed, #361)*. The SE of a deviation at a bound is
the one it would have without it: the deviations stay in the Hessian from which b is
computed, other parameters at a bound do not. If that Hessian is not positive
definite, those at a bound get b = 0, as in 0.2.4. With b = 0 at a bound, b jumps
between refits: of 240 simulated fits 180 settled with it, and all 240 with this
rule.

**`sigma_r` of penalised fits** (#377). `opal_tune_sigma_r()` refits with
`sigma_r` fixed until the value a refit implies is the value it was given. Under
`"update"` that is `sqrt(var(dev) + mean(SE^2))`; under `"ss3"` it is the value
at which the slope of Stock Synthesis' objective in `log(sigma_r)` goes from
negative to positive, with b computed again at each value. The slope counts
`sigma_r` everywhere it enters, also in mean recruitment through b.
*(proposed, #377)*:

* The estimated recruitment and initial-age deviations count, together, except
  those at a bound. Under `"ss3"` so do those fixed at a value other than 0, with
  their b, as Stock Synthesis counts deviations it reads (decided 2026-12-30); not
  in a block whose lambda is 0, and with a lambda other than 0 and 1 the fit is
  refused under the legacy preset.
* A shared deviation counts once, in the sums and in the number of deviations
  *(proposed, #361)*. With `w = lambda * count` the weight of the density,
  `"update"` is `sigma_r^2 = (sum(w (z - mean(z))^2) / (K - 1)) + mean(w SE^2)` over
  the K distinct values, and `"ss3"` has `sum(w b)` for the weight of
  `log(sigma_r)` and `w z^2` for the squares.
* On this engine the result is written into the configuration: `sigma_r` fixed at
  the answer, and the rows of b *(proposed, #361)*.
* The next value is a secant step in `log(sigma_r)`. The search has settled when
  the distance to the zero of the secant, not only the change, and the change of
  b are within `tolerance`: towards `sigma_r` = 0 the change vanishes for any data.
  It covers 0.05 to 3 and starts at the value of the fit, or at 0.6 when the fit
  estimated `sigma_r` (decided 2026-12-30).
* The b of a poorly informed deviation can go to and fro. When its change does not
  shrink between two refits at almost the same `sigma_r`, the next ones go half as
  far (decided 2026-12-29). The settled test compares the b used with the b asked
  for, as before. `opal_bias_adjust()` has no such step on purpose, because the
  effect is small: on the bundled bigeye model with `sigma_r` 0.787, one of 268
  deviations goes between b = 0 and 0.113, which moves B0 by 0.06% and spawning
  biomass by at most 0.12%.
* Stock Synthesis holds b, and with b held the answer of `"ss3"` need not be a
  minimum. The value is returned without that standard error; the help explains the
  difference, and the stored result says why the standard error is missing (decided
  2026-12-30: no warning).
* The change of `"ss3"` in `log(sigma_r)` is `-g / (2 n)`, with g the slope of the
  objective and n the number of estimated deviations that count.
* Refits 5% below and above the settled value have to point back to it, and the
  change at the value has to lie between theirs, so that it is a minimum. What
  happens between the three is not seen. Settled is judged by the change at the value
  itself, divided by the slope between the two refits. A refit beside the value whose
  b still moves by more than 0.1 after 10 refits (a deviation at its bound) is a
  failure, not a measurement. When a refit on the way
  pointed away from the answer, a warning says that there may be a second one; the
  function does not search for it.
* A value that collapses, runs to a limit, does not settle, fails that test, or
  has an approximate standard error of `log(sigma_r)` above 0.5 is an error (decided
  2026-12-30, both the error and the limit). The condition holds the refits and the last fit, marked as no estimate. The standard
  error comes from the refits beside the answer and is given for both methods.
* Only the slope of the objective in `log(sigma_r)` and the names of the two
  deviation blocks come from the engine, so they are what a new engine changes.

*(proposed, #361)* The draws carry the b they were sampled with, as vectors in
the MCMC record (*(proposed, #301)* on this engine `x$mcmc$bias_adjustment`, with
`recruitment` by settlement event and `initial` by initial age; for 0.2.x draws `bias_adj_y` and `init_bias_adj_a` of the
stored data). Everything that evaluates a draw (`opal_posterior()`,
`opal_check()`, MSY, projections, the `get_*()` tables) uses that b, not the
fit's. Otherwise the draws of a penalised fit with a ramp would be sampled
with b = 1 and summarised with the ramp. The penalised estimates are then a
starting point for the chains, not the mode of the posterior, and
`opal_mcmc()` says so when the two b differ. Comparisons of fit and posterior
name the b of each.

**R36. Legacy preset.** *(proposed, #361)* Every step has its own column in M
unless its deviation is fixed or tied. A deviation fixed in the `parameters`
table keeps its value, and tied ones share a column, as under the default preset,
so that `simulate()` neither redraws nor separates them. What differs is `deviation_terms`: a fixed value has a
row too, and a value shared by m steps has count m. The objective is that of
0.2.0, whose penalty runs over every step, and `simulate()` draws a shared value
with the SD that this implies, `sigma_r / sqrt(m)`. Initial-age deviations are treated in the same way. In penalised fits a fixed deviation
keeps its ramp value; in fits with random effects or MCMC it follows the last
two rows of the table in R35. Penalised legacy fits are then unchanged; legacy
fits with random effects and MCMC of legacy models change through b (R35), by
decision.

The treatment of poorly informed deviations at the ends of the series
(#362) writes `estimate` and `share` on these rows and needs nothing
more here.

## 8. Catchability

**R37.** The setting `catchability_unit` (**new**) gives the unit of the
stored q, its bounds and its prior:

| Value | Prediction | Preset |
|---|---|---|
| `"uncentred"` | as in section 6: q times the vulnerable quantity | default, once the new engine is the default one (9.1); `"centred"` until then |
| `"centred"` | 0.2.0: `log pred_i - centre`, with `centre = log(mean(exp(log pred)))` over the rows of the index that use the same catchability version, before q is added | legacy |

A version with no index rows has no prediction, so no centre is formed for it.

**Hyperstability under `"uncentred"`** (decided on 2026-12-31). It is relative to the unfished stock:
`log pred = log q + log(V0) + omega log(V / V0)`. `V0` is one number for each index, what it
would see of the unfished equilibrium at the start of step 1 (no deviations), with the biology,
selectivity and weight of its first record. It is at the start of the step also for an index that
is observed within it: one constant does not change the estimates. So q is the index per unit of the stock when the stock is unfished,
its default start, bounds and prior mean the same for every omega, and nothing depends on the unit
of numbers. With `V^omega` alone, q takes up `V^(omega - 1)`: the prior and the bounds then pulled an estimated omega
(0.4 became 0.465 in a stock of 280,000 fish).

* The estimated results do not depend on the reference: with one estimated q for each index, the
  stock, omega and the predictions are those relative to the mean stock, or centred, but for the prior and
  bounds of q. This holds with selectivity that changes in time, because `V0` does not follow it.
* It matters where q is fixed, or shared by several indices, and omega is not 1: these are then tied at the
  unfished stock.
* With omega 1 the formula adds an exact 0.
* The mean of the series would do as well, but it is another mean over the series (section 6), and q would
  change its meaning with every new year.
* Under `"centred"` there is no `V0`: the centre takes up any constant, and the predictions are 0.2.0's.

**R38. Start.** *(proposed, #302)* Under `"uncentred"` a default start is the
mean level of its index over the unfished vulnerable quantity, with
bounds of 0.001 to 1000 times that value; where the model cannot be calculated
it starts at 1 with a message. It is a number in the table that
`opal_config()` or `form()` writes, not one that setup calculates, because the bounds and the
prior go with it. The rules, also those of a change of unit, are in CONFIG-SPEC section 5.12.

**The default prior on the uncentred q** (#302). By decision (2026-12-22) it
is lognormal, centred on the start, with SD 5 instead of 1.5: still a proper
prior, which MCMC without bounds needs (#365). The start is computed at the
starting B0, so a prior on the uncentred q is also a prior on B0, and every
index adds one. With SD 1.5 it moved B0 by +0.13% on Opakapaka and +0.27% on
IO yellowfin. Decided on 2026-12-31, after a trial on five models with 1 to 7
indices (penalised fits): SD 5 is final. It moved B0 by at most 0.36%, or 0.04 standard
errors, also with a start of B0 three times too high; 1.5 by up to 4%. With the data of a
swordfish model at 3% of their weight and such a start, SD 5 moved B0 by 1.7% and SD 1.5
took it to three times the estimate. The legacy preset is unchanged.

**R39.** *(proposed, #302)* `opal_catchability()` returns the same columns
under both settings and for both engines (with omega other than 1, the q of a 0.2.0 fit is that of
`V^omega`, without `V0`): the centre is formed as in R37, also under
`"uncentred"`. `setup_catchability_centred` is issued only under
`"centred"` and says how to switch.

**R38a. Averaging over q** (#444; that it is the default under `"uncentred"` was decided on 2026-12-31, the
rest is *(proposed)*). With random effects `u` the fit maximises `L(theta) = integral p(data, u | theta) du`.
With q in `theta` the two units are different models (R41). With log q in the integral too, under a flat
measure, they are one: `log q (uncentred) = log q (centred) - centre(theta, u)` shifts log q by a number that does
not depend on it, with Jacobian 1. So the setting `average_catchability` puts `log_cpue_q` in the random
set of the inputs:

| `average_catchability` | `"uncentred"` | `"centred"` |
|---|---|---|
| `"auto"`, both presets | averaged | not |
| `"yes"` | averaged | averaged, the same fit without a prior on q |
| `"no"`, and a configuration without the setting | not | not |

* Only where another estimated parameter is random, and only for q that the table does not make random
  itself. No other fit changes, and the walk knows nothing of it: the inputs have `averaged`, the names of
  the parameters that the setting put in the random set.
* In simulations of a small model (25 years) q held outside the integral gave larger errors of B0 with a known
  `sigma_r`, most with an index of the last 15 years, and hardly other ones with `sigma_r` estimated too, where however more fits
  had no estimate. Averaged over, they are those of the centred unit.
* Given `theta` and `u`, log q is normal with a flat or a lognormal prior, so its part of the Laplace
  approximation is exact.
* A q without information has an infinite integral: setup holds it at its start. A weight of 0 on an index
  counts as no information. The phases are made without it.
* The integral has no bounds, so the fit and `opal_mcmc(laplace = TRUE)` have none on q. Joint sampling does not
  average: it has those of q (`averaged_bounds` in the inputs), and its posterior does not depend on the setting.
* The phases before the last have q as a fixed effect, without bounds, and the random effects held at
  their start, as in any phased fit. The inner optimisation of the last phase starts from their q.
  A phased refit from a start that is given holds the random effects at the values of the object, not at those of
  the earlier fit, as a refit without phases does.
* `simulate()` does not draw it: that it is averaged over says that its value is unknown, not that it
  varies. A q that the table makes random is drawn like any random effect (#361).
* Where nothing is left outside the integral `opal_fit()` stops (`fit_nothing_estimated`) and names `"no"`.

## 9. Settings, migration, seasons and `min_age`

### 9.1 New settings

| Setting | Values | Default preset | Legacy preset | Issue |
|---|---|---|---|---|
| `catchability_unit` | `"centred"`, `"uncentred"` (section 8) | `"uncentred"`, once the new engine is the default one; `"centred"` until then | `"centred"` | #302 |
| `average_catchability` | `"auto"`, `"yes"`, `"no"` (R38a) | `"auto"` | `"auto"` | #444 |
| `length_grid_tails` | `"renormalise"`: each age's length distribution is truncated to the grid and rescaled; `"accumulate"`: fish beyond the grid go in the end bins, as SS3 | `"accumulate"`, once the new engine is the default one (#301, part D); `"renormalise"` until then | `"renormalise"` | #304 |

Setup reports a value that is not the preset's: `setup_catchability_unit` and `setup_length_grid_tails` in
CONFIG-SPEC section 9.4. The cap adds no setting. `f_cap` and
`catch_penalty_cv` stay reserved for `"continuous"` (stage 10).

**`length_grid_tails`** (#304). Decided on 2026-12-30: the default preset uses
`"accumulate"`, the legacy preset `"renormalise"`. The value of the default preset
changes together with the default engine, because the 0.2.0 engine cannot run
`"accumulate"`; it is one word, in `.opal_preset_length_grid_tails`. So is that of
`catchability_unit`, in `.opal_preset_catchability_unit`. A written
configuration has its value and keeps it. The rest of this section is *(proposed)*.
`P_a` is the normal distribution of length at age `a`, and `b[1] ... b[n + 1]` are the
edges of the `n` length bins.

| | `key[l, a]` |
|---|---|
| `"renormalise"` | `(P_a(b[l + 1]) - P_a(b[l])) / (P_a(b[n + 1]) - P_a(b[1]) + 1e-12)` |
| `"accumulate"` | `P_a(b[l + 1]) - P_a(b[l])`, with 0 for `P_a(b[1])` and 1 for `P_a(b[n + 1])` |

* All that uses length at age uses this one key, in the engine and at setup: selectivity,
  the selected weight, weight, maturity, fecundity and M at length, both kinds of
  composition, the start of B0. No quantity has a rule of its own.
* Under `"accumulate"` the shares of an age sum to 1 without a division, with a smooth
  gradient however far the age is beyond the grid. A negative SD at age (9.5) counts
  without its sign, as in `"renormalise"`, where it cancels.
* A fish counted in an end bin has the weight, maturity, selectivity and M of the middle
  of that bin, as in SS3. This matters when an end bin holds much of an age: its weight is
  too low at the upper end, and too high at the lower one. The remedy is a longer grid
  (`setup_bins_grid_short`); there is no setting for it.
* Under `"renormalise"` a class with almost no fish on the bins (a share near or below 1e-12)
  gets a weight, a selectivity and an M by length near 0, because the key divides by the
  share plus 1e-12. For M setup stops at a share below 1e-9 (`setup_mortality_length_bins`);
  under the legacy preset it warns, with the M of each class, and the model runs with the M
  of 0.2.0. Just above that share a class gets the M of the nearest bin, without a message.
  Weight and selectivity by length have the same limit, without a message.
* `"accumulate"` is the rule of SS3's population length bins (`calc_ALK()` in `SS_ALK.tpl`).
  SS3's data bins may be fewer than its population bins and then pool the rest at both
  ends; opal's samples have bins of their own (`tails`, CONFIG-SPEC section 5.10).
* The 0.2.0 engine has `"renormalise"` only: `setup_new_engine_only`.
* The default fecundity at age (a model with as many length bins as ages) is fixed input made
  with the key, at setup, from the configuration as it then is (CONFIG-SPEC section 5.9, #435),
  so it follows the setting. The starting value of B0 that `opal_config()` has written stays.
* At the lower end the two values hardly differ in what was fitted: with `io_yft` cut at
  35 cm the last year's spawning biomass is about 6% too low with both. Setup has no message
  on a grid that starts too high.

### 9.2 Migration

**R40.** *(proposed, #302)* `config_format` goes from 2 to 3. Format 2 is
taken (selectivity in natural units, #337); the issues that say "format 1 to
2" for catchability mean this step. Configurations below format 2 are still
rejected (`setup_config_format`).

**R41.** *(proposed, #302)* `opal_setup()` migrates a format 2 configuration,
with a message (`setup_config_migrated`). Migration changes no model:

| Format 2 configuration | Result |
|---|---|
| any preset, `catchability_unit` absent | `"centred"`, what its catchability means; q, bounds and priors unchanged. The message says how to switch |
| any, `length_grid_tails` absent | `"renormalise"`, the rule it was written under. An object of the new engine saved before the setting existed has to be set up again (`engine_inputs_changed`) |

For one estimated q per index the two units give the same likelihood, and
the same penalised fit when q has no prior and no active bound. **With random effects
they are different models**: the centre is a mean of predictions that depend on the
effects `u`, and the marginal likelihood integrates over `u` with one of the two q held. In the joint density
of stock, `u` and log q they are one (a shift of log q, Jacobian 1), so MCMC
with a flat prior on log q gives one posterior, and so does a fit that integrates q too. In simulations
of a small model the centred unit had the smaller errors of B0, nearly those of q
integrated. So opal averages over an uncentred q by default in a model with random effects
(R38a, #444). With a prior the
objective differs by the movement of the centre, so a conversion of the default
preset, which has one, would move its results: the user makes it, with `setting()`.

The changes of R49 that have no setting apply to a migrated configuration too,
and under the default preset cannot be undone (contract v7; users who need the
earlier model stay on 0.2.x):
the deviation map, the initial-age deviations, the bias adjustment by mode, b
of a fixed future deviation, where `add_to_comp` is added, compositions in a
step without catch, the prior of a shared value, the cap, and what the penalty
reads. The migration message
names each one that affects the configuration at hand (for the compositions,
the samples; for the cap, R53 after the fit).

### 9.3 Models with seasons

**R42.** 0.2.0's seasons (`n_season` above 1) import as `dt = 1` with one
catch pulse per season at fraction `(s - 1) / n_season`, never as
`dt = 1 / n_season`, which would turn annual ages into seasonal ones
(#308). In such a model *(proposed, #308)*:

* ageing, spawning and recruitment happen once a year, at fraction 1;
* `survival` rows cover the intervals between pulses;
* indices dated to a season are recorded at its fraction, before its catch;
* biology is that of the start of the year at every event, and setup says so
  (section 13.2 has the gap this leaves);
* a fleet's composition is catch-weighted over all its pulses of the year;
* the catch is imported as annual rows, with one `timing` row per fleet, step
  and season that has catch, whose `share` is that season's part of the year's
  catch. This works for any number of seasons, also one that does not divide
  12. Index rows of one series get the month in which their season starts, and
  a `timing` row with the exact fraction.

Models built with the verbs at the same fractions run too.
`sel_fa_external` imports as `selectivity_at_age` rows of form `"fixed"`,
one version per fleet, or per fleet and step for a three-dimensional array.

### 9.4 `min_age`

**R43.** (#360, decided 2026-12-30) `min_age` is the age in years of the first age
class when recruits enter it. It is `dt` (default: a fish is one step old at
settlement) or 0, set once in `opal_config(min_age = )`. It
moves the age labels of tables and outputs, the interpolation of vectors at
age, age-based selectivity, and the ages of growth (reference ages,
`growth_t50`, `growth_age_offset`, the K multipliers), all by the same shift.
The walk does not read it.

* A model with `min_age = 0` equals one with `min_age = dt` and every age one step higher.
  Under cessation growth, whose curve starts at age 0, the shift by hand is a
  `growth_age_offset` one step lower. `growth_plus_group = "ss3_approximation"` is not a
  function of age differences: it reads the age of the oldest class, as Stock Synthesis does
  with its accumulator age, so the length of the plus group differs *(proposed, #360)*. So does, a little, age-based
  double normal selectivity: Stock Synthesis's formula takes 0.99 of the oldest age for the end
  of its plateau.
* The first age of growth stands in one function, `.opal_first_growth_age()`, which
  `options$first_growth_age` and what setup calculates with a growth curve read
  *(proposed, #360)*.
* The 0.2.0 engine counts the ages of growth from one step, whatever `min_age` is. It does not
  run a configuration with another first age (`setup_new_engine_only`), except an import, which
  keeps the growth it had on both engines, and setup says so (`setup_growth_ages`). The setting
  `growth_first_age` holds it, so that the tables alone give the model *(proposed, #360)*.

### 9.5 The CV of length outside the reference ages

Decided on 2026-12-31 (#360). With growth variability `"cv"` the CV is linear in mean length
between the reference ages `A1` and `A2`. Outside them:

* **Default preset:** the CV at `A1` for every class younger than `A1`, and that at `A2` for every
  class of `A2` and older: by age, as Stock Synthesis with `CV_Growth_Pattern` 0 (`SS_ALK.tpl`,
  SS_Label_Info_16.5.3). `options$growth_cv_outside` is `"held"`. All forms of growth have it,
  fixed or estimated CVs, and what setup calculates with the SD (the default fecundity, the start
  of B0).
* **Legacy preset:** the straight line goes on (`"line"`), as in opal 0.2.0. The SD can fall to 0
  or below; setup warns (`setup_growth_sd`).
* **The 0.2.0 engine** has the rule of the preset too: the adapter gives it `growth_cv_hold = TRUE`
  under the default preset, when a class lies outside the reference ages, or the plus group's
  adjustment or K multipliers make the length at `A2` another than L2. Data with that field are not imported
  (`legacy_not_imported`) *(proposed)*.
* Under the default preset the SD can still fall to 0 or below between the reference ages, when K
  multipliers make a mean length there greater than L2 or smaller than L1.
* The form `"sd"` holds the SD outside the reference ages under both presets, as before.

## 10. Outputs

### 10.1 `get_*()` tables

All six functions are **new** (#311) and return a long `data.frame` from the
numeric pass (R25), at the fit or per MCMC draw. *(proposed, #311)* Each is
called as `get_ssb(x, by = "step", source = "fit")`: `by` is `"step"` or
`"year"`, and `source` is `"fit"`, `"mcmc"` (a column `draw`) or, from #310 on, the name of a
stored projection (R46). `draws` chooses draws. `get_selectivity()` has no `by`.

**R61. Partition columns.** *(proposed, #301)* Every public table or report of a value at age or
at length has these columns from its first version, also while every model has one partition, so
that a model with sexes changes no layout:

| Column | Meaning |
|---|---|
| `partition` | name of the partition, which with the table's other keys names a row; `"all"` for a sum over all partitions, and for the one partition of a model that is not split; a sum over some of them has the name of their group (e.g. `"female"`) |
| `sex`, `area`, `morph` | those of the partition, to filter by; NA where the model is not split by it, and in a sum over it |

`natal_origin` stays in the table `partitions` only, on purpose: `partition` leads to it.

**R44.** *(proposed, #311)* Common columns first: `year` (model year), `step`,
`t` (calendar time of the value), the partition columns of R61, then the
columns below, `units` where the values have one, then `value`; `draw` is added for draws. The table of reported
quantities (R45) has the same order, with `se` after `value` *(proposed, #303)*. Partitions add rows,
not columns: `get_numbers()`, `get_f()`, `get_selectivity()` and the catch at age have rows by
partition, the others are sums.

*(decided 2026-12-30)* The functions of 0.2.0's engine that had the names `get_recruitment()` and
`get_selectivity()` are internal, `.opal_v6_recruitment()` and `.opal_v6_selectivity()`, until #309.

*(proposed, #311)* `plot_biomass_spawning()` and `plot_recruitment()` have a 95% band: from the standard
errors that the fit stores (R45) or that are calculated for the plot, lognormal, or with `source = "mcmc"` the quantiles of the draws.

| Function | Further columns | Kind | By year |
|---|---|---|---|
| `get_ssb()` | `pool`, `quantity` | spawning output | the first spawning record of the year, not a sum or a mean *(proposed, #311)* |
| `get_numbers()` | `age` | stock | value at the start of the year, summed over the age classes of a year of age |
| `get_catch()` | `fleet`, `age` (NA = all), `units` | flow | sum |
| `get_f()` | `fleet` (NA = all), `age`, `quantity` | rate | annual equivalent, `"fishing_mortality"` only |
| `get_recruitment()` | `pool`, `spawning_step` | flow | sum |
| `get_selectivity()` | `fleet`, `age` or `length` | curve | no aggregation; ages in years |

`get_ssb()` uses the names of the `outputs` table for `quantity`, and returns
one more time than there are steps (R13), as `get_numbers()` does *(proposed,
#311)*: the value at the end of step s has the time and year of the start of
step s + 1, as 0.2.0 labels it. A quarterly model with spawning at each step
boundary therefore gives by year the value at the start of the year, which is
what the equivalent annual model gives; the values by step are there for a
mean. By decision (2026-12-22) `get_f()` returns `"harvest_rate"`, the
fraction removed by each removal, and `"fishing_mortality"`: for each removal,
`-log(1 - H)` with H its total harvest rate at age after the cap (`H * cap` in
section 5), divided among fleets in proportion to their rates (0 where H is
0); summed over the removals of a step, divided by `dt`, and averaged over the
steps of a year, those without a removal counting as 0. The harvest rate has no annual form, and
with several removals in a step a row for each, at its own time. `get_catch()` adds those of a step, and
every other flow by step has the time at which the step begins *(2027-01-02)*; with
`by_age = TRUE` it also has the numbers at age by partition. `get_selectivity()` gives a curve once,
at the first step for which it holds. `get_recruitment()`
gives recruits at the time they enter the population (deviation s at step s +
1), with the spawning step, from `settlement`, in the column `spawning_step`; age class 1 of the
initial state is the first row, with `spawning_step` NA, as where no recruits or those of several
spawnings enter. Fleets are in the order of the data, those without any catch left out. Average and apical F
are stage 3.

*(proposed, #311)* For annual tables, class a (from 1) belongs to the year of
age `(a - 1) %/% (1 / dt)`, plus 1 when `min_age` is above 0: quarterly
classes 1 to 4 are one group under either `min_age`, labelled as in the annual
model. F at a year of age is the unweighted mean over its classes.
`get_recruitment()` leaves out a model year that is not complete: the
deviation of the last step settles at the start of the year after the model,
and one quarter alone would look like a collapse.

*(proposed, #301)* `opal_check(scope = "mcmc")` and `opal_posterior()` evaluate the
walk of every draw, with its history, on one tape that is made at the first draw:
the same values but for rounding, and about 15 times as fast as in plain numbers on
IO yellowfin. A draw that fails a check on the tape is judged in plain numbers.
`opal_posterior()` summarises rows of the table `outputs`, with the columns of R44.
Its summary of the parameters is that of the draws in the unit of `opal_estimates()`;
`opal_derived(names = "internal")` gives that on the engine's scale.

*(proposed)* From the same walks the check takes spawning biomass and both depletions at
every time of R44, whatever the table `outputs` asks for, and judges their R-hat and
effective sample size by the limits for the parameters, on both engines
(`metrics$quantities`, without their values). A series that is the same in every draw
(range within 1e-10 of its size) or that the model does not have is left out; one that is
not finite in some draw fails the check.

**R63. The fit to the data.** *(decided 2027-01-01, #311)*
`get_composition_fit(x)` has a row for each bin of each composition record, and
`get_index_fit(x)` one for each index record. They begin with `year`, `step`, `t` (the time of
the observation in `timing`) and the partition columns of R61, which say what the
observation covers. `observed` and `expected` are what the density compares, from the
functions of the objective (`.opal_composition_expected()`, `.opal_index_expected()`), the
constant of R32 and R54 and the pooled tails included. Every property of a sample
(`distribution`, `n`, `theta`, `lambda`) is that of its own record, never of its type.

* The variance of an observed proportion is `p (1 - p) k`, with k = `1 / (n lambda)` (multinomial),
  `(n + theta) / (n (1 + theta))` (Dirichlet-multinomial) or `1 / (n theta + 1)` (Dirichlet). The
  covariance of the proportions has the same factor k, so the variance of a sample's mean size is k
  times the variance of size in the expected composition. `get_mean_size_fit(x)` has the
  observed and expected mean with this SD, one row for each sample (Francis 2011, TA1.8). With
  `by = "fleet"` it has the variance of the standardised differences for each type and fleet, and for the
  multinomial its inverse, the multiplier of the sample size (project lead, 2026-12-24, #312; the
  argument proposed). Samples of weight 0 and flat ones do not count.
* Weights are in the SDs as in simulated data (section 6): an index has `sd / sqrt(lambda)`, and a
  `lambda` of 0 counts as 1. The Dirichlet kinds have no distribution with another weight, so no SD
  (NA). One function (`.opal_sampling_factor()`) gives k here and for the residuals of #312. Records
  with a weight of 0 are in the tables, and open points in the plots of means and indices.
* The column `flat` marks the samples that the legacy preset compares with equal proportions
  (R18: a step without catch). That is no prediction: their expected mean, SD and residual are NA,
  `plot_mean_size()` draws them as crosses, and `plot_composition()` leaves them out of its sums
  and says so.
* An end bin that holds the fish outside the size range reaches, in the table, to the end of the
  sample's own bins. For the mean size these fish have the size of the end bin itself.
* `plot_composition()`, `plot_mean_size()` and `plot_cpue()` draw these tables, or the same
  columns made from the report of 0.2.0's engine. `plot_composition()` adds the samples of a fleet, sex and set of bins (those of
  the likelihood) with their effective sample sizes `1 / k` as weights, which is what they count for in the
  fit. `plot_cpue()` gives each index a y scale that its seasons share. Bars are 95% intervals.

**R64. Trend of the recruitment deviations.** *(decided 2027-01-01: two panels, the t-test; the rest
proposed, #311)* After Merino et al. (2022). `get_recruitment_trend(x)` fits a straight line by least
squares to the estimated deviations over the time of their spawning and gives the t-test of its slope.
Each estimate counts once: fixed deviations not at all, those that share one at the mean of their
times. Deviations with a standard error above 0.8 times the one that they would have without data are left
out; that SD comes from the objective's own density, so that a shared one counts as often as there. No autocorrelation in the test: in simulations the plain test gave p below
0.1 in 12.5% of data sets without a trend, and one with autocorrelation in 15%; the
autocorrelation of the residuals from the line is reported, over consecutive spawnings *(2027-01-02)*. The unfished spawning output over B0 is that of the same fit. Beside it stands
that of the same model with every deviation 0, initial and fixed ones too (project lead, 2027-01-01): it
is below B0 by the bias adjustment, and the area between the two is what the deviations do. For draws it is the
median over the draws. The trend is no part of `opal_check()`.

### 10.2 ADREPORT

**R45.** The `outputs` table decides what is ADREPORTed. The default is
0.2.0's four series. `recruitment` and `numbers` are opt-in;
`vulnerable_biomass` of an index is its `V` (section 4.2) without the 1e-6,
one value per index row. *(proposed, #303)* `numbers` is the sum over
`age_lower` to `age_upper`, one value per time; `recruitment` takes no ages
and no `target`, and setup rejects them. `vulnerable_biomass` of a fleet stays
a stage message: a fleet has no single observation time, so its definition is
still to be made. *(proposed, #303)* With `by_partition` the first four are those
of the partition, depletion relative to its own unfished output. The names in
`sdreport()` are those of the table's rows, no two alike. In a model with one
partition a row by partition beside the same row in total is refused. `"all"` is
no name of one of several partitions. On IO yellowfin `sdreport()` costs
about 2.6 s for a second tape plus 2 ms per value, on `opal_baseline` 4.9 s
plus 2.9 ms (0.2.0's engine: 10 to 17 s and 2 ms on IO yellowfin).

**R62.** *(proposed, #303)* A fit keeps the Hessian of its fixed effects once,
in `x$fit$hessian`: with random effects that of the marginal objective. It is
the one that `opal_check()` calculates, or is made when it is first needed. With
it are the gradient and a mark, `valid`, by the rule of `opal_estimates()`
(#388): positive definite, no parameter held at or outside a bound, and at
most 0.01 standard errors from the optimum. With parameters held at a bound,
`positive` is the answer for the others, as in `opal_check()`. The record has a hash of
its content and a key of what it was made for: the engine's code and the stored
identity of the model and the fit. A record that was changed or is of anything
else is made again. After a check that ended in an error it gives nothing. What needs the
covariance of the estimates reads it through one function (`.opal_fixed_covariance()`), which is an
error of class `opal_covariance_invalid` when it is not valid. Its
argument `max_distance` accepts another distance from the optimum, as that of
`opal_estimates()`, and nothing else. It is not part of the
identity of the fit, which can be without it.

**R63.** *(decided 2027-01-01)* `opal_fit()` takes the last steps of a fit by itself and
records that it did. *(proposed, #301)* `newton_steps = NULL`, the default, takes at most
5 Newton steps after the last pass of the last phase when the largest gradient, without the
parameters held at a bound (`opal_check()`), is above the limit of the check that applies to the
fit, and else none. The steps do not depend on `check`. A number is taken as it is, and 0
switches the steps off. None are taken when `nlminb()` stopped at its limit of iterations
or evaluations *(proposed, #301)*: that fit is not finished. After its other messages,
such as false convergence, they are. With random effects there are none (#314), nor on 0.2.0's engine. A step
that fails leaves the point before it. The record (`fit$diagnostics$optimisation$newton`) has
`automatic` (also `FALSE`, for steps that the user asked for), the number of steps, why they
stopped and the gradient before and after.
Profiles, grids, several starts and the refits of `opal_bias_adjust()` and
`opal_tune_sigma_r()` fit in the same way.

### 10.3 Projections

**R46.** A projection runs the walk on the events of the future steps,
starting from the `terminal` record of each draw, fished and unfished (#310).
The scope is 0.2.0's: future catch by fleet and season, recruitment deviations
and selectivity given by the user or by `project_rec_devs()` and
`project_selectivity()`. *(proposed, #310)* b = 1 for future deviations drawn
with SD `sigma_r`, and 0 for a future deviation given as a fixed value, which
comes with no b of its own (R35). 0.2.0 uses 1 for all; the legacy preset
keeps that. *(proposed, #310)* `project_rec_devs()` fits its time series to
the deviations by row of the `recruitment_deviation` parameter (one per step,
or per model year under `"per_year"`), fixed ones at their value, from the
first to the last deviation estimated on its own; one fixed between them keeps
its place and value. Deviations at either end that are fixed, or tied by a
`share` label (#362), are left out, because a run of equal values lowers the
variance and raises the autocorrelation. Under `"per_year"` the series is
annual, and a simulated value applies to every step of its year. The simulated
series starts after the last deviation used: it has the left-out years at the
end plus the projected ones, and the left-out ones are then dropped. The
legacy preset uses the series that 0.2.0 uses. The step function takes a state
and returns a state, so that a closed-loop simulation can call it one step at
a time.

*(proposed, #310)* `n_proj` counts steps, as 0.2.0 counts its model years, and
future catch keeps the shape `[n_proj, n_season, n_fishery]`, with the pulses
of a step in the second place. `opal_project()` stores the records and numbers
of each draw, from the `terminal` record on, in a form that `get_*()` and
`plot_projections()` read.

`project_dynamics()` with uncertainty from the fit, and `get_cor_pairs()`, need
a valid inverse Hessian (2026-12-24, #397). When a parameter is held at a bound
or the Hessian is not positive definite they stop with a classed error, as #388
does for standard errors. The message says to fix the parameter there and refit,
or to use MCMC. Nothing is held fixed silently.

**R47.** Functions downstream of a fit (projections, MSY, residuals,
sensitivity, validation, comparison, plots) read the engine inputs, the
stored configuration or the `get_*()` tables. No 0.2.0-shaped data list or
report is built for them (#312).

*`opal_msy()`* (#312; decided by the project lead on 2027-01-01: a period that the
user gives, by default the last model year, for the mix of fleets, selectivity and
biology, with a period of its own for the biology if wanted; two sexes and seasons
from the start). The equilibrium (`R/engine-equilibrium.R`) repeats one model year:
the events of the walk in their order, with a harvest rate for each season, time in
it and fleet, and recruitment from the curve without deviations. Each season is
averaged over its own steps in the period: harvest rates at age, and so a changing
selectivity with the harvest rates as weights; biology (the mean rate of natural
mortality, growth, weight and spawning output) as the plain mean, the same for all
fleets. A yield curve can have several tops and can end close to 0: every top of a
grid of harvest rates is refined, up to the rate at which the stock no longer
maintains itself. Recruitment that maintains itself is the largest
solution, in closed form for one settlement a year and by Newton's method from
above for several. The survivorship function of R24 is for one step; the equilibrium
of a year with several is found by following a cohort through it, and equals R24's
where the year has one step (test). The check of the whole is a long run of the walk
at the same rates. *(proposed)* A fleet without catch in the period has no part;
weights by hand are shares of a year's harvest rate, taken in the seasons as in
the period.

## 11. Removal of the 0.2.0 engine and contract v7

**R48.** The call form `opal_obj(data, parameters, map)` goes through
`opal_from_legacy()` and the new engine, with a message. A saved v6 fit is
detected on reading, rebuilt the same way from its stored inputs, evaluated at
its stored estimates, and its differences reported *(proposed, #309)*. The
contract says which record an object has, never the class or shape of a field:
a v6 object may carry `configuration$setup$sel_versions` (#337; one version
name per fleet), which `opal_from_legacy()` uses for the names only: fleets
with one name keep a version each, joined by `share`, because their prior was
counted once per fleet; a v7 object stores its configuration tables (R5) and
never that vector *(proposed, #309, #301)*. A v6 fit is never reinterpreted
silently (invariant 5). *(proposed, #309)* A model that `opal_from_legacy()`
cannot write (a prior type with no table form, a length grid that is not
uniform) keeps that error; `opal_read()` still returns the stored fit as data
and names the 0.2.x release that runs it. Users who need the 0.2.0 engine stay
on the 0.2.x releases. *(proposed, #309)* The check that a rebuilt fit gives
its stored objective to 1e-6 compares, for a v6 fit, after the changes below.
If only a constant changed, the new objective is stored and the fit stays
valid. If the gradient at the stored estimates is no longer within the
convergence limit of `opal_check()` (`gradient_tolerance`; another b, another
integer n, a cap that acts), the fit is kept for its estimates and marked as
not at the optimum of the new model: its `sdreport()` is dropped, and
functions that need the Hessian ask for a refit. Draws are kept and evaluated
with their own b; when the objective changed by more than a constant they are
marked as draws from the 0.2.x model.

*(proposed, #309)* What an old object lacks, and what changes in it:

* **Calendar.** `opal_obj(data, parameters, map)` and `opal_read()` get a
  `calendar` argument (**new**), passed to `opal_from_legacy()`. Without it
  the calendar comes from the object's record (`first_year`, `dt` and
  `year_start_month`, kept for objects made by `opal_setup()`), else it is
  `list(first_year = data$first_yr, dt = 1)`, with 1 when `first_yr` is absent
  or below 1. The last says that every step is labelled as a year, and how to
  give the calendar. The calendar sets labels and table units only; it does
  not change the objective.
* **Names and order.** `rdev_y` becomes `rdev_est` wherever the object names
  the element: parameters, map, random set, phases, active names, the
  optimisation record and the MCMC record. Without `cfg$legacy` the rebuilt
  parameters can have another order (`opal_baseline` and Opakapaka do: `par_sel`
  moves behind the deviations). So stored vectors and matrices (estimates,
  bounds, gradients, draws, covariances) are matched element by element through
  the source's parameter list and map, never by position; a name with its count
  is not enough when the levels of a map are not in increasing order.
* **Draws.** They were sampled with 0.2.0's b and keep it (R35).
* **Values only `cfg$legacy` held.** Selectivity sentinels such as -999 are
  clamped to the range of their natural unit. A prior centred on the sentinel
  gives the same term; one centred elsewhere (0.2.0's `normal(0, 2)`) changes by
  a constant that can be large (-63,500 for a slot at -999), and the message
  gives its size. The integer n of a Dirichlet-multinomial sample can rise by
  one where n is a half-integer: 15 of 1,114 length samples of `io_yft_data`
  have n = 4.5, which 0.2.0 rounded to 4 because of an error in the last digit
  and the recomputed value rounds to 5. The message counts them. A per-index
  parameter that 0.2.0 recycled from one value (`log_cpue_tau`, for example)
  becomes one shared row per index; its prior goes on the first row only, so
  that it still counts once.
* **Not converted.** Two index rows with the same index, step and month are an
  error (`data_duplicate`), handled like the models above.

*(proposed, #301)* **Objects of another version of the new engine.** The
configuration is the source of a v7 object, and its engine inputs follow from
it. Their form can change without a new contract, and so can their numbers when
the code that makes them is corrected. The signature therefore covers that code
as well as the code that reads them, with the tables of opal that both use. An
object whose signature differs from the installed one is checked before a tape
is built: the inputs (with parameters, map, random set and bounds, but not
phases) are made again from `config` and compared with the stored ones: no
number of a vector may differ by more than 1e-12 times its largest, which
counts as at least 0.01, so that a vector of rounding where 0 should be is not
a difference. A configuration whose tables are in a later format than the
installed opal reads stops with `setup_config_format`. When the inputs
are the same, the object is used, with the warning that the signature differs.
When they are not, or cannot be made, the error `engine_inputs_changed` says to
set the model up again from `x$config`. The same holds for a fitted object;
whether its fit can be kept with inputs made again is decided with `opal_fit()`
(#301, part B2). Reading without `rebuild = TRUE` always works. There is no
number for the layout of the inputs: it would be one more fact to maintain.

**R49. One contract change.** *(proposed, #296)* All numerical changes of the
stage land before #309, so stored fits are regenerated once, under v7, with
one NEWS section. Each follows the protocol of `.github/CONTRIBUTING.md`.

| Change | Default preset | Legacy preset | Issue |
|---|---|---|---|
| Deviation map | density on z *(proposed, #361)*; fixed deviations leave the penalty, tied ones count once | every step has its own column unless fixed or tied, and the density counts every step (R36): no change *(proposed, #361)* | #361 |
| Initial-age deviations | fixed ones leave the penalty, tied ones count once *(proposed, #361)* | all counted: no change *(proposed, #361)* | #361 |
| Bias adjustment by estimation mode | R35 | R35: **changes** fits with random effects and MCMC | #361 |
| `add_to_comp`, predictions | proportions | numbers: no change | #352 |
| `add_to_comp`, observations of the Dirichlet | added once (R54) | added twice: no change | #300 |
| `add_to_comp`, observations of the Dirichlet-multinomial | not added (R54) | added, then rounded: no change | #300 |
| Prior of a shared value | counted once (R57) | imported: once per element, no change; shared by a user's verb: once (R57) | #300 |
| `tails = "truncate"` with fish outside the size range (#380) | dropped in data and prediction; n is that of the fish inside | observed ones pooled, predicted ones dropped: no change, with a warning (`setup_truncate_tails`) | #298 (records), #300 |
| Creep of an imported index with rows out of time order | order of time | order of time: **changes**, with a message on import | #298 (records), #301 |
| Selectivity at length | keeps its curve within an age: lengths and weight of the catch, indices in weight (R58) | mean over the age: no change | #417 |
| Catchability | uncentred, from the change of the default engine on (9.1) | centred: no change | #302 |
| Length-grid tails (2026-12-30) | accumulated, from the change of the default engine on (9.1) | renormalised: no change | #304 |
| CV of length outside the reference ages (2026-12-31) | held at that of the nearest one (9.5) | on the straight line through both: no change, with a warning where the SD is not above 0 (`setup_growth_sd`) | #360 |
| Compositions in a step without catch | snapshot (R18) | uniform expectation: no change, with a warning (`composition_no_catch`) | #298 (records and accumulators), #300 (likelihood) |
| Simulated data and residuals | R7, R54, R56 | the same: **changes** simulated data and residuals, no fit | #312, #363 |
| Cap | R26 | R26: to rounding, changes only points where `hmax` exceeds about 0.96 (at `eps` = 0.001) | #351 |
| Infeasible-catch penalty | reads a bound on the largest rate at age that takes the whole catch, and the catch that finds no fish (R29) | reads `sum(u)`: no change | #351 |
| b of a future deviation given as a fixed value *(proposed, #310)* | 0 (R46) | 1: no change | #310 |

Penalised legacy fits below that `hmax` therefore reproduce 0.2.0 (invariant
4), apart from the recompute exceptions of CONFIG-SPEC section 8.5 and an
imported index with creep whose rows are out of time order (the row on creep
above). The joiners of the double normal stay as in 0.2.0; stage 5 looks at
them again.

By decision (2026-12-22) simulated data and residuals change from 0.2.x under
both presets, in this way. 0.2.x draws `as.integer(sum(counts))` fish, so a
sample of 34.99997 gets 34; draws from the prediction with the constant in it;
and rounds each multinomial cell on its own for residuals, or not at all in
fits with random effects, so that the total changes. Under the new rules a
simulated sample has n fish, rounded up or down at random (2026-12-24, R56),
and for residuals a sample has `floor(n + 0.5)` fish and its counts keep that
total. For residuals the number of fish changes, by 1, in 44 of 82 samples of
Opakapaka, 430 of 1,114 of `io_yft` and 120 of 568 length and 329 of 1,194
weight samples of `opal_baseline`. The counts used for residuals change in 48,
809, 191 and 518 of them.

## 12. Tests that define done

"Reference" is opal 0.2.1 in its own library (#307). The table is sorted by
issue number, with later issues at the end.

**Order of work** *(proposed, #296)*. Each line needs those above it:

1. #307, #297, #298 with #360.
2. #299 with the cap of #351. Its tests of the objective, the gradient and
   Laplace fits run with step 3.
3. #300 with #352 and #364.
4. #301, with the part of #312 that it needs: `opal_check()`,
   `opal_diagnose()` and `opal_profile()`.
5. #361 with #373 and #377, then #362 and #281; the MCMC test of #351.
6. #302, #304, #308; #303 and #311.
7. #310, then the rest of #312, and #363.
8. #309, last (R49). The reference fits on the 0.2.0 engine (#340) are made
   before it.

**R50.** *(proposed, #307)* Every equality test compares reported quantities
as well as the objective and gradient: spawning biomass, the unfished
trajectory, both depletions, recruitment, predicted catch and the ADREPORTed
values. It runs at the start values and at a perturbed vector. "Equal" means
identical where the operations are the same, and otherwise within a relative
tolerance that the pull request states (1e-10 unless it gives a reason), apart
from the exceptions of CONFIG-SPEC section 8.5.

| Issue | Done when |
|---|---|
| #297 form registry | No list of forms or slot counts outside it; a toy form and one whose slot count is set by option rows register with no other change |
| #298 engine inputs | Same numbers as the adapter's data list for every bundled model, with the exceptions of CONFIG-SPEC section 8.5; under the legacy preset also for other bins and size ranges, except that two samples whose bin edges are not the grid's and agree within the edge tolerance keep their own `rebin` (0.2.0 gives the second one the first one's, so that its result depends on the order of the samples; the difference is of the size of the tolerance, 1e-8 of a bin by default); the legacy event table of section 3.1; R14 with an October year; a vector at length on a grid with `n_age` bins; a model with everything at age and no grid, and the error when something at length has none; the swordfish B7 and albacore M3 configurations; default catch timing follows the method and edited rows stay (R12); no RTMB call; an event inside an owned interval, and a `fraction_end` on a pulse, are errors (R12); an annual row whose midpoint is on a July start of the model year goes to the year that starts there (R14); length and weight samples of one fleet and time share one accumulator (R17); a composition in a step without catch becomes a snapshot under the default preset, with a message when `"catch_weighted"` was asked (R18); `creep_step` does not depend on row order; `survival` rows cover every step from 0 to 1 (R11) |
| #299 engine core | Equal to the reference; a quarterly model with `dt = 1/4`; two seasons with pulses at 0 and 0.5; two identical partitions equal one; a test-only `"continuous"` removal that owns its interval, unfished numbers included; a Laplace value that does not depend on earlier evaluations (#232); tape and time no worse than 0.2.0 beyond the cap's allowance (R28); a model with no length grid (3.3) equal to the same model with one; the readability check (R51); `initial_f` gives the same initial numbers with one pulse and with two under the default preset (R23); the numeric pass gives the values on the tape (R25); the engine calls the function that a form's registry entry names and holds no list of forms, and new process functions (growth, stock-recruit, natural mortality) have one documented set of arguments per quantity (#384); a rule for the starting values of growth and catchability forms |
| #300 likelihoods | Golden Opakapaka test; the help warns against a large `add_to_comp` (R54); the Dirichlet-multinomial on unrounded data equals SS3's formula on the same inputs, and `RTMBdist::ddirmult()` on whole counts, with a gradient check; rounded against unrounded data repeated on a real model, with estimates and theta (R56); objective = sum of terms; each distribution alone; optimised forms equal to plain (R30); one function in its three branches (R7): simulation and residuals for each distribution, the Dirichlet included, and for a model with random effects (R52); timing on the bundled models against a separate density over all samples; several samples per fleet and step; samples of one component with different `distribution`, `n_cap`, `add_to_comp` and `tails`; an all-zero prediction gives a finite objective and gradient (R32); the prior of a shared value counts once under the default preset and once per element under the legacy preset (R57); `simulate()` works for a model with random recruitment and initial-age deviations (4.2); R options change neither the objective nor simulated data (R4); setup stops and names both rows when one label has two priors (R57); a Dirichlet-multinomial whose theta runs to its bound gives the message (R56); two samples in one step import (section 1); compositions simulated with 5, 15 and 30% of the fish outside the range recover B0 and selectivity at 50% under both `tails` settings, within the error of the study in #380, and with none outside `"truncate"` is unchanged; the prior of a value that a user's verb shares counts once under the legacy preset too (R57); residuals by the exact range of every count of small samples, without `method = "cdf"`; weights of 0, 0.25 and 4 in simulated data and residuals (section 6); a sample or fleet that is left out does not move the simulated data of the others (#403); the converter notes on `add_to_comp` (R54) |
| #301 object workflow | the contract is `opal_model_contract_v7` (R2); `opal_estimates()` and `opal_data_weights()` need no `cfg` (R5); R6; `RTMB::TapeConfig()` is the same after a compressed build, also one that fails (R8); fits, phases, MCMC, profiles, save and read equal the 0.2.0 object's; no configuration reaches the adapter; `opal_read(rebuild = TRUE)` names the real cause when the inner optimisation failed; `setup$names` and the active selectivity versions come from the new tables, so models with no length grid keep their labels; the warning `setup_truncate_tails` is given for the legacy preset only; the message on import for creep out of time order; the engine stops on what it does not run (R59); `opal_setup()` calls `.opal_engine_spawning_message()`, whose message and error would be wrong while its models run on 0.2.0's engine (R23); fits name their forms (#384) |
| #302 catchability | R37-R41; the same objective before and after migration; the same one at the start before and after a change of unit of values that are not default starts, and the same fit with the prior on q removed; default starts within a factor of 3 of the fitted q on the bundled models; the prior with SD 5 on real models with several indices: B0 with and without it (R38) |
| #303 outputs | Default `sdreport()` as 0.2.0; every accepted row kind; a row added after a fit; `recruitment` with ages or a `target`, and `vulnerable_biomass` of a fleet, are rejected (R45) |
| #304 tails | Legacy unchanged; `"accumulate"` equals SS3's printed matrix in its 6 digits, with ADMB's approximation of the normal curve (error up to 7.5e-8) by a second calculation, and to 1e-6 as it is |
| #307 reference harness | Reproduces 0.2.1 bit for bit against the current engine before it is removed; covers R50 |
| #308 seasonal import | Two-season Opakapaka and a model with `sel_fa_external` equal the reference; setup says that biology is that of the start of the year (R42); five seasons import |
| #309 removal | Every bundled v6 fit reads and rebuilds; a v6 fit with `rdev_y` draws, one with no calendar, one with a -999 slot, one with a recycled `log_cpue_tau` and one with map levels out of order do too, estimates and draws giving the stored objective or the difference that R48 states; a model that cannot be converted is returned as data, with the 0.2.x release named (R48); the harness's own test of a changed model no longer edits `do_dynamics()`; no reference to `opal_model()` or the adapter; residuals and simulated data of every bundled model (R52) are equal to 0.2.1's except for the changes stated under R49; a v6 fit with random effects and a ramp is marked, has no `sdreport()`, and a function that needs the Hessian asks for a refit; its draws are marked (R48); the version of stored checks rises whenever a check changes, and `opal_grid(resume = TRUE)` runs older checks again; the check of invalid catch stops on an array that does not have the expected dimensions |
| #310 projections | Equal to the reference, for the fit and for draws, apart from b and the end window of `project_rec_devs()` under the default preset (R46); `get_*(source = )` and `plot_projections()` read a stored projection; `n_proj` counts steps, and the pulses of a step are the second dimension of the catch array (R46); with uncertainty from the fit, `project_dynamics()` and `get_cor_pairs()` stop with a classed error on a fit with a parameter held at a bound and on one whose Hessian is not positive definite (R46, #397) |
| #311 `get_*()` | Equal the 0.2.0 report after the stated aggregation; annual summaries of a quarterly model; every plot except `plot_projections()` runs; `get_f()` with two fleets, two pulses in a quarterly step and a cap that acts, against a hand calculation (R44); plots of fitted models have panels or colours by partition; `plot_cpue()` shows each index on its own scale, by default or by an argument |
| #312 downstream | Each function equals its 0.2.1 result except for the changes stated under R49; `opal_osa()` uses every cell, and whole counts except for the Dirichlet (R7, R56); one survivorship function; after `opal_osa()` on fractional data the fit's objective is unchanged (R7, builds keyed by data); `opal_data_weights()` accepts fits with random effects; `opal_compare()` and `opal_multistart()` show the gradient that decides, as `opal_check()` does, and say when a fit converged at bounds |
| #417 length within an age (R58) | Hand-worked values, from the rule alone; equal to the mean when all fish of an age are in one bin and for a flat curve; the legacy preset unchanged; at Stock Synthesis's estimates, the last year's spawning output of South Atlantic albacore and Atlantic bigeye within 0.1% of its own |
| #351 cap | No change while `hmax` is below 0.96; factor 1 on NPO blue shark O2 (`sum(u)` about 1 with small rates at age) and for two fleets that share no ages at 55% each, with a penalty of 0 to rounding in both under the default preset; R53; the penalty on catch that finds no fish (decided 2026-12-24): exactly 0 at a `V` of 1 or more, and its gradient pushes a selectivity of 1e-9 and of 1e-20 back; finite and positive when the catch cannot be taken, also at an `hmax` of 1e13 and 1e200 and at sharpness 20; at sharpness 1000 the factor is exactly 1 at an `hmax` of 0 and 1e-13; tape as in R28; the MCMC test for the penalty and the sharpness |
| #352 `add_to_comp` | Both sides (R32, R54), predictions only for the Dirichlet-multinomial under the default preset: default preset independent of `count_units`; legacy unchanged; p sums to 1 |
| #361 deviation map | Identity changes nothing; `"per_year"` equals a hand-built M; b = 0 for a deviation fixed at 0, a deviation fixed at its own estimate gives the same recruitment and keeps its b, as does a profile over it (R35); tied deviations share an estimate; for penalised fits with recruitment deviations shared by steps, and initial ones shared by ages, b from the derivation is checked by simulation (mean recruitment is unbiased) and `opal_bias_adjust()` no longer refuses them (R35); fixed initial-age deviations add nothing to the penalty; a deviation held in a phase keeps its column; after `opal_mcmc()` on a penalised fit with a ramp, the posterior quantities equal a direct evaluation with b = 1; with #373, fixing a deviation after `init_from()` of a Laplace fit leaves its recruitment unchanged in both modes, and a profile over a deviation gives a difference of 0 at the estimate (R35); `simulate()` leaves fixed deviations at their value and tied ones equal, under both presets, and the legacy penalty equals 0.2.0's (R36); under the legacy preset a deviation shared by m steps has b = 1/m when integrated or sampled, simulated draws of it have SD `sigma_r / sqrt(m)`, and mean recruitment is unbiased (R35, R36); `index` and `years` under `"per_year"`, and `step_in_year` an error (R34); the messages when a ramp is set aside and when the b of fit and draws differ (R35); a legacy Laplace fit gets b = 1 for its unshared deviations (R36) |
| #377 `sigma_r` between refits | On a subset of the study's data sets both methods reproduce its results or better ones; the term of Stock Synthesis' weighting equals SS3's formula on a small example, and opal's own penalty with b = 1 everywhere; a `sigma_r` that collapses, reaches a limit or does not settle gives no estimate, and the function says why; both methods return a fit with `sigma_r` fixed; a penalised fit that estimates `sigma_r` directly gives a message; fits that do not call the function are unchanged |
| #281 phased random effects | With a penalised first phase and a Laplace last phase, the first uses the `recruitment_bias_adjustment` rows and the last b = 1, starting from the first's deviations (R35). Elements that a phase holds keep the constants of the fit, so under `prior_mapped_only` the prior of one that is not free yet counts too (R9; *corrected, #301*) |
| #362 window | `"fix"` and `"tie"` equal the direct edits |
| #363 `opal_simulate()` | *(proposed)* `opal_simulate(fit, n = 1, seed = NULL, what = c("observations", "process"))` returns a list of n `opal_data` objects with the keys of the fit's data; put in its configuration as `cfg$data` they are refitted with nothing else derived again. `opal_simulate()` equals `simulate()` on the fitted object by record, for the same seed (R7); an object fitted to fractional Dirichlet-multinomial data simulates whole fish, with n rounded at random (R56); data simulated and refitted recover the parameters, for the multinomial with a large constant too and for the Dirichlet-multinomial at the default one (R54); a model with random deviations simulates and refits; for the Dirichlet, theta is recovered with pooled tails and with a = 1e-3, where n x theta x p is 0.01 or more in every bin, and the message comes when it is not (R54); a prior on random deviations is refused by setup, or stops the simulation of a legacy model, with a message that says why (section 6); weights other than 1 follow the rule of section 6, tested by the SD of the refitted estimates; samples are written with `n_cap` NA and `var_adjust` 1, those of 0 fish with counts of 0 |
| #305 splines *(after stage 1b)* | a form names the options it requires, and setup stops without them (a spline with no knots); default priors for a form with a variable number of values |
| #306 validation | a random-effect fit on a small model is in the timing and memory cases |
| #316 unused data | the parameters that belong to a data component are one list, read by setup's rule |
| #360 `min_age` | 0, and `dt` with every age shifted by hand, give identical inputs; default unchanged |
| #364 zero cells | Same objective, gradient, residuals and simulated data with and without; simulation and residuals use every cell |

## 13. Decisions and open questions

### 13.1 Decided and proposed

Decided, with the row of DESIGN.md section 9 or the invariant (section 6):

| Date | Decision | Rules |
|---|---|---|
| 2026-12-14 (#297) | One form registry; no form limited to six parameters | 3.3 |
| 2026-12-15 (#293) | The new engine replaces `opal_model()`; contract v7; v6 fits and the 0.2.0 call form go through `opal_from_legacy()` | R1, R2, R48 |
| 2026-12-15 (#294) | `catchability_unit`: centred for legacy, uncentred by default | R37 |
| 2026-12-15 (#295) | Downstream functions are ported; no 0.2.0 view | R47 |
| 2026-12-17 | Engine readability | R4, R51 |
| 2026-12-17 (#303) | Quantities can be reported after a fit | R45 |
| 2026-12-18 | Simulation and residuals for every model (invariant 13) | R52 |
| 2026-12-18 (#352) | The constant `add_to_comp` in proportion units | R32 |
| 2026-12-18, 2026-12-20 (#351) | A cap in stage 1b, at about 5% of the tape at most; penalty scale by MCMC test | R28, R29 |
| 2026-12-20 (#361) | Recruitment deviations are set by a map; b = 1 for random-effect and MCMC fits, with v7; deviations indexed by spawning step | R33-R35 |
| 2026-12-20 (#308) | Seasons import as `dt = 1` with pulses | R42 |
| 2026-12-20 | The walk allows selectivity by step, keeps the unfished trajectory and serves continuous F as well as pulses | R12, R15, R21 |
| 2026-12-20 | Spline selectivity (#305) and MCMC without bounds (#365) are after stage 1b | |
| 2026-12-22 (#351) | The cap limits the largest harvest rate at age, summed over fleets, under both presets, with one factor per removal event; the 5% limit is waived on Opakapaka; catch not taken is reported; the MCMC test varies the cap's sharpness as well | R26-R29, R53 |
| 2026-12-22 (#296) | Compositions in a step without catch are snapshots under the default preset; legacy keeps the uniform expectation; 0.2.4 warns | R18 |
| 2026-12-22 | Statistical correctness overrides computational gains unless explicitly overruled | R55 |
| 2026-12-22 (#296, #352) | `add_to_comp` stays on both sides, in the same form, `(p + a) / (1 + n_bin * a)`, for the multinomial and the Dirichlet | R32, R54 |
| 2026-12-22 (#300) | Dirichlet-multinomial, default preset: `add_to_comp` on the predictions only, a documented difference from SS3; the help and the converters advise the small default | R31, R54 |
| 2026-12-22 (#300) | The default preset fits the Dirichlet-multinomial to unrounded data, as SS3; the legacy preset keeps the rounding | R31, R56 |
| 2026-12-22 (#296) | One function per likelihood for fitting, simulation and residuals. In a synthetic test (600 samples, 60 bins, 74% empty) it was as fast as a separate density over all samples; #300 repeats the timing on the bundled models | R7, R30, R52 |
| 2026-12-22 (#296, #309, #312) | Simulated data and residuals follow the new rules under both presets: `floor(n + 0.5)` fish (replaced for simulation on 2026-12-24), counts by largest remainders so that each sample keeps its total, the same function for every use; no fit changes | R7, R49, R56 |
| 2026-12-22 (#296) | `share` stays valid across selectivity versions | R16 |
| 2026-12-22 (#296, #361) | Default preset: a fixed deviation leaves the penalty, tied ones count once | R33 |
| 2026-12-22 (#359, #361) | A recruitment deviation fixed at 0 has b = 0; one fixed at another value keeps the b it came with; a profile does not change b | R35 |
| 2026-12-22 (#359, #361) | `opal_bias_adjust()` refuses shared deviations in 0.2.4; #361 derives and tests their b, with the density counting each once, and lifts the refusal | R33, R35 |
| 2026-12-22 (#300) | Default preset: the prior of a value shared by several elements counts once; the legacy preset keeps one term per element | R57 |
| 2026-12-22 (#351) | Default preset: the infeasible-catch penalty reads the largest harvest rate at age, summed over fleets, as the cap does; the legacy preset keeps `sum(u)` | R29 |
| 2026-12-22 (#302) | Default preset: the default prior on the uncentred q is lognormal with SD 5, not 1.5; #302 tests it on real models before it is final; the legacy preset is unchanged | R38 |
| 2026-12-22 (#296, #311) | `get_f()` gives the harvest rate per removal and annual F, the sum of `-log(1 - H)` | R44 |
| 2026-12-22 (#296) | The joiners of the double normal stay as they are until stage 5 | R49 |
| 2026-12-23 (#380) | Both `tails` settings stay and `"accumulate"` is the default; `"truncate"` drops fish outside the size range in data and prediction, with n of the fish inside; 0.2.0's rule only under the legacy preset, with a warning | 11, 12 (#300) |
| 2026-12-23 (#377) | The objective does not weight `log(sigma_r)`. One optional function beside `opal_bias_adjust()` offers two methods: `sigma_r` updated between refits (default; `sqrt(var(dev) + mean(SE^2))`), and Stock Synthesis' weighting by the sum of b; both return a fit with `sigma_r` fixed | 12 (order of work: with #361) |
| 2026-12-23 (#300) | A value shared by a user's own verb has one prior term under both presets; an imported model keeps 0.2.0's count | R57 |
| 2026-12-23 (#301) | Effort creep follows time for imported indices too, with a message on import | 3.4 |
| 2026-12-23 (#384) | A form can be registered from a user's own script, without editing or rebuilding opal, and can then be contributed to opal (`opal_register_form()` is a working name): selectivity with #305, growth and natural mortality with stage 8. Design that follows from it, not itself decided by the user: the engine calls the function that a registry entry names; process functions have a fixed, documented set of arguments; stored fits name their forms | 12 (#299, #301) |
| 2026-12-24 (#397, #310) | `project_dynamics()` with uncertainty from the fit, and `get_cor_pairs()`, stop with a classed error when a parameter is held at a bound or the Hessian is not positive definite; nothing is held fixed silently | R46 |
| 2026-12-24 (#351) | Default preset: the infeasible-catch penalty also covers catch that is lost because a fleet's selectivity finds almost no fish, and it is reported; the legacy preset is unchanged | R29, R53 |
| 2026-12-24 (#299) | Default preset: age class 1 does not count in spawning output, neither in B0 nor in the walk, so an unfished stock stays at B0; the legacy preset keeps 0.2.0's rule | R23 |
| 2026-12-24 (#300) | Simulation rounds every sample size that is not whole up or down at random, with its fraction as the probability; residuals keep `floor(n + 0.5)` | R7, R56 |
| 2026-12-24 (#300) | A multinomial or Dirichlet-multinomial sample with n below 1 has no residual, and the user is told; from 1 up it has the nearest whole number of fish. Residuals are tested by the ends of the range of each count | R56 |
| 2026-12-24 (#300) | Fits with random effects: all residuals are calculated by default, exactly (up to the Laplace approximation), with the expected time and progress shown; a choice of fleets or years gives the same numbers for those calculated. No fast approximation. The sums are RTMB's; opal has none of its own. They are asked for as in R7, with a check of what TMB prints: a failed evaluation is a blank, never a number | R7 |
| 2026-12-24 (#300) | Dirichlet samples with empty bins: likelihood and constant unchanged; a setup message names the fleets and gives both ways out (pooled tails or wider bins, or a constant chosen knowingly). Residuals of bins with a concentration below 1e-4 are left out | R54, R56 |
| 2026-12-25 (#300) | An empty Dirichlet bin with a constant of 0 and a weight other than 0 is an error at setup, under both presets: the objective is not finite in either engine. With `engine = "0.2.0"` it is held back for a model that this engine runs without an empty bin (2026-12-27) | R54, R57 |
| 2026-12-25 (#300) | The error for different priors on one label (R57) is held back in `opal_setup()` with `engine = "0.2.0"`, because the 0.2.0 engine counts each of them | R57 |
| 2026-12-24 (#300, #363) | Simulated data and residuals follow the weights (lambda) for normal terms and the multinomial; the Dirichlet, the Dirichlet-multinomial and a weight of 0 do not, with a warning | section 6 |
| 2026-12-26 (#417) | Default preset: selectivity at length keeps its curve within an age, for the lengths and the weight of the catch and for indices in weight; built in stage 1b as a pull request of its own after #300; the legacy preset keeps the mean over the age | R58 |
| 2026-12-28 (#301) | Every curve is kept by partition from stage 1b on; a fleet fishes in one area; one curve at length per fleet for all partitions in its area by default, different ones for any grouping on request, with a message (stage 11a); selectivity at age may differ between partitions, by fleet. The samples of a sex cover its partitions, and weight samples use the length-weight relationship of each partition | R59, R60, section 6 |
| 2026-12-29 (#377) | When the b of a deviation goes to and fro between refits, `opal_tune_sigma_r()` goes half of the way to the b asked for; `opal_bias_adjust()` stays without such a step, because the effect is small | R35 |
| 2026-12-30 (#377) | `opal_tune_sigma_r()`: no reliable value is an error, also when the approximate standard error of `log(sigma_r)` is above 0.5; `"ss3"` returns its value also where Stock Synthesis, which keeps b during a run, would have no estimate, without a warning; it counts deviations fixed at a value other than 0; the search covers 0.05 to 3 and starts at the value of the fit, or at 0.6; a message gives the answer with its interval, and `opal_fit()` says when `sigma_r` is estimated with penalised deviations | R35 |
| 2026-12-30 (#304) | The default preset accumulates the tails of length at age (`length_grid_tails`), from the change of the default engine on; the legacy preset renormalises | 9.1, R49 |
| 2026-12-31 (#361) | The bias adjustment follows a weight (lambda) on the recruitment and initial-age deviations, without an extra option; values given in the configuration are used as they are in penalised fits; lambda 0 is refused for random and sampled deviations; the legacy preset stays as it is | R35 |
| 2026-12-31 (#360) | Default preset: the CV of length outside the reference ages is that of the nearest one, as in Stock Synthesis; the legacy preset keeps the straight line, with a warning where the SD is not above 0 | 9.5 |
| 2026-12-31 (#302) | Under `"uncentred"` hyperstability is relative to the unfished stock, on the condition that the estimated results do not change | section 8 |
| 2026-12-31 (#302, done in #444) | With random effects an uncentred q is integrated by default, with a setting to switch it off; centred and uncentred both stay options | R38a |
| 2026-12-31 (#302) | The SD of 5 of the default prior on the uncentred q is final, after the trial on real models | section 8 |
| 2027-01-01 (#301) | `opal_fit()` takes the last Newton steps automatically on the new engine when the gradient is above the limit of the check, and records that it took them | R63 |

Earlier rows of section 9 (D1 to D3, #239) cover R10, R14, R18 and R20;
invariants cover R24 (11) and part of R3, R48 and R50; CONFIG-SPEC covers R19.
R23 keeps 0.2.0's initial state, but for the row of 2026-12-24 (invariant 4), and R46 has 0.2.0's scope of
projections (DESIGN.md section 8.1, stage 1b).

Proposed, by the issue that settles each:

| Issue | Rules, in whole or in part |
|---|---|
| #281 | the start of the last phase (after R9) |
| #296 | R2-R4, R7 (flat observation vectors, internal builder), R8, R9, R11-R13, R17, R18, R22, R23, R25, R30, R49, the order of work (12) |
| #300 | section 1: several samples per step on import, one value per component; R56 (own density, message on theta) |
| #301 | R5, R6, R48 (v7 stores the tables); the details of R63; R59 (the tables, `not_run`), R60, weight samples by partition (6), partition columns of public tables (R61) |
| #298 | default catch timing (R12); models without a length grid (3.3); where a sample bin lies partly inside the size range it is kept whole (CONFIG-SPEC section 5.2) |
| #302 | R38-R41 |
| #303 | R5, R6, R25, R45 (rows by partition, `vulnerable_biomass` of a fleet, ages of `numbers` and `recruitment`), R62 |
| #304 | the details of `length_grid_tails` (9.1) |
| #307 | R50 |
| #308 to #311 | details of R42, R48, R46, and R44 |
| #351 | the threshold of R53; the place and the interface of the penalty of R29 |
| #360 | R43 |
| #361 | R33 (the linear form, the density on z, phases), the initial-age deviations of section 7, R34 (`index` and `years`), R35 (the items marked so, the b of draws), R36 |
| #363 | R54 (simulation and the constant), `opal_simulate()` (12) |
| #364 | R31 |
| #373 | `init_from()` and the b of the fit, profiles (R35) |

### 13.2 Open questions

| Question | Where it is settled |
|---|---|
| Scale of the infeasible-catch penalty, and the sharpness of the cap (R29). #299 and #300 are done with `eps` = 0.001, which may change until then, so stored reference values of the cap are not final | #351 (section 11) |
| Which b goes with deviations from `project_rec_devs()`, whose SD is that of the estimates and not `sigma_r` (R46)? | #310 |
| `survival_deviation` rows have one `index` per step, but DESIGN.md section 5.6 has process error on numbers at age, one value per age and step. Proposed: `index` stays the step and a new key column holds the age, with a `config_format` step (CONFIG-SPEC section 5.2). Stage 1b does not run them (R22) | the stage that adds process error |
| CONFIG-SPEC has no value of `biology_timing` that says "start of step". A seasonal model saved in 1b would change when `"auto"` means biology at the event | before #308; a new value, or a rule for old configurations |
| With a settlement delay d, what do the first d settlements read? Their spawning events lie before the first step, and `recruitment_deviation` has no row for them. Proposed: the spawning output of the initial state, deviation 0 and b = 0. Deviations whose recruits settle after the last step have no data and are fixed at 0. In stage 1b the delay is 0 | stage 7 |
| Deviations by pool or settlement group need several blocks of z, each with its density; `deviation_map` has no column for one | stage 7 |
| The builder does not read the `group` of `likelihood` rows or of any row of `parameters`: it would take the first row of a target, version or index. Setup refuses such models until then, and the engine stops on a group without every partition, and on two rows that differ in the group only (R59) | stage 11a |
| The maps of weight samples, and so the schemes, are made with the length-weight relationship of each partition at step 1 (section 6). One that changes over the steps needs a map for each version. Setup refuses such models until then, and the engine stops (R59) | stage 8 |
| The cap has one factor per removal event. With several areas, a catch that cannot be taken in one area would then cut the catch of every area. Since a fleet fishes in one area (decided 2026-12-28), fleets of different areas share no fish. Proposed: one removal event per area, at the same fraction, so that the cap, its penalty and the missing parts of the rate (R29) stay as they are for each event *(proposed, #301)* | stage 11b |
| The deviations of the initial numbers at age (`init_rdev_a`) are one per age class for all partitions, so every area starts with the same relative year classes. One per area, or per settlement group, instead? *(proposed, #301)* | stage 11b |
| `biology$fraction` is 0 in every row and no curve reads it. When biology at the time of an event fills it, the keys under which `R/engine-curves.R` keeps its curves (growth, selected weight, means at age) have to take the fraction, or two times would share a curve *(proposed, #301)* | stage 5 |
| A record has one `partition_set`. A joint sample of females and males, with proportions that sum to 1 over both, needs several sets for one record *(proposed, #301)* | stage 11a |
| Are a female and a male sample of different months, which the engine compares with the same numbers (one snapshot, or the catch of one step), one joint sample or two? Until then the engine stops (R60) *(proposed, #301)* | stage 11a |
| A catch on the tape has to be above 0: the lost-catch term of R29 tests for 0 only outside it. An estimated initial catch, or a catch with observation error, needs a lower bound above 0 or a term that is 0 there | stage 9 |
| `.opal_form_entry()` has a `transform` but no `scale`, so a rate or an age that only a user's form has is not converted by `dt`: a form with its own yearly rate gives the same curve per step at `dt = 1/4` as at 1. A field `scale` (rate, age), or a conversion by the form's function? Until then the function has to know the step | #305, with #384 |
| A form of natural mortality that reads mean length at age (`options$length`) fails in a model without length bins, although the model has growth rows: growth is calculated only with length bins, and `par$m_ref / options$length` then has length 0. A field of the form that says it needs growth, or mean length wherever the model has growth? | #384, with #305 |
| Selectivity functions get a vector by slot, those of every other quantity a named list and `options` (R15). One signature for all? To decide before users write forms | #305, with #384 |
| The initial state and the walk have one stock-recruit curve; `settlement$pool` is there and unused. Several spawning pools need a curve per pool | stage 7 |
| Splitting an owned interval at events inside it; the order of a pulse and an owning removal at the same fraction | stage 10 |
| Is the deviation z sampled as it is, or scaled by `sigma_r`, under MCMC? | #351 with #361 |
| Default treatment of deviations at the ends of the series | #362 (section 11) |
| With spawning within the step (stage 7), does a class count that recruited earlier in the same step? The project lead finds that odd too, so the default is to leave it out, as in R23; to be confirmed then | stage 7 |
| Default spawning fraction (stage 7); estimated selectivity by step (5); split catch parts at their own fractions (6); analytic q (8) | the stages named |
| Does continuous F stay the planned default, and how many Newton steps does it need? | stage 10 (section 11) |
| Should the cap also read the largest share taken of one length (R58)? It can exceed the largest rate at age: 0.92 against 0.69 for South Atlantic albacore. But it can lie at lengths with almost no fish (0.2% of the stock there, 0.004% for Opakapaka), and would then cut catch that can be taken, as `sum(u)` does (R27) | #351 |

## 14. Sources

Equations, methods and design ideas taken from elsewhere, with the original
source and where opal has it from. The pull request that implements one cites
it in the code (`.github/CONTRIBUTING.md`).

| Used in | What | Original source | Taken from |
|---|---|---|---|
| 4.2, 4.3, 5, 6 (parts kept from 0.2.0) | Population walk, initial state, harvest rate from known catch, index likelihood | | opal 0.2.0, which builds on the `sbt` package of Quantifish for the CCSBT |
| 3.3, 4.2 | Growth: Schnute form of the von Bertalanffy curve; Richards curve; growth cessation | Schnute (1981); Richards (1959); Maunder et al. (2018) | opal 0.2.0; the Richards curve as in Stock Synthesis |
| 3.3, 4.2 | Normal distribution of length at age in the age-length key; SD at age by `CV_Growth_Pattern` | | Stock Synthesis (`SS_ALK.tpl`), MULTIFAN-CL (Fournier, Hampton and Sibert 1998), opal 0.2.0 |
| 3.3, 4.2 | Double Richards selectivity | Maunder (2025) | opal 0.2.0 |
| 4.2, 4.3 | Stock-recruit curve, with steepness | Beverton and Holt (1957); steepness: Mace and Doonan (1988) | opal 0.2.0 |
| R26, R29 | `posfun()`: penalty and smooth lower limit | AD Model Builder's `posfun` | opal 0.2.0; smooth form from the TMB discussion kaskr/adcomp#7 |
| R29 | Smooth hinge on the harvest rate, the sharpness of 50, and the MCMC checks of #351 | Kim (2026) | the paper. The cap itself, one factor on the largest harvest rate at age, is opal's own |
| 6, R56 | Dirichlet-multinomial composition likelihood | Thorson et al. (2017), who describe a linear and a saturating form; the saturating form goes back to Candy (2008), as cited by later papers (not read) | the saturating form, on unrounded data, as in Stock Synthesis (Methot and Wetzel 2013), `CompError` 2: `Comp_logL_Dirichlet` in `SS_miscfxn.tpl`, nmfs-ost/ss3-source-code at b2b0b03 |
| R32, R54 | A constant added to observed and predicted proportions, `(p + a) / (1 + n_bin * a)` | | Stock Synthesis (`addtocomp`); the Dirichlet-multinomial differs (R54) |
| R35 | Bias adjustment of recruitment, and its ramp | Methot and Taylor (2011) | Stock Synthesis |
| R35 (`opal_tune_sigma_r()`) | `sigma_r` updated between refits, `sqrt(var(dev) + mean(SE^2))`; `log(sigma_r)` weighted by the sum of b | the relation: Methot and Taylor (2011); the weight: Stock Synthesis (Methot and Wetzel 2013) | r4ss reports the same quantity as the update; `SS_popdyn.tpl` line 62 and `SS_objfunc.tpl` line 759, nmfs-ost/ss3-source-code at b2b0b03. The search between refits is opal's own |
| R7, R52 | One-step-ahead residuals | Thygesen et al. (2017); for compositions, Trijoulet et al. (2023); a random point in the range of a count: Dunn and Smyth (1996) | RTMB's `oneStepPredict()` and `OBS()`; TMB's `tmbprofile()` (Kristensen et al. 2016) |
| R7 (`simulate()`) | A gamma of shape a below 1 as one of shape a + 1 times U^(1 / a), on the log scale | Marsaglia and Tsang (2000) | |
| 9.1 | Fish beyond the length grid put in the end bins | | Stock Synthesis |
| R64 | Trend of the recruitment deviations as a diagnostic, its t-test and the limit of 0.1 | Merino et al. (2022) | the paper; which deviations count, and the lower panel, are opal's own |
| R63 | Observed against expected mean size of a sample, with the variance of size over the sample size | Francis (2011), method TA1.8 | the paper; the factor for the two Dirichlet likelihoods follows from their variances |
| R34 | Deviations indexed by spawning step | | Stock Synthesis, MULTIFAN-CL (Fournier, Hampton and Sibert 1998) and opal 0.2.0 |
| 5, R12 (stage 10) | Catch equation of continuous F | Baranov (1918) | Stock Synthesis's hybrid method |

* Baranov, F.I. (1918). On the question of the biological basis of fisheries.
* Beverton, R.J.H. and Holt, S.J. (1957). On the dynamics of exploited fish
  populations.
* Candy, S.G. (2008). Estimation of effective sample size for catch-at-age and
  catch-at-length data using simulated data from the Dirichlet-multinomial
  distribution. CCAMLR Science 15, 115-138.
* Dunn, P.K. and Smyth, G.K. (1996). Randomized quantile residuals. Journal of
  Computational and Graphical Statistics 5, 236-244.
* Fournier, D.A., Hampton, J. and Sibert, J.R. (1998). MULTIFAN-CL: a length-based,
  age-structured model for fisheries stock assessment, with application to South
  Pacific albacore, Thunnus alalunga. Canadian Journal of Fisheries and Aquatic
  Sciences 55, 2105-2116.
* Francis, R.I.C.C. (2011). Data weighting in statistical fisheries stock assessment
  models. Canadian Journal of Fisheries and Aquatic Sciences 68, 1124-1138.
* Kim, K. (2026). Parameterisation and feasibility treatment in a Bayesian stock
  assessment model fitted with Hamiltonian Monte Carlo. Fisheries Research 303,
  107890. doi:10.1016/j.fishres.2026.107890.
* Kristensen, K., Nielsen, A., Berg, C.W., Skaug, H. and Bell, B.M. (2016). TMB:
  automatic differentiation and Laplace approximation. Journal of Statistical
  Software 70(5), 1-21. doi:10.18637/jss.v070.i05.
* Mace, P.M. and Doonan, I.J. (1988). A generalised bioeconomic simulation
  model for fish population dynamics.
* Marsaglia, G. and Tsang, W.W. (2000). A simple method for generating gamma
  variables. ACM Transactions on Mathematical Software 26, 363-372.
* Maunder, M. (2025). Double Richards selectivity. Unpublished technical note,
  19 November 2025.
* Maunder, M.N., Deriso, R.B., Schaefer, K.M., Fuller, D.W., Aires-da-Silva,
  A.M., Minte-Vera, C.V. and Campana, S.E. (2018). The growth cessation model:
  a growth model for species showing a near cessation in growth with
  application to bigeye tuna (Thunnus obesus). Marine Biology 165, 76.
* Merino, G. et al. (2022). Investigating trends in process error as a diagnostic for
  integrated fisheries stock assessments. Fisheries Research 256, 106478.
* Methot, R.D. and Taylor, I.G. (2011). Adjusting for bias due to variability
  of estimated recruitments in fishery assessment models. Canadian Journal of
  Fisheries and Aquatic Sciences 68, 1744-1760.
* Methot, R.D. and Wetzel, C.R. (2013). Stock synthesis: a biological and
  statistical framework for fish stock assessment and fishery management.
  Fisheries Research 142, 86-99.
* Richards, F.J. (1959). A flexible growth function for empirical use. Journal
  of Experimental Botany 10, 290-301.
* Schnute, J. (1981). A versatile growth model with statistically stable
  parameters. Canadian Journal of Fisheries and Aquatic Sciences 38,
  1128-1140.
* Thorson, J.T., Johnson, K.F., Methot, R.D. and Taylor, I.G. (2017).
  Model-based estimates of effective sample size in stock assessment models
  using the Dirichlet-multinomial distribution. Fisheries Research 192, 84-93.
* Thygesen, U.H., Albertsen, C.M., Berg, C.W., Kristensen, K. and Nielsen, A.
  (2017). Validation of ecological state space models using the Laplace
  approximation. Environmental and Ecological Statistics 24, 317-339.
* Trijoulet, V., Albertsen, C.M., Kristensen, K., Legault, C.M., Miller, T.J.
  and Nielsen, A. (2023). Model validation for compositional data in stock
  assessment models: calculating residuals with correct properties. Fisheries
  Research 257, 106487.

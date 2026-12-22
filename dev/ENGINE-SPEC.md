# opal engine specification (stage 1b)

How `opal_setup()` turns the configuration tables into engine inputs, and
what the engine computes from them. `dev/CONFIG-SPEC.md` stays the contract
of the tables; this document does not repeat it. The design is
`dev/DESIGN.md` (sections 2, 5-7). Every stage 1b pull request is checked
against both specifications (#296).

Status: draft until merged into `dev`. Objects, fields and settings marked
**new** do not exist in the package at the time of writing. Rules are
numbered; cite them as "ENGINE-SPEC R5" (CONFIG-SPEC uses R1-R16 for its
reservations).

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

## 1. Scope and status

Stage 1b runs the feature set of opal 0.2.0 from the tables, on a new
engine that walks a list of events. It adds what the tables below list and
nothing else.

**R1.** One engine. The new engine replaces `opal_model()`; the 0.2.0
engine, the adapter (`.opal_adapter()`) and the legacy record
(`cfg$legacy`) are removed at the end of the stage (#309, section 11).

**R2.** Objects built on the new engine carry the contract
`opal_model_contract_v7` (**new**; `"opal_model_contract_v6"` today) from
the first pull request that builds them. There is no development label.

Stage messages of CONFIG-SPEC section 9.5 that stage 1b lifts, in full or in part:

| Id | What runs from 1b | What stays rejected | By |
|---|---|---|---|
| `stage_year_start` | everything it covered (R14) | | #298 |
| `stage_vector_basis` | everything it covered: the version's `basis` decides | | #298 |
| `stage_catch_timing` | several pulses per fleet and step at `(s - 1) / n`, `n` equal seasons per step | other fractions (stage 6) | #308 |
| `stage_observation_timing` | observations at those fractions | other fractions (stage 6) | #308 |
| `stage_selectivity_form` | `"fixed"` with `selectivity_at_age` rows | `selectivity_at_length`; splines (stage 5) | #308 |
| `stage_versions` | per-step versions of `"fixed"` selectivity at age | per-step versions of estimated selectivity, growth and M | #308 |
| `stage_recruitment` | `deviations = "per_year"`; `"per_event"` with one `recruitment` row | several rows, delays, other fractions (stage 7) | {{N1}} |
| `stage_random_effects` | random rows that are free before the last phase | random effects on other parameters | #281 |
| `stage_outputs` | all but `fishing_mortality_*` | `fishing_mortality_*` (stage 3) | #303 |

The one-sample limit on compositions (#347: one sample per fleet, type and
step) goes with #300. All other stage messages are unchanged.

## 2. Layers and objects

| Object | Made by | Holds |
|---|---|---|
| `opal_config` | `opal_config()`, verbs, `opal_from_legacy()` | the data and the configuration tables |
| `opal_setup` | `opal_setup(cfg)` | `config`, `messages`, `engine`, `engine_inputs` |
| `opal_obj` | `opal_obj(setup, ...)` | the engine inputs, the stored configuration, and later the fit |
| runtime | the runtime builder | the RTMB tape for one purpose (R7) |

**R3.** `setup$engine_inputs` (**new**) replaces `setup$inputs`, and
`setup$engine` becomes `"event_walk"` (**new** value; `"0.2.0"` today). The
inputs are plain R: built and tested with no RTMB call (invariant 3).

**R4.** The engine reads `engine_inputs` and the parameters, nothing else:
no R options, no configuration table, no `preset`. Where this document says
"under the legacy preset", setup makes the choice and writes the result in
the inputs.

**R5.** The object stores its configuration tables, and the identity hash
includes them. The `outputs` table is hashed apart, so reported quantities
can be added after a fit while the rest of the configuration still matches
(#303). `opal_estimates()` and `opal_data_weights()` read the stored tables
when `cfg` is not given.

**R6.** On an object made from a setup, `opal_update()` of `data`,
`parameters`, `map` or `bounds` is an error that names the verbs to use
instead: the tables would no longer describe the model.

**R7.** The build purpose is an argument (**new**) of the runtime builder
(`.opal_obj_make_runtime()` today): `"estimation"` or `"full"`.

| | `"estimation"` | `"full"` |
|---|---|---|
| Used by | fits, profiles, MCMC, standard errors | `opal_osa()`, simulation ({{N2}}), any later residual method |
| Composition cells on the tape | cells with a count above 0 (R31) | every cell |
| Composition forms | lean and batched (R30) | plain, observations marked with `OBS()` |
| Objective | the same, to 1e-10 relative | the reference |

The purpose is never inferred from the class of an observation and never
set by a user option.

**R8.** Tape settings belong to one build. Hessian compression is set for
the build that asks for it and restored afterwards; it is not left as
global state.

**R9.** Constants that setup or the builder derives from the parameter map
(which prior rows count under `prior_mapped_only`, the deviation map, the
bias adjustment, lean constants) are recomputed whenever the map, the
random set or the estimation mode changes, phases included.

## 3. Engine inputs

`engine_inputs` is a named list of the tables below, all **new**. Targets,
versions and events refer to each other by integer row number; the names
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
| `partitions` | partition, with the index sets of the groups |
| `versions`, `version_index` | version of a quantity; and the version of each target, step and partition |
| `biology` | biology version |
| `settlement` | settlement event: step, deviation row, pool, partition set and share |
| `deviation_map` | entry of M (section 7) |
| `parameters`, `map`, `bounds`, `priors`, `random`, `phases` | as today, from the `parameters` and `phases` tables |
| `options` | resolved choice (R4) |

### 3.1 Events

| Column | Type | NA | Meaning |
|---|---|---|---|
| `event` | int | no | Row number |
| `step` | int | no | Step; 0 for the records of the initial state |
| `fraction` | dbl | no | Time within the step, 0 to 1 |
| `fraction_end` | dbl | yes | End of the interval, for `survival` and for a removal that owns an interval; NA for an instant |
| `kind` | chr | no | below |
| `ref` | int | yes | Row of the kind's table, or first row when an event has several |
| `biology` | int | yes | Biology version used |
| `fished` | lgl | yes | `survival` only: FALSE when a removal has already applied this interval's M to the fished numbers |

| `kind` | Operator | What it does |
|---|---|---|
| `settlement` | inflow | recruits enter age class 1 |
| `spawning` | record | spawning output, fished and unfished |
| `index` | record | vulnerable numbers or biomass of one index row |
| `snapshot` | record | selected numbers at age into an accumulator |
| `removal` | survival | catch of every fleet with catch at this instant |
| `survival` | survival | natural mortality from `fraction` to `fraction_end` |
| `ageing` | transition | every class moves up one; the last is a plus group |
| `terminal` | record | the state after the last step |

**R10. Order.** Setup sorts the events; the engine never does. The order is
that of CONFIG-SPEC section 4.4. At a fraction below 1: settlement,
spawning, index and snapshot records, removal. Then `survival` to the next
fraction. At fraction 1: (movement, stage 11b), ageing, spawning,
settlement.

**R11. Survival is explicit.** Each step's `survival` rows cover it from 0
to 1 without gaps or overlaps, whether or not there is catch.

**R12. Removals.** A removal is instantaneous (`fraction_end` NA) or owns
the interval to `fraction_end`. An owning removal applies that interval's
natural mortality to the fished numbers itself, and the `survival` row of
the interval has `fished = FALSE`. The unfished numbers always take the
survival row. `timing.fraction_end` already carries the difference, so no
configuration table changes. Stage 1b runs instantaneous removals only; the
owning kind is exercised by a test (section 12).

Example: step 3 of an annual model under the legacy preset, two fleets with
catch, one index, one composition of a survey.

| event | step | fraction | fraction_end | kind | ref | biology | fished |
|---|---|---|---|---|---|---|---|
| 15 | 3 | 0 | NA | `index` | 3 | 1 | NA |
| 16 | 3 | 0 | NA | `snapshot` | 7 | 1 | NA |
| 17 | 3 | 0 | NA | `removal` | 5 | 1 | NA |
| 18 | 3 | 0 | 1 | `survival` | NA | 1 | TRUE |
| 19 | 3 | 1 | NA | `ageing` | NA | NA | NA |
| 20 | 3 | 1 | NA | `spawning` | 4 | 1 | NA |
| 21 | 3 | 1 | NA | `settlement` | 3 | NA | NA |

**R13.** The table starts with a `spawning` record at step 0 (the initial
state, 0.2.0's first spawning biomass) and ends with the `terminal` record.
There are therefore one more spawning records than steps.

**R14. Rows that span two model years.** With `year_start_month` other than
1, an annual index or composition row belongs to the model year that
contains its midpoint, mid-calendar-year, and is not split. Example: with
an October start, the annual row of 2020 (midpoint 2020.5) is in model year
2020 (October 2019 to September 2020). A midpoint exactly on a model-year
start (July) belongs to the year that starts there. Annual catch is split
by month share. *Reason:* this is the rule CONFIG-SPEC sections 4.2 and 4.3
already give every other row and `opal_config()` already writes to
`timing`; a split would invent within-year data. A row that belongs
elsewhere is dated with a `month`.

### 3.2 Removals

| Column | Type | Unit | Meaning |
|---|---|---|---|
| `event` | int | | The removal event |
| `fleet` | chr | | |
| `catch` | dbl | biomass, or `count_units` | Catch taken here, above 0: data x `share` |
| `in_weight` | lgl | | Catch in weight (TRUE) or numbers |
| `selectivity` | int | | Selectivity version |
| `accumulator` | int | | Accumulator this catch adds to; NA = none |
| `bound` | dbl | | Largest data multiplier on the selectivity in this step; 1 where there is none (R27) |

| event | fleet | catch | in_weight | selectivity | accumulator | bound |
|---|---|---|---|---|---|---|
| 17 | longline | 1250 | TRUE | 1 | 5 | 1 |
| 17 | purse seine | 830 | TRUE | 2 | NA | 1 |

Fleets with no catch in a step have no row. Steps before
`first_catch_step` have none.

### 3.3 Versions and biology

`versions` holds, per version of a quantity, its form (from the registry,
#297), basis, and the positions of its values in the parameter list. The
number of values is the registry's, not a constant 6. `version_index` gives
the version for each quantity, target, step and partition, resolved as
CONFIG-SPEC section 5.6 says (`.opal_version_lookup()`).

**R15.** A curve is computed once per version and looked up by row, never
copied per step or per fleet. The walk takes the version from the event's
rows, so a curve that changes by step needs no change to the walk.

**R16. `share` across versions stays.** `parameters.share` remains valid
between rows of different versions after stage 1b: rows with one label are
one estimated parameter, one level in `map`. Verbs write new mirrors
through `version_map` (`by_mirror()`). *Reason:* in `io_yft` two groups of
fleets share their selectivity values but keep one version each, and 0.2.0
counts the prior once per fleet; merging the versions would drop prior
terms and change the objective. This replaces the sentence of CONFIG-SPEC
section 5.9 that limits `share` to one version from stage 1b.

`biology` has one row per distinct biology version: fraction, partition
group, growth version. Each holds mean length and SD at age, the age-length
key, weight, M, and spawning potential at age. In stage 1b every event uses
biology at the start of the step, so there is one row per growth version.
A vector at length is converted by the key when its version's `basis` is
`"length"`; its length is never used to guess.

### 3.4 Observation records and accumulators

`index_records`: `event`, `index`, `row` (of `data$indices`), `log_value`,
`sd_log`, `selectivity`, `catchability` (versions), `in_weight`,
`creep_step` (the row's position in its series, from 0).

`accumulators`:

| Column | Type | Meaning |
|---|---|---|
| `accumulator` | int | Row number |
| `fleet` | chr | |
| `form` | chr | `"snapshot"` or `"catch_weighted"` |
| `open`, `close` | int | First and last event that adds to it |

`composition_records`: `record`, `accumulator`, `component`, `n` (effective
sample size), `scheme` (rebinning to the sample's bins), the observed
counts, `distribution`, `lambda`, and the sample's key in
`data$compositions`.

**R17.** One record per sample and one per index row, each with its row in
the data. Every likelihood term, residual and simulated value is traced to
its data row through the record. Samples that share an expectation (length
and weight samples of one fleet and time) share an accumulator.

**R18. Form.** `"auto"` resolves as CONFIG-SPEC section 4.6 states: a
snapshot for a survey, or for a fleet with one pulse in the step;
catch-weighted over several pulses. A sample in a step where its fleet
takes no catch is a snapshot. Under the legacy preset setup follows 0.2.0
instead: catch-weighted for every fleet that has catch in any step, so that
a sample in a step without catch has an expected catch of 0, and after the
constant `add_to_comp` a uniform expectation (69 samples of `io_yft_data`).

### 3.5 Parameters

**R19.** Table values are converted to the estimation scale as in
CONFIG-SPEC section 5.12, once, in setup. Parameter names are 0.2.0's,
except the estimated recruitment deviations (R33). Row order in the tables
does not change the model (invariant 8).

## 4. The walk

### 4.1 State

**R20.** The working state is one step: `N[age, partition]`, the numbers in
the fished population, and `N0`, the same without fishing. There is no time
dimension. The partition axis is always present, of length 1 in every
stage 1b model.

**R21.** The unfished numbers are walked beside the fished ones and stay on
the tape: dynamic depletion is a default output with a standard error.

**R22.** The state has a slot for a random effect per step (process error
on numbers), empty in stage 1b. Operators take a state and return a state,
so filling it later does not change them.

### 4.2 Pseudocode

```
engine(theta, inputs):
  for each biology version b:      length, SD, key, w[b], M[b], spawn[b]
  for each selectivity version v:  sel[v] (at age), smax[v] = max(sel[v])
  for each distinct interval d:    S[b, d] = exp(-M[b] * d)
  rdev = M_dev z;  bias = section 7
  N, N0, alpha, beta, penalty = initial state (4.3)

  for each event e, in table order:
    spawning:    SB[k] = sum(N * spawn);  SB0[k] = sum(N0 * spawn)
    index:       V[row] = sum(N * sel * w) + 1e-6          # w = 1 in numbers
    snapshot:    A[acc] = N * sel
    removal:     N, penalty, A = removal(N, e)             # section 5
    survival:    if (e.fished) N = N * S[b, d]
                 N0 = N0 * S[b, d]
    ageing:      N[a + 1] = N[a];  N[last] = N[last - 1] + N[last];  N[1] = 0
                 the same for N0                           # old values, right side
    settlement:  N[1]  = recruits(SB[k],  rdev[i], bias[i])
                 N0[1] = recruits(SB0[k], rdev[i], bias[i])
    terminal:    store N, N0

  likelihoods from V and A (section 6);  priors;  penalties
  objective = sum of the reported weighted terms

recruits(S, r, b) = alpha * S / (beta + S) * exp(r - b * 0.5 * sigma_r^2)
```

`k` is the latest spawning record: recruits come from the spawning output
of the same step boundary, before they enter. `SB` at a step boundary is
taken after ageing, with age class 1 still empty.

This is the sequence of `do_dynamics()`. For `n_season = 1`:

| `do_dynamics()` | Walk |
|---|---|
| `spawning_biomass_y[1]` from the initial numbers | `spawning`, step 0 |
| rates of all fleets from `number_ysa[y, 1, ]`; `posfun()` penalty | `removal`, fraction 0 |
| `N * (1 - hrate) * S_a`, shifted one class, plus group added | the removal's last line, `survival` 0 to 1, `ageing` |
| `spawning_biomass_y[y + 1]` | `spawning`, fraction 1 |
| `get_recruitment(..., rdev_y[y], bias_adj_y[y])` into class 1 | `settlement`, fraction 1 |
| `number_ysa[n_year + 1, 1, ]` | `terminal` |

### 4.3 Initial state

**R23.** The initial state is 0.2.0's equilibrium (`get_initial_numbers()`):
unfished survivorship gives R0 and the stock-recruit `alpha` and `beta`
from B0 and steepness; survivorship under `initial_f` gives the fished
numbers; initial-age deviations multiply both. The smooth floors on
survival and equilibrium recruitment, and their penalty, are kept. Under
the legacy preset with seasons, `initial_f` acts once per season as in
0.2.0.

**R24.** One survivorship function serves the initial state, the unfished
state, `opal_msy()` and projections (invariant 11).

### 4.4 Taping mode

**R25.** The walk has a taping mode, set by the builder. On the tape it
keeps only the current state, the records, the accumulators and the
penalty. Numbers at age by step, catch at age, harvest rates and
selectivity come from a numeric pass of the same walk at given parameters.
Both modes run the same operators.

## 5. Catch and the cap

Stage 1b has one catch method, `"harvest_rate"`: the harvest rate of each
fleet is solved from its known catch at one instant. `"pope"` and
`"continuous"` keep their stage messages.

```
removal(N, e):                         # every fleet r of the event, from the same N
  F[r]    = catch[r] / (sum(N * sel[r] * w[r]) + 1e-6)
  penalty = penalty + posfun(1 - sum(F), eps = 0.001)$penalty   # uncapped demand
  hbar    = sum(F[r] * smax[r] * bound[r])
  excess  = eps * log(1 + 2 * exp(-(1 - hbar) / eps))           # by logspace_add()
  F[r]    = F[r] * (1 - excess / (hbar + 1e-12))
  A[acc[r]] = A[acc[r]] + F[r] * sel[r] * N
  N       = N * (1 - sum_r(F[r] * sel[r]))
```

**R26. The cap.** One factor per removal event scales the rates of all its
fleets, so that the largest harvest rate at age stays below 1. Numbers stay
positive, and the objective and gradient finite, when the catch cannot be
taken. Its value is used, unlike 0.2.0, which adds the penalty and discards
the capped value (`posfun()$new`). Where the catch can be taken the factor
is exactly 1 (to double precision while `1 - hbar` is above about 0.04) and
fitted models are unchanged. Where it binds, ages below the limit are
scaled too and the predicted catch is below the data.

**R27.** `hbar` is a bound on the largest rate at age. `smax` is computed
once per selectivity version. If a later stage multiplies a curve by data
per step, the bound is the product of the two maxima, with the data's
maximum (`bound`) computed in setup: the tape never takes a maximum over
ages in each step.

**R28.** The cap reads one step's numbers only and adds at most 5% to the
tape.

**R29. The penalty.** Its place is fixed: one term per removal event, added
to the reported penalty, computed beside the cap. Its interface is a
function of the event's rates before the cap that returns one value and is
0 to rounding when the catch can easily be taken. **Its scale, and whether it reads
the uncapped `sum(F)` (0.2.0, shown above) or the capped quantity, are
settled in #351** with an MCMC test at two or more scales. No number here is final.

The walk makes no assumption that only `"harvest_rate"` has: a removal
returns the numbers after it, the catch at age of the fleets that feed an
accumulator, and a penalty. A `"continuous"` removal has the same interface
and owns its interval (R12).

## 6. Observations and likelihoods

**R30. Reference form.** Each observation is defined by a form that reads
only its own record: the state at its own step, its versions and its data.
Nothing is normalised across observations. Two kinds of optimisation are
allowed when the state is deterministic, each tested equal to the reference
to 1e-10 relative on objective, gradient and reported quantities:

| Optimisation | What it does | Where |
|---|---|---|
| Batched | one matrix product (accumulators x key) per fleet, after the walk | all compositions |
| Lean | multiplies counts by the log prediction without forming unused cells; the product of rebinning and key is a constant when growth is fixed | multinomial |
| Zero cells | R31 | multinomial, Dirichlet-multinomial |

The plain forms are written first (#300) and stay in the package as the
reference and as the `"full"` build. Evaluating each composition at its own
event costs about 1.5 to 1.7 times the gradient time, which is why the
batched form is the default. A later state-space mode uses the reference
forms. `catchability_unit = "centred"` is the one exception to this rule:
its centre is a mean over the series (R37), and such a mode refuses it.

**Index**, for row i of an index with catchability version q, creep c,
hyperstability omega and extra SD tau:

```
log pred_i = log(1 + c * creep_step_i) + omega * log(V_i) + log q
sigma_i    = sqrt(sd_log_i^2 + tau^2)
term_i     = -dnorm(log value_i, log pred_i, sigma_i, log = TRUE)
```

**Compositions**, for a record with accumulator A (numbers at age):

```
at_length = key %*% A
binned    = rebin[scheme] %*% at_length        # tails and pooling included
p         = floor(binned)                      # R32; sums to 1
term      = -log density(counts | n, p, theta)
```

| `distribution` | Density |
|---|---|
| `"multinomial"` | counts, unrounded, with probabilities p |
| `"dirichlet"` | proportions, concentration n x theta x p |
| `"dirichlet_multinomial"` | integer counts, concentration theta x p: the saturating form (SS3 CompError 2) |

Weight compositions replace the key by the weight mapping of the same
scheme.

**R31. Zero cells** ({{D5}}). In an `"estimation"` build the multinomial and
Dirichlet-multinomial terms use only the cells with a count above 0. The
others contribute exactly 0, for the Dirichlet-multinomial because the
concentrations sum to theta. This holds only while p sums to 1, so a test
checks that it does. The Dirichlet has no such cells.

**R32. The constant `add_to_comp`** (#352). Default preset: added to
proportions, `p = (b / sum(b) + a) / (1 + n_bin * a)`, so its effect does
not depend on `count_units`. Legacy preset: added to numbers before
normalising, `p = (b + a) / sum(b + a)`, as 0.2.0. The choice is a value in
`options`.

**The objective** is the sum of the reported weighted terms (invariant 6).
The report keeps the seven components that `opal_data_weights()` reads
(recruitment, initial recruitment, prior, penalty, index, length
composition, weight composition), each observation term keyed to its
record. A lambda multiplies its term, as today.

## 7. Recruitment deviations and bias adjustment

This section is the work of {{N1}}; setup writes the identity map until
then.

**R33.** Recruitment deviations are a linear map of the estimated values,
`rdev = r0 + M z`. M has one row per settlement event and one column per
estimated deviation; `z` (**new**) replaces `rdev_y` as the estimated
vector; `r0` is 0 except for a deviation fixed at another value. The
density is on z: independent normal, mean 0, SD `sigma_r`. Tied deviations
are thus penalised once.

| Configuration | M |
|---|---|
| `deviations = "per_step"` | identity |
| `deviations = "per_year"` | indicator: the steps of one model year share a column; `sigma_r` is then an annual SD |
| `deviations = "per_event"` | as `"per_step"` with one `recruitment` row |
| row with `estimate = FALSE` | a zero row, the value in `r0` |
| rows with one `share` label | one column |

`deviation_map` stores M by its non-zero entries: `row`, `column`,
`weight`. Example, `"per_year"` on a quarterly model, steps 1 to 5:

| row | column | weight |
|---|---|---|
| 1 | 1 | 1 |
| 2 | 1 | 1 |
| 3 | 1 | 1 |
| 4 | 1 | 1 |
| 5 | 2 | 1 |

**R34. Index.** A recruitment deviation is indexed by its spawning step, as
in 0.2.0, SS3 and MULTIFAN-CL. With the legacy timing (spawning and
settlement at fraction 1) the recruits of deviation s enter at the start of
step s + 1. `"per_year"` groups steps by the model year of spawning.
"One per settlement step" in CONFIG-SPEC section 5.7 is read this way.

**R35. Bias adjustment.** The recruits of event i are multiplied by
`exp(rdev[i] - b[i] * 0.5 * sigma_r^2)`, with b from the map and the
estimation mode:

| Deviations | b |
|---|---|
| random effects (Laplace), or sampled (MCMC) | `diag(M M')`: 1 for an estimated deviation, 0 for one fixed |
| penalised fixed effects | the `recruitment_bias_adjustment` rows (a ramp, or 1); 0 for a fixed deviation |

An imported ramp is therefore used for penalised fits only, and setup says
when it is set aside. `opal_mcmc()` samples the deviations, so its build
uses the first row whatever mode the fit had. Initial-age deviations follow
the same rule with `initial_bias_adjustment`.

**R36. Legacy preset.** M is the identity over every step. A deviation
fixed in the `parameters` table stays a column of M that is not estimated,
keeps its density term and its ramp value, as in 0.2.0, whose penalty runs
over all of `rdev_y`. Penalised legacy fits are then unchanged; legacy fits
with random effects change through b (R35), by decision.

The treatment of poorly informed deviations at the ends of the series
({{N1b}}) writes `estimate` and `share` on these rows and needs nothing
more here.

## 8. Catchability

**R37.** The setting `catchability_unit` (**new**) gives the unit of the
stored q, its bounds and its prior:

| Value | Prediction | Preset |
|---|---|---|
| `"uncentred"` | as in section 6: q times the vulnerable quantity | default |
| `"centred"` | 0.2.0: `log pred_i - centre`, with `centre = log(mean(exp(log pred)))` over the rows of the index, before q is added | legacy |

**R38. Start.** Under `"uncentred"` an estimated q starts at the mean level
of its index over the unfished vulnerable quantity, with bounds of 0.001 to
10 times that value; without B0 or per-recruit quantities it starts at 1
with a message. The formula is in CONFIG-SPEC section 5.12.

**R39.** `opal_catchability()` returns the same columns under both
settings. `setup_catchability_centred` is issued only under `"centred"` and
says how to switch (#302).

## 9. Settings, migration, seasons and `min_age`

### 9.1 New settings

| Setting | Values | Default preset | Legacy preset | Issue |
|---|---|---|---|---|
| `catchability_unit` | `"centred"`, `"uncentred"` | `"uncentred"` | `"centred"` | #302 |
| `length_grid_tails` | `"renormalise"`: each age's length distribution is truncated to the grid and rescaled; `"accumulate"`: fish beyond the grid go in the end bins, as SS3 | `"accumulate"` | `"renormalise"` | #304 |

The cap adds no setting. `f_cap` and `catch_penalty_cv` stay reserved for
`"continuous"` (stage 10).

### 9.2 Migration

**R40.** `config_format` goes from 2 to 3. Format 2 is taken (selectivity
in natural units, #337); the issues that say "format 1 to 2" for
catchability mean this step. Configurations below format 2 are still
rejected (`setup_config_format`).

**R41.** `opal_setup()` migrates a format 2 configuration, with a message.
Migration does not change the model silently:

| Format 2 configuration | Result |
|---|---|
| legacy preset | `"centred"`; q unchanged |
| default preset, every catchability row estimated and used by one index | `"uncentred"`; `log q = log_cpue_q - centre` at the start values, bounds and prior shifted with it |
| default preset, some q fixed or used by several indices | `"centred"`, q unchanged; the message says that switching changes the model |
| any, `length_grid_tails` absent | `"renormalise"`, the rule it was written under |

For one estimated q per index the two units are the same model. The two
changes of R49 that have no setting (`add_to_comp` and compositions in a
step without catch) apply to every default-preset configuration; setup
names the samples of the second.

### 9.3 Models with seasons

**R42.** 0.2.0's seasons (`n_season` above 1) import as `dt = 1` with one
catch pulse per season at fraction `(s - 1) / n_season`, never as
`dt = 1 / n_season`, which would turn annual ages into seasonal ones
(#308). In such a model:

* ageing, spawning and recruitment happen once a year, at fraction 1;
* `survival` rows cover the intervals between pulses;
* indices dated to a season are recorded at its fraction, before its catch;
* biology is that of the start of the year at every event;
* a fleet's composition is catch-weighted over all its pulses of the year.

Models built with the verbs at the same fractions run too.
`sel_fa_external` imports as `selectivity_at_age` rows of form `"fixed"`,
one version per fleet, or per fleet and step for a three-dimensional array.

### 9.4 `min_age`

**R43.** `min_age` is the age in years of the first age class when recruits
enter it ({{N3}}). It is `dt` (default: a fish is one step old at
settlement) or 0, set once in `opal_config(min_age = )` (**new** argument).
It moves the age labels of tables and outputs, the interpolation of vectors
at age and the reference ages of growth, all by the same shift. The walk
does not read it.

## 10. Outputs

### 10.1 `get_*()` tables

All six functions are **new** (#311) and return a long `data.frame` from
the numeric pass (R25), at the fit or per MCMC draw.

**R44.** Common columns first: `year` (model year), `step`, `t` (calendar
time of the value), `sex`, `area` (NA in stage 1b), then the columns below,
then `value`; `draw` is added for draws. Partitions add rows, not columns.

| Function | Further columns | Kind | By year |
|---|---|---|---|
| `get_ssb()` | `pool`, `quantity` | spawning output | value at the spawning events, not summed |
| `get_numbers()` | `age` | stock | value at the start of the year |
| `get_catch()` | `fleet`, `age` (NA = all), `units` | flow | sum |
| `get_f()` | `fleet` (NA = all), `age`, `quantity` | rate | annual equivalent |
| `get_recruitment()` | `pool` | flow | sum |
| `get_selectivity()` | `fleet`, `age` or `length` | curve | no aggregation; ages in years |

`get_ssb()` uses the names of the `outputs` table for `quantity`, and
returns one more time than there are steps (R13): the value at the end of
step s has the time and year of the start of step s + 1, as 0.2.0 labels
it. `get_f()` returns `"harvest_rate"`, the fraction removed by each
removal, and `"fishing_mortality"`: `-log(1 - H) / dt`, H the total harvest
rate at age, summed over the removals of a step and averaged over the steps
of a year, divided among fleets in proportion to their rates. Average and apical F are stage 3. Age classes are grouped into
ages in years for annual tables.

### 10.2 ADREPORT

**R45.** The `outputs` table decides what is ADREPORTed. The default is
0.2.0's four series. `recruitment` and `numbers` are opt-in, with
`age_lower`, `age_upper` and `target`; `vulnerable_biomass` (fleet or
index) is evaluated at the observation time. Each value costs about 0.06 s
in `sdreport()`, so setup says when a row adds many.

### 10.3 Projections

**R46.** A projection runs the walk on the events of the future steps,
starting from the `terminal` record of each draw, fished and unfished
(#310). The scope is 0.2.0's: future catch by fleet and season, recruitment
deviations and selectivity given by the user or by `project_rec_devs()` and
`project_selectivity()`, and b = 1. The step function takes a state and
returns a state, so that a closed-loop simulation can call it one step at a
time.

**R47.** Functions downstream of a fit (projections, MSY, residuals,
sensitivity, validation, comparison, plots) read the engine inputs, the
stored configuration or the `get_*()` tables. No 0.2.0-shaped data list or
report is built for them (#312).

## 11. Removal of the 0.2.0 engine and contract v7

**R48.** The call form `opal_obj(data, parameters, map)` goes through
`opal_from_legacy()` and the new engine, with a message. A saved v6 fit is
detected on reading, rebuilt the same way from its stored inputs,
evaluated at its stored estimates, and its differences reported. It is
never reinterpreted silently (invariant 5). Users who need the 0.2.0 engine
stay on the 0.2.x releases.

**R49. One contract change.** All numerical changes of the stage land
before #309, so stored fits are regenerated once, under v7, with one NEWS
section. Each follows the protocol of `.github/CONTRIBUTING.md`.

| Change | Default preset | Legacy preset | Issue |
|---|---|---|---|
| Deviation map | density on z; fixed deviations leave the penalty | identity (R36): no change | {{N1}} |
| Bias adjustment by estimation mode | R35 | R35: **changes** fits with random effects | {{N1}} |
| `add_to_comp` | proportions | numbers: no change | #352 |
| Catchability | uncentred | centred: no change | #302 |
| Length-grid tails | accumulated | renormalised: no change | #304 |
| Compositions in a step without catch | snapshot (R18) | uniform expectation: no change | #300 |
| Cap | R26 | R26: changes only a point where the catch cannot be taken | #351 |

Penalised legacy fits at feasible points therefore reproduce 0.2.0
(invariant 4), apart from the recompute exceptions of CONFIG-SPEC section
8.5.

## 12. Tests that define done

"Reference" is opal 0.2.1 in its own library (#307).

**R50.** Every equality test compares reported quantities as well as the
objective and gradient: spawning biomass, the unfished trajectory, both
depletions, recruitment, predicted catch and the ADREPORTed values. It runs
at the start values and at a perturbed vector.

| Issue | Done when |
|---|---|
| #297 form registry | No list of forms or slot counts outside it; a toy form and one whose slot count is set by option rows register with no other change |
| #298 engine inputs | Same numbers as the adapter's data list for every bundled model; the legacy event table of section 3.1; R14 with an October year; a vector at length on a grid with `n_age` bins; the swordfish B7 and albacore M3 configurations; no RTMB call |
| #299 engine core | Equal to the reference; a quarterly model with `dt = 1/4`; two seasons with pulses at 0 and 0.5; two identical partitions equal one; a test-only `"continuous"` removal that owns its interval, unfished numbers included; a Laplace value that does not depend on earlier evaluations (#232); tape and time no worse than 0.2.0 |
| #300 likelihoods | Golden Opakapaka test; objective = sum of terms; each distribution alone; optimised forms equal to plain (R30); both purposes; several samples per fleet and step |
| #301 object workflow | R5, R6; fits, phases, MCMC, profiles, save and read equal the 0.2.0 object's; no configuration reaches the adapter |
| #302 catchability | R37-R41; the same fit before and after migration |
| #303 outputs | Default `sdreport()` as 0.2.0; every accepted row kind; a row added after a fit |
| #304 tails | Legacy unchanged; `"accumulate"` equals a stored SS3 matrix to 1e-8 |
| #307 reference harness | Reproduces 0.2.1 bit for bit against the current engine before it is removed; covers R50 |
| #308 seasonal import | Two-season Opakapaka and a model with `sel_fa_external` equal the reference |
| #309 removal | Every bundled v6 fit reads and rebuilds; no reference to `opal_model()` or the adapter; residuals and simulation equal the reference |
| #310 projections | Equal to the reference, for the fit and for draws |
| #311 `get_*()` | Equal the 0.2.0 report after the stated aggregation; annual summaries of a quarterly model; every plot runs |
| #312 downstream | Each function equals its 0.2.0 result; `opal_osa()` uses the `"full"` build; one survivorship function |
| #351 cap | No change when the catch can be taken, including NPO blue shark O2 (`sum(F)` about 1 with small rates at age); finite and positive when it cannot; at most 5% tape; the MCMC test for the penalty |
| #352 `add_to_comp` | Default preset independent of `count_units`; legacy unchanged; p sums to 1 |
| {{N1}} deviation map | Identity changes nothing; `"per_year"` equals a hand-built M; b = 0 for a fixed deviation; tied deviations share an estimate |
| {{N1b}} window | `"fix"` and `"tie"` equal the direct edits |
| {{N2}} `opal_simulate()` | Simulated data equal the tape's values by record; a model with random deviations simulates and refits |
| {{N3}} `min_age` | 0, and `dt` with every age shifted by hand, give identical inputs; default unchanged |
| {{D5}} zero cells | Same objective, gradient, residuals and simulated data with and without; zero cells present on the `"full"` tape |

## 13. Decisions and open questions

### 13.1 Decisions

| Date | Decision | Rules |
|---|---|---|
| 2026-12-15 (#293) | The new engine replaces `opal_model()`; contract v7; setup hands it the event list and tables of section 3 | R1-R3, R48 |
| 2026-12-15 (#294) | `catchability_unit`, centred for legacy, uncentred by default | R37-R41 |
| 2026-12-15 (#295) | Downstream functions are ported; no 0.2.0 view | R44-R47 |
| 2026-12-20 | The numerical changes land together under v7; b = 1 for random-effect and MCMC fits | R35, R49 |
| 2026-12-20 | A deviation is indexed by its spawning step | R34 |
| 2026-12-20 | Seasons import as `dt = 1` with pulses | R42 |
| 2026-12-20 | The walk allows time-varying selectivity, keeps the unfished numbers on the tape and serves `"continuous"` as well as pulse removals | R12, R15, R21 |
| 2026-12-20 | A cap whose value is used, at most 5% tape; penalty scale by MCMC test | R26-R29 |
| 2026-12-20 | Spline selectivity (#305) and MCMC without bounds are after stage 1b | |
| this document | Annual observation rows go by their midpoint; `share` across versions stays | R14, R16 |

Pending amendments to DESIGN.md that these rules rely on: section 5.1 (one
step of state, R20, R22), 5.4 (deviation map, R33), 5.6 (bias adjustment
R35; cap R26), 5.8 and a new invariant 13 (build purpose; every model can
simulate and give residuals, R7).

### 13.2 Open questions

| Question | Where it is settled |
|---|---|
| Scale of the infeasible-catch penalty, and what it reads | #351 |
| Is the deviation z sampled as it is, or scaled by `sigma_r`, under MCMC? | #351 with {{N1}} |
| Default treatment of deviations at the ends of the series | {{N1b}}; DESIGN.md section 11 |
| Default spawning fraction | stage 7 |
| Double-normal joiners are not unit-invariant (CONFIG-SPEC section 10, question 9) | routed to stage 1b, but no 1b issue holds it: needs an owner, or a later stage |
| Newton steps for `"continuous"`, and whether it becomes the default | stage 10 |

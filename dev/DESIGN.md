# opal design: goals, architecture and roadmap

Living document. Last revised 2026-12-28, against opal 0.2.4
(`opal_model_contract_v6`) plus stage 1a and the first part of stage 1b on `dev`
(0.2.9002).

`.github/copilot-instructions.md` and `.github/CONTRIBUTING.md` describe how
opal is built today. This document describes where opal is going: the goals
it serves, the architecture it is moving to, the rules every change must
keep, the dimensions that must stay general, and the order of work. It is
the reference for planning issues and for checking that new code does not
close off planned functionality.

## Contents

1. [How to use this document](#1-how-to-use-this-document)
2. [Goals and scope](#2-goals-and-scope)
3. [Drivers: what each case study needs](#3-drivers-what-each-case-study-needs)
4. [Where opal is today](#4-where-opal-is-today)
5. [Target architecture](#5-target-architecture)
6. [Invariants](#6-invariants)
7. [Keep general: the forward-compatibility checklist](#7-keep-general-the-forward-compatibility-checklist)
8. [Roadmap](#8-roadmap)
9. [Decisions](#9-decisions)
10. [Out of scope](#10-out-of-scope)
11. [Open questions](#11-open-questions)
12. [Maintaining this document](#12-maintaining-this-document)

## 1. How to use this document

Design alignment is cheapest before code exists, so most of the checking
happens when work is planned.

| Stage | Who | What they do with this document |
|---|---|---|
| Planning | Whoever writes the issue or plan, human or agent | Check each item against sections 2, 6 and 7. Add a short design note to the issue, such as "must not assume a single area". Record any conflict and put it to the project lead before work starts. |
| Implementation | The developer or agent doing the work | Read sections 5 to 7 before starting. Raise any conflict as a design question early, not in the final pull request. |
| Review | Reviewers, human or agent | Add a forward-compatibility check: does the change close off anything in section 7 or section 8? Check new user-facing options against the design principles in section 2 (layering, readability, usability, diagnostics first). A pull request that touches engine files gets a readability check against principle 2. Report findings as design questions, never as blocking comments. A document that is out of date must not block good work. |
| Release | Project lead | Update the document: move settled questions to Decisions, update the roadmap and the status line above. |

Where this document and the code disagree, say so in the issue or pull
request. Either the code or the document is wrong, and the project lead
decides which.

Section 9 lists what the project lead has decided. The rest of the document is
the target design; text marked *(proposed)* has not been agreed yet.

## 2. Goals and scope

### Purpose

opal is an open-source R package, built on RTMB, for age-structured
integrated stock assessment at the scale of tuna RFMO assessments. It is
being developed under WCPFC Project 123 as a candidate next-generation
platform for WCPFC tuna, billfish and shark assessments, as MULTIFAN-CL
reaches the end of its development life and Stock Synthesis development
winds down. The aim is software that is scientifically robust, flexible,
thoroughly tested, readable, and open to contributors, so that it reduces
key-person risk.

opal should be able to replicate the structure of current SS3 and
MULTIFAN-CL assessments, using its own mechanisms rather than copying
either, and add what they lack: random effects and state-space estimation,
Bayesian inference, and a single consistent way to express time and
population structure.

### The 2027 work plan

Before the work plan's tasks can start, opal needs a new interface and
configuration layer: `opal_data()`, `opal_config()`, the configuration
tables and verbs, setup validation, and the legacy preset (stage 1a in
section 8). The work plan does not list it as a task, but it is
substantial and on the critical path: the new engine, the partitions and the
converters are all written against it.

The 2027 work plan (January to August 2027, reporting to SC23) has five
tasks:

| Task | Scope | Acceptance |
|---|---|---|
| 1. Time-step refactor | A user-specified constant time step (annual, seasonal or quarterly), ages tracked in steps, and catch and biological processes at user-defined times within a step | The existing configuration reproduces current outputs exactly; benchmark case studies match SS3 timing conventions |
| 2. Fishing mortality formulations | Pope's approximation and continuous F via the Baranov catch equation, alongside the existing approach | Each validated against SS3 on the simulated IOTC yellowfin and IATTC bigeye case studies, with simulation self-tests |
| 3a. Sex partition | Sex-specific growth, natural mortality, selectivity and composition data | A sex-structured case study replicates SS3 |
| 3b. Regional partition | Regions with movement, and region-specific fishing and recruitment | A multi-region configuration recovers known parameters in simulation; collapsing to one region reproduces single-region results |
| 4. NPO blue shark comparison | Configure opal to the 2027 ISC NPO blue shark SS3 inputs, run it alongside SS3 at the ISC SHARKWG assessment meeting, update to the adopted base case, report to SC23 | Documented comparison of parameters, fits, biomass and F trajectories, and stock status, with the causes of differences |
| 5. WCPFC evaluation | With SPC, evaluate the new capabilities against WCPFC case studies (WCPO bigeye, South Pacific albacore) and document remaining gaps | Gap analysis and a proposed next-phase workplan for SC23 |

Tasks 1 to 3 must be completed, tested and frozen in a versioned release
before the ISC SHARKWG assessment meeting in the last week of April 2027. The
work plan allows the regional partition (3b) to finish after April. The
schedule proposed in section 8.3 has continuous F as a prototype in April and
in full later.

Supporting work: documentation and vignettes for each new feature,
continuous-integration and regression tests, development workshops, and
presentations to the FAO tuna stock assessment meeting (January) and the SPC
Pre-Assessment Workshop (end of March).

### Design principles

**1. A layered interface.** Users work at one of three levels:

| Level | Who | Status |
|---|---|---|
| Wrapper functions (`opal_config()` defaults and the verbs) | Most users | Supported |
| Configuration tables | Power users and converters | Supported |
| Setup output (the RTMB data, parameter and map lists) | Developers | Internal; may change between contract versions |

- A wrapper only reads and writes configuration tables, and holds no state
  of its own.
- Anything a wrapper does, a user can do by editing the tables. Nothing is
  reachable only through a wrapper.
- Wrappers are added for common tasks, not for every option.
- Wrappers and tables are documented together, so a user can see what a
  wrapper writes.

**2. Readability first, performance where it is measured.**

- Statistical correctness comes before computational gains, unless the project
  lead explicitly decides otherwise. An optimisation that changes the
  statistical model, or biases an estimate, is not taken for its speed. If a
  shortcut is not exactly equivalent, the pull request says so and gives the
  size of the effect.
- Code is written in its plain, readable form by default.
- Optimisation targets measured hot paths on the tape. It needs a benchmark
  on a bundled or case-study model that shows a material gain, using the
  package's performance tooling. Clarity wins unless the gain is material.
- Optimised code keeps the plain form close by: a comment with the
  equivalent mathematics, or a reference implementation checked for
  equality in a test. *(Proposed, #307)* The test covers the reported
  quantities as well as the objective.
- Work that does not depend on parameters is done in R before taping, where
  it can be written plainly, rather than with clever code on the tape.
- The population dynamics engine (`opal_model()` and the process functions it
  calls; the event loop and operators from stage 1b) is held to the strictest
  standard. It reads like the model it implements: one function per process,
  names and symbols that match the documented equations, with a comment
  citing them, and no logic that is not the model. Validation, defaults,
  unit conversion and legacy handling belong in setup.
- Engine changes are small and reviewable on their own. A change that makes
  engine code longer or harder to follow needs a reason in the pull request:
  a measured gain, or a modelling feature.
- Configuration, setup, input and output, and fitting code is held to "clear
  and correct". It may be longer (validation, messages, conversions), but
  stays plain R, with one place per fact (such as the form registry, section
  5.8) rather than copies.

**3. Usability is a requirement.** Every new user-facing option needs:

- a sensible default, worked out from the data where possible;
- a name in fishery terms, consistent with existing names;
- a setup message in the user's terms when it is misused;
- an example in the documentation.

**4. Diagnostics first.** opal's tools help analysts find and diagnose
problems, with a statistically sound model as the goal.

- In every article, vignette and report, data, fits and diagnostics come
  before stock status. Management quantities (biomass, depletion, status
  against reference points) come after them.
- *(Decided 2026-12-31)* Models are judged on their statistical performance
  first: checks and their summaries do not show management quantities, but
  for the value of a parameter at its bound, a diagnostic of the estimate.
  `opal_check()` says how well the chains sampled spawning biomass and
  depletion, not what their values are.
- Bridging analyses and comparisons with other platforms show the management
  quantities alongside, because matching them is the point, and say so. Fits
  and diagnostics still lead.

### Status of outputs

opal outputs, including the blue shark comparison, are for software
evaluation. They are not intended to inform management advice, and
MULTIFAN-CL remains the WCPFC operational platform during the transition.

## 3. Drivers: what each case study needs

Development is case-study driven. Each case study is converted from its
reference platform, usually through an SS3 or MULTIFAN-CL bridge in
opal-sandbox, and the gaps it exposes set requirements. The table lists
requirements only. Results and comparisons are in the case-study write-ups.

| Case study | Reference | What it needs from opal | When |
|---|---|---|---|
| NPO blue shark (ISC) | SS3, annual, one area | Two sexes: sex-specific growth and M, female selectivity as an offset from the male curve, joint sex-by-length compositions, spawning output from females. Within-year timing: spawning and settlement in different months, indices observed mid-year, fishery compositions predicted at mid-year with observation-time lengths (SS3 predicts them from the year's continuous catch, which opal's catch-weighted form reproduces), SS3 hybrid F. Selectivity mirrors, blocks and annual deviations. Floating catchability with extra index SD. An initial fished state tied to an initial catch. MSY reference points. | 2027 Task 4: frozen release before late April |
| SWPO swordfish MSE (P131) | SS3 grid, quarterly | opal as an operating-model engine: two sexes and two areas, with movement and recruitment split by area; quarterly catch events; weight compositions with sample-size multipliers and likelihood parity with SS3; extra index SD; conditional age-at-length; a projection step interface that returns and accepts the population state with parameter draws fixed across calls; observation quantities such as vulnerable biomass by fishery and index at the observation time. | 2027 onward, staged with the pathway |
| South Pacific albacore (SPC) | MULTIFAN-CL, two regions | Regions with movement; the MULTIFAN-CL converter on the new configuration; within-year growth for compositions; seasonal selectivity; conditional age-at-length; an initial population scaled apart from the stock-recruit relationship; composition likelihood options; age-based selectivity. Later, a close-kin (CKMR) likelihood (P100d). | Task 5 (May to August 2027), then the next phase |
| WCPO bigeye (SPC) | MULTIFAN-CL, quarterly, multi-region | Benchmark and regression case; quarterly steps and regions. | Task 5 |
| NPO swordfish (ISC) | SS3, two sexes, four seasons with annual ages | Two sexes (sex-specific growth and M). Seasons with annual ages: spawning and settlement in different seasons, quarterly compositions predicted with each quarter's lengths, weight-at-age that varies by season, catch removed through the season. Selectivity blocks. A recruitment index in numbers at age 0. An initial equilibrium with the initial F applied through the year. | With the sex partition and timing stages |
| Simulated IOTC yellowfin (opal-sandbox) | SS3, quarterly, known truth | Test case for the fishing mortality formulations and catch timing, with simulation self-tests; age-specific growth. | 2027 Task 2 |
| IATTC EPO bigeye | SS3, quarterly ages | 2027: the exploratory assessment model is a Task 2 test case for catch timing and the fishing mortality formulations. Full requirements: ages in quarters on a general time axis, fleet-specific catch weight-at-age, combined age and length selectivity, an initial-equilibrium recruitment offset; two sexes and time-varying selectivity in the risk-analysis models. | Task 2 in 2027; full requirements longer term |
| IOTC yellowfin (production assessment) | SS3, quarterly, four regions | Several regions with age-dependent movement, fleets as areas, a time-varying recruitment split between regions, age-specific growth, cubic-spline selectivity, conditional age-at-length (raised as a priority), tagging data, and catch fitted with a small error. | Longer term |
| Opakapaka | SS3 | Bundled quickstart, golden regression test and simulation self-tests. Must keep reproducing exactly under the legacy preset. | Always |
| Planned | SS3 | Pacific bluefin tuna, NPO albacore, ICCAT bigeye. | Later |

Because the blue shark requirements are shared across WCPFC's SS3-based
assessments, meeting them also covers most of what the WCPFC shark and
billfish assessments and NPO albacore need.

## 4. Where opal is today

The first version of opal was ported by Darcy Webber from his package sbt
(quantifish/sbt).

As of 0.2.3, opal's engine models one population vector over age, on a
year-by-season layout. Catch is removed at the start of each season through
harvest rates solved from the observed catch. Biology is evaluated at one time
in the step. Each fishery's selectivity is length-based or age-based, in one
of three forms (logistic, double normal, double Richards), or fixed at age.
Growth is chosen by name (von Bertalanffy, Richards, growth cessation).
Likelihoods cover CPUE indices, length compositions and weight compositions.
The portable object workflow (`opal_obj()`, `opal_fit()`, `opal_mcmc()`,
`opal_project()`, `opal_save()`, `opal_read()`) and the scientific model
contract (`opal_model_contract_v6`) are in place.

On `dev`, stage 1a adds the new interface on the same engine:
`opal_data()`, `opal_config()` with its tables and verbs, `opal_setup()`,
data-driven defaults and options named with strings. The population model and the
likelihoods of the new engine (stage 1b, #299 and #300) are there too, but no fit
uses them before #301.

The structural limits that block the case studies are the fixed time step,
the single approach to fishing mortality, and the absence of sex and spatial
partitions. Every later feature depends on these, which is why they come
first.

## 5. Target architecture

The target design rests on five concepts: **state**, **time**,
**operators**, **mappings**, and **versions plus a map**. A generic model
loop applies a small number of operator types to a population array, and
mappings built in R say when each operator applies, to which partitions,
and with which parameters. Most users never see these concepts: they
describe their fishery in its own terms through a configuration object.

Design goals: readable and modular code; fast in RTMB (no
parameter-dependent branching, fixed iteration counts, precomputation in R,
no large copied arrays); state-space capable; easy to use; backwards
compatible through a legacy preset; and not a copy of SS3.

### 5.1 State

The population is an array N[age, p]. Age is always present. The second
axis, p, is one flat partition axis over the rows of a partition table
(sex, area, growth morph, natal origin; each optional). It has length one in
current models. Age classes are measured in model steps, so a quarterly model
has four age classes per year of life. *(Proposed, #360)* The age of the first
class becomes a setting, 0 or one step (default one step, as today), because
annual SS3 models recruit at age 0.

The working state has no time dimension: it is the numbers at age of one
step. The numbers-at-age history is built on request after the fit, in plain
R (sandbox prototypes, December 2026: the tape and run time are identical for
the flat, separate-axis and age-only layouts, and keeping time out of the
state builds faster).

*(Proposed, #296.)* The working state has a slot for a per-step random effect,
which deterministic models leave empty. In a state-space model the history of
numbers at age is the random effect: it lives in the parameter vector, and
each state operator reads one step of it, so both modes use the same
operators.

### 5.2 Time: steps and events

- Time is indexed by steps with a **constant step length** dt. A calendar
  table maps each step to year and season.
- Within each step, a precomputed **event schedule** places processes at
  fractions f in [0, 1): settlement, catch removals, observations, spawning
  and end-of-step transitions. Natural mortality applies over each gap
  between events.
- Event fractions are exact: a data row's default is the midpoint of its
  month (annual data: mid-year; a season: the midpoint of its months), as a
  fraction of dt. The timing table holds the fractions used, so any default
  can be overridden. The calendar has `year_start_month` (default 1); a model
  year is named by the year it ends in.
- A fraction of 1 is allowed for spawning, settlement and movement only, and
  means the step boundary after ageing (the legacy preset needs it: spawning
  output for the next year before its recruits enter). All other fractions are
  in [0, 1).
- Events at the same fraction are simultaneous. The order across kinds is
  settlement, records, catch, then end-of-step transitions.
- Fractions carry all within-step timing. An annual shark model and a
  quarterly tuna model use the same machinery with a different dt and
  schedule. Annual dynamics with sub-annual events avoid the structurally
  empty age classes of a quarterly model with annual recruitment.

### 5.3 Operators

| Type | Effect on N | Processes |
|---|---|---|
| Inflow | adds fish | settlement of recruits, distributed across the partitions they enter |
| Survival | elementwise; fish stay in their partition | natural mortality over each gap; catch removal |
| Record | reads N, no change | observations, spawning output, reporting |
| Transition | moves fish between partitions | ageing every step, movement, any morph or sex transitions |

A transition acts on one dimension and may vary by others. Each uses the
cheapest correct implementation: an index shift for ageing, products along
one dimension of N. Movement is an atomic matrix product per group of
partitions, or scalar sums where it varies by age (sandbox prototypes,
December 2026: movement is 1-4% of the tape, and atomic products per age are
the one slow form).

The loop must serve three things from stage 1b (project lead, 2026-12-20):
selectivity that varies by time step, continuous F as well as instantaneous
removals, and the unfished trajectory, which stays on the tape. Until later
stages `"harvest_rate"` is the only catch method a user can choose (#299).

*(Proposed, #296; each rule comes from a failure or a measurement in the
engine study.)*

- A removal is either instantaneous (a pulse) or owns the interval to its end
  fraction (continuous F). A removal that owns an interval applies that
  interval's natural mortality, and the loop applies no separate survival
  over it. The unfished numbers always take the survival step.
- The state at the end of the last step is an explicit record, which reports
  and projections read.
- A record's prediction reads the state of its own step only, with no
  normalisation across observations. This row-local form is the definition.
  Batched forms (one product per fleet) are optimisations of it for
  deterministic states, tested equal to it.

### 5.4 Mappings

Mappings are data, built in R before the model is taped.

- **Spawning contribution map W.** How much each partition contributes to
  each spawning pool at a spawning event, from maturity, fecundity and
  weight at the spawning fraction. Default: one pool, mature females.
- **Spawning-to-settlement link L.** The share of each pool's output that
  settles at a given step and fraction, and the partitions it settles into.
  It covers protracted tuna spawning, a shark's single settlement months
  after spawning, and today's timing (recruits enter at the start of the
  year, from that year's spawning biomass). L can cross step and year
  boundaries.
- **Recruitment-deviation map** (#361, stage 1b). A map from the configuration
  says which deviation each settlement event uses, so deviations can be per
  step, per year or per event. A deviation is indexed by its spawning step.
  The bias adjustment of each event is computed from the map, and is 0 for a
  deviation fixed at 0 (section 5.6). *(Proposed, #361)* The deviations are a
  linear map (`rdev = M z`) of a shorter or equal vector of deviations, with M
  built in R and a density on z. Per step, M is the identity; per year and per
  event it is an indicator matrix. Tied deviations share a column. *(Proposed,
  #361)* A fixed deviation keeps its column, so that its value stands in one
  place, the parameter list; under the default preset it is not in the density.
  The full bias adjustment is then `b = diag(M M')`, in recruits `exp(rdev -
  0.5 b sigma_R^2)`: 1 for every
  estimated row of the choices above. A fixed deviation follows section 5.6.
  Smooth bases would be further choices of M, for which b need not be 1. In a
  state-space model whose random effects are the numbers at age (section 11)
  the recruits are random states and the map is not used.

### 5.5 Versions plus a map

Every quantity that can vary (selectivity, catchability, growth, natural
mortality, movement, recruitment deviations, recruitment distribution) uses
one mechanism. opal estimates a set of **versions**, and a **map** says
which version applies to each fishery or index at each event, optionally by
partition. Time-invariant, mirrors, blocks, seasons, annual deviations and
partition-specific values are all patterns of the same map.

Internally the helper is a linear predictor:
parameter = link⁻¹(base + Xβ + ε), with X a design matrix built in R and ε
a deviation term. Discrete versions are indicator columns of X.

This form is also how environmental linkage enters:

- **Covariates** are numeric columns of X, from a covariate table in
  calendar time.
- **The deviation term ε is pluggable.** It can be independent, a random
  walk, AR(1), or a structured model supplied from outside, such as a
  dynamic structural equation model (DSEM) that links deviations in several
  processes (recruitment, catchability, movement) to each other and to
  environmental series. The plug-in supplies the joint density of ε. The
  engine only sees the deviations.

So covariates and DSEM add to the helper. They do not change the engine.

A fishery fishes in one area. By default it has one selectivity at length
for all partitions there, sexes and growth morphs alike: what a gear takes
depends on the size of a fish. On request it has different curves at length
for any grouping of the partitions, and opal says so in a message.
Selectivity at age may differ between partitions, by fishery.

Selectivity has two components, length-based and age-based, each with its
own form, versions and map. Either can be "none". When both are active they
multiply, within each partition, as in SS3, and predicted catch is computed on the age-by-length
grid. Only the selectivity and biology version pairs that some event uses
are computed, from a list built once in R.

### 5.6 Processes

**Catch.** How catch enters the model is a setting, `catch_method`, and is
deliberately open. Changing it changes nothing the user has set (invariant 7), so
it can be used as a sensitivity. Methods:

- `"continuous"`: continuous F through the Baranov catch equation, solved to
  the catch with a fixed number of Newton steps (planned: 3; section 11), like
  SS3's hybrid method (the planned default). A smooth cap on F and a catch
  penalty handle infeasible catch; the cap is meant to be inactive where the
  catch can be taken. Under NUTS the solved catch was exact at every draw
  (sandbox MCMC test, December 2026). Where catch intervals within a step
  differ, F is piecewise constant (Baranov per catch interval);
- `"pope"`: catch removed as pulses. By default one pulse per fishery and
  step, at the catch-weighted month of its catch. Monthly pulses are an
  option, but a different within-step model, not a closer approximation of
  continuous F (sandbox prototypes, December 2026: Pope does not converge to
  Baranov as pulses are added). Its smooth harvest-rate cap keeps the
  objective finite but on its own lets catch go untaken at no cost, so unmet
  catch is reported. *(Proposed)* It carries the same penalty for infeasible
  catch as the other methods, settled at stage 6;
- `"harvest_rate"`: today's exploitation rate (harvest fraction) solved from
  catch, used by the legacy preset.

These are meant to match the catch exactly where it can be taken; the
harvest-rate cap limits the largest harvest rate at age, so it does not bind
while every age keeps enough survivors.

Where it cannot, 0.2.x adds a penalty but does not use the capped harvest
rate, so numbers at age can go negative and the objective can be NaN. Stage 1b
replaces this with a cap whose value is used, at a cost of at most about 5% of
the tape (#351): numbers stay non-negative, and the objective and its gradient
stay finite. For `"harvest_rate"` the cap is one factor per
removal event that scales every fishery's rate, so that the largest harvest
rate at age stays below 1; it reads that event's numbers only. In the engine
study it left the objective identical where it did not bind. Where it binds it
scales every age. How sharply it acts and the scale of its penalty
are open (section 11). Catch that is not taken is reported by fleet and step.

Separately:

- catch can be fitted with a likelihood (catch with error) rather than
  matched exactly;
- longer term, F can be estimated directly, or from effort, catchability and
  effort deviations, so the dynamics need not be catch-conditioned. This is a
  separate model, not a catch method. Its priors must leave stock size to
  the data: a hierarchical prior on log F around a fleet mean moved
  depletion by about 20% in the sandbox MCMC test.

**Observations.**

- Each index and composition is a record event at its own fraction.
- By default a composition is a snapshot: selectivity times numbers at the
  observation time, with the lengths at that time.
- Where a composition covers several pulses, or under continuous F, the
  default is catch-weighted. The choice is per fishery.
- A catch-weighted composition uses the lengths at the observation time by
  default. The option is each pulse's catch converted at its own time.
- An index is one series by default. Seasonal catchability and seasonal
  series are options.
- Catchability can be analytic (floating), with setup reporting
  incompatible combinations.

**Biology.**

- Length-at-age, its SD, the probability of length at age, weight, maturity
  and length-based selectivity are bundled into **biology versions**: one per
  distinct event fraction, partition group and growth version, up to the
  interpolation switch, then one per grid point (section 5.8).
- **Catch weight is derived** from each fishery's catch on the
  age-by-length grid at the time of removal.
- The plus group's mean length is the numbers-weighted mean over the ages it
  accumulates.

**Spawning and recruitment.**

- Spawning output is a record event, W applied to N.
- Each pool has its own stock-recruit function, with parameters shareable
  through versions.
- The lognormal bias adjustment b of recruitment depends on how the deviations
  are estimated. Deviations integrated out (Laplace) or sampled (MCMC) need
  the full adjustment, b = 1. For deviations estimated as penalised fixed
  effects, `b = 1 - SE(rdev)^2 / sigma_R^2` from a first fit (Methot and
  Taylor 2011); an opt-in helper computes it (#359, 0.2.4). A deviation fixed
  at 0 has b = 0. One fixed at another value keeps the b it came with, and a
  profile over a deviation does not change its b, so fixing a deviation at its
  own estimate leaves recruitment unchanged. The initial-age deviations follow
  the same rule;
  in 0.2.x their adjustment stays off (b = 0) unless values are supplied, and
  opal says so when they are estimated without any (#358). From 0.2.4
  opal warns when a random-effect or MCMC fit has b below 1, no values for the
  initial ages, or b above 1/m for a deviation that m steps or ages share
  (#359); the reset
  to b = 1 comes with contract v7 (#361). *(Proposed, #296)* Draws from MCMC
  keep the adjustment they were sampled with, and every quantity computed from
  them uses it, also when the fit they started from was penalised. A ramp
  carried in from another
  platform is a correction for penalised fits only.
- The objective is not changed for an estimated `sigma_r`. A penalised fit
  that estimates it gets a value far too low, because the estimated deviations
  vary less than recruitment does, and opal says so (#377).
  `opal_tune_sigma_r()` finds the value between refits, from the relation of
  Methot and Taylor (2011), which r4ss reports, or with the weighting of Stock
  Synthesis (Methot and Wetzel 2013), and returns a fit with it fixed.
  When the data do not determine `sigma_r` it stops with an error and returns no
  value (decided 2026-12-30, #377).
- L turns each pool's output into recruits, which enter as an inflow,
  distributed across sex, area and morph.
- Single stocks, spawning by area, meta-populations, natal homing (a
  natal-origin dimension) and sex ratio at age without a sex dimension are
  all special cases of W and L.

**Transitions.** Ageing is a shift with a plus group at the end of every
step. Movement is a matrix over areas, applied at its own events, varying
by age, sex or season through versions. Growth morphs are assigned at
settlement.

**Initial state.**

- The initial equilibrium runs one cycle of the schedule, including L.
- Options, which can be combined:
  - initial-equilibrium catch as data;
  - solving the initial harvest rate from an initial catch;
  - estimating initial depletion directly;
  - spin-up from unfished under an assumed catch history;
  - an initial recruitment offset with its own prior.
- The selectivity applied to the initial catch is a chosen version.

**Process error and random effects.**

- State-space estimation is a design requirement: the framework supports
  it from the start, although research-track development of it is not part
  of the 2027 work plan.
- Process error enters through recruitment deviations, deviations on any
  versioned quantity, and survival process error on numbers at age.
- Each can be a random effect integrated out by the Laplace approximation,
  or a penalised fixed effect, on the same model.
- In a phased fit, random effects can be free in the earlier phases as
  penalised fixed effects, with their hyperparameters held, and are integrated
  out in the last phase, whose inner optimisation starts from the phase before
  (#281, stage 1b).
- Today, a refit starts its inner optimisation from the configured random
  effects (#261), and the random-effect start check runs only when an unfitted
  object is first built (#267).

**Priors and bounds.**

- A prior is evaluated on the estimation scale of its parameter, with no
  Jacobian. For selectivity its centre is given in natural units.
- Bounds are a device of the optimiser, not part of the model. Today
  `opal_mcmc()` passes them to the sampler. It will sample without them
  (#365): every sampled parameter will need a proper prior, the share of draws
  outside the fit's bounds will be reported, and a bound will apply only where
  it is declared as part of a prior. This follows the harvest-rate cap,
  because unbounded draws can reach infeasible catch. *(Proposed, #365)* The cap
  is not enough. A parameter with natural limits first needs a scale that keeps
  to them: steepness is estimated as a log, so unbounded draws can fall
  outside 0.2 to 1, where the stock-recruit curve gives negative recruitment or
  none. Functional forms must be
  finite over the whole range of their parameters, which the double normal is
  not when its peak falls on the first length.
- opal will draw from the priors, push the draws through the dynamics (B0,
  depletion, MSY, and the share of draws in which catch exceeds the stock)
  and simulate observations from them, so that priors are checked before
  sampling and compared with the posterior after it (#366).

**Tagging (later).**

- Each release group is a small separate array over age and area, not a
  dimension of N, and reuses the same operators:
  - release is an inflow;
  - survival applies M, F, tag loss and tag-induced mortality;
  - movement uses the same transitions;
  - recaptures are record events scaled by reporting rates, which are
    versioned by fishery.
- Mixing periods are a version map on each group.
- Releases and recaptures would be two further `opal_data()` tables.

### 5.7 Data, configuration and outputs

**Data hold observations only, in calendar time.** `opal_data()` builds and
validates long tables with no model indices:

| Table | Key columns |
|---|---|
| catch | fishery, year, month (or season, or NA for annual), value, units |
| indices | index, year, month (or season), value, CV |
| compositions | fishery or index, year, month (or season), bin_lower, bin_upper, count |
| fleets | fishery or index, type, units, labels |
| covariates (planned) | covariate, year, month (or season), value |

`year` is the integer calendar year and within-year timing is a month or a
season, never a model step or a fractional year. The same data object works
for any dt. Season-only data take a stated season-to-month table.

**Everything else is configuration.** `opal_config(data, dt, catch_method,
...)` creates default configuration tables from the data. A small set of verbs edits them,
and anyone can also edit them directly, because both act on the same object.

The verbs:

- `timing()`
- `recruitment()`
- `vary(quantity, ..., by)`, where `by` is `by_blocks()`, `by_seasons()`,
  `by_devs()`, `by_mirror()` or `by_partitions()`
- `form()`, for the functional form of a quantity
- `parameter_values()`, for start values, bounds, phases and whether a
  parameter is estimated
- `setting()`, for settings
- `process_error()`
- `initial_state()`
- `partition()` and `move()`
- `spawning()`
- `weights()`, for likelihood weights and sample-size divisors (the
  likelihood table)
- `priors()`, for priors and their weights (the parameters table)

`opal_config(data, preset = "legacy")` reproduces today's opal exactly.

The verbs are wrappers over the tables (section 2, principle 1). The tables
are the supported level for power users and converters. The arrays that
`opal_setup()` builds are internal.

Editable tables, indexed by step:

| Table | One row per |
|---|---|
| calendar | step |
| timing | catch, observation or process timing |
| versions | version of a quantity |
| version_map | quantity × target × step × partition group |
| recruitment | entry of L |
| spawning | partition group × pool (W) |
| likelihood | data component × target × partition group (lambdas; `var_adjust`, which divides the sample size, where SS3's multiplies it) |
| parameters | parameter (init, bounds, estimate, prior, prior lambda) |

**The layers above the configuration.**

- **Setup.** `opal_setup(cfg)` validates the configuration in plain R,
  rebuilds the derived tables (event order, biology versions,
  selectivity-biology pairs), and builds the arrays, the RTMB map, bounds and
  priors. It reports problems in the user's terms. (The derived tables come
  with stage 1b, #298.)
- **Inspection.** `summary()` and `plot_mappings()` show exactly what will
  run.
- **Outputs.** `get_ssb()`, `get_numbers()`, `get_catch()`, `get_f()`,
  `get_recruitment()` and `get_selectivity()` return long `data.frame`s in
  calendar terms. Each applies the right aggregation rule for its kind of
  quantity:

  | Kind | Rule |
  |---|---|
  | Flows | summed |
  | Stocks | value at a stated time |
  | Spawning output | value at the spawning events |
  | Rates | annual equivalents |
  | Age curves | grouped to ages in years |

Reported (ADREPORTed) quantities are a configuration entry. The default is
opal 0.2.0's four series; per-partition recruitment and numbers are opt-in.
On IO yellowfin `sdreport` costs a fixed re-tape of 10-17 s plus about 2 ms per
reported value (sandbox prototype, December 2026). Quantities can also be
added after a fit: opal rebuilds the model with them at the stored optimum,
without re-optimising, and refuses if anything else in the configuration has
changed (#303, stage 1b). The full history and its uncertainty
come from parameter draws, rebuilt in plain R (about 0.4 s per draw).

Converters (SS3 and MULTIFAN-CL to opal) write `opal_data()` and the
configuration tables directly. A saved model is its configuration tables.
The tables record their own format in the `config_format` setting, which
changes separately from the scientific model contract. *(Proposed, #301, stage
1b; on the new engine)* A fitted object holds its configuration tables, and its identity includes
them.

### 5.8 Code structure

The model loop walks each step's precomputed event list and dispatches by
operator type. Guidelines, applied with principle 2 in section 2 (readable
by default, optimised where measured):

- Precompute in R everything that does not depend on parameters.
- Index versions; do not copy them.
- Specialise transitions.
- Use atomic products for the age-length key (batched per version and sex)
  and for the Newton Jacobian; scalar Newton-Jacobian products cost
  about 3.5 times the gradient time and 6 times the tape of the atomic form
  (sandbox prototypes, December 2026).
- Biology on a monthly grid, interpolated, is the switch for models whose
  exact event fractions would give many biology versions: month midpoints plus
  the step start and end, with events kept exact. Setup applies it, with a
  message, above 12·dt + 2 versions (14 annual, 5 quarterly); the grid spacing
  and the switch are settings.
- Use fixed iteration counts for every solver.
- No parameter-dependent branching.
- Report large arrays only when asked.
- Engine code meets the stricter readability standard of principle 2.
- One registry entry per functional form (quantity, name, parameters and
  their number, defaults, estimated slots, bounds, engine function, stage and
  options) serves the verbs, setup, the data-driven defaults, the engine and
  the documentation (#297). The number of parameters of a form comes from its
  entry and may depend on its options, such as the number of spline knots. The
  engine takes parameter vectors of any length per version.
- Each likelihood is one function, used for fitting, simulation and
  one-step-ahead residuals. RTMB marks fitted, simulated and residual data
  differently, so the function can tell which it is doing. A shortcut that is
  exact for the objective, such as skipping the zero-count cells of the
  Dirichlet-multinomial (#364), is a branch of that function used for fitting only: simulation and
  residuals use every observation cell. What may differ between the uses is the
  data, such as whole counts for residuals, not the code.
- *(Proposed, #296.)* Constants derived from the parameter map are recomputed
  whenever the map changes. Tape-lean outputs are a taping mode of the loop:
  while taping it keeps what the objective and the reported series need, and
  the full arrays come from the numeric pass. The loop takes its schedule from
  setup and reads no global options.

## 6. Invariants

Every pull request keeps these. A change that cannot is a design decision
for the project lead, not an implementation detail.

1. **AD safety.** Code that receives AD values follows the patterns in
   `copilot-instructions.md`. `obj$fn(obj$par)` stays finite.
2. **The tape has a fixed structure.** No branching on parameter values;
   choices of form, timing and version are resolved in R before taping.
   Every solver uses a fixed iteration count.
3. **Mappings are data,** built in R and testable without AD.
4. **The legacy preset reproduces opal 0.2.0 exactly,** except for changes
   made under the numerical-change protocol. The golden Opakapaka test is
   the check. *(Proposed, #307)* Exactness is checked on the reported
   quantities as well as on the objective and gradient: spawning biomass, the
   unfished trajectory, both depletions, recruitment, predicted catch and
   their ADREPORT values.
5. **Numerical changes follow the protocol** in `CONTRIBUTING.md`, including
   a bump of the scientific model contract. Saved fits from earlier contracts
   are detected and rebuilt, never silently reinterpreted.
6. **The objective equals the sum of the reported weighted likelihood,
   prior and penalty terms,** within tolerance, for every bundled model.
7. **The catch method is a setting.** Changing it changes nothing else in
   the configuration: default removal times and composition forms follow from
   the method and are worked out by setup, and what the user has set stays
   *(the defaults: proposed, #298)*. Catch is treated consistently with catch weight and
   compositions under every method.
8. **Data are observations in calendar time.** Model indices, structure and
   fixed inputs belong in the configuration, not the data.
9. **Options are named with strings, not integer codes,** and are resolved
   once in setup. Existing integer codes, such as selectivity types, are
   replaced during the interface work (stage 1a); new code adds none.
10. **Wrappers only write configuration tables.** Anything a wrapper does
    can be done by editing the tables, and no setting is reachable only
    through a wrapper.
11. **One survivorship calculation** serves the initial state, the unfished
    state, reference points and projections, so equilibria match the
    dynamics.
12. **Documentation is factual.** State limitations and known differences
    from SS3 and MULTIFAN-CL directly.
13. **Every model can simulate its observations and give one-step-ahead
    residuals.** No optimisation, likelihood form or estimation mode may
    remove either. Both use the function that fits the model (section 5.8), with
    every observation, and are tested. (Known gaps, for #363: `simulate()` ignores
    lambdas, and fails when random deviations have a prior.)

## 7. Keep general: the forward-compatibility checklist

These dimensions and interfaces are planned. A change must not hard-code
them away, even if the feature it serves does not need them yet. Reviewers
report a conflict here as a design question.

**Population structure**

- No hard-coded single sex, area, season or growth morph. The state
  carries a partition axis from the start (section 5.1), of length one where
  a partition is not used.
- Every curve (growth, natural mortality, weight, selectivity, ...) belongs
  to a partition, and code that reads one does not take that of the first
  partition for all. A sample names the partitions that it covers.
- A public table or report of a value at age or at length has the partition
  columns (`partition`, `sex`, `area`, `morph`) from its first version.
- Any number of areas, not two. Movement can vary by age, sex and season,
  and can be applied at the end of a step or at an event.
- Recruitment can be distributed across areas with a split that varies over
  time.
- Spawning pools can be more than one, and a natal-origin dimension can be
  added.

**Time**

- dt is a setting, not 1. Nothing assumes annual steps or one season.
- Processes can occur at any fraction of a step. Nothing assumes
  start-of-step catch, biology or observation.
- Recruitment deviations can be per event or per year.

**Catch**

- Nothing outside the catch calculation assumes a particular catch method.
- Nothing assumes catch is matched exactly or that F is solved from catch:
  catch may enter through a likelihood, and F may later be estimated
  directly or from effort.

**Varying quantities**

- Any quantity that may vary goes through versions plus a map, not a
  bespoke time-varying array.
- Selectivity keeps a length component and an age component.
- Room for new named forms, such as cubic-spline selectivity and
  user-registered forms, without integer codes. No form is limited to a fixed
  number of parameters.
- The deviation term of versions plus a map stays pluggable: deviations are
  passed to a density, not penalised inline. Deviations in different
  processes stay addressable together, so a DSEM can model them jointly.
  Nothing should assume deviations are independent, or that each process's
  deviations are penalised separately.

**Data types to leave room for**

These are extendable: each is added later as a new `opal_data()` table, with
a contract bump. v7 reserves only the partitions (section 8.2).

- Conditional age-at-length data.
- Tag releases and recaptures.
- Genetic samples for close-kin likelihoods.
- Environmental covariates in calendar time.
- Generalised size compositions on their own bins, with sample-size
  adjustments.

**Interfaces**

- Projections can advance one step or year at a time from a supplied
  population state, with parameter draws fixed across calls, for
  closed-loop MSE.
- Outputs can report vulnerable biomass by fishery and index at the
  observation time.
- The joint negative log-likelihood stays a pure function of one parameter
  vector, with a standard `random` argument and no state kept between
  evaluations, so that other Laplace implementations can wrap an opal object.
- Return shapes and table layouts are a public interface. Planned
  partitions must fit them without a breaking change.
- Converters write the configuration tables, so a configuration feature
  that cannot be written as table rows is a problem.

## 8. Roadmap

### 8.1 Implementation stages

The data refactor is split from the engine rewrite, with a temporary adapter
between them, so there is a working, regression-tested model at every stage.

| Stage | Content | Key tests | Main drivers |
|---|---|---|---|
| 1a | Interface and configuration on today's engine: `opal_data()`, `opal_config()`, the calendar, the editable tables, the verbs, `opal_setup()` validation, `opal_from_legacy(data, calendar)`, and a temporary adapter to today's data list; current engine unchanged | Golden tests match exactly; the adapter's data list is identical to the original for every bundled model; every documented setup message is triggered by a test; verbs and direct edits give identical tables; the sandbox case studies replicate through the new interface (#320, closes the stage) | All |
| 1b | New engine: the event-walk loop in operator form over a schedule built by setup, with the state carrying a partition axis (section 5.1); a harvest-rate cap that caps (#351); likelihoods indexed by observation event, with one function per likelihood for fitting, simulation and residuals and empty bins of the Dirichlet-multinomial skipped when fitting (#364) and the composition floor in proportion units (#352); the form registry (#297); the recruitment deviation map, per step and per year, with bias adjustment by estimation mode (#361), and a window for poorly informed deviations at the ends of the series (#362); the age of the first age class (#360); phased random effects (#281); the fitted object holding its configuration *(proposed, #301)*; simulation at the interface (`opal_simulate()`, #363); uncentred catchability (#302) and the reported quantities as a table (#303); seasonal models and fixed selectivity at age through `opal_from_legacy()` (#308); the 0.2.0 engine and the adapter removed, contract v7 and the rebuild of v6 fits (#309, from stage 4); projections, `get_*()` outputs, plots and diagnostics ported at 0.2.0's scope (#310 to #312, from stages 2 and 3); setup hardening (#316), Newton steps for random-effect fits (#314) and a setting for the tails of length at age (#304) | Golden tests match under the legacy preset, on reported quantities as well as the objective *(proposed, #307)*; equality with opal 0.2.1 run from a separate library (#307); each optimised form equals its plain form; one-step-ahead residuals and simulated data equal 0.2.1's except for the changes decided on 2026-12-22 (section 9; #309); a quarterly model with dt = 1/4 equals 0.2.0 running quarters as model years. Before the 0.2.0 engine goes, IO yellowfin is fitted on it with penalised, Laplace and MCMC recruitment deviations, as the reference for random effects (#340) | All |
| 2 | Projections beyond 0.2.0's scope (ported in stage 1b): future catch, recruitment and selectivity in calendar terms | Projection comparisons against SS3 forecasts | Blue shark, swordfish MSE |
| 3 | Inspection and further outputs: `summary()`, `plot_mappings()`, fishing mortality output options (the `get_*()` functions and the plots rebuilt on them move to stage 1b) | Annual outputs from a quarterly model match an equivalent annual model | All |
| 4 | Converters writing `opal_data()` and configuration tables (the bump to `opal_model_contract_v7`, the rebuild path for saved fits and the regenerated bundled data move to stage 1b, #309, with their key test: saved v6 fits are detected and rebuilt, with changes reported) | | All |
| 5 | The versions-plus-map helper as a linear predictor, first for biology versions by event fraction and for selectivity (blocks, deviations, mirrors) | Selectivity blocks reproduce a fleet split exactly | All |
| 6 | Catch pulses and observations at fractions | The Pope pulse settings track Baranov catch (indices and compositions closely, SSB within the prototype tolerance) with biology at each pulse's time on the simulated IOTC yellowfin case and the IATTC EPO bigeye exploratory model | All |
| 7 | L and `get_survivorship()` (the deviation map moves to stage 1b, #361). With spawning within the step, fish that recruited in the same step do not count, as in stage 1b (section 9; to be confirmed then) | An annual model with quarterly events agrees with a quarterly-step model when recruitment is annual | All |
| 8 | Catchability, growth and M through the helper | | All |
| 9 | Initial state over one cycle | The initial-catch solver reproduces the stated initial catch | Albacore, blue shark |
| 10 | Continuous F (Baranov) as a fully supported catch method | Catch with continuous F matches the converged Baranov catch; compositions from many catch-weighted pulses approach it; switching method changes nothing else | Blue shark, albacore, IOTC yellowfin |
| 11a | Sex partition | A sex-structured case study replicates SS3 | Blue shark, swordfish |
| 11b | Areas and movement | Parameters recovered in simulation; one region reproduces single-region results | Swordfish, albacore, WCPO bigeye, IOTC yellowfin |

Progress (2026-12-11): stage 1a has started. Merged to `dev`: `opal_data()`
(#254), `plot.opal_data()` (#257) and named units with `opal_units()` (#258).
Remaining: #239 to #248 (CONFIG-SPEC section 11).

Progress (2026-12-12): stage 1a also has the calendar and `opal_config()`
(#239), the parameters and likelihood tables (#240), the structure tables and
the model length grid (#241) and the IO yellowfin long tables (#247). Next:
the legacy adapter (#242), the verbs (#244), data-driven defaults (#246),
setup (#243), string names (#245) and the vignette (#248).

Progress (2026-12-22): #242 to #248 are merged, with the format reservations
(#285), benchmarks of the R-side pipeline (#319), the new bigeye model (#321),
the verb gaps (#336), selectivity in natural units (#337) and plots for
configured models (#342), the outputs follow-up to #337 and the attach retry
(#350). Remaining in stage 1a: setup and start messages (#347), fit outputs by
name (#348) and the acceptance of the case-study replication (#320). The
stage 1b specification has started (#296).

Progress (2026-12-28): stage 1a is complete, with the replication of the case
studies accepted (#320), and out as the pre-release 0.2.9001. In stage 1b the
specification (#296), the form registry (#297), the engine's tables (#298), the
population model (#299), the likelihoods (#300), selectivity by length within an
age (#417) and the reference harness (#307) are merged. Next: the object and the
fits (#301).

### 8.2 Requirements outside the stages

| Item | Needed by | Timing |
|---|---|---|
| Female selectivity as an offset from the male curve | Blue shark | With 11a |
| Joint sex-by-length compositions | Blue shark | With 11a |
| Initial-equilibrium catch as data | Blue shark | Stage 9; fixed initial F as a workaround until then |
| Weight-composition likelihood parity with SS3, with sample-size adjustments | Swordfish | Early, ahead of the swordfish fits |
| Extra standard deviation on indices | Blue shark, swordfish | In opal 0.2.0; with analytic catchability at stage 8 |
| Conditional age-at-length data | Swordfish, albacore, IOTC yellowfin | After the April release; added later with a contract bump, not reserved in v7 |
| Catch fitted with a likelihood (catch with error) as an alternative to matching it exactly | IOTC yellowfin; sensitivities | After April |
| Estimated fishing mortality, directly or from effort, catchability and effort deviations, so dynamics need not be catch-conditioned, with priors on F that do not inform stock size | Longer term | Longer term |
| Closed-loop projection step interface | Swordfish MSE | Designed into stage 2, built with the MSE project |
| Export to an openMSE (MSEtool) operating model | Desirable, not required | Longer term; approach open |
| Discards with retention curves (selectivity times retention, as two versioned components) | Swordfish and longline fleets; SS3 habit | After April, with a contract bump for the data tables |
| Age compositions with ageing error | Case studies with otolith data | After April, with a contract bump (as conditional age-at-length) |
| Composition likelihood options (the linear Dirichlet-multinomial, tail pooling, estimated SD of length-at-age; the saturating Dirichlet-multinomial is already the default) | Albacore | After April |
| Initial population scaled apart from the stock-recruit relationship | Albacore, EPO bigeye | With stage 9 |
| Cubic-spline selectivity, with any number of knots (#305) | Blue shark, IOTC yellowfin | After April; not in stage 1b. The place for knots is reserved in the tables |
| Analytic (profiled-out) catchability | Reserved in the tables | Stage 8 |
| Combined age and length selectivity | Albacore, IOTC yellowfin, EPO bigeye | With stage 5 (the two-component design). Selectivity at length alone keeps its curve within an age from stage 1b on (2026-12-26, ENGINE-SPEC R58) |
| Forms that users add: register one from a script, contribute it as a second step; tutorial "Add your own form" for people and agents, with a table of what an entry holds (#384) | Research; forms opal does not have | Selectivity with the splines of stage 5 (#305); growth and natural mortality with stage 8 |
| MULTIFAN-CL converter on the new configuration | Albacore, WCPO bigeye | With or after stage 4 |
| Tagging data | IOTC yellowfin, WCPO tunas | Design decision first; implementation longer term |
| Close-kin (CKMR) likelihood | Albacore (P100d) | Longer term, after sex, areas, stage 7 and conditional age-at-length |
| Environmental linkage: covariates in the versions-plus-map helper, and a DSEM plug-in for its deviation term | Research track | Longer term; needs stage 5 and random effects on deviations. Keep the deviation term pluggable from stage 5 (section 7) |
| MCMC without optimiser bounds, with a proper prior on every sampled parameter (#365) | Bayesian fits | After the harvest-rate cap (#351, stage 1b) and, *(proposed)*, scales that keep to natural limits (section 5.6) |
| Prior sampling, pushforward to derived quantities, prior predictive checks and prior-posterior comparison (#366) | Bayesian fits | After #365; needs simulation with random deviations (#356) and the cap |
| Uncertainty of reference points: draws from the Hessian or MCMC as an alternative to the delta method, and an MSY solver inside the model (feasible in a sandbox prototype) | Management quantities | Later, with the reference-point work |
| A new year of data in an existing configuration, keeping the user's edits *(proposed)* | Every annual assessment update | Stage 4 |
| Reference-point settings (fleet allocation, benchmark years, SPR targets) in the configuration, so that a saved model says how its reference points were defined *(proposed)* | Blue shark, all | With stage 2 |
| Growth given as mean length and SD at age *(proposed)* | MULTIFAN-CL models | Stage 8; name reserved before |
| Francis and McAllister-Ianelli reweighting that writes `var_adjust` *(proposed)* | Models with the multinomial | Stage 3 |
| `opal_tune_sigma_r()`: sigma_R for penalised fits, tuned between refits (#377) | Models without random effects | On the 0.2.0 engine, before #361 *(proposed)*; deviations shared by steps with #361, stage 1b |
| Composition sample rules: a minimum sample size, and tail compression as in Stock Synthesis *(proposed)* | Parity with SS3 and MULTIFAN-CL | After April |
| Stock-recruit forms beyond Beverton-Holt *(proposed)* | Sensitivities | Longer term |
| Recruitment by penalised polynomials, as in MULTIFAN-CL *(proposed)*. The engine study found that it fits fast but follows recruitment less well | Replicating MULTIFAN-CL models | With the MULTIFAN-CL converter, or dropped then |
| Configuration, setup and fitting code easier to read, without a change in behaviour (#378) | Contributors | After stage 1b |
| Article: annual steps with monthly catch against monthly steps (dt = 1/12) on the same data | Shows what the within-step timing rules change | With stage 6 or 10 |

### 8.3 Schedule

**Committed (2027 work plan):**

The work plan does not schedule the interface and configuration work
(stage 1a), which has to come first, from December 2026 to mid-January 2027.
The new engine (stage 1b) follows, to the end of February. That compresses the
window the work plan gives the time-step refactor.

| Period | Work |
|---|---|
| January to February 2027 | Time-step refactor; fishing mortality formulations |
| February to March 2027 | Sex partition |
| March to April 2027 | Regional partition and movement |
| Before the last week of April 2027 | Release frozen for the ISC SHARKWG assessment meeting |
| March to August 2027 | Blue shark comparison: configuration, side-by-side runs at the April meeting, update to the adopted base case after the ISC plenary (mid-June), report to SC23 |
| May to August 2027 | WCPFC evaluation with SPC |
| Mid-August 2027 | SC23 working paper and proposed next-phase workplan |

The work plan itself allows the regional partition to finish after April,
because the blue shark model does not need it.

**Sequencing (the rows to the end of February are agreed, the dates on
2026-12-22; the rest is proposed).** The case-study requirements in
section 3 suggest an order that puts what the blue shark comparison needs
first and generalises after April:

| Period | Work |
|---|---|
| December | Configuration contract agreed: partition axis, v7 reservations (partitions only) |
| By 31 December 2026 | Maintenance release 0.2.4 (done, 24 December) |
| By 15 January 2027 | Interface and configuration: stage 1a complete (done, 25 December) |
| When stage 1a closes (#320) | Pre-release 0.2.9001 from `dev`, tag `v0.2.9001` (done, 25 December) |
| December to 26 February 2027 | Stage 1b, the new engine: specification from late December, in parallel with maintenance and stage 1a (to 13 January); engine (11 to 29 January); the work around it (25 January to 12 February); removal of the 0.2.0 engine and validation (15 to 26 February) |
| After stage 1b | Release 0.3.0 on `main` |
| March to early April | Stages 5, 6 and 7 at the scope blue shark needs; continuous-F prototype; sex (stages 8 and 11a) with selectivity offsets and sex-by-length compositions; the remaining minimal outputs (stage 3) and converter |
| Mid-to-late April | Blue shark configured to the SS3 inputs; release frozen |
| May to July | Projections (stage 2, in time for the ISC plenary); areas and movement (stage 11b), general enough for IOTC yellowfin |
| June to August | The rest of stages 3 and 4; MULTIFAN-CL converter port |
| July to September | Conditional age-at-length |
| September to November | Composition likelihood options and initial population scaling; continuous F in full (stage 10); stage 9; cubic-spline selectivity |
| 2028 | Tagging, EPO bigeye items, close-kin likelihood, environmental linkage and DSEM |

With stage 1b ending on 26 February, the timing stages and sex have about two
months before the April freeze. That is the main schedule risk. If stage 1b
slips, the window for poorly informed deviations (#362) and the Newton steps
for random-effect fits (#314) move out first.

A continuous-F prototype on the new engine is in the April path, with full
support at stage 10. Continuous F is the planned default catch method (section
9). Until then the default follows what the engine runs: harvest rate from
stage 1a until stage 6, on both engines; Pope from stage 6 (one pulse per
fishery and step at its catch-weighted month, biology at the pulse's time);
continuous F from stage 10. A setup message says so whenever the default is
used. The blue shark comparison sets the continuous-F prototype explicitly, to
match SS3's hybrid F.

## 9. Decisions

| Decision | Reason |
|---|---|
| Ages in steps | Simpler bookkeeping; ageing is a uniform shift each step |
| Constant dt within a model | Ages in steps require it; coarse early periods use spin-up or aggregated catch |
| Within-step events at fractions | One mechanism for seasonal timing in annual and sub-annual models |
| L replaces separate spawning and settlement mappings | Covers tuna, sharks and today's opal with one object |
| Recruitment deviations set by a map | Supports per-event and per-year deviations; brought forward from stage 7 to stage 1b (#361) |
| Data hold observations only, in calendar time | The same data work for any dt |
| One configuration object, edited by verbs or directly | Short scripts for most users, full flexibility for converters, and no round trip between a specification and tables |
| One versions-plus-map helper for all varying quantities, built generically from the start | One way to express time and partition variation, tested on more than one quantity at once |
| The catch method is a setting; continuous F is the planned default | Matches SS3's hybrid method; Pope pulses do not converge to it (sandbox prototypes, December 2026). Three Newton steps match the converged catch to machine precision in the prototype (other models may need more, section 11), and under NUTS they kept the catch exact at every draw, with the lowest cost per effective sample of the methods tested. Harvest rate stays for the legacy preset and Pope stays a setting; catch with error and estimated F are separate models, later. Measured since, in opal: penalised fits cost about 1.5 times the harvest-rate loop's, but a Laplace fit of IO yellowfin did not finish in 45 minutes (section 11) |
| The state is N[age, p], one flat partition axis, with no time dimension (D1) | The representation does not change the tape or run time; time out of the state builds faster, and history is rebuilt on request |
| The v7 contract reserves partitions only: sex, any number of areas, morph, natal origin (D2) | Data tables (conditional age-at-length, covariates, tagging, genetics) are added later, each a contract bump with a rebuild of saved fits |
| Event fractions are exact, with data at month midpoints (D3) | The timing table holds the fractions used. Exact fractions are cheap when few are distinct; above 12·dt + 2 biology versions, biology is interpolated on a monthly grid with events kept exact |
| `year_start_month` defaults to 1; season-only data use equal seasons from January, with a message (D3) | Supports October-September MULTIFAN-CL models; the default is visible and editable |
| Coarser catch is split across steps by month share (equal parts for annual catch), with a message; index and composition rows go to the step holding their midpoint (#239, 2026-12-11); finer catch is one pulse per fishery and step at the catch-weighted month (D3) | Editable in the timing table; monthly pulses are a different within-step model |
| Compositions are snapshots at the observation time, catch-weighted where they cover several pulses or continuous F; simultaneous events, ordered settlement, records, catch, end-of-step (D3) | Per fishery; lengths at the observation time by default |
| Continuous F: prototype by April, full support at stage 10 (D4) | Keeps the April path small; piecewise-constant F covers within-step changes |
| ADREPORT defaults to opal 0.2.0's four series; per-partition series opt-in | Report time is a fixed re-tape plus a small cost per reported value (section 5.7); full history comes from draws |
| Configuration tables use fishery-term units (annual rates and ages in years) from stage 1a; the adapter converts to the engine's scales. Lengths, weights and numbers are in the model's units, declared once by `length_units`, `mass_units` and `count_units` (defaults cm, kg and thousands, so biomass is in tonnes; settings: #239) | Design principle 3; converters and defaults are written once. One set of model units keeps the tables unambiguous (`dev/CONFIG-SPEC.md` sections 5.2 and 5.12) |
| Observations may give named units (`opal_units()`: t, kg, lb, n, 1000s, cm, mm, in), which setup converts to the model's units with a message; `"weight"`, `"numbers"` and bin edges without `bin_units` are in the model's units and are not converted (#255; conversion: #243) | A recorded unit is stated once, in the data, and converted, not assumed from the model's |
| Catch units are required in `opal_data()`, with no default (#255) | A silent default would read tonnes as kilograms or numbers; the unit is part of the observation |
| Rows of one table whose times overlap within a year are an error in catch, indices and compositions: annual with monthly or seasonal, or a month inside a season (#238) | A month covered by two rows has two values, and the data would not say which holds; give each month once per fleet, series or sample and year |
| Validation messages are classed conditions, `opal_<id>` plus `opal_condition`, with ids from the CONFIG-SPEC section 9 catalogue (#238) | Callers and tests catch one message by id, without matching its text |
| Zero catch means no catch (#239) | A zero row and a missing row are the same observation; neither sets the calendar, splits or pulses |
| The model length grid is uniform settings rows, derived from the data's modal bin widths or set by the user; composition samples off the grid are rebinned by fractional overlap by default, strict alignment a setting (#241) | Samples keep their own bins; one rule reproduces 0.2.0's mapping; an explicit-edges table can come later without a layout change |
| Every configuration row records its origin: default, data, preset or user (#240, #241) | Users see what was derived and what they changed |
| Calendar, age and length-grid settings are fixed once the configuration is built; change them by rebuilding with `opal_config()` | Per-step, per-age and per-bin rows depend on them |
| Default priors and bounds: the default preset writes weakly informative priors and bounds (0.2.0's rules, centred on the data-derived start values, #246), visible as table rows and changed with `priors()` and the parameter-values verb (#244); the legacy preset keeps 0.2.0's values | Defaults are visible and editable (principle 3); fits are stable out of the box |
| Index observation terms (creep, extra SD, hyperstability) belong to the index series, not to catchability versions (#240) | Varying q by season does not multiply them |
| Forms, parameter values and settings are set by verbs (`form()` and others, #244) as well as by direct edits | Changing a form replaces dependent parameter rows, which is error-prone by hand |
| Atomic age-length-key and Newton-Jacobian products | Tape 28-68% smaller, gradient time 7-72% lower (sandbox prototypes, December 2026) |
| A legacy preset for today's opal | Exact backwards compatibility without making start-of-step catch the default |
| Length and age selectivity can both be active, multiplicatively | Matches SS3; predicted catch on the age-by-length grid |
| Selectivity at length keeps its curve within an age: the catch has the lengths and weight of the selected fish. Default preset, in stage 1b instead of stage 5; the legacy preset keeps the mean over the age (2026-12-26) | The curve then means what the gear does; Stock Synthesis agrees. South Atlantic albacore and Atlantic bigeye came to its spawning output (29.2 against 29.1 kt; 513 against 511 kt) from 53.5 and 397 kt. The fit does not decide it: better in two of four models, worse in two |
| Catch weight-at-age derived from the removal fraction and the age-by-length grid | Consistent with selectivity, growth and catch timing |
| Initial recruitment offset with its own prior | Separates the offset from the σR penalty on initial-age deviations |
| Likelihood weights in a likelihood table; prior lambdas in parameters | Weights are modelling choices and belong in the configuration |
| Indices are one series by default | Matches SS3; splitting by season becomes a choice |
| `growth_t` and `age_t` removed | Replaced by event fractions and ageing every step |
| The refactor's contract bump is `opal_model_contract_v7` | v6 was introduced in 0.1.3 (#155) |
| Seasons are consecutive months, and a season that crosses the year end is named by the year it ends in (#239, 2026-12-11) | December to February of year Y starts in December of Y - 1; one rule for names and midpoints |
| `year` in `opal_data()` is the integer calendar year; timing within the year is `month` or `season` (2026-12-14) | Readers asked whether it was a model step or a fractional year |
| Compositions carry a `sex` of female, male or none, a closed set until partitions; indices carry none (2026-12-11) | Widening the set later is compatible, tightening it is not |
| The configuration's tables record their format in `config_format`, separate from the model contract (#285, 2026-12-14) | A change of the tables' meaning need not make stored fits stale |
| Configuration table formats of planned features are reserved in stage 1a, and setup rejects them, naming the stage that adds them where one is set (#285, #243, 2026-12-14) | Later stages need no change to the configuration's format for them, for example spline knots, movement and initial catch. Three still need a change: deviations on one of several selectivity parameters, survival deviations by age, and outputs by spawning pool (section 11). Ageing error and retention are reserved too, but also need new data tables and a contract bump (section 8.2) |
| No selectivity form is limited to six parameters; one registry holds the facts of each form (#297, 2026-12-14) | Splines need any number of knots; the same facts were kept in several lists |
| `vary()` takes `by_blocks()`, `by_seasons()`, `by_devs()`, `by_mirror()` and `by_partitions()` (#244, 2026-12-14) | The project lead's choice of names |
| Selectivity is written by slot name and in natural units; `config_format` changes, the model contract does not (#337, 2026-12-18) | Fishery terms (principle 3); the engine and stored fits are unchanged. The double normal width is the half-width at half height, and the logistic's second slot is `l95_minus_l50` |
| Priors are evaluated on the estimation scale, with no Jacobian (#285, #337, 2026-12-14) | As 0.2.0; the prior is in the same units as the parameter |
| The default selectivity priors stay as they are; a change is its own pull request, with refits (#337, 2026-12-18) | Keeps the default objective and the bundled fits unchanged |
| The default preset's composition likelihood is the Dirichlet-multinomial; the legacy preset keeps the multinomial (#246, 2026-12-15). Its form is named as the saturating one (Thorson et al. 2017, Fisheries Research 192, 84-93; Stock Synthesis `CompError` 2; 2026-12-17) | The data weigh themselves. The linear form is a later option |
| Under the default preset every composition dispersion parameter is estimated with the default prior; under the legacy preset it is fixed with no prior (#246, 2026-12-15) | One rule, whichever function writes the row |
| `opal_data_weights()` reports the weight of each data component and fleet after a fit (#246, 2026-12-15) | Self-weighting likelihoods need a visible result |
| Stage 1a keeps catchability centred, as 0.2.0; stage 1b adds `catchability_unit`, `"centred"` for the legacy preset and `"uncentred"` for the default (#285, #294, 2026-12-15) | Converting in stage 1a needed a model evaluation; removing the centring makes it exact apart from the prior on q. The legacy preset stays exact |
| Phased fits with random effects: penalised fixed effects first, random effects last (#281, 2026-12-13) | The last phase starts near its optimum |
| A fit that converged at a parameter bound is accepted, with a warning (#288, 2026-12-14) | As SS3; the user decides whether to fix the parameter or move the bound. Every other check still applies |
| The runtime cache is bounded by count, 4 by default (#270, 2026-12-15) | It grew without limit; a bound on size may suit large random-effect models better |
| The bundled bigeye model `opal_baseline` is the retained 15-fishery WCPO model presented to SC22 (#321, 2026-12-16) | The earlier one was a profiling fixture with fixed selectivity |
| The engine is held to a stricter readability standard than the rest of the package (2026-12-17) | It should read like the model it implements (principle 2) |
| Fits and diagnostics come before stock status in every article and report (2026-12-18) | opal helps analysts find and diagnose problems (principle 4) |
| Every model can be simulated from and give one-step-ahead residuals; shortcuts used for fitting never apply to simulation or residuals (2026-12-18) | No performance change may narrow the diagnostics (invariant 13) |
| MCMC will use no optimiser bounds and will need a proper prior on every sampled parameter (#365, 2026-12-18); this follows the harvest-rate cap (2026-12-20) | Bounds are a device of the optimiser; without the cap, unbounded draws can give NaN |
| Stage 1b replaces the 0.2.0 engine and moves to contract v7; v6 fits and the 0.2.0 call form are rebuilt through `opal_from_legacy()` (#293, 2026-12-15) | One engine; users who need the old one stay on 0.2.x |
| Functions downstream of a fit are ported in stage 1b, with no temporary 0.2.0 view (#295, 2026-12-15) | No throwaway code; output shapes are designed once, with partition columns |
| The harvest-rate cap is built in stage 1b, at about 5% of the tape at most (#351, 2026-12-18); its penalty scale is settled in #351 by an MCMC test (2026-12-20) | The measured fix to the 0.2.0 engine added 10-49% to the tape. Until the test, no scale is fixed |
| The harvest-rate cap limits the largest harvest rate at age, summed over fleets, with one factor for all fleets and ages of a removal event (#351, 2026-12-22) | Known catch is taken whenever the fish are there. Adding each fleet's own largest rate is cheaper, but cuts catch that could be taken when fleets take different ages (9% in a two-fleet test). It adds 4.9% to the tape on IO yellowfin, 1.5% on WCPO bigeye and 14.0% on Opakapaka, the smallest model, where the 5% limit is waived. Caps for each age cost up to 57% |
| The stage 1b loop allows selectivity to vary by time step, keeps the unfished trajectory, and serves continuous F as well as instantaneous removals (2026-12-20) | Later stages must not need another loop. The unfished trajectory adds almost nothing to the tape, and dynamic depletion is reported from it |
| Bias adjustment follows the estimation mode: a helper and a warning now (#359), with the default for the initial ages kept at 0 and a message when it is used (#358, 2026-12-22); the reset to b = 1 for random-effect and MCMC fits with v7 (#361) (2026-12-20) | A ramp is a correction for penalised fits; carried into Laplace fits it moved B0 by 2-9% on the four models that have one, with sigma_R at the model's value (sandbox engine study, December 2026). The reset changes refits, so it follows invariant 5. Data say little about the initial ages, so in a penalised fit their adjustment should be close to 0 (0 to 0.09 on average in the ramps SS3 supplied for our models) |
| A recruitment deviation is indexed by its spawning step (#361, 2026-12-20) | As opal 0.2.0, SS3 and MULTIFAN-CL. Under the legacy timing, spawning is at the end of step s, which is the start of step s + 1, when the recruits enter |
| 0.2.0's seasonal models are imported with dt = 1 and catch pulses at `(s - 1) / n_season` (#308, 2026-12-20); they were left out of the scope of the case-study replication (#320, 2026-12-18) | dt = `1 / n_season` would turn annual ages into seasonal ones |
| Cubic-spline selectivity leaves stage 1b (#305, 2026-12-20) | Not needed for the engine; section 8.2 places it after April |
| The composition floor (`lf_addtocomp`) moves from number units to proportion units in stage 1b, as `(p + a) / (1 + n_bin * a)`, under the default preset; stage 1a documents it (#352, 2026-12-18; formula 2026-12-22) | In number units the composition likelihood depends on the units of catch; the change alters the objective, so it comes with v7 |
| Stage 1b will let users fix or tie poorly informed recruitment deviations at the ends of the series (#362, 2026-12-19) | The data say little about them; the default treatment is open (section 11) |
| opal will sample the priors, push the draws through the dynamics and compare them with the posterior (#366, 2026-12-19) | Priors are checked before sampling, and it shows what the data informed |
| A composition sample in a step where its fleet has no catch is compared with the numbers at age times the fleet's selectivity in that step, from stage 1b under the default preset (#296); 0.2.4 warns about such samples and changes no result (2026-12-22) | 0.2.x predicts compositions from the catch at age, which is 0 there, so it compares the sample with a flat composition (69 of 1,114 length samples in `io_yft_data`). Where there is catch the two predictions are the same. The legacy preset keeps the flat one |
| The joiners of the double normal selectivity stay as they are; stage 5 looks at them again (2026-12-22) | Changing them would change existing fits. Their fixed width makes an age-based curve differ between ages in quarters and ages in years: usually by about 0.002 or less for broad limbs (half-widths above about a year), by up to 0.036 for steep ones on the bundled IO yellowfin age-based fit (measured 2026-12-22; the decision was confirmed with these figures), and more with the peak at the last ages. Length-based curves are hardly affected unless a limb is narrower than a length bin |
| Statistical correctness comes before computational gains, unless the project lead explicitly decides otherwise (2026-12-22) | Speed is no reason to accept a biased estimate (principle 2). First applied to the composition floor, next row |
| The composition floor stays on the observed compositions as well as the predicted ones, in the same form, as Stock Synthesis does, except for the Dirichlet-multinomial (next row) (#296, 2026-12-22) | With the same treatment on both sides a perfect prediction gives the best fit. On the predictions alone it biases the fit: in a test with 40 bins and a floor of 1e-3, an SD of 4.00 was estimated as about 3.9. The multinomial cannot then skip empty bins, which costs tape. |
| For the Dirichlet-multinomial under the default preset the floor is on the predictions only. This differs from Stock Synthesis, which adds `addtocomp` to the data as well, and is documented as a difference (2026-12-22) | This likelihood treats a trace of fish in an empty bin as evidence of fish. In a test with an SD of 4.00 the default floor of 1e-8 on both sides gave 4.04 to 4.13, on the predictions only 3.99 to 4.01; at 1e-3 both are biased, and on both sides the weight of the data is overstated too. Empty bins then contribute exactly 0 and can be skipped, which took 26 to 39% off the gradient time of the large models (#364). The help will advise keeping the small default (#300). The other likelihoods keep the floor on both sides |
| The new engine's default preset fits the Dirichlet-multinomial to the data as given, without rounding, as Stock Synthesis does (#300, 2026-12-22) | Rounding changes nothing for samples of whole fish, but empties the tails of samples that are scaled down or hold fractions: 1,000 fish scaled to 5 gave an SD of 1.6 instead of 4.0. *(Proposed, #300, #363)* Simulated data are whole fish, drawn from the same code; residuals use whole counts. The legacy preset keeps the rounding, and 0.2.4 says so where it changes the data noticeably |
| One function per likelihood, for fitting, simulation and residuals (#296, 2026-12-22) | It is how RTMB is meant to be used, and one piece of code to maintain. No measurable loss of speed in a synthetic test; #300 repeats the timing on the bundled models |
| Simulated data and residuals follow the new engine's rules under the legacy preset too: a sample has its size rounded to the nearest whole number, and its counts are rounded so that they keep that total (#296, #309, #312, 2026-12-22; the sizes of simulated samples replaced on 2026-12-24, see below) | One function for every use. 0.2.1 draws 34 fish for a sample of 34.99997, and rounds each bin on its own for residuals, or not at all in fits with random effects. Fits do not change |
| A recruitment deviation fixed at 0 has no bias adjustment; one fixed at another value keeps the adjustment it came with (#359, #361, 2026-12-22) | Fixing a deviation at its own estimate must not change recruitment. With a full adjustment set to 0 it would rise by 20% at sigma_R = 0.6 |
| Under the default preset the prior of a value shared by several elements counts once (#296, #300, 2026-12-22) | It is one estimated parameter. 0.2.0 counts the prior once per element: on IO yellowfin a prior with SD 2 on a selectivity value shared by 3 or 4 fleets acts as SD 1.15 or 1.0. The legacy preset keeps that for imported models |
| Under the default preset the penalty for infeasible catch reads the largest harvest rate at age, summed over fleets, as the cap does (#296, #351, 2026-12-22) | 0.2.0 adds the fleets' rates, also when they catch different ages, so it charges catch that can be taken: on WCPO bigeye, lowering log B0 by 0.05 gives a penalty of 109 although no age loses more than 49% of its fish. The penalty, not the data, could then set the lower limit of B0 in a profile or a posterior. The legacy preset keeps the sum. The default penalty also covers catch that is lost because a fleet's selectivity finds almost no fish, which the harvest rate at age does not show (#351, 2026-12-24). The scale of the penalty is open (section 11) |
| Under the default preset the default prior on the uncentred catchability is lognormal with an SD of 5 instead of 1.5; final after a trial on five models with 1 to 7 indices; the legacy preset is unchanged (#302, 2026-12-22 and 2026-12-31) | A prior on the uncentred q is also a prior on B0, and every index adds one. With SD 1.5 it moved B0 by 0.13% on Opakapaka and 0.27% on IO yellowfin, and more where data say little. It stays proper, for MCMC without bounds (#365) |
| Age-based selectivity uses the names `a50` and `a95_minus_a50` in summaries, fit outputs and as input, beside `l50` and `l95_minus_l50` for lengths; the length names stay accepted as input (#348, 2026-12-22) | What opal shows is what a user can type. Before, the setup summary showed `A50` while outputs and input used `l50` |
| Under the default preset a fixed recruitment deviation is left out of the penalty, and tied ones count once (#296, #361, 2026-12-22) | Counting a deviation that was not estimated pulls an estimated sigma_R down |
| One estimated value can be shared by several selectivity versions (`share`; #296, 2026-12-22) | IO yellowfin uses it; merging the versions would drop prior terms |
| `get_f()` returns the harvest rate of each removal, and annual F as the sum of `-log(1 - H)` (#296, #311, 2026-12-22) | The engine works in harvest rates; analysts expect F |
| Quantities can be reported after a fit, at the stored optimum (#303, 2026-12-17) | No refit to obtain another standard error |
| Compositions keep both `tails` settings; `"accumulate"` is the default, and with stage 1b `"truncate"` drops fish outside the size range in data and prediction (#380, 2026-12-23) | 0.2.0 dropped only the predicted ones: with 5% of the fish outside, B0 came out 86% too high in simulated data. That rule stays under the legacy preset only |
| The objective does not change for an estimated `sigma_r`; one optional function offers refits that update it (default) and the weighting of Stock Synthesis (#377, 2026-12-23) | In simulated data a penalised fit put `sigma_r` 38 to 74% too low, the update within 5% where the data were informative |
| A form can be registered from a user's own script, without editing or rebuilding opal, and can then be contributed to opal (`opal_register_form()` is a working name; #384, 2026-12-23). Selectivity comes with #305, growth and natural mortality with stage 8 | Users can try a form of their own first. The design that follows from it: the engine calls the function that a registry entry names, process functions have a fixed, documented set of arguments, and stored fits name their forms |
| `project_dynamics()` with uncertainty from the fit, and `get_cor_pairs()`, stop with a classed error when a parameter is held at a bound or the Hessian is not positive definite, as #388 does for standard errors; the message says to fix the parameter there and refit, or to use MCMC (#397, 2026-12-24) | The inverse Hessian is not valid there. On Opakapaka with `log_B0` held at a bound, the SD of projected biomass was 1.5 to 1.8 times that of the refit with it fixed. Nothing is held fixed silently |
| `opal_estimates()` gives no standard errors when the fit stopped more than 0.01 standard errors short of its optimum. The user can override this limit, with a warning, but not for a Hessian that is not positive definite or a parameter held at a bound (#388, 2026-12-24) | Near a distance of 0.06, up to 19% of the standard errors of a large model were more than 10% off; near 0.01, 2%. Finished fits stop at 0.0004 or closer. In the other two cases no standard error is valid |
| In the new engine the size of a simulated composition sample is rounded up or down at random, so that it is right on average (#300, #363, 2026-12-24) | Rounding to the nearest whole fish (2026-12-22) leaves samples below half a fish always empty |
| In the new engine a multinomial or Dirichlet-multinomial sample that counts as less than one fish has no residual, and the user is told so; the Dirichlet keeps its residuals (#300, 2026-12-24) | No set of proportions can vary as much as such a size implies: it is a weight, not a distribution |
| In the new engine simulated data and residuals follow the lambdas where the weighted term is a known distribution (normal, multinomial); elsewhere opal warns (#300, #363, 2026-12-24) | A lambda changes the variance that the likelihood assumes. Where the weighted term is not a distribution there is nothing to draw from |
| Empty bins with the Dirichlet give a message in the new engine; the user pools the bins or keeps the small constant (#300, 2026-12-24) | The Dirichlet has no density at a share of 0, so the constant is an assumption that the user should know of |
| Residuals in the new engine are exact without random effects, and opal says first how long they are expected to take (#300, 2026-12-24). With random effects they come from TMB's `oneStepPredict()`, not from a sum of opal's own; an evaluation that fails gives a blank with its reason (2026-12-25) | Fast approximations make residuals look too small. TMB's own means are shared, tested code, and a sum of our own would be more to maintain. If the search for the random effects fails inside `oneStepPredict()`, a residual can be wrong without a sign of it (reported: kaskr/adcomp issue 428), so opal checks the steps. The error of the Laplace approximation remains |
| `opal_estimates()` becomes the complete parameter table, with options for fixed parameters, deviations and random effects, and a fit report of one page is added; `get_par_table()` goes with 0.3.0 (#398, 2026-12-24) | One table for every parameter. opal has few users besides its developers, so the older function can go |
| `opal_osa()` with random effects calculates large index residuals by repeated, finer and longer sums, and gives a blank with its reason where that fails; the error of the Laplace approximation is stated in the help, not corrected (#393, 2026-12-24) | A wrong residual that looks normal is worse than a slow or a blank one. RTMB's faster method `"cdf"` is wrong where the observation error is small next to the random effects: 1.34 where 0.5 is exact |
| `dev` uses the versions 0.2.9000 and up: even last numbers are development, odd ones are pre-releases (0.2.9000 development, 0.2.9001 pre-release of stage 1a, 0.2.9002 development, 0.2.9003 the next pre-release if there is one). Stage 1a is a pre-release from `dev`, not a release on `main`. The next release from `main` after 0.2.4 is 0.3.0, after stage 1b. 0.2.5 and up stay free for maintenance (2026-12-23; even and odd numbers 2026-12-24) | Several defaults of the new interface change with stage 1b, so results would change twice for users of `main`. A saved fit must show which opal made it, also when it was made with a `dev` later than the pre-release |
| Under the default preset the youngest age class does not count in spawning output, neither in B0 nor in the walk (#299, 2026-12-24) | It would be odd for fish to contribute to spawning in the step in which they recruit. 0.2.0 counts them in B0 only, so an unfished stock settles below B0. The case is rare, and shorter steps deal with it. The legacy preset keeps the rule of 0.2.0 |
| The new engine keeps every curve by partition (sex, area, growth morph) from stage 1b on (#301, 2026-12-28) | Added later, it would change the engine's tables and every function that reads them |
| A fishery fishes in one area (#301, 2026-12-28) | Selectivity belongs to a fishery and a fishery to an area; a fleet that fishes in two is two fisheries |
| Selectivity at length is by default one curve per fishery for all partitions in its area. A user can ask for different curves for any grouping of the partitions, not only by sex, and opal then says so (#301, 2026-12-28) | A gear selects by size; sexes and morphs then differ at age because they grow differently. Where that is not enough (behaviour, availability) the user decides, visibly |
| Selectivity at age may differ between partitions, by fishery (#301, 2026-12-28) | An age has another size in each partition, so one curve at age has no such reason to be shared |
| Fish of an age beyond the length grid count in its first and last bin under the default preset (`length_grid_tails = "accumulate"`); the legacy preset rescales the lengths of each age to the grid (`"renormalise"`), as 0.2.0. The default preset changes together with the default engine, because the 0.2.0 engine has the second rule only (#304, 2026-12-30) | No fish is moved to lengths it does not have, and a model converted from SS3 has SS3's matrix. On a grid that is long enough it hardly matters: spawning biomass changes by at most 0.08% in the bundled models and 0.5% in the North Pacific swordfish case study. On one that ends too low it does less harm: with `io_yft` cut at 150 cm the last year's spawning biomass is 33% too high, not 76%; with Opakapaka cut at 70 cm 2% too low, not 15% too high |
| Hyperstability of an index is relative to the unfished stock when catchability is uncentred (#302, 2026-12-31) | q then means the same for every exponent and unit of numbers, so that its prior and bounds do not pull an estimated exponent. The estimated results do not change |
| In a model with random effects opal averages over an uncentred catchability with them by default (`average_catchability = "auto"`); `"no"` switches it off, and centred and uncentred both stay options (#444, 2026-12-31) | Held outside the integral, an uncentred q made B0 less accurate in simulations of a small model, above all with an index of the last years only (not with `sigma_r` estimated too, where there was little difference). Averaged over, it gives the same fit in both units without a prior on it |
| *(proposed)* A stored configuration keeps its model when its format changes: one of format 2 gets `catchability_unit = "centred"` under both presets, and the user changes the unit with `setting()` (#302, 2026-12-31) | Converting the default preset would move its objective through the prior on catchability, which is then also one on the size of the stock |

## 10. Out of scope

- Uneven step lengths.
- Length as a state dimension (size-transition models). Growth morphs
  remain in scope.
- Hermaphroditism, for now. It could be added later as a transition on the
  sex dimension.
- Tagging data and conditional age-at-length in the April 2027 release.
  Both are designed for (sections 5.6 and 7), and conditional age-at-length
  is planned after the April release, with a contract bump (section 8.2).
- Accepting FIMS's long-format data frame as input, for now.
- For the 2027 work plan:
  - the external skipjack tagging analysis (P22X11);
  - developing the research track (state-space and age-length dynamics,
    close-kin, DSEM). The framework is designed for these from the start
    (sections 5.5, 5.6 and 7); building them is a later phase;
  - anything intended to inform management advice.

## 11. Open questions

**Framework**

- Which initial-state option is the default, and should initial depletion
  carry a default prior?
- What is the new engine's default spawning fraction (the fraction of the
  step at which spawning output is taken)? Both presets keep f = 1 in
  stage 1a (CONFIG-SPEC section 10); the new engine needs its own default by stage 7.
- Which combinations of random recruitment, selectivity and survival
  effects are practical for tRFMO-scale models?
- With movement between sub-populations, how are B0 and depletion defined
  for each spawning pool, and should dynamic B0 be the default reference?
- Are `timing()`, `recruitment()` and `vary()` clear to users coming from
  SS3 and MULTIFAN-CL?
- Which default prior should logistic selectivity slopes carry? MCMC will use
  no bounds (#365). In the sandbox MCMC test an unbounded slope became
  knife-edged and caused the divergences and poor mixing under every catch
  method.
- Should the default preset's priors be located without the data? They are
  centred on starting values derived from the data being fitted, which serves
  a penalised fit as a weak regulariser but is not a prior for Bayesian
  inference. On IO yellowfin, re-centring the selectivity priors moved
  terminal depletion from 0.301 to 0.288. Should well-informed selectivity
  slots get a weaker prior, or none?
- Which treatment of poorly informed recruitment deviations at the ends of the
  series is the default: fixed at 0, tied to a neighbour, or left with the
  prior (#362)? A count rule finds the window; the treatments were not
  compared.
- When is a state-space mode worth building? It works in opal with known catch
  and its Hessian stays sparse, but the Hessian build needs about 16 MB per
  composition observation (estimated), which stops IO yellowfin at about 192
  of 256 steps on 15 GB. The project lead set the horizon to plan for at 300
  to 400 steps.
- Should the stock-recruit relationship offer a parameterisation whose
  parameters are less correlated, such as mean recruitment and steepness with
  B0 derived? To consider for stage 7 and for MCMC, not a planned change.
- Are recruitment deviations centred or scaled by sigma_R under MCMC? To be
  tested together with the harvest-rate cap (#351, #361).
- Which form does the state-space mode take? With the numbers at
  age as the random effects (section 5.1) the Hessian stays sparse, but the
  operators need a density between the predicted and the actual state, and the
  unfished trajectory needs the implied deviations. With deviations as the
  random effects (section 5.6) the operators run unchanged and the Hessian is
  dense. The harvest-rate cap uses a maximum over ages, whose derivative jumps
  where two ages tie, so a Laplace fit in which the cap binds needs a smooth
  form.
- How do the tables name a deviation on one of several selectivity parameters
  (stage 5), a survival deviation by age, and an output by spawning pool
  (stage 7)?
- How old are fish that settle part-way through a step at the later events of
  that step: is age counted from the step start or from settlement? It sets the
  length, weight and selectivity of the youngest fish in an annual blue shark
  model with pupping during the year. To settle by stage 7.
- How do annual movement rates become proportions that sum to at most 1 with
  three or more areas, and where does movement at a fraction below 1 fall in the
  order of events (stage 11b)?
- Does opal need the recruitment-deviation options of Stock Synthesis: a
  sum-to-zero constraint, and early, main and forecast periods? The converters
  need an answer (#361, #362 cover fixing, tying and per-year deviations).
- Are random effects by the Laplace approximation practical with several regions?
  A timing experiment (build, gradient, Hessian) before stage 11b.
- Which settings does a new row of a partitioned composition inherit: those of
  the same sex and area first (stage 11a)?
- Should spawning shares over overlapping partition groups (sex by area) be
  allowed, and does `partition()` write cell-level groups (stages 7, 11)?
- Should priors on derived quantities, such as depletion, be supported?

**Sequencing and contract**

- Does conditional age-at-length get a firm stage, and where?
- Should areas and movement be built general enough for IOTC yellowfin
  (age-dependent movement, a time-varying recruitment split, fleets as
  areas) from the start?
- Selectivity in fishery terms: answered by #337 for the logistic, double
  normal and double Richards forms (CONFIG-SPEC section 5.12a). Which
  parameterisation the other forms expose stays open for stage 5.

**Time**

- Seasons across the year end: answered by #239 (CONFIG-SPEC sections 3.5, 4.1-4.3).

- In what order do spawning and settlement at one fraction below 1 come? Today
  settlement comes first, so recruits with no delay would read the spawning
  output of the step before. It does not matter while both stay at fraction 1.
  To settle by stage 7; until then setup should reject the combination.

**Data**

- Composition samples on their own bins: answered by #241 (CONFIG-SPEC
  section 5.2; a uniform model grid from the data, off-grid samples
  rebinned by fractional overlap).
- Should index creep have a per-year (fishery-term) unit? It is per index
  row in 0.2.0 (CONFIG-SPEC section 10).
- How is missing catch represented once catch has a likelihood? Zero catch
  means no catch (section 9) holds for catch that is conditioned on. With a
  catch likelihood, a zero is an observation and a missing value is not.

**Catch**

- How should estimated F, or catch with error, be parametrised for MCMC?
  The sandbox MCMC test (December 2026) favours NUTS with a dense metric
  from the Hessian at the mode, under which rescaling parameters has no
  effect. Non-centred F has a degenerate joint mode, so it cannot use that
  metric; F deviations as random effects under the Laplace approximation
  are untested. A prior on F centred on a continuous-F solution uses the catch
  twice.
- Does continuous F stay the planned default? In opal its inner Hessian costs
  5.1 times the harvest-rate loop's on IO yellowfin, and a Laplace fit stopped
  unconverged at 45 minutes; penalised fits converge. The engine study
  proposes to decide at stage 10, with these costs.
- How many Newton steps does continuous F need? A catch residual below 1e-8
  took 4 on Opakapaka, 6 on IO yellowfin and about 8 on WCPO bigeye (the last
  estimated), against the planned 3. The engine study proposes a number set
  per model.
- What is the scale of the penalty for infeasible catch, and how sharp is the
  harvest-rate cap (#351)? The cap as built is about 20 times sharper than the
  smooth treatments of Kim (2026, Fisheries Research 303, 107890); softer is easier for NUTS but takes slightly
  less than the known catch near the limit. The MCMC test compares both.
  The legacy preset keeps results unchanged (invariant 4), and a softer cap acts
  from a harvest rate of about 0.6. In the engine study the penalty was finite
  but very large (4e6 to 1e24). It decides whether MCMC without bounds can be
  described as clean.

**Interface**

- Should `opal_fit()` take Newton steps by default? Default fits can stop
  above `opal_check()`'s gradient limit.
- Rows that a verb copies are marked as the user's, so the message that lists
  defaults under-reports. Which origin should they carry?
- Should the arguments of exported helpers such as `get_bias_adj_vector()` use
  fishery terms rather than the engine's names?
- Should the conversion between natural and engine selectivity values be
  exported? It is internal for now.
- Should a bundled model be available as one unit (data, parameters, map and
  bounds)?

**Blue shark in April**

- Which parts of the initial state over one cycle (stage 9, now September to
  November) and of MSY for two sexes does the blue shark comparison need in
  April? Without them the initial state is not in equilibrium with settlement
  part-way through a year (invariant 11), and `opal_msy()` covers one sex and
  pulse harvest only.

**Tagging**

- An internal tag model, an interface with an external tagging analysis, or
  both?

**Environmental linkage**

- Should the DSEM plug-in reuse an existing implementation (for example the
  `dsem` R package) on the same RTMB tape, or be written natively in opal?
- Which processes are the first candidates for environmental linkage:
  recruitment, catchability, movement?

**Case studies**

- Does the 2027 blue shark model change structure from 2022, and is stock
  status again from an ensemble of models?
- Are projections needed at the April meeting or by the ISC plenary?
- Is "fleets as areas" acceptable for IOTC yellowfin in place of a spatial
  model at first?
- Which IATTC EPO bigeye model is the target: the exploratory model or the
  risk-analysis models?

## 12. Maintaining this document

- The project lead owns this document. Changes go through a pull request
  like any other.
- At each release, or the end of a development wave:
  - move settled questions to Decisions;
  - update the roadmap and schedule;
  - distil decisions recorded in issues and the development log into the
    relevant sections;
  - update the status line at the top.
- Keep it short. Detail belongs in issues, vignettes and case-study
  write-ups. This document says what must stay true and where opal is
  going.
- Do not record confidential inputs, internal planning documents, budgets
  or results that are not public. The repository is public.

# opal design: goals, architecture and roadmap

Living document. Last revised 2026-12-11, against opal 0.2.0
(`opal_model_contract_v6`) plus the stage 1a work merged to `dev` since.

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
| Review | Reviewers, human or agent | Add a forward-compatibility check: does the change close off anything in section 7 or section 8? Check new user-facing options against the design principles in section 2 (layering, readability, usability). Report findings as design questions, never as blocking comments. A document that is out of date must not block good work. |
| Release | Project lead | Update the document: move settled questions to Decisions, update the roadmap and the status line above. |

Where this document and the code disagree, say so in the issue or pull
request. Either the code or the document is wrong, and the project lead
decides which.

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
before the ISC SHARKWG assessment meeting in the last week of April 2027.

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

- Code is written in its plain, readable form by default.
- Optimisation targets measured hot paths on the tape. It needs a benchmark
  on a bundled or case-study model that shows a material gain, using the
  package's performance tooling. Clarity wins unless the gain is material.
- Optimised code keeps the plain form close by: a comment with the
  equivalent mathematics, or a reference implementation checked for
  equality in a test.
- Work that does not depend on parameters is done in R before taping, where
  it can be written plainly, rather than with clever code on the tape.

**3. Usability is a requirement.** Every new user-facing option needs:

- a sensible default, worked out from the data where possible;
- a name in fishery terms, consistent with existing names;
- a setup message in the user's terms when it is misused;
- an example in the documentation.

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

As of 0.2.0, opal models one population vector over age, on a
year-by-season layout. Catch is removed at the start of each season through
harvest rates solved from the observed catch. Biology is evaluated at one
time in the step. Selectivity is length-based, chosen by integer code
(logistic, double normal, double Richards). Growth is chosen by name (von
Bertalanffy, Richards, growth cessation). Likelihoods cover CPUE indices,
length compositions and weight compositions. The portable object workflow
(`opal_obj()`, `opal_fit()`, `opal_mcmc()`, `opal_project()`, `opal_save()`,
`opal_read()`) and the scientific model contract (`opal_model_contract_v6`)
are in place.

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
has four age classes per year of life.

The state has no time dimension. The numbers-at-age history is built on
request after the fit, in plain R from the stored state (sandbox prototypes,
December 2026: the tape and run time are identical for the flat, separate-axis
and age-only layouts, and keeping time out of the state builds faster).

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
- **Recruitment-deviation map.** Each settlement event points to a
  deviation index, so deviations can be per event or per year.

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

Selectivity has two components, length-based and age-based, each with its
own form, versions and map. Either can be "none". When both are active they
multiply, as in SS3, and predicted catch is computed on the age-by-length
grid. Only the selectivity and biology version pairs that some event uses
are computed, from a list built once in R.

### 5.6 Processes

**Catch.** How catch enters the model is a setting, `catch_method`, and is
deliberately open. Changing it changes nothing else in the configuration, so
it can be used as a sensitivity. Methods:

- `"continuous"`: continuous F through the Baranov catch equation, solved to
  the catch with a fixed number of Newton steps (3), like SS3's hybrid
  method (the planned default). A smooth cap on F and a catch penalty handle
  infeasible catch; the cap is inactive where the catch can be taken. Under
  NUTS the solved catch was exact at every draw (sandbox MCMC test, December
  2026). Where catch intervals within a step differ, F is piecewise constant
  (Baranov per catch interval);
- `"pope"`: catch removed as pulses. By default one pulse per fishery and
  step, at the catch-weighted month of its catch. Monthly pulses are an
  option, but a different within-step model, not a closer approximation of
  continuous F (sandbox prototypes, December 2026: Pope does not converge to
  Baranov as pulses are added). Its smooth harvest-rate cap keeps the
  objective finite but misses infeasible catch silently, so unmet catch is
  reported as a diagnostic;
- `"harvest_rate"`: today's exploitation rate (harvest fraction) solved from
  catch, used by the legacy preset.

These match the catch exactly. Separately:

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

The same data object works for any dt. Season-only data take a stated
season-to-month table.

**Everything else is configuration.** `opal_config(data, dt, catch_method,
...)` creates default configuration tables from the data. A small set of verbs edits them,
and anyone can also edit them directly, because both act on the same object.

The verbs:

- `timing()`
- `recruitment()`
- `vary(quantity, ..., by)`, where `by` is `blocks()`, `seasons()`,
  `devs()`, `mirror()` or `partitions()`
- `process_error()`
- `initial_state()`
- `partition()` and `move()`
- `spawning()`
- `weights()`, for likelihood weights and sample-size multipliers (the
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
| likelihood | data component × target (lambdas, sample-size multipliers) |
| parameters | parameter (init, bounds, estimate, prior, prior lambda) |

**The layers above the configuration.**

- **Setup.** `opal_setup(cfg)` validates the configuration in plain R,
  rebuilds the derived tables (event order, biology versions,
  selectivity-biology pairs), and builds the arrays, the RTMB map, bounds and
  priors. It reports problems in the user's terms.
- **Inspection.** `summary()` and `plot_mappings()` show exactly what will
  run.
- **Outputs.** `get_ssb()`, `get_numbers()`, `get_catch()`, `get_f()`,
  `get_recruitment()` and `get_selectivity()` return long data.tables in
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
opal 0.2.0's four series; per-partition recruitment and numbers are opt-in
(sandbox prototypes, December 2026: `sdreport` time grows with the number of
reported values, 0.02-0.06 s each). The full history and its uncertainty
come from parameter draws, rebuilt in plain R (about 0.4 s per draw).

Converters (SS3 and MULTIFAN-CL to opal) write `opal_data()` and the
configuration tables directly. A saved model is its configuration tables.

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
   the check.
5. **Numerical changes follow the protocol** in `CONTRIBUTING.md`, including
   a bump of the scientific model contract. Saved fits from earlier contracts
   are detected and rebuilt, never silently reinterpreted.
6. **The objective equals the sum of the reported weighted likelihood,
   prior and penalty terms,** within tolerance, for every bundled model.
7. **The catch method is a setting.** Changing it changes nothing else in
   the configuration, and catch is treated consistently with catch weight and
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

## 7. Keep general: the forward-compatibility checklist

These dimensions and interfaces are planned. A change must not hard-code
them away, even if the feature it serves does not need them yet. Reviewers
report a conflict here as a design question.

**Population structure**

- No hard-coded single sex, area, season or growth morph. The state
  carries a partition axis from the start (section 5.1), of length one where
  a partition is not used.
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
  user-registered forms, without integer codes.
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
  multipliers.

**Interfaces**

- Projections can advance one step or year at a time from a supplied
  population state, with parameter draws fixed across calls, for
  closed-loop MSE.
- Outputs can report vulnerable biomass by fishery and index at the
  observation time.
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
| 1a | Interface and configuration on today's engine: `opal_data()`, `opal_config()`, the calendar, the editable tables, the verbs, `opal_setup()` validation, `opal_from_legacy(data, calendar)`, and a temporary adapter to today's data list; current engine unchanged | Golden tests match exactly; the adapter's data list is identical to the original for every bundled model; every documented setup message is triggered by a test; verbs and direct edits give identical tables | All |
| 1b | New engine: the event-walk loop in operator form, with the state carrying a partition axis (section 5.1); likelihoods indexed by observation event; adapter removed | Golden tests match under the legacy preset | All |
| 2 | Projections on the new engine, with future catch, recruitment and selectivity in calendar terms | Projection comparisons against SS3 forecasts | Blue shark, swordfish MSE |
| 3 | Inspection and outputs: `summary()`, `plot_mappings()`, the `get_*()` functions, with the plotting functions rebuilt on them | Annual outputs from a quarterly model match an equivalent annual model | All |
| 4 | Contract and migration: bump to `opal_model_contract_v7`, with a rebuild path for saved fits; regenerated bundled data; converters writing `opal_data()` and configuration tables | Saved v6 fits are detected and rebuilt, with changes reported | All |
| 5 | The versions-plus-map helper as a linear predictor, first for biology versions by event fraction and for selectivity (blocks, deviations, mirrors) | Selectivity blocks reproduce a fleet split exactly | All |
| 6 | Catch pulses and observations at fractions | The Pope pulse settings track Baranov catch (indices and compositions closely, SSB within the prototype tolerance) with biology at each pulse's time on the simulated IOTC yellowfin case and the IATTC EPO bigeye exploratory model | All |
| 7 | L, the deviation map and `get_survivorship()` | An annual model with quarterly events agrees with a quarterly-step model when recruitment is annual | All |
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

### 8.2 Requirements outside the stages

| Item | Needed by | Timing |
|---|---|---|
| Female selectivity as an offset from the male curve | Blue shark | With 11a |
| Joint sex-by-length compositions | Blue shark | With 11a |
| Initial-equilibrium catch as data | Blue shark | Stage 9; fixed initial F as a workaround until then |
| Weight-composition likelihood parity with SS3, with sample-size multipliers | Swordfish | Early, ahead of the swordfish fits |
| Extra standard deviation on indices, alongside analytic catchability | Blue shark, swordfish | With stage 1a or 4 |
| Conditional age-at-length data | Swordfish, albacore, IOTC yellowfin | After the April release; added later with a contract bump, not reserved in v7 |
| Catch fitted with a likelihood (catch with error) as an alternative to matching it exactly | IOTC yellowfin; sensitivities | After April |
| Estimated fishing mortality, directly or from effort, catchability and effort deviations, so dynamics need not be catch-conditioned, with priors on F that do not inform stock size | Longer term | Longer term |
| Closed-loop projection step interface | Swordfish MSE | Designed into stage 2, built with the MSE project |
| Export to an openMSE (MSEtool) operating model | Desirable, not required | Longer term; approach open |
| Discards with retention curves (selectivity times retention, as two versioned components) | Swordfish and longline fleets; SS3 habit | After April |
| Age compositions with ageing error | Case studies with otolith data | After April, with a contract bump (as conditional age-at-length) |
| Composition likelihood options (Dirichlet-multinomial, tail pooling, estimated SD of length-at-age) | Albacore | After April |
| Initial population scaled apart from the stock-recruit relationship | Albacore, EPO bigeye | With stage 9 |
| Cubic-spline selectivity | Blue shark, IOTC yellowfin | After April |
| Age-based and combined age and length selectivity | Albacore, IOTC yellowfin, EPO bigeye | With stage 5 (the two-component design) |
| MULTIFAN-CL converter on the new configuration | Albacore, WCPO bigeye | With or after stage 4 |
| Tagging data | IOTC yellowfin, WCPO tunas | Design decision first; implementation longer term |
| Close-kin (CKMR) likelihood | Albacore (P100d) | Longer term, after sex, areas, stage 7 and conditional age-at-length |
| Environmental linkage: covariates in the versions-plus-map helper, and a DSEM plug-in for its deviation term | Research track | Longer term; needs stage 5 and random effects on deviations. Keep the deviation term pluggable from stage 5 (section 7) |

### 8.3 Schedule

**Committed (2027 work plan):**

The work plan does not schedule the interface and configuration work
(stage 1a), which has to come first, from December 2026 to February 2027.
That compresses the window the work plan gives the time-step refactor.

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

**Sequencing (the December contract row is agreed; the rest is proposed).** The case-study requirements in
section 3 suggest an order that puts what the blue shark comparison needs
first and generalises after April:

| Period | Work |
|---|---|
| December | Configuration contract agreed: partition axis, v7 reservations (partitions only) |
| December to February | Interface and configuration: stage 1a |
| February to mid-March | Stage 1b, the new engine |
| March to early April | Stages 5, 6 and 7 at the scope blue shark needs; continuous-F prototype; sex (stages 8 and 11a) with selectivity offsets and sex-by-length compositions; minimal outputs (stage 3) and converter |
| Mid-to-late April | Blue shark configured to the SS3 inputs; release frozen |
| May to July | Projections (stage 2, in time for the ISC plenary); areas and movement (stage 11b), general enough for IOTC yellowfin |
| June to August | The rest of stages 3 and 4; MULTIFAN-CL converter port |
| July to September | Conditional age-at-length |
| September to November | Composition likelihood options and initial population scaling; continuous F in full (stage 10); stage 9; cubic-spline selectivity |
| 2028 | Tagging, EPO bigeye items, close-kin likelihood, environmental linkage and DSEM |

With the interface first, the engine, timing stages and sex have about two
months before the April freeze. That is the main schedule risk.

A continuous-F prototype on the new engine is in the April path, with full
support at stage 10. Continuous F is the planned default catch method
(section 9). Until then the default follows what the engine runs: harvest rate
(legacy) in stage 1a on today's engine, Pope from stage 6 (one pulse per
fishery and step at its catch-weighted month, biology at the pulse's time),
continuous F from stage 10. A setup message says so whenever the default is
used. The blue shark comparison sets the continuous-F prototype explicitly,
to match SS3's hybrid F.

## 9. Decisions

| Decision | Reason |
|---|---|
| Ages in steps | Simpler bookkeeping; ageing is a uniform shift each step |
| Constant dt within a model | Ages in steps require it; coarse early periods use spin-up or aggregated catch |
| Within-step events at fractions | One mechanism for seasonal timing in annual and sub-annual models |
| L replaces separate spawning and settlement mappings | Covers tuna, sharks and today's opal with one object |
| Recruitment deviations set by a map | Supports per-event and per-year deviations |
| Data hold observations only, in calendar time | The same data work for any dt |
| One configuration object, edited by verbs or directly | Short scripts for most users, full flexibility for converters, and no round trip between a specification and tables |
| One versions-plus-map helper for all varying quantities, built generically from the start | One way to express time and partition variation, tested on more than one quantity at once |
| The catch method is a setting; continuous F is the planned default | Matches SS3's hybrid method; Pope pulses do not converge to it (sandbox prototypes, December 2026). Three Newton steps match the converged catch to machine precision in the prototype, and under NUTS they kept the catch exact at every draw, with the lowest cost per effective sample of the methods tested. Harvest rate stays for the legacy preset and Pope stays a setting; catch with error and estimated F are separate models, later |
| The state is N[age, p], one flat partition axis, with no time dimension (D1) | The representation does not change the tape or run time; time out of the state builds faster, and history is rebuilt on request |
| The v7 contract reserves partitions only: sex, any number of areas, morph, natal origin (D2) | Data tables (conditional age-at-length, covariates, tagging, genetics) are added later, each a contract bump with a rebuild of saved fits |
| Event fractions are exact, with data at month midpoints (D3) | The timing table holds the fractions used. Exact fractions are cheap when few are distinct; above 12·dt + 2 biology versions, biology is interpolated on a monthly grid with events kept exact |
| `year_start_month` defaults to 1; season-only data use equal seasons from January, with a message (D3) | Supports October-September MULTIFAN-CL models; the default is visible and editable |
| Coarser data are split equally across steps, with a message; finer catch is one pulse per fishery and step at the catch-weighted month (D3) | Editable in the timing table; monthly pulses are a different within-step model |
| Compositions are snapshots at the observation time, catch-weighted where they cover several pulses or continuous F; simultaneous events, ordered settlement, records, catch, end-of-step (D3) | Per fishery; lengths at the observation time by default |
| Continuous F: prototype by April, full support at stage 10 (D4) | Keeps the April path small; piecewise-constant F covers within-step changes |
| ADREPORT defaults to opal 0.2.0's four series; per-partition series opt-in | Report time grows with the number of reported values; full history comes from draws |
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
| Catch weight-at-age derived from the removal fraction and the age-by-length grid | Consistent with selectivity, growth and catch timing |
| Initial recruitment offset with its own prior | Separates the offset from the σR penalty on initial-age deviations |
| Likelihood weights in a likelihood table; prior lambdas in parameters | Weights are modelling choices and belong in the configuration |
| Indices are one series by default | Matches SS3; splitting by season becomes a choice |
| `growth_t` and `age_t` removed | Replaced by event fractions and ageing every step |
| The refactor's contract bump is `opal_model_contract_v7` | v6 was introduced in 0.1.3 (#155) |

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
- Should logistic selectivity slopes be bounded, or carry a default prior?
  In the sandbox MCMC test an unbounded slope became knife-edged and caused
  the divergences and poor mixing under every catch method.

- Should spawning shares over overlapping partition groups (sex by area) be
  allowed, and does `partition()` write cell-level groups (stages 7, 11)?
- Should priors on derived quantities, such as depletion, be supported?

**Sequencing and contract**

- Does conditional age-at-length get a firm stage, and where?
- Should areas and movement be built general enough for IOTC yellowfin
  (age-dependent movement, a time-varying recruitment split, fleets as
  areas) from the start?
- Should selectivity get a fishery-term form (stage 5)? Stage 1a keeps
  selectivity in engine slots, because the conversion to SS3-style terms is
  not injective.

**Time**

- Seasons across the year end: answered by #239 (CONFIG-SPEC sections 3.5, 4.1-4.3).

**Data**

- Composition samples on their own bins: answered by #241 (CONFIG-SPEC
  section 5.2; a uniform model grid from the data, off-grid samples
  rebinned by fractional overlap).
- Should the model length grid get a plus group? 0.2.0 renormalises each
  age's length distribution over the grid, so fish beyond it are spread
  over the grid rather than put in the last bin, as SS3 does. A change is
  numerical (invariant 5); stage 1b or later (CONFIG-SPEC section 10).

- Should index creep have a per-year (fishery-term) unit? It is per index
  row in 0.2.0 (CONFIG-SPEC section 10).

**Catch**

- How should estimated F, or catch with error, be parametrised for MCMC?
  The sandbox MCMC test (December 2026) favours NUTS with a dense metric
  from the Hessian at the mode, under which rescaling parameters has no
  effect. Non-centred F has a degenerate joint mode, so it cannot use that
  metric; F deviations as random effects under the Laplace approximation
  are untested.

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

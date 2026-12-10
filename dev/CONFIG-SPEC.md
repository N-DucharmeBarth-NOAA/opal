# opal configuration specification (stage 1a)

The interface that stage 1a implements on today's engine: the `opal_data()`
tables, the configuration tables, the function signatures and the rows each
verb writes, the mapping from today's data list, parameter list and map, the
string names that replace integer codes, and the setup-message catalogue.
Every stage 1a pull request is checked against it (#237). The design is
`dev/DESIGN.md` (sections 2, 5-7); the decisions it records are #233
(partition axis), #234 (v7 reservations), #235 (calendar and timing) and
#236 (continuous F). The issues that implement it are #238-#248 (section 12).

Status: agreed specification for stage 1a. Stage 1a changes no numbers: the
engine, the scientific contract (v6) and every bundled fit are unchanged.

## Contents

1. Conventions
2. Objects and layers
3. `opal_data()` tables
4. Time: from calendar data to steps and fractions
5. Configuration tables
6. Functions and the rows they write
7. String option names
8. Legacy preset and adapter
9. Setup-message catalogue
10. Decisions in schema form
11. Open questions
12. Issues implementing this specification
- Appendix A. Engine notes for stage 1b

## 1. Conventions

* **Tables** are `data.frame`s (a `data.table` or tibble is accepted and
  stored as a `data.frame`). Column order is as listed; extra columns are an
  error unless a table says otherwise.
* **Types:** `chr` character, `int` integer (whole-number doubles are
  accepted and stored as integer), `dbl` double, `lgl` logical, `list` a list
  column whose elements are length-one vectors of the stated type.
* **Key:** the columns that identify a row; duplicated keys are an error.
  **NA** says whether a missing value is allowed and what it means.
* **Names** of fleets, indices, versions, partitions, groups and pools are
  user strings (non-empty, unique within their table). Every reference
  between tables is by name, never by position (invariant 9 and principle 3:
  messages name fleets, not array indices).
* **Options** are strings from a closed set (section 7). An integer code in
  a table is an error (message `setup_integer_code`).
* **Time:** `t` is a decimal calendar year (1952.25 = 1 April 1952). A
  fraction `f` places an event within a step: `t = t_start + f * dt`.
  `0 <= f < 1`, except that `f = 1` (the step end, after ageing) is allowed
  for spawning, settlement and movement (section 4.4).
* **Engine column.** Tables mark rows or values the 0.2.0 engine cannot run.
  Such rows are valid table content (they are what later stages implement);
  `opal_setup()` rejects them with a message naming the stage (section 9.4).

## 2. Objects and layers

| Object | Class | Made by | Holds | Level (DESIGN.md §2) |
|---|---|---|---|---|
| data | `opal_data` | `opal_data()` | `fleets`, `catch`, `indices`, `compositions`, `seasons` (section 3) | supported |
| configuration | `opal_config` | `opal_config()`, `opal_from_legacy()` | `data` (an `opal_data`), the tables of section 5, and `legacy` (section 8.4; temporary) | supported |
| setup output | `opal_setup` | `opal_setup()` | derived tables (event schedule, biology versions, selectivity-biology pairs), the messages issued, and in stage 1a the adapter's `data`, `parameters`, `map`, `bounds`, `random`, `phases` for `opal_obj()` | internal |

An `opal_config` is a named list with class `opal_config`:
`data`, `calendar`, `settings`, `partitions`, `partition_groups`, `timing`,
`versions`, `version_map`, `recruitment`, `spawning`, `parameters`,
`likelihood`, `outputs`, `legacy`. Editing a table directly
(`cfg$timing <- ...`) is supported (invariant 10); `opal_setup()` validates
the result. A saved model is its `opal_config` (DESIGN.md §5.7).

## 3. `opal_data()` tables

Observations only, in calendar time; no model indices (invariant 8). A time
is `year` plus either `month` or `season`, or neither (annual). `year` is the
calendar year of the observation (the model year it belongs to depends on
`year_start_month`, a configuration setting; section 4.2).

### 3.1 `fleets`

One row per fleet (a fishery that removes catch, or a survey that does not).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `fleet` | chr | yes | no | | Name used in every other table |
| `type` | chr | | no | `"fishery"` if the fleet has catch rows, else `"survey"` | `"fishery"` removes catch; `"survey"` has no catch rows |
| `units` | chr | | survey: yes | from `catch` | Catch units, `"weight"` or `"numbers"` |
| `label` | chr | | yes | `fleet` | Long description for plots and tables |
| `area` | chr | | yes | NA | Reserved (#234): area fished; NA = the only area. Non-NA rejected by setup until stage 11b |

### 3.2 `catch`

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `fleet` | chr | yes | no | | A `fleets` row of type `"fishery"` |
| `year` | int | yes | no | | Calendar year |
| `month` | int | yes | yes | NA | 1-12; NA when `season` is given or the catch is annual |
| `season` | int | yes | yes | NA | A season of the `seasons` table; NA when `month` is given or annual |
| `value` | dbl | | no | | Catch, `>= 0` |
| `units` | chr | | no | the fleet's `units` | `"weight"` or `"numbers"`; one value per fleet |

Weight is in the units implied by the length-weight relationship (as in
0.2.0); numbers in the units of recruitment. Zero rows are allowed and mean
"no catch"; a missing row also means no catch.

### 3.3 `indices`

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `index` | chr | yes | no | | Series name (one catchability per series by default) |
| `fleet` | chr | | no | | Fleet that collected the series; its selectivity is the index's default selectivity (section 5.6) |
| `year` | int | yes | no | | Calendar year |
| `month` | int | yes | yes | NA | As in `catch` |
| `season` | int | yes | yes | NA | As in `catch` |
| `value` | dbl | | no | | Index value, `> 0` |
| `sd_log` | dbl | | no | from `cv` | Standard deviation of log(value), `> 0` |
| `units` | chr | | no | `"numbers"` | `"weight"` (biomass index) or `"numbers"` |

`opal_data()` also accepts `cv` instead of `sd_log` and stores
`sd_log = sqrt(log(1 + cv^2))` (message `data_index_cv`). Giving both is an
error.

### 3.4 `compositions`

Length and weight compositions, long form, each sample on its own bins
(generalised size compositions, i.e. 0.2.0's second composition bin scheme).
A sample is the set of rows sharing (`fleet`, `type`, `year`, `month`,
`season`, `sex`).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `fleet` | chr | yes | no | | Any fleet (fishery or survey) |
| `type` | chr | yes | no | | `"length"` or `"weight"` |
| `year`, `month`, `season` | int | yes | as in `catch` | | Time |
| `sex` | chr | yes | yes | NA | Reserved (#234): `"female"`, `"male"`; NA = sexes combined. Non-NA rejected by setup until stage 11a |
| `bin_lower` | dbl | yes | no | | Lower edge (cm or weight units) |
| `bin_upper` | dbl | | no | | Upper edge; within a sample, bins are contiguous and increasing |
| `count` | dbl | | no | | Count or pseudo-count, `>= 0` |

The sample size is the sum of `count` over the sample. Effective sample
sizes, tail pooling, robustification and the likelihood are configuration
(the `likelihood` table, section 5.10). Samples whose counts sum to zero are
dropped with message `data_comp_empty`.

### 3.5 `seasons`

The season-to-month table, needed only when a table uses `season`.

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `season` | int | yes | no | | Season number |
| `month` | int | yes | no | | A month (1-12) belonging to the season; each month in at most one season |

Default when a table uses seasons and none is given: `n` equal seasons of
`12 / n` consecutive months from January, `n` the largest season number
(message `data_seasons_default`; error `data_seasons_uneven` when 12 is not a
multiple of `n`).

### 3.6 Not data tables

Conditional age-at-length, covariates, tag releases and recaptures, and
genetic samples are not `opal_data()` tables in v7 (#234). Passing one is an
error naming it as planned (message `data_table_planned`); each is added
later with its own contract bump.

## 4. Time: from calendar data to steps and fractions

The rules of #235, as setup applies them.

### 4.1 Calendar time of a data row

| Data time | `t` |
|---|---|
| `year`, `month = m` | `year + (m - 0.5) / 12` (month midpoint) |
| `year`, `season = s` | midpoint of the season's months (from `seasons`) |
| `year` only (annual) | `year + 0.5` (mid-year) |

Months before `year_start_month` are converted to the model year in which
they fall (section 4.2) before the step is found.

### 4.2 Model year and steps

* `year_start_month` (setting, default 1). A model year runs from
  `year_start_month` to the month before it and is named by the calendar year
  in which it ends (as `mfcl_to_opal()` does): with `year_start_month = 10`,
  October 2020 - September 2021 is model year 2021.
* `dt` (setting) is the constant step length in years; `1 / dt` and `12 * dt`
  are whole numbers (annual, half-yearly, four-monthly, quarterly, ... ,
  monthly). Step `s` covers `[t_s, t_s + dt)`.
* A row's step is the step containing `t`; its default fraction is
  `f = (t - t_s) / dt`. Fractions are exact (no rounding to a grid).

Worked examples (from #235): annual, month 7: `f = 0.542`; annual, NA:
`0.5`; quarterly, month 2: Q1, `0.5`; quarterly, month 3: Q1, `0.833`;
monthly: always `0.5`.

### 4.3 Catch coarser or finer than the step

| Case | Default | Option | Message |
|---|---|---|---|
| Coarser (annual catch, quarterly `dt`) | Equal split across the year's steps: one `timing` row per step with `share = 1 / n` | Any shares per fleet and step | `config_catch_split` |
| Finer (monthly catch, annual `dt`), `pope` or `harvest_rate` | One pulse per fleet and step at the catch-weighted mean of the month midpoints | One pulse per month with catch (`share` = that month's catch / step catch); a different within-step model, not a closer approximation of continuous F | `config_catch_pulse_month` |
| Finer, `continuous` | One interval `[0, 1)` per fleet and step | Piecewise-constant F: one interval per month (or other interval) with catch; Baranov within each interval, solved jointly per step | none |
| Widely spread catch summarised by one pulse or interval | | | `config_catch_spread` (warning) when the catch-weighted SD of the month midpoints in a step exceeds `catch_spread_warning * dt` (setting, default `1/6`; a uniform spread over more than ~58% of the step) |

### 4.4 Event order at one instant

1. Settlement (from spawning at an earlier instant).
2. Records: spawning output, then observations (indices, compositions).
3. Catch: pulses at one fraction are simultaneous (harvest rates or F from
   the same numbers, as 0.2.0), so fleet order does not matter.
4. End-of-step transitions (movement at `f = 1`, then ageing with the plus
   group).

`f = 1` is the step end, after ageing: spawning there uses post-ageing
numbers, and settlement there from spawning at the same instant follows that
spawning record. The legacy preset puts spawning and settlement at `f = 1`
(0.2.0: spawning biomass of year y+1 from start-of-year numbers, before that
year's recruits enter). Recorded numbers therefore see the numbers before
that instant's catch, which reproduces 0.2.0 when everything is at `f = 0`.

### 4.5 Biology versions and the interpolation switch

* One biology version (length-at-age and its SD, age-length key, weight,
  length selectivity at age) per distinct event fraction, partition group and
  growth version (DESIGN.md §5.6).
* `biology_timing = "auto"` (default): exact versions, unless their number
  of distinct fractions would exceed the points of the biology grid within a
  step (`12 * dt / biology_grid_months + 2`: 14 annual, 5 quarterly, with the
  default monthly grid). Setup then computes biology at the grid points (the
  month midpoints plus step start and end) and interpolates linearly between
  them, with message `setup_biology_interpolated`. Events stay at their exact
  fractions; month-dated events fall on grid points.
* `"exact"` and `"interpolated"` force either. Snapping events to the grid
  is not offered.

### 4.6 Observations and fishery compositions

* Indices and survey compositions are point events at their own fraction.
* A fishery composition's expectation is selectivity times numbers at age
  at the observation's fraction (after mortality up to it), converted to
  length or weight with growth at that time (`form = "snapshot"`).
* Where a composition covers several catch pulses of its fleet, or under
  `continuous`, the default is `"catch_weighted"`: the composition of the fish
  removed, summed over the pulses it covers (integrated over the step under
  Baranov), with lengths at the observation time.
* `length_time = "observation"` (default): one age-length key at the
  observation time; `"pulse"`: each pulse's or interval's catch converted with
  the key at its own time, then summed.
* Both are per-fleet `likelihood` columns (section 5.10).
* Catch weight-at-age uses biology at the time of removal: the pulse's
  fraction for pulses; under `continuous`, mid-step biology (as SS3's
  mid-season weight), or each catch interval's midpoint when the step is
  split into intervals.

## 5. Configuration tables

Built by `opal_config()` with defaults from the data; written by the verbs
(section 6) or edited directly.

### 5.1 `calendar`

One row per step.

| Column | Type | Key | NA | Meaning |
|---|---|---|---|---|
| `step` | int | yes | no | 1, 2, ... |
| `year` | int | | no | Model year (named by the calendar year it ends in) |
| `season` | int | | no | Step within the model year, `1 .. 1/dt` |
| `t_start` | dbl | | no | Calendar time of the step start |
| `dt` | dbl | | no | Step length in years (constant) |

Built from `first_year`, `last_year`, `dt` and `year_start_month`
(settings). Not edited directly: change the settings.

### 5.2 `settings`

One row per scalar setting. `target` is NA for a global setting.

| Column | Type | Key | NA | Meaning |
|---|---|---|---|---|
| `setting` | chr | yes | no | Name (below) |
| `target` | chr | yes | yes | NA, or the fleet, quantity or pool it applies to |
| `value` | list | | no | Length-one value of the setting's type |

| Setting | Type | Default | Allowed | 0.2.0 engine |
|---|---|---|---|---|
| `dt` | dbl | 1 (message `config_dt_default`) | `1/dt`, `12*dt` whole | any |
| `year_start_month` | int | 1 | 1-12 | any |
| `first_year`, `last_year` | int | data range | | any |
| `first_catch_step` | int | 1 | step | any (0.2.0 `first_yr_catch`) |
| `catch_method` | chr | what the engine runs (section 5.13): `"harvest_rate"` in stage 1a, with message `config_catch_method_default` | `"harvest_rate"`, `"pope"`, `"continuous"` | `"harvest_rate"` only |
| `newton_steps` | int | 3 | `>= 1` | n/a (stage 10) |
| `f_cap` | dbl | 2 (prototype value; set at stage 10) | `> 0` | n/a |
| `catch_penalty_cv` | dbl | 0.05 (prototype value; set at stage 10) | `> 0` | n/a |
| `catch_spread_warning` | dbl | 1/6 | `> 0` | any |
| `biology_timing` | chr | `"auto"` | `"auto"`, `"exact"`, `"interpolated"` | exact at `f = 0` only |
| `biology_grid_months` | int | 1 | divides `12 * dt` | n/a (stage 5) |
| `n_age` | int | from biology inputs | `>= 2` | any |
| `min_age` | dbl | `dt` (one step) | age of the first class, in years | any |
| `length_bin_start`, `length_bin_width` | dbl | from data | cm; `> 0` width | any |
| `length_bin_count` | int | from data | `>= 1` | any |
| `weight_bin_start`, `weight_bin_width`, `weight_bin_count` | as above | from data (only with weight compositions) | weight unit of the length-weight relationship (kg) | any |
| `composition_edge_tol` | dbl | `1e-8 * bin width` | `>= 0` | any |
| `composition_allow_misaligned` | lgl | FALSE | | any |
| `growth_plus_group` | chr | `"none"` | `"none"`, `"ss3_approximation"` | any |
| `initial_state` | chr | `"equilibrium"` | `"equilibrium"`, `"equilibrium_catch"`, `"solve_initial_f"`, `"depletion"`, `"spin_up"` | `"equilibrium"` (stage 9 for the rest) |
| `prior_mapped_only` | lgl | FALSE | | any |

The model length and weight grids are uniform in 0.2.0, hence settings
rather than a bin table.

### 5.3 `partitions` and `partition_groups`

The partition axis of #233: `N[age, p]` over the rows of `partitions`;
length one in every current model.

`partitions`:

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `partition` | chr | yes | no | `"all"` | Name |
| `sex` | chr | | yes | NA | `"female"`, `"male"`; NA = not split by sex |
| `area` | chr | | yes | NA | Area name |
| `morph` | chr | | yes | NA | Growth morph |
| `natal_origin` | chr | | yes | NA | Natal origin (an area name) |

`partition_groups` (sets of partitions that tables address):

| Column | Type | Key | NA | Meaning |
|---|---|---|---|---|
| `group` | chr | yes | no | Group name |
| `partition` | chr | yes | no | A member partition |

Group `"all"` always exists, holds every partition and cannot be redefined.
Every table with a `group` column defaults it to `"all"`. More than one
partition row, or a non-NA `sex`, `area`, `morph` or `natal_origin`, is
rejected by setup until stage 11a (sex), 11b (area) or later (morph, natal
origin).

### 5.4 `timing`

One row per timed event pattern. The fractions actually used; data set the
defaults (section 4), the legacy preset writes 0.2.0's.

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `process` | chr | yes | no | | `"catch"`, `"index"`, `"composition"`, `"spawning"`, `"movement"` |
| `target` | chr | yes | yes | | Fleet (catch, composition), index (index), pool (spawning); NA for movement |
| `step` | int | yes | yes | NA | Step; NA = every step not listed for this process and target |
| `fraction` | dbl | yes | no | | Event time, or interval start (continuous F) |
| `fraction_end` | dbl | | yes | NA | Interval end for `continuous` (`> fraction`, `<= 1`); NA for pulses and records |
| `share` | dbl | | yes | 1 | Catch only: share of the fleet's step catch taken by this pulse or interval; shares sum to 1 per fleet and step |
| `origin` | chr | | no | | `"data"`, `"default"`, `"preset"`, `"user"` (informational) |

Settlement times are in `recruitment` (section 5.7); biology has no timing
rows (its versions follow the events, section 4.5). `opal_config()` writes
one row per observation step for indices and compositions, so every fraction
in use is visible.

0.2.0 engine: catch at `f = (s-1)/n_season` (`f = 0` when `n_season = 1`),
indices and compositions at `f = 0`, spawning at `f = 1`, no movement.
Anything else: stage 6 (catch and observations), stage 7 (spawning),
stage 11b (movement).

### 5.5 `versions`

One row per version of a varying quantity (DESIGN.md §5.5).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `quantity` | chr | yes | no | | Section 7.2 |
| `version` | chr | yes | no | | Version name (default: the target's name, or `"base"`) |
| `form` | chr | | no | | Functional form (section 7.2) |
| `basis` | chr | | yes | | `"length"` or `"age"` for vectors given at length or age |
| `deviation` | chr | | no | `"none"` | `"none"`, `"iid"`, `"random_walk"`, `"ar1"` |
| `effect` | chr | | no | `"fixed"` | `"fixed"` (penalised) or `"random"` (Laplace) |

Selectivity has two components (`selectivity_length`, `selectivity_age`),
each with its own versions; `form = "none"` switches one off; both active
multiply (stage 5). 0.2.0 runs exactly one active component per fleet.

### 5.6 `version_map`

Which version applies to each target at each step, by partition group.

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `quantity` | chr | yes | no | | As in `versions` |
| `target` | chr | yes | yes | | Fleet, index or pool; NA for population quantities |
| `step` | int | yes | yes | NA | NA = every step not listed for this quantity, target and group |
| `group` | chr | yes | no | `"all"` | Partition group |
| `version` | chr | | no | | A `versions` row of this quantity |

Patterns as rows: time-invariant (one row, `step = NA`), mirror (two targets,
one version), blocks (rows per step range), seasons (rows per step by
season), partition-specific (rows per group). Default: each fleet's
selectivity is its own version; an index uses the version of its `fleet`
(`indices.fleet`); catchability one version per index.

0.2.0 engine: one version per (quantity, target, group) with `step = NA`;
blocks, seasons and per-step rows are rejected until stage 5 (selectivity)
or 8 (catchability, growth, natural mortality); several groups until 11a/11b.
A mirror between fleets with no time pattern runs (the adapter writes it as
shared parameters).

### 5.7 `recruitment` (L)

One row per entry of the spawning-to-settlement link (DESIGN.md §5.4).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `pool` | chr | yes | no | `"stock"` | Spawning pool whose output settles |
| `delay` | int | yes | no | 0 | Steps from the spawning event to settlement |
| `fraction` | dbl | yes | no | spawning fraction | Settlement fraction in the settlement step |
| `group` | chr | yes | no | `"all"` | Partition group the recruits enter |
| `share` | dbl | | no | 1 | Share of the pool's output in this entry |
| `deviations` | chr | | no | `"per_step"` | Deviation map: `"per_step"` (one per settlement step), `"per_year"` (one per model year), `"per_event"` |

Shares of a pool sum to 1 (across groups, sex ratio of recruits included).
Settlement enters age class 1. Legacy preset: one row
(`"stock"`, 0, 1, `"all"`, 1, `"per_step"`). Anything else: stage 7.

### 5.8 `spawning` (W)

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `group` | chr | yes | no | `"all"` | Partition group contributing |
| `pool` | chr | yes | no | `"stock"` | Spawning pool |
| `output` | chr | | no | `"spawning_potential"` | `"spawning_potential"` (supplied, else sex ratio x maturity x fecundity) or `"mature_biomass"` |
| `share` | dbl | | no | 1 | Share of the group's output in the pool |

The spawning fraction is a `timing` row (`process = "spawning"`,
`target = pool`). Each pool has its stock-recruit parameters (`parameters`
with `target = pool`). 0.2.0 runs one pool from group `"all"`.

### 5.9 `parameters`

One row per element of every estimated or fixed numeric input, including
fixed biology vectors (fixed inputs belong in the configuration, invariant 8).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `parameter` | chr | yes | no | | Name (section 8.2) |
| `target` | chr | yes | yes | NA | Fleet, index or pool; NA for population parameters |
| `version` | chr | yes | yes | NA | Version of the parameter's quantity; NA = the only one |
| `group` | chr | yes | no | `"all"` | Partition group |
| `index` | int | yes | no | 1 | Element: age class, length bin, step, or form slot |
| `init` | dbl | | no | | Value in the table unit (section 5.12), e.g. annual M, length in cm, steepness |
| `transform` | chr | | no | from section 5.12 | Estimation transform: `"none"` or `"log"` |
| `lower`, `upper` | dbl | | no | `-Inf`, `Inf` (or the 0.2.0 rule of `get_bounds()`) | Bounds on the estimation scale (after `transform` and the engine conversion of section 5.12), as 0.2.0 |
| `estimate` | lgl | | no | FALSE | Estimated? |
| `share` | chr | | yes | NA | Elements with the same non-NA `share` within a `parameter` are one estimated parameter (0.2.0's map levels); NA = its own |
| `phase` | int | | yes | NA (= 1) | First phase in which the element is free (cumulative form) |
| `random` | lgl | | no | FALSE | Integrated out as a random effect |
| `prior` | chr | | no | `"none"` | `"none"`, `"normal"`, `"lognormal"`, `"student"`, `"beta"` |
| `prior_par1`, `prior_par2` | dbl | | yes | NA | Prior parameters on the estimation scale (a prior on the natural scale is a different density), as `evaluate_priors()` |
| `prior_lambda` | dbl | | no | 1 | Prior weight |

Values are in fishery terms (annual rates, ages in years, lengths in cm);
the adapter converts them to the engine's per-step, estimation-scale values
(section 5.12). Bounds and priors stay on the estimation scale, where the
engine applies them.

### 5.10 `likelihood`

One row per data component and target (DESIGN.md §9: weights here, prior
lambdas in `parameters`).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `component` | chr | yes | no | | `"index"`, `"length_composition"`, `"weight_composition"`, `"recruitment"`, `"initial_recruitment"`, `"prior"`, `"penalty"` (`"catch"` reserved for catch with error) |
| `target` | chr | yes | yes | | Index (index), fleet (compositions); NA for scalar components |
| `use` | lgl | | no | TRUE | FALSE leaves the target's data out of the likelihood |
| `lambda` | dbl | | no | 1 | Likelihood weight, `>= 0` |
| `distribution` | chr | | yes | index `"lognormal"`; compositions `"multinomial"` | Section 7.1 |
| `var_adjust` | dbl | | yes | 1 | Compositions: effective n = min(n, `n_cap`) / `var_adjust` |
| `n_cap` | dbl | | yes | NA | Cap on n before `var_adjust` |
| `add_to_comp` | dbl | | yes | `1e-8` | Robustifying constant added to proportions (one value per component in 0.2.0) |
| `min_size`, `max_size` | dbl | | yes | grid ends | Lower edges of the first and last model bins kept; observations outside are pooled or dropped per `tails` |
| `tails` | chr | | yes | `"accumulate"` | `"accumulate"` or `"truncate"` |
| `form` | chr | | yes | `"auto"` | Fishery compositions: `"auto"` (catch-weighted when several pulses or continuous F, else snapshot), `"snapshot"`, `"catch_weighted"` |
| `length_time` | chr | | yes | `"observation"` | `"observation"` or `"pulse"` |

0.2.0 engine: `form` resolving to snapshot of the step's single pulse (the
0.2.0 prediction), `length_time = "observation"`; else stage 6.

### 5.11 `outputs`

ADREPORTed quantities.

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `quantity` | chr | yes | no | | `"spawning_biomass"`, `"unfished_spawning_biomass"`, `"static_depletion"`, `"dynamic_depletion"`, `"recruitment"`, `"numbers"` |
| `adreport` | lgl | | no | TRUE for the first four, FALSE otherwise | ADREPORT it |
| `by_partition` | lgl | | no | FALSE | Per partition (opt-in; cost grows with the reported count) |

0.2.0 engine: exactly the default rows; other choices rejected until
stage 1b.

### 5.12 Units: table values and engine scales

`init` holds the table unit; the adapter computes the engine value. Products
with `dt` are exact for `dt` = 1, 1/2, 1/4; logarithms and the selectivity
conversion are not bit-exact, so `opal_from_legacy()` relies on the legacy
record for identity (section 8.4) and the recompute-path test uses
`all.equal()`.

| `parameter` | Table unit | Engine value (0.2.0 name) |
|---|---|---|
| `B0` | unfished spawning output (t, or numbers x spawning potential) | `log(B0)` (`log_B0`) |
| `steepness` | proportion | `log` (`log_h`) |
| `sigma_r` | SD of log recruitment | `log` (`log_sigma_r`) |
| `recruitment_deviation`, `initial_deviation` | log-scale deviation | unchanged (`rdev_y`, `init_rdev_a`) |
| `recruitment_bias_adjustment`, `initial_bias_adjustment` | proportion | unchanged (`bias_adj_y`, `init_bias_adj_a`) |
| `initial_f` | annual instantaneous F | `log(F * dt)` (`log_init_F_f`, per step) |
| `catchability` | q relative to the index's centred prediction (0.2.0 centres log predictions per index) | `log` (`log_cpue_q`) |
| `index_creep` | increment per index observation (0.2.0) | unchanged (`cpue_creep`) |
| `index_extra_sd` | SD added to `sd_log` (0 = none) | `log` (`log_cpue_tau`; 0 -> `-Inf`) |
| `index_hyperstability` | exponent on vulnerable numbers | `log` (`log_cpue_omega`) |
| `length_comp_theta`, `weight_comp_theta` | Dirichlet(-multinomial) dispersion | `log` (`log_lf_tau`, `log_wf_tau`) |
| `selectivity` | per form: logistic = SS3 pattern 1 (inflection, width 50-95%); double normal = SS3 pattern 24 (peak, top, ascending and descending widths, start, end); cm, or years for an age basis | `convert_ss3_selex_to_rtmb()` with the model length bins (age basis: ages in steps) (`par_sel` slots 1-6) |
| `selectivity` (double Richards) | engine slots (no fishery-term form exists in 0.2.0) | unchanged |
| `selectivity_at_age` | proportion | unchanged (`sel_fa_external`) |
| `growth_L1`, `growth_L2`, `growth_L0` | cm | `log` (`log_L1`, `log_L2`, `log_L0`) |
| `growth_k` | per year | `log(k * dt)` (`log_k`) |
| `growth_k_multiplier` | multiplier at an age | `log` (`log_k_mult`) |
| `growth_rmax`, `growth_k_cessation` | per year | `log(x * dt)` (`log_rmax`, `log_k_gc`) |
| `growth_t50`, `growth_age_offset` | years | `/ dt` (steps) (`t50_gc`, `growth_age_offset`) |
| `growth_ref_age_1`, `growth_ref_age_2` | years | age class on the engine's age axis, `age / dt` from `min_age` (`A1`, `A2`) |
| `growth_richards_b` | shape | unchanged |
| `growth_cv_1`, `growth_cv_2` | CV | `log` (`log_CV1`, `log_CV2`) |
| `growth_sd_1`, `growth_sd_2` | cm | `log` (`log_SD1`, `log_SD2`) |
| `natural_mortality` | annual M | `M * dt` (`M`, per step) |
| `maturity`, `sex_ratio`, `spawning_potential`, `fecundity` | proportion or relative units | unchanged |
| `weight` | kg (length-weight unit) | unchanged |
| `length_weight_a`, `length_weight_b` | W = a L^b, L in cm | unchanged (`lw_a`, `lw_b`) |
| `movement` | annual rate | per step (stage 11b) |

`index` of an age-indexed element is the age class (age `min_age + (index - 1) * dt` years);
of a length-indexed element, the model length bin.

### 5.13 Defaults that follow the engine

Defaults are what the engine of the current stage runs (project lead,
milestone 1). `opal_config()` says which is used and that it changes with
those stages (message `config_catch_method_default`).

| Default | Stage 1a (0.2.0 engine) | From stage 6 | From stage 10 |
|---|---|---|---|
| `catch_method` | `"harvest_rate"` | `"pope"`: one pulse per fleet and step at its catch-weighted month (section 4.3), biology at the pulse's time | `"continuous"` (3 Newton steps; `f_cap`, `catch_penalty_cv`) |
| Catch timing | `f = 0` | data-driven pulses (section 4.3) | one interval `[0, 1)` per fleet and step |
| Index and composition timing | `f = 0` | data-driven fractions (section 4.1) | same |
| Spawning, settlement | `f = 1` | same (stage 7 adds data-driven spawning months) | same |
| Catch weight-at-age | start of step | biology at the pulse's time | mid-step biology (as SS3's mid-season weight), or each catch interval's midpoint when the step is split into intervals |

`"pope"` and `"continuous"` are accepted by the schema in stage 1a and
rejected by `opal_setup()` with the stage that adds them
(`stage_catch_method`). A configuration written in stage 1a keeps its
timing rows when later stages change the defaults.

## 6. Functions and the rows they write

All verbs take an `opal_config` first and return it (pipeable), hold no
state, and only write the rows listed (principle 1, invariant 10). Each is
equivalent to a direct table edit (key test of stage 1a). `by` constructors
return an `opal_by` object and write nothing themselves.

### 6.1 Constructors and setup

```r
opal_data(fleets = NULL, catch = NULL, indices = NULL, compositions = NULL,
          seasons = NULL)
opal_config(data, dt = NULL, catch_method = NULL,
            preset = c("default", "legacy"), biology = NULL,
            year_start_month = 1L)
biology(natural_mortality, growth, growth_cv, maturity, length_weight,
        steepness, sigma_r = 0.6, sex_ratio = NULL, n_age = NULL)
opal_setup(cfg)
opal_from_legacy(data, calendar, parameters = NULL, map = NULL,
                 bounds = NULL, random = character(), phases = NULL)
```

* `opal_data()`: validates and stores the tables of section 3; `fleets`
  defaults to the fleets named in the other tables.
* `opal_config()`: `dt = NULL` uses 1 with a message; `catch_method = NULL`
  uses the default the engine runs (section 5.13; `"harvest_rate"` in stage
  1a). Writes every table of section 5 with defaults, the engine-dependent
  ones as section 5.13 says; the `parameters` defaults are #246's rules
  (initial values derived from the data and `biology`).
* `biology()`: the biological inputs a new stock supplies (#246); returns
  `parameters` and `versions` rows for growth, its variability, M, maturity,
  length-weight, steepness and sigma_R. Argument details are #246's.
* `opal_setup()`: validates (section 9), derives the event schedule and
  biology versions, and in stage 1a calls the adapter (section 8). Returns an
  `opal_setup` that `opal_obj()` accepts (`opal_obj(setup)`).
* `opal_from_legacy()`: a 0.2.0 data list (plus parameter list and map) to
  an `opal_config` with the legacy preset. `calendar` is a calendar table
  (section 5.1) with one row per 0.2.0 model year index `y`, or
  `list(first_year =, dt =, year_start_month = 1)`.

### 6.2 Verbs

| Verb | Signature | Rows written |
|---|---|---|
| `timing()` | `timing(cfg, process, target = NULL, fraction, steps = NULL, fraction_end = NULL, share = NULL)` | `timing`: replaces the rows of (`process`, `target`, `steps`) |
| `recruitment()` | `recruitment(cfg, pool = "stock", delay = 0L, fraction = NULL, group = "all", share = 1, deviations = "per_step")` | `recruitment`: replaces the pool's rows; `versions`/`parameters` for `recruitment_deviation` when `deviations` changes the count |
| `vary()` | `vary(cfg, quantity, target = NULL, by)` | `versions`, `version_map` for (`quantity`, `target`); `parameters` rows for new versions (copied from the base version) or deviations |
| `blocks()` | `blocks(breaks)` (first model year of each block after the first) | via `vary()`: one version per block, `version_map` rows per step |
| `seasons()` | `seasons()` | via `vary()`: one version per season of the step, rows per step |
| `devs()` | `devs(type = "iid", years = NULL, effect = "fixed")` | via `vary()`: `versions.deviation`/`effect`; `parameters` deviation and SD rows |
| `mirror()` | `mirror(of)` | via `vary()`: `version_map` rows pointing `target` to `of`'s version; removes `target`'s own version and parameters |
| `partitions()` | `partitions(groups)` | via `vary()`: one version per group, `version_map` rows per group |
| `process_error()` | `process_error(cfg, quantity, type = "iid", effect = "random", sigma = NULL)` | `versions.deviation`/`effect` of the quantity; `parameters` SD row (`sigma`, fixed if given); `quantity = "survival"` adds a deviation version on numbers at age |
| `initial_state()` | `initial_state(cfg, method = "equilibrium", initial_f = NULL, deviations = NULL, depletion = NULL)` | `settings.initial_state`; `parameters` rows `initial_f`, `initial_deviation`, `initial_depletion` |
| `partition()` | `partition(cfg, sex = NULL, areas = NULL, morphs = NULL)` | `partitions` (product of the levels), `partition_groups` (one group per level) |
| `move()` | `move(cfg, from, to, fraction = 1, by = NULL)` | `timing` (`process = "movement"`), `versions`/`version_map` (`quantity = "movement"`), `parameters` (movement rates) |
| `spawning()` | `spawning(cfg, pool = "stock", group = "all", fraction = NULL, output = "spawning_potential", share = 1)` | `spawning` rows of (`group`, `pool`); `timing` spawning row if `fraction` given |
| `weights()` | `weights(object, component, target = NULL, lambda = NULL, var_adjust = NULL, n_cap = NULL, distribution = NULL, use = NULL)` | `likelihood` columns given, for (`component`, `target`) |
| `priors()` | `priors(cfg, parameter, target = NULL, prior, par1, par2, lambda = 1, index = NULL)` | `parameters` prior columns of the matched rows |

`weights()` is the S3 method `weights.opal_config()` of `stats::weights()`,
so loading opal masks nothing. Verb names are open question §11 of
DESIGN.md; naming concerns are raised in the verbs' PR (#244), not here.

## 7. String option names

### 7.1 Integer codes in 0.2.0 and their names

| 0.2.0 field | Code | Name | Where the name lives |
|---|---|---|---|
| `sel_type_f` | 1 | `"logistic"` | `versions.form` (selectivity) |
| | 2 | `"double_normal"` | |
| | 3 | `"double_richards"` | |
| `sel_basis_f` | 1 (or absent) | `"length"` | quantity `selectivity_length` (`selectivity_age` form `"none"`) |
| | 2 | `"age"` | quantity `selectivity_age` (`selectivity_length` form `"none"`) |
| `catch_units_f` | 1 | `"weight"` | `fleets.units`, `catch.units` |
| | 2 | `"numbers"` | |
| `cpue_data$units` | 1 | `"weight"` | `indices.units` |
| | 2 | `"numbers"` | |
| `cpue_switch` | 0 | `use = FALSE` (all indices) | `likelihood` (`component = "index"`) |
| | > 0 | `use = TRUE`, `distribution = "lognormal"` | |
| `lf_switch`, `wf_switch` | 0 (or absent) | `use = FALSE` | `likelihood` (`"length_composition"`, `"weight_composition"`) |
| | 1 | `"multinomial"` | `likelihood.distribution` |
| | 2 | `"dirichlet"` | |
| | 3 | `"dirichlet_multinomial"` | |
| `removal_switch_f` | 0 | `use = TRUE` | `likelihood.use` (both composition components) |
| | 1 | `use = FALSE` | |
| `get_bias_adj_vector(do_rec_bias_ramp)` | 0 / 1 | FALSE / TRUE (logical argument) | function argument (#245) |

Already strings in 0.2.0, kept with these names: `growth_model` (`"vonB"`
→ `"von_bertalanffy"`, `"richards"`, `"cessation"`), `growth_sd_model`
(`"cv"`, `"sd"`), prior `type` (`"normal"`, `"lognormal"`, `"student"`,
`"beta"`, `"none"`), `lf_tails`/`wf_tails` (`"accumulate"`, `"truncate"`),
`growth_plus_group_adjust` (logical → `growth_plus_group`).

Exported functions taking a code (`sel_length(sel_type)`,
`convert_ss3_selex_to_rtmb(sel_type_f)`, `convert_rtmb_selex_to_ss3(sel_type_f)`)
accept the names; integers keep working with a deprecation warning for one
release (#245, message `fn_integer_code_deprecated`).

### 7.2 Quantities and forms

| Quantity | Forms | `basis` | Parameters (section 8.2) |
|---|---|---|---|
| `selectivity_length`, `selectivity_age` | `"logistic"`, `"double_normal"`, `"double_richards"`, `"fixed"` (values given), `"none"` | | `selectivity` (slots 1-6), `selectivity_at_age` (`"fixed"`) |
| `catchability` | `"centred"` (0.2.0), `"analytic"` (see note) | | `catchability`, `index_creep`, `index_extra_sd`, `index_hyperstability` |
| `growth` | `"von_bertalanffy"`, `"richards"`, `"cessation"` | | `growth_L1`, `growth_L2`, `growth_k`, `growth_k_multiplier`, `growth_richards_b`, `growth_L0`, `growth_rmax`, `growth_k_cessation`, `growth_t50`, `growth_ref_age_1`, `growth_ref_age_2`, `growth_age_offset` |
| `growth_variability` | `"cv"`, `"sd"` | | `growth_cv_1`, `growth_cv_2`, `growth_sd_1`, `growth_sd_2` |
| `natural_mortality`, `maturity`, `fecundity`, `weight`, `spawning_potential`, `sex_ratio` | `"vector"` | `"age"` or `"length"` | same names |
| `length_weight` | `"power"` | | `length_weight_a`, `length_weight_b` |
| `stock_recruit` | `"beverton_holt"` | | `B0`, `steepness`, `sigma_r` |
| `recruitment_deviation` | `"vector"` | | `recruitment_deviation`, `recruitment_bias_adjustment` |
| `initial_state` | `"vector"` | | `initial_f`, `initial_deviation`, `initial_bias_adjustment`, `initial_depletion` |
| `composition_dispersion` | `"vector"` | | `length_comp_theta`, `weight_comp_theta` |
| `movement` | `"matrix"` | | `movement` (stage 11b) |

Note: 0.2.0 catchability is a fitted log q, centred so that it is
effectively the analytic scaling (`get_cpue_like()`); the form name is
`"centred"` (0.2.0) and `"analytic"` (floating, DESIGN.md §5.6) is accepted
for the new engine (stage 8).

## 8. Legacy preset and adapter

### 8.1 What the preset and the adapter do

* `opal_config(data, preset = "legacy")` writes 0.2.0's structure:
  `catch_method = "harvest_rate"`, catch at `f = 0`, observations at
  `f = 0`, spawning and settlement at `f = 1`, one pool, one version per
  fleet, analytic-centred catchability, the legacy likelihood defaults and
  `get_parameters()`-style initial values.
* `opal_from_legacy(data, calendar, parameters, map)` writes that structure
  plus every value of the three lists (section 8.3) and the legacy record
  (section 8.4).
* The adapter (internal, `.opal_adapter(cfg)`, removed in stage 1b) writes
  the 0.2.0 `data`, `parameters` and `map` from a configuration that passes
  `opal_setup()` validation for this engine.
* Key test (#242): for each bundled model, `identical()` between the source
  lists and the adapter's output after `opal_from_legacy()`.

| Model | Source lists | Calendar argument |
|---|---|---|
| `opal_baseline` | `opal_baseline_data`, `opal_baseline_parameters`, `opal_baseline_map` | `list(first_year = 1952, dt = 0.25)` |
| `opakapaka` | `opaka_quickstart_inputs()` (the golden model) | `list(first_year = 1949, dt = 1)` |
| `wcpo_bet` | `get_data("wcpo_bet", include_parameters = TRUE)`, map `get_map(parameters)` | `list(first_year = 1952, dt = 0.25)` |
| `io_yft` | `io_yft_data`, `io_yft_parameters`, `io_yft_map` | `list(first_year = 1, dt = 0.25)` (the simulated data have no calendar years; model years 1-64) |

The 0.2.0 model "year" `y` is a step: `wcpo_bet`, `opal_baseline` and
`io_yft` are quarterly (`n_year` 268, 268, 256 with `n_season = 1`; M already
per quarter), `opakapaka` annual. `n_season > 1` (no bundled model) is
seasons within a step: catch season `s` at `f = (s-1)/n_season`, M split
equally between them.

### 8.2 Parameter list

Each 0.2.0 parameter maps to `parameters` rows: `parameter`, `target`,
`index` and `transform` as below; `init` the value converted to the table
unit (section 5.12, inverse conversion); `lower`, `upper` and priors copied
(estimation scale); element order is R's vector order (`par_sel`
column-major).

| 0.2.0 parameter | Models | `parameter` | `target` | `index` | `transform` |
|---|---|---|---|---|---|
| `log_B0` | B O W Y | `B0` | pool `"stock"` | 1 | log |
| `log_h` | B O W Y | `steepness` | `"stock"` | 1 | log |
| `log_sigma_r` | B O W Y | `sigma_r` | `"stock"` | 1 | log |
| `log_cpue_q` | B O W Y | `catchability` | index | 1 | log |
| `cpue_creep` | B O W Y | `index_creep` | index | 1 | none |
| `log_cpue_tau` | B O W Y | `index_extra_sd` | index | 1 | log (`-Inf` = none) |
| `log_cpue_omega` | B O W Y | `index_hyperstability` | index | 1 | log |
| `log_lf_tau` | B O Y | `length_comp_theta` | fleet | 1 | log |
| `log_wf_tau` | B | `weight_comp_theta` | fleet | 1 | log |
| `rdev_y` | B O W Y | `recruitment_deviation` | NA | step | none |
| `init_rdev_a` | O Y | `initial_deviation` | NA | age class | none |
| `log_init_F_f` | O Y | `initial_f` | fleet | 1 | log |
| `par_sel` | B O W Y | `selectivity` | fleet | slot 1-6 (column) | none |
| `log_L1`, `log_L2`, `log_k` | B O W Y | `growth_L1`, `growth_L2`, `growth_k` | NA | 1 | log |
| `log_k_mult` | Y | `growth_k_multiplier` | NA | age (from `k_mult_ages`) | log |
| `richards_b` | API | `growth_richards_b` | NA | 1 | none |
| `log_L0`, `log_rmax`, `log_k_gc` | API | `growth_L0`, `growth_rmax`, `growth_k_cessation` | NA | 1 | log |
| `t50_gc` | API | `growth_t50` | NA | 1 | none |
| `log_CV1`, `log_CV2` | B O W Y | `growth_cv_1`, `growth_cv_2` | NA | 1 | log |
| `log_SD1`, `log_SD2` | API | `growth_sd_1`, `growth_sd_2` | NA | 1 | log |

Models: B `opal_baseline`, O `opakapaka` (quickstart), W `wcpo_bet`,
Y `io_yft`; API: read by `opal_model()` but in no bundled model.

Index-specific parameters given as one value for several indices (0.2.0
recycles them) are written per index; the record (section 8.4) restores the
length.

**Map.** A parameter absent from `map` has `estimate = TRUE`, `share = NA`
for every element. A map entry: NA level → `estimate = FALSE`; a level →
`estimate = TRUE`, `share` = the level's label (so 0.2.0 mirrors, e.g.
`io_yft` fleets 15-16 sharing fleet 14's selectivity levels, stay shared
parameters; rewriting them as `mirror()` is a user choice). The adapter
writes `map[[name]] <- factor(share_or_NA, levels = <recorded levels, else
first-appearance order>)` for each parameter with a recorded map entry or
any fixed or shared element. **Bounds** (`opal_obj(bounds)`) → `lower`,
`upper`; absent → `get_bounds()`'s rules at setup. **Phases** (cumulative
form) → `phase`; the explicit phase-set form has no row equivalent and is
kept in the record. **Random** names → `random = TRUE`.

### 8.3 Data list, field by field

Columns as in 8.2. "Derived" fields are computed by the adapter from the
named source with the 0.2.0 function shown, or taken from the record when
the source is unchanged (8.4).

**Dimensions and time**

| 0.2.0 field | Models | Source |
|---|---|---|
| `n_year` | B O W Y | `nrow(calendar)` |
| `first_yr` | B O W Y | record (default 1) |
| `last_yr` | B O W Y | `first_yr + n_year - 1` |
| `years` | B O W Y | `first_yr:last_yr` |
| `n_season` | B O W Y | number of legacy catch fractions per step (`timing`), 1 when all at `f = 0` |
| `first_yr_catch` | B O W Y | `settings.first_catch_step + first_yr - 1` |
| `n_fishery` | B O W Y | `nrow(fleets)` (fleet order = 0.2.0 fishery index) |
| `n_age` | B O W Y | `settings.n_age` |
| `min_age` | O Y | `settings.min_age / dt` (steps) |
| `age_a` | B O W Y | `seq(min_age / dt, by = 1, length.out = n_age)` |
| `n_index` | O Y | number of distinct `indices.index` |
| `len_bin_start`, `len_bin_width`, `n_len` | B O W Y | `settings.length_bin_*` |
| `len_lower`, `len_upper`, `len_mid` | B O Y | derived from the length settings |
| `wt_bin_start`, `wt_bin_width`, `n_wt` | B | `settings.weight_bin_*` |
| `wt_lower`, `wt_upper`, `wt_mid`, `wt_bin_edges` | B | derived from the weight settings |

**Catch and indices**

| 0.2.0 field | Models | Source |
|---|---|---|
| `catch_units_f` | B O W Y | `fleets.units` (`"weight"` 1, `"numbers"` 2) |
| `catch_obs_ysf` | B O W Y | `catch` summed per step (`calendar`), season (catch fraction) and fleet; 0 elsewhere |
| `cpue_switch` | B O W Y | `likelihood` index rows: 1 if any `use`, else 0; an index with `use = FALSE` among used ones gets `lambdas$cpue` 0 |
| `cpue_data$ts` | B O W Y | step of the row (`timing`/`calendar`) |
| `cpue_data$fishery` | B O W Y | position of `indices.fleet` in `fleets` |
| `cpue_data$index` | O Y | position of `indices.index` among the series |
| `cpue_data$units` | B O W Y | `indices.units` (1, 2) |
| `cpue_data$value` | B O W Y | `indices.value` |
| `cpue_data$se` | B O W Y | `indices.sd_log` |
| `cpue_data$year`, `$month`, `$metric` | B O W Y | record (not read by the engine; `io_yft` holds the step in `year`); default calendar year, month, `"cpue"` |

`opal_from_legacy()` places an index row at the step `ts` and the month
`cpue_data$month` when it lies in that step's months, else the step's first
month (message `legacy_month_outside_step`).

**Biology and growth** (all `parameters` rows with `estimate = FALSE` unless
the 0.2.0 parameter list holds them; `versions.basis` from the vector length,
`n_age` → age, `n_len` → length, as `resolve_bio_vector()`)

| 0.2.0 field | Models | `parameter` (index) |
|---|---|---|
| `M` | B O W Y | `natural_mortality` (age or bin; annual: `M / dt`) |
| `maturity` | B O W Y | `maturity` |
| `fecundity` | B O W Y | `fecundity` |
| `weight` | Y | `weight` |
| `spawning_potential` | Y | `spawning_potential` |
| `sex_ratio` | O Y | `sex_ratio` |
| `lw_a`, `lw_b` | B O W Y | `length_weight_a`, `length_weight_b` |
| `A1`, `A2` | B O W Y | `growth_ref_age_1`, `growth_ref_age_2` (years) |
| `k_mult_ages` | Y | `index` of the `growth_k_multiplier` rows |
| `growth_plus_group_adjust` | Y | `settings.growth_plus_group` (`TRUE` = `"ss3_approximation"`) |
| `growth_model`, `growth_sd_model` | API | `versions.form` of `growth`, `growth_variability` |
| `growth_age_offset` | API | `growth_age_offset` |
| `bias_adj_y` | O Y | `recruitment_bias_adjustment` (step) |
| `init_bias_adj_a` | O | `initial_bias_adjustment` (age class) |
| `sel_type_f` | B O W Y | `versions.form` of the fleet's selectivity (section 7.1) |
| `sel_basis_f` | API | which selectivity component is active |
| `sel_fa_external` | API | `selectivity_at_age` rows (form `"fixed"`) |

**Priors and lambdas**

| 0.2.0 field | Models | Source |
|---|---|---|
| `priors` | B O W Y | `parameters` prior columns: entries and their order from the record, else one entry per parameter with a prior other than `"none"`; `par1`/`par2` per element, `index` = position in the parameter list; shapes from the record |
| `prior_log_*_mean` | API | `prior_par1` of the parameter (read by `get_priors()`) |
| `lambdas` | API | `likelihood.lambda`: `cpue` per index, `lf`/`wf` per fleet, `rec`, `init_rec`, `prior`, `penalty` scalars; `settings.prior_mapped_only` |

**Length compositions** (`prep_lf_data()` from the length rows of
`compositions` and the `"length_composition"` likelihood rows; fleets with
`use = FALSE` are left out, as `lf_keep_fisheries`)

| 0.2.0 field | Models | Source |
|---|---|---|
| `lf_switch` | B O Y | `likelihood.distribution` (section 7.1) |
| `lf_minbin`, `lf_maxbin` | B O Y | `min_size`, `max_size` as model bin numbers |
| `lf_var_adjust` | B O Y | `var_adjust` |
| `lf_addtocomp` | O Y | `add_to_comp` |
| `lf_tails`, `lf_edge_tol` | O | `tails`, `settings.composition_edge_tol` |
| `removal_switch_f` | B O Y | `use` (record keeps 0.2.0 values) |
| `lf_obs_in`, `lf_n`, `lf_n_int`, `lf_fishery`, `lf_fishery_f`, `lf_n_f`, `lf_year`, `lf_season`, `lf_n_fi`, `lf_n_int_fi`, `lf_year_fi`, `lf_row_fi`, `n_lf`, `lf_obs_data`, `lf_obs_flat`, `lf_obs_ints`, `lf_obs_prop`, `lf_nbins`, `lf_dm_zero_n_f`, `lf_dm_zero_weight_f`, `lf_scheme_edges`, `lf_rebin_s`, `lf_scheme`, `lf_native_i`, `lf_nbins_i` | as present | derived (`prep_lf_data()`); `lf_year` is the step |

**Weight compositions** (`prep_wf_data()`, same pattern)

| 0.2.0 field | Models | Source |
|---|---|---|
| `wf_switch` | B | `likelihood.distribution` |
| `wf_minbin`, `wf_maxbin`, `wf_var_adjust` | B | `min_size`, `max_size`, `var_adjust` |
| `wf_obs_in`, `wf_n`, `wf_fishery`, `wf_fishery_f`, `wf_n_f`, `wf_year`, `n_wf`, `wf_obs_flat`, `wf_obs_ints`, `wf_obs_prop`, `wf_rebin_matrix` | B | derived (`prep_wf_data()`; `wf_rebin_matrix` from the length-weight edges) |

`opal_from_legacy()` writes `compositions` rows with
`count = obs_in * n * var_adjust` (the input counts up to rounding) at the
sample's step (month: the step's first month), so the observations exist in
calendar form; it then keeps the 0.2.0 derived fields in the record, because
re-running `prep_lf_data()` on those counts is not bit-identical (rounding;
`opal_baseline` was prepared by an earlier version).

### 8.4 The legacy record (`cfg$legacy`; internal, temporary)

Written only by `opal_from_legacy()`; internal (not a supported table, not
documented for users), removed with the adapter in stage 1b. The tables
carry the information; the record only makes the round trip bit-exact.

| Entry | Holds | Used for |
|---|---|---|
| `layout` | names and order of each list, storage mode, class, `dim`, attributes of every field (e.g. `n_season` double in B, integer in Y; `cpue_data` tibble or `data.frame`) | Output in the same shape |
| `levels` | factor levels of each map entry | `map` |
| `priors` | per entry: shape of `par1`/`par2`, storage mode of `index` | `priors` |
| `columns` | engine-unused columns (`cpue_data$year`, `$month`, `$metric`), `removal_switch_f`, `first_yr`, explicit phase sets | Restore verbatim |
| `derived` | the 0.2.0 `lf_*`/`wf_*` derived fields, with a hash of the composition rows and composition options they came from | Used while the hash matches; else recomputed (message `setup_legacy_recomputed`) |

A configuration made by `opal_config(preset = "legacy")` has no record: the
adapter then writes the fields `prep_lf_data()`/`prep_wf_data()` produce
today, in that order, with R's default storage modes.

### 8.5 Adapter tests (#242)

| Test | Path | Criterion |
|---|---|---|
| Identity | `opal_from_legacy()` then the adapter, record kept | `identical()` to the source data list, parameter list and map, each bundled model |
| Recompute | the same with `cfg$legacy` dropped: every field from the tables, compositions through `prep_lf_data()`/`prep_wf_data()` | `all.equal()` to the source lists, except the fields below; any further exception listed in the test with its reason |

Known exceptions of the recompute path (checked against the installed
0.2.0 package for this specification):

| Model | Fields | Difference | Reason |
|---|---|---|---|
| `opakapaka` | none | | compositions identical |
| `opal_baseline` | `lf_obs_flat`, `lf_obs_prop`, `lf_obs_data`, `wf_obs_flat`, `wf_obs_prop` | mean relative 1.4e-6 to 2.6e-6 | prepared by an earlier `prep_lf_data()`/`prep_wf_data()` |
| `opal_baseline`, `io_yft` | `lf_obs_ints`, `lf_n_int`, `lf_n_int_fi` | integer counts differ by 1 in a few samples | effective n recomputed from counts differs by ~1e-15, crossing a half-up rounding boundary; read only by the Dirichlet-multinomial likelihood, which these models do not use |
| all | fields absent from the source list (newer prep output, e.g. `lf_scheme`) | extra fields | compared on the source list's fields only |

## 9. Setup-message catalogue

Every message is triggered by a test (stage 1a key test). Kinds: E error,
W warning, M message. Text uses `{...}` for values; messages name tables,
rows, fleets and indices, never array positions.

### 9.1 `opal_data()`

| Id | Kind | Condition | Text |
|---|---|---|---|
| `data_missing_column` | E | required column absent | "`{table}` needs column(s) {columns}." |
| `data_extra_column` | E | unknown column | "`{table}` has unknown column(s) {columns}; allowed: {allowed}." |
| `data_table_planned` | E | a table opal_data does not hold | "`{table}` is not an opal_data table. {kind} data are planned for a later version (dev/DESIGN.md §7)." |
| `data_unknown_fleet` | E | fleet not in `fleets` | "`{table}` rows {rows} name fleet '{fleet}', which is not in `fleets`." |
| `data_fleet_type` | E | `type` not allowed | "Fleet '{fleet}' has type '{type}'; use \"fishery\" or \"survey\"." |
| `data_survey_catch` | E | catch rows for a survey | "Fleet '{fleet}' is a survey but has catch rows; make it a fishery or remove the catch." |
| `data_duplicate` | E | duplicated key | "`{table}` has {n} rows with the same {key} (first: {example})." |
| `data_time_both` | E | `month` and `season` both set | "`{table}` rows {rows} give both a month and a season; give one, or neither for annual data." |
| `data_month_range` | E | month outside 1-12 | "`{table}` rows {rows} have months outside 1-12." |
| `data_year` | E | year not whole | "`{table}` rows {rows} have years that are not whole numbers." |
| `data_season_unknown` | E | season not in `seasons` | "`{table}` uses season {season}, which is not in the season table." |
| `data_seasons_default` | M | seasons used, no table | "No season table given: using {n} equal seasons from January ({months})." |
| `data_seasons_uneven` | E | 12 not a multiple of n | "{n} seasons cannot be equal whole months; supply a season table." |
| `data_seasons_overlap` | E | month in two seasons | "Month {month} is in seasons {seasons}; each month belongs to at most one season." |
| `data_catch_negative` | E | value < 0 or NA | "Catch for fleet '{fleet}' is negative or missing in {years}." |
| `data_units` | E | unknown units | "Units '{units}' are not allowed; use \"weight\" or \"numbers\"." |
| `data_units_mixed` | E | more than one unit per fleet | "Fleet '{fleet}' has catch in both weight and numbers; use one unit per fleet." |
| `data_index_value` | E | value <= 0 or NA | "Index '{index}' has values that are zero, negative or missing in {years}." |
| `data_index_sd` | E | `sd_log` <= 0, or both or neither of `cv`/`sd_log` | "Index '{index}' needs one of `cv` or `sd_log`, positive." |
| `data_index_cv` | M | `cv` given | "Index CVs converted to SDs of log(value): sd_log = sqrt(log(1 + cv^2))." |
| `data_index_fleet` | E | `indices.fleet` unknown | "Index '{index}' names fleet '{fleet}', which is not in `fleets`." |
| `data_comp_type` | E | `type` not length/weight | "Composition type '{type}' is not allowed; use \"length\" or \"weight\"." |
| `data_comp_bins` | E | bins not contiguous/increasing in a sample | "The {type} composition for fleet '{fleet}' in {time} has bins that overlap or leave gaps." |
| `data_comp_count` | E | count < 0 or NA | "Composition counts must be zero or positive (fleet '{fleet}', {time})." |
| `data_comp_empty` | M | sample sums to zero | "{n} composition samples with no fish were dropped ({fleets})." |

### 9.2 `opal_config()` and `biology()`

| Id | Kind | Condition | Text |
|---|---|---|---|
| `config_catch_method_default` | M | `catch_method` not given | "Catch method: \"{method}\", the method this version of the engine runs. The default becomes \"pope\" at stage 6 and \"continuous\" at stage 10; set catch_method to keep a method." |
| `config_dt_default` | M | `dt` not given | "No step length given: using annual steps (dt = 1)." |
| `config_dt` | E | `1/dt` or `12*dt` not whole | "dt = {dt} does not divide the year into whole months; use 1, 1/2, 1/3, 1/4, 1/6 or 1/12." |
| `config_catch_method` | E | unknown method | "catch_method '{x}' is not known; use \"continuous\", \"pope\" or \"harvest_rate\"." |
| `config_preset` | E | unknown preset | "preset '{x}' is not known; use \"default\" or \"legacy\"." |
| `config_legacy_method` | M | legacy preset with another method | "The legacy preset with catch_method = \"{x}\" no longer reproduces opal 0.2.0." |
| `config_year_start` | M | `year_start_month != 1` | "Model years run from {month1} to {month2} and are named by the calendar year they end in; {n} rows moved to the next model year." |
| `config_outside_calendar` | W | data outside `first_year`-`last_year` | "{n} rows of `{table}` fall outside model years {first}-{last} and are not used." |
| `config_catch_split` | M | coarser catch | "Catch of {fleets} is reported for periods longer than a step; split equally across steps. Edit the catch shares in `timing` to change this." |
| `config_catch_pulse_month` | M | finer catch, one pulse | "Catch of {fleets} is reported by month; one pulse per step at the catch-weighted month. Use timing() for one pulse per month." |
| `config_catch_spread` | W | spread rule (section 4.3) | "One catch pulse summarises widely spread catch for {fleets} in {n} steps (spread SD > {x} of a step); consider monthly pulses or piecewise-constant F." |
| `config_biology_missing` | E | biological input absent (#246) | "opal_config() needs {inputs} for a new stock; give them with biology()." |
| `config_default_derived` | M | each data-derived default (#246) | "Defaults derived from the data: {list of parameter: rule}." |

### 9.3 Verbs

| Id | Kind | Condition | Text |
|---|---|---|---|
| `verb_unknown_target` | E | target not a fleet, index, pool or group | "{verb}(): '{target}' is not a {kind}; known: {names}." |
| `verb_unknown_quantity` | E | quantity not in section 7.2 | "{verb}(): '{quantity}' is not a varying quantity; known: {names}." |
| `verb_unknown_parameter` | E | parameter name unknown | "priors(): no parameter '{parameter}' in the parameters table." |
| `verb_fraction` | E | fraction outside range | "{verb}(): fraction must be in [0, 1){end}." |
| `verb_share` | E | shares do not sum to 1 | "{verb}(): shares for {target} sum to {sum}, not 1." |
| `verb_by` | E | `by` not an opal_by | "vary(): `by` must be blocks(), seasons(), devs(), mirror() or partitions()." |
| `verb_mirror_self` | E | mirror of itself or a chain loop | "mirror(): '{target}' cannot mirror '{of}' (circular)." |
| `verb_option` | E | unknown option name | "{verb}(): '{value}' is not a {option}; use {names}." |

### 9.4 `opal_setup()`: validation

| Id | Kind | Condition | Text |
|---|---|---|---|
| `setup_reference` | E | a table names an unknown fleet, index, pool, group, version or parameter | "`{table}` row {key} refers to {kind} '{name}', which does not exist." |
| `setup_integer_code` | E | integer in an option column | "`{table}`${column} takes a name ({names}), not the integer code {code}." |
| `setup_no_version` | E | quantity has no version for a target and step | "No {quantity} version applies to '{target}' in {years}; add a version_map row." |
| `setup_timing_missing` | E | event without a fraction | "No timing for {process} of '{target}' in {years}." |
| `setup_catch_shares` | E | catch shares do not sum to 1 | "Catch shares of '{fleet}' sum to {sum} in {years}, not 1." |
| `setup_fraction` | E | fraction outside range, or `f = 1` for a process that cannot use it | "{process} of '{target}' has fraction {f}; use [0, 1){one}." |
| `setup_parameter_value` | E | `init` outside bounds, NA, or wrong length for its quantity | "Parameter '{parameter}' ({target}, element {index}) is {problem}." |
| `setup_share_conflict` | E | elements sharing a level differ in estimate, bounds or transform | "Parameter '{parameter}' elements sharing '{share}' differ in {what}." |
| `setup_prior` | E | prior parameters invalid for the type | "Prior on '{parameter}' is {type} with {problem}." |
| `setup_likelihood` | E | composition options invalid (bins outside the grid, `var_adjust <= 0`, unequal `add_to_comp` within a component) | "Likelihood for {component} of '{target}': {problem}." |
| `setup_bins` | E | data bins outside the model grid, or misaligned when not allowed | "{type} bins of '{fleet}' in {time} do not align with the model grid ({detail})." |
| `setup_partition_group` | E | group empty or partition unknown | "Partition group '{group}' {problem}." |
| `setup_pool_share` | E | L or W shares do not sum to 1 | "Shares of pool '{pool}' in `{table}` sum to {sum}, not 1." |
| `setup_biology_interpolated` | M | switch of section 4.5 | "{n} event times need biology; computing biology on the {grid} grid and interpolating (biology_timing = \"exact\" to keep exact versions)." |
| `setup_legacy_recomputed` | M | composition rows or options changed since `opal_from_legacy()` | "Compositions changed since import: the engine's composition inputs are recomputed with prep_lf_data()/prep_wf_data()." |
| `legacy_month_outside_step` | M | `opal_from_legacy()` index month not in its step | "{n} index rows have a month outside their step; placed at the step's first month." |
| `fn_integer_code_deprecated` | W | integer code passed to an exported function (#245) | "{fn}(): integer {arg} codes are deprecated; use \"{name}\"." |

### 9.5 `opal_setup()`: not available on this engine

All E, text "{what} is not available on this engine until stage {n}
({stage title}); the configuration is kept and will run then."

| Id | Condition | Stage |
|---|---|---|
| `stage_catch_method` | `catch_method = "pope"` / `"continuous"` | 6 / 10 (continuous F prototype by April, #236) |
| `stage_catch_timing` | catch fraction other than `(s-1)/n_season`, or more than one pulse per fleet and step beyond 0.2.0's seasons | 6 |
| `stage_catch_interval` | `fraction_end` set (piecewise-constant F) | 10 |
| `stage_observation_timing` | index or composition fraction other than 0 | 6 |
| `stage_composition_form` | `form` resolving to catch-weighted, `length_time = "pulse"` | 6 |
| `stage_biology_timing` | biology at a fraction other than 0, `biology_timing = "interpolated"` | 5 |
| `stage_spawning` | spawning fraction other than 1, several pools, W rows other than one | 7 |
| `stage_recruitment` | L rows other than the legacy one, `deviations` other than `"per_step"` | 7 |
| `stage_versions` | version_map with per-step rows, several versions, both selectivity components active | 5 (selectivity), 8 (catchability, growth, M) |
| `stage_deviations` | `versions.deviation` other than `"none"` (except recruitment) | 5 |
| `stage_random_effects` | `random = TRUE` or `effect = "random"` beyond `opal_obj(random)` on deviations | not scheduled (DESIGN.md §5.6) |
| `stage_survival_error` | `process_error("survival")` | not scheduled |
| `stage_initial_state` | `initial_state` other than `"equilibrium"` | 9 |
| `stage_sex` | partitions by sex; `compositions.sex` non-NA | 11a |
| `stage_area` | partitions by area; `fleets.area` non-NA; movement rows | 11b |
| `stage_morph` | morph or natal-origin partitions | not scheduled |
| `stage_outputs` | `outputs` other than the default rows | 1b |
| `stage_catch_likelihood` | `likelihood` component `"catch"` | not scheduled (after April) |
| `stage_catchability_form` | catchability form `"analytic"` | 8 |
| `stage_calendar` | `year_start_month != 1` with data in a split model year, `dt` not matching the source data's step for a legacy configuration | 1b |

## 10. Decisions in schema form

| Decision | Where it lives |
|---|---|
| #233 flat partition axis, length one now | `partitions` (one row `"all"`), `partition_groups`, `group` column in `version_map`, `recruitment`, `spawning`, `parameters`; `outputs.by_partition` |
| #233 no time dimension in the state | `outputs` (ADREPORT set), Appendix A |
| #234 v7 reserves sex, areas, morph, natal origin only | `partitions` columns; `fleets.area`, `compositions.sex`; no reserved data tables (`data_table_planned`) |
| #235.1 exact fractions, monthly interpolation grid, switch at `12*dt + 2`, user-settable | section 4.5; `settings.biology_timing`, `biology_grid_months` |
| #235.2 `year_start_month`, year named by its end | `settings.year_start_month`; `calendar.year` |
| #235.3 equal seasons from January by default | `seasons` default, `data_seasons_default` |
| #235.4 coarser catch split equally, editable | `timing.share`, `config_catch_split` |
| #235.5 finer catch: one pulse at the catch-weighted month; monthly pulses; piecewise-constant F | `timing` catch rows (`fraction`, `fraction_end`, `share`); `config_catch_pulse_month`, `config_catch_spread` |
| #235.6 observation times, composition form and length time per fleet | `timing` observation rows; `likelihood.form`, `likelihood.length_time` |
| #235.7 ties | section 4.4 |
| #236 continuous F: 3 Newton steps, smooth cap and catch penalty | `settings.newton_steps`, `f_cap`, `catch_penalty_cv` |
| Default catch method follows the engine (`"harvest_rate"` in 1a, `"pope"` at stage 6, `"continuous"` at stage 10) | `settings.catch_method`, section 5.13, `config_catch_method_default` |
| Fishery-term units in tables, converted by setup | `parameters.init`, section 5.12 |
| Catch weight-at-age at the time of removal; mid-step under continuous F | section 4.6, 5.13 |
| ADREPORT set (0.2.0's four by default; per-partition opt-in) | `outputs` |
| DESIGN.md §9 weights in likelihood, prior lambdas in parameters | `likelihood.lambda`; `parameters.prior_lambda` |
| Invariant 9 string names | section 7; `setup_integer_code` |
| Invariant 10 wrappers write tables | section 6.2 |

## 11. Open questions

1. **Catchability form name.** 0.2.0's centred log q is named `"centred"`;
   is that the right user-facing name, and is floating (analytic) q a
   separate form or a setting?
2. **`f = 1` (step end).** Used by the legacy preset for spawning and
   settlement; should stage 7 keep it or move the legacy events to `f = 0` of
   the next step with a terminal step in the calendar?
3. **Default spawning fraction for the new engine** (not set by #235):
   proposed `0` for annual and sub-annual models, until stage 7 sets
   data-driven spawning months.

## 12. Issues implementing this specification

| Issue | Implements |
|---|---|
| #238 | section 3, `opal_data()`, messages 9.1 |
| #239 | `calendar`, `settings`, `opal_config()` skeleton, `catch_method` (5.1, 5.2, 6.1) |
| #240 | `parameters`, `likelihood` (5.9, 5.10) |
| #241 | `timing`, `versions`, `version_map`, `recruitment`, `spawning`, `partitions`, `outputs` (5.3-5.8, 5.11) |
| #242 | `opal_from_legacy()`, legacy preset, adapter (section 8) |
| #243 | `opal_setup()`, messages 9.4-9.5 |
| #244 | verbs (6.2), messages 9.3 |
| #245 | section 7 |
| #246 | `biology()`, data-driven defaults, `config_biology_missing`, `config_default_derived` |
| #247 | IO yellowfin long tables in the section 3 layout |
| #248 | IO yellowfin vignette |

## Appendix A. Engine notes for stage 1b

Not stage 1a work; findings of the milestone 1 prototypes (sandbox
`orchestration/opal-milestone-1/prototypes/`), for the stage 1b engine.

| Topic | Note | Evidence |
|---|---|---|
| State | `N[age, p]`, flat partition axis over `partitions` rows; same tape and run time as an age-only state for one partition, build +1-21% | partition-axis prototype: identical tapes, objective and gradient |
| Time | State carries the current step only; history (`get_numbers()`) rebuilt after the fit in one plain-R pass on request | no slower at run time than `number_ysa`; builds faster; 45-440 ms per rebuild |
| Transitions | On index sets built in R from the partition table; no dense partition-by-partition matrices on the scalar tape | dense movement would add real operations |
| Movement | Per group (sex) as one atomic `.opal_matmul()` product; age-varying movement as scalar vector sums; never atomic per age | atomic per age: build 1.9-2.2x, gradient +6-37% |
| Age-length key | Atomic products by default, batched per biology version and sex | tape -28 to -68%, gradient -7 to -72% |
| Biology versions | Exact per distinct fraction; interpolation when many (section 4.5); interpolate once per (fleet, fraction), not per pulse | 967 exact versions: gradient 407 ms; interpolation: SSB within 3.5e-5 |
| Continuous F | Baranov in log F, 3 coupled Newton steps from Pope's start, atomic products in the Newton Jacobian; smooth cap on each iterate (`x <- c - log(1 + exp(10 (c - x)))/10`, `c = log(f_cap)`) plus a lognormal catch penalty (`catch_penalty_cv`) | exact to rounding up to total F ~1; Jacobian atomic: 130 vs 449 ms; cap: non-finite 21.6% -> 0 at wide points, mode unchanged (5e-12) |
| Continuous-F catch weight | Catch weight-at-age from mid-step biology (SS3's mid-season weight), or each interval's midpoint under piecewise-constant F | project lead, milestone 1 |
| Pope | Cost proportional to pulses; does not converge to Baranov as pulses grow (equal-split pulses tend to constant catch rate) | SSB ~1e-3 to 1.2e-2 apart at 12 pulses |
| sdreport | Cost ~0.06 s per ADREPORTed value; keep the default set small, per-partition opt-in; full history from draws in plain R | 0.2.0 set 21-61 s at P = 1-8; full N hours |
| MCMC | Bound or put priors on logistic slopes; estimated F is a different model (prior on F informs stock size) | Baranov-under-MCMC prototype |

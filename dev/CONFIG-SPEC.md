# opal configuration specification (stage 1a)

The interface that stage 1a implements on today's engine: the `opal_data()`
tables, the configuration tables, the function signatures and the rows each
verb writes, the mapping from today's data list, parameter list and map, the
string names that replace integer codes, and the setup-message catalogue.
Every stage 1a pull request is checked against it (#237). The design is
`dev/DESIGN.md` (sections 2, 5-7); the decisions it records are #233
(partition axis), #234 (v7 reservations), #235 (calendar and timing) and
#236 (continuous F). The issues that implement it are #238-#248 (section 11).

Status: merged into `dev` and kept up to date with it. Stage 1a changes no numbers: the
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
10. Open questions
11. Issues implementing this specification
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
* **Row order carries no meaning.** Users never rely on it: a reordered
  table (e.g. `fleets`) gives the same model (invariant 8). Only the
  temporary adapter (section 8) turns names into 0.2.0 positions.
* **Options** are strings from a closed set (section 7). An integer code in
  a table is an error (`setup_integer_code`), as is an unknown string
  (`setup_option`).
* **Time:** `t` is a decimal calendar year (1952.25 = 1 April 1952). A
  fraction `f` places an event within a step: `t = t_start + f * dt`,
  `0 <= f < 1`. `f = 1` is the step boundary after ageing, allowed for
  spawning, settlement and movement only (section 4.4).
* **Engine support.** Rows and values the 0.2.0 engine cannot run are valid
  table content (what later stages implement); `opal_setup()` rejects them
  with a message naming the stage. Section 9.5 is the one list.

## 2. Objects and layers

| Object | Class | Made by | Holds | Level (DESIGN.md §2) |
|---|---|---|---|---|
| data | `opal_data` | `opal_data()` | the tables of section 3 | supported |
| configuration | `opal_config` | `opal_config()`, `opal_from_legacy()` | `data` (an `opal_data`), the tables of section 5, and `legacy` (section 8.4; internal, temporary) | supported |
| setup output | `opal_setup` | `opal_setup()` | the configuration (`config`), the messages issued (`messages`), the engine version and each fleet's selectivity version, and in stage 1a the adapter's `data`, `parameters`, `map`, `bounds`, `random`, `phases` (`inputs`) for `opal_obj()` | internal |

An `opal_config` is a named list of those tables. Editing a table directly
(`cfg$timing <- ...`) is supported (invariant 10); `opal_setup()` validates
the result. `calendar` is derived (section 5.1). A saved model is its
`opal_config` (DESIGN.md §5.7).

## 3. `opal_data()` tables

Observations only, in calendar time; no model indices (invariant 8). A time
is `year` plus either `month` or `season`, or neither (annual). `year` is the
calendar year of the observation (the model year it belongs to depends on
`year_start_month`, a configuration setting; section 4.2).

**Units** (#255). Observations are stored in the units they were recorded
in (invariant 8), named from a catalogue that `opal_units()` lists: a name,
a dimension, and a factor to the dimension's base unit.

| Dimension | Base | Names (factor to base) |
|---|---|---|
| mass | kg | `"t"` (1000), `"kg"` (1), `"lb"` (0.45359237) |
| count | individuals (`"n"`) | `"n"` (1), `"1000s"` (1000) |
| length | cm | `"cm"` (1), `"mm"` (0.1), `"in"` (2.54) |

`"weight"` (a mass) and `"numbers"` (a count) mean "already in the model's
units" and are never converted, as in 0.2.0: weight in the model's mass
units times its count units (section 5.2: `mass_units` x `count_units`, the
length-weight relationship's output times the units of recruitment),
numbers in `count_units`. Bin edges without `bin_units` are in the model's
units too (`length_units`, `mass_units`). Catch, fleet and index units are
a mass or a count; composition bins a length (length compositions) or a
mass (weight compositions); a name of the wrong dimension is
`data_units_dimension`, an unknown name `data_units`. Names are exact (no
aliases). One unit per catch fleet, index series and composition sample;
different fleets, series and samples may differ. `opal_data()` checks and
stores names only; setup converts (section 5.12).

### 3.1 `fleets`

One row per fleet (a fishery that removes catch, or a survey that does not).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `fleet` | chr | yes | no | | Name used in every other table |
| `type` | chr | | no | `"fishery"` if the fleet has catch rows, else `"survey"` | `"fishery"` may remove catch (a fishery with no catch rows is allowed); `"survey"` has no catch rows |
| `units` | chr | | yes for a fleet without catch rows | from `catch` | Catch units: a mass or count unit, or `"weight"` / `"numbers"`. A fleet with catch rows needs units here or in `catch` (`data_units_missing`) |
| `label` | chr | | yes | `fleet` | Long description for plots and tables |
| `area` | chr | | yes | NA | Reserved (#234): area fished; NA = the only area |

`opal_data(fleets = NULL)` lists the fleets named in `catch`, then
`indices`, then `compositions`, in order of first appearance. A fleet
without catch rows (any survey, and a fishery with no catch) may have NA
units: configuration and setup must not assume units for every fleet. A
survey's units, if given, are kept and not used.

Catch units are required: a fleet with catch rows whose units are given
in neither `catch` nor `fleets` is an error (`data_units_missing`), not a
default, so a catch scale is never assumed silently (e.g. with messages
suppressed). The stored object holds each fishery's units in both tables,
so a stored `opal_data` always validates again.

### 3.2 `catch`

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `fleet` | chr | yes | no | | A `fleets` row of type `"fishery"` |
| `year` | int | yes | no | | Calendar year |
| `month` | int | yes | yes | NA | 1-12; NA when `season` is given or the catch is annual |
| `season` | int | yes | yes | NA | A season of the `seasons` table; NA when `month` is given or annual |
| `value` | dbl | | no | | Catch, `>= 0` |
| `units` | chr | | no | the fleet's `units` (one of the two is required; `data_units_missing`) | A mass or count unit, or `"weight"` / `"numbers"`; one value per fleet, equal to the fleet's `units` when both are given; NA rows take the fleet's value |

A zero row and a missing row both mean no catch. Catch values must be
finite.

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
| `units` | chr | | no | the series' unit from its other rows, else `"numbers"` | A count unit or `"numbers"`, or a mass unit or `"weight"` (biomass index); one value per series. Only the dimension matters to the fit (catchability absorbs the scale); the name is kept for plots and reports |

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
| `sex` | chr | yes | yes | NA | Reserved (#234): `"female"`, `"male"`; NA = sexes combined |
| `bin_lower` | dbl | yes | no | | Lower edge, in `bin_units`; `>= 0`, finite |
| `bin_upper` | dbl | | no | | Upper edge; within a sample, bins are contiguous and increasing; a plus group has a finite upper edge |
| `count` | dbl | | no | | Count or pseudo-count, `>= 0` |
| `bin_units` | chr | | yes | NA (the model's units) | Optional (#255): units of the bin edges, a length unit for `"length"` samples, a mass unit for `"weight"` samples; one value per sample. Stored, after `count`, only when given, so an object built without it is unchanged |

The sex values are a closed set, `"female"`, `"male"` or NA, until sex
partitions arrive (stage 11a); they do not follow the names of the
`partitions` table.

Bin edges are finite: whether the first and last bins are minus and plus
groups is the likelihood's `tails` (section 5.10; under `"accumulate"` they
absorb the predicted fish beyond them), not a data property.

The sample size is the sum of `count` over the sample. Effective sample
sizes, tail pooling, robustification and the likelihood are configuration
(`likelihood`, section 5.10). Samples whose counts sum to zero are dropped
(message `data_comp_empty`).

### 3.5 `seasons`

The season-to-month table, needed only when a table uses `season`.

| Column | Type | Key | NA | Meaning |
|---|---|---|---|---|
| `season` | int | yes | no | Season number |
| `month` | int | yes | no | A month (1-12) belonging to the season; each month in at most one season |

A season is one run of consecutive months, circularly: December, January
and February are consecutive; January and March are not
(`data_seasons_noncontiguous`, #239). A season whose months cross the year
end is named by the calendar year it ends in: "year Y, season Dec-Feb" is
December Y-1 to February Y. Overlapping times (`data_time_overlap`) are
checked on these calendar months, so that row covers December of Y-1.

Default when a table uses seasons and none is given: `n` equal seasons of
`12 / n` consecutive months from January, `n` the largest season number
(message `data_seasons_default`; error `data_seasons_uneven` when 12 is not a
multiple of `n`).

### 3.6 Not data tables

Conditional age-at-length, age compositions, covariates, tag releases and
recaptures, and genetic samples are not `opal_data()` tables in v7 (#234). Passing one is an
error naming it as planned (`data_table_planned`); each is added later with
its own contract bump.

## 4. Time: from calendar data to steps and fractions

The rules of #235, as setup applies them.

### 4.1 Calendar time of a data row

A data row covers months: its month, its season's months, or the twelve
months of its calendar year (annual). Its time `t` is the midpoint of those
months.

| Data time | Months | `t` |
|---|---|---|
| `year`, `month = m` | `m` | `year + (m - 0.5) / 12` (month midpoint) |
| `year`, `season = s` | the season's months (from `seasons`) | midpoint of the season's months |
| `year` only (annual) | 1-12 | `year + 0.5` (mid-year) |

A season across the year end is named by the year it ends in (section 3.5);
its months are unwrapped, December as month 0 of `year`, so "year 2001,
season Dec-Feb" has `t = 2001 + 0.5 / 12` (mid-January 2001).

Months are placed in model years and steps one by one (section 4.2): a
row's months can fall in more than one step or model year (an annual row
with a quarterly `dt`, a season that straddles a step, a year or season cut
by `year_start_month`). Section 4.3 says what happens to such rows.

### 4.2 Model year and steps

* `year_start_month` (setting, default 1). A model year runs from
  `year_start_month` to the month before it and is named by the calendar year
  in which it ends (as `mfcl_to_opal()` does): with `year_start_month = 10`,
  October 2020 - September 2021 is model year 2021.
* `dt` (setting) is the constant step length in years; `1 / dt` and `12 * dt`
  are whole numbers (annual, half-yearly, four-monthly, quarterly, ... ,
  monthly). Step `s` covers `[t_s, t_s + dt)`.
* A row's step is the step containing `t`; its default fraction is
  `f = (t - t_s) / dt`. Fractions are exact (no rounding to a grid). A
  midpoint on a step boundary belongs to the later step (`f = 0`).
* Steps are whole months (`12 * dt` whole) and model years start at a month,
  so each month lies in exactly one step; setup counts months on one scale
  (`12 * year + month - 1`), which keeps the step lookup exact.
* `first_year` and `last_year` default to the model years of the data: every
  month of a catch row, and the midpoint of an index or composition row.

Worked examples (from #235): annual, month 7: `f = 0.542`; annual, NA:
`0.5`; quarterly, month 2: Q1, `0.5`; quarterly, month 3: Q1, `0.833`;
monthly: always `0.5`.

### 4.3 Catch coarser or finer than the step

Rows whose months span more than one step or model year (#239):

* **Catch is split** across the steps by month share: the part in a step has
  `share` = (months of the row in the step) / (months of the row), and its
  fraction is the midpoint of those months within the step. Annual catch
  with a quarterly `dt` is the special case of four parts with
  `share = 1 / 4`. Example: 300 t in "year Y, season Dec-Feb", quarterly
  steps from January: 100 t in Q4 of Y-1 at `f = 2.5 / 3 = 0.833`, 200 t in
  Q1 of Y at `f = 1 / 3`. Each part is a `timing` row carrying the data
  row's `year`, `month` and `season` (section 5.4), so the shares can be
  edited per fleet, data row and step.
* **Indices and compositions are not split**: the step containing the
  row's midpoint, at its exact fraction (section 4.2). Dec-Feb of Y with
  quarterly steps from January is Q1 of Y at `f = 1 / 6`.
* **Parts from several rows** of one fleet in one step combine into one
  pulse at the catch-weighted mean of their fractions (the "finer" case
  below).

On the stage 1a engine catch and observations are at `f = 0` (section 5.13):
`opal_config()` writes the shares and `f = 0`; the fractions above are the
defaults from stage 6.

The default calendar starts in the model year of the earliest month of
catch (`config_years_extended`), so Dec-Feb catch of the first data year
adds a model year for its December. To keep the data's first year, give
`first_year`: the December part is then dropped (`config_outside_calendar`)
and that row's shares sum to 2/3.

The first and last model years taken from the data can hold only part of a
year's catch: with annual catch they always do unless model years start in
January. `opal_config()` keeps these years and `config_years_incomplete` warns
of it (#298; decided 2026-12-24: the default years stay and there is no option.
It is unlikely in practice, since analysts wait until the last year is final).

| Case | Default | Option | Message |
|---|---|---|---|
| Coarser (annual catch, quarterly `dt`; any row spanning steps) | Split by month share: one `timing` row per step with the row's time and `share` = its months in the step / its months (`1 / n` for annual catch) | Any shares per data row and step | `config_catch_split` |
| Finer (monthly catch, annual `dt`), `pope` or `harvest_rate` | One pulse per fleet and step at the catch-weighted mean of the month midpoints | One pulse per month with catch (`share` = that month's catch / step catch); a different within-step model, not a closer approximation of continuous F | `config_catch_pulse_month` |
| Finer, `continuous` | One interval `[0, 1)` per fleet and step | Piecewise-constant F: one interval per month (or other interval) with catch; Baranov within each interval, solved jointly per step | none |
| Widely spread catch summarised by one pulse or interval | | | `config_catch_spread` (warning) when the catch-weighted SD of the month midpoints in a step exceeds `catch_spread_warning * dt` (setting, default `1/6`; a uniform spread over more than ~58% of the step) |

### 4.4 Event order

Within a step, at one fraction in `[0, 1)`:

1. Settlement (from spawning at an earlier instant).
2. Records: spawning output, then observations (indices, compositions).
3. Catch: pulses at one fraction are simultaneous (harvest rates or F from
   the same numbers, as 0.2.0), so fleet order does not matter.

Recorded numbers therefore see the numbers before that instant's catch,
which reproduces 0.2.0 when everything is at `f = 0`.

At the step boundary (`f = 1`), in this order:

1. Movement (if any).
2. Ageing with the plus group.
3. Spawning records at `f = 1` (post-ageing numbers).
4. Settlement at `f = 1` (from that spawning when `delay = 0`).

This is 0.2.0's sequence (`R/dynamics.R`: ageing, then the spawning biomass
of `y + 1`, then recruitment into age class 1), which the legacy preset
writes as spawning and settlement at `f = 1`.

### 4.5 Biology versions and the interpolation switch

* One biology version (length-at-age and its SD, age-length key, weight,
  length selectivity at age) per distinct event fraction, partition group and
  growth version (DESIGN.md §5.6).
* `biology_timing = "auto"` (default): exact versions, unless their number
  of distinct fractions would exceed the points of the biology grid within a
  step (`12 * dt / biology_grid_months + 2`: 14 annual, 5 quarterly, with the
  default monthly grid). Setup then computes biology at the grid points (the
  month midpoints plus step start and end) and interpolates linearly between
  them (`setup_biology_interpolated`). Events stay at their exact fractions;
  month-dated events fall on grid points.
* `"exact"` and `"interpolated"` force either. Snapping events to the grid
  is not offered.

### 4.6 Observations, fishery compositions and catch weight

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
  the key at its own time, then summed. Both are per-fleet `likelihood`
  columns (section 5.10).
* Catch weight-at-age uses biology at the time of removal: the pulse's
  fraction for pulses; under `continuous`, mid-step biology (as SS3's
  mid-season weight), or each catch interval's midpoint when the step is
  split into intervals.

## 5. Configuration tables

Built by `opal_config()` with defaults from the data; written by the verbs
(section 6) or edited directly. Where the 0.2.0 engine cannot run a value,
section 9.5 says which stage adds it.

### 5.1 `calendar` (derived)

One row per step. Derived from the settings `first_year`, `last_year`, `dt`
and `year_start_month`; changed through `opal_config()` arguments or those
settings, not edited. `opal_setup()` rebuilds it and rejects a calendar that
no longer matches the settings (`setup_calendar`).

| Column | Type | Key | NA | Meaning |
|---|---|---|---|---|
| `step` | int | yes | no | 1, 2, ... |
| `year` | int | | no | Model year (named by the calendar year it ends in) |
| `step_in_year` | int | | no | Step within the model year, `1 .. 1/dt` |
| `t_start` | dbl | | no | Calendar time of the step start |
| `dt` | dbl | | no | Step length in years (constant) |

### 5.2 `settings`

One row per scalar setting. `target` is NA for a global setting.

| Column | Type | Key | NA | Meaning |
|---|---|---|---|---|
| `setting` | chr | yes | no | Name (below) |
| `target` | chr | yes | yes | NA, or the fleet, quantity or pool it applies to |
| `value` | list | | no | Length-one value of the setting's type |

| Setting | Type | Default | Allowed |
|---|---|---|---|
| `config_format` | int | 3 (written by `opal_config()` and `opal_from_legacy()`; read-only) | the format of the tables (below; #285, reservation R1) |
| `preset` | chr | `"default"` (`opal_config(preset)`) | `"default"`, `"legacy"` (#239; recorded for #242) |
| `dt` | dbl | 1 (`config_dt_default`) | `1/dt`, `12*dt` whole |
| `year_start_month` | int | 1 | 1-12 |
| `first_year`, `last_year` | int | data range | |
| `first_catch_step` | int | 1 | a step (0.2.0 `first_yr_catch`) |
| `catch_method` | chr | what the engine runs (section 5.13; `config_catch_method_default`) | `"harvest_rate"`, `"pope"`, `"continuous"` |
| `catch_newton_steps` | int | 3 | `>= 1` (Newton steps of the continuous-F catch solver, stage 10) |
| `f_cap` | dbl | 2 (prototype value; set at stage 10) | `> 0` |
| `catch_penalty_cv` | dbl | 0.05 (prototype value; set at stage 10) | `> 0` |
| `catch_spread_warning` | dbl | 1/6 | `> 0` |
| `biology_timing` | chr | `"auto"` | `"auto"`, `"exact"`, `"interpolated"` |
| `biology_grid_months` | int | 1 | divides `12 * dt` |
| `n_age` | int | from biology inputs | `>= 2` |
| `min_age` | dbl | `dt` (one step), or `opal_config(min_age = )` (#360) | age in years of the first class when recruits enter it: 0 or `dt`. All ages follow it, growth included (`dev/ENGINE-SPEC.md` R43). 0 needs the new engine (`setup_new_engine_only`). Another value is `setup_setting`, except in an import. An import has that of its source, and growth from one step (`growth_first_age`) |
| `growth_first_age` *(proposed, #360)* | dbl | no row: growth has the ages of `min_age` | written only by `opal_from_legacy()`, when the source's `min_age` is not 1: `dt`, the age in years that growth gives to the first class, because 0.2.0 counts the ages of growth from one step. Read-only |
| `length_units` | chr | `"cm"` | a length unit (section 3); the units of model lengths (growth, length bins) |
| `mass_units` | chr | `"kg"` | a mass unit; the units of the length-weight relationship's output (weight at age, weight bins) |
| `count_units` | chr | `"1000s"` | a count unit; the units of recruitment and numbers at age |
| `length_bin_start`, `length_bin_width` | dbl | from data (below), or `opal_config(length_bins)` | `length_units`; width `> 0` |
| `length_bin_count` | int | from data, or `opal_config(length_bins)` | `>= 1` |
| `weight_bin_start`, `weight_bin_width`, `weight_bin_count` | dbl, dbl, int | legacy preset only (#242: 0.2.0's two-stage weight mapping) | `mass_units` |
| `length_edge_tol`, `weight_edge_tol` | dbl | `1e-8 *` the bin width (written with the grid) | `>= 0` |
| `composition_require_aligned` | lgl | FALSE (off-grid samples are rebinned) | |
| `growth_plus_group` | chr | `"none"` | `"none"`, `"ss3_approximation"` |
| `length_grid_tails` (#304) | chr | `"accumulate"`, once the new engine is the default one; `"renormalise"` until then, and always under the legacy preset (decided 2026-12-30) | `"renormalise"`, `"accumulate"`: the fish of each age beyond the length bins (`dev/ENGINE-SPEC.md` section 9.1). `"accumulate"` needs the new engine (`setup_new_engine_only`). A configuration without this row means `"renormalise"` |
| `catchability_unit` (#302) | chr | `"uncentred"`, once the new engine is the default one; `"centred"` until then, and always under the legacy preset | `"centred"`, `"uncentred"`: the unit of the `catchability` rows, their bounds and prior (section 5.12; `dev/ENGINE-SPEC.md` section 8). `"uncentred"` needs the new engine (`setup_new_engine_only`). `setting()` converts the rows |
| `average_catchability` (#444) | chr | `"auto"` | `"auto"`, `"yes"`, `"no"`: whether a model with random effects averages over (integrates out) catchability with them; `"auto"` does so under `catchability_unit = "uncentred"` only (section 5.12; `dev/ENGINE-SPEC.md` section 8). Averaging needs the new engine (`setup_new_engine_only`). A configuration without this row means `"no"` |
| `initial_state` | chr | `"equilibrium"` | `"equilibrium"`, `"equilibrium_catch"`, `"solve_initial_f"`, `"depletion"`, `"spin_up"` |
| `prior_mapped_only` | lgl | FALSE | |

An unknown setting or a value of the wrong type is an error
(`setup_setting`), as is a unit name of the wrong dimension in
`length_units`, `mass_units` or `count_units`. These three are global
settings (target NA; one set of model units for every fleet, area and
partition) and take named units only, not `"weight"` or `"numbers"`.
Global settings (`config_format`, `preset`, `dt`, `year_start_month`, `first_year`,
`last_year`, `first_catch_step`, `catch_method`, the three units, the
length and weight grid settings, their edge tolerances, `length_grid_tails`, `catchability_unit`, `average_catchability` and
`composition_require_aligned`) take no target: a row with one is `setup_setting` ("is a global setting; its
target must be NA"). The model length and weight
grids are uniform in 0.2.0, hence settings rather than a bin table. The
three settings of a grid come together, with start `>= 0`, width `> 0` and
count `>= 1`, and an edge tolerance is `>= 0` and below half the width
(`setup_setting`, #241). No setting takes a target in stage 1a: a settings
row with a target is `setup_setting` ("takes no target in this version";
#243, gap A8). A setting that later takes a target (per fleet or pool)
will name its target kind in the settings registry.

**The configuration format** (`config_format`; #285, reservation R1).
A saved model is its configuration, so the configuration records the
format of its tables. Any new table, new column or change of what a key
or value means increments it (a package constant: 2 with selectivity in natural units, #337; 3 with the unit of
catchability, #302); new
rows or options of an existing column do not. `setting()` never changes it
(`verb_setting_read_only`). `opal_setup()` rejects a value above the
package's (made by a newer opal; #243's `setup_config_format`) and format 1. *(proposed, #302)* It
reads format 2 as format 3 with `catchability_unit = "centred"`, what its catchability means, whatever the
preset, with a message (`setup_config_migrated`): the model does not change. It gets `average_catchability =
"auto"` *(proposed, #444)*, which does nothing in that unit. Stage 4 has the general
migration functions.

**The model length grid** (#241; bins design note,
`orchestration/opal-milestone-1/prototypes/bins-mapping/report.md` in
opal-sandbox). `opal_config()` writes `length_bin_start`,
`length_bin_width`, `length_bin_count` and `length_edge_tol` from
`length_bins = c(start = , width = , count = )` when given, else from the
length compositions inside the calendar (samples outside the model years
are not used, `config_outside_calendar`, and set neither the grid nor a
mapping), with edges converted to `length_units`
(`config_default_derived`):

* width: each sample's most common bin width (widths equal within the
  tolerance counted together; the narrowest of ties; the median of those
  bins) is a candidate. A candidate
  fits when the bins of every sample's most common width fall on one grid
  of that width, whose phase those bins set. The width is the largest
  fitting candidate. Other edges (an odd first or last bin, such as
  `io_yft_obs`'s 195-198 cm or a minus bin 8-10 cm before 5 cm bins from 10)
  decide neither width nor phase; those samples are rebinned in setup.
  When no candidate fits (cm and inch samples, or bins of one width on
  different offsets), the narrowest is used, on the phase of the first
  sample with that width (`config_bins_no_common_width`). `io_yft_obs`
  gives 10-205 cm by 5 cm, epo-bet's 2 cm lengths with 10 cm size
  compositions 2 cm;
* start: the grid point at or below the smallest lower edge (a point within
  the tolerance of 0 is 0). If that point would be negative, the grid
  starts at 0 with the same width: off the samples' phase, so their edges
  are rebinned, and the message says so;
* count: enough bins to reach the largest upper edge (the end is the grid
  point at or above it).

Edges are compared within `1e-8` times the candidate width, the tolerance
written as `length_edge_tol`.

Without length compositions no grid is written, unless `opal_config()` is
given `biology` (#246): the grid then comes from growth, from 0 to three
SDs above the mean length of the oldest age class (SD = the CV at `A2`
times that length), with the smallest width of 1, 2 or 5 times a power of
10 that gives at most 60 bins (`config_biology_default`). A model needs a grid
only when something in it is at length: a length or weight composition,
selectivity at length, weight from the length-weight relationship, or a
biological vector with basis `"length"` (#298; `dev/ENGINE-SPEC.md` section
3.3). Only what the model uses counts: compositions in a step of the calendar
and with `use = TRUE`, and versions that a target uses. `opal_setup()` stops when one of these is present without a grid
(`setup_length_grid_missing`). A model without any of them passes
`opal_setup()` with no grid, and runs on the new engine; set up for the 0.2.0
engine, `opal_obj()` stops for it (`setup_inputs_unavailable`). A user grid is checked against the data in setup like the
default (section 9.4). The grid is uniform in stage 1a. The 0.2.0 tape
itself runs any edges (`opal_model()` reads only `len_lower`, `len_upper`
and `len_mid`, and `get_pla()` takes any edges), but data preparation builds
a uniform grid and length selectivity is scaled by the mean and SD of
`len_mid`, so a non-uniform grid changes what selectivity parameters mean.
Explicit edges, if needed, are a later table (with a contract bump), the
settings staying its uniform shorthand.

**Composition bins onto the grid** (#241 rule, applied by `opal_setup()`,
#243). Each sample's edges are converted to model units and compared with
the grid edges. Edges within `length_edge_tol` of a grid edge are snapped
to it. A sample on the grid maps by sums over whole model bins (the identity
when its bins are the model's). Any other sample is rebinned by fractional
overlap, uniform within a model bin (`setup_bins_rebinned`, listing the
samples, the largest share of a model bin split off and the number of
distinct mappings), or rejected when `composition_require_aligned = TRUE`
(`setup_bins`). Length edges outside the grid are `setup_bins`. Weight
samples map the length grid, converted by the length-weight relationship,
straight onto their own weight edges (always fractional, no message); the
`weight_bin_*` settings serve only the legacy preset's two-stage mapping.
The legacy preset stops without them (`setup_bins`) with `engine = "0.2.0"`;
*(proposed, #301)* with `engine = "event_walk"` such a model is set up, and its
weight samples are mapped as under the default preset. The 0.2.0 engine needs them
under the default preset too, so such a model without them passes `opal_setup()`
and needs the new engine (`setup_new_engine_only`, #298).
One mapping is built per distinct (type, edges in model units), whatever
the fleet. Tail pooling (`min_size`, `max_size`) applies to every sample of
the fleet (0.2.0, and so the legacy preset: only to samples on the model's own
bins); a sample bin that lies partly inside the range is kept whole, and `tails` decides the plus and minus groups (section 5.10);
data bin edges stay finite (section 3.4).

**The model's units** are declared once, by `length_units`, `mass_units`
and `count_units` (#239 holds them, written by `opal_config()` with the
defaults above; #240's parameter rows are in them: lengths in
`length_units`, the length-weight relationship from `length_units` to
`mass_units`). The model's biomass unit is `mass_units` x `count_units`;
the defaults give t (kg x 1000s), the common convention of length-weight
in kg, catch in tonnes and numbers in thousands, so under the defaults catch
in `"t"` is not converted. Setup converts named observation units to these
(section 5.12).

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
| `origin` | chr | | no | `"default"` | `"data"`, `"default"`, `"preset"`, `"user"` (informational, as in `timing`; #241) |

`partition_groups` (sets of partitions that tables address):

| Column | Type | Key | NA | Meaning |
|---|---|---|---|---|
| `group` | chr | yes | no | Group name |
| `partition` | chr | yes | no | A member partition |
| `origin` | chr | | no | `"data"`, `"default"`, `"preset"`, `"user"` (informational, as in `timing`; default `"default"`; #241) |

Group `"all"` always exists, holds every partition and cannot be redefined.
Every table with a `group` column defaults it to `"all"`.

Default (#241, both presets): one partition `"all"` (sex, area, morph and
natal origin NA) and one `partition_groups` row (`"all"`, `"all"`).

Every structure table (`partitions`, `partition_groups`, `versions`,
`version_map`, `recruitment`, `spawning`, `outputs`) and `timing` carries
`origin`: who wrote the row, `"default"` from `opal_config()`, `"preset"`
under the legacy preset, `"data"` for rows set by the data, `"user"` for
rows a user or verb writes. It is informational: setup checks only that it
is one of these names (`setup_option`), and the new engine reads it on catch
rows of `timing` (section 5.4).

Under the legacy preset (#242), every row `opal_config()` writes as a
default, in every table that has `origin` (the structure tables, `timing`,
`parameters`, `likelihood`), carries `"preset"` instead of `"default"`;
rows set by the data keep `"data"`. `opal_from_legacy()` writes `"preset"`
on every row it imports.

### 5.4 `timing`

The fractions actually used; data set the defaults (section 4) where the
engine runs them (section 5.13), the legacy preset writes 0.2.0's.

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `process` | chr | yes | no | | `"catch"`, `"index"`, `"composition"`, `"spawning"`, `"movement"` |
| `target` | chr | yes | yes | | Fleet (catch, composition), index (index), pool (spawning); NA for movement |
| `step` | int | yes | yes | NA | Catch, spawning, movement: the step, NA = every step not listed for this process and target. Catch rows with `year` set (split rows) do not count as listing a step: the `step = NA` catch row applies to every catch data row inside one step, whatever split rows exist. Observations: the step of the data time (informational) |
| `year`, `month`, `season` | int | yes | yes | NA | Observations: the data row's time (as in section 3), so each data row has its own fraction. Catch: NA, or the time of one catch data row whose months span several steps (a split row, section 4.3), which then applies to that data row only. NA for other processes |
| `fraction` | dbl | yes | no | | Event time, or interval start (continuous F) |
| `fraction_end` | dbl | | yes | NA | Interval end for `continuous` (`> fraction`, `<= 1`); NA for pulses and records |
| `share` | dbl | | yes | 1 | Catch only: share of the catch taken by this pulse or interval: of the fleet's step catch for a row without `year` (shares sum to 1 per fleet and step); of the data row's catch for a row with `year` (a split row, section 4.3; shares sum to 1 per data row over its steps) |
| `origin` | chr | | no | | `"data"`, `"default"`, `"preset"`, `"user"` (informational) |

Observation rows are keyed by (`process`, `target`, `year`, `month`,
`season`): one per observation time of a target (all samples of that time,
e.g. both sexes, share it). A second row of one key is `setup_duplicate`, as
is a second movement row of a step (whatever its target), or a second catch
row with the same key and `fraction`. A catch or observation row without a
target is `setup_reference` (#427). Settlement times are in `recruitment`; biology has
no timing rows (its versions follow the events, section 4.5).

Catch rows from `opal_config()` (#239): one row per fleet with catch
(`step = NA`, `fraction = 0`, `share = 1`, origin `"default"`), which
applies to every catch row inside one step; and, for each catch row whose
months span several steps (section 4.3), one row per step with the data
row's `year`, `month` and `season`, its month share and origin `"data"`. A
catch row whose months fall partly outside the calendar keeps only its
parts inside (shares below 1 in total, `config_outside_calendar`).

The new engine takes `fraction` and `fraction_end` of a catch row from
`catch_method` while the row still is as `opal_config()` wrote it: origin
`"default"` or `"preset"` (a split row: `"data"`), fraction 0 and no
`fraction_end` (#298; `dev/ENGINE-SPEC.md` R12; for `"pope"` from stage 6 on).
An edited row stays, and one
that does not fit the method is an error (`setup_catch_interval`).

Both forms of catch row coexist, and setup resolves each catch data row
like this (#239, `.opal_catch_steps()`):

1. Split rows naming the data row (its `year`, `month`, `season`) apply to
   it alone, and win over any row without a year.
2. Any other catch data row lies in one step. It goes to that step by the
   fleet's rows for that step without a year (several pulses, `share`
   summing to 1). If there are none, it goes by the fleet's `step = NA` row.
3. A data row spanning several steps without split rows, a split row
   with no `step`, or a data row with no applicable row is an error
   (`setup_timing_missing`).

Split rows carry the steps their data row's months fall in under the
calendar settings that wrote them. Those settings are read-only, so split
rows whose steps no longer match their data row (after a direct edit of
the settings) are `setup_calendar`: rebuild the configuration with
`opal_config()` (#243; section 10, question 4). The pulses of a fleet and
step (rows without a year) sum to 1, and the split rows of one data row to
1 when the row lies inside the calendar, else to at most 1
(`setup_catch_shares`). Every index and composition observation inside the
calendar has its row (`setup_timing_missing`), at the step its time falls
in (`setup_calendar` when stale).

Catch rows with `value = 0` mean no catch (section 3.2). They set no model
year and get no split, `timing` row or pulse. Within a target and step,
rows are ordered by time.

Spawning rows from `opal_config()` (#241): one per pool (target `"stock"`),
`step = NA`, `fraction = 1` (the step boundary after ageing, section 4.4),
`share` NA, origin `"default"` (`"preset"` under the legacy preset), after
the data rows.

### 5.5 `versions`

One row per version of a varying quantity (DESIGN.md §5.5).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `quantity` | chr | yes | no | | Section 7.2 |
| `version` | chr | yes | no | | Version name (default: the target's name, or `"base"` for population quantities) |
| `form` | chr | | no | | Functional form (section 7.2) |
| `basis` | chr | | yes | | `"length"` or `"age"` for vectors given at length or age; required for a vector of more than one value (`setup_parameter_value`, #298) |
| `deviation` | chr | | no | `"none"` | `"none"`, `"iid"`, `"random_walk"`, `"ar1"` |
| `effect` | chr | | no | `"fixed"` | `"fixed"` (penalised) or `"random"` (Laplace) |
| `origin` | chr | | no | `"default"` | `"data"`, `"default"`, `"preset"`, `"user"` (informational, as in `timing`; #241) |

Selectivity has two components (`selectivity_length`, `selectivity_age`),
each with its own versions; `form = "none"` switches one off; both active
multiply (stage 5).

Default (#241, both presets): per fleet (fishery or survey), a
`selectivity_length` version named after the fleet with form `"logistic"`
and a `selectivity_age` version of the same name with form `"none"`; per
index a `catchability` version named after the index, form `"estimated"`;
per pool a `stock_recruit` version named after the pool, form
`"beverton_holt"`. All with `basis` NA, `deviation = "none"`,
`effect = "fixed"`. Growth, its variability, M, maturity, fecundity,
weight, spawning potential, sex ratio and length-weight versions come from
`opal_config(biology = biology())` (#246, version `"base"`, `version_map`
target NA, origin `"user"`; section 6.1).
`opal_from_legacy()` (#242) writes the source's forms.

Covariate effects (later; their data are not in stage 1a) will be
`parameters` rows `<quantity>_covariate` of the quantity's version, with
`target` the covariate's name: no new column (#243, gap C1).

Reserved quantities (rows are valid content; `opal_setup()` reports the
stage that adds them, section 9.5): `recruitment_distribution` (per pool,
form `"shares"`, section 5.7; reservation R5, stage 11b), `ageing_error`
(form `"normal"`, parameters `ageing_error_bias` and `ageing_error_sd` per
true age class, in years; `version_map` target the fleet whose age data use
it; R10, not scheduled), `retention` (per fleet; forms `"none"`, all retained,
and `"logistic"`, with `retention` and `retention_asymptote` rows) and
`discard_mortality` (per fleet, form `"vector"`, a proportion; R13, not
scheduled). A reserved quantity need not have a version for every target.

### 5.6 `version_map`

Which version applies to each target at each step, by partition group.

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `quantity` | chr | yes | no | | As in `versions` |
| `target` | chr | yes | yes | | Fleet, index or pool; NA for population quantities |
| `step` | int | yes | yes | NA | NA = every step not listed for this quantity, target and group |
| `month` | int | yes | yes | NA | NA = every event of the step; a calendar month (1-12): the version of the target's events in that month of the step (reservation R4, stage 5; 11b for movement, 8 for catchability) |
| `group` | chr | yes | no | `"all"` | Partition group |
| `version` | chr | | no | | A `versions` row of this quantity |
| `origin` | chr | | no | `"default"` | `"data"`, `"default"`, `"preset"`, `"user"` (informational, as in `timing`; #241) |

Patterns as rows: time-invariant (one row, `step = NA`), mirror (two targets,
one version), blocks (rows per step range), seasons (rows per step by step
in year), partition-specific (rows per group). Default: each fleet's
selectivity is its own version; an index uses the selectivity version of its
`fleet`; catchability one version per index; the stock-recruit version of
each pool (target the pool). One row each, `step = NA`, `month = NA`,
`group = "all"`. Every writer (`opal_config()`, the verbs,
`opal_from_legacy()`) writes `month` NA in stage 1a; `opal_setup()` rejects
a non-NA month with the stage that adds it (#243, `stage_versions`).

The table stays one row per step: patterns over many steps (seasons, blocks,
both) are written by the verbs (`vary()` with `by_seasons()` or `by_blocks()`,
#244), which expand to these rows, not by new columns or shorthand rows.
Indices have no selectivity rows of their own: an index uses its fleet's
selectivity, so an index needing its own curve needs its own fleet (as in
0.2.0); converters (#242) write such sources that way.

Resolution (#241, `.opal_version_lookup()`; rows with a non-NA `month`
are not read in stage 1a): for a target, step and partition, a group's
row for the step wins over the group's `step = NA`
row; a group other than `"all"` wins over `"all"`; two such groups giving
one partition different versions at a step is `setup_version_overlap`, and
a step and partition with no version `setup_no_version`. Example (season
pattern): `io_yft`'s quarterly catchability of its one `llcpue` series is
four `catchability` versions and one `version_map` row per step, version
by `step_in_year`.

**Selectivity by partition** (decided 2026-12-28; stage 11a). A fleet has by default one
`selectivity_length` version for all partitions in its area: its `group = "all"` row, for
sexes, areas and morphs alike. `vary(cfg, "selectivity_length", fleet, by_partitions(groups))`
gives different curves at length to any groups of partitions, not only to sexes.
`selectivity_age` may differ between groups in the same way. For curves at length
`opal_setup()` then gives the message `setup_selectivity_length_partitions` (section 9). It
comes with stage 11a, because setup refuses models with several partitions before that.

`step = 0` (reservation R12, stage 9): the version applied in the initial
equilibrium cycle (e.g. the selectivity of the initial catch); without a
`step = 0` row the step-1 version applies. Resolution reads no step-0 rows
in stage 1a, and setup reports them (`stage_initial_state`).

### 5.7 `recruitment` (L)

One row per entry of the spawning-to-settlement link (DESIGN.md §5.4).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `pool` | chr | yes | no | `"stock"` | Spawning pool whose output settles |
| `delay` | int | yes | no | 0 | Steps from the spawning event to settlement |
| `fraction` | dbl | yes | no | spawning fraction | Settlement fraction in the settlement step |
| `group` | chr | yes | no | `"all"` | Partition group the recruits enter |
| `share` | dbl | | no | 1 | Share of the pool's output in this entry |
| `deviations` | chr | | no | `"per_step"` | Deviation map: `"per_step"` (one per spawning step: a deviation is indexed by its spawning step), `"per_year"` (one per model year), `"per_event"` |
| `origin` | chr | | no | `"default"` | `"data"`, `"default"`, `"preset"`, `"user"` (informational, as in `timing`; #241) |

Shares of a pool sum to 1 (across groups, sex ratio of recruits included).
Settlement enters age class 1. Legacy preset (and both presets in stage
1a): one row (`"stock"`, 0, 1, `"all"`, 1, `"per_step"`). A recruitment row's
`pool` is a pool of `spawning`, and in stage 1a every pool of `spawning` has
at least one recruitment row (`setup_reference`); a pool that only reports
spawning output may be allowed later.

When a pool has a `recruitment_distribution` version (reservation R5,
stage 11b), its `recruitment_share` rows (`group` = the settlement group the
share goes to; a proportion, transform `"logit"` reserved; deviations
through `by_devs()`) give the split, and the pool's `recruitment.share` are
NA. Otherwise `recruitment.share` is the fixed split.

### 5.8 `spawning` (W)

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `group` | chr | yes | no | `"all"` | Partition group contributing |
| `pool` | chr | yes | no | `"stock"` | Spawning pool |
| `output` | chr | | no | `"spawning_potential"` | `"spawning_potential"` (supplied, else sex ratio x maturity x fecundity) or `"mature_biomass"` |
| `share` | dbl | | no | 1 | Share of the group's output in the pool |
| `origin` | chr | | no | `"default"` | `"data"`, `"default"`, `"preset"`, `"user"` (informational, as in `timing`; #241) |

The spawning fraction is a `timing` row (`process = "spawning"`,
`target = pool`). Each pool has its stock-recruit version
(`quantity = "stock_recruit"`, `version` = pool). The shares of a group sum
to 1 over pools. Default (#241, both presets): one row (`"all"`,
`"stock"`, `"spawning_potential"`, 1).

### 5.9 `parameters`

One row per element of every estimated or fixed numeric input, including
fixed biology vectors (fixed inputs belong in the configuration, invariant 8).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `quantity` | chr | yes | no | | Section 7.2 |
| `parameter` | chr | yes | no | | Name (section 5.12) |
| `version` | chr | yes | yes | NA | Version of a versioned quantity (section 7.2); NA otherwise |
| `target` | chr | yes | yes | NA | Fleet or index for per-target parameters of an unversioned quantity; NA otherwise |
| `group` | chr | yes | no | `"all"` | Partition group |
| `index` | int | yes | no | 1 | Element: age class, length bin, step, or form slot |
| `init` | dbl | | no | | Value in the table unit (section 5.12) |
| `transform` | chr | | no | from section 5.12 | Estimation transform: `"none"` or `"log"`; fixed per parameter in stage 1a (`setup_transform`); `"logit"` for selectivity's `plateau_fraction`, `start` and `end` only (fixed per form and slot, section 5.12a) |
| `lower`, `upper` | dbl | | no | 0.2.0's `get_bounds()` values converted to table units, else unbounded (`-Inf`, `Inf`; `0`, `Inf` for a log-transformed parameter) | Bounds in the table unit |
| `estimate` | lgl | | no | FALSE | Estimated? |
| `share` | chr | | yes | NA | Elements with the same non-NA `share` within a (`quantity`, `parameter`) are one estimated parameter (0.2.0's map levels); NA = its own. For selectivity the rows must be of the same slot kind on the same grid (section 5.12a) |
| `phase` | int | | yes | NA (= 1) | First phase in which the element is free (cumulative form) |
| `random` | lgl | | no | FALSE | Integrated out as a random effect |
| `prior` | chr | | no | `"none"`; the default preset's rules below (#246) | `"none"`, `"normal"`, `"lognormal"`, `"logitnormal"` (logit rows; #337), `"student"`, `"beta"` |
| `prior_par1`, `prior_par2` | dbl | | yes | NA | Prior parameters in the table unit (normal: mean, SD; lognormal: median, SD of log; logitnormal: centre as a probability, SD on the logit scale; student: location, scale, 3 df, as 0.2.0's `dt2()`; beta: mean, precision, as 0.2.0's `dbeta2()`) |
| `prior_lambda` | dbl | | no | 1 | Prior weight |
| `origin` | chr | | no | | `"default"`, `"data"`, `"preset"`, `"user"` (informational, as in `timing`) |

Keying rule: rows of a versioned quantity (selectivity, catchability,
growth, stock-recruit, ...) carry `version` and `target = NA`, so mirrored
targets share the rows of one version; `target` is used only by
`initial_f` (fleet), the index observation terms (`index_creep`,
`index_extra_sd`, `index_hyperstability`; index) and the composition
dispersion parameters (fleet), all unversioned, and by `movement` rows,
whose `target` is the area moved to (`group` the area moved from, `index`
the age class; #285, reservation R2). The index observation terms
describe the series, not q, so varying catchability (e.g. by season) does
not multiply them (#240).

The keying rule restated (#243, gap D6): a row of a versioned quantity is
keyed by `version`, never by `target`; only the unversioned per-target
parameters named above (and the reserved `initial_catch` and `catch_sd`,
per fleet) take a `target`, and a target of the wrong kind is
`setup_reference`.

* **Recruitment deviations** (reservation R3): `target` NA means
  deviations shared by every pool (stage 1a's one pool); `target` = a pool
  name, that pool's own deviations; `group` other than `"all"`, the
  deviations of one settlement group on top of the group-`"all"` rows.
  Rows with a target or such a group are `stage_recruitment` (stage 7).
* **Groups within a version** (R7): within a version, the group-`"all"`
  rows are the base and rows of another group hold that group's offsets
  from the base, additive on the estimation scale. Offset-only parameters
  (`selectivity_scale`, the apical scale) are named in the form registry.
  Separate values per group are separate versions (`by_partitions()`).
  `stage_sex` (stage 11a).
* **Form options** (R6): numeric options of a form are fixed rows of its
  version (`estimate = FALSE`, transform `"none"`), named in the form
  registry: `selectivity_spline_knot` (`index` k; `length_units` for the
  length component, years for the age component; the number of rows sets
  the number of knots), `selectivity_spline_value` (`index` k, estimated,
  a reference node fixed), `selectivity_spline_gradient_low`,
  `selectivity_spline_gradient_high`, `selectivity_zero_below`,
  `selectivity_zero_above` and `selectivity_constant_above`. A version's
  number of elements comes from the registry and its option rows, never a
  fixed 6; knot placement from the data is a verb or converter rule that
  writes knot rows. `stage_selectivity_form` (stage 5).
* **Scales** (R11): (1) `init`, bounds and prior parameters are in table
  units whatever the transform, so a later change of a parameter's
  transform never changes stored values; (2) a prior's density applies on
  the estimation scale of the row's `transform`, with no Jacobian (as
  0.2.0): `"lognormal"` with `"log"`, `"normal"`, `"student"` and
  `"beta"` with `"none"` (selectivity rows: `"normal"` only in stage 1a;
  Student-t and beta reserved until stage 1b, #337), and (#337)
  `"logitnormal"` with `"logit"`; (3) the
  transform `"logit"` (steepness, shares, proportions; with a
  logit-normal prior) is enabled by #337 in stage 1a for the double normal's
  `plateau_fraction`, `start` and `end` (logit-normal prior; beta reserved)
  and is reserved elsewhere, where it is `setup_transform` in stage 1a.
* **Phased random effects** (reservation R1 of #281, option 1): a
  `random = TRUE` row whose phase is earlier than the last is free there as
  a penalised fixed effect and integrated out in the last phase. Its
  hyperparameter rows (`sigma_r` for recruitment deviations,
  `<quantity>_deviation_sd` otherwise) must not be free while it is a
  fixed effect (`setup_phases`). The 0.2.0 engine integrates random effects
  out in every phase, so a random row free before the last phase is
  `stage_random_effects` (stage 1b). No new columns.
* **Reserved parameters** (stage messages, not format errors):
  `initial_catch` (`initial_state`, target a fleet, the fleet's catch
  units, fixed) and `initial_recruitment_offset` (`initial_state`,
  log-scale offset with its own prior; R12, stage 9); `catch_sd` (quantity
  `catch_observation`, target a fleet, SD of log catch, transform
  `"log"`; R15, with the component `"catch"`); and the rows of the
  reserved quantities of section 5.5.

Setup converts `init`, bounds and priors to the engine scale with the
parameter's conversion (section 5.12). For a log-transformed parameter, a
`"lognormal"` prior on the table value is a normal prior on the estimation
scale (as 0.2.0's priors on `log_` parameters); a `"normal"` prior on an
untransformed parameter converts linearly. Other prior types on
log-transformed parameters are rejected (`setup_prior`). A `"logitnormal"` prior on a `logit` row has `prior_par1` in (0, 1) and `prior_par2` on the logit scale (section 5.12a). Natural bounds of 0 and 1 are allowed on `logit` rows (unbounded); `init` and `prior_par1` stay in (0, 1).

`opal_config()` and `opal_from_legacy()` write the bounds that run, so they
are visible (principle 1): the source's bounds if given, else 0.2.0's
`get_bounds()` rules; the adapter passes as `opal_obj(bounds)` only elements
whose bounds are not `-Inf`/`Inf` on the engine scale. 0.2.0's bounds and the
bundled models' values and priors convert to table units and back bit for
bit (#240's tests).

**Defaults from `opal_config()`** (#240; `R/config-parameters.R`), every row
for group `"all"` with origin `"default"` (structural defaults; rows whose
values #246 derives from the data take `"data"`):

| Rows | `quantity` / `parameter` | Key | `init` | `estimate` |
|---|---|---|---|---|
| per index series | `catchability` / `catchability` | version = index | 1 (#246: the index's scale, below) | TRUE |
| | `index_observation` / `index_creep`, `index_extra_sd`, `index_hyperstability` | target = index | 0, 0, 1 | FALSE |
| per step | `recruitment_deviation` / `recruitment_deviation` | index = step | 0 | TRUE |
| | `recruitment_deviation` / `recruitment_bias_adjustment` | index = step | 1 | FALSE |

`index` of a per-step row is the model step (`calendar$step`; with `dt = 1`
the model year's number, never the calendar year). A recruitment deviation
is indexed by its spawning step (decision of the project lead, 2026-12-20;
`deviations = "per_step"`, as `rdev_y[step]` in 0.2.0, whose recruits enter
at the start of the next step). `parameter_values()` and `priors()` select such
rows by model year with `years =` (every step of the year) and
`step_in_year =` (the step within the year, `1 .. 1/dt`; the `calendar`
columns of those names); with `"per_year"` a row is a model
year, `index` its number from 1, and `step_in_year` is an error (#361). Both are errors with `index`, outside the model's
years or steps, or for a parameter that is not step-indexed
(`verb_value`, naming the valid range).

Bounds as above (catchability 0.001-10, deviations -5 to 5; #246 scales
catchability's by its start, below), in the unit of `catchability_unit`
(section 5.12).
`index_extra_sd` 0 (no added variance) is its lower bound and `-Inf` on the
engine scale: an estimated element needs a positive `init` (`opal_setup()`
rejects a non-finite engine start, #243). Composition dispersion rows
(`length_comp_theta`, `weight_comp_theta`, per fleet) exist only where the
fleet's distribution uses them (Dirichlet, Dirichlet-multinomial): none by
default; `weights(distribution = )` adds or removes them (#244). Stock-recruitment, biology, growth and selectivity rows
are written by `biology()` and the data-derived defaults (#246), with
selectivity's forms from `versions` (#241); `initial_f` and
`initial_deviation` by `initial_state()` (#244).

**Biology and data-derived defaults** (#246; `R/config-biology.R`,
`R/config-defaults.R`). With `opal_config(biology = biology(...))`, every
row of version `"base"` (population quantities) or of the pool's
stock-recruit version, group `"all"`:

| Rows | `quantity` / `parameter` | `init` | `estimate` | `origin` |
|---|---|---|---|---|
| growth | `growth` / `growth_L1`, `growth_L2`, `growth_k`, `growth_ref_age_1`, `growth_ref_age_2` | the inputs (`c(Linf, k, t0)` read at the first and last age classes) | FALSE | `"user"` |
| | Richards: `growth_richards_b` | input, 1 by default | FALSE | `"user"` |
| | cessation: `growth_L0`, `growth_rmax`, `growth_k_cessation`, `growth_t50` | the cessation curve closest (least squares at the age classes) to the von Bertalanffy curve of the inputs | TRUE (0.2.0's `get_map()`) | `"default"` |
| growth variability | `growth_variability` / `growth_cv_1`, `growth_cv_2` | inputs; outside the reference ages the CV is that of the nearest one under the default preset, on the straight line through both under the legacy preset (decided 2026-12-31; `dev/ENGINE-SPEC.md` section 9.5) | FALSE | `"user"` |
| | form `"sd"`: `growth_sd_1`, `growth_sd_2` | CV x the growth version's curve at `A1`, `A2` (per growth version; the same rule per partition's version from stage 11) | FALSE | `"default"` |
| vectors | `natural_mortality`, `maturity`, `fecundity`, `weight`, `spawning_potential`, `sex_ratio` (form `"vector"`, `basis` age or length), `index` the age class or model length bin | inputs: a number (every age), a vector at age, values at ages or lengths interpolated linearly (constant beyond the ends), or (maturity) a logistic from its 50% and 95% points | FALSE | `"user"` |
| | without `fecundity` and `spawning_potential`: `fecundity`, on the basis of the weight vector given, else at length; at age with as many length bins as age classes | NA, which stands for the weight *(proposed, #435)*: `opal_setup()` calculates it for either engine from the weight vector, or from `length_weight` (at age: averaged over the lengths of each age at the starting growth), as the configuration then is, so spawning output is mature biomass. A value written in a row is used as it is; NA over a value of origin `"user"` is an error. A verb that writes no value leaves the origin. `parameter_values(cfg, "fecundity", init = NA)` restores the default. `print()` and `summary()` say what it is made from | FALSE | `"default"` |
| | without `sex_ratio` and `spawning_potential`: `sex_ratio` at age | 1 | FALSE | `"default"` |
| length-weight | `length_weight` / `length_weight_a`, `length_weight_b` (form `"power"`) | inputs | FALSE | `"user"` |
| per pool | `stock_recruit` / `B0` | R0 x spawning output per recruit, R0 such that the unfished total biomass is 20 times the largest catch of a model year (every fleet; catch in numbers at the unfished mean weight, which errs high as the multiple does). The multiple is a package constant calibrated on the bundled models whose reference fits pass (fitted ratios 18.6 and 9.7), named in the message. Without positive catch or a positive per-recruit output: 1, origin `"default"`, no prior, `config_b0_not_derived` | TRUE | `"data"` |
| | `steepness`, `sigma_r` | inputs (`sigma_r` 0.6 by default) | FALSE | `"user"` |

The setting `n_age` is `biology(n_age = )`, else the length of a vector at
age, else the age classes up to the age at which 1% of an unfished cohort
survives (`log(100) / M`, M the mean natural mortality). Per-recruit
quantities use unfished numbers at age from M with a plus group, and
length-based vectors at age through the length distribution at age.

Selectivity rows are written for every version whose form is not
`"none"`, with or without `biology` (the form's slots, section 6.2
`form()`), started from the data where they allow it (origin `"data"`, else
`"default"` at the form's fixed values): the pooled composition of the
fleets using the version (each sample's proportions spread over the model
length bins it overlaps and averaged over samples; weight samples read as
lengths through the length-weight rows; all fleets' samples for a version
whose fleets have none), smoothed 1-2-1, gives its mode and the lengths
where it is half the mode below and above. Logistic: 50% at the lower
half-mode length, 95% at the mode. Double normal: peak at the mode, a short
plateau (slot 2 at -4), ascending and descending widths with selectivity 0.5
at the half-mode lengths, slots 5-6 at the form's -9. Double Richards: the
ascending limb as the logistic, the descending limb 50% at the upper
half-mode length and 5% a half-width beyond it, shapes 1. Section 5.12a
restates these in natural units (cm or years, probabilities) with the
slot names. Age selectivity
reads those lengths as ages through the mean length at age. Estimated
slots are kept within -6.9 to 6.9. `form()` writes the same starts (one
place for each form's defaults).

Catchability starts at the index's scale (origin `"data"`): the
geometric mean of the values of the indices that use the version, at the steps at which
they use it. In this unit (section 5.12, q relative to the index's
centred prediction, whose geometric mean is 1) that is the q at which the
predictions match the data's level, whatever the index's units; 0.2.0's
bounds (0.001 to 10, which assume an index scaled to a mean near 1) are
scaled by it. Under `catchability_unit = "uncentred"` the start is that level
over the unfished stock (section 5.12). `form(cfg, "catchability", , "estimated")` writes the
same start.

**Default priors (default preset; gap U5).** `opal_config()` gives every
row of the parameters below that has no prior opal 0.2.0's prior type and
SD (`get_priors()`), centred on the row's `init` (0.2.0 centres
selectivity on 0; here every prior is centred on the start), and says so
(`config_default_priors`): `B0` lognormal SD 1, `catchability` lognormal
1.5 (5 under `catchability_unit = "uncentred"`, section 10), `selectivity` the 0.2.0 normal SD 2 on the engine slot, written per slot in natural units (section 5.12a), `growth_L1` lognormal 0.1, `growth_L2` 0.2,
`growth_k` and (von Bertalanffy) `growth_k_multiplier` 0.3, `growth_richards_b` normal 0.5,
`growth_L0` lognormal 0.1, `growth_rmax` 0.3, `growth_k_cessation` 0.5,
`growth_t50` normal 2 steps (`2 * dt` years), `growth_cv_*` and
`growth_sd_*` lognormal 0.3, `length_comp_theta` and `weight_comp_theta`
lognormal 2 (0.2.0's normal(0, 2) on log theta; lognormal SDs are of the
log). A `B0` the catch rule could not derive gets none
(`config_b0_not_derived`). `form()` gives the rows it creates the same
priors under the default preset (rows it keeps keep their priors), and
`weights()` the dispersion rows it adds. Values, bounds
and prior parameters are in table units, and a prior's density applies on
the estimation scale of the row's `transform`, with no Jacobian (as 0.2.0;
reservation R11): a lognormal prior on a log-transformed row is a normal
prior on its log. The legacy preset writes no default priors (its priors
are the source's, #242). Bounds are 0.2.0's (above) under both presets,
except catchability's, which are scaled by its start (above).

Under the legacy preset, the rows these rules write as defaults have origin
`"preset"` (section 5.3), those set from the data `"data"`, those from
`biology()` `"user"`.

**`share` and mirrors.** `share` exists for 0.2.0 map levels (imports keep
them) and may join elements of different versions, in stage 1b too
(`dev/ENGINE-SPEC.md`, R16). New mirrors between targets go through
`version_map` (`by_mirror()`).

### 5.10 `likelihood`

One row per data component, target and partition group (DESIGN.md §9: weights here, prior
lambdas in `parameters`).

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `component` | chr | yes | no | | `"index"`, `"length_composition"`, `"weight_composition"`, `"recruitment"`, `"initial_recruitment"`, `"prior"`, `"penalty"` (`"catch"` reserved for catch with error) |
| `target` | chr | yes | yes | | Index (index), fleet (compositions); NA for scalar components |
| `group` | chr | yes | no | `"all"` | Partition group whose data the row covers (e.g. one sex's compositions of a fleet; #240, so partitions need no layout change) |
| `use` | lgl | | no | TRUE | FALSE leaves the target's data out of the likelihood |
| `lambda` | dbl | | no | 1 | Likelihood weight, `>= 0` |
| `distribution` | chr | | yes | index `"lognormal"`; compositions `"dirichlet_multinomial"` (default preset, #246) or `"multinomial"` (legacy preset) | Section 7.1 |
| `var_adjust` | dbl | | yes | 1 | Compositions: effective n = min(n, `n_cap`) / `var_adjust` |
| `n_cap` | dbl | | yes | NA | Cap on n before `var_adjust` |
| `add_to_comp` | dbl | | yes | `1e-8` | Robustifying constant. Stage 1a engine (0.2.0): added to the predicted catch at length or weight in number units, before normalising (`R/likelihoods.R`), not to proportions, so its effect depends on the model's number unit (`count_units`: legacy individuals vs thousands from `opal_setup()`); the fix is planned for stage 1b (#352). On the observed side the constant is added to the observed proportions in the data preparation (`R/composition-schemes.R`), which is unit-free |
| `min_size`, `max_size` | dbl | | yes | grid ends | Lower edges of the first and last model bins kept, or NA for no limit (`setup_likelihood` when negative or not finite). Weight compositions of a model without `weight_bin_*` settings have no model bins: any number >= 0 is allowed there, and a sample keeps its bins from the one that `min_size` lies in to the one that `max_size` lies in, whole. A limit or a bin edge within `length_edge_tol` or `weight_edge_tol` of an edge is that edge; `tails` says what happens to the fish outside |
| `tails` | chr | | yes | `"accumulate"` | Fish outside `min_size`/`max_size` (#380). `"accumulate"`: added to the end bins, in data and prediction. `"truncate"`: dropped on both sides, and n is that of the fish inside, before `n_cap` and `var_adjust`; a sample with none inside is not used. On the 0.2.0 engine, and under the legacy preset, `"truncate"` drops the predicted fish only: observed ones are added to the end bins, so it is only for data without fish outside; `setup_truncate_tails` warns |
| `form` | chr | | yes | `"auto"` | Fishery compositions: `"auto"` (catch-weighted when several pulses or continuous F, else snapshot), `"snapshot"`, `"catch_weighted"` |
| `length_time` | chr | | yes | `"observation"` | `"observation"` or `"pulse"` |
| `origin` | chr | | no | | `"default"`, `"data"`, `"preset"`, `"user"` (informational, as in `timing`) |

The engine of 0.2.0 takes one value per composition component for
`distribution`, `n_cap`, `add_to_comp` and `tails`; unequal values within a
component are rejected there (`setup_likelihood`). The new engine takes them for
each fleet (ENGINE-SPEC section 1, *(proposed, #300)*).

`min_size` and `max_size` NA mean the ends of the model's grid (bins are
not dropped or pooled), so a default row holds when the grid changes.

**Defaults from `opal_config()`** (#240; `R/config-likelihood.R`): one row
per index series (`"lognormal"`), one per fleet with length compositions and
one per fleet with weight compositions (fleets in `fleets` order;
`"multinomial"`, `var_adjust` 1, `n_cap` NA, `add_to_comp` `1e-8`,
`min_size`/`max_size` NA, `"accumulate"`, `"auto"`, `"observation"`), and
one row each for `"recruitment"`, `"initial_recruitment"`, `"prior"` and
`"penalty"` (target NA, composition columns NA); every row group `"all"`,
`use = TRUE`, `lambda = 1`, origin `"default"`. Columns that do not apply to a component (composition options
on index and scalar rows; `distribution` on scalar rows) are NA.

**Dirichlet-multinomial by default** (default preset; #246, project lead
2026-12-15). Under the default preset `opal_config()` then sets every
composition row's `distribution` to `"dirichlet_multinomial"` (0.2.0's
saturating form, SS3 CompError 2: concentration theta x the predicted
proportions) and writes,
per fleet and composition type, its dispersion row (`length_comp_theta`
or `weight_comp_theta`, `target` the fleet, `init` 1, estimated, origin
`"default"`, prior lognormal median 1 SD 2 of the log: 0.2.0's normal(0,
2) on log theta), after the index observation rows. The data then weigh
themselves: a sample of input size n counts as n (1 + theta) / (n +
theta). `config_default_likelihood` says so and names
`opal_data_weights()`, which shows each data set's weight after a fit.
`weights(distribution = "multinomial")` restores the multinomial and
removes the dispersion rows, and `weights(distribution =
"dirichlet_multinomial")` writes them back as `opal_config()` does (section
6.2). `opal_data_weights()` sums the seven weighted terms of the objective
(recruitment, initial recruitment, prior, penalty, indices, length and
weight compositions), so its shares are of the objective whatever the
likelihood weights. The legacy preset keeps the multinomial.

One rule for dispersion rows (project lead, 2026-12-15): under the default
preset every composition dispersion row, Dirichlet or
Dirichlet-multinomial, is estimated with the default prior, whether
`opal_config()` or `weights()` writes it; under the legacy preset it is
fixed at 1 with no prior (0.2.0's `get_map()`). `opal_data_weights()`
reports fits with random effects by the terms of the joint objective at their
fitted values, and says so *(proposed, #312)*.

**Joint compositions** (reservation R9, stage 11a): a row whose group holds
both sexes, applied to sexed samples (`compositions.sex` set), is one joint
composition, with proportions over sex x bin summing to 1 (SS3 sex 3); rows
of single-sex groups are separate per-sex compositions (SS3 sex 1, 2);
samples with `sex` NA in a sexed model are compared with the sum over
sexes (SS3 sex 0). Rows for a group other than `"all"` are `stage_sex`.
A sample covers every morph of its sex. A `sex` that no partition has is an
error of `opal_setup()` from stage 11a on; until then such samples are
`stage_sex` (ENGINE-SPEC R60).

**Reserved names** (names are additive; `opal_setup()` reports the stage):
the components `"age_composition"` and `"conditional_age_at_length"` (R10,
`stage_age_data`), `"discard"` and `"retained_composition"` (R13,
`stage_retention`), `"initial_catch"` (R12, `stage_initial_state`) and
`"catch"` (R15, `stage_catch_likelihood`); the distribution
`"dirichlet_multinomial_linear"` (SS3 CompError 1, `stage_distribution`: concentration
n x theta x p, effective n = (1 + n theta) / (1 + theta)). `"dirichlet_multinomial"` is
the saturating form (SS3 CompError 2: concentration theta x p, effective n =
n (1 + theta) / (n + theta)); it is not renamed.
Composition rows with large input sample sizes under the multinomial are
listed by `setup_composition_n` (median effective n, after `n_cap` and `var_adjust`, above 1000 per sample).

### 5.11 `outputs`

ADREPORTed quantities.

| Column | Type | Key | NA | Default | Meaning |
|---|---|---|---|---|---|
| `quantity` | chr | yes | no | | `"spawning_biomass"`, `"dynamic_unfished_spawning_biomass"` (0.2.0's `spawning_biomass0_y`), `"static_depletion"`, `"dynamic_depletion"`, `"recruitment"`, `"numbers"`; on the new engine also `"vulnerable_biomass"` of an index (#303) |
| `target` | chr | yes | yes | NA | NA = the population; a fleet or index for a per-fleet quantity (reservation R8) |
| `age_lower`, `age_upper` | dbl | yes | yes | NA | Age range in years, inclusive; NA = no limit (reservation R8) |
| `adreport` | lgl | | no | TRUE for the first four, FALSE otherwise | ADREPORT it |
| `by_partition` | lgl | yes *(proposed, #303)* | no | FALSE | Per partition (opt-in; cost grows with the reported count) |
| `origin` | chr | | no | `"default"` | `"data"`, `"default"`, `"preset"`, `"user"` (informational, as in `timing`; #241) |

Default (#241, both presets): one row per quantity above, in that order,
with `target`, `age_lower` and `age_upper` NA. Reserved quantity names
(#285, R8; setup rejects them until the stage that adds them, #243
`stage_outputs`): `"fishing_mortality"` with its kind in the name
(`"fishing_mortality_apical"`, `"fishing_mortality_average"`; over
`age_lower`-`age_upper`, stage 3) and `"vulnerable_biomass"` (target a fleet
or index, at the observation time; stage 1b).

*(proposed, #303)* **On the new engine** (`engine = "event_walk"`) every quantity runs but
`"fishing_mortality_*"` and `"vulnerable_biomass"` of a fleet (`stage_outputs`):

| Quantity | Value (ENGINE-SPEC R45) | Takes |
|---|---|---|
| the first four | at the start of each step and the end of the last | |
| `"recruitment"` | the youngest age class of the initial state, then the recruits of each step when they enter | |
| `"numbers"` | numbers over the age range, at the same times | `age_lower`, `age_upper`; a range without an age class is `setup_outputs` |
| `"vulnerable_biomass"` | what the index sees at the time of each observation that the model uses, in weight or numbers as the index | `target`, an index |

With `by_partition` a row gives these values for each partition; depletion is then relative to the
unfished output of the same partition. The table can be changed on a fitted object:
`opal_update(fit, outputs = )` keeps the fit and the draws and calculates the values and
their standard errors at the stored estimates. `opal_fit()` and `opal_attach_fit()` calculate them after their check when the table is not
the default one; for the default rows, whose standard errors would make every fit take longer,
use `opal_update(fit, outputs = fit$config$outputs)`. `opal_derived(fit, "outputs")` gives the table:
the columns of ENGINE-SPEC R44: `year` (model year), `step` and `t` (calendar time), `partition`, `sex`,
`area`, `morph`, the row's `quantity`, `target`, `age_lower`, `age_upper`, then `units`, `value` and `se`. Where it
was not calculated, the error `outputs_missing` names the call. `se` is NA
where opal gives no standard error (section 5.12a: `outputs_no_se`), and for a value that is 0 or that no
estimate moves, such as static depletion at the start without initial fishing.

### 5.12 Units: table values and engine scales

Table values are in fishery terms (annual rates, ages in years, lengths in
`length_units`, weights in `mass_units`; section 5.2, cm and kg by default);
setup converts `init`, bounds and prior parameters to the engine's
per-step estimation scale. Ages: table age = engine age x `dt`, engine ages
counted in steps from the engine `min_age`. An age-indexed element's `index`
is its age class, `engine age - engine min_age + 1`; a length-indexed
element's `index` is the model length bin.

| `quantity` | `parameter` | Table unit | Engine value (0.2.0 name) |
|---|---|---|---|
| `stock_recruit` | `B0` | unfished spawning output (`mass_units` x `count_units` when spawning output is mature biomass) | `log(B0)` (`log_B0`) |
| | `steepness` | proportion | `log` (`log_h`) |
| | `sigma_r` | SD of log recruitment | `log` (`log_sigma_r`) |
| `recruitment_deviation` | `recruitment_deviation` | log-scale deviation | unchanged (`rdev_y`; `rdev_est` on the engine "event_walk") |
| | `recruitment_bias_adjustment` | proportion | unchanged (`bias_adj_y`) |
| `initial_state` | `initial_f` | annual instantaneous F | `log(F * dt)` (`log_init_F_f`) |
| | `initial_deviation` | log-scale deviation | unchanged (`init_rdev_a`) |
| | `initial_bias_adjustment` | proportion | unchanged (`init_bias_adj_a`) |
| | `initial_depletion` | proportion of unfished | `log` (stage 9) |
| `catchability` | `catchability` | by the setting `catchability_unit` (below): `"centred"`, q relative to the index's centred prediction (0.2.0 centres log predictions per index), or `"uncentred"` | `log` (`log_cpue_q`) |
| `index_observation` | `index_creep` | increment of the multiplier per row of the index, in time order (0.2.0) | unchanged (`cpue_creep`) |
| | `index_extra_sd` | SD added in quadrature to `sd_log` (0 = none) | `log` (`log_cpue_tau`; 0 -> `-Inf`) |
| | `index_hyperstability` | exponent on what the index sees of the stock, relative to the unfished stock under `catchability_unit = "uncentred"` | `log` (`log_cpue_omega`) |
| `composition_dispersion` | `length_comp_theta`, `weight_comp_theta` | Dirichlet(-multinomial) dispersion | `log` (`log_lf_tau`, `log_wf_tau`) |
| `selectivity_length`, `selectivity_age` | `selectivity` | the form's slots by name in natural units (section 5.12a: lengths in `length_units`, ages in years, probabilities, shapes; 6 slots for the 0.2.0 forms; unused slots hold the source value) | by the slot's conversion on the version's grid (section 5.12a; `par_sel`) |
| | `selectivity_at_age` | proportion | unchanged (`sel_fa_external`) |
| | `selectivity_at_length` (`selectivity_length`, form `"fixed"`; `index` = model length bin) | proportion | none in 0.2.0 (stage 5) |
| `growth` | `growth_L1`, `growth_L2`, `growth_L0` | `length_units` | `log` (`log_L1`, `log_L2`, `log_L0`) |
| | `growth_k` | per year | `log(k * dt)` (`log_k`) |
| | `growth_k_multiplier` (form `"von_bertalanffy"` only) | multiplier at an age | `log` (`log_k_mult`) |
| | `growth_rmax`, `growth_k_cessation` | per year | `log(x * dt)` (`log_rmax`, `log_k_gc`) |
| | `growth_t50`, `growth_age_offset` | years | `/ dt` (`t50_gc`, `growth_age_offset`) |
| | `growth_ref_age_1`, `growth_ref_age_2` | years | `/ dt` (`A1`, `A2`, engine ages) |
| | `growth_richards_b` | shape | unchanged |
| `growth_variability` | `growth_cv_1`, `growth_cv_2` | CV | `log` (`log_CV1`, `log_CV2`) |
| | `growth_sd_1`, `growth_sd_2` | `length_units` | `log` (`log_SD1`, `log_SD2`) |
| `natural_mortality` | `natural_mortality` | annual M | `M * dt` (`M`) |
| `maturity`, `fecundity`, `weight`, `spawning_potential`, `sex_ratio` | same names | proportion, relative units, or `mass_units` (`weight`) | unchanged |
| `length_weight` | `length_weight_a`, `length_weight_b` | W = a L^b, L in `length_units`, W in `mass_units` | unchanged (`lw_a`, `lw_b`) |
| any with deviations | `<quantity>_deviation` (index: step), `<quantity>_deviation_sd` | on the quantity's estimation scale; SD | unchanged; `log` (stage 5) |
| `survival` | `survival_deviation`, `survival_deviation_sd` | log-scale deviation on numbers at age; SD | not scheduled |
| `movement` | `movement` | annual rate | per step (stage 11b) |

**Catchability unit** (#285, reservation D5, narrowed by the project
lead). 0.2.0 centres each index's log predictions (`get_cpue_like()`):
`log pred_i = log(adjust_i) + omega log(sum_n_i) - centre + log_cpue_q`,
with `centre = log(mean_i(adjust_i sum_n_i^omega))` over the index's rows.
The centre depends on every parameter but q, so no constant converts
between the centred and the uncentred q.

The setting `catchability_unit` (#302; `dev/ENGINE-SPEC.md` section 8) says
which one the tables hold: init, bounds and the centre of a prior.

* `"centred"`: relative to the index's centred prediction. All that the
  0.2.0 engine and stage 1a have.
* `"uncentred"`: the index's prediction is q times what it sees of the stock,
  biomass (`mass_units` x `count_units`) for an index in weight, else numbers
  (`count_units`), with creep. Hyperstability is relative to the unfished stock (decided on
  2026-12-31, `dev/ENGINE-SPEC.md` section 8), so q is the index per unit of the stock when
  the stock is unfished.
* **Start** *(proposed)*. A default start (`opal_config()`, `form()`) is, for
  each version, `q = exp(mean(log index)) / V`, with `mean(log index)` over
  the values of the indices that use the version (rows inside the calendar)
  and `V` what they see of the unfished equilibrium at the starting values:
  the engine without catch, initial fishing and deviations, so that `V`
  follows every rule of the engine. The fitted q is above it by about 1 over
  the mean depletion of the stock. The stock at the starting values would be
  nearer, but a start of B0 that is too low brings that one to nothing, and
  q with its bounds out of reach (on Opakapaka, with a third of the default
  B0, the fitted q was 2e-8 of such a start). Bounds are 0.001 to 1000 times
  the start: with 10, as in the centred unit, a stock below 10% of the unfished one
  over the years of its index has its q at the bound, and a wrong B0. Where the model cannot be calculated, or no observation uses
  the version, q starts at 1 with a message (`catchability_start_unknown`).
* **Default prior** (default preset): lognormal, centred on the start, SD 5; 1.5
  for the centred q. Decided on 2026-12-22, and final since 2026-12-31 after a trial on
  real models (`dev/ENGINE-SPEC.md` section 8).
* The start is a number in the table, as that of B0, and stays when B0,
  growth or selectivity is edited later: bounds and the prior go with it, and
  a prior that followed the start would make another model of each new start
  (after `init_from()`, say). `opal_setup()` says when the start or its bounds
  are far off (`setup_catchability_start`), with calls that move it and keep a `share`
  label, a prior and fitting bounds of the user. `form()` calculates it again and
  drops these.
* **Conversion** *(proposed)*. `setting(cfg, "catchability_unit", )` writes the
  default start of the new unit where the row still has that of the old one,
  and converts every other value at the starting values, `log q
  (uncentred) = log q (centred) - centre`, so that the predictions
  there stay; bounds and the centre of a prior go with it
  (`verb_catchability_unit`). A default prior (1.5) gets the SD of the new unit (5), and
  back, and default bounds the upper one of the new unit; another prior keeps its SD.
  Both are known by the lower bound, 0.001 times the start that they were written
  around, or by the rule of the start, also when `init` has moved since. A version for several indices, or versions with
  one `share` label, are converted at the mean of their centres by observation, and the message
  says that the model changes. A fixed value is not converted
  (`verb_catchability_fixed`), nor is one where the catches leave less than
  1% of the unfished stock. A version without observations goes with its `share` label;
  without one it keeps its number.
* One q for an index in weight and one in numbers is an error under `"uncentred"`
  (`setup_catchability_mixed`): it would be per unit of two quantities at once.
* `init_from()` converts between the units at the estimates of the fit
  (`init_from_catchability`). A parameter list, a fit without a configuration and a 0.2.0 fit with
  hyperstability other than 1 do not give the centre of the unit: their centred q, the same quantity in
  both engines, is converted in the configuration once that has the other values of the fit. Versions
  with one `share` label in `cfg` get one value, the mean of the converted ones over their observations on
  the log scale, as at a change of the unit. Bounds and priors stay.
* `opal_catchability(fit)` gives both, and the `centre`, for a fit of either
  engine and unit. In `opal_estimates()` the uncentred q has a unit ("per
  t", "per 1000s"), the centred one none, so that `opal_compare()` does not
  compare them.

The setting `average_catchability` (#444; `dev/ENGINE-SPEC.md` R38a). That opal averages over an
uncentred q by default in a model with random effects, with a setting to switch it off, was decided on
2026-12-31; the details are *(proposed)*.

* It acts when an estimated parameter other than catchability is random. Penalised fits never change.
* `random = TRUE` on all rows of catchability wins over the setting: q is then a random effect like any
  other (only in the last phase, and drawn by a simulation), without the messages below.
* Every estimated value is averaged over, once for a `share` label, a version of several indices or a
  block of years; a fixed one stays fixed. One that no observation with a weight uses and that has no
  prior with a weight is held at its start (`setup_average_catchability_held`), because its integral is
  infinite. A phase that it leaves with nothing new goes, and the later ones are numbered again.
* A prior counts as before. Bounds do not in the fit (`setup_average_catchability_bounds` for bounds other than 0 and Inf
  and than the default ones, which are known as at a change of the unit: by their ratio, and by the start, the centre of the
  prior or the rule for the start). The message names `priors()` for a value without a prior, with the default one, which
  is wide, or with one without weight; one call for all versions that share a value. Joint sampling does not average and keeps
  them: its posterior is the same with `"auto"` and `"no"`. A fitted q outside them starts the chains just inside
  (`mcmc_averaged_start`), unless `init` starts them elsewhere. `opal_mcmc(laplace = TRUE)` is as the fit.
* The phase of a row of catchability holds for the phases before the last, where q is a fixed effect
  without bounds.
* `setup_average_catchability` names the versions and the way out.
* `opal_compare()` has `average_catchability`, `"yes"` or `"no"` as the fit did, among the rules in which fits differ.

**Analytic catchability** (form `"analytic"` of `catchability`, section
7.2; reserved, no code in stage 1a; engine stage 8, not before 1b). q is
not a parameter: the version has no `catchability` row, and `log q` is
profiled out in closed form given the other parameters. For the indices
that use the version, with residuals on the log scale `r_i = log index_i
- log(adjust_i) - omega log V_i` (`V_i` the vulnerable quantity, `omega`
the hyperstability exponent, so hyperstability enters through the
predicted term) and weights `w_i = lambda_i / sigma_i^2` (`sigma_i^2 =
sd_log_i^2 + extra SD^2`; `lambda_i` the index's likelihood weight,
section 5.10, 0 when its row has `use = FALSE`), `log q` minimises the
same weighted objective as an estimated q, `sum_i w_i (r_i - log q)^2 / 2`,
so `log q = sum_i w_i r_i / sum_i w_i`. A normal prior on `log q` (mean
`m`, SD `s`, prior weight `lambda_p` = `prior_lambda`) adds `lambda_p (log
q - m)^2 / (2 s^2)` to that objective: `log q = (sum_i w_i r_i + lambda_p m
/ s^2) / (sum_i w_i + lambda_p / s^2)`. (Two indices sharing q, equal
variances, residuals 0 and 2, weights 1 and 3: `log q = 1.5`.) With every
`w_i` 0 and no prior, q is undefined and setup rejects it. Conditions:
the index likelihood is lognormal; the version does not vary in time
(no per-step `version_map` rows, no deviations) and is not a random
effect; a version shared by several indices takes the joint weighted
mean over all their rows (one q), never per index. Under MCMC a profiled
q is not a sampled one: Bayesian runs need q as a parameter
(`"estimated"`) or the q-integrated likelihood, and setup says so. The
q reported after a fit is the uncentred q. Setup issues
`stage_catchability_form` until the engine has it (section 9.5).

Selectivity is in fishery terms: section 5.12a gives each slot of the three
forms a name, a natural unit and a conversion to the engine's `par_sel`
slots on the version's grid. SS3-style patterns (`convert_ss3_selex_to_rtmb()`
is not elementwise, not injective and not bit-exact) remain the stage 5
helper's; `convert_rtmb_selex_to_ss3()` reads the slots in SS3 terms.

**Observation units** (#255; converted by #243). `opal_setup()` converts
observations with named units to the model's units (section 5.2) and says
so (`setup_units_converted`, one message listing every conversion);
`"weight"`, `"numbers"` and bin edges without `bin_units` are used as
stored.

| Observation | Unit dimension | Converted to | Factor |
|---|---|---|---|
| catch | mass | `mass_units` x `count_units` | `factor(unit) / (factor(mass_units) * factor(count_units))` |
| catch | count | `count_units` | `factor(unit) / factor(count_units)` |
| length composition bins | length | `length_units` | `factor(unit) / factor(length_units)` |
| weight composition bins | mass | `mass_units` | `factor(unit) / factor(mass_units)` |
| index | mass or count | not converted | catchability absorbs the scale; the dimension sets weight or numbers |

Each conversion is one ratio `r` (the Factor column), computed from the
catalogue factors and applied once: returned unchanged when `r` is 1, by
division when `1 / r` is a whole number (mm to cm: `x / 10`; kg to t:
`x / 1000`), and by multiplication otherwise, so a decimal conversion gives
the correctly rounded value a user would type (300 mm is exactly 30 cm;
`300 * 0.1` is not). For catch in a mass unit, the ratio is
`factor(unit) / (factor(mass_units) * factor(count_units))`, not two
conversions in turn, so catch in t under the defaults (kg x 1000s) is
identical to the data. The internal helpers of #255 do this and setup uses
them: `.opal_unit_convert()` (one dimension), `.opal_unit_to_biomass()`
(catch to the biomass unit) and `.opal_biomass_unit_name()`, which names the
biomass unit in `setup_units_converted`: "t" when `mass_units` x
`count_units` is 1000 kg, "kg" when it is 1 kg, else "{mass_units} x
{count_units}" (e.g. "lb x 1000s").

The data object is never changed: conversion happens in setup, and the
configuration's tables keep the data as recorded (invariant 8). An index's
units reach the engine as weight (mass) or numbers (count) only.

Products with `dt` are exact for `dt` = 1, 1/2, 1/4. For the four bundled
models every conversion above except selectivity's (section 5.12a, about 5e-14 at the default bounds) round-trips bit-for-bit, except the
catchability of `opal_baseline`: the tables hold `q = exp(log_cpue_q)` and the
recompute path returns `log(exp(log_cpue_q))`, which for its four estimated
values is up to 6 ulps (8e-17) from the source. Identity of the adapter does
not rely on these conversions: the legacy record restores the lists bit for bit
(section 8.4).

### 5.12a Selectivity parameters by name and in natural units

Specification addendum for #337 (step (a); step (b) implemented it). It replaces the last paragraph of section 5.12 ("Selectivity stays
in engine slots in stage 1a") and answers question 2 of section 10 for
the three forms the 0.2.0 engine runs. Every number below is checked by
`spec-check.R` (sandbox, `orchestration/opal-milestone-1/prs/337-selectivity-natural-units/`).

**The rule.** The prior is evaluated on the estimation scale; the user gives
its centre in natural units (converted exactly) and its spread on the
estimation scale, so no Jacobian term arises. Everything else in this
section is the consequence of that sentence for the slots of each form.

**What changes and what does not.** The engine does not change: it still
receives the six real-line slots of `sel_logistic()`, `sel_double_normal()`
and `sel_double_richards()` (`par_sel`), and a fitted `par_sel` keeps its
meaning. What changes is the meaning of the `selectivity` rows of
`parameters`: `init`, `lower`, `upper` and the prior parameters are in the
natural unit of the slot (table below), as for every other family, and
`opal_setup()` converts them to engine slots. The table stays keyed by
`index` (the slot number); no column is added. Slot names live in the form
registry (`R/opal-forms.R`) and are looked up, never stored.

**Names for age bases (#348).** For `selectivity_age`, `summary()` of a
configuration, messages, fit outputs and help use `a50` and `a95_minus_a50`
(logistic) and `ascending_a50`, `ascending_a95_minus_a50` and
`descending_a05_minus_a50` (double Richards); derived quantities read `a95`
and `a50`. `parameter_values()` and `priors()` take these names for
`slot =` and still take the length names (`l50`, ...) for `selectivity_age`;
the age names are not slots of `selectivity_length`. The stored table is
keyed by `index`, so no stored value, objective or contract changes.

#### Conversion

Let `x` be the grid the engine receives for the version: model length bin
midpoints (`length_units`, here cm) for `selectivity_length`, and for
`selectivity_age` the engine ages in steps (`min_age / dt + 0, 1, ...`; the
grid `get_selectivity()` passes). Convert it to table units, `xn = x * k`
with `k = 1` for length and `k = dt` for age (table age = engine age x `dt`,
section 5.12), and let `mu = mean(xn)`, `s = sd(xn)`, `bw = xn[2] - xn[1]`,
`xmax = max(xn)`. Because `mu`, `s` and `bw` scale with `k`, every formula
below is the same for lengths and ages; a natural value in years is converted
on the grid in years. (`dt` = 0.25, ages 0.25-10 years: `mu` = 5.125 yr,
`s` = 2.923 yr; an `l50` of 3 yr is slot -0.727.) The names, units and
conversions are:

| Form | Slot | Name | Natural unit | Engine slot from the natural value `v` | Row transform | Natural value from slot `p` |
|---|---|---|---|---|---|---|
| logistic | 1 | `l50` | length (cm) / age (yr): 50% selected | `(v - mu) / s` | `none` | `mu + p s` |
| | 2 | `l95_minus_l50` | same unit, `> 0`: 95% selected minus 50% selected | `log(v / s)` | `log` | `exp(p) s` |
| | 3-6 | `unused_3` ... `unused_6` | none (hold the source value) | unchanged | `none` | `p` |
| double normal | 1 | `peak` | length / age | `(v - mu) / s` | `none` | `mu + p s` |
| | 2 | `plateau_fraction` | proportion in (0, 1) of the room `0.99 xmax - peak - bw` between `peak + bw` and the top of the grid; the plateau ends at `peak2 = peak + bw + plateau_fraction (0.99 xmax - peak - bw)` | `logit(v)` | `logit` | `expit(p)` |
| | 3 | `ascending_width` | length / age, `> 0`: distance below `peak` at which the ascending Gaussian is 0.5 (half-width at half height) | `2 log(v / s) - log(log 2)` | `log` | `s sqrt(log(2) exp(p))` |
| | 4 | `descending_width` | the same above `peak2` | as slot 3 | `log` | as slot 3 |
| | 5 | `start` | probability in (0, 1): selectivity at the smallest bin (SS3 initial) | `logit(v)` | `logit` | `expit(p)` |
| | 6 | `end` | probability in (0, 1): selectivity at the largest bin (SS3 final) | `logit(v)` | `logit` | `expit(p)` |
| double Richards | 1 | `ascending_l50` | length / age: 50% point of the ascending limb | `(v - mu) / s` | `none` | `mu + p s` |
| | 2 | `ascending_l95_minus_l50` | length / age, `> 0`: `log(19) / slope` of the ascending limb; the distance from its 50% point to its 95% point at shape 1 | `log(v / s)` | `log` | `exp(p) s` |
| | 3 | `ascending_shape` | shape `gamma_1 > 0` (1 = logistic; no unit) | `log(v)` | `log` | `exp(p)` |
| | 4 | `descending_offset` | length / age, `> 0`: the 50% point of the descending limb minus `ascending_l50` | `log(v / s)` | `log` | `exp(p) s` |
| | 5 | `descending_l05_minus_l50` | length / age, `> 0`: `log(19) / slope` of the descending limb; the distance from its 50% point down to its 5% point at shape 1 | `log(v / s)` | `log` | `exp(p) s` |
| | 6 | `descending_shape` | shape `gamma_2 > 0` | `log(v)` | `log` | `exp(p)` |

Choices that make bounds and priors independent of each other (each slot
means the same thing whatever the other slots are):

* A width, offset or fraction replaces an absolute second location. The
  logistic's 95% length is `l50 + l95_minus_l50`, the Richards descending
  50% point is `ascending_l50 + descending_offset` and the double normal's
  plateau end is `peak2` above: a bound or prior on an absolute second
  location would depend on an estimated first one. Each is reported next to
  its name in `summary()` and in the setup message (`L95`, `L50 of the descending limb`,
  `peak2`), derived, never a row.
* The double normal's plateau is a proportion because the engine places
  `peak2` as a fraction of the room above the peak (`sel_double_normal()`);
  a width in cm would have a range that moves with `peak`.
* The widths of the double normal are half-widths at half height of the raw
  Gaussian of each limb: it is exactly 0.5 there. The curve itself is 0.5
  there only when the limb has fallen to near 0 by the end of the grid and
  `start` (or `end`) is near 0. `spec-check.R` checks the 0.5 to 4e-4 at a
  synthetic peak well inside the grid; at the data-derived starts of
  `fishing_ll_1` on the IO grid the curve at `peak - ascending_width` reads
  0.369, because the grid starts at 12.5 cm, before the limb has fallen to 0.
  `start` is the curve's value at the first bin the limb covers and `end` at
  the last.
* Slots 3-6 of the logistic and other unused slots hold the source value
  (section 5.12) with transform `none` and the engine's bounds. They keep
  today's prior, `normal(init, 2)` on the slot (SD 2 in the slot's own
  unit, which here is the engine unit): 0.2.0 writes a prior on all six
  slots of every version and counts it in the objective (`lambdas$
  prior_mapped_only` is `FALSE` by default), so dropping them would change
  the objective by a constant and break the acceptance test. A value
  written there is stored as is. `slot =` of `parameter_values()` and
  `priors()` refuses `unused_k` like any other wrong name *(proposed, #390)*;
  `index =` reaches these rows.
* **Sharing.** A `share` label ties engine slots, and the table holds natural
  values, so rows of different slot kinds (a location and a width, a width
  and a probability), or of different quantities (length and age grids),
  would share one engine value while their natural values differ: the
  second row's `init` would be replaced and the fitted values would no
  longer be equal in cm. Such a label is a `setup_share_conflict` naming the
  slots; slots of the same kind on the same grid (two locations, two widths,
  two of the double normal's widths) share as before, and the value written
  is the one the shared estimate starts from.
* Stage 5 forms (`cubic_spline`, `cubic_spline_monotone`, `fixed`) declare
  their own slot names, natural units and conversions in the registry; this
  section sets the pattern (a name, a unit, an affine or log/logit
  conversion on the version's grid) and nothing else.

**No grid, no natural-unit values (B1).** The conversion needs `mu` and `s`
of the version's grid. A configuration whose model length grid has fewer
than two bins (`s` is `NA`), or a `selectivity_age` version without `n_age`
and `min_age` (no engine ages), has none. Then `opal_config()` and `form()`
write no values for the parametric forms' rows and say so (`verb_form_values`
style: "form(): selectivity version '{version}' needs the {length bins /
age classes} to convert natural units; give them with opal_config(length_bins
= ) or biology(n_age = )."), and `opal_setup()` reports a version with
selectivity rows and no grid as `setup_selectivity_no_grid`. A parametric
selectivity on lengths needs at least two model length bins (`length_bin_count
>= 2`).

Natural values that have no slot: a width, offset or shape `<= 0` and a
probability outside (0, 1) are `setup_selectivity_value`. A double normal
`peak >= 0.99 xmax - bw` has a slot, and the engine runs there (a peak of
198 cm on the IO yellowfin grid, limit 195.5 cm, gives a finite curve): only
`plateau_fraction` loses its meaning, because `peak2` falls below
`peak + bw`. It is a message (`setup_selectivity_plateau`), so `init_from()`
and an estimate near the default upper bound never write a value setup
rejects; `peak2` is reported as computed. Two places are singular in the
double normal and are `setup_selectivity_value` (error), with the remedy
"move the peak off the grid edge or narrow the limb": a `peak` within
`1e-6 ascending_width` of the smallest grid value (the engine divides by
`1 - exp(-d^2 / upselex)`, which is 0 at `d = 0` and loses every digit below
`d / width` of about `1e-8`; `spec-check.R`: NaN at `xmin` and at
`xmin + 1e-9 s`, finite at `xmin + 1e-4 width`), and a `peak2` within
`1e-6 descending_width` of the largest grid value (the same division on the
descending side; reachable only when `peak` is in the plateau message's
zone). **The guard keeps the engine finite:** the double normal limb is NaN
when `1 - exp(-d^2 / upselex)` rounds to 0, that is when `d / width` (`d`
the distance from the peak to the first grid value, or from `peak2` to the
last) is below about `1.3e-8`, at any width; the engine is finite wherever
the guard passes (`d / width >= 1e-6`). **Upper clamp:** the range of log
rows is `-700 <= p <= 30`, a backstop that keeps `exp()` finite (a double
normal width of `3e6` grid SDs; for an interior peak the engine is finite to
`p` = 37 and NaN from 38 on the IO yellowfin grid and a mm grid,
`spec-check.R`, but NaN appears earlier for a peak near the edge, for example
at `p` = 30 with the peak 0.01 `s` from `xmin`, which the guard catches). An
import clamped to 30 on a double normal width therefore gets the guard error
when its peak is near the grid edge, which is right for a sentinel. The
engine bounds (-7 to 7) are inside the range. **Infinite bounds** convert to infinite bounds and are never
clamped: `-Inf` and `Inf` map to `0` and `Inf` on log rows and to `0` and
`1` on logit rows (a natural bound of 0 on a log slot is the unbounded
`-Inf` of the engine scale, section 5.9; 0 and 1 are allowed as logit
bounds, while `init` and `prior_par1` stay strictly inside (0, 1)). `lower` and `upper` convert with the same function, so
today's engine bounds, -7 to 7 on every slot and -10 to 7 on the double
normal's `start` and `end`, become, on the IO yellowfin grid (`mu` 107.5 cm,
`s` 57.01 cm), `l50`, `peak`, `ascending_l50` -291.6 to 506.6 cm; the logistic
and Richards widths and offsets 0.052 to 62,500 cm; the double normal's widths
1.4 to 1,570 cm; shapes 0.0009 to 1097; `plateau_fraction` 0.0009 to 0.9991;
`start` and `end` 0.000045 to 0.9991. The default bounds are these exact
conversions (they keep 0.2.0's search space); a user narrows them in the
natural unit (`lower = 20, upper = 160` for a peak in cm). The conversion is
increasing in each slot, so a lower bound stays a lower bound.

#### Priors

A prior is stored in the table unit and evaluated on the estimation scale
of the row's `transform` (section 5.9, reservation R11), exactly as for the
other families:

| Slot kind | Row transform | `prior` | `prior_par1` | `prior_par2` |
|---|---|---|---|---|
| a location (`l50`, `peak`, `ascending_l50`) | `none` | `"normal"` | centre in the natural unit (cm, yr) | SD in the natural unit (cm, yr) |
| a width, offset or shape | `log` | `"lognormal"` | median in the natural unit | SD of the log |
| a probability or fraction (`plateau_fraction`, `start`, `end`) | `logit` | `"logitnormal"` | centre as a probability (`logit(par1)` on the estimation scale) | SD on the logit scale |

`"logitnormal"` follows the `"lognormal"` pattern (`prior_par1` in the
table unit, `prior_par2` on the transformed scale), so `par1` is in table
units for every prior type. In stage 1a a selectivity prior is
`"normal"` (location slots), `"lognormal"` (log rows) or `"logitnormal"`
(logit rows), all normal on the engine slot: `"student"` and `"beta"` are
reserved for selectivity until stage 1b removes the adapter (beta on a
`none` row gives NaN, and the adapter keeps one prior type per parameter,
which a Student-t on a location would break; R11). The type check of
`setup_prior` for selectivity rows becomes `none` rows `"normal"`, `log` rows
`"lognormal"`, `logit` rows `"logitnormal"`, with the message naming the slot
and version, and `"logitnormal"` requiring `prior_par1` in (0, 1); section 5.9's
prior types gain `"logitnormal"` and R11 (3) reads "with a logit-normal
prior; beta reserved".

Setup maps the centre exactly (the conversion above) and the spread by the
constant slope of the conversion of the slot: the SD of a location divides
by `s`, the SD of a double normal width multiplies by 2 (its slot is `2 log
width` plus a constant), the others by 1. The density is then evaluated on
the engine slot with the converted parameters. The slopes are constants of
the grid, so no term depends on a parameter and no Jacobian arises; the
objective of a configuration in natural units equals that of the
real-line configuration it converts to, priors included, which is the
acceptance test. (A density written on the estimation scale differs from
the engine-slot density only by the constant `log` of the slope.)

**Default priors.** `opal_config()` and `form()` (default preset) write, per
slot, the prior that is today's, expressed in natural units, centred on the
row's start as now (section 5.9):

| Slot | Default prior | On the IO yellowfin grid (SD) |
|---|---|---|
| `l50`, `peak`, `ascending_l50` | normal, centre = start, SD `2 s` | 114.0 cm |
| `l95_minus_l50`, `ascending_l95_minus_l50`, `descending_l05_minus_l50`, `descending_offset`, shapes | lognormal, median = start, SD of log 2 | factor e^2 = 7.4 |
| double normal `ascending_width`, `descending_width` | lognormal, median = start, SD of log 1 (engine SD 2 on `2 log width`) | factor e = 2.7 |
| `plateau_fraction`, `start`, `end` | logitnormal, centre = start, SD 2 on the logit scale | |
| unused slots (`unused_3` ... `unused_6`) | normal, centre = source value, SD 2 (as today; it counts in the objective) | |
| fixed slots of a used form (e.g. the double normal's `start` and `end` while fixed) | as the slot's kind above: kept, so the objective is the 0.2.0 one | |

This default is deliberately the 0.2.0 objective, rewritten in fishery
terms: the SD in cm is `2 s`, which is a very wide prior on a location
(114 cm on a grid of 190 cm), so in practice the default location prior
is nearly flat, and the centre it has is the data-derived start. The IO
yellowfin fit's sensitivity to that centre is a property of the model, not
of the units; choosing another default (a different centre, a fixed
SD in cm, or no location prior) changes the default model and the bundled
fits, and is a separate decision (decision 2, below). A user changes
a default by `priors(cfg, "selectivity", version = "fishing_ll_1", slot =
"peak", prior = "normal", par1 = 120, par2 = 30)`: a peak prior centred
at 120 cm, SD 30 cm (the centre converted exactly, the SD by `1 / s`).
Under the legacy preset the priors are the source's engine-slot priors
(normal, centre `par1`, SD `par2`), converted the same way, exactly
invertible: location `normal(mu + par1 s, par2 s)`, logistic and Richards widths and offsets `lognormal(s exp(par1), par2)`,
double normal widths `lognormal(s sqrt(log 2 exp(par1)), par2 / 2)`, shapes `lognormal(exp(par1), par2)`,
logit slots `logitnormal(expit(par1), par2)`.

`lp_prior` is the prior term on the engine slots. It equals the density on
the estimation scale up to the constant `log` of the slot's slope (`log s`
for a location, `log 2` for a double normal width), as for `growth_t50`, and
a density a user computes in natural units (cm, or a probability) differs
from it by the Jacobian of the conversion as well, which is a function of the
value for log and logit slots; the documentation of `lp_prior` says so.

#### The verbs

`parameter_values()` and `priors()` take `slot` wherever they take `index`:
`slot = "peak"` or `slot = c("peak", "plateau_fraction")`, case-sensitive
names of the form registry. A vector `slot` is matched to the values in the
order given (`slot = c("peak", "start"), init = c(120, 0.01)` writes 120
to `peak` and 0.01 to `start`, whatever the table order); duplicated names
are `verb_value`. `slot` is for forms with a fixed set of named slots (the three
forms here); forms with knots or bins (stage 5 splines, `"fixed"`) keep `index`; `index` keeps its meaning (age class, length bin,
step, or the slot number), so existing calls work. Rules:

* `slot` and `index` together: an error (`verb_value`: "parameter_values():
  give `slot` or `index`, not both."), always.
* A name not in the form of a matched version: `verb_value` ("{verb}():
  '{name}' is not a slot of form \"{form}\" (version '{version}'); slots:
  {names}."); with several matched versions of different forms, every name
  must exist in each, else the error names the version. A name means one
  thing in every form that has it (`ascending_width` and `descending_width`
  are the double normal's; the Richards widths have their own names), so a
  call over versions of different forms cannot write different curves
  under one name. `slot` on a
  quantity without named slots is `verb_value`.
* `init`, `lower`, `upper` and the prior parameters of a call are read in
  the natural unit of the matched slot, with the row's unit (a length in
  `length_units`, an age in years); `parameter_values(cfg, "selectivity",
  version = "fishing_ll_1", slot = "peak", init = 120)` writes
  `init = 120` to the row of slot 1 of a double normal version; the engine
  slot at setup is `(120 - mu) / s`.
* `form()` writes the form's starts in natural units (below), and its
  messages, `opal_setup()`'s and `summary()`'s name the slot
  (`peak`, `descending_width`), never "slot 3".
* `print()` of an `opal_config` stays compact. `summary()` shows, per fleet
  and version, the form's slots by name (the `unused_k` slots hidden), the
  estimated ones starred, with value, unit and prior (`normal 132.5 +- 114
  cm`, `lognormal 79.7 x/ 7.4`, `logitnormal 0.018 +- 2`):
  `double_normal: peak 132.5 cm*, plateau_fraction 0.018*, ascending_width
  79.7 cm*, descending_width 10.2 cm*, start 0.0001, end 0.0001`, then the
  derived `peak2 138.6 cm`, and for the other forms `L95` or `L50 of the
  descending limb` (a limb's value, not the curve's: where the limbs overlap
  the curve is lower there). A width is shown as a width, never as "50% at":
  the curve at `peak - ascending_width` is 0.5 only when the limb has
  fallen to near 0 and `start` is near 0. Age selectivity keeps the slot
  names, also in messages; `summary()` of a configuration shows the display
  names that the registry carries per quantity (see "Names for age bases"
  above).

#### Data-derived starts in natural units

The rule of section 5.9 (the pooled composition's mode and half-mode
lengths) reads, per form, with `left` and `right` the lower and upper
half-mode lengths, `mode` the mode, `step` the bin width in table units:

* logistic: `l50 = left` (at most `mode - step`), `l95_minus_l50 = mode - l50`;
* double normal: `peak = mode`, `plateau_fraction = expit(-4) = 0.018`,
  `ascending_width = mode - left`, `descending_width = max(right - peak2, step)`, `start = end =
  expit(-9) = 0.000123`;
* double Richards: `ascending_l50 = left`, `ascending_l95_minus_l50 = mode - left`,
  `ascending_shape = 1`, `descending_offset = right - left`,
  `descending_l05_minus_l50 = max(right - mode, step)`, `descending_shape = 1`.

Age selectivity reads `left`, `mode` and `right` as ages through the mean
length at age (years in the table). The natural starts are the engine
starts of `.opal_selectivity_start()` converted by the table above, so
`form()` and `opal_config()` produce engine slots identical to today's
(round trip 0 to 4e-16 in `spec-check.R`). The estimated slots are kept
within the engine bounds -6.9 to 6.9, that is, within the exact conversions
of those slot values. IO yellowfin, fleet `fishing_ll_1` (grid 12.5-202.5
cm by 5, `mu` 107.5, `s` 57.01 cm):

| Form | Starts |
|---|---|
| logistic | `l50` 52.85 cm, `l95_minus_l50` 79.65 cm (L95 = 132.5 cm, the mode) |
| double normal | `peak` 132.5 cm, `plateau_fraction` 0.018 (`peak2` 138.6 cm), `ascending_width` 79.65 cm, `descending_width` 10.24 cm, `start`, `end` 0.000123 |
| double Richards | `ascending_l50` 52.85 cm, `ascending_l95_minus_l50` 79.65 cm, `ascending_shape` 1, `descending_offset` 96.02 cm, `descending_l05_minus_l50` 16.37 cm, `descending_shape` 1 |

#### `init_from()`, the adapter and the legacy record

* `init_from()` reads the fitted `par_sel` (engine slots) and writes `init`
  as `to_natural(form, par, grid)`: the table above, slot by slot, on the
  configuration's grid. A slot of a form the configuration does not use is
  written as is. The adapter (`opal_from_legacy()`) does the same for
  `par_sel`, bounds and priors. Natural to engine and back is exact to
  rounding for engine slots within the representable range (below): at most
  1e-15 relative on every slot of every form on the IO yellowfin grid, a
  2 cm grid, a non-uniform length grid (logistic and double Richards) and
  age grids with `dt` 0.25 and 0.5; on logit slots the error grows with
  `|p|` (about 1e-16 / (1 - v) in the probability `v`: 2e-14 at p = 5, 3e-13 at 8, 1e-12 at 10, 2e-10 at 15, so a slot written back by `init_from()` is within 1e-13 only below about 8; 5e-14 at the engine bound 7; the limit is the representation of a probability near 1, which the stable forms do not remove). Objectives of the
  bundled 0.2.0 fits (io_yft, opaka) are reproduced bit for bit through
  the legacy record (section 8.4: the record restores the lists), and by a
  configuration written in natural units to rounding of the slot
  (a few ulps; the acceptance test compares the objective to a relative
  1e-10 and the optimum's `par_sel` to 1e-8 absolute).
* `opal_from_legacy()` writes natural values; the legacy record keeps the
  engine slots.
* **Engine values that do not invert.** Logit and log slots convert with
  the stable forms `logit(v) = log(v) - log1p(-v)` and `expit = plogis`.
  The representable range is `-700 <= p <= 15` on logit rows (a probability
  near 0 is exact down to `expit(-700)`; one near 1 loses digits, and
  `expit(p)` rounds to 1 near 37) and `-700 <= p <= 30` on log rows (`exp()`
  underflows below, and the double normal is NaN from 38; see "Upper clamp"). 0.2.0 allows sentinels
  (`get_priors()` keeps slots `<= -100` as their own prior centre; the
  SS3 converter maps SS3's `-999` to `-9`, but a hand-written 0.2.0 list may
  hold `-999`), which can fall outside the range. One rule, applied
  by two functions. `opal_from_legacy()` clamps `init`, every finite bound
  and `prior_par1` together, each as the natural value of the engine value
  clamped to the range (a log slot at `-999` reads as the width of
  `p = -700`, a logit slot at `-999` as `expit(-700)`; its prior is centred
  on that same value, so a sentinel's prior keeps a valid centre and, with
  value and centre both clamped, its term is the constant it was; when the
  source's prior is centred elsewhere, as 0.2.0's `normal(0, 2)` is on every
  slot, only the value moves and the prior term changes once the tables are
  recomputed, which the message reports as a size), with the
  message `config_selectivity_clamped` ("{n} selectivity {slots of / slot of}
  {versions} {lie / lies} beyond the range {their / its} natural unit can
  express and {were / was} set to its limit; the legacy record keeps the exact values"). `init_from()` clamps
  `init` only (a fitted value, with no bounds or prior of its own to
  convert) and its message omits the legacy-record clause. The adapter's
  legacy record restores the engine values for an unedited row, so the
  import stays bit for bit (section 8.4); a row the user edits, or a
  configuration not built from an import, is recomputed from the table,
  which differs for a clamped slot by at most the limit (a probability of
  1e-304 in place of 0 or `expit(-999)`; a width of `exp(-700) s` in place
  of an engine width of 0). `spec-check.R` shows the errors, the clamp and the prior term.
* **Round-off at the default bounds (B4).** The engine bound 7 on a logit
  slot is the natural bound `expit(7)`, which converts back to
  `7 + 4.6e-14`. The adapter therefore recognises the default bounds with a
  tolerance of `1e-12` on the engine scale (a bound within it of 0.2.0's
  `get_bounds()` value is that value), and an `init` that is inside its
  bounds in table units is clamped into the engine bounds after conversion
  (`7.0000000000000462` becomes `7`). Selectivity round-trips to about
  5e-14, not bit for bit (sections 5.12 and 8.5 say so); the import is
  exact through the legacy record.

#### Edge cases

* A location outside the grid (`l50`, `peak` or `ascending_l50` above the
  largest bin or below the smallest) is allowed: the engine's own bounds
  allow +-7 `s`, and a peak above the grid is a legitimate ascending-only
  curve. Setup issues `setup_selectivity_outside_grid` (message): "{slot}
  of '{version}' is {value} {unit}, outside the model grid ({lo}-{hi}
  {unit}, the first and last bin midpoints); {the curve is monotone over
  the grid (logistic) / the curve has one limb over the grid (two-limb
  forms)}." The double normal
  peak at or above `0.99 xmax - bw` has its own message
  (`setup_selectivity_plateau`, above).
* The double normal needs an equally spaced grid (`sel_double_normal()`
  uses `x[2] - x[1]` as the bin width). Stage 1a's length grid and the
  age grid are always equally spaced, so the condition never fires there; a
  grid that is not (a later stage, direct use of the helpers) gets
  `setup_selectivity_grid`: "Selectivity version '{version}' (double
  normal) needs equally spaced {length bins / ages}; the grid has widths
  {min}-{max} {unit}. Use a logistic or double Richards form, or an equally
  spaced grid." The logistic and double Richards need no such condition
  (checked on a non-uniform grid).
* Age selectivity with `dt < 1`: the grid is engine steps and the natural
  unit years; the smallest plateau is one step (`dt` years); `step` in the
  start rules is `dt` years; the conversion factor is `k = dt`. Verified at
  `dt` 0.25 and 0.5 (ages 0.25-10 and 0.5-10 years). A value in years that is
  not a multiple of `dt` is allowed (the curve is continuous in age).
* Mirrored and shared versions: a version's conversion uses the grid of its
  quantity, which is the same for every fleet that uses it. A version
  shared by a length-based and an age-based fleet does not exist (the
  quantities differ).
* Units: lengths are in `length_units` and ages in years whatever the
  engine units (section 5.12 conversions of `length_units` apply before this
  section).

#### Contract and migration

The tables' format changes: a stored `selectivity` row's `init`, bounds and
prior parameters mean something else, so `config_format` becomes 2. The unit
of catchability (section 5.12) makes it 3 (#302). Rules:

* `opal_setup()` of a configuration with `config_format` below 2 is
  `setup_config_format`, with or without selectivity rows ("This
  configuration's tables are in format {n}, written by an older version of
  opal (selectivity was stored in engine slots); rebuild it with
  opal_config(), then init_from() a fit if needed."). There is no converter: no released opal has
  `opal_config()`, so format 1 exists only in `dev` builds, and section 5.2
  assigns migration functions to stage 4. If a converter is wanted it stays
  internal, called by `opal_setup()` with a message.
* The model contract (`check_opal_contract()`, now v6) is unchanged: the
  engine, `par_sel` and every report are as before. A stored fit holds no
  configuration tables (its `configuration` field names the bundled model
  and the origins), so stored v6 fits contain nothing that changes and need
  neither a refit nor a conversion. (Decision 1: the issue asks for a
  bump; a bump to v7 would make every v6 fit refit-only, as for v5, for no
  change in what a fit contains.) The bundled
  `io_yft_new_interface_cache.rds` is regenerated in step (b).
* NEWS entries (step (b)): the config format and the new `slot` argument.

#### Fit outputs

The configuration's names and table units reach what users read back, without
changing the fit object's identity or its engine side (#337, #342, #348).

* **The record.** `opal_obj(opal_setup(cfg))` keeps the small record
  `x$configuration$setup` (#342: raw scalars and short vectors, not hashed, so
  the identity hash of `x$data` is unchanged). To name parameters it holds the
  fleets and index names, the calendar settings, `sel_versions` (the active
  selectivity version of each fleet), `length_units`, the catchability version
  of each engine index, the versions that are not the default, and each
  parameter block's `origin` (one string, or run-length encoded). No table,
  form or grid is stored: the forms, bases, length grid and age grid are the
  engine's data. Labels are computed when an output asks for them. Objects
  made before, or from a data list, keep engine names.
  *(proposed, #301)* An object of the new engine holds its configuration tables
  (`x$config`), in its identity too (ENGINE-SPEC R5), and no `sel_versions` (R48).
* **Labels** are made from the table's keys, never from engine positions:
  `<version>:<slot>` (selectivity), `<version>:catchability`,
  `<target>:<parameter>` (index observation terms, composition dispersion,
  initial F), `<parameter>` (one per population), `<parameter>[year]` or
  `<parameter>[year, step k]` (by step) and `<parameter>[age a]` (by age, in
  years). Where two labels would collide the quantity is added in
  parentheses.
* On the new engine `opal_profile()` takes one of these labels and values in the
  unit of `opal_estimates()` (decided 2026-12-31). Any label of a shared estimate
  holds all its elements.
* **Readable and internal names** (decided 2026-12-31). `opal_profile()`,
  `opal_phases()` and `opal_jitter()` take readable names by default and internal
  ones, those of the engine's vectors, with `names = "internal"`. A number
  belongs to its name: with internal names the values of a profile are on the
  engine's scale. *(proposed, #301)* The details:
  * `opal_phases()` and `opal_jitter()` take a parameter for all its estimates, a
    quantity (`selectivity_length` and `selectivity_age` share a vector) or one
    label. An estimate named twice with different numbers is an error. `scale` of
    `opal_jitter()`, the starts and the stored phases stay internal in both forms.
  * With internal names `opal_profile()` takes the vector and `element`, the place
    in it, as on engine "0.2.0". `rdev_est[3]` in one text is an error with both
    meanings, because `engine_name` of `opal_estimates()` counts the estimates.
  * A stored profile has both names and both scales; `names` of `opal_derived()`
    and `plot_opal_profile()` shows either, by default the one that was asked for.
  * What `opal_phases()` returns prints with readable names (class `opal_phases`; an
    object stores the plain list), and `summary()` of an object lists its phases so.
  * Engine "0.2.0" keeps its internal names; `names = "readable"` is an error there.
* **Profiles by component and by fleet** (decided 2027-01-01). `plot_opal_profile(type =
  "components")` has a line for each component of the objective, `type = "fleets"` a panel
  for each component with its indices, fleets or, for priors, parameters. *(proposed)* Each
  line is the change from its lowest value; those below `min_fraction` of the largest change of a single
  line in their panel are left out and named, those without a change only left out. A profile of the new engine has these terms in the
  table `fleets` (`value`, `component`, `target`, `objective`), weighted, so that they add up to
  `components`. With random effects the components do not add up to the objective; the
  plot has the difference as a line. Straight lines join the points in every type, unless
  `line = FALSE` (decided 2027-01-01).
* **`opal_parameter_names(x = NULL)`** *(proposed, #301)* gives the map: without `x`
  a row for each parameter with an engine name and each named slot (`parameter`, `slot`,
  `meaning`, `unit`, `scale`, `internal`, `internal_0.2.0`), made from
  `.opal_parameter_spec` and the form registry, as is the table in its help; with
  a configuration, setup or object a row for each element of the parameter list
  (`label`, the keys, `unit`, `status`, `shared`, `internal`, `place`,
  `engine_name`). The rows are those that `opal_estimates()` is made from
  (`.opal_fit_elements()`), so a table of all parameters (#398) adds columns to them.
* **`opal_estimates(fit, cfg = NULL, sdreport = NULL, max_distance = 0.01, fixed = FALSE,
  deviations = TRUE, random = TRUE)`** returns one row per
  estimate of every parameter block, fixed parameters none unless `fixed = TRUE`: `label`,
  `quantity`, `parameter`, `version`, `target`, `group`, `index`, `slot`,
  `year`, `step_in_year`, `age`, `unit`, `estimate` and `se` (table units),
  `se_method`, `effect`, `shared`, `at_bound`, `origin` and `engine_name`; then `status`, `start`,
  `lower`, `upper`, `gradient`, `gradient_ok`, `internal` and `place` (see "The complete table").
  An estimate that the map, a `share` label or a shared version gives to
  several elements is one row, labelled by the first; `shared` lists the other
  labels. `se_method` is `"delta"` where the table value is a transform of the
  engine's (logs, rates per step, selectivity slots: `s` for locations,
  `exp(p) s` for widths and offsets, `exp(p)` for shapes,
  `expit(p) (1 - expit(p))` for probabilities, the derivative of
  `s sqrt(log 2 exp(p))` for double normal widths) and `"direct"` otherwise.
  Random effects (`effect = "random"`) are predictions: the mode and the
  standard error of prediction of `sdreport`'s random block, which includes
  the fixed effects' uncertainty. A back-transformed log value is a median; no
  bias correction is applied. Deviations are
  reported as deviations (not as recruitment, and before bias adjustment);
  catchability is in the unit of `catchability_unit` (section 5.12). `at_bound` follows the one rule of
  `metrics$at_bounds` (from the current fit check, else the gradient of the
  `sdreport`, else, since #398, the one that `opal_fit()` stored; `NA` with none of them); nothing is evaluated for it. Elements
  sharing an estimate can differ in table value; the row is the first's. `B0` has
  the unit mass units times count units only while spawning output is mature
  biomass (every element of fecundity has opal's default, under either preset, or the numbers of the
  weight in a configuration written before #435 or in an import *(#311, 2027-01-02)*; not values that the
  user gives; no spawning potential), else `NA`; `growth_rmax` is in
  length units per year. One estimate for several indices (a recycled 0.2.0
  per-index value) is one row named by the first index, the others in `shared`.
  Without the record's catchability versions `version` is `NA`. `year` is the model year, the value
  `parameter_values(years =)` takes, and `step_in_year` the step within it
  (1 for annual steps). The recruitment deviation of a whole year (`"per_year"` in a model with
  several steps a year) is `recruitment_deviation[2003]`, with `step_in_year` `NA` and the
  names of its steps in `shared` *(proposed, #361)*. Labels are unique: two quantities with one label get
  the quantity added, any other collision a number in table order
  (`llcpue:catchability (1)`). `engine_name` of a fixed effect is its
  `opt$par` name; of a random effect, the parameter with the element's place.
  Rows are in the order of the parameter list. Without the record and without `cfg`, rows
  are the engine's: `label` and `engine_name` the `opt$par` names, the keys,
  `unit` and `origin` `NA`, values on the engine scale. A supplied `cfg` is
  checked against the fit (`estimates_config`: fleets, forms, bases, length
  bins, the numbers of model steps, indices and age classes, the age classes
  (`n_age` and `min_age`, which `cfg` must have), the `growth_k_multiplier`
  ages, the fit's index observations (each (index, step) pair, in its
  catchability period, must be one of `cfg`'s; a subset, so a fit with
  observations removed still takes its configuration) and, when the fit has a
  record, its fleets, indices, `dt`, `first_year`, `year_start_month`,
  length, mass and count units and catchability and selectivity versions).
  The ages of the `growth_k_multiplier` rows are the engine's
  (`k_mult_ages`); if their number is not the number of multipliers, those
  rows are the engine's. The record's selectivity versions are not trusted
  after `opal_update(map =, parameters =)` gave fleets that share a version
  different map rows or fixed values: the selectivity rows are then the
  engine's, with or without `cfg`. Two periods of the same length cannot be
  told apart without the record. A supplied `sdreport` made at other values (or,
  with random effects, at other modes of them) is `estimates_argument`; the one
  computed here starts from the fit's modes. A standard error that cannot be
  computed is `NA`.
* **No standard error that is not valid** (user's decision, 2026-12-24, #388).
  When standard errors are asked for (computed, or a given `sdreport`), every
  `se` and `se_method` is `NA`, random effects included, if the Hessian is not
  positive definite, a parameter is held at a bound, or they cannot be had;
  estimates and the other columns, `at_bound` included, stay.
  * The Hessian test is `opal_check()`'s: the current fit check's answer, else
    the test on the parameters not strictly held at a bound, applied to the
    Hessian `opal_check()` uses (`estimates_hessian`). The `sdreport` computed
    here is given that Hessian (`hessian.fixed`; exact for fixed effects), so
    its standard errors come from the same matrix. A given `sdreport` is judged
    by the current fit check, else by its own `pdHess`: on an unchecked fit
    opal relies on the sdreport's own test; run `opal_check()` to be sure.
  * A given `sdreport` must be of the fit: the same names of fixed and random
    parameters, the same values of them and of those not estimated, else
    `estimates_argument`. One made with `ignore.parm.uncertainty = TRUE` gives
    no standard error for fixed effects and says nothing about the Hessian, so
    the current check, else opal's own test, decides.
    The random effects' standard errors are given as asked, without the fixed
    effects' uncertainty, and a message says so (`estimates_conditional_se`).
  * Held at a bound is the rule behind `at_bound`, also where the Hessian is
    positive definite: the fit is not at an interior optimum
    (`estimates_at_bound`). The message names the parameters, the side
    `opal_check()` names, and the rows sharing an estimate, and gives the
    advice that fits the model: with a configuration (the fit's record or
    `cfg`) the bounds in table units and `parameter_values()`; without one the
    engine values and `opal_update()` with a map and `bounds`. The others'
    standard errors are then valid, given the fixed values. Where `at_bound`
    cannot be known, only the Hessian decides. Nothing is recalculated with a
    parameter fixed.
  * **Short of the optimum** (user's decision, 2026-12-24, #388). With
    distance = max over the parameters not held at a bound of
    |solve(H, gradient)| / se, more than 0.01 gives no standard error
    (`estimates_not_optimum`), as does a parameter outside its bounds. `H` is
    the Hessian of the test above (no second one; for random effects the
    marginal one); for a given `sdreport`, its `cov.fixed` and
    `gradient.fixed`. It is an estimate and does not detect another, better
    minimum (`opal_multistart()`).
  * **The limit and the option** (user's decision, 2026-12-24, #388). The
    limit is 0.01, with one more sentence in `estimates_not_optimum` when the
    fit has a current, passed `opal_check()`. `max_distance` (one non-negative
    number, `Inf` allowed, else `estimates_argument`) lets the user override it:
    a fit more than 0.01 but within `max_distance` keeps its standard errors,
    with a warning every time (`estimates_distance_override`); a smaller value
    is stricter. It overrides this rule only, never the Hessian, a parameter at
    a bound or one outside its bounds.
  * A fit with several problems gets each message. `estimates_no_se` where the
    Hessian does not fail and `sdreport()` or the Hessian cannot be computed,
    no finite value comes out, or the current check ended in an error (it has
    not passed).
  * `print()`/`summary()` of an `opal_obj` computes no standard error: it shows
    the parameters at bounds beside the fit check's result and, on a line of
    its own, every reason a failed current check stored.
* **Bounds and checks.** `metrics$at_bounds` of the fit check has a `label`
  column beside `parameter` (the engine name; the two are equal without the
  record). For a model with the record its warnings and the progress line of `opal_fit(verbose = 1)` read
  `"<label> (<engine name>)"`, and the warnings give the bound in table units
  (the value `parameter_values()` takes) and then the engine value; the columns
  `value` and `bound_value` of `metrics$at_bounds` stay on the engine scale.
  Other objects keep their text.
  `summary()` of an `opal_obj` (no `sdreport`) reads
  `fishing_ll_1:l50 195.3 cm (par_sel[3])` in `at_bounds_labelled`
  (`at_bounds` keeps the engine names), and
  `opal_compare(parameters = TRUE)` adds `largest_diff_label` (`NA` where the
  reference fit has no record); its differences stay on the engine scale.
  `opal_par_index()` and the multistart report are unchanged.
* **Diagnostics** of a model with the record use the fleet labels, index names
  and the calendar: OSA datasets `CPUE <index>`, `LF <fleet>`, `WF <fleet>`
  with `year` (the calendar year the step ends in: only a step that crosses a
  year end differs from the one it starts in), `season` (`NA` for annual
  steps) and `time`; OSA panels in index, then fleet order; `plot_composition(by = "sample")` panels by fleet and
  time (and the sample's row only where a fleet has several samples at one
  time), with `fishery =` taking fleet numbers, ids or labels
  (`composition_argument` for an unknown one, a number without a fleet, or a
  name that is one fleet's id and another's label). A label that several
  fleets have is shown as `label (id)` (if labels are still not unique, the
  ids); `opal_catchability()` adds
  `index_name` and `fishery_name`.
* **The complete table** *(#398; the options decided 2026-12-24, the rest proposed)*. `status` is
  `"estimated"`, `"random"` or `"fixed"`. `start`, `lower` and `upper` are in the units of
  `estimate`; `start` is where the optimiser began (`opal_fit(start = )`, or for a fitted object its estimate
  before), else the starting value of the model; a random effect has infinite bounds, a fixed parameter `NA`. `gradient` is on the
  engine's scale, from the `sdreport`, else from what the fit keeps, else `NA`; `gradient_ok` is
  `TRUE` within the tolerance of `opal_check()` or when held at a bound. `internal` and `place` are
  as in `opal_parameter_names()`. With `fixed = TRUE` every element of the parameter list is in the
  table once, as a row or in `shared` of one; fixed elements with the same label get a number. Without a configuration a fixed element is
  `<vector> (place <n>)`, because `<vector>[<n>]` is the n-th estimate. `deviations = FALSE`
  leaves out the recruitment and initial deviations, whether penalised or random effects, and
  `random = FALSE` the random effects. The value has the class `opal_estimates`: printing shows the
  columns to read, shortens series of more than six values, never hides an estimate at a
  bound or with a large gradient, and says how many rows were left out and which of those need a
  look. `get_par_table()` is removed.
* **`opal_fit_summary(x, se = TRUE, fixed = FALSE, deviations = FALSE, random = TRUE,
  selectivity = FALSE)`** *(proposed, #398)* prints one page on a fit and returns its parts. `model` has
  the numbers of parameters and, where they are fixed, steepness, natural mortality and sigma_r.
  `convergence` comes from the stored `opal_check()`. `attention` names the estimates at a bound, with a
  large gradient, in a combination that `opal_check()` found not estimable, without a standard error
  although others have one, and very uncertain ones: a standard error above the estimate for a value
  that can only be positive, above 0.3 for a share between 0 and 1, above a quarter of the grid for a
  place on it. It also has the estimated selectivity curves that leave the grid, by the rules of `opal_setup()`.
  `data_fit` has a row for each index (SD of the standardised residuals, estimated extra SD) and for each
  type and fleet of compositions (variance of the standardised mean sizes, theta). `objective` is
  `opal_data_weights()` without the shares, or the terms with random effects; `parameters` is
  `opal_estimates()` without deviations and selectivity unless asked for; `notes` has the messages on
  standard errors. The size of the stock is not on the page (project lead, 2027-01-02): its last line names
  `get_ssb()`. Without standard errors the page says that uncertain estimates cannot be named
  and, when an estimate at its bound is the reason, how to get them; "None found" stands only where bounds and gradients
  were looked at. What needs attention is named also when it is not in the table. It optimises
  nothing.
* **Fits of the engine "event_walk"** *(proposed, #301)*. The names come from the stored
  configuration, never from the engine's parameter names, which stay in one
  table (`.opal_parameter_spec`). A label has the version for a quantity with
  versions by name (selectivity, catchability) and for every quantity with more
  than one version, the target, the year, age or number, and the group unless
  it is `all`. A `cfg` that is not the fit's is `config_mismatch`, also when only
  the order of its rows differs. The label is
  the name in `opal_estimates()`, `metrics$at_bounds` and the messages, with the
  engine's name beside it; `get_bounds()`, which only gets a runtime, has the
  engine's names.
* **`opal_compare()` across engines** *(proposed, #301)*. With a fit of the engine "event_walk"
  the table gets `engine` and, in the attribute `rules`, the rules and forms
  that differ. `delta` (decided by the project lead, 2026-12-30) is
  * `NA` where the observations are others (values, years and steps, series and
    fleets, the edges of bins, the proportions of a composition), their
    distribution, constant or its form, the rule for predicted fish outside the
    bins (`tails`, with the legacy preset's weight bins as a rule of their own),
    where one of the two models has such fish and leaves them out, or the random
    effects;
  * given with a note where these are the same but the weights (`lambda`, input
    sample sizes with their caps and variance adjustments, SDs of an index),
    priors, number of deviations that the density counts, rule of the penalty, catches, a fixed `sigma_r`
    or the bias adjustments are others;
  * given without a note where none of these differ. The model may differ. The
    rule of the penalty is not noted where the penalty is at most
    `penalty_tolerance` of `opal_check()` in both.

  The reason and the note are the message `compare_objective`, and the columns
  `comparable` and `differs`; `what = "objective"` shows the terms, `NA` for one
  that a fit does not have. One table has the first group (`.opal_observations`);
  all else is noted. Two numbers are the same within a relative 1e-6, each by
  itself. A series or fleet with `lambda` 0 in one fit counts as another weight
  if its observations are the same. The Dirichlet-multinomial of the legacy
  preset and of engine "0.2.0" only has whole fish: at another sample size,
  proportions within `1/n1 + 1/n2` are the same, and beside a fit that does not
  round, within `1/n` of the one that does; where they are not equal the note
  says that the observations may differ too. With `what = "diagnostics"` there is
  neither message nor column of the objective, and with "objective" alone the
  message does not speak of `delta`. Estimates are matched by quantity and label;
  one with another unit in the two fits (also B0 in biomass and B0 as spawning
  output, and catchability with another `catchability_unit`) is not compared and is named; one that only one fit has is named (`compare_estimates`),
  never shown as 0. Of `opal_report()` only `objective_terms` is read, after its
  check that a stored fit is still read in the same way.
* `sel_versions` is one active version per fleet; stage 5 (versions that
  change in time) changes the record's shape. A stage-5 form must register
  its option names in `.opal_option_names()` so that the fit's forms can be
  read back from `data$sel_type_f`.
* The width message is `opal_setup()`'s only (#347); `opal_estimates()` and
  the plots do not repeat it.

#### Deviations and fixed slots

* **Deviations on named slots** (time-varying selectivity through versions
  and a map, `<quantity>_deviation`, section 5.9) act on the slot's
  estimation scale: cm or years for locations, log for widths, offsets and
  shapes, logit for fractions and probabilities. A deviation SD on a
  location is therefore in cm whatever the grid; engine-slot deviations would
  differ by the grid's `s`.
* **Six engine slots.** The six slots of `par_sel` stay fixed for the three
  0.2.0 forms, and the logistic's four unused ones stay (objective
  identity). A form of a later stage may declare fewer; dropping the unused
  rows of the three forms is then a `config_format` step with its own
  message, not part of this change.

#### Check against DESIGN sections 2, 6 and 7

* Section 2, principle 3 (units in fishery terms) and engine readability:
  satisfied by the table's natural units and slot names; the engine keeps
  its own parameterisation and a single place (the registry's two
  conversion functions) between them.
* Section 6 (invariants): the tables keep invariant 8 (values as the user
  wrote them; the conversion happens in setup); the objective is unchanged
  by a change of units (the acceptance test); the legacy record keeps
  identity of imports.
* Section 7 and its forward-compatibility checklist: forms of stage 5
  declare their slots, units, conversions and bounds in the registry through
  the same functions; no verb or table column is specific to a form; a
  new transform (`logit`) is enabled, not invented (reservation R11).
* Independence from the engine's scaling (principle 2, engine
  readability; section 6): the stored values no longer depend on the
  engine's `mean`/`sd` scaling of `len_mid` or ages. A stage 5 engine can
  drop that scaling, or change the double normal's internals, with only the
  registry's conversion changing, not the stored configurations. Versions
  per sex or morph share their quantity's grid, so the conversion is one
  per quantity.

#### Plausibility guard for widths

A width can be written, estimated or imported with a value the grid cannot
inform. `opal_setup()` issues `setup_selectivity_implausible_width` (a
message, never an error) for the `init` values of **estimated** selectivity
rows (typed, or written by `init_from()`: a wide width on a fixed row is
intentional, as in the `wcpo_bet` models); it is issued once per setup, not
again by `opal_estimates()` or the plots (#347). With `xmin`, `xmax` and
`span = xmax - xmin` in table units:

* logistic: `l50 + l95_minus_l50 > xmax`: the curve never reaches 95% within
  the grid;
* double normal: `ascending_width > span` or `descending_width > span`: a
  half-width wider than the whole grid, so the limb is flat across it;
* double Richards: the ascending limb as the logistic (`ascending_l50 +
  ascending_l95_minus_l50 > xmax`), and `descending_l05_minus_l50 > span`
  for the descending limb (a limb that has not fallen to 5% by the top of the
  grid is a legitimate asymptote, so only a width wider than the span is
  flagged there), and `descending_offset > span` (the descending limb starts
  beyond the grid).

The default bounds are unchanged (today's engine bounds converted, section
above), to keep today's objective; tightening them (for example a width at
most the grid span) belongs with the default-priors PR (decision 2).

#### Decisions (user, 2026-12-18)

1. **Contract:** bump `config_format` only. The engine and fitted `par_sel`
   are unchanged, so v6 fits stay valid and the configuration is rebuilt; no
   model contract v7 (it would make every stored v6 fit refit-only for no
   change in what a fit holds).
2. **Default selectivity priors:** keep today's default (SD 2 on the slot,
   centred on the data-derived start; 114.0 cm for a location on the IO
   yellowfin grid, a factor 7.4 for a logistic width), so the objective and
   the bundled fits are unchanged. Any change of default (centre at the grid
   midpoint, a fixed SD in cm, no location prior, tighter bounds) changes
   the default model and is its own PR with refits, where the IO yellowfin
   sensitivity to the centre is addressed.
3. **`logit` transform:** enabled for `plateau_fraction`, `start` and `end`
   only, with a `"logitnormal"` prior (R11 (2), (3)).
4. **Double normal width:** the half-width at half height (the distance at
   which the raw Gaussian is 0.5), because "half selected 21 cm below the
   peak" is what a plot shows. The Gaussian SD is a constant factor 1.177
   smaller (fleet 4 of the bundled fit: 20.9 vs 17.7 cm ascending, 7.1 vs 6.1
   cm descending).
5. **Second logistic slot:** `l95_minus_l50`, a width independent of `l50`;
   `L95`, `peak2` and the 50% point of the descending Richards limb are
   reported, not stored (an absolute `l95` would make its bounds and prior
   depend on `l50` and lose the objective identity of a bound change).

### 5.13 Defaults that follow the engine

Defaults are what the engine of the current stage runs (project lead,
milestone 1), for both presets. `opal_config()` says which catch method is
used and that the default changes with those stages
(`config_catch_method_default`).

| Default | Stage 1a (0.2.0 engine) | From stage 6 | From stage 10 |
|---|---|---|---|
| `catch_method` | `"harvest_rate"` | `"pope"`: one pulse per fleet and step at its catch-weighted month (section 4.3), biology at the pulse's time | `"continuous"` (3 Newton steps; `f_cap`, `catch_penalty_cv`) |
| Catch timing | `f = 0` | data-driven pulses (section 4.3) | one interval `[0, 1)` per fleet and step |
| Index and composition timing | `f = 0` | data-driven fractions (section 4.1) | same |
| Spawning, settlement | `f = 1` | same; the new engine's default spawning fraction is an open question for stage 7 (section 10) | same |

`"pope"` and `"continuous"` are accepted by the schema in stage 1a and
rejected by `opal_setup()` with the stage that adds them. A configuration
written in stage 1a keeps its timing rows when later stages change the
defaults; its catch rows that were not edited follow `catch_method`
(section 5.4).

### 5.14 `phases`

The explicit phase-set form of `opal_obj(phases)` (an element held in a
middle phase), which `parameters.phase` cannot express. Empty by default;
when it has rows, it replaces `parameters.phase`.

| Column | Type | Key | NA | Meaning |
|---|---|---|---|---|
| `phase` | int | yes | no | Phase number, 1, 2, ... |
| `quantity`, `parameter`, `version`, `target`, `group`, `index` | as `parameters` | yes | as `parameters` | The element |
| `free` | lgl | | no | Free in this phase (elements without a row are free) |

## 6. Functions and the rows they write

All verbs take an `opal_config` first and return it (pipeable), hold no
state, and only write the rows listed (principle 1, invariant 10). Each is
equivalent to a direct table edit (key test of stage 1a). `by` constructors
return an `opal_by` object and write nothing themselves.

### 6.1 Constructors and setup

```r
opal_data(fleets = NULL, catch = NULL, indices = NULL, compositions = NULL,
          seasons = NULL, ...)
opal_units(dimension = NULL)
opal_config(data, dt = NULL, catch_method = NULL,
            preset = c("default", "legacy"), biology = NULL,
            year_start_month = 1L, first_year = NULL, last_year = NULL,
            length_bins = NULL, min_age = NULL)
biology(natural_mortality, growth, growth_cv, maturity, length_weight,
        steepness, sigma_r = 0.6, fecundity = NULL, weight = NULL,
        spawning_potential = NULL, sex_ratio = NULL, n_age = NULL,
        growth_form = "von_bertalanffy", growth_variability = "cv")
opal_setup(cfg)
opal_from_legacy(data, calendar, parameters = NULL, map = NULL,
                 bounds = NULL, random = character(), phases = NULL)
init_from(cfg, fit)
opal_estimates(fit, cfg = NULL, sdreport = NULL, max_distance = 0.01,
               fixed = FALSE, deviations = TRUE, random = TRUE)
opal_fit_summary(x, se = TRUE, fixed = FALSE, deviations = FALSE, random = TRUE,
                 selectivity = FALSE)
opal_data_weights(fit, cfg = NULL)
opal_catchability(x)
```

* `opal_data()`: validates and stores the tables of section 3. `...`
  catches tables it does not hold: a planned table (section 3.6) is
  `data_table_planned`, any other name or an unnamed argument
  `data_unknown_argument`. Given an `opal_data` as `fleets` (and no other
  argument), it validates the tables again and returns an `identical()`
  object, e.g. after a direct edit.
* `opal_units()`: the unit catalogue of section 3 as a data frame (`unit`,
  `dimension`, `factor`, `base`, `description`), optionally for some
  dimensions.
* `opal_config()`: `dt = NULL` uses 1 with a message; `catch_method = NULL`
  uses the default the engine runs (section 5.13). Writes every table of
  section 5 with defaults; the `parameters` and `likelihood` defaults from
  the data's structure are #240's (sections 5.9, 5.10), the values derived
  from the data and `biology` #246's rules. `length_bins =
  c(start = , width = , count = )` (in `length_units`) sets the model length
  grid; `NULL` derives it from the length compositions (section 5.2). `min_age`
  is the age of the first class, 0 or one step (`NULL`; #360). Given an
  `opal_config` as `data` (and no other arguments), it validates the
  structure and returns it unchanged (`identical()`), the round trip of
  #239.
* `biology()`: the biological inputs a new stock supplies (#246), in
  fishery terms: growth (`c(L1 = , L2 = , k = , A1 = , A2 = )` or
  `c(Linf = , k = , t0 = )`, `b` for Richards), its CVs, M, maturity (also
  `c(length_50 = , length_95 = )` or by age), length-weight `c(a = , b = )`,
  steepness, sigma_R, and optional fecundity, weight, spawning potential and
  sex ratio; each vector one number, a vector at age, or a data frame of
  values at `age` or `length`. Returns an `opal_biology` object holding the
  validated inputs; `opal_config(biology = )` writes their `versions`,
  `version_map`, `parameters` and settings rows (section 5.9), because the
  rows depend on `dt`, the length grid and `n_age`. A configuration built
  without `biology` has no biology rows (`opal_setup()` reports them
  missing, #243).
* `opal_setup()`: validates (section 9), derives the calendar, the event
  schedule and the biology versions, and in stage 1a calls the adapter
  (section 8). The checks run in phases (format, structure, references,
  row counts, values, likelihood and bins, phases, engine, inputs,
  diagnostics); every error of a phase is reported together, in one
  `setup_errors` condition that also has the class of each problem, and
  later phases do not run. Within a phase too, a check that needs what an
  earlier one found broken is not made, so that one mistake is not reported
  twice: nothing is called missing next to a name that does not exist,
  shares are not summed over duplicated or misnamed rows, the calendar is
  not compared on wrong settings, and versions are not looked up through
  wrong rows (#316). `opal_config()`'s round trip makes the format checks
  too and stops at the first problem. An ordinary R error in a check after
  problems were found in its phase is reported with them ("a later check of
  this phase could not run"), not instead of them. Messages and warnings are signalled and kept in
  the result's `messages` table (`phase`, `id`, `kind`, `text`; gap A13),
  which `print()` shows. *(proposed, #301)* `opal_setup(cfg, engine = )` chooses the
  engine: `"0.2.0"`, the default, or `"event_walk"`. Returns an `opal_setup` (`config`,
  `messages`, `engine` and the engine's inputs: `inputs`, or `engine_inputs` for
  `"event_walk"`) that `opal_obj()` accepts:
  `opal_obj(setup, control = , makeadfun_args = , metadata = )` (gap A10).
  The model's data, parameters, map, random effects, bounds and phases come
  from the setup, and giving any of them, or any `model`, as well is
  `setup_argument`; the
  fit options stay arguments, and `opal_obj()`'s 0.2.0 form is unchanged.
  The checks read one form registry (`R/opal-forms.R`: per quantity and
  form, its parameters, slot count, option rows, estimated slots and the
  stage from which the engine runs it).
* `opal_from_legacy()`: a 0.2.0 data list (plus parameter list, map, bounds,
  random and phases) to an `opal_config` with the legacy preset (section
  8.2). `calendar` is a calendar table (section 5.1) with one row per 0.2.0
  model year index `y`, or `list(first_year =, dt =, year_start_month = 1)`.
* `init_from()` (#242, gap A3): writes a fit's estimates into
  `parameters.init` (table units; changed rows get origin `"user"`). `fit`
  is an `opal_obj` with a fit or a 0.2.0 parameter list on the engine scale
  (`obj$env$parList()`); elements are placed as the adapter places them
  (section 8.3), so a mirrored version takes its value from the first
  target that uses it. Rows the fit does not hold are unchanged. The fitted
  `opal_obj` is the preferred source; a bare list (for 0.2.0 fits) states
  neither a bias adjustment nor a composition distribution. A value of the fit
  that `parameters` has no row for, and that differs from what the model takes
  without a row (`log_init_F_f` 0 or log(1e-8), `init_rdev_a` and `log_k_mult`
  0, a composition type `cfg` does not have, selectivity slots the form does
  not take), is not carried over and is named (`init_from_no_rows`; #379). A
  fitted Dirichlet or Dirichlet-multinomial model has every dispersion without
  a row named, a fitted multinomial model none; for a list the dispersion
  values other than 0 are named, without a call. Bias adjustment (#359): from a
  fitted object, every fixed deviation that is not 0 after the call, or changed
  in it, takes the fit's adjustment (its vector, else 1 for recruitment and 0
  for initial ages; `verb_bias_adjustment`), whatever `parameters` had; one
  that was 0 and stays 0 keeps its own; where `parameters` has no adjustment
  rows a differing one is named. From a list, a fixed deviation that goes from
  0 to another value has an adjustment of 0 replaced by 1, one that goes to 0
  gets 0, and all others stay. The adjustment of estimated deviations is not taken from
  the fit (#373); set it with `parameter_values()` on
  `recruitment_bias_adjustment` or `initial_bias_adjustment`. Priors stay
  as in `parameters`, so they add no difference from the fit's objective only
  if `parameters` has the fit's priors.
  *(proposed, #301)* The values of a fit of the engine "event_walk", and of a
  fitted object of engine "0.2.0" with a configuration whose positions are not
  the same rows (and selectivity grids) as those of `cfg`, or when only the
  other engine can run `cfg`, are placed by the keys of `parameters` instead
  (quantity, parameter, version, target, group and slot, with the model year and
  step or the age in years in place of `index`), so the calendar, the fleets and
  the versions can be others. Values without a row are `init_from_no_rows`,
  estimated rows without a value `init_from_no_values`: also the versions and
  selectivity forms that `cfg` got before the call, so `init_from()` comes
  first and `vary()` or `form()` after it. *(proposed, #373)* From a fit of the engine
  "event_walk" the deviations take the bias adjustment that it used too
  (`init_from_bias_taken`); not one that the fit held at 0 and `cfg` estimates, nor that of
  random effects, nor, with `fixed = "keep"`, where `cfg` has an adjustment with
  any value other than 0 and 1: that stays as a whole, for recruitment and the initial
  state each (`init_from_bias_kept`). From a
  fit of engine "0.2.0" none is taken; one that differs is `init_from_bias_kept`,
  where a missing row stands for 1 (recruitment) or 0 (initial deviations).
  *(proposed, #361)* The recruitment deviation of a whole year, or of a step of an annual
  model, goes to each step of the year where `cfg` has one per step. Steps of a year
  that all have one value give it to the year where `cfg` has one per year or steps
  of another length; others have no place there and are named. So are the steps of
  a parameter list of engine "0.2.0" when `cfg` has one per year.
  One catchability of engine "0.2.0" for several indices goes to each of them.
  Values that the fit does not name (selectivities after an `opal_update()` that
  took a shared version apart) are named as such and not carried over. On both
  engines a fit with a configuration in another `length_units`, `mass_units` or
  `count_units` is `init_from_units`: nothing is converted, and the message gives
  the calls of `setting()` for the units of the fit.
  *(decided 2026-12-31)* On both engines, and also from a list, `init_from(fixed = "keep")`, the default,
  leaves the values of rows that `parameters` holds fixed, and `fixed = "replace"`
  takes those of the fit; either way those that differ are named with the other
  option (`init_from_fixed`). What this section says of the adjustment of fixed
  deviations is for `"replace"`: one that keeps its value keeps its adjustment. The bare
  parameter list of engine "event_walk" (its attribute `engine`) is
  `legacy_argument`: it does not say what its values are of.
* `opal_estimates()`, `opal_data_weights()` and `opal_catchability()` read a
  fitted model: its estimates in table units, each data set's weight, and
  catchability per index (section 5.12, "Fit outputs").

### 6.2 Verbs

Implemented by #244 (`R/opal-verbs.R`, `R/opal-verbs-form.R`,
`R/opal-verbs-vary.R`). Every row a verb writes or changes gets origin
`"user"`. Row placement, so that a direct edit reproduces a verb exactly
(`identical()`): rows a verb replaces are removed and the new rows go where
the first removed row was; rows with nothing to replace go after the last
row of the same kind (or at the end of the table); row names are reset.
Values are in table units (section 5.12). Rows the engine cannot run are
written (section 9.5 rejects them in setup); a verb rejects only invalid
values (section 9.3).

| Verb | Signature | Rows written |
|---|---|---|
| `timing()` | `timing(cfg, process, target = NULL, fraction, steps = NULL, fraction_end = NULL, share = NULL)` | `timing` rows of (`process`, `target`; `target = NULL`: every target with rows). Catch, `steps = NULL`: the target's rows without `year` are replaced by one row per pulse (`fraction`, `share`, `fraction_end`) with `step = NA`; its split rows (with `year`) keep their shares and take the new fractions: the split rows of one data row and step (from earlier pulses) are first combined into one, their shares summed, then written as one split row per pulse, share times the pulse's share. Catch with `steps`: rows without `year` for those steps replaced or added; split rows unchanged. Observations: `fraction` of the target's rows (all, or those in `steps`). Spawning, movement: as catch without split rows. Several pulses (catch only) need `share` summing to 1 |
| `recruitment()` | `recruitment(cfg, pool = "stock", delay = 0L, fraction = NULL, group = "all", share = 1, deviations = "per_step")` | `recruitment`: replaces the pool's rows (`delay`, `fraction`, `group`, `share` recycled; `fraction = NULL` is the pool's spawning fraction); when `deviations` changes the number of deviations (`"per_step"` one per step, `"per_year"` one per model year, `"per_event"` one per step and settlement time), rewrites the `recruitment_deviation` rows (`init = 0`, `estimate` as the existing rows) and `recruitment_bias_adjustment` rows (`init = 1`, or 0 when the rows are fixed: deviations fixed at 0 have no variance to correct for) |
| `vary()` | `vary(cfg, quantity, target = NULL, by)` | `versions`, `version_map` for (`quantity`, `target`); `parameters` rows of each new version, copied from the target's base version (its group-`"all"`, `step = NA` row, else its first row); a version no `version_map` row uses any more is removed with its `parameters` rows. `by_blocks()`, `by_seasons()` and `by_partitions()` need a target that uses one version of its own (several, or one shared by a mirror, is `verb_value`; combine patterns by a direct edit) and name new versions after the target (`<name>`; the base version's name for a population quantity). `target` may be several names for `by_mirror()` only: each mirrors `of`, as repeated calls do (other patterns: `verb_value`) |
| `by_blocks()` | `by_blocks(breaks)` (first model year of each block after the first) | via `vary()`: one version per block, named `"<name>_<first year>"`; the target's group-`"all"` `version_map` rows replaced by one row per step |
| `by_seasons()` | `by_seasons()` | via `vary()`: one version per step in year, named `"<name>_s<k>"`; one `version_map` row per step |
| `by_devs()` | `by_devs(type = "iid", years = NULL, effect = "fixed")` | via `vary()`: `versions.deviation`/`effect` of every version the target uses; per version, `parameters` rows `<quantity>_deviation` (one per step, in `years` when given; `index` = step, `init = 0`, `random` = `effect == "random"`) and one `<quantity>_deviation_sd` (`init` 0.2, estimated for random effects, fixed for penalised ones); `type = "none"` removes them |
| `by_mirror()` | `by_mirror(of)` | via `vary()`: the target's `version_map` rows replaced by copies of `of`'s; removes `target`'s own versions and their `parameters` rows when unused. Selectivity: when the mirrored version is active, the target's other component is switched off as by `form()` (stage 1a's one active component). Circular (`verb_mirror_self`): `of` is the target, or the two share some but not all versions, or `of` already uses a version named after the target |
| `by_partitions()` | `by_partitions(groups)` | via `vary()`: one version per group, named `"<name>_<group>"`; the target's rows for those groups replaced by one row per group (`step = NA`); the group-`"all"` rows stay |
| `form()` | `form(cfg, quantity, target = NULL, form, basis = NULL)` | `versions.form` (and `basis`) of every version the target uses (`target = NULL`: every target of the quantity; a message when the target uses several versions or shares one, `verb_form_shared`); the versions' `parameters` rows (deviation rows kept) replaced by the form's defaults: selectivity `selectivity` slots 1-6 (named, in natural units from section 5.12a; `init` as the engine's 0, double normal slots 5-6 at -9, bounds -10 to 7, converted), estimated slots logistic 1-2, double normal 1-4, double Richards 1, 2, 4, 5; `"fixed"` one `selectivity_at_age` row per age class (needs `n_age`) or one `selectivity_at_length` row per model length bin (needs the length grid), `init` 1, fixed; `"none"` none; a selectivity form other than `"none"` sets the other component, when active, to `"none"` for the target and every fleet sharing a changed version (one active component in stage 1a; a version already `"none"` is left unchanged); versions shared with an earlier target of the same call are set once; when that component's version is active and shared with other targets, the target instead gets its own version (named after it, form `"none"`) in its `version_map` rows (`verb_form_shared`). A form the version already has resets the form's rows to the defaults (`verb_form_reset`, issued only when there are such rows): all rows for selectivity and catchability, the form's own parameters for growth and growth variability (form rows without a derivable default are kept); other quantities keep their rows. Catchability `"estimated"`: `catchability` at the index's scale (#246, section 5.9; 1 without index rows), estimated; `"analytic"`: none. Growth and growth variability: rows shared by the forms kept, the old form's own parameters removed, the new form's (re)written by 0.2.0's `get_parameters()` rules (under the default preset, the cessation start and the default priors of section 5.9, #246) from the version's own rows (growth inputs of a growth-variability version: the growth version of the same name, else the only one in use) where they exist (`verb_form_values` names the others). Vector forms: rows kept unless `basis` changes. Other quantities: rows kept. A population quantity without versions gets version `"base"` and its `version_map` row. Data-derived starts (#246, section 5.9: selectivity from the compositions, catchability from the index's scale) replace these through the same hook, and under the default preset the rows written get the default priors |
| `process_error()` | `process_error(cfg, quantity, type = "iid", effect = "random", sigma = NULL)` | `versions.deviation`/`effect` and, per version, the rows of `by_devs()` for every version of the quantity, the `<quantity>_deviation_sd` fixed at `sigma` if given (else `init` 0.2, estimated for random effects, fixed for penalised ones); `quantity = "survival"` adds a `survival` version `"base"` (form `"none"`) and its `version_map` row |
| `initial_state()` | `initial_state(cfg, method = "equilibrium", initial_f = NULL, deviations = NULL, depletion = NULL)` | `settings.initial_state`; `parameters` rows (fixed, as `get_map()`) `initial_f` (per fishery, `target` the fleet), `initial_deviation` and `initial_bias_adjustment` (per age class: `deviations = TRUE` zeros, numbers, or `FALSE` to remove; the adjustment is 0 where the deviation is 0 and 1 elsewhere, #359's rule), `initial_depletion`; each replaces its existing rows. A fleet with no positive catch in the model years (an index fleet) needs no `initial_f` row: `opal_setup()` fills its slot with the engine's fixed 1e-8 (stage 9 reviews this; on the new engine such a fleet has no initial F under the default preset, and 1e-8 under the legacy preset only, ENGINE-SPEC R23); a fleet with positive catch in the model years and no row is `setup_parameter_value`. `initial_f` may be 0 (fixed: the unfished equilibrium). The missing-row check is in `opal_setup()` (`setup_parameter_value`, counts phase) and lists every fleet with positive catch inside the calendar that has no row |
| `partition()` | `partition(cfg, sex = NULL, areas = NULL, morphs = NULL)` | `partitions` (product of the levels, named by the levels joined with `"_"`; none: `"all"`), `partition_groups` (`"all"` and one group per level, named by the level) |
| `move()` | `move(cfg, from, to, fraction = 1, by = NULL)` | `timing` (`process = "movement"`, as `timing()`), `versions`/`version_map` (`quantity = "movement"`, version `"base"`, form `"matrix"`, when movement has no version in use), `parameters` (`movement` per pair and per movement version in use: `group` the area moved from, `target` the name of the area moved to, `index` the age class, 1 under form `"matrix"` (the rate at every age), annual rate 0.1, estimated; keyed by names, so reordering the areas of `partitions` changes nothing); with `by`, `vary()`'s rows |
| `spawning()` | `spawning(cfg, pool = "stock", group = "all", fraction = NULL, output = "spawning_potential", share = 1)` | `spawning` rows of (`group`, `pool`); `timing` spawning rows of the pool if `fraction` given (as `timing()`); for a new pool its spawning `timing` row (`fraction = 1` unless given), its `stock_recruit` version (form `"beverton_holt"`) and `version_map` row; its settlement row is `recruitment()`'s |
| `weights()` | `weights(object, component, target = NULL, group = "all", lambda = NULL, var_adjust = NULL, n_cap = NULL, distribution = NULL, use = NULL, add_to_comp = NULL, min_size = NULL, max_size = NULL, tails = NULL, form = NULL, length_time = NULL)` | `likelihood` columns given, for (`component`, `target`, `group`; `target = NULL`: every row of the component and group); a target with no row gets one: a new composition row takes `distribution`, `n_cap`, `add_to_comp` and `tails` (one value per component on this engine) from the component's fitted rows, else from any row, else the defaults (a value given in the call overrides it), and with the distribution its dispersion row; a composition `distribution` that needs dispersion (Dirichlet, Dirichlet-multinomial) adds the fleet's `length_comp_theta`/`weight_comp_theta` row (group of the likelihood row, `init` 1) after the last `composition_dispersion` row if absent, and one that does not removes it (for the multinomial without `target`, also the component's theta rows of fleets without a likelihood row for it, which an import may hold; #427). Default preset (#246; one rule, project lead 2026-12-15): the row added, Dirichlet or Dirichlet-multinomial, is estimated with the default prior (lognormal median 1, SD 2 of the log), as `opal_config()` writes it, so a multinomial-and-back round trip restores the default model. Legacy preset: added fixed, no prior, as in 0.2.0. An existing row is kept as it is (a change between the two Dirichlet distributions, or the same distribution again), so `parameter_values()` edits survive. `lambda`, `var_adjust` and `n_cap` take one value (every target), one per target in `target` order (`verb_value` for another length, naming both), or a vector named by target (with `target = NULL` several values must be named, since the rows' order carries no meaning; a subset: other targets are unchanged; unknown names are `verb_unknown_target`; with `target = NULL` any fleet or index series may be named and gets a row). The result is `identical()` to the per-target loop. `use = FALSE` leaves `parameters` as it is: `opal_setup()` does not estimate the dispersion row of a fleet whose rows of that component are all `use = FALSE` (`setup_dispersion_unused`). A target given no value keeps its row; with `target = NULL` and a named vector every argument of the call applies to the named targets only; with `target = NULL` and a named vector the targets may have no rows yet; zero-length vectors and duplicated `target` are `verb_value`. The dispersion rule is keyed by (target, group); a row with a `share` label stays estimated while any row with the same label of the same parameter is |
| `priors()` | `priors(cfg, parameter, target = NULL, version = NULL, prior, par1 = NULL, par2 = NULL, lambda = 1, index = NULL, quantity = NULL, group = NULL, slot = NULL, years = NULL, step_in_year = NULL)` | `parameters` prior columns of the matched rows (vectors in table order; `par1 = "init"` centres each prior on its row's `init`; `prior = "none"` sets `prior_par1`/`prior_par2` NA) |
| `parameter_values()` | `parameter_values(cfg, parameter, target = NULL, version = NULL, init = NULL, lower = NULL, upper = NULL, estimate = NULL, phase = NULL, index = NULL, quantity = NULL, group = NULL, slot = NULL, years = NULL, step_in_year = NULL, random = NULL)` | `init`, `lower`, `upper`, `estimate`, `phase`, `random` *(proposed, #301)* of the matched rows (as `priors()`). With `init` or `estimate`, matched recruitment or initial-age deviations that end up fixed at 0 get a bias adjustment of 0, and one with an adjustment of 0 that is estimated again, or fixed at 0 before and now at another value, gets 1 (other adjustments stay; `verb_bias_adjustment`). Fixing recruitment deviations at 0 in a configuration without `recruitment_bias_adjustment` rows adds them for every deviation, all 1, and sets 0 for the matched ones only; no initial-age rows are added (absent is 0). With `init` under the default preset, a prior that equals the default rule's for the old `init` (type, centre, SD, weight 1) is rewritten by the rule for the new one (`verb_prior_moved`); any other prior stays. No column records who wrote a prior, so a `priors()` call identical to the default rule moves too |
| `setting()` | `setting(cfg, name, value, target = NA)`; `setting(cfg, name)` reads | `settings` row of (`name`, `target`), replaced or added, then checked as setup does (`setup_setting`). Never changed: `config_format`. Read-only once set (`verb_setting_read_only`): `preset`, `dt`, `first_year`, `last_year`, `year_start_month`, `min_age`, `growth_first_age` (also without a row), `n_age`, `length_bin_*`, `weight_bin_*` (per-step, per-age and per-bin rows depend on them; rebuild with `opal_config()`); one without a row yet (e.g. `n_age` of a configuration built without `biology`) may be set |

`summary()` of an `opal_config` (`summary.opal_config()`) writes nothing:
per fleet the selectivity component, form and versions and the fleets
sharing them, and per selectivity version its slots by name in natural units
with their priors (section 5.12a), and the composition likelihood use and weights; per index its
catchability form and versions and likelihood; the number of estimated
parameters (a `share` level counts once); settings that differ from
`opal_config()`'s defaults; the calendar and the length grid.

`weights()` is the S3 method `weights.opal_config()` of `stats::weights()`,
so loading opal masks nothing. Verb names are open question §11 of
DESIGN.md: in the verbs' PR (#244) the project lead named the `vary()`
patterns `by_blocks()`, `by_seasons()`, `by_devs()`, `by_mirror()` and
`by_partitions()`, so they do not collide with the verb `partition()`, the
`partitions` table or the `seasons` data table.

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
| `removal_switch_f` | 0 / 1 | `use = TRUE` / `FALSE` (section 8.3) | `likelihood.use` |
| `get_bias_adj_vector(do_rec_bias_ramp)` | 0 / 1 | FALSE / TRUE (logical argument) | function argument (#245) |

Already strings in 0.2.0, kept with these names: `growth_model` (`"vonB"`
→ `"von_bertalanffy"`, `"richards"`, `"cessation"`), `growth_sd_model`
(`"cv"`, `"sd"`), prior `type` (`"normal"`, `"lognormal"`, `"student"`,
`"beta"`, `"none"`), `lf_tails`/`wf_tails` (`"accumulate"`, `"truncate"`),
`growth_plus_group_adjust` (logical → `growth_plus_group`).

Exported functions taking a code (`sel_length(sel_type)`,
`convert_ss3_selex_to_rtmb(sel_type_f)`, `convert_rtmb_selex_to_ss3(sel_type_f)`)
accept the names; integers keep working with a deprecation warning for one
release (#245, `fn_integer_code_deprecated`). So do `prep_lf_data(lf_switch)`
and `prep_wf_data(wf_switch)` (`"multinomial"`, `"dirichlet"`,
`"dirichlet_multinomial"`; the data list keeps the integer, and 0 skips the
likelihood).

### 7.2 Quantities and forms

Versioned quantities have `versions`/`version_map` rows and their
`parameters` rows carry `version`.

| Quantity | Versioned | Forms | `basis` |
|---|---|---|---|
| `selectivity_length`, `selectivity_age` | yes (per fleet) | `"logistic"`, `"double_normal"`, `"double_richards"`, `"fixed"` (values given), `"none"` | |
| `catchability` | yes (per index) | `"estimated"` (0.2.0: one free q per index), `"analytic"` (closed-form q profiled out, no `catchability` row; section 5.12; stage 8) | |
| `growth` | yes (`"base"`) | `"von_bertalanffy"`, `"richards"`, `"cessation"` | |
| `growth_variability` | yes (`"base"`) | `"cv"`, `"sd"` | |
| `natural_mortality`, `maturity`, `fecundity`, `weight`, `spawning_potential`, `sex_ratio` | yes (`"base"`) | `"vector"` | `"age"` or `"length"` |
| `length_weight` | yes (`"base"`) | `"power"` | |
| `stock_recruit` | yes (per pool) | `"beverton_holt"` | |
| `recruitment_deviation` | no | `"vector"` | |
| `initial_state` | no | `"vector"` | |
| `index_observation` | no | `"vector"` | |
| `composition_dispersion` | no | `"vector"` | |
| `survival` | yes | `"none"`, deviations only (not scheduled) | |
| `movement` | yes | `"matrix"` (one rate per pair of areas, `index` 1; stage 11b); reserved: `"matrix_at_age"` (one rate per pair and age class, `index` the age class; stage 11b) | |
| `recruitment_distribution` | yes (per pool) | reserved: `"shares"` (R5; stage 11b) | |
| `ageing_error` | yes | reserved: `"normal"` (R10; not scheduled) | |
| `retention` | yes (per fleet) | reserved: `"none"`, `"logistic"` (R13; not scheduled) | |
| `discard_mortality` | yes (per fleet) | reserved: `"vector"` (R13; not scheduled) | |
| `catch_observation` | no | reserved: `catch_sd` rows (R15) | |

Selectivity forms reserved (R6, stage 5): `"cubic_spline"` and
`"cubic_spline_monotone"` (MULTIFAN-CL's non-decreasing option), whose
option rows are section 5.9's.

Catchability is a form, not a setting, because the form decides which
parameter rows exist.

## 8. Legacy preset and adapter

### 8.1 What the preset and the adapter do

* `opal_config(data, preset = "legacy")` writes 0.2.0's structure:
  `catch_method = "harvest_rate"`, catch and observations at `f = 0`,
  spawning and settlement at `f = 1`, one pool, one version per fleet,
  `"estimated"` catchability, and 0.2.0's likelihood defaults. Its
  parameter values come from `biology()` and #246's defaults; it is tested
  for structure (its tables other than `parameters` and `likelihood` equal
  those `opal_from_legacy()` writes for the same model). Until #246 writes
  the biology versions and the source's selectivity forms, the test (#242)
  covers `calendar`, `partitions`, `partition_groups`, `timing`,
  `recruitment`, `spawning`, `outputs` and the `versions`/`version_map`
  rows `opal_config()` writes, forms aside; #246 extends it to every row.
* `opal_from_legacy()` writes that structure plus every value of the source
  lists (section 8.3) and the legacy record (section 8.4). The golden
  Opakapaka test (#242) builds its model this way, from
  `opaka_quickstart_inputs()`.
* The adapter (internal, `.opal_adapter(cfg)`, removed in stage 1b) writes
  the 0.2.0 `data`, `parameters`, `map`, `bounds`, `random` and `phases`
  from a configuration that passes `opal_setup()` validation for this
  engine.

| Model | Source lists | Calendar argument |
|---|---|---|
| `opal_baseline` | `opal_baseline_data`, `opal_baseline_parameters`, `opal_baseline_map` (the WCPFC SC22 retained 15-fishery bigeye model at its stored estimates, #321; its bounds, `opal_baseline_bounds`, are not an adapter source: `opal_obj(opal_baseline_data, model = "baseline")` uses them by default, otherwise `opal_update(x, bounds = opal_baseline_bounds)`) | `list(first_year = 1952, dt = 0.25)` |
| `opakapaka` | `opaka_quickstart_inputs()` (the golden model) | `list(first_year = 1949, dt = 1)` |
| `wcpo_bet` | `get_data("wcpo_bet", include_parameters = TRUE)`, map `get_map(parameters)` | `list(first_year = 1952, dt = 0.25)` |
| `io_yft` | `io_yft_data`, `io_yft_parameters`, `io_yft_map` | `list(first_year = 1, dt = 0.25)`: the simulated data have no calendar years (model years 1-64); #247 may set real years |

The 0.2.0 model "year" `y` is a step: `wcpo_bet`, `opal_baseline` and
`io_yft` are quarterly (`n_year` 268, 268, 256 with `n_season = 1`; M already
per quarter), `opakapaka` annual. `n_season > 1` (no bundled model) is
seasons within a step: season `s` at `f = (s-1)/n_season` for catch and
observations (`cpue_data$ts = (y - 1) * n_season + s`), M split equally
between seasons.

### 8.2 Choices `opal_from_legacy()` makes

| Item | Rule |
|---|---|
| Names | fleets `"fleet_01"`, `"fleet_02"`, ... (zero-padded to the widest number); indices `"index_1"`, ...; pool `"stock"`; selectivity versions = fleet names; catchability versions = index names; other versions `"base"` |
| Fleets | every 0.2.0 fishery is a `"fishery"` with `units` from `catch_units_f`, including fleets with no catch (0.2.0 treats them as surveys in the composition prediction, which `form = "auto"` reproduces) |
| Catch rows | positive entries of `catch_obs_ysf` only (0.2.0 removes catch only where `catch_obs_ysf > 0`; `wcpo_bet_data` holds MFCL's missing-catch code -1 for fleet 12 in step 265, which is no catch and which `opal_data()` rejects; #242 restores it from the legacy record, section 8.4, so the round trip stays bit-exact. `opal_baseline_data` has it set to 0 (#321), so no record is needed there) |
| Index rows | at the step of `ts` and the month `cpue_data$month` when it lies in that step's months, else the step's first month (`legacy_month_outside_step`); in source order |
| Composition rows | `count = obs_in * n * var_adjust` (the effective counts: 0.2.0 does not store the cap, so `n_cap` is NA on import), at the sample's step, month = the step's first month; two samples of one fleet and type in one step are an error (`legacy_sample_collision`; none in the bundled models) |
| `lambdas$cpue` of 0 | `lambda = 0`, `use = TRUE` |
| Parameter values | `init`, bounds and priors converted to table units (section 5.12); priors: normal on a `log_` parameter → `"lognormal"` (median `exp(par1)` converted, SD `par2`), normal on an untransformed parameter → `"normal"`; per-entry `lambda` → `prior_lambda` |
| Map | absent parameter: `estimate = TRUE`, `share = NA`; NA level: `estimate = FALSE`; level: `estimate = TRUE`, `share` = the level's label (0.2.0 mirrors, e.g. `io_yft` fleets 15-16 sharing fleet 14's selectivity levels, stay shared; rewriting them as `by_mirror()` is a user choice) |
| Bounds | source bounds, else `get_bounds()`'s rules (section 5.9) |
| Phases | cumulative form → `parameters.phase`; phase-set form → `phases` table |
| Random | `random = TRUE` for the named parameters |
| Not imported (#242) | `n_season > 1` (seasons within a step; no bundled model) and `sel_fa_external` (fixed selectivity at age): an error naming the field |

### 8.3 Field by field

The adapter writes each 0.2.0 field from the source shown. Models: B
`opal_baseline`, O `opakapaka` (quickstart), W `wcpo_bet`, Y `io_yft`; API:
read by `opal_model()` but in no bundled model. Fleet and index positions
are their row order in `fleets` and among the index names (the adapter is
the only place positions exist). Element order is R's vector order
(`par_sel` column-major).

**Parameter list** (`parameters` rows; quantity and conversion in 5.12)

| 0.2.0 parameter | Models | `parameter` | `version` / `target` | `index` |
|---|---|---|---|---|
| `log_B0`, `log_h`, `log_sigma_r` | B O W Y | `B0`, `steepness`, `sigma_r` | version `"stock"` | 1 |
| `log_cpue_q` | B O W Y | `catchability` | version = index | 1 (a single value recycled over indices is written per index; the record restores the length) |
| `cpue_creep`, `log_cpue_tau`, `log_cpue_omega` | B O W Y | `index_creep`, `index_extra_sd`, `index_hyperstability` (quantity `index_observation`) | target = index | 1 (recycled as `log_cpue_q`) |
| `log_lf_tau`, `log_wf_tau` | B O Y; B | `length_comp_theta`, `weight_comp_theta` | target = fleet | 1 (a fleet with compositions but no row, as after `weights(distribution = "multinomial")`, is written as 0, fixed, with no prior; its prior terms leave the objective, a constant, so the objective's level is lower than the source's by the source's prior terms on those fixed elements, while estimates and the Hessian are unchanged) |
| `rdev_y` | B O W Y | `recruitment_deviation` | | step |
| `init_rdev_a` | O Y | `initial_deviation` | | age class |
| `log_init_F_f` | O Y | `initial_f` | target = fleet | 1 |
| `par_sel` | B O W Y | `selectivity` | version = fleet (import); the fleet's version in `version_map` (adapter) | slot 1-6 (column) |
| `log_L1`, `log_L2`, `log_k`, `log_CV1`, `log_CV2` | B O W Y | `growth_L1`, `growth_L2`, `growth_k`, `growth_cv_1`, `growth_cv_2` | version `"base"` | 1 |
| `log_k_mult` | Y | `growth_k_multiplier` (von Bertalanffy only) | version `"base"` | age class `k_mult_ages`: 0.2.0 counts the ages of growth from 1, whatever `min_age` is |
| `richards_b`, `log_L0`, `log_rmax`, `log_k_gc`, `t50_gc`, `log_SD1`, `log_SD2` | API | `growth_richards_b`, `growth_L0`, `growth_rmax`, `growth_k_cessation`, `growth_t50`, `growth_sd_1`, `growth_sd_2` | version `"base"` | 1 |

Row `f` of `par_sel` holds the slots of the version `version_map` gives
fleet `f` for its active selectivity component. Fleets mapped to one
version (a mirror, gap A1) get copies of its slots and share its map
levels, so a mirror written as `version_map` rows gives the same objective
as 0.2.0's shared map levels. A per-index parameter the source gives as one value recycled over its
indices is imported as one row per index sharing one `share` label (one
element), and written back as one value while the rows are the same
element (one label, or all fixed with equal values; equal bounds and
priors) and the record says the source had one value, so its prior counts
once; rows sharing one label are one element, so the first row's value is
its start. Phases of such a parameter have one entry.
`init_from()` writes such a value to every index. Biology vectors and
growth parameters are read from the version `version_map` selects. With
the record, indices keep the source's numbering and `cpue_data` its row
order (and its engine-unused columns) while the index rows' series, fleet
and times, their timing and the catchability `version_map` are unchanged;
edited values and SDs stay on their rows (creep counts rows in that order).
Bounds on random-effect rows are not used (`setup_legacy_random_bounds`
when they differ from 0.2.0's).
`log_cpue_q` has one element per 0.2.0 index
(below: an index with several catchability versions is several 0.2.0
indices, gap U1), the index observation terms the values of the index they
come from.

**Map, bounds, random, phases**: from `estimate`, `share`, `lower`/`upper`,
`random`, `phase` and `phases` (section 8.2). The adapter writes
`map[[name]] <- factor(share_or_NA, levels = <recorded levels, else
numeric order when every label is a whole number, as in 0.2.0's maps, else
first-appearance order>)` (first-appearance order would reorder `par_sel`'s
levels in `opakapaka` and `io_yft`, and with them `obj$par`) for each parameter with a recorded map entry or
any fixed or shared element. An estimated row with `share` NA gets a fresh
whole-number label above the parameter's largest whole-number label, used
by every element the row serves (a mirrored version's slots). Bounds:
`NULL` (so `opal_obj()` applies `get_bounds()`) when every active element's
bounds on the engine scale are 0.2.0's `get_bounds()` values, else a data
frame of `lower` and `upper` in active parameter order (one value per map
level, from its first element), over the fixed effects only, as
`opal_obj()` takes them (`obj$par` holds no random effects); the import
reads supplied bounds the same way. Random: the parameters whose estimated rows are all `random = TRUE`
(some only: `stage_random_effects`, as 0.2.0 integrates out whole
parameters). Phases: the explicit form from the `phases` table when it
has rows, else the cumulative form for the parameters with a `phase` above
1 (per element, NA where fixed), else `NULL`.

**Dimensions and time**

| 0.2.0 field | Models | Source |
|---|---|---|
| `n_year` | B O W Y | number of calendar steps |
| `first_yr` | B O W Y | record (default 1) |
| `last_yr`, `years` | B O W Y | `first_yr + n_year - 1`, `first_yr:last_yr` |
| `n_season` | B O W Y | number of legacy catch fractions per step (`timing`), 1 when all at `f = 0` |
| `first_yr_catch` | B O W Y | `settings.first_catch_step + first_yr - 1` |
| `n_fishery` | B O W Y | number of `fleets` rows |
| `n_age` | B O W Y | `settings.n_age` |
| `min_age` | O Y | `settings.min_age / dt`; when it is not 1 also `settings.growth_first_age` = `dt`, because growth ages count from 1 whatever it is (`setup_growth_ages`) |
| `age_a` | B O W Y | `seq(min_age / dt, by = 1, length.out = n_age)` |
| `n_index` | B O Y | number of index names |
| `len_bin_start`, `len_bin_width`, `n_len` | B O W Y | `settings.length_bin_*` |
| `len_lower`, `len_upper`, `len_mid` | B O Y | derived from the length settings |
| `wt_bin_start`, `wt_bin_width`, `n_wt` | B | `settings.weight_bin_*` |
| `wt_lower`, `wt_upper`, `wt_mid`, `wt_bin_edges` | B | derived from the weight settings |

**Catch and indices**

| 0.2.0 field | Models | Source |
|---|---|---|
| `catch_units_f` | B O W Y | `fleets.units` (`"weight"` 1, `"numbers"` 2) |
| `catch_obs_ysf` | B O W Y | `catch` summed per step, season (catch fraction) and fleet; 0 elsewhere |
| `cpue_switch` | B O W Y | 1 if any index `likelihood` row has `use = TRUE` and there are index rows, else 0; an index with `use = FALSE` among used ones gets `lambdas$cpue` 0 |
| `cpue_data` rows | B O W Y | `indices` rows, ordered by index and then time (the order `index_creep` counts in; the bundled sources are in this order except `opal_baseline`, whose four seasonal indices are interleaved by step) |
| `cpue_data$ts`, `$fishery`, `$index`, `$units`, `$value`, `$se` | B O W Y (`$index` B O Y) | step (`(y - 1) * n_season + s`), position of `indices.fleet`, position of the index name, `indices.units` (1, 2), `value`, `sd_log` |
| `cpue_data$year`, `$month`, `$metric` | B O W Y | record (not read by the engine; `io_yft` holds the step in `year`); default calendar year, month, `"cpue"` |

An index whose `catchability` versions differ by step (gap U1; e.g. one
`llcpue` series with a version per quarter, section 5.6) is written as one
0.2.0 index per (index, version), in index order and then the order in
which its versions first apply: `cpue_data$index` is that position,
`log_cpue_q` the version's value, the index observation terms and
`lambdas$cpue` copies of the index's. This is 0.2.0's model with separate
series, the same objective while the observation terms are the same for
every copy (shared map levels when estimated) and the weights equal; index
creep counts rows of a 0.2.0 index, so creep that is estimated or not 0 on
such an index is `stage_versions` (stage 8).

**Biology and growth** (`parameters` rows with `estimate = FALSE` unless
the parameter list holds them; `versions.basis` from the vector length,
`n_age` → age, `n_len` → length, as `resolve_bio_vector()`)

| 0.2.0 field | Models | `parameter` |
|---|---|---|
| `M` | B O W Y | `natural_mortality` (annual `M / dt`) |
| `maturity`, `fecundity`, `sex_ratio` | B O W Y; O Y for `sex_ratio` | same names |
| `weight`, `spawning_potential` | Y | same names |
| `lw_a`, `lw_b` | B O W Y | `length_weight_a`, `length_weight_b` |
| `A1`, `A2` | B O W Y | `growth_ref_age_1`, `growth_ref_age_2` (`A * dt` years) |
| `k_mult_ages` | Y | `index` of the `growth_k_multiplier` rows (von Bertalanffy only) |
| `growth_plus_group_adjust` | Y | `settings.growth_plus_group` (`TRUE` = `"ss3_approximation"`) |
| `growth_model`, `growth_sd_model` | API | `versions.form` of `growth`, `growth_variability` |
| `growth_cv_hold` | not in 0.2.0 | written by the adapter under the default preset only (`dev/ENGINE-SPEC.md` section 9.5); not imported |
| `growth_age_offset` | API | `growth_age_offset` |
| `bias_adj_y`, `init_bias_adj_a` | O Y; O | `recruitment_bias_adjustment` (step), `initial_bias_adjustment` (age class) |
| `sel_type_f`, `sel_basis_f` | B O W Y; API | `versions.form` and the active selectivity component (section 7.1) |
| `sel_fa_external` | API | `selectivity_at_age` rows (form `"fixed"`) |

**Priors and lambdas**

| 0.2.0 field | Models | Source |
|---|---|---|
| `priors` | B O W Y | `parameters` prior columns converted to the estimation scale: one entry per parameter with a prior other than `"none"` (entries, order and `par1`/`par2` shapes from the record when present); `index` = position in the parameter list; `lambda` from `prior_lambda` when not 1. One type per parameter: elements with `"none"` among elements with a prior (e.g. a fleet's selectivity after `form()`) take that type at the first prior element's parameters with `lambda` 0 (the same objective; `opal_mcmc()`'s check for lambdas other than 1 then warns of tempering, which a lambda of 0 on an element without a prior is not) |
| `prior_log_*_mean` | API | `prior_par1` of the parameter (read by `get_priors()`) |
| `lambdas` | API | `likelihood.lambda`: `cpue` per index, `lf`/`wf` per fleet, `rec`, `init_rec`, `prior`, `penalty` (0 for a scalar component with `use = FALSE`); `settings.prior_mapped_only` |

**Compositions** (`prep_lf_data()` and `prep_wf_data()` from the rows of
`compositions` and the composition `likelihood` rows)

| 0.2.0 field | Models | Source |
|---|---|---|
| `lf_switch`, `wf_switch` | B O Y; B | `distribution` (section 7.1) |
| `lf_minbin`, `lf_maxbin`, `wf_minbin`, `wf_maxbin` | B O Y; B | `min_size`, `max_size` as model bin numbers |
| `lf_var_adjust`, `wf_var_adjust` | B O Y; B | `var_adjust` |
| `lf_addtocomp` | B O Y | `add_to_comp` |
| `lf_tails`, `lf_edge_tol` | B O | `tails`, `settings.length_edge_tol` |
| `wf_addtocomp`, `wf_tails`, `wf_edge_tol` | B; API | `add_to_comp`, `tails`, `settings.weight_edge_tol` (gap A11) |
| `prep_*_data(lf_cap, wf_cap)` | API | `n_cap` (one value per component on 0.2.0's engine, NA counting as a value, so some fleets capped and others not is `setup_likelihood` there; NA = no cap) |
| `prep_*_data(lf_upper_edge, wf_upper_edge)` | API | not used: the long rows give each sample's upper edge |
| `prep_lf_data(lf_allow_misaligned)` | API | `!composition_require_aligned`: off-grid samples are rebinned (`opal_setup()` reports them with `setup_bins_rebinned` from the mapping of section 5.2, and does not pass on `prep_lf_data()`'s warning about the same edges; its and `prep_wf_data()`'s warning about narrow observed bins is never passed on, as `setup_bins_narrow` says it for the fitted fleets) or rejected |
| `removal_switch_f` | B O Y | 1 for a fleet whose every composition component with data has `use = FALSE`, else 0 |
| keep lists | | a fleet with `use = FALSE` for one composition component and `TRUE` for another is left out of that component's `prep_*_data()` call (`lf_keep_fisheries`, `wf_keep_fisheries`) |
| `lf_obs_in`, `lf_n`, `lf_n_int`, `lf_fishery`, `lf_fishery_f`, `lf_n_f`, `lf_year`, `lf_season`, `lf_n_fi`, `lf_n_int_fi`, `lf_year_fi`, `lf_row_fi`, `n_lf`, `lf_obs_data`, `lf_obs_flat`, `lf_obs_ints`, `lf_obs_prop`, `lf_nbins`, `lf_dm_zero_n_f`, `lf_dm_zero_weight_f`, `lf_scheme_edges`, `lf_rebin_s`, `lf_scheme`, `lf_native_i`, `lf_nbins_i` | as present | derived (`prep_lf_data()`; `lf_year` is the step) |
| `wf_obs_in`, `wf_n`, `wf_n_int`, `wf_fishery`, `wf_fishery_f`, `wf_n_f`, `wf_year`, `wf_season`, `wf_n_fi`, `wf_n_int_fi`, `wf_year_fi`, `wf_row_fi`, `n_wf`, `wf_obs_data`, `wf_obs_flat`, `wf_obs_ints`, `wf_obs_prop`, `wf_nbins`, `wf_dm_zero_n_f`, `wf_dm_zero_weight_f`, `wf_scheme_edges`, `wf_rebin_s`, `wf_scheme`, `wf_native_i`, `wf_nbins_i`, `wf_rebin_matrix` | B | derived (`prep_wf_data()`; `wf_rebin_matrix` from the length-weight edges) |

### 8.4 The legacy record (`cfg$legacy`; internal, temporary)

Written only by `opal_from_legacy()`; internal (not a supported table, not
documented for users), removed with the adapter in stage 1b. The tables
carry the information; the record only makes the round trip bit-exact.
Rule: an entry the engine reads is either derived from the tables or
hash-guarded; only engine-unused values are restored unconditionally.

| Entry | Holds | Used |
|---|---|---|
| `layout` | names and order of each list, storage mode, class, `dim`, attributes of every field (e.g. `n_season` double in B, integer in Y; `A1` integer; `cpue_data` tibble or `data.frame`) | always (shape only) |
| `levels` | factor levels of each map entry | always (shape only) |
| `columns` | `first_yr`, `cpue_data$year`, `$month`, `$metric` (engine-unused) | always |
| `values` | the source's engine-scale parameter list, map, bounds, random effects, phases, prior list and converted data vectors (`M`, `A1`, `A2`, `min_age`, `age_a`, `k_mult_ages`, bias adjustments, biology vectors), with a hash of the rows they came from (below the table) | while the hash matches; else recomputed (`setup_legacy_recomputed`) |
| `derived` | the 0.2.0 `lf_*`/`wf_*` derived fields, with a hash of the composition rows, composition `likelihood` rows and grid settings they came from | while the hash matches; else recomputed (`setup_legacy_recomputed`) |
| `weights` | the source's `lambdas` (when it has them), with a hash of the `likelihood` rows, `prior_mapped_only`, the catchability `version_map` rows and the fleet and index names | while the hash matches; else recomputed (`setup_legacy_recomputed`) |
| `catch` | the cells of `catch_obs_ysf` holding a code below 0 (MFCL's -1 for missing catch, section 8.2) and their values, with a hash of the catch and fleet rows, the catch `timing` rows and the calendar settings | while the hash matches; else 0 (no catch, the same model) |

The `values` hash covers the `parameters` and `phases` rows, `versions`,
`version_map`, the fleet and index names, and the settings the values
depend on (`dt`, `min_age`, `n_age`, `first_year`, `first_catch_step`, the
length grid, `growth_plus_group`, `prior_mapped_only`); the `derived` hash
also covers the length-weight rows (the weight mapping uses them). A
`layout` field the tables no longer produce is not restored; a field the
adapter writes that the source did not have is dropped when it holds the
value the engine assumes without it (`n_index` 1, `min_age` 1, the default
`len_*` grid, `removal_switch_f` all 0, `cpue_data$index` all 1).

The verbs (#244) edit the tables and keep `cfg$legacy` unchanged. Their
rows are covered by these hashes (`form()`, `vary()`, `priors()`,
`parameter_values()` and `initial_state()` by `values`; `weights()` by
`derived` and `weights`; catch `timing()` by `catch`; `setting()` by the
hash of every record entry that depends on the setting, other settings
being read from the tables each time), so the adapter recomputes what they
change; rows this engine cannot run (fractions other than 0, per-step
versions other than catchability, deviations, `"fixed"` selectivity,
partitions, other spawning or recruitment, random effects on some elements
of a 0.2.0 parameter) are rejected with the section 9.5 ids. Composition
`form` and `length_time` and `biology_timing` are accepted: with every
catch and observation at fraction 0, one pulse per fleet and step,
`"catch_weighted"`, `"pulse"` and `"interpolated"` give 0.2.0's
expectations (biology at the step start), so they are equivalent on this
engine. Fields restored from the record are restored by name, and only under
a hash (unnamed lists, such as `lf_obs_data$obs`, `lf_scheme_edges` and
`lf_rebin_s`, are shaped by position when their lengths agree, and the
`dimnames` of arrays when their size agrees; both are labels or derived
fields): a verb that adds or removes a data field,
prior or parameter leaves the others in place, and the engine-unused
`cpue_data` columns come from the tables once the index rows, their timing
or the catchability `version_map` change.

The hashes are `rlang::hash()` of the rows, without their row names, so
`rbind()` and subsetting alone change nothing (hashes with row names, as
development versions before 0.2.4 recorded them, still match while the row
names are unchanged too). They can change with the rlang version, so a configuration saved and read again
elsewhere may give `setup_legacy_recomputed` with no edit. The recomputed
inputs are the same model within the exceptions of section 8.5: for the
Dirichlet-multinomial, a sample size that is a half-integer can round the
other way, which changes the objective.

A configuration made by `opal_config(preset = "legacy")` has no record: the
adapter then writes the fields `prep_lf_data()`/`prep_wf_data()` produce
today, in that order, with R's default storage modes.

### 8.5 Adapter tests (#242)

| Test | Path | Criterion |
|---|---|---|
| Identity | `opal_from_legacy()` then the adapter, record kept | `identical()` to the source data list, parameter list and map, each bundled model |
| Recompute | the same with `cfg$legacy` dropped: every field from the tables (parameters converted from table units, compositions through `prep_lf_data()`/`prep_wf_data()`) | `all.equal()` to the source data list, parameter list and map on the source's fields, except the fields below |

Known exceptions of the recompute path (checked against the installed
0.2.0 package for this specification):

| Model | Fields | Difference | Reason |
|---|---|---|---|
| `opakapaka`, `wcpo_bet` | none | | parameters round-trip bit-for-bit (selectivity to about 5e-14, section 5.12a; exact through the legacy record); Opakapaka compositions identical |
| `opal_baseline` | `lf_var_adjust`, `wf_var_adjust` of fleets with no composition sample (400 and 10000 in the SC22 model, 1 recomputed); `cpue_data` row order (grouped by index, then step, against the source's interleaving of its four indices) | 1 against 400/10000; order | the tables hold `var_adjust` per sample and the index table is grouped by index; neither enters the objective |
| `opal_baseline` | parameters: `log_cpue_q` | up to 6 ulps | `exp()`/`log()` of an estimated q |
| `io_yft` | `lf_obs_ints`, `lf_n_int`, `lf_n_int_fi` | integer counts differ by 1 where the effective n is a half-integer (15 of 1114 `io_yft` samples; 15 of 43446 cells of its `lf_obs_ints`) | effective n recomputed from counts differs by ~1e-15, crossing a half-up rounding boundary; read only by the Dirichlet-multinomial likelihood, which these models do not use |
| all | `cpue_data$year`, `$month`, `$metric`; storage modes | defaults | engine-unused or shape-only record entries |

Parameter lists: every conversion of section 5.12 round-trips
bit-for-bit for the four models, except selectivity's (section 5.12a: about
5e-14 at the default bounds, restored exactly through the legacy record), and
`opal_baseline`'s `log_cpue_q`, which the recompute path returns as
`log(exp(log_cpue_q))` (up to 6 ulps off; the objective agrees to 1e-12). The
map has no recompute exception.

## 9. Setup-message catalogue

Decision (#336): a parameter whose data are all left out (`use = FALSE`) is
not estimated, and `opal_setup()` says so (`setup_dispersion_unused` for the
composition dispersion parameters). The table is unchanged, so switching
the data back on needs no restore; the same rule is meant for later
data-specific parameters (e.g. an index's extra SD when the index is
switched off).

Every message is triggered by a test (stage 1a key test), except those
marked "from stage n", which cannot fire on the 1a engine
(`config_catch_pulse_month`, `config_catch_spread` from stage 6,
`setup_biology_interpolated` from stage 5,
`setup_selectivity_length_partitions` from stage 11a); they are tested with the stage
that raises them. Kinds: E error,
W warning, M message. Text uses `{...}` for values; messages name tables,
rows, fleets and indices, never array positions.

`opal_setup()` collects the errors of each check phase (section 6.1) into one
condition of class `opal_setup_errors` (id `setup_errors`), which also
carries the class of each problem's id, so a test or caller can catch one
problem by id as before. Its text is the problem's text when there is one,
else "opal_setup() found {n} problems ({phase} checks):" followed by one
line per problem. An ordinary R error in a check after problems were found
in its phase becomes one more problem with id `setup_errors` ("A later
check of this phase could not run ({error}); fix the problems above
first."). The fuzz test (`tests/testthat/test-opal-setup-fuzz.R`) treats
such a problem as a finding.

A run does not list everything that is wrong. A check that needs what an
earlier one found broken is not made (#316): versions are not looked up over
tables that are not sound, so a target without a version may be seen only on
the next run. Fractions, delays and shares report the first wrong row of each
target or pool.

### Conditions of fitting, checking and plotting

These ids are raised after setup or outside it, in addition to those that
the other tables of this section give for the same functions: building the
object (9.1), composition samples without catch (`composition_no_catch`,
9.4), a start that is not finite (9.6) and the bias adjustment (9.7).
The class is `opal_<id>`, with `opal_condition`. The remaining warnings and
errors of these functions have no id.

The checks that only inform (`composition_no_catch`, `setup_dm_integerization`,
`setup_truncate_tails`, `setup_bias_adjustment`, `bias_adjust_value` and
`init_bias_adj_default`) never stop a preparation, a setup or a fit, and say
nothing where they cannot read the data. The three on compositions share one
rule for a fitted fleet: its removal switch is 0 (or absent) and its lambda is
not 0. Fleets and steps in a data list are read as subscripts, as the
likelihood reads them (step 12.5 is step 12).

| Id | Kind | Raised when |
|---|---|---|
| `attach_eval_error` | E | `opal_fit()` or `opal_attach_fit()`: at `opt$par` the objective is not finite or does not reproduce `opt$objective`. In `opal_fit()` with random effects this first failure is retried when the fitted random effects are finite (next row); if the retry fails too, the error is `fit_attach_failed` |
| `fit_attach_retry` | M | `opal_fit()` with random effects: the final attach from the configured random effects failed and is retried from the fitted ones |
| `fit_attach_failed` | E | `opal_fit()` with random effects: the retried attach (previous row) fails too |
| `fit_catch_not_taken` | W | *(proposed, #301)* `opal_fit()` and `opal_attach_fit()` of an object of the new engine: at the estimates more than 1e-6 of a fleet's catch in a step is not taken (ENGINE-SPEC R53). Names fleet, step and percentage (two significant digits) of the five largest shares and how many more there are; once per fit |
| `fit_nothing_estimated` | E | *(proposed, #301)* `opal_fit()` or `opal_attach_fit()` of an object of the new engine in which every parameter is fixed or a random effect, before anything is built. Names `opal_report()` and `opal_diagnose()` for the values at the start (ENGINE-SPEC R53) |
| `fit_newton_steps` | M | *(decided 2027-01-01; text proposed, #301)* `opal_fit()` of an object of the new engine without random effects and without `newton_steps`: the optimiser stopped with a gradient above the limit of the check (ENGINE-SPEC R63). The time where it was above 5 s. Once per fit; `opal_multistart()`, `opal_profile()` and `opal_grid()` give one for all their fits | "opal_fit(): the optimiser stopped with a largest gradient of {gradient}, above {limit}, so opal took {n} Newton step(s)[ in {time}]: now {gradient}. newton_steps = 0 switches this off." / "... so opal tried a Newton step, which was not possible ({reason}). ..." / "{function}(): in {n} of {n} fits the optimiser stopped with a gradient above the limit. {opal took Newton steps there. / opal took Newton steps in {n} of them; in {n} no step was possible. / opal tried Newton steps there, but none was possible.} Each fit has the record. newton_steps = 0 switches this off." |
| `grid_scenarios` | E | *(proposed, #301)* `opal_grid()` of an object of the new engine with a scenario that is not an `opal_config`, before anything is fitted | "opal_grid(): on the new engine every scenario is an opal_config object; {names} {is, are} not. Change a copy of the configuration of `x` with the verbs, for example low <- parameter_values(x$config, \"steepness\", init = 0.7), and give scenarios = list(base = x$config, low = low)." / "opal_grid(): `scenarios` is one configuration. Give a named list of them, for example scenarios = list(base = cfg)." / for an `x` of engine "0.2.0": "opal_grid(): scenarios that are configurations need an `x` of the new engine, made with opal_obj(opal_setup(cfg, engine = \"event_walk\")). For this `x`, of the engine of opal 0.2.0, a scenario is a list of arguments of opal_update()." |
| `grid_point` | E | *(proposed, #301)* `opal_grid()` was given a point of a profile on the new engine | "opal_grid(): `x` is a point of a profile. The scenarios are configurations, which do not say what a point holds, so they would be fitted without it. Give the fit that was profiled as `x`. To hold a value in every scenario, fix it in the configurations with parameter_values(cfg, ..., init = , estimate = FALSE)." |
| `stored_point` | E | *(proposed, #301)* a point of a profile was taken from `x$derived` on the new engine, where it is stored without the configuration, and given to a function | "This is a stored point of a profile, without the configuration of the model. opal_derived(x, name)$fits gives the points as whole objects, with `x` the object that has the profile and `name` its name, \"profile\" if you gave none." |
| `profile_parameter` | E | *(proposed, #301)* `opal_profile()` on the new engine: `parameter` is not the name of an estimated fixed effect in `opal_estimates()` (section 5.12a), or `element` is given | "opal_profile(): readable names are asked for: `{name}` is '{label}'. The values are in the unit of opal_estimates(). For internal names use names = \"internal\"." (a name of an engine, with the number of an element; or "... is '{label}', not estimated in this fit.", "... random effects, which have no profile.", with " As a number of the estimates, as in the column `engine_name`, it is '{label}'." where that is another) / "... no estimate has the name '{name}'. There are {labels}. The nearest name is '{label}'. opal_estimates(x) has all. For internal names use names = \"internal\"." (or "These begin with it: {labels}.", without the nearest) / "... '{label}' is held at {value} by this point of a profile. Profile another estimate, or this one in the fit." / "... '{label}' is a random effect; only fixed effects have a profile." / "... the estimates of '{name}' are random effects, which have no profile." / "... '{label}' is not estimated in this fit, so it has no profile. To compare fits at values that you give, use opal_grid(), for example opal_grid(x, list(as_fitted = x$config, lower = parameter_values(x$config, \"{parameter}\", init = {value})))." (or "... use opal_grid() with a configuration for each: see ?opal_grid." for a parameter with several values; nothing of it for a point of a profile) / "... `parameter` must be one name of opal_estimates(x)." / "... `element` is for internal names and the engine of opal 0.2.0. A readable name is that of one estimate, for example \"recruitment_deviation[2003]\"." With `names = "internal"` the same texts have internal names, and: the texts of `parameter_name` / "... `parameter` must be one name of the column `internal` of opal_parameter_names(x)." / "... `element` must be one whole number from 1 to {n}, the length of `{vector}`." / "... `{vector}` has {n} elements." / "... give the vector and the place in it apart: parameter = \"{vector}\", element = {place} is '{label}'. The estimate that the column `engine_name` of opal_estimates() calls `{name}` is element = {place}, '{label}'." |
| `names_argument` | E | *(proposed, #301)* `names` of `opal_profile()`, `opal_phases()`, `opal_jitter()`, `opal_derived()` or `plot_opal_profile()` | "{function}(): `names` must be \"readable\" or \"internal\"." / "{function}(): names = \"readable\" is for models of the new engine, made with opal_obj(opal_setup(cfg, engine = \"event_walk\")). For this one, of the engine of opal 0.2.0, use names = \"internal\"." / "opal_derived(): `names` is for a profile or a posterior of the new engine, which '{name}' is not. Leave it out." / "opal_derived(): this posterior was stored by an earlier version of opal, with the engine's values only. Make it again with opal_posterior(x)." |
| `parameter_name` | E | *(proposed, #301)* a name given to `opal_phases()` or `opal_jitter()` on the new engine means no estimate | with readable names the texts of `profile_parameter` for a name that is not one, but for the unit, and with "there is no '{name}' in this {model, fit}. The estimates go from '{label}' to '{label}'." for a year, age or number that the model does not have (also in `opal_profile()`), and "... nothing that this function takes is estimated in this model."; with internal names (also in `opal_profile()`) "{function}(): internal names are asked for: '{name}' is `{vector}`. For readable names use names = \"readable\", the default. opal_parameter_names(x) has both." / "... on the new engine `{former}` is `{vector}`. ..." / "... give the whole vector `{vector}`, without a number. ..." / "... there is no vector `{name}` in this model. The nearest name is `{vector}`. ..."; with both "... '{name}' is not estimated in this model." / "... held by this point of a profile." / "... a random effect, which is not one of the starting values." (`opal_jitter()`; for an internal name ", random effects, which are not starting values") |
| `parameter_twice` | E | *(proposed, #301)* two names given to `opal_phases()` or in `scale` of `opal_jitter()` mean one estimate and have different numbers | "{function}(): '{name}' and '{name}' both mean '{label}' and give it different numbers. Name each estimate once[, or give the phases in the configuration with parameter_values(phase = ), where a later call counts: see ?opal_phases]." (the part in brackets in `opal_phases()`) |
| `profile_no_internal` | E | *(proposed, #301)* `names = "internal"` for a profile that was stored without internal names and has a value that was not fitted | "This profile was stored by an earlier version of opal without internal names, and not every value of it was fitted, so they cannot be found. Run opal_profile() again." |
| `phases_random` | E | *(proposed, #301)* `opal_phases()` by readable names frees a random effect before the last phase | "opal_phases(): '{label}' is a random effect, which can be free only in the last phase, and it is free in phase {n}. A parameter that is given no phase is free from phase 1. Use opal_phases(x, {names and phases})." |
| `parameter_names_model` | E | *(proposed, #301)* `x` of `opal_parameter_names()` is no model, or one of engine "0.2.0" without parameters yet | "opal_parameter_names(): `x` must be a configuration, the value of opal_setup() or an opal_obj. Without `x` it gives the table of all parameters." / "opal_parameter_names(): the parameters and the map of this model are not made yet. Run x <- opal_build(x) first." |
| `profile_values` | E | *(proposed, #301)* the values given to `opal_profile()` on the new engine | "opal_profile(): `values` must be distinct finite numbers." / "... '{label}' cannot be {values} {unit}: the value has no place on the scale of the estimate." / "... the values of '{label}' must be from {lower} to {upper} {unit}, its bounds; {values} are outside." / "... two of the values of '{label}' are the same bound, {bound} {unit}." A value beyond a bound that is the bound as printed, with 5 digits, is the bound, and the results have its own value; one rounded inwards is allowed and held as it is |
| `profile_shared` | M | *(proposed, #301)* several rows share the estimate that `opal_profile()` holds on the new engine | "opal_profile(): '{label}' shares one estimate with {labels}, so all of them are held."; for a step of a year with one recruitment deviation *(proposed, #361)*: "opal_profile(): '{step}' has the deviation of the whole year, '{year}', so all steps of the year are held." |
| `profile_failed` | M | *(proposed, #301)* `opal_profile()` on the new engine fitted none of the values | "opal_profile(): no value could be fitted. The first error: {error} All are in the column `error` of opal_derived(x, \"{name}\")$table." |
| `profile_plot` | E | *(proposed, 2027-01-01)* an argument of `plot_opal_profile()` that the profile cannot be drawn with | "plot_opal_profile(): type = \"fleets\" is for fits of the new engine, made with opal_obj(opal_setup(cfg, engine = \"event_walk\")). For this one, of the engine of opal 0.2.0, use type = \"components\"." / "... `component` is for type = \"fleets\"." / "... `component` must be one or more of \"index\", \"length_composition\", \"weight_composition\" and \"prior\"." / "... this model has no term of {components} that counts. It has {components}." / "... this model has no index, composition or prior that counts, so there is nothing to show by fleet. Use type = \"components\"." / "... `min_fraction` must be one number from 0 to below 1." / "... `line` must be TRUE or FALSE." |
| `profile_below_fit` | M | *(proposed, #301)* a point of `opal_profile()` on the new engine has an objective more than 1e-3 below that of the fit | "opal_profile(): at {label} = {value} {unit} the objective is {difference} below that of the fit, so the fit is not at its optimum. Fit the model again with more passes (`n_passes`) or with `newton_steps`." (without the last four words in a model with random effects) |
| `profile_gradient` | M | *(proposed, #301)* points of `opal_profile()` on the new engine did not pass and have a gradient above its limit | "opal_profile(): {n} of {n} values did not pass: their largest gradient, up to {gradient}, is above 0.001. Newton steps did not bring it down." (with `newton_steps = 0`: "Run it again without newton_steps = 0."; neither with random effects; where the optimiser stopped at its limit of iterations or evaluations instead "The optimiser stopped at its limit of iterations or evaluations: allow more with fit_args = list(control = list(iter.max = , eval.max = )).") |
| `mcmc_tempered` | W | `opal_mcmc()`: a weight (lambda) other than 1 changes the posterior. A prior counts only if its parameter is estimated, so the prior with weight 0 of a fleet without compositions does not (#410). *(proposed, #301)* On the new engine also only observations in the model count, and densities of deviations that are estimated or have an estimated `sigma_r`; the text names what has the weight | "Likelihood/prior lambdas other than 1 temper the posterior[: those of {names}]." |
| `mcmc_nothing_estimated` | E | *(proposed, #301)* `opal_mcmc()` of a model in which every parameter is fixed | "opal_mcmc(): nothing is estimated in this model, so it has no posterior." |
| `mcmc_averaged_start` | M | *(proposed, #444)* `opal_mcmc()` with `laplace = FALSE` of a model that averages over catchability, whose fitted value (without a fit, its start) is on or outside its bounds, when the chains start there | "opal_mcmc(): the {fitted / starting} catchability of {versions} is on or outside its bounds, which a fit does not use because it averages over catchability. Joint sampling uses them, so the chains start just inside, and the posterior is cut there. Widen the bounds with parameter_values() if that is not meant." |
| `mcmc_laplace_effects` | E | *(proposed, #301)* `opal_mcmc(laplace = TRUE)`, both engines, of a model without an estimated random effect, or without an estimated fixed one | "opal_mcmc(): laplace = TRUE samples the fixed effects, with the random effects integrated out, and in this model no {random, fixed} effect is estimated. Use laplace = FALSE." |
| `mcmc_parallel_packages` | E | *(proposed, #301)* `opal_mcmc()` with SparseNUTS and `cores` above 1, both engines: callr or future, which start the processes of the chains, is not installed | "opal_mcmc(): parallel chains (cores above 1, as by default with several chains) need the {package(s)} {names}, not installed here. Run install.packages({names}), or sample with cores = 1." |
| `mcmc_installed_opal` | E | *(proposed, #301)* `opal_mcmc()` of an object of the new engine with `cores` above 1, when the opal that a new R process would load is not the loaded one, before anything is sampled | "opal_mcmc(): with more than one core each chain runs in an R process that loads the installed opal, and that is not the one loaded here (loaded from {path}). Install this version and load it with library(opal), or sample with cores = 1." |
| `mcmc_other_model` | E | *(proposed, #301)* `opal_attach_mcmc()` on the new engine with draws that opal stored for another model, or on 0.2.0's with draws of the new one | "opal_attach_mcmc(): these draws were sampled from another model: its data, configuration, estimated parameters or bounds differ from those of `x`. Sample `x` with opal_mcmc(x)." |
| `mcmc_changed` | E | *(proposed, #301)* `opal_attach_mcmc()`, both engines, with draws that opal stored and that were changed since, or whose bias adjustments were | "opal_attach_mcmc(): these draws, or what is stored with them, were changed after opal stored them. Give them as they were, or give draws of your own as a list: opal_attach_mcmc(x, list(samples = mcmc$samples, warmup = mcmc$warmup[, bias_adjustment = mcmc$bias_adjustment])), with `mcmc` the changed ones." |
| `mcmc_attached_bias` | M | *(proposed)* `opal_attach_mcmc()` on the new engine: draws that do not say with which bias adjustment they were sampled, where that of `opal_mcmc()` is not that of the object, or where `opal_mcmc()` refuses the model | "opal_attach_mcmc(): the draws do not say with which bias adjustment they were sampled, so the {recruitment, initial-age} deviations have the one of opal_mcmc(), not that of the {penalised fit, configuration, which is for a penalised fit} (mean {b}, now {b}; or, where these are the same, {n} of {n} values differ). If they had another one, give it in the list: list(samples = , warmup = , bias_adjustment = list(recruitment = , initial = )); see ?opal_attach_mcmc." / "..., and opal_mcmc() does not sample this model, so they have that of the model. ..." |
| `mcmc_given_bias` | E | *(proposed)* `opal_attach_mcmc()` with a list whose `bias_adjustment` does not fit the model; on the engine of 0.2.0 with any | "opal_attach_mcmc(): `bias_adjustment` must be list(recruitment = , initial = ) with finite numbers, 0 or more: {n} for recruitment, one for each settlement, and {n} for the initial ages. Leave it out for the adjustment with which opal_mcmc() samples." / "opal_attach_mcmc(): `bias_adjustment` in the list is for the new engine. On that of opal 0.2.0 draws are evaluated with the adjustments in the data of `x`. Leave it out." |
| `mcmc_argument` | E | *(proposed, #301)* `opal_mcmc()` with SparseNUTS, both engines: a number of samples, chains, cores or thinning, or a seed, that is not one whole number; or a setting that would have no effect or that Stan refuses | "opal_mcmc(): `{name}` must be one whole number from {least} to 2147483647." / with an argument that the sampler does not have *(proposed)*: "opal_mcmc(): the sampler has no argument {names}. Its arguments are in ?SparseNUTS::sample_snuts." / "opal_mcmc(): `control` has no element {names}. The sampler takes {names}." / "opal_mcmc(): `{adapt_delta, max_treedepth}` is {value} as an argument and {value} in `control`. Give it once." / "opal_mcmc(): `warmup` alone has no effect. Use `num_warmup`." / "opal_mcmc(): `adapt_delta` must be one number between 0 and 1." / "opal_mcmc(): `max_treedepth` must be one whole number from 1." |
| `mcmc_laplace_metric` | E | *(proposed, #301)* `opal_mcmc(laplace = TRUE)` with SparseNUTS, both engines, with a metric other than `"unit"` and with a bound or without an optimisation | "opal_mcmc(): with laplace = TRUE use metric = \"unit\". The metric \"{metric}\" needs an optimisation by SparseNUTS, which works only without bounds and with skip_optimization = FALSE." / with `"unit"`, a bound and `skip_optimization = FALSE`: "opal_mcmc(): leave skip_optimization at TRUE. The optimisation by SparseNUTS does not know the bounds of the model and can start the chains outside them." |
| `mcmc_chains_failed` | W | *(proposed, #301)* `opal_mcmc()` with SparseNUTS and `cores` above 1, both engines: sampling started and then stopped | "MCMC failed; previous results retained. A chain, which runs in an R process of its own, did not start or ended early, so the draws of all chains of this run are lost.[ It gave no reason.][ It said: {the first error of the density in a process, or what a process wrote before it ended; of each the first 300 characters}.] Known causes: too little memory for that many processes, a `.Rprofile` in the working directory ({folder}) that stops or, as that of renv, sets another library, and a sampler setting that Stan refuses. Try again with cores = 1, or fewer cores.[ (SparseNUTS: {error})]" and, when a sampled parameter has a finite bound on one side only (#406), as every failed run says: " A likely cause: {names} {has, have} a bound on one side only, with which a chain can start at an impossible value. Give both bounds, or none and a proper prior, with {parameter_values(cfg, ..., lower = , upper = ), then make a new object with opal_setup() and opal_obj(); opal_update(x, bounds = )}." With `laplace = TRUE` on the new engine and the option `opal.save_memory` off *(proposed, #411)*: "The option opal.save_memory is FALSE: with TRUE each process needs much less memory." |
| `mcmc_deviation_prior` | E | *(decided 2027-01-01, #361)* `opal_mcmc()` on the new engine, both presets: estimated deviations with a prior that counts, and an estimated `sigma_r` | "opal_mcmc(): ..." as `setup_deviation_prior` |
| `mcmc_deviation_weight` | E | *(decided 2026-12-31, #361)* `opal_mcmc()` on the new engine, default preset: estimated deviations with a weight of 0 and without a normal prior of their own | "opal_mcmc(): the {recruitment\|initial-age} deviations have a weight (lambda) of 0, ..." as `setup_deviation_weight_zero` |
| `mcmc_bias_adjustment` | M | *(proposed, #361)* `opal_mcmc()` on a model of the new engine, fitted or not, whose penalised deviations have another bias adjustment than sampled ones | "opal_mcmc(): the {recruitment\|initial-age} deviations are sampled with the bias adjustment that this needs, not with that of the penalised fit (mean {b}, now {b}; or, where these are the same, {n} of {n} values differ). So the fit is where the chains start, not the mode of the posterior." (without a fit "... not with that of the configuration, which is for a penalised fit (mean {b}, now {b}; or, where these are the same, {n} of {n} values differ).") |
| `mcmc_draws_chosen` | W | *(proposed)* `opal_mcmc()` and `opal_attach_mcmc()`, both engines: new draws failed their check, or were not checked, and the object had draws already. The earlier ones stay only if they passed their check and pass the check of the new ones too. They are checked again for that, and keep that check, when their own had other tolerances or no quantities | "The new draws {failed their check, were not checked} and are not used: the object still has the earlier ones, which passed {their check and pass with the limits of this one too, their check}. The new ones are in `mcmc_history`, as its last element." / "The object has the new draws now. The earlier ones [passed their check with min_ess = {number} and max_rhat = {number}, but not with the limits of this one, and ]are in `mcmc_history`, as its last element." / "... The earlier ones passed their check, but fail it when it is made as for the new ones[, also of spawning biomass and depletion]. {what failed} They are in `mcmc_history`, as its last element." |
| `check_failed` | E | *(proposed)* `opal_check()` and the functions that take `check_args`, both engines: a check failed and `stop_on_failure` is TRUE. The error has the checked object in `object` | "The {fit, mcmc} check failed, and `stop_on_failure` is TRUE. {what failed}" and for draws " The object with the draws is in this error: x <- rlang::last_error()$object" |
| `posterior_quantities` | E | *(proposed, #301)* `opal_posterior()` on the new engine: `quantities` that the table `outputs` does not have | "opal_posterior(): `quantities` must be distinct names in the column `quantity` of x$config$outputs: {names}. Not {names}. Add rows with opal_update(x, outputs = ), which keeps the draws." |
| `posterior_outputs` | E | *(proposed, #301)* `opal_derived()` on the new engine of a summary by `opal_posterior()`, when the table `outputs` was changed after it was made | "opal_derived(): '{name}' summarises the draws for another table of outputs than the model has now, or does not say for which. Make it again: x <- opal_posterior(x[, name = \"{name}\"]), with the other arguments that you gave." |
| `grid_mcmc_scenario` | M | *(proposed, #301)* `opal_grid_mcmc()` on the new engine, before each member that passed its fit check | "opal_grid_mcmc(): scenario '{name}' ({i} of {n})" |
| `grid_mcmc_failed` | W | *(proposed, #301)* `opal_grid_mcmc()`, both engines: `opal_mcmc()` of a member stopped after an earlier member was sampled; before that it is the error itself | "opal_grid_mcmc(): scenario '{name}' was not sampled: {error}" / with `stop_on_failure` *(proposed)*: "opal_grid_mcmc(): the draws of scenario '{name}' failed their check. They are kept: see summary(grid$models[[\"{name}\"]])." |
| `grid_draws_check` | E | *(proposed)* `opal_grid_draws()`, both engines: all members passed their check, and that of some is of an earlier version, without spawning biomass and depletion | "opal_grid_draws(): the draws of scenario {names} were checked by an earlier version of opal, with other limits and without spawning biomass and depletion. Check them again: grid$models <- lapply(grid$models, opal_check, scope = \"mcmc\")" |
| `grid_mcmc_fixed` | M | *(proposed, #301)* `opal_grid_mcmc()`: a member in which nothing is estimated | "opal_grid_mcmc(): nothing is estimated in the scenario '{name}', so it has no posterior and is not sampled." |
| `grid_scenario` | M | *(proposed, #301)* `opal_grid()` on the new engine, before each scenario | "opal_grid(): scenario '{name}' ({i} of {n})" |
| `grid_start` | E, M | *(proposed, #301)* `opal_grid()` on the new engine, before the first fit: `start` in `fit_args` is not for the estimates of a scenario; an error when it is for none | "opal_grid(): `start` in `fit_args` does not have the names and length of the estimates, opal_rtmb(x)$par, of {any scenario. / {names}, which cannot be fitted.}" |
| `grid_directory` | E | *(proposed, #301)* `opal_grid()`, both engines: no file can be written in `directory`; before anything is fitted, or, when it has checkpoints to resume from, before the first scenario that has none | "opal_grid(): no file can be written in `directory`, '{directory}'. Give another one." / "opal_grid(): `directory` must be NULL or the path of one directory." |
| `grid_checkpoint` | W | *(proposed, #301)* `opal_grid()`, both engines: the checkpoint of a fitted scenario could not be written | "opal_grid(): the checkpoint of scenario '{name}' could not be written in '{directory}'. Its fit is in the result, but another run will fit it again." |
| `estimability_nothing_estimated` | E | *(proposed, #301)* `check_estimability()` of a runtime without a fixed effect: every parameter is fixed or a random effect |
| `fit_object_not_rebuilt` | W | `opal_fit_object()`, and so `opal_fit_report()` and `update_opal_fit()`, once per fit: a legacy fit whose map fixes random deviations could not be rebuilt from its stored data, or the rebuilt model gives other values, so the object given to `opal_fit()` is used (#356) |
| `init_bias_adj_default` | M | `opal_check(scope = "fit")`, also as run by a fit, and once per `opal_multistart()` or `opal_grid()`: initial deviations are estimated and the data have no `init_bias_adj_a` (new engine: the configuration no `initial_bias_adjustment`, and the deviations are not random), so 0 applies (#358); not repeated when `bias_adjust_value` (9.7) has said so |
| `prior_posterior_parameters` | E | *(proposed, #312)* `plot_prior_posterior()` on the new engine: `parameters` that are not estimated or have no prior, or a model in which no estimated parameter has one. Names those that have |
| `prior_posterior_no_density` | M | *(proposed, #312)* the same: a prior that with its weight has no finite integral, so that its panel has no line |
| `prior_posterior_without` | M | *(proposed, #312)* the same without `parameters`: estimated parameters that have no panel because they have no prior; deviations, which have a distribution, are not named |
| `msy_argument` | E | *(proposed, #312)* `opal_msy()`: no fit, `draws` without `uncertainty = "mcmc"`, `u_max`, `grid_size`, an argument of the other engine, a catch method other than pulses, no catch in the period, or a selectivity of 0 at every age |
| `msy_period` | E | *(proposed, #312)* `opal_msy()` on the new engine: `period` or `biology_period` is no stretch of time, lies outside the model, or has no step of one of the seasons, which it names |
| `msy_weights` | E | *(proposed, #312)* the same: `fleet_weights` that are not numbers by fleet, or a weight for a fleet without catch in the period |
| `msy_no_catch` | M | *(proposed, #312)* the same without `fleet_weights`: fleets without catch in the period, which have no part in the mix |
| `msy_incomplete` | M | *(proposed, #312)* the same: a fleet has no catch in a season of the period for one or two years in a row, at the end of the model or between years with catch, and had catch in it before, if the fleets with such a gap had at least 2% of a year's harvest rate; or no fleet has catch at the end of the model. Names fleets, years and steps, and a period without them |
| `msy_changes` | M | *(proposed, #312)* the same: the selectivity of a fleet, or the biology, changes within the period; MSY uses the average |
| `osa_sample_below_one` | M | composition residuals on the new engine: multinomial or Dirichlet-multinomial samples with n below 1 (#300; ENGINE-SPEC R56); once per call, with their number by type and their part of the sample size |
| `osa_steps_unreadable` | W | residuals of indices and counts of a model with random effects on the new engine: the installed TMB does not print the steps of its calculation as expected, so failures cannot be seen (#300; ENGINE-SPEC R7); no such residuals are given |
| `osa_argument` | E | *(proposed, #312)* `opal_osa()`: no fit, no observations, `fleets` or `years` that the data do not have (years in a gap of the data are ignored), `method = "exact"`, or arguments that are given for the 0.2.0 engine, or a `max_hours` that is not one number above 0 |
| `osa_no_prior` | E | *(proposed, #312)* `opal_osa()` on the new engine: a random effect other than catchability has neither a distribution nor a prior with a weight, so observations have no predictive distribution. For the fast and the exact residuals. Names them |
| `osa_expected_time` | M | *(proposed, #312)* `opal_osa()` on the new engine of a model with random effects, when it expects more than 30 seconds, before the long part: the number of residuals, the expected time, and `types`, `fleets` and `years`; and before a draw of the random effects that takes as long |
| `osa_too_long` | E | *(proposed, #312)* the same when it expects more than `max_hours` (24 by default). Nothing was calculated |
| `osa_progress` | M | *(proposed, #312)* the same at most once a minute: the part that is done and the time left |
| `osa_draw` | M | *(proposed, #312)* `opal_osa()` on the new engine of a model with random effects by the default method: the residuals are those at one draw of the random effects, what they can hide, and the call for the exact ones |
| `osa_draw_unsettled` | E | *(proposed, #312)* the same when the two chains of the draw do not agree after the longer run (R-hat above 1.1, or fewer than 40 effective draws), or the most likely random effects are not found. No residuals |
| `osa_resumed` | M | *(proposed, #312)* `opal_osa(method = "one_step", directory = )` finds parts of the same calculation in the folder: how much of it |
| `osa_nothing_to_plot` | E | *(proposed, #312)* `plot_osa_residuals()`: no observation has a residual. Gives the reasons with their numbers |
| `osa_checkpoint` | W | *(proposed, #312)* the same cannot write a part; once, and the calculation goes on |
| `osa_checkpoint_damaged` | M | *(proposed, #312)* a file there is damaged or holds something else. Names it; that part is calculated again |
| `osa_blank` | W | *(proposed, #312)* `opal_osa()` on the new engine: residuals that should be there could not be calculated or are extreme outliers; their number by reason |
| `simulate_dirichlet_concentration` | M | `simulate()` on the new engine: a Dirichlet sample has a bin with n x theta x p below 0.01, from which theta is not estimated again (#300; ENGINE-SPEC R54) |
| `engine_unsupported` | E | *(proposed, #301)* a function that does not work on the new engine yet, or never will, is given an object of that engine, its runtime, a file with one (`read_opal_fit()`), or a list that holds one at any depth. `plot()`, `fitted()` and `residuals()` of an object too. The condition has `fn` and `engine`. It names `engine = "0.2.0"` as the way out when that engine can run the models given, says under the default preset that it is another model, whose results differ, and that it takes the default rows of `outputs` only where there are others, and says "if" when it is not known whether it can run them: for a runtime, which has no configuration, and for a list with more than three different configurations, of which only three are tried. The table `.opal_engine_functions` lists every exported function that takes an object |
| `no_method` | E | *(proposed, #301)* `plot()`, `fitted()` or `residuals()` of an object of the engine of 0.2.0 | "{function}(): opal does not give {what}. Use {calls}." |
| `object_steps` | E | *(proposed, #301)* `opal_fit()` of a configuration or the value of `opal_setup()`; `opal_obj()` of a configuration; any function that takes an object, of one of the two | "{function}(): this is {a configuration, the value of opal_setup()}, not {an object of opal_obj(), a data list or the value of opal_setup()}. Run {calls}, with `{cfg, setup}` what you gave." With `engine = "event_walk"` in the calls for a configuration that only the new engine can run / "This is {a configuration, the value of opal_setup()}, not an object of opal_obj(). Make one first: x <- {calls}, with `{cfg, setup}` what you gave." |
| `obj_saved_file` | E | *(proposed, #301)* a function that takes an `opal_obj` is given what `readRDS()` reads from a file of `opal_save()` | "This is the content of a file that opal_save() wrote, not the object. Read the file with opal_read(file) in place of readRDS(file)." |
| `update_configured` | E | *(proposed, #301)* `opal_update()` of an object of the new engine with `data`, `parameters`, `map`, `random`, `bounds`, `priors` or `lambdas` (ENGINE-SPEC R6). Names the verb to use for each; the condition has `argument` |
| `update_outputs_engine` | E | *(proposed, #303)* `opal_update(outputs = )` of an object of the 0.2.0 engine, which always reports its four series |
| `update_outputs_objective` | E | *(proposed, #303)* `opal_update(outputs = )` of a fit whose stored objective the model does not give at the stored estimates (`fit_objective_differs`). Nothing is changed; names the calls that make a new object and fit it |
| `fit_objective_differs` | E | building a runtime of a fit: the objective at the stored estimates differs from the stored one by more than 1e-6 of it |
| `outputs_no_se` | M | *(proposed, #303)* the reported quantities have no standard errors, by the rule of section 5.12a (a Hessian that is not positive definite or is singular, a parameter held at a bound or outside its bounds, more than 0.01 standard errors short of the optimum), after a check that ended in an error, or the Hessian or `RTMB::sdreport()` failed or gave no finite one. Says why and what to do; the values are given |
| `outputs_missing` | E | *(proposed, #303)* `opal_derived(x, "outputs")` of an object of the new engine before a fit |
| `outputs_calculated` | M | *(proposed, #301)* `opal_derived(x, "outputs")` of a fit of the new engine that does not hold them (the default table, or `check = FALSE`): they are calculated for the call; said once in a session | "opal_derived(): the reported quantities and their standard errors are not stored in this fit, so they are calculated now, and at each such call. To keep them in the object, run x <- opal_update(x, outputs = x$config$outputs). (Said once in a session.)" |
| `outputs_many_values` | M | *(proposed, #303)* more than 1000 reported values that are not of default rows: how many there are and how long their standard errors took |
| `outputs_failed` | W | *(proposed, #303)* after a fit the reported quantities could not be calculated; the fit is kept |
| `covariance_invalid` | E | *(proposed, #303)* a function needs the covariance of the estimates of a fit that has no valid one, by the same rule (the function may accept another distance from the optimum). Names the function, the reason and what to do |
| `memory_option` | E | *(proposed, #411)* building a runtime of an object of the new engine with random effects: the option `opal.save_memory` is not `TRUE` or `FALSE` | "The option `opal.save_memory` must be TRUE or FALSE." |
| `memory_estimate` | M | *(proposed, #411)* new engine, `options(opal.save_memory = FALSE)`: a fit will take more than 4 GB (three times 250 bytes for each operation of the tape and random effect); before the Hessian is taped, once in a session, and again when a model needs over 10% more than was said | "The option opal.save_memory is FALSE: with its {n} random effects a fit of this model will need about {x} GB of memory, and several starts, profiles and grids more[, since the session keeps {up to {k} built models, every built model}]. Each R process needs its own. options(opal.save_memory = TRUE) saves most of it." |
| `hessian_taping` | E | *(proposed, #411)* both engines: the Hessian of the random effects could not be taped, also not at a second try. Where memory is not saved yet, it says how: the option `opal.save_memory` on the new engine; on that of 0.2.0, whose setting is TMB's and stays the user's (decided 2026-12-31), the call of `TMB::config()`, or the new engine | "Taping the Hessian of the random effects ({names}) failed[ at the start], even when retried: {error} This is usually a lack of memory: free memory (e.g. start a new R session), use a machine with more memory, or estimate fewer random effects." and, on 0.2.0's engine, "Most of the memory can be saved. Run this before the build, and again in each new R session: TMB::config(tmbad.sparse_hessian_compress = 1, DLL = \"RTMB\") Or use the new engine, which saves it by default: opal_setup(cfg, engine = \"event_walk\"), with `cfg` the configuration of the model (opal_from_legacy() makes it from a data list)."[, when the option is off, " Set options(opal.save_memory = TRUE) for it."] |
| `inner_failed` | E | *(proposed, #301)* building a runtime: the inner optimisation of the random effects failed, at the start or at a stored optimum. Only for objects of the new engine: the 0.2.0 engine gives the same text at the start as an error without a class of opal |
| `engine_inputs_changed` | E | *(proposed, #301)* building a runtime of an object of the new engine that was made with another version of it, when this version makes other inputs of its configuration (ENGINE-SPEC section 11). Names the call that makes a new object from `x$config`; for an object with a former name of a parameter (`rdev_y`), which has not come through `opal_read()`, it names `opal_save()` and `opal_read()` instead, in every function that validates its object |
| `read_inner_failed` | E | *(proposed, #301)* `opal_read(rebuild = TRUE)` of an object of the new engine for which `inner_failed` was raised: the file is intact |
| `obj_bundled_map_unused` | M | `opal_build()` of `model = "baseline"` with a `map` or `bounds` not supplied and parameters of another layout, so `get_map()`/`get_bounds()` are used (#379); once per build: "opal_obj(): the bundled map and bounds of model = \"baseline\" are for its own parameter layout; these parameters differ ({differences}), so the {map and bounds} come from {get_map() and get_bounds()} and {n} selectivity values are estimated (bundled: 21).{ To keep the bundled map: opal_obj(data, parameters = ..., map = utils::modifyList(get_map(...), opal_baseline_map), model = \"baseline\") (with `get_parameters(data, \"baseline\")` where `parameters` was not supplied; `opal_baseline_map[intersect(...)]` where bundled blocks are absent; then `(also give your {random, phases, control, makeadfun_args, metadata, bounds} as before)` for those supplied). No call when a shared block has another size or `map` was supplied.}" |
| `makeadfun_args_duplicate` | W | `opal_read()` or the conversion of a legacy fit: the stored `makeadfun_args` name one argument of MakeADFun() twice (`r` and `ri`), so the object reads but cannot be built (#338) |
| `converged_at_bounds` | W | `opal_check(scope = "fit")`, also as run by a fit: parameters are held at their bounds, that is, the gradient points out of them (#288). Raised for a fit that fails the check too. *(proposed, #301)* For a theta of the Dirichlet-multinomial at its default upper bound (or a higher one) the advice is its own: at this bound its variance is that of a multinomial to within 0.1% and the data ask for no smaller theta, so fix it there, or use the multinomial, for these fleets on the new engine and for all of the component on that of 0.2.0; to look for an optimum further up, raise the bound, fit again and look at the profile |
| `posterior_at_bounds` | W | `opal_mcmc()`: parameters are held at their bounds at the fitted point, so their posterior is truncated (#288). *(proposed, #301)* For a theta of the Dirichlet-multinomial at its default upper bound (or a higher one) the advice is its own: at this bound its variance is that of a multinomial to within 0.1% and the data ask for no smaller theta, so fix it there, or use the multinomial, as above |
| `composition_argument` | E | `plot_composition()`, `plot_mean_size()`: `years` is not a set of finite numbers (#311), or `fishery` is not a set of fleet numbers or names (empty, missing, non-whole or out-of-range numbers included), names a fleet the model does not have or a name that is one fleet's id and another's label, or gives names for a model that was not built from a configuration (#348) |
| `catchability_argument` | E | `opal_catchability()`: `x` is not a fitted `opal_obj` |
| `catchability_no_index` | E | `opal_catchability()`: the model has no index rows |
| `plot_model_mix` | E | plots of a list of models: configured models and 0.2.0 models are mixed |
| `new_engine_only` | E | *(#311)* `get_composition_fit()`, `get_index_fit()`, `get_mean_size_fit()` and the tables of the stock: `x` is not an object of the new engine. For one of 0.2.0's engine it names `opal_report()` and the plots |
| `table_source` | E | *(proposed, #311)* `get_ssb()` and the other tables of the stock: `source` is not "fit" or "mcmc", or `draws` was given without "mcmc" |
| `trend_no_fit` | E | *(proposed, #311)* `get_recruitment_trend()` of an object without a fit |
| `plot_grid_failed` | E | *(proposed, #311)* `plot_recruitment_trend()` of a grid of which every scenario failed |
| `plot_scenarios_left_out` | M | *(proposed, #311)* `plot_recruitment_trend()` of a grid with failed scenarios, which it names |
| `plot_runtime` | E | *(#311)* the plots of a fitted model: the RTMB objective of a model of the new engine in place of its object |
| `plot_no_composition` | E | *(#311)* `plot_composition()`, `plot_mean_size()`: no sample matches the selection |
| `plot_no_catch` | E | *(#311)* `plot_catch()`, `plot_hrate()`: no fleet takes a catch in the model |
| `plot_no_cpue` | E | `plot_cpue()`: a model has no index observations used in the likelihood |
| `plot_dt_mismatch` | E | `plot_cpue()`: the models have different step lengths |
| `plot_series_mapped` | M | `plot_cpue()`: one model's series that split the year are drawn as another model's series |
| `plot_unknown_argument` | E | `plot()` of `opal_data`: an argument other than `type` and `fleets` |
| `plot_type` | E | `plot()` of `opal_data`: an unknown `type` |
| `plot_fleets` | E | `plot()` of `opal_data`: `fleets` is not a set of fleet names |
| `plot_unknown_fleet` | E | `plot()` of `opal_data`: a fleet that is not in the fleets table |
| `plot_no_data` | M | `plot()` of `opal_data`: there is nothing to plot for the type |

### 9.1 `opal_data()` and `opal_units()`

Texts as implemented (#238, #255). `rows {rows} have` reads "row 2 has"
for one row, else "rows 2, 3 and 4 have" or "rows 1, 2, 3, 4, 5 and 3 more
have" (likewise give/gives, name/names); one
condition per call, at the first failing check. Ids marked * were added
after the first draft of this section: by #238 and its reviews,
`data_units_dimension`, `data_comp_bin_units_mixed`, `data_units_missing`
and `units_argument` by #255 (named units; `data_units_missing` replaces
#238's unreleased `data_default_units` message, which defaulted to
`"weight"`), `data_seasons_noncontiguous` by #239, `data_catch_invalid` by #322, and `obj_index_q_length` and `bounds_layout` by #338.

| Id | Kind | Condition | Text |
|---|---|---|---|
| `data_unknown_argument` * | E | `...` holds an unknown or unnamed argument, or an `opal_data` is given with other tables | "opal_data(): unknown argument(s) {names}; tables are fleets, catch, indices, compositions and seasons." / "opal_data(): every table must be named (fleets, catch, indices, compositions, seasons)." / "opal_data(): give an opal_data object on its own, or the tables." |
| `data_table_planned` | E | a table opal_data does not hold | "`{table}` is not an opal_data table. {kind} data are planned for a later version (dev/DESIGN.md §7)." ({kind}: Conditional age-at-length, Age composition, Environmental covariate, Tagging, Genetic (close-kin)) |
| `data_column_type` * | E | a table is not a data frame, or a column has the wrong type | "`{table}` must be a data frame (or data.table or tibble), not {class}." / "`{table}`${column} must be {text, whole numbers, numbers}, not {class}." / "`{table}`${column} must be a plain vector, not a {class}." / "An opal_data object must be a list of the tables as data frames." |
| `data_missing_column` | E | required column absent | "`{table}` needs column(s) {columns}." |
| `data_extra_column` | E | unknown or repeated column | "`{table}` has unknown column(s) {columns}; allowed: {allowed}." / "`{table}` has column(s) {columns} more than once." |
| `data_missing_value` * | E | NA or "" in a required text or key column (fleet, index, type, bin edges, season table), or "" in `fleets$area` | "`{table}` rows {rows} have no {column}." / "`fleets` rows {rows} have no area (use NA for the only area)." |
| `data_year` | E | year missing, not whole, or outside 1-9999 | "`{table}` rows {rows} have years that are not whole numbers." / "`{table}` rows {rows} have years outside 1-9999." |
| `data_time_both` | E | `month` and `season` both set | "`{table}` rows {rows} give both a month and a season; give one, or neither for annual data." |
| `data_month_range` | E | month not a whole number in 1-12 (NaN included), in a data table or the season table | "`{table}` rows {rows} have months that are not whole numbers in 1-12." |
| `data_season_range` * | E | season not a whole number from 1 to `.Machine$integer.max` (NaN included), in a data table or the season table | "`{table}` rows {rows} have seasons that are not whole numbers from 1." |
| `data_season_unknown` | E | season not in `seasons` | "`{table}` uses season {season}, which is not in the season table." |
| `data_seasons_default` | M | seasons used, no table | "No season table given: using {n} equal seasons from January (season 1 = Jan-Mar, ...)." ("1 equal season" for one) |
| `data_seasons_uneven` | E | no table and 12 not a multiple of the largest season n (or n > 12) | "{n} seasons cannot be equal whole months; supply a season table." |
| `data_seasons_overlap` | E | month in two seasons | "Month {month} is in seasons {seasons}; each month belongs to at most one season." |
| `data_seasons_noncontiguous` * | E | a season's months are not one run of consecutive months (circularly; #239) | "Season {s} has months {months}, which are not consecutive; a season is one run of consecutive months (December, January and February count as consecutive)." |
| `data_time_overlap` * | E | within one catch fleet, index series, or composition fleet, type and sex, distinct times cover a calendar month twice (annual and monthly rows; a month inside a seasonal row; a Dec-Feb season of Y covers December of Y-1, #239) | "`{table}` rows {rows} for {key} cover the same calendar month ({Month} {year}); give each calendar month once per {key columns}." (the first month covered twice; only the overlapping rows; {key}: "fleet 'a'", "index 'cpue'", "fleet 'a', length, sexes combined") |
| `data_duplicate` | E | duplicated key | "`{table}` has {n} rows with the same {key} (first: {example})." |
| `data_fleet_type` | E | `type` not allowed | "Fleet '{fleet}' has type '{type}'; use \"fishery\" or \"survey\"." |
| `data_unknown_fleet` | E | fleet not in `fleets` | "`{table}` rows {rows} name fleet '{fleet}', which is not in `fleets`." |
| `data_survey_catch` | E | catch rows for a survey | "Fleet '{fleet}' is a survey but has catch rows; make it a fishery or remove the catch." |
| `data_catch_negative` | E | value < 0, NA or not finite | "Catch for fleet '{fleet}' is negative or missing in {years}." (one line per fleet) |
| `data_catch_invalid` * | E | `catch_obs_ysf` (the array in a data list given to `opal_obj()` or `opal_update(data = )`, not an `opal_data()` table) holds NA, NaN or an infinite value; a negative value is allowed (#322). Also raised for the data a built or stored object holds (#338). **Refusing** (they build or evaluate new values): `opal_build()` and so `opal_fit()`, `opal_mcmc()`, `opal_jitter()`, `opal_multistart()`, `opal_grid()` (which records the error per scenario: `passes = FALSE` and the message in `error`) and `opal_project()`; `opal_profile()` (once, before any point); `opal_read(rebuild = TRUE)`; for a legacy `opal_fit`, `opal_read()`, `opal_from_fit()` and `opal_save()`. **Not refusing** (inspection): `opal_read(rebuild = FALSE)`, `opal_diagnose()`, `opal_check()`, `opal_report()`, `opal_rtmb()`, `opal_osa()`, `opal_catchability()`, `opal_data_weights()`, `summary()`, the `plot_*()` functions, `project_selectivity()` (selectivity only) and `opal_update(priors = , lambdas = , control = , metadata = )` (#338) | "`catch_obs_ysf` has {n} cell(s) that are NA, NaN or infinite. {n1} NA, NaN or +Inf: fleet {f}, year {y}, season {s}, step {t}: {value}; ... and {m} more. The model cannot be evaluated with these values. {n2} -Inf: ... -Inf makes the total catch of the fleet -Inf, so the model predicts its compositions as if the fleet had no catch, although its other cells still remove their catch. Give each a finite catch, or 0 for no catch{remedy}." (first 5 cells of each group; a group is left out when empty). {remedy}: none for `opal_obj()` and `opal_update(data = )`; " (for a stored object, opal_update(x, data = ) with the corrected `catch_obs_ysf`)" for an `opal_obj`; " (for a legacy fit, where `x` is `readRDS(file)` when `opal_read(file)` found it, whose estimates belong to the invalid catch and cannot be kept, set the cells in `x$data$catch_obs_ysf`, rebuild the model unfitted, e.g. `obj <- opal_obj(x$data, x$parameters, x$map, random = x$random, bounds = x$bounds, control = x$control, makeadfun_args = x$makeadfun_args, metadata = x$provenance$metadata)`, and fit it again with opal_fit(obj))" for a legacy `opal_fit` |
| `obj_index_q_length` * | E | `opal_obj()`, or `opal_update(data = , parameters = )`, is given `parameters$log_cpue_q` of a length that is neither 1 (recycled) nor the index count, `data$n_index` or the largest CPUE index when that is higher, as the engine counts them (#338). Default parameters resolved at `opal_build()` are sized to the index count instead; a supplied `map$log_cpue_q` of another length then raises this class naming the map | "`parameters$log_cpue_q` has length {k} but `data$n_index` is {n}; give one value per index (or a single value for all)." (when the CPUE data go higher: "... but the model has {c} indices (`data$n_index` is {n}, and the CPUE data go up to index {c}); ...") |
| `bounds_layout` * | E | supplied `bounds` whose `lower` or `upper` length is not the number of estimated parameters, or `lower` or `upper` names in another order (a data frame in another order); raised when the object is built (`opal_build()` and so `opal_fit()`), not by `opal_obj()` or `opal_update()`, which need the built layout to know it (#338) | "The `bounds` have {a} lower and {b} upper values but the model has {n} estimated parameters ({names}). Give bounds for exactly these parameters, in this order (see get_bounds()); a random-effect block is not one of them." / "The `bounds` are not ordered like the estimated parameters ({names}). Give them in this order (see get_bounds())." |
| `data_length_grid` * | E | a data list given to `opal_obj()` or `opal_update()`, or held by a stored object that is built, profiled or given other parameters or by an older saved fit that is rebuilt or converted, lacks `len_lower` or `len_upper`, and the grid cannot be filled (#357): `len_bin_start`, `len_bin_width` or `n_len` is missing or not valid, or a vector that is given is not on their uniform grid. With both edges given, only `len_mid` is filled, from the edges; when the edges do not agree with each other or with `n_len`, or `n_len` is not a number of bins, the list is an error if the model reads `len_mid` (no `weight` in the list or the parameters, or a fleet with selectivity at length and no `sel_fa_external` in either), and is else left as it is (#409) | "The data list has no {vectors}, and {fields}, from which opal fills the length grid, {is/are} missing or not valid. Give ..." / "The data list has no {vectors}, and its {vectors} {is/are} not on the uniform grid of `len_bin_start`, `len_bin_width` and `n_len`, so opal cannot fill the length grid. Give ..." / "The data list has no `len_mid`, and opal cannot work it out, because ..." |
| `data_units` | E | a unit name not in the catalogue (section 3), or a model-unit name or unknown name as `bin_units` | "Units '{units}' are not allowed; use \"weight\" or \"numbers\" (the model's units) or a unit name: t, kg, lb (mass), n, 1000s (count)." / "Units '{units}' are not allowed as bin units; use cm, mm, in (lengths), t, kg, lb (weights), or NA for the model's units." |
| `data_units_dimension` * | E | a catch, fleet or index unit that is a length; a bin unit of the wrong dimension for the composition type | "`{table}` rows {rows} have units '{unit}', a {dimension}; {catch, index} units are a mass or a count." / "The {type} composition for fleet '{fleet}' in {time} has bin units '{unit}', a {dimension}; {type} bins take {units}." |
| `data_units_mixed` | E | more than one catch unit for a fleet, or `fleets` and `catch` disagree | "Fleet '{fleet}' has catch in {both a and b, or a, b and c}; use one unit per fleet." / "Fleet '{fleet}' has units \"{a}\" in `fleets` but catch in \"{b}\"; use one unit per fleet." |
| `data_units_missing` * | E | a fleet with catch rows has units in neither `catch` nor `fleets` | "No catch units given for {fleet, fleets} {names}; set `units` in `catch` or `fleets`: \"weight\" or \"numbers\" (the model's units) or a unit name: t, kg, lb (mass), n, 1000s (count)." |
| `data_index_fleet` | E | `indices.fleet` unknown | "Index '{index}' names fleet '{fleet}', which is not in `fleets`." |
| `data_index_value` | E | value <= 0, NA or not finite | "Index '{index}' has values that are zero, negative or missing in {years}." (one line per index) |
| `data_index_sd` | E | `sd_log` or `cv` not finite and positive, neither given in a row, both given (even in different rows), or a converted `sd_log` not finite and positive | "Index '{index}' needs one of `cv` or `sd_log`, positive." |
| `data_index_cv` | M | `cv` given | "Index CVs converted to SDs of log(value): sd_log = sqrt(log(1 + cv^2))." |
| `data_index_units_mixed` * | E | more than one unit in a series | "Index '{index}' has rows in {both a and b, or a, b and c}; use one unit per series." |
| `data_index_fleet_mixed` * | E | more than one fleet in a series | "Index '{index}' has rows from fleets {fleets}; use one fleet per series." |
| `data_comp_type` | E | `type` not length/weight | "Composition type '{type}' is not allowed; use \"length\" or \"weight\"." |
| `data_comp_sex` * | E | `sex` not female/male/NA | "Composition sex '{sex}' is not allowed; use \"female\", \"male\", or NA for sexes combined." |
| `data_comp_count` | E | count < 0, NA or not finite | "Composition counts must be zero or positive (fleet '{fleet}', {time})." |
| `data_comp_bin_units_mixed` * | E | more than one `bin_units` value in a sample (NA with a name included) | "The {type} composition for fleet '{fleet}' in {time} has bins in {both a and b}; use one bin unit per sample." (NA shown as "the model's units (NA)") |
| `data_comp_bins` | E | bin edges not finite, negative, or bins not contiguous and increasing in a sample | "The {type} composition for fleet '{fleet}' in {time} has bins that overlap or leave gaps." / "... has bin edges that are not finite; give the plus group a finite upper edge." / "... has negative bin edges; bin edges must be non-negative." |
| `units_argument` * | E | `opal_units(dimension)` not NULL nor one or more of the dimensions | "opal_units(): `dimension` must be NULL or one or more of \"mass\", \"count\" and \"length\"." |
| `data_comp_empty` | M | sample sums to zero | "{n} composition samples with no fish were dropped ({fleets})." ("1 composition sample with no fish was dropped" for one) |

{time} is "year 2002", "year 2002, month 3" or "year 2002, season 1",
followed by " (female)" or " (male)" for a sexed sample.

### 9.2 `opal_config()` and `biology()`

Ids marked * were added by #239, ** by #241.

| Id | Kind | Condition | Text |
|---|---|---|---|
| `config_argument` * | E | `data` not an `opal_data`; an `opal_config` given with other arguments; `biology` not made by `biology()` (#246); `length_bins` not a valid grid (#241) | "opal_config(): `data` must be an opal_data object (see opal_data()), not {class}." / "opal_config(): give an opal_config object on its own, or the data and settings." / "opal_config(): `biology` must be made by biology(), not {class}." / "opal_config(): `length_bins` must be c(start = , width = , count = ) in the model's length units: a start >= 0, a width > 0 and a whole count >= 1." |
| `config_calendar` * | E | `year_start_month`, `first_year` or `last_year` not one whole number in range, `first_year > last_year`, no data rows and no years given, or default years from the data outside 1-9999 | "opal_config(): `{name}` must be one whole number in {lower}-{upper}." / "opal_config(): first_year ({first}) is after last_year ({last})." / "opal_config(): the data have no rows; give first_year and last_year." / "opal_config(): the data reach model year {year}, outside 1-9999 (a season across the year end, or year_start_month); give first_year and last_year." |
| `config_structure` * | E | an `opal_config` given to `opal_config()` has missing, extra or reordered tables, a table with other columns or types, or `data` not as `opal_data()` stores it | "An opal_config must be a list of the tables {tables}, in this order." / "`{table}` must be a data frame with columns {column (type), ...}." / "The configuration's `data` is not an opal_data object as opal_data() stores it; rebuild it with opal_data()." |
| `config_catch_method_stage` * | M | `catch_method` `"pope"` or `"continuous"` | "catch_method \"{x}\" is not available on this engine until stage {n} ({title}); the configuration is kept and will run then (opal_setup() stops until then)." |
| `config_years_extended` * | M | `first_year` defaults to a model year before the data's earliest `year` (a catch row's months, or an observation's midpoint, reach into it) | "Model years start in {first}, before the data's first year ({year}): rows of {year} cover months of model year {first} (a season across the year end, or year_start_month)." |
| `config_years_incomplete` * | W | the first model year comes from the data and its first fishing month has no catch row, or the last one does and its last fishing month has none (#298): the catch data start or stop inside the year. Fishing months are those with catch, of any fleet, in at least half of the model years with catch, so a closed season is no gap; without such months there is no warning. Other empty months do not count. Catch rows with value 0 cover their months. One warning for both ends; none for a year given as `first_year` or `last_year`, nor in an import | "The catch covers {n} of the {12} months of model year {first} and {n} of the {12} months of model year {last}. The harvest rate of a year with catch missing is too low. Give first_year = {year} and last_year = {year} to leave them out; if nothing was caught in the other months, add catch rows with value 0." ("fishing months" when fewer than 12 count, "fishing month" when one does; the years are the nearest ones inside with catch that pass the same test, which is made again for the years that are left. When that moves an end that was complete: "... to leave every incomplete year out". Without such a pair: "Add the missing catch, or give first_year and last_year; ...") |
| `config_fleet_no_data` * | M | a fleet has no catch, index or composition rows (e.g. after empty samples were dropped) | "Fleet '{fleet}' has no catch, index or composition data; kept in the configuration." ("Fleets ... have" for several) |
| `config_catch_method_default` | M | `catch_method` not given | "Catch method: \"{method}\", the method this version of the engine runs. The default becomes \"pope\" at stage 6 and \"continuous\" at stage 10; set catch_method to keep a method." |
| `config_dt_default` | M | `dt` not given | "No step length given: using annual steps (dt = 1)." |
| `config_dt` | E | `1/dt` or `12*dt` not whole | "dt = {dt} does not divide the year into whole months; use 1, 1/2, 1/3, 1/4, 1/6 or 1/12." |
| `config_min_age` *(proposed, #360)* | E | `min_age` is not 0 or `dt` | "opal_config(): `min_age`, the age of the first age class in years, must be 0 or one step ({dt})." |
| `config_catch_method` | E | unknown method | "catch_method '{x}' is not known; use \"continuous\", \"pope\" or \"harvest_rate\"." |
| `config_preset` | E | unknown preset | "preset '{x}' is not known; use \"default\" or \"legacy\"." |
| `config_legacy_method` | M | legacy preset with another method | "The legacy preset with catch_method = \"{x}\" no longer reproduces opal 0.2.0." |
| `config_year_start` | M | `year_start_month != 1` | "Model years run from {month1} to {month2} and are named by the calendar year they end in; {n} observations moved to the next model year." ({n}: index rows and composition samples whose midpoint lies in a model year other than the one it has when years start in January) |
| `config_outside_calendar` | W | data outside `first_year`-`last_year` | "{n} rows of `{table}` fall outside model years {first}-{last} and are not used." (one line per table; "1 row ... falls ... is"), and for catch rows partly outside: "{n} rows of `catch` fall partly outside model years {first}-{last}; only the months inside are used." |
| `config_catch_split` | M | a catch row's months span more than one step (section 4.3) | "Catch of {fleets} is reported for periods that span more than one step; split across the steps by month share. Edit the catch shares in `timing` to change this." |
| `config_catch_pulse_month` | M | finer catch, one pulse (from stage 6; not raised while catch is at `f = 0`) | "Catch of {fleets} is reported by month; one pulse per step at the catch-weighted month. Use timing() for one pulse per month." |
| `config_catch_spread` | W | spread rule (section 4.3; from stage 6) | "One catch pulse summarises widely spread catch for {fleets} in {n} steps (spread SD > {x} of a step); consider monthly pulses or piecewise-constant F." |
| `config_biology_missing` | E | a required input of `biology()` absent (#246) | "biology(): a new stock needs {inputs}; give them." |
| `config_biology` | E | a `biology()` input of the wrong type, length or range; cessation reference ages not ages of age classes; `c(Linf, k, t0)` giving a length <= 0 at the first age class | "biology(): `{argument}` must be {rule}." *(proposed, #301)* with "; `{name}` is not one of these names (upper and lower case count)" for a wrong name in `growth`, `length_weight` or `maturity` |
| `config_biology_default` | M | a rule fills a biological value not given (#246): `n_age` from M, the length grid from growth, the growth SDs, the cessation start, fecundity as weight, sex ratio 1 | "Defaults from the biological inputs: {list of value (rule)}." |
| `config_default_priors` | M | the default preset gives rows 0.2.0's priors (#246) | "Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): {parameter type SD, ...}. Change them with priors()." (the selectivity entry reads "selectivity normal SD 2 grid SDs (locations), lognormal SD 2 of the log (widths, shapes; 1 for the double normal's widths), logitnormal SD 2 on the logit (probabilities)") |
| `config_default_likelihood` | M | the default preset writes the Dirichlet-multinomial for compositions (#246) | "Compositions: Dirichlet-multinomial for {fleets}, with the dispersion (theta) estimated per fleet from 1, so each fleet's samples are weighted by the data (effective n = n (1 + theta) / (n + theta)). After a fit, opal_data_weights() shows each data set's weight; weights(distribution = \"multinomial\") restores the multinomial." |
| `config_b0_not_derived` | M | `biology` given, but the catch rule cannot set B0: no positive catch in the model years, or spawning output or biomass per recruit not positive (#246) | "B0 is not derived from the data: {reason}. It starts at 1; set it with parameter_values(cfg, \"B0\", init = )." |
| `weights_fit` | E | `opal_data_weights()` given something other than a fitted model, or a fit whose weighted terms do not sum to its objective or are not finite (#246) | "opal_data_weights(): `fit` must be a fitted model from opal_fit()." / "opal_data_weights(): the weighted terms sum to {total}, not the objective {objective}; the diagnostic does not know every term of this model." / "opal_data_weights(): the objective or its weighted terms are not finite at the fitted values (objective {objective}, terms {total})." / "opal_data_weights(): `cfg` must be an opal_config object." *(proposed, #301)* |
| `config_default_derived` | M | each data-derived default (#246: selectivity starts, B0; the length grid, #241) | "Defaults derived from the data: {list of value (rule)}." Length grid: "Defaults derived from the data: length bins from {start} {units} (the smallest lower edge / the grid point below the smallest lower edge, {low} / the grid point below the smallest lower edge, {low}, would be negative), width {width} {units} (the bins of every length sample's most common width fall on it / see the message on bin widths), {count} bins (to {end} {units}, the largest upper edge / the grid point above the largest upper edge, {top})." then, when some samples are off the grid, " {n} of {N} length samples have edges off this grid; opal_setup() rebins them (composition_require_aligned = FALSE)." |
| `catchability_start_unknown` *(proposed, #302)* | M | `form()` or `opal_config()` under `catchability_unit = "uncentred"` cannot calculate the start: the model is not complete, or no observation uses the version (section 5.12) | "Catchability of {versions} starts at 1, with bounds of 0.001 and 1000: its level is that of the index over the unfished stock at the starting values, {and no observation uses it / which cannot be calculated: {reason}}. When the model is complete, calculate it with cfg <- form(cfg, \"catchability\", \"{index}\", \"estimated\")." (the last sentence only where the model could not be calculated) |
| `config_bins_no_common_width` ** | M | the length samples' most common bin widths have no common grid (section 5.2): different widths, or one width on different offsets | "The length compositions have no common bin width (most common widths {widths} {units}); the default grid uses the narrowest, {width} {units}, on the bins of '{fleet}' in {time}. Samples off this grid are rebinned in setup; give opal_config(length_bins = ) to choose the grid." / "The length compositions' bins of width {width} {units} lie on different grids (different offsets); the default grid follows the bins of '{fleet}' in {time}. Samples off this grid are rebinned in setup; give opal_config(length_bins = ) to choose the grid." |

### 9.3 Verbs

Texts as implemented (#244). Every verb also checks its first argument
(`verb_value`: "{verb}(): `cfg` must be an opal_config object (see
opal_config()), not {class}.").

| Id | Kind | Condition | Text |
|---|---|---|---|
| `verb_unknown_target` | E | target not a fleet, fishery, index, pool, partition group or area | "{verb}(): '{target}' is not a {kind}; known: {names}." |
| `verb_unknown_quantity` | E | quantity not a varying quantity of section 7.2 | "{verb}(): '{quantity}' is not a varying quantity; known: {names}." |
| `verb_unknown_parameter` | E | parameter name not in the parameters table | "{verb}(): no parameter '{parameter}' in the parameters table. {advice} opal_parameter_names() has all names." *(proposed, #301)* The advice: "'{parameter}' is the engine's name of '{name}', here in its own unit." / the same with ", which this configuration does not have." / "It is a slot of selectivity: use \"selectivity\" with slot = \"{slot}\"." / "Use '{name}'." (a common short name, such as `h`) / "The nearest name is '{name}'." / "There are {names}." |
| `verb_unknown_setting` | E | setting name not in section 5.2 | "setting(): '{name}' is not a setting; known: {names}." |
| `verb_no_rows` | E | `priors()`/`parameter_values()` keys match no row; `vary()`, `process_error()` on a target or quantity with no version; `weights()` with no rows to change | "{verb}(): no rows of parameter '{parameter}' match {criteria}." *(proposed, #301)* with "Use version = {names} in place of `target`.", the reverse, or "It has the versions {names}." / "vary(): no {quantity} version applies to '{target}'; add one with form()." / "process_error(): {quantity} has no versions; add one with form() or with opal_config(biology = biology(...))." / "weights(): `likelihood` has no {component} rows for group '{group}'; name the targets." |
| `verb_fraction` | E | fraction outside range | "timing(): fraction must be in [0, 1); got {f}." (spawning, movement, settlement: "[0, 1] (1: the step boundary after ageing)") / "timing(): fraction_end must be above fraction and at most 1; got {end} after {f}." |
| `verb_share` | E | shares do not sum to 1 | "{verb}(): shares for {target} sum to {sum}, not 1." |
| `verb_by` | E | `by` not an opal_by | "vary(): `by` must be by_blocks(), by_seasons(), by_devs(), by_mirror() or by_partitions()." |
| `verb_mirror_self` | E | mirror of itself or a chain loop | "by_mirror(): '{target}' cannot mirror '{of}' (circular)." |
| `verb_option` | E | unknown option name | "{verb}(): '{value}' is not a {option}; use {names}." |
| `verb_value` | E | an argument of the wrong type, length or range (e.g. `slot` and `index` both given, a `slot` name not in the form of a matched version (section 5.12a), `lambda < 0`, a composition option on an index, a version name that exists, `by_blocks()`/`by_seasons()`/`by_partitions()` on a target with several or shared versions, `partition()` levels whose joined names collide) | "{verb}(): `{argument}` must be {rule}." |
| `verb_setting_read_only` | E | `setting()` on a calendar, age or grid setting, or `preset`, that has a row; on `config_format` always ("setting(): 'config_format' records the format the configuration's tables were written in ({n} in this version of opal); it is not changed by hand.") | "setting(): '{name}' is fixed once it is set (the calendar, ages and grids set the per-step, per-age and per-bin rows); {remedy}." ({remedy}: "rebuild the configuration with opal_config(dt = )"; "min_age follows dt; ..."; "n_age is written by opal_config(biology = ); rebuild the configuration to change it"; "the weight grid is written by the legacy preset (opal_from_legacy(), from #242); ...") |
| `verb_catchability_unit` *(proposed, #302)* | M, E | `setting(cfg, "catchability_unit", )` converted the catchability rows (section 5.12); an error when the model cannot be calculated at its starting values, or the catches leave less than 1% of the unfished stock there for a value that is not a default start | "setting(): catchability is now the index over the vulnerable stock (\"uncentred\"): {version} {q} (was {old}). Bounds and the centres of priors are converted with it, and stay when the start of B0 changes." then, where it is so, "The default prior has an SD of {sd} in this unit.", "The prior of {versions} has another centre than the default one and keeps its SD; the default one here has {sd}.", "{versions} stands for several series, each with a mean of its own, so the model changes: \"centred\" lets their levels differ, \"uncentred\" does not." and "Not converted, because no observation uses it: {versions}." / "setting(): catchability is converted to \"{unit}\" at the starting values of the model, which cannot be calculated: {reason} Change catchability_unit when the model is complete." / "... there the catches leave almost nothing of the stock that {versions} stands for ({share} of the unfished one). Give a higher start of B0 first, with parameter_values(cfg, \"B0\", init = )." |
| `verb_catchability_fixed` *(proposed, #302)* | E | the same with a fixed catchability that observations use | "setting(): catchability of {versions} is fixed, and a fixed value cannot be converted to \"{unit}\": the size of the stock at the starting values would decide it. Estimate it before the change: cfg <- parameter_values(cfg, \"catchability\", version = {versions}, estimate = TRUE); cfg <- setting(cfg, \"catchability_unit\", \"{unit}\"). To fix it again, give a value in the new unit with parameter_values(), as `init` with estimate = FALSE." |
| `verb_form_shared` | M | `form()` on a target that uses several versions or shares one; or a shared, active other selectivity component | "form(): {quantity} of '{target}' uses versions {versions}, also used by {targets}; the change applies to each." / "form(): {quantity} version '{version}' of '{target}' is also used by {targets}; '{target}' gets its own version '{own}' with form \"none\" and they keep '{version}'." |
| `verb_form_reset` | M | `form()` with the form a version already has, when the version has rows to reset (selectivity and catchability: any rows; growth and growth variability: the form's own rows); or a change of form that removes rows without a default (`growth_k_multiplier`, which only von Bertalanffy growth uses) | "form(): {quantity} version '{version}' already has form \"{form}\"; its parameter rows are reset to the form's defaults." (selectivity, catchability) / "form(): {quantity} version '{version}' already has form \"{form}\"; its rows of {parameters} are reset to their defaults; {parameters}, without a default, are kept." (growth, growth variability; option rows) / "...; its rows are kept, because '{option}' has no default." (a form whose number of values such an option sets) / "form(): growth version '{version}' now has form \"{form}\", which does not use {parameters}; their rows are removed." |
| `verb_form_values` | M | `form()` cannot derive a parameter the new form needs (no rows to derive it from; a fixed selectivity without `n_age` or a length grid; a parametric selectivity whose natural units need a grid with at least two length bins or `n_age`, section 5.12a) | "form(): {quantity} version '{version}' (form \"{form}\") needs {parameters}; add them as rows of `parameters` (or give the biological inputs with opal_config(biology = biology(...)))." / "form(): selectivity version '{version}' needs the {length bins / age classes} to convert natural units; give them with {opal_config(length_bins = ) / biology(n_age = )}." |
| `verb_phase_table` | M | `parameter_values(phase = )` while `phases` has rows (it replaces the `phase` column, section 5.14; #242's import writes it for explicit 0.2.0 phases) | "parameter_values(): `phase` written, but `cfg$phases` has rows and replaces the phase column; edit `cfg$phases` (or empty it) for the phases to change." |
| `verb_random_fixed` | M | *(proposed, #301)* `parameter_values(random = TRUE)` of rows of which none is estimated | "parameter_values(): '{parameter}' is not estimated, so random = TRUE has no effect yet. Add estimate = TRUE to make it a random effect." |
| `verb_random_prior` | M | *(proposed, #301)* `parameter_values(random = TRUE)` of estimated rows of a parameter that is not a deviation | "parameter_values(): '{parameter}' is not a deviation. As a random effect it is integrated out, with its prior as its density, and is no longer one of the estimates. That is another model, and it needs a prior. To estimate '{parameter}' as usual, use estimate = TRUE and random = FALSE." / for catchability "parameter_values(): catchability will be integrated out, with a flat prior on its logarithm where it has no prior, and is no longer one of the estimates. For an estimate use random = FALSE." |
| `verb_bias_adjustment` | M | `parameter_values()` or `init_from()` changed a bias adjustment with the deviations (section 6.2; #379); once per call | "parameter_values(): set the bias adjustment of {n} {recruitment\|initial-age} deviation(s) to 0: fixed at 0, they have no variance to correct for. To set another value: cfg <- parameter_values(cfg, \"{parameter}\", init = 1, index = {index})." / "... to 1: now estimated (0 is for deviations fixed at 0). ... init = 0, ..." / "... to 1: now fixed at another value than 0. ..." (joined by "; and ") / "init_from(): took the bias adjustment of {n} {recruitment\\|initial-age} deviation(s) from the fit: they are fixed, and a value belongs with its adjustment." (fitted object) / "init_from(): set the bias adjustment of {n} ... deviation(s) to 1: they were fixed at 0 and now have another value{; and of {n} ... to 0: they are now fixed at 0}. A parameter list has no bias adjustment; ..." (list) |
| `verb_prior_moved` | M | `parameter_values(init = )` moved a default prior (section 6.2; #379); once per call; selectivity rows are named by slot, and slots the form does not read are not named | "parameter_values(): default prior(s) of {rows} moved with the new start (see ?parameter_values)." The default prior is now centred on the new starting value. The condition's `restore` holds the call that centres the first of the rows on its old value: cfg <- priors(cfg, \"{parameter}\", {keys}, prior = \"{type}\", par1 = {old}, par2 = {sd}) |

`setting()` changing `catch_method` to `"pope"` or `"continuous"` also
issues `config_catch_method_stage` (section 9.2).

### 9.4 `opal_setup()`: validation

| Id | Kind | Condition | Text |
|---|---|---|---|
| `setup_reference` | E | a table names an unknown fleet, index, pool, group, version, step or parameter; a `spawning` pool with no `recruitment` row, no `spawning` rows, a name column NA or "" (`partition_groups$group`, `spawning$pool`, `recruitment$pool`, `versions$version`), or a target on a population quantity (#241); a `parameters` row with a `version` for a quantity that has no versions, or without the fleet or index its parameter needs (`initial_f`, `length_comp_theta`, `weight_comp_theta`, `catch_sd`, `initial_catch` and the index terms), one problem for each parameter; `catch`, `index` or `composition` rows of `timing` without a target, one problem for each process, and not a second time as a missing time (#427) | "`{table}` row {key} refers to {kind} '{name}', which does not exist." / "`spawning` pool '{pool}' has no `recruitment` row; its recruits would not settle. Add a recruitment row for it." / "`{table}` row {key} has no {column} (NA or \"\")." / "`spawning` has no rows; the model needs at least one spawning pool." / "`version_map` row {key} gives target '{target}' for {quantity}, a population quantity; its target must be NA." / "`parameters` gives {n} rows of '{parameter}' a version (first: {row}), but it has no versions; `version` must be NA[, not \"\"]. Remove these rows if they are a second copy." / "`parameters` has {n} rows of '{parameter}' without a target (first: {row}); it takes one row for each {fleet\|index}, named in `target`.[ Name the fleet, or remove every such row with {call} and run opal_setup() again.]" (the bracket for the two theta parameters) / "`timing` has {n} {row\|rows} of {process} without a target (first: {row}); name the {index\|fleet} in `target`, or remove the {row\|rows}." |
| `setup_integer_code` | E | integer in an option column | "`{table}`${column} takes a name ({names}), not the integer code {code}." |
| `setup_argument` * | E | `opal_setup()` given something other than an `opal_config`, or an `engine` that is not one of the two names in full *(proposed, #301)*; `opal_obj()` given `parameters`, `map`, `random`, `bounds`, `model` or `phases` with an `opal_setup` | "opal_setup(): `cfg` must be an opal_config object (see opal_config()), not {class}." / "opal_setup(): `engine` must be \"0.2.0\" or \"event_walk\"." / "opal_obj(): {arguments} come from the configuration when `data` is an opal_setup object; change them in the configuration (e.g. parameter_values()) and run opal_setup() again." |
| `setup_errors` * | E | the errors of one check phase, collected (section 9 intro) | "opal_setup() found {n} problems ({phase} checks):\n* {text}\n* ..." |
| `setup_bias_adjustment_fixed` | M | *(new engine: legacy preset only, #361)* recruitment or initial-age deviations fixed at 0 (`estimate` FALSE, `init` 0) with a bias adjustment other than 0 (an absent recruitment adjustment is 1, an absent initial one 0), from a direct edit, an import or an earlier version; said, not changed (#379); once per setup | "{n} {recruitment\|initial-age} deviation(s) [and ...] are fixed at 0 with a bias adjustment other than 0, which multiplies those numbers by exp(-b sigma_R^2 / 2)[, {up to }{n% or less than 1%} {lower\|higher} at sigma_R = {sigma_r}], although they have no variance to correct for. For none, run cfg <- parameter_values(cfg, \"{parameter}\", init = 0, index = {index})[; ...]." Without `recruitment_bias_adjustment` rows the call is parameter_values(cfg, \"recruitment_deviation\", estimate = FALSE, ...), which adds them; where only some rows are missing, they are named to be added |
| `setup_bias_adjustment_unused` | M | *(proposed, #361)* new engine: `recruitment_bias_adjustment` or `initial_bias_adjustment` rows with a value that the model does not take: of random deviations, which have the full adjustment (`dev/ENGINE-SPEC.md` R35), or of deviations fixed at 0; once per setup | "The {recruitment\|initial-age} deviations are random effects and have a bias adjustment of {b}; the `{parameter}` in the configuration (mean {b}), such as a ramp, is for a penalised fit[. Unfished biomass (B0) is then higher than with the ramp]." / "{n} {recruitment\|initial-age} deviation(s) are fixed at 0 and have no bias adjustment; the `{parameter}` of these in the configuration (mean {b}) has no effect." |
| `setup_deviation_prior` | E | *(decided 2027-01-01, #361)* new engine, both presets: random deviations with a prior that counts, and an estimated `sigma_r` | "{The }{recruitment\|initial-age} deviations have a prior of their own and `sigma_r` is estimated: two scales for one density, and a bias adjustment that is right at one `sigma_r` only. Fix `sigma_r`, cfg <- parameter_values(cfg, \"sigma_r\", estimate = FALSE), or take the prior off, cfg <- priors(cfg, \"{parameter}\", prior = \"none\")[; cfg <- weights(cfg, \"{component}\", lambda = 1)]." The last call where the deviations have a weight of 0 |
| `setup_deviation_weight` | M | *(proposed, #361)* new engine, default preset: a weight (lambda) other than 0 and 1 on estimated recruitment or initial-age deviations; one per block | "The weight (lambda) of {lambda} on the {recruitment\|initial-age} deviations is the same as `sigma_r` = {sd} for them ({sigma_r} / sqrt({lambda})). The bias adjustment {follows it / of opal_bias_adjust() follows it, and values in the configuration are used as they are}. [To set the standard deviation itself, use parameter_values(cfg, \"sigma_r\", init = {sd}) with a weight of 1.]" The last sentence where all estimated deviations have that weight |
| `setup_deviation_weight_zero` | E | *(decided 2026-12-31, #361)* new engine, default preset: random deviations with a weight of 0 and without a normal prior of their own *(the exception proposed, #361)* | "The {recruitment\|initial-age} deviations have a weight (lambda) of 0 and no normal prior of their own, so they have no density to integrate or sample them with. Give them one, cfg <- weights(cfg, \"{recruitment\|initial_recruitment}\", lambda = 1), and set sigma_r as large as the deviations may vary." |
| `setup_config_format` * | E | `config_format` above the package's (reservation R1) | "This configuration's tables are in format {n}, written by a newer version of opal; this version reads format {m}. Update opal to use it." |
| `setup_config_migrated` *(proposed, #302)* | M | `config_format` is 2 (section 5.2) | "This configuration was written by an earlier version of opal, in format 2. It is read as format 3 with catchability_unit = \"centred\", so its model does not change. For catchability as the index over the vulnerable stock, which needs engine = \"event_walk\": cfg <- setting(cfg, \"catchability_unit\", \"uncentred\")." |
| `setup_option` | E | unknown string in an option column (direct edit); "" in `partitions` area, morph or natal origin, NA in `outputs` flags (#241); `timing$process` too, NA included (#316) | "`{table}`${column} is '{value}'; use {names}." ({names}: "a", "b" or "c") / "`partitions`${column} is \"\" for partition '{partition}'; use a name, or NA when the partition is not split by {column}." / "`outputs`${column} is NA for '{quantity}'; use TRUE or FALSE." |
| `setup_setting` | E | unknown `settings.setting`, or a value of the wrong type or range; `growth_plus_group = "ss3_approximation"` with Richards or cessation growth (#298) | "Setting '{setting}' {problem}; see the settings table in dev/CONFIG-SPEC.md." / "Growth version '{version}' (form \"{form}\") cannot use growth_plus_group = \"ss3_approximation\": the approximation is defined for von Bertalanffy growth only. Set growth_plus_group to \"none\"." |
| `setup_length_grid_missing` | E | something that the model uses is at length and there are no length bins (#298; section 5.2). Not given when `setup_selectivity_no_grid` is | "The model has no length bins, but {items} need(s) them. Give them with opal_config(length_bins = c(start = , width = , count = )), or give these inputs at age." ({items}: "the {length / weight} compositions of {fleets}", "weight from the length-weight relationship", "the selectivity at length of {fleets}", "the {quantity} vector at length") |
| `setup_new_engine_only` | M | the 0.2.0 engine cannot run a configuration that the new engine will (#298). `opal_setup()` accepts it, with `inputs` NULL. Only with `engine = "0.2.0"` *(proposed, #301)*; goes, with the line in `print()`, with that engine (#309) | "opal_setup() accepts this configuration, but the engine of opal 0.2.0 cannot build it: {reasons}. It needs the new engine: opal_setup(cfg, engine = \"event_walk\")." ({reasons}: "it has no length bins" / "biology vectors at length ({quantities}) on a length grid with as many bins as there are age classes ({n})" / "the setting length_grid_tails = \"accumulate\"" (#304) / "the setting deviations = \"per_year\" of recruitment()" (#361) / "weight compositions without the settings weight_bin_start, weight_bin_width and weight_bin_count", default preset only) |
| `setup_inputs_unavailable` | E | `opal_obj()` is given the setup of such a configuration (#298). Goes with #309 | "opal_obj(): the engine of opal 0.2.0 cannot build this configuration: {reasons}. Set it up for the new engine: opal_setup(cfg, engine = \"event_walk\")." |
| `setup_transform` | E | `transform` other than the parameter's (section 5.12) | "Parameter '{parameter}' (slot '{slot}' of version '{version}' for selectivity) is estimated on the {expected} scale in this version; transform '{value}' is not available." |
| `setup_selectivity_value` | E | a selectivity natural value without a slot (section 5.12a): a width, offset or shape `<= 0`, a probability outside (0, 1); a double normal `peak` within `1e-6 ascending_width` of the smallest grid value or `peak2` within `1e-6 descending_width` of the largest | "Selectivity '{slot}' of '{version}' is {value}{ unit}; it must be {requirement}." (the unit is omitted when the slot has none; on a logit slot a value of 0 or 1 adds "use 1e-4 or 0.999, or the logistic form"; at the double normal's grid-edge singularities: "move the peak off the grid edge or narrow the limb") |
| `setup_selectivity_no_grid` | E | a selectivity quantity whose versions have rows (or need them) and no grid for the conversion: fewer than two model length bins, or `selectivity_age` without `n_age` and `min_age` (section 5.12a); reported once per quantity, naming its versions | "Selectivity {version 'a' needs / versions 'a' and 'b' need} {at least two model length bins / the age classes} to convert natural units; give them with opal_config(length_bins = ) or biology(n_age = )." |
| `setup_selectivity_length_partitions` | M | a fleet whose `selectivity_length` versions differ between partitions of its area (section 5.6; from stage 11a, because `stage_sex` and `stage_morph` stop before it) | "Fleet '{fleet}' has different selectivity at length for {groups}. The default is one curve at length for all fish in its area; sexes or morphs then differ at age through their growth." |
| `setup_selectivity_plateau` | M | a double normal `peak` at or above `0.99 xmax - bin width` | "peak of '{version}' is {value} {unit}, at or above {limit} {unit}: plateau_fraction has no plateau meaning there; peak2 is {peak2} {unit}." |
| `setup_selectivity_implausible_width` | M | an estimated selectivity width the grid cannot inform: logistic or Richards ascending `L95` above the largest grid value; double normal `ascending_width` or `descending_width`, or Richards `descending_l05_minus_l50` or `descending_offset`, above the grid span (section 5.12a); for `init` at setup, once per setup (not repeated by `opal_estimates()` or plots, #347) | "{slot} of '{version}' is {value} {unit}: {L95 of {x} {unit} lies above the largest grid value, {xmax} {unit} / the width exceeds the grid span, {span} {unit}}; {the curve never reaches 95% within the grid (L95 cases) / the curve is nearly flat / still rising over the grid}. Check the value, or set bounds on it." |
| `config_selectivity_clamped` | M | `init_from()` or the adapter met slots beyond the range their natural unit can express (logit rows `p < -700` or `p > 15`, log rows `p < -700` or `p > 30`, e.g. a sentinel of `-999`) | "{n} selectivity {slots of / slot of} {versions} {lie / lies} beyond the range {their / its} natural unit can express and {were / was} set to its limit{; the legacy record keeps the exact values (opal_from_legacy() only)}{ For {k} of them the prior is not centred on the sentinel, so once the tables are recomputed (any edit of the configuration) the objective changes by {size}.}" |
| `setup_selectivity_outside_grid` | M | `l50`, `peak` or `ascending_l50` outside the model grid | "{slot} of '{version}' is {value} {unit}, outside the range of the model grid's bin midpoints ({lo}-{hi} {unit}); {the curve is monotone over the grid (logistic) / the curve has one limb over the grid (two-limb forms)}." |
| `setup_selectivity_grid` | E | a double normal version whose grid is not equally spaced | "Selectivity version '{version}' (double normal) needs equally spaced {length bins / ages}; the grid has widths {min}-{max} {unit}. Use a logistic or double Richards form, or an equally spaced grid." |
| `setup_config_format` (selectivity) | E | `config_format` below the package's (format 1 stored selectivity in engine slots) | "This configuration's tables are in format {n}, written by an older version of opal (selectivity was stored in engine slots); rebuild it with opal_config(), then init_from() a fit if needed." |
| `setup_calendar` | E | `calendar` edited so it no longer matches the settings | "The calendar does not match first_year, last_year, dt and year_start_month; change those settings instead of the calendar." |
| `setup_no_version` | E | quantity has no version for a target and step (always checked for selectivity per fleet, catchability per index and stock-recruit per pool, even with no `versions` rows; biology quantities once they have versions; #241; `length_weight` also with a `weight` version when the data have weight compositions, with or without `weight_bin_*` settings, #298) | "No {quantity} version applies to '{target}' in {years}; add a version_map row." |
| `setup_timing_missing` | E | event without a fraction (spawning: a pool with neither a `step = NA` row nor rows for every step; #241); an index or composition observation inside the calendar without its `timing` row, or whose row has no step | "No timing for {process} of '{target}' in {years}." |
| `setup_composition_samples` | E | two or more composition samples of one fleet, type and sex fall in one step (0.2.0 takes one per fleet and step; #347); one problem per fleet and type; samples of different sexes are the stage message's | "Fleet '{fleet}' has several {type} composition samples in {step {step}\|{n} steps: {steps}}. For example step {step} (model year {year}, step {k} of {m}) has {n}: {times}. The model takes one sample per fleet and step: combine them into one sample (for example, sum the counts by bin; this changes the weighting), or keep one." |
| `setup_dm_integerization` | M | *(proposed, #301)* with `engine = "event_walk"` only under the legacy preset, because the default preset does not round there; with `engine = "0.2.0"` under every preset: a Dirichlet-multinomial composition component with samples (`n_lf`/`n_wf` > 0) where rounding to whole counts matters for a fitted fleet: at least a quarter of the fleet's samples that are not left out lose more than 5% of their fish to rounding (the fish in bins that hold fish before it and none after it; exactly 5% does not count, tolerance 1e-8), or a sample's effective size rounds to 0 (left out; a fleet whose samples are all left out is named for that alone). The bins are those the likelihood reads (with tails pooled; the data's bins for non-native schemes), and `addtocomp` is taken out at the value the data list states, taken to be the one added (1e-8 where the list has none). One per component, also from a direct `prep_lf_data()`/`prep_wf_data()` call, for the switch given in the call and not for one changed in the data list afterwards (#369; multinomial and Dirichlet models never print it) | "{LF\|WF} Dirichlet-multinomial rounding: counts are rounded to whole numbers. [Where bins that hold fish round to 0, the fitted distribution can be too narrow.] [Samples whose size rounds to 0 are left out of the fit.] Affected (median sample size[; samples that lose more than 5% of their fish, their median loss]): {fleet} ({n}[; {s}%, {p}%][; {k} of {N} samples left out]), ....", then "Ways out:" as a list: (1) "use the number of fish measured as the sample size[ (first, if sizes were scaled or capped before the import, make each sample's counts in cfg$data$compositions sum to it)][, and estimate theta][ (run both | run all, in order[: one alone does not help])]" (the bracket on the import for every imported configuration; "one alone does not help" where one call changes sizes and another frees theta), followed by the calls that change something, each on its line, run in order: [`cfg <- weights(cfg, "{type}_composition", n_cap = NA)` for all fleets, where the fitted fleets' cap (one per component) holds a size of a named fleet below the fish measured, and for an import with a cap in its table;] [`cfg <- weights(cfg, "{type}_composition", target = {fleets}, distribution = "dirichlet_multinomial", var_adjust = 1)`, where a named fleet has `var_adjust` other than 1 (a fleet without its theta row is stopped before, `setup_dispersion_missing`);] [`cfg <- parameter_values(cfg, "{type}_comp_theta", target = {fleets}, estimate = TRUE)`, where a named fleet's theta is not estimated (fixed by the map); the targets include every fleet sharing its theta, which a comment says]; (2) "combine {type} bins of the composition data (can help[, but no cure where var_adjust or a cap has scaled the sizes down])" where a fleet is named for the fish its samples lose ("can", as the counts may have been scaled down before opal got them); (3) "or use the multinomial[, which var_adjust is meant for]:" `cfg <- weights(cfg, "{type}_composition", distribution = "multinomial")`. A direct call names fisheries by number, gives its own arguments in place of the calls, and says to estimate log_lf_tau / log_wf_tau only for fitted fisheries with samples (NA in the map for the others); its (2) says for weights "with wf_upper_edge the upper edge of the last bin" after "the composition data", because `prep_wf_data()` otherwise takes that bin to be `wt_bin_width` wide; its (3) ends with "{lf\|wf}_switch = "multinomial", with log_{lf\|wf}_tau fixed in the map (NA)". No message where the prepared fields are missing or do not fit together |
| `setup_truncate_tails` | W | `tails = "truncate"` and a fitted fleet has used samples with counts outside its `min_size`/`max_size` that are pooled into the end bins (samples on the model's grid; those on bins of their own are not pooled). One per component, also from a direct `prep_lf_data()`/`prep_wf_data()` call. The share is the counts outside divided by all counts of the fleet's used samples, as given (before `n_cap`, `var_adjust` and `add_to_comp`). For an import the counts are those of its tables (sizes capped before the import stay capped), whether its stored fields are used or prepared again. A prepared data list given straight to `opal_obj()` is not checked (#380). *(proposed, #301)* With `engine = "event_walk"` the same under the legacy preset, which keeps this rule; not under the default preset, which leaves these fish out on both sides | "{Length\|Weight} compositions with tails = "truncate": the data hold fish outside the size range set by {min_size\|max_size\|min_size and max_size}. They are added to the nearest end bin in the data but left out of the prediction, which can bias the fit, biomass included. Share of fish outside the range: {fleet} ({s}%), .... Ways out:" as a list: (1) "add these fish to the end bins of the prediction too (the default):" `cfg <- weights(cfg, "{type}_composition", tails = "accumulate")` (with the comment "for all fleets" when the component has several fitted fleets); (2) "or leave these fish out of the data: set their counts to 0 in cfg$data$compositions, so that the sample size is that of the fish inside the range, then run" `cfg$data <- opal_data(cfg$data)` (with the comment "drops samples with no fish left"). A share that rounds to 0.0% is "<0.1%". A direct call names fisheries by number and gives its own arguments (`lf_minbin`, `lf_maxbin`, `lf_tails = "accumulate"`, or `wf_*`), and its second way out ends at "inside the range", without cfg$data (the preparation drops samples with no fish) |
| `setup_catch_shares` | E | catch shares do not sum to 1 | "Catch shares of '{fleet}' sum to {sum} in {years}, not 1." |
| `setup_fraction` | E | fraction outside range, or `f = 1` for a process that cannot use it; a catch, index or composition fraction in [0, 1) and an interval end finite, above its start and at most 1 are checked before the stage that runs them | "{process} of '{target}' has fraction {f}; use [0, 1){one}." |
| `setup_parameter_value` | E | `init` outside bounds, NA, or wrong length for its quantity; a single-value parameter with an element other than 1; a required series or input with no rows (recruitment deviations, index observation terms); natural mortality at the terminal age not positive, or at any age below 0 or not finite (from the curve at the starting values, whatever the form); spawning output that is 0 at every age (from #301 on); equal growth reference ages, or the first after the second (#360), which only an import with growth variability `"cv"` may have; `length_weight_a` or `length_weight_b` of 0 or below (#427); a zero Richards exponent; `growth_k_multiplier` rows on a growth form other than `"von_bertalanffy"`; an option row of a form estimated or random; a growth reference age that is not the age of an age class, for cessation growth and for von Bertalanffy growth with K multipliers; a biology vector of more than one row whose version has no `basis` (#298) | "Parameter '{parameter}' ({version}{target}, element {index}) is {problem}." / "Growth version '{version}' has K multipliers and growth_ref_age_1 = {x} years, which is not the age of an age class ({ages}); the curve is built class by class from that age. Give the age of a class." / "Growth version '{version}' (form \"cessation\") has {parameter} = {x} years, which is not the age of an age class ({ages}). Give the age of a class." / "Growth version '{version}' has growth_ref_age_1 = {x} years after growth_ref_age_2 = {y} years; the first reference age has to be the younger one." ({ages}: "1, 2, ..., 6 years", or all of up to three) / "Parameter '{parameter}' (version '{version}') has {n} rows, but `versions`$basis does not say whether they are at age or at length; set it to \"age\" (one row per age class) or \"length\" (one row per length bin)." |
| `setup_share_conflict` | E | elements sharing a level differ in estimate, bounds, transform or phases; on the new engine estimated elements sharing a level with different `init`, of which RTMB would take the mean *(proposed, #361)*; one label on estimated rows of different quantities the engine keeps in one parameter (age and length selectivity); selectivity rows sharing a label that are of different slot kinds (section 5.12a, "Sharing"); estimated thetas sharing a label whose fleets in use have the Dirichlet and the Dirichlet-multinomial *(proposed, #300)*; under the default preset, elements sharing a level with different priors (ENGINE-SPEC R57; only with `engine = "event_walk"`, because the 0.2.0 engine counts each prior) | "Parameter '{parameter}' elements sharing '{share}' differ in {what}." / "Parameter '{parameter}' elements sharing '{share}' belong to fleets with different distributions: {distribution} ({fleets}) and {distribution} ({fleets}). Theta is the concentration of a sample in the Dirichlet-multinomial and the concentration for each fish of it in the Dirichlet, so one value cannot be both. Give these fleets one distribution, or each distribution its own label in cfg$parameters$share." / "Parameter '{parameter}' elements sharing '{share}' are one estimate but have different `init`: {values}. Give them the same value[, for example cfg <- parameter_values(cfg, \"{deviation}\", init = {value}, index = {index})]." / "The rows sharing '{share}' are one estimated parameter, but their priors differ: {row} has {prior}({par1}, {par2})[ with weight {lambda}][, ...]. Give them the same prior (prior, prior_par1, prior_par2 and prior_lambda)." / "Selectivity rows sharing '{share}' are of different slot kinds ({version:slot, ...}); their natural values map to different engine values, so the shared estimate would not be the value written in each. Share slots of the same kind only (for example two widths)." |
| `setup_prior` | E | prior parameters invalid for the type, or a type the parameter's transform cannot convert | "Prior on '{parameter}' (slot '{slot}' of version '{version}' for selectivity) is {type} with {problem}." (a logitnormal prior needs prior_par1 in (0, 1)) |
| `setup_random_density` | E | *(proposed, #301)* default preset, both engines: an estimated random effect that is neither a deviation nor catchability (which then has a flat prior on its logarithm, ENGINE-SPEC R41), without a prior of a weight other than 0; one per parameter. Under the legacy preset the model is that of the import | "'{parameter}' is a random effect without a density: what is not a deviation needs a prior with a weight for that. To estimate it as usual: cfg <- parameter_values(cfg, \"{parameter}\", random = FALSE). To keep it random, give it a prior with priors(cfg, \"{parameter}\", ...)." (where the priors have no weight instead: "give the priors a weight: weights(cfg, \"prior\", use = TRUE, lambda = 1)") |
| `setup_likelihood` | E | an observed index or composition fleet without a likelihood row (`use = FALSE` leaves it out on purpose); composition options invalid (bins outside the grid, `min_size` or `max_size` negative or not finite, `var_adjust <= 0`, `var_adjust` or `add_to_comp` missing on any composition row), or, on the engine of 0.2.0, unequal `distribution`, `n_cap`, `add_to_comp` or `tails` within a component | "Likelihood for {component} of '{target}': {problem}." / for unequal values "Likelihood for {component} of {fleets}: the engine of opal 0.2.0 takes one value of {columns} for all fitted fleets of a component, and they differ. Give them one value, or use the new engine, which takes one for each fleet: opal_setup(cfg, engine = \"event_walk\")." *(text proposed, #300)* |
| `setup_dispersion_missing` | E | a fleet with compositions the model fits (in the calendar, `use = TRUE`, at any `lambda`: data of weight 0 are simulated) by a Dirichlet or Dirichlet-multinomial has no `length_comp_theta` or `weight_comp_theta` row; theta would be held at 1. Only likelihood rows with `use = TRUE` count. Checked with the row counts; one problem for each composition type, fleets in sorted order (#427) | "Likelihood for {component} of {fleets} is \"{distribution}\", but `parameters` has no '{parameter}' row for {it\|them}, so theta would be held at 1.[ The opal 0.2.0 parameter list it was imported from has no {log_lf_tau\|log_wf_tau}.][ {fleets} {is\|are} of weight 0: not used in the fit, but simulated data need theta, so {the row is\|their rows are} added fixed. {It\|They} can be estimated once the {fleet has\|fleets have} a weight; use = FALSE leaves the data out altogether.] Add the {row\|rows}[,[ {that\|those} of {weighted fleets}] estimated from 1 without a prior (estimate = FALSE holds it),] with: {calls} or use the multinomial for every fleet, which removes the theta rows of these compositions: cfg <- weights(cfg, \"{component}\", distribution = \"multinomial\")", on the new engine "for it" or "for them" and with `target = {fleets}` ({calls}, one a line: cfg <- weights(cfg, \"{component}\", target = {fleets}, distribution = \"{distribution}\"), one for each distribution, `target` left out when the fleets are all the component's; for fleets of weight 0 under the default preset, where `weights()` adds the row estimated, also cfg <- parameter_values(cfg, \"{parameter}\", target = {fleets of weight 0}, estimate = FALSE); under the legacy preset, where it adds the row fixed, the bracket and the same call with the other fleets and estimate = TRUE) |
| `setup_bins` | E | length bin edges outside the model grid; edges off the grid with `composition_require_aligned = TRUE`; a weight sample with no overlap with the converted grid (#241) | "{type} bins of '{fleet}' in {time} do not align with the model grid ({detail})." ({detail}: "edges 2 and 210 lie outside the grid, 10-205 cm" / "edge 198 is not on the grid of width 5 cm from 10; composition_require_aligned is TRUE" / "no overlap with the grid converted to weight, {lo}-{hi} kg" / "the bin {a}-{b} is narrower than the edge tolerance, {tol} cm, and has no width once its edges are snapped to the grid") One problem per fleet, type and kind of fault, for its first sample, followed where more samples have it by " {n} more {type} samples of '{fleet}' have the same kind of problem." (#316) |
| `setup_bins_rebinned` | M | length samples with edges off the grid, rebinned (#241; bins decision 2) | "{n} length samples of {fleets} have bin edges off the model grid (width {width} {units} from {start}) and are rebinned by fractional overlap, uniform within a model bin (first: {type} bins of '{fleet}' in {time}); largest share of a model bin split off: {share}. {m} distinct bin mappings in all. Set composition_require_aligned = TRUE to make this an error." |
| `setup_bins_narrow` | M | observed composition bins the model fits (`use = TRUE`, `lambda` not 0; pooled or cut at `min_size` and `max_size` as `tails` says, where the engine does so: with `engine = "0.2.0"` and under the legacy preset only for samples on the model's own bins; under `accumulate` the end bins reach the ends of the grid; not looked at while a likelihood option is invalid) that are narrower than the model bins they overlap by more than the edge tolerance (the length grid; for weight compositions, its bins converted to weight); on both engines, and in place of the warning of 0.2.0's data preparation (#427) | "Some observed bins of the {length compositions of {fleets}} [and the weight compositions of {fleets}] are narrower than the model's bins there (the length grid; for weight, its bins converted to weight). The fish predicted in one model bin are shared among the observed bins by width, so the data cannot resolve the fit within a model bin." |
| `setup_bins_grid_short` | M | the top of the length grid is below the largest fish (L-infinity + 2 SD of the oldest age; needs growth, #243/#246) | "The model length grid ends at {top} {units}, below {length} {units} (mean length + 2 SD of the oldest age); length-at-age is renormalised over the grid (no plus bin). Extend the grid with opal_config(length_bins = )." With `length_grid_tails = "accumulate"` *(proposed, #304)*, after the semicolon: "longer fish are counted in the last length bin, with the values at length of its middle." |
| `setup_length_grid_tails` *(proposed, #304)* | M | `length_grid_tails` is not the value of the preset; needs length bins | "Fish shorter than {bottom} {units} are counted in the first length bin and fish longer than {top} {units} in the last (length_grid_tails = \"accumulate\"; the {preset} preset has \"renormalise\")." / "The lengths of each age are cut at {bottom} {units} and {top} {units}, the ends of the length grid, and rescaled (length_grid_tails = \"renormalise\"; the {preset} preset has \"accumulate\")." The second comes once the default preset has `"accumulate"` |
| `setup_legacy_import` *(proposed, #360)* | E | an import saved before #360 (its record has a `min_age` other than 1, and there is no `growth_first_age`) with K multipliers, whose `index` had another meaning then | "This configuration was imported by an earlier version of opal, which gave the K multipliers of a model with min_age = {min_age} the numbers of other age classes. Import the model again with opal_from_legacy()." |
| `setup_growth_ages` *(proposed, #360)* | M | the ages that are shown and those of growth start at different ages (an import whose `min_age` is not one step, or was edited), until both reference ages have origin `"user"`, which only `parameter_values(init = )` gives them | "The first age class is shown as age {age} (min_age) and has a mean length of {length}, which growth gives to age {age}: this model was imported from opal 0.2.0, which counts the ages of growth, and with them the reference ages A1 and A2, from one step. If the fish are too {long / short} for the age shown, A1 and A2 were meant as ages that count from min_age: cfg <- parameter_values(cfg, \"growth_ref_age_1\", init = {a}); cfg <- parameter_values(cfg, \"growth_ref_age_2\", init = {b}). If the length is right, the same calls with init = {a now} and init = {b now} end this message." |
| `setup_growth_length` *(proposed, #360)* | E | mean length at age is not above 0 at the starting values; a warning under the legacy preset. `setup_growth_sd` then does not come for this growth | "Mean length at age is not above 0 at the starting values for age {age} years (mean length {length})[, ...]. Give growth values whose curve is above 0 at every age class, for example a larger growth_L1." |
| `setup_growth_sd` *(proposed, #360)* | E | the SD of length at age is not above 0, or NaN, at the starting values; a warning under the legacy preset. Under the default preset only K multipliers or equal lengths at the reference ages can cause it | "The SD of length at age is not above 0 at the starting values for age {age} years (SD {sd})[, ...]. {advice}", with, for a class outside the reference ages under the legacy preset: "Under the legacy preset the CV of length follows a straight line in mean length also outside the reference ages: form(cfg, \"growth_variability\", form = \"sd\") holds the SD there."; between them: "Between the reference ages the CV or SD follows a straight line in mean length, and K multipliers make fish there longer than L2 or shorter than L1: change growth_k_multiplier, or bring the two values of the CV or SD closer together."; for NaN: "Check the growth values: the lengths at the two reference ages have to differ." |
| `setup_bins_grid_start` *(proposed, #360)* | M | `length_grid_tails = "renormalise"` and an age class with less than 1e-9 of its fish on the length bins, all shorter; not when nothing is at length | "The model length grid starts at {start} {units}, above all fish of age {ages} years (mean length {lengths} {units}): what they get from values at length, such as weight and selectivity, is too low, down to 0. Start the grid lower with opal_config(length_bins = )." |
| `setup_default_fecundity` *(proposed, #435)* | E | rows of the default fecundity (init NA) whose weight cannot be calculated: several versions of what it is made from, or a weight at age for a fecundity at length | "Fecundity version '{version}' has no values (init NA), which stands for the weight of the fish, but the weight cannot be calculated: that needs one length_weight (or a weight, not at age when fecundity is at length) for the whole population and every step, and for a fecundity at age also one growth and growth_variability. Give the fecundity, one value per {age class / length bin}: parameter_values(cfg, \"fecundity\", version = \"{version}\", init = )." |
| `setup_fecundity_not_weight` *(proposed, #435)* | M | every row of the fecundity in use has a value and origin `"default"` or `"preset"`, as `opal_config()` wrote them before #435, and they are not the weight; not for an import, nor with a spawning potential | "Fecundity has values of origin \"{origin}\" that are not the weight of the fish, so spawning output is not mature biomass: growth or length-weight was changed after opal_config() wrote them, or they were edited in the table. For the weight: cfg <- parameter_values(cfg, \"fecundity\", init = NA). To keep the values without this message: cfg$parameters$origin[cfg$parameters$parameter == \"fecundity\"] <- \"user\"." |
| `setup_fecundity_part_default` *(proposed, #435)* | M | some elements of a fecundity have a value and others have none | "Fecundity version '{version}' has no value (init NA) at {age class / length bin} {elements}: the weight of the fish is used there." |
| `setup_duplicate` | E | duplicated key in a structure table (#241); two `timing` rows of one observation time of an index or composition (`process`, `target`, `year`, `month`, `season`), of one movement step (whatever the target), or of one catch pulse (the same key and `fraction`) (#427) | "`{table}` has {n} rows with the same {key columns} (first: {row})." One problem for each row name of the duplicated keys, the first five, then "`{table}` has {n} more rows with the same {key columns}." (#316) |
| `setup_version_overlap` | E | two partition groups give one partition different versions at a step (#241) | "{quantity} of '{target}' has two versions in {year} for partition '{partition}' (groups overlap); give one version per partition and step." |
| `setup_catch_interval` | E | a catch row of `timing` that does not fit `catch_method`, or something inside the interval of a catch (#298; section 5.4, `dev/ENGINE-SPEC.md` R12). The first is a check of the row counts; the others come from the engine's tables and are not reached by `opal_setup()` while `"continuous"` is a stage message | "`timing`: catch of '{fleet}' has fraction_end = {x}, but catch_method \"{method}\" takes the catch at one instant. Remove fraction_end." / "`timing`: catch of '{fleet}' has no fraction_end, but catch_method \"continuous\" takes the catch over an interval. Give fraction_end." / "`timing`: {process} of '{target}' at fraction {f} of step {s} lies inside the interval {a} to {b} of the catch of '{fleet}'. Move it to {a} or {b}." / "`timing`: the catch of {fleets} at fraction {f} of step {s} has different fraction_end ({values}). Give them the same." |
| `setup_composition_snapshot` | M | composition rows with `form = "catch_weighted"` and samples in steps where the fleet has no catch, default preset (#298; `dev/ENGINE-SPEC.md` R18); one per fleet and type. With `engine = "0.2.0"` only for a model with `setup_new_engine_only`: that engine compares these samples with a flat composition (`composition_no_catch`) | "{n} {type} composition samples of '{fleet}' ask for form \"catch_weighted\" in steps where the fleet has no catch (first: step {s}); they are compared with the numbers at age times the fleet's selectivity." ("1 {type} composition sample of ... asks for ...; it is compared ...") |
| `setup_composition_outside` | M | the samples of a fleet and type have fish, but none from `min_size` to `max_size` (#298; section 5.10). With `engine = "0.2.0"` only for a model with `setup_new_engine_only` | "The {type} compositions of '{fleet}' have no fish inside the size range (min_size {a}, max_size {b}): they are not used." (`tails = "accumulate"` and the legacy preset: "all fish go to the end bins") |
| `setup_mortality_length_bins` | E, W, M | natural mortality by length and an age class with a share below 1e-9 on the length bins, at the starting values (#299); its M would come out too low (`dev/ENGINE-SPEC.md` section 9.1, `length_grid_tails`) | "Natural mortality is given by length, but age class {a} (mean length {L}) has almost no fish on the length bins ({from} to {to}), so its mortality would come out too low. Start the length bins lower, or give M by age." (fish above the bins: "End the length bins higher, or give M by age."). Legacy preset, a warning, and the model runs: "Natural mortality is given by length, but an age class with almost no fish on the length bins ({from} to {to}) does not get it: age class {a} (mean length {L}) gets {M} [and ...]. opal 0.2.0 does the same. Start the length bins lower, or give M by age." (at most five classes, then "and {n} more"). With `length_grid_tails = "accumulate"` *(proposed, #304)* the class has the M of an end bin, which is the rule: a message under both presets, "Natural mortality is given by length, and an age class with almost no fish within the length bins ({from} to {to}) gets that of the bin at the end: the {first / last} for age class {a} (mean length {L}) [and ...]. Start the length bins lower, or give M by age." None when M is the same in every bin |
| `setup_dirichlet_empty` | M | bins of Dirichlet samples with a weight other than 0 are empty after `min_size`, `max_size` and `tails` (#300; ENGINE-SPEC R54). With `engine = "0.2.0"` only for a model with `setup_new_engine_only` | "Dirichlet compositions have empty bins, which get the constant add_to_comp: {n} in the {type} samples of '{fleet}'[, ...]. The Dirichlet reads it as a measured proportion, so the weight of these samples depends on it. Pool the tails with min_size and max_size (tails = \"accumulate\") or use wider bins, or choose add_to_comp knowing this." |
| `setup_dirichlet_zero` | E | bins of Dirichlet samples with a weight other than 0 are empty after `min_size`, `max_size` and `tails`, and `add_to_comp` is 0 (#300). With `engine = "0.2.0"` not for a model that this engine runs if its own data have no empty bin | "Dirichlet compositions have empty bins and add_to_comp is 0: {n} in the {type} samples of '{fleet}'[, ...]. The likelihood of a proportion of 0 is not finite. Set add_to_comp above 0, or pool the bins with min_size and max_size (tails = \"accumulate\") or wider bins." |
| `setup_outputs` | E | *(proposed, #303)* new engine, also in `opal_update(outputs = )`: an `outputs` row that asks for what its quantity does not have | "`outputs` row {key} has ages, which only \"numbers\" takes; set `age_lower` and `age_upper` to NA." / "... has an age range without an age class; the model has the ages {a} to {b} years." / "... has a target, which only \"vulnerable_biomass\" takes; set `target` to NA." / "... needs an index as its `target`." / "... names an index that the model does not use: it has no observation in the model years, or its likelihood row has use = FALSE." / "... asks by partition for what another row gives in total, which is the same in a model with one partition; leave one of them out." |
| `setup_spawning_youngest` | M | the youngest age class has more than 0.1% of the unfished spawning output at the starting values, default preset (#299; `dev/ENGINE-SPEC.md` R23). With `engine = "event_walk"` *(proposed, #301)* | "Fish do not spawn in the step in which they recruit: the youngest age class, {x}% of the unfished spawning output at the starting values, is left out of B0 and of spawning output. Shorter time steps (`dt`) leave out less." |
| `setup_spawning_youngest_only` | E | no other age class has spawning output, default preset (#299; as the row above) | "No age class but the youngest has spawning output, and fish do not spawn in the step in which they recruit, so the stock cannot replace itself. Check maturity and fecundity at age, or use shorter time steps (`dt`)." |
| `setup_weight_of_selected` | M | *(proposed, #301)* new engine, default preset: a fleet with a catch or index in weight has selectivity at length, the model has a weight at age and no length-weight relationship (ENGINE-SPEC R58), and in some age class the mean length of the selected fish differs from that of all by 1% or more (classes of which the fleet takes under 1% of what it takes of the fullest do not count) | "Weight is given at age only. {fleets} {selects, select} by length within an age class, but the catch or index is weighed with the mean weight of the class, so too many or too few fish are removed for a catch in weight. Give biology() `length_weight` as well as `weight`." |
| `setup_prior_random` | E | *(proposed, #301)* new engine, default preset: a prior with a weight on recruitment or initial deviations that are estimated as random effects, whose own density has a weight other than 0; one per parameter. Another random effect, or deviations with the weight of `recruitment` or `initial_recruitment` at 0, have the prior as their only density. Under the legacy preset the fit is that of 0.2.0 and only `simulate()` stops | "'{parameter}' has {n} element(s) with a prior: as random effects they have their density already, with `sigma_r`. Remove the prior: cfg <- priors(cfg, \"{parameter}\", prior = \"none\")." |
| `setup_partition_group` | E | group empty or partition unknown; one of several partitions with the name `"all"` *(proposed, #303)*; a partition or group name that is not valid text in the session's encoding (#316, one problem for each name; valid text without an encoding mark, as `read.csv()` gives it, is marked as UTF-8) | "Partition group '{group}' {problem}." / "`{table}`${column} '{name}' is not valid text in this session's encoding; read the file it comes from with its encoding (for example read.csv(fileEncoding = \"Windows-1252\")), or use a UTF-8 session." |
| `setup_name_text` | E | a fleet, index, spawning pool or version name that is not valid text in the session's encoding (the engines sort them; as for partition names, #427): unmarked text with non-ASCII bytes that is not UTF-8 in the session, or any such in a session that reads ASCII only (by `l10n_info()`); text marked `"bytes"`; or text marked UTF-8 that is not valid. Bytes beyond ASCII are shown as `<xx>` | "`{table}`${column} '{name}' is not valid text in this session's encoding; read the file it comes from with its encoding (for example read.csv(fileEncoding = \"Windows-1252\")), or use a UTF-8 session." |
| `setup_pool_share` | E | L or W shares do not sum to 1, or one is negative or missing (#241; W shares are per group) | "Shares of pool '{pool}' in `{table}` sum to {sum}, not 1." / "Shares of {pool, group} '{name}' in `{table}` include a negative share ({x}); shares are numbers >= 0 that sum to 1." |
| `setup_phases` | E | `phases` rows name unknown elements, skip a phase, leave a phase with no free element, or leave an estimated element free in no phase | "Phase {phase}: {problem}." |
| `setup_biology_interpolated` | M | switch of section 4.5 (from stage 5) | "{n} event times need biology; computing biology on the {grid} grid and interpolating (biology_timing = \"exact\" to keep exact versions)." |
| `setup_units_converted` | M | observations with named units differ from the model's units (section 5.12; reserved for #243) | "Observations converted to the model's units ({model units}): {list of 'catch of {fleets}: {from} to {to} (x {factor})', '{type} bins of {fleets}: {from} to {to} (x {factor})'}." |
| `setup_legacy_recomputed` | M | parameter, composition, grid or weight rows changed since `opal_from_legacy()` | "{What} changed since import: their engine inputs are recomputed from the tables." ({What}: "Parameters", "Compositions", "Weights", or a list such as "Parameters and compositions") |
| `setup_phase_table` * | M | `phases` has rows and some `parameters.phase` are set (gap A14) | "`phases` has rows, so it replaces the phase column of `parameters`: the phase given on {n} rows of `parameters` is not used. Empty cfg$phases to use the phase column." |
| `setup_version_no_data` * | W | a catchability version with no index rows in its steps; a selectivity version whose fleets have no catch, index or composition rows in its steps | "{Versions} {has/have} no observations in the steps where {it applies/they apply}: only priors and penalties inform {its/their} parameters. Remove the version, or map those steps to another." |
| `setup_catchability_centred` * | M | `catchability_unit` is `"centred"`, and a catchability version is fixed, or shared by several indices (#285, #302) | "Catchability versions {fixed: ...; shared by several indices: ...}: catchability is in the centred unit (catchability_unit = \"centred\"), relative to the mean prediction of each index, so a fixed or shared value says nothing about the size of the stock. For the index over the vulnerable stock: {estimate the fixed ones first, cfg <- parameter_values(cfg, \"catchability\", version = {versions}, estimate = TRUE); then }cfg <- setting(cfg, \"catchability_unit\", \"uncentred\"), with opal_setup(cfg, engine = \"event_walk\")." |
| `setup_catchability_unit` *(proposed, #302)* | M | `catchability_unit` is not the value of the preset; needs an index | "Catchability is the index over the {vulnerable stock / vulnerable stock relative to its mean} (catchability_unit = \"{unit}\"; the {preset} preset has \"{other}\")." |
| `setup_catchability_mixed` *(proposed, #302)* | E | `catchability_unit` is `"uncentred"`, and indices in weight and in numbers have one catchability, by version or `share` label; also by `setting()` | "The indices {indices} are in weight and in numbers and have one catchability. With catchability_unit = \"uncentred\" that is the index per unit of the stock, which cannot be one number for both. Give the ones in numbers a catchability of their own: a row in `cfg$versions` and in `cfg$parameters`, without a common `share` label, and its version in `cfg$version_map`. Or take the other unit: cfg <- setting(cfg, \"catchability_unit\", \"centred\")." |
| `setup_catchability_start` *(proposed, #302)* | M | `catchability_unit` is `"uncentred"`, and an estimated start is more than 10 times below or above the level of the index over the stock, or its bounds leave that level out. The level is a range: over the unfished stock, and over the one at the starting values | "The start of catchability, or its bounds, are far from the level of the index over the stock: {version} starts at {q} in {lower} to {upper}, the level is {low} to {high}. B0 or another start may have been changed after catchability was calculated. A start at the level of the index over the unfished stock: cfg <- parameter_values(cfg, \"catchability\", version = \"{version}\", init = {q}, lower = {q}, upper = {q}). A prior that is still centred on the start moves with it; another prior, and a `share` label, stay." |
| `setup_average_catchability` *(proposed, #444)* | M | the model averages over catchability by the setting (section 5.12) | "opal averages over catchability of {versions}, as over the random effects (average_catchability = \"{value}\"). To estimate it as a fixed effect: cfg <- setting(cfg, \"average_catchability\", \"no\")." |
| `setup_average_catchability_bounds` *(proposed, #444)* | M | the same, and a version has bounds that are not the default ones | "The bounds of catchability of {versions} have no effect in the fit, because opal averages over it. They hold in opal_mcmc() without laplace = TRUE. Those that init_from() kept from opal's defaults need nothing. {for each value without a prior that counts, or with the default one: To keep catchability in a range in the fit, give it an informative prior: cfg <- priors(cfg, \"catchability\", version = {versions}, prior = \"lognormal\", par1 = {start}, par2 = 1); ... {priors without weight: cfg <- weights(cfg, \"prior\", use = TRUE, lambda = 1). The priors of this configuration have no weight, and the call of weights() gives it to all of them.} Or estimate / To estimate} it as a fixed effect, with its bounds: cfg <- setting(cfg, \"average_catchability\", \"no\")." |
| `setup_average_catchability_held` *(proposed, #444)* | M | the same, and no observation with a weight and no prior informs an estimated value | "Catchability of {versions} is held at its start: opal averages over catchability in this model, and no observation that counts and no prior says anything about this value. Nothing else in the model depends on it. To have no such message, fix it: {for each value: cfg <- parameter_values(cfg, \"catchability\", version = {versions}, estimate = FALSE)}." |
| `setup_defaults` * | M | estimated parameter rows with origin `"default"` or `"data"` (#246's rules); and *(proposed, #435)* fecundity that is the weight at every element | "Estimated parameters starting from opal's defaults (origin \"default\" or \"data\"): {quantity n, ...}. Change them with parameter_values() and priors(), or by editing cfg$parameters." / "Fecundity is the weight of the fish, calculated by opal_setup() from {the weight vector / length-weight[ at the starting growth]}; its rows in cfg$parameters have no value (init NA)." |
| `setup_composition_n` * | M | multinomial composition rows whose samples have a median effective input size (after `n_cap` and `var_adjust`) above 1000 | "Compositions fitted with the multinomial have large input sample sizes: {'fleet' type (median n), ...}. The multinomial counts every fish as independent, so these data can dominate the fit; consider weights(distribution = \"dirichlet_multinomial\") (the data then weigh themselves) or n_cap / var_adjust, and check the weights after a fit with opal_data_weights()." |
| `setup_dispersion_unused` ** | M | an estimated `length_comp_theta` or `weight_comp_theta` row of a fleet whose likelihood rows of that component are all `use = FALSE` (#336) | "Dispersion {parameter {list} is\|parameters {list} are} not estimated: the compositions of {the fleet\|the fleets} are left out (use = FALSE), so the likelihood does not depend on {it\|them}. {It is\|They are} held at {its\|their} start value{s} (the prior{s} still add{s} a constant to the objective, which does not move the estimates; not with `prior_mapped_only`); set use = TRUE to estimate {it\|them} again." |
| `setup_parameter_unused` | M | an estimated row of a version in use whose form does not use the parameter (`growth_L1`, `growth_L2` and `growth_k` under cessation growth, a leftover `growth_richards_b`, the CVs under `"sd"`): it reaches the optimizer with gradient 0 (#298) | "'{parameter}' of version '{version}' is estimated, but {quantity} form \"{form}\" does not use it: the data say nothing about it. To fix it, run cfg <- parameter_values(cfg, \"{parameter}\", version = \"{version}\", estimate = FALSE)[; ...]" |
| `setup_bias_adjustment` | M | recruitment or initial deviations estimated as penalised fixed effects (not random), every estimated deviation of the block with a bias adjustment of 1 (#359); silent where `opal_bias_adjust()` would refuse the fit (any random effect with estimated elements; `lambdas$rec` or `lambdas$init_rec` other than 1, or a prior with a weight other than 0, on an estimated block; a deviation shared by several steps or initial ages; on the new engine only the random effects and the prior); once per setup | "The {recruitment|initial|recruitment and initial} deviations are penalised fixed effects with a bias adjustment of 1: such a fit overstates unfished biomass (B0). After opal_fit(), opal_bias_adjust() refits with the Methot-Taylor adjustment." |
| `composition_no_catch` | W | composition samples the likelihood uses in a step where their fleet has no catch, though it has catch in other steps (#368); once, at `opal_setup()`, and at the start of `opal_fit()` or `opal_multistart()` for an object not built from a setup (`opal_bias_adjust()`, whose refits are such fits: at most once per call; `opal_profile()` and `opal_grid()`: each text once per call). *(proposed, #301)* With `engine = "event_walk"` at `opal_setup()` under the legacy preset, which keeps this rule; the default preset takes a snapshot in such a step (`setup_composition_snapshot`) | "{n} of {N} composition samples are in steps where their fleet has no catch, so they are compared with a flat composition: {fleet}: {k} {length|weight} samples, in {steps}; .... Check for missing catch or a sample in the wrong step." |

Ids marked * were added by #243, ** by #336. Also by #243: `setup_parameter_value`
covers per-step, per-age, per-bin and per-slot row counts against the
calendar, `n_age`, the length grid and the form registry ("is outside
1-{n} ({steps, age classes, length bins, slots of form ...})" / "has {n}
rows but needs one per {element} ({m}); elements {list} are missing"),
for the versions that a target uses,
since those settings are read-only and stale rows come from direct edits
(gap U6), rows with no `index`, required parameters of a form in use
with no rows (a form's parameters less its optional ones, form registry;
e.g. `B0`, `growth_L1`), estimated rows of 0.2.0's fixed inputs (data
fields such as `natural_mortality`) and values below 0 on a log scale (0
is allowed: the log scale's -Inf, an unbounded lower limit or a fixed
zero); `setup_no_version` names biology quantities with no version (a
configuration built without `biology`); `setup_setting` a missing `n_age`;
bounds are checked on estimated rows only (0.2.0 bounds no fixed
element); `setup_share_conflict` covers phase schedules (both phase
forms); `setup_likelihood` a missing `var_adjust` or `add_to_comp` on a
used composition row and weight-composition `min_size`/`max_size` off the
weight grid; `setup_phases` `phases` rows with no phase, a phase below 1 or
no `free` flag, and estimated elements held in the last phase (the last
phase frees every estimated element). Recruitment deviations are counted
per step under the `"per_step"` map and per model year under
`"per_year"`.

The index observation terms are per index (#316): every index of the data
has its `index_extra_sd` and `index_hyperstability` rows, and, once one
index has an `index_creep` row, its `index_creep` row (without any, there is
no creep). A model that only the new engine runs needs none of these rows for
an index whose likelihood is not used.

### 9.5 `opal_setup()`: not available on this engine

Which of these stage 1b lifts: `dev/ENGINE-SPEC.md` section 1.
`stage_vector_basis` (biology vectors at length on a grid with as many bins as
age classes) was lifted by #298: `opal_setup()` accepts such a model
(`setup_new_engine_only`).

All E, text "{what} is not available on this engine until stage {n}
({stage title}); the configuration is kept and will run then." For a
feature without a stage number: "{what} is not available on this engine
({title}: not scheduled); the configuration is kept." Every
stage a configuration needs is reported at once (one phase).

| Id | Condition | Stage |
|---|---|---|
| `stage_catch_method` | `catch_method = "pope"` / `"continuous"` | 6 / 10 (continuous F prototype by April, #236) |
| `stage_catch_timing` | catch fraction other than 0 (the step start), or more than one pulse per fleet and step | 6 |
| `stage_catch_interval` | `fraction_end` set on an index, composition or other row that is not catch; on a catch row it is `setup_catch_interval` (section 9.4) | 10 |
| `stage_observation_timing` | index or composition fraction other than 0 (the step start) | 6 |
| `stage_composition_form` | `form` resolving to catch-weighted, `length_time = "pulse"` | 6 |
| `stage_biology_timing` | biology at a fraction other than 0, `biology_timing = "interpolated"` | 5 |
| `stage_spawning` | spawning fraction other than 1, several pools, `spawning` rows other than one, `output` other than `"spawning_potential"` or a share other than 1 (#242) | 7 |
| `stage_recruitment` | `recruitment` rows other than one settlement at the step end; with one, the new engine runs every `deviations`, and that of 0.2.0 only `"per_step"` (`setup_new_engine_only`, #361) | 7 |
| `stage_versions` | `version_map` with per-step rows or several versions of a quantity for one target, both selectivity components active | 5 (selectivity), 8 (catchability, growth, M) |
| `stage_selectivity_form` | selectivity form `"fixed"` (`selectivity_at_length` or `selectivity_at_age` rows; the length component has no 0.2.0 field, and 0.2.0's `sel_fa_external` is not imported); the reserved forms `"cubic_spline"`, `"cubic_spline_monotone"` and their option rows (R6) | 5 |
| `stage_deviations` | `versions.deviation` other than `"none"` (except recruitment) | 5 |
| `stage_random_effects` | `random = TRUE` or `effect = "random"` beyond `opal_obj(random)` on deviations | not scheduled (DESIGN.md §5.6) |
| `stage_survival_error` | a `survival` version | not scheduled |
| `stage_initial_state` | `initial_state` other than `"equilibrium"` | 9 |
| `stage_sex` | partitions by sex; `compositions.sex` non-NA | 11a |
| `stage_area` | partitions by area; `fleets.area` non-NA; movement rows | 11b |
| `stage_morph` | morph or natal-origin partitions, or more than one partition row otherwise | not scheduled |
| `stage_outputs` | `outputs` other than the default rows on the 0.2.0 engine; on the new engine `"fishing_mortality_*"` (stage 3) and `"vulnerable_biomass"` of a fleet *(proposed, #303)* (not scheduled) | 1b |
| `stage_catch_likelihood` | `likelihood` component `"catch"`; the parameter `catch_sd` (R15) | not scheduled |
| `stage_catchability_form` | catchability form `"analytic"` | 8 |
| `stage_age_data` * | the quantity `ageing_error`; the components `"age_composition"`, `"conditional_age_at_length"` (R10) | not scheduled |
| `stage_retention` * | the quantities `retention` (form other than `"none"`) and `discard_mortality`; the components `"discard"`, `"retained_composition"` (R13) | not scheduled |
| `stage_distribution` * | the composition distribution `"dirichlet_multinomial_linear"` | not scheduled |

Ids marked * were added by #243, which also extends: `stage_deviations`
to `<quantity>_deviation` and `<quantity>_deviation_sd` rows on a version
without deviations; `stage_recruitment`
to deviation rows with a target or a group other than `"all"` (R3);
`stage_versions` to `version_map` rows with a month (R4; stage 5, 8 for
catchability, 11b for movement); `stage_sex` to partition-group rows of
`parameters` (R7) and `likelihood` (R9); `stage_area` to movement rows
(R2) and `recruitment_distribution` (R5; the pool's `recruitment.share` NA is then
valid content); `stage_outputs` to the reserved
names and columns of R8; `stage_initial_state` to `initial_catch`,
`initial_recruitment_offset`, `initial_depletion`, the component
`"initial_catch"` and `version_map` step 0 (R12); `stage_catch_likelihood`
to `catch_sd` (R15); `stage_random_effects` to random rows free before the
last phase (R1, stage 1b); `stage_composition_form` and
`stage_biology_timing` fire only together with catch or observation
timing that this engine does not run (section 8.4: otherwise equivalent).

### 9.6 `opal_from_legacy()` and deprecated codes

| Id | Kind | Condition | Text |
|---|---|---|---|
| `legacy_month_outside_step` | M | index month not in its step | "{n} index rows have a month outside their step; placed at the step's first month." |
| `legacy_catch_negative` | M | *(proposed, #301)* the source has catches below 0, which have no row in `catch` | "opal_from_legacy(): {n} catch values below 0 are not imported: '{fleet}' in {year}, month {m} ({value})[, ...]. opal 0.2.0 takes no catch there either. If the catch is not known, put an estimate in `data$catch_obs_ysf` before the import." |
| `legacy_compositions_restored` | M | *(proposed, #301)* the source has the prepared fields of its compositions, but not the observed proportions (`lf_obs_in`, `wf_obs_in`): these are worked out from the prepared counts, without loss for the model; one for each type | "opal_from_legacy(): `data` has no `{prefix}_obs_in`, so the observed proportions of {n} {type} samples were worked out from `{field}`, which the engine of opal 0.2.0 fits.[ Fish outside the size range of {fleets} stay in its end bins.]" |
| `legacy_compositions_lost` | E, M | *(proposed, #301)* the same where they cannot be worked out: an error when the model fits them, a message when it does not use them (`{prefix}_switch` 0) | "opal_from_legacy(): the model fits {type} compositions, but `data` has no `{prefix}_obs_in`, the observed proportions, and {reason}. Without them it would be another model. Prepare the compositions again with prep_{prefix}_data() in this version of opal, and import that data list." / "opal_from_legacy(): the {type} compositions, which the model does not use, are left out: `data` has no `{prefix}_obs_in`, and {reason}." |
| `legacy_creep_order` | M | *(proposed, #301)* an index that is used, with creep (estimated, or not 0), whose rows are not in order of time (ENGINE-SPEC 3.4); also at `opal_setup()` of an import with unchanged index rows, since creep can be given later (until #309) | "The rows of {indices} are not in order of time. The engine of opal 0.2.0 lets `index_creep` grow from row to row, and the new engine from time to time, so the two engines give different results. If creep should follow time, sort `data$cpue_data` by `ts`[, and within a step from its first month to its last,] before opal_from_legacy()." |
| `legacy_sample_collision` | E | two samples of one fleet and type in one step | "Fleet '{fleet}' has {n} {type} compositions in step {step}; opal_from_legacy() cannot place them at distinct times." |
| `legacy_calendar` | E | `calendar` rows do not match `n_year`, or a calendar table does not match its first year, `dt` and year start | "The calendar has {n} steps but the data have {n_year} model years." / "The calendar table does not match first_year, dt and year_start_month." |
| `legacy_argument` | E | an argument of `opal_from_legacy()` or `init_from()` is not what it takes (#242; `init_from()`: an element that is not numeric or has NA, duplicated or empty list names, or an old `opal_fit` object, #336) | "opal_from_legacy(): `{argument}` must be {what}." (data list, named parameter list, parameter names, calendar list or table, bounds per active parameter); "opal_from_legacy(): unknown parameter(s) in `{argument}`: {names}." (`parameters`, `map`, `random`, `phases`) and "init_from(): unknown parameter(s) {names}." with, for `rdev_est`, " On the engine of opal 0.2.0 `rdev_est` is `rdev_y`."; "opal_from_legacy(): `{field}` has length {n}, neither n_age nor n_len."; "opal_from_legacy(): {lf, wf} row {i} has {n} bins but its edges give {m}."; "init_from(): `cfg` must be an opal_config object." / "... `fit` must be an opal_obj with a fit, or a named parameter list." / "... the opal_obj has no fit; fit it first." / "... unknown parameter(s) {names}." / "... `fit` is the parameter list of a model of the engine \"event_walk\", which does not say what its values are of. Give the fitted object: init_from(cfg, fit)." *(proposed, #301)* |
| `legacy_shape` | E | an element of the list given to `init_from()` has another size than the configuration's: a count other than the configuration's (a single value is recycled to the whole element; an empty element the configuration also lacks is skipped), a `par_sel` that is neither a matrix of fleets x 6 nor a vector of that many values (read in column order), an element that is a matrix although the parameter is a vector,  an element the configuration has none of, or one it cannot size (e.g. no `n_age`); every such element is listed in one error (#336) | "init_from(): `{element}` has {n} value(s) but the configuration needs {m} ({fleets\|steps\|age classes\|index series (one per catchability version, so more after a seasonal or block split)\|multiplier ages}); `par_sel` has {dims} but the configuration needs a matrix of {m} rows (fleets) x 6 ({k} values); `{element}` has {dims} but the configuration has no {noun}; ... The fit came from a configuration of another size; rebuild it from this one, or slice the elements to it." (`rdev_y` has one value per model step: model years when `dt = 1`) |
| `legacy_not_imported` | E | a 0.2.0 feature the import does not write (#242; section 8.2) | "opal_from_legacy(): models with n_season > 1 (seasons within a step) are not imported: seasons within a step are out of scope for stage 1a." / "... fixed selectivity at age (`sel_fa_external`) is not imported in this version." / "... the {type} prior on {parameter} cannot be written in table units." / "... {`len_bin_start`, `len_bin_width` and `n_len`} {is/are} missing or not valid; the import needs the model's length bins, given by `len_bin_start`, `len_bin_width` (positive) and `n_len` (a whole number)." / "... {`len_lower`, `len_upper` and `len_mid`} {is/are} not the uniform grid of `len_bin_start`, `len_bin_width` and `n_len`; selectivity is written in natural units on that grid, so a model with other length bins is not imported in this version." (#357; only the vectors the list has are checked) |
| `estimates_config` | E | `opal_estimates()` was given a configuration that is not the fit's: another number of fleets, other fleet or index names, other selectivity forms or length/age bases, other length bins or age classes, another number of model steps or indices, other `growth_k_multiplier` ages, index observations the configuration does not have, or other catchability versions, first year, start month or units than the fit's record (section 5.12a, "Fit outputs") | "opal_estimates(): `cfg` is not the configuration of this fit ({what})." |
| `estimates_argument` | E | `opal_estimates()` was given a `cfg` that is not a configuration or setup, a `sdreport` that is not `NULL`, `FALSE` or an `RTMB::sdreport()` object, or one made at other parameter values or random-effect modes, a `max_distance` that is not one non-negative number, a `fixed`, `deviations` or `random` that is not `TRUE` or `FALSE` (#398), a `fit` without a fit, or one whose estimates do not match its parameter list and map | "opal_estimates(): `cfg` must be an opal_config (or opal_setup) object." / "... `sdreport` must be NULL (computed), FALSE (no standard errors) or an RTMB::sdreport() object." / "... `max_distance` must be one non-negative number (standard errors from the optimum); Inf is allowed." / "... `fit` has no fit; run opal_fit() first." / "... the fit's estimated parameters do not match its parameter list and map (was it changed after the fit?); refit it with opal_fit()." |
| `init_from_no_rows` | M | `init_from()` met values of the fit that `parameters` has no row for and that the model would not take without one (section 6.1; #379); once per call. A call is printed only where it changes nothing else (`initial_state()` only where the existing `initial_f` rows have its bounds, phase, share and no prior); dispersion values from a bare list get no call, nor does a `weights()` call that would leave a component with two distributions; only fleets whose compositions the configuration (and a fitted object) uses are named. Bias adjustment rows are asked for as one row for every recruitment deviation or age class | "init_from(): `cfg` has no rows for some of the fit's parameters, so these values are not carried over: {quantity} ({name}){of which}; ... To keep them, run {calls of initial_state() / weights()} and then init_from() again. / ... add rows to cfg$parameters for '{parameter}' ({version, target, index}), then call init_from() again. See ?init_from." *(proposed, #301)* From a fit placed by name, without the engine's names, in a message of its own (so up to two per call): "init_from(): `cfg` has no row of the same version, fleet or index, slot, year or age for some values of the fit, so these are not carried over: {labels}. See ?init_from." / "init_from(): the fit does not say of which version, fleet or age its values of {quantity} ({name}) are (it was changed after opal_setup()), so these are not carried over. See ?init_from." *(decided 2027-01-01, #361)* From a parameter list into a model with one deviation per year: "init_from(): the recruitment deviations of the fit differ between the steps of {years}. `cfg` has one for each model year (deviations = \"per_year\"), so those of these years are not carried over. See ?init_from." |
| `init_from_cv_rule` *(proposed, #360)* | M | `init_from()` was given a fit whose rule for the CV of length outside the reference ages (`dev/ENGINE-SPEC.md` section 9.5) is not that of `cfg`, where the rule matters in both and the CVs of the fit differ; not where `cfg` keeps CVs of its own (rows that it holds fixed, with `fixed = "keep"`, at other values than the fit has) *(proposed, #361)* | "init_from(): outside the reference ages the CV of length is {that of the nearest reference age / on the straight line through both} in the fit, and {the other} in `cfg` (the {preset} preset). The values of the fit therefore give another SD of length at these ages, and another objective than the fit had." |
| `init_from_reference_ages` *(proposed, #360)* | M | `init_from()` was given a fit with names whose lengths `growth_L1` and `growth_L2` are at other ages than those of `cfg`, both counted from the `min_age` of their model; not for cessation growth, which has no such lengths, nor where `cfg` keeps lengths of its own (as for `init_from_cv_rule`) *(proposed, #361)* | "init_from(): the lengths growth_L1 and growth_L2 of the fit are at the ages {a} and {b} years, those of `cfg` at {a} and {b} years, so growth is another curve than in the fit. {advice}", with: "To have that of the fit: cfg <- parameter_values(cfg, \"growth_ref_age_1\", init = {a}); cfg <- parameter_values(cfg, \"growth_ref_age_2\", init = {b})."; or, when `cfg` has K multipliers and no class of that age: "`cfg` cannot have those of the fit: with K multipliers the first one has to be the age of one of its age classes. Give `cfg` growth_L1 and growth_L2 at its own ages[, or build it with opal_config(min_age = 0)]." |
| `init_from_units` | E | *(proposed, #301)* `init_from()` was given a fit that was made from a configuration with another unit of length, mass or numbers than `cfg` (section 6.1; both engines) | "init_from(): the fit and `cfg` are in other units: {setting} \"{unit}\" in the fit, \"{unit}\" in `cfg`. Values are not converted: give the values of `cfg` in the units of the fit, and set these first: cfg <- setting(cfg, \"{setting}\", \"{unit}\")." |
| `init_from_catchability` | M | *(proposed, #302)* `catchability_unit` of the fit is another than that of `cfg` (section 5.12) | "init_from(): catchability of the fit is \"{unit}\", that of `cfg` \"{unit}\" (catchability_unit). It is converted at the estimates of the fit: {version} {q}." Versions with one `share` label in `cfg` get one value: "In `cfg` {versions} share a value: the mean over their observations, on the log scale." For a list, a fit without a configuration and a 0.2.0 fit with hyperstability: "It is converted in `cfg` at the values of the fit: {version} {q}." and "{versions} keeps the value of `cfg`, because {no observation uses it / the model cannot be calculated at the values of the fit: {reason}}." |
| `init_from_held` | M | *(proposed, #301)* `init_from()` was given a point of a profile on the new engine, and what it holds went to a row that `cfg` estimates | "init_from(): the fit is a point of a profile, which holds {estimate} = {value}. That is now only a starting value: a row of `cfg` that is estimated will be estimated. To keep it, fix the row with parameter_values(cfg, ..., estimate = FALSE)." |
| `init_from_bias_kept` | M | `init_from()` met deviations that are 0 in a fitted object and held at 0 in `parameters` (fixed, or without a row) with another bias adjustment than the fit's (section 6.1; #379); once per call. Nothing is changed | "init_from(): the fit used another bias adjustment than `cfg` on deviations that are 0 in the fit and held at 0 in `cfg` ({n} {recruitment\|initial-age} deviation(s), '{parameter}' at index {indices}: {value} in the fit, {value} in `cfg`). `cfg` keeps its own, so its starting objective can differ from the fit's although no parameter does. To use the fit's, give those adjustment rows the fit's values." followed, where `cfg` has no adjustment rows, by " Where `cfg` has no such rows, add them first with {call} and call init_from() again." *(proposed, #301)* From a fit placed by name: "init_from(): the bias adjustment is not taken from the fit, and {n} of its values differ from those of `cfg` (first: {recruitment {year} {step}\|initial age {age}}). The objective of `cfg` at its start is then not that of the fit. Set them with parameter_values(cfg, \"recruitment_bias_adjustment\", init = ) or \"initial_bias_adjustment\"." followed, where `cfg` has no such rows, by " `cfg` has no such rows; to add them first: {calls of parameter_values()}." *(proposed, #373)* From a fit of the new engine: "init_from(): `cfg` keeps its bias adjustment of the {recruitment\|initial-age} deviations. They are random effects in the fit, and the adjustment of these is not one for a penalised fit." / "init_from(): `cfg` keeps its own bias adjustment, which has other values than 0 and 1, where the fit has another one: {n} {recruitment\|initial-age} deviation(s) (`{parameter}`, mean {b}, in the fit {b})[ and ...]. To take that of the fit: init_from(cfg, fit, fixed = \"replace\")." |
| `init_from_bias_taken` | M | *(proposed, #373)* `init_from()` with a fit of the new engine changed bias adjustments to those that the fit used; once per call | "init_from(): took the bias adjustment that the fit used for {n} {recruitment\|initial-age} deviation(s) (`{parameter}`, mean {b}, was {b})[ and ...], as values and adjustment belong together. For a penalised fit opal_bias_adjust() works it out again after a refit." |
| `init_from_no_values` | M | *(proposed, #301)* `init_from()` placed a fit by name and `parameters` has estimated rows for which the fit has no value (section 6.1); once per call. They keep their `init` | "init_from(): the fit has no value for some parameters that `cfg` estimates, which keep their `init`: {labels}." |
| `init_from_fixed` | M | *(decided 2026-12-31, #373)* `init_from()`: rows that `parameters` holds fixed have other values than the fit (both engines, a fit or a parameter list); once per call. Bias adjustments are not counted | with `fixed = "keep"`, the default: "init_from(): `cfg` keeps its fixed values where the fit has others: {label} ({value} in `cfg`, {value} in the fit)[, ...]. To take those of the fit: init_from(cfg, fit, fixed = \"replace\")."; with `"replace"`: "init_from(): the values of the fit replace fixed values of `cfg`: {as above}. To keep those of `cfg`: init_from(cfg, fit, fixed = \"keep\")." |
| `config_mismatch` | E | *(proposed, #301)* `opal_estimates()` or `opal_data_weights()` was given a `cfg` that is not that of a fit of the engine "event_walk" (section 5.12a). Phases, the origin of rows and the class of the tables do not count | "{fn}(): `cfg` is not the configuration of this fit: they differ in {tables} (the order of rows and the type of columns count). The fit has its own configuration (`x$config`), so leave `cfg` out, or fit the model of `cfg`." |
| `compare_objective` | M | *(proposed, #301)* `opal_compare()` was given a fit of the engine "event_walk" and fits whose objectives have other observations or random effects (`delta` is `NA`), or other weights, priors or fixed inputs (`delta` is given) (section 5.12a); once per call, with the sentences that apply | "opal_compare(): The objective cannot be compared for '{fit}' ({terms or random effects}[ of {fleets or series, where not all differ}]): the observations, their distribution or the random effects in parentheses are not those of '{reference}'. A difference in the objective is not only a difference in fit for '{fit}' ({terms or inputs}): the weights, sample sizes, SDs, priors, rules, deviations or fixed inputs of what is in parentheses are not those of '{reference}'. The observations may differ too for '{fit}' ({terms}), by no more than the rounding to whole fish. See opal_compare(..., what = \"objective\")." The last sentence only without `what = "objective"` |
| `compare_estimates` | M | *(proposed, #301)* `opal_compare(parameters = TRUE)` met estimates that only one of two fits has, estimates in other units, or a fit without names, beside a fit of the engine "event_walk" (section 5.12a) | "opal_compare(): {n} estimates are in only one of '{fit}' and '{reference}', and are not compared: {labels}." / "... the estimates of {fits} have no names, because the fit was not made from a configuration, so they cannot be compared with those of another engine." / "... estimates that have another unit in '{fit}' than in '{reference}' are not compared: {label} ({unit}, {unit})." |
| `estimates_hessian` | M | `opal_estimates()` was asked for standard errors and the Hessian is not positive definite (section 5.12a); all standard errors are `NA` | "opal_estimates(): the Hessian at the fitted point is not positive definite. {All {n} standard errors are NA. / The standard error is NA.} Check the fit with opal_check()." |
| `estimates_at_bound` | M | `opal_estimates()` was asked for standard errors and a parameter is held at a bound (section 5.12a); all standard errors are `NA` | "opal_estimates(): {a parameter is / parameters are} held at a bound: {label (engine name)} at its {lower / upper} bound ({init = {value}, in {unit}{; years = {year}, step_in_year = {step} / ; index = {i}} / engine value {value}}{; shared with {labels}, to be fixed with it}){, ... and {k} more}. The fit is not at an interior optimum. {All {n} standard errors are NA.} {Fix it at its bound and refit: {parameter_values(..., init = <the bound>, estimate = FALSE), with the keys shown; repeat the changes you made with opal_update() / opal_update() with ..., a map and bounds}; the standard errors of the others are then valid, given the fixed value. / No fixed effect would be left after fixing {it / them}, and opal_fit() cannot refit a model without a fixed effect. / No other parameter is estimated, so there is no other standard error to get.} The `at_bound` column marks it." (with a Hessian that is not positive definite too: "; then check the refit with opal_check().") |
| `estimates_not_optimum` | M | `opal_estimates()` was asked for standard errors and the fit stopped short of its optimum, or a parameter is outside its bounds (section 5.12a); all standard errors are `NA` | "opal_estimates(): {outside the bounds: {labels} / the fit stopped about {x} standard errors short of its optimum (largest: {label})}. All {n} standard errors are NA. Continue the fit, for example with opal_fit(fit, newton_steps = 5, control = list(iter.max = 1000, eval.max = 2000)), and check it with opal_check().{ Or, to see them anyway, use opal_estimates(..., max_distance = {value}).}{ opal_check() passed because the slope is small, but a poorly informed parameter can still be some way from its optimum.}" (the control, since a fit that ran out of iterations would otherwise stop at the same limit) |
| `fit_summary_argument` | E | *(#398)* `opal_fit_summary()` was given an object without a fit, or an `se` or `selectivity` that is not `TRUE` or `FALSE` | "opal_fit_summary(): `x` has no fit; run opal_fit() first." / "opal_fit_summary(): `se` must be TRUE or FALSE." |
| `estimates_distance_override` | W | `opal_estimates()` was given a `max_distance` above 0.01 and shows the standard errors of a fit further than 0.01 from its optimum (section 5.12a) | "opal_estimates(): standard errors are shown although the fit stopped about {x} standard errors short of its optimum (largest: {label}); opal withholds them above 0.01, because they can be wrong by a factor of several." |
| `estimates_no_se` | M | `opal_estimates()` was asked for standard errors, the Hessian does not fail, and they cannot be had (section 5.12a) | "opal_estimates(): {RTMB::sdreport() failed ({error}) / the Hessian could not be computed ({error}) / RTMB::sdreport() gave no finite standard error / the sdreport you gave leaves out the uncertainty of the fixed effects (ignore.parm.uncertainty = TRUE) / opal_check() of this fit ended in an error ({error})}. {All {n} standard errors are NA.} {Check the fit with opal_check(). / opal_check() cannot pass the fit until that error is solved.}" |
| `estimates_conditional_se` | M | `opal_estimates()` was given an `sdreport` made with `ignore.parm.uncertainty = TRUE` for a model with random effects (section 5.12a); the random effects keep their standard errors | "opal_estimates(): the sdreport you gave leaves out the uncertainty of the fixed effects (ignore.parm.uncertainty = TRUE): their standard errors are NA and those of the random effects do not include it." |
| `setup_legacy_random_bounds` | M | bounds other than 0.2.0's on rows of a random-effect parameter (#242; the engine bounds fixed effects only). *(proposed, #301)* On both engines, under every preset | "Bounds of '{parameter}' are not used: it is a random effect, and the engine bounds fixed effects only." |
| `fn_integer_code_deprecated` | W | integer code passed to an exported function (#245) | "{fn}(): integer {arg} codes are deprecated; use \"{name}\"." |
| `fn_option` | E | unknown option value passed to an exported function (#245) | "{fn}(): `{arg}` must be {names}; got {value}." |
| `fn_option_length` | E | number of forms differs from the number of rows or fisheries (#245) | "{fn}(): `{arg}` must have one form per row of `{rows}` ({n}), not {m}." |
| `start_not_finite` | E | the objective or gradient at the start of a fixed-effects fit is not finite (`opal_fit()`, `opal_report()`, `opal_rtmb()`, `opal_build()`; `opal_diagnose()` reports the same lines in `start` of its result instead of stopping; #347); the random-effects explanation is unchanged | "Initial objective or gradient is not finite.\nNot finite at the start: {terms}.\nThe catches first exceed the vulnerable biomass in step {step} (model year {year}, step {k} of {m}): the fleets' harvest rates sum to {sum} ({'fleet' rate, ...}).\nB0 starts at {value} ({origin})." (each line only when its finding exists; when the report fails at the start, as under the Dirichlet-multinomial, the composition likelihoods are evaluated as multinomial for the first two lines, and the B0 line needs no report) |

### 9.7 Fitting and sampling: bias adjustment (#359) and `sigma_r` (#377)

| Id | Kind | Condition | Text |
|---|---|---|---|
| `bias_adjust_value` | W | engine "0.2.0" only: on the new one such deviations have the adjustment that they need (#361). A recruitment or initial deviation that is integrated out (`opal_fit()`, `opal_multistart()`) or sampled (`opal_mcmc()`) has a bias adjustment below 1 (below 1/m for one that m steps or initial ages share), or above 1/m when it is shared, by more than 0.001 (so a rounded 1/m passes); an absent `bias_adj_y` counts as 1 and an absent `init_bias_adj_a` as 0; deviations fixed by the map do not count, and neither does a block whose lambda (`rec`, `init_rec`) is not 1, which needs another value; once per call, and each text once per call of `opal_profile()`, `opal_grid()` or `opal_grid_mcmc()` | "[Bias adjustment below 1 for {integrated|sampled} deviations: {n of N} {recruitment|initial} deviations (`data${vector}`, mean {b}).] [Bias adjustment above 1/m for {integrated|sampled} deviations that m steps or initial ages share: {n of N} .... Their mean recruitment or initial numbers are then too low.] Integrated or sampled deviations need 1 (1/m for one that m steps or initial ages share). ..." |
| `bias_adjust_approximate` | M | the single refit of `opal_bias_adjust()` (`max_refits = 1`, the default) left `max_change` above `tolerance`; once per call, not a failure | "{fn}(): refitted once. Another refit would change the bias adjustment of any deviation by at most {change}, so the result is approximate. To refit until it settles: opal_bias_adjust(fit, {form = \"ramp\", }max_refits = 5)." |
| `bias_adjust_tolerance` | M | `opal_bias_adjust()` with `max_refits` above 1 stopped before `max_change` was within `tolerance`, or, with any `max_refits`, `max_change` is NA. The b of a poorly informed deviation can go to and fro and never settle: `opal_tune_sigma_r()` then goes half of the way, `opal_bias_adjust()` does not on purpose, because the effect is small (decided 2026-12-29, #377; ENGINE-SPEC R35) | "{fn}(): the bias adjustment has not settled within `tolerance` = {tol} after {n} refits (max_change {change})." |
| `bias_adjust_fixed` | M | `opal_bias_adjust()` changed the bias adjustment of deviations that are not estimated (those fixed at 0 get 0); once per call; also from `opal_tune_sigma_r()` | "{fn}(): changed the bias adjustment of {n} {recruitment|initial} deviation(s) to 0: {it is|they are} not estimated but fixed at 0, so {has|have} no variance to correct for." |
| `bias_adjust_argument` | E | `methot_taylor_ramp()`, `opal_bias_adjust()` or `opal_tune_sigma_r()` without a fitted `opal_obj`, an invalid `max_refits` or `tolerance`, `check_args` that `opal_check()` would refuse (unknown name or invalid value, checked before the first refit), or in `...` an argument other than `control`, `n_passes`, `newton_steps`, `check`, `check_args` and `verbose`, or one of these that `opal_fit()` would refuse (also before the first refit) | "{fn}(): `fit` must be a fitted opal_obj (see opal_fit())." |
| `bias_adjust_random` | E | the fit has estimated random effects | "{fn}(): the fit has random effects ({names}). Integrated deviations need a bias adjustment of 1 (1/m for one that m steps or initial ages share); ..." |
| `bias_adjust_prior` | E | engine "0.2.0": `lambdas$rec` (with estimated `rdev_y`) or `lambdas$init_rec` (with estimated `init_rdev_a`) is not 1, or `data$priors` has a prior with a weight other than 0 on an estimated deviation of such a block; for `opal_tune_sigma_r()` with `"ss3"` also a lambda other than 0 and 1 on a block with deviations fixed at a value other than 0 | "{fn}(): `data$lambdas$rec` is {L}. The formula b = 1 - SE^2 / sigma_R^2 takes the prior of the deviations to be N(0, sigma_R^2), so it would give the wrong adjustment. ..." New engine *(proposed, #361)*: a prior on an estimated deviation, or a weight other than 1 under the legacy preset: "{fn}(): {the {recruitment\|initial-age} deviations have a prior of their own / under the legacy preset the {...} deviations have the weight {lambda}}. The formula ... Set the model up again after {cfg <- priors(cfg, \"{parameter}\", prior = \"none\") / cfg <- weights(cfg, \"{component}\", lambda = 1)}." |
| `bias_adjust_shared` | E | engine "0.2.0" only (#361): the map gives several steps of `rdev_y`, or several initial ages of `init_rdev_a`, one estimated deviation (elements fixed by the map do not count) | "{fn}(): several {steps|initial ages} share one estimated deviation in `{parameter}`. The formula b = 1 - SE^2 / sigma_R^2 assumes one deviation per step or initial age, because the recruitment prior counts every copy of a shared one. Estimate one deviation per step or initial age, or set the adjustment yourself with opal_update(data = )." |
| `bias_adjust_shared_sd` | M | *(proposed, #361)* `methot_taylor_ramp()`, `opal_bias_adjust()` or `opal_tune_sigma_r()` on the new engine, legacy preset, with deviations that several steps or ages share | "{fn}(): under the legacy preset a deviation that m steps or ages share counts m times, so its standard deviation is sigma_r / sqrt(m), here down to {sd}, and its bias adjustment at most 1/m. Under the default preset it counts once and has sigma_r." |
| `bias_adjust_no_deviations` | E | the fit estimates no recruitment or initial deviation | "{fn}(): the fit estimates no recruitment or initial deviation, so there is nothing to adjust." |
| `bias_adjust_not_converged` | E | the largest gradient of the parameters not held at a bound is above `opal_check()`'s tolerance | "{fn}(): the fit has not converged (...), so its standard errors are not valid. ..." |
| `bias_adjust_hessian` | E | the Hessian at the fitted point, without the parameters strictly active at a bound, is not positive definite, or cannot be evaluated or factorised | "{fn}(): the Hessian at the fitted point is not positive definite, so the deviations have no standard errors. Check the fit (opal_check())." |
| `fit_sigma_r_estimated` | M | `opal_fit()` or `opal_multistart()` of a model that estimates `sigma_r` and has estimated recruitment or initial deviations as penalised fixed effects (also when only one of the two blocks is penalised; a block whose lambda is 0 is not); once per call, and once per call of `opal_bias_adjust()`, `opal_profile()`, `opal_grid()` or `opal_grid_mcmc()` (decided 2026-12-30, #377) | "`sigma_r` is estimated together with recruitment deviations that are penalised fixed effects: the estimate is far too low, or ends at its lower bound. Estimate the deviations as random effects, or fix `sigma_r`[, fit, and let opal_tune_sigma_r() find it]." (the last part only where that function accepts the fit) |
| `tune_sigma_r_prior` | M | `opal_tune_sigma_r()` with method `"update"` and a prior on `sigma_r` *(proposed, #377)* | "{fn}(): the prior on `sigma_r` is not used by method "update"; method "ss3" uses it." |
| `tune_sigma_r_argument` | E | `opal_tune_sigma_r()` with an invalid `start`, `max_refits`, `tolerance` or `limits` (an unknown `method` is `fn_option`) *(proposed, #377)* | "{fn}(): `start` must be one value of sigma_R within `limits`." |
| `tune_sigma_r_collapsed`, `tune_sigma_r_upper_limit` | E | at the lower (upper) one of `limits`, with the bias adjustment of a refit at that limit, the refit still asks for a lower (higher) `sigma_r`. This and the next three also have the class `opal_tune_sigma_r_no_estimate`, and the elements `method`, `path` (one row per refit) and `last_fit` (the last refit, whose record says that it is no estimate) (decided 2026-12-30, #377) | "{fn}(): no estimate of `sigma_r` with method "{method}". `sigma_r` collapsed: at the lower limit of {x} the refit still asks for a lower value. The data do not show more variation between the deviations than their standard errors explain, or `sigma_r` is below the limit. ..." or, when a refit on the way asked for a higher value than it was given, "... But the refit at {x} asked for a higher value, so there may be an answer above it: try that as `start`, or a higher one. ..." |
| `tune_sigma_r_uninformed` | E | the search settled, but the refits 5% below and above do not both point back to the value, or the approximate standard error of `log(sigma_r)` there is above 0.5 (decided 2026-12-30, #377) | "... The refits settle at `sigma_r` = {x}, but values far from it fit about as well (approximate standard error of `log(sigma_r)` {se}, above 0.5): the data hold little information on it. ..." |
| `tune_sigma_r_not_settled` | E | `max_refits` reached (decided 2026-12-30, #377) | "... `sigma_r` has not settled within `tolerance` = {tol} after {n} refits (last value {x}, which implies {y}; the bias adjustment still changes by {change}). Allow more with `max_refits`, or try another `start`. ..." or, when the adjustment of a deviation at a bound still moves, "... More refits will not help: the bias adjustment of {deviations} is 0 at a bound and not off it, so it goes to and fro. Widen the bounds of the deviations. ..." |
| `tune_sigma_r_failed` | E | a refit stopped with an error, did not converge, has no valid standard errors, or leaves fewer than two deviations off their bounds; or the bias adjustment of a refit beside the answer still moves by more than 0.1 after 10 refits (decided 2026-12-30, #377) | "... Refit {n}, with `sigma_r` = {x}: {reason}. Try another `start`." (with too few deviations off their bounds: "Widen the bounds of the deviations."; when the adjustment of a deviation at a bound still moves: the text of `tune_sigma_r_not_settled` for that case) |
| `tune_sigma_r_few_deviations` | E | the fit estimates only one recruitment or initial deviation; before the first refit *(proposed, #377)* | "{fn}(): the fit estimates only one recruitment or initial deviation, and `sigma_r` is the standard deviation between them. Estimate more deviations, or fix `sigma_r` at a value from elsewhere." |
| `tune_sigma_r_found` | M | an answer, once per call (decided 2026-12-30, #377) | "{fn}(): `sigma_r` = {x} with method "{method}". The approximate standard error of `log(sigma_r)` is {se}, a 95% interval of {low} to {high}. The interval describes the fit close to this value. Values well below it can still fit about as well: compare fits with `sigma_r` fixed there. [Both include the prior on `sigma_r`: they do not show what the data alone say.]" (the last sentence for `"ss3"` with a prior on `sigma_r`) |
| `tune_sigma_r_several` | W | the search settled, but a refit more than 5% away from the answer pointed away from it *(proposed, #377)* | "{fn}(): method "{method}" may have more than one answer. This is `sigma_r` = {x}, but the refit at {y} pointed away from it. Compare the results of several values of `start`." |

## 10. Open questions

1. **Default spawning fraction for the new engine** (stage 7; #235 did not
   set it). Both presets keep the legacy `f = 1` in stage 1a. Candidate:
   `0`, the same spawning biomass as 0.2.0 except at the series ends, with
   no `f = 1` special case in new models. To be carried to DESIGN.md §11.
2. **Fishery-term selectivity.** Answered for the three 0.2.0 forms by
   section 5.12a (#337); which parameterisation (SS3 patterns or opal's own)
   the stage 5 helper exposes for the other forms stays open. The decisions
   #337 took are listed at the end of section 5.12a.
3. **Split catch parts: one pulse or explicit pulses** (stage 6; #239).
   When fractions become data-driven, the parts of several catch rows in
   one fleet and step either combine into one pulse at the catch-weighted
   mean (section 4.3, `.opal_catch_pulses()`), or stay as explicit pulses,
   one per split `timing` row. This is open: which is the default, and how
   `timing` shows it.
4. **Stale split rows** (#243; #239). Answered by #243: setup checks each
   split row's step against its data row and rejects stale rows
   (`setup_calendar`, section 5.4); rebuilding is `opal_config()`'s.
5. **Unit of `index_creep`** (#240). As in 0.2.0, creep is an increment per
   row of the index in time order, so its meaning changes with the series'
   row frequency (quarterly or annual). A fishery-term unit (per year) is a
   question for a later stage; per-year creep would be a new parameter
   name, not a new meaning of `index_creep` (#243, gap C10).
6. **Plus group of the model length grid** (#241; numerical change, stage
   1b or later). 0.2.0 truncates each age's length distribution to the grid
   and renormalises it (`get_pla()`), so fish beyond the grid are spread
   over it rather than put in the last bin (SS3 puts them in the last bin).
   Stage 1a keeps this (invariant 5) and warns when the grid ends below the
   largest fish (`setup_bins_grid_short`). Should a later stage accumulate
   the tails into the end bins? Answered by
   #304 (2026-12-30): yes, under the default preset, by the setting
   `length_grid_tails` (section 5.2), once the new engine is the default one.

7. **Time-varying selectivity (stage 5).** How deviations address a named
   slot, and what a deviation SD defaults to in cm (section 5.12a states the
   scale, the estimation scale of the row).
8. **Partition offsets (stage 11a).** Whether the offsets of a group on log
   or logit selectivity slots are multiplicative or on the estimation scale
   (the lean: on the estimation scale, 0 = none, as section 5.9 says for
   groups within a version).
9. **Decided: the double normal joiners stay as they are** until stage 5
   looks at them again (DESIGN.md §9). They depend on the unit of the grid
   (found by the #337 review): `20 / (1 + abs(t))`, as in Stock Synthesis
   pattern 24, carries the unit of `t`. An age-based curve therefore differs
   between ages in quarters and ages in years: usually by about 0.002 or less
   for broad limbs (half-widths above about a year), and by up to 0.036 where
   a limb is steep (13 of the 16 double normal fleets of the bundled
   `io_yft_age_sf_fit` exceed 0.002). When the peak is close to the last age
   the difference has no such limit. Length-based curves differ by less than
   0.001 between cm, mm and inches, except where a limb is narrower than a
   length bin: on `opal_baseline`, one fleet differs by 0.002 between cm and
   mm and by 0.04 between cm and inches.

### Decided changes for the new engine

These are the decided changes that affect the tables of this specification;
DESIGN.md §9 has the full list with the reasons. None is in this version. The
issue named makes each change. "Default" and "legacy" are the presets. The
papers cited are listed at the end of `dev/ENGINE-SPEC.md`.

- `add_to_comp` is added in proportion units, `(p + a) / (1 + n_bin * a)`,
  under the default preset. The multinomial and the Dirichlet keep it on both
  the observed and the predicted proportions (#352).
- Dirichlet-multinomial (Thorson et al. 2017), default preset: fitted to
  unrounded data, with `add_to_comp` added to the predicted proportions only.
  This differs from Stock Synthesis (Methot and Wetzel 2013), which adds
  `addtocomp` to the data too. The legacy preset keeps the rounding (#300).
- A value shared by several elements has one prior under the default preset;
  the legacy preset keeps one per element (#300).
- The default prior on the uncentred q under the default preset is lognormal
  with an SD of 5 on the log scale, not 1.5 (final since 2026-12-31, after a
  trial on real models). The legacy preset keeps the centred q (#302). The default preset
  gets the uncentred q together with the new engine as the default engine,
  because the 0.2.0 engine has the centred one only.
- The harvest-rate cap limits the largest harvest rate at age, summed over
  fleets, with one factor per removal event, under both presets. Under the
  default preset the catch penalty reads the same quantity, and the catch that
  is lost because a fleet's selectivity finds almost no fish; the legacy preset
  keeps the sum of the fleets' rates. The scale of the penalty and the
  sharpness of the cap are open (#351).
- Under the default preset the youngest age class does not count in spawning
  output, neither in B0 nor in the walk; the legacy preset keeps the rule of
  0.2.0, which counts it in B0 only (#299).
- The recruitment deviation map (`"per_step"`, `"per_year"`, and
  `"per_event"` with one `recruitment` row) moves from stage 7 (the stage
  `stage_recruitment` names) to stage 1b. Under the default preset a fixed
  deviation is left out of the penalty and tied ones count once (#361).
- The bias adjustment (Methot and Taylor 2011) follows the estimation mode: 1
  for deviations that are random effects or sampled, where each counts once in
  the penalty. A deviation fixed at 0 has none, and one fixed at another value
  keeps the adjustment it came with, as `opal_bias_adjust()` does now (#361).
- A composition sample in a step where its fleet has no catch is compared,
  under the default preset, with the numbers at age times the fleet's
  selectivity. This version and the legacy preset do that only for a fleet
  without any catch, such as a survey; for a fleet with catch in other steps
  the legacy preset keeps the flat composition (#298, #300).

## 11. Issues implementing this specification

| Issue | Implements |
|---|---|
| #238 | section 3, `opal_data()`, messages 9.1 |
| #255 | named units in section 3 (`opal_units()`), their 9.1 messages; the model's unit settings (5.2) and observation-unit conversion (5.12) as text for #239 and #243 |
| #239 | `calendar`, `settings` (including the model's units), `opal_config()` skeleton and round trip, `catch_method`, data-row timing and catch split shares in `timing`, consecutive seasons (3.5, 4.1-4.3, 5.1, 5.2, 5.13, 6.1) |
| #240 | `parameters`, `likelihood`, `phases`, units (5.9, 5.10, 5.12, 5.14) |
| #241 | `timing` (spawning rows), `versions`, `version_map`, `recruitment`, `spawning`, `partitions`, `outputs` (5.3-5.8, 5.11); the model length grid and the composition-bin mapping rule (5.2); `config_bins_no_common_width`, `setup_bins_rebinned`, `setup_duplicate`, `setup_version_overlap` |
| #242 | `opal_from_legacy()`, legacy preset, adapter, messages 9.6 (section 8) |
| #243 | `opal_setup()`, `opal_obj(setup)`, the form registry, messages 9.4-9.5, observation-unit conversion (5.12), the stage 1a reservations' text and stage checks (5.4-5.10, 7.2) |
| #244 | verbs (6.2), messages 9.3 |
| #245 | section 7 |
| #246 | `biology()`, data-driven defaults and default priors (5.2, 5.9, 6.1), `config_biology_missing`, `config_biology`, `config_biology_default`, `config_default_derived`, `config_default_priors`, `config_default_likelihood`, `config_b0_not_derived`; the default Dirichlet-multinomial (5.10); `opal_data_weights()`, `weights_fit` |
| #247 | IO yellowfin long tables in the section 3 layout |
| #248 | IO yellowfin vignette |
| #337 | selectivity parameters by name and in natural units (5.12a; #337 step (b) implements) |

## Appendix A. Engine notes for stage 1b

The stage 1b engine is specified in `dev/ENGINE-SPEC.md`, which wins where these notes differ.

Not stage 1a work: findings of the milestone 1 prototypes, for the stage 1b
engine. Evidence in the sandbox reports
(`orchestration/opal-milestone-1/prototypes/*/report.md`).

| Topic | Note |
|---|---|
| State | `N[age, p]`, flat partition axis over `partitions` rows; same tape and run time as an age-only state for one partition |
| Time | State carries the current step only; history (`get_numbers()`) rebuilt after the fit in one plain-R pass on request |
| Transitions | On index sets built in R from the partition table; no dense partition-by-partition matrices on the scalar tape |
| Movement | Per group (sex) as one atomic `.opal_matmul()` product; age-varying movement as scalar vector sums; never atomic per age |
| Age-length key | Atomic products by default, batched per biology version and sex |
| Biology versions | Exact per distinct fraction; interpolation when many (section 4.5); interpolate once per (fleet, fraction), not per pulse |
| Continuous F | Baranov in log F, 3 coupled Newton steps from Pope's start, atomic products in the Newton Jacobian; smooth cap on each iterate (`x <- c - log(1 + exp(10 (c - x)))/10`, `c = log(f_cap)`) plus a lognormal catch penalty (`catch_penalty_cv`); catch weights per section 4.6 |
| Pope | Cost proportional to pulses; does not converge to Baranov as pulses grow |
| sdreport | A fixed re-tape of 10 to 17 s plus about 2 ms per ADREPORTed value on IO yellowfin; keep the default set small, per-partition opt-in; full history from draws in plain R |
| MCMC | After stage 1b (#365): no optimiser bounds, and a proper prior on every sampled parameter. Today `opal_mcmc()` passes the bounds to the sampler. The default prior for logistic slopes is open (DESIGN.md §11). Estimated F is a different model, not a solver option |

# 'Opakapaka Stock Assessment Parameters

A list of parameter values for the opakapaka stock assessment model,
extracted from a fitted Stock Synthesis 3 (SS3) model. The growth
parameters are converted to opal's parameterization; the selectivity
parameters are SS3's. Contains growth parameters, recruitment
deviations, selectivity curves, and other model parameters. They are not
opal starting values as they are; see the note.

## Usage

``` r
opaka_parameters
```

## Format

A list with 14 named elements containing parameters extracted from SS3
model optimization, with the growth parameters converted to opal's
parameterization.

## Source

Extracted from Stock Synthesis 3 parameter file (`ss.par`) and control
file (`control.ss_new`). Growth parameters converted from standard VB to
Schnute parameterization with A1 = 1, A2 = n_age.

## Details

### Parameter structure (14 list elements)

**Stock parameters:**

- log_B0:

  Log initial recruitment/biomass (SS3's LN(R0)), as estimated by SS3

- log_h:

  Steepness parameter (log-scale): log(0.76) = -0.274

- log_sigma_r:

  Recruitment standard deviation (log-scale): log(0.52) = -0.654

**Observation model parameters:**

- log_cpue_q:

  CPUE catchability coefficients (log-scale). Vector of length 2 (Comm
  fleet, ResFish survey), as estimated by SS3.

- cpue_creep:

  CPUE creep adjustment: 0

- log_cpue_tau:

  Extra CPUE standard deviation, combined in quadrature with the
  standard errors of the data (log-scale): -Inf (none)

- log_cpue_omega:

  CPUE hyperstability exponent (log-scale): 0 (an exponent of 1)

**Recruitment deviations:**

- rdev_y:

  Recruitment deviations by year (75 elements, annual timesteps
  1949-2023). Extracted from SS3 estimated main recruitment deviations.

**Selectivity parameters:**

- par_sel:

  Selectivity parameters matrix (3 fisheries x 6 columns).

  - Fleet 1 (Comm): Logistic. Cols 1-2 = inflection (about 36 cm), 95\\

  - Fleet 2 (Non_comm): Logistic (fixed). Cols 1-2 = inflection (40 cm),
    95\\

  - Fleet 3 (ResFish): Double-normal (SS3 pattern 24). Cols 1-6 = peak
    (about 21 cm), top_logit, ascend_se, descend_se, start_logit (-999,
    an SS3 code; see
    [`convert_ss3_selex_to_rtmb()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/convert_ss3_selex_to_rtmb.md)),
    end_logit.

**Growth parameters (Schnute parameterization, log-scale):**

- log_L1:

  Log of length at reference age A1 = 1 (opal internal), corresponding
  to SS3 age 0: log(6.0) = 1.792

- log_L2:

  Log of length at reference age A2 = 44 (opal internal), corresponding
  to SS3 age 43: log(67.498) = 4.212

- log_k:

  Log of von Bertalanffy growth coefficient: log(0.242) = -1.419

- log_CV1:

  Log of CV at young ages: log(0.085) = -2.465

- log_CV2:

  Log of CV at old ages: log(0.085) = -2.465. Equal to log_CV1, giving
  constant CV across all lengths.

## Note

These are raw inputs:
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
does not build a model from them as they are.
[`opaka_quickstart_inputs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_quickstart_inputs.md)
makes the starting values from them: it converts `par_sel` from SS3's
natural values to opal's selectivity parameters, starts `log_B0` at 9
(the value here is SS3's log R0), sets `log_cpue_tau` to `log(0.1)`,
repeats `cpue_creep` and `log_cpue_omega` for the two indices, uses the
first recruitment deviation for the initial age structure
(`init_rdev_a`), moves the other deviations one year earlier (the last
is 0), and adds `log_lf_tau` and `log_init_F_f`.

## See also

[`opaka_quickstart_inputs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_quickstart_inputs.md)
for the starting values made from these parameters,
[opaka_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_data.md)
for the corresponding data object,
[opaka_lf](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_lf.md)
for length frequency composition data.

## Examples

``` r
if (FALSE) { # \dontrun{
  data(opaka_parameters)
  str(opaka_parameters)
  # Access growth parameters on real scale
  exp(opaka_parameters$log_L1)   # L1 = 6.0 cm
  exp(opaka_parameters$log_L2)   # L2 = 67.5 cm
  exp(opaka_parameters$log_k)    # k = 0.242
  # Steepness
  exp(opaka_parameters$log_h)    # h = 0.76
} # }
```

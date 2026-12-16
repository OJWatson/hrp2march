# Build the parameters of one run

Sets up the age and biting-heterogeneity grid, the strain layer,
hrp2malaRia's human and mosquito constants, the diagnostics, and the
start state. The start is the model's equilibrium without seasonality,
with every strain detected and full adherence (as the burn-in of the
reference runs), and with deleted strains at `init_freq`. The result
goes to
[`hrp2march_run()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_run.md).

## Usage

``` r
hrp2march_parameters(
  EIR = 20,
  K = 5,
  n_age = 120,
  n_het = 5,
  max_age = 100,
  ft = 0.4,
  rdt_det = 1,
  rdt_nonadherence = 0,
  microscopy_use = 0,
  tt = 0,
  switch_threshold = NA,
  switch_delay = 0,
  switch_microscopy_use = 1,
  season = NULL,
  season_t0 = 0,
  fitness = 1,
  init_freq = 0.06,
  nmf = FALSE,
  fever_age_breaks = c(-0.1, 1, 2, 3, 4, 5, 7, 9, 11, 13, 15, 20, 25, 30, 101),
  annual_nmf = c(2.235, 1.841, 1.503, 1.175, 0.928, 0.67, 0.486, 0.512, 0.475, 0.429,
    0.652, 0.747, 0.804, 0.789),
  nmf_multiplier = 1,
  ibm_version = "0.2.2",
  ica_var = TRUE,
  imm_state = TRUE,
  n_q = 9,
  tail_r = 1
)
```

## Arguments

- EIR:

  hrp2malaRia's `EIR` input, per year: it sets the mosquito density by
  hrp2malaRia's formula. The realised EIR is an output (`eir_adult`
  matches hrp2malaRia's `S.dEIR` x 365). With seasonality the density is
  kept and emergence varies around it, as in hrp2malaRia, so the
  realised annual EIR shifts.

- K:

  strain-count cap (at least 3): levels hold 1 to K - 1 strains, and a
  tail holds K or more. The cost grows linearly in K.

- n_age:

  number of age groups after the first d.E (12) days of life, which have
  a group each, so the grid has `n_age + 12` groups. The default is
  accurate; `n_age = 12` is a coarse grid for quick checks.

- n_het:

  number of biting-heterogeneity classes (Gauss-Hermite nodes of the
  log-normal).

- max_age:

  oldest age in years, hrp2malaRia's `max.age`.

- ft, rdt_det, rdt_nonadherence, microscopy_use:

  the diagnostics: the share of fevers for which treatment is sought,
  the chance an RDT detects a host with only deleted strains, the share
  of non-adherence to a negative test (treated anyway), and the share of
  cases tested by microscopy. Each is a single value, or a vector of
  values at the knot times `tt` (days). A value holds from its knot
  time, that is from day `tt + 1`, so hrp2malaRia's value for day d of a
  run is the knot at time d - 1.

- tt:

  knot times in days, the first 0 and increasing, for time-varying `ft`,
  `rdt_det`, `rdt_nonadherence` and `microscopy_use`.

- switch_threshold, switch_delay, switch_microscopy_use:

  hrp2malaRia's threshold switch. Once the share of the last 365 days'
  clinical cases that carry only deleted strains exceeds
  `switch_threshold` (`NA`: no switch), microscopy use becomes
  `switch_microscopy_use` after `switch_delay` years. The window must
  hold a full 365 days, so the switch cannot trigger before day 366.

- season:

  `NULL` for no seasonality, or 365 daily multipliers of mosquito
  emergence for the days of the year 1-365, for example from
  [`seasonality_profile()`](https://ojwatson.github.io/hrp2march/reference/seasonality_profile.md).

- season_t0:

  hrp2malaRia's global time (days) at the twin's time 0, which sets the
  day of the year the run starts on: its time at seeding for the
  reference runs' staging (burn-in, then continuation), 0 for a fresh
  run.

- fitness:

  relative fitness of deleted strains (hrp2malaRia's `fitness`): it
  weights their share of the reservoir when a new infection's strain is
  drawn.

- init_freq:

  deleted share of strains at the start, assigned to strains
  independently.

- nmf:

  include non-malarial fevers (hrp2malaRia's `include.nmf`).

- fever_age_breaks, annual_nmf, nmf_multiplier:

  hrp2malaRia's `fever.age.breaks` (years), `annual.nmf.per.age.bracket`
  (fevers per person per year, for each of which treatment is sought
  with probability `ft`) and `nmf.multiplier`.

- ibm_version:

  the hrp2malaRia behaviour to follow, `"0.2.2"` (the default) or
  `"0.2.3"`. Version 0.2.3 fixes these: newborns are bitten at their own
  rate, not their predecessor's, for their first d.E (12) days; hosts
  who died within the d.gam - 1 days the reservoir looks back no longer
  count in it (0.2.2 counts them, and A hosts with a newborn's immunity,
  so fully infectious); a new infection's strain is drawn from the
  reservoir d.E + delay.mos days earlier, not delay.mos; under-5 cases,
  severe cases and deaths count ages below 5 years, as their denominator
  does (0.2.2: up to 5 years and a day); the top fever age band is open
  ended.

- ica_var:

  carry the within-cell variance of clinical immunity (a boost renewal
  process) and take the clinical probability phi as its mean over a
  log-normal with that variance, and the same for severe immunity, with
  severe probability theta over an atom at zero (the never-boosted
  share) plus a gamma for the rest. `FALSE`: phi and theta at the cell's
  mean immunity.

- imm_state:

  carry clinical, blood-stage and severe immunity by infection state,
  with phi and theta by the source state of the infection and detection
  and infectiousness of A and U hosts at their own blood-stage immunity.
  `FALSE`: cell means.

- n_q:

  normal quadrature nodes for the variance closure.

- tail_r:

  shape of the strain-count tail (counts of K or more), a single value
  or one for each of the states D, A, U and T: the size r of a negative
  binomial for the count above K, so the share of the tail at exactly K
  is (1 + x / r)^-r for a tail mean of K + x. 1 (the default) is the
  shifted geometric; larger r is closer to Poisson.

## Value

A named list of the model's inputs, followed by its start state (`S0`,
`P0`, `a0`, ... `rd0`), to pass to
[`hrp2march_run()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_run.md)
or to
[`dust2::dust_system_create()`](https://mrc-ide.github.io/dust2/reference/dust_system_create.html)
with
[hrp2march_generator](https://ojwatson.github.io/hrp2march/reference/hrp2march_generator.md).
`n_age` in the list is the number of groups of the whole grid, daily
groups included. The diagnostics are held as values at the knots (`tt`,
`ft_v`, `rdt_v`, `mic_v`, `nad_v`).

## Details

Solving the start state is the slow part of a scenario: tens of seconds
at the default grid (`K = 5`, `n_age = 120`, `n_het = 5`) and a couple
of seconds for a small one such as `n_age = 12, n_het = 2, K = 3`. The
start depends on `EIR`, the first value of `ft`, `init_freq`, `nmf` and
the grid and closure settings. It does not depend on `rdt_det`,
`rdt_nonadherence`, `microscopy_use`, `fitness`, the switch or `season`,
so those elements of the returned list (`rdt_v`, `nad_v`, `mic_v`,
`fitness`, `sw_*`, `seas`) can be changed afterwards to rerun the same
start under other diagnostics.

## Examples

``` r
# a small grid, for speed
pars <- hrp2march_parameters(EIR = 20, n_age = 12, n_het = 2, K = 3)
pars$n_age
#> [1] 24

# strong selection, with microscopy replacing the RDT once deletion-only cases pass 5% of cases
hrp2march_parameters(EIR = 20, rdt_det = 0, switch_threshold = 0.05, switch_delay = 1,
                     n_age = 12, n_het = 2, K = 3)$sw_thr
#> [1] 0.05

# the treatment rate steps from 0.4 to 0.6 after one year
pars <- hrp2march_parameters(EIR = 20, tt = c(0, 365), ft = c(0.4, 0.6),
                             n_age = 12, n_het = 2, K = 3)
```

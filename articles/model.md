# How the twin is built

hrp2march is a deterministic (mean-field) twin of hrp2malaRia, the
individual-based model (IBM) of the spread of pfhrp2/3 deleted malaria
parasites. It is written in odin2 and run with dust2. It takes the IBM’s
daily process order and constants and replaces its people by expected
numbers in cells, so one run gives one answer. Because the twin follows
an infected host’s strains and the treatment decision, RDT switches are
simulated directly, and prevalence, clinical, severe and fatal malaria
and the deleted share all come from one internally consistent model.

This article describes how the twin is built and where it follows
hrp2malaRia. The validation article checks the twin against runs of the
IBM, claim by claim.

## The state and the day

Humans sit in cells of age and biting heterogeneity. A cell holds the
expected number of people in each of six states: susceptible (S),
clinically diseased (D), asymptomatic (A), subpatent (U), treated (T)
and in prophylaxis (P). Hosts in D, A, U and T carry a strain layer
(described below). Each cell also carries mean immunities, within-cell
variances of immunity, and the masses of immunity by state. Mosquitoes
are three compartments (susceptible, exposed, infectious) with delay
lines for the infectious reservoir, new inoculations and the switch
window.

At the default grid (`n_age = 120`, `n_het = 5`, `K = 5`) the state has
about 64,000 numbers, and a 20 year run takes tens of seconds on one
core.

A day follows the IBM’s order:

1.  Bites and infection of S, D, A and U hosts, with the new strain
    added and the treatment decision.
2.  Progression of the uninfected: T to P to S, and D to A to U to S,
    which can chain within a day.
3.  Non-malarial fevers.
4.  Strain loss.
5.  Ageing, death and births.

The progression probabilities are the IBM’s durations (D 5, A 195, U
110, T 5, P 25 days) as daily chances, with the chains solved exactly.
As in the IBM, a bitten host can be infected only if it is in S, D, A or
U that day, and a host loses a strain only while it carries more than
one, so every host in D, A, U and T carries at least one strain.

## Age, heterogeneity and demography

**Age groups.** The first `d.E` = 12 days of life have a group each, so
everyone moves on every day. After them, `n_age` groups are spaced
evenly in log(1 + age) up to `max_age` = 100 years, with a boundary at
each of 0, 1, 2, 5, 10, 15, 20, 21, 30, 40, 60, 80 and 100 years so that
the IBM’s reporting windows (under 5, 2-10, the mothers aged 20-21) fall
on group edges. The grid is fine at young ages because the chance of
severe disease is convex in immunity. The default grid has 132 groups.
At 120 groups every baseline output is within 0.06% of the same model at
240, and at 60 within 0.33%.

**Second-order ageing.** A group’s outflow to the next carries the state
shares and mean immunity at the group’s upper edge, extrapolated
linearly from the group below (less half a day’s ageing), instead of the
group’s own values. One limiter per cell scales all the state slopes, so
the edge shares sum to one and stay at least half the group’s, and the
strain layer moves in proportion within each state. The population’s
flows and age distribution are those of the exact exponential, and the
grid error is second order in the group width.

**Heterogeneity.** Biting is log-normal across hosts, on `n_het` = 5
Gauss-Hermite nodes. hrp2malaRia’s `zeta.sd` (1.67) is a variance. A
host’s biting rate also has an age factor.

**Demography.** The population is closed with a constant death rate (a
mean life of 21 years) and births equal to deaths, which gives an
exponential age distribution.

**Newborns.** hrp2malaRia’s bites use each person’s biting rate `d.E`
days back, so a newborn is bitten at the rate of the person it replaced
for its first 12 days. With `ibm_version = "0.2.2"` the heterogeneity
index of the daily groups is then the predecessor’s class: a log-normal
with the death-weighted mean and spread of the dead’s age factor times
their zeta, on the same nodes. At day 12 newborns take their own class,
shared out by the node weights. With `ibm_version = "0.2.3"` newborns
are bitten at their own rate and nothing is mixed. Newborns start as if
just boosted (hrp2malaRia sets their last bite and infection times to
their birth day), so along the daily groups the chance a boost is
allowed is one minus the cohort’s boosts over the last `u - 1` days.

## Mosquitoes and the reservoir

Mosquito emergence is `mv0 mu0`, with `mv0` the IBM’s equilibrium
density for the input EIR. Mosquitoes feed, become infected from the
infectious reservoir, incubate for `delay.mos` = 10 days and die as in
hrp2malaRia.

The infectious reservoir is the humans’ infectiousness `d.gam` = 12 days
back. D, T and U hosts contribute their state’s infectiousness, and A
hosts one between U’s and D’s that depends on their own blood-stage
immunity.

**Mosquitoes carry no strain type in hrp2malaRia.** A new human
infection’s strain is drawn from the human reservoir’s deleted share
`delay.mos` days earlier, with the deleted share weighted by `fitness`.
The twin keeps a delay line of the two reservoir totals, so it needs no
two-strain mosquito compartments.

## Immunity

The twin follows the IBM’s four acquired immunities: pre-erythrocytic
(`IB`), clinical (`ICA`), blood-stage (`ID`, which sets detection and
infectiousness) and severe (`IVA`), and maternal clinical (`ICM`) and
severe (`IVM`) immunity, which are taken from the mean of the 20-21 year
old mothers as in the IBM. Each is stored as a mean over its cell, with
exponential decay, and exponential prophylaxis as in hrp2malaRia (no
Weibull chain).

**Refractory boosts.** Past the daily groups, a bite boosts `IB` with
probability `1 / (1 + p (uB - 1))`, with `p` the daily bite chance. An
infection boosts `ICA` or `ID` with
`1 / (1 + h (u - 1) (1 - pT) (1 - pf)^(u / 2))`: hosts boosted in the
window and since sent to T are not infectable, `h` is the infection
chance, `pT` the share of infections ending in T, and fevers move D and
A hosts to T on about `u / 2` days of the window.

**Within-cell spread of clinical immunity (`ica_var = TRUE`).** The
chance of clinical disease phi is convex at high immunity, so phi at the
cell mean understates clinical cases by 1.5-2% at EIR 50-200. The twin
carries the within-cell variance of `ICA`. The variance decays as `ICA`
squared and gains each day the mean boost times the Fano factor of the
boost renewal process: the refractory period `uC - 1`, then the time
left in T and P, then a geometric wait at the infection chance. phi is
its mean over a log-normal with that mean and variance, on `n_q` = 9
normal nodes.

**Immunity by infection state (`imm_state = TRUE`).** `ICA`, `ID` and
`IVA` are carried as masses in each of the six states and move with the
hosts: infected hosts take their boost, clinical cases carry the
low-immunity side of their source state, and each state ages with its
own edge mean. phi is taken by the source of the infection (S, A or U)
at that state’s mean `ICA`. Detection and infectiousness of A hosts, and
PCR detection of U hosts, use their own state’s mean `ID`. Maternal
immunity uses the cell mean. These mean immunities match those of the
IBM’s people: for example S hosts’ `ICA` is 21% below the cell mean in
under-5s at EIR 1 and 7% at EIR 200. With both switches off the twin is
the cell-mean model.

## Strains

hrp2malaRia gives each person counts of wild-type and deleted strains.
Every new infection adds one strain, drawn from the lagged reservoir. A
host with more than one strain loses each at rate `1 / (d.A + d.U)`
while it is in D, A, U or T, and the last strain is never lost. T to P,
U to S and death clear every strain. A host’s infectiousness is split
pro rata, so the deleted reservoir gets `nD / n` of it.

In the IBM host transitions depend on a host’s composition only through
whether no wild-type strain is present at a treatment decision (a new
infection or a non-malarial fever). The deleted count never changes a
transition: it sets only the reservoir split `nD / n`.

**Representation.** Each infected state, in each cell, is indexed by the
total strain count `n` (levels 1 to `K - 1` exact, and a tail for `K` or
more) and whether any wild-type strain is present. Per level there are
arrays for hosts with no wild-type strain (`a`), hosts with a wild-type
strain present (`b`) and, for those, the summed deleted count (`bD`), a
mean rather than a distribution. In the tail the model keeps the summed
strain count in each class. The cost is linear in `K`, where a
two-dimensional count grid would be quadratic.

**Closures.**

- The chance of exactly one wild-type strain, given `n` and the deleted
  mean, comes from a zero-truncated binomial in the wild-type count
  (exact for `n` up to 2), read from a bilinear table. The
  deleted-moment update needs nothing else.
- The tail’s count is shifted-geometric from the tail mean, or a
  negative binomial of shape `tail_r`, and every tail host loses a
  strain with a probability common to both classes, so the tail’s total
  flows do not depend on class.
- The tail’s reservoir split is pooled over both classes,
  `sum(nD) / sum(n)` times the tail mass. It is exact when strain labels
  are neutral, which matters: a split that is not neutral manufactures
  selection. Under neutrality every level and the tail keep the same
  deleted share.

**The cap `K`.** In a single-cell test (fixed infection hazard, clinical
probability and deleted share of inoculations, against an exact
two-dimensional grid) the error in the selection signal, the log-odds
gain of the deleted share, falls with `K`. At `K = 3` it is at most 4%
in most cells, at `K = 5` at most 5% in most with a worst of 15% in
cells of high hazard and low clinical probability, and at `K = 8` at
most 2% in most with a worst of 8%. The remaining error is the tail’s
split at high hazard, where the true signal is also smallest. The
whole-model strain-cap claim in the validation article compares the
selection coefficient at several `K`.

## Treatment, diagnostics and fevers

**Detection and treatment.** A host with a wild-type strain after a new
infection is detected by the RDT whatever else it carries, and for an S
or U host only the new strain is tested. A host with deleted strains
only is detected, and so treated, with probability

`qd = 1 - (1 - rdt_det) (1 - rdt_nonadherence) (1 - microscopy_use)`,

times `ft`. A clinical case is treated with probability `ft` times its
detection.

**Time-varying inputs.** `ft`, `rdt_det`, `rdt_nonadherence` and
`microscopy_use` take values at knot times `tt` (days), held constant
between knots by odin2’s `interpolate()`. A knot at time `t` holds from
day `t + 1`, so hrp2malaRia’s value for day `d` of its run (its inputs
are one value per day) is the twin’s knot at time `d - 1`. A constant
series reproduces the scalar run bit for bit, and a step equals stopping
and restarting from the saved state with the new value.

**The threshold switch.** hrp2malaRia keeps each day’s clinical cases,
and those carrying only deleted strains, over the whole population in a
365-day window that it empties at seeding. At the start of each day with
the window full (from day 366), if the window’s share of deletion-only
cases exceeds `switch_threshold`, the switch triggers that day. From
`round(365 x switch_delay)` days later, that day included, microscopy
use is `switch_microscopy_use`. The twin keeps the same window of its
expected daily cases and applies the same rule on the same days, so it
triggers where the expected share first crosses the threshold. A run
with the switch equals one without it whose microscopy use steps on the
switch day.

**Non-malarial fevers (`nmf = TRUE`).** Each day, after infection and
progression and before strain loss, every host has a fever with
probability `1 - exp(-r / 365)`, with `r` from hrp2malaRia’s age bands
(`fever.age.breaks`, `annual.nmf.per.age.bracket` times
`nmf.multiplier`), averaged over each age group. Treatment is sought
with probability `ft` (hrp2malaRia 0.2.2). A host in D or A with a
wild-type strain goes to T with its strains with probability `ft`, and
otherwise with probability `ft` times `qd`. A host in S goes to P, and
one in U to T with its strains, with probability `rdt_nonadherence`
times `ft`. T and P are untouched, and treatment of a fever is not
counted as incidence. The refractory and variance closures take a
treated fever as the chance a D or A host is sent to T.

## Severe disease and deaths

Severe disease and deaths are outputs only: they do not feed back into
the dynamics. They follow hrp2malaRia 0.2.0, which follows
malariasimulation’s severe disease.

Every new infection of an S, D, A or U host is severe with probability

`theta = theta0 (theta1 + (1 - theta1) / (1 + fv ((IVA + IVM) / IV0)^kV))`,

with `fv = 1 - (1 - fv0) / (1 + (age / av)^gv)`. `IVA`, the acquired
severe immunity, is boosted like `ICA` (refractory `uV`) and decays at
`d.VA`; `IVM` is maternal. Unlike malariasimulation, there is no +0.5
offset, as for hrp2malaRia’s phi. Severe disease is independent of
whether the infection is clinical or treated.

`IVA` is carried as `ICA` is: a cell mean, with `ica_var` its
within-cell variance (with the same boost renewal Fano factor at its
refractory period), and with `imm_state` its masses by state, where
clinical cases carry `ICA`’s low-immunity ratio (the two are boosted by
the same infections and decay at the same rate). theta is taken by
source state at that state’s mean `IVA` plus the mean boost and `IVM`.

Within a cell `IVA` is a decayed count with an atom at exactly 0, the
hosts never boosted, which carry 15-85% of severe cases at EIR 2. The
twin carries the never-boosted share `p0` too (aged as `IVA`: in the
daily groups it leaves at the infectable share once a boost is allowed,
and beyond them all such hosts are in S). With `ica_var` theta is taken
over an atom at 0 (with `imm_state`, a share `min(p0 N / S, 1)` of S
hosts) plus a gamma for the boosted hosts, with their conditional mean
and the variance about their state means from the cell’s variance, on
the 9 normal nodes by the Wilson-Hilferty cube. Every host, the atom
included, takes the mean boost. theta at the mean `IVA` would give about
9% fewer severe cases at all ages.

Deaths follow postie. A new infection causes a death with probability

`theta (0.58 p + 1 - p) 0.2244`,

where `p` is the share treated and
`0.2244 = (0.8 x 0.065 + 0.2 x 0.60) / 0.8 / (0.1 x 0.58 + 0.9)`. The
constants are postie’s: hospitalised severe cases are 80% of all severe
cases, with case fatality 0.065 in hospital and 0.60 outside, and
treatment cuts the risk of death by a relative 0.58 against a baseline
coverage of 0.1. The hrp2-specific part is `p`, which is `ft` times the
infection’s detection: 1 if a wild-type strain is present after the new
strain (for S and U hosts, only the new strain), else `qd`. So a
deletion-only case that the RDT misses raises deaths.

## Seasonality

Seasonality is off by default. Mosquito emergence `mv0 mu0` is
multiplied by the day’s value of an annual profile (`season`, for days
of the year 1-365).
[`seasonality_profile()`](https://ojwatson.github.io/hrp2march/reference/seasonality_profile.md)
builds the profile from the seven Fourier terms `ss` as hrp2malaRia’s
`seasonality()` does: normalised to mean 1 and floored at 0.001. The
IBM’s mosquito step to global time `T` takes day `T mod 365 + 1`. In a
continuation call hrp2malaRia’s `theta` keeps the burn-in’s phase (only
when `ss` is given again), so the twin’s time 0 is given as the IBM’s
global time at seeding (`season_t0`).

The density `mv0` is kept, so the realised annual EIR falls under strong
seasonality: adult EIR by 11% in the twin and by 10 to 15% in the IBM
for Haut-Katanga’s profile at EIR 5 and 50, and by 0.4% for Equateur’s
milder profile.

There is no exact periodic start. `hrp2march_run(burn_years = )` runs
hrp2malaRia’s burn-in (every strain detected, fitness 1, no switch) from
the non-seasonal start at the same density, then empties the switch
window. The cycle repeats to 0.1% in PfPR 2-10 and clinical incidence
after 15-19 years for the strong profile (0.3-0.45% after 10, 1-1.6%
after 5) and after 3-4 years for the mild one. The slow part is immunity
settling to the lower annual transmission. A start from the non-seasonal
equilibrium at the matching annual EIR shortens this to 11 years at EIR
5.

## The start state

[`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md)
solves the model’s equilibrium for the input EIR and the first value of
`ft`, with every strain detected and full adherence, as hrp2malaRia’s
burn-in runs. With fevers on, the start is the fevers-on steady state at
the IBM’s fever-free mosquito density. The solution iterates the cell,
immunity-by-state and strain layers to their fixed point (a 6 by 6
system per biting class for the state masses) and finds the infectious
mosquito density by a secant search. Then the strains are assigned: each
strain is deleted independently with probability `init_freq`, which
remixes the classes in closed form, as `freq.adjust` does in the IBM.
With no selection (`rdt_det = 1`, `fitness = 1`) the strain labels are
neutral, so the model stays at its start for as long as it runs, at
whatever deleted share is given. With non-adherence above zero, S and U
fevers then start a small transient at day 0, as they do in the IBM at
seeding.

## Outputs follow the IBM’s definitions

- All-age and under-5 prevalence are counted after the day’s infections
  and before recoveries (`S.Prev.All`). The state shares, PfPR 2-10
  (microscopy: D + T + q A) and PCR 2-10 (D + T + A + q^0.186 U) use the
  state at the end of the day.
- All-age PCR prevalence (`pcr_all`) is D + T + A + q^0.186 U at the end
  of the day, as `S.PCR.All`.
- Ages are in whole days: under-5 cases count up to 5 years and a day,
  and 2-10 year olds and adults are strictly above 2 and 18 years.
  Under-5 severe cases and deaths count as the clinical cases do.
- `eir_adult` is the IBM’s `S.dEIR` x 365: bitten over-18s per day, at
  most one bite a day. `eir_expected` is the expected number of bites
  without that cap.

## Following hrp2malaRia versions

`ibm_version` sets every behaviour that hrp2malaRia 0.2.3 fixes, so the
twin flips with the IBM.

|  | `"0.2.2"` (default) | `"0.2.3"` |
|----|----|----|
| Newborns, first 12 days | bitten at their predecessor’s rate | bitten at their own rate |
| The reservoir | counts hosts who died within `d.gam - 1` days, and A hosts with a newborn’s immunity | counts them for nothing (every state’s contribution is multiplied by the chance of surviving `d.gam - 1` days) |
| A new infection’s strain | drawn from the reservoir `delay.mos` days earlier | `d.E + delay.mos` days earlier |
| Under-5 cases, severe cases, deaths | ages up to 5 years and a day | ages below 5 years |
| Top fever band |  | open ended (no change at the default bands and `max_age`) |

Its other fixes need nothing in the twin: maternal immunity before dying
mothers are reset (the twin’s mother rule already takes every 20-21 year
old), 2-10 prevalence with a single 2-10 year old, and removed browser
calls.

## Checking the twin

The validation article scores the twin against the replicate band of a
bank of IBM runs on a grid of EIR, `ft`, selection and fitness, and
reports the checks on the twin itself (conservation, a flat start,
neutrality, the strain cap). The package’s tests check the same
behaviours on a small grid: the population is conserved, the start is
flat without selection, the deleted share does not move under
neutrality, a constant time series equals the scalar, the threshold
switch triggers when the window share passes the threshold, seasonality
off equals no seasonality, and both `ibm_version`s run.

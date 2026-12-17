# Validation against the individual-based model

**Reference bank.** This page is rendered from `bank.rds`: 200 settings
with 5 seeds each, a population of 100,000, 40 years of burn-in and 20
years after seeding.

[`hrp2march`](https://github.com/OJWatson/hrp2march) is a deterministic
twin of [`hrp2malaRia`](https://github.com/OJWatson/hrp2malaRia), the
individual-based model (IBM) of pfhrp2/3 deletion spread. This page
checks how closely the twin reproduces the IBM. Each comparison is a
claim with a criterion that decides it, the value measured against that
criterion, and a status. The claims run from the state of the two models
before any deletions are seeded, through the spread of deletions after
seeding, with the rise and fall of prevalence and clinical incidence,
and the same with non-malarial fevers (NMF) on, to severe cases and
deaths, the threshold switch to tests that do not rely on hrp2, and
checks on the twin itself.

## How the comparison is made

The IBM bank is a set of runs of `hrp2malaRia` on a grid of annual EIR,
the share of fevers tested (`ft`), three levels of selection against
deletions and two levels of fitness. A run burns in with deletions
neutral, seeds deleted strains at 6% of all strains, and continues. The
three selection levels set the diagnostic test’s blind spot: **strong**
(`rdt.det` 0, no microscopy, full adherence), **central** (0.25, 0.3,
0.1) and **weak** (0.5, 0.5, 0.2). Each run is stored monthly from two
years before seeding. Several seeds of each setting give the IBM’s own
spread. The central-selection settings at fitness 1 are run again with
non-malarial fevers on (`include.nmf`), in the burn-in and after
seeding; the twin runs them with `nmf = TRUE`. Nine settings (EIR 5, 20
and 100, strong selection, ft 0.4, fitness 1) run with the threshold
switch: once the share of the last 365 days’ clinical cases that carry
only deleted strains passes 5%, microscopy use becomes 1 after a delay
of 0, 2 or 5 years. The twin runs them with the same switch. All runs
use `hrp2malaRia` 0.2.3 (commit ee87a9f, the merge of that version into
master).

Four further sets test the twin away from the core grid, at ft 0.4
unless stated. **Seasonal** settings (EIR 5, 20 and 100, strong and
central selection) take the rainfall profiles of two provinces of the
Democratic Republic of the Congo in hrp2malaRia’s data, Haut-Katanga
(one strong season) and Equateur (mild), in the burn-in and after
seeding; the twin takes the same profile, is burnt in for as many years
as the bank and has the IBM’s day of the year at seeding. **Long**
settings run 40 years after seeding under strong selection (EIR 1, 2 and
5 at ft 0.6, EIR 2 and 5 at ft 0.9), long enough for deletions to near
fixation and for clinical incidence to overshoot and settle. **Long
switch** settings (EIR 2 and 5, ft 0.6) switch at a 50% share of
deletion-only cases, two years after the trigger, and run 40 years.
**Step** settings (EIR 5 and 50, central selection) change ft from 0.4
to 0.8, or nonadherence from 0.1 to 0.5, five years after seeding; the
twin takes the step as a knot on the same day. These sets have few
settings each, so their bands smooth the seed variance over what each
set varies (given with each claim).

The twin starts each setting from its equilibrium with 6% of strains
deleted, and runs the same number of years. It has a cap of 8 strains
per host (`K`), 132 age groups and 5 biting-heterogeneity classes. Its
outputs are averaged over the 30 days before each storage time, as the
IBM’s are, and aggregated to the same yearly points as the IBM’s.

**The IBM replicate band** is the range in which a further IBM run falls
95% of the time. Its centre is the median across the seeds. Its
half-width is k times a smooth standard deviation (SD). The SD across 5
seeds is a poor estimate in any one cell, so the seed variance is
smoothed over the claim’s grid: a gamma regression of the variance on
EIR and ft (and, after seeding, year, selection and fitness), fitted to
each measure on its own, gives every point its smooth SD. k is a Student
t quantile for the degrees of freedom of that fit, multiplied by a
factor that allows for the median also coming from 5 seeds, so the band
is wider than 1.96 SD: k is about 2.3 to 2.4 here. Shares are cut at 0
and 100%. A claim is decided by the number of its points at which the
twin falls outside the band. A further IBM run falls outside at 5% of
points on average, so on a small grid it is often outside at more than
5%: at 2 or more of 24 cells a third of the time. A claim therefore
passes when the twin is outside at no more points than a further IBM run
would be 95% of the time, the 95th percentile of a binomial count with a
5% chance per point: 3 of 24 cells, 12 of 144 settings, 163 of 2,880
points. On a large grid this tends to 5%. A point is one cell of the
claim’s grid.

The **bias** line under each claim shows what the pass rule cannot:
whether the twin departs from the IBM in one direction. It is the mean
departure of the twin from the IBM median, with a 95% interval, pooled
with weights of one over the variance of the IBM median, over
independent units only: the cells before seeding, the settings at year
20 for the series (the years of one run are correlated) and the settings
for the selection coefficient. It is in per cent of the IBM median
before seeding, in percentage points of the share for the series, and in
logit per year for the selection coefficient. The line also counts the
units where the twin is below the IBM. A claim that pools several
measures gives the bias of each.

Before seeding, the bank’s settings in an EIR x ft cell share their
burn-in, so each cell is scored once, on one run per seed. In the
figures the IBM is a dashed line through its median with its band drawn
as a translucent bar or ribbon, and the twin is a solid line with a
triangle. A hollow triangle is inside the band and a filled one is
outside it.

## Summary

**28 claims: 28 pass, 0 fail.**

| claim | criterion | measured | bias (95% interval) | status |
|----|----|----|----|----|
| [`baseline-pfpr-210`](#baseline-pfpr-210) | outside the IBM replicate band at no more than the allowed number of the cells of the EIR x ft grid | outside at 1 of 24 points (4%, up to 3 allowed); largest departure 2.4 IBM SD (+0.4% of the IBM median), at EIR 200, ft 0.2 | +0.33% (0.25 to 0.40) | pass |
| [`baseline-pcr-210`](#baseline-pcr-210) | outside the IBM replicate band at no more than the allowed number of the cells of the EIR x ft grid | outside at 0 of 24 points (0%, up to 3 allowed); largest departure 2.4 IBM SD (+0.3% of the IBM median), at EIR 200, ft 0.2 | +0.32% (0.25 to 0.38) | pass |
| [`baseline-prevalence`](#baseline-prevalence) | outside the IBM replicate band at no more than the allowed number of the cells of the EIR x ft grid | outside at 0 of 24 points (0%, up to 3 allowed); largest departure 1.4 IBM SD (-0.4% of the IBM median), at EIR 20, ft 0.2 | +0.039% (0.008 to 0.069) | pass |
| [`baseline-clinical-all`](#baseline-clinical-all) | outside the IBM replicate band at no more than the allowed number of the cells of the EIR x ft grid | outside at 0 of 24 points (0%, up to 3 allowed); largest departure 1.8 IBM SD (-0.8% of the IBM median), at EIR 200, ft 0.6 | -0.25% (-0.40 to -0.10) | pass |
| [`baseline-clinical-u5`](#baseline-clinical-u5) | outside the IBM replicate band at no more than the allowed number of the cells of the EIR x ft grid | outside at 1 of 24 points (4%, up to 3 allowed); largest departure 2.6 IBM SD (-0.7% of the IBM median), at EIR 200, ft 0.6 | -0.064% (-0.187 to 0.058) | pass |
| [`baseline-eir-adult`](#baseline-eir-adult) | outside the IBM replicate band at no more than the allowed number of the cells of the EIR x ft grid | outside at 0 of 24 points (0%, up to 3 allowed); largest departure 1.5 IBM SD (+1.0% of the IBM median), at EIR 200, ft 0.2 | +0.38% (0.14 to 0.63) | pass |
| [`baseline-pcr-allage`](#baseline-pcr-allage) | outside the IBM replicate band at no more than the allowed number of the cells of the EIR x ft grid | outside at 0 of 24 points (0%, up to 3 allowed); largest departure 1.4 IBM SD (-0.4% of the IBM median), at EIR 20, ft 0.2 | +0.045% (0.013 to 0.076) | pass |
| [`baseline-states`](#baseline-states) | outside the IBM replicate band at no more than the allowed number of the state x EIR x ft cells in which the IBM median share is at least 1% of the population | outside at 0 of 88 points (0%, up to 8 allowed); largest departure 1.6 IBM SD (+0.1% of the IBM median), at EIR 200, ft 0.2, state A | by measure, see claim | pass |
| [`spread-deleted-share`](#spread-deleted-share) | outside the IBM replicate band at no more than the allowed number of the setting x year points (yearly means, years 1 to 20, every EIR x ft x selection x fitness setting) | outside at 0 of 2880 points (0%, up to 163 allowed); largest departure 2.0 IBM SD (+3.0% of the IBM median), at EIR 200, ft 0.2, central, fitness 0.9, year 7 | +0.0039 percentage points (-0.0036 to 0.0114) | pass |
| [`spread-deletion-only-cases`](#spread-deletion-only-cases) | outside the IBM replicate band at no more than the allowed number of the setting x year points (yearly means, years 1 to 20, every EIR x ft x selection x fitness setting) | outside at 1 of 2880 points (0%, up to 163 allowed); largest departure 2.6 IBM SD (+7.4% of the IBM median), at EIR 100, ft 0.2, weak, fitness 1, year 3 | +0.00059 percentage points (-0.00259 to 0.00378) | pass |
| [`epi-after-seeding`](#epi-after-seeding) | for each of the three measures, outside the IBM replicate band at no more than the allowed number of the setting x year points (yearly means, years 1 to 20, every EIR x ft x selection x fitness setting) | PfPR 2-10 outside at 47 of 2880 setting x year points (2%), clinical incidence at 1 of 2880 (0%), under-5 clinical incidence at 2 of 2880 (0%); largest departure 3.3 IBM SD (+0.6% of the IBM median), at pfpr_210, EIR 200, ft 0.4, central, fitness 0.9, year 12 | by measure, see claim | pass |
| [`selection-coefficient`](#selection-coefficient) | outside the IBM replicate band of the slope at no more than the allowed number of settings (least-squares slope of the logit of the yearly deleted share on year, years 1 to 20) | outside at 1 of 144 points (1%, up to 12 allowed); largest departure 3.7 IBM SD (-10.0% of the IBM median), at EIR 1, ft 0.6, strong, fitness 1 | +0.00020 logit per year (-0.00019 to 0.00059) | pass |
| [`severe-cases`](#severe-cases) | outside the IBM replicate band at no more than the allowed number of the measure x EIR x ft cells before seeding (as the baseline claims), and at no more than the allowed number of the measure x setting x year points after (yearly means, years 1 to 20, every EIR x ft x selection x fitness setting); measures: severe cases per person per year, all ages and under 5 | before seeding outside at 1 of 48 measure x EIR x ft cells (2%), after at 3 of 5760 measure x setting x year points (0%); largest departure 2.7 IBM SD (-1.2% of the IBM median), at severe_05, EIR 100, ft 0.4 | by measure, see claim | pass |
| [`deaths`](#deaths) | outside the IBM replicate band at no more than the allowed number of the measure x EIR x ft cells before seeding (as the baseline claims), and at no more than the allowed number of the measure x setting x year points after (yearly means, years 1 to 20, every EIR x ft x selection x fitness setting); measures: deaths per person per year, all ages and under 5 | before seeding outside at 1 of 48 measure x EIR x ft cells (2%), after at 3 of 5760 measure x setting x year points (0%); largest departure 2.7 IBM SD (-1.2% of the IBM median), at deaths_05, EIR 100, ft 0.4 | by measure, see claim | pass |
| [`nmf-baseline`](#nmf-baseline) | as the baseline claims, with NMF on: outside the IBM replicate band at no more than the allowed number of the measure x EIR x ft cells (PfPR 2-10, PCR 2-10, all-age prevalence, clinical incidence all ages and under 5, adult EIR, and the state shares where the IBM median is at least 1% of the population) | outside at 4 of 237 points (2%, up to 18 allowed); largest departure 2.8 IBM SD (+0.4% of the IBM median), at pcr_210, EIR 200, ft 0.6 | by measure, see claim | pass |
| [`nmf-spread`](#nmf-spread) | as the spread claims, with NMF on: outside the IBM replicate band at no more than the allowed number of the setting x year points of the deleted share (yearly means, years 1 to 20) and at no more than the allowed number of the selection coefficients | deleted share outside at 0 of 480 setting x year points (0%), selection coefficient at 0 of 24 settings (0%); largest departure 1.7 IBM SD (-11.1% of the IBM median), at freq, EIR 1, ft 0.6, central, fitness 1, year 2 | by measure, see claim | pass |
| [`conservation`](#conservation) | the population total is within 1e-10 of 1 on every day of a 20-year run at EIR 2, 20 and 100, with fevers off and on | largest departure of the population total from 1 is 1.3e-13 |  | pass |
| [`flat-start`](#flat-start) | prevalence (PfPR 2-10, PCR 2-10 and all ages, all-age infection), clinical incidence, severe cases, deaths and adult EIR stay within 1e-6 of their day-1 values over 20 years at EIR 2, 20 and 100, with fevers off and on, and diagnostics that make deletions neutral | largest drift from the day-1 value is 1.2e-08 over 20 years |  | pass |
| [`neutrality`](#neutrality) | the deleted strain share stays within 1e-5 of its seeded value over 20 years with rdt_det 1 and fitness 1, with fevers off and on: from 6% at EIR 2, 20 and 100, and from 6%, 50% and 90% at EIR 2 and 200 | largest drift of the deleted share from its start is 2.9e-14 over 20 years (start 0.9, EIR 2, fevers on: 2.9e-14) |  | pass |
| [`strain-cap`](#strain-cap) | the selection coefficient at the cap used for the comparison is within 1% of its value at K = 30, at EIR 2, 20 and 100 | at K = 8 the selection coefficient is within 0.43% of its K = 30 value (largest, at EIR 20); K = 5 within 1.3%. With fevers on (reported, not scored): -0.07%, -0.97%, -1.86% at EIR 2, 20, 100 |  | pass |
| [`run-time`](#run-time) | a 20-year run at the cap used for the comparison takes under 30 s on one core | 25.7 s per 20-year run (range 25.6 to 25.8 s) at K = 8, 132 age groups x 5 heterogeneity classes, one core |  | pass |
| [`switch-timing`](#switch-timing) | the twin’s trigger year outside the IBM replicate band of the trigger year at no more than the allowed number of the switch settings (EIR 5, 20, 100, threshold 5%, delays 0, 2 and 5 years); where no IBM seed triggers within the 20 years, the twin is inside when it does not trigger either | inside the band at 9 of 9 settings; trigger year, twin: EIR 5: 2.61 against an IBM median of 2.43 (band 1.42 to 3.44); EIR 20: 11.20 against an IBM median of 10.82 (band 7.11 to 14.53); EIR 100: neither triggers within the run (twin none). A seed’s trigger is the same at every delay. | +0.19 y, +0.38 y | pass |
| [`switch-spread`](#switch-spread) | outside the IBM replicate band at no more than the allowed number of the setting x year points (yearly means, years 1 to 20, the 9 switch settings) for the deleted share and for the deletion-only share of clinical cases each | deleted share outside at 0 of 180 setting x year points (0%), deletion-only share of cases at 0 of 180 (0%); largest departure 1.4 IBM SD (-16.4% of the IBM median), at clin_mono, EIR 5, ft 0.4, strong, fitness 1, year 20 | by measure, see claim | pass |
| [`season-profile`](#season-profile) | outside the IBM replicate band at no more than the allowed count of the setting x month points (the 24 monthly values of the last two burn-in years) for PfPR 2-10, clinical incidence and adult EIR each, at the 12 seasonal settings (Haut-Katanga and Equateur profiles, EIR 5, 20, 100, strong and central selection, ft 0.4) | PfPR 2-10 outside at 0 of 288 (0%), clinical incidence outside at 0 of 288 (0%), adult EIR outside at 0 of 288 (0%); largest departure 1.9 IBM SD (+1.5% of the IBM median), at pfpr_210, EIR 20, ft 0.4, strong, fitness 1 | by measure, see claim | pass |
| [`season-spread`](#season-spread) | as the spread claims, at the 12 seasonal settings: outside the IBM replicate band at no more than the allowed count of the setting x year points of the deleted share (years 1 to 20), and of the selection coefficients | deleted share outside at 0 of 240 (0%), selection coefficient outside at 0 of 12 (0%); largest departure 2.2 IBM SD (+17.5% of the IBM median), at freq, EIR 5, ft 0.4, central, fitness 1, year 10 | by measure, see claim | pass |
| [`fixation-equilibrium`](#fixation-equilibrium) | outside the IBM replicate band at no more than the allowed count of the setting x year points (years 1 to 40) for PfPR 2-10, clinical incidence, under-5 clinical incidence and the deleted share each, at the 5 long settings (EIR 1, 2, 5 at ft 0.6 and EIR 2, 5 at ft 0.9) | PfPR 2-10 outside at 0 of 200 (0%), clinical incidence outside at 0 of 200 (0%), under-5 clinical incidence outside at 2 of 200 (1%), deleted share outside at 0 of 200 (0%); largest departure 2.3 IBM SD (+3.3% of the IBM median), at inc_05, EIR 5, ft 0.9, strong, fitness 1, year 40 | by measure, see claim | pass |
| [`switch-reequilibration`](#switch-reequilibration) | the trigger year inside the IBM replicate band (as switch-timing), and outside the band at no more than the allowed count of the setting x year points (years 1 to 40) for PfPR 2-10, clinical incidence, under-5 clinical incidence and the deleted share each, at the 2 long switch settings (EIR 2 and 5, ft 0.6, strong selection, threshold 50%, delay 2 years) | trigger year outside at 0 of 2 (0%), PfPR 2-10 outside at 0 of 80 (0%), clinical incidence outside at 0 of 80 (0%), under-5 clinical incidence outside at 0 of 80 (0%), deleted share outside at 0 of 80 (0%); largest departure 1.9 IBM SD (+2.3% of the IBM median), at inc, EIR 5, ft 0.6, strong, fitness 1, year 12 | by measure, see claim | pass |
| [`step-inputs`](#step-inputs) | outside the IBM replicate band at no more than the allowed count of the setting x year points (years 1 to 20) for PfPR 2-10, clinical incidence and the deleted share each, at the 4 step settings (EIR 5 and 50, central selection, ft 0.4; at year 5 ft to 0.8 or nonadherence 0.1 to 0.5) | PfPR 2-10 outside at 5 of 80 (6%), clinical incidence outside at 0 of 80 (0%), deleted share outside at 0 of 80 (0%); largest departure 2.5 IBM SD (+1.2% of the IBM median), at pfpr_210, EIR 50, ft 0.4, central, fitness 1, year 17 | by measure, see claim | pass |

## baseline-pfpr-210

pass Microscopy prevalence in 2-10 year olds before deletions are seeded
tracks the IBM across EIR and ft.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the cells of the EIR x ft grid  
**Measured:** outside at 1 of 24 points (4%, up to 3 allowed); largest
departure 2.4 IBM SD (+0.4% of the IBM median), at EIR 200, ft 0.2  
**Bias:** +0.33% (0.25 to 0.40); the twin is below the IBM in 3 of 24
cells.

validation/04_compare.R on the bank, pre-seeding years

![](validation_files/figure-html/fig-baseline-pfpr-210-1.png)

## baseline-pcr-210

pass PCR prevalence in 2-10 year olds before deletions are seeded tracks
the IBM across EIR and ft.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the cells of the EIR x ft grid  
**Measured:** outside at 0 of 24 points (0%, up to 3 allowed); largest
departure 2.4 IBM SD (+0.3% of the IBM median), at EIR 200, ft 0.2  
**Bias:** +0.32% (0.25 to 0.38); the twin is below the IBM in 3 of 24
cells.

validation/04_compare.R on the bank, pre-seeding years

![](validation_files/figure-html/fig-baseline-pcr-210-1.png)

## baseline-prevalence

pass All-age prevalence of infection before deletions are seeded tracks
the IBM across EIR and ft.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the cells of the EIR x ft grid  
**Measured:** outside at 0 of 24 points (0%, up to 3 allowed); largest
departure 1.4 IBM SD (-0.4% of the IBM median), at EIR 20, ft 0.2  
**Bias:** +0.039% (0.008 to 0.069); the twin is below the IBM in 10 of
24 cells.

validation/04_compare.R on the bank, pre-seeding years

![](validation_files/figure-html/fig-baseline-prevalence-1.png)

## baseline-clinical-all

pass All-age clinical incidence before deletions are seeded tracks the
IBM across EIR and ft.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the cells of the EIR x ft grid  
**Measured:** outside at 0 of 24 points (0%, up to 3 allowed); largest
departure 1.8 IBM SD (-0.8% of the IBM median), at EIR 200, ft 0.6  
**Bias:** -0.25% (-0.40 to -0.10); the twin is below the IBM in 12 of 24
cells.

validation/04_compare.R on the bank, pre-seeding years

![](validation_files/figure-html/fig-baseline-clinical-all-1.png)

## baseline-clinical-u5

pass Under-5 clinical incidence before deletions are seeded tracks the
IBM across EIR and ft.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the cells of the EIR x ft grid  
**Measured:** outside at 1 of 24 points (4%, up to 3 allowed); largest
departure 2.6 IBM SD (-0.7% of the IBM median), at EIR 200, ft 0.6  
**Bias:** -0.064% (-0.187 to 0.058); the twin is below the IBM in 9 of
24 cells.

validation/04_compare.R on the bank, pre-seeding years

![](validation_files/figure-html/fig-baseline-clinical-u5-1.png)

## baseline-eir-adult

pass The EIR realised by adults tracks the IBM across the EIR input and
ft.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the cells of the EIR x ft grid  
**Measured:** outside at 0 of 24 points (0%, up to 3 allowed); largest
departure 1.5 IBM SD (+1.0% of the IBM median), at EIR 200, ft 0.2  
**Bias:** +0.38% (0.14 to 0.63); the twin is below the IBM in 7 of 24
cells.

validation/04_compare.R on the bank, pre-seeding years

![](validation_files/figure-html/fig-baseline-eir-adult-1.png)

## baseline-pcr-allage

pass All-age PCR prevalence before deletions are seeded tracks the IBM
across EIR and ft.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the cells of the EIR x ft grid  
**Measured:** outside at 0 of 24 points (0%, up to 3 allowed); largest
departure 1.4 IBM SD (-0.4% of the IBM median), at EIR 20, ft 0.2  
**Bias:** +0.045% (0.013 to 0.076); the twin is below the IBM in 9 of 24
cells.

validation/04_compare.R on the bank, pre-seeding years

![](validation_files/figure-html/fig-baseline-pcr-allage-1.png)

## baseline-states

pass The share of the population in each infection state (S, D, A, U, T,
P) tracks the IBM across EIR and ft.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the state x EIR x ft cells in which the IBM median
share is at least 1% of the population  
**Measured:** outside at 0 of 88 points (0%, up to 8 allowed); largest
departure 1.6 IBM SD (+0.1% of the IBM median), at EIR 200, ft 0.2,
state A  
**Bias:** state A: +0.095% (0.051 to 0.139), below the IBM in 11 of 24
cells; state P: -0.21% (-0.37 to -0.05), below the IBM in 11 of 16
cells; state S: -0.063% (-0.164 to 0.038), below the IBM in 15 of 24
cells; state U: -0.11% (-0.20 to -0.02), below the IBM in 15 of 24
cells.

validation/04_compare.R on the bank, pre-seeding years

![](validation_files/figure-html/fig-baseline-states-1.png)

States below 1% (clinical states at low transmission) are drawn but not
scored: their counts are small and carry most of the IBM’s noise.

## spread-deleted-share

pass The deleted share of strains in hosts follows the IBM over the 20
years after seeding.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the setting x year points (yearly means, years 1 to
20, every EIR x ft x selection x fitness setting)  
**Measured:** outside at 0 of 2880 points (0%, up to 163 allowed);
largest departure 2.0 IBM SD (+3.0% of the IBM median), at EIR 200, ft
0.2, central, fitness 0.9, year 7  
**Bias:** +0.0039 percentage points (-0.0036 to 0.0114) at year 20; the
twin is below the IBM in 66 of 144 settings.

validation/04_compare.R on the bank, years 1 to 20

![](validation_files/figure-html/fig-spread-deleted-share-1.png)

## spread-deletion-only-cases

pass The share of clinical cases carrying only deleted strains follows
the IBM over the 20 years after seeding.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the setting x year points (yearly means, years 1 to
20, every EIR x ft x selection x fitness setting)  
**Measured:** outside at 1 of 2880 points (0%, up to 163 allowed);
largest departure 2.6 IBM SD (+7.4% of the IBM median), at EIR 100, ft
0.2, weak, fitness 1, year 3  
**Bias:** +0.00059 percentage points (-0.00259 to 0.00378) at year 20;
the twin is below the IBM in 71 of 144 settings.

validation/04_compare.R on the bank, years 1 to 20

![](validation_files/figure-html/fig-spread-deletion-only-cases-1.png)

## epi-after-seeding

pass After deletions are seeded, PfPR 2-10, clinical incidence and
under-5 clinical incidence follow the IBM through the rise, the peak and
the fall back.

**Criterion:** for each of the three measures, outside the IBM replicate
band at no more than the allowed number of the setting x year points
(yearly means, years 1 to 20, every EIR x ft x selection x fitness
setting)  
**Measured:** PfPR 2-10 outside at 47 of 2880 setting x year points
(2%), clinical incidence at 1 of 2880 (0%), under-5 clinical incidence
at 2 of 2880 (0%); largest departure 3.3 IBM SD (+0.6% of the IBM
median), at pfpr_210, EIR 200, ft 0.4, central, fitness 0.9, year 12  
**Bias:** PfPR 2-10 at year 20: +0.31% (0.28 to 0.35), below the IBM in
27 of 144 settings; clinical incidence at year 20: -0.15% (-0.22 to
-0.07), below the IBM in 85 of 144 settings; under-5 incidence at year
20: +0.11% (0.03 to 0.18), below the IBM in 60 of 144 settings.

validation/04_compare.R on the bank, years 1 to 20

![](validation_files/figure-html/fig-epi-after-seeding-1.png)

Under strong selection clinical incidence rises while deletions spread,
peaks around fixation and falls back as immunity catches up, and
prevalence rises and plateaus. Each measure has its own smooth band.

## selection-coefficient

pass The selection coefficient, the yearly slope of the logit of the
deleted strain share, matches the IBM.

**Criterion:** outside the IBM replicate band of the slope at no more
than the allowed number of settings (least-squares slope of the logit of
the yearly deleted share on year, years 1 to 20)  
**Measured:** outside at 1 of 144 points (1%, up to 12 allowed); largest
departure 3.7 IBM SD (-10.0% of the IBM median), at EIR 1, ft 0.6,
strong, fitness 1  
**Bias:** +0.00020 logit per year (-0.00019 to 0.00059); the twin is
below the IBM in 69 of 144 settings.

validation/04_compare.R on the bank, years 1 to 20

![](validation_files/figure-html/fig-selection-coefficient-1.png)

## severe-cases

pass Severe cases, all ages and under 5, track the IBM before and after
seeding.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the measure x EIR x ft cells before seeding (as the
baseline claims), and at no more than the allowed number of the measure
x setting x year points after (yearly means, years 1 to 20, every EIR x
ft x selection x fitness setting); measures: severe cases per person per
year, all ages and under 5  
**Measured:** before seeding outside at 1 of 48 measure x EIR x ft cells
(2%), after at 3 of 5760 measure x setting x year points (0%); largest
departure 2.7 IBM SD (-1.2% of the IBM median), at severe_05, EIR 100,
ft 0.4  
**Bias:** severe, all ages before seeding: -0.61% (-0.79 to -0.44),
below the IBM in 16 of 24 cells; severe, under 5 before seeding: -0.59%
(-0.72 to -0.45), below the IBM in 16 of 24 cells; severe, all ages at
year 20: -0.65% (-0.75 to -0.55), below the IBM in 112 of 144 settings;
severe, under 5 at year 20: -0.46% (-0.55 to -0.37), below the IBM in
102 of 144 settings.

validation/04_compare.R on the bank, pre-seeding years and years 1 to 20

![](validation_files/figure-html/fig-severe-cases-1.png)

Severe cases are the IBM’s expected values, the sum over the day’s new
infections of the probability of severe disease (malariasimulation’s
hospitalised severe cases at its baseline treatment coverage). The twin
takes severe immunity within a cell as an atom at zero (the hosts never
boosted) plus a gamma for the rest (see the model article); a log-normal
closure instead leaves it about 1.8% low at all ages.

## deaths

pass Deaths, all ages and under 5, track the IBM before and after
seeding.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the measure x EIR x ft cells before seeding (as the
baseline claims), and at no more than the allowed number of the measure
x setting x year points after (yearly means, years 1 to 20, every EIR x
ft x selection x fitness setting); measures: deaths per person per year,
all ages and under 5  
**Measured:** before seeding outside at 1 of 48 measure x EIR x ft cells
(2%), after at 3 of 5760 measure x setting x year points (0%); largest
departure 2.7 IBM SD (-1.2% of the IBM median), at deaths_05, EIR 100,
ft 0.4  
**Bias:** deaths, all ages before seeding: -0.61% (-0.79 to -0.44),
below the IBM in 16 of 24 cells; deaths, under 5 before seeding: -0.59%
(-0.72 to -0.45), below the IBM in 16 of 24 cells; deaths, all ages at
year 20: -0.66% (-0.76 to -0.57), below the IBM in 113 of 144 settings;
deaths, under 5 at year 20: -0.47% (-0.56 to -0.38), below the IBM in 99
of 144 settings.

validation/04_compare.R on the bank, pre-seeding years and years 1 to 20

![](validation_files/figure-html/fig-deaths-1.png)

Deaths follow postie from each new infection’s severe probability, with
the treated share ft times the infection’s detection, so infections
carrying only deleted strains that the test misses die more often. After
seeding this is the only route by which deletions change deaths.

## nmf-baseline

pass With non-malarial fevers on, prevalence, clinical incidence, adult
EIR and state shares before seeding track the IBM.

**Criterion:** as the baseline claims, with NMF on: outside the IBM
replicate band at no more than the allowed number of the measure x EIR x
ft cells (PfPR 2-10, PCR 2-10, all-age prevalence, clinical incidence
all ages and under 5, adult EIR, and the state shares where the IBM
median is at least 1% of the population)  
**Measured:** outside at 4 of 237 points (2%, up to 18 allowed); largest
departure 2.8 IBM SD (+0.4% of the IBM median), at pcr_210, EIR 200, ft
0.6  
**Bias:** adult EIR: +0.23% (0.02 to 0.44), below the IBM in 9 of 24
cells; clinical incidence: +0.21% (0.04 to 0.38), below the IBM in 8 of
24 cells; under-5 incidence: +0.0054% (-0.1335 to 0.1442), below the IBM
in 7 of 24 cells; PCR 2-10: +0.27% (0.21 to 0.32), below the IBM in 2 of
24 cells; PfPR 2-10: +0.28% (0.21 to 0.36), below the IBM in 5 of 24
cells; all-age prevalence: -0.0051% (-0.0367 to 0.0266), below the IBM
in 10 of 24 cells; state A: +0.0083% (-0.0374 to 0.0540), below the IBM
in 9 of 24 cells; state P: -0.063% (-0.221 to 0.096), below the IBM in
10 of 18 cells; state S: -0.032% (-0.133 to 0.070), below the IBM in 16
of 24 cells; state T: -0.25% (-0.64 to 0.13), below the IBM in 2 of 3
cells; state U: -0.062% (-0.146 to 0.022), below the IBM in 11 of 24
cells.

validation/04_compare.R on the bank’s NMF settings, pre-seeding years

![](validation_files/figure-html/fig-nmf-baseline-1.png)

The figure draws five of the scored measures, with the IBM with fevers
off at the same settings for reference (not scored). The lower panel
shows the fever effect: each line as a change from the IBM with fevers
off.

## nmf-spread

pass With non-malarial fevers on, the spread of deletions follows the
IBM.

**Criterion:** as the spread claims, with NMF on: outside the IBM
replicate band at no more than the allowed number of the setting x year
points of the deleted share (yearly means, years 1 to 20) and at no more
than the allowed number of the selection coefficients  
**Measured:** deleted share outside at 0 of 480 setting x year points
(0%), selection coefficient at 0 of 24 settings (0%); largest departure
1.7 IBM SD (-11.1% of the IBM median), at freq, EIR 1, ft 0.6, central,
fitness 1, year 2  
**Bias:** deleted share at year 20: -0.044 percentage points (-0.142 to
0.054), below the IBM in 11 of 24 settings; selection coefficient:
+0.00015 logit per year (-0.00067 to 0.00098), below the IBM in 10 of 24
settings.

validation/04_compare.R on the bank’s NMF settings, years 1 to 20

![](validation_files/figure-html/fig-nmf-spread-1.png)

The IBM with fevers off at the same settings is drawn for reference (not
scored), to show the size of the fever effect the twin has to reproduce.

## conservation

pass The twin conserves the population.

**Criterion:** the population total is within 1e-10 of 1 on every day of
a 20-year run at EIR 2, 20 and 100, with fevers off and on  
**Measured:** largest departure of the population total from 1 is
1.3e-13

validation/03_twin.R, scored by validation/04_compare.R

*No figure: the numbers above decide this claim.*

## flat-start

pass An undisturbed run holds the equilibrium it starts at.

**Criterion:** prevalence (PfPR 2-10, PCR 2-10 and all ages, all-age
infection), clinical incidence, severe cases, deaths and adult EIR stay
within 1e-6 of their day-1 values over 20 years at EIR 2, 20 and 100,
with fevers off and on, and diagnostics that make deletions neutral  
**Measured:** largest drift from the day-1 value is 1.2e-08 over 20
years

validation/03_twin.R, scored by validation/04_compare.R

*No figure: the numbers above decide this claim.*

## neutrality

pass Deleted strains with no advantage or cost keep their share.

**Criterion:** the deleted strain share stays within 1e-5 of its seeded
value over 20 years with rdt_det 1 and fitness 1, with fevers off and
on: from 6% at EIR 2, 20 and 100, and from 6%, 50% and 90% at EIR 2 and
200  
**Measured:** largest drift of the deleted share from its start is
2.9e-14 over 20 years (start 0.9, EIR 2, fevers on: 2.9e-14)

validation/03_twin.R, scored by validation/04_compare.R

*No figure: the numbers above decide this claim.*

## strain-cap

pass The cap on strains per host (K) does not change the selection
coefficient.

**Criterion:** the selection coefficient at the cap used for the
comparison is within 1% of its value at K = 30, at EIR 2, 20 and 100  
**Measured:** at K = 8 the selection coefficient is within 0.43% of its
K = 30 value (largest, at EIR 20); K = 5 within 1.3%. With fevers on
(reported, not scored): -0.07%, -0.97%, -1.86% at EIR 2, 20, 100

validation/03_twin.R, scored by validation/04_compare.R

![](validation_files/figure-html/fig-strain-cap-1.png)

## run-time

pass A 20-year run is fast enough to replace many IBM runs.

**Criterion:** a 20-year run at the cap used for the comparison takes
under 30 s on one core  
**Measured:** 25.7 s per 20-year run (range 25.6 to 25.8 s) at K = 8,
132 age groups x 5 heterogeneity classes, one core

validation/03_twin.R, scored by validation/04_compare.R

*No figure: the numbers above decide this claim.*

## switch-timing

pass The year in which the share of clinical cases carrying only deleted
strains first passes the switch threshold matches the IBM.

**Criterion:** the twin’s trigger year outside the IBM replicate band of
the trigger year at no more than the allowed number of the switch
settings (EIR 5, 20, 100, threshold 5%, delays 0, 2 and 5 years); where
no IBM seed triggers within the 20 years, the twin is inside when it
does not trigger either  
**Measured:** inside the band at 9 of 9 settings; trigger year, twin:
EIR 5: 2.61 against an IBM median of 2.43 (band 1.42 to 3.44); EIR 20:
11.20 against an IBM median of 10.82 (band 7.11 to 14.53); EIR 100:
neither triggers within the run (twin none). A seed’s trigger is the
same at every delay.  
**Bias:** twin minus the IBM median: +0.19 years at EIR 5, +0.38 years
at EIR 20.

validation/04_compare.R on the bank’s switch settings, column
switch_trigger

![](validation_files/figure-html/fig-switch-timing-1.png)

The IBM triggers on the first day the share of the last 365 days’
clinical cases that carry only deleted strains (counted over the whole
population, not a sample) exceeds the threshold; its window is emptied
at seeding, so it can trigger from day 366. The twin evaluates the same
quantity on the same days from its expected cases. A seed’s trigger does
not depend on the delay, so the band is fitted on the EIR cells; with
two EIRs that trigger, each keeps its own seed SD.

## switch-spread

pass The deleted share of strains and the share of clinical cases
carrying only deleted strains follow the IBM before and after the switch
to tests that do not rely on hrp2.

**Criterion:** outside the IBM replicate band at no more than the
allowed number of the setting x year points (yearly means, years 1 to
20, the 9 switch settings) for the deleted share and for the
deletion-only share of clinical cases each  
**Measured:** deleted share outside at 0 of 180 setting x year points
(0%), deletion-only share of cases at 0 of 180 (0%); largest departure
1.4 IBM SD (-16.4% of the IBM median), at clin_mono, EIR 5, ft 0.4,
strong, fitness 1, year 20  
**Bias:** deleted share at year 20: -0.016 percentage points (-0.179 to
0.147), below the IBM in 4 of 9 settings; deletion-only share of cases
at year 20: -0.053 percentage points (-0.113 to 0.007), below the IBM in
7 of 9 settings.

validation/04_compare.R on the bank’s switch settings, years 1 to 20

![](validation_files/figure-html/fig-switch-spread-1.png)

From the switch on, microscopy use is 1 (switch.microscopy.use), so
every case carrying only deleted strains is detected and deletions are
neutral.

## season-profile

pass With seasonal transmission, the within-year cycle before seeding
follows the IBM.

**Criterion:** outside the IBM replicate band at no more than the
allowed count of the setting x month points (the 24 monthly values of
the last two burn-in years) for PfPR 2-10, clinical incidence and adult
EIR each, at the 12 seasonal settings (Haut-Katanga and Equateur
profiles, EIR 5, 20, 100, strong and central selection, ft 0.4)  
**Measured:** PfPR 2-10 outside at 0 of 288 (0%), clinical incidence
outside at 0 of 288 (0%), adult EIR outside at 0 of 288 (0%); largest
departure 1.9 IBM SD (+1.5% of the IBM median), at pfpr_210, EIR 20, ft
0.4, strong, fitness 1  
**Bias:** adult EIR: +0.37% (0.30 to 0.43), below the IBM in 104 of 288
cells; clinical incidence: +0.19% (0.09 to 0.28), below the IBM in 112
of 288 cells; PfPR 2-10: +0.30% (0.26 to 0.34), below the IBM in 60 of
288 cells.

validation/04_compare.R on the bank’s seasonal settings, the last two
burn-in years

![](validation_files/figure-html/fig-season-profile-1.png)

The band’s smooth is fitted on log EIR, the province and the level of
the IBM median, since the seed noise of a monthly value grows as
transmission falls in the dry season.

## season-spread

pass With seasonal transmission, the deleted share of strains and the
selection coefficient follow the IBM.

**Criterion:** as the spread claims, at the 12 seasonal settings:
outside the IBM replicate band at no more than the allowed count of the
setting x year points of the deleted share (years 1 to 20), and of the
selection coefficients  
**Measured:** deleted share outside at 0 of 240 (0%), selection
coefficient outside at 0 of 12 (0%); largest departure 2.2 IBM SD
(+17.5% of the IBM median), at freq, EIR 5, ft 0.4, central, fitness 1,
year 10  
**Bias:** deleted share: +0.0013 percentage points (-0.1400 to 0.1426),
below the IBM in 5 of 12 cells; selection coefficient: +0.00027 logit
per year (-0.00091 to 0.00144), below the IBM in 7 of 12 cells.

validation/04_compare.R on the bank’s seasonal settings, years 1 to 20

![](validation_files/figure-html/fig-season-spread-1.png)

## fixation-equilibrium

pass Over 40 years under strong selection, as deletions approach
fixation, prevalence, clinical incidence and the deleted share follow
the IBM to their new level.

**Criterion:** outside the IBM replicate band at no more than the
allowed count of the setting x year points (years 1 to 40) for PfPR
2-10, clinical incidence, under-5 clinical incidence and the deleted
share each, at the 5 long settings (EIR 1, 2, 5 at ft 0.6 and EIR 2, 5
at ft 0.9)  
**Measured:** PfPR 2-10 outside at 0 of 200 (0%), clinical incidence
outside at 0 of 200 (0%), under-5 clinical incidence outside at 2 of 200
(1%), deleted share outside at 0 of 200 (0%); largest departure 2.3 IBM
SD (+3.3% of the IBM median), at inc_05, EIR 5, ft 0.9, strong, fitness
1, year 40  
**Bias:** deleted share: -0.00000 percentage points (-0.00044 to
0.00044), below the IBM in 4 of 5 cells; clinical incidence: +0.72%
(0.10 to 1.34), below the IBM in 3 of 5 cells; under-5 incidence: +2.09%
(1.19 to 2.98), below the IBM in 0 of 5 cells; PfPR 2-10: +0.84% (0.17
to 1.51), below the IBM in 1 of 5 cells.

validation/04_compare.R on the bank’s long settings, years 1 to 40

![](validation_files/figure-html/fig-fixation-equilibrium-1.png)

## switch-reequilibration

pass After a switch at a 50% threshold, selection stops and the
epidemiology falls back as in the IBM.

**Criterion:** the trigger year inside the IBM replicate band (as
switch-timing), and outside the band at no more than the allowed count
of the setting x year points (years 1 to 40) for PfPR 2-10, clinical
incidence, under-5 clinical incidence and the deleted share each, at the
2 long switch settings (EIR 2 and 5, ft 0.6, strong selection, threshold
50%, delay 2 years)  
**Measured:** trigger year outside at 0 of 2 (0%), PfPR 2-10 outside at
0 of 80 (0%), clinical incidence outside at 0 of 80 (0%), under-5
clinical incidence outside at 0 of 80 (0%), deleted share outside at 0
of 80 (0%); largest departure 1.9 IBM SD (+2.3% of the IBM median), at
inc, EIR 5, ft 0.6, strong, fitness 1, year 12  
**Bias:** deleted share: +0.79 percentage points (-1.25 to 2.82), below
the IBM in 1 of 2 cells; clinical incidence: +0.17% (-0.93 to 1.26),
below the IBM in 1 of 2 cells; under-5 incidence: +1.35% (-0.20 to
2.89), below the IBM in 0 of 2 cells; PfPR 2-10: +1.27% (-0.51 to 3.05),
below the IBM in 0 of 2 cells.

validation/04_compare.R on the bank’s long switch settings, years 1 to
40

![](validation_files/figure-html/fig-switch-reequilibration-1.png)

With two settings, the smooth of the band is linear in log EIR, and each
trigger year keeps its own seed SD.

## step-inputs

pass A step in ft or in nonadherence five years after seeding moves
prevalence, clinical incidence and the deleted share as in the IBM.

**Criterion:** outside the IBM replicate band at no more than the
allowed count of the setting x year points (years 1 to 20) for PfPR
2-10, clinical incidence and the deleted share each, at the 4 step
settings (EIR 5 and 50, central selection, ft 0.4; at year 5 ft to 0.8
or nonadherence 0.1 to 0.5)  
**Measured:** PfPR 2-10 outside at 5 of 80 (6%), clinical incidence
outside at 0 of 80 (0%), deleted share outside at 0 of 80 (0%); largest
departure 2.5 IBM SD (+1.2% of the IBM median), at pfpr_210, EIR 50, ft
0.4, central, fitness 1, year 17  
**Bias:** deleted share: -0.35 percentage points (-0.75 to 0.06), below
the IBM in 2 of 4 cells; clinical incidence: +0.031% (-0.404 to 0.466),
below the IBM in 1 of 4 cells; PfPR 2-10: +0.67% (0.34 to 1.01), below
the IBM in 1 of 4 cells.

validation/04_compare.R on the bank’s step settings, years 1 to 20

![](validation_files/figure-html/fig-step-inputs-1.png)

The twin takes each step as a knot on the IBM’s day: the new value holds
from day round(365 x 5) + 1 after seeding.

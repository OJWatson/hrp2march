# Run the model

Runs the twin day by day from the start state in `pars`, or from
`state`, and returns the daily outputs. A day's outputs describe its
start state, except incidence, severe cases and deaths, which are the
day's.

## Usage

``` r
hrp2march_run(pars, days, state = NULL, every = 1, burn_years = 0)
```

## Arguments

- pars:

  the parameter list from
  [`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md).

- days:

  number of days to run.

- state:

  optional full state vector to start from, for example the `state`
  returned by an earlier run, which continues that run with `pars` (time
  restarts at 0, so time-varying inputs and the switch window count from
  the restart).

- every:

  save the outputs every this many days (from day `every`).

- burn_years:

  years to run first, before time 0, as the reference runs' burn-in:
  every strain detected, full adherence, no microscopy, fitness 1, no
  switch, and `ft` at its first value. The run then continues from that
  state with `pars`, with the switch window emptied (as hrp2malaRia does
  at seeding). Use it for a seasonal start, where the burn-in settles
  the model into its yearly cycle.

## Value

A list with

- `out`: a data frame with one row per saved day, the column `day` and
  the outputs in the table below;

- `state`: the final state vector;

- `burn`: the burn-in's outputs as `out` (NULL when `burn_years = 0`).

|  |  |
|----|----|
| Output | Meaning |
| `freq_strain` | deleted share of the strains carried by hosts |
| `freq_res`, `freq_inoc` | deleted share of the infectious reservoir, and of new inoculations |
| `prev_all`, `prev_u5` | prevalence of infection, all ages and under 5 |
| `pfpr_210`, `pcr_210` | microscopy and PCR prevalence in 2-10 year olds |
| `pcr_all` | PCR prevalence, all ages |
| `inc_all`, `inc_u5` | clinical cases per person per day, all ages and under 5 |
| `mono_clin` | share of clinical cases carrying only deleted strains |
| `sev_all`, `sev_u5` | severe cases per person per day |
| `dth_all`, `dth_u5` | deaths per person per day |
| `eir_yr` | annual EIR of the population |
| `eir_adult` | annual EIR of over-18s, as hrp2malaRia's `S.dEIR` x 365 (at most one bite a day) |
| `eir_expected` | expected infectious bites per over-18 per year |
| `S_tot`, `D_tot`, `A_tot`, `U_tot`, `T_tot`, `P_tot`, `N_tot` | share of the population susceptible, clinically diseased, asymptomatic, subpatent, treated, in prophylaxis, and the population total (1) |
| `mstr_D`, `mstr_A`, `mstr_U`, `mstr_T` | mean strains per host in each infected state |
| `mic_use` | microscopy use in force, after any switch |
| `mono_win` | the switch window's share of deletion-only clinical cases |
| `trig` | the day the threshold switch triggered, 0 before |

## Examples

``` r
# a small grid, for speed; strong selection against deleted strains (the RDT misses them)
pars <- hrp2march_parameters(EIR = 20, rdt_det = 0, n_age = 12, n_het = 2, K = 3)
run <- hrp2march_run(pars, days = 3 * 365, every = 30)
run$out[c("day", "freq_strain", "pfpr_210", "inc_all")]
#>     day freq_strain  pfpr_210     inc_all
#> 1    30  0.06025727 0.4012953 0.001694425
#> 2    60  0.06062452 0.4019974 0.001695854
#> 3    90  0.06103648 0.4025217 0.001697087
#> 4   120  0.06147821 0.4029121 0.001697896
#> 5   150  0.06193987 0.4032090 0.001698435
#> 6   180  0.06241503 0.4034406 0.001698790
#> 7   210  0.06289950 0.4036261 0.001699025
#> 8   240  0.06339061 0.4037781 0.001699177
#> 9   270  0.06388670 0.4039051 0.001699276
#> 10  300  0.06438677 0.4040132 0.001699337
#> 11  330  0.06489022 0.4041066 0.001699374
#> 12  360  0.06539674 0.4041885 0.001699393
#> 13  390  0.06590620 0.4042614 0.001699400
#> 14  420  0.06641857 0.4043271 0.001699399
#> 15  450  0.06693387 0.4043871 0.001699392
#> 16  480  0.06745220 0.4044424 0.001699382
#> 17  510  0.06797362 0.4044941 0.001699368
#> 18  540  0.06849825 0.4045429 0.001699352
#> 19  570  0.06902619 0.4045893 0.001699336
#> 20  600  0.06955752 0.4046339 0.001699318
#> 21  630  0.07009234 0.4046770 0.001699301
#> 22  660  0.07063073 0.4047190 0.001699283
#> 23  690  0.07117278 0.4047600 0.001699266
#> 24  720  0.07171854 0.4048004 0.001699249
#> 25  750  0.07226810 0.4048402 0.001699232
#> 26  780  0.07282150 0.4048797 0.001699216
#> 27  810  0.07337880 0.4049189 0.001699201
#> 28  840  0.07394006 0.4049578 0.001699187
#> 29  870  0.07450532 0.4049967 0.001699174
#> 30  900  0.07507463 0.4050356 0.001699162
#> 31  930  0.07564803 0.4050744 0.001699150
#> 32  960  0.07622555 0.4051133 0.001699140
#> 33  990  0.07680724 0.4051523 0.001699130
#> 34 1020  0.07739314 0.4051914 0.001699122
#> 35 1050  0.07798327 0.4052306 0.001699114
#> 36 1080  0.07857767 0.4052700 0.001699107
```

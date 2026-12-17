# Run the model

Runs the twin day by day from the start state in `pars`, or from
`state`, and returns the daily outputs. A day's outputs describe its
start state, except incidence, severe cases and deaths, which are the
day's.

## Usage

``` r
hrp2march_run(pars = NULL, days, state = NULL, every = 1, burn_years = 0, ...)
```

## Arguments

- pars:

  the parameter list from
  [`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md),
  or `NULL` (the default) to build it from `...`.

- days:

  number of days to run. Name it when `pars` is left out
  (`hrp2march_run(days = 365, EIR = 5)`).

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
  state with `pars`, with the switch window emptied (as `hrp2malaRia`
  does at seeding). Use it for a seasonal start, where the burn-in
  settles the model into its yearly cycle.

- ...:

  used when `pars` is `NULL`: arguments of
  [`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md),
  including any `hrp2malaRia` constant by name (see
  [`ibm_defaults()`](https://ojwatson.github.io/hrp2march/reference/ibm_defaults.md)).
  Not allowed together with `pars`, which has already been built.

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
| `eir_adult` | annual EIR of over-18s, as `hrp2malaRia`'s `S.dEIR` x 365 (at most one bite a day) |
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
#> 1    30  0.06025674 0.4002477 0.001693879
#> 2    60  0.06059088 0.4009487 0.001695315
#> 3    90  0.06097301 0.4014719 0.001696554
#> 4   120  0.06138470 0.4018614 0.001697367
#> 5   150  0.06181663 0.4021572 0.001697908
#> 6   180  0.06226229 0.4023878 0.001698265
#> 7   210  0.06271743 0.4025722 0.001698499
#> 8   240  0.06317928 0.4027229 0.001698651
#> 9   270  0.06364609 0.4028487 0.001698748
#> 10  300  0.06411679 0.4029554 0.001698808
#> 11  330  0.06459071 0.4030473 0.001698843
#> 12  360  0.06506750 0.4031278 0.001698860
#> 13  390  0.06554698 0.4031991 0.001698865
#> 14  420  0.06602908 0.4032631 0.001698862
#> 15  450  0.06651382 0.4033214 0.001698853
#> 16  480  0.06700123 0.4033750 0.001698839
#> 17  510  0.06749140 0.4034249 0.001698823
#> 18  540  0.06798441 0.4034719 0.001698805
#> 19  570  0.06848033 0.4035164 0.001698785
#> 20  600  0.06897926 0.4035591 0.001698765
#> 21  630  0.06948127 0.4036003 0.001698745
#> 22  660  0.06998644 0.4036403 0.001698725
#> 23  690  0.07049484 0.4036794 0.001698704
#> 24  720  0.07100654 0.4037177 0.001698685
#> 25  750  0.07152158 0.4037555 0.001698665
#> 26  780  0.07204003 0.4037929 0.001698647
#> 27  810  0.07256194 0.4038300 0.001698629
#> 28  840  0.07308734 0.4038668 0.001698612
#> 29  870  0.07361629 0.4039036 0.001698596
#> 30  900  0.07414882 0.4039402 0.001698581
#> 31  930  0.07468496 0.4039768 0.001698566
#> 32  960  0.07522476 0.4040135 0.001698553
#> 33  990  0.07576825 0.4040502 0.001698541
#> 34 1020  0.07631545 0.4040870 0.001698529
#> 35 1050  0.07686639 0.4041238 0.001698519
#> 36 1080  0.07742112 0.4041608 0.001698509

# the same, building the parameters in the call, with a longer treated episode
run <- hrp2march_run(days = 3 * 365, every = 30, EIR = 20, rdt_det = 0, d_T = 6,
                     n_age = 12, n_het = 2, K = 3)
```

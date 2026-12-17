# Changelog

## hrp2march 0.2.3

- `nmf_ft_da = FALSE` (`hrp2malaRia`’s `nmf.ft.DA`) brings back
  `hrp2malaRia`’s behaviour before 0.2.2, where every non-malarial fever
  in a D or A host was tested whatever `ft`. It is there to compare with
  the hrpup simulation bank; the default keeps the fix.
- The twin mirrors `hrp2malaRia` 0.2.3: newborns are bitten at their own
  rate, hosts who die within the days the infectious reservoir looks
  back count for nothing in it, a new infection’s strain is drawn from
  the reservoir `d.E + delay.mos` days earlier, under-5 cases, severe
  cases and deaths count ages below 5 years, and the top fever age band
  is open ended.
- `ibm_version` is removed: there is one behaviour, `hrp2malaRia`
  0.2.3’s.
- The default strain cap is `K = 8`, the cap the validation uses (was
  5).
- Runs held past fixation (or past the loss of deleted strains) stay
  finite and non-negative: an age group’s emptied state (T and P once
  deletions have fixed and nothing is detected) no longer distorts the
  second-order ageing.
- Any `hrp2malaRia` constant can be set by name through
  `hrp2march_parameters(...)` or `hrp2march_run(...)`. The full list,
  with meanings and defaults, is documented in
  [`ibm_defaults()`](https://ojwatson.github.io/hrp2march/reference/ibm_defaults.md).
- The refractory look-back and the newborn cohort padding are sized from
  the refractory periods, so other values of `uC`, `uV` and so on work
  (validated at the defaults only).
- `tail_r` is removed: the strain tail above the cap is geometric.
  [`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md)
  stops if `n_age` is below 12.
- The validation bank covers re-equilibration after fixation and after a
  switch, seasonal profiles and step changes in inputs; every claim
  against the IBM passes.

## hrp2march 0.2.2

First release. The twin mirrors hrp2malaRia 0.2.2 by default and 0.2.3
with `ibm_version = "0.2.3"`.

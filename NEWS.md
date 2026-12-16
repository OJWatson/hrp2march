# hrp2march 0.2.3

* The twin mirrors `hrp2malaRia` 0.2.3: newborns are bitten at their own rate, hosts who die within the days the infectious
  reservoir looks back count for nothing in it, a new infection's strain is drawn from the reservoir `d.E + delay.mos` days
  earlier, under-5 cases, severe cases and deaths count ages below 5 years, and the top fever age band is open ended.
* `ibm_version` is removed: there is one behaviour, `hrp2malaRia` 0.2.3's.
* The default strain cap is `K = 8`, the cap the validation uses (was 5).
* Runs held past fixation (or past the loss of deleted strains) stay finite and non-negative: an age group's emptied state
  (T and P once deletions have fixed and nothing is detected) no longer distorts the second-order ageing.

# hrp2march 0.2.2

First release. The twin mirrors hrp2malaRia 0.2.2 by default and 0.2.3 with `ibm_version = "0.2.3"`.

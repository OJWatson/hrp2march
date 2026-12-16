# How the twin is built

[`hrp2march`](https://github.com/OJWatson/hrp2march) is a deterministic
twin of [`hrp2malaRia`](https://github.com/OJWatson/hrp2malaRia), the
individual-based model (IBM) of the spread of malaria parasites with
pfhrp2/3 deletions. Those parasites lack the HRP2 (and HRP3) protein
that most rapid diagnostic tests (RDTs) detect, so an RDT can miss them
and the infection goes untreated. The IBM simulates each person; the
twin follows the expected number of people in each group instead (a
mean-field model), so one run gives one answer, with no random seeds. It
is written in [`odin2`](https://mrc-ide.github.io/odin2/) and compiled
with [`dust2`](https://mrc-ide.github.io/dust2/). It takes the IBM’s
daily order of events and its constants. Because the twin follows the
strains each infected host carries and the decision to treat, switches
of diagnostic test are simulated directly, and prevalence, clinical,
severe and fatal malaria and the deleted share all come from one
internally consistent model.

This article describes how the twin is built and where it follows
`hrp2malaRia`. The validation article checks the twin against runs of
the IBM, claim by claim. Most figures here are drawn from runs of the
twin at an annual entomological inoculation rate (EIR, infectious bites
per person per year) of 5 and of 50, on the default grid, computed when
the article is built.

## The model at a glance

People are in one of six infection states, as in the model of Griffin
and colleagues that `hrp2malaRia` implements:

- **S**, susceptible: no infection that the model tracks.
- **D**, clinical disease: an untreated clinical case.
- **A**, asymptomatic: infected, with parasites that microscopy can
  detect (with a chance that falls with immunity).
- **U**, subpatent: infected, with parasites too few for microscopy.
- **T**, treated: a treated clinical case.
- **P**, prophylaxis: protected by the drug after treatment, and not
  infectable.

![\*\*Figure 1.\*\* The human infection states and the mosquito states,
and the flows between them. Grey arrows are infection and progression,
with mean durations; dotted arrows show that A and U hosts are infected
as S hosts are; dashed orange arrows are non-malarial fevers. The
diagnostic test acts at each diamond: a case or fever is treated if care
is sought and the test is positive. S and U hosts with a fever test
negative and are treated only when the result is
ignored.](model_files/figure-html/compartments-1.png)

**Figure 1.** The human infection states and the mosquito states, and
the flows between them. Grey arrows are infection and progression, with
mean durations; dotted arrows show that A and U hosts are infected as S
hosts are; dashed orange arrows are non-malarial fevers. The diagnostic
test acts at each diamond: a case or fever is treated if care is sought
and the test is positive. S and U hosts with a fever test negative and
are treated only when the result is ignored.

A new infection of an S, A or U host is clinical with a chance phi that
falls with the host’s clinical immunity. A clinical case is treated (T)
if care is sought, with chance `ft`, and the test is positive; otherwise
it is an untreated case (D). An infection that is not clinical goes to
A. A D host that is reinfected stays in D or is treated. Untreated cases
recover through A and U to S; treated cases pass through P to S. Hosts
in T and P are not infected.

The diagnostic test acts at every treatment decision. An RDT detects a
host that carries a wild-type (non-deleted) strain. A host whose strains
are all deleted is detected only by microscopy, or treated anyway when a
negative RDT is ignored. Non-malarial fevers (fevers from other causes)
bring hosts to a test too: a D or A host with a fever who seeks care is
tested and, if positive, treated. This is where deletions are selected
for: a host carrying only deleted strains escapes treatment more often,
stays infectious for longer and passes its strains on.

Mosquitoes are susceptible, exposed (infected, but not yet infectious)
or infectious. They are infected by biting infectious humans and become
infectious 10 days later; their infectious bites infect humans.

## The state and the day

**Cells.** Humans are grouped by age and by how often they are bitten. A
cell is one age group in one biting class, and holds the expected number
of people in each of the six states. Inside D, A, U and T, hosts are
further split by how many strains they carry and whether any of them is
wild-type: the strain layer, described under [Strains](#strains). Each
cell also carries mean immunities, how spread out immunity is within the
cell, and immunity by infection state, all described under
[Immunity](#immunity).

![\*\*Figure 2.\*\* The grid at EIR 50. Top: the 132 age groups by 5
biting classes, 660 cells, shaded by the share of each cell that is
infected; the outlined cell is the one below. Bottom: inside that cell
(two-year-olds in the second-highest biting class), the share of its
people in each state and, in each infected state, how its hosts are
split by strain count and by whether they carry a wild-type strain.
Hosts with several strains almost always carry a wild-type one while
deletions are rare.](model_files/figure-html/grid-1.png)

**Figure 2.** The grid at EIR 50. Top: the 132 age groups by 5 biting
classes, 660 cells, shaded by the share of each cell that is infected;
the outlined cell is the one below. Bottom: inside that cell
(two-year-olds in the second-highest biting class), the share of its
people in each state and, in each infected state, how its hosts are
split by strain count and by whether they carry a wild-type strain.
Hosts with several strains almost always carry a wild-type one while
deletions are rare.

At the default grid (`n_age = 120`, `n_het = 5`, `K = 5`) there are 132
age groups (12 daily groups for the first 12 days of life, then 120) and
5 biting classes, so 660 cells. Each cell holds 95 numbers: S and P (2);
for each of the 4 infected states and each of the 5 strain levels, the
hosts without a wild-type strain, the hosts with one and their deleted
strains (60); the summed strains of the pooled level, for both groups in
each infected state (8); four mean immunities, two spreads and the
never-boosted share (7); and three immunities in each of the six states
(18). With the mosquitoes, the delay lines (records of the last few
days’ values), the switch window and the outputs, the state has 63,528
numbers, and a 20 year run takes tens of seconds on one core.

A day follows the IBM’s order:

1.  Bites and infection of S, D, A and U hosts, with the new strain
    added and the treatment decision.
2.  Progression of the uninfected: T to P to S, and D to A to U to S,
    which can chain within a day.
3.  Non-malarial fevers.
4.  Strain loss.
5.  Ageing, death and births.

The progression probabilities are the IBM’s mean durations (D 5, A 195,
U 110, T 5, P 25 days) as daily chances, with the chains (a host passing
through more than one state in a day) solved exactly. As in the IBM, a
bitten host can be infected only if it is in S, D, A or U that day, and
a host loses a strain only while it carries more than one, so every host
in D, A, U and T carries at least one strain.

## Age, heterogeneity and demography

**Age groups.** The first `d.E` = 12 days of life have a group each, so
everyone moves on every day. After them, `n_age` groups are spaced
evenly in log(1 + age) up to `max_age` = 100 years, with a boundary at
each of 0, 1, 2, 5, 10, 15, 20, 21, 30, 40, 60, 80 and 100 years so that
the IBM’s reporting windows (under 5, 2-10, the mothers aged 20-21) fall
on group edges. The grid is fine at young ages because that is where the
chance of severe disease changes fastest with immunity. The default grid
has 132 groups. At 120 groups every baseline output is within 0.06% of
the same model at 240, and at 60 within 0.33%.

**Second-order ageing.** People leave an age group for the next at the
group’s upper edge, so the outflow should carry the state shares and
immunity of the people at that edge, not the group’s averages. The twin
estimates the edge values by extending the line from the group below
through the group’s own value (less half a day’s ageing). A limiter, one
scale factor per cell applied to every state’s slope, keeps the edge
shares summing to one and at least half the group’s. A state that has
emptied (T and P once deletions have fixed and nothing is detected, held
at round-off) neither limits the slopes nor takes one. The strain layer
moves in proportion within each state. The population’s flows and age
distribution are those of the exact exponential, and the error from the
grid shrinks with the square of the group width (second order) rather
than in proportion to it.

**Heterogeneity.** How often a person is bitten varies log-normally
between people. The twin represents that spread by `n_het` = 5 biting
classes, each a representative biting rate with a weight (the nodes and
weights of Gauss-Hermite quadrature), chosen so that together they
reproduce the log-normal’s spread. `hrp2malaRia`’s `zeta.sd` (1.67) is a
variance. A host’s biting rate also has an age factor.

**Demography.** The population is closed with a constant death rate (a
mean life of 21 years) and births equal to deaths, which gives an
exponential age distribution.

**Newborns.** `hrp2malaRia`’s bites use each person’s biting rate `d.E`
days back, so a newborn is bitten at the rate of the person it replaced
for its first 12 days. With `ibm_version = "0.2.2"` the heterogeneity
index of the daily groups is then the predecessor’s class: a log-normal
with the death-weighted mean and spread of the dead’s age factor times
their zeta, on the same nodes. At day 12 newborns take their own class,
shared out by the node weights. With `ibm_version = "0.2.3"` newborns
are bitten at their own rate and nothing is mixed. Newborns start as if
just boosted (`hrp2malaRia` sets their last bite and infection times to
their birth day), so along the daily groups the chance a boost is
allowed is one minus the cohort’s boosts over the last `u - 1` days.

## Mosquitoes and the reservoir

Mosquito emergence is `mv0 mu0`, with `mv0` the IBM’s equilibrium
density for the input EIR. Mosquitoes feed, become infected from the
infectious reservoir, incubate for `delay.mos` = 10 days and die as in
`hrp2malaRia`.

The infectious reservoir is the humans’ infectiousness to mosquitoes,
summed over people, `d.gam` = 12 days back (the twin keeps a delay line
of it). D, T and U hosts contribute their state’s infectiousness, and A
hosts one between U’s and D’s that depends on their own blood-stage
immunity.

**Mosquitoes carry no strain type in `hrp2malaRia`.** A new human
infection’s strain is drawn from the human reservoir’s deleted share
`delay.mos` days earlier, with the deleted share weighted by `fitness`.
The twin keeps a delay line of the two reservoir totals, so it needs no
two-strain mosquito compartments.

## Immunity

The twin follows the IBM’s four acquired immunities: pre-erythrocytic
(`IB`, which lowers the chance a bite infects), clinical (`ICA`, which
lowers the chance an infection is clinical), blood-stage (`ID`, which
sets detection by microscopy and infectiousness) and severe (`IVA`), and
maternal clinical (`ICM`) and severe (`IVM`) immunity, which are taken
from the mean of the 20-21 year old mothers as in the IBM. Each acquired
immunity is a count of past boosts that decays exponentially, and the
twin carries each as a mean over its cell. Prophylaxis after treatment
ends at a constant daily rate (an exponentially distributed duration),
as in `hrp2malaRia`.

**Refractory boosts.** A bite or infection boosts an immunity by one,
unless the host was boosted within the last `u` days, its refractory
period (`uB`, `uC`, `uD`, `uV` for the four immunities: about 7, 6, 9
and 11 days). Past the daily groups, a bite boosts `IB` with probability
`1 / (1 + p (uB - 1))`, with `p` the daily bite chance. An infection
boosts `ICA` or `ID` with
`1 / (1 + h (u - 1) (1 - pT) (1 - pf)^(u / 2))`: hosts boosted in the
window and since sent to T are not infectable, `h` is the infection
chance, `pT` the share of infections ending in T, and fevers move D and
A hosts to T on about `u / 2` days of the window.

Two further settings, both on by default, make the twin’s cells behave
like the IBM’s groups of people, who do not all have the same immunity:
the within-cell spread of immunity (`ica_var`), and immunity by
infection state (`imm_state`). With both off the twin is the cell-mean
model, in which everyone in a cell has the cell’s mean immunity.

### Within-cell spread of immunity (`ica_var = TRUE`)

**Why people in one cell differ.** Everyone in a cell has the same age
and the same biting rate, so each day they all face the same chance of
infection. By chance, though, some have been infected often and some
rarely, and since each infection boosts immunity, their immunities
differ. In a cell of eight-year-olds at EIR 50 (middle biting class),
clinical immunity has a mean of 31 with a standard deviation of 4.7.

**Why that matters.** The chance that an infection becomes clinical,
phi, is a curved function of immunity, and so is the chance that it
becomes severe, theta. The average of a curved function over a group of
people is not the function at their average immunity. Where the curve
bends upwards, the people below the average add more cases than the
people above it take away, so the average of the values is above the
value at the average; where it bends downwards, the average of the
values is below. A twin that carried only each cell’s mean immunity
would therefore get disease wrong in a consistent direction: too few
clinical cases in older children and adults, slightly too many in young
children, and too few severe cases at every age, because the curve for
severe disease bends upwards over almost the whole range of immunity
that people have.

**What the twin does.** It also carries how spread out immunity is
within each cell, its variance, and takes phi as the average of the
curve over that spread. The people of a cell are taken to have
log-normally distributed clinical immunity (a skewed distribution of
positive values) with the cell’s mean and variance, and phi is averaged
over nine representative values of it, each with a weight (`n_q` = 9
quadrature points). With immunity by infection state on, the same is
done within each state, with the part of the spread that is not already
explained by the differences between the states’ means.

![\*\*Figure 3.\*\* The within-cell spread of immunity in two real
cells, middle biting class. Top: the chance that an infection is
clinical (left) or severe (right) against the host's immunity; the open
circle is the value at the cell's mean immunity, the filled circle the
average of the values over the cell's people. Bottom: how immunity is
spread over the people of the cell. The curves include the cell's
maternal immunity and the boost of the infection itself. This is the
cell-level calculation; the twin does the same within each infection
state.](model_files/figure-html/spread-cell-1.png)

**Figure 3.** The within-cell spread of immunity in two real cells,
middle biting class. Top: the chance that an infection is clinical
(left) or severe (right) against the host’s immunity; the open circle is
the value at the cell’s mean immunity, the filled circle the average of
the values over the cell’s people. Bottom: how immunity is spread over
the people of the cell. The curves include the cell’s maternal immunity
and the boost of the infection itself. This is the cell-level
calculation; the twin does the same within each infection state.

![\*\*Figure 4.\*\* How far the average over a cell's people is from the
value at the cell's mean immunity, by age, for the chance of clinical
and of severe disease (middle biting class, cell level as in Figure 3).
Above zero, the cell-mean model gives too few cases; below, too
many.](model_files/figure-html/spread-age-1.png)

**Figure 4.** How far the average over a cell’s people is from the value
at the cell’s mean immunity, by age, for the chance of clinical and of
severe disease (middle biting class, cell level as in Figure 3). Above
zero, the cell-mean model gives too few cases; below, too many.

**Where the spread comes from.** The twin updates each cell’s variance
of `ICA` every day. All hosts’ immunity decays by the same factor, so
the variance shrinks by that factor squared. Then the day’s boosts add
to it. If boosts arrived completely at random (a Poisson process), the
number of boosts a host gets over a long period would have a variance
equal to its mean, and the variance would grow each day by the mean
boost per person. Boosts are more regular than that: after a boost a
host cannot be boosted again for its refractory period (`uC` - 1, about
5 days), and a treated host then spends time in T and P, where it cannot
be infected. Regular arrivals vary less from host to host, so the twin
multiplies the mean boost by the Fano factor of the boosts: the variance
of a host’s number of boosts divided by its mean. It is 1 for boosts
that arrive at random and below 1 here, because the refractory period
spaces the boosts out. For boosts that follow one another with gaps of
varying length, the Fano factor over a long period is the variance of
the gap divided by the square of its mean, and the twin takes the gap as
the refractory period, plus the time left in T and P, plus the wait for
the next infection at the daily infection chance `h`. At low
transmission the wait dominates and the factor is close to 1 (0.90 at
`h` = 0.01, ignoring T and P); at high transmission the fixed refractory
period is a larger part of the gap and the factor falls (0.40 at `h` =
0.1). The variance ages with the cell, as the mean immunities do.

**How much it changes disease.** The table compares the twin with the
spread on and off, each at its own equilibrium on the default grid.

| per person per year | EIR 5, off | on | change | EIR 50, off | on | change |
|:---|---:|---:|---:|---:|---:|---:|
| clinical incidence, all ages | 0.4405 | 0.4427 | +0.5% | 0.7494 | 0.7575 | +1.1% |
| clinical incidence, under 5 | 0.5739 | 0.5713 | -0.5% | 2.166 | 2.171 | +0.2% |
| severe incidence, all ages | 0.005642 | 0.006276 | +11.2% | 0.007898 | 0.008734 | +10.6% |
| severe incidence, under 5 | 0.02044 | 0.02176 | +6.4% | 0.03445 | 0.03799 | +10.3% |

Clinical incidence over all ages changes little (+0.5% at EIR 5 and
+1.1% at EIR 50), because the young children, where the curve bends
down, and the older children and adults, where it bends up, partly
cancel. Severe incidence rises by 11.2% at EIR 5 and 10.6% at EIR 50,
because the severe curve bends up wherever severe cases occur (Figure
4).

**Severe disease and the hosts never infected.** `IVA` is carried as
`ICA` is, with its own within-cell variance (the same Fano factor, at
its refractory period `uV` - 1, about 10 days). One part of its spread
needs separate treatment. `IVA` is a decayed count of boosts, so a host
that has never been infected has exactly zero: within a cell there is a
lump of hosts at zero, and no smooth distribution fitted to the cell’s
mean and variance puts weight exactly there. Those hosts have the
highest chance of severe disease, and at low transmission they are many
(they carry 15-85% of severe cases at EIR 2), so the twin carries the
never-boosted share `p0` of each cell and takes theta over the lump at
zero plus a gamma distribution (another skewed distribution of positive
values) for the boosted hosts, as in the right of Figure 3. Clinical
immunity needs no such lump: phi is flat at low immunity, so the hosts
at zero have nearly the same phi as those just above them. The details
are under [Severe disease and deaths](#severe).

### Immunity by infection state (`imm_state = TRUE`)

Part of the spread within a cell lines up with infection state, because
a host’s state records its recent history. Hosts in S have not been
infected for some time, or ever, so they have had fewer boosts than the
cell’s average. Hosts in A and U were infected recently and, at high
transmission, repeatedly. Hosts in D and T have just been infected and
boosted, but they are also the infections that turned clinical, which
favours hosts with low immunity. In young children the first effect
dominates: where most of the cell has never been infected, the infected
carry several times the cell’s mean immunity. In older children and
adults the states differ by a few per cent, and the second effect shows:
D and T hosts sit slightly below A hosts.

![\*\*Figure 5.\*\* Mean clinical immunity of the hosts in each
infection state, relative to the mean of their whole cell, by age
(middle biting class). The uninfected (S) carry less than their cell's
mean and the infected more, most of all in young children at low
transmission. T hosts follow D, and P hosts follow D and T. Blood-stage
and severe immunity show the same
pattern.](model_files/figure-html/by-state-1.png)

**Figure 5.** Mean clinical immunity of the hosts in each infection
state, relative to the mean of their whole cell, by age (middle biting
class). The uninfected (S) carry less than their cell’s mean and the
infected more, most of all in young children at low transmission. T
hosts follow D, and P hosts follow D and T. Blood-stage and severe
immunity show the same pattern.

The twin carries `ICA`, `ID` and `IVA` summed over the hosts of each of
the six states (each state’s immunity “mass”, which divided by the
state’s hosts gives their mean), and the sums move with the hosts:
infected hosts take their boost, clinical cases carry the low-immunity
side of their source state, and each state ages with the mean at its own
upper edge. phi is taken for each source of an infection (S, A or U) at
that state’s mean `ICA`, and theta likewise. Detection and
infectiousness of A hosts, and PCR detection of U hosts, use their own
state’s mean `ID`. Maternal immunity uses the cell mean. These mean
immunities match those of the IBM’s people: for example S hosts’ `ICA`
is 21% below the cell mean in under-5s at EIR 1 and 7% at EIR 200.

## Strains

`hrp2malaRia` gives each person counts of wild-type and deleted strains.
Every new infection adds one strain, drawn from the lagged reservoir. A
host with more than one strain loses each at rate `1 / (d.A + d.U)`
while it is in D, A, U or T, and the last strain is never lost. T to P,
U to S and death clear every strain. A host’s infectiousness is split
pro rata, so the deleted reservoir gets `nD / n` of it, where `n` is the
host’s strain count and `nD` its deleted strains.

In the IBM, host transitions depend on a host’s strains only through
whether no wild-type strain is present at a treatment decision (a new
infection or a non-malarial fever). The deleted count never changes a
transition: it sets only the reservoir split `nD / n`.

**What is tracked.** Each infected state, in each cell, is indexed by
the strain count `n` and by whether any wild-type strain is present.
Counts 1 to `K - 1` are tracked exactly; hosts with `K` or more strains
are pooled in one level, the tail. For the hosts with a wild-type strain
the twin carries their summed deleted strains, a mean rather than a
distribution; for the pooled level it also carries the summed strains of
each group.

|  | strain counts 1 to `K - 1`, each exactly | `K` or more, pooled |
|----|----|----|
| hosts with no wild-type strain (all strains deleted) | hosts (`a`) | hosts (`a`) and their strains (`An`) |
| hosts with a wild-type strain | hosts (`b`) and their deleted strains (`bD`) | hosts (`b`), their deleted strains (`bD`) and all their strains (`Bn`) |

Indexing by count and wild-type presence, rather than by both counts
(wild-type and deleted), makes the cost grow in proportion to `K` rather
than with its square.

![\*\*Figure 6.\*\* How many strains infected hosts carry, at EIR 5 and
50, from the twin's state after a year's run. Counts 1 to 4 are tracked
exactly (dark: a wild-type strain present; light: deleted strains only).
Hosts with 5 or more are pooled; the pale bars show the shape the twin
assumes inside the pooled level, from its mean count. The dashed line is
the default cap, the dotted line the cap of 8 used in the
validation.](model_files/figure-html/strains-1.png)

**Figure 6.** How many strains infected hosts carry, at EIR 5 and 50,
from the twin’s state after a year’s run. Counts 1 to 4 are tracked
exactly (dark: a wild-type strain present; light: deleted strains only).
Hosts with 5 or more are pooled; the pale bars show the shape the twin
assumes inside the pooled level, from its mean count. The dashed line is
the default cap, the dotted line the cap of 8 used in the validation.

**Closures.** A closure is a rule that stands in for detail the twin
does not track. The strain layer needs three.

- The chance that exactly one strain is wild-type, given `n` and the
  mean deleted count, is needed when a host loses a strain (losing its
  only wild-type strain moves it to the deleted-only group). The twin
  takes the wild-type count as binomial, as if each strain were
  wild-type independently, conditioned on at least one being wild-type
  (a zero-truncated binomial; exact for `n` up to 2), and reads it from
  a precomputed table, interpolated in both directions
  ([`p1_closure()`](https://ojwatson.github.io/hrp2march/reference/p1_closure.md)
  is the same lookup in R). The update of the deleted counts needs
  nothing else.
- Inside the pooled level the count is taken to be shifted-geometric
  (each count above `K` less likely than the one below by a constant
  factor, set by the level’s mean count), or negative binomial of shape
  `tail_r` (a geometric is shape 1; larger shapes are closer to
  Poisson). Every pooled host loses a strain with a probability common
  to both groups, so the pooled level’s total flows do not depend on the
  group.
- The pooled level’s share of the deleted reservoir. Each host splits
  its infectiousness equally among its strains, so what counts is each
  pooled host’s deleted share `nD / n`, and under selection that share
  falls with the strain count. The twin takes a host’s deleted share as
  a straight line in `1 / n` through two points: the exact level
  `K - 1`, and the pooled level’s deleted share of strains,
  `sum(nD) / sum(n)` over both groups, at its mean count. It then
  averages the line over the pooled counts. When strain labels are
  neutral (deleted and wild-type strains behave the same) the line is
  flat and the split is exact, which matters: a split that is not
  neutral manufactures selection. Under neutrality every level and the
  pooled level keep the same deleted share.

**The cap `K`.** Many hosts sit above the cap at high transmission
(Figure 6), but they still count in full: the pooled level keeps their
number, their total strains and their deleted strains, split by whether
a wild-type strain is present, which is all a treatment decision looks
at. What it approximates is how those strains are spread among the
pooled hosts, and that matters little once hosts carry many strains.

The selection coefficient, the yearly gain in the log-odds of the
deleted share, is within 0.5% of its value at `K = 30` with a cap of 8,
the cap the validation uses, and within 1.4% with the default cap of 5
(at EIR 2, 20 and 100; the strain-cap claim of the validation article).

In a single-cell test (fixed infection chance, chance of clinical
disease and deleted share of new infections, against an exact grid of
both counts) the error in the selection signal, the gain in the log-odds
of the deleted share, falls with `K`. At `K = 3` it is at most 4% in
most cells, at `K = 5` at most 5% in most with a worst of 15% in cells
of high infection chance and low chance of clinical disease, and at
`K = 8` at most 2% in most with a worst of 8%. The remaining error is
the pooled level’s split at high infection chance, where the true signal
is also smallest.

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
between knots by `odin2`’s `interpolate()`. A knot at time `t` holds
from day `t + 1`, so `hrp2malaRia`’s value for day `d` of its run (its
inputs are one value per day) is the twin’s knot at time `d - 1`. A
constant series reproduces the scalar run bit for bit, and a step equals
stopping and restarting from the saved state with the new value.

**The threshold switch.** `hrp2malaRia` keeps each day’s clinical cases,
and those carrying only deleted strains, over the whole population in a
365-day window that it empties at seeding (when deleted strains are
introduced). At the start of each day with the window full (from day
366), if the window’s share of deletion-only cases exceeds
`switch_threshold`, the switch triggers that day. From
`round(365 x switch_delay)` days later, that day included, microscopy
use is `switch_microscopy_use`. The twin keeps the same window of its
expected daily cases and applies the same rule on the same days, so it
triggers where the expected share first crosses the threshold. A run
with the switch equals one without it whose microscopy use steps on the
switch day.

**Non-malarial fevers (`nmf = TRUE`).** Each day, after infection and
progression and before strain loss, every host has a fever with
probability `1 - exp(-r / 365)`, with `r` from `hrp2malaRia`’s age bands
(`fever.age.breaks`, `annual.nmf.per.age.bracket` times
`nmf.multiplier`), averaged over each age group. Treatment is sought
with probability `ft` (`hrp2malaRia` 0.2.2). A host in D or A with a
wild-type strain goes to T with its strains with probability `ft`, and
otherwise with probability `ft` times `qd`. A host in S goes to P, and
one in U to T with its strains, with probability `rdt_nonadherence`
times `ft`. T and P are untouched, and treatment of a fever is not
counted as incidence. The refractory and variance closures take a
treated fever as the chance a D or A host is sent to T.

## Severe disease and deaths

Severe disease and deaths are outputs only: they do not feed back into
the dynamics. They follow `hrp2malaRia` 0.2.0, which follows the severe
disease of
[`malariasimulation`](https://mrc-ide.github.io/malariasimulation/).

Every new infection of an S, D, A or U host is severe with probability

`theta = theta0 (theta1 + (1 - theta1) / (1 + fv ((IVA + IVM) / IV0)^kV))`,

with `fv = 1 - (1 - fv0) / (1 + (age / av)^gv)`. `IVA`, the acquired
severe immunity, is boosted like `ICA` (refractory `uV`) and decays at
`d.VA`; `IVM` is maternal. Unlike `malariasimulation`, there is no +0.5
offset, as for `hrp2malaRia`’s phi. Severe disease is independent of
whether the infection is clinical or treated.

`IVA` is carried as `ICA` is: a cell mean, with `ica_var` its
within-cell variance (with the same Fano factor of the boosts at its
refractory period), and with `imm_state` its masses by state, where
clinical cases carry `ICA`’s low-immunity ratio (the two are boosted by
the same infections and decay at the same rate). theta is taken by
source state at that state’s mean `IVA` plus the mean boost and `IVM`.

The never-boosted share `p0` (the hosts at exactly zero `IVA`; see the
end of [Within-cell spread of immunity](#spread)) is aged as `IVA`: in
the daily groups it leaves at the infectable share once a boost is
allowed, and beyond them all such hosts are in S. With `ica_var` theta
is taken over the lump at 0 (with `imm_state`, a share
`min(p0 N / S, 1)` of S hosts) plus a gamma for the boosted hosts, with
their mean and their variance about their state means from the cell’s
variance. The gamma is evaluated at the same nine quadrature points,
turned into gamma values by a standard approximation (the
Wilson-Hilferty cube root). Every host, those at zero included, takes
the day’s mean boost. With the spread off, theta is taken at the cell’s
mean `IVA`.

Deaths follow [`postie`](https://github.com/mrc-ide/postie). A new
infection causes a death with probability

`theta (0.58 p + 1 - p) 0.2244`,

where `p` is the share treated and
`0.2244 = (0.8 x 0.065 + 0.2 x 0.60) / 0.8 / (0.1 x 0.58 + 0.9)`. The
constants are `postie`’s: hospitalised severe cases are 80% of all
severe cases, with case fatality 0.065 in hospital and 0.60 outside, and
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
builds the profile from the seven Fourier terms `ss` of rainfall as
`hrp2malaRia`’s `seasonality()` does: normalised to mean 1 and floored
at 0.001. The IBM’s mosquito step to global time `T` takes day
`T mod 365 + 1`. In a continuation call `hrp2malaRia`’s `theta` keeps
the burn-in’s phase (only when `ss` is given again), so the twin’s time
0 is given as the IBM’s global time at seeding (`season_t0`).

The density `mv0` is kept, so the realised annual EIR falls under strong
seasonality: adult EIR by 11% in the twin and by 10 to 15% in the IBM
for Haut-Katanga’s profile at EIR 5 and 50, and by 0.4% for Equateur’s
milder profile (two provinces of the Democratic Republic of the Congo).

There is no exact periodic start. `hrp2march_run(burn_years = )` runs
`hrp2malaRia`’s burn-in (the years before seeding: every strain
detected, fitness 1, no switch) from the non-seasonal start at the same
density, then empties the switch window. The cycle repeats to 0.1% in
PfPR 2-10 and clinical incidence after 15-19 years for the strong
profile (0.3-0.45% after 10, 1-1.6% after 5) and after 3-4 years for the
mild one. The slow part is immunity settling to the lower annual
transmission. A start from the non-seasonal equilibrium at the matching
annual EIR shortens this to 11 years at EIR 5.

## The start state

[`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md)
solves the model’s equilibrium for the input EIR and the first value of
`ft`, with every strain detected and full adherence, as `hrp2malaRia`’s
burn-in runs. With fevers on, the start is the fevers-on steady state at
the IBM’s fever-free mosquito density. The solution repeats an update of
the cell, immunity-by-state and strain layers until nothing changes (a
fixed point; for the state masses, a 6 by 6 linear system per biting
class), and finds the density of infectious mosquitoes by a root search.
Then the strains are assigned: each strain is deleted independently with
probability `init_freq`, which remixes the groups in closed form, as
`freq.adjust` does in the IBM. With no selection (`rdt_det = 1`,
`fitness = 1`) the strain labels are neutral, so the model stays at its
start for as long as it runs, at whatever deleted share is given. With
non-adherence above zero, S and U fevers then start a small transient at
day 0, as they do in the IBM at seeding.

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

## Following `hrp2malaRia` versions

`ibm_version` sets every behaviour that `hrp2malaRia` 0.2.3 fixes, so
the twin flips with the IBM.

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

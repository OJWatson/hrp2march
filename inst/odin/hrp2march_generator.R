# hrp2march: mean-field twin of hrp2malaRia (R/hrp2-simulation.R) on its daily clock.
# Humans are held in [age, het] cells: one age group in one biting class. As in the IBM, a bitten host can be
# infected only if it is in S, D, A or U today, and a host loses a strain only while it carries more than one, so
# every host in D, A, U and T carries at least one. D, A, U and T carry the strain layer (see the model article,
# Strains): level k holds hosts with n = k strains (k < K) and level K (= n_lev) the pooled hosts with n >= K; there
# is no level for zero strains. a: hosts with no wild-type strain; b: hosts with a wild-type strain, bD: their summed
# deleted strains; An, Bn: the summed strains of the a and b hosts in the pooled level. State index: 1 D, 2 A, 3 U,
# 4 T (and, where all six states are used, 5 S, 6 P). A day: bites and infection (with the strain added and the
# treatment decision), then progression of the uninfected (T -> P -> S and D -> A -> U -> S can chain within a day),
# non-malarial fevers, strain loss, then ageing, death and births.
# The first d.E days of life are daily age groups (i <= n_nb); newborns are bitten at their own rate.

# added to denominators so that an empty cell or state divides to 0 rather than NaN
tiny <- 1 / 1e300

## ---- dimensions ----
# age groups (daily groups included), biting classes, and the strain cap
n_age <- parameter(type = "integer", constant = TRUE)
n_het <- parameter(type = "integer", constant = TRUE)
K <- parameter(type = "integer", constant = TRUE)
n_lev <- parameter(type = "integer", constant = TRUE)   # K: levels 1..K - 1 exact, K the pooled level
n_z <- parameter(type = "integer", constant = TRUE)     # p1 table: rows, the wild-type mean axis
n_v <- parameter(type = "integer", constant = TRUE)     # p1 table: columns, the strain count axis
n_lag <- parameter(type = "integer", constant = TRUE)   # d.E - 1: today's bites come from mosquitoes this many days ago
lag_g <- parameter(type = "integer", constant = TRUE)   # delay.gam - 1: lag of the reservoir that infects mosquitoes
d_mos <- parameter(type = "integer", constant = TRUE)   # extrinsic incubation (delay.mos)
n_res <- parameter(type = "integer", constant = TRUE)   # delay.gam + delay.mos + d.E - 1: lag of the strain draw
n_tt <- parameter(type = "integer", constant = TRUE)    # knots of the time-varying diagnostics
n_nb <- parameter(type = "integer", constant = TRUE)   # daily age groups: the first d.E days of life

## ---- grid, demography, heterogeneity ----
# by age group: the daily ageing rate into the next group, the second-order ageing weight (see ageing below), the age
# factor of detection, maternal clinical immunity's decay averaged over the group, and the chance of surviving the
# reservoir's look-back; then each group's share in the mothers' (20-21), under-5, 2-10 and adult (over 18) windows
r_age <- parameter(); th <- parameter(); fd <- parameter(); icm_f <- parameter(); ps_res <- parameter()
mask20 <- parameter(); w_u5 <- parameter(); w_210 <- parameter(); w_ad <- parameter()
dim(r_age, th, fd, icm_f, ps_res, mask20, w_u5, w_210, w_ad) <- n_age

# share of people in each biting class (the Gauss-Hermite weights)
het_wt <- parameter()
dim(het_wt) <- n_het
wb <- parameter(); wr <- parameter()   # relative biting rate: for bites, and as weight in the reservoir
dim(wb, wr) <- c(n_age, n_het)

# daily chance of death, the same at every age
mu <- parameter()

## ---- strain-layer constants by level ----
# by level: strain count n (K for the pooled level), strains counted per host (0 for the pooled level, whose strains
# are in An and Bn), daily chance a host loses a strain (0 at one strain; the pooled level is handled apart), and 1 / n
nn <- parameter(); cn <- parameter(); ln <- parameter(); inv_n <- parameter()

# (n - 1) / n, for the deleted strains kept by b hosts that lose one; the p1 table's lookup constants for n (lz the
# row scale, fvl and ivl the column's fraction and index)
fdn <- parameter(); lz <- parameter(); fvl <- parameter()

# reservoir weights: an a host (all its strains deleted, 1) and each deleted strain of a b host (1 / n); 0 for the
# pooled level, whose share is found apart
wa_res <- parameter(); wn_res <- parameter()
ivl <- parameter(type = "integer")
dim(nn, cn, ln, inv_n, fdn, lz, fvl, wa_res, wn_res, ivl) <- n_lev

# p1 = P(exactly one wild-type | n strains, a wild-type present), on a grid of z = log(n - d) / log(n), with d the mean
# deleted count (rows), and v = log(n - 2) (columns)
p1_tab <- parameter(); dim(p1_tab) <- c(n_z, n_v)
n_inv <- parameter(type = "integer", constant = TRUE)   # E[1/n] table for the tail's reservoir split

# step of the E[1/n] table's axis, u = log(mean count - K + 1)
du_inv <- parameter()
inv_tab <- parameter(); dim(inv_tab) <- c(n_inv, 4)   # by state (the same column for a geometric tail)
tail_nb <- parameter(type = "integer", constant = TRUE)   # tail count shape: 0 shifted geometric, 1 negative binomial
tail_r <- parameter(); dim(tail_r) <- 4                    # ... of size tail_r by state (1: the geometric)

# the p1 table's lookup constants at n = K, for the pooled hosts at K
lzK <- parameter(); fvK <- parameter(); ivK <- parameter(type = "integer")

# daily loss rate of each strain, 1 / (d.A + d.U)
mu_s <- parameter()

## ---- human constants (hrp2malaRia defaults) ----
# one day's progression of an uninfected host, chains included: cXY = P(X -> Y)
cDD <- parameter(); cDA <- parameter(); cDU <- parameter(); cDS <- parameter()
cAA <- parameter(); cAU <- parameter(); cAS <- parameter(); cUU <- parameter(); cUS <- parameter()
cTT <- parameter(); cTP <- parameter(); cTS <- parameter(); cPP <- parameter(); cPS <- parameter()

# daily decay of IB, ICA and ID
eB <- parameter(); eC <- parameter(); eD <- parameter()
ub <- parameter(); uc <- parameter(); ud <- parameter()   # refractory periods less a day

# the same split into whole days (refX) and the fraction left (frcX), for the newborn cohort in the daily groups
refB <- parameter(type = "integer", constant = TRUE); refC <- parameter(type = "integer", constant = TRUE)
refD <- parameter(type = "integer", constant = TRUE); frcB <- parameter(); frcC <- parameter(); frcD <- parameter()
n_pad <- parameter(type = "integer", constant = TRUE)   # >= max(refB, refC, refD, refV) + 1
n_cb <- parameter(type = "integer", constant = TRUE)    # n_pad + n_nb + 1

# chance a bite infects, by pre-erythrocytic immunity IB
b0 <- parameter(); b1 <- parameter(); IB0 <- parameter(); kB <- parameter()

# chance an infection is clinical (phi), by clinical immunity; PM: a newborn's share of its mother's ICA
phi0 <- parameter(); phi1 <- parameter(); IC0 <- parameter(); kC <- parameter(); PM <- parameter()

# chance microscopy detects an A host, by blood-stage immunity ID
d1 <- parameter(); ID0 <- parameter(); kD <- parameter()

# infectiousness to mosquitoes of D, U and T hosts; an A host's lies between U's and D's, set through g1
cD <- parameter(); cU <- parameter(); cT <- parameter(); g1 <- parameter()

## ---- mosquitoes ----
# mosquitoes' daily rate of biting humans, their daily death rate, their density per person at the input EIR, and
# the chance of surviving the extrinsic incubation
a_k <- parameter(); mu0 <- parameter(); mv0 <- parameter(); surv0 <- parameter()

# seasonality as hrp2malaRia's theta: emergence mv0 mu0 is multiplied by the day's value of an annual profile (seas, days
# of the year 1-365; all 1 without seasonality). The IBM's mosquito step to global time T takes day T mod 365 + 1; the
# twin's time 0 is global time seas_t0 (the IBM's time at seeding).
seas <- parameter(); dim(seas) <- 365
seas_t0 <- parameter()

# today's multiplier of emergence
th_s <- seas[as.integer((seas_t0 + time + 1) %% 365) + 1]

## ---- diagnostics (time-varying), the threshold switch, and fitness ----
# Values change at knot times tt (days): knot m holds from time tt[m], i.e. from day tt[m] + 1, so the IBM's value for
# day d of its run is the twin's knot at time d - 1.
tt <- parameter(); ft_v <- parameter(); rdt_v <- parameter(); mic_v <- parameter(); nad_v <- parameter()
dim(tt, ft_v, rdt_v, mic_v, nad_v) <- n_tt

# today's values: the chance care is sought (ft), the chance an RDT detects a host with only deleted strains (rdt),
# microscopy use before any switch (mic_in), and the chance a negative RDT is ignored and the host treated (nad)
ft <- interpolate(tt, ft_v, "constant")
rdt <- interpolate(tt, rdt_v, "constant")
mic_in <- interpolate(tt, mic_v, "constant")
nad <- interpolate(tt, nad_v, "constant")

# Threshold switch (hrp2malaRia's switch.threshold, switch.delay, switch.microscopy.use; sw_on = 0: none). The IBM keeps
# each day's clinical cases and those carrying only deleted strains over the last 365 days (emptied at seeding, the
# twin's start). At the start of a day with all 365 days recorded, if the share of the window's cases that carry only
# deleted strains exceeds sw_thr, the switch triggers that day (trig: its day number); from sw_del days on
# (round(365 x switch.delay)), that day included, microscopy use is sw_mic.
sw_on <- parameter(type = "integer", constant = TRUE); sw_thr <- parameter(); sw_del <- parameter(); sw_mic <- parameter()

# the window's clinical cases, and those carrying only deleted strains
Wc <- sum(clin_hist)
Wd <- sum(mono_hist)

# the trigger day: kept once set, else today's day number if the window is full and its share is over the threshold
trig_now <- if (trig > 0) trig else if (sw_on == 1 && time >= 365 && Wc > 0 && Wd > sw_thr * Wc) time + 1 else 0

# microscopy use in force today
mic <- if (trig_now > 0 && time + 1 >= trig_now + sw_del) sw_mic else mic_in

# chance a host with only deleted strains is detected (RDT, a negative RDT ignored, or microscopy), before ft
qd <- 1 - (1 - rdt) * (1 - nad) * (1 - mic)

# relative fitness of deleted strains: weights their share of the reservoir when a new infection's strain is drawn
fitness <- parameter()
pf <- parameter()   # daily probability of a non-malarial fever, by age (0 without fevers)
pfT[] <- pf[i] * ft   # ... for which treatment is sought (ft in every fever branch)
dim(pf, pfT) <- n_age

## ---- within-cell spread of clinical immunity ----
# ica_var = 1: carry the within-cell variance VC of ICA and take phi as its mean over a log-normal ICA with that mean
# and variance, on n_q normal nodes zq, wq. VC decays by the square of ICA's daily decay and gains each day the mean
# boost times the Fano factor of the boost renewal process: refractory uC - 1 days, then the time left in T and P,
# then a geometric wait at h (see the model article, within-cell spread).
ica_var <- parameter(type = "integer", constant = TRUE)
n_q <- parameter(type = "integer", constant = TRUE)
zq <- parameter(); wq <- parameter(); dim(zq, wq) <- n_q
mT_ <- parameter(); mP_ <- parameter(); vT_ <- parameter(); vP_ <- parameter()   # mean and variance of T and P stays

# imm_state = 1: ICA, ID and IVA carried as masses by state (MI[, , s, z]; s: 1 D, 2 A, 3 U, 4 T, 5 S, 6 P; z: 1 ICA,
# 2 ID, 3 IVA), moving with the hosts; phi of an infection uses the mean ICA of its source state (S, A or U), and
# detection and infectiousness of A hosts their own mean ID (U: its own, for PCR). With ica_var, clinical cases carry
# the low-immunity tail of their source state (E[X phi] / E[phi]). See the model article, immunity by infection state.
imm_state <- parameter(type = "integer", constant = TRUE)
ez <- parameter(); dim(ez) <- 3   # daily decay of ICA, ID and IVA

## ---- severe disease (outputs only; hrp2malaRia 0.2.0) ----
# Every new infection (of S, D, A or U) is severe with theta = th0 (th1 + (1 - th1) / (1 + fv ((IVA + IVM) / IV0)^kV)),
# from the post-boost acquired severe immunity IVA (boosted as ICA with refractory uV, decay eV) and maternal IVM. IVA is
# carried as ICA is: cell mean, within-cell variance VV (with ica_var) and masses by state (MI[, , , 3], with imm_state),
# plus the share of the cell never boosted (p0).
# Deaths per severe case: sev_sc (sev_rr p + 1 - p), p = ft x the infection's detection.
th0 <- parameter(); th1 <- parameter(); IV0 <- parameter(); kV <- parameter(); PVM <- parameter(); eV <- parameter()

# IVA's refractory period less a day, and the same split into whole days and the fraction left
uv <- parameter(); refV <- parameter(type = "integer", constant = TRUE); frcV <- parameter()
sev_rr <- parameter(); sev_sc <- parameter()

# by age group: theta's age factor, maternal severe immunity's decay averaged over the group, and bv0
fv <- parameter(); ivm_f <- parameter(); bv0 <- parameter()   # bv0: P(boost allowed) of a never-boosted host, by age
dim(fv, ivm_f, bv0) <- n_age

## ---- cell totals and maternal immunity ----
# hosts in each infected state of each cell, over the strain levels and both groups
Xtot[, , ] <- sum(a[i, j, , k]) + sum(b[i, j, , k])
dim(Xtot) <- c(n_age, n_het, 4)

# people in each cell
Npop[, ] <- S[i, j] + P[i, j] + sum(Xtot[i, j, ])

# hosts in each of the six states (1 D, 2 A, 3 U, 4 T, 5 S, 6 P)
xs[, , 1:4] <- Xtot[i, j, k]
xs[, , 5] <- S[i, j]
xs[, , 6] <- P[i, j]
dim(xs) <- c(n_age, n_het, 6)

# mean immunity of the hosts in each state (z: 1 ICA, 2 ID, 3 IVA), from the masses
mI[, , , ] <- max(MI[i, j, k, l], 0) / (xs[i, j, k] + tiny)
dim(mI) <- c(n_age, n_het, 6, 3)
ICAx[, ] <- if (imm_state == 1) max(sum(MI[i, j, , 1]), 0) / (Npop[i, j] + tiny) else ICA[i, j]   # cell mean
ICAs[, ] <- if (imm_state == 1) max(MI[i, j, 2, 1] + MI[i, j, 3, 1] + MI[i, j, 5, 1], 0) /
  (Xtot[i, j, 2] + Xtot[i, j, 3] + S[i, j] + tiny) else ICA[i, j]                         # hosts phi applies to
dim(ICAx, ICAs) <- c(n_age, n_het)

# ICA mass and people of the 20-21 year olds, the mothers
ICAm[, ] <- ICAx[i, j] * Npop[i, j] * mask20[i]
N20[, ] <- Npop[i, j] * mask20[i]
dim(Npop, ICAm, N20) <- c(n_age, n_het)

# a newborn's maternal clinical immunity; the mothers are all 20-21 year olds, as the IBM
ICM0 <- PM * sum(ICAm) / (sum(N20) + tiny)

# the same for severe immunity: the cell's mean IVA, the mothers' IVA mass and a newborn's IVM
IVAx[, ] <- if (imm_state == 1) max(sum(MI[i, j, , 3]), 0) / (Npop[i, j] + tiny) else IVA[i, j]
IVAm[, ] <- IVAx[i, j] * Npop[i, j] * mask20[i]
dim(IVAx, IVAm) <- c(n_age, n_het)
IVM0 <- PVM * sum(IVAm) / (sum(N20) + tiny)

## ---- bites, infection and the strain drawn ----
# deleted share of today's new inoculations: the reservoir's deleted share n_res days ago, weighted by fitness; and the
# wild-type share
om <- fitness * rd_hist[n_res] / (fitness * rd_hist[n_res] + rt_hist[n_res] - rd_hist[n_res] + tiny)
w_om <- 1 - om

# expected infectious bites per person today in each cell, from the infectious mosquitoes n_lag days ago
eir_d[, ] <- a_k * wb[i, j] * iv_hist[n_lag]

# chance of at least one infectious bite today
pbite[, ] <- 1 - exp(-eir_d[i, j])

## ---- refractory boosts (see the model article, refractory boosts) ----
# P(boost | bitten or infected): 1 / (1 + x (u - 1)) at a steady chance x a day. The IBM starts a
# newborn as if boosted at birth, so along the daily groups (one cohort, at today's rates) it is 1 minus
# the cohort's boosts in the last u - 1 days, birth included. cbX: cumulative boosts, n_pad zeros, then
# the birth (n_pad + 1), then daily group k at n_pad + 1 + k; rB, pbc, rD and rV read the allowed share
# in daily group k from them.
# IB: boosted by bites; each step adds the group's bitten share times the share allowed (1 minus the boosts in the
# last uB - 1 days, interpolated between whole days)
cbB[1:n_pad, ] <- 0
cbB[n_pad + 1, ] <- 1
cbB[(n_pad + 2):n_cb, ] <- cbB[i - 1, j] + pbite[i - n_pad - 1, j] *
  (1 - cbB[i - 1, j] + (1 - frcB) * cbB[i - 1 - refB, j] + frcB * cbB[i - 2 - refB, j])

# ICA, ID and IVA: boosted by infections of the infectable hosts (h x elig), each with its own refractory period
cbC[1:n_pad, ] <- 0
cbC[n_pad + 1, ] <- 1
cbC[(n_pad + 2):n_cb, ] <- cbC[i - 1, j] + h[i - n_pad - 1, j] * elig[i - n_pad - 1, j] *
  (1 - cbC[i - 1, j] + (1 - frcC) * cbC[i - 1 - refC, j] + frcC * cbC[i - 2 - refC, j])
cbD[1:n_pad, ] <- 0
cbD[n_pad + 1, ] <- 1
cbD[(n_pad + 2):n_cb, ] <- cbD[i - 1, j] + h[i - n_pad - 1, j] * elig[i - n_pad - 1, j] *
  (1 - cbD[i - 1, j] + (1 - frcD) * cbD[i - 1 - refD, j] + frcD * cbD[i - 2 - refD, j])
cbV[1:n_pad, ] <- 0
cbV[n_pad + 1, ] <- 1
cbV[(n_pad + 2):n_cb, ] <- cbV[i - 1, j] + h[i - n_pad - 1, j] * elig[i - n_pad - 1, j] *
  (1 - cbV[i - 1, j] + (1 - frcV) * cbV[i - 1 - refV, j] + frcV * cbV[i - 2 - refV, j])
dim(cbB, cbC, cbD, cbV) <- c(n_cb, n_het)

# chance a bite boosts IB: the cohort's allowed share in the daily groups, else 1 / (1 + pbite (uB - 1))
rB[, ] <- if (i <= n_nb) 1 - cbB[i + n_pad, j] + (1 - frcB) * cbB[i + n_pad - refB, j] + frcB * cbB[i + n_pad - 1 - refB, j] else
  1 / (1 + pbite[i, j] * ub)

## ---- the chance an infection is clinical (phi), with the within-cell spread ----
# ICA at the quadrature nodes (ica_var): log-normal with mean ICAs and variance VC, rescaled to the exact mean
# squared coefficient of variation of ICA in the cell, and the standard deviation of log ICA
cvq[, ] <- if (ICAs[i, j] > 1e-12) max(VC[i, j], 0) / ICAs[i, j]^2 else 0
lsq[, ] <- sqrt(log(1 + cvq[i, j]))

# ICA at each node relative to the mean (Xr), and rescaled by the nodes' quadrature mean (sXr, close to 1) so that the
# nodes' mean is exactly ICAs (Xq)
Xr[, , ] <- exp(lsq[i, j] * zq[k] - lsq[i, j]^2 / 2)
Xq[, , ] <- ICAs[i, j] * Xr[i, j, k] / sXr[i, j]
wXr[, , ] <- wq[k] * Xr[i, j, k]
sXr[, ] <- sum(wXr[i, j, ]) + tiny
dim(cvq, lsq, sXr) <- c(n_age, n_het)
dim(Xr, Xq, wXr) <- c(n_age, n_het, n_q)

# phi_p: phi with a provisional boost, 1 / (1 + h (uC - 1)) without the T and fever terms, plus maternal ICM. It feeds
# only pT, which the full boost chance below needs.
cpp[, ] <- ICM0 * icm_f[i] + 1 / (1 + h[i, j] * uc)
phq_p[, , ] <- wq[k] * phi0 * (phi1 + (1 - phi1) / (1 + ((Xq[i, j, k] + cpp[i, j]) / IC0)^kC))
phi_p[, ] <- if (ica_var == 1) sum(phq_p[i, j, ]) else
  phi0 * (phi1 + (1 - phi1) / (1 + ((ICAs[i, j] + cpp[i, j]) / IC0)^kC))

# share of today's infections of S, D, A and U hosts that end in T: clinical cases (phi_p) and reinfected D hosts that
# seek care and test positive (for sure with a wild-type strain after the new one, only the new strain counting for S
# and U; with qd otherwise)
pT[, ] <- ft * (phi_p[i, j] * (sum(N1b[i, j, ]) + qd * (sum(Nqa[i, j, ]) + sum(Nqb[i, j, ]))) + sum(Gb[i, j, ]) +
                  qd * sum(Ga[i, j, ])) / (h[i, j] * (S[i, j] + Xtot[i, j, 1] + Xtot[i, j, 2] + Xtot[i, j, 3]) + tiny)

# chance an infection boosts ICA (pbc), ID (rD) and IVA (rV): the cohort's allowed share in the daily groups, else
# 1 / (1 + h (u - 1) (1 - pT) (1 - pf)^(u / 2)). Of the hosts boosted in the last u - 1 days, those sent to T are not
# infectable today: pT is the share of infections ending in T, and fevers send D and A hosts to T on about u / 2 days
# of the window.
pbc[, ] <- if (i <= n_nb) 1 - cbC[i + n_pad, j] + (1 - frcC) * cbC[i + n_pad - refC, j] + frcC * cbC[i + n_pad - 1 - refC, j] else
  1 / (1 + h[i, j] * uc * (1 - pT[i, j]) * (1 - pfT[i])^((1 + uc) / 2))
rD[, ] <- if (i <= n_nb) 1 - cbD[i + n_pad, j] + (1 - frcD) * cbD[i + n_pad - refD, j] + frcD * cbD[i + n_pad - 1 - refD, j] else
  1 / (1 + h[i, j] * ud * (1 - pT[i, j]) * (1 - pfT[i])^((1 + ud) / 2))
rV[, ] <- if (i <= n_nb) 1 - cbV[i + n_pad, j] + (1 - frcV) * cbV[i + n_pad - refV, j] + frcV * cbV[i + n_pad - 1 - refV, j] else
  1 / (1 + h[i, j] * uv * (1 - pT[i, j]) * (1 - pfT[i])^((1 + uv) / 2))
dim(rB, rD, rV, phi_p, pT) <- c(n_age, n_het)

# b and phi after the day's boosts (the IBM boosts first)
# chance an infectious bite infects, at IB plus today's boost; and the chance a host is infected today
binf[, ] <- b0 * (b1 + (1 - b1) / (1 + ((IB[i, j] + rB[i, j]) / IB0)^kB))
h[, ] <- binf[i, j] * pbite[i, j]

# immunity added for phi: maternal ICM plus today's boost
cpb[, ] <- ICM0 * icm_f[i] + pbc[i, j]

# the cell's phi: averaged over the nodes (ica_var) or at the mean ICA; every source uses it without imm_state
phq[, , ] <- wq[k] * phi0 * (phi1 + (1 - phi1) / (1 + ((Xq[i, j, k] + cpb[i, j]) / IC0)^kC))
phi[, ] <- if (ica_var == 1) sum(phq[i, j, ]) else
  phi0 * (phi1 + (1 - phi1) / (1 + ((ICAs[i, j] + cpb[i, j]) / IC0)^kC))
dim(cpp, cpb) <- c(n_age, n_het)
dim(phq_p, phq) <- c(n_age, n_het, n_q)

# phi by source of the infection (imm_state; 1 S, 2 A, 3 U) at each state's own mean ICA, with (ica_var) the variance
# left within states: the cell's VC less the spread of the state means; rhs: E[X phi] / (mean X E[phi]) by source.
# Without imm_state every source takes phi.
# spread of the state means: each state's hosts times the squared gap of its mean ICA from the cell's
dvs[, , ] <- xs[i, j, k] * (mI[i, j, k, 1] - ICAx[i, j])^2
dim(dvs) <- c(n_age, n_het, 6)

# variance of ICA left within states
Vw[, ] <- max(VC[i, j] - sum(dvs[i, j, ]) / (Npop[i, j] + tiny), 0)
dim(Vw) <- c(n_age, n_het)
msrc[, , ] <- if (k == 1) mI[i, j, 5, 1] else mI[i, j, k, 1]   # mean ICA of each source: S, then A and U (states 2, 3)

# each source's squared coefficient of variation (capped), the standard deviation of log ICA, and the nodes' mean
cvs[, , ] <- min(Vw[i, j] / max(msrc[i, j, k]^2, 1e-24), 1e6)
lss[, , ] <- sqrt(log(1 + cvs[i, j, k]))
sXrs[, , ] <- sum(wXrs[i, j, k, ]) + tiny
dim(msrc, cvs, lss, sXrs) <- c(n_age, n_het, 3)

# as for the cell above, by source: ICA at the nodes, phi at each node (weighted), and ICA times phi
Xrs[, , , ] <- exp(lss[i, j, k] * zq[l] - lss[i, j, k]^2 / 2)
wXrs[, , , ] <- wq[l] * Xrs[i, j, k, l]
Xqs[, , , ] <- msrc[i, j, k] * Xrs[i, j, k, l] / sXrs[i, j, k]
phqs[, , , ] <- wq[l] * phi0 * (phi1 + (1 - phi1) / (1 + ((Xqs[i, j, k, l] + cpb[i, j]) / IC0)^kC))
xphqs[, , , ] <- Xqs[i, j, k, l] * phqs[i, j, k, l]
dim(Xrs, wXrs, Xqs, phqs, xphqs) <- c(n_age, n_het, 3, n_q)

# phi by source: over the nodes (ica_var) or at the source's mean; the cell's phi without imm_state
phs[, , ] <- if (imm_state == 1) (if (ica_var == 1) sum(phqs[i, j, k, ]) else
  phi0 * (phi1 + (1 - phi1) / (1 + ((msrc[i, j, k] + cpb[i, j]) / IC0)^kC))) else phi[i, j]

# mean ICA of a source's clinical cases relative to the source's mean (below 1: phi falls with immunity); 1 unless
# both settings are on
rhs[, , ] <- if (imm_state == 1 && ica_var == 1)
  sum(xphqs[i, j, k, ]) / (max(msrc[i, j, k], 1e-12) * sum(phqs[i, j, k, ]) + tiny) else 1
dim(phs, rhs) <- c(n_age, n_het, 3)

## ---- detection and infectiousness of A and U hosts ----
# chance microscopy detects an A host, at A hosts' own mean ID (imm_state) or the cell's
qdet[, ] <- d1 + (1 - d1) / (1 + fd[i] * ((if (imm_state == 1) mI[i, j, 2, 2] else ID[i, j]) / ID0)^kD)   # A hosts

# the same for U hosts, used only for PCR prevalence
qdU[, ] <- if (imm_state == 1) d1 + (1 - d1) / (1 + fd[i] * (mI[i, j, 3, 2] / ID0)^kD) else qdet[i, j]          # U hosts
dim(qdU) <- c(n_age, n_het)

# infectiousness of an A host: between U's and D's, by its chance of detection
cA[, ] <- cU + (cD - cU) * qdet[i, j]^g1
dim(eir_d, pbite, binf, h, pbc, phi, qdet, cA) <- c(n_age, n_het)

## ---- the chance an infection is severe (theta) ----
# theta by source (1 S, 2 A, 3 U, 4 D) at each state's mean IVA (imm_state; else the cell mean) plus maternal IVM and the
# day's boost (cvb). With ica_var: IVA within a cell is an atom at 0 (the never-boosted share p0, all in S with imm_state)
# and, for the boosted hosts, a gamma (Wilson-Hilferty on the 9 normal nodes) with their mean m1 and the variance about
# their state means V1, from the cell's mean and variance VV. See the model article, severe disease and deaths.
cvb[, ] <- IVM0 * ivm_f[i] + rV[i, j]

# boosted share of the cell
qc[, ] <- max(1 - p0[i, j], 1e-12)

# V1: the cell's second moment of IVA, less each state's boosted hosts times their mean squared (the hosts at 0 add
# nothing), over the boosted hosts
V1[, ] <- max(((VV[i, j] + IVAx[i, j]^2) * Npop[i, j] - sum(s16[i, j, ])) / (Npop[i, j] * qc[i, j] + tiny), 1e-12)
th_a[, ] <- th0 * (th1 + (1 - th1) / (1 + fv[i] * (cvb[i, j] / IV0)^kV))   # theta of a never-boosted host
dim(cvb, qc, V1, th_a) <- c(n_age, n_het)

# by state: the never-boosted share of its hosts (the cell's in every state without imm_state, else all in S), the
# boosted hosts' mean IVA, and boosted hosts times that mean squared (for V1)
q06[, , ] <- if (imm_state == 0) p0[i, j] else if (k == 5) min(p0[i, j] * Npop[i, j] / (S[i, j] + tiny), 1) else 0
m16[, , ] <- (if (imm_state == 1) mI[i, j, k, 3] else IVAx[i, j]) / max(1 - q06[i, j, k], 1e-12)
s16[, , ] <- xs[i, j, k] * (1 - q06[i, j, k]) * m16[i, j, k]^2
dim(q06, m16, s16) <- c(n_age, n_het, 6)

# by source (1 S, 2 A, 3 U, 4 D): the mean IVA, the never-boosted share (0 without ica_var) and the boosted hosts' mean
msv[, , ] <- if (imm_state == 0) IVA[i, j] else if (k == 1) mI[i, j, 5, 3] else if (k == 4) mI[i, j, 1, 3] else mI[i, j, k, 3]
q0s[, , ] <- if (ica_var == 0) 0 else if (k == 1) q06[i, j, 5] else if (k == 4) q06[i, j, 1] else q06[i, j, k]
m1s[, , ] <- msv[i, j, k] / max(1 - q0s[i, j, k], 1e-12)

# 9 times the gamma's shape (mean^2 / V1); so large without ica_var that the gamma is a point at the mean
k9[, , ] <- if (ica_var == 1) min(max(9 * m1s[i, j, k]^2 / V1[i, j], 1e-6), 1e12) else 1e12

# Wilson-Hilferty: at normal node z a gamma value is its mean times (1 - 1 / (9 shape) + z / sqrt(9 shape))^3
a9[, , ] <- 1 - 1 / k9[i, j, k]
b9[, , ] <- 1 / sqrt(k9[i, j, k])
dim(msv, q0s, m1s, k9, a9, b9) <- c(n_age, n_het, 4)

# the gamma's values relative to its mean at the nodes (Yv), rescaled below by their quadrature mean (sYv)
Yg[, , , ] <- max(a9[i, j, k] + zq[l] * b9[i, j, k], 0)
Yv[, , , ] <- Yg[i, j, k, l] * Yg[i, j, k, l] * Yg[i, j, k, l]
wYv[, , , ] <- wq[l] * Yv[i, j, k, l]

# theta at each node (weighted): the boosted hosts' IVA there plus the added immunity
thq[, , , ] <- wq[l] * th0 * (th1 + (1 - th1) / (1 + fv[i] * ((m1s[i, j, k] * Yv[i, j, k, l] / sYv[i, j, k] + cvb[i, j]) / IV0)^kV))
dim(Yg, Yv, wYv, thq) <- c(n_age, n_het, 4, n_q)
sYv[, , ] <- sum(wYv[i, j, k, ]) + tiny

# theta by source: the never-boosted hosts at th_a, the boosted averaged over the nodes
ths[, , ] <- q0s[i, j, k] * th_a[i, j] + (1 - q0s[i, j, k]) * sum(thq[i, j, k, ])
dim(sYv, ths) <- c(n_age, n_het, 4)
hst[, , 1:3] <- h[i, j]   # infection probability by state: D, A, U; none in T
hst[, , 4] <- 0
dim(hst) <- c(n_age, n_het, 4)

## ---- new infections by strain level (see the model article, Strains) ----
# Infected mass by source level. N sources (S, A, U) end in D, T or A with phi; S holds no
# strains, so its infections land at level 1. mN: A and U mass, aN: no wild-type, cN:
# deleted count; bW, cW: A hosts with wild-type (detected whatever strain is added) and
# their deleted count plus one; bU, cU2: the same for U (only the new strain is tested);
# mD, cDd: D hosts. Adding a strain moves level k - 1 to k (the tail keeps its own).
# The plus one in cW and cU2 is the new strain, for when it is deleted.
mN[, , ] <- h[i, j] * (a[i, j, k, 2] + b[i, j, k, 2] + a[i, j, k, 3] + b[i, j, k, 3])
aN[, , ] <- h[i, j] * (a[i, j, k, 2] + a[i, j, k, 3])
cN[, , ] <- h[i, j] * (bD[i, j, k, 2] + cn[k] * a[i, j, k, 2] + bD[i, j, k, 3] + cn[k] * a[i, j, k, 3] +
                         (if (k == n_lev) An[i, j, 2] + An[i, j, 3] else 0))
bW[, , ] <- h[i, j] * b[i, j, k, 2]
cW[, , ] <- h[i, j] * (bD[i, j, k, 2] + b[i, j, k, 2])
bU[, , ] <- h[i, j] * b[i, j, k, 3]
cU2[, , ] <- h[i, j] * (bD[i, j, k, 3] + b[i, j, k, 3])
mD[, , ] <- h[i, j] * (a[i, j, k, 1] + b[i, j, k, 1])
cDd[, , ] <- h[i, j] * (bD[i, j, k, 1] + cn[k] * a[i, j, k, 1] + (if (k == n_lev) An[i, j, 1] else 0))

# The newly infected at the level they reach. Detected with probability 1 (N1b, N1d; Gb, Gd
# for D hosts) when any wild-type is present after the new strain (for S and U, only the new
# strain counts), else qd (Nqa, Nqb, Nqd; Ga). Each pair: hosts, then their deleted strains.
# b hosts detected for sure: S hosts given a wild-type strain (level 1), A and U hosts given one, and A hosts that
# already carry one given a deleted strain
N1b[, , 1] <- w_om * h[i, j] * S[i, j]
N1b[, , 2:n_lev] <- w_om * (mN[i, j, k - 1] + (if (k == n_lev) mN[i, j, k] else 0)) +
  om * (bW[i, j, k - 1] + (if (k == n_lev) bW[i, j, k] else 0))
N1d[, , 1] <- 0
N1d[, , 2:n_lev] <- w_om * (cN[i, j, k - 1] + (if (k == n_lev) cN[i, j, k] else 0)) +
  om * (cW[i, j, k - 1] + (if (k == n_lev) cW[i, j, k] else 0))

# a hosts: S hosts given a deleted strain (level 1), and A and U hosts with no wild-type given a deleted one
Nqa[, , 1] <- om * h[i, j] * S[i, j]
Nqa[, , 2:n_lev] <- om * (aN[i, j, k - 1] + (if (k == n_lev) aN[i, j, k] else 0))

# U hosts with a wild-type strain given a deleted one: b hosts, but the test sees only the new strain
Nqb[, , 1] <- 0
Nqb[, , 2:n_lev] <- om * (bU[i, j, k - 1] + (if (k == n_lev) bU[i, j, k] else 0))
Nqd[, , 1] <- 0
Nqd[, , 2:n_lev] <- om * (cU2[i, j, k - 1] + (if (k == n_lev) cU2[i, j, k] else 0))

# reinfected D hosts with a wild-type strain after the new one, and those with none (Ga)
Gb[, , 1] <- 0
Gb[, , 2:n_lev] <- w_om * (mD[i, j, k - 1] + (if (k == n_lev) mD[i, j, k] else 0)) +
  om * h[i, j] * (b[i, j, k - 1, 1] + (if (k == n_lev) b[i, j, k, 1] else 0))
Gd[, , 1] <- 0
Gd[, , 2:n_lev] <- w_om * (cDd[i, j, k - 1] + (if (k == n_lev) cDd[i, j, k] else 0)) +
  om * h[i, j] * (bD[i, j, k - 1, 1] + b[i, j, k - 1, 1] + (if (k == n_lev) bD[i, j, k, 1] + b[i, j, k, 1] else 0))
Ga[, , 1] <- 0
Ga[, , 2:n_lev] <- om * h[i, j] * (a[i, j, k - 1, 1] + (if (k == n_lev) a[i, j, k, 1] else 0))
dim(mN, aN, cN, bW, cW, bU, cU2, mD, cDd, N1b, N1d, Nqa, Nqb, Nqd, Gb, Gd, Ga) <- c(n_age, n_het, n_lev)

# the clinical part of each (cN1b ...): phi by source, A and U sources apart (equal to phi times each without imm_state)
# mN, aN and cN split into their A and U sources
mNA[, , ] <- h[i, j] * (a[i, j, k, 2] + b[i, j, k, 2])
mNU[, , ] <- h[i, j] * (a[i, j, k, 3] + b[i, j, k, 3])
aNA[, , ] <- h[i, j] * a[i, j, k, 2]
aNU[, , ] <- h[i, j] * a[i, j, k, 3]
cNA[, , ] <- h[i, j] * (bD[i, j, k, 2] + cn[k] * a[i, j, k, 2] + (if (k == n_lev) An[i, j, 2] else 0))
cNU[, , ] <- h[i, j] * (bD[i, j, k, 3] + cn[k] * a[i, j, k, 3] + (if (k == n_lev) An[i, j, 3] else 0))

# clinical parts of N1b, N1d, Nqa, Nqb and Nqd: each source's arrivals times its phi
cN1b[, , 1] <- phs[i, j, 1] * w_om * h[i, j] * S[i, j]
cN1b[, , 2:n_lev] <- w_om * (phs[i, j, 2] * (mNA[i, j, k - 1] + (if (k == n_lev) mNA[i, j, k] else 0)) +
                               phs[i, j, 3] * (mNU[i, j, k - 1] + (if (k == n_lev) mNU[i, j, k] else 0))) +
  om * phs[i, j, 2] * (bW[i, j, k - 1] + (if (k == n_lev) bW[i, j, k] else 0))
cN1d[, , 1] <- 0
cN1d[, , 2:n_lev] <- w_om * (phs[i, j, 2] * (cNA[i, j, k - 1] + (if (k == n_lev) cNA[i, j, k] else 0)) +
                               phs[i, j, 3] * (cNU[i, j, k - 1] + (if (k == n_lev) cNU[i, j, k] else 0))) +
  om * phs[i, j, 2] * (cW[i, j, k - 1] + (if (k == n_lev) cW[i, j, k] else 0))
cNqa[, , 1] <- phs[i, j, 1] * om * h[i, j] * S[i, j]
cNqa[, , 2:n_lev] <- om * (phs[i, j, 2] * (aNA[i, j, k - 1] + (if (k == n_lev) aNA[i, j, k] else 0)) +
                             phs[i, j, 3] * (aNU[i, j, k - 1] + (if (k == n_lev) aNU[i, j, k] else 0)))
cNqb[, , ] <- phs[i, j, 3] * Nqb[i, j, k]
cNqd[, , ] <- phs[i, j, 3] * Nqd[i, j, k]
dim(mNA, mNU, aNA, aNU, cNA, cNU, cN1b, cN1d, cNqa, cNqb, cNqd) <- c(n_age, n_het, n_lev)

# tail strain sums after the new strain (hosts entering from level K - 1 bring K strains)
# strains of the pooled b hosts detected for sure (as N1b): the pooled hosts' own plus the new one, and K for each
# arrival from level K - 1
N1B[, ] <- w_om * (h[i, j] * (An[i, j, 2] + Bn[i, j, 2] + An[i, j, 3] + Bn[i, j, 3]) +
                     mN[i, j, n_lev] + K * mN[i, j, n_lev - 1]) +
  om * (h[i, j] * Bn[i, j, 2] + bW[i, j, n_lev] + K * bW[i, j, n_lev - 1])

# the same for the pooled hosts of Nqa, Nqb, Gb and Ga
NqA[, ] <- om * (h[i, j] * (An[i, j, 2] + An[i, j, 3]) + aN[i, j, n_lev] + K * aN[i, j, n_lev - 1])
NqB[, ] <- om * (h[i, j] * Bn[i, j, 3] + bU[i, j, n_lev] + K * bU[i, j, n_lev - 1])
GB[, ] <- h[i, j] * (w_om * (An[i, j, 1] + Bn[i, j, 1] + a[i, j, n_lev, 1] + b[i, j, n_lev, 1] +
                               K * (a[i, j, n_lev - 1, 1] + b[i, j, n_lev - 1, 1])) +
                       om * (Bn[i, j, 1] + b[i, j, n_lev, 1] + K * b[i, j, n_lev - 1, 1]))
GA[, ] <- om * h[i, j] * (An[i, j, 1] + a[i, j, n_lev, 1] + K * a[i, j, n_lev - 1, 1])
dim(N1B, NqA, NqB, GB, GA) <- c(n_age, n_het)

# their clinical parts
cN1B[, ] <- w_om * (phs[i, j, 2] * (h[i, j] * (An[i, j, 2] + Bn[i, j, 2]) + mNA[i, j, n_lev] + K * mNA[i, j, n_lev - 1]) +
                      phs[i, j, 3] * (h[i, j] * (An[i, j, 3] + Bn[i, j, 3]) + mNU[i, j, n_lev] + K * mNU[i, j, n_lev - 1])) +
  om * phs[i, j, 2] * (h[i, j] * Bn[i, j, 2] + bW[i, j, n_lev] + K * bW[i, j, n_lev - 1])
cNqA[, ] <- om * (phs[i, j, 2] * (h[i, j] * An[i, j, 2] + aNA[i, j, n_lev] + K * aNA[i, j, n_lev - 1]) +
                    phs[i, j, 3] * (h[i, j] * An[i, j, 3] + aNU[i, j, n_lev] + K * aNU[i, j, n_lev - 1]))
cNqB[, ] <- phs[i, j, 3] * NqB[i, j]
dim(cN1B, cNqA, cNqB) <- c(n_age, n_het)

## ---- the day's transitions (before strain loss) ----
# A new infection from S, A or U is clinical with probability phi (treated if detected,
# times ft), else A. A reinfected D stays D or is treated. T and P are not infected.
# hosts not infected today, a and b, and the deleted strains of the b ones
a_u[, , , ] <- a[i, j, k, l] * (1 - hst[i, j, l])
b_u[, , , ] <- b[i, j, k, l] * (1 - hst[i, j, l])
d_u[, , , ] <- bD[i, j, k, l] * (1 - hst[i, j, l])
dim(a_u, b_u, d_u) <- c(n_age, n_het, n_lev, 4)

# a hosts after the transitions. D: the uninfected that stay, and the clinical cases and reinfected D not treated;
# A: the uninfected that stay, D moving on, and the infections that are not clinical; U: progression from U, A and D;
# T: the uninfected that stay, and the treated
Va[, , , 1] <- a_u[i, j, k, 1] * cDD + (1 - qd * ft) * (cNqa[i, j, k] + Ga[i, j, k])
Va[, , , 2] <- a_u[i, j, k, 2] * cAA + a_u[i, j, k, 1] * cDA + Nqa[i, j, k] - cNqa[i, j, k]
Va[, , , 3] <- a_u[i, j, k, 3] * cUU + a_u[i, j, k, 2] * cAU + a_u[i, j, k, 1] * cDU
Va[, , , 4] <- a_u[i, j, k, 4] * cTT + qd * ft * (cNqa[i, j, k] + Ga[i, j, k])

# the same for b hosts (detected for sure, except U hosts tested on a deleted new strain)
Vb[, , , 1] <- b_u[i, j, k, 1] * cDD + (1 - ft) * (cN1b[i, j, k] + Gb[i, j, k]) +
  (1 - qd * ft) * cNqb[i, j, k]
Vb[, , , 2] <- b_u[i, j, k, 2] * cAA + b_u[i, j, k, 1] * cDA + N1b[i, j, k] - cN1b[i, j, k] + Nqb[i, j, k] - cNqb[i, j, k]
Vb[, , , 3] <- b_u[i, j, k, 3] * cUU + b_u[i, j, k, 2] * cAU + b_u[i, j, k, 1] * cDU
Vb[, , , 4] <- b_u[i, j, k, 4] * cTT + ft * (cN1b[i, j, k] + Gb[i, j, k]) +
  qd * ft * cNqb[i, j, k]

# and for the b hosts' deleted strains
Vd[, , , 1] <- d_u[i, j, k, 1] * cDD + (1 - ft) * (cN1d[i, j, k] + Gd[i, j, k]) +
  (1 - qd * ft) * cNqd[i, j, k]
Vd[, , , 2] <- d_u[i, j, k, 2] * cAA + d_u[i, j, k, 1] * cDA + N1d[i, j, k] - cN1d[i, j, k] + Nqd[i, j, k] - cNqd[i, j, k]
Vd[, , , 3] <- d_u[i, j, k, 3] * cUU + d_u[i, j, k, 2] * cAU + d_u[i, j, k, 1] * cDU
Vd[, , , 4] <- d_u[i, j, k, 4] * cTT + ft * (cN1d[i, j, k] + Gd[i, j, k]) +
  qd * ft * cNqd[i, j, k]
dim(Va, Vb, Vd) <- c(n_age, n_het, n_lev, 4)

# the pooled strain sums, and all hosts by state, not infected today
An_u[, , ] <- An[i, j, k] * (1 - hst[i, j, k])
Bn_u[, , ] <- Bn[i, j, k] * (1 - hst[i, j, k])
Xu[, , ] <- Xtot[i, j, k] * (1 - hst[i, j, k])
dim(An_u, Bn_u, Xu) <- c(n_age, n_het, 4)

# the pooled strain sums after the transitions, as Va and Vb
VA[, , 1] <- An_u[i, j, 1] * cDD + (1 - qd * ft) * (cNqA[i, j] + GA[i, j])
VA[, , 2] <- An_u[i, j, 2] * cAA + An_u[i, j, 1] * cDA + NqA[i, j] - cNqA[i, j]
VA[, , 3] <- An_u[i, j, 3] * cUU + An_u[i, j, 2] * cAU + An_u[i, j, 1] * cDU
VA[, , 4] <- An_u[i, j, 4] * cTT + qd * ft * (cNqA[i, j] + GA[i, j])
VB[, , 1] <- Bn_u[i, j, 1] * cDD + (1 - ft) * (cN1B[i, j] + GB[i, j]) + (1 - qd * ft) * cNqB[i, j]
VB[, , 2] <- Bn_u[i, j, 2] * cAA + Bn_u[i, j, 1] * cDA + N1B[i, j] - cN1B[i, j] + NqB[i, j] - cNqB[i, j]
VB[, , 3] <- Bn_u[i, j, 3] * cUU + Bn_u[i, j, 2] * cAU + Bn_u[i, j, 1] * cDU
VB[, , 4] <- Bn_u[i, j, 4] * cTT + ft * (cN1B[i, j] + GB[i, j]) + qd * ft * cNqB[i, j]
dim(VA, VB) <- c(n_age, n_het, 4)

# S not infected today; S after the transitions (with the recoveries from U, A, D, P and T); P after them
Su[, ] <- S[i, j] * (1 - h[i, j])
Sn[, ] <- Su[i, j] + Xu[i, j, 3] * cUS + Xu[i, j, 2] * cAS + Xu[i, j, 1] * cDS + P[i, j] * cPS + Xu[i, j, 4] * cTS
Pn[, ] <- P[i, j] * cPP + Xu[i, j, 4] * cTP
dim(Su, Sn, Pn) <- c(n_age, n_het)

## ---- non-malarial fevers (after the day's transitions, as the IBM) ----
# A fever (probability pf by age; 0 without NMF) is treated if treatment is sought (ft) and the test is positive: D and A
# always with wild-type, qd without; S and U only by nonadherence (S to P; U to T with its strains). T and P are untouched.
# chance a fever sends a host to T, by state (1 D, 2 A, 3 U, 4 T): a hosts (fva) and b hosts (fvb); S hosts take
# fvb[, 3], to P
fva[, ] <- if (j == 4) 0 else if (j == 3) pfT[i] * nad else pfT[i] * qd
fvb[, ] <- if (j == 4) 0 else if (j == 3) pfT[i] * nad else pfT[i]
dim(fva, fvb) <- c(n_age, 4)

# D, A and U lose their fever-treated hosts, and the b hosts' deleted strains, to T
Ya[, , , 1:3] <- Va[i, j, k, l] * (1 - fva[i, l])
Ya[, , , 4] <- Va[i, j, k, 4] + Va[i, j, k, 1] * fva[i, 1] + Va[i, j, k, 2] * fva[i, 2] + Va[i, j, k, 3] * fva[i, 3]
Yb[, , , 1:3] <- Vb[i, j, k, l] * (1 - fvb[i, l])
Yb[, , , 4] <- Vb[i, j, k, 4] + Vb[i, j, k, 1] * fvb[i, 1] + Vb[i, j, k, 2] * fvb[i, 2] + Vb[i, j, k, 3] * fvb[i, 3]
Yd[, , , 1:3] <- Vd[i, j, k, l] * (1 - fvb[i, l])
Yd[, , , 4] <- Vd[i, j, k, 4] + Vd[i, j, k, 1] * fvb[i, 1] + Vd[i, j, k, 2] * fvb[i, 2] + Vd[i, j, k, 3] * fvb[i, 3]
dim(Ya, Yb, Yd) <- c(n_age, n_het, n_lev, 4)

# ... and the pooled strain sums
YA[, , 1:3] <- VA[i, j, k] * (1 - fva[i, k])
YA[, , 4] <- VA[i, j, 4] + VA[i, j, 1] * fva[i, 1] + VA[i, j, 2] * fva[i, 2] + VA[i, j, 3] * fva[i, 3]
YB[, , 1:3] <- VB[i, j, k] * (1 - fvb[i, k])
YB[, , 4] <- VB[i, j, 4] + VB[i, j, 1] * fvb[i, 1] + VB[i, j, 2] * fvb[i, 2] + VB[i, j, 3] * fvb[i, 3]
dim(YA, YB) <- c(n_age, n_het, 4)

# S hosts treated for a fever (by non-adherence, as U hosts) go to P
Sy[, ] <- Sn[i, j] * (1 - fvb[i, 3])
Py[, ] <- Pn[i, j] + Sn[i, j] * fvb[i, 3]
dim(Sy, Py) <- c(n_age, n_het)

## ---- strain loss: a host with n > 1 strains loses one a day with probability 1 - exp(-n mu_s) ----
# Exact levels (ln[1] = 0: a single strain is kept until clearance). p1 = P(exactly one
# wild-type | n, class b), a truncated binomial with the tracked deleted mean, read from a
# table (exact for n <= 2).
# mean deleted strains of the b hosts at each level
dl[, , , ] <- Yd[i, j, k, l] / (Yb[i, j, k, l] + tiny)

# the table's row for that mean, z = log(n - dl) / log(n) scaled to the rows, and its whole part
zl[, , , ] <- log(min(max(nn[k] - dl[i, j, k, l], 1), max(nn[k], 1))) * lz[k]
izl[, , , ] <- min(floor(zl[i, j, k, l]), n_z - 2)

# p1: 1 at one strain, the deleted mean at two, else the table interpolated in both directions
p1[, , , ] <- if (k == 1) 1 else if (k == 2) min(max(dl[i, j, k, l], 0), 1) else
  (1 - zl[i, j, k, l] + izl[i, j, k, l]) *
    ((1 - fvl[k]) * p1_tab[as.integer(izl[i, j, k, l]) + 1, ivl[k] + 1] +
       fvl[k] * p1_tab[as.integer(izl[i, j, k, l]) + 1, ivl[k] + 2]) +
  (zl[i, j, k, l] - izl[i, j, k, l]) *
    ((1 - fvl[k]) * p1_tab[as.integer(izl[i, j, k, l]) + 2, ivl[k] + 1] +
       fvl[k] * p1_tab[as.integer(izl[i, j, k, l]) + 2, ivl[k] + 2])
ma[, , , ] <- ln[k] * Ya[i, j, k, l]                                  # a: down one level
mb[, , , ] <- ln[k] * Yb[i, j, k, l]                                  # b hosts losing one
fa[, , , ] <- mb[i, j, k, l] * p1[i, j, k, l] * inv_n[k]              # lost the only wild-type: to a
fdd[, , , ] <- mb[i, j, k, l] * fdn[k] * (dl[i, j, k, l] - p1[i, j, k, l])   # deleted count kept in b
dim(dl, zl, izl, p1, ma, mb, fa, fdd) <- c(n_age, n_het, n_lev, 4)

# Tails. The tail's count is shifted-geometric from its mean (with tail_nb, negative binomial of size
# tail_r: P(n = K | n >= K) = (1 + x / r)^-r, x = mean - K) and every tail host loses a strain
# with probability g n, g common to both classes, so the tail's total flows do not depend on class.
# Hosts at n = K carry the tail's deleted share y down to level K - 1, so under neutrality every
# level and the tail keep the same share. Of the hosts at K, the a hosts follow the a tail's own
# geometric, within the bounds the deleted count at K sets; b = total - a. Above K, the hosts with
# one wild-type are n y^(n - 1) (1 - y) of those at n, summed over the geometric counts in closed
# form (w1; w2 for their strains), which is exact under neutrality.
# pooled a, b and all hosts after fevers
aT[, , ] <- Ya[i, j, n_lev, k]
bT[, , ] <- Yb[i, j, n_lev, k]
mY[, , ] <- aT[i, j, k] + bT[i, j, k]

# mean strains per pooled host (at least K), and g, set at that mean
nbY[, , ] <- max((YA[i, j, k] + YB[i, j, k]) / (mY[i, j, k] + tiny), K)
gT[, , ] <- -expm1(-nbY[i, j, k] * mu_s) / nbY[i, j, k]
mKt[, , ] <- if (tail_nb == 0) mY[i, j, k] / (nbY[i, j, k] - K + 1) else
  mY[i, j, k] * exp(-tail_r[k] * log1p((nbY[i, j, k] - K) / tail_r[k]))          # hosts at n = K
yY[, , ] <- min(max((YA[i, j, k] + Yd[i, j, n_lev, k]) / (YA[i, j, k] + YB[i, j, k] + tiny), 0), 1)   # tail deleted share

# the a hosts' own mean count, and the a hosts at K by their own shape
nbA[, , ] <- max(YA[i, j, k] / (aT[i, j, k] + tiny), K)
aKg[, , ] <- if (tail_nb == 0) aT[i, j, k] / (nbA[i, j, k] - K + 1) else
  aT[i, j, k] * exp(-tail_r[k] * log1p((nbA[i, j, k] - K) / tail_r[k]))          # the a tail's own shape

# a hosts at K: by their own shape, kept within what the deleted strains at K allow (at most mKt yY, and enough that
# the b hosts at K carry at most K - 1 deleted each) and within the a and b hosts the tail holds
aK[, , ] <- max(min(max(max(aKg[i, j, k], mKt[i, j, k] * (K * yY[i, j, k] - K + 1)),
                        mKt[i, j, k] - bT[i, j, k]), min(aT[i, j, k], mKt[i, j, k] * yY[i, j, k])), 0)

# b hosts at K
bK[, , ] <- max(min(mKt[i, j, k] - aK[i, j, k], bT[i, j, k]), 0)
dK[, , ] <- min(max(K * (mKt[i, j, k] * yY[i, j, k] - aK[i, j, k]) / (bK[i, j, k] + tiny), 0), K - 1)   # deleted per b host at K

# p1 at n = K for that mean, from the table
zK[, , ] <- log(min(max(K - dK[i, j, k], 1), K)) * lzK
izK[, , ] <- min(floor(zK[i, j, k]), n_z - 2)
p1K[, , ] <- (1 - zK[i, j, k] + izK[i, j, k]) *
  ((1 - fvK) * p1_tab[as.integer(izK[i, j, k]) + 1, ivK + 1] + fvK * p1_tab[as.integer(izK[i, j, k]) + 1, ivK + 2]) +
  (zK[i, j, k] - izK[i, j, k]) *
  ((1 - fvK) * p1_tab[as.integer(izK[i, j, k]) + 2, ivK + 1] + fvK * p1_tab[as.integer(izK[i, j, k]) + 2, ivK + 2])
bH[, , ] <- bT[i, j, k] - bK[i, j, k]                                           # b hosts above K

# t: y times the geometric's ratio between successive counts above K (for the negative binomial, x / (x + r))
sT[, , ] <- if (tail_nb == 0) min((1 - 1 / (nbY[i, j, k] - K + 1)) * yY[i, j, k], 0.999999) else
  min((nbY[i, j, k] - K) / (nbY[i, j, k] - K + tail_r[k]) * yY[i, j, k], 0.999999)

# negative binomial: with t = sT, sum over j >= 1 of c_j t^j = (1 - t)^-r - 1 (eT), of j c_j t^j = r t (1 - t)^-(r + 1)
# (e1T) and of j (j - 1) c_j t^j = r (r + 1) t^2 (1 - t)^-(r + 2) (e2T), where c_j t^j = P(K + j) / P(K) y^j
eT[, , ] <- if (tail_nb == 0) 0 else expm1(-tail_r[k] * log1p(-sT[i, j, k]))
e1T[, , ] <- if (tail_nb == 0) 0 else tail_r[k] * sT[i, j, k] * (1 + eT[i, j, k]) / (1 - sT[i, j, k])
e2T[, , ] <- if (tail_nb == 0) 0 else (tail_r[k] + 1) * sT[i, j, k] * e1T[i, j, k] / (1 - sT[i, j, k])

# w1: sum over j >= 1 of (K + j) P(K + j) / P(K) y^j, so the hosts above K with one wild-type are
# mKt (1 - y) y^(K - 1) w1; w2: the same weighted by n - 1
w1[, , ] <- if (tail_nb == 0) K * sT[i, j, k] / (1 - sT[i, j, k]) + sT[i, j, k] / (1 - sT[i, j, k])^2 else
  K * eT[i, j, k] + e1T[i, j, k]
w2[, , ] <- if (tail_nb == 0) K * (K - 1) * sT[i, j, k] / (1 - sT[i, j, k]) + (2 * K - 1) * sT[i, j, k] / (1 - sT[i, j, k])^2 +
  sT[i, j, k] * (1 + sT[i, j, k]) / (1 - sT[i, j, k])^3 else K * (K - 1) * eT[i, j, k] + 2 * K * e1T[i, j, k] + e2T[i, j, k]
lvA[, , ] <- gT[i, j, k] * K * aK[i, j, k]                                     # a at K, down
f_low[, , ] <- gT[i, j, k] * bK[i, j, k] * p1K[i, j, k]                       # at K, last wild lost
f_down[, , ] <- gT[i, j, k] * bK[i, j, k] * (K - p1K[i, j, k])               # at K, stays in b

# deleted strains that the f_down hosts carry down
C1[, , ] <- gT[i, j, k] * bK[i, j, k] * (K - 1) * (dK[i, j, k] - p1K[i, j, k])

# hosts above K that lose their only wild-type: from b to a, staying pooled
f_tail[, , ] <- gT[i, j, k] * max(min(mKt[i, j, k] * (1 - yY[i, j, k]) * yY[i, j, k]^(K - 1) * w1[i, j, k], bH[i, j, k]), 0)
cH[, , ] <- if (w1[i, j, k] > 0) w2[i, j, k] / w1[i, j, k] else K              # ... carrying n - 1 strains
dim(aT, bT, mY, nbY, gT, mKt, yY, nbA, aKg, aK, bK, dK, zK, izK, p1K, bH, sT, eT, e1T, e2T, w1, w2,
    lvA, f_low, f_down, C1, f_tail, cH) <- c(n_age, n_het, 4)

# tail hosts at n = K drop to level K - 1
# a hosts after strain loss: each exact level loses its own losers and gains the a losers and the b hosts that lost
# their only wild-type from the level above; the pooled level loses its a hosts at K and gains f_tail
Za[, , 1:(n_lev - 1), ] <- Ya[i, j, k, l] - ma[i, j, k, l] + ma[i, j, k + 1, l] + fa[i, j, k + 1, l] +
  (if (k == n_lev - 1) lvA[i, j, l] + f_low[i, j, l] else 0)
Za[, , n_lev, ] <- Ya[i, j, k, l] - lvA[i, j, l] + f_tail[i, j, l]

# b hosts: the same, less the hosts that moved to a
Zb[, , 1:(n_lev - 1), ] <- Yb[i, j, k, l] - mb[i, j, k, l] + mb[i, j, k + 1, l] - fa[i, j, k + 1, l] +
  (if (k == n_lev - 1) f_down[i, j, l] else 0)
Zb[, , n_lev, ] <- Yb[i, j, k, l] - f_down[i, j, l] - f_low[i, j, l] - f_tail[i, j, l]

# deleted strains of b hosts: those that lose none keep theirs, and losers bring theirs down; in the pooled level
# each strain is lost with chance g, less the deleted strains of the hosts that leave b or the level
Zd[, , 1:(n_lev - 1), ] <- Yd[i, j, k, l] * (1 - ln[k]) + fdd[i, j, k + 1, l] + (if (k == n_lev - 1) C1[i, j, l] else 0)
Zd[, , n_lev, ] <- Yd[i, j, k, l] * (1 - gT[i, j, l]) - C1[i, j, l] - (K - 1) * f_low[i, j, l] - cH[i, j, l] * f_tail[i, j, l]
dim(Za, Zb, Zd) <- c(n_age, n_het, n_lev, 4)

# pooled strain sums: each strain lost with chance g, less the K - 1 strains of each host dropping to level K - 1, and
# moving with the hosts that go from b to a
ZA[, , ] <- YA[i, j, k] * (1 - gT[i, j, k]) - (K - 1) * lvA[i, j, k] + cH[i, j, k] * f_tail[i, j, k]
ZB[, , ] <- YB[i, j, k] * (1 - gT[i, j, k]) - (K - 1) * (f_down[i, j, k] + f_low[i, j, k]) - cH[i, j, k] * f_tail[i, j, k]
dim(ZA, ZB) <- c(n_age, n_het, 4)

## ---- ageing, death and births ----
# Second-order ageing: a group's outflow carries the state shares and mean immunity at its upper edge,
# extrapolated from the group below (slope between group centres, less half the day's ageing: th),
# rather than the group's own (first order in group width). One limiter lam per cell scales all the
# state slopes, so the shares at the edge sum to one (the population's flows, and so its age
# distribution, are unchanged) and stay at least half the group's; within a state the strain layer
# moves in proportion. th = 0 in the daily groups and the group after them.
# deaths: everyone at the daily death chance, and those ageing out of the last group; births replace them
deaths[, ] <- (mu + (if (i == n_age) r_age[i] else 0)) * Npop[i, j]
dim(deaths) <- c(n_age, n_het)
births <- sum(deaths)

# state shares after the day: 1 D, 2 A, 3 U, 4 T, 5 S, 6 P; mq: outflow per head of the state, relative to the
# group's. A state that has emptied (no share left, or a share below zero from round-off, as T and P once deletions
# have fixed and nothing is detected) neither limits the slopes nor takes one.
fq[, , 1:4] <- (sum(Za[i, j, , k]) + sum(Zb[i, j, , k])) / (Npop[i, j] + tiny)
fq[, , 5] <- Sy[i, j] / (Npop[i, j] + tiny)
fq[, , 6] <- Py[i, j] / (Npop[i, j] + tiny)

# each share's slope from the group below
sq[, , ] <- if (th[i] > 0) fq[i, j, k] - max(fq[i - 1, j, k], 0) else 0

# the largest limiter that keeps a falling share at the edge at least half the group's
lq[, , ] <- if (sq[i, j, k] < 0 && fq[i, j, k] > 0) 0.5 * fq[i, j, k] / (th[i] * (-sq[i, j, k]) + tiny) else 1
dim(fq, sq, lq) <- c(n_age, n_het, 6)
lam[, ] <- min(min(lq[i, j, ]), 1)
dim(lam) <- c(n_age, n_het)

# each state's share at the upper edge over its share in the group
mq[, , ] <- if (fq[i, j, k] > 0) 1 + lam[i, j] * th[i] * sq[i, j, k] / (fq[i, j, k] + tiny) else 1
dim(mq) <- c(n_age, n_het, 6)

# each state: those that stay (not dying, nor leaving at the edge rate), plus the inflow from the group below
# (newborns enter S in the first group, by biting class)
update(S[, ]) <- (1 - mu - r_age[i] * mq[i, j, 5]) * Sy[i, j] + (if (i == 1) births * het_wt[j] else r_age[i - 1] * mq[i - 1, j, 5] * Sy[i - 1, j])
update(P[, ]) <- (1 - mu - r_age[i] * mq[i, j, 6]) * Py[i, j] + (if (i == 1) 0 else r_age[i - 1] * mq[i - 1, j, 6] * Py[i - 1, j])
update(a[, , , ]) <- (1 - mu - r_age[i] * mq[i, j, l]) * Za[i, j, k, l] + (if (i == 1) 0 else r_age[i - 1] * mq[i - 1, j, l] * Za[i - 1, j, k, l])
update(b[, , , ]) <- (1 - mu - r_age[i] * mq[i, j, l]) * Zb[i, j, k, l] + (if (i == 1) 0 else r_age[i - 1] * mq[i - 1, j, l] * Zb[i - 1, j, k, l])
update(bD[, , , ]) <- (1 - mu - r_age[i] * mq[i, j, l]) * Zd[i, j, k, l] + (if (i == 1) 0 else r_age[i - 1] * mq[i - 1, j, l] * Zd[i - 1, j, k, l])
update(An[, , ]) <- (1 - mu - r_age[i] * mq[i, j, k]) * ZA[i, j, k] + (if (i == 1) 0 else r_age[i - 1] * mq[i - 1, j, k] * ZA[i - 1, j, k])
update(Bn[, , ]) <- (1 - mu - r_age[i] * mq[i, j, k]) * ZB[i, j, k] + (if (i == 1) 0 else r_age[i - 1] * mq[i - 1, j, k] * ZB[i - 1, j, k])
dim(S, P) <- c(n_age, n_het)
dim(a, b, bD) <- c(n_age, n_het, n_lev, 4)
dim(An, Bn) <- c(n_age, n_het, 4)

## ---- immunity by state (imm_state = 1; z: 1 ICA, 2 ID, 3 IVA) ----
# b and a hosts by state at the start of the day, and after the transitions
BAs[, , ] <- sum(b[i, j, , k])
AAs[, , ] <- sum(a[i, j, , k])
Vas[, , ] <- sum(Va[i, j, , k])
Vbs[, , ] <- sum(Vb[i, j, , k])
dim(BAs, AAs, Vas, Vbs) <- c(n_age, n_het, 4)

# detected share of a state's new infections: all with wild-type after the new strain, else qd (S and U: new strain only)
dtS <- w_om + om * qd
dtA[, ] <- w_om + om * (BAs[i, j, 2] + qd * AAs[i, j, 2]) / (Xtot[i, j, 2] + tiny)
dtD[, ] <- w_om + om * (BAs[i, j, 1] + qd * AAs[i, j, 1]) / (Xtot[i, j, 1] + tiny)
fvD[, ] <- (Vbs[i, j, 1] * fvb[i, 1] + Vas[i, j, 1] * fva[i, 1]) / (Vbs[i, j, 1] + Vas[i, j, 1] + tiny)   # fever-treated share
fvA[, ] <- (Vbs[i, j, 2] * fvb[i, 2] + Vas[i, j, 2] * fva[i, 2]) / (Vbs[i, j, 2] + Vas[i, j, 2] + tiny)

# clinical cases carry the low-immunity tail of their source state (rz from rhs; 1 for ID or without ica_var). IVA takes
# ICA's: both are boosted by the same infections and decay at the same rate, so within a host IVA is nearly ICA x a constant.
dim(dtA, dtD, fvD, fvA) <- c(n_age, n_het)

# today's boost chance of each immunity
bz[, , 1] <- pbc[i, j]
bz[, , 2] <- rD[i, j]
bz[, , 3] <- rV[i, j]
rz[, , , ] <- if (l == 2) 1 else rhs[i, j, k]
dim(bz) <- c(n_age, n_het, 3)
dim(rz) <- c(n_age, n_het, 3, 3)

# mass of the infected from S, A, U: clinical (cl, by state for the treated share) and not (nc); D reinfected (di)
# each is the decayed mass of the infected (times rz for clinical cases) plus their boost
clS[, , ] <- h[i, j] * (phs[i, j, 1] * (ez[k] * rz[i, j, 1, k] * MI[i, j, 5, k] + bz[i, j, k] * S[i, j]) +
                         phs[i, j, 3] * (ez[k] * rz[i, j, 3, k] * MI[i, j, 3, k] + bz[i, j, k] * Xtot[i, j, 3]))
clA[, , ] <- h[i, j] * phs[i, j, 2] * (ez[k] * rz[i, j, 2, k] * MI[i, j, 2, k] + bz[i, j, k] * Xtot[i, j, 2])
ncz[, , ] <- h[i, j] * ((1 - phs[i, j, 1]) * bz[i, j, k] * S[i, j] + ez[k] * (1 - phs[i, j, 1] * rz[i, j, 1, k]) * MI[i, j, 5, k] +
                         (1 - phs[i, j, 2]) * bz[i, j, k] * Xtot[i, j, 2] + ez[k] * (1 - phs[i, j, 2] * rz[i, j, 2, k]) * MI[i, j, 2, k] +
                         (1 - phs[i, j, 3]) * bz[i, j, k] * Xtot[i, j, 3] + ez[k] * (1 - phs[i, j, 3] * rz[i, j, 3, k]) * MI[i, j, 3, k])
diz[, , ] <- h[i, j] * (ez[k] * MI[i, j, 1, k] + bz[i, j, k] * Xtot[i, j, 1])
dim(clS, clA, ncz, diz) <- c(n_age, n_het, 3)

# infection chance by state (1 D, 2 A, 3 U, 4 T, 5 S, 6 P)
hs6[, , 1:3] <- h[i, j]
hs6[, , 4] <- 0
hs6[, , 5] <- h[i, j]
hs6[, , 6] <- 0
dim(hs6) <- c(n_age, n_het, 6)
uM[, , , ] <- ez[l] * MI[i, j, k, l] * (1 - hs6[i, j, k])   # uninfected, decayed
dim(uM) <- c(n_age, n_het, 6, 3)

# masses after the transitions, as the hosts: D (with the clinical cases and reinfected D not treated), A, U, T (with
# the treated), S and P
Y1[, , ] <- uM[i, j, 1, k] * cDD + (1 - ft * dtS) * clS[i, j, k] + (1 - ft * dtA[i, j]) * clA[i, j, k] +
  (1 - ft * dtD[i, j]) * diz[i, j, k]
Y2[, , ] <- uM[i, j, 2, k] * cAA + uM[i, j, 1, k] * cDA + ncz[i, j, k]
Y3[, , ] <- uM[i, j, 3, k] * cUU + uM[i, j, 2, k] * cAU + uM[i, j, 1, k] * cDU
Y4[, , ] <- uM[i, j, 4, k] * cTT + ft * (dtS * clS[i, j, k] + dtA[i, j] * clA[i, j, k] + dtD[i, j] * diz[i, j, k])
Y5[, , ] <- uM[i, j, 5, k] + uM[i, j, 3, k] * cUS + uM[i, j, 2, k] * cAS + uM[i, j, 1, k] * cDS + uM[i, j, 6, k] * cPS +
  uM[i, j, 4, k] * cTS
Y6[, , ] <- uM[i, j, 6, k] * cPP + uM[i, j, 4, k] * cTP

# after fevers, as the hosts: fever-treated D, A and U to T, and S to P
WI[, , 1, ] <- Y1[i, j, l] * (1 - fvD[i, j])
WI[, , 2, ] <- Y2[i, j, l] * (1 - fvA[i, j])
WI[, , 3, ] <- Y3[i, j, l] * (1 - fvb[i, 3])
WI[, , 4, ] <- Y4[i, j, l] + Y1[i, j, l] * fvD[i, j] + Y2[i, j, l] * fvA[i, j] + Y3[i, j, l] * fvb[i, 3]
WI[, , 5, ] <- Y5[i, j, l] * (1 - fvb[i, 3])
WI[, , 6, ] <- Y6[i, j, l] + Y5[i, j, l] * fvb[i, 3]
dim(Y1, Y2, Y3, Y4, Y5, Y6) <- c(n_age, n_het, 3)
dim(WI) <- c(n_age, n_het, 6, 3)

# ageing: each state's outflow carries that state's mean at the group's upper edge (as the cell means below)
# hosts by state after the day
zc[, , ] <- fq[i, j, k] * Npop[i, j]
dim(zc) <- c(n_age, n_het, 6)

# each state's mean after the day, its slope from the group below, and its value at the upper edge (at least half)
mW[, , , ] <- if (zc[i, j, k] > 0) WI[i, j, k, l] / (zc[i, j, k] + tiny) else 0
dmW[, , , ] <- if (th[i] > 0) mW[i, j, k, l] - mW[i - 1, j, k, l] else 0
mWf[, , , ] <- mW[i, j, k, l] + (if (dmW[i, j, k, l] < 0) max(th[i] * dmW[i, j, k, l], -0.5 * mW[i, j, k, l]) else
  th[i] * dmW[i, j, k, l])

# mass coming in from the group below, at its edge mean
inMI[, , , ] <- if (i == 1) 0 else r_age[i - 1] * mq[i - 1, j, k] * zc[i - 1, j, k] * mWf[i - 1, j, k, l]
dim(mW, dmW, mWf, inMI) <- c(n_age, n_het, 6, 3)

# masses after death and ageing (newborns bring none)
update(MI[, , , ]) <- (1 - mu) * WI[i, j, k, l] - r_age[i] * mq[i, j, k] * zc[i, j, k] * mWf[i, j, k, l] + inMI[i, j, k, l]
dim(MI) <- c(n_age, n_het, 6, 3)

## ---- immunity: decay, boosts (with refractory period), ageing as cell means ----
elig[, ] <- (S[i, j] + Xtot[i, j, 1] + Xtot[i, j, 2] + Xtot[i, j, 3]) / (Npop[i, j] + tiny)   # infectable share

# cell means after the day's decay and boosts: IB boosted by bites, ICA and ID by infections of the infectable hosts
IBn[, ] <- eB * IB[i, j] + pbite[i, j] * rB[i, j]
ICAn[, ] <- eC * ICA[i, j] + h[i, j] * elig[i, j] * pbc[i, j]
IDn[, ] <- eD * ID[i, j] + h[i, j] * elig[i, j] * rD[i, j]

# mean immunity at the upper edge (as the shares above; at least half the group's)
dIB[, ] <- if (th[i] > 0) IBn[i, j] - IBn[i - 1, j] else 0
dICA[, ] <- if (th[i] > 0) ICAn[i, j] - ICAn[i - 1, j] else 0
dID[, ] <- if (th[i] > 0) IDn[i, j] - IDn[i - 1, j] else 0
IBf[, ] <- IBn[i, j] + (if (dIB[i, j] < 0) max(th[i] * dIB[i, j], -0.5 * IBn[i, j]) else th[i] * dIB[i, j])
ICAf[, ] <- ICAn[i, j] + (if (dICA[i, j] < 0) max(th[i] * dICA[i, j], -0.5 * ICAn[i, j]) else th[i] * dICA[i, j])
IDf[, ] <- IDn[i, j] + (if (dID[i, j] < 0) max(th[i] * dID[i, j], -0.5 * IDn[i, j]) else th[i] * dID[i, j])

# people who stay in the group (neither die nor age out), and people who enter it (births in the first group)
stay[, ] <- (1 - mu - r_age[i]) * Npop[i, j]
inw[, ] <- if (i == 1) births * het_wt[j] else r_age[i - 1] * Npop[i - 1, j]

# mean immunity of those entering: the edge value of the group below; newborns have none
inIB[, ] <- if (i == 1) 0 else IBf[i - 1, j]
inICA[, ] <- if (i == 1) 0 else ICAf[i - 1, j]
inID[, ] <- if (i == 1) 0 else IDf[i - 1, j]
dim(elig, IBn, ICAn, IDn, dIB, dICA, dID, IBf, ICAf, IDf, stay, inw, inIB, inICA, inID) <- c(n_age, n_het)

# new means: the survivors' immunity, less what leaves at the edge value, plus what enters, over the people now there
update(IB[, ]) <- ((1 - mu) * Npop[i, j] * IBn[i, j] - r_age[i] * Npop[i, j] * IBf[i, j] + inw[i, j] * inIB[i, j]) /
  (stay[i, j] + inw[i, j] + tiny)
update(ICA[, ]) <- ((1 - mu) * Npop[i, j] * ICAn[i, j] - r_age[i] * Npop[i, j] * ICAf[i, j] + inw[i, j] * inICA[i, j]) /
  (stay[i, j] + inw[i, j] + tiny)
update(ID[, ]) <- ((1 - mu) * Npop[i, j] * IDn[i, j] - r_age[i] * Npop[i, j] * IDf[i, j] + inw[i, j] * inID[i, j]) /
  (stay[i, j] + inw[i, j] + tiny)
dim(IB, ICA, ID) <- c(n_age, n_het)

# IVA, the same: boosted by infections, with its own refractory period
IVAn[, ] <- eV * IVA[i, j] + h[i, j] * elig[i, j] * rV[i, j]
dIVA[, ] <- if (th[i] > 0) IVAn[i, j] - IVAn[i - 1, j] else 0
IVAf[, ] <- IVAn[i, j] + (if (dIVA[i, j] < 0) max(th[i] * dIVA[i, j], -0.5 * IVAn[i, j]) else th[i] * dIVA[i, j])
inIVA[, ] <- if (i == 1) 0 else IVAf[i - 1, j]
update(IVA[, ]) <- ((1 - mu) * Npop[i, j] * IVAn[i, j] - r_age[i] * Npop[i, j] * IVAf[i, j] + inw[i, j] * inIVA[i, j]) /
  (stay[i, j] + inw[i, j] + tiny)
dim(IVAn, dIVA, IVAf, inIVA, IVA) <- c(n_age, n_het)

# share never boosted (IVA exactly 0): those infected and allowed a boost leave it (in the daily groups at the cell's
# infectable share, beyond them all in S); newborns enter at 1; aged as IVA
p0n[, ] <- p0[i, j] * (1 - h[i, j] * bv0[i] * (if (i <= n_nb) elig[i, j] else 1))
dp0[, ] <- if (th[i] > 0) p0n[i, j] - p0n[i - 1, j] else 0
p0f[, ] <- p0n[i, j] + (if (dp0[i, j] < 0) max(th[i] * dp0[i, j], -0.5 * p0n[i, j]) else th[i] * dp0[i, j])
inp0[, ] <- if (i == 1) 1 else p0f[i - 1, j]
update(p0[, ]) <- ((1 - mu) * Npop[i, j] * p0n[i, j] - r_age[i] * Npop[i, j] * p0f[i, j] + inw[i, j] * inp0[i, j]) /
  (stay[i, j] + inw[i, j] + tiny)
dim(p0n, dp0, p0f, inp0, p0) <- c(n_age, n_het)

# within-cell variance of ICA (used with ica_var = 1). After a boost a host is in T with probability pT, and in the
# refractory days a reinfection (h pT) or a treated fever (pf ft) sends an infectable host to T; oTk, oPk: shares in T and P k
# days on. The next boost comes uC - 1 days on, plus the time left in T and P (R), plus a geometric wait at h.
# daily chance that an infectable host is sent to T
cR[, ] <- h[i, j] * pT[i, j] + pfT[i]

# just after the boost
oT0[, ] <- pT[i, j]
oP0[, ] <- 0

# day by day: T hosts stay or move to P, P hosts stay, and the others are sent to T at cR
oT1[, ] <- oT0[i, j] * cTT + (1 - oT0[i, j] - oP0[i, j]) * cR[i, j]
oP1[, ] <- oP0[i, j] * cPP + oT0[i, j] * cTP
oT2[, ] <- oT1[i, j] * cTT + (1 - oT1[i, j] - oP1[i, j]) * cR[i, j]
oP2[, ] <- oP1[i, j] * cPP + oT1[i, j] * cTP
oT3[, ] <- oT2[i, j] * cTT + (1 - oT2[i, j] - oP2[i, j]) * cR[i, j]
oP3[, ] <- oP2[i, j] * cPP + oT2[i, j] * cTP
oT4[, ] <- oT3[i, j] * cTT + (1 - oT3[i, j] - oP3[i, j]) * cR[i, j]
oP4[, ] <- oP3[i, j] * cPP + oT3[i, j] * cTP
oT5[, ] <- oT4[i, j] * cTT + (1 - oT4[i, j] - oP4[i, j]) * cR[i, j]
oP5[, ] <- oP4[i, j] * cPP + oT4[i, j] * cTP
oT6[, ] <- oT5[i, j] * cTT + (1 - oT5[i, j] - oP5[i, j]) * cR[i, j]
oP6[, ] <- oP5[i, j] * cPP + oT5[i, j] * cTP
dim(cR, oT0, oP0, oT1, oP1, oT2, oP2, oT3, oP3, oT4, oP4, oT5, oP5, oT6, oP6) <- c(n_age, n_het)
oTd[, ] <- (1 - frcC) * oT5[i, j] + frcC * oT6[i, j]   # uC - 1 days on (refC = 5)
oPd[, ] <- (1 - frcC) * oP5[i, j] + frcC * oP6[i, j]

# mean and variance of R, the days still to spend in T and P at that point
ERt[, ] <- oTd[i, j] * (mT_ + mP_) + oPd[i, j] * mP_
VRt[, ] <- oTd[i, j] * (vT_ + vP_ + (mT_ + mP_)^2) + oPd[i, j] * (vP_ + mP_^2) - ERt[i, j]^2
hh[, ] <- max(h[i, j], 1e-8)

# Fano factor of the boosts: the variance of the gap between boosts over its mean squared
fano[, ] <- (VRt[i, j] + (1 - hh[i, j]) / hh[i, j]^2) / (uc + ERt[i, j] + 1 / hh[i, j])^2

# VC after the day's decay (squared) and boosts, each boost weighted by the Fano factor; aged as the cell means
VCn[, ] <- eC^2 * VC[i, j] + h[i, j] * elig[i, j] * pbc[i, j] * fano[i, j]
dVC[, ] <- if (th[i] > 0) VCn[i, j] - VCn[i - 1, j] else 0
VCf[, ] <- VCn[i, j] + (if (dVC[i, j] < 0) max(th[i] * dVC[i, j], -0.5 * VCn[i, j]) else th[i] * dVC[i, j])
inVC[, ] <- if (i == 1) 0 else VCf[i - 1, j]
update(VC[, ]) <- ((1 - mu) * Npop[i, j] * VCn[i, j] - r_age[i] * Npop[i, j] * VCf[i, j] + inw[i, j] * inVC[i, j]) /
  (stay[i, j] + inw[i, j] + tiny)
dim(oTd, oPd, ERt, VRt, hh, fano, VCn, dVC, VCf, inVC, VC) <- c(n_age, n_het)

# within-cell variance of IVA, the same with the refractory period uV - 1 (refV = 10)
oT7[, ] <- oT6[i, j] * cTT + (1 - oT6[i, j] - oP6[i, j]) * cR[i, j]
oP7[, ] <- oP6[i, j] * cPP + oT6[i, j] * cTP
oT8[, ] <- oT7[i, j] * cTT + (1 - oT7[i, j] - oP7[i, j]) * cR[i, j]
oP8[, ] <- oP7[i, j] * cPP + oT7[i, j] * cTP
oT9[, ] <- oT8[i, j] * cTT + (1 - oT8[i, j] - oP8[i, j]) * cR[i, j]
oP9[, ] <- oP8[i, j] * cPP + oT8[i, j] * cTP
oT10[, ] <- oT9[i, j] * cTT + (1 - oT9[i, j] - oP9[i, j]) * cR[i, j]
oP10[, ] <- oP9[i, j] * cPP + oT9[i, j] * cTP
oT11[, ] <- oT10[i, j] * cTT + (1 - oT10[i, j] - oP10[i, j]) * cR[i, j]
oP11[, ] <- oP10[i, j] * cPP + oT10[i, j] * cTP
oTv[, ] <- (1 - frcV) * oT10[i, j] + frcV * oT11[i, j]
oPv[, ] <- (1 - frcV) * oP10[i, j] + frcV * oP11[i, j]
ERv[, ] <- oTv[i, j] * (mT_ + mP_) + oPv[i, j] * mP_
VRv[, ] <- oTv[i, j] * (vT_ + vP_ + (mT_ + mP_)^2) + oPv[i, j] * (vP_ + mP_^2) - ERv[i, j]^2
fanv[, ] <- (VRv[i, j] + (1 - hh[i, j]) / hh[i, j]^2) / (uv + ERv[i, j] + 1 / hh[i, j])^2
VVn[, ] <- eV^2 * VV[i, j] + h[i, j] * elig[i, j] * rV[i, j] * fanv[i, j]
dVV[, ] <- if (th[i] > 0) VVn[i, j] - VVn[i - 1, j] else 0
VVf[, ] <- VVn[i, j] + (if (dVV[i, j] < 0) max(th[i] * dVV[i, j], -0.5 * VVn[i, j]) else th[i] * dVV[i, j])
inVV[, ] <- if (i == 1) 0 else VVf[i - 1, j]
update(VV[, ]) <- ((1 - mu) * Npop[i, j] * VVn[i, j] - r_age[i] * Npop[i, j] * VVf[i, j] + inw[i, j] * inVV[i, j]) /
  (stay[i, j] + inw[i, j] + tiny)
dim(oT7, oP7, oT8, oP8, oT9, oP9, oT10, oP10, oT11, oP11, oTv, oPv, ERv, VRv, fanv, VVn, dVV, VVf, inVV, VV) <- c(n_age, n_het)

## ---- infectious reservoir, split pro rata by strain ----
# A host gives each strain 1/n of its infectiousness, so the deleted reservoir is the sum over hosts
# of nD/n: exact at levels below K. In the tail, the per-host deleted share x(n) is taken as
# alpha + beta / n, fitted through level K - 1 and the tail's strain-weighted share yT, and averaged
# over the tail's counts (shifted geometric, or negative binomial with tail_nb; E[1/n] from inv_tab).
# Under selection the deleted share falls with n, so the strain-weighted share alone understates the
# tail's deleted reservoir; under neutrality x(n) = p at every n and the split is exact.
# The IBM evaluates an A host's infectiousness d.gam days later with that day's immunity and age, so
# hosts who die meanwhile count for nothing: every state's contribution times ps_res = P(surviving d.gam - 1 days).
contr[, , ] <- ps_res[i] * (if (k == 1) cD else if (k == 2) cA[i, j] else if (k == 3) cU else cT)

# deleted share summed over the hosts at each exact level: 1 per a host, 1 / n per deleted strain of a b host
delx[, , , ] <- wa_res[k] * a[i, j, k, l] + wn_res[k] * bD[i, j, k, l]

# pooled hosts, their mean count, and their deleted share of strains
mT[, , ] <- a[i, j, n_lev, k] + b[i, j, n_lev, k]
nbT[, , ] <- max((An[i, j, k] + Bn[i, j, k]) / (mT[i, j, k] + tiny), K)
yT[, , ] <- (An[i, j, k] + bD[i, j, n_lev, k]) / (An[i, j, k] + Bn[i, j, k] + tiny)

# hosts at level K - 1, and their mean deleted share per host
mK1[, , ] <- a[i, j, n_lev - 1, k] + b[i, j, n_lev - 1, k]
xK1[, , ] <- (a[i, j, n_lev - 1, k] + wn_res[n_lev - 1] * bD[i, j, n_lev - 1, k]) / (mK1[i, j, k] + tiny)

# beta, the line's slope in 1 / n through (1 / (K - 1), xK1) and (1 / nbT, yT); 0 when level K - 1 is empty
btT[, , ] <- if (mK1[i, j, k] > 1e-12 * (mT[i, j, k] + tiny))
  (xK1[i, j, k] - yT[i, j, k]) / (1 / nn[n_lev - 1] - 1 / nbT[i, j, k]) else 0

# E[1/n] over the pooled counts, interpolated from inv_tab
uT[, , ] <- min(log(nbT[i, j, k] - K + 1) / du_inv, n_inv - 1.000001)
iuT[, , ] <- floor(uT[i, j, k])
eiT[, , ] <- (1 - uT[i, j, k] + iuT[i, j, k]) * inv_tab[as.integer(iuT[i, j, k]) + 1, k] +
  (uT[i, j, k] - iuT[i, j, k]) * inv_tab[as.integer(iuT[i, j, k]) + 2, k]

# the line averaged over the pooled counts: the pooled hosts' mean deleted share
xT[, , ] <- min(max(yT[i, j, k] + btT[i, j, k] * (eiT[i, j, k] - 1 / nbT[i, j, k]), 0), 1)

# deleted share summed over each state's hosts
delt[, , ] <- sum(delx[i, j, , k]) + mT[i, j, k] * xT[i, j, k]

# each cell and state's part of the total and deleted reservoirs, weighted by the hosts' biting rate
rtx[, , ] <- wr[i, j] * contr[i, j, k] * Xtot[i, j, k]
rdx[, , ] <- wr[i, j] * contr[i, j, k] * delt[i, j, k]
dim(contr, delt, rtx, rdx, mT, nbT, yT, mK1, xK1, btT, uT, iuT, eiT, xT) <- c(n_age, n_het, 4)
dim(delx) <- c(n_age, n_het, n_lev, 4)

# today's total and deleted reservoirs
Rtot <- sum(rtx)
Rdel <- sum(rdx)

## ---- mosquitoes and delay lines (hist[m] holds the value m days ago) ----
# force of infection on mosquitoes, from the reservoir lag_g days ago; mosquitoes infected today; and mosquitoes
# becoming infectious today, those infected d_mos days ago that survived
FOIv <- a_k * rt_hist[lag_g]
ince <- FOIv * Sv
incv <- inc_hist[d_mos] * surv0

# susceptible, exposed and infectious mosquitoes per person: emergence (seasonal), infection, incubation and death
update(Sv) <- max(0, Sv - ince - mu0 * Sv + mv0 * mu0 * th_s)
update(Ev) <- max(0, Ev + ince - incv - mu0 * Ev)
update(Iv) <- max(0, Iv + incv - mu0 * Iv)

# delay lines of infectious mosquitoes, mosquito infections, and the total and deleted reservoirs
update(iv_hist[1]) <- Iv
update(iv_hist[2:n_lag]) <- iv_hist[i - 1]
update(inc_hist[1]) <- ince
update(inc_hist[2:d_mos]) <- inc_hist[i - 1]
update(rt_hist[1]) <- Rtot
update(rt_hist[2:n_res]) <- rt_hist[i - 1]
update(rd_hist[1]) <- Rdel
update(rd_hist[2:n_res]) <- rd_hist[i - 1]

# the switch's window: today's clinical cases and those carrying only deleted strains
update(clin_hist[1]) <- sum(clin)
update(clin_hist[2:365]) <- clin_hist[i - 1]
update(mono_hist[1]) <- sum(clin_d)
update(mono_hist[2:365]) <- mono_hist[i - 1]

# the trigger day, kept once set
update(trig) <- trig_now
dim(clin_hist, mono_hist) <- 365
dim(iv_hist) <- n_lag
dim(inc_hist) <- d_mos
dim(rt_hist, rd_hist) <- n_res

## ---- outputs (of the day's start state; incidence is the day's) ----
# strains, and deleted strains, carried at each level (the pooled level's strains are in An and Bn)
stx[, , , ] <- cn[k] * (a[i, j, k, l] + b[i, j, k, l])
sdx[, , , ] <- cn[k] * a[i, j, k, l] + bD[i, j, k, l]
dim(stx, sdx) <- c(n_age, n_het, n_lev, 4)
nstr[, , ] <- sum(stx[i, j, , k]) + An[i, j, k] + Bn[i, j, k]   # strains carried, by state
dim(nstr) <- c(n_age, n_het, 4)

# infected hosts
inf_x[, ] <- sum(Xtot[i, j, ])
inf_m[, ] <- inf_x[i, j] + h[i, j] * S[i, j]   # after the day's infections, when the IBM counts prevalence

# clinical cases as the IBM counts them: new D or T out of S, A or U
clin[, ] <- h[i, j] * (phs[i, j, 1] * S[i, j] + phs[i, j, 2] * Xtot[i, j, 2] + phs[i, j, 3] * Xtot[i, j, 3])
clin_d[, ] <- sum(cNqa[i, j, ])   # of which no wild-type after the new strain

# positive by microscopy (D, T and the detected A hosts) and by PCR (D, T, A, and U hosts at detection^0.186)
micro[, ] <- Xtot[i, j, 1] + Xtot[i, j, 4] + qdet[i, j] * Xtot[i, j, 2]
pcr[, ] <- Xtot[i, j, 1] + Xtot[i, j, 4] + Xtot[i, j, 2] + qdU[i, j]^0.186 * Xtot[i, j, 3]

# the age windows: under 5 (infected, people, clinical cases) and 2-10 year olds (microscopy, PCR, people)
u5x[, ] <- w_u5[i] * inf_m[i, j]
u5n[, ] <- w_u5[i] * Npop[i, j]
u5c[, ] <- w_u5[i] * clin[i, j]
m210[, ] <- w_210[i] * micro[i, j]
p210[, ] <- w_210[i] * pcr[i, j]
n210[, ] <- w_210[i] * Npop[i, j]

# expected infectious bites; and over-18s bitten, over-18s, and their expected bites
eirx[, ] <- eir_d[i, j] * Npop[i, j]
adb[, ] <- w_ad[i] * pbite[i, j] * Npop[i, j]
adn[, ] <- w_ad[i] * Npop[i, j]
ade[, ] <- w_ad[i] * eir_d[i, j] * Npop[i, j]

# severe cases (sum of theta over the day's new infections, all sources) and deaths (treated share by source: dtS for S and
# U, whose test sees only the new strain; dtA, dtD)
sev[, ] <- h[i, j] * (ths[i, j, 1] * S[i, j] + ths[i, j, 2] * Xtot[i, j, 2] + ths[i, j, 3] * Xtot[i, j, 3] +
                        ths[i, j, 4] * Xtot[i, j, 1])
dth[, ] <- sev_sc * h[i, j] * (ths[i, j, 1] * S[i, j] * (1 - (1 - sev_rr) * ft * dtS) +
                                 ths[i, j, 2] * Xtot[i, j, 2] * (1 - (1 - sev_rr) * ft * dtA[i, j]) +
                                 ths[i, j, 3] * Xtot[i, j, 3] * (1 - (1 - sev_rr) * ft * dtS) +
                                 ths[i, j, 4] * Xtot[i, j, 1] * (1 - (1 - sev_rr) * ft * dtD[i, j]))
u5s[, ] <- w_u5[i] * sev[i, j]
u5d[, ] <- w_u5[i] * dth[i, j]
dim(inf_x, inf_m, clin, clin_d, micro, pcr, u5x, u5n, u5c, m210, p210, n210, eirx, adb, adn, ade, sev, dth, u5s, u5d) <- c(n_age, n_het)

# deleted share of the strains hosts carry, of the reservoir, and of today's new inoculations
update(freq_strain) <- (sum(sdx) + sum(An)) / (sum(stx) + sum(An) + sum(Bn) + tiny)
update(freq_res) <- Rdel / (Rtot + tiny)
update(freq_inoc) <- om

# prevalence as the IBM's S.Prev.All: after the day's infections, before recoveries
update(prev_all) <- sum(inf_m)
update(prev_u5) <- sum(u5x) / (sum(u5n) + tiny)

# PfPR2-10 by microscopy as the IBM's S.Micro.210 (D + T + q A) and by PCR as its
# S.PCR.210 (D + T + A + q^0.186 U)
update(pfpr_210) <- sum(m210) / (sum(n210) + tiny)
update(pcr_210) <- sum(p210) / (sum(n210) + tiny)

# clinical cases per person per day, all ages and under 5
update(inc_all) <- sum(clin)
update(inc_u5) <- sum(u5c) / (sum(u5n) + tiny)

# share of clinical cases carrying only deleted strains (S.Clin.Mono.D / S.Incidence)
update(mono_clin) <- sum(clin_d) / (sum(clin) + tiny)

# expected infectious bites per person per year over the whole population
update(eir_yr) <- 365 * sum(eirx)

# as the IBM's S.dEIR x 365: bitten over-18s per day (at most one bite a day)
update(eir_adult) <- 365 * sum(adb) / (sum(adn) + tiny)

# expected infectious bites per over-18 per year, without the cap of one bite a day
update(eir_expected) <- 365 * sum(ade) / (sum(adn) + tiny)

# share of the population in each state, and the population (1)
update(S_tot) <- sum(S)
update(D_tot) <- sum(Xtot[, , 1])
update(A_tot) <- sum(Xtot[, , 2])
update(U_tot) <- sum(Xtot[, , 3])
update(T_tot) <- sum(Xtot[, , 4])
update(P_tot) <- sum(P)
update(N_tot) <- sum(Npop)

# mean strains per host in each infected state
update(mstr_D) <- sum(nstr[, , 1]) / (sum(Xtot[, , 1]) + tiny)
update(mstr_A) <- sum(nstr[, , 2]) / (sum(Xtot[, , 2]) + tiny)
update(mstr_U) <- sum(nstr[, , 3]) / (sum(Xtot[, , 3]) + tiny)
update(mstr_T) <- sum(nstr[, , 4]) / (sum(Xtot[, , 4]) + tiny)

# all-age PCR prevalence as the IBM's S.PCR.All (D + T + A + q^0.186 U, the state at the end of the day)
update(pcr_all) <- sum(pcr)

# severe cases and deaths per person per day (S.Severe, S.Deaths); under 5 as the clinical cases (S.Severe.05, S.Deaths.05)
update(sev_all) <- sum(sev)
update(sev_u5) <- sum(u5s) / (sum(u5n) + tiny)
update(dth_all) <- sum(dth)
update(dth_u5) <- sum(u5d) / (sum(u5n) + tiny)

# microscopy use in force today (S.Microscopy.Use), and the switch window's share of cases carrying only deleted strains
update(mic_use) <- mic
update(mono_win) <- Wd / (Wc + tiny)

## ---- initial conditions ----
# the start state from hrp2march_parameters(): hosts, immunities, variances, never-boosted share and masses by cell
S0 <- parameter(); P0 <- parameter(); IB_0 <- parameter(); ICA_0 <- parameter(); ID_0 <- parameter(); VC_0 <- parameter()
IVA_0 <- parameter(); VV_0 <- parameter(); p0_0 <- parameter()
dim(S0, P0, IB_0, ICA_0, ID_0, VC_0, IVA_0, VV_0, p0_0) <- c(n_age, n_het)
MI_0 <- parameter(); dim(MI_0) <- c(n_age, n_het, 6, 3)

# the strain layer
a0 <- parameter(); b0_ <- parameter(); bD0 <- parameter()
dim(a0, b0_, bD0) <- c(n_age, n_het, n_lev, 4)
An0 <- parameter(); Bn0 <- parameter()
dim(An0, Bn0) <- c(n_age, n_het, 4)

# mosquitoes, and the steady values of the delay lines: mosquito infections and the total and deleted reservoirs
Sv0 <- parameter(); Ev0 <- parameter(); Iv0 <- parameter()
inc0 <- parameter(); rt0 <- parameter(); rd0 <- parameter()
initial(S[, ]) <- S0[i, j]
initial(P[, ]) <- P0[i, j]
initial(a[, , , ]) <- a0[i, j, k, l]
initial(b[, , , ]) <- b0_[i, j, k, l]
initial(bD[, , , ]) <- bD0[i, j, k, l]
initial(An[, , ]) <- An0[i, j, k]
initial(Bn[, , ]) <- Bn0[i, j, k]
initial(IB[, ]) <- IB_0[i, j]
initial(ICA[, ]) <- ICA_0[i, j]
initial(ID[, ]) <- ID_0[i, j]
initial(VC[, ]) <- VC_0[i, j]
initial(IVA[, ]) <- IVA_0[i, j]
initial(VV[, ]) <- VV_0[i, j]
initial(p0[, ]) <- p0_0[i, j]
initial(MI[, , , ]) <- MI_0[i, j, k, l]
initial(Sv) <- Sv0
initial(Ev) <- Ev0
initial(Iv) <- Iv0

# each delay line starts full of its steady value
initial(iv_hist[]) <- Iv0
initial(inc_hist[]) <- inc0
initial(rt_hist[]) <- rt0
initial(rd_hist[]) <- rd0

# the outputs, the switch window and the trigger start at 0
initial(freq_strain) <- 0
initial(freq_res) <- 0
initial(freq_inoc) <- 0
initial(prev_all) <- 0
initial(prev_u5) <- 0
initial(pfpr_210) <- 0
initial(pcr_210) <- 0
initial(inc_all) <- 0
initial(inc_u5) <- 0
initial(mono_clin) <- 0
initial(eir_yr) <- 0
initial(eir_adult) <- 0
initial(eir_expected) <- 0
initial(S_tot) <- 0
initial(D_tot) <- 0
initial(A_tot) <- 0
initial(U_tot) <- 0
initial(T_tot) <- 0
initial(P_tot) <- 0
initial(N_tot) <- 0
initial(mstr_D) <- 0
initial(mstr_A) <- 0
initial(mstr_U) <- 0
initial(mstr_T) <- 0
initial(pcr_all) <- 0
initial(sev_all) <- 0
initial(sev_u5) <- 0
initial(dth_all) <- 0
initial(dth_u5) <- 0
initial(clin_hist[]) <- 0
initial(mono_hist[]) <- 0
initial(trig) <- 0
initial(mic_use) <- 0
initial(mono_win) <- 0

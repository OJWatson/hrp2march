# Score the twin against the IBM replicate band, claim by claim, from the files 03_twin.R saved (this script runs
# no model). The band is the range in which a further IBM run falls 95% of the time: the seed median +/- k x a
# smooth seed SD (a gamma GLM of the seed variance over the claim's grid), with k widened for the SD and the
# median both coming from a few seeds. Writes points.csv (one row per point: band, twin, verdict) and results.csv
# (one row per claim: measured value, status, pooled bias) for the article.
# Run from the package root.
bank_name <- "bank"

dir <- "validation"
stem <- sub("bank$", "", bank_name)                  # prefix of the output files (none for "bank")
bank <- readRDS(file.path(dir, paste0(bank_name, ".rds")))
twin <- readRDS(file.path(dir, paste0(stem, "twin.rds")))
chk <- readRDS(file.path(dir, paste0(stem, "twin_checks.rds")))
K <- chk$K; K_ref <- chk$K_ref
claims <- yaml::read_yaml(file.path(dir, "claims.yml"))
claims <- setNames(claims, vapply(claims, `[[`, "", "id"))
`%||%` <- function(a, b) if (is.null(a)) b else a
settings <- read.csv(file.path(dir, "bank_settings.csv"))
settings <- settings[settings$id %in% bank$id, ]
settings$selection <- factor(settings$selection, c("strong", "central", "weak"))
rep_ok <- settings$set %in% c("core", "nmf")         # the core and fever settings, scored by every claim but those of the other sets

## 1. yearly values per run: bin 0 is the two years before seeding, bins 1-20 the years after ----
measures <- c("pfpr_210", "pcr_210", "prev_all", "inc", "inc_05", "eir_adult", "freq", "clin_mono",
              paste0("s_", c("S", "D", "A", "U", "T", "P")), "pcr_all", "severe", "severe_05", "deaths", "deaths_05")
yearly <- function(d) {
  d$seed[is.na(d$seed)] <- 0L
  d$bin <- ifelse(d$year < 0, 0L, as.integer(ceiling(d$year)))
  d <- d[d$bin <= 20, ]
  aggregate(d[measures], d[c("id", "seed", "bin")], mean)
}
join_set <- function(d) merge(d, settings[c("id", "eir", "ft", "selection", "fitness", "nmf")], by = "id")
ibm <- join_set(yearly(bank[bank$id %in% settings$id[rep_ok], ]))
tw <- join_set(yearly(twin[twin$id %in% settings$id[rep_ok], ]))
ibm_on <- ibm[ibm$nmf, ]; tw_on <- tw[tw$nmf, ]      # the fever settings, scored on their own below
ibm <- ibm[!ibm$nmf, ]; tw <- tw[!tw$nmf, ]

## 2. the band test ----
# the pass rule: the twin is outside the band at no more points than a further IBM run would be 95% of the time, each
# point having chance p of being outside (the 95th percentile of a binomial count; it tends to the share p on a large grid)
allowed <- function(n, p) qbinom(0.95, n, p)
# variance of the median of n seeds, in units of the seed variance
vmed <- function(n) { u <- unique(n)
  v <- vapply(u, function(n) integrate(function(x) x^2 * dbeta(pnorm(x), (n + 1) / 2, (n + 1) / 2) * dnorm(x), -Inf, Inf)$value, 0)
  v[match(n, u)] }
# Smooth seed SD over one grid: a gamma GLM (log link) of the cell variance, rescaled so that it is flat where the
# SD is proportional to the level (rel: (SD / median)^2; share: SD^2 / (m (1 - m)); slope: SD^2). Cells whose seeds are
# identical are left out of the fit and take the fitted value. Then the band: k = qt(0.975, df) sqrt(1 + v), with
# v the variance of the median of n seeds and df = (n - 1) x independent units / coefficients. Shares are cut to 0-1.
smooth_band <- function(d, type, cap, terms_in = NULL) {   # terms_in: the smooth's terms, for a set with few settings
  m <- pmin(pmax(d$ibm_mid, 1e-4), 1 - 1e-4)
  d$y <- switch(type, rel = (d$ibm_sd_cell / d$ibm_mid)^2, slope = d$ibm_sd_cell^2, share = d$ibm_sd_cell^2 / (m * (1 - m)))
  terms <- c(year = "poly(log(year), 2)", eir = "poly(log(eir), 2)", ft = "factor(ft)", selection = "selection", fitness = "factor(fitness)")
  terms <- terms[switch(type, rel = c("eir", "ft"), slope = c("eir", "ft", "selection", "fitness"), share = names(terms))]
  if (!is.null(terms_in)) terms <- terms_in
  ok <- is.finite(d$y) & d$y > 0
  terms <- terms[vapply(names(terms), function(v) length(unique(d[[v]][ok])) > 1, NA)]   # drop a term with one level
  # near fixation the seed variances span orders of magnitude and the gamma fit can fail: then a log-normal fit instead
  g <- tryCatch(glm(reformulate(terms, "y"), Gamma(link = "log"), d[ok, ]), error = function(e) lm(reformulate(terms, "log(y)"), d[ok, ]))
  f <- if (inherits(g, "glm")) predict(g, d, type = "response") else exp(predict(g, d) + sigma(g)^2 / 2)
  d$ibm_sd <- switch(type, rel = abs(d$ibm_mid) * sqrt(f), slope = sqrt(f), share = sqrt(f * m * (1 - m)))
  units <- if (type == "share") length(unique(d$id[ok])) else sum(ok)     # the years of one run count once
  df <- (median(d$ibm_n) - 1) * units / length(coef(g))
  k <- qt(0.975, df) * sqrt(1 + vmed(d$ibm_n))
  d$ibm_lo <- d$ibm_mid - k * d$ibm_sd; d$ibm_hi <- d$ibm_mid + k * d$ibm_sd
  if (cap) { d$ibm_lo <- pmax(d$ibm_lo, 0); d$ibm_hi <- pmin(d$ibm_hi, 1) }
  d$y <- NULL
  cbind(d, fit_units = units, fit_coefs = length(coef(g)), fit_df = df, ibm_k = k)
}
share_m <- c("pfpr_210", "pcr_210", "prev_all", "freq", "clin_mono", paste0("s_", c("S", "D", "A", "U", "T", "P")), "pcr_all")
score <- function(runs, tvals, keys, type = "rel", cap = FALSE, terms_in = NULL) {   # runs, tvals: key columns plus value
  b <- aggregate(runs["value"], runs[keys], function(x) c(mid = median(x), sd = sd(x), n = length(x)))
  b <- cbind(b[keys], setNames(as.data.frame(b$value), paste0("ibm_", c("mid", "sd_cell", "n"))))
  smooth_band(merge(b, setNames(tvals[c(keys, "value")], c(keys, "twin")), by = keys), type, cap, terms_in)
}
pts <- list(); fits <- list()
add <- function(claim, d, scored = TRUE) {
  fits[[length(fits) + 1]] <<- data.frame(claim = claim, group = c(na.omit(c(d$measure[1], d$state[1])), NA)[1], units = d$fit_units[1],
                                           coefs = d$fit_coefs[1], df = d$fit_df[1], k = mean(d$ibm_k))
  d$claim <- claim; d$scored <- scored
  d$inside <- d$twin >= d$ibm_lo & d$twin <= d$ibm_hi
  pts[[claim]] <<- rbind(pts[[claim]], d[c(setdiff(names(d), "scored"), "scored")], make.row.names = FALSE)
}
first_per <- function(d, keys) { d <- d[order(d$id), ]; d[!duplicated(d[keys]), ] }

# before seeding: one run per seed in an EIR x ft cell (the bank's settings in a cell share their burn-in)
b_ibm <- first_per(ibm[ibm$bin == 0, ], c("eir", "ft", "seed"))
b_tw <- first_per(tw[tw$bin == 0, ], c("eir", "ft"))
cell <- function(m, ...) score(data.frame(b_ibm[c("eir", "ft", ...)], value = b_ibm[[m]]),
                               data.frame(b_tw[c("eir", "ft", ...)], value = b_tw[[m]]), c("eir", "ft", ...), "rel", m %in% share_m)
base <- c(`baseline-pfpr-210` = "pfpr_210", `baseline-pcr-210` = "pcr_210", `baseline-prevalence` = "prev_all",
          `baseline-clinical-all` = "inc", `baseline-clinical-u5` = "inc_05", `baseline-eir-adult` = "eir_adult",
          `baseline-pcr-allage` = "pcr_all")
for (id in names(base)) add(id, cell(base[[id]]))
for (st in c("S", "D", "A", "U", "T", "P")) {          # each state is fitted on its own grid; the scored cells are those at 1% or more
  b_ibm$state <- b_tw$state <- st
  d <- cell(paste0("s_", st), "state"); add("baseline-states", d, scored = d$ibm_mid >= 0.01)
}

# after seeding: yearly points per setting, and the selection coefficient per run
sp_ibm <- ibm[ibm$bin >= 1, ]; sp_tw <- tw[tw$bin >= 1, ]
keys <- c("id", "eir", "ft", "selection", "fitness")
spread <- c(`spread-deleted-share` = "freq", `spread-deletion-only-cases` = "clin_mono")
for (id in names(spread)) {
  m <- spread[[id]]
  add(id, score(data.frame(sp_ibm[keys], year = sp_ibm$bin, value = sp_ibm[[m]]),
                data.frame(sp_tw[keys], year = sp_tw$bin, value = sp_tw[[m]]), c(keys, "year"), "share", TRUE))
}
slope <- function(d) {                              # least-squares slope of the logit of the yearly share
  ok <- is.finite(d$freq) & d$freq > 0 & d$freq < 1
  if (sum(ok) < 5) return(NA_real_)
  cov(d$bin[ok], qlogis(d$freq[ok])) / var(d$bin[ok])
}
slopes <- function(d) { g <- split(d, d[c("id", "seed")], drop = TRUE)
  do.call(rbind, lapply(g, function(x) data.frame(x[1, c(keys, "seed")], value = slope(x)))) }
d <- score(slopes(sp_ibm), slopes(sp_tw), keys, "slope")
add("selection-coefficient", d[is.finite(d$ibm_mid), ])

# prevalence and clinical incidence after seeding: setting x year points (yearly means, years 1 to 20), each measure on its own
# grid, as the after-seeding part of the burden claims below
for (m in c("pfpr_210", "inc", "inc_05")) {
  d <- score(data.frame(sp_ibm[keys], year = sp_ibm$bin, value = sp_ibm[[m]]),
             data.frame(sp_tw[keys], year = sp_tw$bin, value = sp_tw[[m]]), c(keys, "year"), "rel", m %in% share_m)
  d$measure <- m; add("epi-after-seeding", d)
}

# severe cases and deaths, all ages and under 5: the EIR x ft cells before seeding, as the baseline claims, and the setting x
# year points after seeding (yearly means, years 1 to 20), each measure on its own grid
burden <- list(`severe-cases` = c("severe", "severe_05"), deaths = c("deaths", "deaths_05"))
for (id in names(burden)) for (m in burden[[id]]) {
  d <- cell(m); d$measure <- m; d[c("id", "selection", "fitness", "year")] <- NA; add(id, d)
  d <- score(data.frame(sp_ibm[keys], year = sp_ibm$bin, value = sp_ibm[[m]]),
             data.frame(sp_tw[keys], year = sp_tw$bin, value = sp_tw[[m]]), c(keys, "year"), "rel")
  d$measure <- m; add(id, d)
}

# the threshold switch (the 9 switch settings: EIR 5, 20, 100, threshold 5%, delays 0, 2 and 5 years). Trigger year: the
# same band, on the EIR cells, since a seed's trigger does not depend on the delay. With two EIRs that trigger, the gamma
# GLM of the seed variance has two cells and two coefficients (log EIR), so each cell keeps its own SD. A cell where no
# IBM seed triggers within the run is inside when the twin does not trigger either.
sw <- settings[settings$set == "switch", ]
tr_ibm <- merge(unique(bank[bank$id %in% sw$id, c("id", "seed", "switch_trigger")]), sw[c("id", "eir")], by = "id")
tr_tw <- merge(unique(twin[twin$id %in% sw$id, c("id", "switch_trigger")]), sw[c("id", "eir", "switch_delay")], by = "id")
tc <- aggregate(switch_trigger ~ eir + seed, tr_ibm, function(x) x[1], na.action = na.pass)
b <- aggregate(tc["switch_trigger"], tc["eir"], function(x) c(mid = median(x), sd = sd(x), n = length(x), na = sum(is.na(x))))
b <- cbind(b["eir"], setNames(as.data.frame(b$switch_trigger), c("ibm_mid", "ibm_sd_cell", "ibm_n", "n_na")))
ok <- b$n_na == 0
g <- suppressWarnings(glm(ibm_sd_cell^2 ~ log(eir), Gamma(link = "log"), b[ok, ]))   # an exact fit: no dispersion to estimate
b$ibm_sd <- sqrt(predict(g, b, type = "response")); b$ibm_sd[!ok] <- NA
df <- (median(b$ibm_n) - 1) * sum(ok) / length(coef(g)); k <- qt(0.975, df) * sqrt(1 + vmed(b$ibm_n))
b$ibm_lo <- b$ibm_mid - k * b$ibm_sd; b$ibm_hi <- b$ibm_mid + k * b$ibm_sd
d <- merge(tr_tw[c("id", "eir", "switch_delay", "switch_trigger")], b[c("eir", "ibm_mid", "ibm_sd_cell", "ibm_n", "n_na", "ibm_sd", "ibm_lo", "ibm_hi")], by = "eir")
names(d)[names(d) == "switch_trigger"] <- "twin"
d$scored <- TRUE; d$claim <- "switch-timing"; d$year <- NA
d$inside <- ifelse(d$n_na == d$ibm_n, is.na(d$twin), !is.na(d$twin) & d$twin >= d$ibm_lo & d$twin <= d$ibm_hi)
d$inside[d$n_na > 0 & d$n_na < d$ibm_n] <- NA      # some seeds trigger and some do not: not scored here (none in the bank)
pts[["switch-timing"]] <- d[order(d$id), ]
fits[[length(fits) + 1]] <- data.frame(claim = "switch-timing", group = NA, units = sum(ok), coefs = length(coef(g)), df = df, k = k)
# deleted share and deletion-only cases at the switch settings: setting x year points, as the spread claims
sw_ibm <- join_set(yearly(bank[bank$id %in% sw$id, ])); sw_tw <- join_set(yearly(twin[twin$id %in% sw$id, ]))
sw_ibm <- sw_ibm[sw_ibm$bin >= 1, ]; sw_tw <- sw_tw[sw_tw$bin >= 1, ]
for (m in c("freq", "clin_mono")) {
  d <- score(data.frame(sw_ibm[keys], year = sw_ibm$bin, value = sw_ibm[[m]]),
             data.frame(sw_tw[keys], year = sw_tw$bin, value = sw_tw[[m]]), c(keys, "year"), "share", TRUE)
  d$measure <- m; add("switch-spread", d)
}

# the sets added for the 0.2.3 bank, each scored once the bank has its runs (skipped until then). Their bands are the
# same, with the smooth fitted on what each small set varies: seasonal profile on log EIR (three levels), the province and
# the level of the IBM median (the seed noise of a monthly value grows as it falls); long runs on EIR and ft as usual;
# the long switch and step sets (two EIRs) on log EIR, linear.
set_ids <- function(x) settings$id[settings$set == x]
yearly_n <- function(d, ids) { d <- d[d$id %in% ids, ]; d$seed[is.na(d$seed)] <- 0L
  d$bin <- ifelse(d$year < 0, 0L, as.integer(ceiling(d$year)))
  ya <- settings$years_after[match(d$id, settings$id)]; d <- d[d$bin <= ifelse(is.na(ya), 20, ya), ]   # the run's years
  join_set(aggregate(d[measures], d[c("id", "seed", "bin")], mean)) }
by_year <- function(claim, set, ms, terms_rel = NULL, terms_share = NULL) {   # setting x year points after seeding, by measure
  bi <- yearly_n(bank, set_ids(set)); bt <- yearly_n(twin, set_ids(set)); bi <- bi[bi$bin >= 1, ]; bt <- bt[bt$bin >= 1, ]
  for (m in ms) {
    sh <- m %in% c("freq", "clin_mono")
    d <- score(data.frame(bi[keys], year = bi$bin, value = bi[[m]]), data.frame(bt[keys], year = bt$bin, value = bt[[m]]),
               c(keys, "year"), if (sh) "share" else "rel", m %in% share_m, if (sh) terms_share else terms_rel)
    d$twin[!is.finite(d$twin)] <- Inf   # a twin value that is not a number counts as outside
    d$measure <- m; add(claim, d)
  }
}
lin_eir <- list(rel = c(eir = "log(eir)"), share = c(year = "poly(log(year), 2)", eir = "log(eir)"))
if (length(set_ids("season"))) {
  sset <- settings[settings$set == "season", c("id", "season")]
  mo <- function(d) { d <- merge(d[d$id %in% sset$id & d$year < 0, c("id", "seed", "year", "pfpr_210", "inc", "eir_adult")], sset, by = "id")
    d$month <- round(d$year * 365); join_set(d) }
  mi <- mo(bank); mt <- mo(twin); ks <- c(keys, "season", "month")
  for (m in c("pfpr_210", "inc", "eir_adult")) {
    d <- score(data.frame(mi[ks], value = mi[[m]]), data.frame(mt[ks], value = mt[[m]]), ks, "rel", m %in% share_m,
               c(eir = "poly(log(eir), 2)", season = "factor(season)", ibm_mid = "log(ibm_mid)"))
    d$measure <- m; d$year <- NA; add("season-profile", d)
  }
  by_year("season-spread", "season", "freq")
  si <- yearly_n(bank, set_ids("season")); st <- yearly_n(twin, set_ids("season"))
  d <- score(slopes(si[si$bin >= 1, ]), slopes(st[st$bin >= 1, ]), keys, "slope"); d$measure <- "slope"; d$year <- NA
  add("season-spread", d[is.finite(d$ibm_mid), ])
}
if (length(set_ids("long"))) by_year("fixation-equilibrium", "long", c("pfpr_210", "inc", "inc_05", "freq"))
if (length(set_ids("long_switch"))) {
  ls <- settings[settings$set == "long_switch", ]
  ti <- unique(bank[bank$id %in% ls$id, c("id", "seed", "switch_trigger")]); tt <- unique(twin[twin$id %in% ls$id, c("id", "switch_trigger")])
  b <- aggregate(ti["switch_trigger"], ti["id"], function(x) c(mid = median(x), sd = sd(x), n = length(x), na = sum(is.na(x))))
  b <- cbind(b["id"], setNames(as.data.frame(b$switch_trigger), c("ibm_mid", "ibm_sd_cell", "ibm_n", "n_na")))
  b <- merge(merge(b, ls[c("id", "eir")], by = "id"), setNames(tt, c("id", "twin")), by = "id")
  ok <- b$n_na == 0   # with one setting per EIR, the seed SD of each (an exact fit on log EIR); as switch-timing
  g <- suppressWarnings(glm(ibm_sd_cell^2 ~ log(eir), Gamma(link = "log"), b[ok, ]))
  b$ibm_sd <- sqrt(predict(g, b, type = "response")); b$ibm_sd[!ok] <- NA
  k <- qt(0.975, (median(b$ibm_n) - 1) * sum(ok) / length(coef(g))) * sqrt(1 + vmed(b$ibm_n))
  b$ibm_lo <- b$ibm_mid - k * b$ibm_sd; b$ibm_hi <- b$ibm_mid + k * b$ibm_sd
  b$inside <- ifelse(b$n_na == b$ibm_n, is.na(b$twin), !is.na(b$twin) & b$twin >= b$ibm_lo & b$twin <= b$ibm_hi)
  b$measure <- "trigger"; b$year <- NA; b$claim <- "switch-reequilibration"; b$scored <- TRUE
  by_year("switch-reequilibration", "long_switch", c("pfpr_210", "inc", "inc_05", "freq"), lin_eir$rel, lin_eir$share)
  p <- pts[["switch-reequilibration"]]; b[setdiff(names(p), names(b))] <- NA; pts[["switch-reequilibration"]] <- rbind(b[names(p)], p)
}
if (length(set_ids("step"))) by_year("step-inputs", "step", c("pfpr_210", "inc", "freq"), lin_eir$rel, lin_eir$share)
new_claims <- c(`season-profile` = "season", `season-spread` = "season", `fixation-equilibrium` = "long",
                `switch-reequilibration` = "long_switch", `step-inputs` = "step")

# non-malarial fevers: the same band tests at the fever settings (one per EIR x ft cell), each claim pooled over
# its measures. ref, drawn for reference only: the IBM median of the same setting with fevers off.
mk <- c("eir", "ft", "rdt_det", "microscopy_use", "rdt_nonadherence", "fitness")
nm <- merge(settings[settings$nmf & rep_ok, c("id", mk)], setNames(settings[!settings$nmf & rep_ok, c(mk, "id")], c(mk, "id_off")), by = mk)
off <- ibm[ibm$id %in% nm$id_off, ]
with_ref <- function(d, ref, keys) merge(d, setNames(aggregate(ref["value"], ref[keys], median), c(keys, "ref")), by = keys)
fv <- function(d, m, bins) { d <- d[d$bin %in% bins, ]; data.frame(d[keys], year = d$bin, value = d[[m]]) }
for (m in c(setdiff(unname(base), "pcr_all"), paste0("s_", c("S", "D", "A", "U", "T", "P")))) {
  d <- with_ref(score(fv(ibm_on, m, 0), fv(tw_on, m, 0), c("eir", "ft"), "rel", m %in% share_m), fv(off, m, 0), c("eir", "ft"))
  d$measure <- m; d$state <- if (startsWith(m, "s_")) sub("s_", "", m) else NA
  add("nmf-baseline", d, scored = !startsWith(m, "s_") | d$ibm_mid >= 0.01)
}
d <- with_ref(score(fv(ibm_on, "freq", 1:20), fv(tw_on, "freq", 1:20), c(keys, "year"), "share", TRUE), fv(off, "freq", 1:20), c("eir", "ft", "year"))
d$measure <- "freq"; add("nmf-spread", d)
d <- with_ref(score(slopes(ibm_on[ibm_on$bin >= 1, ]), slopes(tw_on[tw_on$bin >= 1, ]), keys, "slope"), slopes(off[off$bin >= 1, ]), c("eir", "ft"))
d$measure <- "slope"; d$year <- NA; add("nmf-spread", d[is.finite(d$ibm_mid), ])

## 3. pooled bias of the twin against the IBM median, over independent units ----
# Precision-weighted mean (weights 1 / SE^2, SE = sqrt(v) x smooth SD, v as for the band) with a 95% interval.
# Baseline claims: cells, in per cent of the IBM median; series: the settings at year 20 (the years of a run are
# correlated), in percentage points of the share; selection coefficient: settings, in logit per year.
BIAS_UNIT <- c(pct = "per cent of the IBM median", pp = "percentage points of the share", logit = "logit per year")
unit_txt <- c(pct = "%", pp = " percentage points", logit = " logit per year")
pool <- function(d, unit) {
  f <- switch(unit, pct = 100 / d$ibm_mid, pp = 100, logit = 1)
  b <- f * (d$twin - d$ibm_mid); w <- 1 / (f * sqrt(vmed(d$ibm_n)) * d$ibm_sd)^2; ok <- is.finite(w)
  m <- sum(w[ok] * b[ok]) / sum(w[ok]); s <- 1 / sqrt(sum(w[ok]))
  data.frame(bias = m, bias_lo = m - 1.96 * s, bias_hi = m + 1.96 * s, bias_unit = BIAS_UNIT[[unit]],
             n_below = sum(d$twin < d$ibm_mid), n_units = nrow(d), unit = unit)
}
series <- c("spread-deleted-share", "spread-deletion-only-cases", "nmf-spread", "switch-spread")
epi <- "epi-after-seeding"
per_setting <- c(series, "selection-coefficient", epi)  # claims whose units are settings, not cells
multi <- c(`baseline-states` = "state", `nmf-baseline` = "measure", `nmf-spread` = "measure",   # claims that pool several measures
           `severe-cases` = "measure", deaths = "measure", `switch-spread` = "measure", `epi-after-seeding` = "measure",
           setNames(rep("measure", length(new_claims)), names(new_claims)))
mlab <- c(pfpr_210 = "PfPR 2-10", pcr_210 = "PCR 2-10", prev_all = "all-age prevalence", inc = "clinical incidence",
          inc_05 = "under-5 incidence", eir_adult = "adult EIR", freq = "deleted share", slope = "selection coefficient",
          severe = "severe, all ages", severe_05 = "severe, under 5", deaths = "deaths, all ages", deaths_05 = "deaths, under 5",
          clin_mono = "deletion-only share of cases")
bias_of <- function(id) {
  d <- pts[[id]]
  if (is.null(d) || id %in% c("strain-cap", "switch-timing") || !any(d$scored)) return(NULL)
  d <- d[d$scored, ]
  if (id %in% c(series, names(burden), epi)) d <- d[is.na(d$year) | d$year == 20, ]
  if (id %in% names(new_claims)) d <- d[(is.na(d$year) | d$year == max(d$year, na.rm = TRUE)) & is.finite(d$twin), ]   # the last year
  if (!is.null(d$measure)) d <- d[!d$measure %in% "trigger", ]
  if (id %in% names(burden)) d$measure <- paste0(d$measure, ifelse(is.na(d$year), "", "@20"))   # before seeding, and year 20
  g <- if (id %in% names(multi)) split(d, d[[multi[[id]]]]) else list(d)
  g <- g[vapply(g, nrow, 0L) > 0]
  if (id %in% names(burden)) g <- g[order(grepl("@20$", names(g)), grepl("_05", names(g)))]   # before seeding, all ages first
  if (id == "switch-spread") g <- g[order(names(g) != "freq")]
  if (id == epi) g <- g[c("pfpr_210", "inc", "inc_05")]
  r <- do.call(rbind, lapply(g, function(x) pool(x, if (id == "selection-coefficient" || isTRUE(x$measure[1] == "slope")) "logit"
                                                   else if (id %in% names(new_claims)) (if (x$measure[1] %in% c("freq", "clin_mono")) "pp" else "pct")
                                                   else if (id %in% series) "pp" else "pct")))
  dp <- pmin(pmax(2, ceiling(-log10(r$bias_hi - r$bias_lo)), ceiling(-log10(abs(r$bias))) + 1), 5)   # decimals: two, or enough to read the interval and the bias
  est <- sprintf("%+.*f%s (%.*f to %.*f)", dp, r$bias, unit_txt[r$unit], dp, r$bias_lo, dp, r$bias_hi)
  below <- sprintf("below the IBM in %d of %d %s", r$n_below, r$n_units, if (id %in% per_setting) "settings" else "cells")
  if (nrow(r) == 1)
    return(data.frame(r[names(r) != "unit"], bias_cell = est,
                      bias_text = sprintf("%s%s; the twin is %s.", est, if (id %in% series) " at year 20" else "", below)))
  nm <- rownames(r); y20 <- grepl("@20$", nm); nm <- sub("@20$", "", nm)
  lab <- ifelse(nm %in% names(mlab), mlab[nm], ifelse(grepl("^s_", nm), sub("s_", "state ", nm), paste("state", nm)))
  if (id %in% names(burden)) { lab <- paste(lab, ifelse(y20, "at year 20", "before seeding"))
    below[y20] <- sub("cells$", "settings", below[y20]) }
  if (id %in% c("nmf-spread", "switch-spread", epi)) lab[!grepl("selection", lab)] <- paste(lab[!grepl("selection", lab)], "at year 20")
  data.frame(bias = NA_real_, bias_lo = NA_real_, bias_hi = NA_real_, bias_unit = NA_character_, n_below = NA_integer_,
             n_units = NA_integer_, bias_cell = "by measure, see claim",
             bias_text = paste0(paste(paste0(lab, ": ", est, ", ", below), collapse = "; "), "."))
}

## 4. measured value and status for every claim ----
where <- function(d) {
  p <- function(lab, x) ifelse(is.na(x), "", paste0(", ", trimws(paste(lab, x))))
  m <- d$measure; if (!is.null(m) && !is.null(d$state)) m[!is.na(d$state)] <- NA   # a state share is named by its state
  sub("^, ", "", paste0(p("", m), p("EIR", d$eir), p("ft", d$ft), p("", d$selection),
                        p("fitness", d$fitness), p("year", d$year), p("state", d$state)))
}
res <- lapply(claims, function(cl) {
  r <- data.frame(id = cl$id, group = cl$group, bank = bank_name, n_points = NA, n_outside = NA, share_outside = NA,
                  median_dev_pct = NA, max_dev_pct = NA, max_z = NA, measured = cl$measured %||% NA_character_, status = cl$status %||% NA_character_,
                  bias = NA_real_, bias_lo = NA_real_, bias_hi = NA_real_, bias_unit = NA_character_, n_below = NA_integer_,
                  n_units = NA_integer_, bias_cell = NA_character_, bias_text = NA_character_)
  d <- pts[[cl$id]]
  if (is.null(d) || !any(d$scored)) return(r)
  b <- bias_of(cl$id); r[names(b)] <- b
  d <- d[d$scored, ]
  dev <- 100 * (d$twin - d$ibm_mid) / abs(d$ibm_mid)
  z <- (d$twin - d$ibm_mid) / d$ibm_sd
  dev[!is.finite(dev)] <- NA; z[!is.finite(z)] <- NA      # a zero IBM median or spread has no relative departure
  w <- which.max(abs(z)); if (!length(w)) w <- 1
  r$n_points <- nrow(d); r$n_outside <- sum(!d$inside); r$share_outside <- r$n_outside / r$n_points
  r$median_dev_pct <- median(abs(dev), na.rm = TRUE); r$max_dev_pct <- dev[w]; r$max_z <- suppressWarnings(max(abs(z), na.rm = TRUE))
  r$measured <- sprintf("outside at %d of %d points (%.0f%%, up to %d allowed); largest departure %.1f IBM SD (%+.1f%% of the IBM median), at %s",
                        r$n_outside, r$n_points, 100 * r$share_outside, allowed(r$n_points, cl$max_outside), abs(z[w]), dev[w], where(d[w, ]))
  r$status <- if (r$n_outside <= allowed(r$n_points, cl$max_outside)) "pass" else "fail"
  r
})
res <- do.call(rbind, res); rownames(res) <- NULL
res <- res[!res$id %in% names(new_claims)[!new_claims %in% settings$set], ]   # the new sets' claims, once the bank has them
set_res <- function(id, measured, ok) { res$measured[res$id == id] <<- measured
  res$status[res$id == id] <<- if (ok) "pass" else "fail" }

# the fever spread claim holds for the yearly deleted shares and for the selection coefficients each
d <- pts[["nmf-spread"]]; d <- d[d$scored, ]; no <- tapply(!d$inside, d$measure, sum); np <- table(d$measure)
set_res("nmf-spread", sprintf("deleted share outside at %d of %d setting x year points (%.0f%%), selection coefficient at %d of %d settings (%.0f%%); %s",
                              no[["freq"]], np[["freq"]], 100 * no[["freq"]] / np[["freq"]], no[["slope"]], np[["slope"]],
                              100 * no[["slope"]] / np[["slope"]], sub("^[^;]*; ", "", res$measured[res$id == "nmf-spread"])),
        all(as.vector(no) <= allowed(as.vector(np), claims$`nmf-spread`$max_outside)))

# prevalence and clinical incidence after seeding hold for each measure
d <- pts[[epi]]; d <- d[d$scored, ]; ms <- c("pfpr_210", "inc", "inc_05")
no <- tapply(!d$inside, d$measure, sum)[ms]; np <- table(d$measure)[ms]
set_res(epi, sprintf("PfPR 2-10 outside at %d of %d setting x year points (%.0f%%), clinical incidence at %d of %d (%.0f%%), under-5 clinical incidence at %d of %d (%.0f%%); %s",
                     no[[1]], np[[1]], 100 * no[[1]] / np[[1]], no[[2]], np[[2]], 100 * no[[2]] / np[[2]], no[[3]], np[[3]],
                     100 * no[[3]] / np[[3]], sub("^[^;]*; ", "", res$measured[res$id == epi])),
        all(as.vector(no) <= allowed(as.vector(np), claims[[epi]]$max_outside)))

# severe cases and deaths hold before seeding and after it each
for (id in names(burden)) {
  d <- pts[[id]]; d <- d[d$scored, ]; aft <- !is.na(d$year); no <- c(sum(!d$inside[!aft]), sum(!d$inside[aft])); np <- c(sum(!aft), sum(aft))
  set_res(id, sprintf("before seeding outside at %d of %d measure x EIR x ft cells (%.0f%%), after at %d of %d measure x setting x year points (%.0f%%); %s",
                      no[1], np[1], 100 * no[1] / np[1], no[2], np[2], 100 * no[2] / np[2], sub("^[^;]*; ", "", res$measured[res$id == id])),
          all(no <= allowed(np, claims[[id]]$max_outside)))
}

# the switch: trigger years against the band by EIR, and the spread at the switch settings by measure
d <- pts[["switch-timing"]]; e <- d[!duplicated(d$eir), ]
yr <- function(x) ifelse(is.na(x), "none", sprintf("%.2f", x))
txt <- ifelse(e$n_na == e$ibm_n, sprintf("EIR %g: neither triggers within the run (twin %s)", e$eir, yr(e$twin)),
              sprintf("EIR %g: %s against an IBM median of %.2f (band %.2f to %.2f)", e$eir, yr(e$twin), e$ibm_mid, e$ibm_lo, e$ibm_hi))
set_res("switch-timing", sprintf("inside the band at %d of %d settings; trigger year, twin: %s. A seed's trigger is the same at every delay.",
                                 sum(d$inside), nrow(d), paste(txt, collapse = "; ")), sum(!d$inside) <= allowed(nrow(d), claims$`switch-timing`$max_outside))
tb <- e[e$n_na == 0, ]
res[res$id == "switch-timing", c("bias_cell", "bias_text")] <- c(paste(sprintf("%+.2f y", tb$twin - tb$ibm_mid), collapse = ", "),
  paste0("twin minus the IBM median: ", paste(sprintf("%+.2f years at EIR %g", tb$twin - tb$ibm_mid, tb$eir), collapse = ", "), "."))
d <- pts[["switch-spread"]]; d <- d[d$scored, ]; no <- tapply(!d$inside, d$measure, sum); np <- table(d$measure)
set_res("switch-spread", sprintf("deleted share outside at %d of %d setting x year points (%.0f%%), deletion-only share of cases at %d of %d (%.0f%%); %s",
                                 no[["freq"]], np[["freq"]], 100 * no[["freq"]] / np[["freq"]], no[["clin_mono"]], np[["clin_mono"]],
                                 100 * no[["clin_mono"]] / np[["clin_mono"]], sub("^[^;]*; ", "", res$measured[res$id == "switch-spread"])),
        all(as.vector(no) <= allowed(as.vector(np), claims$`switch-spread`$max_outside)))

# the new sets' claims hold for each of their measures
lab_m <- c(pfpr_210 = "PfPR 2-10", inc = "clinical incidence", inc_05 = "under-5 clinical incidence", eir_adult = "adult EIR",
           freq = "deleted share", slope = "selection coefficient", trigger = "trigger year")
for (id in intersect(names(new_claims), res$id)) {
  d <- pts[[id]]; d <- d[d$scored, ]; ms <- unique(d$measure)
  no <- tapply(!d$inside, d$measure, sum, na.rm = TRUE)[ms]; np <- table(d$measure)[ms]
  set_res(id, paste0(paste(sprintf("%s outside at %d of %d (%.0f%%)", lab_m[ms], no, np, 100 * no / np), collapse = ", "), "; ",
                     sub("^[^;]*; ", "", res$measured[res$id == id])), all(as.vector(no) <= allowed(as.vector(np), claims[[id]]$max_outside)))
}

# checks on the twin itself, from 03_twin.R
neutral <- chk$neutral; neutral_f <- chk$neutral_f; cap <- chk$cap
cons <- max(sapply(neutral, `[[`, "cons"))
set_res("conservation", sprintf("largest departure of the population total from 1 is %.1e", cons), cons <= claims$conservation$tol)
flat <- sapply(neutral, `[[`, "flat"); fl <- max(flat)
set_res("flat-start", sprintf("largest drift from the day-1 value is %.1e over 20 years", fl), fl <= claims$`flat-start`$tol)
nd <- max(sapply(neutral, `[[`, "neutral"), neutral_f$drift); nw <- neutral_f[which.max(neutral_f$drift), ]
set_res("neutrality", sprintf("largest drift of the deleted share from its start is %.1e over 20 years (start %g, EIR %g, fevers %s: %.1e)",
                              nd, nw$f0, nw$eir, if (nw$nmf) "on" else "off", nw$drift), nd <= claims$neutrality$tol)
ref <- cap[cap$K == K_ref, c("eir", "twin")]; names(ref)[2] <- "ref"
cap <- merge(cap, ref, by = "eir"); cap$rel <- (cap$twin - cap$ref) / cap$ref
k_now <- cap[cap$K == K, ]
# fevers on (reported, not scored): K against K_ref under strong selection
cn <- chk$cap_nmf; cn <- merge(cn, setNames(cn[cn$K == K_ref, c("eir", "twin")], c("eir", "ref")), by = "eir"); cn$rel <- (cn$twin - cn$ref) / cn$ref
cn_now <- cn[cn$K == K, ]; cn_now <- cn_now[order(cn_now$eir), ]
set_res("strain-cap", sprintf("at K = %d the selection coefficient is within %.2f%% of its K = %d value (largest, at EIR %g); K = 5 within %.1f%%. With fevers on (reported, not scored): %s at EIR %s",
                              K, 100 * max(abs(k_now$rel)), K_ref, k_now$eir[which.max(abs(k_now$rel))],
                              100 * max(abs(cap$rel[cap$K == 5])), paste(sprintf("%+.2f%%", 100 * cn_now$rel), collapse = ", "),
                              paste(cn_now$eir, collapse = ", ")), max(abs(k_now$rel)) <= claims$`strain-cap`$tol)
secs <- sapply(neutral, `[[`, "secs")
set_res("run-time", sprintf("%.1f s per 20-year run (range %.1f to %.1f s) at K = %d, 132 age groups x 5 heterogeneity classes, one core",
                            median(secs), min(secs), max(secs), K), median(secs) <= claims$`run-time`$tol)
pts[["strain-cap"]] <- rbind(data.frame(claim = "strain-cap", eir = cap$eir, K = cap$K, measure = "fevers off", twin = cap$twin,
                                             ref = cap$ref, scored = cap$K == K),
                                  data.frame(claim = "strain-cap", eir = cn$eir, K = cn$K, measure = "fevers on", twin = cn$twin,
                                             ref = cn$ref, scored = FALSE))

## 5. save ----
cols <- c("claim", "id", "eir", "ft", "selection", "fitness", "year", "state", "measure", "K", "ibm_mid", "ibm_lo", "ibm_hi",
          "ibm_sd", "ibm_sd_cell", "ibm_n", "twin", "ref", "inside", "scored")
cols <- c(cols, intersect(c("season", "month"), unique(unlist(lapply(pts, names)))))   # the seasonal profile's, when scored
pts <- do.call(rbind, lapply(pts, function(d) { d[setdiff(cols, names(d))] <- NA; d[cols] }))
write.csv(pts, file.path(dir, paste0(stem, "points.csv")), row.names = FALSE)
write.csv(res, file.path(dir, paste0(stem, "results.csv")), row.names = FALSE)
print(res[c("id", "n_points", "n_outside", "status", "bias", "bias_unit", "n_below", "n_units")], row.names = FALSE)
print(do.call(rbind, fits), row.names = FALSE)         # the smooth-SD fits: independent units, coefficients, df, mean k

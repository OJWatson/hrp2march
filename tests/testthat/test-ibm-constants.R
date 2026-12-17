test_that("ibm_defaults() lists every constant once, with hrp2malaRia's name for each", {
  p <- ibm_defaults()
  expect_false(anyDuplicated(names(p)) > 0)
  expect_setequal(names(hrp2march:::ibm_names), names(p))
  expect_equal(p$cT, 0.322 * p$cD)
  expect_equal(p$d_A, 200 - p$d_D)
})

test_that("a constant can be changed by our name, hrp2malaRia's name, or with dots as underscores", {
  # the constants alone, without solving a start state
  by_us <- hrp2march:::ibm_constants(list(d_T = 6, kD = 0.5))
  by_ibm <- hrp2march:::ibm_constants(list(d.T = 6, k.D = 0.5))
  expect_identical(by_us, by_ibm)
  expect_equal(by_us$d_T, 6)
  expect_equal(by_us[setdiff(names(by_us), c("d_T", "kD"))], ibm_defaults()[setdiff(names(by_us), c("d_T", "kD"))])

  # a dotted name that is not hrp2malaRia's reads as underscores
  expect_identical(hrp2march:::ibm_constants(list(d.VA = 9000)), hrp2march:::ibm_constants(list(d_VA = 9000)))

  # cT and d_A follow cD and d_D unless given, as in hrp2malaRia
  expect_equal(hrp2march:::ibm_constants(list(c.D = 0.1))$cT, 0.322 * 0.1)
  expect_equal(hrp2march:::ibm_constants(list(cD = 0.1, cT = 0.02))$cT, 0.02)
  expect_equal(hrp2march:::ibm_constants(list(d_D = 7))$d_A, 193)

  # the change reaches the model inputs: T's daily chance of leaving
  a <- small_pars(d_T = 6); b <- small_pars(d.T = 6)
  expect_identical(a, b)
  expect_equal(a$cTT, exp(-1 / 6))
  expect_equal(small_pars()$cTT, exp(-1 / 5))
})

test_that("unknown, unnamed, repeated or non-numeric constants are rejected", {
  expect_error(hrp2march_parameters(d_X = 1, n_age = 12, n_het = 2, K = 3), "d_X")
  expect_error(hrp2march:::ibm_constants(list(6)), "named")
  expect_error(hrp2march:::ibm_constants(list(d_T = 6, 7)), "named")
  expect_error(hrp2march_parameters(d_T = 6, d.T = 7), "more than once")
  expect_error(hrp2march_parameters(d_T = "6"), "single finite")
  expect_error(hrp2march_parameters(uV = 0.5), "refractory")
  expect_error(hrp2march_parameters(d_E = 1), "at least 2")
})

test_that("hrp2march_run() builds pars from ... when pars is left out, and refuses both", {
  p <- small_pars(EIR = 5)
  expect_identical(hrp2march_run(days = 20, EIR = 5, n_age = 12, n_het = 2, K = 3), hrp2march_run(p, days = 20))
  expect_error(hrp2march_run(p, days = 20, EIR = 5), "not both")
  expect_error(hrp2march_run(20, EIR = 5), "name days")
})

test_that("longer refractory periods grow the look-backs and keep the start state at equilibrium", {
  d <- small_pars(EIR = 20, init_freq = 0)
  l <- small_pars(EIR = 20, init_freq = 0, uV = 14.5, uC = 8.3)
  expect_equal(c(d$n_pad, d$n_look), c(11, 12))
  expect_equal(c(l$n_pad, l$n_look), c(14, 15))
  expect_equal(l$n_cb, l$n_pad + l$n_nb + 1)

  # with nothing selected, a run stays at its start, which equilibrium.R solves apart from the model's look-backs: over
  # 3 years both drift by about 1e-8 (relative); a start solved for other refractory periods drifts by 1e-3 to 1e-2
  for (p in list(d, l)) {
    o <- hrp2march_run(p, days = 3 * 365, every = 5)$out
    expect_lt(max_rel_change(o$prev_all), 1e-6)
    expect_lt(max_rel_change(o$inc_all), 1e-6)
    expect_lt(max_rel_change(o$sev_all), 1e-6)
  }
})

test_that("nmf_ft_da = FALSE tests every fever in D and A, which only matters with fevers on", {

  # without fevers the switch changes nothing
  p1 <- hrp2march_parameters(EIR = 5, n_age = 40, n_het = 3, K = 5, ft = 0.1)
  p0 <- hrp2march_parameters(EIR = 5, n_age = 40, n_het = 3, K = 5, ft = 0.1, nmf_ft_da = FALSE)
  expect_identical(hrp2march_run(p1, 365)$out, hrp2march_run(p0, 365)$out)

  # with fevers at low ft, testing every D and A fever selects for deletions faster
  p1 <- hrp2march_parameters(EIR = 5, n_age = 40, n_het = 3, K = 5, ft = 0.1, nmf = TRUE, rdt_det = 0)
  p0 <- hrp2march_parameters(EIR = 5, n_age = 40, n_het = 3, K = 5, ft = 0.1, nmf = TRUE, rdt_det = 0, nmf_ft_da = FALSE)
  f1 <- tail(hrp2march_run(p1, 5 * 365)$out$freq_strain, 1)
  f0 <- tail(hrp2march_run(p0, 5 * 365)$out$freq_strain, 1)
  expect_gt(f0, f1)
})

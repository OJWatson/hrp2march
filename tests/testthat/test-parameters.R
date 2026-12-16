test_that("parameters build a grid, weights and a start state holding the whole population", {
  p <- small_pars()
  expect_equal(p$n_nb, 12)                      # a daily group for each of the first 12 days of life
  expect_equal(p$n_age, 12 + 12)
  expect_equal(p$n_het, 2)
  expect_length(p$r_age, p$n_age)
  expect_equal(dim(p$wb), c(p$n_age, p$n_het))
  expect_equal(sum(p$het_wt), 1)
  expect_equal(sum(p$S0) + sum(p$P0) + sum(p$a0) + sum(p$b0_), 1, tolerance = 1e-12)
  # every model parameter is supplied
  expect_true(all(attr(hrp2march_generator, "parameters")$name %in% names(p)))
})

test_that("the grid grows with n_age, and K sets the strain levels", {
  big <- hrp2march_parameters(n_age = 20, n_het = 3, K = 4)
  expect_equal(big$n_age, 12 + 20)
  expect_equal(big$n_het, 3)
  expect_equal(big$n_lev, 4)
  expect_equal(big$nn, 1:4)
})

test_that("scalar inputs become a single knot, vectors one value per knot", {
  p <- small_pars()
  expect_equal(p$tt, c(0, 1))
  expect_equal(p$ft_v, c(0.4, 0.4))
  expect_equal(p$sw_on, 0L)
  q <- small_pars(tt = c(0, 365), ft = c(0.4, 0.6), rdt_det = c(1, 0.5))
  expect_equal(q$tt, c(0, 365))
  expect_equal(q$ft_v, c(0.4, 0.6))
  expect_equal(q$rdt_v, c(1, 0.5))
  expect_equal(q$mic_v, c(0, 0))
  expect_equal(small_pars(rdt_det = 0, switch_threshold = 0.05, switch_delay = 2)$sw_del, 730)
  expect_equal(small_pars(rdt_det = 0, switch_threshold = 0.05)$sw_on, 1L)
})

test_that("the parameters follow hrp2malaRia 0.2.3", {
  p <- small_pars()
  expect_equal(p$n_res, 12 + 10 + 12 - 1)          # strains drawn from the reservoir d.gam + delay.mos + d.E days back
  expect_true(all(p$ps_res < 1 & p$ps_res > 0.99))  # the recently dead count for nothing in the reservoir
  expect_null(p$i_mix); expect_null(p$pd_A); expect_null(p$w_u5c)
})

test_that("bad input is rejected", {
  expect_error(hrp2march_parameters(K = 2))
  expect_error(hrp2march_parameters(tail_r = c(1, 2)))              # one value or one for each of 4 states
  expect_error(hrp2march_parameters(tail_r = -1))
  expect_error(hrp2march_parameters(tt = c(1, 10)))                 # knots start at 0
  expect_error(hrp2march_parameters(tt = c(0, 10, 5), ft = c(0.4, 0.5, 0.6)))   # and increase
  expect_error(hrp2march_parameters(tt = c(0, 10), ft = c(0.4, 0.5, 0.6)))      # one value per knot
  expect_error(hrp2march_parameters(season = rep(1, 12)))           # a profile has 365 days
})

test_that("a seasonal profile has 365 days, mean 1 and a floor", {
  s <- seasonality_profile(c(1, 0.3, 0.04, 0.006, 0.012, -0.03, -0.03))
  expect_length(s, 365)
  expect_equal(mean(s), 1)
  expect_gt(min(s), 0.001)
  expect_equal(seasonality_profile(c(1, rep(0, 6))), rep(1, 365))
  # Haut-Katanga's terms dip below zero for part of the year, so the profile holds its floor
  hk <- seasonality_profile(c(0.2854, 0.3200, 0.0413, 0.0058, 0.0118, -0.0318, -0.0276))
  expect_equal(min(hk), 0.001)
  expect_gt(max(hk) / min(hk), 100)
})

test_that("the p1 lookup agrees with the exact chance, and is exact for one or two strains", {
  g <- expand.grid(n = c(3, 4, 5, 8, 20, 100, 200), f = c(0.05, 0.2, 0.5, 0.8, 0.95))
  d <- g$n * g$f
  expect_lt(max(abs(p1_closure(g$n, d) - hrp2march:::p1_exact(g$n, d))), 1e-3)
  expect_equal(suppressWarnings(p1_closure(c(1, 2, 2, 2), c(0, 0, 0.4, 1))), c(1, 0, 0.4, 1))
})

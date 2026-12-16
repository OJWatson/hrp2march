ss <- c(0.2854, 0.3200, 0.0413, 0.0058, 0.0118, -0.0318, -0.0276)

test_that("seasonality off equals no seasonality", {
  expect_identical(run_small(100, season = rep(1, 365)), run_small(100))
  expect_identical(run_small(100, season = NULL), run_small(100))
})

test_that("a seasonal run cycles with a yearly period after a burn-in", {
  o <- run_small(6 * 365, season = seasonality_profile(ss), burn_years = 1)
  yr <- matrix(o$inc_all, nrow = 365)
  expect_gt(max(yr[, 6]) / min(yr[, 6]), 5)                      # a strong yearly swing
  expect_gt(cor(yr[, 5], yr[, 6]), 0.999)                        # the same cycle each year
  expect_lt(max(abs(yr[, 6] / yr[, 5] - 1)), 0.03)               # still settling slowly towards it
  # without seasonality the same run is flat
  flat <- run_small(6 * 365, burn_years = 1)
  expect_lt(max_rel_change(flat$inc_all), 1e-6)
})

test_that("the day of the year the run starts on repeats every 365 days", {
  base <- run_small(60, season = seasonality_profile(ss))
  expect_identical(run_small(60, season = seasonality_profile(ss), season_t0 = 365), base)
  expect_false(isTRUE(all.equal(run_small(60, season = seasonality_profile(ss), season_t0 = 180)$eir_yr, base$eir_yr)))
})

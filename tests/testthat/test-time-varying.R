test_that("a constant time series equals the scalar", {
  scalar <- run_small(200, rdt_det = 0)
  series <- run_small(200, rdt_det = 0, tt = c(0, 50, 120), ft = rep(0.4, 3), rdt_nonadherence = rep(0, 3))
  expect_identical(series, scalar)
})

test_that("a value holds from the day after its knot", {
  const <- run_small(200, rdt_det = 0)
  step <- run_small(200, rdt_det = 0, tt = c(0, 100), ft = c(0.4, 0.8))
  # deaths depend on ft in the day itself, so the step shows from day 101, not before
  expect_identical(step[1:100, ], const[1:100, ])
  expect_false(isTRUE(all.equal(step$dth_all[101], const$dth_all[101])))
  expect_lt(step$dth_all[101], const$dth_all[101])
})

test_that("a step equals stopping and restarting from the saved state with the new value", {
  const <- small_pars(rdt_det = 0)
  first <- hrp2march_run(const, 100)
  later <- const; later$ft_v[] <- 0.8
  restart <- hrp2march_run(later, 100, state = first$state)
  step <- run_small(200, rdt_det = 0, tt = c(0, 100), ft = c(0.4, 0.8))
  expect_equal(restart$out[, -1], step[101:200, -1], ignore_attr = TRUE, tolerance = 1e-12)
})

test_that("a step in the diagnostics steps the selection", {
  # selection against deleted strains until microscopy takes over at day 365
  sel <- run_small(3 * 365, rdt_det = 0)
  step <- run_small(3 * 365, rdt_det = 0, tt = c(0, 365), microscopy_use = c(0, 1))
  expect_identical(step$freq_strain[1:365], sel$freq_strain[1:365])
  gain <- function(o, from, to) o$freq_strain[to] - o$freq_strain[from]
  expect_gt(gain(sel, 365, 3 * 365), 0.01)
  expect_lt(abs(gain(step, 2 * 365, 3 * 365)), 0.1 * gain(sel, 2 * 365, 3 * 365))   # selection has stopped
  expect_gt(sel$freq_strain[3 * 365], step$freq_strain[3 * 365])
})

test_that("the threshold switch triggers when the window share passes the threshold", {
  thr <- 0.03; delay <- 0.5
  o <- run_small(3 * 365, rdt_det = 0, switch_threshold = thr, switch_delay = delay)
  trig <- o$trig[nrow(o)]
  expect_gt(trig, 366)                                  # the window starts below the threshold, which it passes later
  expect_gt(o$mono_win[trig], thr)
  expect_true(all(o$mono_win[366:(trig - 1)] <= thr))   # and the first day with a full window above it is the one
  expect_true(all(o$trig[seq_len(trig - 1)] == 0))
  expect_true(all(o$trig[trig:nrow(o)] == trig))
  # microscopy use becomes switch_microscopy_use delay years later, the trigger day included
  expect_equal(which(o$mic_use > 0)[1], trig + round(365 * delay))
  expect_true(all(o$mic_use[o$mic_use > 0] == 1))
  expect_true(all(o$mic_use[seq_len(trig + round(365 * delay) - 1)] == 0))
})

test_that("the switch cannot trigger before the window holds a year, and an unreached threshold does nothing", {
  early <- run_small(400, rdt_det = 0, init_freq = 0.3, switch_threshold = 0.05, switch_delay = 0)
  expect_equal(early$trig[nrow(early)], 366)
  expect_true(all(early$mic_use[1:365] == 0))
  never <- run_small(3 * 365, rdt_det = 0, switch_threshold = 0.99, switch_delay = 0)
  expect_identical(never, run_small(3 * 365, rdt_det = 0))
  expect_true(all(never$trig == 0))
})

test_that("a switch equals a step of microscopy use on the switch day, and slows selection", {
  delay <- 0.5
  sw <- run_small(3 * 365, rdt_det = 0, switch_threshold = 0.03, switch_delay = delay)
  day <- sw$trig[nrow(sw)] + round(365 * delay)        # first day microscopy is in force
  step <- run_small(3 * 365, rdt_det = 0, tt = c(0, day - 1), microscopy_use = c(0, 1))
  cols <- setdiff(names(sw), c("trig", "mono_win"))
  expect_equal(step[cols], sw[cols], tolerance = 1e-12)
  expect_lt(sw$freq_strain[3 * 365], run_small(3 * 365, rdt_det = 0)$freq_strain[3 * 365])
})

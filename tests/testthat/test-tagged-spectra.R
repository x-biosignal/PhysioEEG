test_that("EEG spectral measures use the selected sampling rate and preserve units", {
  t <- (0:999) / 125
  y <- cbind(sin(2*pi*10*t), cos(2*pi*10*t + 0.2*t))
  pe <- PhysioExperiment(assays = list(raw = y, slow = y), samplingRate = 250)
  pe <- PhysioExperiment::setAssaySamplingRate(pe, "slow", 125)
  ref <- PhysioExperiment(assays = list(raw = y), samplingRate = 125)
  power <- function(x, assay) {
    S4Vectors::metadata(eegQEEG(x, window_sec = 1, assay_name = assay))$qeeg
  }
  expect_equal(power(pe, "slow")$absolute_power, power(ref, "raw")$absolute_power)
  expect_gt(power(pe, "slow")$relative_power[1, "alpha"], 0.99)
  small <- PhysioExperiment(assays = list(raw = y * 1e-10), samplingRate = 125)
  expect_equal(eegWPLI(pe, assay_name = "slow"), eegWPLI(ref))
  expect_equal(eegWPLI(small), eegWPLI(ref), tolerance = 1e-10)
})

test_that("zero phase is stable under a gain change and invalid bands fail", {
  s <- rep(sin(2 * pi * 10 * (0:99) / 100), 10)
  pe <- PhysioExperiment(assays = list(raw = cbind(s, 3 * s)), samplingRate = 100)
  z <- eegWPLI(pe, window_sec = 1, overlap = 0)
  expect_equal(z$wpli, 0)
  expect_equal(z$wpli_debiased, 0)
  expect_error(eegQEEG(pe, list(bad = c(13, 8))), "bounds")
  expect_error(eegQEEG(pe, list(bad = c(NA_real_, 8))), "bounds")
})

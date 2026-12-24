test_that("ERP windows and baseline outputs retain only in-window samples", {
  a <- array(5, c(251, 1, 2))
  a[63, , ] <- 105   # 248 ms, outside the requested window
  a[64, , ] <- c(13, 17)
  x <- PhysioExperiment(assays = list(raw = a), samplingRate = 250)
  y <- eegERPbaseline(x, c(0, 20))
  expect_identical(SummarizedExperiment::assay(y, "raw"), a)
  expect_equal(SummarizedExperiment::assay(y, "baseline_corrected"), a - 5)
  expect_equal(S4Vectors::metadata(y)$baseline_corrected, a - 5)
  z <- eegERPmeasure(y, c(250, 270), assay_name = "baseline_corrected")
  expect_equal(z$amplitude, 10)
  expect_equal(z$latency_ms, 252)
  expect_equal(eegERPdetect(y, "P300")$latency_ms, 252)
  expect_equal(eegERPlatency(y, c(250, 270), assay_name = "baseline_corrected")$latency_ms, 252)
  diff <- eegERPdifference(y, y)
  expect_equal(SummarizedExperiment::assay(diff, "difference"), a * 0)
  expect_error(eegERPmeasure(y, c(249, 251)), "no samples")
  expect_error(eegERPmeasure(y, c(280, 250)), "ordered")
  expect_error(eegERPmeasure(y, c(-20, -1)), "no samples")
})

test_that("ERP measurement handles missing values explicitly and keeps exact limits", {
  a <- array(0, c(301, 1, 1))
  a[1:3, 1, 1] <- NA_real_
  a[301, 1, 1] <- 10
  x <- PhysioExperiment(assays = list(raw = a), samplingRate = 1000)
  expect_error(eegERPmeasure(x, c(0, 5)), "non-finite")
  expect_error(eegERPbaseline(x, c(0, 2)), "finite baseline")
  expect_equal(eegERPmeasure(x, c(250, 300))$amplitude, 10)
  expect_equal(eegERPmeasure(x, c(250, 300))$latency_ms, 300)
})

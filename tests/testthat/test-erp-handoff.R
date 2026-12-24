test_that("eegERPmeasure selects the latest epochs and respects explicit assays and times", {
  raw <- matrix(50, 800, 1)
  raw[31L, ] <- 200
  filtered <- matrix(3, 800, 1)
  filtered[c(281L, 531L), ] <- c(9, 13)
  x <- PhysioExperiment(assays = list(raw = raw, filtered = filtered), samplingRate = 250)
  # The requested start rounds to -100 ms at 250 Hz. The two baseline-
  # corrected responses at +120 ms are 6 and 10, hence an average of 8.
  y <- eegEpoch(x, data.frame(onset_sec = c(1, 2)), limits = c(-0.101, 0.3),
                baseline = c(-0.1, 0), assay_name = "filtered", output_assay = "cue")
  win <- c(115, 125)
  p <- eegERPmeasure(y, win)
  expect_equal(p$amplitude, 8)
  expect_equal(p$latency_ms, 120)
  expect_equal(eegERPmeasure(y, win, assay_name = "cue"), p)
  expect_equal(eegERPmeasure(y, c(215, 225), epoch_start = 0)$latency_ms, 220)
  expect_equal(eegERPmeasure(y, win, assay_name = "raw")$amplitude, 200)
  expect_equal(eegERPmeasure(y, win, assay_name = "filtered")$amplitude, 3)
  expect_equal(eegERPmeasure(x, win)$amplitude, 200)
  expect_error(eegERPmeasure(y, win, assay_name = "typo"), "assay_name")
  expect_error(eegEpoch(x, 251L, output_assay = "raw"), "distinct metadata")
})

test_that("legacy epoch metadata is recognized and stale epochs never fall back to raw", {
  x <- PhysioExperiment(assays = list(raw = matrix(1:1000, 500, 2)), samplingRate = 100)
  y <- eegEpoch(x, 201L, limits = c(-0.1, 0.3), baseline = NULL)
  expect_equal(eegERPmeasure(y, c(0, 0))$amplitude, c(201, 701))
  md <- S4Vectors::metadata(y)
  md$epoch_events[c("output_assay", "sampling_rate", "channel_labels")] <- NULL
  S4Vectors::metadata(y) <- md
  expect_equal(eegERPmeasure(y, c(0, 0))$amplitude, c(201, 701))
  md$epoched <- NULL
  S4Vectors::metadata(y) <- md
  expect_error(eegERPmeasure(y, c(0, 0)), "inconsistent epoch")
  expect_equal(eegERPmeasure(y, c(0, 0), assay_name = "raw")$amplitude, c(1, 501))
})

test_that("eegQEEG integrates Welch density in squared input units", {
  sr <- 128
  t <- (0:1023) / sr
  x <- cbind(tone = 2 * cos(2 * pi * 10 * t), dc = 1.5, nyquist = (-1)^(0:1023),
             varying = (1 + t) * sin(2 * pi * 19.2 * t))
  pe <- PhysioExperiment(assays = list(raw = x), samplingRate = sr)

  # Parseval's identity gives the full-band reference directly in time.
  for (n in c(128L, 129L, 256L, 512L)) {
    w <- sin(pi * (0:(n - 1L)) / (n - 1L))^2
    starts <- seq(1, nrow(x) - n + 1L, by = ceiling(n / 2))
    expected <- rowMeans(vapply(starts, function(i) {
      colSums((x[i:(i + n - 1L), ] * w)^2) / sum(w^2)
    }, numeric(ncol(x))))
    out <- eegQEEG(pe, bands = list(full = c(0, sr / 2)), window_sec = n / sr)
    observed <- S4Vectors::metadata(out)$qeeg$absolute_power
    expect_equal(as.numeric(observed), unname(expected), tolerance = 1e-12)
  }
})

test_that("eegQEEG counts a shared bin once and normalizes small signals", {
  sr <- 128
  k <- 0:127
  tone <- cos(2 * pi * 8 * k / sr)
  x <- cbind(tone, small = tone * 1e-10, silent = 0)
  pe <- PhysioExperiment(assays = list(raw = x), samplingRate = sr)
  bands <- list(high = c(8, 64), low = c(0, 8))
  out <- eegQEEG(pe, bands = bands, window_sec = 1)
  power <- S4Vectors::metadata(out)$qeeg

  # Direct sine/cosine projection below 8 Hz, independent of the FFT helper.
  w <- sin(pi * k / (sr - 1))^2
  low <- sum(w * tone)^2
  for (f in 1:7) {
    angle <- 2 * pi * f * k / sr
    low <- low + 2 * (sum(w * tone * cos(angle))^2 + sum(w * tone * sin(angle))^2)
  }
  low <- low / (sr * sum(w^2))
  total <- sum((w * tone)^2) / sum(w^2)
  expect_equal(power$absolute_power[1, ], c(high = total - low, low = low),
               tolerance = 1e-12)
  expect_equal(power$relative_power[2, ], power$relative_power[1, ], tolerance = 1e-12)
  expect_equal(power$relative_power[3, ], c(high = 0, low = 0))
  # A recording shorter than the requested window uses one complete segment.
  short <- eegQEEG(pe, bands = bands, window_sec = 2)
  expect_equal(S4Vectors::metadata(short)$qeeg$absolute_power, power$absolute_power)
  expect_error(eegQEEG(pe, window_sec = 2 / sr), "four samples")
})

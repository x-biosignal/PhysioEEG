test_that("eegMultitaper matches direct Slepian projections on even and odd grids", {
  sr <- 128
  for (n in c(32L, 33L)) {
    k <- 0:(n - 1L)
    x <- cbind(tone = 2 * cos(2 * pi * 10 * k / sr), dc = 1.5, alternating = (-1)^k)
    pe <- PhysioExperiment(assays = list(raw = x), samplingRate = sr)
    md <- S4Vectors::metadata(eegMultitaper(pe, bandwidth = 2.5, n_tapers = 3))

    # Solve the original band-concentration problem instead of the
    # tridiagonal recurrence. Project onto both signs of every frequency.
    lag <- outer(k, k, "-")
    w <- 2.5 / n
    kernel <- matrix(2 * w, n, n)
    d <- lag[lag != 0]
    kernel[lag != 0] <- sin(2 * pi * w * d) / (pi * d)
    tapers <- eigen(kernel, symmetric = TRUE)$vectors[, 1:3]
    basis <- exp(-2i * pi * outer(k, k) / n)
    psd <- 0
    for (j in 1:3) {
      psd <- psd + Mod(basis %*% (x * tapers[, j]))^2 / (3 * sr)
    }
    expected <- rowsum(psd, pmin(k, n - k))
    expect_equal(md$multitaper$frequencies, (0:floor(n / 2)) * sr / n)
    expect_equal(md$multitaper_psd, unname(expected), tolerance = 1e-10)
    power <- colSums(x^2 * rowMeans(tapers^2))
    expect_equal(colSums(md$multitaper_psd) * sr / n, unname(power), tolerance = 1e-10)
  }
})

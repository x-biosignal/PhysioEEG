# Quantitative EEG (QEEG) Analysis

Computes absolute and relative spectral band powers for each channel
using Welch's method (windowed FFT averaging). Absolute power is the
integral of the one-sided power spectral density, in squared input
units. Relative power divides each band by the sum over the requested
bands per channel. A channel with zero total band power has zero
relative powers.

## Usage

``` r
eegQEEG(
  x,
  bands = NULL,
  window_sec = 2,
  overlap = 0.5,
  assay_name = NULL,
  output_assay = "qeeg"
)
```

## Arguments

- x:

  A PhysioExperiment object with EEG data.

- bands:

  Named list of frequency bands. Each element is a numeric vector of
  length 2 specifying the lower and upper frequency in Hz. Defaults to
  standard EEG bands: delta (1-4), theta (4-8), alpha (8-13), beta
  (13-30), gamma (30-50). Limits are inclusive, except that a bin shared
  by adjacent bands belongs to the band starting at that frequency.
  Intentionally overlapping intervals can count the same bins more than
  once.

- window_sec:

  Window length in seconds for Welch's method (default: 2). Capped at
  the recording length. At least four samples are required.

- overlap:

  Overlap fraction between windows, 0 to 1 (default: 0.5). At half
  overlap, odd windows share the rounded-down number of samples.

- assay_name:

  Name of the input assay. If `NULL`, the default assay is used. Its
  sampling rate tag takes precedence over the main rate.

- output_assay:

  Reserved for compatibility. Results are stored in metadata.

## Value

Modified PhysioExperiment with `metadata(x)$qeeg` containing
channels-by-bands matrices `absolute_power` and `relative_power`,
`bands`, `band_names`, the requested `window_sec` and `overlap`.

## References

Nuwer, M. R., et al. (1999). IFCN standards for digital recording of
clinical EEG. Electroencephalography and Clinical Neurophysiology,
106(3), 259-261.

Thatcher, R. W. (2010). Validity and reliability of quantitative
electroencephalography. Journal of Neurotherapy, 14(2), 122-152.

## See also

[`eegSpikeDetect()`](https://x-biosignal.github.io/PhysioEEG/reference/eegSpikeDetect.md),
[`eegAsymmetry()`](https://x-biosignal.github.io/PhysioEEG/reference/eegAsymmetry.md),
[`eegSlowing()`](https://x-biosignal.github.io/PhysioEEG/reference/eegSlowing.md),
[`eegPlotSpectrogram()`](https://x-biosignal.github.io/PhysioEEG/reference/eegPlotSpectrogram.md)

## Examples

``` r
pe <- make_eeg(n_time = 5000, n_channels = 19, sr = 500)
pe_qeeg <- eegQEEG(pe)
qeeg_info <- S4Vectors::metadata(pe_qeeg)$qeeg
print(qeeg_info$relative_power)
#>           delta      theta      alpha       beta       gamma
#>  [1,] 0.5960914 0.03982329 0.29628518 0.06269406 0.005106085
#>  [2,] 0.5582275 0.06918424 0.31365735 0.05274691 0.006184038
#>  [3,] 0.4713353 0.05301947 0.42385749 0.04655525 0.005232540
#>  [4,] 0.3725428 0.06013417 0.51100500 0.05001996 0.006298065
#>  [5,] 0.5067766 0.05000864 0.40583685 0.03239184 0.004986106
#>  [6,] 0.5535941 0.05126579 0.37016992 0.02002715 0.004942995
#>  [7,] 0.5145109 0.04024855 0.41420646 0.02501478 0.006019301
#>  [8,] 0.4649546 0.07765970 0.41928376 0.02929733 0.008804651
#>  [9,] 0.6191732 0.05844734 0.29251359 0.02260502 0.007260820
#> [10,] 0.6496785 0.04802082 0.26727091 0.02730883 0.007720958
#> [11,] 0.6280323 0.09387841 0.23270651 0.03490241 0.010480378
#> [12,] 0.6990724 0.08757314 0.16171961 0.04121815 0.010416660
#> [13,] 0.7997885 0.07330343 0.08596063 0.03371380 0.007233662
#> [14,] 0.6525667 0.10580592 0.15701452 0.07240076 0.012212109
#> [15,] 0.7015870 0.09498607 0.11692112 0.07656344 0.009942341
#> [16,] 0.7320997 0.07991339 0.12305394 0.05728349 0.007649503
#> [17,] 0.6916920 0.06038794 0.16392352 0.07787558 0.006120979
#> [18,] 0.6072167 0.06056874 0.22259650 0.10046129 0.009156792
#> [19,] 0.6642734 0.06331756 0.20102513 0.06569597 0.005687953
```

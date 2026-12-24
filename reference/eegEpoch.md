# Epoch continuous EEG data

Segments continuous 2D EEG data into fixed-length epochs around events,
producing a 3D array (time x channels x epochs). Optionally performs
baseline correction by subtracting the mean of a pre-stimulus window.

## Usage

``` r
eegEpoch(
  x,
  events,
  limits = c(-0.2, 0.8),
  baseline = c(-0.2, 0),
  assay_name = NULL,
  output_assay = "epoched"
)
```

## Arguments

- x:

  A PhysioExperiment object with continuous (2D) data.

- events:

  A data.frame with an `onset_sec` column specifying event times in
  seconds, OR an integer vector of sample indices.

- limits:

  Numeric vector of length 2 specifying the epoch window relative to
  each event in seconds (default: `c(-0.2, 0.8)`).

- baseline:

  Numeric vector of length 2 specifying the baseline window relative to
  each event in seconds (default: `c(-0.2, 0)`). Set to NULL to skip
  baseline correction.

- assay_name:

  Name of the assay to epoch. If NULL, uses `defaultAssay(x)`.

- output_assay:

  Metadata key for the 3D array (default: `"epoched"`).

## Value

The continuous assays are retained. The 3D array (time x channels x
epochs) is stored in `metadata(x)[[output_assay]]`. The event
information and output key in `metadata(x)$epoch_events` let
[`eegERPmeasure()`](https://x-biosignal.github.io/PhysioEEG/reference/eegERPmeasure.md)
use these epochs and their sampled time origin.

## Examples

``` r
pe <- make_eeg(n_time = 10000, n_channels = 19, sr = 500)
events <- data.frame(onset_sec = c(1.0, 3.0, 5.0, 7.0))
pe_ep <- eegEpoch(pe, events, limits = c(-0.2, 0.8))
# the epoched array is stored in metadata(x)$epoched
dim(S4Vectors::metadata(pe_ep)$epoched)  # time x channels x epochs
#> [1] 501  19   4
eegERPmeasure(pe_ep, window = c(250, 500), assay_name = "epoched")
#>    channel amplitude latency_ms method
#> 1      Fp1 -3.370914        458   peak
#> 2      Fp2 20.216642        340   peak
#> 3       F7 10.301837        342   peak
#> 4       F3  9.174921        434   peak
#> 5       Fz  4.897339        418   peak
#> 6       F4 13.132865        276   peak
#> 7       F8  4.591409        250   peak
#> 8       T3  4.235923        328   peak
#> 9       C3  2.046249        380   peak
#> 10      Cz  1.013524        278   peak
#> 11      C4 18.090428        308   peak
#> 12      T4  5.869643        436   peak
#> 13      T5 12.054966        488   peak
#> 14      P3  2.966137        500   peak
#> 15      Pz 20.226660        448   peak
#> 16      P4 12.077560        390   peak
#> 17      T6  1.485849        484   peak
#> 18      O1  8.635796        294   peak
#> 19      O2  6.352560        318   peak
```

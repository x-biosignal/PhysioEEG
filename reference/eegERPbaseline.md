# Baseline Correct ERP Data

Subtracts the mean amplitude of a pre-stimulus baseline period from each
epoch. Only samples within the closed baseline interval contribute.
Missing values are omitted when estimating each baseline mean. A
non-finite mean raises an error. The corrected assay is also available
under the same metadata key for compatibility.

## Usage

``` r
eegERPbaseline(
  x,
  baseline = c(-200, 0),
  epoch_start = 0,
  assay_name = NULL,
  output_assay = "baseline_corrected"
)
```

## Arguments

- x:

  A PhysioExperiment object with epoched (3D) EEG data.

- baseline:

  Baseline period in milliseconds as `c(start, end)`. For example,
  `c(-200, 0)` for 200ms pre-stimulus baseline. Default is `c(-200, 0)`.

- epoch_start:

  Start time of the epoch in milliseconds relative to stimulus onset.
  Default is 0 (epoch starts at stimulus).

- assay_name:

  Input assay name (default: first assay).

- output_assay:

  Output assay name (default: `"baseline_corrected"`).

## Value

Modified PhysioExperiment with baseline-corrected data in
`output_assay`. Creates a new 3D assay (time x channels x epochs) where
each epoch has had the mean of its baseline period subtracted.

## References

Luck, S. J. (2014). An Introduction to the Event-Related Potential
Technique (2nd ed.). MIT Press.

## See also

[`eegERPdetect()`](https://x-biosignal.github.io/PhysioEEG/reference/eegERPdetect.md),
[`eegERPmeasure()`](https://x-biosignal.github.io/PhysioEEG/reference/eegERPmeasure.md),
[`eegEpoch()`](https://x-biosignal.github.io/PhysioEEG/reference/eegEpoch.md),
[`eegFilter()`](https://x-biosignal.github.io/PhysioEEG/reference/eegFilter.md)

## Examples

``` r
pe <- make_eeg_erp(n_epochs = 40, sr = 250)
result <- eegERPbaseline(pe, baseline = c(-200, 0), epoch_start = -200)
eegERPmeasure(result, c(50, 200), epoch_start = -200,
              assay_name = "baseline_corrected")
#>    channel amplitude latency_ms method
#> 1      Fp1 10.218957        112   peak
#> 2      Fp2 10.779163        100   peak
#> 3       F7  9.815315        104   peak
#> 4       F3 10.253111         96   peak
#> 5       Fz  9.988276         96   peak
#> 6       F4  9.651123         96   peak
#> 7       F8 10.158975        112   peak
#> 8       T3 10.421056        100   peak
#> 9       C3 10.557066        104   peak
#> 10      Cz  9.527410        112   peak
#> 11      C4 10.092117        108   peak
#> 12      T4  9.555898        112   peak
#> 13      T5  9.035181         96   peak
#> 14      P3  9.420976        100   peak
#> 15      Pz 11.113831        100   peak
#> 16      P4  9.359862         96   peak
#> 17      T6 10.187685        108   peak
#> 18      O1  9.759197         92   peak
#> 19      O2 10.391338        104   peak
```

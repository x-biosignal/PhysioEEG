# PhysioEEG Quick Start Guide

Prints a guided walkthrough with runnable code examples for selected EEG
analysis workflows. Covers ERP analysis, sleep staging, BCI
classification, and connectivity analysis.

## Usage

``` r
eegQuickStart(workflow = "all")
```

## Arguments

- workflow:

  Character string: one of `"erp"`, `"sleep"`, `"bci"`,
  `"connectivity"`, or `"all"` (default: `"all"`).

## Value

Invisibly returns `NULL`. Prints guide to console.

## See also

[`make_eeg()`](https://x-biosignal.github.io/PhysioEEG/reference/make_eeg.md),
[`make_eeg_erp()`](https://x-biosignal.github.io/PhysioEEG/reference/make_eeg_erp.md),
[`make_eeg_sleep()`](https://x-biosignal.github.io/PhysioEEG/reference/make_eeg_sleep.md),
[`make_eeg_bci()`](https://x-biosignal.github.io/PhysioEEG/reference/make_eeg_bci.md)

## Examples

``` r
eegQuickStart("erp")
#> === PhysioEEG Quick Start Guide ===
#> 
#> --- ERP Analysis Workflow ---
#> # 1. Create or load EEG data
#> pe <- make_eeg_erp(n_epochs = 40, n_channels = 19, sr = 250)
#> 
#> # 2. Detect and measure the P300 in milliseconds
#> components <- eegERPdetect(pe, component = 'P300')
#> measurements <- eegERPmeasure(pe, window = c(250, 500), method = 'peak')
#> 
#> # 3. Separate the simulated target and standard epochs
#> epochs <- SummarizedExperiment::assay(pe, 'raw')
#> condition <- S4Vectors::metadata(pe)$conditions
#> by_condition <- function(key) PhysioExperiment(
#>   assays = list(raw = epochs[, , condition == key, drop = FALSE]),
#>   colData = SummarizedExperiment::colData(pe), samplingRate = samplingRate(pe))
#> 
#> # 4. Compare the two conditions using a short demonstration run
#> results <- eegERPtest(by_condition('target'), by_condition('standard'), n_perm = 99)
#> 
#> # 5. Visualize
#> # eegPlotERP(pe, channels = c('Fz', 'Cz', 'Pz'))
#> 
```

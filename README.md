# BRIDGES: Sample size and randomisation

Supplementary statistical material for the NIHR Public Health Research application (NIHR525519).

This folder contains the full updated data, code, reports and results for **30 clusters (15 per arm)**. The historical inputs and calibration model are unchanged. Simulations now generate integer migrant counts and include the subgroup variability omitted by treating ethnicity-based percentages as observed counts.

The main analysis estimates the MDE for 90% power. A sensitivity analysis assumes expected migrant quit counts are 25% lower at both baseline and follow-up and estimates power at **exactly the same main-analysis MDE**.

## Reports

1. [Power calculation](power.md) ([HTML](power.html))
2. [Covariate-constrained randomisation](randomisation.md) ([HTML](randomisation.html))

## Reproducing the results

Open R in this folder and run:

```r
install.packages(c("tidyverse", "nlme", "sandwich", "MASS", "digest", "markdown"))
source("analysis.R")
```

The default run uses 10,000 trials per effect, 30 randomised clusters, no outcome-data loss, and a seed of 1995. It generates all CSVs, the power plot, and both Markdown and HTML reports. The exact allocation audit evaluates 20 historical LA sets in each count scenario. Enumerating 155 million allocations per set takes time and several GB of working memory.

Optional parallel execution (especially helpful for the model fits):

```r
Sys.setenv(BRIDGES_WORKERS = "8")
source("analysis.R")
```

Parallel execution changes calculation order, not the simulated trials. The defaults and statistical choices are at the beginning of analysis.R. For a power-only rerun set `BRIDGES_SKIP_AUDIT=1`; for an audit-only rerun set `BRIDGES_SKIP_POWER=1`. Clear these variables for a complete run. If running the two parts separately, run `source("reports.R")` once both have finished. To regenerate reports alone, run `source("reports.R")`.

Run `source("validate.R")` for focused checks of the count generator, equivalence of the ANCOVA HC3 calculation, and agreement of the exact audit with direct enumeration.

## Files

- [analysis.R](analysis.R): existing historical calibration, revised count generator, randomisation and power analyses.
- [audit.R](audit.R): exact allocation-space checks for 30 clusters using complementary pairs and cumulative counts.
- [reports.R](reports.R): regenerate both reports directly from the results.
- [validate.R](validate.R): focused numerical validation.
- [data/](data/): unchanged aggregate NHS and Census inputs; no individual-level data.
- [results/power.csv](results/power.csv): power, type I error, coverage, estimates, failures and Monte Carlo SEs by scenario, effect, design and method.
- [results/mde.csv](results/mde.csv): main-analysis MDEs only.
- [results/sensitivity.csv](results/sensitivity.csv): both scenarios at the primary main-analysis MDE, without rounding the effect.
- [results/allocation_audit.csv](results/allocation_audit.csv): exact randomisation diagnostics by scenario and LA set.
- [results/](results/): remaining calibration data, audit details, plot and run information.

The lower-rate scenario is an assumed reduction in expected migrant counts, not an empirical test of migrants' quit rates. The calculations assume complete outcome data in all 30 clusters; a separate attrition allowance has not been added.

## Licensing and sources

The analysis code is released under the MIT Licence. Reports are licensed under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/). Input datasets contain data adapted from NHS England and the Office for National Statistics under the [Open Government Licence v3.0](https://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/).

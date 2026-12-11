[README.md](https://github.com/user-attachments/files/36232002/README.md)
# BRIDGES: Sample size and randomisation

Supplementary statistical material for the NIHR Public Health
Research application (NIHR525519).

This repository provides the data, methods, code and results
underpinning the sample size calculation and randomisation
procedure for the BRIDGES cluster randomised trial.

## Reports

1. [Power calculation](power.md)
2. [Evaluation of covariate-constrained randomisation](randomisation.md)

## Data and code

- [Input data](data/)
- [Analysis code](analysis.R)
- [Results](results/)

The input datasets contain harmonised aggregate NHS stop smoking
service statistics and Census 2021 data for the 56 services
identified for trial recruitment. No individual-level data
are included.

## Reproducing the results

Download the repository (Code > Download ZIP), open R in the
repository directory and run:

```r
install.packages(c("tidyverse", "nlme", "sandwich", "MASS", "digest"))
source("analysis.R")
```

The default settings use 10,000 simulated trials per effect size
and 26 clusters. Alternative simulation settings are specified
at the beginning of the analysis script.

## Licence

The analysis code is released under the [MIT Licence](LICENSE).

The reports are licensed under
[Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/).

The input datasets contain data adapted from NHS England and
the Office for National Statistics, licensed under the
[Open Government Licence v3.0](https://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/).

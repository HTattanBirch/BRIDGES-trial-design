# BRIDGES: Power calculation

## Overview

BRIDGES is a pragmatic cluster randomised controlled trial evaluating
whether culturally adapted training for stop smoking service (SSS)
staff increases the number of migrants successfully quitting tobacco.
Local authority SSS will be randomised (1:1) to adapted training or
usual practice.

The primary outcome is the number of migrant tobacco users per
cluster achieving abstinence at four weeks following a quit date
set during the six-month post-rollout period. The analysis will
adjust for the corresponding count during the six-month baseline
period.

This document describes the empirical data and simulations used to
determine the sample size and compares the power achieved under
different cluster-level analysis methods and randomisation procedures.
We provide the data, code and results to allow the calculations to
be reproduced.

## Summary of findings

With 30 clusters, we estimate 90% power to detect a 38% relative
increase in successful four-week migrant quits (RR=1.38), using
approximate inverse-variance-weighted cluster-level ANCOVA and
covariate-constrained randomisation, at a two-sided 5% significance
level.

Both baseline adjustment and precision weighting are informed by
historical data from the services identified for trial recruitment.

For a service currently supporting 15 migrants to quit per month,
an effect of this magnitude would equate to approximately six
additional successful quits per month.

When expected migrant quit counts are 25% lower, power at this same
RR is 85.98%, compared with 90.01% in the main analysis.
This suggests that the trial retains moderately high power even if
fewer migrants attend services than expected, resulting in fewer
successful migrant quits.

## Historical data

### Estimating migrant quit counts

We based the power calculation on historical data from the 56 local
authority stop smoking services identified for trial recruitment,
all of which use QuitManager.

NHS stop smoking service statistics report successful four-week quits
by ethnic group and local authority but do not identify whether
service users were born outside the UK. We therefore linked these
data to Census 2021 estimates of the proportion of each ethnic group
born outside the UK within each local authority.

For each ethnic group within each local authority, we multiplied the
number of successful quits by the proportion of residents born outside
the UK. For quits where ethnicity was not recorded, we applied the
estimated migrant proportion among quitters with known ethnicity.
We summed these estimates to obtain the number of migrant quits in
each local authority.

This approach assumes that, within each ethnic group and local
authority, the proportion of successful quitters born outside the UK
is the same as the proportion of residents born outside the UK.

Migrants may be under-represented among successful quitters within
these groups. As a conservative sensitivity analysis, we therefore
assumed expected migrant quit counts were 25% lower than these
estimates at both baseline and follow-up, and evaluated power at
the same intervention effect as in the main analysis.

We retained fractional estimates rather than rounding them and excluded
periods with incomplete or inconsistent counts.

These fractional estimates are expected counts. The simulations
add the variability in observed migrant counts at both baseline and
follow-up, as described below.

### Number of quits per service

In the most recent six-month period (October 2025-March 2026),
55 of the 56 services had usable data.

The estimated mean number of successful four-week migrant quits
per service was 87.5 (median 77.9). We used the distribution of
counts across these services to represent the variation in cluster
sizes expected in BRIDGES.

### Association between baseline and follow-up counts

We examined the association between quit counts in successive
six-month periods to establish how much of the variation between
services could be accounted for by adjusting for baseline counts.

We used the two most recent six-month transitions:

| Baseline period | Follow-up period | Services | Correlation of log counts | Residual SD after baseline adjustment |
|---|---|---:|---:|---:|
| October 2024-March 2025 | April-September 2025 | 53 | 0.966 | 0.222 |
| April-September 2025 | October 2025-March 2026 | 55 | 0.954 | 0.254 |

Quit counts were strongly correlated between successive six-month
periods. Adjusting for baseline counts therefore accounts for much
of the variation between services and improves the precision with
which the intervention effect can be estimated.

## Baseline adjustment and precision weighting

### Why use a weighted analysis?

We fitted a linear regression model of log-transformed follow-up
quit counts, adjusting for log-transformed baseline counts and
follow-up period.

After baseline adjustment, residual variance was lower in services
with larger baseline quit counts. Consequently, some services
provide more precise information about relative changes in quit
counts than others.

To improve precision, we examined the use of approximate
inverse-variance weights based on baseline quit counts.

### Estimating the weights

We used generalised least squares to estimate the relationship
between baseline quit counts and residual variance, allowing
residual variance to vary as a power function of baseline counts.

The fitted residual variance was:

$$
\mathrm{Var}(\epsilon_j \mid B_j)
= 0.565^2(B_j + 0.5)^{-0.442}
$$

where $B_j$ is the baseline quit count in service $j$.

Approximate inverse-variance weights were therefore proportional to:

$$
w_j \propto (B_j + 0.5)^{0.442}
$$

These weights are approximately proportional to the square root
of baseline quit counts.

For example, a service with 100 baseline quits would receive
approximately 2.7 times the weight of a service with 10 baseline
quits.

The direction of this relationship is consistent with the expected
behaviour of overdispersed count data. Relative variability in
counts generally decreases as expected counts increase, although
the exact relationship depends on the extent of overdispersion.

The weighting function is estimated from historical data. In the
trial, weights will be determined using observed baseline quit
counts before randomisation, independently of treatment allocation
and follow-up outcomes.

The historical variance function and weights are retained. Additional
subgroup count variability is included separately in the simulations.

[Model parameters](results/parameters.csv) ·
[Historical baseline-follow-up pairs](results/calibration_pairs.csv)

## Power simulations

### Generating trial data

We simulated 10,000 trials for each intervention effect size.

In each simulated trial, we:

1. Sampled 30 services without replacement from the 55 services
   with available recent historical data.
2. Generated integer baseline migrant quit counts by summing
   binomial draws within each ethnic group and local authority,
   using the October 2025-March 2026 quit totals and Census
   migrant proportions.
3. Generated expected follow-up quit counts under usual practice
   using the estimated relationship between baseline and follow-up
   counts and the residual variance observed in historical data.
4. Randomised services to adapted training or usual practice
   in a 1:1 ratio.
5. Generated integer control follow-up migrant counts, then added
   an independent Poisson count of additional quits in intervention
   clusters with mean equal to (RR-1) times their expected control
   migrant count.
6. Analysed the simulated trial.

Expected follow-up migrant quit counts under usual practice were
generated using the following model:

$$
\log(F_j+0.5)
= 0.536 + 0.911\log(E_j+0.5) + \epsilon_j
$$

where $F_j$ is the expected follow-up migrant quit count under usual
practice and $E_j$ is the ethnicity-based expected baseline migrant
quit count in service $j$.

Residuals were independently sampled from a normal distribution
with mean zero and standard deviation:

$$
0.565(E_j+0.5)^{-0.221}
$$

The intercept corresponds to the most recent historical transition,
while the baseline coefficient and variance function were estimated
using both recent transitions.

The generated values were back-transformed to the count scale,
subtracting 0.5 and truncating negative values at zero.

To generate control follow-up counts, we projected each service's
latest ethnicity-specific total quit counts in proportion to $F_j/E_j$,
rounded them randomly to integers while preserving their means,
and drew migrant counts from binomial distributions within ethnic
groups. For a total of $N$ quits and migrant probability $p$, this
adds conditional variance $Np(1-p)$ to the expected count $Np$.
Baseline and follow-up migrant-status draws were independent,
conditional on the service's historical totals and simulated trajectory.
The additional intervention count gives an expected count ratio of RR.

The same simulated services and potential control outcomes were
used across analysis methods, randomisation procedures and
intervention effect sizes, allowing direct comparisons between
approaches.

### Randomisation

We compared two randomisation procedures:

- **Unrestricted randomisation:** 15 clusters randomly allocated
  to each trial arm.
- **Covariate-constrained randomisation:** eligible allocations
  restricted to the 10% with the smallest difference between trial
  arms in mean log-transformed baseline quit counts.

For computational efficiency, the power simulations approximated
the constrained procedure by sampling 1,000 pairs of complementary
allocations, removing duplicates and retaining the best-balanced
10% of pairs, including ties at the threshold. One eligible
allocation was then selected at random.

We separately evaluated the complete allocation space to examine
whether restricting randomisation improves baseline balance while
preserving sufficient randomness in treatment allocation.
This evaluation is presented in the
[randomisation report](randomisation.md).

### Statistical analysis

We compared three cluster-level analysis methods:

1. **Unweighted ANCOVA:** linear regression of log-transformed
   follow-up quit counts.
2. **Inverse-variance-weighted ANCOVA:** linear regression of
   log-transformed follow-up quit counts using the approximate
   inverse-variance weights described above.
3. **Negative binomial regression:** regression of follow-up
   quit counts using a negative binomial distribution and log link.

All models adjusted for log-transformed baseline quit counts.

We calculated 95% confidence intervals and p-values using
small-sample-adjusted heteroscedasticity-robust standard errors
(HC3) and a t-distribution with residual degrees of freedom
(27 degrees of freedom with 30 clusters).

The simulations reported here applied a continuity correction of
0.5 to all counts before log transformation.

### Why is an intracluster correlation coefficient not required?

Conventional sample size calculations for cluster randomised
trials often use an intracluster correlation coefficient (ICC) to
account for the dependence between individual-level outcomes
within clusters.

Our power calculation instead uses historical cluster-level
outcomes to estimate the residual variance of log-transformed
quit counts after baseline adjustment.

This directly incorporates the variability relevant to our
proposed analysis, including variation arising from clustering,
without requiring a separate ICC or an ICC-based design effect.

### Estimating power

Power was calculated as the proportion of simulated trials in
which the intervention effect was statistically significant at
a two-sided 5% significance level.

Simulations in which models failed to fit were counted as failing
to detect an intervention effect.

We estimated the minimum detectable effect (MDE) corresponding
to 90% power by monotone interpolation of the simulated power
curves.

We also examined type I error, confidence interval coverage,
bias and model fitting failures. These results are presented
in the [randomisation report](randomisation.md).

## Results

### Minimum detectable effects

The table below shows the minimum detectable relative effect
at 90% power for each combination of analysis method and
randomisation procedure. It also shows the estimated power
to detect a 38% increase in successful quits (RR=1.38).

| Analysis | Unrestricted MDE (RR) | Constrained MDE (RR) | Unrestricted power at RR=1.38 | Constrained power at RR=1.38 |
|---|---|---|---|---|
| Unweighted ANCOVA | 1.44 | 1.44 | 81.97% | 81.73% |
| Inverse-variance-weighted ANCOVA | 1.39 | **1.38** | 89.33% | **90.62%** |
| Negative binomial regression | 1.40 | 1.40 | 87.23% | 87.74% |

![Power by analysis and randomisation procedure](results/power_curves.png)

### Interpretation

Inverse-variance weighting improved power compared with
unweighted ANCOVA under both randomisation procedures.
This is consistent with the lower residual variance observed
in services with larger baseline quit counts.

Covariate-constrained randomisation provided a further
improvement in power, alongside a substantial improvement in
baseline balance. The gain in power was relatively modest
because all analysis methods already adjusted for baseline
quit counts.

For the proposed primary analysis, combining approximate
inverse-variance-weighted ANCOVA with covariate-constrained
randomisation, the minimum detectable RR at 90% power was 1.38.

At RR=1.38, estimated power was 90.62%, with a Monte Carlo
standard error of 0.29 percentage points.

The simulations therefore indicate that 30 clusters with
complete outcome data provide approximately 90% power to
detect a 38% relative increase in successful four-week
migrant quits under the assumptions described above.

### Sensitivity analysis: lower migrant quit counts

We repeated the simulation assuming expected migrant quit counts
were 25% lower than the ethnicity-based estimates at both baseline
and follow-up. We multiplied the migrant probabilities within each
ethnic group and local authority by 0.75 and retained the same
historical model. The expected mean baseline count was therefore
65.7 rather than 87.5 quits per service over six months.

We estimated power at the same MDE found in the main analysis
(RR=1.38), using 30 clusters in both scenarios. We did not
estimate a separate MDE for the sensitivity analysis.

| Scenario | RR | Power | Monte Carlo SE (percentage points) |
|---|---|---|---|
| Main analysis | 1.38 | 90.01% | 0.30 |
| 25% lower expected migrant quit counts | 1.38 | 85.98% | 0.35 |

The sensitivity comparison uses the unrounded main-analysis MDE
(RR=1.375618), displayed as 1.38 above.

## Allowance for cluster attrition

Although we anticipate minimal cluster attrition given the use
of routinely collected outcome data, the calculations reported
here assume 30 clusters with complete outcome data. A separate
allowance for 15% attrition would require 36 clusters to be recruited.

This is calculated by dividing the required number of clusters
by the anticipated retention proportion (30/0.85 = 35.3) and
rounding up to the nearest even number.

Discontinuation of training does not necessarily constitute
cluster attrition. Services will remain in the analysis according
to their randomised allocation, irrespective of staff engagement
with training, wherever outcome data remain available.

The power estimates presented above assume 30 clusters with
complete outcome data. A recruitment allowance is intended
to protect against loss of cluster outcome data, but does not
guarantee that 90% power will be retained under all patterns
of attrition.

## Assumptions and limitations

The power calculation uses historical data from the services
identified for trial recruitment, rather than parameters borrowed
from other trials. It incorporates the observed distribution of
quit counts across services, the association between baseline
and follow-up counts, and differences in residual variance
between services.

The following assumptions and limitations should be considered
when interpreting the results.

### Estimation of migrant quit counts

Historical migrant quit counts are estimated rather than directly
observed. The estimation method accounts for differences in migrant
representation between ethnic groups and local authorities.
However, within these groups, migrants may differ from UK-born
residents in tobacco use, service uptake and quit success.

Consequently, the historical estimates may not fully reflect
the magnitude or variability of migrant-specific quit counts
that will be observed during the trial.

The added binomial variation assumes independent migrant-status
draws within ethnic groups and periods. It does not account for
uncertainty in Census proportions or additional migrant-specific
service changes. The historical calibration is treated as fixed.

### Definition of successful quits

The historical counts are based on four-week abstinence.
The primary outcome in BRIDGES will additionally
require biochemical validation among users of smoked tobacco.

Differences between historical and biochemically validated
quit counts may affect both the expected number of quits and
their residual variability. The reported power estimates do
not explicitly account for this difference.

### Stability of historical estimates

The simulations assume that the association between baseline
and follow-up counts, and residual variability after baseline
adjustment, will be similar during the trial to those observed
in the two most recent historical transitions.

Greater variability during the trial would reduce power,
while lower variability would increase power.

### Variation in intervention effects between services

We simulated a common multiplicative intervention effect
across services.

If intervention effects vary between services, weighted and
unweighted analyses may estimate different average intervention
effects. Precision weighting gives greater influence to services
with lower predicted residual variance, rather than giving
each service equal weight.

Treatment effects from the weighted ANCOVA are ratios of
geometric mean counts. These can be interpreted as relative
effects on cluster-level quit rates where the underlying
population denominators are unaffected by treatment allocation,
subject to the log transformation, continuity correction and
weighting used in the analysis.

### Recruitment of services

We sampled services at random from the pool of 55 services
with available recent historical data.

The services ultimately recruited may differ from this pool,
particularly because recruitment will prioritise local
authorities with larger migrant tobacco-using populations.

### Continuity correction

The reported simulations applied a continuity correction of 0.5
to all counts before log transformation. The proposed trial
analysis will apply this correction only if zero counts occur.

Given the magnitude of historical quit counts, we expect the
difference to be small, although this has not been evaluated
in the simulations reported here.

## Reproducibility

We provide the historical data, simulation code and results
underpinning the sample size calculation.

### Input data

- [NHS stop smoking service data](data/quits.csv)
- [Census 2021 migrant proportions](data/census.csv)
- [Services identified for trial recruitment](data/services.csv)

### Results

- [Historical baseline-follow-up pairs](results/calibration_pairs.csv)
- [Estimated model and simulation parameters](results/parameters.csv)
- [Full power simulation results](results/power.csv)
- [Minimum detectable effects](results/mde.csv)
- [Sensitivity analysis at the main-analysis MDE](results/sensitivity.csv)

### Analysis code

All calculations can be reproduced using the
[analysis code](analysis.R).

The evaluation of covariate-constrained randomisation, including
baseline balance, treatment allocation probabilities, type I
error and confidence interval coverage, is presented in a
[separate report](randomisation.md).

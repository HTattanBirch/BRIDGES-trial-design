# Covariate-constrained randomisation

## Rationale

Baseline quit counts are strongly predictive of subsequent quit counts
(correlations of 0.95–0.97 on the log scale). Given the relatively small
number of clusters in BRIDGES, unrestricted randomisation could result in
substantial differences in baseline quit counts between trial arms.

We evaluated whether covariate-constrained randomisation could improve
baseline balance while preserving sufficient randomness in treatment
allocation and maintaining the statistical properties of the proposed
analysis.

## Randomisation procedure

We selected 20 sets of 26 local authorities from the 55 potential trial
services with available recent historical data. This allowed us to
evaluate the procedure across different combinations of services rather
than relying on a single example. Local authorities could appear in
more than one set.

For each set, we:

1. Enumerated all 10,400,600 possible allocations of 26 clusters to two
   groups of 13.
2. Calculated the absolute difference between trial arms in mean
   log-transformed baseline quit counts (log(count + 0.5)).
3. Retained the 10% of allocations with the smallest differences,
   including any ties at the threshold.

In the trial, one allocation will be selected at random from the
eligible allocations, with each allocation having an equal probability
of selection.

## Baseline balance and allocation probabilities

Restricting randomisation reduces the number of possible allocations.
We therefore examined not only the improvement in baseline balance,
but also whether the restriction resulted in unequal or overly
dependent treatment allocation probabilities.

| Diagnostic | Result across 20 sets |
|---|---:|
| Possible allocations per set | 10,400,600 |
| Eligible allocations per set | 1,040,060–1,040,062 |
| Probability of each LA receiving the intervention | 50% |
| Probability of any two LAs being allocated to the same arm | 30.6–60.3% |
| Pairs of LAs always allocated together or apart | 0 |
| Mean absolute baseline imbalance: unrestricted | 0.2645 |
| Mean absolute baseline imbalance: constrained | 0.0213 |
| Reduction in mean absolute baseline imbalance | 92.0% |

### Does restricting randomisation improve baseline balance?

Covariate-constrained randomisation reduced the mean absolute difference
in log baseline quit counts between trial arms by 92%.

### Does each cluster have an equal probability of receiving the intervention?

Yes. For every eligible allocation, reversing the intervention and
control arms produces an equally well-balanced allocation. Consequently,
each local authority has exactly a 50% probability of receiving the
intervention.

### Does the restriction make allocations overly dependent on one another?

Under unrestricted randomisation of 26 clusters, the probability of
any two clusters being allocated to the same arm is 48% (12/25).

Under constrained randomisation, these probabilities varied between
30.6% and 60.3%. Some pairs were therefore more or less likely to be
allocated together, reflecting the restriction imposed to improve
baseline balance.

However, no pairs of local authorities were always allocated to the
same or opposite arms, and more than one million possible allocations
remained eligible in each of the 20 sets examined.

These findings indicate that substantial improvements in baseline
balance can be achieved without excessively restricting treatment
allocation.

## Statistical properties of the analysis

We used the [power simulations](power.md) to examine whether restricting
randomisation affected the bias, type I error, confidence interval
coverage or power of the proposed analysis and sensitivity analyses.

For computational efficiency, rather than enumerating all possible
allocations in each simulated trial, we sampled 1,000 pairs of
allocations, each consisting of an allocation and its reverse, and
retained the best-balanced 10%.

| Analysis | Randomisation | Type I error | Coverage (RR=1) | Power (RR=1.36) | Coverage (RR=1.36) | Mean estimated RR (true RR=1.36) |
|---|---|---:|---:|---:|---:|---:|
| Unweighted ANCOVA | Unrestricted | 3.62% | 96.38% | 85.00% | 96.41% | 1.361 |
| Unweighted ANCOVA | Constrained | 3.51% | 96.49% | 86.13% | 96.52% | 1.362 |
| Inverse-variance-weighted ANCOVA | Unrestricted | 3.71% | 96.29% | 89.05% | 96.27% | 1.360 |
| Inverse-variance-weighted ANCOVA | Constrained | 3.59% | 96.41% | 90.64% | 96.55% | 1.363 |
| Negative binomial regression | Unrestricted | 3.98% | 96.02% | 87.99% | 96.04% | 1.363 |
| Negative binomial regression | Constrained | 3.81% | 96.19% | 89.43% | 96.22% | 1.365 |

### Does restricting randomisation affect statistical inference?

Estimated intervention effects were close to their true values under
both randomisation procedures. Type I error rates were below the
nominal 5%, and 95% confidence intervals contained the true intervention
effect slightly more often than expected.

There was therefore no evidence that restricting randomisation introduced
appreciable bias, increased the risk of false-positive findings or
resulted in overly narrow confidence intervals under the simulated
conditions.

### Does restricting randomisation improve power?

Restricting randomisation improved power across all three analysis
methods. For the proposed primary analysis (inverse-variance-weighted
ANCOVA), power to detect a 36% increase in successful quits increased
from 89.05% to 90.64%.

The improvement in power was modest, as all analyses already adjusted
for baseline quit counts. The principal benefit of constrained
randomisation is protection against substantial baseline imbalances.

### Model fitting

All linear regression models fitted successfully, and fewer than 0.1%
of negative binomial models failed to fit successfully across the
simulations.

To avoid overstating power, simulations in which models failed to fit
were counted as failing to detect an intervention effect. Type I error
and power were calculated across all simulated trials, while estimates
of bias and confidence interval coverage were based on successfully
fitted models.

## Implications for BRIDGES

Our findings support the use of covariate-constrained randomisation
based on log-transformed baseline quit counts. The procedure:

- Substantially improves baseline balance between trial arms.
- Preserves over one million possible allocations with 26 clusters.
- Ensures that each cluster has an equal probability of receiving
  either intervention.
- Avoids deterministic allocation of pairs of clusters.
- Preserves satisfactory statistical properties of the proposed
  analysis in simulations.
- Provides a modest improvement in statistical power.

The evaluation was based on 26 clusters. We will repeat the allocation
diagnostics using the baseline quit counts and number of clusters
actually recruited to BRIDGES. The final allocation will be selected
at random by an independent statistician once recruitment and baseline
data collection are complete.

## Reproducibility

We provide the data and code used to evaluate covariate-constrained
randomisation, including the results for all 20 sets of 26 local
authorities:

- [Allocation-space diagnostics](results/allocation_audit.csv)
- [Local authorities included in each of the 20 sets](results/audit_sets.csv)
- [Probability of each local authority receiving the intervention](results/marginal_probabilities.csv)
- [Probability of each pair of local authorities being allocated to the same trial arm](results/pairwise_probabilities.csv)
- [Example set of eligible allocations](results/example_allocations.csv.gz)
- [Simulated baseline balance](results/randomisation_balance.csv)
- [Simulation results for power, bias, type I error and confidence interval coverage](results/power.csv)

All results can be reproduced using the [analysis code](analysis.R),
with the allocation-space evaluation in section 8.

For transparency, we provide the eligible allocations for one example
set of 26 local authorities, demonstrating the proposed randomisation
procedure using historical quit counts. Allocations are stored as
complementary pairs in a compressed file to reduce file size.
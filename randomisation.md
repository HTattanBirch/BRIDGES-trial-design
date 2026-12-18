# Covariate-constrained randomisation

## Rationale

Baseline quit counts are strongly predictive of subsequent quit counts
(correlations of 0.95-0.97 on the log scale). Given the relatively small
number of clusters in BRIDGES, unrestricted randomisation could result in
substantial differences in baseline quit counts between trial arms.

We evaluated whether covariate-constrained randomisation could improve
baseline balance while preserving sufficient randomness in treatment
allocation and maintaining the statistical properties of the proposed
analysis.

## Randomisation procedure

We selected 20 sets of 30 local authorities from the 55 potential trial
services with available recent historical data. This allowed us to
evaluate the procedure across different combinations of services rather
than relying on a single example. Local authorities could appear in
more than one set.

For each set, we:

1. Enumerated all 155,117,520 possible allocations of 30 clusters to two
   groups of 15.
2. Calculated the absolute difference between trial arms in mean
   log-transformed baseline quit counts (log(count + 0.5)).
3. Retained the 10% of allocations with the smallest differences,
   including any ties at the threshold.

In the trial, one allocation will be selected at random from the
eligible allocations, with each allocation having an equal probability
of selection.

The checks were repeated under both the main and 25%-lower expected
migrant-count scenarios, using the same sets of local authorities.
Baseline counts were generated as integer binomial migrant counts
within ethnic groups, as in the updated power simulation. The audit
remains exact, using complementary allocations and cumulative counts
to avoid constructing the full eligible-allocation matrix.

## Baseline balance and allocation probabilities

Restricting randomisation reduces the number of possible allocations.
We therefore examined not only the improvement in baseline balance,
but also whether the restriction resulted in unequal or overly
dependent treatment allocation probabilities.

| Diagnostic | Main: result across 20 sets | Lower counts: result across 20 sets |
|---|---|---|
| Possible allocations per set | 155,117,520 | 155,117,520 |
| Eligible allocations per set | 15,511,752-15,511,780 | 15,511,752-15,511,836 |
| Probability of each LA receiving the intervention | 50% | 50% |
| Probability of any two LAs being allocated to the same arm | 18.7-60.1% | 11.6-66.8% |
| Pairs of LAs always allocated together or apart | 0 | 0 |
| Mean absolute baseline imbalance: unrestricted | 0.2573 | 0.2590 |
| Mean absolute baseline imbalance: constrained | 0.0208 | 0.0210 |
| Reduction in mean absolute baseline imbalance | 91.9% | 91.9% |

### Does restricting randomisation improve baseline balance?

Covariate-constrained randomisation reduced the mean absolute difference
in log baseline quit counts between trial arms by 91.9% in the main
scenario and 91.9% in the lower-count scenario.

### Does each cluster have an equal probability of receiving the intervention?

Yes. For every eligible allocation, reversing the intervention and
control arms produces an equally well-balanced allocation. Consequently,
each local authority has exactly a 50% probability of receiving the
intervention.

### Does the restriction make allocations overly dependent on one another?

Under unrestricted randomisation of 30 clusters, the probability of
any two clusters being allocated to the same arm is 48.3% (14/29).

Under constrained randomisation, these probabilities varied between
18.7% and 60.1% in the main scenario, and between 11.6% and
66.8% in the lower-count scenario. Some pairs were therefore more
or less likely to be allocated together, reflecting the restriction
imposed to improve baseline balance.

However, no pairs of local authorities were always allocated to the
same or opposite arms, and more than 15 million possible allocations
remained eligible in each of the 20 sets examined in both scenarios.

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

| Analysis | Randomisation | Type I error | Coverage (RR=1) | Power (RR=1.38) | Coverage (RR=1.38) | Geometric mean estimated RR (true RR=1.38) |
|---|---|---|---|---|---|---|
| Unweighted ANCOVA | Unrestricted | 3.77% | 96.23% | 81.97% | 96.07% | 1.380 |
| Unweighted ANCOVA | Constrained | 3.65% | 96.35% | 81.73% | 96.45% | 1.380 |
| Inverse-variance-weighted ANCOVA | Unrestricted | 4.11% | 95.89% | 89.33% | 95.89% | 1.380 |
| Inverse-variance-weighted ANCOVA | Constrained | 3.93% | 96.07% | 90.62% | 96.10% | 1.380 |
| Negative binomial regression | Unrestricted | 4.00% | 96.00% | 87.23% | 95.98% | 1.382 |
| Negative binomial regression | Constrained | 3.88% | 96.12% | 87.74% | 96.09% | 1.382 |

The geometric mean estimated RR is calculated by averaging the estimated
log RRs across successfully fitted trials and exponentiating the result.
[Estimated RR summaries](results/rr_summary.csv).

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

Restricting randomisation improved power for weighted ANCOVA and
negative binomial regression. For the proposed primary analysis (inverse-variance-weighted
ANCOVA), power to detect a 38% increase in successful quits increased
from 89.33% to 90.62%.

The improvement in power was modest, as all analyses already adjusted
for baseline quit counts. The principal benefit of constrained
randomisation is protection against substantial baseline imbalances.

### Lower migrant quit counts

At the main-analysis MDE (RR=1.38, using its unrounded value), power for the primary
constrained weighted analysis was 90.01% in the main scenario and
85.98% with 25% lower expected migrant quit counts. In the
lower-count scenario, type I error was 3.97% and null-effect coverage
was 96.03%; coverage at the main-analysis MDE was 96.02%.
The full results for all methods and both randomisation procedures
are provided in the [sensitivity comparison](results/sensitivity.csv)
and [simulation results](results/power.csv).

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
- Preserves over 15 million possible allocations with 30 clusters.
- Ensures that each cluster has an equal probability of receiving
  either intervention.
- Avoids deterministic allocation of pairs of clusters.
- Preserves satisfactory statistical properties of the proposed
  analysis in simulations.
- Provides a modest improvement in statistical power.

The evaluation was based on 30 clusters. We will repeat the allocation
diagnostics using the baseline quit counts and number of clusters
actually recruited to BRIDGES. The final allocation will be selected
at random by an independent statistician once recruitment and baseline
data collection are complete.

## Reproducibility

We provide the data and code used to evaluate covariate-constrained
randomisation, including the results for all 20 sets of 30 local
authorities in each count scenario:

- [Allocation-space diagnostics](results/allocation_audit.csv)
- [Local authorities included in each of the 20 sets](results/audit_sets.csv)
- [Probability of each local authority receiving the intervention](results/marginal_probabilities.csv)
- [Probability of each pair of local authorities being allocated to the same trial arm](results/pairwise_probabilities.csv)
- [Example set of eligible allocations](results/example_allocations.csv.gz)
- [Simulated baseline balance](results/randomisation_balance.csv)
- [Simulation results for power, bias, type I error and confidence interval coverage](results/power.csv)

All results can be reproduced using the [analysis code](analysis.R),
with the allocation-space evaluation in [audit.R](audit.R).

For transparency, we provide the eligible allocations for one example
set of 30 local authorities in the main scenario, demonstrating the proposed
randomisation procedure using historical quit counts. Allocations are stored as
complementary pairs in a compressed file to reduce file size.

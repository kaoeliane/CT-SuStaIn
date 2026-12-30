# CT-SuStaIn in R

This example shows how to fit CT-SuStaIn to longitudinal biomarker data in R. The model estimates one subtype per participant, a stage at each visit and the mean time between successive events within each subtype.

The dataset contains simulated measurements of three biomarkers for **900 participants**, each with **nine irregularly spaced visits**.

![CT-SuStaIn progression timelines. Subtype 1 progresses from H1 to P3 in an estimated 14.5 years and subtype 2 from E1 to P3 in 19.2 years.](timelines.png)

The open circle marks the first event in each subtype. The labels above the line show which threshold each biomarker reaches. The values below give the mean time in years since the first event.

## Run the example

The example requires only base R and was tested with R 4.4.2 on macOS.

Download and extract the ZIP file. Open [example.R](example.R) in RStudio and click **Source**, or run the following command from the extracted folder.

```sh
Rscript --vanilla example.R
```

The script prints a summary and saves the following files in `results/`.

| Output | What to look for |
| --- | --- |
| `subtypes.csv` | Event order, estimated population share, number of assigned participants and mean progression times for each subtype |
| `assignments.csv` | Assigned subtype and stage, posterior mean stage and probabilities for all ten stages at each visit |
| `timeline.csv` | Event on entry, annual exit rate, mean duration and cumulative time from entry into S1 for each stage |
| `timelines.png` | Event sequences and cumulative mean times from entry into S1 |
| `fit.rds` | Fitted model, including event orders, subtype proportions, transition rates and initial-stage probabilities |

To inspect the saved fit in R, run these lines from the project folder.

```r
fit <- readRDS("results/fit.rds")
fit$fractions
1 / fit$rates  # Mean durations in years for S0 through S8
```

## Read the results

### Subtypes

The three biomarkers represent the hippocampus (H), entorhinal cortex (E) and parietal region (P). Each has thresholds at z scores of 1, 2 and 3. For example, subtype 1 begins with H1 and H2, so H reaches a z score of 2 before either E or P reaches 1.

| Subtype | Estimated event order | Simulated share | Estimated share | Assigned participants |
| --- | --- | ---: | ---: | ---: |
| 1 | H1 H2 E1 E2 P1 P2 H3 E3 P3 | 60% | 59.64% | 562 |
| 2 | E1 E2 H1 H2 P1 P2 E3 H3 P3 | 40% | 40.36% | 338 |

Estimated shares average the membership probabilities across participants. Assigned counts use each person's most probable subtype.

### Stages at individual visits

The model uses all nine visits to assign each participant a subtype and estimate the stage at each visit given that subtype. For example, `SIM0001` was assigned to subtype 1 with posterior probability 0.663. The table shows visits 1, 5 and 9, with days rounded to the nearest integer.

| Visit | Day | Most probable stage | Probability of that stage | Posterior mean stage |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | S2 | 0.692 | 1.948 |
| 5 | 1742 | S4 | 0.573 | 4.002 |
| 9 | 2935 | S5 | 0.504 | 5.274 |

In `assignments.csv`, columns `p_stage_0` through `p_stage_9` give the posterior probabilities of S0 through S9 conditional on the assigned subtype. At the first visit, `p_stage_2` is the largest of the ten probabilities for `SIM0001`.

### Progression time

The mean time spent in a stage is the reciprocal of its annual exit rate. Each interval in the table starts when the participant enters the first stage listed, which may be before their first visit.

For subtype 1, H2 marks entry into S2 and P1 marks entry into S5. To estimate the time from H2 to P1, add the mean durations of S2, S3 and S4.

**1.208 + 1.488 + 1.951 = 4.647 years**

| Interval | Subtype | Simulated mean (years) | Estimated mean (years) |
| --- | ---: | ---: | ---: |
| S2 to S5 | 1 | 5.043 | 4.647 |
| S2 to S5 | 2 | 6.818 | 6.217 |
| S1 to S9 | 1 | 15.000 | 14.482 |
| S1 to S9 | 2 | 20.000 | 19.186 |

<details>
<summary>Mean duration of each stage in years</summary>

| Stage | Subtype 1 simulated | Subtype 1 fitted | Subtype 2 simulated | Subtype 2 fitted |
| --- | ---: | ---: | ---: | ---: |
| S0 | 1.000 | 1.014 | 1.200 | 0.950 |
| S1 | 1.422 | 1.576 | 1.970 | 2.269 |
| S2 | 1.552 | 1.208 | 2.121 | 1.857 |
| S3 | 1.681 | 1.488 | 2.273 | 2.005 |
| S4 | 1.810 | 1.951 | 2.424 | 2.356 |
| S5 | 1.940 | 1.971 | 2.576 | 2.815 |
| S6 | 2.069 | 1.681 | 2.727 | 2.446 |
| S7 | 2.198 | 2.095 | 2.879 | 2.541 |
| S8 | 2.328 | 2.512 | 3.030 | 2.898 |

S0 precedes the first event. The mean time from the first event to the last is the sum of the mean durations of S1 through S8. S9 is absorbing, so its exit rate and duration are marked `NA`.

</details>

## Data and estimation

[visits.csv](visits.csv) contains one row per visit. The `id` column identifies the participant. The `day` column records elapsed days since the first visit, including fractional days. The model converts gaps to years using 365.25 days per year. The remaining columns contain the simulated z scores `H`, `E` and `P`.

[example.R](example.R) sets the search seed to `41827` and calls `ct_search()` in [ct_sustain.R](ct_sustain.R) to fit two subtypes in three steps.

1. Search for event orders from four random starts with a uniform initial-stage distribution. Use a gamma prior for the rate updates, refine each fit by maximum likelihood and retain the best preliminary fit.
2. Use first visits to estimate a shared initial-stage distribution, with a total smoothing weight of 2 spread evenly over S0 through S9.
3. Hold this distribution fixed, estimate the transition rates and subtype proportions by penalized likelihood, and check neighboring event orders for both subtypes together.

<details>
<summary>How the synthetic data were generated</summary>

The synthetic cohort includes 540 participants of subtype 1 and 360 of subtype 2. Visits are spaced 0.25 to 1.75 years apart. Stage durations are exponential. Biomarker means follow piecewise linear trajectories evaluated at stage midpoints. Both simulation and fitting use a terminal z score of 5. Conditional on subtype and stage, measurement errors are independent standard normals.

We selected the visit schedules and random draws (simulation ID `2203`) for near-median stage-duration error and subtype accuracy and a small error in the estimated difference in progression times. We then set the subtype proportions to 60% and 40% and scaled the mean durations of S1 through S8 to total 15 and 20 years, respectively.

</details>

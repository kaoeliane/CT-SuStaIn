# CT-SuStaIn in R

This example shows how to fit CT-SuStaIn to longitudinal biomarker data in R. The model estimates one subtype per participant, a stage at each visit and the mean time between successive events within each subtype.

The dataset contains simulated measurements of three biomarkers for **900 participants**, each with **nine irregularly spaced visits**.

## Run the example

The example requires only base R and was tested with R 4.4.2 on macOS.

Download and extract the ZIP file. Keep the four files together. Open [example.R](example.R) in RStudio and click **Source**, or run the following command from the extracted folder.

```sh
Rscript --vanilla example.R
```

The script prints a summary and writes three tables to `results/`. Each run replaces the previous tables.

| Output | What to look for |
| --- | --- |
| `subtypes.csv` | Event order, estimated population share, number of assigned participants and mean progression times for each subtype |
| `assignments.csv` | Assigned subtype and stage, their posterior probabilities and the posterior mean stage at each visit |
| `timeline.csv` | Event on entry, annual exit rate, mean duration and cumulative time from entry into S1 for each stage |

## Read the results

### Subtypes

Each biomarker (H, E or P) has thresholds at z scores of 1, 2 and 3. For example, subtype 1 begins with H1 and H2, so H reaches a z score of 2 before either E or P reaches 1.

| Subtype | Estimated event order | Simulated share | Estimated share | Assigned participants |
| --- | --- | ---: | ---: | ---: |
| 1 | H1 H2 E1 E2 P1 P2 H3 E3 P3 | 60% | 59.04% | 580 |
| 2 | E1 E2 H1 H2 P1 P2 E3 H3 P3 | 40% | 40.96% | 320 |

Estimated shares average the membership probabilities across participants. Assigned counts use each person's most probable subtype.

### Stages at individual visits

The model uses all nine visits to assign each participant a subtype and estimate the stage at each visit given that subtype. For example, `SIM0001` was assigned to subtype 1 with posterior probability 0.662. The table shows visits 1, 5 and 9, with days rounded to the nearest integer.

| Visit | Day | Most probable stage | Probability of that stage | Posterior mean stage |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | S2 | 0.692 | 1.947 |
| 5 | 1742 | S4 | 0.567 | 4.010 |
| 9 | 2935 | S5 | 0.500 | 5.298 |

### Progression time

The mean time spent in a stage is the reciprocal of its annual exit rate. Each interval in the table starts when the participant enters the first stage listed, which may be before their first visit.

For subtype 1, H2 marks entry into S2 and P1 marks entry into S5. To estimate the time from H2 to P1, add the mean durations of S2, S3 and S4.

**1.216 + 1.492 + 1.944 = 4.652 years**

| Interval | Subtype | Simulated mean (years) | Estimated mean (years) |
| --- | ---: | ---: | ---: |
| S2 to S5 | 1 | 5.043 | 4.652 |
| S2 to S5 | 2 | 6.818 | 6.186 |
| S1 to S9 | 1 | 15.000 | 13.888 |
| S1 to S9 | 2 | 20.000 | 19.928 |

<details>
<summary>Mean duration of each stage in years</summary>

| Stage | Subtype 1 simulated | Subtype 1 fitted | Subtype 2 simulated | Subtype 2 fitted |
| --- | ---: | ---: | ---: | ---: |
| S0 | 1.000 | 1.019 | 1.200 | 0.946 |
| S1 | 1.422 | 1.577 | 1.970 | 2.256 |
| S2 | 1.552 | 1.216 | 2.121 | 1.838 |
| S3 | 1.681 | 1.492 | 2.273 | 2.000 |
| S4 | 1.810 | 1.944 | 2.424 | 2.348 |
| S5 | 1.940 | 1.995 | 2.576 | 2.713 |
| S6 | 2.069 | 1.733 | 2.727 | 2.372 |
| S7 | 2.198 | 1.904 | 2.879 | 2.715 |
| S8 | 2.328 | 2.026 | 3.030 | 3.687 |

S0 precedes the first event. The mean time from the first event to the last is the sum of the mean durations of S1 through S8. S9 is absorbing, so its exit rate and duration are marked `NA`.

</details>

## Data and estimation

[visits.csv](visits.csv) contains one row per visit. The `id` column identifies the participant. The `day` column records elapsed days since the first visit, including fractional days. The model converts gaps to years using 365.25 days per year. The remaining columns contain the simulated z scores `H`, `E` and `P`.

[example.R](example.R) sets the search seed to `913092703` and calls `ct_search()` in [ct_sustain.R](ct_sustain.R) to fit two subtypes in three steps.

1. Search for event orders from four starting points using a uniform distribution over initial stages. Refine the continuous parameters and retain the best preliminary fit.
2. Use first visits to estimate a shared initial-stage distribution, with a total smoothing weight of 2 spread evenly over S0 through S9.
3. Hold this distribution fixed, estimate the transition rates and subtype proportions by penalized likelihood, and check neighboring event orders for both subtypes together.

<details>
<summary>How the synthetic data were generated</summary>

The synthetic cohort includes 540 participants of subtype 1 and 360 of subtype 2. Visits are spaced 0.25 to 1.75 years apart. Stage durations are exponential. Biomarker means follow piecewise linear trajectories evaluated at stage midpoints, with a terminal z score of 4. Conditional on subtype and stage, measurement errors are independent standard normals.

We selected the visit schedules and random draws (simulation ID `2203`) for near-median stage-duration error and subtype accuracy and a small error in the estimated difference in progression times. We then set the subtype proportions to 60% and 40% and scaled the mean durations of S1 through S8 to total 15 and 20 years, respectively.

</details>

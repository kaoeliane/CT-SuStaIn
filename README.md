# CT-SuStaIn in R

A worked example of the **three-step estimator** for continuous-time subtyping and staging. Given irregularly spaced biomarker measurements, the model estimates each participant's subtype, their stage at each visit and the mean time between events for each subtype.

The example uses synthetic measurements and visit schedules for **900 participants with nine visits each**. It contains no participant data from ADNI. The scope is a single fit of the original three-step model. The later joint estimator and the full study analyses are outside this example.

## Run the example

Download the repository and extract it. Keep the four files together. Open [example.R](example.R) in RStudio and click **Source**, or run the following command from the extracted folder.

```sh
Rscript --vanilla example.R
```

A standard R installation is sufficient. The example was tested with R 4.4.2 on macOS. The script prints a summary and writes three tables to `results/`. Running it again replaces these tables.

| Output | What to look for |
| --- | --- |
| `subtypes.csv` | Event order, estimated population share, number of assigned participants and mean progression times for each subtype |
| `assignments.csv` | One row per visit with the participant's subtype, the most probable stage, their posterior probabilities and the posterior mean stage |
| `timeline.csv` | Event on entry, annual exit rate, mean duration and cumulative time from entry into S1 for each stage |

## Read the results

### Subtypes

Each of the three biomarkers H, E and P has thresholds at z scores of 1, 2 and 3. For example, H2 is the event in which H reaches its second threshold. The fitted model recovered both simulated event orders.

| Subtype | Estimated event order | Simulated share | Estimated share | Assigned participants |
| --- | --- | ---: | ---: | ---: |
| 1 | H1 H2 E1 E2 P1 P2 H3 E3 P3 | 60% | 59.04% | 580 |
| 2 | E1 E2 H1 H2 P1 P2 E3 H3 P3 | 40% | 40.96% | 320 |

The model estimates population shares using the uncertainty in subtype membership. The last column counts each person once under their most probable subtype. These counts can differ from the estimated shares multiplied by 900.

### Stages at individual visits

The model uses all nine visits to assign a subtype. It then estimates the stage at each visit conditional on that subtype, using the entire visit history. For example, participant `SIM0001` was assigned to subtype 1 with posterior probability 0.662. Three of this participant's visits are shown below, with days rounded for display.

| Visit | Day | Most probable stage | Probability of that stage | Posterior mean stage |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | S2 | 0.692 | 1.947 |
| 5 | 1742 | S4 | 0.567 | 4.010 |
| 9 | 2935 | S5 | 0.500 | 5.298 |

### Progression time

The mean time spent in a stage is the reciprocal of its annual exit rate. For subtype 1, the interval from H2 to P1 spans stages S2, S3 and S4. The estimated durations of these stages sum to **4.652 years**. Time starts at entry into S2, which can precede a participant's first visit.

| Interval | Subtype | Simulated mean (years) | Estimated mean (years) |
| --- | ---: | ---: | ---: |
| S2 to S5 | 1 | 5.043 | 4.652 |
| S2 to S5 | 2 | 6.818 | 6.186 |
| S1 to S9 | 1 | 15.000 | 13.888 |
| S1 to S9 | 2 | 20.000 | 19.928 |

The estimated difference in mean time from the first to the last event was 6.039 years (subtype 2 minus subtype 1, using unrounded values). The simulated difference was 5 years. These results describe one illustrative dataset.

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

S0 precedes the first event. The first-to-last event time sums S1 through S8. S9 is absorbing, so its exit rate and duration are marked `NA`.

</details>

## Data and estimation

[visits.csv](visits.csv) contains one row per visit. The `id` column identifies the participant. The `day` column records elapsed days since the first visit, including fractional days. The model converts gaps to years using 365.25 days per year. The remaining columns contain the simulated z scores `H`, `E` and `P`.

[ct_sustain.R](ct_sustain.R) implements the following three steps. The example specifies two subtypes in advance and sets the search seed to `913092703`. It estimates both the subtype shares and the transition rates from the observations.

1. Search for event orders from four starting points using a uniform distribution over initial stages. Refine the continuous parameters and retain the best preliminary fit.
2. Use first visits to estimate a shared initial-stage distribution, with a total smoothing weight of 2 spread evenly over S0 through S9.
3. Hold this distribution fixed, estimate the transition rates and subtype proportions by penalized likelihood, and check neighboring event orders for both subtypes together.

<details>
<summary>How the synthetic data were generated</summary>

The synthetic cohort includes 540 participants of subtype 1 and 360 of subtype 2. Visits are spaced 0.25 to 1.75 years apart. Stage durations are exponential. Biomarker means follow piecewise linear trajectories evaluated at stage midpoints, with a terminal z score of 4. Conditional on subtype and stage, measurement errors are independent standard normals.

The visit schedules and random draws come from simulation 2203 of an earlier design. That example was selected for near-median stage-duration error and subtype accuracy, and a close estimate of the difference in progression times. For this demonstration, we changed the subtype shares and scaled the mean durations of S1 through S8 within each subtype to span 15 and 20 years. The original selection criteria apply only to the earlier design.

The supplied CSV contains the observations only. Running the R script repeats the fit on these data. The simulation generator and individual latent labels are not required for fitting and are omitted.

</details>

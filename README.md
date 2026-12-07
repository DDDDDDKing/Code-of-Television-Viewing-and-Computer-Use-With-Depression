# Television viewing, computer use, and depression

This repository contains R code for the NHANES statistical analyses. Place the prepared inputs in `data/`:

- `main_analysis_sample.csv` (20,207 participants)
- `sensitivity_analysis_sample.csv` (20,147 participants)

With the R packages `survey` and `Hmisc` installed, run this command from the repository root:

```sh
Rscript 99_run_all_analyses.R
```

The scripts write numerical results to `results/` as CSV files, including regression estimates, confidence intervals, trend and interaction tests, and dose–response estimates. They use MEC examination weights divided by four, primary sampling units, and strata.

Continuous exposure is coded as 0 h/day for no use, 0.5 h/day for less than 1 h/day, 1–4 h/day as reported, and 5 h/day for at least 5 h/day. The continuous and time-reallocation models exclude participants reporting no use of either exposure and code less than 1 h/day as 0 h/day within that sample. Participant data are not included.

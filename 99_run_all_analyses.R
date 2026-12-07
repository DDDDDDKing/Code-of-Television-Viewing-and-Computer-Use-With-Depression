#!/usr/bin/env Rscript

script_names <- c(
  "03_categorical_models.R",
  "05_continuous_models.R",
  "06_dose_response.R",
  "07_subgroup_analyses.R",
  "08_interaction_tests.R",
  "09_cycle_effect_modification.R",
  "10_reference_group_sensitivity.R",
  "11_sleep_employment_sensitivity.R",
  "12_phq9_continuous_outcome.R"
)

stopifnot(all(file.exists(script_names)))
for (script in script_names) {
  message("Running: ", script)
  status <- system2("Rscript", script)
  if (status != 0) stop("Analysis failed: ", script)
}
message("All analyses completed.")

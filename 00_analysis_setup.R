#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(survey)
})

options(survey.lonely.psu = "adjust")

project_root <- normalizePath(
  Sys.getenv("PROJECT_ROOT", unset = "."),
  mustWork = TRUE
)
input_dir <- file.path(project_root, "data")
result_dir <- file.path(project_root, "results")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

main_file <- file.path(input_dir, "main_analysis_sample.csv")
sensitivity_file <- file.path(input_dir, "sensitivity_analysis_sample.csv")

base_covars <- c(
  "age", "sex", "eth", "BMI_kg.m2", "PIR", "edu_group", "smoke",
  "alcohol_g", "PA_total_MET", "hei2015_total_score", "energy",
  "LBXGLU", "LBXTC", "avg_systolic", "avg_diastolic"
)

model1_covars <- c("age", "sex", "eth")
model2_covars <- c(
  model1_covars, "BMI_kg.m2", "PIR", "edu_group", "smoke", "alcohol_g",
  "PA_total_MET", "hei2015_total_score", "energy"
)
model3_covars <- base_covars

group_labels <- c(
  "1" = "None or <1 h/day",
  "2" = "1-2 h/day",
  "3" = "3-4 h/day",
  "4" = ">=5 h/day"
)

read_analysis_data <- function(path) {
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(d$SEQN))
  expected_tv <- ifelse(d$TV == 8, 0, ifelse(d$TV == 0, 0.5, d$TV))
  expected_cp <- ifelse(d$CP == 8, 0, ifelse(d$CP == 0, 0.5, d$CP))
  stopifnot(all(d$TV_hours == expected_tv), all(d$CP_hours == expected_cp))
  d
}

main_data <- read_analysis_data(main_file)
sensitivity_data <- read_analysis_data(sensitivity_file)
stopifnot(nrow(main_data) == 20207L, nrow(sensitivity_data) == 20147L)
stopifnot(all(sensitivity_data$SEQN %in% main_data$SEQN))
stopifnot(!anyNA(sensitivity_data$sleep_duration_hours))
stopifnot(!anyNA(sensitivity_data$employment_status_code))

prepare_data <- function(data, needed) {
  dd <- data[complete.cases(data[, needed, drop = FALSE]), , drop = FALSE]
  for (v in intersect(c("sex", "eth", "edu_group", "smoke"), names(dd))) {
    dd[[v]] <- factor(dd[[v]])
  }
  if ("employment_status_code" %in% names(dd)) {
    dd$employment_status_code <- factor(dd$employment_status_code, levels = 1:3)
  }
  dd$Year <- factor(dd$Year,
                    levels = c("2005-2006", "2011-2012", "2013-2014", "2015-2016"))
  dd$weight_8yr <- dd$WTMEC2YR / 4
  dd
}

make_design <- function(dd) {
  svydesign(
    ids = ~sdmvpsu,
    strata = ~sdmvstra,
    weights = ~weight_8yr,
    nest = TRUE,
    data = dd
  )
}

or_row <- function(beta, se) {
  data.frame(
    OR = exp(beta),
    CI_low = exp(beta - qnorm(0.975) * se),
    CI_high = exp(beta + qnorm(0.975) * se),
    p_value = 2 * pnorm(-abs(beta / se))
  )
}

fit_category <- function(data, exposure_group, covars = model3_covars,
                         extra_covars = character(), reference = 1L,
                         outcome = "depression", family = quasibinomial()) {
  needed <- unique(c(outcome, exposure_group, covars, extra_covars,
                     "WTMEC2YR", "sdmvpsu", "sdmvstra", "Year"))
  dd <- prepare_data(data, needed)
  dd$exp_cat <- relevel(factor(dd[[exposure_group]], levels = 1:4),
                        ref = as.character(reference))
  des <- make_design(dd)
  fit <- svyglm(
    as.formula(paste(outcome, "~", paste(c("exp_cat", covars, extra_covars), collapse = " + "))),
    design = des,
    family = family
  )
  rows <- lapply(1:4, function(g) {
    if (g == reference) {
      return(data.frame(group = g, group_label = group_labels[as.character(g)],
                        OR = 1, CI_low = 1, CI_high = 1, p_value = NA_real_))
    }
    term <- paste0("exp_cat", g)
    out <- or_row(coef(fit)[term], sqrt(vcov(fit)[term, term]))
    cbind(data.frame(group = g, group_label = group_labels[as.character(g)]), out)
  })
  list(table = do.call(rbind, rows), fit = fit, design = des, data = dd)
}

extract_term <- function(fit, term, model, exposure, unit, n) {
  out <- or_row(coef(fit)[term], sqrt(vcov(fit)[term, term]))
  cbind(data.frame(model = model, exposure = exposure, unit = unit, n = n), out)
}

write_result <- function(x, filename) {
  write.csv(x, file.path(result_dir, filename), row.names = FALSE, na = "")
}

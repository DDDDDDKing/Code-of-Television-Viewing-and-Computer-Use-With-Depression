#!/usr/bin/env Rscript
source(file.path("00_analysis_setup.R"))

d <- main_data
d$sex_revision <- factor(d$sex, levels = c(1, 2), labels = c("Male", "Female"))
d$age_revision <- cut(d$age, breaks = c(18, 40, 60, Inf), right = FALSE,
                      labels = c("18-39", "40-59", ">=60"))
d$bmi_revision <- cut(d$BMI_kg.m2, breaks = c(-Inf, 25, 30, Inf), right = FALSE,
                      labels = c("<25", "25-29.9", ">=30"))
specs <- list(
  Sex = list(var = "sex_revision", omit = "sex"),
  Age = list(var = "age_revision", omit = "age"),
  BMI = list(var = "bmi_revision", omit = "BMI_kg.m2")
)

out <- list()
for (exp_group in c("TV_group", "CP_group")) {
  exp_label <- ifelse(exp_group == "TV_group", "TV/video viewing", "Computer use")
  for (sg in names(specs)) {
    s <- specs[[sg]]
    covars <- setdiff(model3_covars, s$omit)
    needed <- unique(c("depression", exp_group, s$var, covars,
                       "WTMEC2YR", "sdmvpsu", "sdmvstra", "Year"))
    dd <- prepare_data(d, needed)
    dd$exp_cat <- factor(dd[[exp_group]], levels = 1:4)
    dd$subgroup_factor <- droplevels(factor(dd[[s$var]]))
    fit_int <- svyglm(
      as.formula(paste("depression ~ exp_cat * subgroup_factor +", paste(covars, collapse = " + "))),
      make_design(dd), family = quasibinomial()
    )
    p_int <- regTermTest(fit_int, ~exp_cat:subgroup_factor)$p

    for (lev in levels(dd$subgroup_factor)) {
      one <- d[as.character(d[[s$var]]) == lev, ]
      fit <- fit_category(one, exp_group, covars = covars)
      hi <- fit$table[fit$table$group == 4, ]
      out[[length(out) + 1]] <- data.frame(
        exposure = exp_label, subgroup = sg, stratum = lev,
        contrast = ">=5 vs none/<1 h/day",
        OR = hi$OR, CI_low = hi$CI_low, CI_high = hi$CI_high,
        p_value = hi$p_value, p_interaction = p_int,
        n = nrow(fit$data), cases = sum(fit$data$depression == 1)
      )
    }
  }
}
res <- do.call(rbind, out)
write_result(res, "formal_subgroup_interactions.csv")

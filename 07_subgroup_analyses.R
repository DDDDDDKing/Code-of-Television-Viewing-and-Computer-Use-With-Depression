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
for (exposure_group in c("TV_group", "CP_group")) {
  exposure_label <- ifelse(exposure_group == "TV_group", "TV/video viewing", "Computer use")
  for (sg in names(specs)) {
    s <- specs[[sg]]
    covars <- setdiff(model3_covars, s$omit)
    for (lev in levels(d[[s$var]])) {
      one <- d[as.character(d[[s$var]]) == lev, , drop = FALSE]
      fit <- fit_category(one, exposure_group, covars = covars)

      needed <- unique(c("depression", exposure_group, covars,
                         "WTMEC2YR", "sdmvpsu", "sdmvstra", "Year"))
      trend_dd <- prepare_data(one, needed)
      trend_dd$exp_score <- as.numeric(trend_dd[[exposure_group]])
      trend_fit <- svyglm(
        as.formula(paste("depression ~ exp_score +", paste(covars, collapse = " + "))),
        make_design(trend_dd), family = quasibinomial()
      )
      p_trend <- 2 * pnorm(-abs(coef(trend_fit)["exp_score"] /
                                  sqrt(vcov(trend_fit)["exp_score", "exp_score"])))
      tab <- fit$table
      out[[length(out) + 1]] <- data.frame(
        exposure = exposure_label, subgroup = sg, stratum = lev,
        group = tab$group, group_label = tab$group_label,
        OR = tab$OR, CI_low = tab$CI_low, CI_high = tab$CI_high,
        p_value = tab$p_value, p_trend = unname(p_trend),
        n = nrow(fit$data), cases = sum(fit$data$depression == 1)
      )
    }
  }
}
long <- do.call(rbind, out)
write_result(long, "subgroup.csv")

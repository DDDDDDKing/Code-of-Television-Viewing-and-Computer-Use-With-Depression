#!/usr/bin/env Rscript
source(file.path("00_analysis_setup.R"))

needed <- unique(c("depression", "TV", "CP",
                   model3_covars, "WTMEC2YR", "sdmvpsu", "sdmvstra", "Year"))
dd <- prepare_data(main_data, needed)
dd <- dd[dd$TV != 8 & dd$CP != 8, , drop = FALSE]
dd$TV_hours <- ifelse(dd$TV == 0, 0, dd$TV)
dd$CP_hours <- ifelse(dd$CP == 0, 0, dd$CP)
dd$total_screen_hours <- dd$TV_hours + dd$CP_hours
des <- make_design(dd)
rhs <- paste(model3_covars, collapse = " + ")

fit_tv <- svyglm(as.formula(paste("depression ~ TV_hours +", rhs)), des, family = quasibinomial())
fit_cp <- svyglm(as.formula(paste("depression ~ CP_hours +", rhs)), des, family = quasibinomial())
fit_mutual <- svyglm(as.formula(paste("depression ~ TV_hours + CP_hours +", rhs)), des, family = quasibinomial())
fit_tv_to_cp <- svyglm(as.formula(paste("depression ~ total_screen_hours + CP_hours +", rhs)), des, family = quasibinomial())
fit_cp_to_tv <- svyglm(as.formula(paste("depression ~ total_screen_hours + TV_hours +", rhs)), des, family = quasibinomial())

tv_mean <- as.numeric(coef(svymean(~TV_hours, des)))
cp_mean <- as.numeric(coef(svymean(~CP_hours, des)))
tv_sd <- sqrt(as.numeric(coef(svyvar(~TV_hours, des))))
cp_sd <- sqrt(as.numeric(coef(svyvar(~CP_hours, des))))
des_z <- update(des, TV_z = (TV_hours - tv_mean) / tv_sd, CP_z = (CP_hours - cp_mean) / cp_sd)
fit_z <- svyglm(as.formula(paste("depression ~ TV_z + CP_z +", rhs)), des_z, family = quasibinomial())

res <- rbind(
  extract_term(fit_tv, "TV_hours", "Single exposure: TV", "TV", "per 1 h/day", nrow(dd)),
  extract_term(fit_cp, "CP_hours", "Single exposure: CP", "CP", "per 1 h/day", nrow(dd)),
  extract_term(fit_mutual, "TV_hours", "Mutual adjustment: TV + CP", "TV", "per 1 h/day", nrow(dd)),
  extract_term(fit_mutual, "CP_hours", "Mutual adjustment: TV + CP", "CP", "per 1 h/day", nrow(dd)),
  extract_term(fit_z, "TV_z", "Mutual adjustment (standardized): TV_z + CP_z", "TV", sprintf("per 1 weighted SD (%.3f h/day)", tv_sd), nrow(dd)),
  extract_term(fit_z, "CP_z", "Mutual adjustment (standardized): TV_z + CP_z", "CP", sprintf("per 1 weighted SD (%.3f h/day)", cp_sd), nrow(dd)),
  extract_term(fit_tv_to_cp, "CP_hours", "Model-based reallocation: TV to CP", "TV to CP", "per 1 h/day at fixed total screen time", nrow(dd)),
  extract_term(fit_cp_to_tv, "TV_hours", "Model-based reallocation: CP to TV", "CP to TV", "per 1 h/day at fixed total screen time", nrow(dd))
)
write_result(res, "continuous_models.csv")

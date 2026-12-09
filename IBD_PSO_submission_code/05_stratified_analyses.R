# Stratified analyses.
# Run individual stages with RUN_ANALYSIS.R as described in README.md.

# ==== Stage 10 | pso to ibd stratified ====
# 1. PSO → IBD ----
# 1.1  Load R packages ----
library(survival)
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(data.table)

# 1.2  Prepare the analysis cohort ----
dat <- read.table(study_input("ukb_pso_ibd_final.txt"), header = TRUE, sep = "\t")
prepared_cohort <- prepare_model_covariates(dat, numeric_from_labels = TRUE)
dat <- prepared_cohort

# 1.3  Convert date fields ----
dat <- dat %>% mutate(across(ends_with("_date"), as.Date))

# 1.4  Define follow-up and events ----
dat <- dat %>%
  mutate(
    end_date = pmin(IBD_date, death_date, lost_followup_date, cutoff_date, na.rm = TRUE)
  )
dat$event <- dat$IBD_status



###### Smoking and drinking classification.
table(dat$f.20116.0.0, useNA = "ifany")
table(dat$f.20117.0.0, useNA = "ifany")
dat$f.20116.0.0[dat$f.20116.0.0 == 2] <- 1
dat$f.20117.0.0[dat$f.20117.0.0 == 2] <- 1


# 1.5  Construct time-varying exposure intervals ----

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Calculate time from baseline to IBD or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    # Calculate time from baseline to PSO diagnosis, in years.
    t_base2pso <- as.numeric(
      x$PSO_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No PSO, or PSO onset on or after the end of follow-up.
    # PSO_timevar = 0 throughout follow-up.
    
    if (
      is.na(x$PSO_date) ||
      x$PSO_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PSO_timevar = 0
      )
      
      
      # Scenario 2.
      # PSO diagnosed on or before baseline.
      # Exposed to PSO from baseline onward.
      
    } else if (
      x$PSO_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PSO_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # PSO onset during follow-up.
      # Split follow-up into intervals before and after PSO onset.
      
    } else {
      
      # Interval before PSO onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after PSO onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before PSO onset: exposure = 0 and the CD outcome has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2pso,
          PSO_timevar = 0
        ),
        
        # After PSO onset: exposure = 1 and retain the observed CD outcome status.
        data.frame(
          x_after,
          t_start = t_base2pso,
          t_stop = t_base2end,
          PSO_timevar = 1
        )
      )
    }
  }) %>%
  bind_rows()


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# 1.6  Define age groups ----
dat_long <- dat_long %>%
  mutate(
    age_group = case_when(
      f.21022.0.0 < 50 ~ "<50",
      f.21022.0.0 >= 50 & f.21022.0.0 <= 60 ~ "50-60",
      f.21022.0.0 > 60 ~ ">60"
    )
  ) %>%
  mutate(age_group = factor(age_group, levels = c("<50", "50-60", ">60")))

table(dat_long$age_group, useNA = "ifany")

# 1.7  Fit the main model ----
f_fully <- Surv(t_start, t_stop, event) ~ PSO_timevar + 
  f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)

# 1.8  Stratify by age ----
age_strata <- c("<50", "50-60", ">60")
strata_result <- list()

for (g in age_strata) {
  dat_sub <- dat_long %>% filter(age_group == g)
  
  model <- coxph(
    Surv(t_start, t_stop, event) ~ PSO_timevar + 
      f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
      f.20116.0.0 + f.6138.0.0 + f.189.0.0,
    data = dat_sub
  )
  
  strata_result[[g]] <- summary(model)
}

cat("\n========== PSO -> IBD: age-stratified summary ==========\n")
for (g in age_strata) {
  s <- strata_result[[g]]
  hr <- exp(s$coef["PSO_timevar", "coef"])
  lcl <- exp(s$coef["PSO_timevar", "coef"] - 1.96 * s$coef["PSO_timevar", "se(coef)"])
  ucl <- exp(s$coef["PSO_timevar", "coef"] + 1.96 * s$coef["PSO_timevar", "se(coef)"])
  p <- s$coef["PSO_timevar", "Pr(>|z|)"]
  cat(sprintf("%s age group: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}

# 1.9  Stratify by sex ----
dat_long <- dat_long %>%
  mutate(
    sex_group = case_when(
      f.31.0.0 == 1 ~ "Male",
      f.31.0.0 == 0 ~ "Female"
    )
  )

sex_strata <- c("Male", "Female")
sex_result <- list()

for (g in sex_strata) {
  dat_sub <- dat_long %>% filter(sex_group == g)
  
  model_sex <- coxph(
    Surv(t_start, t_stop, event) ~ PSO_timevar + 
      f.21022.0.0 + f.21001.0.0 + f.738.0.0 + 
      f.20116.0.0 + f.6138.0.0 + f.189.0.0,
    data = dat_sub
  )
  sex_result[[g]] <- summary(model_sex)
}

cat("\n========== PSO -> IBD: sex-stratified summary ==========\n")
for (g in sex_strata) {
  s <- sex_result[[g]]
  hr <- exp(s$coef["PSO_timevar", "coef"])
  lcl <- exp(s$coef["PSO_timevar", "coef"] - 1.96 * s$coef["PSO_timevar", "se(coef)"])
  ucl <- exp(s$coef["PSO_timevar", "coef"] + 1.96 * s$coef["PSO_timevar", "se(coef)"])
  p <- s$coef["PSO_timevar", "Pr(>|z|)"]
  cat(sprintf("%s: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}


# 1.10  Test exposure interactions with sex and age ----
# Sex.
f_fully <- Surv(t_start, t_stop, event) ~ PSO_timevar *  f.31.0.0  + 
  f.21022.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)

# Age.
f_fully <- Surv(t_start, t_stop, event) ~ PSO_timevar *age_group  + 
  f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)


###### Smoking- and alcohol-stratified analyses.
# ============================================================================
# PSO -> IBD: smoking- and drinking-stratified analyses and multiplicative interaction tests.
# Run immediately after the original code.
# Retain the time-varying PSO exposure and IBD outcome in dat_long.
# ============================================================================

library(survival)


# ==================== Prepare smoking and drinking groups ====================

# Original coding:
# 0 = Never
# 1 = Previous
# 2 = Current
# -3 = Prefer not to answer.
#
# Retain the original recoding of 2 to 1:
# 0 = Never
# 1 = Current or previous
#
# Use an analysis copy without modifying the original dat_long.

required_behavior_cols <- c(
  "t_start", "t_stop", "event", "PSO_timevar",
  "f.20116.0.0", "f.20117.0.0",
  "f.21022.0.0", "f.31.0.0", "f.21001.0.0",
  "f.738.0.0", "f.6138.0.0", "f.189.0.0"
)

missing_behavior_cols <- setdiff(
  required_behavior_cols,
  names(dat_long)
)

if (length(missing_behavior_cols) > 0) {
  stop(
    "dat_long is missing variables:",
    paste(missing_behavior_cols, collapse = ", ")
  )
}

dat_behavior <- as.data.frame(
  dat_long[, required_behavior_cols, drop = FALSE]
)

# Form strata from known status. Retain missing smoking as a category when adjusting for smoking.
recode_behavior01 <- function(x) {
  x <- as.character(x)
  
  out <- rep(NA_character_, length(x))
  out[x %in% "0"] <- "0"
  out[x %in% c("1", "2")] <- "1"
  
  out[is.na(x) | x %in% c("", "-1", "-3", "Missing")] <- "Missing"
  factor(out, levels = c("0", "1", "Missing"))
}

dat_behavior$f.20116.0.0 <- recode_behavior01(
  dat_behavior$f.20116.0.0
)

dat_behavior$f.20117.0.0 <- recode_behavior01(
  dat_behavior$f.20117.0.0
)

# Smoking groups.
dat_behavior$smoking_group <- factor(
  as.character(dat_behavior$f.20116.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)

# Alcohol-consumption groups.
dat_behavior$drinking_group <- factor(
  as.character(dat_behavior$f.20117.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)


# ==================== Specify adjustment variables ====================

# Retain the adjustment set from the existing model.
adjust_common_behavior <- c(
  "f.21022.0.0",   # Age.
  "f.31.0.0",      # Sex.
  "f.21001.0.0",   # BMI
  "f.738.0.0",     # Household income.
  "f.6138.0.0",    # Education.
  "f.189.0.0"      # Townsend deprivation index
)

# Smoking strata: use the shared covariates specified above.
# Alcohol strata: additionally adjust for smoking alongside the covariates above.


# Helper functions.

# P-value display format; saved results retain the original numeric values.
format_behavior_p <- function(x, digits = 4) {
  if (is.na(x)) return("NA")
  if (x < 0.001) return("<0.001")
  
  formatC(x, format = "f", digits = digits)
}

# If a covariate has only one value within a stratum,
# Remove it with a notification to prevent factor-contrast errors.
varying_behavior_covars <- function(data, covars, label) {
  
  constant <- covars[
    vapply(
      covars,
      function(v) length(unique(data[[v]])) < 2L,
      logical(1)
    )
  ]
  
  if (length(constant) > 0) {
    message(
      label,
      ": the following variables are constant in this analysis sample and were removed from the model:",
      paste(constant, collapse = ", ")
    )
  }
  
  setdiff(covars, constant)
}


# Functions for stratified analysis and interaction tests.

run_behavior_stratification <- function(
    group_var,
    adjust_vars,
    label
) {
  
  model_vars <- c(
    "t_start", "t_stop", "event", "PSO_timevar",
    group_var, adjust_vars
  )
  
  data_fit <- dat_behavior[
    , unique(model_vars), drop = FALSE
  ]
  
  # First remove records with missing values in any required variable.
  # Use exactly the same data for models with and without interaction terms.
  data_fit <- droplevels(
    data_fit[complete.cases(data_fit), , drop = FALSE]
  )
  
  if (nrow(data_fit) == 0L) {
    stop(label, ": no complete records available for analysis.")
  }
  
  if (nlevels(data_fit[[group_var]]) != 2L) {
    stop(
      label,
      ": complete records must contain both Never and Current or previous groups."
    )
  }
  
  if (sum(data_fit$event == 1) == 0L) {
    stop(label, ": no outcome events in the analysis sample.")
  }
  
  if (length(unique(data_fit$PSO_timevar)) < 2L) {
    stop(label, ": no variation in PSO_timevar in the analysis sample.")
  }
  
  adjust_global <- varying_behavior_covars(
    data_fit,
    adjust_vars,
    label
  )
  
  groups <- levels(data_fit[[group_var]])
  
  models <- setNames(
    vector("list", length(groups)),
    groups
  )
  
  rows <- vector("list", length(groups))
  
  
  # ---------- Fit separate models within each stratum ----------
  
  for (i in seq_along(groups)) {
    
    g <- groups[i]
    
    data_sub <- droplevels(
      data_fit[
        data_fit[[group_var]] == g,
        ,
        drop = FALSE
      ]
    )
    
    result_row <- data.frame(
      Subgroup = g,
      HR = NA_real_,
      lower95 = NA_real_,
      upper95 = NA_real_,
      P_value = NA_real_,
      Note = "",
      stringsAsFactors = FALSE
    )
    
    if (
      sum(data_sub$event == 1) == 0L ||
      length(unique(data_sub$PSO_timevar)) < 2L
    ) {
      result_row$Note <-
        "No events or no variation in PSO_timevar in this stratum; estimation is unavailable."
      
      rows[[i]] <- result_row
      next
    }
    
    adjust_sub <- varying_behavior_covars(
      data_sub,
      adjust_global,
      paste0(label, " / ", g)
    )
    
    f_sub <- reformulate(
      c("PSO_timevar", adjust_sub),
      response = "Surv(t_start, t_stop, event)"
    )
    
    model_sub <- coxph(
      f_sub,
      data = data_sub,
      ties = "efron",
      na.action = na.fail
    )
    
    models[[g]] <- model_sub
    
    b <- unname(
      coef(model_sub)["PSO_timevar"]
    )
    
    se <- sqrt(
      vcov(model_sub)["PSO_timevar", "PSO_timevar"]
    )
    
    if (
      !is.finite(b) ||
      !is.finite(se) ||
      se <= 0
    ) {
      result_row$Note <-
        "PSO coefficient or standard error is unavailable; check stratum events and model convergence."
      
    } else {
      result_row$HR <- exp(b)
      
      result_row$lower95 <- exp(
        b - qnorm(0.975) * se
      )
      
      result_row$upper95 <- exp(
        b + qnorm(0.975) * se
      )
      
      result_row$P_value <- 2 * pnorm(
        -abs(b / se)
      )
    }
    
    rows[[i]] <- result_row
  }
  
  result <- do.call(rbind, rows)
  
  
  # ---------- Test multiplicative interaction ----------
  
  # Without interaction terms: PSO + stratification variable + covariates.
  f_reduced <- reformulate(
    c("PSO_timevar", group_var, adjust_global),
    response = "Surv(t_start, t_stop, event)"
  )
  
  # With interaction: PSO * stratification variable + covariates.
  f_full <- reformulate(
    c(
      paste("PSO_timevar", group_var, sep = " * "),
      adjust_global
    ),
    response = "Surv(t_start, t_stop, event)"
  )
  
  model_reduced <- coxph(
    f_reduced,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  model_full <- coxph(
    f_full,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  interaction_test <- anova(
    model_reduced,
    model_full,
    test = "Chisq"
  )
  
  p_column <- grep(
    "^Pr",
    names(interaction_test),
    value = TRUE
  )
  
  if (length(p_column) != 1L) {
    stop(label, ": cannot extract the interaction-test P value.")
  }
  
  p_interaction <- as.numeric(
    interaction_test[2, p_column]
  )
  
  
  # ---------- Summarize output ----------
  
  cat(
    "\n========== PSO → IBD ",
    label,
    " stratified summary ==========\n",
    sep = ""
  )
  
  for (i in seq_len(nrow(result))) {
    
    r <- result[i, ]
    
    if (is.na(r$HR)) {
      cat(
        r$Subgroup, ": ", r$Note, "\n",
        sep = ""
      )
      
    } else {
      cat(
        sprintf(
          "%s: HR=%.2f (%.2f-%.2f), p=%s\n",
          r$Subgroup,
          r$HR,
          r$lower95,
          r$upper95,
          format_behavior_p(r$P_value)
        )
      )
    }
  }
  
  cat(
    label,
    " P for interaction = ",
    format_behavior_p(p_interaction, digits = 6),
    "\n",
    sep = ""
  )
  
  list(
    result = result,
    models = models,
    interaction_test = interaction_test,
    p_interaction = p_interaction,
    model_reduced = model_reduced,
    model_full = model_full
  )
}


# Smoking-stratified analyses and interaction tests.

smoking_analysis <- run_behavior_stratification(
  group_var = "smoking_group",
  adjust_vars = adjust_common_behavior,
  label = "Smoking"
)

smoking_result <- smoking_analysis$result
smoking_models <- smoking_analysis$models
smoking_interaction <- smoking_analysis$interaction_test

p_interaction_smoking <- smoking_analysis$p_interaction


# Alcohol-stratified analyses and interaction tests.

drinking_analysis <- run_behavior_stratification(
  group_var = "drinking_group",
  
  # Continue adjusting for smoking in drinking-stratified analyses.
  adjust_vars = c(
    adjust_common_behavior,
    "f.20116.0.0"
  ),
  
  label = "Alcohol"
)

drinking_result <- drinking_analysis$result
drinking_models <- drinking_analysis$models
drinking_interaction <- drinking_analysis$interaction_test

p_interaction_drinking <- drinking_analysis$p_interaction


# ==================== Inspect summary results ====================


# Print stratified results as one text line per row.
print_subgroup_text <- function(result) {
  
  for (i in seq_len(nrow(result))) {
    
    r <- result[i, ]
    
    if (is.na(r$HR)) {
      cat(
        r$Subgroup, ": ", r$Note, "\n",
        sep = ""
      )
      
    } else {
      cat(
        sprintf(
          "%s: HR=%.2f (%.2f-%.2f), p=%.4f\n",
          r$Subgroup,
          r$HR,
          r$lower95,
          r$upper95,
          r$P_value
        )
      )
    }
  }
}


cat("\nPSO→IBD\n")


# Smoking-stratified analysis.

cat("\nSmoking strata:\n")

print_subgroup_text(smoking_result)

cat(
  sprintf(
    "Smoking P for interaction = %.6f\n",
    p_interaction_smoking
  )
)


# Alcohol-stratified analysis.

cat("\nAlcohol strata:\n")

print_subgroup_text(drinking_result)

cat(
  sprintf(
    "Alcohol P for interaction = %.6f\n",
    p_interaction_drinking
  )
)



behavior_interaction_result <- data.frame(
  Subgroup_variable = c(
    "Smoking",
    "Alcohol drinking"
  ),
  
  P_for_interaction = c(
    p_interaction_smoking,
    p_interaction_drinking
  )
)


# 2. PSO → CD ----

# 2.1  Load R packages ----
library(survival)
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(data.table)

# 2.2  Prepare the analysis cohort ----
dat <- prepared_cohort

# 2.3  Convert date fields ----
dat <- dat %>% mutate(across(ends_with("_date"), as.Date))

# 2.4  Define follow-up and events ----
dat <- dat %>%
  mutate(
    end_date = pmin(CD_date, death_date, lost_followup_date, cutoff_date, na.rm = TRUE)
  )
dat$event <- dat$CD_status



###### Smoking and drinking classification.
table(dat$f.20116.0.0, useNA = "ifany")
table(dat$f.20117.0.0, useNA = "ifany")
dat$f.20116.0.0[dat$f.20116.0.0 == 2] <- 1
dat$f.20117.0.0[dat$f.20117.0.0 == 2] <- 1


# 2.5  Construct time-varying exposure intervals ----

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Calculate time from baseline to IBD or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    # Calculate time from baseline to PSO diagnosis, in years.
    t_base2pso <- as.numeric(
      x$PSO_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No PSO, or PSO onset on or after the end of follow-up.
    # PSO_timevar = 0 throughout follow-up.
    
    if (
      is.na(x$PSO_date) ||
      x$PSO_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PSO_timevar = 0
      )
      
      
      # Scenario 2.
      # PSO diagnosed on or before baseline.
      # Exposed to PSO from baseline onward.
      
    } else if (
      x$PSO_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PSO_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # PSO onset during follow-up.
      # Split follow-up into intervals before and after PSO onset.
      
    } else {
      
      # Interval before PSO onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after PSO onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before PSO onset: exposure = 0 and the CD outcome has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2pso,
          PSO_timevar = 0
        ),
        
        # After PSO onset: exposure = 1 and retain the observed CD outcome status.
        data.frame(
          x_after,
          t_start = t_base2pso,
          t_stop = t_base2end,
          PSO_timevar = 1
        )
      )
    }
  }) %>%
  bind_rows()


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# 2.6  Define age groups ----
dat_long <- dat_long %>%
  mutate(
    age_group = case_when(
      f.21022.0.0 < 50 ~ "<50",
      f.21022.0.0 >= 50 & f.21022.0.0 <= 60 ~ "50-60",
      f.21022.0.0 > 60 ~ ">60"
    )
  ) %>%
  mutate(age_group = factor(age_group, levels = c("<50", "50-60", ">60")))

table(dat_long$age_group, useNA = "ifany")

# 2.7  Fit the main model ----
f_fully <- Surv(t_start, t_stop, event) ~ PSO_timevar + 
  f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)

# 2.8  Stratify by age ----
age_strata <- c("<50", "50-60", ">60")
strata_result <- list()

for (g in age_strata) {
  dat_sub <- dat_long %>% filter(age_group == g)
  
  model <- coxph(
    Surv(t_start, t_stop, event) ~ PSO_timevar + 
      f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
      f.20116.0.0 + f.6138.0.0 + f.189.0.0,
    data = dat_sub
  )
  
  strata_result[[g]] <- summary(model)
}

cat("\n========== PSO -> CD: age-stratified summary ==========\n")
for (g in age_strata) {
  s <- strata_result[[g]]
  hr <- exp(s$coef["PSO_timevar", "coef"])
  lcl <- exp(s$coef["PSO_timevar", "coef"] - 1.96 * s$coef["PSO_timevar", "se(coef)"])
  ucl <- exp(s$coef["PSO_timevar", "coef"] + 1.96 * s$coef["PSO_timevar", "se(coef)"])
  p <- s$coef["PSO_timevar", "Pr(>|z|)"]
  cat(sprintf("%s age group: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}

# 2.9  Stratify by sex ----
dat_long <- dat_long %>%
  mutate(
    sex_group = case_when(
      f.31.0.0 == 1 ~ "Male",
      f.31.0.0 == 0 ~ "Female"
    )
  )

sex_strata <- c("Male", "Female")
sex_result <- list()

for (g in sex_strata) {
  dat_sub <- dat_long %>% filter(sex_group == g)
  
  model_sex <- coxph(
    Surv(t_start, t_stop, event) ~ PSO_timevar + 
      f.21022.0.0 + f.21001.0.0 + f.738.0.0 + 
      f.20116.0.0 + f.6138.0.0 + f.189.0.0,
    data = dat_sub
  )
  sex_result[[g]] <- summary(model_sex)
}

cat("\n========== PSO -> CD: sex-stratified summary ==========\n")
for (g in sex_strata) {
  s <- sex_result[[g]]
  hr <- exp(s$coef["PSO_timevar", "coef"])
  lcl <- exp(s$coef["PSO_timevar", "coef"] - 1.96 * s$coef["PSO_timevar", "se(coef)"])
  ucl <- exp(s$coef["PSO_timevar", "coef"] + 1.96 * s$coef["PSO_timevar", "se(coef)"])
  p <- s$coef["PSO_timevar", "Pr(>|z|)"]
  cat(sprintf("%s: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}


# 2.10  Test exposure interactions with sex and age ----
# Sex.
f_fully <- Surv(t_start, t_stop, event) ~ PSO_timevar *  f.31.0.0  + 
  f.21022.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)

# Age.
f_fully <- Surv(t_start, t_stop, event) ~ PSO_timevar *age_group  + 
  f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)


# ============================================================================
# PSO to CD: smoking- and alcohol-stratified analyses and multiplicative interaction tests.
# Run immediately after the original code.
# Retain the time-varying PSO exposure and IBD outcome in dat_long.
# ============================================================================

library(survival)


# ==================== Prepare smoking and drinking groups ====================

# Original coding:
# 0 = Never
# 1 = Previous
# 2 = Current
# -3 = Prefer not to answer.
#
# Retain the original recoding of 2 to 1:
# 0 = Never
# 1 = Current or previous
#
# Use an analysis copy without modifying the original dat_long.

required_behavior_cols <- c(
  "t_start", "t_stop", "event", "PSO_timevar",
  "f.20116.0.0", "f.20117.0.0",
  "f.21022.0.0", "f.31.0.0", "f.21001.0.0",
  "f.738.0.0", "f.6138.0.0", "f.189.0.0"
)

missing_behavior_cols <- setdiff(
  required_behavior_cols,
  names(dat_long)
)

if (length(missing_behavior_cols) > 0) {
  stop(
    "dat_long is missing variables:",
    paste(missing_behavior_cols, collapse = ", ")
  )
}

dat_behavior <- as.data.frame(
  dat_long[, required_behavior_cols, drop = FALSE]
)

# Form strata from known status. Retain missing smoking as a category when adjusting for smoking.
recode_behavior01 <- function(x) {
  x <- as.character(x)
  
  out <- rep(NA_character_, length(x))
  out[x %in% "0"] <- "0"
  out[x %in% c("1", "2")] <- "1"
  
  out[is.na(x) | x %in% c("", "-1", "-3", "Missing")] <- "Missing"
  factor(out, levels = c("0", "1", "Missing"))
}

dat_behavior$f.20116.0.0 <- recode_behavior01(
  dat_behavior$f.20116.0.0
)

dat_behavior$f.20117.0.0 <- recode_behavior01(
  dat_behavior$f.20117.0.0
)

# Smoking groups.
dat_behavior$smoking_group <- factor(
  as.character(dat_behavior$f.20116.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)

# Alcohol-consumption groups.
dat_behavior$drinking_group <- factor(
  as.character(dat_behavior$f.20117.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)


# ==================== Specify adjustment variables ====================

# Retain the adjustment set from the existing model.
adjust_common_behavior <- c(
  "f.21022.0.0",   # Age.
  "f.31.0.0",      # Sex.
  "f.21001.0.0",   # BMI
  "f.738.0.0",     # Household income.
  "f.6138.0.0",    # Education.
  "f.189.0.0"      # Townsend deprivation index
)

# Smoking strata: use the shared covariates specified above.
# Alcohol strata: additionally adjust for smoking alongside the covariates above.


# Helper functions.

# P-value display format; saved results retain the original numeric values.
format_behavior_p <- function(x, digits = 4) {
  if (is.na(x)) return("NA")
  if (x < 0.001) return("<0.001")
  
  formatC(x, format = "f", digits = digits)
}

# If a covariate has only one value within a stratum,
# Remove it with a notification to prevent factor-contrast errors.
varying_behavior_covars <- function(data, covars, label) {
  
  constant <- covars[
    vapply(
      covars,
      function(v) length(unique(data[[v]])) < 2L,
      logical(1)
    )
  ]
  
  if (length(constant) > 0) {
    message(
      label,
      ": the following variables are constant in this analysis sample and were removed from the model:",
      paste(constant, collapse = ", ")
    )
  }
  
  setdiff(covars, constant)
}


# Functions for stratified analysis and interaction tests.

run_behavior_stratification <- function(
    group_var,
    adjust_vars,
    label
) {
  
  model_vars <- c(
    "t_start", "t_stop", "event", "PSO_timevar",
    group_var, adjust_vars
  )
  
  data_fit <- dat_behavior[
    , unique(model_vars), drop = FALSE
  ]
  
  # First remove records with missing values in any required variable.
  # Use exactly the same data for models with and without interaction terms.
  data_fit <- droplevels(
    data_fit[complete.cases(data_fit), , drop = FALSE]
  )
  
  if (nrow(data_fit) == 0L) {
    stop(label, ": no complete records available for analysis.")
  }
  
  if (nlevels(data_fit[[group_var]]) != 2L) {
    stop(
      label,
      ": complete records must contain both Never and Current or previous groups."
    )
  }
  
  if (sum(data_fit$event == 1) == 0L) {
    stop(label, ": no outcome events in the analysis sample.")
  }
  
  if (length(unique(data_fit$PSO_timevar)) < 2L) {
    stop(label, ": no variation in PSO_timevar in the analysis sample.")
  }
  
  adjust_global <- varying_behavior_covars(
    data_fit,
    adjust_vars,
    label
  )
  
  groups <- levels(data_fit[[group_var]])
  
  models <- setNames(
    vector("list", length(groups)),
    groups
  )
  
  rows <- vector("list", length(groups))
  
  
  # ---------- Fit separate models within each stratum ----------
  
  for (i in seq_along(groups)) {
    
    g <- groups[i]
    
    data_sub <- droplevels(
      data_fit[
        data_fit[[group_var]] == g,
        ,
        drop = FALSE
      ]
    )
    
    result_row <- data.frame(
      Subgroup = g,
      HR = NA_real_,
      lower95 = NA_real_,
      upper95 = NA_real_,
      P_value = NA_real_,
      Note = "",
      stringsAsFactors = FALSE
    )
    
    if (
      sum(data_sub$event == 1) == 0L ||
      length(unique(data_sub$PSO_timevar)) < 2L
    ) {
      result_row$Note <-
        "No events or no variation in PSO_timevar in this stratum; estimation is unavailable."
      
      rows[[i]] <- result_row
      next
    }
    
    adjust_sub <- varying_behavior_covars(
      data_sub,
      adjust_global,
      paste0(label, " / ", g)
    )
    
    f_sub <- reformulate(
      c("PSO_timevar", adjust_sub),
      response = "Surv(t_start, t_stop, event)"
    )
    
    model_sub <- coxph(
      f_sub,
      data = data_sub,
      ties = "efron",
      na.action = na.fail
    )
    
    models[[g]] <- model_sub
    
    b <- unname(
      coef(model_sub)["PSO_timevar"]
    )
    
    se <- sqrt(
      vcov(model_sub)["PSO_timevar", "PSO_timevar"]
    )
    
    if (
      !is.finite(b) ||
      !is.finite(se) ||
      se <= 0
    ) {
      result_row$Note <-
        "PSO coefficient or standard error is unavailable; check stratum events and model convergence."
      
    } else {
      result_row$HR <- exp(b)
      
      result_row$lower95 <- exp(
        b - qnorm(0.975) * se
      )
      
      result_row$upper95 <- exp(
        b + qnorm(0.975) * se
      )
      
      result_row$P_value <- 2 * pnorm(
        -abs(b / se)
      )
    }
    
    rows[[i]] <- result_row
  }
  
  result <- do.call(rbind, rows)
  
  
  # ---------- Test multiplicative interaction ----------
  
  # Without interaction terms: PSO + stratification variable + covariates.
  f_reduced <- reformulate(
    c("PSO_timevar", group_var, adjust_global),
    response = "Surv(t_start, t_stop, event)"
  )
  
  # With interaction: PSO * stratification variable + covariates.
  f_full <- reformulate(
    c(
      paste("PSO_timevar", group_var, sep = " * "),
      adjust_global
    ),
    response = "Surv(t_start, t_stop, event)"
  )
  
  model_reduced <- coxph(
    f_reduced,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  model_full <- coxph(
    f_full,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  interaction_test <- anova(
    model_reduced,
    model_full,
    test = "Chisq"
  )
  
  p_column <- grep(
    "^Pr",
    names(interaction_test),
    value = TRUE
  )
  
  if (length(p_column) != 1L) {
    stop(label, ": cannot extract the interaction-test P value.")
  }
  
  p_interaction <- as.numeric(
    interaction_test[2, p_column]
  )
  
  
  # ---------- Summarize output ----------
  
  cat(
    "\n========== PSO → IBD ",
    label,
    " stratified summary ==========\n",
    sep = ""
  )
  
  for (i in seq_len(nrow(result))) {
    
    r <- result[i, ]
    
    if (is.na(r$HR)) {
      cat(
        r$Subgroup, ": ", r$Note, "\n",
        sep = ""
      )
      
    } else {
      cat(
        sprintf(
          "%s: HR=%.2f (%.2f-%.2f), p=%s\n",
          r$Subgroup,
          r$HR,
          r$lower95,
          r$upper95,
          format_behavior_p(r$P_value)
        )
      )
    }
  }
  
  cat(
    label,
    " P for interaction = ",
    format_behavior_p(p_interaction, digits = 6),
    "\n",
    sep = ""
  )
  
  list(
    result = result,
    models = models,
    interaction_test = interaction_test,
    p_interaction = p_interaction,
    model_reduced = model_reduced,
    model_full = model_full
  )
}


# Smoking-stratified analyses and interaction tests.

smoking_analysis <- run_behavior_stratification(
  group_var = "smoking_group",
  adjust_vars = adjust_common_behavior,
  label = "Smoking"
)

smoking_result <- smoking_analysis$result
smoking_models <- smoking_analysis$models
smoking_interaction <- smoking_analysis$interaction_test

p_interaction_smoking <- smoking_analysis$p_interaction


# Alcohol-stratified analyses and interaction tests.

drinking_analysis <- run_behavior_stratification(
  group_var = "drinking_group",
  
  # Continue adjusting for smoking in drinking-stratified analyses.
  adjust_vars = c(
    adjust_common_behavior,
    "f.20116.0.0"
  ),
  
  label = "Alcohol"
)

drinking_result <- drinking_analysis$result
drinking_models <- drinking_analysis$models
drinking_interaction <- drinking_analysis$interaction_test

p_interaction_drinking <- drinking_analysis$p_interaction


# ==================== Inspect summary results ====================


# Print stratified results as one text line per row.
print_subgroup_text <- function(result) {
  
  for (i in seq_len(nrow(result))) {
    
    r <- result[i, ]
    
    if (is.na(r$HR)) {
      cat(
        r$Subgroup, ": ", r$Note, "\n",
        sep = ""
      )
      
    } else {
      cat(
        sprintf(
          "%s: HR=%.2f (%.2f-%.2f), p=%.4f\n",
          r$Subgroup,
          r$HR,
          r$lower95,
          r$upper95,
          r$P_value
        )
      )
    }
  }
}


cat("\nPSO→IBD\n")


# Smoking-stratified analysis.

cat("\nSmoking strata:\n")

print_subgroup_text(smoking_result)

cat(
  sprintf(
    "Smoking P for interaction = %.6f\n",
    p_interaction_smoking
  )
)


# Alcohol-stratified analysis.

cat("\nAlcohol strata:\n")

print_subgroup_text(drinking_result)

cat(
  sprintf(
    "Alcohol P for interaction = %.6f\n",
    p_interaction_drinking
  )
)



behavior_interaction_result <- data.frame(
  Subgroup_variable = c(
    "Smoking",
    "Alcohol drinking"
  ),
  
  P_for_interaction = c(
    p_interaction_smoking,
    p_interaction_drinking
  )
)


# 3. PSO → UC ----

# 3.1  Load R packages ----
library(survival)
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(data.table)

# 3.2  Prepare the analysis cohort ----
dat <- prepared_cohort

# 3.3  Convert date fields ----
dat <- dat %>% mutate(across(ends_with("_date"), as.Date))

# 3.4  Define follow-up and events ----
dat <- dat %>%
  mutate(
    end_date = pmin(UC_date, death_date, lost_followup_date, cutoff_date, na.rm = TRUE)
  )
dat$event <- dat$UC_status



###### Smoking and drinking classification.
table(dat$f.20116.0.0, useNA = "ifany")
table(dat$f.20117.0.0, useNA = "ifany")
dat$f.20116.0.0[dat$f.20116.0.0 == 2] <- 1
dat$f.20117.0.0[dat$f.20117.0.0 == 2] <- 1


# 3.5  Construct time-varying exposure intervals ----

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Calculate time from baseline to IBD or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    # Calculate time from baseline to PSO diagnosis, in years.
    t_base2pso <- as.numeric(
      x$PSO_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No PSO, or PSO onset on or after the end of follow-up.
    # PSO_timevar = 0 throughout follow-up.
    
    if (
      is.na(x$PSO_date) ||
      x$PSO_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PSO_timevar = 0
      )
      
      
      # Scenario 2.
      # PSO diagnosed on or before baseline.
      # Exposed to PSO from baseline onward.
      
    } else if (
      x$PSO_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PSO_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # PSO onset during follow-up.
      # Split follow-up into intervals before and after PSO onset.
      
    } else {
      
      # Interval before PSO onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after PSO onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before PSO onset: exposure = 0 and the CD outcome has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2pso,
          PSO_timevar = 0
        ),
        
        # After PSO onset: exposure = 1 and retain the observed CD outcome status.
        data.frame(
          x_after,
          t_start = t_base2pso,
          t_stop = t_base2end,
          PSO_timevar = 1
        )
      )
    }
  }) %>%
  bind_rows()


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# 3.6  Define age groups ----
dat_long <- dat_long %>%
  mutate(
    age_group = case_when(
      f.21022.0.0 < 50 ~ "<50",
      f.21022.0.0 >= 50 & f.21022.0.0 <= 60 ~ "50-60",
      f.21022.0.0 > 60 ~ ">60"
    )
  ) %>%
  mutate(age_group = factor(age_group, levels = c("<50", "50-60", ">60")))

table(dat_long$age_group, useNA = "ifany")

# 3.7  Fit the main model ----
f_fully <- Surv(t_start, t_stop, event) ~ PSO_timevar + 
  f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)

# 3.8  Stratify by age ----
age_strata <- c("<50", "50-60", ">60")
strata_result <- list()

for (g in age_strata) {
  dat_sub <- dat_long %>% filter(age_group == g)
  
  model <- coxph(
    Surv(t_start, t_stop, event) ~ PSO_timevar + 
      f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
      f.20116.0.0 + f.6138.0.0 + f.189.0.0,
    data = dat_sub
  )
  
  strata_result[[g]] <- summary(model)
}

cat("\n========== PSO -> UC: age-stratified summary ==========\n")
for (g in age_strata) {
  s <- strata_result[[g]]
  hr <- exp(s$coef["PSO_timevar", "coef"])
  lcl <- exp(s$coef["PSO_timevar", "coef"] - 1.96 * s$coef["PSO_timevar", "se(coef)"])
  ucl <- exp(s$coef["PSO_timevar", "coef"] + 1.96 * s$coef["PSO_timevar", "se(coef)"])
  p <- s$coef["PSO_timevar", "Pr(>|z|)"]
  cat(sprintf("%s age group: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}

# 3.9  Stratify by sex ----
dat_long <- dat_long %>%
  mutate(
    sex_group = case_when(
      f.31.0.0 == 1 ~ "Male",
      f.31.0.0 == 0 ~ "Female"
    )
  )

sex_strata <- c("Male", "Female")
sex_result <- list()

for (g in sex_strata) {
  dat_sub <- dat_long %>% filter(sex_group == g)
  
  model_sex <- coxph(
    Surv(t_start, t_stop, event) ~ PSO_timevar + 
      f.21022.0.0 + f.21001.0.0 + f.738.0.0 + 
      f.20116.0.0 + f.6138.0.0 + f.189.0.0,
    data = dat_sub
  )
  sex_result[[g]] <- summary(model_sex)
}

cat("\n========== PSO -> UC: sex-stratified summary ==========\n")
for (g in sex_strata) {
  s <- sex_result[[g]]
  hr <- exp(s$coef["PSO_timevar", "coef"])
  lcl <- exp(s$coef["PSO_timevar", "coef"] - 1.96 * s$coef["PSO_timevar", "se(coef)"])
  ucl <- exp(s$coef["PSO_timevar", "coef"] + 1.96 * s$coef["PSO_timevar", "se(coef)"])
  p <- s$coef["PSO_timevar", "Pr(>|z|)"]
  cat(sprintf("%s: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}


# 3.10  Test exposure interactions with sex and age ----
# Sex.
f_fully <- Surv(t_start, t_stop, event) ~ PSO_timevar *  f.31.0.0  + 
  f.21022.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)

# Age.
f_fully <- Surv(t_start, t_stop, event) ~ PSO_timevar *age_group  + 
  f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)


# ============================================================================
# PSO to UC: smoking- and alcohol-stratified analyses and multiplicative interaction tests.
# Run immediately after the original code.
# Retain the time-varying PSO exposure and IBD outcome in dat_long.
# ============================================================================

library(survival)


# ==================== Prepare smoking and drinking groups ====================

# Original coding:
# 0 = Never
# 1 = Previous
# 2 = Current
# -3 = Prefer not to answer.
#
# Retain the original recoding of 2 to 1:
# 0 = Never
# 1 = Current or previous
#
# Use an analysis copy without modifying the original dat_long.

required_behavior_cols <- c(
  "t_start", "t_stop", "event", "PSO_timevar",
  "f.20116.0.0", "f.20117.0.0",
  "f.21022.0.0", "f.31.0.0", "f.21001.0.0",
  "f.738.0.0", "f.6138.0.0", "f.189.0.0"
)

missing_behavior_cols <- setdiff(
  required_behavior_cols,
  names(dat_long)
)

if (length(missing_behavior_cols) > 0) {
  stop(
    "dat_long is missing variables:",
    paste(missing_behavior_cols, collapse = ", ")
  )
}

dat_behavior <- as.data.frame(
  dat_long[, required_behavior_cols, drop = FALSE]
)

# Form strata from known status. Retain missing smoking as a category when adjusting for smoking.
recode_behavior01 <- function(x) {
  x <- as.character(x)
  
  out <- rep(NA_character_, length(x))
  out[x %in% "0"] <- "0"
  out[x %in% c("1", "2")] <- "1"
  
  out[is.na(x) | x %in% c("", "-1", "-3", "Missing")] <- "Missing"
  factor(out, levels = c("0", "1", "Missing"))
}

dat_behavior$f.20116.0.0 <- recode_behavior01(
  dat_behavior$f.20116.0.0
)

dat_behavior$f.20117.0.0 <- recode_behavior01(
  dat_behavior$f.20117.0.0
)

# Smoking groups.
dat_behavior$smoking_group <- factor(
  as.character(dat_behavior$f.20116.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)

# Alcohol-consumption groups.
dat_behavior$drinking_group <- factor(
  as.character(dat_behavior$f.20117.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)


# ==================== Specify adjustment variables ====================

# Retain the adjustment set from the existing model.
adjust_common_behavior <- c(
  "f.21022.0.0",   # Age.
  "f.31.0.0",      # Sex.
  "f.21001.0.0",   # BMI
  "f.738.0.0",     # Household income.
  "f.6138.0.0",    # Education.
  "f.189.0.0"      # Townsend deprivation index
)

# Smoking strata: use the shared covariates specified above.
# Alcohol strata: additionally adjust for smoking alongside the covariates above.


# Helper functions.

# P-value display format; saved results retain the original numeric values.
format_behavior_p <- function(x, digits = 4) {
  if (is.na(x)) return("NA")
  if (x < 0.001) return("<0.001")
  
  formatC(x, format = "f", digits = digits)
}

# If a covariate has only one value within a stratum,
# Remove it with a notification to prevent factor-contrast errors.
varying_behavior_covars <- function(data, covars, label) {
  
  constant <- covars[
    vapply(
      covars,
      function(v) length(unique(data[[v]])) < 2L,
      logical(1)
    )
  ]
  
  if (length(constant) > 0) {
    message(
      label,
      ": the following variables are constant in this analysis sample and were removed from the model:",
      paste(constant, collapse = ", ")
    )
  }
  
  setdiff(covars, constant)
}


# Functions for stratified analysis and interaction tests.

run_behavior_stratification <- function(
    group_var,
    adjust_vars,
    label
) {
  
  model_vars <- c(
    "t_start", "t_stop", "event", "PSO_timevar",
    group_var, adjust_vars
  )
  
  data_fit <- dat_behavior[
    , unique(model_vars), drop = FALSE
  ]
  
  # First remove records with missing values in any required variable.
  # Use exactly the same data for models with and without interaction terms.
  data_fit <- droplevels(
    data_fit[complete.cases(data_fit), , drop = FALSE]
  )
  
  if (nrow(data_fit) == 0L) {
    stop(label, ": no complete records available for analysis.")
  }
  
  if (nlevels(data_fit[[group_var]]) != 2L) {
    stop(
      label,
      ": complete records must contain both Never and Current or previous groups."
    )
  }
  
  if (sum(data_fit$event == 1) == 0L) {
    stop(label, ": no outcome events in the analysis sample.")
  }
  
  if (length(unique(data_fit$PSO_timevar)) < 2L) {
    stop(label, ": no variation in PSO_timevar in the analysis sample.")
  }
  
  adjust_global <- varying_behavior_covars(
    data_fit,
    adjust_vars,
    label
  )
  
  groups <- levels(data_fit[[group_var]])
  
  models <- setNames(
    vector("list", length(groups)),
    groups
  )
  
  rows <- vector("list", length(groups))
  
  
  # ---------- Fit separate models within each stratum ----------
  
  for (i in seq_along(groups)) {
    
    g <- groups[i]
    
    data_sub <- droplevels(
      data_fit[
        data_fit[[group_var]] == g,
        ,
        drop = FALSE
      ]
    )
    
    result_row <- data.frame(
      Subgroup = g,
      HR = NA_real_,
      lower95 = NA_real_,
      upper95 = NA_real_,
      P_value = NA_real_,
      Note = "",
      stringsAsFactors = FALSE
    )
    
    if (
      sum(data_sub$event == 1) == 0L ||
      length(unique(data_sub$PSO_timevar)) < 2L
    ) {
      result_row$Note <-
        "No events or no variation in PSO_timevar in this stratum; estimation is unavailable."
      
      rows[[i]] <- result_row
      next
    }
    
    adjust_sub <- varying_behavior_covars(
      data_sub,
      adjust_global,
      paste0(label, " / ", g)
    )
    
    f_sub <- reformulate(
      c("PSO_timevar", adjust_sub),
      response = "Surv(t_start, t_stop, event)"
    )
    
    model_sub <- coxph(
      f_sub,
      data = data_sub,
      ties = "efron",
      na.action = na.fail
    )
    
    models[[g]] <- model_sub
    
    b <- unname(
      coef(model_sub)["PSO_timevar"]
    )
    
    se <- sqrt(
      vcov(model_sub)["PSO_timevar", "PSO_timevar"]
    )
    
    if (
      !is.finite(b) ||
      !is.finite(se) ||
      se <= 0
    ) {
      result_row$Note <-
        "PSO coefficient or standard error is unavailable; check stratum events and model convergence."
      
    } else {
      result_row$HR <- exp(b)
      
      result_row$lower95 <- exp(
        b - qnorm(0.975) * se
      )
      
      result_row$upper95 <- exp(
        b + qnorm(0.975) * se
      )
      
      result_row$P_value <- 2 * pnorm(
        -abs(b / se)
      )
    }
    
    rows[[i]] <- result_row
  }
  
  result <- do.call(rbind, rows)
  
  
  # ---------- Test multiplicative interaction ----------
  
  # Without interaction terms: PSO + stratification variable + covariates.
  f_reduced <- reformulate(
    c("PSO_timevar", group_var, adjust_global),
    response = "Surv(t_start, t_stop, event)"
  )
  
  # With interaction: PSO * stratification variable + covariates.
  f_full <- reformulate(
    c(
      paste("PSO_timevar", group_var, sep = " * "),
      adjust_global
    ),
    response = "Surv(t_start, t_stop, event)"
  )
  
  model_reduced <- coxph(
    f_reduced,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  model_full <- coxph(
    f_full,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  interaction_test <- anova(
    model_reduced,
    model_full,
    test = "Chisq"
  )
  
  p_column <- grep(
    "^Pr",
    names(interaction_test),
    value = TRUE
  )
  
  if (length(p_column) != 1L) {
    stop(label, ": cannot extract the interaction-test P value.")
  }
  
  p_interaction <- as.numeric(
    interaction_test[2, p_column]
  )
  
  
  # ---------- Summarize output ----------
  
  cat(
    "\n========== PSO → IBD ",
    label,
    " stratified summary ==========\n",
    sep = ""
  )
  
  for (i in seq_len(nrow(result))) {
    
    r <- result[i, ]
    
    if (is.na(r$HR)) {
      cat(
        r$Subgroup, ": ", r$Note, "\n",
        sep = ""
      )
      
    } else {
      cat(
        sprintf(
          "%s: HR=%.2f (%.2f-%.2f), p=%s\n",
          r$Subgroup,
          r$HR,
          r$lower95,
          r$upper95,
          format_behavior_p(r$P_value)
        )
      )
    }
  }
  
  cat(
    label,
    " P for interaction = ",
    format_behavior_p(p_interaction, digits = 6),
    "\n",
    sep = ""
  )
  
  list(
    result = result,
    models = models,
    interaction_test = interaction_test,
    p_interaction = p_interaction,
    model_reduced = model_reduced,
    model_full = model_full
  )
}


# Smoking-stratified analyses and interaction tests.

smoking_analysis <- run_behavior_stratification(
  group_var = "smoking_group",
  adjust_vars = adjust_common_behavior,
  label = "Smoking"
)

smoking_result <- smoking_analysis$result
smoking_models <- smoking_analysis$models
smoking_interaction <- smoking_analysis$interaction_test

p_interaction_smoking <- smoking_analysis$p_interaction


# Alcohol-stratified analyses and interaction tests.

drinking_analysis <- run_behavior_stratification(
  group_var = "drinking_group",
  
  # Continue adjusting for smoking in drinking-stratified analyses.
  adjust_vars = c(
    adjust_common_behavior,
    "f.20116.0.0"
  ),
  
  label = "Alcohol"
)

drinking_result <- drinking_analysis$result
drinking_models <- drinking_analysis$models
drinking_interaction <- drinking_analysis$interaction_test

p_interaction_drinking <- drinking_analysis$p_interaction


# ==================== Inspect summary results ====================


# Print stratified results as one text line per row.
print_subgroup_text <- function(result) {
  
  for (i in seq_len(nrow(result))) {
    
    r <- result[i, ]
    
    if (is.na(r$HR)) {
      cat(
        r$Subgroup, ": ", r$Note, "\n",
        sep = ""
      )
      
    } else {
      cat(
        sprintf(
          "%s: HR=%.2f (%.2f-%.2f), p=%.4f\n",
          r$Subgroup,
          r$HR,
          r$lower95,
          r$upper95,
          r$P_value
        )
      )
    }
  }
}


cat("\nPSO→IBD\n")


# Smoking-stratified analysis.

cat("\nSmoking strata:\n")

print_subgroup_text(smoking_result)

cat(
  sprintf(
    "Smoking P for interaction = %.6f\n",
    p_interaction_smoking
  )
)


# Alcohol-stratified analysis.

cat("\nAlcohol strata:\n")

print_subgroup_text(drinking_result)

cat(
  sprintf(
    "Alcohol P for interaction = %.6f\n",
    p_interaction_drinking
  )
)



behavior_interaction_result <- data.frame(
  Subgroup_variable = c(
    "Smoking",
    "Alcohol drinking"
  ),
  
  P_for_interaction = c(
    p_interaction_smoking,
    p_interaction_drinking
  )
)



# ==== Stage 11 | ibd to pso stratified ====
# 4. IBD → PSO ----

# 4.1  Load R packages ----
library(survival)
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(data.table)

# 4.2  Prepare the analysis cohort ----
dat <- read.table(study_input("ukb_ibd_pso_final.txt"), header = TRUE, sep = "\t")
prepared_cohort <- prepare_model_covariates(dat, numeric_from_labels = TRUE)
dat <- prepared_cohort

# 4.3  Convert date fields ----
dat <- dat %>% mutate(across(ends_with("_date"), as.Date))
# 4.4  Define follow-up and events ----
dat <- dat %>%
  mutate(
    end_date = pmin(PSO_date, death_date, lost_followup_date, cutoff_date, na.rm = TRUE)
  )

dat$event <- dat$PSO_status


# 4.5  Construct time-varying exposure intervals ----
# 0 before IBD onset; 1 after IBD onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to PSO onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    # Time from baseline to the first IBD diagnosis, in years.
    t_base2ibd <- as.numeric(
      x$IBD_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No IBD, or IBD occurs on or after the PSO/censoring date.
    # Treat the participant as unexposed throughout follow-up.
    
    if (
      is.na(x$IBD_date) ||
      x$IBD_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        IBD_timevar = 0
      )
      
      
      # Scenario 2.
      # IBD diagnosed on or before baseline.
      # IBD exposure is present from baseline.
      
    } else if (
      x$IBD_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        IBD_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # IBD occurs during follow-up.
      # Split into intervals before and after IBD onset.
      
    } else {
      
      # Before IBD onset: the final PSO event has not occurred.
      x_before <- x
      x_before$event <- 0
      
      # After IBD onset: retain the observed PSO outcome.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before IBD onset.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2ibd,
          IBD_timevar = 0
        ),
        
        # After IBD onset.
        data.frame(
          x_after,
          t_start = t_base2ibd,
          t_stop = t_base2end,
          IBD_timevar = 1
        )
      )
    }
  }) %>%
  bind_rows()


# Remove intervals that are missing or have zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# 4.6  Define age groups ----
dat_long <- dat_long %>%
  mutate(
    age_group = case_when(
      f.21022.0.0 < 50 ~ "<50",
      f.21022.0.0 >= 50 & f.21022.0.0 <= 60 ~ "50-60",
      f.21022.0.0 > 60 ~ ">60"
    )
  ) %>%
  mutate(age_group = factor(age_group, levels = c("<50", "50-60", ">60")))

table(dat_long$age_group, useNA = "ifany")

# 4.7  Fit the main model ----
f_fully <- Surv(t_start, t_stop, event) ~ IBD_timevar + 
  f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)

# 4.8  Stratify by age ----
age_strata <- c("<50", "50-60", ">60")
strata_result <- list()

for (g in age_strata) {
  dat_sub <- dat_long %>% filter(age_group == g)
  
  model <- coxph(
    Surv(t_start, t_stop, event) ~ IBD_timevar + 
      f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
      f.20116.0.0 + f.6138.0.0 + f.189.0.0,
    data = dat_sub
  )
  
  strata_result[[g]] <- summary(model)
  
  cat("\n====================================\n")
  cat("Age group:", g, "\n")
  print(model)
}

# Display summary results for transfer to slides or the manuscript.
cat("\n\n========== Stratified results summary ==========\n")
for (g in age_strata) {
  s <- strata_result[[g]]
  hr <- exp(s$coef["IBD_timevar", "coef"])
  lcl <- exp(s$coef["IBD_timevar", "coef"] - 1.96 * s$coef["IBD_timevar", "se(coef)"])
  ucl <- exp(s$coef["IBD_timevar", "coef"] + 1.96 * s$coef["IBD_timevar", "se(coef)"])
  p <- s$coef["IBD_timevar", "Pr(>|z|)"]
  
  cat(sprintf("%s age group: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}


# 4.9  Stratify by sex ----
# Variable coding stated in the original comment: f.31.0.0, 1 = Male, 2 = Female (described there as the UKB standard).

# Create sex groups.
dat_long <- dat_long %>%
  mutate(
    sex_group = case_when(
      f.31.0.0 == 1 ~ "Male",
      f.31.0.0 == 0 ~ "Female"
    )
  )

# Inspect the groups.
table(dat_long$sex_group, useNA = "ifany")

# Sex-stratified, fully adjusted Cox models, using the main-model specification.
sex_strata <- c("Male", "Female")
sex_result <- list()

for (g in sex_strata) {
  dat_sub <- dat_long %>% filter(sex_group == g)
  
  # Use the same model as in the main analysis and age-stratified analyses.
  model_sex <- coxph(
    Surv(t_start, t_stop, event) ~ IBD_timevar + 
      f.21022.0.0 +    # Age.
      f.21001.0.0 +    # BMI
      f.738.0.0 +      # Smoking.
      f.20116.0.0 +    # Income.
      f.6138.0.0 +     # Education.
      f.189.0.0,       # Deprivation index.
    data = dat_sub
  )
  
  sex_result[[g]] <- summary(model_sex)
  
  cat("\n====================================\n")
  cat("Sex group:", g, "\n")
  print(summary(model_sex))
}

# Print summary results for the presentation or manuscript.
cat("\n\n========== Sex-stratified results (IBD -> PSO HRs) ==========\n")
for (g in sex_strata) {
  s <- sex_result[[g]]
  hr <- exp(s$coef["IBD_timevar", "coef"])
  lcl <- exp(s$coef["IBD_timevar", "coef"] - 1.96 * s$coef["IBD_timevar", "se(coef)"])
  ucl <- exp(s$coef["IBD_timevar", "coef"] + 1.96 * s$coef["IBD_timevar", "se(coef)"])
  p <- s$coef["IBD_timevar", "Pr(>|z|)"]
  
  cat(sprintf("%s: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}


# 4.10  Test exposure interactions with sex and age ----
# Sex.
f_fully <- Surv(t_start, t_stop, event) ~ IBD_timevar *  f.31.0.0  + 
  f.21022.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)

# Age.
f_fully <- Surv(t_start, t_stop, event) ~ IBD_timevar *age_group  + 
  f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)


# ============================================================================
# IBD → PSO / PsA / Non_PsA
# Smoking- and alcohol-stratified analyses and multiplicative interaction tests.
#
# Run after the time-varying Cox code for the corresponding outcome.
# Use the current dat_long without redefining outcomes or follow-up time.
# ============================================================================

library(survival)


# Check these two lines before each run.

# Actual name of the time-varying IBD exposure variable.
exposure_var <- "IBD_timevar"

# Outcome represented in the current dat_long.
# May be set to "PSO", "PsA", or "Non_PsA".
outcome_name <- "PSO"

# Note:
# Before switching outcomes, rerun the original code for that outcome to rebuild dat_long.
# Changing outcome_name alone does not change event or follow-up time.


# Define adjustment variables and analysis data.

# Retain the supplied adjustment set:
# Age, sex, BMI, household income, education and Townsend deprivation index.
# Modify this adjustment set if a different set is used in the reverse-direction main model.
adjust_common_behavior <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21001.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.189.0.0"
)

required_behavior_cols <- unique(
  c(
    "t_start",
    "t_stop",
    "event",
    exposure_var,
    "f.20116.0.0",
    "f.20117.0.0",
    adjust_common_behavior
  )
)

missing_behavior_cols <- setdiff(
  required_behavior_cols,
  names(dat_long)
)

if (length(missing_behavior_cols) > 0) {
  stop(
    "dat_long is missing variables:",
    paste(missing_behavior_cols, collapse = ", "),
    ". Confirm that the current outcome model has been fitted and check exposure_var."
  )
}

# Use an analysis copy without modifying the original dat_long.
dat_behavior <- as.data.frame(
  dat_long[, required_behavior_cols, drop = FALSE]
)

# Convert 0/1 factors or logical variables to numeric values.
# Ensure that the time-varying IBD exposure coefficient can be extracted correctly.
as_binary01_behavior <- function(x, variable) {
  
  if (is.logical(x)) {
    x <- as.integer(x)
  }
  
  x <- as.character(x)
  
  invalid <- unique(
    x[!is.na(x) & !x %in% c("0", "1")]
  )
  
  if (length(invalid) > 0) {
    stop(
      variable,
      " must be coded as 0/1; found:",
      paste(invalid, collapse = ", ")
    )
  }
  
  as.numeric(x)
}

dat_behavior[[exposure_var]] <- as_binary01_behavior(
  dat_behavior[[exposure_var]],
  exposure_var
)

dat_behavior$event <- as_binary01_behavior(
  dat_behavior$event,
  "event"
)

if (
  !is.numeric(dat_behavior$t_start) ||
  !is.numeric(dat_behavior$t_stop)
) {
  stop("t_start and t_stop must be numeric follow-up times.")
}

if (
  any(
    dat_behavior$t_stop <= dat_behavior$t_start,
    na.rm = TRUE
  )
) {
  stop("dat_long contains intervals with t_stop <= t_start; check the time-varying data.")
}


# ==================== Binary smoking and drinking categories ====================

# Retain the original grouping:
# 0 = Never
# 1/2 = Current or previous
# Treat -3, NA, and other invalid values as missing.

recode_behavior01 <- function(x) {
  x <- as.character(x)
  
  out <- rep(NA_character_, length(x))
  out[x %in% "0"] <- "0"
  out[x %in% c("1", "2")] <- "1"
  
  out[is.na(x) | x %in% c("", "-1", "-3", "Missing")] <- "Missing"
  factor(out, levels = c("0", "1", "Missing"))
}

dat_behavior$f.20116.0.0 <- recode_behavior01(
  dat_behavior$f.20116.0.0
)

dat_behavior$f.20117.0.0 <- recode_behavior01(
  dat_behavior$f.20117.0.0
)

dat_behavior$smoking_group <- factor(
  as.character(dat_behavior$f.20116.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)

dat_behavior$drinking_group <- factor(
  as.character(dat_behavior$f.20117.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)


# Helper functions.

# Remove covariates that are constant within the analysis sample and issue a message.
varying_behavior_covars <- function(data, covars, label) {
  
  constant <- covars[
    vapply(
      covars,
      function(v) length(unique(data[[v]])) < 2L,
      logical(1)
    )
  ]
  
  if (length(constant) > 0) {
    message(
      label,
      ": the following variables are constant in this sample and were removed:",
      paste(constant, collapse = ", ")
    )
  }
  
  setdiff(covars, constant)
}


# Functions for stratified analysis and interaction tests.

run_ibd_behavior_stratification <- function(
    data,
    exposure_var,
    group_var,
    adjust_vars,
    label
) {
  
  # Exclude the stratification variable and its corresponding original field from within-stratum adjustment.
  own_group_field <- switch(
    group_var,
    smoking_group = "f.20116.0.0",
    drinking_group = "f.20117.0.0"
  )
  
  adjust_vars <- setdiff(
    adjust_vars,
    c(exposure_var, group_var, own_group_field)
  )
  
  model_vars <- unique(
    c(
      "t_start", "t_stop", "event",
      exposure_var, group_var, adjust_vars
    )
  )
  
  data_fit <- data[, model_vars, drop = FALSE]
  
  # Use a common complete-case dataset:
  # Use exactly the same data for models with and without interaction terms.
  data_fit <- droplevels(
    data_fit[complete.cases(data_fit), , drop = FALSE]
  )
  
  if (nrow(data_fit) == 0L) {
    stop(label, ": no complete records.")
  }
  
  if (nlevels(data_fit[[group_var]]) != 2L) {
    stop(label, ": complete records must contain both groups.")
  }
  
  if (sum(data_fit$event == 1) == 0L) {
    stop(label, ": no outcome events.")
  }
  
  if (length(unique(data_fit[[exposure_var]])) < 2L) {
    stop(label, "：", exposure_var, " has no variation.")
  }
  
  adjust_global <- varying_behavior_covars(
    data_fit,
    adjust_vars,
    label
  )
  
  groups <- levels(data_fit[[group_var]])
  
  models <- setNames(
    vector("list", length(groups)),
    groups
  )
  
  rows <- vector("list", length(groups))
  
  
  # Estimate the IBD HR, 95% CI and P value within each stratum.
  
  for (i in seq_along(groups)) {
    
    g <- groups[i]
    
    data_sub <- droplevels(
      data_fit[
        data_fit[[group_var]] == g,
        ,
        drop = FALSE
      ]
    )
    
    result_row <- data.frame(
      Subgroup = g,
      HR = NA_real_,
      lower95 = NA_real_,
      upper95 = NA_real_,
      P_value = NA_real_,
      Note = "",
      stringsAsFactors = FALSE
    )
    
    if (
      sum(data_sub$event == 1) == 0L ||
      length(unique(data_sub[[exposure_var]])) < 2L
    ) {
      result_row$Note <-
        "No events or no variation in IBD exposure in this stratum; estimation is unavailable."
      
      rows[[i]] <- result_row
      next
    }
    
    adjust_sub <- varying_behavior_covars(
      data_sub,
      adjust_global,
      paste0(label, " / ", g)
    )
    
    f_sub <- reformulate(
      c(exposure_var, adjust_sub),
      response = "Surv(t_start, t_stop, event)"
    )
    
    model_sub <- coxph(
      f_sub,
      data = data_sub,
      ties = "efron",
      na.action = na.fail
    )
    
    models[[g]] <- model_sub
    
    # Extract the coefficient for the currently specified IBD exposure.
    b <- unname(
      coef(model_sub)[exposure_var]
    )
    
    se <- sqrt(
      vcov(model_sub)[exposure_var, exposure_var]
    )
    
    if (
      !is.finite(b) ||
      !is.finite(se) ||
      se <= 0
    ) {
      result_row$Note <-
        "IBD coefficient or standard error is unavailable; check the model."
      
    } else {
      
      ci <- exp(
        b + c(-1, 1) * qnorm(0.975) * se
      )
      
      if (
        !all(is.finite(ci)) ||
        any(ci <= 0) ||
        !is.finite(exp(b))
      ) {
        result_row$Note <-
          "Confidence interval cannot be estimated reliably; check event counts and model convergence."
        
      } else {
        result_row$HR <- exp(b)
        result_row$lower95 <- ci[1]
        result_row$upper95 <- ci[2]
        result_row$P_value <- 2 * pnorm(-abs(b / se))
      }
    }
    
    rows[[i]] <- result_row
  }
  
  result <- do.call(rbind, rows)
  
  
  # Overall multiplicative interaction test.
  
  # Without interaction terms.
  f_reduced <- reformulate(
    c(exposure_var, group_var, adjust_global),
    response = "Surv(t_start, t_stop, event)"
  )
  
  # Include an IBD x smoking or alcohol interaction term.
  f_full <- reformulate(
    c(
      paste(exposure_var, group_var, sep = " * "),
      adjust_global
    ),
    response = "Surv(t_start, t_stop, event)"
  )
  
  model_reduced <- coxph(
    f_reduced,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  model_full <- coxph(
    f_full,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  interaction_test <- anova(
    model_reduced,
    model_full,
    test = "Chisq"
  )
  
  p_column <- grep(
    "^Pr",
    names(interaction_test),
    value = TRUE
  )
  
  if (length(p_column) != 1L) {
    stop(label, ": cannot extract the interaction P value.")
  }
  
  list(
    result = result,
    models = models,
    interaction_test = interaction_test,
    p_interaction = as.numeric(
      interaction_test[2, p_column]
    ),
    model_reduced = model_reduced,
    model_full = model_full
  )
}


# Smoking-stratified analyses and interaction tests.

smoking_analysis <- run_ibd_behavior_stratification(
  data = dat_behavior,
  exposure_var = exposure_var,
  group_var = "smoking_group",
  
  # Age, sex, BMI, income, education, and Townsend deprivation index.
  adjust_vars = adjust_common_behavior,
  
  label = "Smoking"
)

smoking_result <- smoking_analysis$result
smoking_models <- smoking_analysis$models
smoking_interaction <- smoking_analysis$interaction_test

p_interaction_smoking <- smoking_analysis$p_interaction


# Alcohol-stratified analyses and interaction tests.

drinking_analysis <- run_ibd_behavior_stratification(
  data = dat_behavior,
  exposure_var = exposure_var,
  group_var = "drinking_group",
  
  # Adjust additionally for smoking alongside the common covariates.
  adjust_vars = c(
    adjust_common_behavior,
    "f.20116.0.0"
  ),
  
  label = "Alcohol"
)

drinking_result <- drinking_analysis$result
drinking_models <- drinking_analysis$models
drinking_interaction <- drinking_analysis$interaction_test

p_interaction_drinking <- drinking_analysis$p_interaction


# ==================== Print text output row by row ====================

print_subgroup_text <- function(result) {
  
  for (i in seq_len(nrow(result))) {
    
    r <- result[i, ]
    
    if (is.na(r$HR)) {
      cat(
        r$Subgroup, ": ", r$Note, "\n",
        sep = ""
      )
      
    } else {
      cat(
        sprintf(
          "%s: HR=%.2f (%.2f-%.2f), p=%.4f\n",
          r$Subgroup,
          r$HR,
          r$lower95,
          r$upper95,
          r$P_value
        )
      )
    }
  }
}

cat("\nIBD\u2192", outcome_name, "\n", sep = "")

cat("\nSmoking strata:\n")
print_subgroup_text(smoking_result)

cat(
  sprintf(
    "Smoking P for interaction = %.6f\n",
    p_interaction_smoking
  )
)

cat("\nAlcohol strata:\n")
print_subgroup_text(drinking_result)

cat(
  sprintf(
    "Alcohol P for interaction = %.6f\n",
    p_interaction_drinking
  )
)

# Store the unrounded interaction P value without immediately printing the table.
behavior_interaction_result <- data.frame(
  Outcome = outcome_name,
  
  Subgroup_variable = c(
    "Smoking",
    "Alcohol drinking"
  ),
  
  P_for_interaction = c(
    p_interaction_smoking,
    p_interaction_drinking
  )
)


# Save results by outcome.

# Save the three outcomes separately to prevent overwriting.
if (!exists("ibd_behavior_results", inherits = FALSE)) {
  ibd_behavior_results <- list()
}

if (!is.list(ibd_behavior_results)) {
  stop("ibd_behavior_results must be a list.")
}

ibd_behavior_results[[outcome_name]] <- list(
  exposure_var = exposure_var,
  smoking = smoking_analysis,
  drinking = drinking_analysis,
  interaction = behavior_interaction_result
)




# 5. IBD → PsA ----

# 5.1  Load R packages ----
library(survival)
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(data.table)

# 5.2  Prepare the analysis cohort ----
dat <- prepared_cohort

# 5.3  Convert date fields ----
dat <- dat %>% mutate(across(ends_with("_date"), as.Date))

# 5.4  Define follow-up and events ----
dat <- dat %>%
  mutate(
    end_date = pmin(PsA_date, death_date, lost_followup_date, cutoff_date, na.rm = TRUE)
  )

dat$event <- dat$PsA_status  # Outcome: Incident PsA.



# 5.5  Construct time-varying exposure intervals ----
# 0 before IBD onset; 1 after IBD onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to PSO onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    # Time from baseline to the first IBD diagnosis, in years.
    t_base2ibd <- as.numeric(
      x$IBD_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No IBD, or IBD occurs on or after the PSO/censoring date.
    # Treat the participant as unexposed throughout follow-up.
    
    if (
      is.na(x$IBD_date) ||
      x$IBD_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        IBD_timevar = 0
      )
      
      
      # Scenario 2.
      # IBD diagnosed on or before baseline.
      # IBD exposure is present from baseline.
      
    } else if (
      x$IBD_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        IBD_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # IBD occurs during follow-up.
      # Split into intervals before and after IBD onset.
      
    } else {
      
      # Before IBD onset: the final PSO event has not occurred.
      x_before <- x
      x_before$event <- 0
      
      # After IBD onset: retain the observed PSO outcome.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before IBD onset.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2ibd,
          IBD_timevar = 0
        ),
        
        # After IBD onset.
        data.frame(
          x_after,
          t_start = t_base2ibd,
          t_stop = t_base2end,
          IBD_timevar = 1
        )
      )
    }
  }) %>%
  bind_rows()


# Remove intervals that are missing or have zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# 5.6  Define age groups ----
dat_long <- dat_long %>%
  mutate(
    age_group = case_when(
      f.21022.0.0 < 50 ~ "<50",
      f.21022.0.0 >= 50 & f.21022.0.0 <= 60 ~ "50-60",
      f.21022.0.0 > 60 ~ ">60"
    )
  ) %>%
  mutate(age_group = factor(age_group, levels = c("<50", "50-60", ">60")))

table(dat_long$age_group, useNA = "ifany")

# 5.7  Fit the main model ----
f_fully <- Surv(t_start, t_stop, event) ~ IBD_timevar + 
  f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)

# 5.8  Stratify by age ----
age_strata <- c("<50", "50-60", ">60")
strata_result <- list()

for (g in age_strata) {
  dat_sub <- dat_long %>% filter(age_group == g)
  
  model <- coxph(
    Surv(t_start, t_stop, event) ~ IBD_timevar + 
      f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
      f.20116.0.0 + f.6138.0.0 + f.189.0.0,
    data = dat_sub
  )
  
  strata_result[[g]] <- summary(model)
  
  cat("\n====================================\n")
  cat("Age group:", g, "\n")
  print(summary(model))
}

cat("\n\n========== Age-stratified results (IBD -> PsA) ==========\n")
for (g in age_strata) {
  s <- strata_result[[g]]
  hr <- exp(s$coef["IBD_timevar", "coef"])
  lcl <- exp(s$coef["IBD_timevar", "coef"] - 1.96 * s$coef["IBD_timevar", "se(coef)"])
  ucl <- exp(s$coef["IBD_timevar", "coef"] + 1.96 * s$coef["IBD_timevar", "se(coef)"])
  p <- s$coef["IBD_timevar", "Pr(>|z|)"]
  
  cat(sprintf("%s age group: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}


# 5.9  Stratify by sex ----
dat_long <- dat_long %>%
  mutate(
    sex_group = case_when(
      f.31.0.0 == 1 ~ "Male",
      f.31.0.0 == 0 ~ "Female"  
    )
  )

sex_strata <- c("Male", "Female")
sex_result <- list()

for (g in sex_strata) {
  dat_sub <- dat_long %>% filter(sex_group == g)
  
  model_sex <- coxph(
    Surv(t_start, t_stop, event) ~ IBD_timevar + 
      f.21022.0.0 + f.21001.0.0 + f.738.0.0 + 
      f.20116.0.0 + f.6138.0.0 + f.189.0.0,
    data = dat_sub
  )
  
  sex_result[[g]] <- summary(model_sex)
  
  cat("\n====================================\n")
  cat("Sex group:", g, "\n")
  print(summary(model_sex))
}

cat("\n\n========== Sex-stratified results (IBD -> PsA) ==========\n")
for (g in sex_strata) {
  s <- sex_result[[g]]
  hr <- exp(s$coef["IBD_timevar", "coef"])
  lcl <- exp(s$coef["IBD_timevar", "coef"] - 1.96 * s$coef["IBD_timevar", "se(coef)"])
  ucl <- exp(s$coef["IBD_timevar", "coef"] + 1.96 * s$coef["IBD_timevar", "se(coef)"])
  p <- s$coef["IBD_timevar", "Pr(>|z|)"]
  
  cat(sprintf("%s: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}


# 5.10  Test exposure interactions with sex and age ----
# Sex.
f_fully <- Surv(t_start, t_stop, event) ~ IBD_timevar *  f.31.0.0  + 
  f.21022.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)

# Age.
f_fully <- Surv(t_start, t_stop, event) ~ IBD_timevar *age_group  + 
  f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)


# ============================================================================
# IBD → PSO / PsA / Non_PsA
# Smoking- and alcohol-stratified analyses and multiplicative interaction tests.
#
# Run after the time-varying Cox code for the corresponding outcome.
# Use the current dat_long without redefining outcomes or follow-up time.
# ============================================================================

library(survival)


# Check these two lines before each run.

# Actual name of the time-varying IBD exposure variable.
exposure_var <- "IBD_timevar"

# Outcome represented in the current dat_long.
# May be set to "PSO", "PsA", or "Non_PsA".
outcome_name <- "PsA"

# Note:
# Before switching outcomes, rerun the original code for that outcome to rebuild dat_long.
# Changing outcome_name alone does not change event or follow-up time.


# Define adjustment variables and analysis data.

# Retain the supplied adjustment set:
# Age, sex, BMI, household income, education and Townsend deprivation index.
# Modify this adjustment set if a different set is used in the reverse-direction main model.
adjust_common_behavior <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21001.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.189.0.0"
)

required_behavior_cols <- unique(
  c(
    "t_start",
    "t_stop",
    "event",
    exposure_var,
    "f.20116.0.0",
    "f.20117.0.0",
    adjust_common_behavior
  )
)

missing_behavior_cols <- setdiff(
  required_behavior_cols,
  names(dat_long)
)

if (length(missing_behavior_cols) > 0) {
  stop(
    "dat_long is missing variables:",
    paste(missing_behavior_cols, collapse = ", "),
    ". Confirm that the current outcome model has been fitted and check exposure_var."
  )
}

# Use an analysis copy without modifying the original dat_long.
dat_behavior <- as.data.frame(
  dat_long[, required_behavior_cols, drop = FALSE]
)

# Convert 0/1 factors or logical variables to numeric values.
# Ensure that the time-varying IBD exposure coefficient can be extracted correctly.
as_binary01_behavior <- function(x, variable) {
  
  if (is.logical(x)) {
    x <- as.integer(x)
  }
  
  x <- as.character(x)
  
  invalid <- unique(
    x[!is.na(x) & !x %in% c("0", "1")]
  )
  
  if (length(invalid) > 0) {
    stop(
      variable,
      " must be coded as 0/1; found:",
      paste(invalid, collapse = ", ")
    )
  }
  
  as.numeric(x)
}

dat_behavior[[exposure_var]] <- as_binary01_behavior(
  dat_behavior[[exposure_var]],
  exposure_var
)

dat_behavior$event <- as_binary01_behavior(
  dat_behavior$event,
  "event"
)

if (
  !is.numeric(dat_behavior$t_start) ||
  !is.numeric(dat_behavior$t_stop)
) {
  stop("t_start and t_stop must be numeric follow-up times.")
}

if (
  any(
    dat_behavior$t_stop <= dat_behavior$t_start,
    na.rm = TRUE
  )
) {
  stop("dat_long contains intervals with t_stop <= t_start; check the time-varying data.")
}


# ==================== Binary smoking and drinking categories ====================

# Retain the original grouping:
# 0 = Never
# 1/2 = Current or previous
# Treat -3, NA, and other invalid values as missing.

recode_behavior01 <- function(x) {
  x <- as.character(x)
  
  out <- rep(NA_character_, length(x))
  out[x %in% "0"] <- "0"
  out[x %in% c("1", "2")] <- "1"
  
  out[is.na(x) | x %in% c("", "-1", "-3", "Missing")] <- "Missing"
  factor(out, levels = c("0", "1", "Missing"))
}

dat_behavior$f.20116.0.0 <- recode_behavior01(
  dat_behavior$f.20116.0.0
)

dat_behavior$f.20117.0.0 <- recode_behavior01(
  dat_behavior$f.20117.0.0
)

dat_behavior$smoking_group <- factor(
  as.character(dat_behavior$f.20116.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)

dat_behavior$drinking_group <- factor(
  as.character(dat_behavior$f.20117.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)


# Helper functions.

# Remove covariates that are constant within the analysis sample and issue a message.
varying_behavior_covars <- function(data, covars, label) {
  
  constant <- covars[
    vapply(
      covars,
      function(v) length(unique(data[[v]])) < 2L,
      logical(1)
    )
  ]
  
  if (length(constant) > 0) {
    message(
      label,
      ": the following variables are constant in this sample and were removed:",
      paste(constant, collapse = ", ")
    )
  }
  
  setdiff(covars, constant)
}


# Functions for stratified analysis and interaction tests.

run_ibd_behavior_stratification <- function(
    data,
    exposure_var,
    group_var,
    adjust_vars,
    label
) {
  
  # Exclude the stratification variable and its corresponding original field from within-stratum adjustment.
  own_group_field <- switch(
    group_var,
    smoking_group = "f.20116.0.0",
    drinking_group = "f.20117.0.0"
  )
  
  adjust_vars <- setdiff(
    adjust_vars,
    c(exposure_var, group_var, own_group_field)
  )
  
  model_vars <- unique(
    c(
      "t_start", "t_stop", "event",
      exposure_var, group_var, adjust_vars
    )
  )
  
  data_fit <- data[, model_vars, drop = FALSE]
  
  # Use a common complete-case dataset:
  # Use exactly the same data for models with and without interaction terms.
  data_fit <- droplevels(
    data_fit[complete.cases(data_fit), , drop = FALSE]
  )
  
  if (nrow(data_fit) == 0L) {
    stop(label, ": no complete records.")
  }
  
  if (nlevels(data_fit[[group_var]]) != 2L) {
    stop(label, ": complete records must contain both groups.")
  }
  
  if (sum(data_fit$event == 1) == 0L) {
    stop(label, ": no outcome events.")
  }
  
  if (length(unique(data_fit[[exposure_var]])) < 2L) {
    stop(label, "：", exposure_var, " has no variation.")
  }
  
  adjust_global <- varying_behavior_covars(
    data_fit,
    adjust_vars,
    label
  )
  
  groups <- levels(data_fit[[group_var]])
  
  models <- setNames(
    vector("list", length(groups)),
    groups
  )
  
  rows <- vector("list", length(groups))
  
  
  # Estimate the IBD HR, 95% CI and P value within each stratum.
  
  for (i in seq_along(groups)) {
    
    g <- groups[i]
    
    data_sub <- droplevels(
      data_fit[
        data_fit[[group_var]] == g,
        ,
        drop = FALSE
      ]
    )
    
    result_row <- data.frame(
      Subgroup = g,
      HR = NA_real_,
      lower95 = NA_real_,
      upper95 = NA_real_,
      P_value = NA_real_,
      Note = "",
      stringsAsFactors = FALSE
    )
    
    if (
      sum(data_sub$event == 1) == 0L ||
      length(unique(data_sub[[exposure_var]])) < 2L
    ) {
      result_row$Note <-
        "No events or no variation in IBD exposure in this stratum; estimation is unavailable."
      
      rows[[i]] <- result_row
      next
    }
    
    adjust_sub <- varying_behavior_covars(
      data_sub,
      adjust_global,
      paste0(label, " / ", g)
    )
    
    f_sub <- reformulate(
      c(exposure_var, adjust_sub),
      response = "Surv(t_start, t_stop, event)"
    )
    
    model_sub <- coxph(
      f_sub,
      data = data_sub,
      ties = "efron",
      na.action = na.fail
    )
    
    models[[g]] <- model_sub
    
    # Extract the coefficient for the currently specified IBD exposure.
    b <- unname(
      coef(model_sub)[exposure_var]
    )
    
    se <- sqrt(
      vcov(model_sub)[exposure_var, exposure_var]
    )
    
    if (
      !is.finite(b) ||
      !is.finite(se) ||
      se <= 0
    ) {
      result_row$Note <-
        "IBD coefficient or standard error is unavailable; check the model."
      
    } else {
      
      ci <- exp(
        b + c(-1, 1) * qnorm(0.975) * se
      )
      
      if (
        !all(is.finite(ci)) ||
        any(ci <= 0) ||
        !is.finite(exp(b))
      ) {
        result_row$Note <-
          "Confidence interval cannot be estimated reliably; check event counts and model convergence."
        
      } else {
        result_row$HR <- exp(b)
        result_row$lower95 <- ci[1]
        result_row$upper95 <- ci[2]
        result_row$P_value <- 2 * pnorm(-abs(b / se))
      }
    }
    
    rows[[i]] <- result_row
  }
  
  result <- do.call(rbind, rows)
  
  
  # Overall multiplicative interaction test.
  
  # Without interaction terms.
  f_reduced <- reformulate(
    c(exposure_var, group_var, adjust_global),
    response = "Surv(t_start, t_stop, event)"
  )
  
  # Include an IBD x smoking or alcohol interaction term.
  f_full <- reformulate(
    c(
      paste(exposure_var, group_var, sep = " * "),
      adjust_global
    ),
    response = "Surv(t_start, t_stop, event)"
  )
  
  model_reduced <- coxph(
    f_reduced,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  model_full <- coxph(
    f_full,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  interaction_test <- anova(
    model_reduced,
    model_full,
    test = "Chisq"
  )
  
  p_column <- grep(
    "^Pr",
    names(interaction_test),
    value = TRUE
  )
  
  if (length(p_column) != 1L) {
    stop(label, ": cannot extract the interaction P value.")
  }
  
  list(
    result = result,
    models = models,
    interaction_test = interaction_test,
    p_interaction = as.numeric(
      interaction_test[2, p_column]
    ),
    model_reduced = model_reduced,
    model_full = model_full
  )
}


# Smoking-stratified analyses and interaction tests.

smoking_analysis <- run_ibd_behavior_stratification(
  data = dat_behavior,
  exposure_var = exposure_var,
  group_var = "smoking_group",
  
  # Age, sex, BMI, income, education, and Townsend deprivation index.
  adjust_vars = adjust_common_behavior,
  
  label = "Smoking"
)

smoking_result <- smoking_analysis$result
smoking_models <- smoking_analysis$models
smoking_interaction <- smoking_analysis$interaction_test

p_interaction_smoking <- smoking_analysis$p_interaction


# Alcohol-stratified analyses and interaction tests.

drinking_analysis <- run_ibd_behavior_stratification(
  data = dat_behavior,
  exposure_var = exposure_var,
  group_var = "drinking_group",
  
  # Adjust additionally for smoking alongside the common covariates.
  adjust_vars = c(
    adjust_common_behavior,
    "f.20116.0.0"
  ),
  
  label = "Alcohol"
)

drinking_result <- drinking_analysis$result
drinking_models <- drinking_analysis$models
drinking_interaction <- drinking_analysis$interaction_test

p_interaction_drinking <- drinking_analysis$p_interaction


# ==================== Print text output row by row ====================

print_subgroup_text <- function(result) {
  
  for (i in seq_len(nrow(result))) {
    
    r <- result[i, ]
    
    if (is.na(r$HR)) {
      cat(
        r$Subgroup, ": ", r$Note, "\n",
        sep = ""
      )
      
    } else {
      cat(
        sprintf(
          "%s: HR=%.2f (%.2f-%.2f), p=%.4f\n",
          r$Subgroup,
          r$HR,
          r$lower95,
          r$upper95,
          r$P_value
        )
      )
    }
  }
}

cat("\nIBD\u2192", outcome_name, "\n", sep = "")

cat("\nSmoking strata:\n")
print_subgroup_text(smoking_result)

cat(
  sprintf(
    "Smoking P for interaction = %.6f\n",
    p_interaction_smoking
  )
)

cat("\nAlcohol strata:\n")
print_subgroup_text(drinking_result)

cat(
  sprintf(
    "Alcohol P for interaction = %.6f\n",
    p_interaction_drinking
  )
)

# Store the unrounded interaction P value without immediately printing the table.
behavior_interaction_result <- data.frame(
  Outcome = outcome_name,
  
  Subgroup_variable = c(
    "Smoking",
    "Alcohol drinking"
  ),
  
  P_for_interaction = c(
    p_interaction_smoking,
    p_interaction_drinking
  )
)


# Save results by outcome.

# Save the three outcomes separately to prevent overwriting.
if (!exists("ibd_behavior_results", inherits = FALSE)) {
  ibd_behavior_results <- list()
}

if (!is.list(ibd_behavior_results)) {
  stop("ibd_behavior_results must be a list.")
}

ibd_behavior_results[[outcome_name]] <- list(
  exposure_var = exposure_var,
  smoking = smoking_analysis,
  drinking = drinking_analysis,
  interaction = behavior_interaction_result
)




# 6. IBD → Non_PsA ----

# 6.1  Load R packages ----
library(survival)
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(data.table)

# 6.2  Prepare the analysis cohort ----
dat <- prepared_cohort

# 6.3  Convert date fields ----
dat <- dat %>% mutate(across(ends_with("_date"), as.Date))

# 6.4  Define follow-up and events ----
dat <- dat %>%
  mutate(
    end_date = pmin(Non_PsA_date, death_date, lost_followup_date, cutoff_date, na.rm = TRUE)
  )

dat$event <- dat$Non_PsA_status  # Outcome: Non_PsA.


# 6.5  Construct time-varying exposure intervals ----
# 0 before IBD onset; 1 after IBD onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to PSO onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    # Time from baseline to the first IBD diagnosis, in years.
    t_base2ibd <- as.numeric(
      x$IBD_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No IBD, or IBD occurs on or after the PSO/censoring date.
    # Treat the participant as unexposed throughout follow-up.
    
    if (
      is.na(x$IBD_date) ||
      x$IBD_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        IBD_timevar = 0
      )
      
      
      # Scenario 2.
      # IBD diagnosed on or before baseline.
      # IBD exposure is present from baseline.
      
    } else if (
      x$IBD_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        IBD_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # IBD occurs during follow-up.
      # Split into intervals before and after IBD onset.
      
    } else {
      
      # Before IBD onset: the final PSO event has not occurred.
      x_before <- x
      x_before$event <- 0
      
      # After IBD onset: retain the observed PSO outcome.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before IBD onset.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2ibd,
          IBD_timevar = 0
        ),
        
        # After IBD onset.
        data.frame(
          x_after,
          t_start = t_base2ibd,
          t_stop = t_base2end,
          IBD_timevar = 1
        )
      )
    }
  }) %>%
  bind_rows()


# Remove intervals that are missing or have zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# 6.6  Define age groups ----
dat_long <- dat_long %>%
  mutate(
    age_group = case_when(
      f.21022.0.0 < 50 ~ "<50",
      f.21022.0.0 >= 50 & f.21022.0.0 <= 60 ~ "50-60",
      f.21022.0.0 > 60 ~ ">60"
    )
  ) %>%
  mutate(age_group = factor(age_group, levels = c("<50", "50-60", ">60")))

table(dat_long$age_group, useNA = "ifany")

# 6.7  Fit the main model ----
f_fully <- Surv(t_start, t_stop, event) ~ IBD_timevar + 
  f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)

# 6.8  Stratify by age ----
age_strata <- c("<50", "50-60", ">60")
strata_result <- list()

for (g in age_strata) {
  dat_sub <- dat_long %>% filter(age_group == g)
  
  model <- coxph(
    Surv(t_start, t_stop, event) ~ IBD_timevar + 
      f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
      f.20116.0.0 + f.6138.0.0 + f.189.0.0,
    data = dat_sub
  )
  
  strata_result[[g]] <- summary(model)
  
  cat("\n====================================\n")
  cat("Age group:", g, "\n")
  print(summary(model))
}

cat("\n\n========== Age-stratified results (IBD -> Non_PsA) ==========\n")
for (g in age_strata) {
  s <- strata_result[[g]]
  hr <- exp(s$coef["IBD_timevar", "coef"])
  lcl <- exp(s$coef["IBD_timevar", "coef"] - 1.96 * s$coef["IBD_timevar", "se(coef)"])
  ucl <- exp(s$coef["IBD_timevar", "coef"] + 1.96 * s$coef["IBD_timevar", "se(coef)"])
  p <- s$coef["IBD_timevar", "Pr(>|z|)"]
  
  cat(sprintf("%s age group: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}


# 6.9  Stratify by sex ----
dat_long <- dat_long %>%
  mutate(
    sex_group = case_when(
      f.31.0.0 == 1 ~ "Male",
      f.31.0.0 == 0 ~ "Female"
    )
  )

sex_strata <- c("Male", "Female")
sex_result <- list()

for (g in sex_strata) {
  dat_sub <- dat_long %>% filter(sex_group == g)
  
  model_sex <- coxph(
    Surv(t_start, t_stop, event) ~ IBD_timevar + 
      f.21022.0.0 +    # Age.
      f.21001.0.0 +    # BMI
      f.738.0.0 +      # Smoking.
      f.20116.0.0 +    # Income.
      f.6138.0.0 +     # Education.
      f.189.0.0,       # Deprivation index.
    data = dat_sub
  )
  
  sex_result[[g]] <- summary(model_sex)
  
  cat("\n====================================\n")
  cat("Sex group:", g, "\n")
  print(summary(model_sex))
}

cat("\n\n========== Sex-stratified results (IBD -> Non_PsA) ==========\n")
for (g in sex_strata) {
  s <- sex_result[[g]]
  hr <- exp(s$coef["IBD_timevar", "coef"])
  lcl <- exp(s$coef["IBD_timevar", "coef"] - 1.96 * s$coef["IBD_timevar", "se(coef)"])
  ucl <- exp(s$coef["IBD_timevar", "coef"] + 1.96 * s$coef["IBD_timevar", "se(coef)"])
  p <- s$coef["IBD_timevar", "Pr(>|z|)"]
  
  cat(sprintf("%s: HR=%.2f (%.2f-%.2f), p=%.4f\n", g, hr, lcl, ucl, p))
}


# 6.10  Test exposure interactions with sex and age ----
# Sex.
f_fully <- Surv(t_start, t_stop, event) ~ IBD_timevar *  f.31.0.0  + 
  f.21022.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)

# Age.
f_fully <- Surv(t_start, t_stop, event) ~ IBD_timevar *age_group  + 
  f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)


# ============================================================================
# IBD → PSO / PsA / Non_PsA
# Smoking- and alcohol-stratified analyses and multiplicative interaction tests.
#
# Run after the time-varying Cox code for the corresponding outcome.
# Use the current dat_long without redefining outcomes or follow-up time.
# ============================================================================

library(survival)


# Check these two lines before each run.

# Actual name of the time-varying IBD exposure variable.
exposure_var <- "IBD_timevar"

# Outcome represented in the current dat_long.
# May be set to "PSO", "PsA", or "Non_PsA".
outcome_name <- "Non_PsA"

# Note:
# Before switching outcomes, rerun the original code for that outcome to rebuild dat_long.
# Changing outcome_name alone does not change event or follow-up time.


# Define adjustment variables and analysis data.

# Retain the supplied adjustment set:
# Age, sex, BMI, household income, education and Townsend deprivation index.
# Modify this adjustment set if a different set is used in the reverse-direction main model.
adjust_common_behavior <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21001.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.189.0.0"
)

required_behavior_cols <- unique(
  c(
    "t_start",
    "t_stop",
    "event",
    exposure_var,
    "f.20116.0.0",
    "f.20117.0.0",
    adjust_common_behavior
  )
)

missing_behavior_cols <- setdiff(
  required_behavior_cols,
  names(dat_long)
)

if (length(missing_behavior_cols) > 0) {
  stop(
    "dat_long is missing variables:",
    paste(missing_behavior_cols, collapse = ", "),
    ". Confirm that the current outcome model has been fitted and check exposure_var."
  )
}

# Use an analysis copy without modifying the original dat_long.
dat_behavior <- as.data.frame(
  dat_long[, required_behavior_cols, drop = FALSE]
)

# Convert 0/1 factors or logical variables to numeric values.
# Ensure that the time-varying IBD exposure coefficient can be extracted correctly.
as_binary01_behavior <- function(x, variable) {
  
  if (is.logical(x)) {
    x <- as.integer(x)
  }
  
  x <- as.character(x)
  
  invalid <- unique(
    x[!is.na(x) & !x %in% c("0", "1")]
  )
  
  if (length(invalid) > 0) {
    stop(
      variable,
      " must be coded as 0/1; found:",
      paste(invalid, collapse = ", ")
    )
  }
  
  as.numeric(x)
}

dat_behavior[[exposure_var]] <- as_binary01_behavior(
  dat_behavior[[exposure_var]],
  exposure_var
)

dat_behavior$event <- as_binary01_behavior(
  dat_behavior$event,
  "event"
)

if (
  !is.numeric(dat_behavior$t_start) ||
  !is.numeric(dat_behavior$t_stop)
) {
  stop("t_start and t_stop must be numeric follow-up times.")
}

if (
  any(
    dat_behavior$t_stop <= dat_behavior$t_start,
    na.rm = TRUE
  )
) {
  stop("dat_long contains intervals with t_stop <= t_start; check the time-varying data.")
}


# ==================== Binary smoking and drinking categories ====================

# Retain the original grouping:
# 0 = Never
# 1/2 = Current or previous
# Treat -3, NA, and other invalid values as missing.

recode_behavior01 <- function(x) {
  x <- as.character(x)
  
  out <- rep(NA_character_, length(x))
  out[x %in% "0"] <- "0"
  out[x %in% c("1", "2")] <- "1"
  
  out[is.na(x) | x %in% c("", "-1", "-3", "Missing")] <- "Missing"
  factor(out, levels = c("0", "1", "Missing"))
}

dat_behavior$f.20116.0.0 <- recode_behavior01(
  dat_behavior$f.20116.0.0
)

dat_behavior$f.20117.0.0 <- recode_behavior01(
  dat_behavior$f.20117.0.0
)

dat_behavior$smoking_group <- factor(
  as.character(dat_behavior$f.20116.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)

dat_behavior$drinking_group <- factor(
  as.character(dat_behavior$f.20117.0.0),
  levels = c("0", "1"),
  labels = c("Never", "Current or previous")
)


# Helper functions.

# Remove covariates that are constant within the analysis sample and issue a message.
varying_behavior_covars <- function(data, covars, label) {
  
  constant <- covars[
    vapply(
      covars,
      function(v) length(unique(data[[v]])) < 2L,
      logical(1)
    )
  ]
  
  if (length(constant) > 0) {
    message(
      label,
      ": the following variables are constant in this sample and were removed:",
      paste(constant, collapse = ", ")
    )
  }
  
  setdiff(covars, constant)
}


# Functions for stratified analysis and interaction tests.

run_ibd_behavior_stratification <- function(
    data,
    exposure_var,
    group_var,
    adjust_vars,
    label
) {
  
  # Exclude the stratification variable and its corresponding original field from within-stratum adjustment.
  own_group_field <- switch(
    group_var,
    smoking_group = "f.20116.0.0",
    drinking_group = "f.20117.0.0"
  )
  
  adjust_vars <- setdiff(
    adjust_vars,
    c(exposure_var, group_var, own_group_field)
  )
  
  model_vars <- unique(
    c(
      "t_start", "t_stop", "event",
      exposure_var, group_var, adjust_vars
    )
  )
  
  data_fit <- data[, model_vars, drop = FALSE]
  
  # Use a common complete-case dataset:
  # Use exactly the same data for models with and without interaction terms.
  data_fit <- droplevels(
    data_fit[complete.cases(data_fit), , drop = FALSE]
  )
  
  if (nrow(data_fit) == 0L) {
    stop(label, ": no complete records.")
  }
  
  if (nlevels(data_fit[[group_var]]) != 2L) {
    stop(label, ": complete records must contain both groups.")
  }
  
  if (sum(data_fit$event == 1) == 0L) {
    stop(label, ": no outcome events.")
  }
  
  if (length(unique(data_fit[[exposure_var]])) < 2L) {
    stop(label, "：", exposure_var, " has no variation.")
  }
  
  adjust_global <- varying_behavior_covars(
    data_fit,
    adjust_vars,
    label
  )
  
  groups <- levels(data_fit[[group_var]])
  
  models <- setNames(
    vector("list", length(groups)),
    groups
  )
  
  rows <- vector("list", length(groups))
  
  
  # Estimate the IBD HR, 95% CI and P value within each stratum.
  
  for (i in seq_along(groups)) {
    
    g <- groups[i]
    
    data_sub <- droplevels(
      data_fit[
        data_fit[[group_var]] == g,
        ,
        drop = FALSE
      ]
    )
    
    result_row <- data.frame(
      Subgroup = g,
      HR = NA_real_,
      lower95 = NA_real_,
      upper95 = NA_real_,
      P_value = NA_real_,
      Note = "",
      stringsAsFactors = FALSE
    )
    
    if (
      sum(data_sub$event == 1) == 0L ||
      length(unique(data_sub[[exposure_var]])) < 2L
    ) {
      result_row$Note <-
        "No events or no variation in IBD exposure in this stratum; estimation is unavailable."
      
      rows[[i]] <- result_row
      next
    }
    
    adjust_sub <- varying_behavior_covars(
      data_sub,
      adjust_global,
      paste0(label, " / ", g)
    )
    
    f_sub <- reformulate(
      c(exposure_var, adjust_sub),
      response = "Surv(t_start, t_stop, event)"
    )
    
    model_sub <- coxph(
      f_sub,
      data = data_sub,
      ties = "efron",
      na.action = na.fail
    )
    
    models[[g]] <- model_sub
    
    # Extract the coefficient for the currently specified IBD exposure.
    b <- unname(
      coef(model_sub)[exposure_var]
    )
    
    se <- sqrt(
      vcov(model_sub)[exposure_var, exposure_var]
    )
    
    if (
      !is.finite(b) ||
      !is.finite(se) ||
      se <= 0
    ) {
      result_row$Note <-
        "IBD coefficient or standard error is unavailable; check the model."
      
    } else {
      
      ci <- exp(
        b + c(-1, 1) * qnorm(0.975) * se
      )
      
      if (
        !all(is.finite(ci)) ||
        any(ci <= 0) ||
        !is.finite(exp(b))
      ) {
        result_row$Note <-
          "Confidence interval cannot be estimated reliably; check event counts and model convergence."
        
      } else {
        result_row$HR <- exp(b)
        result_row$lower95 <- ci[1]
        result_row$upper95 <- ci[2]
        result_row$P_value <- 2 * pnorm(-abs(b / se))
      }
    }
    
    rows[[i]] <- result_row
  }
  
  result <- do.call(rbind, rows)
  
  
  # Overall multiplicative interaction test.
  
  # Without interaction terms.
  f_reduced <- reformulate(
    c(exposure_var, group_var, adjust_global),
    response = "Surv(t_start, t_stop, event)"
  )
  
  # Include an IBD x smoking or alcohol interaction term.
  f_full <- reformulate(
    c(
      paste(exposure_var, group_var, sep = " * "),
      adjust_global
    ),
    response = "Surv(t_start, t_stop, event)"
  )
  
  model_reduced <- coxph(
    f_reduced,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  model_full <- coxph(
    f_full,
    data = data_fit,
    ties = "efron",
    na.action = na.fail
  )
  
  interaction_test <- anova(
    model_reduced,
    model_full,
    test = "Chisq"
  )
  
  p_column <- grep(
    "^Pr",
    names(interaction_test),
    value = TRUE
  )
  
  if (length(p_column) != 1L) {
    stop(label, ": cannot extract the interaction P value.")
  }
  
  list(
    result = result,
    models = models,
    interaction_test = interaction_test,
    p_interaction = as.numeric(
      interaction_test[2, p_column]
    ),
    model_reduced = model_reduced,
    model_full = model_full
  )
}


# Smoking-stratified analyses and interaction tests.

smoking_analysis <- run_ibd_behavior_stratification(
  data = dat_behavior,
  exposure_var = exposure_var,
  group_var = "smoking_group",
  
  # Age, sex, BMI, income, education, and Townsend deprivation index.
  adjust_vars = adjust_common_behavior,
  
  label = "Smoking"
)

smoking_result <- smoking_analysis$result
smoking_models <- smoking_analysis$models
smoking_interaction <- smoking_analysis$interaction_test

p_interaction_smoking <- smoking_analysis$p_interaction


# Alcohol-stratified analyses and interaction tests.

drinking_analysis <- run_ibd_behavior_stratification(
  data = dat_behavior,
  exposure_var = exposure_var,
  group_var = "drinking_group",
  
  # Adjust additionally for smoking alongside the common covariates.
  adjust_vars = c(
    adjust_common_behavior,
    "f.20116.0.0"
  ),
  
  label = "Alcohol"
)

drinking_result <- drinking_analysis$result
drinking_models <- drinking_analysis$models
drinking_interaction <- drinking_analysis$interaction_test

p_interaction_drinking <- drinking_analysis$p_interaction


# ==================== Print text output row by row ====================

print_subgroup_text <- function(result) {
  
  for (i in seq_len(nrow(result))) {
    
    r <- result[i, ]
    
    if (is.na(r$HR)) {
      cat(
        r$Subgroup, ": ", r$Note, "\n",
        sep = ""
      )
      
    } else {
      cat(
        sprintf(
          "%s: HR=%.2f (%.2f-%.2f), p=%.4f\n",
          r$Subgroup,
          r$HR,
          r$lower95,
          r$upper95,
          r$P_value
        )
      )
    }
  }
}

cat("\nIBD\u2192", outcome_name, "\n", sep = "")

cat("\nSmoking strata:\n")
print_subgroup_text(smoking_result)

cat(
  sprintf(
    "Smoking P for interaction = %.6f\n",
    p_interaction_smoking
  )
)

cat("\nAlcohol strata:\n")
print_subgroup_text(drinking_result)

cat(
  sprintf(
    "Alcohol P for interaction = %.6f\n",
    p_interaction_drinking
  )
)

# Store the unrounded interaction P value without immediately printing the table.
behavior_interaction_result <- data.frame(
  Outcome = outcome_name,
  
  Subgroup_variable = c(
    "Smoking",
    "Alcohol drinking"
  ),
  
  P_for_interaction = c(
    p_interaction_smoking,
    p_interaction_drinking
  )
)


# Save results by outcome.

# Save the three outcomes separately to prevent overwriting.
if (!exists("ibd_behavior_results", inherits = FALSE)) {
  ibd_behavior_results <- list()
}

if (!is.list(ibd_behavior_results)) {
  stop("ibd_behavior_results must be a list.")
}

ibd_behavior_results[[outcome_name]] <- list(
  exposure_var = exposure_var,
  smoking = smoking_analysis,
  drinking = drinking_analysis,
  interaction = behavior_interaction_result
)

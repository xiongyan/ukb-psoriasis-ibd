# Genetic risk.
# Run individual stages with RUN_ANALYSIS.R as described in README.md.

# ==== Stage 07 | pso by genetic risk ====
# CD-PRS tertiles, interaction models, and forest plot.

# ==================== Load packages ====================
library(tidyverse)
library(survival)
library(broom)
library(forestplot)
library(grid)


# Categorize CD-PRS into tertiles.
dat$CD_PRS_group <- ntile(dat$f.26229.0.0, 3)
dat$CD_PRS_group <- factor(dat$CD_PRS_group, 
                           levels = c(1,2,3), 
                           labels = c("Low", "Medium", "High"))

table(dat$CD_PRS_group, useNA = "ifany")


dat$UC_PRS_group <- ntile(dat$f.26287.0.0, 3)
dat$UC_PRS_group <- factor(dat$UC_PRS_group, 
                           levels = c(1,2,3), 
                           labels = c("Low", "Medium", "High"))

table(dat$UC_PRS_group, useNA = "ifany")


# ==================== Date formats and follow-up endpoint ====================
dat <- dat %>% mutate(across(ends_with("_date"), as.Date))

dat <- dat %>%
  mutate(end_date = pmin(CD_date, death_date, lost_followup_date, cutoff_date, na.rm=TRUE))

dat$event <- dat$CD_status


# Construct time-varying data.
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


# Crude model.
f_crude <- Surv(t_start, t_stop, event) ~ 
  PSO_timevar * CD_PRS_group +
  f.22009.0.1 + f.22009.0.2 + f.22009.0.3 + f.22009.0.4 +
  f.22009.0.5 + f.22009.0.6 + f.22009.0.7 + f.22009.0.8 +
  f.22009.0.9 + f.22009.0.10 +
  f.22000.0.0 + 
  f.21022.0.0 + 
  f.31.0.0

cox_crude <- coxph(f_crude, data = dat_long)
summary(cox_crude)
anova(cox_crude)

# ==================== Fully adjusted model (final model) ====================
f_fully <- Surv(t_start, t_stop, event) ~ 
  PSO_timevar * CD_PRS_group +
  f.22009.0.1 + f.22009.0.2 + f.22009.0.3 + f.22009.0.4 +
  f.22009.0.5 + f.22009.0.6 + f.22009.0.7 + f.22009.0.8 +
  f.22009.0.9 + f.22009.0.10 +
  f.22000.0.0 + 
  f.21022.0.0 + 
  f.31.0.0 + 
  f.21001.0.0 + 
  f.738.0.0 + 
  f.20116.0.0 + 
  f.6138.0.0 + 
  f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)


# Load packages.
library(survival)

# Extract the coefficients and variance-covariance matrix from the fitted model.
beta <- coef(cox_fully)
vcov_mat <- vcov(cox_fully)

# ========== Locate the five core variables automatically ==========
b1 <- which(names(beta) == "PSO_timevar")                     # PSO
b2 <- which(names(beta) == "CD_PRS_groupMedium")              # PRS Medium
b3 <- which(names(beta) == "CD_PRS_groupHigh")                # PRS High
b4 <- which(names(beta) == "PSO_timevar:CD_PRS_groupMedium")  # Interaction with Medium PRS.
b5 <- which(names(beta) == "PSO_timevar:CD_PRS_groupHigh")    # Interaction with High PRS.

# Extract the submatrix.
beta_sub <- beta[c(b1, b2, b3, b4, b5)]
vcov_sub <- vcov_mat[c(b1, b2, b3, b4, b5), c(b1, b2, b3, b4, b5)]

# ========== Contrast matrix for six groups ==========
c1 <- c(0, 0, 0, 0, 0)   # 1. No PSO + Low PRS (Ref)
c2 <- c(0, 1, 0, 0, 0)   # 2. No PSO + Med PRS
c3 <- c(0, 0, 1, 0, 0)   # 3. No PSO + High PRS
c4 <- c(1, 0, 0, 0, 0)   # 4. PSO + Low PRS
c5 <- c(1, 1, 0, 1, 0)   # 5. PSO + Med PRS
c6 <- c(1, 0, 1, 0, 1)   # 6. PSO + High PRS

contrast_mat <- rbind(c1, c2, c3, c4, c5, c6)

# Calculate logHR, SE, HR and 95% CI.
logHR <- as.vector(contrast_mat %*% beta_sub)
se    <- sqrt(diag(contrast_mat %*% vcov_sub %*% t(contrast_mat)))
HR    <- exp(logHR)
lower <- exp(logHR - 1.96*se)
upper <- exp(logHR + 1.96*se)

# ========== Output results ==========
result <- data.frame(
  Group = c(
    "No Psoriasis + Low CD-PRS (Ref)",
    "No Psoriasis + Medium CD-PRS",
    "No Psoriasis + High CD-PRS",
    "Psoriasis + Low CD-PRS",
    "Psoriasis + Medium CD-PRS",
    "Psoriasis + High CD-PRS"
  ),
  HR = round(HR, 2),
  Lower = round(lower, 2),
  Upper = round(upper, 2)
)

print(result, row.names = FALSE)

# This stage can run independently. HR00 refers to unexposed person-time with low PRS.
summarise_additive_interaction <- function(model, exposure, prs) {
  if (!inherits(model, "coxph") || !identical(model$xlevels[[prs]][1], "Low")) {
    stop("Expected a Cox model with Low as the PRS reference level.")
  }
  medium <- paste0(prs, "Medium")
  high <- paste0(prs, "High")
  coefficients <- coef(model)
  interaction_term <- function(level) {
    candidates <- c(paste(exposure, level, sep = ":"), paste(level, exposure, sep = ":"))
    found <- intersect(candidates, names(coefficients))
    if (length(found) != 1L) stop("Cannot identify interaction term for ", level)
    found
  }
  terms <- c(exposure, medium, high, interaction_term(medium), interaction_term(high))
  beta <- unname(coefficients[terms])
  V <- vcov(model)[terms, terms, drop = FALSE]
  if (any(!is.finite(beta)) || any(!is.finite(V))) stop("Non-finite Cox estimates.")

  delta_variance <- function(gradient, V, label) {
    value <- drop(t(gradient) %*% V %*% gradient)
    if (!is.finite(value) || value < -1e-10) {
      stop(label, ": delta-method variance could not be calculated.")
    }
    max(value, 0)
  }

  wald_p <- function(estimate, se, null = 0) {
    if (!is.finite(se) || se <= 0) return(NA_real_)
    2 * pnorm(-abs((estimate - null) / se))
  }

  calc_additive_interaction <- function(
      comparison,
      v10,
      v01,
      v11,
      beta,
      V,
      conf.level = 0.95
  ) {
    z_crit <- qnorm(1 - (1 - conf.level) / 2)
  
    HR00 <- 1
    HR10 <- unname(exp(sum(v10 * beta)))
    HR01 <- unname(exp(sum(v01 * beta)))
    HR11 <- unname(exp(sum(v11 * beta)))
  
    # ---------- RERI ----------
    # RERI = 0 under no additive interaction.
    RERI <- HR11 - HR10 - HR01 + 1
    gradient_RERI <- HR11 * v11 - HR10 * v10 - HR01 * v01
    se_RERI <- sqrt(delta_variance(
      gradient_RERI, V, paste0(comparison, " / RERI")
    ))
    ci_RERI <- RERI + c(-1, 1) * z_crit * se_RERI
  
    # ---------- AP ----------
    # Proportion attributable to interaction among participants with both exposures; AP = 0 in the absence of additive interaction.
    AP <- RERI / HR11
    gradient_AP <- gradient_RERI / HR11 - AP * v11
    se_AP <- sqrt(delta_variance(
      gradient_AP, V, paste0(comparison, " / AP")
    ))
    ci_AP <- AP + c(-1, 1) * z_crit * se_AP
  
    # ---------- S ----------
    # S = 1 in the absence of additive interaction; calculate CIs on the log(S) scale to avoid negative confidence limits.
    numerator_S <- HR11 - 1
    denominator_S <- HR10 + HR01 - 2
    S <- NA_real_
    ci_S <- c(NA_real_, NA_real_)
    p_S <- NA_real_
  
    if (
      abs(numerator_S) > sqrt(.Machine$double.eps) &&
      abs(denominator_S) > sqrt(.Machine$double.eps)
    ) {
      S_candidate <- numerator_S / denominator_S
    
      if (is.finite(S_candidate) && S_candidate > 0) {
        S <- S_candidate
        gradient_logS <-
          (HR11 / numerator_S) * v11 -
          (HR10 * v10 + HR01 * v01) / denominator_S
      
        se_logS <- sqrt(delta_variance(
          gradient_logS, V, paste0(comparison, " / log(S)")
        ))
        ci_S <- exp(log(S) + c(-1, 1) * z_crit * se_logS)
        p_S <- wald_p(log(S), se_logS, null = 0)
      }
    }
  
    S_interpretable <- HR10 > 1 && HR01 > 1 && HR11 > 1 &&
      denominator_S > 0
  
    if (!S_interpretable) {
      warning(
        comparison,
        " has at least one individual effect <= 1; the conventional synergy interpretation of S may not apply."
      )
    }
  
    list(
      result = data.frame(
        PRS_comparison = comparison,
        HR00 = HR00,
        HR10 = HR10,
        HR01 = HR01,
        HR11 = HR11,
        RERI = RERI,
        RERI_lower95 = ci_RERI[1],
        RERI_upper95 = ci_RERI[2],
        RERI_p = wald_p(RERI, se_RERI, null = 0),
        AP = AP,
        AP_lower95 = ci_AP[1],
        AP_upper95 = ci_AP[2],
        AP_p = wald_p(AP, se_AP, null = 0),
        S = S,
        S_lower95 = ci_S[1],
        S_upper95 = ci_S[2],
        S_p = p_S,
        S_interpretable = S_interpretable,
        check.names = FALSE
      ),
      gradient_RERI = gradient_RERI
    )
  }

  v10 <- c(1, 0, 0, 0, 0)
  medium_result <- calc_additive_interaction("Medium vs Low", v10,
    c(0, 1, 0, 0, 0), c(1, 1, 0, 1, 0), beta, V)
  high_result <- calc_additive_interaction("High vs Low", v10,
    c(0, 0, 1, 0, 0), c(1, 0, 1, 0, 1), beta, V)

  estimates <- rbind(medium_result$result, high_result$result)
  gradients <- rbind(medium_result$gradient_RERI, high_result$gradient_RERI)
  covariance <- gradients %*% V %*% t(gradients)
  df <- qr(covariance)$rank
  if (df != 2L) stop("Rank-deficient covariance for the joint RERI test.")
  reri <- estimates$RERI
  statistic <- drop(t(reri) %*% solve(covariance, reri))
  global <- data.frame(Test = "Both RERI = 0", Chi_square = statistic, df = df,
                       P_value = pchisq(statistic, df, lower.tail = FALSE))
  list(estimates = estimates, global = global)
}


interaction <- summarise_additive_interaction(cox_fully, "PSO_timevar", "CD_PRS_group")
additive_result <- interaction$estimates
global_additive_test <- interaction$global
cat("\n===== PSO x CD-PRS =====\n")
additive_result_print <- additive_result
numeric_columns <- vapply(additive_result, is.numeric, logical(1))
additive_result_print[numeric_columns] <- lapply(additive_result[numeric_columns], round, 4)
print(additive_result_print, row.names = FALSE)
global_additive_test_print <- global_additive_test
global_additive_test_print[c("Chi_square", "P_value")] <-
  round(global_additive_test[c("Chi_square", "P_value")], 4)
print(global_additive_test_print, row.names = FALSE)




# Test the proportional hazards assumption.
ph_test <- cox.zph(cox_fully)
print(ph_test)


# ==================== UC-PRS tertiles, interaction model and forest plot ====================
# Divide UC-PRS into tertiles.
# Note: f.26287.0.0 is the UC-PRS variable.
dat$UC_PRS_group <- ntile(dat$f.26287.0.0, 3)
dat$UC_PRS_group <- factor(dat$UC_PRS_group, 
                           levels = c(1,2,3), 
                           labels = c("Low", "Medium", "High"))

table(dat$UC_PRS_group, useNA = "ifany")

# Date formatting and follow-up endpoint for UC.
dat <- dat %>% mutate(across(ends_with("_date"), as.Date))

# Change the outcome date to UC_date.
dat <- dat %>%
  mutate(end_date = pmin(UC_date, death_date, lost_followup_date, cutoff_date, na.rm=TRUE))

# Change the event indicator to UC_status.
dat$event <- dat$UC_status

# ==================== Construct time-varying data using the original implementation ====================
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


# Reduced-adjustment model for UC.
f_crude <- Surv(t_start, t_stop, event) ~ 
  PSO_timevar * UC_PRS_group +  # Use UC_PRS_group.
  f.22009.0.1 + f.22009.0.2 + f.22009.0.3 + f.22009.0.4 +
  f.22009.0.5 + f.22009.0.6 + f.22009.0.7 + f.22009.0.8 +
  f.22009.0.9 + f.22009.0.10 +
  f.22000.0.0 + 
  f.21022.0.0 + 
  f.31.0.0

cox_crude <- coxph(f_crude, data = dat_long)
summary(cox_crude)
anova(cox_crude)

# Fully adjusted model: final UC model.
f_fully <- Surv(t_start, t_stop, event) ~ 
  PSO_timevar * UC_PRS_group +  # Use UC_PRS_group.
  f.22009.0.1 + f.22009.0.2 + f.22009.0.3 + f.22009.0.4 +
  f.22009.0.5 + f.22009.0.6 + f.22009.0.7 + f.22009.0.8 +
  f.22009.0.9 + f.22009.0.10 +
  f.22000.0.0 + 
  f.21022.0.0 + 
  f.31.0.0 + 
  f.21001.0.0 + 
  f.738.0.0 + 
  f.20116.0.0 + 
  f.6138.0.0 + 
  f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)

# Calculate HRs and 95% CIs for the six UC groups.
library(survival)

beta <- coef(cox_fully)
vcov_mat <- vcov(cox_fully)

# Locate the core UC variables automatically.
b1 <- which(names(beta) == "PSO_timevar")                     # PSO
b2 <- which(names(beta) == "UC_PRS_groupMedium")              # UC PRS Medium
b3 <- which(names(beta) == "UC_PRS_groupHigh")                # UC PRS High
b4 <- which(names(beta) == "PSO_timevar:UC_PRS_groupMedium")  # UC interaction with Medium PRS.
b5 <- which(names(beta) == "PSO_timevar:UC_PRS_groupHigh")    # UC interaction with High PRS.

beta_sub <- beta[c(b1, b2, b3, b4, b5)]
vcov_sub <- vcov_mat[c(b1, b2, b3, b4, b5), c(b1, b2, b3, b4, b5)]

# Contrast matrix for six groups.
c1 <- c(0, 0, 0, 0, 0)   # 1. No PSO + Low UC-PRS (Ref)
c2 <- c(0, 1, 0, 0, 0)   # 2. No PSO + Med UC-PRS
c3 <- c(0, 0, 1, 0, 0)   # 3. No PSO + High UC-PRS
c4 <- c(1, 0, 0, 0, 0)   # 4. PSO + Low UC-PRS
c5 <- c(1, 1, 0, 1, 0)   # 5. PSO + Med UC-PRS
c6 <- c(1, 0, 1, 0, 1)   # 6. PSO + High UC-PRS

contrast_mat <- rbind(c1, c2, c3, c4, c5, c6)

logHR <- as.vector(contrast_mat %*% beta_sub)
se    <- sqrt(diag(contrast_mat %*% vcov_sub %*% t(contrast_mat)))
HR    <- exp(logHR)
lower <- exp(logHR - 1.96*se)
upper <- exp(logHR + 1.96*se)

# Display UC results.
result <- data.frame(
  Group = c(
    "No Psoriasis + Low UC-PRS (Ref)",
    "No Psoriasis + Medium UC-PRS",
    "No Psoriasis + High UC-PRS",
    "Psoriasis + Low UC-PRS",
    "Psoriasis + Medium UC-PRS",
    "Psoriasis + High UC-PRS"
  ),
  HR = round(HR, 2),
  Lower = round(lower, 2),
  Upper = round(upper, 2)
)

print(result, row.names = FALSE)

interaction <- summarise_additive_interaction(cox_fully, "PSO_timevar", "UC_PRS_group")
additive_result <- interaction$estimates
global_additive_test <- interaction$global
cat("\n===== PSO x UC-PRS =====\n")
additive_result_print <- additive_result
numeric_columns <- vapply(additive_result, is.numeric, logical(1))
additive_result_print[numeric_columns] <- lapply(additive_result[numeric_columns], round, 4)
print(additive_result_print, row.names = FALSE)
global_additive_test_print <- global_additive_test
global_additive_test_print[c("Chi_square", "P_value")] <-
  round(global_additive_test[c("Chi_square", "P_value")], 4)
print(global_additive_test_print, row.names = FALSE)


# ==================== Test the proportional hazards assumption (UC) ====================
ph_test <- cox.zph(cox_fully)
print(ph_test)



# ==== Stage 08 | ibd by genetic risk ====
# Association of CD with PSO hazard, incorporating genetic risk.

# Load R packages and import data.
library(survival)
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(data.table)

dat  <- read.table(study_input("ukb_ibd_pso_final.txt"), header = TRUE, sep = "\t")
prepared_cohort <- prepare_model_covariates(dat, numeric_from_labels = TRUE)
dat <- prepared_cohort


# Data cleaning: date conversion and covariate coding.
dat <- dat %>% mutate(across(ends_with("_date"), as.Date))

dat <- dat %>%
  mutate(
    end_date = pmin(PSO_date, death_date, lost_followup_date, cutoff_date, na.rm = TRUE)
  )

dat$event <- dat$PSO_status

# Group the psoriasis polygenic risk score into tertiles.
dat$PSO_PRS_group <- ntile(dat$f.26269.0.0, 3)
dat$PSO_PRS_group <- factor(dat$PSO_PRS_group, 
                            levels = c(1,2,3), 
                            labels = c("Low", "Medium", "High"))
table(dat$PSO_PRS_group, useNA = "ifany")

# Construct the time-varying dataset using the revised code.
# 0 before CD onset; 1 after CD onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to PsA onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    # Time from baseline to first CD diagnosis, in years.
    t_base2cd <- as.numeric(
      x$CD_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No CD, or CD onset on or after the PsA/censoring date.
    # Treat the participant as unexposed throughout follow-up.
    
    if (
      is.na(x$CD_date) ||
      x$CD_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        CD_timevar = 0
      )
      
      
      # Scenario 2.
      # CD diagnosed on or before baseline.
      # In the CD-exposed state from baseline onward.
      
    } else if (
      x$CD_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        CD_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # CD onset during follow-up.
      # Split into intervals before and after CD onset.
      
    } else {
      
      # Before CD onset: the final PsA outcome cannot yet occur.
      x_before <- x
      x_before$event <- 0
      
      # After CD onset: retain the observed PsA outcome.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before CD onset.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2cd,
          CD_timevar = 0
        ),
        
        # After CD onset.
        data.frame(
          x_after,
          t_start = t_base2cd,
          t_stop = t_base2end,
          CD_timevar = 1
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

# Multivariable Cox regression.
f_crude <- Surv(t_start, t_stop, event) ~ CD_timevar + f.21022.0.0 + f.31.0.0
cox_crude <- coxph(f_crude, data = dat_long)
summary(cox_crude)

f_fully <- Surv(t_start, t_stop, event) ~ CD_timevar + 
  f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0
cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)


# Incorporate genetic risk in the analysis.
f_fully <- Surv(t_start, t_stop, event) ~ 
  CD_timevar * PSO_PRS_group +
  f.22009.0.1 + f.22009.0.2 + f.22009.0.3 + f.22009.0.4 +
  f.22009.0.5 + f.22009.0.6 + f.22009.0.7 + f.22009.0.8 +
  f.22009.0.9 + f.22009.0.10 +
  f.22000.0.0 + 
  f.21022.0.0 + 
  f.31.0.0 + 
  f.21001.0.0 + 
  f.738.0.0 + 
  f.20116.0.0 + 
  f.6138.0.0 + 
  f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)


# Joint effects for six groups.
beta <- coef(cox_fully)
vcov_mat <- vcov(cox_fully)

b1 <- which(names(beta) == "CD_timevar")                     
b2 <- which(names(beta) == "PSO_PRS_groupMedium")              
b3 <- which(names(beta) == "PSO_PRS_groupHigh")                
b4 <- which(names(beta) == "CD_timevar:PSO_PRS_groupMedium")  
b5 <- which(names(beta) == "CD_timevar:PSO_PRS_groupHigh")    

beta_sub <- beta[c(b1, b2, b3, b4, b5)]
vcov_sub <- vcov_mat[c(b1, b2, b3, b4, b5), c(b1, b2, b3, b4, b5)]

c1 <- c(0, 0, 0, 0, 0)   
c2 <- c(0, 1, 0, 0, 0)   
c3 <- c(0, 0, 1, 0, 0)   
c4 <- c(1, 0, 0, 0, 0)   
c5 <- c(1, 1, 0, 1, 0)   
c6 <- c(1, 0, 1, 0, 1)   

contrast_mat <- rbind(c1, c2, c3, c4, c5, c6)

logHR <- as.vector(contrast_mat %*% beta_sub)
se    <- sqrt(diag(contrast_mat %*% vcov_sub %*% t(contrast_mat)))
HR    <- exp(logHR)
lower <- exp(logHR - 1.96*se)
upper <- exp(logHR + 1.96*se)

result <- data.frame(
  Group = c(
    "No CD + Low PSO-PRS (Ref)",
    "No CD + Medium PSO-PRS",
    "No CD + High PSO-PRS",
    "CD + Low PSO-PRS",
    "CD + Medium PSO-PRS",
    "CD + High PSO-PRS"
  ),
  HR = round(HR, 2),
  Lower = round(lower, 2),
  Upper = round(upper, 2)
)

print(result, row.names = FALSE)

# This stage can run independently. HR00 refers to unexposed person-time with low PRS.
summarise_additive_interaction <- function(model, exposure, prs) {
  if (!inherits(model, "coxph") || !identical(model$xlevels[[prs]][1], "Low")) {
    stop("Expected a Cox model with Low as the PRS reference level.")
  }
  medium <- paste0(prs, "Medium")
  high <- paste0(prs, "High")
  coefficients <- coef(model)
  interaction_term <- function(level) {
    candidates <- c(paste(exposure, level, sep = ":"), paste(level, exposure, sep = ":"))
    found <- intersect(candidates, names(coefficients))
    if (length(found) != 1L) stop("Cannot identify interaction term for ", level)
    found
  }
  terms <- c(exposure, medium, high, interaction_term(medium), interaction_term(high))
  beta <- unname(coefficients[terms])
  V <- vcov(model)[terms, terms, drop = FALSE]
  if (any(!is.finite(beta)) || any(!is.finite(V))) stop("Non-finite Cox estimates.")

  delta_variance <- function(gradient, V, label) {
    value <- drop(t(gradient) %*% V %*% gradient)
    if (!is.finite(value) || value < -1e-10) {
      stop(label, ": delta-method variance could not be calculated.")
    }
    max(value, 0)
  }

  wald_p <- function(estimate, se, null = 0) {
    if (!is.finite(se) || se <= 0) return(NA_real_)
    2 * pnorm(-abs((estimate - null) / se))
  }

  calc_additive_interaction <- function(
      comparison,
      v10,
      v01,
      v11,
      beta,
      V,
      conf.level = 0.95
  ) {
    z_crit <- qnorm(1 - (1 - conf.level) / 2)
  
    HR00 <- 1
    HR10 <- unname(exp(sum(v10 * beta)))
    HR01 <- unname(exp(sum(v01 * beta)))
    HR11 <- unname(exp(sum(v11 * beta)))
  
    # ---------- RERI ----------
    # RERI = 0 under no additive interaction.
    RERI <- HR11 - HR10 - HR01 + 1
    gradient_RERI <- HR11 * v11 - HR10 * v10 - HR01 * v01
    se_RERI <- sqrt(delta_variance(
      gradient_RERI, V, paste0(comparison, " / RERI")
    ))
    ci_RERI <- RERI + c(-1, 1) * z_crit * se_RERI
  
    # ---------- AP ----------
    # Proportion attributable to interaction among participants with both exposures; AP = 0 in the absence of additive interaction.
    AP <- RERI / HR11
    gradient_AP <- gradient_RERI / HR11 - AP * v11
    se_AP <- sqrt(delta_variance(
      gradient_AP, V, paste0(comparison, " / AP")
    ))
    ci_AP <- AP + c(-1, 1) * z_crit * se_AP
  
    # ---------- S ----------
    # S = 1 in the absence of additive interaction; calculate CIs on the log(S) scale to avoid negative confidence limits.
    numerator_S <- HR11 - 1
    denominator_S <- HR10 + HR01 - 2
    S <- NA_real_
    ci_S <- c(NA_real_, NA_real_)
    p_S <- NA_real_
  
    if (
      abs(numerator_S) > sqrt(.Machine$double.eps) &&
      abs(denominator_S) > sqrt(.Machine$double.eps)
    ) {
      S_candidate <- numerator_S / denominator_S
    
      if (is.finite(S_candidate) && S_candidate > 0) {
        S <- S_candidate
        gradient_logS <-
          (HR11 / numerator_S) * v11 -
          (HR10 * v10 + HR01 * v01) / denominator_S
      
        se_logS <- sqrt(delta_variance(
          gradient_logS, V, paste0(comparison, " / log(S)")
        ))
        ci_S <- exp(log(S) + c(-1, 1) * z_crit * se_logS)
        p_S <- wald_p(log(S), se_logS, null = 0)
      }
    }
  
    S_interpretable <- HR10 > 1 && HR01 > 1 && HR11 > 1 &&
      denominator_S > 0
  
    if (!S_interpretable) {
      warning(
        comparison,
        " has at least one individual effect <= 1; the conventional synergy interpretation of S may not apply."
      )
    }
  
    list(
      result = data.frame(
        PRS_comparison = comparison,
        HR00 = HR00,
        HR10 = HR10,
        HR01 = HR01,
        HR11 = HR11,
        RERI = RERI,
        RERI_lower95 = ci_RERI[1],
        RERI_upper95 = ci_RERI[2],
        RERI_p = wald_p(RERI, se_RERI, null = 0),
        AP = AP,
        AP_lower95 = ci_AP[1],
        AP_upper95 = ci_AP[2],
        AP_p = wald_p(AP, se_AP, null = 0),
        S = S,
        S_lower95 = ci_S[1],
        S_upper95 = ci_S[2],
        S_p = p_S,
        S_interpretable = S_interpretable,
        check.names = FALSE
      ),
      gradient_RERI = gradient_RERI
    )
  }

  v10 <- c(1, 0, 0, 0, 0)
  medium_result <- calc_additive_interaction("Medium vs Low", v10,
    c(0, 1, 0, 0, 0), c(1, 1, 0, 1, 0), beta, V)
  high_result <- calc_additive_interaction("High vs Low", v10,
    c(0, 0, 1, 0, 0), c(1, 0, 1, 0, 1), beta, V)

  estimates <- rbind(medium_result$result, high_result$result)
  gradients <- rbind(medium_result$gradient_RERI, high_result$gradient_RERI)
  covariance <- gradients %*% V %*% t(gradients)
  df <- qr(covariance)$rank
  if (df != 2L) stop("Rank-deficient covariance for the joint RERI test.")
  reri <- estimates$RERI
  statistic <- drop(t(reri) %*% solve(covariance, reri))
  global <- data.frame(Test = "Both RERI = 0", Chi_square = statistic, df = df,
                       P_value = pchisq(statistic, df, lower.tail = FALSE))
  list(estimates = estimates, global = global)
}


interaction <- summarise_additive_interaction(cox_fully, "CD_timevar", "PSO_PRS_group")
additive_result <- interaction$estimates
global_additive_test <- interaction$global
cat("\n===== CD x PSO-PRS =====\n")
additive_result_print <- additive_result
numeric_columns <- vapply(additive_result, is.numeric, logical(1))
additive_result_print[numeric_columns] <- lapply(additive_result[numeric_columns], round, 4)
print(additive_result_print, row.names = FALSE)
global_additive_test_print <- global_additive_test
global_additive_test_print[c("Chi_square", "P_value")] <-
  round(global_additive_test[c("Chi_square", "P_value")], 4)
print(global_additive_test_print, row.names = FALSE)


# ==================== PH 假定检验 ====================
ph_test <- cox.zph(cox_fully)
print(ph_test)


# Association of UC with the hazard of PSO, incorporating genetic risk.

# Load R packages and import data.
library(survival)
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(data.table)

dat <- prepared_cohort

# Data cleaning: date conversion and covariate coding.
dat <- dat %>% mutate(across(ends_with("_date"), as.Date))

dat <- dat %>%
  mutate(
    end_date = pmin(PSO_date, death_date, lost_followup_date, cutoff_date, na.rm = TRUE)
  )

dat$event <- dat$PSO_status

# Group the psoriasis polygenic risk score into tertiles.
dat$PSO_PRS_group <- ntile(dat$f.26269.0.0, 3)
dat$PSO_PRS_group <- factor(dat$PSO_PRS_group, 
                            levels = c(1,2,3), 
                            labels = c("Low", "Medium", "High"))
table(dat$PSO_PRS_group, useNA = "ifany")

# ==================== Construct time-varying UC data ====================
# 0 before UC onset and 1 after UC onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to PSO onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    # Time from baseline to first UC diagnosis, in years.
    t_base2uc <- as.numeric(
      x$UC_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No UC, or UC onset on or after the PSO/censoring date.
    # Treat the participant as unexposed throughout follow-up.
    
    if (
      is.na(x$UC_date) ||
      x$UC_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        UC_timevar = 0
      )
      
      
      # Scenario 2.
      # UC present before or on the baseline date.
      # UC exposure is present from baseline onward.
      
    } else if (
      x$UC_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        UC_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # UC onset during follow-up.
      # Split follow-up into intervals before and after UC onset.
      
    } else {
      
      # Before UC onset: the final PSO outcome cannot yet occur.
      x_before <- x
      x_before$event <- 0
      
      # After UC onset: retain the actual PSO outcome.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before UC onset.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2uc,
          UC_timevar = 0
        ),
        
        # After UC onset.
        data.frame(
          x_after,
          t_start = t_base2uc,
          t_stop = t_base2end,
          UC_timevar = 1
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


# Multivariable Cox regression.
f_crude <- Surv(t_start, t_stop, event) ~ UC_timevar + f.21022.0.0 + f.31.0.0
cox_crude <- coxph(f_crude, data = dat_long)
summary(cox_crude)

f_fully <- Surv(t_start, t_stop, event) ~ UC_timevar + 
  f.21022.0.0 + f.31.0.0 + f.21001.0.0 + f.738.0.0 + 
  f.20116.0.0 + f.6138.0.0 + f.189.0.0
cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)

# Genetic analysis: UC x PSO_PRS interaction.
f_fully <- Surv(t_start, t_stop, event) ~ 
  UC_timevar * PSO_PRS_group +
  f.22009.0.1 + f.22009.0.2 + f.22009.0.3 + f.22009.0.4 +
  f.22009.0.5 + f.22009.0.6 + f.22009.0.7 + f.22009.0.8 +
  f.22009.0.9 + f.22009.0.10 +
  f.22000.0.0 + 
  f.21022.0.0 + 
  f.31.0.0 + 
  f.21001.0.0 + 
  f.738.0.0 + 
  f.20116.0.0 + 
  f.6138.0.0 + 
  f.189.0.0

cox_fully <- coxph(f_fully, data = dat_long)
summary(cox_fully)
anova(cox_fully)

# Joint associations across six groups.
beta <- coef(cox_fully)
vcov_mat <- vcov(cox_fully)

b1 <- which(names(beta) == "UC_timevar")                     
b2 <- which(names(beta) == "PSO_PRS_groupMedium")              
b3 <- which(names(beta) == "PSO_PRS_groupHigh")                
b4 <- which(names(beta) == "UC_timevar:PSO_PRS_groupMedium")  
b5 <- which(names(beta) == "UC_timevar:PSO_PRS_groupHigh")    

beta_sub <- beta[c(b1, b2, b3, b4, b5)]
vcov_sub <- vcov_mat[c(b1, b2, b3, b4, b5), c(b1, b2, b3, b4, b5)]

c1 <- c(0, 0, 0, 0, 0)   
c2 <- c(0, 1, 0, 0, 0)   
c3 <- c(0, 0, 1, 0, 0)   
c4 <- c(1, 0, 0, 0, 0)   
c5 <- c(1, 1, 0, 1, 0)   
c6 <- c(1, 0, 1, 0, 1)   

contrast_mat <- rbind(c1, c2, c3, c4, c5, c6)

logHR <- as.vector(contrast_mat %*% beta_sub)
se    <- sqrt(diag(contrast_mat %*% vcov_sub %*% t(contrast_mat)))
HR    <- exp(logHR)
lower <- exp(logHR - 1.96*se)
upper <- exp(logHR + 1.96*se)

result <- data.frame(
  Group = c(
    "No UC + Low PSO-PRS (Ref)",
    "No UC + Medium PSO-PRS",
    "No UC + High PSO-PRS",
    "UC + Low PSO-PRS",
    "UC + Medium PSO-PRS",
    "UC + High PSO-PRS"
  ),
  HR = round(HR, 2),
  Lower = round(lower, 2),
  Upper = round(upper, 2)
)

print(result, row.names = FALSE)

interaction <- summarise_additive_interaction(cox_fully, "UC_timevar", "PSO_PRS_group")
additive_result <- interaction$estimates
global_additive_test <- interaction$global
cat("\n===== UC x PSO-PRS =====\n")
additive_result_print <- additive_result
numeric_columns <- vapply(additive_result, is.numeric, logical(1))
additive_result_print[numeric_columns] <- lapply(additive_result[numeric_columns], round, 4)
print(additive_result_print, row.names = FALSE)
global_additive_test_print <- global_additive_test
global_additive_test_print[c("Chi_square", "P_value")] <-
  round(global_additive_test[c("Chi_square", "P_value")], 4)
print(global_additive_test_print, row.names = FALSE)


# ==================== PH 假定检验 ====================
ph_test <- cox.zph(cox_fully)
print(ph_test)
# Bidirectional cohort models.
# Run individual stages with RUN_ANALYSIS.R as described in README.md.

# ==== Stage 05 | pso to ibd models ====
####### Investigate PSO to IBD after excluding participants with IBD at baseline.
ukb_pso_ibd <- read.table(study_input("ukb_pso_ibd.txt"), header = TRUE, sep = "\t")
ukb_pso_ibd <- ukb_pso_ibd[, -c(1:290)]

# Extract row names and place them in a new first column.
# Extract rownames() and use them as eid.
ukb_pso_ibd$eid <- rownames(ukb_pso_ibd)

# ========== Move eid to the first column ==========
# Move eid first, followed by all remaining columns.
ukb_pso_ibd <- ukb_pso_ibd[, c("eid", setdiff(names(ukb_pso_ibd), "eid"))]


# Create PSO_status from f.131742.0.0: NA = 0; nonmissing = 1.
ukb_pso_ibd$PSO_status <- ifelse(is.na(ukb_pso_ibd$f.131742.0.0), 0, 1)
table(ukb_pso_ibd$PSO_status) 

# Create PsA_status.
PsA_final_clean <- read.table(study_input("PsA_final_clean.txt"), header = TRUE, sep = "\t")
# Count rows with missing PsA_status.
sum(is.na(PsA_final_clean$PsA_status))
missing_eid <- PsA_final_clean$eid[is.na(PsA_final_clean$PsA_status)]
missing_eid

# Create the matching vector.
psa_eid <- PsA_final_clean$eid[PsA_final_clean$PsA_status %in% c(1,2)]

# Assign values.
ukb_pso_ibd$PsA_status <- as.integer(ukb_pso_ibd$PSO_status == 1 & ukb_pso_ibd$eid %in% psa_eid)
# Inspect the counts of 1 and 0.
table(ukb_pso_ibd$PsA_status, useNA = "ifany")


# Create Non_PsA_status.
ukb_pso_ibd$Non_PsA_status <- ifelse(
  ukb_pso_ibd$PSO_status == 1 & ukb_pso_ibd$PsA_status == 0,
  1,  # Psoriasis without PsA -> 1.
  0   # Set all other cases to 0.
)


# Create CD_status: 0 for NA, 1 for nonmissing values.
ukb_pso_ibd$CD_status <- ifelse(is.na(ukb_pso_ibd$f.131626.0.0), 0, 1)
table(ukb_pso_ibd$CD_status) 

# Create UC_status: NA = 0; nonmissing = 1.
ukb_pso_ibd$UC_status <- ifelse(is.na(ukb_pso_ibd$f.131628.0.0), 0, 1)
table(ukb_pso_ibd$UC_status) 

# Create IBD_status: 0 if both CD and UC are 0; 1 if either is nonzero.
ukb_pso_ibd$IBD_status <- ifelse(
  ukb_pso_ibd$CD_status == 0 & ukb_pso_ibd$UC_status == 0,
  0,
  1
)
table(ukb_pso_ibd$IBD_status) 

# Count participants with both CD = 1 and UC = 1 (overlapping cases).
table(ukb_pso_ibd$CD_status, ukb_pso_ibd$UC_status)


## Create PSO_time as an exact copy of f.131742.0.0.
ukb_pso_ibd$PSO_time <- ukb_pso_ibd$f.131742.0.0

# Create PsA_time: use f.131742.0.0 when PsA_status = 1; use NA when PsA_status = 0.
ukb_pso_ibd$PsA_time <- ifelse(
  ukb_pso_ibd$PsA_status == 1,
  ukb_pso_ibd$f.131742.0.0,
  NA
)

# Create the Non_PsA_time column.
ukb_pso_ibd$Non_PsA_time <- ifelse(
  ukb_pso_ibd$Non_PsA_status == 1,
  ukb_pso_ibd$f.131742.0.0,
  NA
)

# Create CD_time as an exact copy of f.131626.0.0.
ukb_pso_ibd$CD_time <- ukb_pso_ibd$f.131626.0.0


# Create UC_time by copying f.131628.0.0 exactly.
ukb_pso_ibd$UC_time <- ukb_pso_ibd$f.131628.0.0


# Create IBD_time as the earlier diagnosis time from CD_time and UC_time.
ukb_pso_ibd$IBD_time <- pmin(ukb_pso_ibd$CD_time, ukb_pso_ibd$UC_time, na.rm = TRUE)


# Create baseline_time as an exact copy of f.53.0.0.
ukb_pso_ibd$baseline_time <- ukb_pso_ibd$f.53.0.0


### Date of death.
# Combine death dates: prefer the latest f.40000.1.0; otherwise use f.40000.0.0.
ukb_pso_ibd$death_time <- ifelse(
  !is.na(ukb_pso_ibd$f.40000.1.0),
  ukb_pso_ibd$f.40000.1.0,
  ukb_pso_ibd$f.40000.0.0
)
sum(!is.na(ukb_pso_ibd$death_time))

### Date of loss to follow-up.
# Add a loss-to-follow-up date column as an exact copy of f.191.0.0.
ukb_pso_ibd$lost_followup_time <- ukb_pso_ibd$f.191.0.0
sum(!is.na(ukb_pso_ibd$lost_followup_time))

### Administrative cutoff date: cutoff_date.
# Add cutoff_date with 2025-12-31 in every row.
ukb_pso_ibd$cutoff_date <- as.Date("2025-12-31")

# Replace "time" with "date" in all column names.
names(ukb_pso_ibd) <- gsub("time", "date", names(ukb_pso_ibd))


ukb_pso_ibd$total_diet_score <- model_diet_category(ukb_pso_ibd)

write.table(ukb_pso_ibd, 
            file = study_output("ukb_pso_ibd_final.txt"), 
            sep = "\t")

ukb_pso_ibd_final <- read.table(study_input("ukb_pso_ibd_final.txt"), header = TRUE, sep = "\t")



# Association of PSO with IBD hazard.

# ==================== Load R packages and import data ====================
# Required packages; if missing, first run install.packages(c("survival", "dplyr", "lubridate")).
library(survival)
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(data.table)
# Import the final dataset.
dat  <- read.table(study_input("ukb_pso_ibd_final.txt"), header = TRUE, sep = "\t")
dat <- prepare_model_covariates(dat)


# Analyze PSO in three categories.

# ==================== Clean data: date formats and follow-up endpoint ====================

# Convert all dates to Date format.
dat <- dat %>% 
  mutate(across(ends_with("_date"), as.Date))

# Set the end of follow-up to the earliest of the four dates.
dat <- dat %>%
  mutate(
    end_date = pmin(IBD_date, death_date, lost_followup_date, cutoff_date, na.rm = TRUE)
  )

# Use the supplied IBD_status as the outcome: 1 = incident disease; 0 = censored.
dat$event <- dat$IBD_status



# Construct time-varying data: 0 before PSO and 1 after PSO.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Calculate follow-up time in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    # This interval is meaningful only when PSO_date is nonmissing.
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
        
        # Before PSO onset: exposure = 0 and the IBD outcome has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2pso,
          PSO_timevar = 0
        ),
        
        # After PSO onset: exposure = 1; retain the actual IBD outcome status.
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


# Univariable Cox regressions for covariate screening.

covs <- c(
  "f.21022.0.0", 
  "f.31.0.0", 
  "f.21000.0.0",
  "f.21001.0.0", 
  "f.20116.0.0", 
  "f.20117.0.0", 
  "f.738.0.0", 
  "f.6138.0.0",
  "f.22040.0.0", 
  "total_diet_score", 
  "f.189.0.0", 
  "f.6142.0.0"
)

# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(paste0("Surv(t_start, t_stop, event) ~ ", v))
  m <- coxph(f, data = dat_long)
  s <- summary(m)
  
  data.frame(
    var = v,
    HR  = s$coef[1, "exp(coef)"],
    p   = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>% 
  bind_rows()

# Print univariable results to inspect P values.
print(univ_res)


# ==================== Multivariable time-varying Cox regression (main model) ====================

# Construct the model formula.
# Reduced-adjustment model including only age and sex.
f_crude <- Surv(t_start, t_stop, event) ~ PSO_timevar + f.21022.0.0 + f.31.0.0

# Fit the reduced-adjustment model.
cox_crude <- coxph(f_crude, data = dat_long)

# Print results.
summary(cox_crude)


# Fully adjusted model.


# Fully adjusted model including age, sex, BMI, smoking status, income, education, and Townsend deprivation index.
#  fully adjusted model
# Include age, sex, BMI, smoking, household income, education and deprivation index.
f_fully <- Surv(t_start, t_stop, event) ~ PSO_timevar + 
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # body mass index (BMI)
  f.738.0.0 +      # smoking status
  f.20116.0.0 +    # household income
  f.6138.0.0 +     # education
  f.189.0.0        # Townsend deprivation index

# Fit the model.
cox_fully <- coxph(f_fully, data = dat_long)

# Display results: HR, 95% CI and P value.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# Association of PSO with CD.

# ==================== Clean data: date formats and follow-up endpoint ====================

# Convert all dates to Date format.
dat <- dat %>% 
  mutate(across(ends_with("_date"), as.Date))

# Set the end of follow-up to the earliest of the four dates.
dat <- dat %>%
  mutate(
    end_date = pmin(
      CD_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )   

# Use CD_status as the outcome (1 = CD event; 0 = censored).
dat$event <- dat$CD_status



# ==================== Construct time-varying data: 0 before PSO, 1 after PSO ====================

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Calculate follow-up from baseline to CD or censoring, in years.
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


# Univariable Cox regressions for covariate screening.

covs <- c(
  "f.21022.0.0", 
  "f.31.0.0", 
  "f.21000.0.0",
  "f.21001.0.0", 
  "f.20116.0.0", 
  "f.20117.0.0", 
  "f.738.0.0", 
  "f.6138.0.0",
  "f.22040.0.0", 
  "total_diet_score", 
  "f.189.0.0", 
  "f.6142.0.0"
)

# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>% 
  bind_rows()

# Display univariable results.
print(univ_res)


# ==================== Multivariable time-varying Cox regression (main model) ====================

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  PSO_timevar +
  f.21022.0.0 +
  f.31.0.0

# Fit the model.
cox_crude <- coxph(
  f_crude,
  data = dat_long
)

# Print results.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  PSO_timevar + 
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # smoking status
  f.20116.0.0 +    # household income
  f.6138.0.0 +     # education
  f.189.0.0        # Townsend deprivation index

# Fit the model.
cox_fully <- coxph(
  f_fully,
  data = dat_long
)

# Output the HR, 95% CI and P value for PSO -> CD.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# ===================================== Association of PSO with UC =====================================


# ==================== Clean data: date formats and follow-up endpoint ====================

# Convert all dates to Date format.
dat <- dat %>% 
  mutate(across(ends_with("_date"), as.Date))

# Set the end of follow-up to the earliest of the four dates.
dat <- dat %>%
  mutate(
    end_date = pmin(
      UC_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )   

# Use UC_status as the outcome: 1 = incident UC; 0 = censored.
dat$event <- dat$UC_status



# ==================== Construct time-varying data: 0 before PSO, 1 after PSO ====================

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Calculate time from baseline to UC or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    # Calculate time from baseline to PSO diagnosis, in years.
    t_base2pso <- as.numeric(
      x$PSO_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No PSO, or PSO onset on or after the follow-up endpoint.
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
        
        # Before PSO onset: exposure = 0 and the UC event has not occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2pso,
          PSO_timevar = 0
        ),
        
        # After PSO onset: exposure = 1; retain the observed UC outcome status.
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


# Univariable Cox regressions for covariate screening.

covs <- c(
  "f.21022.0.0", 
  "f.31.0.0", 
  "f.21000.0.0",
  "f.21001.0.0", 
  "f.20116.0.0", 
  "f.20117.0.0", 
  "f.738.0.0", 
  "f.6138.0.0",
  "f.22040.0.0", 
  "total_diet_score", 
  "f.189.0.0", 
  "f.6142.0.0"
)

# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>% 
  bind_rows()

# Display univariable results.
print(univ_res)


# ==================== Multivariable time-varying Cox regression (main model) ====================

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  PSO_timevar +
  f.21022.0.0 +
  f.31.0.0

# Fit the model.
cox_crude <- coxph(
  f_crude,
  data = dat_long
)

# Print results.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  PSO_timevar + 
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index

# Fit the model.
cox_fully <- coxph(
  f_fully,
  data = dat_long
)

# Print the HR, 95% CI, and P value for PSO to UC.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# Association of PsA with IBD.


# ==================== Clean data: date formats and follow-up endpoint ====================

# Convert all dates to Date format.
dat <- dat %>% 
  mutate(across(ends_with("_date"), as.Date))


# Set the end of follow-up to the earliest of the four dates.
dat <- dat %>%
  mutate(
    end_date = pmin(
      IBD_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use IBD_status directly as the outcome: 1 = Incident IBD; 0 = Censored.
dat$event <- dat$IBD_status



# ==================== Construct time-varying data: 0 before PsA, 1 after PsA ====================

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Calculate time from baseline to IBD or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Calculate time from baseline to PsA diagnosis, in years.
    t_base2psa <- as.numeric(
      x$PsA_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No PsA, or PsA occurs on or after the follow-up endpoint.
    # PsA_timevar remains 0 throughout follow-up.
    
    if (
      is.na(x$PsA_date) ||
      x$PsA_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PsA_timevar = 0
      )
      
      
      # Scenario 2.
      # PsA diagnosed on or before baseline.
      # PsA exposure is present from baseline.
      
    } else if (
      x$PsA_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PsA_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # PsA occurs during follow-up.
      # Split follow-up into intervals before and after PsA onset.
      
    } else {
      
      # Time interval before PsA onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after PsA onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before PsA onset: exposure = 0 and the IBD outcome has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2psa,
          PsA_timevar = 0
        ),
        
        # After PsA onset: exposure = 1; retain the observed IBD outcome status.
        data.frame(
          x_after,
          t_start = t_base2psa,
          t_stop = t_base2end,
          PsA_timevar = 1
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


# Univariable Cox regression for covariate screening.

covs <- c(
  "f.21022.0.0", 
  "f.31.0.0", 
  "f.21000.0.0",
  "f.21001.0.0", 
  "f.20116.0.0", 
  "f.20117.0.0", 
  "f.738.0.0", 
  "f.6138.0.0",
  "f.22040.0.0", 
  "total_diet_score", 
  "f.189.0.0", 
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>% 
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression: main model.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  PsA_timevar +
  f.21022.0.0 +
  f.31.0.0


# Fit the age- and sex-adjusted model.
cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  PsA_timevar + 
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


# Fit the fully adjusted model.
cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Output the HR, 95% CI and P value for PsA -> IBD.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# Association of PsA with CD.


# ==================== Clean data: date formats and follow-up endpoint ====================

# Convert all dates to Date format.
dat <- dat %>% 
  mutate(across(ends_with("_date"), as.Date))


# Set the end of follow-up to the earliest of the four dates.
dat <- dat %>%
  mutate(
    end_date = pmin(
      CD_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use CD_status directly as the outcome (1 = CD event; 0 = censored).
dat$event <- dat$CD_status



# ==================== Construct time-varying data: 0 before PsA, 1 after PsA ====================

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Calculate follow-up from baseline to CD or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Calculate time from baseline to PsA diagnosis, in years.
    t_base2psa <- as.numeric(
      x$PsA_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No PsA, or PsA occurs on or after the follow-up endpoint.
    # PsA_timevar remains 0 throughout follow-up.
    
    if (
      is.na(x$PsA_date) ||
      x$PsA_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PsA_timevar = 0
      )
      
      
      # Scenario 2.
      # PsA diagnosed on or before baseline.
      # PsA exposure is present from baseline.
      
    } else if (
      x$PsA_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PsA_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # PsA occurs during follow-up.
      # Split follow-up into intervals before and after PsA onset.
      
    } else {
      
      # Time interval before PsA onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after PsA onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before PsA onset: exposure = 0 and the CD event has not occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2psa,
          PsA_timevar = 0
        ),
        
        # After PsA onset: exposure = 1; retain the actual CD outcome status.
        data.frame(
          x_after,
          t_start = t_base2psa,
          t_stop = t_base2end,
          PsA_timevar = 1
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


# Univariable Cox regression for covariate screening.

covs <- c(
  "f.21022.0.0", 
  "f.31.0.0", 
  "f.21000.0.0",
  "f.21001.0.0", 
  "f.20116.0.0", 
  "f.20117.0.0", 
  "f.738.0.0", 
  "f.6138.0.0",
  "f.22040.0.0", 
  "total_diet_score", 
  "f.189.0.0", 
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>% 
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression: main model.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  PsA_timevar +
  f.21022.0.0 +
  f.31.0.0


# Fit the age- and sex-adjusted model.
cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  PsA_timevar + 
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


# Fit the fully adjusted model.
cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Display the PsA-to-CD HR, 95% CI and P value.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# ============================== Association of PsA with UC ==============================


# ==================== Clean data: date formats and follow-up endpoint ====================

# Convert all dates to Date format.
dat <- dat %>% 
  mutate(across(ends_with("_date"), as.Date))


# Define follow-up end as the earliest of UC, death, loss to follow-up and the cutoff date.
dat <- dat %>%
  mutate(
    end_date = pmin(
      UC_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use UC_status as the outcome: 1 = incident UC; 0 = censored.
dat$event <- dat$UC_status



# ==================== Construct time-varying data: 0 before PsA, 1 after PsA ====================

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to UC onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Time from baseline to PsA diagnosis, in years.
    t_base2psa <- as.numeric(
      x$PsA_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No PsA, or PsA occurs on or after the follow-up endpoint.
    # PsA_timevar remains 0 throughout follow-up.
    
    if (
      is.na(x$PsA_date) ||
      x$PsA_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PsA_timevar = 0
      )
      
      
      # Scenario 2.
      # PsA diagnosed on or before baseline.
      # PsA exposure is present from baseline.
      
    } else if (
      x$PsA_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        PsA_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # PsA occurs during follow-up.
      # Split into intervals before and after PsA onset.
      
    } else {
      
      # Before PsA onset.
      x_before <- x
      x_before$event <- 0
      
      # After PsA onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before PsA onset: unexposed and UC has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2psa,
          PsA_timevar = 0
        ),
        
        # After PsA onset: exposed; retain the observed UC outcome status.
        data.frame(
          x_after,
          t_start = t_base2psa,
          t_stop = t_base2end,
          PsA_timevar = 1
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


# ==================== Univariable Cox regression ====================

covs <- c(
  "f.21022.0.0", 
  "f.31.0.0", 
  "f.21000.0.0",
  "f.21001.0.0", 
  "f.20116.0.0", 
  "f.20117.0.0", 
  "f.738.0.0", 
  "f.6138.0.0",
  "f.22040.0.0", 
  "total_diet_score", 
  "f.189.0.0", 
  "f.6142.0.0"
)


univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>% 
  bind_rows()


print(univ_res)


# Multivariable time-varying Cox regression.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  PsA_timevar +
  f.21022.0.0 +
  f.31.0.0


cox_crude <- coxph(
  f_crude,
  data = dat_long
)


summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  PsA_timevar + 
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Print the HR, 95% CI, and P value for PsA to UC.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# Association of Non_PsA with IBD.


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Use the earliest date of IBD, death, loss to follow-up, or administrative censoring.
dat <- dat %>%
  mutate(
    end_date = pmin(
      IBD_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use IBD_status as the outcome: 1 = Incident IBD; 0 = Censored.
dat$event <- dat$IBD_status



# Construct time-varying data.
# 0 before Non_PsA onset; 1 after Non_PsA onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to IBD onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Time from baseline to first Non_PsA diagnosis, in years.
    t_base2nonpsa <- as.numeric(
      x$Non_PsA_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No Non_PsA, or Non_PsA onset on or after the follow-up endpoint.
    # Non_PsA_timevar = 0 throughout follow-up.
    
    if (
      is.na(x$Non_PsA_date) ||
      x$Non_PsA_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        Non_PsA_timevar = 0
      )
      
      
      # Scenario 2.
      # Non_PsA present before or on the baseline date.
      # Non_PsA exposure is present from baseline onward.
      
    } else if (
      x$Non_PsA_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        Non_PsA_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # Non_PsA onset during follow-up.
      # Split into intervals before and after Non_PsA onset.
      
    } else {
      
      # Before Non_PsA onset.
      x_before <- x
      x_before$event <- 0
      
      # After Non_PsA onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before Non_PsA onset: exposure = 0 and IBD has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2nonpsa,
          Non_PsA_timevar = 0
        ),
        
        # After Non_PsA onset: exposure = 1; retain the actual IBD outcome status.
        data.frame(
          x_after,
          t_start = t_base2nonpsa,
          t_stop = t_base2end,
          Non_PsA_timevar = 1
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


# ==================== Univariable Cox regression ====================

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


print(univ_res)


# Multivariable time-varying Cox regression.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  Non_PsA_timevar +
  f.21022.0.0 +
  f.31.0.0


cox_crude <- coxph(
  f_crude,
  data = dat_long
)


summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  Non_PsA_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Print the HR, 95% CI, and P value for Non_PsA to IBD.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# ========================== Association of Non_PsA with CD ==========================


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Take the earliest of CD, death, loss to follow-up and administrative cutoff dates.
dat <- dat %>%
  mutate(
    end_date = pmin(
      CD_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use CD_status as the outcome (1 = CD event; 0 = censored).
dat$event <- dat$CD_status



# Construct time-varying data.
# 0 before Non_PsA onset; 1 after Non_PsA onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to CD onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Time from baseline to first Non_PsA diagnosis, in years.
    t_base2nonpsa <- as.numeric(
      x$Non_PsA_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No Non_PsA, or Non_PsA onset on or after the follow-up endpoint.
    # Non_PsA_timevar = 0 throughout follow-up.
    
    if (
      is.na(x$Non_PsA_date) ||
      x$Non_PsA_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        Non_PsA_timevar = 0
      )
      
      
      # Scenario 2.
      # Non_PsA present before or on the baseline date.
      # Non_PsA exposure is present from baseline onward.
      
    } else if (
      x$Non_PsA_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        Non_PsA_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # Non_PsA onset during follow-up.
      # Split into intervals before and after Non_PsA onset.
      
    } else {
      
      # Before Non_PsA onset.
      x_before <- x
      x_before$event <- 0
      
      # After Non_PsA onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before Non_PsA onset: exposure = 0 and CD has not occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2nonpsa,
          Non_PsA_timevar = 0
        ),
        
        # After Non_PsA onset: exposure = 1 and retain the observed CD outcome status.
        data.frame(
          x_after,
          t_start = t_base2nonpsa,
          t_stop = t_base2end,
          Non_PsA_timevar = 1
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


# ==================== Univariable Cox regression ====================

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  Non_PsA_timevar +
  f.21022.0.0 +
  f.31.0.0


cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  Non_PsA_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Output the HR, 95% CI and P value for Non_PsA -> CD.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# Association of Non_PsA with UC.


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Take the earliest of UC, death, loss to follow-up and administrative cutoff dates.
dat <- dat %>%
  mutate(
    end_date = pmin(
      UC_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use UC_status as the outcome: 1 = incident UC; 0 = censored.
dat$event <- dat$UC_status



# Construct time-varying data.
# 0 before Non_PsA onset; 1 after Non_PsA onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to UC onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Time from baseline to first Non_PsA diagnosis, in years.
    t_base2nonpsa <- as.numeric(
      x$Non_PsA_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No Non_PsA, or Non_PsA onset on or after the follow-up endpoint.
    # Non_PsA_timevar = 0 throughout follow-up.
    
    if (
      is.na(x$Non_PsA_date) ||
      x$Non_PsA_date >= x$end_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        Non_PsA_timevar = 0
      )
      
      
      # Scenario 2.
      # Non_PsA present before or on the baseline date.
      # Non_PsA exposure is present from baseline onward.
      
    } else if (
      x$Non_PsA_date <= x$baseline_date
    ) {
      
      data.frame(
        x,
        t_start = 0,
        t_stop = t_base2end,
        Non_PsA_timevar = 1
      )
      
      
      # ==================== Case 3 ====================
      # Non_PsA onset during follow-up.
      # Split into intervals before and after Non_PsA onset.
      
    } else {
      
      # Before Non_PsA onset.
      x_before <- x
      x_before$event <- 0
      
      # After Non_PsA onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before Non_PsA onset: exposure = 0 and UC has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2nonpsa,
          Non_PsA_timevar = 0
        ),
        
        # After Non_PsA onset: exposure = 1; retain the observed UC outcome status.
        data.frame(
          x_after,
          t_start = t_base2nonpsa,
          t_stop = t_base2end,
          Non_PsA_timevar = 1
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


# ==================== Univariable Cox regression ====================

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  Non_PsA_timevar +
  f.21022.0.0 +
  f.31.0.0


cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  Non_PsA_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Display the Non_PsA-to-UC HR, 95% CI and P value.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# ==== Stage 06 | ibd to pso models ====
####### Examine IBD -> PSO after excluding participants with PSO at baseline.
ukb_ibd_pso <- read.table(study_input("ukb_ibd_pso.txt"), header = TRUE, sep = "\t")
ukb_ibd_pso <- ukb_ibd_pso[, -c(1:290)]

# Extract row names and place them in a new first column.
# Extract rownames() and use them as eid.
ukb_ibd_pso$eid <- rownames(ukb_ibd_pso)

# ========== Move eid to the first column ==========
# Move eid first, followed by all remaining columns.
ukb_ibd_pso <- ukb_ibd_pso[, c("eid", setdiff(names(ukb_ibd_pso), "eid"))]


# Create PSO_status from f.131742.0.0: NA = 0; nonmissing = 1.
ukb_ibd_pso$PSO_status <- ifelse(is.na(ukb_ibd_pso$f.131742.0.0), 0, 1)
table(ukb_ibd_pso$PSO_status) 

# Create PsA_status.
PsA_final_clean <- read.table(study_input("PsA_final_clean.txt"), header = TRUE, sep = "\t")
# Count rows with missing PsA_status.
sum(is.na(PsA_final_clean$PsA_status))
missing_eid <- PsA_final_clean$eid[is.na(PsA_final_clean$PsA_status)]
missing_eid

# Create the matching vector.
psa_eid <- PsA_final_clean$eid[PsA_final_clean$PsA_status %in% c(1,2)]

# Assign values.
ukb_ibd_pso$PsA_status <- as.integer(ukb_ibd_pso$PSO_status == 1 & ukb_ibd_pso$eid %in% psa_eid)
# Inspect the counts of 1 and 0.
table(ukb_ibd_pso$PsA_status, useNA = "ifany")


# Create Non_PsA_status.
ukb_ibd_pso$Non_PsA_status <- ifelse(
  ukb_ibd_pso$PSO_status == 1 & ukb_ibd_pso$PsA_status == 0,
  1,  # Psoriasis without PsA -> 1.
  0   # Set all other cases to 0.
)


# Create CD_status: 0 for NA, 1 for nonmissing values.
ukb_ibd_pso$CD_status <- ifelse(is.na(ukb_ibd_pso$f.131626.0.0), 0, 1)
table(ukb_ibd_pso$CD_status) 

# Create UC_status: NA = 0; nonmissing = 1.
ukb_ibd_pso$UC_status <- ifelse(is.na(ukb_ibd_pso$f.131628.0.0), 0, 1)
table(ukb_ibd_pso$UC_status) 

# Create IBD_status: 0 if both CD and UC are 0; 1 if either is nonzero.
ukb_ibd_pso$IBD_status <- ifelse(
  ukb_ibd_pso$CD_status == 0 & ukb_ibd_pso$UC_status == 0,
  0,
  1
)
table(ukb_ibd_pso$IBD_status) 

# Count participants with both CD = 1 and UC = 1 (overlapping cases).
table(ukb_ibd_pso$CD_status, ukb_ibd_pso$UC_status)


## Create PSO_time as an exact copy of f.131742.0.0.
ukb_ibd_pso$PSO_time <- ukb_ibd_pso$f.131742.0.0

# Create PsA_time: use f.131742.0.0 when PsA_status = 1; use NA when PsA_status = 0.
ukb_ibd_pso$PsA_time <- ifelse(
  ukb_ibd_pso$PsA_status == 1,
  ukb_ibd_pso$f.131742.0.0,
  NA
)

# Create the Non_PsA_time column.
ukb_ibd_pso$Non_PsA_time <- ifelse(
  ukb_ibd_pso$Non_PsA_status == 1,
  ukb_ibd_pso$f.131742.0.0,
  NA
)

# Create CD_time as an exact copy of f.131626.0.0.
ukb_ibd_pso$CD_time <- ukb_ibd_pso$f.131626.0.0


# Create UC_time by copying f.131628.0.0 exactly.
ukb_ibd_pso$UC_time <- ukb_ibd_pso$f.131628.0.0


# Create IBD_time as the earlier diagnosis time from CD_time and UC_time.
ukb_ibd_pso$IBD_time <- pmin(ukb_ibd_pso$CD_time, ukb_ibd_pso$UC_time, na.rm = TRUE)


# Create baseline_time as an exact copy of f.53.0.0.
ukb_ibd_pso$baseline_time <- ukb_ibd_pso$f.53.0.0


### Date of death.
# Combine death dates: prefer the latest f.40000.1.0; otherwise use f.40000.0.0.
ukb_ibd_pso$death_time <- ifelse(
  !is.na(ukb_ibd_pso$f.40000.1.0),
  ukb_ibd_pso$f.40000.1.0,
  ukb_ibd_pso$f.40000.0.0
)
sum(!is.na(ukb_ibd_pso$death_time))

### Date of loss to follow-up.
# Add a loss-to-follow-up date column as an exact copy of f.191.0.0.
ukb_ibd_pso$lost_followup_time <- ukb_ibd_pso$f.191.0.0
sum(!is.na(ukb_ibd_pso$lost_followup_time))

### Administrative cutoff date: cutoff_date.
# Add cutoff_date with 2025-12-31 in every row.
ukb_ibd_pso$cutoff_date <- as.Date("2025-12-31")

# Replace "time" with "date" in all column names.
names(ukb_ibd_pso) <- gsub("time", "date", names(ukb_ibd_pso))


ukb_ibd_pso$total_diet_score <- model_diet_category(ukb_ibd_pso)

write.table(ukb_ibd_pso, 
            file = study_output("ukb_ibd_pso_final.txt"), 
            sep = "\t")

ukb_ibd_pso_final <- read.table(study_input("ukb_ibd_pso_final.txt"), header = TRUE, sep = "\t")


# ==================== IBD and the hazard of PSO ====================

# ==================== Load R packages and import data ====================
# Required packages; if missing, first run install.packages(c("survival", "dplyr", "lubridate")).
library(survival)
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(data.table)
# Import the final dataset.
dat  <- read.table(study_input("ukb_ibd_pso_final.txt"), header = TRUE, sep = "\t")
dat <- prepare_model_covariates(dat)

# ============================== Classify IBD into three cases ==============================

# Association of IBD with PSO.


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Take the earliest of PSO onset, death, loss to follow-up and the administrative cutoff date.
dat <- dat %>%
  mutate(
    end_date = pmin(
      PSO_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use PSO_status as the outcome.
# 1 = PSO event; 0 = censored.
dat$event <- dat$PSO_status



# ==================== Construct time-varying IBD data ====================
# 0 before IBD onset and 1 after IBD onset.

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
    # No IBD, or IBD onset on or after the end of follow-up.
    # IBD_timevar remains 0 throughout follow-up.
    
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
      
      # Time interval before IBD onset.
      x_before <- x
      x_before$event <- 0
      
      # Time interval after IBD onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before IBD onset: exposure = 0 and PSO has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2ibd,
          IBD_timevar = 0
        ),
        
        # After IBD onset: exposure = 1; retain the actual PSO outcome status.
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


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# Univariable Cox regression for covariate screening.

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression: main model.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  IBD_timevar +
  f.21022.0.0 +
  f.31.0.0


cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results from the model adjusted for age and sex.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  IBD_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Print the HR, 95% CI, and P value for IBD to PSO.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# ============================== Association of IBD with PsA ==============================


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Use the earliest date of PsA, death, loss to follow-up, or administrative censoring.
dat <- dat %>%
  mutate(
    end_date = pmin(
      PsA_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use PsA_status as the outcome.
# 1 = Incident PsA; 0 = Censored.
dat$event <- dat$PsA_status



# ==================== Construct time-varying IBD data ====================
# 0 before IBD onset and 1 after IBD onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to PsA onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Time from baseline to the first IBD diagnosis, in years.
    t_base2ibd <- as.numeric(
      x$IBD_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No IBD, or IBD onset on or after the end of follow-up.
    # IBD_timevar remains 0 throughout follow-up.
    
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
      # Split follow-up into intervals before and after IBD onset.
      
    } else {
      
      # Time interval before IBD onset.
      x_before <- x
      x_before$event <- 0
      
      # Time interval after IBD onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before IBD onset: exposure = 0 and PsA has not occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2ibd,
          IBD_timevar = 0
        ),
        
        # After IBD onset: exposure = 1; retain the observed PsA outcome status.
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


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# Univariable Cox regression for covariate screening.

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression: main model.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  IBD_timevar +
  f.21022.0.0 +
  f.31.0.0


# Fit the age- and sex-adjusted model.
cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  IBD_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


# Fit the fully adjusted model.
cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Display the IBD-to-PsA HR, 95% CI and P value.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# Association of IBD with Non_PsA.


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Use the earliest date of Non_PsA, death, loss to follow-up, or administrative censoring.
dat <- dat %>%
  mutate(
    end_date = pmin(
      Non_PsA_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use Non_PsA_status as the outcome.
# 1 = incident Non_PsA; 0 = censored.
dat$event <- dat$Non_PsA_status



# ==================== Construct time-varying IBD data ====================
# 0 before IBD onset and 1 after IBD onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to Non_PsA onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Time from baseline to the first IBD diagnosis, in years.
    t_base2ibd <- as.numeric(
      x$IBD_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No IBD, or IBD onset on or after the end of follow-up.
    # IBD_timevar remains 0 throughout follow-up.
    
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
      # Split follow-up into intervals before and after IBD onset.
      
    } else {
      
      # Time interval before IBD onset.
      x_before <- x
      x_before$event <- 0
      
      # Time interval after IBD onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before IBD onset: exposure = 0 and Non_PsA has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2ibd,
          IBD_timevar = 0
        ),
        
        # After IBD onset: exposure = 1 and retain the observed Non_PsA outcome status.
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


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# Univariable Cox regression for covariate screening.

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression: main model.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  IBD_timevar +
  f.21022.0.0 +
  f.31.0.0


# Fit the age- and sex-adjusted model.
cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  IBD_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


# Fit the fully adjusted model.
cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Output the HR, 95% CI and P value for IBD -> Non_PsA.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# ============================== Association of CD with PSO ==============================


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Take the earliest of PSO, death, loss to follow-up and administrative cutoff dates.
dat <- dat %>%
  mutate(
    end_date = pmin(
      PSO_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use PSO_status as the outcome.
# 1 = PSO event; 0 = censored.
dat$event <- dat$PSO_status



# Construct time-varying CD data.
# 0 before CD onset and 1 after CD onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to PSO onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Time from baseline to first CD diagnosis, in years.
    t_base2cd <- as.numeric(
      x$CD_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No CD, or CD onset on or after the follow-up endpoint.
    # CD_timevar = 0 throughout follow-up.
    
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
      # Exposed to CD from baseline onward.
      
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
      # Split follow-up into intervals before and after CD onset.
      
    } else {
      
      # Time interval before CD onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after CD onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before CD onset: exposure = 0 and PSO has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2cd,
          CD_timevar = 0
        ),
        
        # After CD onset: exposure = 1; retain the observed PSO outcome status.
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


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# Univariable Cox regression for covariate screening.

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression: main model.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  CD_timevar +
  f.21022.0.0 +
  f.31.0.0


# Fit the age- and sex-adjusted model.
cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  CD_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


# Fit the fully adjusted model.
cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Print the HR, 95% CI, and P value for CD to PSO.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# Association of CD with PsA.


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Use the earliest date of PsA, death, loss to follow-up, or administrative censoring.
dat <- dat %>%
  mutate(
    end_date = pmin(
      PsA_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use PsA_status as the outcome.
# 1 = Incident PsA; 0 = Censored.
dat$event <- dat$PsA_status



# Construct time-varying CD data.
# 0 before CD onset and 1 after CD onset.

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
    # No CD, or CD onset on or after the follow-up endpoint.
    # CD_timevar = 0 throughout follow-up.
    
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
      # Exposed to CD from baseline onward.
      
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
      # Split follow-up into intervals before and after CD onset.
      
    } else {
      
      # Time interval before CD onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after CD onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before CD onset: exposure = 0 and PsA has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2cd,
          CD_timevar = 0
        ),
        
        # After CD onset: exposure = 1 and retain the observed PsA outcome status.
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


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# Univariable Cox regression for covariate screening.

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression: main model.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  CD_timevar +
  f.21022.0.0 +
  f.31.0.0


# Fit the age- and sex-adjusted model.
cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  CD_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


# Fit the fully adjusted model.
cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Display the CD-to-PsA HR, 95% CI and P value.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# Association of CD with Non_PsA.


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Use the earliest date of Non_PsA, death, loss to follow-up, or administrative censoring.
dat <- dat %>%
  mutate(
    end_date = pmin(
      Non_PsA_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use Non_PsA_status as the outcome.
# 1 = incident Non_PsA; 0 = censored.
dat$event <- dat$Non_PsA_status



# Construct time-varying CD data.
# 0 before CD onset and 1 after CD onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to Non_PsA onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Time from baseline to first CD diagnosis, in years.
    t_base2cd <- as.numeric(
      x$CD_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No CD, or CD onset on or after the follow-up endpoint.
    # CD_timevar = 0 throughout follow-up.
    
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
      # Exposed to CD from baseline onward.
      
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
      # Split follow-up into intervals before and after CD onset.
      
    } else {
      
      # Time interval before CD onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after CD onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before CD onset: exposure = 0 and Non_PsA has not occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2cd,
          CD_timevar = 0
        ),
        
        # After CD onset: exposure = 1; retain the actual Non_PsA outcome status.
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


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# Univariable Cox regression for covariate screening.

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression: main model.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  CD_timevar +
  f.21022.0.0 +
  f.31.0.0


cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results from the model adjusted for age and sex.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  CD_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Output the HR, 95% CI and P value for CD -> Non_PsA.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# Association of UC with PSO.


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Take the earliest of PSO, death, loss to follow-up and administrative cutoff dates.
dat <- dat %>%
  mutate(
    end_date = pmin(
      PSO_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use PSO_status as the outcome.
# 1 = PSO event; 0 = censored.
dat$event <- dat$PSO_status



# Construct the time-varying UC dataset.
# 0 before UC onset; 1 after UC onset.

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
    # No UC, or UC onset on or after the end of follow-up.
    # UC_timevar = 0 throughout follow-up.
    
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
      
      # Interval before UC onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after UC onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before UC onset: exposure = 0 and PSO has not occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2uc,
          UC_timevar = 0
        ),
        
        # After UC onset: exposure = 1; retain the actual PSO outcome status.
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


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# Univariable Cox regression for covariate screening.

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox regressions in a loop.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression: main model.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  UC_timevar +
  f.21022.0.0 +
  f.31.0.0


cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results from the model adjusted for age and sex.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  UC_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Output the HR, 95% CI and P value for UC -> PSO.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# Association of UC with PsA.


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Use the earliest date of PsA, death, loss to follow-up, or administrative censoring.
dat <- dat %>%
  mutate(
    end_date = pmin(
      PsA_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use PsA_status as the outcome.
# 1 = Incident PsA; 0 = Censored.
dat$event <- dat$PsA_status



# Construct the time-varying UC dataset.
# 0 before UC onset; 1 after UC onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to PsA onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Time from baseline to first UC diagnosis, in years.
    t_base2uc <- as.numeric(
      x$UC_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No UC, or UC onset on or after the end of follow-up.
    # UC_timevar = 0 throughout follow-up.
    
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
      
      # Interval before UC onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after UC onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before UC onset: exposure = 0 and PsA has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2uc,
          UC_timevar = 0
        ),
        
        # After UC onset: exposure = 1; retain the observed PsA outcome status.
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


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# Univariable Cox regression for covariate screening.

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


# Fit univariable Cox models in a batch.
univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


# Display univariable results.
print(univ_res)


# Multivariable time-varying Cox regression: main model.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  UC_timevar +
  f.21022.0.0 +
  f.31.0.0


cox_crude <- coxph(
  f_crude,
  data = dat_long
)


# Print results from the model adjusted for age and sex.
summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  UC_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Print the HR, 95% CI, and P value for UC to PsA.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

# ========================== Association of UC with Non_PsA ==========================

library(dplyr)
library(survival)


# Clean data: date formatting and follow-up endpoint.

# Convert all dates to Date format.
dat <- dat %>%
  mutate(
    across(ends_with("_date"), as.Date)
  )


# Determine the final follow-up end date.
# Use the earliest date of Non_PsA, death, loss to follow-up, or administrative censoring.
dat <- dat %>%
  mutate(
    end_date = pmin(
      Non_PsA_date,
      death_date,
      lost_followup_date,
      cutoff_date,
      na.rm = TRUE
    )
  )


# Use Non_PsA_status as the outcome.
# 1 = incident Non_PsA; 0 = censored.
dat$event <- dat$Non_PsA_status



# Construct the time-varying UC dataset.
# 0 before UC onset; 1 after UC onset.

dat_long <- dat %>%
  rowwise() %>%
  group_split() %>%
  lapply(function(x) {
    
    # Time from baseline to Non_PsA onset or censoring, in years.
    t_base2end <- as.numeric(
      x$end_date - x$baseline_date
    ) / 365.25
    
    
    # Time from baseline to first UC diagnosis, in years.
    t_base2uc <- as.numeric(
      x$UC_date - x$baseline_date
    ) / 365.25
    
    
    # Scenario 1.
    # No UC, or UC onset on or after the end of follow-up.
    # UC_timevar = 0 throughout follow-up.
    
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
      
      # Interval before UC onset.
      x_before <- x
      x_before$event <- 0
      
      # Interval after UC onset.
      x_after <- x
      x_after$event <- x$event
      
      rbind(
        
        # Before UC onset: exposure = 0 and the Non_PsA outcome has not yet occurred.
        data.frame(
          x_before,
          t_start = 0,
          t_stop = t_base2uc,
          UC_timevar = 0
        ),
        
        # After UC onset: exposure = 1 and retain the observed Non_PsA outcome status.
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


# Exclude invalid intervals with zero or negative duration.
dat_long <- dat_long %>%
  filter(
    !is.na(t_start),
    !is.na(t_stop),
    t_stop > t_start
  )


# ==================== Univariable Cox regression ====================

covs <- c(
  "f.21022.0.0",
  "f.31.0.0",
  "f.21000.0.0",
  "f.21001.0.0",
  "f.20116.0.0",
  "f.20117.0.0",
  "f.738.0.0",
  "f.6138.0.0",
  "f.22040.0.0",
  "total_diet_score",
  "f.189.0.0",
  "f.6142.0.0"
)


univ_res <- lapply(covs, function(v) {
  
  f <- as.formula(
    paste0(
      "Surv(t_start, t_stop, event) ~ ",
      v
    )
  )
  
  m <- coxph(
    f,
    data = dat_long
  )
  
  s <- summary(m)
  
  data.frame(
    var = v,
    HR = s$coef[1, "exp(coef)"],
    p = s$coef[1, "Pr(>|z|)"]
  )
  
}) %>%
  bind_rows()


print(univ_res)


# Multivariable time-varying Cox regression.

# Age- and sex-adjusted model.
f_crude <- Surv(t_start, t_stop, event) ~
  UC_timevar +
  f.21022.0.0 +
  f.31.0.0


cox_crude <- coxph(
  f_crude,
  data = dat_long
)

summary(cox_crude)


# Fully adjusted model.

# Adjust for age, sex, BMI, smoking status, household income,
# Education and Townsend deprivation index.

f_fully <- Surv(t_start, t_stop, event) ~
  UC_timevar +
  f.21022.0.0 +    # Age.
  f.31.0.0 +       # Sex.
  f.21001.0.0 +    # BMI
  f.738.0.0 +      # Household income.
  f.20116.0.0 +    # Smoking status.
  f.6138.0.0 +     # Educational attainment.
  f.189.0.0        # Townsend deprivation index


cox_fully <- coxph(
  f_fully,
  data = dat_long
)


# Display the UC-to-Non_PsA HR, 95% CI and P value.
summary(cox_fully)

ph_test <- cox.zph(cox_fully, transform = "km", global = TRUE)
print(ph_test)

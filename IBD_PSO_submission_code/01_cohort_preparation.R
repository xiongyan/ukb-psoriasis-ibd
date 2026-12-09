# Cohort preparation.
# Run individual stages with RUN_ANALYSIS.R as described in README.md.

# ==== Stage 01 | prepare cohorts ====
library(survival)
library(plyr)
library(dplyr)
ukb_all<- read.table(study_input("ukb_all_LJJ.txt"), header = TRUE, sep = "\t")

# Extract the required data.
cols <- paste0("f.41270.0.", 0:242)
ukb_pso_ibd_1 <- ukb_all[, cols]

cols <- paste0("f.41271.0.", 0:46)
ukb_pso_ibd_2 <- ukb_all[, cols]

ukb_pso_ibd_3 <- ukb_all[, c("f.31.0.0", "f.21022.0.0", "f.34.0.0",
                           "f.52.0.0", "f.21000.0.0", "f.21001.0.0",
                           "f.48.0.0", "f.20116.0.0", "f.20117.0.0",
                           "f.738.0.0", "f.6138.0.0", "f.22040.0.0",
                           "f.1289.0.0", "f.1299.0.0", "f.1309.0.0",
                           "f.1319.0.0", "f.1329.0.0", "f.1339.0.0",
                           "f.1349.0.0", "f.1359.0.0", "f.1369.0.0",
                           "f.1379.0.0", "f.1389.0.0", 
                           "f.189.0.0", "f.6142.0.0", "f.53.0.0",
                           "f.22009.0.1", "f.22009.0.2", "f.22009.0.3",
                           "f.22009.0.4", "f.22009.0.5", "f.22009.0.6",
                           "f.22009.0.7", "f.22009.0.8", "f.22009.0.9",
                           "f.22009.0.10", "f.22000.0.0", "f.26229.0.0",
                           "f.26287.0.0", "f.26269.0.0", "f.40000.0.0", 
                           "f.40000.1.0", "f.191.0.0", 
                           "f.131626.0.0",  "f.131627.0.0", "f.131628.0.0",
                           "f.131629.0.0","f.131742.0.0", "f.131743.0.0")]        

ukb_pso_ibd_all <- cbind(ukb_pso_ibd_1, ukb_pso_ibd_2, ukb_pso_ibd_3)

write.table(ukb_pso_ibd_all, 
            file = study_output("ukb_pso_ibd_all.txt"), 
            sep = "\t")


# Read the required data.
ukb_pso_ibd_all<- read.table(study_output("ukb_pso_ibd_all.txt"), header = TRUE, sep = "\t")


# Impute missing continuous covariates with the median. Code missing categorical covariates as a separate "Missing" category.
produce_amount <- c("f.1289.0.0", "f.1299.0.0", "f.1309.0.0", "f.1319.0.0")
food_frequency <- c("f.1329.0.0", "f.1339.0.0", "f.1349.0.0", "f.1359.0.0",
                    "f.1369.0.0", "f.1379.0.0", "f.1389.0.0")
continuous <- c("f.21022.0.0", "f.21001.0.0", "f.22040.0.0", "f.189.0.0")
categorical <- c("f.31.0.0", "f.21000.0.0", "f.20116.0.0", "f.20117.0.0",
                 "f.738.0.0", "f.6138.0.0", "f.6142.0.0", produce_amount, food_frequency)
stopifnot(all(c(continuous, categorical) %in% names(ukb_pso_ibd_all)))

for (field in c(continuous, categorical)) {
  x <- ukb_pso_ibd_all[[field]]
  missing <- is.na(x) | x %in% c("", "Missing")
  # Negative Townsend scores are valid. Treat nonresponse codes -1 and -3 as missing for the other listed fields.
  if (field != "f.189.0.0") missing <- missing | x %in% c(-1, -3)
  if (!any(missing)) next


  if (field %in% continuous) {
    if (all(missing)) stop("No observed values for median imputation: ", field)
    x[missing] <- NA
    x <- as.numeric(as.character(x))
    observed <- x[!missing]
    if (any(!is.finite(observed))) stop("Invalid continuous value in ", field)
    replacement <- median(observed)
  } else {
    x <- as.character(x)
    replacement <- "Missing"
  }
  x[missing] <- replacement
  ukb_pso_ibd_all[[field]] <- x
}

ukb_pso_ibd_all$total_diet_score <- compute_diet_score(ukb_pso_ibd_all)

write.table(ukb_pso_ibd_all, 
            file = study_output("ukb_pso_ibd_all_complete.txt"), 
            sep = "\t")


ukb_pso_ibd_all_complete<- read.table(study_output("ukb_pso_ibd_all_complete.txt"), header = TRUE, sep = "\t")


# PSO -> IBD: exclude participants with CD or UC at baseline.
# Condition 1: f.131626.0.0 is not NA and is <= baseline date, indicating CD at baseline.
condition_CD <- !is.na(ukb_pso_ibd_all_complete$f.131626.0.0) & 
  ukb_pso_ibd_all_complete$f.131626.0.0 <= ukb_pso_ibd_all_complete$f.53.0.0

# Condition 2: f.131628.0.0 is nonmissing and its date is <= baseline date (UC present at baseline).
condition_UC <- !is.na(ukb_pso_ibd_all_complete$f.131628.0.0) & 
  ukb_pso_ibd_all_complete$f.131628.0.0 <= ukb_pso_ibd_all_complete$f.53.0.0

# Handle NA: if f.53.0.0 is NA, the comparison is NA; replace that result with FALSE.
condition_CD[is.na(condition_CD)] <- FALSE
condition_UC[is.na(condition_UC)] <- FALSE

# Exclude rows meeting either condition by negating the condition.
ukb_pso_ibd_clean <- ukb_pso_ibd_all_complete[!(condition_CD | condition_UC), ]

# Verify.
cat("Original row count:", nrow(ukb_pso_ibd_all_complete), "\n")
cat("Participants excluded with CD before baseline:", sum(condition_CD), "\n")
cat("Participants excluded with UC before baseline:", sum(condition_UC), "\n")
cat("Number of participants in both sets:", sum(condition_CD & condition_UC), "\n")
cat("Total excluded participants:", sum(condition_CD | condition_UC), "\n")
cat("Remaining rows:", nrow(ukb_pso_ibd_clean), "\n")


write.table(ukb_pso_ibd_clean, 
            file = study_output("ukb_pso_ibd.txt"), 
            sep = "\t")


# IBD -> PSO: exclude participants with PSO at baseline.
# Condition: PSO diagnosis date is nonmissing and on or before baseline (PSO present at baseline).
condition_PSO <- !is.na(ukb_pso_ibd_all_complete$"f.131742.0.0") & 
  ukb_pso_ibd_all_complete$"f.131742.0.0" <= ukb_pso_ibd_all_complete$"f.53.0.0"

# If a comparison returns NA, for example because a baseline or diagnosis date is missing, treat the exclusion condition as not met and retain the participant.
condition_PSO[is.na(condition_PSO)] <- FALSE  # Correction: use condition_PSO rather than condition_CD.

# ===== apply exclusions =====
ukb_ibd_pso <- ukb_pso_ibd_all_complete[!condition_PSO, ]

# Validate row counts and date logic.
cat("\n===== Verification of baseline PSO exclusion =====\n")
cat("Original total row count:", nrow(ukb_pso_ibd_all_complete), "\n")
cat("Participants with PSO before baseline (excluded):", sum(condition_PSO), "\n")
cat("Remaining rows after exclusion:", nrow(ukb_ibd_pso), "\n")
cat("Remaining row-count check (original minus excluded):", nrow(ukb_pso_ibd_all_complete) - sum(condition_PSO), "\n")

# Save data.
write.table(ukb_ibd_pso, 
            file = study_output("ukb_ibd_pso.txt"), 
            sep = "\t")

ukb_ibd_pso<- read.table(study_output("ukb_ibd_pso.txt"), header = TRUE, sep = "\t")

table(ukb_ibd_pso$f.6142.0.0, useNA = "always")


# Inspect excluded participants with PSO before baseline.

removed_PSO <- ukb_pso_ibd_all_complete[condition_PSO, ]

# Inspect only the PSO diagnosis date and baseline date.
removed_PSO_dates <- removed_PSO[, c("f.131742.0.0", "f.53.0.0")]

# Inspect the first few rows.
head(removed_PSO_dates)


# ==== Stage 04 | define psoriatic arthritis ====
###primary care

# Read the 5 GB file; the original note estimates a runtime of tens of seconds.
library(data.table)
df <- fread(study_input("gp_clinical.csv"))


### Identify participants with psoriatic arthritis in primary care data.
# Read v2 psoriatic arthritis codes: M160., M1600, M1602, M160z, N0452.
# Psoriatic arthritis codes in Read v3: M160., M1600, M160z, N033., X701t, X701u, X701v, X701w, X7026, X7027, X7028.

# Load packages.
library(data.table)

# Codes to select.
codes_read2 <- c("M160.", "M1600", "M1602", "M160z", "N0452")
codes_read3 <- c("M160.", "M1600", "M160z", "N033.", "X701t", "X701u", "X701v", "X701w", "X7026", "X7027", "X7028")

# Select all rows meeting the criteria, retaining all columns.
subset_data <- df[read_2 %in% codes_read2 | read_3 %in% codes_read3]

# Keep only one row per eid (unique participants).
primary_care_arthropathic_psoriasis <- unique(subset_data, by = "eid")

# Export a CSV subset to the desktop.
fwrite(primary_care_arthropathic_psoriasis, study_output("primary_care_arthropathic_psoriasis.csv"))


### Select participants with psoriatic arthritis from self-reported data.

# Self-reported psoriatic arthropathy code: 1477.
# Extract self-reported data.
ukb_all_LJJ<- read.table(study_input("ukb_all_LJJ.txt"), header = TRUE, sep = "\t")
library(data.table)

# Match column names containing f.20002 / f.87 / f.20008 / f.20009.
# Remove ^ because matching is needed anywhere in the column name, rather than only at the start.
pattern <- "f\\.(20002|87|20008|20009)"
# Match all eligible column names in the original dataset.
target_cols <- grep(pattern, names(ukb_all_LJJ), value = TRUE)
# Include the eid column; this identifier must be retained.
all_selected <- c("eid", target_cols)
# Retain only columns that exist in the original dataset to avoid missing-column errors.
all_selected <- all_selected[all_selected %in% names(ukb_all_LJJ)]
# Extract the selected columns.
ukb_self_reported <- ukb_all_LJJ[, all_selected]
# Save directly to the Desktop.
write.table(ukb_self_reported, 
            file = study_output("ukb_self_reported.txt"), 
            sep = "\t")

### Extract participants with PsA.
# Define all columns to search: field 20002, instances 0-3 and array indices 0-33.
cols_to_check <- grep(
  pattern = "^f\\.20002\\.[0-3]\\.[0-9]$|^f\\.20002\\.[0-3]\\.[12][0-9]$|^f\\.20002\\.[0-3]\\.3[0-3]$",
  names(ukb_self_reported),
  value = TRUE
)

# Select records where any column equals 1477.
idx <- apply(
  ukb_self_reported[, cols_to_check, drop = FALSE],
  1,
  function(row) any(row == 1477, na.rm = TRUE)
)

# Extract eligible participants.
self_reported_arthropathic_psoriasis <- ukb_self_reported[idx, ]

# Save in txt format.
# Define all columns to search: field 20002, instances 0-3 and array indices 0-33.
cols_to_check <- grep(
  pattern = "^f\\.20002\\.[0-3]\\.[0-9]$|^f\\.20002\\.[0-3]\\.[12][0-9]$|^f\\.20002\\.[0-3]\\.3[0-3]$",
  names(ukb_self_reported),
  value = TRUE
)

# Select records where any column equals 1477.
idx <- apply(
  ukb_self_reported[, cols_to_check, drop = FALSE],
  1,
  function(row) any(row == 1477, na.rm = TRUE)
)

# Extract eligible participants.
self_reported_arthropathic_psoriasis <- ukb_self_reported[idx, ]

write.table(self_reported_arthropathic_psoriasis, 
            file = study_output("self_reported_arthropathic_psoriasis.txt"), 
            sep = "\t")


### Identify participants with psoriatic arthritis in hospital records.

# Match column names containing f.41270 / f.41280 / f.41271 / f.41281.
# Remove ^ because matching is needed anywhere in the column name, rather than only at the start.
pattern <- "f\\.(41270|41280|41271|41281)"
# Match all eligible column names in the original dataset.
target_cols <- grep(pattern, names(ukb_all_LJJ), value = TRUE)
# Include the eid column; this identifier must be retained.
all_selected <- c("eid", target_cols)
# Retain only columns that exist in the original dataset to avoid missing-column errors.
all_selected <- all_selected[all_selected %in% names(ukb_all_LJJ)]
# Extract the selected columns.
ukb_HES <- ukb_all_LJJ[, all_selected]
# Save directly to the Desktop.
write.table(ukb_HES, 
            file = study_output("ukb_HES.txt"), 
            sep = "\t")


# =======================
# Extract the 41270 columns (ICD10) and identify L405.
# =======================
cols_41270 <- grep(
  pattern = "^f\\.41270\\.0\\.[0-9]$|^f\\.41270\\.0\\.[1-9][0-9]$|^f\\.41270\\.0\\.1[0-9][0-9]$|^f\\.41270\\.0\\.2[0-3][0-9]$|^f\\.41270\\.0\\.24[0-2]$",
  names(ukb_HES),
  value = TRUE
)

# Flag rows containing L405.
flag_L405 <- apply(
  ukb_HES[, cols_41270, drop = FALSE],
  1,
  function(row) any(row == "L405", na.rm = TRUE)
)

# =======================
# Extract field 41271 columns and identify code 6960 (original comment labels this field OPCS4).
# =======================
cols_41271 <- grep(
  pattern = "^f\\.41271\\.0\\.[0-9]$|^f\\.41271\\.0\\.[1-3][0-9]$|^f\\.41271\\.0\\.4[0-6]$",
  names(ukb_HES),
  value = TRUE
)

# Flag rows containing 6960.
flag_6960 <- apply(
  ukb_HES[, cols_41271, drop = FALSE],
  1,
  function(row) any(row == 6960, na.rm = TRUE)
)

# =======================
# Combine records matching L405 or 6960.
# =======================
idx <- flag_L405 | flag_6960

# =======================
# Create the final file.
# =======================
HES_arthropathic_psoriasis <- ukb_HES[idx, ]

# Inspect participant counts.
nrow(HES_arthropathic_psoriasis)

write.table(HES_arthropathic_psoriasis, 
            file = study_output("HES_arthropathic_psoriasis.txt"), 
            sep = "\t")


###### Combine the PsA participants identified from all sources.

### Derive PsA source and diagnosis time.

#self-reported

self_reported_arthropathic_psoriasis<- read.table(study_output("self_reported_arthropathic_psoriasis.txt"), header = TRUE, sep = "\t")

# Extract all field 20002 and 20008 column names.
cols_20002 <- grep("^f\\.20002\\.", names(self_reported_arthropathic_psoriasis), value = TRUE)
cols_20008 <- grep("^f\\.20008\\.", names(self_reported_arthropathic_psoriasis), value = TRUE)

# Define a base R function to find the date corresponding to code 1477.
get_diagnosis_time <- function(row) {
  # Convert the row to a named vector.
  row_vals <- unlist(row)
  
  # Locate values equal to 1477 in field 20002.
  match_pos <- which(row_vals[cols_20002] == 1477)
  
  if (length(match_pos) > 0) {
    # Take the field 20008 value corresponding to the first matching position.
    time_val <- as.numeric(row_vals[cols_20008[match_pos[1]]])
    # Handle UKB special missing-value codes.
    ifelse(time_val %in% c(-1, -3), NA, time_val)
  } else {
    NA
  }
}

# Add a time column using base R.
# Iterate only over required columns for efficiency.
target_cols <- c(cols_20002, cols_20008)
self_reported_arthropathic_psoriasis$time <- apply(
  self_reported_arthropathic_psoriasis[, target_cols],
  1,
  get_diagnosis_time
)
# Save the final file.
write.table(self_reported_arthropathic_psoriasis, 
            file = study_output("self_reported_arthropathic_psoriasis.txt"), 
            sep = "\t")

final_df <- self_reported_arthropathic_psoriasis[, c(1, which(names(self_reported_arthropathic_psoriasis) == "time"))]
colnames(final_df)[1] <- "self_reported_PsA_status"
final_df[, 1] <- 1


## Convert fractional years to calendar dates.
# Define a fractional-year to YYYY-MM-DD conversion function using base R.
fractional_year_to_date <- function(frac_year) {
  # Handle UKB special missing-value codes and NA.
  if (is.na(frac_year) || frac_year %in% c(-1, -3)) {
    return(NA)
  }
  
  # Extract the year.
  year <- floor(frac_year)
  
  # Calculate the number of days elapsed in the year.
  day_of_year <- round((frac_year - year) * 365.25)
  
  # Create January 1 of that year and add the elapsed days.
  # Base R approach: use as.Date with the "1970-01-01" origin.
  date <- as.Date(paste0(year, "-01-01")) + (day_of_year - 1)
  
  return(date)
}

# Apply to the time column of final_df to create time_date.
final_df$time_date <- as.Date(sapply(final_df$time, fractional_year_to_date), origin = "1970-01-01")

# Remove the second column.
final_df[, 2] <- NULL

# Save the final file.
write.table(final_df, 
            file = study_output("self_reported_PsA_final.txt"), 
            sep = "\t")


#primary-care
primary_care_arthropathic_psoriasis <- fread(study_output("primary_care_arthropathic_psoriasis.csv"))
primary_care_PsA_final <- primary_care_arthropathic_psoriasis[, c(1, 3)]
# Extract the first column, retaining its name.
col1 <- primary_care_PsA_final[, 1, drop = FALSE]
# Create a new column with all values set to 1.
new_col <- data.frame(primary_care_PsA_status = rep(1, nrow(primary_care_PsA_final)))
# Extract the second and subsequent columns (only the second column if there are two).
col_rest <- primary_care_PsA_final[, 2:ncol(primary_care_PsA_final), drop = FALSE]
# Combine columns in order: first column, new column, remaining columns.
primary_care_PsA_final <- cbind(col1, new_col, col_rest)

write.table(primary_care_PsA_final, 
            file = study_output("primary_care_PsA_final.txt"), 
            sep = "\t")


#HES
HES_arthropathic_psoriasis<- read.table(study_output("HES_arthropathic_psoriasis.txt"), header = TRUE, sep = "\t")

# Define all relevant column names.
cols_41270 <- grep("^f\\.41270\\.0\\.", names(HES_arthropathic_psoriasis), value = TRUE)
cols_41280 <- grep("^f\\.41280\\.0\\.", names(HES_arthropathic_psoriasis), value = TRUE)
cols_41271 <- grep("^f\\.41271\\.0\\.", names(HES_arthropathic_psoriasis), value = TRUE)
cols_41281 <- grep("^f\\.41281\\.0\\.", names(HES_arthropathic_psoriasis), value = TRUE)

# ========== Extract all matching dates using base R ==========
# Initialize a list containing all diagnosis dates for each participant.
all_dates_list <- vector("list", nrow(HES_arthropathic_psoriasis))

# Extract the dates corresponding to L405.
mat_41270 <- as.matrix(HES_arthropathic_psoriasis[, cols_41270])
mat_41280 <- as.matrix(HES_arthropathic_psoriasis[, cols_41280])
pos_L405 <- which(mat_41270 == "L405", arr.ind = TRUE)
if (nrow(pos_L405) > 0) {
  for (i in 1:nrow(pos_L405)) {
    r <- pos_L405[i, "row"]
    d <- mat_41280[pos_L405[i, , drop = FALSE]]
    all_dates_list[[r]] <- c(all_dates_list[[r]], d)
  }
}

# Extract the date corresponding to code 6960.
if (length(cols_41271) > 0 && length(cols_41281) > 0) {
  mat_41271 <- as.matrix(HES_arthropathic_psoriasis[, cols_41271])
  mat_41281 <- as.matrix(HES_arthropathic_psoriasis[, cols_41281])
  pos_6960 <- which(mat_41271 == "6960", arr.ind = TRUE)
  if (nrow(pos_6960) > 0) {
    for (i in 1:nrow(pos_6960)) {
      r <- pos_6960[i, "row"]
      d <- mat_41281[pos_6960[i, , drop = FALSE]]
      all_dates_list[[r]] <- c(all_dates_list[[r]], d)
    }
  }
}

# ========== Select the earliest date for each participant ==========
get_earliest_date <- function(dates) {
  if (is.null(dates) || length(dates) == 0) {
    return(NA)
  }
  # Convert to Date before comparing values.
  dates_date <- as.Date(dates)
  # Remove invalid dates.
  dates_date <- dates_date[!is.na(dates_date)]
  if (length(dates_date) == 0) {
    return(NA)
  }
  # Return the earliest date.
  return(as.character(min(dates_date)))
}

HES_arthropathic_psoriasis$time <- sapply(all_dates_list, get_earliest_date)

# Save the final file.
write.table(HES_arthropathic_psoriasis, 
            file = study_output("HES_arthropathic_psoriasis.txt"), 
            sep = "\t")

HES_PsA_final <- HES_arthropathic_psoriasis[, c(1, ncol(HES_arthropathic_psoriasis))]

colnames(HES_PsA_final)[1] <- "HES_PsA_status"

# Set every value in the first column to 1.
HES_PsA_final[, 1] <- 1

write.table(HES_PsA_final, 
            file = study_output("HES_PsA_final.txt"), 
            sep = "\t")


### Merge HES, self-reported and primary care data.
primary_care_PsA_final <- read.table(study_output("primary_care_PsA_final.txt"), header = TRUE, sep = "\t")
self_reported_PsA_final <- read.table(study_output("self_reported_PsA_final.txt"), header = TRUE, sep = "\t")
HES_PsA_final <- read.table(study_output("HES_PsA_final.txt"), header = TRUE, sep = "\t")


# ========== Set eid as row names and remove the row-number column ==========
# Extract eid first and use it as row names.
rownames(primary_care_PsA_final) <- primary_care_PsA_final$eid
# Remove the original eid column to match the HES structure: status and date columns.
primary_care_PsA_final$eid <- NULL
write.table(primary_care_PsA_final, 
            file = study_output("primary_care_PsA_final.txt"), 
            sep = "\t")


# Restore self_reported_PsA_final by adding the eid column back.
# Extract eid from the original self_reported_arthropathic_psoriasis.
self_reported_PsA_final$eid <- rownames(self_reported_PsA_final)
# Move eid to the first column.
self_reported_PsA_final <- self_reported_PsA_final[, c("eid", setdiff(names(self_reported_PsA_final), "eid"))]

# Restore primary_care_PsA_final by adding the eid column back.
primary_care_PsA_final$eid <- rownames(primary_care_PsA_final)
primary_care_PsA_final <- primary_care_PsA_final[, c("eid", setdiff(names(primary_care_PsA_final), "eid"))]

# ========== Restore HES_PsA_final by adding the eid column back ==========
HES_PsA_final$eid <- rownames(HES_PsA_final)
HES_PsA_final <- HES_PsA_final[, c("eid", setdiff(names(HES_PsA_final), "eid"))]

# Standardize column names for merging.
# self_reported：eid, self_reported_PsA_status, time_date
colnames(self_reported_PsA_final) <- c("eid", "self_reported_PsA_status", "self_reported_time")

# primary_care：eid, primary_care_PsA_status, event_dt
colnames(primary_care_PsA_final) <- c("eid", "primary_care_PsA_status", "primary_care_time")

# HES：eid, HES_PsA_status, time
colnames(HES_PsA_final) <- c("eid", "HES_PsA_status", "HES_time")


# Merge three tables sequentially by eid.
# combine self_reported and primary_care.
merged_step1 <- merge(
  self_reported_PsA_final,
  primary_care_PsA_final,
  by = "eid",
  all = TRUE
)

# Merge the HES data.
final_merged <- merge(
  merged_step1,
  HES_PsA_final,
  by = "eid",
  all = TRUE
)

# Replace NA in status columns with 0: 1 = diagnosed; 0 = not diagnosed.
status_cols <- c("self_reported_PsA_status", "primary_care_PsA_status", "HES_PsA_status")
final_merged[, status_cols][is.na(final_merged[, status_cols])] <- 0

# Create the cleaned output format.
PsA_final_clean <- final_merged[, c(
  "eid",
  "primary_care_PsA_status",
  "self_reported_PsA_status",
  "HES_PsA_status",
  "primary_care_time",
  "self_reported_time",
  "HES_time"
)]

# ========== Rename columns as specified ==========
colnames(PsA_final_clean) <- c(
  "eid",
  "primary_care",
  "self_report",
  "HES",
  "primary_date",
  "self_date",
  "HES_date"
)

### Determine the earliest diagnosis date.
# Convert all three time columns to Date format.
# Confirm the names of the three time columns in the current table:
# self_reported_time, primary_care_time, HES_time
final_merged$self_reported_time <- as.Date(final_merged$self_reported_time)
final_merged$primary_care_time <- as.Date(final_merged$primary_care_time)
final_merged$HES_time <- as.Date(final_merged$HES_time)

# ========== Define a function returning the earliest of three dates ==========
get_earliest_date <- function(row) {
  # Extract the three dates.
  times <- c(
    row["self_reported_time"],
    row["primary_care_time"],
    row["HES_time"]
  )
  # Remove NA values.
  times <- times[!is.na(times)]
  # Return NA when no valid date is available.
  if (length(times) == 0) return(NA)
  # Return the earliest date.
  return(min(times))
}

# Apply the function to create earliest_diagnosis_date.
final_merged$earliest_diagnosis_date <- as.Date(apply(final_merged, 1, get_earliest_date))


PsA_final_clean$earliest_diagnosis_date <- final_merged$earliest_diagnosis_date

write.table(PsA_final_clean, 
            file = study_output("PsA_final_clean.txt"), 
            sep = "\t")


PsA_final_clean <- read.table(study_output("PsA_final_clean.txt"), header = TRUE, sep = "\t")
ukb_pso_ibd_all_complete<- read.table(study_input("ukb_pso_ibd_all_complete.txt"), header = TRUE, sep = "\t")


# Prefer the explicit participant ID. Earlier cohort files store it in row names.
if (!"eid" %in% names(ukb_pso_ibd_all_complete)) {
  ukb_pso_ibd_all_complete$eid <- rownames(ukb_pso_ibd_all_complete)
}
stopifnot(!anyNA(ukb_pso_ibd_all_complete$eid), !anyDuplicated(ukb_pso_ibd_all_complete$eid))
assessment_dates <- ukb_pso_ibd_all_complete[, c("eid", "f.53.0.0")]
names(assessment_dates)[2] <- "attending_date"

PsA_final_clean <- merge(
  PsA_final_clean,       # Final table.
  assessment_dates,
  by = "eid",            # Match by eid.
  all.x = TRUE           # Retain every row in PsA_final_clean.
)


### Classify disease timing: 1 = Present at baseline; 2 = Incident during follow-up.
PsA_final_clean$PsA_status <- ifelse(
  as.Date(PsA_final_clean$earliest_diagnosis_date) <= as.Date(PsA_final_clean$attending_date),
  1,  # Condition satisfied: assign 1.
  2   # Set to 2 when the condition is not met.
)

# Count values 1 and 2 in PsA_status.
table(PsA_final_clean$PsA_status, useNA = "ifany")
na_rows <- PsA_final_clean[is.na(PsA_final_clean$PsA_status), ]

write.table(PsA_final_clean, 
            file = study_output("PsA_final_clean.txt"), 
            sep = "\t")

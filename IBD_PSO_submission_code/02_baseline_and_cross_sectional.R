# Baseline and cross sectional.
# Run individual stages with RUN_ANALYSIS.R as described in README.md.

# ==== Stage 02 | baseline characteristics ====
# Define baseline groups from the first recorded diagnosis and assessment dates.
d <- ukb_pso_ibd_all_complete
at_baseline <- function(date) {
  !is.na(date) & !is.na(d$f.53.0.0) & date <= d$f.53.0.0
}
group <- factor(at_baseline(d$f.131742.0.0), levels = c(TRUE, FALSE),
                labels = c("Psoriasis", "No psoriasis"))
group_n <- as.integer(table(group))

# Derive the five-component diet score using the original scoring and missing-value rules.
d$total_diet_score <- compute_diet_score(d)
write.table(d, study_output("ukb_pso_ibd_all_complete.txt"), sep = "\t")

# Map recorded UKB codes to display categories and flag unexpected codes.
recode_levels <- function(x, codes) {
  value <- as.character(x)
  value[is.na(value) | value %in% c("", "-1", "-3")] <- "Missing"
  label <- rep(NA_character_, length(value))
  for (name in names(codes)) label[value %in% codes[[name]]] <- name
  if (anyNA(label)) stop("Unmapped baseline code(s): ", paste(unique(value[is.na(label)]), collapse = ", "))
  factor(label, levels = names(codes))
}
race <- recode_levels(d$f.21000.0.0, list(White = c(1, 1001:1003),
  Mixed = c(2, 2001:2004), Asian = c(3, 5, 3001:3004), Black = c(4, 4001:4003),
  Other = "6", Missing = "Missing"))
smoking_codes <- list(Never = 0, Previous = 1, Current = 2, Missing = "Missing")
income_codes <- list("< 18 000" = 1, "18 000–30 999" = 2, "31 000–51 999" = 3,
  "52 000–100 000" = 4, "> 100 000" = 5, Missing = "Missing")
education <- recode_levels(d$f.6138.0.0, list("University or college degree" = 1,
  Other = c(-7, 2:6), Missing = "Missing"))
employment <- recode_levels(d$f.6142.0.0, list(Active = 1, Inactive = c(-7, 2:7),
  Missing = "Missing"))
cd <- at_baseline(d$f.131626.0.0)
uc <- at_baseline(d$f.131628.0.0)
ibd <- factor(ifelse(cd & uc, "Both", ifelse(cd, "Crohn's disease only",
  ifelse(uc, "Ulcerative colitis only", "No IBD"))),
  levels = c("Crohn's disease only", "Ulcerative colitis only", "Both", "No IBD"))

# One P value per characteristic; use the full baseline group as the percentage denominator.
format_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))
numeric_row <- function(label, x) {
  values <- split(x, group)
  cells <- vapply(values, function(v) sprintf("%.1f (%.1f)", mean(v, na.rm = TRUE),
    sd(v, na.rm = TRUE)), character(1))
  p <- t.test(values[[1]], values[[2]], var.equal = FALSE)$p.value
  data.frame(Characteristic = label, PSO = cells[[1]], Non_PSO = cells[[2]], P = format_p(p))
}
category_rows <- function(label, x, heading = TRUE) {
  if (anyNA(x)) x <- addNA(x)
  counts <- table(x, group)
  labels <- rownames(counts)
  labels[is.na(labels)] <- "Missing"
  cells <- matrix(sprintf("%d (%.1f)", counts, 100 * sweep(counts, 2, group_n, "/")),
                  ncol = 2)
  rows <- data.frame(Characteristic = labels, PSO = cells[, 1], Non_PSO = cells[, 2], P = "")
  if (!heading) return(rows)
  test_counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  p <- chisq.test(test_counts, correct = FALSE)$p.value
  rbind(data.frame(Characteristic = label, PSO = "", Non_PSO = "", P = format_p(p)), rows)
}

# Assemble Table S1 in manuscript order.
age <- d$f.21022.0.0
bmi <- d$f.21001.0.0
diet <- cut(d$total_diet_score, c(-Inf, 1, 3, 5), labels = c("0–1", "2–3", "4–5"))
table_s1 <- rbind(
  numeric_row("Age (years), mean (SD)", age),
  category_rows("Age", cut(age, c(-Inf, 60, Inf), right = FALSE,
    labels = c("< 60", "≥ 60")), heading = FALSE),
  category_rows("Sex", recode_levels(d$f.31.0.0, list(Male = 1, Female = 0,
    Missing = "Missing")) |> droplevels()),
  category_rows("Race", race),
  numeric_row("BMI (kg/m²), mean (SD)", bmi),
  category_rows("BMI", cut(bmi, c(-Inf, 18.5, 25, 30, Inf), right = FALSE,
    labels = c("Underweight (<18.5)", "Normal (18.5–24.9)", "Overweight (25.0–29.9)",
    "Obese (≥30.0)")), heading = FALSE),
  category_rows("Smoking history", recode_levels(d$f.20116.0.0, smoking_codes)),
  category_rows("Alcohol consumption", recode_levels(d$f.20117.0.0, smoking_codes)),
  category_rows("Household income (GBP)", recode_levels(d$f.738.0.0, income_codes)),
  category_rows("Education", education),
  numeric_row("MET (min/week), mean (SD)", d$f.22040.0.0),
  category_rows("Healthy diet score", diet),
  numeric_row("Townsend deprivation index, mean (SD)", d$f.189.0.0),
  category_rows("Employment", employment),
  category_rows("IBD status", ibd)
)
names(table_s1)[2:4] <- c(sprintf("%s (n = %d)", levels(group), group_n), "P value")
write.csv(table_s1, "Table_S1.csv", row.names = FALSE, fileEncoding = "UTF-8")
print(table_s1, row.names = FALSE)

# ==== Stage 03 | cross sectional models ====
ukb_pso_ibd_all_complete<- read.table(study_input("ukb_pso_ibd_all_complete.txt"), header = TRUE, sep = "\t")

# Load required packages; if needed, first run install.packages(c("dplyr", "broom")).
library(dplyr)
library(broom)  # Format the regression results for presentation.

# Define the core variables.
# Define psoriasis at baseline (exposure variable: PSO_status).
# 1 = PSO before or at baseline; 0 = no PSO, incident PSO during follow-up, or PSO diagnosis after baseline.
ukb_pso_ibd_all_complete <- ukb_pso_ibd_all_complete %>%
  mutate(
    PSO_status = case_when(
      !is.na(f.131742.0.0) & f.131742.0.0 <= f.53.0.0 ~ 1,  # PSO present at baseline.
      TRUE ~ 0  # All other cases: no disease, incident disease during follow-up, or diagnosis after baseline.
    )
  )

# Define IBD at baseline (outcome variable: IBD_status).
# Define IBD as CD (f.131626.0.0) or UC (f.131628.0.0); either condition qualifies.
# 1 = IBD diagnosed before or at baseline; 0 = no IBD or IBD diagnosed during follow-up/after baseline.
ukb_pso_ibd_all_complete <- ukb_pso_ibd_all_complete %>%
  mutate(
    # First define baseline CD and UC status.
    CD_status = ifelse(!is.na(f.131626.0.0) & f.131626.0.0 <= f.53.0.0, 1, 0),
    UC_status = ifelse(!is.na(f.131628.0.0) & f.131628.0.0 <= f.53.0.0, 1, 0),
    # Combine CD and UC into IBD; either condition qualifies.
    IBD_status = ifelse(CD_status == 1 | UC_status == 1, 1, 0)
  )

# Inspect variable distributions to verify grouping.
cat("=== Baseline PSO status distribution ===\n")
print(table(ukb_pso_ibd_all_complete$PSO_status, useNA = "always"))
cat("\n=== Baseline IBD status distribution ===\n")
print(table(ukb_pso_ibd_all_complete$IBD_status, useNA = "always"))

# Logistic regression analysis.
# Model 1: unadjusted OR.
model_crude <- glm(IBD_status ~ PSO_status, 
                   data = ukb_pso_ibd_all_complete, 
                   family = binomial(link = "logit"))

# Model 2: adjusted for age, sex, BMI, household income, smoking, education,
# and Townsend deprivation index; the original formula is retained.
# Assume age = f.21022.0.0, sex = f.31.0.0 and BMI = f.21001.0.0.
model_adjusted <- glm(IBD_status ~ PSO_status + 
                        f.21022.0.0 +    # Age.
                        f.31.0.0 +       # Sex.
                        f.21001.0.0 +    # body mass index (BMI)
                        f.738.0.0 +      # Household income.
                        f.20116.0.0 +    # Smoking status.
                        f.6138.0.0 +     # education
                        f.189.0.0        # Townsend deprivation index
                      ,data = ukb_pso_ibd_all_complete, 
                      family = binomial(link = "logit"))

# ===================== extract ORs and 95% CIs =====================
# Extract odds ratios and 95% CIs; retain the original object name HR.
result <- summary(model_adjusted)
HR <- exp(coef(model_adjusted))
CI <- exp(confint.default(model_adjusted))  # Use this version.
cbind(HR, CI)


# Load required packages.
library(dplyr)
library(broom)

# ===================== reuse previously defined core variables =====================
# Psoriasis at baseline (exposure variable: PSO_status).
ukb_pso_ibd_all_complete <- ukb_pso_ibd_all_complete %>%
  mutate(
    PSO_status = case_when(
      !is.na(f.131742.0.0) & f.131742.0.0 <= f.53.0.0 ~ 1,  # PSO present at baseline.
      TRUE ~ 0  # No disease, incident disease during follow-up, or diagnosis after baseline.
    )
  )

# Separate IBD subtypes: baseline CD and baseline UC as individual outcomes.
ukb_pso_ibd_all_complete <- ukb_pso_ibd_all_complete %>%
  mutate(
    # Baseline CD: 1 if diagnosis date <= baseline; 0 otherwise, including no diagnosis, incident follow-up diagnosis, or NA.
    CD_status = case_when(
      !is.na(f.131626.0.0) & f.131626.0.0 <= f.53.0.0 ~ 1,
      TRUE ~ 0
    ),
    # Baseline UC: 1 = UC diagnosis on or before baseline; 0 = all other cases (no UC, incident UC during follow-up, or NA).
    UC_status = case_when(
      !is.na(f.131628.0.0) & f.131628.0.0 <= f.53.0.0 ~ 1,
      TRUE ~ 0
    )
  )

# Inspect CD/UC distributions to verify the groups.
cat("=== Baseline CD status distribution ===\n")
print(table(ukb_pso_ibd_all_complete$CD_status, useNA = "always"))
cat("\n=== Baseline UC status distribution ===\n")
print(table(ukb_pso_ibd_all_complete$UC_status, useNA = "always"))


# Logistic regression of PSO and CD.
cat("\n===================== Association between PSO and CD =====================\n")
# Model 1: PSO versus CD (crude, unadjusted OR).
model_cd_crude <- glm(CD_status ~ PSO_status, 
                      data = ukb_pso_ibd_all_complete, 
                      family = binomial(link = "logit"))

# Model 2: adjusted for age, sex, BMI, household income, smoking, education,
# and Townsend deprivation index; the original formula is retained.
model_cd_adjusted <- glm(CD_status ~ PSO_status + 
                           f.21022.0.0 +    # Age.
                           f.31.0.0 +       # Sex.
                           f.21001.0.0 +    # body mass index (BMI)
                           f.738.0.0 +      # Household income.
                           f.20116.0.0 +    # Smoking status.
                           f.6138.0.0 +     # education
                           f.189.0.0        # Townsend deprivation index
                         ,data = ukb_pso_ibd_all_complete, 
                         family = binomial(link = "logit"))


# Extract CD association results.
result <- summary(model_cd_crude)
HR <- exp(coef(model_cd_crude))
CI <- exp(confint.default(model_cd_crude))  # Use this version.
cbind(HR, CI)

result <- summary(model_cd_adjusted)
HR <- exp(coef(model_cd_adjusted))
CI <- exp(confint.default(model_cd_adjusted))  # Use this version.
cbind(HR, CI)


# PSO versus UC logistic regression.
cat("\n===================== Association between PSO and UC =====================\n")
# Model 1: PSO and UC, crude unadjusted OR.
model_uc_crude <- glm(UC_status ~ PSO_status, 
                      data = ukb_pso_ibd_all_complete, 
                      family = binomial(link = "logit"))

# Model 2: adjusted for age, sex, BMI, household income, smoking, education,
# and Townsend deprivation index; the original formula is retained.
model_uc_adjusted <- glm(UC_status ~ PSO_status +
                           f.21022.0.0 +    # Age.
                           f.31.0.0 +       # Sex.
                           f.21001.0.0 +    # body mass index (BMI)
                           f.738.0.0 +      # Household income.
                           f.20116.0.0 +    # Smoking status.
                           f.6138.0.0 +     # education
                           f.189.0.0        # Townsend deprivation index
                         ,data = ukb_pso_ibd_all_complete, 
                         family = binomial(link = "logit"))

# Extract association results for UC.
result <- summary(model_uc_crude)
HR <- exp(coef(model_uc_crude))
CI <- exp(confint.default(model_uc_crude))  # Use this version.
cbind(HR, CI)

result <- summary(model_uc_adjusted)
HR <- exp(coef(model_uc_adjusted))
CI <- exp(confint.default(model_uc_adjusted))  # Use this version.
cbind(HR, CI)

sum(ukb_pso_ibd_all_complete$PSO_status == 0)
table(ukb_pso_ibd_all_complete$IBD_status[ukb_pso_ibd_all_complete$PSO_status == 0])
table(ukb_pso_ibd_all_complete$CD_status[ukb_pso_ibd_all_complete$PSO_status == 0])
table(ukb_pso_ibd_all_complete$UC_status[ukb_pso_ibd_all_complete$PSO_status == 0])

sum(ukb_pso_ibd_all_complete$PSO_status == 1)
table(ukb_pso_ibd_all_complete$IBD_status[ukb_pso_ibd_all_complete$PSO_status == 1])
table(ukb_pso_ibd_all_complete$CD_status[ukb_pso_ibd_all_complete$PSO_status == 1])
table(ukb_pso_ibd_all_complete$UC_status[ukb_pso_ibd_all_complete$PSO_status == 1])

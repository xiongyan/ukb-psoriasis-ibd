# Psoriasis and inflammatory bowel disease in UK Biobank

R code for the cross-sectional and bidirectional prospective analyses of psoriasis (PSO) and inflammatory bowel disease (IBD), including Crohn's disease (CD) and ulcerative colitis (UC). The cross-sectional analysis uses logistic regression to assess the associations of overall PSO with IBD, CD and UC at baseline. The longitudinal analyses use time-varying Cox regression models to assess bidirectional associations between psoriasis (overall psoriasis, psoriatic arthritis [PsA], and other psoriasis) and inflammatory bowel disease (IBD, CD, and UC) in relation to the risk of incident disease.

| Script | Contents | Stage IDs in the file |
| --- | --- | --- |
| 00_extract_ukb_fields.R | Extract study fields from the original UKB export | 0 |
| 01_cohort_preparation.R | Historical cohort construction and PsA ascertainment | 1, 4 |
| 02_baseline_and_cross_sectional.R | Baseline characteristics and cross-sectional logistic regression | 2, 3 |
| 03_bidirectional_cohort_models.R | Prospective models for PSO to IBD/CD/UC and the reverse direction | 5, 6 |
| 04_genetic_risk.R | Joint associations and interactions with genetic risk | 7, 8 |
| 05_stratified_analyses.R | Stratified analyses in both directions | 10, 11 |
| 06_figures.R | Figure 2 and Figure 3, using the stored estimates in the scripts | 9, 12 |

`RUN_ANALYSIS.R` selects and runs a stage. Stage IDs correspond to the original analysis scripts. For example, the cross-sectional models are in the **Stage 03** section of **file 02**.

## Extract the UKB fields

Start R in the code folder and run stage 00 with the path to the original export. The column positions are specific to the study export after removal of the participant ID column. The function writes `ukb_all_LJJ.txt` beside the input for stage 01.

```r
source("00_extract_ukb_fields.R", encoding = "UTF-8")
extract_ukb("path/to/ukb671325.tab")
```

## Run an analysis

Start a fresh R session in this folder. Set the path to the directory containing the prepared study inputs. Run individual stages through the entry point because some analyses share objects.

```r
source("RUN_ANALYSIS.R")
data_dir <- "path/to/your/approved/UKB/data"
run_analysis("cross_sectional", data_root = data_dir)
```

Use `"baseline"` for descriptive analyses and `"main"` for longitudinal, genetic and stratified analyses. A numeric stage ID selects one analysis, e.g. `run_analysis(3, data_root = data_dir)`. Run `run_analysis("figures")` to draw the two figures from their stored values. Each run writes to a new directory in `IBD_PSO_results/` beside the code folder. The `output_root` argument sets a different destination. Keep generated participant-level outputs in the authorized data environment.

## Data and software

Participant-level inputs are available to authorized UK Biobank researchers subject to the applicable access arrangements. Supply the prepared files required for the selected stage. Numeric filename prefixes are recognized.

| Prepared input | Use |
| --- | --- |
| ukb_pso_ibd_all_complete.txt | Baseline and cross-sectional analyses |
| ukb_pso_ibd_final.txt | Forward prospective cohort |
| ukb_ibd_pso_final.txt | Reverse prospective cohort |

The execution environment used R 4.3.1 on Windows. The analysis scripts use survival, plyr, dplyr (1.1.3), lubridate, tidyr, purrr, broom (1.0.5), data.table, tidyverse, forestplot, survminer and grid. Some plotting options use svglite.

## Cohort preparation

Stage 1 imputes missing continuous covariates with the median among observed baseline values for each field. Missing categorical values form a separate `Missing` category. The analysis runner reads prepared cohort files.

Stages 1 and 4 document the historical preparation and require manual review. Stage 1 derives the five-component diet score before selecting the directional cohorts. Stage 4 keeps the first matching primary care record for each participant in source-file order. For the prospective analyses, the runner starts stages 5 and 6 at the import of the prepared directional files. It runs stage 7 immediately after stage 5 using the same forward-cohort objects.

For a manual rebuild, supply `ukb_all_LJJ.txt` and `gp_clinical.csv`. Run file 01 in the environment below using a new output directory. In the same environment, run the preparation sections at the start of stages 5 and 6 in file 03, through their respective writes of `*_final.txt`. Pass the resulting `derived_data` directory to `run_analysis()` as `data_root`. The prospective cohorts classify a participant as having the PsA subtype when both a psoriasis record and a valid PsA classification are present.

```r
source("RUN_ANALYSIS.R", encoding = "UTF-8")
inputs <- "path/to/approved/inputs"
work <- "path/to/new/output"
env <- make_study_environment(.study_root, inputs, work)
env$study_input <- function(key) {
  derived <- file.path(work, "derived_data", key)
  if (file.exists(derived)) derived else resolve_study_input(key, inputs)
}
source(file.path(.study_root, "01_cohort_preparation.R"), local = env, encoding = "UTF-8")
```

The longitudinal analyses use `prepare_model_covariates()` in RUN_ANALYSIS.R to code baseline covariates once when a stage loads its cohort. Outcomes within the stage share those baseline covariates.

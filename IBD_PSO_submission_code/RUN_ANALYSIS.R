# Source this file in R, then call run_analysis(). Command-line default is check.
# Windows must be able to address Unicode data paths; do not change LC_COLLATE.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
.study_entry_path <- local({
  frames <- sys.frames()
  ofiles <- lapply(frames, function(x) x$ofile)
  ofiles <- Filter(function(x) is.character(x) && length(x) == 1L, ofiles)
  if (length(ofiles)) normalizePath(tail(ofiles, 1L)[[1]], winslash = "/") else {
    arg <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(arg)) normalizePath(sub("^--file=", "", arg[1]), winslash = "/")
    else normalizePath("RUN_ANALYSIS.R", winslash = "/")
  }
})
.study_root <- dirname(.study_entry_path)
# File routing and execution support. Statistical models remain in their scripts.
is_missing_response <- function(x) {
  is.na(x) | trimws(as.character(x)) %in% c("", "-1", "-3", "Missing")
}

compute_diet_score <- function(d) {
  diet_value <- function(id, amount = FALSE) {
    x <- as.character(d[[paste0("f.", id, ".0.0")]])
    x[is_missing_response(x)] <- NA_character_
    x <- as.numeric(x)
    if (amount) x[x %in% -10] <- 0
    x
  }
  vegetables <- diet_value(1289, TRUE) + diet_value(1299, TRUE)
  fruit <- diet_value(1309, TRUE) + diet_value(1319, TRUE)
  fish <- diet_value(1329) >= 3 | diet_value(1339) >= 3
  meat_frequency <- diet_value(1349)
  processed_meat <- ifelse(is.na(meat_frequency), NA, meat_frequency %in% 0:2)
  beef <- diet_value(1369)
  lamb <- diet_value(1379)
  pork <- diet_value(1389)
  red_meat <- !(beef > 2 | lamb > 2 | pork > 2 | (beef == 2 & lamb == 2 & pork == 2))
  (vegetables >= 4) + (fruit >= 3) + fish + processed_meat + red_meat
}

model_diet_category <- function(dat) {
  score <- as.character(dat$total_diet_score)
  score[is_missing_response(score)] <- "Missing"
  if ("f.1349.0.0" %in% names(dat)) {
    score[is_missing_response(dat$f.1349.0.0)] <- "Missing"
  }
  score
}

prepare_model_covariates <- function(dat, numeric_from_labels = FALSE) {
  white_codes <- c("1", "1001", "1002", "1003")
  ethnicity <- trimws(as.character(dat$f.21000.0.0))
  dat$f.21000.0.0 <- ifelse(ethnicity %in% white_codes, "1", "0")
  dat$f.21000.0.0[is_missing_response(ethnicity)] <- "Missing"
  dat$total_diet_score <- model_diet_category(dat)
  employment <- trimws(as.character(dat$f.6142.0.0))
  employment_missing <- is_missing_response(employment)
  dat$f.6142.0.0 <- ifelse(employment == "1", "1", "0")
  dat$f.6142.0.0[employment_missing] <- "Missing"
  education <- trimws(as.character(dat$f.6138.0.0))
  education_missing <- is_missing_response(education)
  dat$f.6138.0.0 <- ifelse(education == "1", "1", "0")
  dat$f.6138.0.0[education_missing] <- "Missing"

  categorical <- c("f.31.0.0", "f.21000.0.0", "f.20116.0.0", "f.20117.0.0",
                   "total_diet_score", "f.6142.0.0", "f.6138.0.0", "f.738.0.0")
  continuous <- c("f.21022.0.0", "f.21001.0.0", "f.22040.0.0", "f.189.0.0")
  dat[categorical] <- lapply(dat[categorical], as.factor)
  if (numeric_from_labels) dat[continuous] <- lapply(dat[continuous], as.character)
  dat[continuous] <- lapply(dat[continuous], as.numeric)
  dat
}

study_catalog <- function(root) {
  files <- c(
    "01_cohort_preparation.R",
    "02_baseline_and_cross_sectional.R",
    "02_baseline_and_cross_sectional.R",
    "01_cohort_preparation.R",
    "03_bidirectional_cohort_models.R",
    "03_bidirectional_cohort_models.R",
    "04_genetic_risk.R",
    "04_genetic_risk.R",
    "06_figures.R",
    "05_stratified_analyses.R",
    "05_stratified_analyses.R",
    "06_figures.R"
  )
  data.frame(id = seq_along(files), file = files)
}

resolve_study_input <- function(key, data_root, input_files = character()) {
  if (key %in% names(input_files)) {
    candidate <- input_files[[key]]
    if (!grepl("^([A-Za-z]:|/|\\\\)", candidate)) candidate <- file.path(data_root, candidate)
  } else {
    files <- list.files(data_root, recursive = TRUE, full.names = TRUE)
    canonical_names <- sub("^[0-9]+[.] *", "", basename(files))
    candidate <- files[canonical_names == key]
  }
  if (length(candidate) != 1L || !file.exists(candidate)) {
    stop("Expected exactly one input for ", key,
         ". Set an explicit entry in input_files when a file is absent or ambiguous.")
  }
  normalizePath(candidate, winslash = "/", mustWork = TRUE)
}

make_study_environment <- function(root, data_root, output_dir, input_files = character()) {
  env <- new.env(parent = globalenv())
  env$model_diet_category <- model_diet_category
  env$compute_diet_score <- compute_diet_score
  env$prepare_model_covariates <- prepare_model_covariates
  env$study_input <- function(key) resolve_study_input(key, data_root, input_files)
  env$study_output <- function(key) {
    destination <- file.path(output_dir, "derived_data", basename(key))
    dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
    destination
  }
  env$study_output_dir <- function() output_dir
  env$source <- function(file, local = env, ...) base::source(file, local = local, ...)
  env
}

read_study_expressions <- function(path, script_id) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  starts <- grep("^# ==== Stage [0-9]{2} [|] ", lines)
  labels <- as.integer(substr(lines[starts], 14L, 15L))
  selected <- which(labels == script_id)
  if (length(selected) != 1L) stop("Missing or repeated stage ", script_id, " in ", basename(path))
  first <- starts[selected] + 1L
  last <- c(starts[-1L] - 1L, length(lines))[selected]
  expr <- parse(text = lines[first:last], keep.source = FALSE, encoding = "UTF-8")
  # The supplied final files are the reproducibility checkpoints. Skip ONLY the
  # pre-analysis construction of those files in scripts 05 and 06.
  if (script_id %in% c(5L, 6L)) {
    target <- if (script_id == 5L) "ukb_pso_ibd_final" else "ukb_ibd_pso_final"
    starts <- which(vapply(expr, function(x) {
      is.call(x) && identical(x[[1]], as.name("<-")) &&
        identical(x[[2]], as.name(target)) && is.call(x[[3]]) &&
        identical(x[[3]][[1]], as.name("read.table"))
    }, logical(1)))
    if (length(starts) != 1L) stop("Could not identify the frozen-input boundary for script ", script_id)
    expr <- expr[seq.int(starts, length(expr))]
  }
  expr
}

execute_study_script <- function(path, script_id, env, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(output_dir)
  log_connection <- file(file.path(output_dir, "analysis.log"), open = "wt", encoding = "UTF-8")
  sink(log_connection, type = "output", split = FALSE)
  sink(log_connection, type = "message")
  on.exit({sink(type = "message"); sink(type = "output"); close(log_connection)}, add = TRUE)
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
  tryCatch({
    # Plotting calls that do not specify a file are captured in this private run.
    grDevices::pdf(file.path(output_dir, "analysis_plots.pdf"), onefile = TRUE)
    plot_device <- grDevices::dev.cur()
    on.exit(if (plot_device %in% grDevices::dev.list()) grDevices::dev.off(plot_device), add = TRUE)
    if (script_id == 2L) {
      env$ukb_pso_ibd_all_complete <- read.table(
        env$study_input("ukb_pso_ibd_all_complete.txt"), header = TRUE, sep = "\t")
    }
    for (expression in read_study_expressions(path, script_id)) {
      value <- withVisible(eval(expression, envir = env))
      if (value$visible) print(value$value)
      # Release the evaluator's temporary reference to large data/model objects.
      # Objects explicitly assigned by the analysis remain in its environment.
      rm(value)
    }
    writeLines("COMPLETED", file.path(output_dir, "STATUS.txt"))
  }, error = function(e) {
    writeLines(c("FAILED", conditionMessage(e)), file.path(output_dir, "STATUS.txt"))
    stop(e)
  })
  invisible(output_dir)
}

required_inputs <- function(ids) {
  keys <- character()
  if (any(ids %in% c(2L,3L))) keys <- c(keys, "ukb_pso_ibd_all_complete.txt")
  if (any(ids %in% c(5L,7L,10L))) keys <- c(keys, "ukb_pso_ibd_final.txt")
  if (any(ids %in% c(6L,8L,11L))) keys <- c(keys, "ukb_ibd_pso_final.txt")
  unique(keys)
}

study_preflight <- function(root, ids, data_root, input_files = character()) {
  cat("R:", R.version.string, "\n")
  catalog <- study_catalog(root)
  paths <- file.path(root, catalog$file[match(ids, catalog$id)])
  for (i in seq_along(ids)) read_study_expressions(paths[i], ids[i])
  keys <- required_inputs(ids)
  for (key in keys) {
    path <- resolve_study_input(key, data_root, input_files)
    cat("Input available:", key, "(", file.info(path)$size, "bytes)\n")
  }
  packages <- c("survival", "dplyr", "lubridate", "tidyr", "purrr", "broom", "data.table", "tidyverse", "forestplot")
  if (all(ids %in% c(9L,12L))) packages <- character()
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "),
                            ". Install them explicitly in the intended analysis environment.")
  cat("Preflight passed. No participant records were printed and no models were fitted.\n")
  invisible(TRUE)
}

run_analysis <- function(stages = "check", data_root = Sys.getenv("IBD_PSO_DATA_ROOT"),
                         input_files = character(), output_root = file.path(dirname(.study_root), "IBD_PSO_results")) {
  groups <- list(check = c(5L,7L,6L,8L,10L,11L),
                 main = c(5L,7L,6L,8L,10L,11L),
                 baseline = 2L, cross_sectional = 3L,
                 figures = c(9L,12L))
  if (length(stages) == 1L && stages %in% names(groups)) ids <- groups[[stages]]
  else ids <- as.integer(stages)
  if (!length(ids) || anyNA(ids) || any(!ids %in% 2:12) || any(ids == 4L)) {
    stop("Use check, main, baseline, cross_sectional, figures, or analysis IDs 02,03,05-12. Preparation 01/04 requires manual review.")
  }
  # Script 07 requires the state left by 05; enforce adjacency regardless of input order.
  if (7L %in% ids) {
    ids <- ids[!ids %in% c(5L,7L)]
    ids <- c(5L,7L,ids)
  }
  ids <- unique(ids)
  if (length(required_inputs(ids)) && (!nzchar(data_root) || !dir.exists(data_root))) {
    stop("Set data_root or IBD_PSO_DATA_ROOT to the directory containing the prepared input files.")
  }
  if (nzchar(data_root) && dir.exists(data_root)) {
    data_root <- normalizePath(data_root, winslash = "/", mustWork = TRUE)
  }
  study_preflight(.study_root, ids, data_root, input_files)
  if (identical(stages, "check")) return(invisible(ids))
  catalog <- study_catalog(.study_root)
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  output_root <- normalizePath(output_root, winslash = "/", mustWork = TRUE)
  run_dir <- tempfile(pattern = paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir = output_root)
  dir.create(run_dir)
  forward_env <- NULL
  for (id in ids) {
    destination <- file.path(run_dir, sprintf("script_%02d", id))
    dir.create(destination)
    env <- if (id == 7L) forward_env else make_study_environment(.study_root, data_root, destination, input_files)
    if (id == 7L) {
      routing <- make_study_environment(.study_root, data_root, destination, input_files)
      env$study_output <- routing$study_output
      env$study_output_dir <- routing$study_output_dir
      rm(routing)
    }
    if (id == 5L && 7L %in% ids) forward_env <- env
    cat("Running script", sprintf("%02d", id), "...\n")
    path <- file.path(.study_root, catalog$file[catalog$id == id])
    execute_study_script(path, id, env, destination)
    if (id == 7L) forward_env <- NULL
    rm(env)
    invisible(gc())
  }
  cat("Completed. Private run output:", run_dir, "\n")
  invisible(run_dir)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  run_analysis(if (length(args)) args[1] else "check")
}

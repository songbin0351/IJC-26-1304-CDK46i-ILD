# =============================================================================
# IJC-26-1304 - run_all.R  (UNIQUE execution entry for the core analysis)
# Usage (clean session, Rscript --vanilla):
#   STAGE03_CODE_DIR=<this folder> IJC_DATA_DIR=<private data folder> \
#   STAGE03_RUN_DIR=<isolated output dir> Rscript --vanilla run_all.R
# Reads ONLY the controlled-access original Excel workbooks.
# Pipeline: config/schema gate -> data build -> V30 correction -> descriptive ->
# Cox models -> diagnostics -> overlap weighting -> sensitivity -> survival ->
# selection-bias comparison -> result export -> machine-readable S2/S8 tables
# -> integrity validation.
# The manuscript layout/export scripts (formatted tables and figures) are NOT
# part of this public code release; only machine-readable results are written.
# Stops on any error; does not emit results for a failed module.
# =============================================================================
options(warn = 0)
CODE_DIR <- Sys.getenv("STAGE03_CODE_DIR", unset = "")
if (!nzchar(CODE_DIR)) CODE_DIR <- "."

source(file.path(CODE_DIR, "00_config.R"), echo=FALSE)
source(file.path(CODE_DIR, "00b_schema.R"), echo=FALSE)
source(file.path(CODE_DIR, "01_build_data.R"), echo=FALSE)
source(file.path(CODE_DIR, "02_data_correction.R"), echo=FALSE)
source(file.path(CODE_DIR, "03_descriptive.R"), echo=FALSE)
source(file.path(CODE_DIR, "04_cox_models.R"), echo=FALSE)
source(file.path(CODE_DIR, "05_diagnostics.R"), echo=FALSE)
source(file.path(CODE_DIR, "06_overlap_weighting.R"), echo=FALSE)
source(file.path(CODE_DIR, "07_sensitivity.R"), echo=FALSE)
source(file.path(CODE_DIR, "08_survival.R"), echo=FALSE)
source(file.path(CODE_DIR, "09_selection_bias.R"), echo=FALSE)
# write consolidated machine-readable numeric results
write_results()
# assemble accepted Supplementary Table S2 / S8 machine-readable outputs
# (uses already-computed results; NO model refit)
source(file.path(CODE_DIR, "13_supplementary_tables.R"), echo=FALSE)
# integrity checks + run summary (no formatted tables/figures are produced)
source(file.path(CODE_DIR, "12_validation.R"), echo=FALSE)
cat("IJC-26-1304 CORE STATISTICAL PIPELINE COMPLETE. RUN_DIR=", RUN_DIR, "\n", sep="")

# =============================================================================
# IJC-26-1304 - 00_config.R (core statistical analysis configuration)
# Single source of truth for paths, environment, packages and fixed parameters.
# Main statistics use 最终数据.xlsx Sheet1; the selection-bias comparison uses
# 数据和228.xlsx (Sheet1 = 298 included, Sheet2 = 228 excluded).
# The output directory is supplied via env var STAGE03_RUN_DIR so the same code
# can be run from a clean session into an isolated folder.
# No package is installed here; dependency + version check only.
# =============================================================================

# ---- Windows UTF-8 path support ---------------------------------------------
# On Windows systems whose active code page is UTF-8 (65001), R started in the
# "C" locale cannot resolve non-ASCII file paths (e.g. 最终数据.xlsx). Repair
# LC_CTYPE before any path operation; never guess or transcode file names.
if (.Platform$OS.type == "windows" &&
    !grepl("UTF-8|utf8", Sys.getlocale("LC_CTYPE"), ignore.case = TRUE)) {
  for (loc in c("Chinese_China.65001", "en_US.UTF-8", "English_United States.65001")) {
    ok <- tryCatch(nzchar(Sys.setlocale("LC_ALL", loc)), error = function(e) FALSE)
    if (isTRUE(ok)) break
  }
}

# ---- input locations (configurable; NO absolute path is hard-coded) ---------
# The raw study workbooks are controlled-access clinical data and are NOT part
# of this repository. Place them in a local folder and point the code at it:
#   IJC_DATA_DIR  : folder that contains 最终数据.xlsx and 数据和228.xlsx
#                   (default: "<working directory>/data")
#   IJC_INPUT_MAIN: optional explicit path to 最终数据.xlsx
#   IJC_INPUT_S9  : optional explicit path to 数据和228.xlsx
# Environment variables may be set in the shell or with Sys.setenv().
DATA_ROOT <- Sys.getenv("IJC_DATA_DIR", unset = "")
if (!nzchar(DATA_ROOT)) DATA_ROOT <- file.path(getwd(), "data")
if (!dir.exists(DATA_ROOT)) stop("IJC_DATA_DIR does not exist: ", DATA_ROOT)

INPUT_MAIN <- Sys.getenv("IJC_INPUT_MAIN",
  unset = file.path(DATA_ROOT, "最终数据.xlsx"))      # Sheet1 = authoritative
INPUT_S9   <- Sys.getenv("IJC_INPUT_S9",
  unset = file.path(DATA_ROOT, "数据和228.xlsx"))     # Sheet1=298, Sheet2=228

# ---- run output directory (isolated per run) --------------------------------
RUN_DIR <- Sys.getenv("STAGE03_RUN_DIR", unset = "")
if (!nzchar(RUN_DIR)) stop("STAGE03_RUN_DIR is not set. Refusing to write to a default location.")
if (!dir.exists(RUN_DIR)) dir.create(RUN_DIR, recursive = TRUE, showWarnings = FALSE)
RUN_DIR <- normalizePath(RUN_DIR, winslash = "/", mustWork = TRUE)
CODE_DIR <- Sys.getenv("STAGE03_CODE_DIR", unset = "")
if (!nzchar(CODE_DIR)) CODE_DIR <- "."
CODE_DIR <- normalizePath(CODE_DIR, winslash = "/", mustWork = TRUE)
D_DATA <- file.path(RUN_DIR, "01_Data")
D_RES  <- file.path(RUN_DIR, "02_Results")
D_TAB  <- file.path(RUN_DIR, "03_Tables")
D_VAL  <- file.path(RUN_DIR, "04_Validation")
for (d in c(D_DATA, D_RES, D_TAB, D_VAL)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

RUN_LOG <- file.path(D_VAL, "execution_log.txt")
LOG_CON <- file(RUN_LOG, open = "wt", encoding = "UTF-8")
logmsg <- function(...) { cat(..., "\n", sep = ""); cat(..., "\n", sep = "", file = LOG_CON); flush(LOG_CON) }
logmsg("=== IJC-26-1304 core statistical run ===")
logmsg("Generated:", format(Sys.time()))
logmsg("R:", R.version.string)
logmsg("Platform:", R.version$platform, " | LC_CTYPE=", Sys.getlocale("LC_CTYPE"))
logmsg("CODE_DIR:", CODE_DIR)
logmsg("RUN_DIR:", RUN_DIR)
logmsg("INPUT_MAIN:", INPUT_MAIN, " exists=", file.exists(INPUT_MAIN))
logmsg("INPUT_S9:", INPUT_S9, " exists=", file.exists(INPUT_S9))
logmsg("All output subdirectories:", paste(c(D_DATA, D_RES, D_TAB, D_VAL), collapse = " ; "))
if (!file.exists(INPUT_MAIN)) stop("Required input 最终数据.xlsx not found: ", INPUT_MAIN)
if (!file.exists(INPUT_S9)) stop("Required input 数据和228.xlsx not found: ", INPUT_S9)
# Controlled-access inputs must never be co-located with the public code package
if (grepl(paste0("^", gsub("([.|+?^${}()\\[\\]\\\\])", "\\\\\\1", CODE_DIR)),
          normalizePath(dirname(INPUT_MAIN), winslash = "/", mustWork = TRUE), fixed = FALSE)) {
  stop("Controlled-access input workbook must not be placed inside CODE_DIR")
}

# ---- required packages (check only; NEVER install during analysis) ----------
# FAIL-FAST: any missing dependency stops the run here; no warning-only continuation.
REQ_PKGS <- c("survival","WeightIt","tableone","survey","cobalt","broom",
              "tidycmprsk","cmprsk","readxl","car","vcd","dplyr","jsonlite")
pkg_status <- sapply(REQ_PKGS, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) "NOT_INSTALLED"
  else tryCatch(as.character(packageVersion(p)), error = function(e) "VERSION_UNKNOWN")
})
logmsg("--- package versions ---")
for (p in names(pkg_status)) logmsg("  ", p, ": ", pkg_status[[p]])
missing_pkgs <- names(pkg_status)[pkg_status == "NOT_INSTALLED"]
if (length(missing_pkgs)) {
  logmsg("FATAL missing required packages: ", paste(missing_pkgs, collapse = ", "))
  stop("Missing required R packages; install them before running: ",
       paste(missing_pkgs, collapse = ", "))
}
write.csv(data.frame(package = names(pkg_status), version = unname(pkg_status),
                     stringsAsFactors = FALSE),
          file.path(D_VAL, "package_versions.csv"), row.names = FALSE)
logmsg("WROTE ", file.path(D_VAL, "package_versions.csv"))

# ---- frozen analysis parameters (from Stage 01 exact reproduction) ----------
P <- list(
  age_cut = 50, mld_cut = 1100, v5_cut = 50, v20_cut = 20,
  ties = "efron",
  alpha = 0.05,
  ps_vars = c("Age50","Smoking_f","PulmonaryDisease_f","HER2_bi","ER_bi","Stage_bi",
              "LN_Burden_bi","Surgery_f","AxillaryDissection_f","Chemotherapy_f",
              "EndocrineTherapy_f","Fractionation_f","Target_Area_ALN","MLD_cat",
              "V5_cat","V20_cat"),
  main_terms = c("G","Smok","Pulm","A50","LN4","Surg","ALN","MLDhi"),
  v30_before = 76.97, v30_after = 16.97,
  fixed_times = c(365, 730),
  risk_times = c(0,90,180,270,360,450,540,630,720),
  expected_n = 298L, expected_events = 138L,
  expected_n_control = 231L, expected_n_cdk = 67L,
  expected_n_s9_excluded = 228L,
  expected_sheets = c("Sheet1", "Sheet2", "Sheet3"),
  main_axillary_legal = c(0, 1),          # 是否清扫 (col 24): 0=No, 1=Yes
  main_drug_legal = 1:5,                  # CDK4/6 inhibitor codes (col 54)
  cdk_drug_names = c("1" = "Abemaciclib", "2" = "Ribociclib",
                     "3" = "Dalpiciclib", "4" = "Culmerciclib",
                     "5" = "Palbociclib"),
  main_ild_grade_legal = 0:5,             # ILD_Grade CTCAE 0-5 (Grade 5 = 0 in frozen data)
  s2_continuous_vars = c("Age", "Ki67", "Time_to_Event", "MLD", "V5", "V10", "V20", "V30", "V40"),
  s2_scaled_cox_models = c(
    "UNI_CONT_MLD100", "UNI_CONT_V5_5", "UNI_CONT_V10_5",
    "UNI_CONT_V20_5", "UNI_CONT_V30_corrected", "UNI_CONT_V40_5"
  )
)

# ---- result accumulator (long format, unrounded values) ---------------------
RESULTS <- list()
add_result <- function(source, model, term, metric, value, subset = "", note = "") {
  # Text-only rows: pass value=NA with note carrying the text -> is_text=TRUE;
  # they are exempt from the finite-value assertion (no numeric result claimed).
  is_txt <- length(value) == 1 && is.na(value) && nzchar(note)
  RESULTS[[length(RESULTS) + 1L]] <<- data.frame(
    source = source, model = model, subset = subset, term = term, metric = metric,
    value = suppressWarnings(as.numeric(value)), note = as.character(note),
    is_text = is_txt, stringsAsFactors = FALSE)
  invisible(NULL)
}
write_results <- function() {
  df <- do.call(rbind, RESULTS)
  # uniqueness assertion on full result key (text rows keyed including term)
  key <- paste(df$source, df$model, df$subset, df$term, df$metric, df$note, sep = "|")
  dup <- duplicated(key)
  if (any(dup)) {
    logmsg("FATAL duplicate result keys: ", paste(head(key[dup], 5), collapse = " ; "))
    stop("Duplicate result keys detected; refusing to write.")
  }
  num <- df[!df$is_text, ]
  if (any(!is.finite(num$value))) {
    bad <- num[!is.finite(num$value), ]
    logmsg("FATAL non-finite result values: ", nrow(bad))
    print(head(bad, 10))
    stop("Non-finite result values detected; refusing to write.")
  }
  out <- file.path(D_RES, "Formal_Numeric_Results.csv")
  write.csv(df, out, row.names = FALSE)
  logmsg("WROTE ", out, " rows=", nrow(df), " (numeric=", nrow(num),
         " text=", sum(df$is_text), ")")
  invisible(df)
}

logmsg("00_config loaded OK")

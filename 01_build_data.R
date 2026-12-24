# =============================================================================
# Stage 03 - 01_build_data.R
# SINGLE data construction function. Reads 最终数据.xlsx Sheet1 from scratch;
# validates domains, column names, missingness, research IDs, reference levels.
# NO loading of old RDS / Clean CSV / historical result as analysis input.
# NO name column exported. Illegal codes are rejected (never defaulted to 0).
# =============================================================================
suppressPackageStartupMessages({library(readxl); library(dplyr)})

build_analysis_data <- function(path = INPUT_MAIN) {
  raw <- as.data.frame(readxl::read_excel(path, sheet = 1, col_names = TRUE),
                       check.names = FALSE)
  nm <- names(raw)
  cn <- trimws(nm)
  logmsg("--- 01_build_data ---")
  logmsg("raw rows=", nrow(raw), " cols=", ncol(raw))
  col47 <- nm[47]
  logmsg("col47 verbatim: [", col47, "]")
  stopifnot(nrow(raw) == P$expected_n)

  # research ID = 设立ID (col 2). Names (col 1) are NEVER copied into df.
  ids <- as.character(raw[["设立ID"]])
  stopifnot(length(ids) == length(unique(ids)))          # unique research IDs
  stopifnot(!any(is.na(ids)), all(nzchar(ids)))

  # Note: 时间到CDK (col42) is a character column whose 231 control-group cells
  # are blank placeholders; as.numeric() -> NA is EXPECTED (controls have no CDK
  # start). This is the single known coercion warning, documented not hidden.
  logmsg("Expected coercion: Time_to_CDK blanks -> NA in controls (231), no illegal codes.")
  # Variable definitions kept from the accepted analysis:
  # - Stage: recorded clinical stage as in the source workbook (I/II/III with
  #   substages); the historical binary map below preserves cohort membership.
  # - LN_Burden raw codes: 0 = 0 positive LNs, 1 = 1-3 positive LNs,
  #   2 = >=4 positive LNs (positive lymph node burden; NOT clinical N0/N1/N2).
  # - AxillaryDissection: col 24 ("是否清扫"), 0 = No, 1 = Yes. Col 23 is the
  #   separate 4-level axillary surgery type (0 none / 1 SLNB only / 2 ALND only /
  #   3 SLNB+ALND); it is NOT used for AxillaryDissection, AxillaryDissection_f
  #   or AxDis. No 2/3 values exist in the formal analysis variable.
  df <- suppressWarnings(data.frame(
    ID      = ids,
    Group   = as.numeric(raw$Group),
    Age     = as.numeric(raw$age),
    Smoking = as.numeric(raw[["吸烟史"]]),
    Diabetes = as.numeric(raw[["是否有糖尿病"]]),
    Hypertension = as.numeric(raw[["是否有高血压"]]),
    PulmonaryDisease = as.numeric(raw[["肺部疾病赋值"]]),
    HER2    = as.numeric(raw[[11]]),
    ER      = as.numeric(raw[[12]]),
    PR      = as.numeric(raw[[13]]),
    Ki67    = as.numeric(raw$Ki67_Index),
    Stage   = as.character(raw$Stage),
    LN_Burden = as.character(raw[[21]]),
    Surgery = as.numeric(raw[[22]]),
    AxillaryDissection = as.numeric(raw[[24]]),
    Chemotherapy = as.numeric(raw[[25]]),
    EndocrineTherapy = as.numeric(raw[[26]]),
    Target_Area = as.numeric(raw[[37]]),
    Fractionation = as.numeric(raw[[38]]),
    MLD     = as.numeric(raw$MLD),
    V5      = as.numeric(raw[[44]]),
    V10     = as.numeric(raw[[45]]),
    V20     = as.numeric(raw[[46]]),
    V30     = as.numeric(raw[[47]]),     # by explicit name/position; corrected in 02
    V40     = as.numeric(raw[[48]]),
    Time_to_Event = as.numeric(raw$Time_to_Event),
    Time_to_CDK   = as.numeric(raw$Time_to_CDK),
    ILD_Grade = as.numeric(raw$ILD_Grade),
    stringsAsFactors = FALSE
  ))

  # ---- explicit domain validation: illegal codes rejected, never defaulted ------
  chk <- function(x, legal, label) {
    bad <- setdiff(unique(x[!is.na(x)]), legal)
    if (length(bad)) stop("Illegal value(s) in ", label, ": ", paste(bad, collapse=","))
  }
  chk(df$Group, c(0,1), "Group")
  chk(df$Smoking, c(0,1), "Smoking")
  chk(df$Diabetes, c(0,1), "Diabetes")
  chk(df$Hypertension, c(0,1), "Hypertension")
  chk(df$PulmonaryDisease, c(0,1), "PulmonaryDisease")
  chk(df$HER2, c(0,1,2), "HER2")
  chk(df$ER, c(0,1,2), "ER")
  chk(df$Surgery, c(1,2), "Surgery")
  chk(df$AxillaryDissection, P$main_axillary_legal, "AxillaryDissection (col24 是否清扫)")
  logmsg("AxillaryDissection domain (0/1 only): 0=", sum(df$AxillaryDissection == 0),
         ", 1=", sum(df$AxillaryDissection == 1),
         "; no 2/3 in formal variable; no default-to-No mapping.")
  chk(df$Chemotherapy, c(0,1), "Chemotherapy")
  chk(df$EndocrineTherapy, c(0,1), "EndocrineTherapy")
  chk(df$Target_Area, c(1,2,3,4,5,6), "Target_Area")
  chk(df$Fractionation, c(0,1), "Fractionation")
  stage_low <- c("0","I","IA","IIa","IIA","IIb","IIB")
  stage_iii <- c("IIIa","IIIA","IIIB","IIIc","IIIC")
  chk(df$Stage, c(stage_low, stage_iii), "Stage")
  chk(df$LN_Burden, c("0","1","2"), "LN_Burden")
  # ILD_Grade legal domain is CTCAE 0-5 (Grade 5 = 0 patients in frozen data).
  # Event / Event_G2 / Event_G3 definitions below are unchanged.
  chk(df$ILD_Grade, P$main_ild_grade_legal, "ILD_Grade (0-5)")
  logmsg("ILD_Grade domain (0-5): ",
         paste(sapply(P$main_ild_grade_legal, function(g)
           paste0(g, "=", sum(df$ILD_Grade == g))), collapse = ", "))
  # missingness on required fields
  req <- c("Group","Smoking","PulmonaryDisease","Age","Stage","LN_Burden","Surgery",
           "Target_Area","Fractionation","MLD","V5","Time_to_Event","ILD_Grade")
  stopifnot(all(sapply(df[req], function(x) !any(is.na(x)))))
  logmsg("All categorical domains LEGAL; no illegal values defaulted.")

  # ---- frozen derived variables (identical to Stage 01 verified coding) --------
  df$Event    <- as.integer(df$ILD_Grade >= 1)
  df$Event_G2 <- as.integer(df$ILD_Grade >= 2)
  df$Event_G3 <- as.integer(df$ILD_Grade >= 3)
  df$Age50    <- factor(ifelse(df$Age >= P$age_cut, 1, 0), levels=c(0,1), labels=c("<50",">=50"))
  df$HER2_bi  <- factor(ifelse(df$HER2 == 2, 1, 0), levels=c(0,1), labels=c("Negative","Positive"))
  df$ER_bi    <- factor(ifelse(df$ER == 0, 0, 1), levels=c(0,1), labels=c("Negative (<1%)","Positive (>=1%)"))
  df$Stage_bi <- factor(case_when(df$Stage %in% stage_low ~ 0,
                                  df$Stage %in% stage_iii ~ 1, TRUE ~ NA_real_),
                        levels=c(0,1), labels=c("Stage I-II","Stage III"))
  df$LN_Burden_bi <- factor(case_when(df$LN_Burden %in% c("0","1") ~ 0,
                                      df$LN_Burden == "2" ~ 1, TRUE ~ NA_real_),
                            levels=c(0,1), labels=c("0-3 positive LNs",">=4 positive LNs"))
  df$Surgery_f <- factor(df$Surgery, levels=c(1,2), labels=c("Breast-conserving","Mastectomy"))
  df$Target_Area_ALN <- factor(case_when(df$Target_Area %in% c(3,5) ~ 1,
                                         df$Target_Area %in% c(1,2,4,6) ~ 0, TRUE ~ NA_real_),
                               levels=c(0,1), labels=c("No ALN","Has ALN"))
  df$Fractionation_f <- factor(df$Fractionation, levels=c(0,1), labels=c("Conventional","Hypofractionation"))
  df$AxillaryDissection_f <- factor(df$AxillaryDissection, levels=c(0,1), labels=c("No","Yes"))
  df$Chemotherapy_f <- factor(df$Chemotherapy, levels=c(0,1), labels=c("No","Yes"))
  df$EndocrineTherapy_f <- factor(df$EndocrineTherapy, levels=c(0,1), labels=c("No","Yes"))
  df$Smoking_f <- factor(df$Smoking, levels=c(0,1), labels=c("No","Yes"))
  df$PulmonaryDisease_f <- factor(df$PulmonaryDisease, levels=c(0,1), labels=c("No","Yes"))
  df$MLD_cat  <- factor(ifelse(df$MLD >= P$mld_cut, 1, 0), levels=c(0,1), labels=c("<1100",">=1100"))
  df$V5_cat   <- factor(ifelse(df$V5 >= P$v5_cut, 1, 0), levels=c(0,1), labels=c("<50%",">=50%"))
  df$V20_cat  <- factor(ifelse(df$V20 >= P$v20_cut, 1, 0), levels=c(0,1), labels=c("<20%",">=20%"))
  # numeric 0/1 mirrors (frozen direction)
  df$G <- as.integer(df$Group == 1); df$Smok <- as.integer(df$Smoking == 1)
  df$Pulm <- as.integer(df$PulmonaryDisease == 1); df$A50 <- as.integer(df$Age >= P$age_cut)
  df$LN4 <- as.integer(as.character(df$LN_Burden_bi) == ">=4 positive LNs")
  df$Surg <- as.integer(df$Surgery == 2)
  df$ALN <- as.integer(as.character(df$Target_Area_ALN) == "Has ALN")
  df$MLDhi <- as.integer(df$MLD >= P$mld_cut)
  df$V5hi <- as.integer(df$V5 >= P$v5_cut); df$V20hi <- as.integer(df$V20 >= P$v20_cut)
  df$HER2pos <- as.integer(df$HER2 == 2); df$ERpos <- as.integer(df$ER > 0)
  df$StageIII <- as.integer(as.character(df$Stage_bi) == "Stage III")
  df$Chemo <- as.integer(df$Chemotherapy==1); df$Endo <- as.integer(df$EndocrineTherapy==1)
  df$Hypo <- as.integer(df$Fractionation==1); df$AxDis <- as.integer(df$AxillaryDissection==1)

  # ---- assertions: cohort / grouping / events ---------------------------------
  stopifnot(nrow(df) == P$expected_n)
  stopifnot(sum(df$Group==0) == P$expected_n_control)
  stopifnot(sum(df$Group==1) == P$expected_n_cdk)
  stopifnot(sum(df$Event) == P$expected_events)
  logmsg("N=", nrow(df), " control=", sum(df$Group==0), " CDK=", sum(df$Group==1),
         " events=", sum(df$Event), " G2=", sum(df$Event_G2))
  stopifnot(sum(df$Event_G2) == 7L)

  # DVH monotonicity: the single known V30 data-entry anomaly (corrected in 02)
  viol <- with(df, which(!(V5>=V10 & V10>=V20 & V20>=V30 & V30>=V40)))
  logmsg("DVH monotonicity violations before correction: ", length(viol),
         " (V30 value: ", paste(df$V30[viol], collapse=","), ")")
  stopifnot(length(viol) == 1L, abs(df$V30[viol] - P$v30_before) < 1e-9)

  df
}

DF <- build_analysis_data()
# save derived dataset to this run's isolated Data dir (NO patient name column)
saveRDS(DF, file.path(D_DATA, "analysis_df.rds"))
write.csv(DF, file.path(D_DATA, "analysis_df.csv"), row.names = FALSE)
logmsg("01_build_data done. Dataset has ", ncol(DF), " columns (no name field).")

# =============================================================================
# IJC-26-1304 - 12_validation.R
# Cohort/model assertions, result uniqueness/finiteness, and run summary.
# Produces validation_summary.json and an unrounded numeric export.
# =============================================================================
suppressPackageStartupMessages({library(jsonlite)})
logmsg("--- 12_validation ---")
NR <- read.csv(file.path(D_RES,"Formal_Numeric_Results.csv"), stringsAsFactors=FALSE)
checks <- list()
ck <- function(name, ok, detail="") { checks[[name]] <<- list(pass=isTRUE(ok), detail=as.character(detail)); invisible(ok) }
gv <- function(src, model, term, metric, subset="") {
  v <- NR$value[NR$source==src & NR$model==model & NR$term==term & NR$metric==metric &
                NR$subset==subset & !NR$is_text]
  if(!length(v)) NA_real_ else as.numeric(v[1])
}

ck("cohort_N", sum(DF$Group %in% c(0,1))==298, "298 patients")
ck("grp_231_67", sum(DF$Group==0)==231 && sum(DF$Group==1)==67, "231/67")
ck("events_138", sum(DF$Event)==138, "138 events")
ck("main_HR", abs(gv("cox_models","PRIMARY","G","HR")-1.96305076871489)<1e-10,
   paste("HR=",gv("cox_models","PRIMARY","G","HR")))
ck("main_CI", abs(gv("cox_models","PRIMARY","G","CI_low")-1.25181106720231)<1e-10 &&
              abs(gv("cox_models","PRIMARY","G","CI_high")-3.07839451297113)<1e-10, "CI match Stage01")
ck("unique_keys", !any(duplicated(paste(NR$source,NR$model,NR$subset,NR$term,NR$metric,NR$note,sep="|"))),
   "all result keys unique")
ck("finite_values", all(is.finite(NR$value[!NR$is_text])), "all numeric results finite")
ck("no_name_column", !("姓名" %in% names(DF)) && !("name" %in% tolower(names(DF))), "no patient names")
v30_idx <- which(abs(DF$V30 - P$v30_before) < 1e-9)
ck("v30_corrected", length(v30_idx) == 1L &&
                      abs(DF_CORR$V30[v30_idx] - P$v30_after) < 1e-9 &&
                      sum(abs(DF_CORR$V30 - P$v30_before) < 1e-9) == 0L,
   "single V30 anomaly corrected to 16.97")
ck("s7_ER_201", sum(DF$ER>0 & DF$HER2!=2)==201, "formal ER+/HER2- = 201")
ck("s7_CFRT_168", sum(DF$Fractionation==0)==168, "formal CFRT = 168")
ck("grade2_events_7", sum(DF$Event_G2)==7L, "7 Grade>=2 events")
ck("axillary_col24_0_1", all(DF$AxillaryDissection %in% c(0,1)) &&
                          sum(DF$AxillaryDissection==0)==20L &&
                          sum(DF$AxillaryDissection==1)==278L,
   "col24 是否清扫: 0=20, 1=278 (no 2/3)")
ck("drug_67_valid", sum(!is.na(DF$CDK_drug) & DF$Group==1)==67L &&
                    all(DF$CDK_drug[DF$Group==1] %in% 1:5) &&
                    all(is.na(DF$CDK_drug[DF$Group==0])),
   "all 67 CDK patients have col54 drug codes 1-5")
ck("s9_cohort_sizes", gv("s9r","S9_N","N","S1")==298 &&
                      gv("s9r","S9_N","N","S2")==228,
   "S9 298 included / 228 excluded")
ck("s9_cat_smd_complete", all(is.finite(NR$value[NR$source=="s9r" &
                                                 NR$model=="S9_CAT" &
                                                 NR$metric=="SMD"])) &&
                          sum(NR$source=="s9r" & NR$model=="S9_CAT" &
                              NR$metric=="SMD")==10L,
   "10 categorical SMD values finite")
ck("s9_machine_readable", file.exists(file.path(D_TAB,"Table_S9_machine_readable.csv")),
   "Table_S9_machine_readable.csv")
ck("ild_grade_domain_0_5", all(DF$ILD_Grade %in% P$main_ild_grade_legal) &&
                            sum(DF$ILD_Grade == 5L) == 0L &&
                            sum(DF$Event) == 138L && sum(DF$Event_G2) == 7L,
   "ILD_Grade legal 0-5; Grade5=0; Event/Event_G2 definitions unchanged")
s2f <- file.path(D_TAB, "Table_S2_machine_readable.csv")
s2_ok <- FALSE
if (file.exists(s2f)) {
  s2d <- read.csv(s2f, stringsAsFactors = FALSE, check.names = FALSE)
  s2_ok <- nrow(s2d) == 15L &&
           sum(s2d$Section == "descriptive_statistics") == 9L &&
           sum(s2d$Section == "scaled_univariable_cox") == 6L &&
           "UNI_CONT_V30_corrected" %in% s2d$Source_Model &&
           !("UNI_CONT_V30_5" %in% s2d$Source_Model) &&
           abs(s2d$Median[s2d$Variable == "Ipsilateral lung V30 (%)" &
                          s2d$Section == "descriptive_statistics"] - 13.975) < 1e-9 &&
           all(is.finite(as.matrix(s2d[s2d$Section == "descriptive_statistics",
                                       c("Median","Q1","Q3","Mean","SD","Minimum","Maximum")]))) &&
           all(is.finite(as.matrix(s2d[s2d$Section == "scaled_univariable_cox",
                                       c("HR","CI_low","CI_high","P")])))
}
ck("s2_machine_readable_complete", s2_ok,
   "Table_S2_machine_readable.csv: 9 descriptions (V30 corrected) + 6 scaled Cox (V30 corrected model)")
s8f <- file.path(D_TAB, "Table_S8_machine_readable.csv")
s8_ok <- FALSE
if (file.exists(s8f)) {
  s8d <- read.csv(s8f, stringsAsFactors = FALSE, check.names = FALSE)
  tot <- s8d[s8d$CDK_drug_code == "TOTAL", ]
  s8_ok <- nrow(s8d) == 6L && "Grade5_n" %in% names(s8d) &&
           "Grade5_pct" %in% names(s8d) &&
           all(is.finite(as.matrix(s8d[, setdiff(names(s8d), c("CDK_drug_code","CDK_drug_agent"))]))) &&
           identical(as.integer(c(tot$Total_patients, tot$Grade0_n, tot$Grade1_n,
                                  tot$Grade2_n, tot$Grade3_n, tot$Grade4_n,
                                  tot$Grade5_n, tot$Any_grade_ILD_n,
                                  tot$Grade_ge2_ILD_n)),
                     c(67L, 16L, 46L, 1L, 2L, 2L, 0L, 51L, 5L)) &&
           file.exists(file.path(D_VAL, "supp_table_qa.txt"))
}
ck("s8_machine_readable_complete", s8_ok,
   "Table_S8_machine_readable.csv: 5 drugs + Total; Grade 5 explicit; accepted QA counts verified")
ck("s7_11_analyses", all(c("S7_1_primary","S7_2_robust","S7_3_OW_univ","S7_4_OW_multi",
                           "S7_5_excl30","S7_6_nopulm","S7_7_nodm","S7_8_grade2_cox",
                           "S7_9_grade2_fisher","S7_10_ERpos_HER2neg","S7_11_CFRT") %in%
                        NR$model[NR$source=="s7"]), "11 sensitivity analyses present")
ck("se_robust_only_when_robust", !any(NR$source=="cox_models" &
                                       NR$model=="PRIMARY" &
                                       NR$metric=="SE_robust") &&
                                  sum(NR$source=="cox_models" &
                                      NR$model=="PRIMARY_ROBUST" &
                                      NR$metric=="SE_robust")==8L,
   "ordinary PRIMARY has no SE_robust; robust fit retains 8")

# model-object based checks
COX <- readRDS(file.path(D_RES,"cox_model_objects.rds"))
PSO <- readRDS(file.path(D_RES,"ps_model_objects.rds"))
ck("primary_fit_n", COX$primary$n==298 && COX$primary$nevent==138)
ck("OW_weight_sum", abs(sum(PSO$D_ps$ow_weight[PSO$D_ps$Group==0])-17.0)<0.5 &&
                     abs(sum(PSO$D_ps$ow_weight[PSO$D_ps$Group==1])-17.0)<0.5,
   paste0("sum0=",sum(PSO$D_ps$ow_weight[PSO$D_ps$Group==0])," sum1=",sum(PSO$D_ps$ow_weight[PSO$D_ps$Group==1])))
ck("ps_weights_298_finite", nrow(PSO$D_ps)==298L &&
                            all(is.finite(PSO$D_ps$ps)) &&
                            all(is.finite(PSO$D_ps$ow_weight)) &&
                            !any(is.na(PSO$D_ps$ps)) &&
                            !any(is.na(PSO$D_ps$ow_weight)),
   "298 PS and OW weights finite, no missing")

# core machine-readable outputs generated by the analysis modules
corefiles <- c(file.path(D_RES,"Formal_Numeric_Results.csv"),
               file.path(D_RES,"cox_model_objects.rds"),
               file.path(D_RES,"ps_model_objects.rds"),
               file.path(D_RES,"survival_objects.rds"))
ck("core_outputs", all(file.exists(corefiles)), "numeric results and model objects")

npass <- sum(unlist(lapply(checks, function(x) x$pass)))
logmsg("Validation checks: ", npass, "/", length(checks), " passed")
for (nm in names(checks)) logmsg("  [", if(checks[[nm]]$pass)"PASS" else "FAIL", "] ", nm, " - ", checks[[nm]]$detail)

summary <- list(
  run_dir=RUN_DIR, generated=format(Sys.time()), r_version=R.version.string,
  n_results=nrow(NR), n_numeric=sum(!NR$is_text), n_text=sum(NR$is_text),
  checks=checks, n_pass=npass, n_total=length(checks),
  ps_warnings=PSO$warns)
write_json(summary, file.path(D_VAL,"validation_summary.json"), auto_unbox=TRUE, pretty=TRUE)
writeLines(capture.output(sessionInfo()), file.path(D_VAL, "session_info.txt"))
write.csv(data.frame(ID = PSO$D_ps$ID,
                     Group = PSO$D_ps$Group,
                     ps = PSO$D_ps$ps,
                     ow_weight = PSO$D_ps$ow_weight,
                     stringsAsFactors = FALSE),
          file.path(D_VAL, "ps_weights_by_id.csv"), row.names = FALSE)
logmsg("WROTE ", file.path(D_VAL, "session_info.txt"), " and ps_weights_by_id.csv")
# canonical unrounded numeric export for cross-run comparison
num <- NR[!NR$is_text, c("source","model","subset","term","metric","value")]
num <- num[order(num$source,num$model,num$subset,num$term,num$metric), ]
write.csv(num, file.path(D_VAL,"unrounded_numeric.csv"), row.names=FALSE)
if (npass < length(checks)) stop("Validation failed: ", length(checks)-npass, " check(s) failed")
logmsg("12_validation done. ALL CHECKS PASS.")
close(LOG_CON)

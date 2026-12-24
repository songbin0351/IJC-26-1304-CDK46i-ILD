# =============================================================================
# Stage 03 - 03_descriptive.R
# Table 1 baseline, Table 2 event statistics, Table S8 drug distribution,
# continuous-variable descriptive stats. Uses DF (original main Smoking source).
# Table 1 P values keep historical tableone/Yates rule; S9 uses its own rule
# in 09_selection_bias.R (never mixed).
# =============================================================================
suppressPackageStartupMessages({library(survival); library(tableone)})

logmsg("--- 03_descriptive ---")
if (!("Group_Label" %in% names(DF))) DF$Group_Label <- factor(DF$Group, levels=c(0,1), labels=c("non-CDK4/6i","CDK4/6i"))

# ---- cohort / header counts -------------------------------------------------
add_result("desc","T1","ALL","N_total", nrow(DF))
add_result("desc","T1","ALL","N_control", sum(DF$Group==0))
add_result("desc","T1","ALL","N_cdk", sum(DF$Group==1))

# ---- Table 2 event statistics ----------------------------------------------
# ILD_Grade legal domain is CTCAE 0-5 (Grade 5 = 0 in frozen data).
# Event / Event_G2 / Event_G3 definitions are unchanged.
tab_grade <- table(factor(DF$ILD_Grade, levels=P$main_ild_grade_legal), DF$Group)
for (g in P$main_ild_grade_legal) {
  add_result("desc","T2",paste0("Grade",g),"Control", tab_grade[g+1,1])
  add_result("desc","T2",paste0("Grade",g),"CDK", tab_grade[g+1,2])
}
add_result("desc","T2","overall","n_control", sum(DF$Event==1 & DF$Group==0))
add_result("desc","T2","overall","N_control", sum(DF$Group==0))
add_result("desc","T2","overall","n_cdk", sum(DF$Event==1 & DF$Group==1))
add_result("desc","T2","overall","N_cdk", sum(DF$Group==1))
add_result("desc","T2","overall","n_g2_control", sum(DF$Event_G2==1 & DF$Group==0))
add_result("desc","T2","overall","n_g2_cdk", sum(DF$Event_G2==1 & DF$Group==1))
add_result("desc","T2","overall","events_total", sum(DF$Event))
add_result("desc","T2","overall","g2_total", sum(DF$Event_G2))

# any-grade ILD: Yates chi-square (historical Table 2 rule)
tab_any <- table(Group=DF$G, Event=DF$Event)
ch <- chisq.test(tab_any, correct=TRUE)
add_result("desc","T2","anyILD","chisq", unname(ch$statistic))
add_result("desc","T2","anyILD","P", ch$p.value)
logmsg("Any-grade ILD chisq(Yates)=", unname(ch$statistic), " P=", ch$p.value)

# CTCAE all-grade distribution Fisher (0-5; empty Grade 5 row leaves P unchanged)
tab_ct <- table(Group=factor(DF$Group,levels=c(0,1)),
                Grade=factor(DF$ILD_Grade,levels=P$main_ild_grade_legal))
fg <- fisher.test(tab_ct)
add_result("desc","T2","CTCAE_fisher","P", fg$p.value)

# Grade>=2 Fisher
tab_g2 <- table(Group=DF$G, G2=DF$Event_G2)
fg2 <- fisher.test(tab_g2)
add_result("desc","T2","G2_fisher","OR", unname(fg2$estimate))
add_result("desc","T2","G2_fisher","CI_low", fg2$conf.int[1])
add_result("desc","T2","G2_fisher","CI_high", fg2$conf.int[2])
add_result("desc","T2","G2_fisher","P", fg2$p.value)

# Grade 0-1 counts and percentages (Table 2 requested mapping)
g01c <- sum(DF$ILD_Grade %in% c(0,1) & DF$Group==0)
g01d <- sum(DF$ILD_Grade %in% c(0,1) & DF$Group==1)
add_result("desc","T2","Grade0to1","Control_n", g01c)
add_result("desc","T2","Grade0to1","Control_pct", 100*g01c/sum(DF$Group==0))
add_result("desc","T2","Grade0to1","CDK_n", g01d)
add_result("desc","T2","Grade0to1","CDK_pct", 100*g01d/sum(DF$Group==1))

# ---- event-time descriptive (with historical rounding registered) ----------
for (gv in c(0,1)) {
  t <- DF$Time_to_Event[DF$Event==1 & DF$G==gv]
  lbl <- if(gv==0) "Control" else "CDK"
  add_result("desc","EVENT_TIME",lbl,"median", median(t))
  add_result("desc","EVENT_TIME",lbl,"Q1", unname(quantile(t,0.25)))
  add_result("desc","EVENT_TIME",lbl,"Q3", unname(quantile(t,0.75)))
  add_result("desc","EVENT_TIME",lbl,"min", min(t)); add_result("desc","EVENT_TIME",lbl,"max", max(t))
}
t0 <- DF$Time_to_Event[DF$Event==1 & DF$G==0]; t1 <- DF$Time_to_Event[DF$Event==1 & DF$G==1]
add_result("desc","T2","event_time_wilcox","P", wilcox.test(t0,t1)$p.value)

# ---- Table 1 descriptive (tableone, showAllLevels) -------------------------
t1_vars <- c("Age50","Smoking_f","PulmonaryDisease_f","HER2_bi","ER_bi","Stage_bi",
             "LN_Burden_bi","Surgery_f","AxillaryDissection_f","Chemotherapy_f",
             "EndocrineTherapy_f","Fractionation_f","Target_Area_ALN","MLD_cat","V5_cat","V20_cat")
tab_all <- CreateTableOne(vars=t1_vars, factorVars=t1_vars, data=DF)
tab_unw <- CreateTableOne(vars=t1_vars, strata="Group_Label", factorVars=t1_vars, data=DF, test=TRUE)
mat_all <- print(tab_all, showAllLevels=TRUE, catDigits=1, print=FALSE)
mat_unw <- print(tab_unw, showAllLevels=TRUE, catDigits=1, smd=TRUE, print=FALSE)
write.csv(mat_all, file.path(D_TAB,"Table1_overall_matrix.csv"))
write.csv(mat_unw, file.path(D_TAB,"Table1_unweighted_matrix.csv"))
logmsg("Table1 matrices saved.")

# continuous descriptors (MLD, V5, V10, V20, V30 corrected, V40) by group
for (v in c("MLD","V5","V10","V20","V40")) {
  for (gv in c(0,1)) {
    x <- DF[[v]][DF$Group==gv]; lbl <- if(gv==0) "Control" else "CDK"
    add_result("desc","CONT",paste0(v,"_",lbl),"median", median(x))
    add_result("desc","CONT",paste0(v,"_",lbl),"Q1", unname(quantile(x,0.25)))
    add_result("desc","CONT",paste0(v,"_",lbl),"Q3", unname(quantile(x,0.75)))
    add_result("desc","CONT",paste0(v,"_",lbl),"mean", mean(x))
    add_result("desc","CONT",paste0(v,"_",lbl),"sd", sd(x))
    add_result("desc","CONT",paste0(v,"_",lbl),"min", min(x)); add_result("desc","CONT",paste0(v,"_",lbl),"max", max(x))
  }
}

# ---- Table S8 CDK drug distribution ----------------------------------------
# Strict col-54 parser: accepts only integer codes 1..5 or NA/blank; any other
# token stops immediately (no suppressWarnings, no silent numeric coercion).
parse_drug_code <- function(x) {
  v <- trimws(as.character(x))
  na_tok <- is.na(v) | !nzchar(v) | toupper(v) == "NA"
  legal <- as.character(P$main_drug_legal)
  bad <- setdiff(unique(v[!na_tok]), legal)
  if (length(bad)) stop("Illegal CDK4/6i drug code in col 54: ", paste(bad, collapse=","))
  out <- rep(NA_integer_, length(v))
  out[!na_tok] <- as.integer(v[!na_tok])
  out
}
cdk <- DF[DF$Group==1, ]
drug_raw <- as.data.frame(readxl::read_excel(INPUT_MAIN, sheet=1), check.names=FALSE)[[54]]
drug_all <- parse_drug_code(drug_raw)
stopifnot(length(drug_all) == nrow(DF))
stopifnot(all(!is.na(drug_all[DF$Group==1]) & drug_all[DF$Group==1] %in% P$main_drug_legal))
stopifnot(all(is.na(drug_all[DF$Group==0])))
DF$CDK_drug <- drug_all
for (k in P$main_drug_legal) {
  add_result("desc","S8","CDK_drug",paste0("code",k), sum(drug_all[DF$Group==1]==k))
}
add_result("desc","S8","CDK_drug","n_valid_exposed", sum(!is.na(drug_all[DF$Group==1])))

# ---- Table S8 QA counts (computed from frozen data, never hardcoded) --------
# Grade domain 0-5 is enforced in 00b_schema.R and 01_build_data.R;
# Event, Event_G2 and Event_G3 definitions are unchanged.
s8_cdk <- DF[DF$Group == 1, ]
add_result("desc","S8_QA","CDK","n_total", nrow(s8_cdk))
for (g in P$main_ild_grade_legal) {
  add_result("desc","S8_QA","CDK",paste0("n_grade", g), sum(s8_cdk$ILD_Grade == g))
}
add_result("desc","S8_QA","CDK","n_any_grade", sum(s8_cdk$ILD_Grade >= 1))
add_result("desc","S8_QA","CDK","n_grade_ge2", sum(s8_cdk$ILD_Grade >= 2))

# ---- Table S2 descriptive statistics (N=298, V30 from DF_CORR) --------------
# Unrounded descriptions of the 9 continuous variables reported in accepted
# Supplementary Table S2. V30 is taken from DF_CORR (corrected value 16.97);
# the raw anomalous 76.97 is never used. Scaled univariable Cox results are
# NOT re-fitted here: 13_supplementary_tables.R assembles them from 04_cox_models.R.
s2_src <- c(Age = "Age", Ki67 = "Ki67", Time_to_Event = "Time_to_Event",
            MLD = "MLD", V5 = "V5", V10 = "V10", V20 = "V20",
            V30 = "V30", V40 = "V40")
if (any(abs(DF_CORR$V30 - P$v30_before) < 1e-9)) {
  stop("Raw anomalous V30 value found in DF_CORR; Table S2 must use corrected values")
}
for (v in names(s2_src)) {
  x <- DF_CORR[[s2_src[[v]]]]
  stopifnot(is.numeric(x), length(x) == P$expected_n, all(is.finite(x)))
  q <- unname(quantile(x, c(0.25, 0.5, 0.75), type = 7))
  add_result("desc","S2_DESC",v,"Median", q[2])
  add_result("desc","S2_DESC",v,"Q1", q[1])
  add_result("desc","S2_DESC",v,"Q3", q[3])
  add_result("desc","S2_DESC",v,"Mean", mean(x))
  add_result("desc","S2_DESC",v,"SD", sd(x))
  add_result("desc","S2_DESC",v,"Minimum", min(x))
  add_result("desc","S2_DESC",v,"Maximum", max(x))
}

logmsg("03_descriptive done. CDK drug codes valid: ",
       sum(!is.na(drug_all[DF$Group==1])), "/", nrow(cdk),
       "; S2 descriptions for ", length(s2_src), " variables computed from DF_CORR.")

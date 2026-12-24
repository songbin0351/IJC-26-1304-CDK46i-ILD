# =============================================================================
# IJC-26-1304 - 13_supplementary_tables.R (v2.1.1 final supplementary closure)
# Assembles machine-readable Accepted Supplementary Table S2 and Table S8
# outputs from ALREADY-COMPUTED formal results and frozen data. NO model is
# re-fitted and no estimate is altered in this module.
#
#   Table_S2_machine_readable.csv : 9 continuous descriptions (N=298, from
#     DF_CORR; V30 uses the corrected 16.97 value, never raw 76.97) plus the
#     6 scaled univariable Cox results from 04_cox_models.R (V30 strictly from
#     UNI_CONT_V30_corrected, never UNI_CONT_V30_5).
#   Table_S8_machine_readable.csv : CDK4/6i drug x ILD_Grade (0-5) cross-table
#     with counts and percentages for every grade including Grade 5 = 0, plus
#     Any-grade and Grade>=2 ILD and the Total CDK4/6i cohort row.
#
# Accepted-supplement expectations are used ONLY for independent QA assertions
# on generated cells; no table value is hardcoded into the output.
# =============================================================================
logmsg("--- 13_supplementary_tables ---")
NR <- read.csv(file.path(D_RES, "Formal_Numeric_Results.csv"), stringsAsFactors = FALSE)

get_num <- function(source, model, term, metric, subset = "") {
  hit <- NR$source == source & NR$model == model & NR$term == term &
         NR$metric == metric & NR$subset == subset & !NR$is_text
  if (sum(hit) != 1L) {
    stop("Expected exactly 1 numeric result for ", source, "|", model, "|",
         term, "|", metric, "|", subset, "; got ", sum(hit))
  }
  v <- as.numeric(NR$value[hit])
  if (!is.finite(v)) stop("Non-finite result for ", model, "|", term, "|", metric)
  v
}

# ---- Table S2: descriptions from already-accumulated DF_CORR statistics -----
if (any(abs(DF_CORR$V30 - P$v30_before) < 1e-9)) {
  stop("Raw anomalous V30 (76.97) present in DF_CORR; refusing Table S2")
}
if (abs(get_num("data_correction", "V30", "single_row", "after") - P$v30_after) > 1e-9) {
  stop("Recorded V30 correction does not equal 16.97")
}
if (get_num("data_correction", "V30", "single_row", "dvh_violations_after") != 0) {
  stop("DVH monotonicity not restored after V30 correction")
}

s2_desc_labels <- c(Age = "Age (years)", Ki67 = "Ki-67 index (%)",
                    Time_to_Event = "Follow-up time (days)",
                    MLD = "Mean lung dose (cGy)",
                    V5 = "Ipsilateral lung V5 (%)",
                    V10 = "Ipsilateral lung V10 (%)",
                    V20 = "Ipsilateral lung V20 (%)",
                    V30 = "Ipsilateral lung V30 (%)",
                    V40 = "Ipsilateral lung V40 (%)")
s2_desc_metrics <- c("Median", "Q1", "Q3", "Mean", "SD", "Minimum", "Maximum")
s2_desc <- data.frame(
  Section = "descriptive_statistics",
  Variable = s2_desc_labels[P$s2_continuous_vars],
  Median = NA_real_, Q1 = NA_real_, Q3 = NA_real_, Mean = NA_real_,
  SD = NA_real_, Minimum = NA_real_, Maximum = NA_real_,
  Scaled_Unit = NA_character_, HR = NA_real_, CI_low = NA_real_,
  CI_high = NA_real_, P = NA_real_, Source_Model = "DF_CORR",
  Note = ifelse(P$s2_continuous_vars == "V30",
                "corrected V30 (16.97; investigator-verified source DVH)",
                "frozen original data"),
  stringsAsFactors = FALSE, check.names = FALSE
)
for (i in seq_along(P$s2_continuous_vars)) {
  v <- P$s2_continuous_vars[i]
  for (m in s2_desc_metrics) {
    s2_desc[[m]][i] <- get_num("desc", "S2_DESC", v, m)
  }
}
stopifnot(nrow(s2_desc) == 9L, all(is.finite(as.matrix(s2_desc[s2_desc_metrics]))))

# ---- Table S2: scaled univariable Cox (existing 04_cox_models.R results) -----
s2_cox_spec <- list(
  UNI_CONT_MLD100 = list(label = "Mean lung dose (cGy)",
                         unit = "Per 100-cGy increase"),
  UNI_CONT_V5_5   = list(label = "Ipsilateral lung V5 (%)",
                         unit = "Per 5-percentage point increase"),
  UNI_CONT_V10_5  = list(label = "Ipsilateral lung V10 (%)",
                         unit = "Per 5-percentage point increase"),
  UNI_CONT_V20_5  = list(label = "Ipsilateral lung V20 (%)",
                         unit = "Per 5-percentage point increase"),
  UNI_CONT_V30_corrected = list(label = "Ipsilateral lung V30 (%)",
                         unit = "Per 5-percentage point increase"),
  UNI_CONT_V40_5  = list(label = "Ipsilateral lung V40 (%)",
                         unit = "Per 5-percentage point increase")
)
stopifnot(identical(names(s2_cox_spec), P$s2_scaled_cox_models))
s2_cox <- data.frame(
  Section = rep("scaled_univariable_cox", 6L),
  Variable = rep(NA_character_, 6L), Median = rep(NA_real_, 6L),
  Q1 = rep(NA_real_, 6L), Q3 = rep(NA_real_, 6L),
  Mean = rep(NA_real_, 6L), SD = rep(NA_real_, 6L),
  Minimum = rep(NA_real_, 6L), Maximum = rep(NA_real_, 6L),
  Scaled_Unit = rep(NA_character_, 6L), HR = rep(NA_real_, 6L),
  CI_low = rep(NA_real_, 6L), CI_high = rep(NA_real_, 6L),
  P = rep(NA_real_, 6L), Source_Model = rep(NA_character_, 6L),
  Note = rep(NA_character_, 6L), stringsAsFactors = FALSE, check.names = FALSE
)
for (i in seq_along(s2_cox_spec)) {
  mdl <- names(s2_cox_spec)[i]
  trms <- unique(NR$term[NR$source == "cox_models" & NR$model == mdl &
                         NR$metric == "HR"])
  if (length(trms) != 1L) stop("Expected 1 term in existing model ", mdl)
  trm <- trms[1]
  s2_cox$Variable[i] <- s2_cox_spec[[mdl]]$label
  s2_cox$Scaled_Unit[i] <- s2_cox_spec[[mdl]]$unit
  s2_cox$HR[i]     <- get_num("cox_models", mdl, trm, "HR")
  s2_cox$CI_low[i] <- get_num("cox_models", mdl, trm, "CI_low")
  s2_cox$CI_high[i]<- get_num("cox_models", mdl, trm, "CI_high")
  s2_cox$P[i]      <- get_num("cox_models", mdl, trm, "P")
  s2_cox$Source_Model[i] <- mdl
  s2_cox$Note[i] <- if (mdl == "UNI_CONT_V30_corrected") {
    "corrected V30 Cox model (UNI_CONT_V30_corrected); UNI_CONT_V30_5 NOT used"
  } else "existing univariable Cox fit; not re-fitted"
}
stopifnot(nrow(s2_cox) == 6L,
          all(is.finite(as.matrix(s2_cox[c("HR","CI_low","CI_high","P")]))))
# Explicit guard: the uncorrected V30 model must never appear in Table S2
if ("UNI_CONT_V30_5" %in% s2_cox$Source_Model) {
  stop("Uncorrected UNI_CONT_V30_5 must not be used in Table S2")
}
# Accepted Table S2 printed V40 Q3 as 10.70 while the exact frozen-data value
# is 10.7375 (rounds to 10.74). Log the sole typeset-rounding difference;
# do NOT alter the frozen data or hardcode the printed number.
v40_q3 <- s2_desc$Q3[P$s2_continuous_vars == "V40"]
logmsg("Table S2 V40 exact Q3=", v40_q3,
       " (accepted typeset supplement prints 10.70; 0.04 printing/rounding difference)")

s2_out <- rbind(s2_desc, s2_cox)
s2_path <- file.path(D_TAB, "Table_S2_machine_readable.csv")
write.csv(s2_out, s2_path, row.names = FALSE, na = "")
logmsg("WROTE ", s2_path, " rows=", nrow(s2_out))

# ---- Table S8: drug x ILD_Grade cross-table (frozen data, 0-5 domain) --------
stopifnot(all(DF$ILD_Grade %in% P$main_ild_grade_legal))
stopifnot(nrow(DF) == P$expected_n,
          sum(DF$Group == 1) == P$expected_n_cdk,
          all(!is.na(DF$CDK_drug[DF$Group == 1])),
          all(DF$CDK_drug[DF$Group == 1] %in% P$main_drug_legal))

s8_cols <- c("CDK_drug_code", "CDK_drug_agent", "Total_patients")
for (g in P$main_ild_grade_legal) {
  s8_cols <- c(s8_cols, paste0("Grade", g, "_n"), paste0("Grade", g, "_pct"))
}
s8_cols <- c(s8_cols, "Any_grade_ILD_n", "Any_grade_ILD_pct",
             "Grade_ge2_ILD_n", "Grade_ge2_ILD_pct")
make_s8_row <- function(code, agent, sub) {
  n_tot <- nrow(sub)
  if (n_tot == 0L) stop("Empty Table S8 stratum for ", agent)
  gr <- table(factor(sub$ILD_Grade, levels = P$main_ild_grade_legal))
  row <- list(CDK_drug_code = code, CDK_drug_agent = agent, Total_patients = n_tot)
  for (g in P$main_ild_grade_legal) {
    cnt <- as.integer(gr[as.character(g)])
    row[[paste0("Grade", g, "_n")]] <- cnt
    row[[paste0("Grade", g, "_pct")]] <- 100 * cnt / n_tot
  }
  any_n <- sum(sub$ILD_Grade >= 1)
  ge2_n <- sum(sub$ILD_Grade >= 2)
  row$Any_grade_ILD_n <- as.integer(any_n)
  row$Any_grade_ILD_pct <- 100 * any_n / n_tot
  row$Grade_ge2_ILD_n <- as.integer(ge2_n)
  row$Grade_ge2_ILD_pct <- 100 * ge2_n / n_tot
  as.data.frame(row[s8_cols], check.names = FALSE, stringsAsFactors = FALSE)
}

cdk_df <- DF[DF$Group == 1, ]
s8_rows <- lapply(P$main_drug_legal, function(k) {
  make_s8_row(as.character(k), unname(P$cdk_drug_names[as.character(k)]),
              cdk_df[cdk_df$CDK_drug == k, ])
})
s8_rows[[length(s8_rows) + 1L]] <- make_s8_row("TOTAL", "Total CDK4/6i cohort", cdk_df)
s8_out <- do.call(rbind, s8_rows)
rownames(s8_out) <- NULL
stopifnot(nrow(s8_out) == 6L, identical(names(s8_out), s8_cols),
          "Grade5_n" %in% names(s8_out))
num_s8 <- s8_out[, setdiff(s8_cols, c("CDK_drug_code", "CDK_drug_agent"))]
stopifnot(all(is.finite(as.matrix(num_s8))))
s8_path <- file.path(D_TAB, "Table_S8_machine_readable.csv")
write.csv(s8_out, s8_path, row.names = FALSE)
logmsg("WROTE ", s8_path, " rows=", nrow(s8_out),
       " (5 agents + Total CDK4/6i cohort; Grade 5 column explicit)")

# ---- Independent QA against accepted Supplementary Table S8 (QA ONLY) --------
# Expected counts transcribed from accepted Supplementary Table S8 (page 9).
# Used exclusively to VERIFY the generated table; never used to construct it.
S8_EXPECTED <- rbind(
  "1"     = c(total = 50, g0 = 9,  g1 = 36, g2 = 1, g3 = 2, g4 = 2, g5 = 0, any = 41, ge2 = 5),
  "2"     = c(total = 1,  g0 = 1,  g1 = 0,  g2 = 0, g3 = 0, g4 = 0, g5 = 0, any = 0,  ge2 = 0),
  "3"     = c(total = 6,  g0 = 2,  g1 = 4,  g2 = 0, g3 = 0, g4 = 0, g5 = 0, any = 4,  ge2 = 0),
  "4"     = c(total = 5,  g0 = 3,  g1 = 2,  g2 = 0, g3 = 0, g4 = 0, g5 = 0, any = 2,  ge2 = 0),
  "5"     = c(total = 5,  g0 = 1,  g1 = 4,  g2 = 0, g3 = 0, g4 = 0, g5 = 0, any = 4,  ge2 = 0),
  "TOTAL" = c(total = 67, g0 = 16, g1 = 46, g2 = 1, g3 = 2, g4 = 2, g5 = 0, any = 51, ge2 = 5)
)
qa_lines <- c("=== Table S2 / Table S8 independent QA ===",
              paste("Table S2 rows:", nrow(s2_out),
                    "(9 descriptions + 6 scaled Cox; V30 source =",
                    s2_cox$Source_Model[s2_cox$Variable == "Ipsilateral lung V30 (%)"], ")"),
              paste("Table S2 V40 Q3 exact:", v40_q3,
                    "; accepted typeset 10.70 (documented 0.04 rounding difference)"))
for (i in seq_len(nrow(s8_out))) {
  code <- s8_out$CDK_drug_code[i]
  got <- c(total = s8_out$Total_patients[i],
           g0 = s8_out$Grade0_n[i], g1 = s8_out$Grade1_n[i],
           g2 = s8_out$Grade2_n[i], g3 = s8_out$Grade3_n[i],
           g4 = s8_out$Grade4_n[i], g5 = s8_out$Grade5_n[i],
           any = s8_out$Any_grade_ILD_n[i], ge2 = s8_out$Grade_ge2_ILD_n[i])
  exp <- S8_EXPECTED[code, ]
  if (!identical(unname(as.integer(got)), unname(as.integer(exp)))) {
    stop("Table S8 accepted-supplement QA mismatch for ", code,
         ": got [", paste(got, collapse = ","), "] expected [",
         paste(exp, collapse = ","), "]")
  }
  qa_lines <- c(qa_lines, paste0("S8 QA PASS ", code, " (",
                                 s8_out$CDK_drug_agent[i], "): ",
                                 paste(names(got), got, sep = "=", collapse = " ")))
}
# Cross-check S8_QA numeric keys accumulated in Formal_Numeric_Results.csv
tot <- s8_out[s8_out$CDK_drug_code == "TOTAL", ]
if (get_num("desc", "S8_QA", "CDK", "n_total") != tot$Total_patients ||
    get_num("desc", "S8_QA", "CDK", "n_any_grade") != tot$Any_grade_ILD_n ||
    get_num("desc", "S8_QA", "CDK", "n_grade_ge2") != tot$Grade_ge2_ILD_n) {
  stop("Table S8 QA result keys disagree with generated Table S8")
}
for (g in P$main_ild_grade_legal) {
  if (get_num("desc", "S8_QA", "CDK", paste0("n_grade", g)) !=
      tot[[paste0("Grade", g, "_n")]]) {
    stop("Table S8 QA Grade ", g, " result key disagrees with generated table")
  }
}
qa_lines <- c(qa_lines, "ALL TABLE S2 / S8 QA CHECKS PASS.")
writeLines(qa_lines, file.path(D_VAL, "supp_table_qa.txt"))
for (ln in qa_lines) logmsg(ln)
logmsg("13_supplementary_tables done.")

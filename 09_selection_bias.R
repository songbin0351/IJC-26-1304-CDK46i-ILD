# =============================================================================
# Stage 03 - 09_selection_bias.R (v2.1 hardened)
# Table S9 (298 included vs 228 excluded). Historical restored rule preserved:
# expected<5 -> Fisher exact, else Pearson chi-square WITHOUT Yates.
# Continuous variables: Wilcoxon rank-sum + SMD.
# v2.1 additions:
#   - explicit positive/negative code dictionaries for every binary variable;
#   - required S9 categorical fields must be COMPLETE: 00b_schema.R stops on
#     any NA and requires investigator review (no silent change of analytic
#     sample); defensive NA isolation below therefore never triggers on frozen
#     data, never defaults NA to 1, and unknown codes STOP;
#   - complete categorical frequencies, group percentages and SMD (tableone
#     convention, the same SMD definition used for Table 1);
#   - independent machine-readable Table S9 data file.
# Also recomputes S9 with smoking synchronised (in-memory derived) to prove
# aggregate invariance for smoking. Never modifies the original S9 workbook.
# =============================================================================
suppressPackageStartupMessages({library(readxl); library(tableone)})
logmsg("--- 09_selection_bias ---")

# ---- explicit coding dictionaries -------------------------------------------
# Sheet1 (298) uses numeric 0/1; Sheet2 (228) uses Chinese labels for four
# variables. Every accepted token is enumerated; nothing is inferred by
# "not in negative -> 1". The strict schema gate rejects any NA in a required
# S9 field before this module runs (investigator review required); the NA
# branches below are defensive only and never silently change the sample.
S9_BINARY_CODES <- list(
  smoking   = list(negative = c("0", "否"),         positive = c("1", "是")),
  chemo     = list(negative = c("0", "否"),         positive = c("1", "是")),
  endo      = list(negative = c("0", "否"),         positive = c("1", "是")),
  targetALN = list(negative = c("0", "不含腋窝"),   positive = c("1", "含腋窝")),
  fraction  = list(negative = c("0", "常规分割"),   positive = c("1", "大分割"))
)
# Multi-level variables: explicit legal domains; values kept as character codes.
S9_MULTI_CODES <- list(
  HER2    = c("0", "1", "2"),
  ER      = c("0", "1", "2"),
  Stage   = c("I", "II", "III"),
  LN      = c("0", "1", "2"),
  surgery = c("1", "2")
)
S9_CAT_LEVELS <- list(
  smoking = c("0","1"), HER2 = c("0","1","2"), ER = c("0","1","2"),
  Stage = c("I","II","III"), LN = c("0","1","2"), surgery = c("1","2"),
  chemo = c("0","1"), endo = c("0","1"), targetALN = c("0","1"),
  fraction = c("0","1")
)
S9_CAT_VARS <- c("smoking","HER2","ER","Stage","LN","surgery",
                 "chemo","endo","targetALN","fraction")
S9_CONT_VARS <- c("age","MLD","V5")

decode_s9_binary <- function(x, codes, label) {
  v <- trimws(as.character(x))
  if (length(intersect(codes$negative, codes$positive))) {
    stop("Overlapping positive/negative code sets for ", label)
  }
  out <- rep(NA_integer_, length(v))
  for (i in seq_along(v)) {
    if (is.na(v[i]) || !nzchar(v[i])) next        # NA handled separately
    if (v[i] %in% codes$negative) out[i] <- 0L
    else if (v[i] %in% codes$positive) out[i] <- 1L
    else stop("Unknown S9 binary code for ", label, ": [", v[i],
              "]; accepted negative=[", paste(codes$negative, collapse = ","),
              "], positive=[", paste(codes$positive, collapse = ","), "]")
  }
  n_na <- sum(is.na(out))
  if (n_na) logmsg("S9 NA handled separately (", label, "): ", n_na, " NA value(s)")
  out
}
decode_s9_multi <- function(x, legal, label) {
  v <- trimws(as.character(x))
  bad <- setdiff(unique(v[!is.na(v) & nzchar(v)]), legal)
  if (length(bad)) stop("Unknown S9 category code for ", label, ": ",
                        paste(bad, collapse = ","))
  v[!nzchar(v)] <- NA_character_
  n_na <- sum(is.na(v))
  if (n_na) logmsg("S9 NA handled separately (", label, "): ", n_na, " NA value(s)")
  v
}
decode_s9_numeric <- function(x, label) {
  v <- trimws(as.character(x))
  out <- suppressWarnings(as.numeric(v))
  bad <- which(!is.na(v) & nzchar(v) & (is.na(out) | !is.finite(out)))
  if (length(bad)) stop("Illegal numeric value in S9 ", label, ": ",
                        paste(unique(v[bad]), collapse = ","))
  out
}

# map sheets to common variables (Sheet1=298 included, Sheet2=228 excluded)
map_sheet <- function(s, sheet_label) {
  get <- function(j, lbl) {
    if (j > ncol(s)) stop("Missing column ", lbl, " in S9 ", sheet_label)
    s[[j]]
  }
  data.frame(
    age       = decode_s9_numeric(get(2, "age"), "age"),
    smoking   = decode_s9_binary(get(3, "smoking"), S9_BINARY_CODES$smoking,
                                 paste0(sheet_label, ":smoking")),
    HER2      = decode_s9_multi(get(4, "HER2"), S9_MULTI_CODES$HER2,
                                paste0(sheet_label, ":HER2")),
    ER        = decode_s9_multi(get(5, "ER"), S9_MULTI_CODES$ER,
                                paste0(sheet_label, ":ER")),
    Stage     = decode_s9_multi(get(6, "Stage"), S9_MULTI_CODES$Stage,
                                paste0(sheet_label, ":Stage")),
    LN        = decode_s9_multi(get(7, "LN"), S9_MULTI_CODES$LN,
                                paste0(sheet_label, ":LN")),
    surgery   = decode_s9_multi(get(8, "surgery"), S9_MULTI_CODES$surgery,
                                paste0(sheet_label, ":surgery")),
    chemo     = decode_s9_binary(get(9, "chemo"), S9_BINARY_CODES$chemo,
                                 paste0(sheet_label, ":chemo")),
    endo      = decode_s9_binary(get(10, "endo"), S9_BINARY_CODES$endo,
                                 paste0(sheet_label, ":endo")),
    targetALN = decode_s9_binary(get(11, "targetALN"), S9_BINARY_CODES$targetALN,
                                 paste0(sheet_label, ":targetALN")),
    fraction  = decode_s9_binary(get(12, "fraction"), S9_BINARY_CODES$fraction,
                                 paste0(sheet_label, ":fraction")),
    MLD       = decode_s9_numeric(get(13, "MLD"), "MLD"),
    V5        = decode_s9_numeric(get(14, "V5"), "V5"),
    stringsAsFactors = FALSE
  )
}

s1 <- map_sheet(S9$s1, "Sheet1_298")
s2 <- map_sheet(S9$s2, "Sheet2_228")
if (nrow(s1) != P$expected_n || nrow(s2) != P$expected_n_s9_excluded) {
  stop("Unexpected S9 row counts: S1=", nrow(s1), ", S2=", nrow(s2))
}
if (!setequal(as.character(S9$s1[[1]]), as.character(DF[["ID"]]))) {
  stop("S9 included IDs do not match main analysis IDs")
}
add_result("s9r","S9_N","N","S1", nrow(s1))
add_result("s9r","S9_N","N","S2", nrow(s2))

# unified test rule (PRESERVED: Fisher exact if any expected<5, else Pearson
# chi-square without Yates)
pval_rule <- function(a, b, label = "") {
  na_a <- sum(is.na(a)); na_b <- sum(is.na(b))
  if (na_a || na_b) {
    logmsg("S9 P-value excludes NA pairs for ", label, ": S1_NA=", na_a,
           ", S2_NA=", na_b)
  }
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  if (!length(a) || !length(b)) stop("No non-NA data for S9 variable ", label)
  ta <- table(factor(a)); tb <- table(factor(b))
  lv <- union(names(ta), names(tb))
  tab <- rbind(ta[lv], tb[lv]); tab[is.na(tab)] <- 0
  exp <- suppressWarnings(chisq.test(tab)$expected)
  if (any(exp < 5)) list(P=fisher.test(tab)$p.value, method="Fisher exact")
  else list(P=chisq.test(tab, correct=FALSE)$p.value, method="Pearson chi-square without Yates")
}
smd_cont <- function(a,b) abs(mean(a)-mean(b))/sqrt((var(a)+var(b))/2)

# ---- continuous: age, MLD, V5 ----------------------------------------------
s9_rows <- list()
for (v in S9_CONT_VARS) {
  a <- s1[[v]]; b <- s2[[v]]
  pv <- wilcox.test(a,b)$p.value
  smd <- smd_cont(a,b)
  add_result("s9r","S9_CONT",v,"median_S1", median(a))
  add_result("s9r","S9_CONT",v,"median_S2", median(b))
  add_result("s9r","S9_CONT",v,"q1_S1", unname(quantile(a,0.25)))
  add_result("s9r","S9_CONT",v,"q3_S1", unname(quantile(a,0.75)))
  add_result("s9r","S9_CONT",v,"q1_S2", unname(quantile(b,0.25)))
  add_result("s9r","S9_CONT",v,"q3_S2", unname(quantile(b,0.75)))
  add_result("s9r","S9_CONT",v,"P", pv)
  add_result("s9r","S9_CONT",v,"SMD", smd)
  s9_rows[[length(s9_rows)+1L]] <- data.frame(
    Section = "continuous", Variable = v, Level = "",
    Type = "continuous", N_298 = sum(!is.na(a)), Pct_298 = NA_real_,
    N_228 = sum(!is.na(b)), Pct_228 = NA_real_,
    Median_298 = median(a), Median_228 = median(b),
    P_value = pv, SMD = smd, Test_method = "Wilcoxon rank-sum",
    stringsAsFactors = FALSE)
}

# ---- categorical SMD (tableone convention, identical to Table 1 SMD) --------
s1_f <- s1[, S9_CAT_VARS, drop = FALSE]
s2_f <- s2[, S9_CAT_VARS, drop = FALSE]
for (v in S9_CAT_VARS) {
  lv <- S9_CAT_LEVELS[[v]]
  s1_f[[v]] <- factor(as.character(s1_f[[v]]), levels = lv)
  s2_f[[v]] <- factor(as.character(s2_f[[v]]), levels = lv)
}
s9_combined <- rbind(
  data.frame(cohort = "S1_298", s1_f, stringsAsFactors = FALSE),
  data.frame(cohort = "S2_228", s2_f, stringsAsFactors = FALSE))
tab_s9 <- CreateTableOne(vars = S9_CAT_VARS, strata = "cohort",
                         factorVars = S9_CAT_VARS, data = s9_combined, test = FALSE)
smd_mat <- ExtractSmd(tab_s9)
smd_cat <- if (is.matrix(smd_mat)) {
  setNames(as.numeric(smd_mat[, 1]), rownames(smd_mat))
} else {
  setNames(as.numeric(smd_mat), names(smd_mat))
}
if (!all(S9_CAT_VARS %in% names(smd_cat)) || any(!is.finite(smd_cat[S9_CAT_VARS]))) {
  stop("Categorical SMD computation failed or returned non-finite values")
}
for (v in S9_CAT_VARS) add_result("s9r","S9_CAT",v,"SMD", unname(smd_cat[v]))

# ---- categorical: frequencies, percentages, P, SMD --------------------------
for (v in S9_CAT_VARS) {
  a <- s1[[v]]; b <- s2[[v]]
  r <- pval_rule(a, b, v)
  add_result("s9r","S9_CAT",v,"P", r$P, note=r$method)
  lv <- S9_CAT_LEVELS[[v]]
  na_a <- sum(is.na(a)); na_b <- sum(is.na(b))
  n1 <- sum(!is.na(a)); n2 <- sum(!is.na(b))
  for (lvl in lv) {
    ca <- sum(a == lvl, na.rm = TRUE); cb <- sum(b == lvl, na.rm = TRUE)
    pa <- 100 * ca / n1; pb <- 100 * cb / n2
    add_result("s9r","S9_CAT_LEVEL",paste0(v,"_",lvl),"n_S1", ca, subset="level")
    add_result("s9r","S9_CAT_LEVEL",paste0(v,"_",lvl),"pct_S1", pa, subset="level")
    add_result("s9r","S9_CAT_LEVEL",paste0(v,"_",lvl),"n_S2", cb, subset="level")
    add_result("s9r","S9_CAT_LEVEL",paste0(v,"_",lvl),"pct_S2", pb, subset="level")
    s9_rows[[length(s9_rows)+1L]] <- data.frame(
      Section = "categorical_level", Variable = v, Level = lvl,
      Type = "categorical", N_298 = ca, Pct_298 = pa,
      N_228 = cb, Pct_228 = pb,
      Median_298 = NA_real_, Median_228 = NA_real_,
      P_value = NA_real_, SMD = NA_real_, Test_method = "",
      stringsAsFactors = FALSE)
  }
  if (na_a || na_b) {
    s9_rows[[length(s9_rows)+1L]] <- data.frame(
      Section = "categorical_missing", Variable = v, Level = "NA",
      Type = "categorical", N_298 = na_a, Pct_298 = 100 * na_a / length(a),
      N_228 = na_b, Pct_228 = 100 * na_b / length(b),
      Median_298 = NA_real_, Median_228 = NA_real_,
      P_value = NA_real_, SMD = NA_real_, Test_method = "excluded_from_test",
      stringsAsFactors = FALSE)
  }
  s9_rows[[length(s9_rows)+1L]] <- data.frame(
    Section = "categorical_summary", Variable = v, Level = "ALL",
    Type = "categorical", N_298 = n1, Pct_298 = 100,
    N_228 = n2, Pct_228 = 100,
    Median_298 = NA_real_, Median_228 = NA_real_,
    P_value = r$P, SMD = unname(smd_cat[v]), Test_method = r$method,
    stringsAsFactors = FALSE)
}

s9_df <- do.call(rbind, s9_rows)
s9_out <- file.path(D_TAB, "Table_S9_machine_readable.csv")
write.csv(s9_df, s9_out, row.names = FALSE)
logmsg("WROTE ", s9_out, " rows=", nrow(s9_df))
add_result("s9r","S9_OUTPUT","machine_readable","rows", nrow(s9_df))

# ---- smoking synchronisation invariance check -------------------------------
sm_s1_orig <- s1$smoking
s1_sync <- map_sheet(S9$s1_sync, "Sheet1_298_synced")
r_orig <- pval_rule(s1$smoking, s2$smoking, "smoking_original")
r_sync <- pval_rule(s1_sync$smoking, s2$smoking, "smoking_synced")
tab_o <- table(s1$smoking); tab_s <- table(s1_sync$smoking)
add_result("s9_sync","SMOKING","included","P_original", r_orig$P)
add_result("s9_sync","SMOKING","included","P_synced", r_sync$P)
add_result("s9_sync","SMOKING","included","freq_original", NA,
           note=paste(names(tab_o),tab_o,collapse=";"))
add_result("s9_sync","SMOKING","included","freq_synced", NA,
           note=paste(names(tab_s),tab_s,collapse=";"))
invariant <- isTRUE(all.equal(r_orig$P, r_sync$P)) && sum(sm_s1_orig==1)==sum(s1_sync$smoking==1)
add_result("s9_sync","SMOKING","included","aggregate_invariant", as.numeric(invariant),
           note=if(invariant) "TABLE_S9_SMOKING_AGGREGATE_INVARIANT" else "NOT_INVARIANT")
logmsg("S9 smoking aggregate invariant:", invariant,
       " P_orig=", r_orig$P, " P_sync=", r_sync$P)
logmsg("09_selection_bias done.")

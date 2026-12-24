# =============================================================================
# IJC-26-1304 - 00b_schema.R
# Strict input workbook schema gate. Runs BEFORE any data construction.
# Checks: sheet count/names, exact header text + column positions, variable
# domains, 298/228 row counts, research-ID uniqueness, main-vs-S9 ID linkage,
# column-54 CDK4/6i drug codes for all 67 exposed patients, and ILD_Grade 0-5.
# Any unknown column structure or illegal value STOPS the run immediately;
# no silent coercion or default mapping is permitted.
# S9 required categorical fields must be COMPLETE: any NA stops the run and
# requires investigator review; no silent change of the analytic sample.
# =============================================================================
suppressPackageStartupMessages({library(readxl)})
logmsg("--- 00b_schema ---")

norm_hdr <- function(x) gsub("\u00a0", " ", trimws(as.character(x)))

# Frozen verbatim headers (col 1..57 of 最终数据.xlsx Sheet1).
# Non-breaking space in col 47 is normalised to a single space.
MAIN_HEADERS <- c(
  "姓名", "设立ID", "age", "年龄分层（<40, 40-49, 50-64, ≥65岁）", "吸烟史",
  "绝经状态", "恶性肿瘤家族史赋值", "是否有糖尿病", "是否有高血压", "肺部疾病赋值",
  "HER2 :HER2阳性2/阴性/Low1", "ER赋值0,1<10%,2>10%", "PR赋值", "Ki67_Index",
  "分型①管型A②管型B（HER2阴性）③管型B(HER2阳性）④三阴性⑤HER2阳性型",
  "T", "N", "M", "Stage", "脉管内癌栓", "LN", "保乳1全切2",
  "0未处理1仅前哨活检2仅腋窝清扫3前哨+清扫", "是否清扫", "是否化疗", "内分泌治疗",
  "%", "放疗前中性粒", "%", "放疗前淋巴细胞", "%", "放疗中性粒(10^9)",
  "%", "放疗淋巴", "中性粒细胞/淋巴细胞百分比（NLR）前",
  "中性粒细胞/淋巴细胞百分比（NLR）中", "Target_Area", "常规分割 → 0大分割 → 1",
  "", "", "Time_to_Event", "Time_to_CDK", "MLD", "V5%, (median, [range])",
  "V10%, (median, [range])", "V20%, (median, [range])", "V30 %, (median, [range])",
  "V40%, (median, [range])", "靶区内高剂量体积（PTV，V107%和", "V110%",
  "PGTVtb，107", "V110", "Group",
  "CDK4/6抑制剂种类①阿贝西利片②瑞波西利片③达尔西利片④库莫西利⑤哌柏西利胶囊",
  "ILD_Grade", "发生时间", "放疗结束后至肺炎发生时间（月）没有肺炎的为NA"
)

S9_S1_HEADERS <- c(
  "设立ID", "age", "是否吸烟", "HER2 :HER2阳性2/阴性/Low1",
  "ER赋值0,1<10%,2>10%", "Stage", "LN", "保乳1全切2", "是否化疗", "内分泌治疗",
  "放疗靶区", "常规分割 → 0大分割 → 1", "MLD", "V5%, (median, [range])",
  "Group", "CDK4/6抑制剂种类①阿贝西利片②瑞波西利片③达尔西利片④库莫西利⑤哌柏西利胶囊",
  "ILD_Grade", "发生时间", "放疗结束后至肺炎发生时间（月）没有肺炎的为NA"
)

S9_S2_HEADERS <- c(
  "患者编号", "年龄(岁)", "是否吸烟", "HER2状态", "ER状态", "临床分期",
  "淋巴结", "手术方式", "化疗", "内分泌治疗", "放疗靶区", "分割方式",
  "全肺平均剂量(cGy)", "肺V5(%)"
)

# Column-position contract used by downstream modules (1-based)
MAIN_POS_MAP <- c(
  ID = 2, age = 3, Smoking = 5, Diabetes = 8, Hypertension = 9,
  PulmonaryDisease = 10, HER2 = 11, ER = 12, PR = 13, Ki67 = 14,
  Stage = 19, LN_Burden = 21, Surgery = 22, Axillary_Type4 = 23,
  AxillaryDissection = 24, Chemotherapy = 25, EndocrineTherapy = 26,
  Target_Area = 37, Fractionation = 38, Time_to_Event = 41, Time_to_CDK = 42,
  MLD = 43, V5 = 44, V10 = 45, V20 = 46, V30 = 47, V40 = 48,
  Group = 53, CDK_drug = 54, ILD_Grade = 55
)

assert_header <- function(path, sheet, expected, label) {
  hdr <- tryCatch(as.character(unlist(read_excel(path, sheet = sheet,
                                                 col_names = FALSE, n_max = 1))),
                  error = function(e) stop("Cannot read header of ", label, ": ",
                                           conditionMessage(e)))
  got <- norm_hdr(hdr)
  if (length(got) != length(expected)) {
    stop("Header column count mismatch in ", label, ": expected ", length(expected),
         ", got ", length(got))
  }
  diff <- which(got != expected)
  if (length(diff)) {
    stop("Unknown column structure in ", label, " at position(s) ",
         paste(diff, collapse = ","), ": expected [",
         paste(expected[diff], collapse = " | "), "], got [",
         paste(got[diff], collapse = " | "), "]")
  }
  logmsg("Header OK: ", label, " (", length(got), " columns)")
  invisible(TRUE)
}

assert_sheets <- function(path, label) {
  sh <- readxl::excel_sheets(path)
  if (length(sh) != length(P$expected_sheets) || !identical(sh, P$expected_sheets)) {
    stop("Unexpected sheet structure in ", label, ": expected [",
         paste(P$expected_sheets, collapse = ","), "], got [",
         paste(sh, collapse = ","), "]")
  }
  logmsg("Sheets OK: ", label, " = [", paste(sh, collapse = ","), "]")
  invisible(TRUE)
}

strict_code <- function(x, legal, label) {
  v <- trimws(as.character(x))
  out <- rep(NA_character_, length(v))
  na_codes <- is.na(v) | !nzchar(v) | toupper(v) == "NA"
  bad <- setdiff(unique(v[!na_codes]), legal)
  if (length(bad)) stop("Illegal value(s) in ", label, ": ", paste(bad, collapse = ","))
  out[!na_codes] <- v[!na_codes]
  out
}

strict_num <- function(x, label, allow_na = FALSE) {
  v <- trimws(as.character(x))
  na_codes <- is.na(v) | !nzchar(v) | toupper(v) == "NA"
  if (any(na_codes) && !allow_na) stop("Unexpected missing value in ", label)
  out <- suppressWarnings(as.numeric(v))
  if (any(!is.na(out) & !is.finite(out))) stop("Non-finite numeric value in ", label)
  if (any(!na_codes & is.na(out))) stop("Non-numeric value in ", label, ": ",
                                        paste(unique(v[!na_codes & is.na(out)]), collapse = ","))
  out
}

# ---- 1. sheets & exact headers ---------------------------------------------
assert_sheets(INPUT_MAIN, "最终数据.xlsx")
assert_sheets(INPUT_S9, "数据和228.xlsx")
assert_header(INPUT_MAIN, "Sheet1", MAIN_HEADERS, "最终数据.xlsx[Sheet1]")
assert_header(INPUT_S9, "Sheet1", S9_S1_HEADERS, "数据和228.xlsx[Sheet1]")
assert_header(INPUT_S9, "Sheet2", S9_S2_HEADERS, "数据和228.xlsx[Sheet2]")

m_raw <- as.data.frame(read_excel(INPUT_MAIN, sheet = 1, col_names = TRUE),
                       check.names = FALSE)
s1_raw <- as.data.frame(read_excel(INPUT_S9, sheet = 1, col_names = TRUE),
                        check.names = FALSE)
s2_raw <- as.data.frame(read_excel(INPUT_S9, sheet = 2, col_names = TRUE),
                        check.names = FALSE)

if (nrow(m_raw) != P$expected_n) stop("最终数据.xlsx[Sheet1] rows != ", P$expected_n)
if (nrow(s1_raw) != P$expected_n) stop("数据和228.xlsx[Sheet1] rows != ", P$expected_n)
if (nrow(s2_raw) != P$expected_n_s9_excluded) {
  stop("数据和228.xlsx[Sheet2] rows != ", P$expected_n_s9_excluded)
}
add_result("schema", "SHEETS", "main", "count", length(P$expected_sheets))
add_result("schema", "SHEETS", "s9", "count", length(P$expected_sheets))
add_result("schema", "ROWS", "main", "N", nrow(m_raw))
add_result("schema", "ROWS", "s9_included", "N", nrow(s1_raw))
add_result("schema", "ROWS", "s9_excluded", "N", nrow(s2_raw))
logmsg("Rows OK: main=", nrow(m_raw), ", s9_included=", nrow(s1_raw),
       ", s9_excluded=", nrow(s2_raw))

# ---- 2. research-ID uniqueness and main/S9 inclusion linkage ---------------
id_main <- trimws(as.character(m_raw[[MAIN_POS_MAP[["ID"]]]]))
id_s1 <- trimws(as.character(s1_raw[[1]]))
id_s2 <- trimws(as.character(s2_raw[[1]]))
if (any(is.na(id_main)) || any(!nzchar(id_main)) || anyDuplicated(id_main)) {
  stop("Research IDs in 最终数据.xlsx[Sheet1] are missing or not unique")
}
if (any(is.na(id_s1)) || any(!nzchar(id_s1)) || anyDuplicated(id_s1)) {
  stop("Research IDs in 数据和228.xlsx[Sheet1] are missing or not unique")
}
if (any(is.na(id_s2)) || any(!nzchar(id_s2)) || anyDuplicated(id_s2)) {
  stop("Patient numbers in 数据和228.xlsx[Sheet2] are missing or not unique")
}
if (!setequal(id_main, id_s1)) {
  stop("Main cohort IDs and S9 included-cohort IDs are not identical")
}
if (length(intersect(id_main, id_s2)) > 0L) {
  stop("Unexpected ID overlap between included and excluded S9 sheets")
}
if (!all(grepl("^PT-[0-9]{3}$", id_s2))) {
  stop("Unexpected patient-number format in 数据和228.xlsx[Sheet2]")
}
add_result("schema", "IDS", "main", "unique", as.numeric(!anyDuplicated(id_main)))
add_result("schema", "IDS", "s9_included", "unique", as.numeric(!anyDuplicated(id_s1)))
add_result("schema", "IDS", "s9_excluded", "unique", as.numeric(!anyDuplicated(id_s2)))
add_result("schema", "IDS", "main_vs_s9_included", "set_equal",
           as.numeric(setequal(id_main, id_s1)))
logmsg("IDs OK: 298 main == 298 S9 included (setequal), 228 excluded unique.")

# ---- 3. AxillaryDissection domain: col24 (0/1) used, col23 (0/1/2/3) logged --
ax_type <- strict_num(m_raw[[MAIN_POS_MAP[["Axillary_Type4"]]]],
                      "col23 axillary surgery type 0/1/2/3")
ax_diss <- strict_num(m_raw[[MAIN_POS_MAP[["AxillaryDissection"]]]],
                      "col24 是否清扫")
if (!all(ax_type %in% c(0, 1, 2, 3))) stop("Illegal code in col23 axillary surgery type")
if (!all(ax_diss %in% P$main_axillary_legal)) {
  stop("Illegal code in col24 是否清扫 (AxillaryDissection): expected only 0/1; got ",
       paste(sort(unique(ax_diss[!(ax_diss %in% P$main_axillary_legal)])), collapse = ","))
}
if (!identical((ax_type == 0), (ax_diss == 0))) {
  stop("Inconsistent col23/col24 axillary coding")
}
for (k in 0:3) {
  add_result("schema", "AXILLARY_TYPE4_COL23", "all", paste0("n_code", k),
             sum(ax_type == k))
}
for (k in 0:1) {
  add_result("schema", "AXILLARY_DISSECTION_COL24", "all", paste0("n_code", k),
             sum(ax_diss == k))
}
logmsg("AxillaryDissection (col24 是否清扫) domain OK: 0=", sum(ax_diss == 0),
       ", 1=", sum(ax_diss == 1), " (no 2 or 3; strict 0/1 assertion).")
logmsg("Col23 (0未处理/1仅前哨活检/2仅腋窝清扫/3前哨+清扫, NOT used for AxillaryDissection): ",
       paste(sapply(0:3, function(k) paste0(k, "=", sum(ax_type == k))), collapse = ", "))

# ---- 4. col54 CDK4/6 inhibitor drug codes -----------------------------------
grp_raw <- strict_num(m_raw[[MAIN_POS_MAP[["Group"]]]], "Group")
if (!all(grp_raw %in% c(0, 1))) stop("Illegal Group code in 最终数据.xlsx[Sheet1]")
drug_raw <- trimws(as.character(m_raw[[MAIN_POS_MAP[["CDK_drug"]]]]))
drug_na <- is.na(drug_raw) | !nzchar(drug_raw) | toupper(drug_raw) == "NA"
drug_codes <- rep(NA_integer_, length(drug_raw))
legal_drug_txt <- as.character(P$main_drug_legal)
if (any(!drug_na)) {
  bad <- setdiff(unique(drug_raw[!drug_na]), legal_drug_txt)
  if (length(bad)) {
    stop("Illegal CDK4/6i drug code(s) in col 54: ", paste(bad, collapse = ","))
  }
  drug_codes[!drug_na] <- as.integer(drug_raw[!drug_na])
}
exposed <- which(grp_raw == 1)
controls <- which(grp_raw == 0)
if (length(exposed) != P$expected_n_cdk || length(controls) != P$expected_n_control) {
  stop("Unexpected Group counts: control=", length(controls),
       ", CDK=", length(exposed))
}
if (any(is.na(drug_codes[exposed]))) {
  stop("Exposed patient(s) without a valid col54 drug code: ",
       sum(is.na(drug_codes[exposed])))
}
if (!all(is.na(drug_codes[controls]))) {
  stop("Control patient(s) with a non-empty col54 drug code")
}
for (k in P$main_drug_legal) {
  add_result("schema", "CDK_DRUG_COL54", "CDK", paste0("n_code", k),
             sum(drug_codes[exposed] == k))
}
add_result("schema", "CDK_DRUG_COL54", "CDK", "n_valid", sum(!is.na(drug_codes[exposed])))
add_result("schema", "CDK_DRUG_COL54", "Control", "n_valid", sum(!is.na(drug_codes[controls])))
logmsg("col54 drug codes OK: ", sum(!is.na(drug_codes[exposed])), "/",
       length(exposed), " exposed patients with valid codes 1-5; all controls blank/NA.")

# ---- 4b. ILD_Grade domain (CTCAE 0-5; Grade 5 = 0 in frozen data) -----------
ild_grade <- strict_num(m_raw[[MAIN_POS_MAP[["ILD_Grade"]]]], "ILD_Grade (col55)")
if (!all(ild_grade %in% P$main_ild_grade_legal)) {
  stop("Illegal ILD_Grade code(s) in col55: expected 0-5; got ",
       paste(sort(unique(ild_grade[!(ild_grade %in% P$main_ild_grade_legal)])),
             collapse = ","))
}
for (g in P$main_ild_grade_legal) {
  add_result("schema", "ILD_GRADE_COL55", "main", paste0("n_grade", g),
             sum(ild_grade == g))
}
logmsg("ILD_Grade domain OK (0-5): ",
       paste(sapply(P$main_ild_grade_legal, function(g)
         paste0(g, "=", sum(ild_grade == g))), collapse = ", "))

# ---- 5. S9 categorical value domains (unknown codes stop) -------------------
S9_S1_CAT_POS <- list(
  smoking = 3L, HER2 = 4L, ER = 5L, Stage = 6L, LN = 7L,
  surgery = 8L, chemo = 9L, endo = 10L, targetALN = 11L, fraction = 12L
)
S9_S2_CAT_POS <- list(
  smoking = 3L, HER2 = 4L, ER = 5L, Stage = 6L, LN = 7L,
  surgery = 8L, chemo = 9L, endo = 10L, targetALN = 11L, fraction = 12L
)
S9_LEGAL <- list(
  smoking = c("0", "1", "否", "是"),
  HER2 = c("0", "1", "2"), ER = c("0", "1", "2"),
  Stage = c("I", "II", "III"), LN = c("0", "1", "2"),
  surgery = c("1", "2"),
  chemo = c("0", "1", "否", "是"), endo = c("0", "1", "否", "是"),
  targetALN = c("0", "1", "不含腋窝", "含腋窝"),
  fraction = c("0", "1", "常规分割", "大分割")
)
for (v in names(S9_S1_CAT_POS)) {
  x1 <- strict_code(s1_raw[[S9_S1_CAT_POS[[v]]]], S9_LEGAL[[v]],
                    paste0("S9 Sheet1 ", v))
  x2 <- strict_code(s2_raw[[S9_S2_CAT_POS[[v]]]], S9_LEGAL[[v]],
                    paste0("S9 Sheet2 ", v))
  if (any(is.na(x1)) || any(is.na(x2))) {
    stop("NA detected in S9 required categorical variable ", v,
         "; required fields must be complete. Investigator review required; ",
         "do not change the analytic sample silently")
  }
}
strict_num(s1_raw[[2]], "S9 Sheet1 age")
strict_num(s1_raw[[13]], "S9 Sheet1 MLD")
strict_num(s1_raw[[14]], "S9 Sheet1 V5")
strict_num(s2_raw[[2]], "S9 Sheet2 age")
strict_num(s2_raw[[13]], "S9 Sheet2 MLD")
strict_num(s2_raw[[14]], "S9 Sheet2 V5")
add_result("schema", "S9_DOMAINS", "all", "unknown_codes", 0L)
logmsg("S9 categorical and continuous domains OK; no unknown codes or NA.")
logmsg("00b_schema PASSED: all structural, domain and ID checks OK.")

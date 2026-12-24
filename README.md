# Statistical analysis code — IJC-26-1304 (GitHub Public Release v2.1.1)

**Manuscript:** *Association Between Sequential CDK4/6 Inhibitors After Radiotherapy and Interstitial Lung Disease in Early-Stage Breast Cancer: A Single-Center Retrospective Cohort Study*
**Manuscript ID:** IJC-26-1304 · **Journal:** *International Journal of Cancer* (IJC)

This repository contains R source code for the core statistical analyses reported in the
accepted manuscript. It contains **no patient-level data, derived datasets, logs, results,
or typeset manuscript tables/figures**. Original patient-level workbooks are controlled-access
clinical data and **will not be published with this code**; they are available from the
corresponding author on reasonable request subject to institutional ethics approval.

v2.1.1 is the final supplementary-table closure of the verified v2.1 release. It adds
machine-readable outputs for Accepted Supplementary Tables S2 and S8, corrects the
Table/Figure-to-code correspondence, and aligns the documentation on S9 missing values.
**No statistical model formula, covariate set, endpoint/time definition, PS-ATO 16
covariates, WeightIt estimand, Efron ties, pre-specified sensitivity-analysis scheme, or
any accepted estimate was changed.** All 1,825 shared formal numeric keys remain identical
to the frozen Stage03 results, and all 1,959 shared keys remain identical to v2.1.

---

## 1. Files

| File | Purpose |
|---|---|
| `00_config.R` | Env-var input/output paths, UTF-8 path support, fail-fast package check, fixed parameters, result accumulator |
| `00b_schema.R` | Strict workbook schema gate: sheet names/count, exact headers & positions, domains (incl. `ILD_Grade` 0–5), 298/228 rows, unique IDs, main↔S9 ID linkage, col-54 drug codes; S9 required fields must be complete |
| `01_build_data.R` | Reads `最终数据.xlsx` Sheet1 by fixed columns; domain validation; derives frozen analysis variables |
| `02_data_correction.R` | Single pre-specified V30 data-entry correction; in-memory S9 smoking-linkage check |
| `03_descriptive.R` | Cohort/event counts, Table 2 statistics, Table 1 matrices, continuous descriptives (incl. S2 descriptions from `DF_CORR`), S8 drug distribution and S8 QA counts |
| `04_cox_models.R` | Univariable Cox, primary Model 12 (+ robust-SE variant), dosimetric models, stage/LN alternatives, extended model; `SE_robust` only for true robust fits |
| `05_diagnostics.R` | PH test (`cox.zph`, km), VIF (Table S3), Cramér's V, Spearman dose correlations (Figure S2) |
| `06_overlap_weighting.R` | PS-ATO (16 covariates, `WeightIt::weightit`, `estimand="ATO"`), balance diagnostics, OW Cox models (`OW_MULTI` for Table S6) |
| `07_sensitivity.R` | Eleven pre-specified sensitivity/robustness analyses (Table S7) |
| `08_survival.R` | Kaplan–Meier, log-rank, fixed-time 365/730 d cumulative incidence, at-risk counts |
| `09_selection_bias.R` | Table S9 (298 vs 228): explicit code dictionaries, unknown-code stop, full categorical counts/percentages/SMD, machine-readable S9 export |
| `12_validation.R` | Integrity checks, `sessionInfo()`, package versions, PS weights, unrounded numeric export |
| `13_supplementary_tables.R` | **New in v2.1.1.** Assembles `Table_S2_machine_readable.csv` and `Table_S8_machine_readable.csv` from already-computed results / frozen data (NO model refit) and runs independent QA against the accepted supplement |
| `run_all.R` | **Single execution entry point** (sources `00`–`09`, writes results, runs `13`, then `12`) |
| `Table_Figure_Correspondence.csv` | Mapping of all manuscript Tables 1–3, S1–S9 and Figures 1–3, S1–S2 to code outputs |
| `.gitignore` | Excludes data, derived datasets, logs and results |

Formatted manuscript tables/figures (`10_tables.R`, `11_figures.R`) are not part of this
minimal reproducibility release; the code exports machine-readable statistics from which
they were produced. **It does not promise to generate all typeset submission tables/figures.**

---

## 2. Software environment (actually executed)

- Manuscript Methods record **R 4.4.3**.
- Final v2.1.1 verification was executed in a clean session with
  **`R version 4.6.0 (2026-04-24 ucrt)`**, `x86_64-w64-mingw32/x64`, `Rscript --vanilla`.
- Package versions recorded in `04_Validation/package_versions.csv` and
  `04_Validation/session_info.txt`: `survival` 3.8.6, `WeightIt` 2.2.0, `tableone` 0.13.2,
  `survey` 4.5, `cobalt` 5.1.0, `broom` 1.0.13, `tidycmprsk` 1.1.2, `cmprsk` 2.2.12,
  `readxl` 1.5.0, `car` 3.1.5, `vcd` 1.4.14, `dplyr` 1.2.1, `jsonlite` 2.0.0.

Packages are checked with `requireNamespace()` in `00_config.R`; **any missing dependency
stops immediately with an error** (no warning-only continuation). No package is installed
automatically.

---

## 3. Input data (controlled access — not included)

| Input | File | Sheets | Content |
|---|---|---|---|
| Main analysis | `最终数据.xlsx` | `Sheet1` (298 rows; 57 columns) | Baseline, dosimetry, group, ILD grade, follow-up |
| Selection-bias comparison | `数据和228.xlsx` | `Sheet1` (298 included), `Sheet2` (228 excluded) | Variables compared in Table S9 |

`00b_schema.R` enforces the exact 3-sheet structure (`Sheet1`, `Sheet2`, `Sheet3`), exact
verbatim column headers at their frozen positions, legal value domains, row counts,
uniqueness of `设立ID`/`患者编号`, set-equality of the 298 main-cohort IDs and the 298 S9
included-cohort IDs, full drug-code validity for all 67 exposed patients, and `ILD_Grade`
in 0–5. Any unknown column structure or illegal value **stops the run**; no silent
coercion or default mapping. **Required S9 categorical/continuous fields must be complete:**
any missing value stops the run and requires investigator review; the analytic sample is
never silently changed.

---

## 4. Variable definitions, v2.1 fixes and v2.1.1 closure

- **Group/exposure:** `Group` 0 = control (231), 1 = CDK4/6i (67); `G` is the 0/1 exposure indicator.
- **Outcome and ILD grade:** `ILD_Grade` legal domain is CTCAE **0–5** (Grade 5 = 0 patients
  in the frozen data). `Event = 1` if `ILD_Grade >= 1` (138 events); `Event_G2 = 1` if
  `ILD_Grade >= 2` (7 events); `Event_G3 = 1` if `ILD_Grade >= 3`. These endpoint
  definitions are unchanged. Time scale `Time_to_Event`.
- **AxillaryDissection:** formal variable is column 24 `是否清扫` (**0 = No, 20 patients;
  1 = Yes, 278 patients**). Strict `c(0,1)` domain assertion in `00b_schema.R` and
  `01_build_data.R`. Column 23 (`0未处理 / 1仅前哨活检 / 2仅腋窝清扫 / 3前哨+清扫`, counts
  20 / 170 / 70 / 38) is a **different** 4-level axillary surgery field and is **not** used
  for `AxillaryDissection_f`, `AxDis`, the 16-covariate PS model, or univariable Cox `AxDis`.
  No 2/3 value exists in the formal variable and no default-to-No recoding is performed.
- **CDK4/6i drug codes (column 54):** header enumerates ①–⑤; legal codes are `1`–`5`,
  mapped to `1 = Abemaciclib`, `2 = Ribociclib`, `3 = Dalpiciclib`, `4 = Culmerciclib`,
  `5 = Palbociclib`. All 67 exposed patients have a valid code (1:50, 2:1, 3:6, 4:5, 5:5);
  all 231 controls are blank/`NA`. Parsed strictly; any other token stops the run.
- **Positive lymph node burden:** `LN_Burden` 0 = 0 positive LNs, 1 = 1–3, 2 = ≥4;
  `LN_Burden_bi`/`LN4` compares ≥4 vs 0–3.
- **V30 correction:** **one pre-specified data-entry anomaly (`76.97` → `16.97`) was
  corrected by the investigators after checking the original TPS/DVH source
  (`INVESTIGATOR_VERIFIED_SOURCE_DVH`). The public code does NOT read TPS/DVH files;** it
  matches solely the raw anomalous V30 value, asserts exactly one row matches, and verifies
  only the V30 column changes and DVH monotonicity is restored. All Table S2 descriptions
  and the scaled V30 Cox estimate use the corrected `DF_CORR`.
- **Primary Cox model (Model 12):** `Surv(Time_to_Event, Event) ~ G + Smok + Pulm + A50 + LN4 + Surg + ALN + MLDhi`,
  `ties = "efron"`; a separate `robust=TRUE` fit is produced for robust-variance sensitivity.
- **Grade≥2 Cox (sensitivity analysis 8):** `Surv(Time_to_Event, Event_G2) ~ G + A50 + MLDhi`
  is a **cause-specific analysis of time to first Grade≥2 ILD event** (competing/deferring
  non-Grade≥2 outcomes by censoring at their observed time). It is **not equivalent to the
  cumulative risk of Grade≥2 ILD over complete follow-up** and must not be interpreted as
  such. The time scale, covariate set and Efron ties of the accepted analysis are unchanged.
- **PS-ATO:** logistic regression with the 16 frozen baseline covariates,
  `WeightIt::weightit(method="ps", link="logit", estimand="ATO")`; weighted Cox models use
  robust variance and Efron ties.
- **Cox SE fields:** `SE_robust` is emitted **only** when the fitted `coxph` object
  actually contains a robust sandwich variance (`fit$naive.var` non-NULL). Ordinary Cox fits
  retain coefficient, HR, 95% CI, P, and conventional SE (`SE`, `SE_naive`) without a
  mislabelled `SE_robust` entry. No model estimate was changed.
- **Table S9 coding:** every binary variable has explicit `negative` and `positive` token
  sets (e.g. `smoking`: `0`/`否` vs `1`/`是`; `targetALN`: `0`/`不含腋窝` vs `1`/`含腋窝`;
  `fraction`: `0`/`常规分割` vs `1`/`大分割`). Multi-level variables have explicit legal
  domains. **Required S9 categorical fields must be complete:** `00b_schema.R` stops
  immediately on any NA and requires investigator review; no silent sample change and no
  NA-to-1 default. Unknown codes also stop immediately. The accepted P-value rule is
  preserved: Fisher exact if any expected count <5, otherwise Pearson chi-square without
  Yates; continuous variables use Wilcoxon rank-sum with SMD. Categorical outputs include
  per-level counts, percentages and overall SMD (tableone convention, matching Table 1
  SMD), exported to `03_Tables/Table_S9_machine_readable.csv`.
- **Survival summaries:** Kaplan–Meier/log-rank (`survival`) and fixed-time cumulative
  incidence at 365/730 days (`tidycmprsk::cuminc`).
- **v2.1.1 Table S2 machine-readable output (`03_Tables/Table_S2_machine_readable.csv`):**
  9 continuous descriptions (Age, Ki-67, Time_to_Event, MLD, V5, V10, V20, V30, V40;
  Median, Q1, Q3, Mean, SD, Minimum, Maximum; N=298, V30 from `DF_CORR` corrected 16.97)
  plus 6 scaled univariable Cox results (MLD per 100 cGy; V5/V10/V20/V30/V40 per 5
  percentage points; HR, 95% CI, P). V30 Cox comes strictly from the existing
  `UNI_CONT_V30_corrected` model, never `UNI_CONT_V30_5`; no model is re-fitted.
- **v2.1.1 Table S8 machine-readable output (`03_Tables/Table_S8_machine_readable.csv`):**
  CDK4/6i drug × ILD_Grade (0–5) cross-table with total patients, Grade 0–5 counts and
  percentages (Grade 5 explicitly output even when 0), Any-grade ILD and Grade≥2 ILD
  counts/percentages for all 5 agents and the Total CDK4/6i cohort. Independent QA
  assertions in `13_supplementary_tables.R` verify every drug-stratum and CTCAE count
  against the accepted Supplementary Table S8; no table cell is hardcoded.

---

## 5. How to run

1. Install R and the packages listed in Section 2.
2. Place the two workbooks in a local controlled folder (default `<working directory>/data`),
   or set `IJC_DATA_DIR` / `IJC_INPUT_MAIN` / `IJC_INPUT_S9`.
3. Choose an empty output directory and run from the repository root:

```bash
export IJC_DATA_DIR=/path/to/private/data
export STAGE03_RUN_DIR=/path/to/isolated_output_run
Rscript --vanilla run_all.R
```

`STAGE03_RUN_DIR` is mandatory; `STAGE03_CODE_DIR` defaults to the current working directory.

**Windows PowerShell example:**

```powershell
$env:IJC_DATA_DIR = "C:\path\to\private\data"
$env:STAGE03_RUN_DIR = "C:\path\to\isolated_output_run"
Rscript --vanilla .\run_all.R
```

### Outputs (all under `$STAGE03_RUN_DIR`)

| Folder | Files |
|---|---|
| `01_Data/` | `analysis_df.rds`, `analysis_df.csv`, `analysis_df_corrected.rds`, `s9_sync.rds` |
| `02_Results/` | `Formal_Numeric_Results.csv`, `cox_model_objects.rds`, `ps_model_objects.rds`, `survival_objects.rds` |
| `03_Tables/` | `Table1_overall_matrix.csv`, `Table1_unweighted_matrix.csv`, `SMD_unweighted.csv`, `SMD_weighted.csv`, **`Table_S2_machine_readable.csv`**, **`Table_S8_machine_readable.csv`**, **`Table_S9_machine_readable.csv`** |
| `04_Validation/` | `execution_log.txt`, `validation_summary.json`, `unrounded_numeric.csv`, `package_versions.csv`, `session_info.txt`, `ps_weights_by_id.csv`, `supp_table_qa.txt` |

Derived patient-level files in `01_Data/` and `04_Validation/ps_weights_by_id.csv` contain
research IDs and must remain in the local controlled environment; they are excluded by
`.gitignore` and are not committed.

---

## 6. Manuscript Table/Figure correspondence

See `Table_Figure_Correspondence.csv` for the full item-by-item mapping. Summary:

| Manuscript item | Producing code / output |
|---|---|
| Table 1 | `03_descriptive.R` (`Table1_*_matrix.csv`), `06_overlap_weighting.R` (`SMD_*.csv`) |
| Table 2 | `03_descriptive.R` + `08_survival.R` (`desc|T2`, `table2|*`) |
| Table 3 | `04_cox_models.R` (`cox_models|UNI_*`, `cox_models|PRIMARY`); overlap-weighted analyses are in Tables S6–S7, not Table 3 |
| Table S1 | `06_overlap_weighting.R` (`ps_ato|WEIGHT_DIAG`, `SMD_weighted.csv`) |
| Table S2 | `03_descriptive.R` (`desc|S2_DESC`), `04_cox_models.R` (`UNI_CONT_*`, V30 corrected), `13_supplementary_tables.R` (`Table_S2_machine_readable.csv`) |
| Table S3 | `05_diagnostics.R` (`cox_models|VIF`) |
| Table S4 | `04_cox_models.R` (`DOSE_MLDhi`, `DOSE_V5hi`, `DOSE_V20hi`, incl. AIC and C-index) |
| Table S5 | `04_cox_models.R` (`PRIMARY`, `EXTENDED`, `STAGE_A`, `STAGE_B`) |
| Table S6 | `04_cox_models.R` (`PRIMARY_ROBUST`), `06_overlap_weighting.R` (`OW_MULTI`) |
| Table S7 | `07_sensitivity.R` (`s7|S7_1..S7_11`) |
| Table S8 | `03_descriptive.R` + `13_supplementary_tables.R` (`desc|S8`, `desc|S8_QA`, `Table_S8_machine_readable.csv`) |
| Table S9 | `09_selection_bias.R` (`s9r|*`, `Table_S9_machine_readable.csv`) |
| Figure 1 | Investigator-provided flow counts (historical caption; not derived from the 298-case workbook) |
| Figure 2 | `08_survival.R` (KM, log-rank, `survival|FIG2_RISK`, `table2|CIF_TIDY`) |
| Figure 3 | `04_cox_models.R` (`PRIMARY` HR/CI) |
| Figure S1 | `06_overlap_weighting.R` (`cobalt` balance, `ps_ato|COBAL_BALANCE`) |
| Figure S2 | `05_diagnostics.R` (`v30_tables9|SPEARMAN_AFTER`, after V30 correction) |

---

## 7. Data protection and privacy

- No patient names, medical-record numbers, contact details, or clinical dates are included.
  Only research IDs are used internally for one-to-one linkage.
- V30 correction is matched by the raw anomalous value with a unique-match assertion; no
  ID is printed or logged.
- **Original patient-level data are not released with this code.**
- No absolute path, account, token, or user-specific setting is stored in the code.

## 8. Data availability and license

Individual-level patient data are protected by institutional regulations and cannot be
publicly deposited. De-identified datasets and further supporting information are available
from the primary corresponding author, Dr. Bin Song (songbin@sxbqeh.com.cn), upon reasonable
request and subject to institutional ethics approval. Please cite IJC-26-1304 once published.

**Software license:** no license is selected in this public release. The software license
is to be decided by the corresponding author; no LICENSE file is included here.

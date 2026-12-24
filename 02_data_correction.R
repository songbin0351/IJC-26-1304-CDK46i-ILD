# =============================================================================
# Stage 03 - 02_data_correction.R
# The ONLY derived-data correction entry point: V30 76.97 -> 16.97.
# Matching is by the raw anomalous V30 value alone (no patient identifier used);
# the value must match exactly one row (asserted below).
# Registered evidence class: INVESTIGATOR_VERIFIED_SOURCE_DVH
# (investigator checked the original TPS/DVH; code did NOT read a TPS file).
# Also builds the in-memory S9 smoking-synchronised derived version for the
# aggregate-invariance QA. Original S9 workbook is never modified.
# =============================================================================
suppressPackageStartupMessages({library(readxl)})

# ---- V30 single correction entry --------------------------------------------
apply_v30_correction <- function(d) {
  stopifnot("V30" %in% names(d))
  hits <- which(abs(d$V30 - P$v30_before) < 1e-9)
  logmsg("--- 02_data_correction ---")
  logmsg("V30 == ", P$v30_before, " hits: ", length(hits))
  # unique-match assertion: the raw anomalous value identifies exactly one row
  stopifnot(length(hits) == 1L)
  before <- d$V30[hits]
  d_corr <- d
  d_corr$V30[hits] <- P$v30_after
  # verify ONLY V30 changed for that patient
  diffcols <- names(d)[sapply(names(d), function(nm) {
    a <- d[[nm]]; b <- d_corr[[nm]]
    if (is.numeric(a)) !isTRUE(all.equal(a, b)) else !identical(as.character(a), as.character(b))
  })]
  stopifnot(identical(diffcols, "V30"))
  logmsg("V30 ", before, " -> ", d_corr$V30[hits],
         "; columns changed = [", paste(diffcols, collapse=","), "]")
  add_result("data_correction","V30","single_row","before", before, note="investigator-verified source DVH")
  add_result("data_correction","V30","single_row","after", d_corr$V30[hits], note="INVESTIGATOR_VERIFIED_SOURCE_DVH")
  # monotonicity restored
  viol <- with(d_corr, sum(!(V5>=V10 & V10>=V20 & V20>=V30 & V30>=V40)))
  logmsg("DVH violations after correction: ", viol)
  add_result("data_correction","V30","single_row","dvh_violations_after", viol)
  d_corr
}
DF_CORR <- apply_v30_correction(DF)
saveRDS(DF_CORR, file.path(D_DATA, "analysis_df_corrected.rds"))

# ---- S9 in-memory smoking synchronisation (derived QA version) --------------
build_s9_sync <- function() {
  s1 <- as.data.frame(readxl::read_excel(INPUT_S9, sheet = 1), check.names = FALSE)
  s2 <- as.data.frame(readxl::read_excel(INPUT_S9, sheet = 2), check.names = FALSE)
  stopifnot(nrow(s1) == P$expected_n, nrow(s2) == P$expected_n_s9_excluded)
  s2_before <- s2
  id_main <- as.character(DF[["ID"]]); id_s1 <- as.character(s1[[1]])
  stopifnot(!anyDuplicated(id_main), !anyDuplicated(id_s1), setequal(id_main, id_s1))
  sm_s9 <- as.numeric(s1[[3]])
  stopifnot(all(sm_s9 %in% c(0,1)))
  # ID-matched replacement: position by main-data ID, NOT row order
  sm_main_matched_to_s9 <- DF$Smoking[match(id_s1, id_main)]
  conflict <- which(sm_s9 != sm_main_matched_to_s9)
  logmsg("S9 included n=", nrow(s1), " excluded n=", nrow(s2),
         " smoking conflicts=", length(conflict))
  add_result("s9_sync","SMOKING","ALL","conflict_count", length(conflict),
             note="ID-matched; S9 vs main source")
  # synchronised derived copy (memory only): replace included Smoking with main source
  s1_sync <- s1
  s1_sync[[3]] <- DF$Smoking[match(id_s1, id_main)]
  stopifnot(identical(as.character(s1[[1]]), as.character(s1_sync[[1]])))  # IDs unchanged
  stopifnot(identical(s2_before, s2))                                     # excluded untouched
  add_result("s9_sync","SMOKING","included","smokers_original", sum(sm_s9==1))
  add_result("s9_sync","SMOKING","included","smokers_synced", sum(s1_sync[[3]]==1))
  add_result("s9_sync","SMOKING","excluded","smokers_unchanged", sum(as.numeric(s2[[3]])==1))
  list(s1 = s1, s2 = s2, s1_sync = s1_sync, conflict_ids = as.character(s1[[1]])[conflict])
}
S9 <- build_s9_sync()
saveRDS(S9, file.path(D_DATA, "s9_sync.rds"))
logmsg("02_data_correction done.")

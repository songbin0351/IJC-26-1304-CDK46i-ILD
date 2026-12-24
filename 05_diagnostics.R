# =============================================================================
# Stage 03 - 05_diagnostics.R
# PH (cox.zph km), VIF, Cramer's V, Spearman correlation of dose metrics.
# =============================================================================
suppressPackageStartupMessages({library(survival); library(car); library(vcd)})
logmsg("--- 05_diagnostics ---")
COX <- readRDS(file.path(D_RES,"cox_model_objects.rds"))

# ---- PH (cox.zph, km transform) --------------------------------------------
zp <- cox.zph(COX$primary, transform="km")
for (i in seq_len(nrow(zp$table))) {
  add_result("cox_models","PH_ZPH", rownames(zp$table)[i], "chisq", zp$table[i,1])
  add_result("cox_models","PH_ZPH", rownames(zp$table)[i], "df", zp$table[i,2])
  add_result("cox_models","PH_ZPH", rownames(zp$table)[i], "P", zp$table[i,3])
}

# ---- VIF --------------------------------------------------------------------
lmfit <- lm(Time_to_Event ~ G+Smok+Pulm+A50+LN4+Surg+ALN+MLDhi, data=DF)
v <- car::vif(lmfit)
for (nm in names(v)) add_result("cox_models","VIF",nm,"VIF", unname(v[nm]))

# ---- Cramer's V (Stage_bi x LN_Burden_bi) -----------------------------------
tab_sl <- table(DF$Stage_bi, DF$LN_Burden_bi)
assoc <- vcd::assocstats(tab_sl)
add_result("cox_models","CRAMERS_V","Stage_bi~LN_Burden_bi","coefficient", unname(assoc$cramer))
add_result("cox_models","CRAMERS_V","Stage_bi~LN_Burden_bi","N", nrow(DF))

# ---- Spearman dose correlation (corrected V30) ------------------------------
dose_cols <- c("MLD","V5","V10","V20","V30","V40")
sp <- cor(DF_CORR[,dose_cols], method="spearman")
for (a in dose_cols) for (b in dose_cols)
  add_result("v30_tables9","SPEARMAN_AFTER",paste0(a,"_",b),"rho", sp[a,b])
logmsg("Cramer's V=", unname(assoc$cramer), " PH global P=", zp$table["GLOBAL",3])
logmsg("05_diagnostics done.")

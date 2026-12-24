# =============================================================================
# Stage 03 - 04_cox_models.R
# ALL formal Cox fits: univariable, Model 12 primary (+robust), 3 dosimetric
# models, Stage/LN alternative models, Extended model. ties="efron".
# Primary robust=FALSE; robust sensitivity robust=TRUE (separate field).
# SE_robust is emitted ONLY when the fitted object actually contains a robust
# sandwich variance (fit$naive.var non-NULL); ordinary Cox fits keep their
# conventional SE and MUST NOT be mislabelled as robust SE.
# Each model fitted ONCE here. Later modules extract from saved model objects.
# =============================================================================
suppressPackageStartupMessages({library(survival); library(broom); library(car); library(vcd)})
logmsg("--- 04_cox_models ---")

add_coef <- function(model_name, fit) {
  tr <- broom::tidy(fit, exponentiate=FALSE, conf.int=FALSE)
  te <- broom::tidy(fit, exponentiate=TRUE, conf.int=TRUE)
  s <- summary(fit)
  # coxph(robust=TRUE) populates fit$naive.var; ordinary fits do not.
  has_robust <- !is.null(fit$naive.var) && !is.null(fit$var)
  rv <- if(has_robust) sqrt(diag(fit$var)) else NULL
  nv <- if(has_robust) sqrt(diag(fit$naive.var)) else tr$std.error
  for (i in seq_len(nrow(tr))) {
    add_result("cox_models", model_name, tr$term[i], "coefficient", tr$estimate[i])
    add_result("cox_models", model_name, tr$term[i], "SE", tr$std.error[i])
    add_result("cox_models", model_name, tr$term[i], "SE_naive", nv[i])
    if (has_robust) add_result("cox_models", model_name, tr$term[i], "SE_robust", rv[i])
    add_result("cox_models", model_name, tr$term[i], "HR", te$estimate[i])
    add_result("cox_models", model_name, tr$term[i], "CI_low", te$conf.low[i])
    add_result("cox_models", model_name, tr$term[i], "CI_high", te$conf.high[i])
    add_result("cox_models", model_name, tr$term[i], "z", tr$statistic[i])
    add_result("cox_models", model_name, tr$term[i], "P", tr$p.value[i])
  }
  add_result("cox_models", model_name, "MODEL", "N", fit$n)
  add_result("cox_models", model_name, "MODEL", "events", s$nevent)
  add_result("cox_models", model_name, "MODEL", "logLik", as.numeric(s$loglik[2]))
  add_result("cox_models", model_name, "MODEL", "AIC", AIC(fit))
  add_result("cox_models", model_name, "MODEL", "Cindex", as.numeric(s$concordance[1]))
  add_result("cox_models", model_name, "MODEL", "Cindex_SE", as.numeric(s$concordance[2]))
}

D <- DF
# ---- PRIMARY (Model 12) ----------------------------------------------------
primary_formula <- Surv(Time_to_Event, Event) ~ G + Smok + Pulm + A50 + LN4 + Surg + ALN + MLDhi
fit_primary <- coxph(primary_formula, data=D, ties=P$ties, robust=FALSE)
add_coef("PRIMARY", fit_primary)
fit_primary_robust <- coxph(primary_formula, data=D, ties=P$ties, robust=TRUE)
add_coef("PRIMARY_ROBUST", fit_primary_robust)
cat("max abs coef diff ordinary vs robust:", max(abs(coef(fit_primary)-coef(fit_primary_robust))), "\n")
add_result("cox_models","PRIMARY","CHECK","coef_diff_ord_rob", max(abs(coef(fit_primary)-coef(fit_primary_robust))))

# ---- UNIVARIABLE -----------------------------------------------------------
uni_vars <- c("G","A50","Smok","Pulm","HER2pos","ERpos","StageIII","LN4",
              "Surg","AxDis","Chemo","Endo","Hypo","ALN","MLDhi","V5hi","V20hi")
for (v in uni_vars) {
  f <- as.formula(paste0("Surv(Time_to_Event, Event) ~ ", v))
  add_coef(paste0("UNI_", v), coxph(f, data=D, ties=P$ties))
}
# continuous dosimetric scaled + V30 corrected
D$MLD100 <- D$MLD/100; D$V5_5 <- D$V5/5; D$V10_5 <- D$V10/5
D$V20_5 <- D$V20/5; D$V30_5 <- D$V30/5; D$V40_5 <- D$V40/5
for (v in c("MLD100","V5_5","V10_5","V20_5","V30_5","V40_5")) {
  f <- as.formula(paste0("Surv(Time_to_Event, Event) ~ ", v))
  add_coef(paste0("UNI_CONT_", v), coxph(f, data=D, ties=P$ties))
}
D_corr <- DF_CORR
D_corr$V30_5 <- D_corr$V30/5
add_coef("UNI_CONT_V30_corrected", coxph(Surv(Time_to_Event,Event)~V30_5, data=D_corr, ties=P$ties))

# ---- THREE DOSIMETRIC CANDIDATE MODELS -------------------------------------
base7 <- "G + Smok + Pulm + A50 + LN4 + Surg + ALN"
for (dm in c("MLDhi","V5hi","V20hi")) {
  f <- as.formula(paste0("Surv(Time_to_Event, Event) ~ ", base7, " + ", dm))
  add_coef(paste0("DOSE_", dm), coxph(f, data=D, ties=P$ties))
}

# ---- STAGE / LN ALTERNATIVE MODELS -----------------------------------------
fA <- Surv(Time_to_Event, Event) ~ G+Smok+Pulm+A50+StageIII+Surg+ALN+MLDhi
fitA <- coxph(fA, data=D, ties=P$ties); add_coef("STAGE_A", fitA)
fB <- Surv(Time_to_Event, Event) ~ G+Smok+Pulm+A50+LN4+StageIII+Surg+ALN+MLDhi
fitB <- coxph(fB, data=D, ties=P$ties); add_coef("STAGE_B", fitB)
fE <- Surv(Time_to_Event, Event) ~ G+Smok+Pulm+A50+HER2pos+StageIII+LN4+Surg+Chemo+Endo+Hypo+ALN+MLDhi
fitE <- coxph(fE, data=D, ties=P$ties); add_coef("EXTENDED", fitE)

# save model objects for reuse by 05/07/10/11 (within this run only)
saveRDS(list(primary=fit_primary, primary_robust=fit_primary_robust,
             A=fitA, B=fitB, E=fitE,
             primary_formula=primary_formula),
        file.path(D_RES, "cox_model_objects.rds"))
logmsg("04_cox_models done. Primary Group HR=",
       unname(broom::tidy(fit_primary, exponentiate=TRUE)$estimate[1]))

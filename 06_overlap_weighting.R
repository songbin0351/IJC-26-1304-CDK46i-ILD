# =============================================================================
# Stage 03 - 06_overlap_weighting.R
# PS-ATO: 16 covariates, WeightIt method="ps", link="logit", estimand="ATO".
# Weight diagnostics (Table S1), Table 1 weighted, OW Cox univariable +
# doubly-adjusted (robust=TRUE, ties=efron). Save naive AND robust SE.
# =============================================================================
suppressPackageStartupMessages({library(WeightIt); library(cobalt); library(survey)
  library(tableone); library(survival); library(broom)})
logmsg("--- 06_overlap_weighting ---")

D <- DF
D$Group_Label <- factor(D$Group, levels=c(0,1), labels=c("non-CDK4/6i","CDK4/6i"))
ps_formula <- as.formula(paste("Group ~", paste(P$ps_vars, collapse=" + ")))
W <- WeightIt::weightit(formula=ps_formula, data=D, method="ps", link="logit", estimand="ATO")
D$ps <- as.numeric(W$ps); D$ow_weight <- as.numeric(W$weights)
# weight formula verification
pred <- ifelse(D$Group==1, 1-D$ps, D$ps)
add_result("ps_ato","PS_CHECK","weight_formula","max_abs_diff", max(abs(D$ow_weight-pred), na.rm=TRUE))

# glm convergence + captured warnings + per-covariate zero-cell diagnostic (Stage03 fix 2.2)
warns <- character(0)
glm_fit <- withCallingHandlers(
  glm(ps_formula, data=D, family=binomial(link="logit")),
  warning=function(w){ warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
add_result("ps_ato","PS_GLM","converged","flag", as.numeric(glm_fit$converged))
add_result("ps_ato","PS_GLM","warning_count","value", length(warns))
for (w in warns) add_result("ps_ato","PS_GLM","warning_text","text", NA, note=w)
gt <- broom::tidy(glm_fit)
for (i in seq_len(nrow(gt))) {
  add_result("ps_ato","PS_GLM_COEF",gt$term[i],"estimate",gt$estimate[i])
  add_result("ps_ato","PS_GLM_COEF",gt$term[i],"std.error",gt$std.error[i])
}
# Stage03 fix 2.2: per-covariate Group x level table, NOT joint table(dd[ps_vars])
zero_detail <- list()
for (v in P$ps_vars) {
  tb <- table(D$Group, D[[v]])
  zc <- which(tb == 0, arr.ind=TRUE)
  if (nrow(zc)) {
    for (r in seq_len(nrow(zc))) {
      grp <- rownames(tb)[zc[r,1]]; lvl <- colnames(tb)[zc[r,2]]
      zero_detail[[length(zero_detail)+1]] <- paste0(v,":Group",grp,":level=",lvl)
      add_result("ps_ato","ZERO_CELL",v,"group_level_zero",0,
                 note=paste0("Group=",grp," level=",lvl))
    }
  }
}
add_result("ps_ato","ZERO_CELL","ALL","marginal_zero_count", length(zero_detail),
           note="per-covariate Group x level; NOT joint contingency empty cells")
logmsg("PS/GLM warnings captured: ", length(warns),
       "; per-covariate marginal zero cells: ", length(zero_detail))

# ---- weight diagnostics by group -------------------------------------------
for (gv in c(0,1)) {
  w <- D$ow_weight[D$Group==gv]; p <- D$ps[D$Group==gv]
  lbl <- if(gv==0) "CONTROL" else "CDK"
  add_result("ps_ato","WEIGHT_DIAG",lbl,"N", sum(D$Group==gv))
  add_result("ps_ato","WEIGHT_DIAG",lbl,"weight_sum", sum(w))
  add_result("ps_ato","WEIGHT_DIAG",lbl,"ESS", sum(w)^2/sum(w^2))
  add_result("ps_ato","WEIGHT_DIAG",lbl,"PS_min", min(p)); add_result("ps_ato","WEIGHT_DIAG",lbl,"PS_max", max(p))
  add_result("ps_ato","WEIGHT_DIAG",lbl,"PS_median", median(p))
  add_result("ps_ato","WEIGHT_DIAG",lbl,"PS_Q1", unname(quantile(p,0.25)))
  add_result("ps_ato","WEIGHT_DIAG",lbl,"PS_Q3", unname(quantile(p,0.75)))
  add_result("ps_ato","WEIGHT_DIAG",lbl,"w_min", min(w)); add_result("ps_ato","WEIGHT_DIAG",lbl,"w_max", max(w))
}
clo <- max(min(D$ps[D$Group==0]), min(D$ps[D$Group==1]))
chi <- min(max(D$ps[D$Group==0]), max(D$ps[D$Group==1]))
add_result("ps_ato","WEIGHT_DIAG","COMMON","common_low", clo)
add_result("ps_ato","WEIGHT_DIAG","COMMON","common_high", chi)
add_result("ps_ato","WEIGHT_DIAG","ALL","PS_range_min", min(D$ps))
add_result("ps_ato","WEIGHT_DIAG","ALL","PS_range_max", max(D$ps))

# ---- Table 1 weighted -------------------------------------------------------
tab_wt <- svyCreateTableOne(vars=P$ps_vars, strata="Group_Label", factorVars=P$ps_vars,
                            data=survey::svydesign(ids=~1, weights=~ow_weight, data=D), test=TRUE)
smd_wt <- ExtractSmd(tab_wt); smd_unw <- ExtractSmd(
  CreateTableOne(vars=P$ps_vars, strata="Group_Label", factorVars=P$ps_vars, data=D, test=TRUE))
write.csv(smd_wt, file.path(D_TAB,"SMD_weighted.csv"))
write.csv(smd_unw, file.path(D_TAB,"SMD_unweighted.csv"))

# ---- cobalt balance (Figure S1 data) ----------------------------------------
bt_unw <- bal.tab(ps_formula, data=D, binary="std", s.d.denom="pooled", abs=TRUE)
# weighted balance, retaining unadjusted column for the love.plot
bt_wt <- bal.tab(ps_formula, data=D, weights=W, binary="std", s.d.denom="pooled", abs=TRUE, un=TRUE)
add_result("ps_ato","COBAL_BALANCE","ALL","max_SMD_unweighted", max(abs(bt_unw$Balance$Diff.Un)))
add_result("ps_ato","COBAL_BALANCE","ALL","max_SMD_weighted", max(abs(bt_wt$Balance$Diff.Adj)))

# ---- OW Cox -----------------------------------------------------------------
add_coef_ow <- function(model_name, fit) {
  tr <- broom::tidy(fit, exponentiate=FALSE, conf.int=FALSE)
  te <- broom::tidy(fit, exponentiate=TRUE, conf.int=TRUE)
  s <- summary(fit)
  rv <- sqrt(diag(fit$var)); nv <- if(!is.null(fit$naive.var)) sqrt(diag(fit$naive.var)) else tr$std.error
  for (i in seq_len(nrow(tr))) {
    add_result("ps_ato", model_name, tr$term[i], "coefficient", tr$estimate[i])
    add_result("ps_ato", model_name, tr$term[i], "SE", rv[i])          # robust SE (published)
    add_result("ps_ato", model_name, tr$term[i], "SE_robust", rv[i])
    add_result("ps_ato", model_name, tr$term[i], "SE_naive", nv[i])
    add_result("ps_ato", model_name, tr$term[i], "HR", te$estimate[i])
    add_result("ps_ato", model_name, tr$term[i], "CI_low", te$conf.low[i])
    add_result("ps_ato", model_name, tr$term[i], "CI_high", te$conf.high[i])
    add_result("ps_ato", model_name, tr$term[i], "P", tr$p.value[i])
  }
  add_result("ps_ato", model_name, "MODEL", "N", fit$n)
  add_result("ps_ato", model_name, "MODEL", "events", s$nevent)
}
fit_ow_u <- coxph(Surv(Time_to_Event,Event)~Group_Label, data=D, weights=ow_weight, robust=TRUE, ties=P$ties)
add_coef_ow("OW_UNIV", fit_ow_u)
f_multi <- Surv(Time_to_Event,Event)~Group_Label+Smoking_f+PulmonaryDisease_f+Age50+
  LN_Burden_bi+Surgery_f+Target_Area_ALN+MLD_cat
fit_ow_m <- coxph(f_multi, data=D, weights=ow_weight, robust=TRUE, ties=P$ties)
add_coef_ow("OW_MULTI", fit_ow_m)

saveRDS(list(W=W, D_ps=D, glm=glm_fit, fit_ow_u=fit_ow_u, fit_ow_m=fit_ow_m,
             ps_formula=ps_formula, warns=warns, bt_wt=bt_wt, smd_wt=smd_wt),
        file.path(D_RES,"ps_model_objects.rds"))
logmsg("06_overlap_weighting done. OW univ HR=",
       unname(broom::tidy(fit_ow_u, exponentiate=TRUE)$estimate[1]),
       " OW multi HR=", unname(broom::tidy(fit_ow_m, exponentiate=TRUE)$estimate[1]))

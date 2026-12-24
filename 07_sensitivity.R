# =============================================================================
# Stage 03 - 07_sensitivity.R
# ONLY the 11 formal Table S7 analyses. Models 1/2/3/4 are EXTRACTED from the
# already-fitted model objects (04, 06) -- NO duplicate fitting of a formal model.
# Grade>=2 model keeps original Time_to_Event + Event_G2 + original 3 covariates.
# =============================================================================
suppressPackageStartupMessages({library(survival); library(broom)})
logmsg("--- 07_sensitivity ---")
COX <- readRDS(file.path(D_RES,"cox_model_objects.rds"))
PSO <- readRDS(file.path(D_RES,"ps_model_objects.rds"))

addfit_s7 <- function(mid, fit, subset_label) {
  tr <- broom::tidy(fit, exponentiate=FALSE, conf.int=FALSE)
  te <- broom::tidy(fit, exponentiate=TRUE, conf.int=TRUE)
  s <- summary(fit)
  for (i in seq_len(nrow(tr))) {
    add_result("s7", mid, tr$term[i], "coefficient", tr$estimate[i], subset=subset_label)
    add_result("s7", mid, tr$term[i], "SE", tr$std.error[i], subset=subset_label)
    add_result("s7", mid, tr$term[i], "HR", te$estimate[i], subset=subset_label)
    add_result("s7", mid, tr$term[i], "CI_low", te$conf.low[i], subset=subset_label)
    add_result("s7", mid, tr$term[i], "CI_high", te$conf.high[i], subset=subset_label)
    add_result("s7", mid, tr$term[i], "P", tr$p.value[i], subset=subset_label)
  }
  add_result("s7", mid, "MODEL", "N", fit$n, subset=subset_label)
  add_result("s7", mid, "MODEL", "events", s$nevent, subset=subset_label)
  add_result("s7", mid, "MODEL", "AIC", AIC(fit), subset=subset_label)
}

# 1. Primary conventional SE -- extract
addfit_s7("S7_1_primary", COX$primary, "full N=298")
# 2. Primary robust SE -- extract
addfit_s7("S7_2_robust", COX$primary_robust, "full N=298")
# 3. OW univariable -- extract
addfit_s7("S7_3_OW_univ", PSO$fit_ow_u, "OW cohort")
# 4. OW doubly-adjusted -- extract
addfit_s7("S7_4_OW_multi", PSO$fit_ow_m, "OW cohort")

# subset N/events reporting
add_result("s7","S7","ALL","N_full", nrow(DF))
add_result("s7","S7","ALL","N_grade2", sum(DF$Event_G2))
add_result("s7","S7","ALL","N_ERpos_HER2neg", sum(DF$ER>0 & DF$HER2!=2))
add_result("s7","S7","ALL","N_CFRT", sum(DF$Fractionation==0))
add_result("s7","S7","ALL","ESS_total",
           sum(PSO$D_ps$ow_weight[PSO$D_ps$Group==0])^2/sum(PSO$D_ps$ow_weight[PSO$D_ps$Group==0]^2) +
           sum(PSO$D_ps$ow_weight[PSO$D_ps$Group==1])^2/sum(PSO$D_ps$ow_weight[PSO$D_ps$Group==1]^2))

primary_f <- COX$primary_formula
# 5. Exclude Event=1 & Time<=30
d5 <- DF[!(DF$Event==1 & DF$Time_to_Event<=30),]
addfit_s7("S7_5_excl30", coxph(primary_f, data=d5, ties=P$ties), "excl<=30d")
# 6. PulmonaryDisease==No, remove PulmonaryDisease
d6 <- DF[DF$PulmonaryDisease==0,]
f6 <- Surv(Time_to_Event,Event)~G+Smok+A50+LN4+Surg+ALN+MLDhi
addfit_s7("S7_6_nopulm", coxph(f6, data=d6, ties=P$ties), "no pulm")
# 7. Diabetes==No
d7 <- DF[DF$Diabetes==0,]
addfit_s7("S7_7_nodm", coxph(primary_f, data=d7, ties=P$ties), "no diabetes")
# 8. Grade>=2 Cox: original time, Event_G2, original 3 covariates
f8 <- Surv(Time_to_Event, Event_G2) ~ G + A50 + MLDhi
addfit_s7("S7_8_grade2_cox", coxph(f8, data=DF, ties=P$ties), "full N=298 G2")
# 9. Grade>=2 Fisher
tab9 <- table(Group=DF$G, Event_G2=DF$Event_G2)
ft9 <- fisher.test(tab9)
add_result("s7","S7_9_grade2_fisher","OR","value", unname(ft9$estimate), subset="full")
add_result("s7","S7_9_grade2_fisher","OR","CI_low", ft9$conf.int[1], subset="full")
add_result("s7","S7_9_grade2_fisher","OR","CI_high", ft9$conf.int[2], subset="full")
add_result("s7","S7_9_grade2_fisher","OR","P", ft9$p.value, subset="full")
# 10. ER+/HER2- (formal 201, original main Smoking)
d10 <- DF[DF$ER>0 & DF$HER2!=2,]
addfit_s7("S7_10_ERpos_HER2neg", coxph(primary_f, data=d10, ties=P$ties), "ER+/HER2-")
# 11. CFRT (formal 168)
d11 <- DF[DF$Fractionation==0,]
addfit_s7("S7_11_CFRT", coxph(primary_f, data=d11, ties=P$ties), "CFRT only")
logmsg("S7 N: ER+/HER2-=", nrow(d10), " CFRT=", nrow(d11),
       " | formal 201/168 check ER=", nrow(d10)==201, " CFRT=", nrow(d11)==168)
logmsg("07_sensitivity done.")

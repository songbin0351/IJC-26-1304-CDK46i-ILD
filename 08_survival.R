# =============================================================================
# Stage 03 - 08_survival.R
# KM, log-rank, fixed-time 365/730 CIF (tidycmprsk), risk counts, Figure 2
# risk-table time points. Patient-level direct-count cross-check.
# =============================================================================
suppressPackageStartupMessages({library(survival); library(tidycmprsk); library(broom)})
logmsg("--- 08_survival ---")
DF$G <- as.integer(DF$Group==1)
DF$Group_Factor <- factor(DF$Group, levels=c(0,1), labels=c("Control","CDK4/6i"))

sf <- survfit(Surv(Time_to_Event,Event)~Group_Factor, data=DF)
sdif <- survdiff(Surv(Time_to_Event,Event)~Group_Factor, data=DF)
add_result("table2","logrank","ALL","chisq", unname(sdif$chisq))
add_result("table2","logrank","ALL","P", 1-pchisq(unname(sdif$chisq), df=1))

# KM survival probabilities at fixed times (1-KM = cumulative incidence)
# Use survfit per-group fits computed independently, avoiding stratum indexing.
sf_control <- survfit(Surv(Time_to_Event,Event)~1, data=DF[DF$Group==0,])
sf_cdk <- survfit(Surv(Time_to_Event,Event)~1, data=DF[DF$Group==1,])
km_at <- function(fit, tp) {
  ss <- summary(fit, times=tp)
  if (!is.null(ss$surv) && length(ss$surv)) as.numeric(ss$surv[1]) else NA_real_
}
for (tp in c(365,730)) {
  add_result("survival","KM",paste0("Control_",tp),"S", km_at(sf_control,tp))
  add_result("survival","KM",paste0("CDK4/6i_",tp),"S", km_at(sf_cdk,tp))
}

# ---- CIF 365/730 via tidycmprsk --------------------------------------------
DF$Event_factor <- factor(DF$Event, levels=c(0,1), labels=c("Censored","ILD"))
cif <- tidycmprsk::cuminc(Surv(Time_to_Event, Event_factor)~Group_Factor, data=DF)
tt <- as.data.frame(tidy(cif, times=c(365,730)))
for (i in seq_len(nrow(tt))) {
  key <- paste0(as.character(tt$strata[i]),"_",tt$time[i])
  add_result("table2","CIF_TIDY",key,"estimate", tt$estimate[i])
  add_result("table2","CIF_TIDY",key,"conf_low", tt$conf.low[i])
  add_result("table2","CIF_TIDY",key,"conf_high", tt$conf.high[i])
  add_result("table2","CIF_TIDY",key,"n_risk", tt$n.risk[i])
  add_result("table2","CIF_TIDY",key,"cum_event", tt$cum.event[i])
}
# patient-level direct count verification
for (tp in c(365,730)) for (gv in c("Control","CDK4/6i")) {
  d <- DF[DF$Group_Factor==gv,]
  add_result("table2","DIRECT_COUNT",paste0(gv,"_",tp),"n_risk", sum(d$Time_to_Event>=tp))
  add_result("table2","DIRECT_COUNT",paste0(gv,"_",tp),"cum_events", sum(d$Event==1 & d$Time_to_Event<=tp))
}

# ---- Figure 2 risk table time points ----------------------------------------
for (tp in P$risk_times) {
  add_result("survival","FIG2_RISK",paste0("t",tp),"Control", sum(DF$Time_to_Event[DF$G==0]>=tp))
  add_result("survival","FIG2_RISK",paste0("t",tp),"CDK", sum(DF$Time_to_Event[DF$G==1]>=tp))
}

saveRDS(list(sf=sf, cif=cif, tt=tt), file.path(D_RES,"survival_objects.rds"))
logmsg("08_survival done. logrank chisq=", unname(sdif$chisq))

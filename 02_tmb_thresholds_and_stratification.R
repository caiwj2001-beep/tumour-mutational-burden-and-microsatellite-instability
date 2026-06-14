#!/usr/bin/env Rscript
# ============================================================================
# 02_tmb_thresholds_and_stratification.R
# TMB与MSI的精准分层 - Threshold Optimization + Four-Group Analysis
# ============================================================================

.libPaths(c("/home/caiwj2001/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(survival)
  library(ggplot2)
  library(maxstat)
  library(pROC)
  library(gridExtra)
  library(scales)
})

OUT_DIR <- "/home/caiwj2001/TMB与MSI的精准分层"
FIG_DIR <- file.path(OUT_DIR, "figures")
TBL_DIR <- file.path(OUT_DIR, "tables")
dir.create(FIG_DIR, showWarnings=FALSE, recursive=TRUE)
dir.create(TBL_DIR, showWarnings=FALSE, recursive=TRUE)

# Load data
cat("Loading prepared data...\n")
final <- readRDS(file.path(OUT_DIR, "data", "merged_clinical_data.rds"))
cat(sprintf("Loaded: %d samples\n", nrow(final)))

# ============================================================================
# ANALYSIS 1: Cancer-Specific TMB Threshold Optimization
# ============================================================================
cat("\n========== Analysis 1: Cancer-Specific TMB Thresholds ==========\n")

# Focus on cancer types with >=100 samples and >=20 OS events
ct_stats <- final[, .(
  N = .N,
  Events = sum(OS_EVENT == 1, na.rm = TRUE)
), by = CANCER_TYPE][N >= 100 & Events >= 20][order(-N)]

cat(sprintf("Cancer types eligible for threshold analysis: %d\n", nrow(ct_stats)))

# Determine optimal TMB cutoff using maximally selected rank statistics
threshold_results <- data.table()

for(i in 1:nrow(ct_stats)) {
  ct <- ct_stats$CANCER_TYPE[i]
  ct_data <- final[CANCER_TYPE == ct & !is.na(OS_MONTHS) & !is.na(OS_EVENT)]
  
  if(nrow(ct_data) < 50) next
  
  # Method 1: Maxstat (maximally selected log-rank statistic)
  tryCatch({
    ms <- maxstat.test(Surv(OS_MONTHS, OS_EVENT) ~ TMB_SCORE, 
                       data=as.data.frame(ct_data),
                       smethod="LogRank", pmethod="Lau94",
                       minprop=0.1, maxprop=0.5)
    opt_cut <- ms$estimate
    opt_pval <- ms$p.value
  }, error = function(e) {
    opt_cut <<- NA
    opt_pval <<- NA
  })
  
  # Method 2: Top-quartile cutoff
  top_quart <- quantile(ct_data$TMB_SCORE, 0.75, na.rm=TRUE)
  
  # Method 3: Top-decile cutoff  
  top_decile <- quantile(ct_data$TMB_SCORE, 0.90, na.rm=TRUE)
  
  threshold_results <- rbind(threshold_results, data.table(
    CANCER_TYPE = ct,
    N = nrow(ct_data),
    Events = sum(ct_data$OS_EVENT == 1),
    TMB_Median = median(ct_data$TMB_SCORE),
    TMB_Mean = mean(ct_data$TMB_SCORE),
    TMB_P75 = top_quart,
    TMB_P90 = top_decile,
    TMB_Optimal = opt_cut,
    Maxstat_P = opt_pval,
    TMB10_Pct = sum(ct_data$TMB_SCORE >= 10) / nrow(ct_data) * 100
  ))
}

# FDR correction for maxstat p-values
threshold_results[, Maxstat_FDR := p.adjust(Maxstat_P, method="BH")]
threshold_results[, Significant := fifelse(Maxstat_FDR < 0.05, "Yes", "No")]

fwrite(threshold_results, file.path(TBL_DIR, "Table2_cancer_specific_thresholds.csv"))
cat(sprintf("Optimal thresholds determined for %d cancer types\n", nrow(threshold_results)))
cat(sprintf("Cancer types with significant threshold (FDR<0.05): %d\n", 
            sum(threshold_results$Significant=="Yes", na.rm=TRUE)))

# ============================================================================
# ANALYSIS 2: Four-Group TMB/MSI Stratification
# ============================================================================
cat("\n========== Analysis 2: Four-Group TMB/MSI Stratification ==========\n")

# Define groups with cancer-specific threshold
# For each cancer type, apply its optimal cutoff; for types without, use TMB>=10
final[, CANCER_TMB_CUT := 10]  # default
for(i in 1:nrow(threshold_results)) {
  ct <- threshold_results$CANCER_TYPE[i]
  opt <- threshold_results$TMB_Optimal[i]
  if(!is.na(opt) && opt > 0) {
    final[CANCER_TYPE == ct, CANCER_TMB_CUT := opt]
  }
}

final[, TMB_HIGH_CS := fifelse(TMB_SCORE >= CANCER_TMB_CUT, "TMB-H", "TMB-L")]
final[, GROUP4_CS := paste0(
  fifelse(TMB_SCORE >= CANCER_TMB_CUT, "TMB-H", "TMB-L"), "/",
  fifelse(MSI_STATUS == "MSI-H", "MSI-H", "MSS")
)]

cat("\nFour-group distribution (cancer-specific threshold):\n")
grp_dist <- table(final$GROUP4_CS)
print(grp_dist)

# Detailed MSI-H by cancer type
msi_by_ct <- final[MSI_STATUS == "MSI-H", .N, by=CANCER_TYPE][order(-N)]
cat(sprintf("\nTop 10 cancer types for MSI-H:\n"))
print(msi_by_ct[1:10])

# TMB-H/MSS characterization
tmh_mss <- final[GROUP4_CS == "TMB-H/MSS"]
cat(sprintf("\nTMB-H/MSS group: N=%d, median TMB=%.1f\n", 
            nrow(tmh_mss), median(tmh_mss$TMB_SCORE)))

# TMB-L/MSI-H (discordant) characterization
tml_msih <- final[GROUP4_CS == "TMB-L/MSI-H"]
cat(sprintf("TMB-L/MSI-H group: N=%d\n", nrow(tml_msih)))
if(nrow(tml_msih) > 0) {
  cat(sprintf("  Cancer types: %s\n", paste(names(sort(table(tml_msih$CANCER_TYPE), decreasing=TRUE)[1:5]), collapse=", ")))
  cat(sprintf("  Median TMB: %.1f\n", median(tml_msih$TMB_SCORE)))
}

# ============================================================================
# ANALYSIS 3: Kaplan-Meier Survival Analysis (Four Groups)
# ============================================================================
cat("\n========== Analysis 3: Kaplan-Meier Survival by Four Groups ==========\n")

# Filter to patients with complete OS data
surv_data <- final[!is.na(OS_MONTHS) & !is.na(OS_EVENT) & OS_MONTHS >= 0.1]

cat(sprintf("Survival analysis cohort: %d samples, %d events\n", 
            nrow(surv_data), sum(surv_data$OS_EVENT)))

# Build survival objects
surv_data$GROUP4_CS <- factor(surv_data$GROUP4_CS, 
                               levels=c("TMB-L/MSS", "TMB-L/MSI-H", "TMB-H/MSS", "TMB-H/MSI-H"))

# Pan-cancer KM
fit_pancan <- survfit(Surv(OS_MONTHS, OS_EVENT) ~ GROUP4_CS, data=surv_data)
lr_pancan <- survdiff(Surv(OS_MONTHS, OS_EVENT) ~ GROUP4_CS, data=surv_data)
cat(sprintf("Pan-cancer log-rank p = %.2e\n", 1 - pchisq(lr_pancan$chisq, df=3)))

# Pairwise comparisons
pairs <- list(
  c("TMB-H/MSI-H", "TMB-L/MSS"),
  c("TMB-H/MSS", "TMB-L/MSS"),
  c("TMB-L/MSI-H", "TMB-L/MSS"),
  c("TMB-H/MSI-H", "TMB-H/MSS")
)

pairwise_results <- data.table()
for(p in pairs) {
  sub <- surv_data[GROUP4_CS %in% p]
  sub$GROUP4_CS <- factor(sub$GROUP4_CS)
  fit <- survdiff(Surv(OS_MONTHS, OS_EVENT) ~ GROUP4_CS, data=sub)
  pairwise_results <- rbind(pairwise_results, data.table(
    Comparison = sprintf("%s vs %s", p[1], p[2]),
    Chisq = fit$chisq,
    P_value = 1 - pchisq(fit$chisq, df=1)
  ))
}
cat("\nPairwise log-rank comparisons:\n")
print(pairwise_results)

# KM summary statistics (median OS, 1-yr, 3-yr, 5-yr)
km_summary <- summary(fit_pancan, times=c(12, 36, 60))
km_table <- data.table(
  Group = levels(surv_data$GROUP4_CS),
  N = as.numeric(table(surv_data$GROUP4_CS)),
  Events = as.numeric(table(surv_data$GROUP4_CS, surv_data$OS_EVENT)[, "1"]),
  Median_OS = as.numeric(fit_pancan$table[,"median"]),
  OS_1yr = round(km_summary$surv[km_summary$strata == levels(surv_data$GROUP4_CS)[1]] * 100, 1)
)
# More robust KM table
km_tab <- data.table()
for(g in levels(surv_data$GROUP4_CS)) {
  fi <- fit_pancan[fit_pancan$strata == g]
  med_os <- ifelse(is.na(fi$median), NA, round(fi$median, 1))
  km_tab <- rbind(km_tab, data.table(
    Group = g,
    N = fi$n,
    Events = fi$n.event,
    Median_OS_Months = med_os
  ))
}
cat("\nKaplan-Meier summary:\n")
print(km_tab)
fwrite(km_tab, file.path(TBL_DIR, "Table3_KM_summary.csv"))

# ============================================================================
# ANALYSIS 4: Multivariate Cox Regression
# ============================================================================
cat("\n========== Analysis 4: Multivariate Cox Regression ==========\n")

# Prepare data for Cox model
cox_data <- as.data.frame(surv_data)
cox_data$AGE_AT_DX <- as.numeric(as.character(cox_data$AGE_AT_DX))
cox_data$SEX_F <- fifelse(cox_data$SEX == "Female", 1, 0)

# Model 1: Univariate TMB
cox_uni <- coxph(Surv(OS_MONTHS, OS_EVENT) ~ TMB_LOG10, data=cox_data)
cat("Univariate TMB (log10):\n")
print(summary(cox_uni)$coefficients)

# Model 2: TMB + clinical covariates
cox_clin <- coxph(Surv(OS_MONTHS, OS_EVENT) ~ TMB_LOG10 + AGE_AT_DX + SEX_F, data=cox_data)
cat("\nTMB adjusted for age + sex:\n")
print(summary(cox_clin)$coefficients)

# Model 3: Four-group model (reference: TMB-L/MSS)
cox_data$GRP_TMH_MSIH <- fifelse(cox_data$GROUP4_CS == "TMB-H/MSI-H", 1, 0)
cox_data$GRP_TMH_MSS  <- fifelse(cox_data$GROUP4_CS == "TMB-H/MSS", 1, 0)
cox_data$GRP_TML_MSIH <- fifelse(cox_data$GROUP4_CS == "TMB-L/MSI-H", 1, 0)

cox_4grp <- coxph(Surv(OS_MONTHS, OS_EVENT) ~ GRP_TMH_MSIH + GRP_TMH_MSS + GRP_TML_MSIH + 
                   AGE_AT_DX + SEX_F, data=cox_data)
cat("\nFour-group multivariate Cox (ref=TMB-L/MSS):\n")
print(summary(cox_4grp))

# Model 4: TMB + MSI + interaction
cox_interact <- coxph(Surv(OS_MONTHS, OS_EVENT) ~ TMB_LOG10 * MSI_STATUS + AGE_AT_DX + SEX_F, 
                      data=cox_data)
cat("\nTMB * MSI interaction model:\n")
print(summary(cox_interact))

# Model 5: Add mutational signatures
cox_data$SIG_MMR_LOG <- log10(cox_data$SIG_MMR + 0.01)
cox_data$SIG_APOBEC_LOG <- log10(cox_data$SIG_APOBEC + 0.01)
cox_data$SIG_SMOKING_LOG <- log10(cox_data$SIG_SMOKING + 0.01)

cox_sig <- coxph(Surv(OS_MONTHS, OS_EVENT) ~ TMB_LOG10 + SIG_MMR_LOG + SIG_APOBEC_LOG + 
                  SIG_SMOKING_LOG + MSI_STATUS + AGE_AT_DX + SEX_F, data=cox_data)
cat("\nTMB + Signatures + MSI model:\n")
print(summary(cox_sig))

# Collect all model HRs
model_results <- data.table(
  Model = c("TMB (log10) univariate", "TMB + age + sex", "Four-group (TMB-H/MSI-H)", "Four-group (TMB-H/MSS)", 
            "Four-group (TMB-L/MSI-H)", "TMB + Signatures + MSI"),
  Variable = c("TMB_LOG10", "TMB_LOG10", "GRP_TMH_MSIH", "GRP_TMH_MSS", "GRP_TML_MSIH", "TMB_LOG10 (signature model)"),
  HR = NA_real_, CI_Lower = NA_real_, CI_Upper = NA_real_, P = NA_real_
)

# Extract HRs
extract_hr <- function(model, var) {
  s <- summary(model)
  idx <- which(rownames(s$coefficients) == var)
  if(length(idx) > 0) {
    return(c(s$conf.int[idx, "exp(coef)"], s$conf.int[idx, "lower .95"], 
             s$conf.int[idx, "upper .95"], s$coefficients[idx, "Pr(>|z|)"]))
  }
  return(c(NA, NA, NA, NA))
}

hr1 <- extract_hr(cox_uni, "TMB_LOG10")
hr2 <- extract_hr(cox_clin, "TMB_LOG10")
hr3 <- extract_hr(cox_4grp, "GRP_TMH_MSIH")
hr4 <- extract_hr(cox_4grp, "GRP_TMH_MSS")
hr5 <- extract_hr(cox_4grp, "GRP_TML_MSIH")
hr6 <- extract_hr(cox_sig, "TMB_LOG10")

model_results[1, c("HR","CI_Lower","CI_Upper","P") := as.list(hr1)]
model_results[2, c("HR","CI_Lower","CI_Upper","P") := as.list(hr2)]
model_results[3, c("HR","CI_Lower","CI_Upper","P") := as.list(hr3)]
model_results[4, c("HR","CI_Lower","CI_Upper","P") := as.list(hr4)]
model_results[5, c("HR","CI_Lower","CI_Upper","P") := as.list(hr5)]
model_results[6, c("HR","CI_Lower","CI_Upper","P") := as.list(hr6)]

fwrite(model_results, file.path(TBL_DIR, "Table4_Cox_model_results.csv"))
cat("\nModel results saved.\n")

# ============================================================================
# ANALYSIS 5: Cancer-Type-Specific Forest Plot Data
# ============================================================================
cat("\n========== Analysis 5: Cancer-Type-Specific Cox Models ==========\n")

forest_data <- data.table()
eligible_cts <- ct_stats[N >= 100 & Events >= 20, CANCER_TYPE]

for(ct in eligible_cts) {
  ct_data <- surv_data[CANCER_TYPE == ct]
  n_events <- sum(ct_data$OS_EVENT == 1)
  if(nrow(ct_data) < 50 || n_events < 10) next
  
  ct_data <- as.data.frame(ct_data)
  ct_data$AGE_AT_DX <- as.numeric(as.character(ct_data$AGE_AT_DX))
  ct_data$TMB_LOG10 <- log10(ct_data$TMB_SCORE + 0.01)
  
  tryCatch({
    fit <- coxph(Surv(OS_MONTHS, OS_EVENT) ~ TMB_LOG10 + AGE_AT_DX + SEX, data=ct_data)
    s <- summary(fit)
    idx <- which(rownames(s$coefficients) == "TMB_LOG10")
    if(length(idx) > 0) {
      forest_data <- rbind(forest_data, data.table(
        CANCER_TYPE = ct,
        N = nrow(ct_data),
        Events = n_events,
        HR = s$conf.int[idx, "exp(coef)"],
        CI_Lower = s$conf.int[idx, "lower .95"],
        CI_Upper = s$conf.int[idx, "upper .95"],
        P = s$coefficients[idx, "Pr(>|z|)"]
      ))
    }
  }, error = function(e) {})
}

forest_data[, FDR := p.adjust(P, method="BH")]
forest_data[, Significant := fifelse(FDR < 0.05, "Yes", "No")]
fwrite(forest_data, file.path(TBL_DIR, "Table5_forest_plot_data.csv"))
cat(sprintf("Cancer-type Cox models: %d types, %d significant (FDR<0.05)\n", 
            nrow(forest_data), sum(forest_data$Significant=="Yes")))

# ============================================================================
# ANALYSIS 6: Ultra-High TMB (>100 mut/Mb)
# ============================================================================
cat("\n========== Analysis 6: Ultra-High TMB Characterization ==========\n")

final[, TMB_GROUP := fifelse(TMB_SCORE >= 100, "Ultra-High (>100)",
                             fifelse(TMB_SCORE >= 10, "High (10-100)", "Low (<10)"))]

uh_data <- final[TMB_SCORE >= 100]
cat(sprintf("Ultra-high TMB (>100): %d samples (%.2f%%)\n", 
            nrow(uh_data), nrow(uh_data)/nrow(final)*100))

cat(sprintf("  Median TMB: %.1f, Max TMB: %.1f\n", median(uh_data$TMB_SCORE), max(uh_data$TMB_SCORE)))
cat(sprintf("  MSI-H: %d (%.0f%%), MSS: %d (%.0f%%)\n", 
            sum(uh_data$MSI_STATUS=="MSI-H"), sum(uh_data$MSI_STATUS=="MSI-H")/nrow(uh_data)*100,
            sum(uh_data$MSI_STATUS=="MSS"), sum(uh_data$MSI_STATUS=="MSS")/nrow(uh_data)*100))

# Cancer type distribution of ultra-high TMB
uh_ct <- uh_data[, .N, by=CANCER_TYPE][order(-N)]
cat("\nTop 10 cancer types in ultra-high TMB:\n")
print(uh_ct[1:10])

# Signature composition in ultra-high vs non-ultra-high
uh_sig <- final[, .(
  Group = fifelse(TMB_SCORE >= 100, "Ultra-High (>100)", 
                  fifelse(TMB_SCORE >= 10, "High (10-100)", "Low (<10)")),
  SIG_MMR = SIG_MMR,
  SIG_APOBEC = SIG_APOBEC,
  SIG_SMOKING = SIG_SMOKING
)]

sig_summary <- uh_sig[, .(
  MMR_Mean = mean(SIG_MMR, na.rm=TRUE),
  MMR_SD = sd(SIG_MMR, na.rm=TRUE),
  APOBEC_Mean = mean(SIG_APOBEC, na.rm=TRUE),
  APOBEC_SD = sd(SIG_APOBEC, na.rm=TRUE),
  Smoking_Mean = mean(SIG_SMOKING, na.rm=TRUE),
  Smoking_SD = sd(SIG_SMOKING, na.rm=TRUE)
), by=Group]

cat("\nMutational signature composition by TMB group:\n")
print(sig_summary)
fwrite(sig_summary, file.path(TBL_DIR, "Table6_ultra_high_TMB_summary.csv"))

# Survival for ultra-high TMB
surv_tmb_grp <- surv_data[TMB_SCORE >= 0]
surv_tmb_grp$TMB_GROUP <- factor(
  fifelse(surv_tmb_grp$TMB_SCORE >= 100, "Ultra-High (>100)",
          fifelse(surv_tmb_grp$TMB_SCORE >= 10, "High (10-100)", "Low (<10)")),
  levels = c("Low (<10)", "High (10-100)", "Ultra-High (>100)")
)

fit_tmb <- survfit(Surv(OS_MONTHS, OS_EVENT) ~ TMB_GROUP, data=surv_tmb_grp)
lr_tmb <- survdiff(Surv(OS_MONTHS, OS_EVENT) ~ TMB_GROUP, data=surv_tmb_grp)
cat(sprintf("TMB group log-rank p = %.2e\n", 1 - pchisq(lr_tmb$chisq, df=2)))

# Save individual survival fits for plotting
saveRDS(fit_pancan, file.path(OUT_DIR, "data", "fit_pancan_4group.rds"))
saveRDS(fit_tmb, file.path(OUT_DIR, "data", "fit_tmb_3group.rds"))
saveRDS(forest_data, file.path(OUT_DIR, "data", "forest_plot_data.rds"))
saveRDS(threshold_results, file.path(OUT_DIR, "data", "threshold_results.rds"))

cat("\n========== Analysis complete ==========\n")
cat(sprintf("Tables saved to: %s\n", TBL_DIR))
cat(sprintf("Key data saved to: %s/data/\n", OUT_DIR))

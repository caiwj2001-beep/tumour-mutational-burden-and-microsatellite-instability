#!/usr/bin/env Rscript
# ============================================================================
# 03_figure_generation.R
# TMB与MSI的精准分层 - Publication-Quality Figures (Lancet Oncology)
# All figures: TIFF 600dpi + PNG 300dpi
# ============================================================================

.libPaths(c("/home/caiwj2001/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(survival)
  library(gridExtra)
  library(scales)
  library(forestplot)
})

OUT_DIR <- "/home/caiwj2001/TMB与MSI的精准分层"
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, showWarnings=FALSE, recursive=TRUE)

# Lancet Oncology figure specs
LO_WIDTH_SINGLE <- 79   # mm, single column
LO_WIDTH_DOUBLE <- 168  # mm, double column
LO_DPI_TIFF <- 600
LO_DPI_PNG  <- 300

save_fig <- function(p, name, width_mm = LO_WIDTH_DOUBLE, height_mm = 150) {
  w_in <- width_mm / 25.4
  h_in <- height_mm / 25.4
  tiff(file.path(FIG_DIR, paste0(name, ".tiff")), 
       width=w_in, height=h_in, units="in", res=LO_DPI_TIFF, compression="lzw")
  print(p)
  dev.off()
  png(file.path(FIG_DIR, paste0(name, ".png")), 
      width=w_in, height=h_in, units="in", res=LO_DPI_PNG)
  print(p)
  dev.off()
  cat(sprintf("  Saved: %s.tiff and %s.png\n", name, name))
}

# Lancet Oncology theme
theme_lo <- theme_bw(base_size=8) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth=0.2, color="grey90"),
    axis.title = element_text(size=9, face="bold"),
    axis.text = element_text(size=7),
    legend.title = element_text(size=8),
    legend.text = element_text(size=7),
    plot.title = element_text(size=10, face="bold"),
    plot.subtitle = element_text(size=8, face="italic"),
    strip.text = element_text(size=8, face="bold"),
    strip.background = element_rect(fill="grey95")
  )

# Color palette
pal_4group <- c("TMB-L/MSS"="#4575B4", "TMB-L/MSI-H"="#91BFDB", 
                "TMB-H/MSS"="#FC8D59", "TMB-H/MSI-H"="#D73027")
pal_tmb3 <- c("Low (<10)"="#4575B4", "High (10-100)"="#FC8D59", "Ultra-High (>100)"="#D73027")

# Load data
final <- readRDS(file.path(OUT_DIR, "data", "merged_clinical_data.rds"))
fit_pancan <- readRDS(file.path(OUT_DIR, "data", "fit_pancan_4group.rds"))
fit_tmb <- readRDS(file.path(OUT_DIR, "data", "fit_tmb_3group.rds"))
forest_data <- readRDS(file.path(OUT_DIR, "data", "forest_plot_data.rds"))
threshold_results <- readRDS(file.path(OUT_DIR, "data", "threshold_results.rds"))

cat(sprintf("Loaded %d samples for figure generation\n", nrow(final)))

# ============================================================================
# Figure 1: Cancer-Specific TMB Thresholds vs Pan-Cancer TMB≥10
# ============================================================================
cat("\n--- Figure 1: Cancer-Specific TMB Thresholds ---\n")

fig1_data <- threshold_results[order(TMB_Median)]
fig1_data[, CANCER_TYPE := factor(CANCER_TYPE, levels=CANCER_TYPE)]

p1a <- ggplot(fig1_data, aes(x=CANCER_TYPE)) +
  geom_segment(aes(xend=CANCER_TYPE, y=TMB_P75, yend=TMB_P90), color="grey60", linewidth=1.5) +
  geom_point(aes(y=TMB_Median), color="#4575B4", size=2.5) +
  geom_point(aes(y=TMB_P75), color="#FC8D59", size=2) +
  geom_point(aes(y=TMB_Optimal), color="#D73027", size=3, shape=18) +
  geom_hline(yintercept=10, linetype="dashed", color="grey40", linewidth=0.5) +
  annotate("text", x=nrow(fig1_data)*0.85, y=10.5, label="TMB=10 (pan-cancer)", 
           size=2.5, color="grey40", hjust=1) +
  scale_y_log10(breaks=c(1,2,5,10,20,50), labels=c("1","2","5","10","20","50")) +
  labs(x="Cancer Type", y="TMB (mut/Mb, log scale)",
       title="Figure 1: Cancer-Specific TMB Thresholds",
       subtitle="Cancer-specific optimal (red), top-quartile (orange), median (blue) vs pan-cancer TMB=10") +
  theme_lo + theme(axis.text.x=element_text(angle=45, hjust=1, size=6))

save_fig(p1a, "Figure1_TMB_Thresholds", height_mm=140)

# ============================================================================
# Figure 2: Four-Group Stratification Prevalence
# ============================================================================
cat("\n--- Figure 2: Four-Group Prevalence ---\n")

final$GROUP4_CS <- factor(final$GROUP4_CS, 
                           levels=c("TMB-L/MSS", "TMB-L/MSI-H", "TMB-H/MSS", "TMB-H/MSI-H"))

fig2_data <- final[, .N, by=.(CANCER_TYPE, GROUP4_CS)]
ct_order <- final[, .(Total=.N), by=CANCER_TYPE][order(-Total)][Total>=200, CANCER_TYPE]
fig2_data <- fig2_data[CANCER_TYPE %in% ct_order]
fig2_data[, CANCER_TYPE := factor(CANCER_TYPE, levels=ct_order)]
fig2_data[, Pct := N / sum(N) * 100, by=CANCER_TYPE]

p2 <- ggplot(fig2_data, aes(x=CANCER_TYPE, y=Pct, fill=GROUP4_CS)) +
  geom_bar(stat="identity", position="stack", width=0.7) +
  scale_fill_manual(values=pal_4group, name="TMB/MSI Subtype") +
  scale_y_continuous(expand=c(0,0)) +
  labs(x="Cancer Type", y="Proportion (%)",
       title="Figure 2: TMB/MSI Subtype Distribution Across Cancer Types",
       subtitle="Four-group stratification using cancer-specific TMB thresholds") +
  theme_lo + theme(axis.text.x=element_text(angle=45, hjust=1, size=6),
                   legend.position="bottom")

save_fig(p2, "Figure2_FourGroup_Prevalence", height_mm=140)

# ============================================================================
# Figure 3: Kaplan-Meier OS by Four Groups
# ============================================================================
cat("\n--- Figure 3: Kaplan-Meier Survival Curves ---\n")

km_data <- data.frame(
  time = fit_pancan$time,
  surv = fit_pancan$surv,
  group = rep(gsub("GROUP4_CS=", "", names(fit_pancan$strata)), fit_pancan$strata)
)
km_data$group <- factor(km_data$group, levels=names(pal_4group))

# Risk table
risk_times <- c(0, 12, 24, 36, 48, 60)
risk_data <- data.frame()
for(g in levels(km_data$group)) {
  gdata <- km_data[km_data$group == g, ]
  for(rt in risk_times) {
    idx <- which.min(abs(gdata$time - rt))
    risk_data <- rbind(risk_data, data.frame(
      group = g, time = rt, n_risk = round(gdata$surv[idx] * fit_pancan$n[g]))
  )}
}

p3a <- ggplot(km_data, aes(x=time, y=surv, color=group)) +
  geom_step(linewidth=0.8) +
  scale_color_manual(values=pal_4group, name="") +
  scale_x_continuous(breaks=seq(0, 60, 12), limits=c(0, 60)) +
  scale_y_continuous(breaks=seq(0, 1, 0.2), limits=c(0, 1), labels=percent) +
  labs(x="Time (months)", y="Overall Survival",
       title="Figure 3: Overall Survival by TMB/MSI Subtype",
       subtitle="Pan-cancer Kaplan-Meier analysis (MSK-IMPACT 50K, N=49,158)") +
  theme_lo + theme(legend.position=c(0.75, 0.80))

p3b <- ggplot(risk_data, aes(x=time, y=group, label=n_risk)) +
  geom_text(size=2.5) +
  scale_x_continuous(breaks=risk_times, limits=c(0, 60)) +
  labs(x="", y="") +
  theme_lo + theme(axis.text.y=element_text(size=7),
                   panel.grid=element_blank(),
                   axis.ticks=element_blank())

p3 <- grid.arrange(p3a, p3b, ncol=1, heights=c(4, 1))
save_fig(p3, "Figure3_KM_FourGroup", height_mm=180)

# ============================================================================
# Figure 4: Ultra-High TMB Molecular Landscape
# ============================================================================
cat("\n--- Figure 4: Ultra-High TMB Characterization ---\n")

uh_data <- final[TMB_SCORE >= 100]
uh_data[, TMB_GROUP2 := fifelse(MSI_STATUS=="MSI-H", "MSI-H", "MSS")]

# 4a: TMB distribution by cancer type
p4a <- ggplot(uh_data, aes(x=reorder(CANCER_TYPE, CANCER_TYPE, function(x) -length(x)))) +
  geom_bar(aes(fill=CANCER_TYPE), show.legend=FALSE) +
  coord_flip() +
  scale_y_continuous(expand=c(0,0)) +
  labs(x="", y="Number of Cases",
       title="Figure 4: Ultra-High TMB (>100 mut/Mb) Molecular Landscape",
       subtitle="a) Distribution by cancer type") +
  theme_lo

# 4b: TMB vs MSI status scatter
p4b <- ggplot(uh_data, aes(x=TMB_SCORE, y=reorder(CANCER_TYPE, TMB_SCORE), color=MSI_STATUS)) +
  geom_jitter(size=1.5, alpha=0.7, width=0, height=0.2) +
  scale_color_manual(values=c("MSI-H"="#D73027", "MSS"="#4575B4"), name="MSI Status") +
  scale_x_log10() +
  labs(x="TMB (mut/Mb, log scale)", y="",
       subtitle="b) TMB values and MSI status") +
  theme_lo + theme(legend.position="bottom")

# 4c: Signature composition
final$TMB_GROUP3 <- factor(
  fifelse(final$TMB_SCORE >= 100, "Ultra-High (>100)",
          fifelse(final$TMB_SCORE >= 10, "High (10-100)", "Low (<10)")),
  levels=c("Low (<10)", "High (10-100)", "Ultra-High (>100)")
)

sig_long <- melt(as.data.table(final), 
                 id.vars="TMB_GROUP3",
                 measure.vars=c("SIG_MMR", "SIG_APOBEC", "SIG_SMOKING"),
                 variable.name="Signature", value.name="Contribution")

p4c <- ggplot(sig_long, aes(x=Signature, y=Contribution+0.001, fill=TMB_GROUP3)) +
  geom_boxplot(outlier.size=0.3, linewidth=0.3) +
  scale_fill_manual(values=pal_tmb3, name="TMB Group") +
  scale_y_log10(labels=comma) +
  labs(x="", y="Signature Contribution (log scale)",
       subtitle="c) Mutational signature composition by TMB group") +
  theme_lo + theme(legend.position="bottom")

p4 <- grid.arrange(p4a, p4b, p4c, ncol=1, heights=c(2.5, 2.5, 2))
save_fig(p4, "Figure4_UltraHigh_TMB", height_mm=280)

# ============================================================================
# Figure 5: TMB Distribution by Cancer Type
# ============================================================================
cat("\n--- Figure 5: TMB Distribution by Cancer Type ---\n")

top_cts <- final[, .N, by=CANCER_TYPE][order(-N)][1:20, CANCER_TYPE]
p5_data <- final[CANCER_TYPE %in% top_cts]
p5_data[, CANCER_TYPE := factor(CANCER_TYPE, 
                                 levels=p5_data[, .(Med=median(TMB_SCORE)), by=CANCER_TYPE][order(Med), CANCER_TYPE])]

p5 <- ggplot(p5_data, aes(x=CANCER_TYPE, y=TMB_SCORE+0.01)) +
  geom_violin(aes(fill=CANCER_TYPE), scale="width", show.legend=FALSE, alpha=0.7, linewidth=0.2) +
  geom_boxplot(width=0.15, outlier.size=0.3, linewidth=0.3, fill="white", alpha=0.5) +
  geom_hline(yintercept=10, linetype="dashed", color="red", linewidth=0.5) +
  annotate("text", x=18, y=11, label="TMB=10", color="red", size=2.5) +
  scale_y_log10(breaks=c(0.1,1,5,10,50,100,500), labels=c("0.1","1","5","10","50","100","500")) +
  coord_flip() +
  labs(x="", y="TMB (mut/Mb, log scale)",
       title="Figure 5: TMB Distribution Across Major Cancer Types",
       subtitle="Violin plot with boxplot overlay; dashed line indicates pan-cancer TMB=10 threshold") +
  theme_lo

save_fig(p5, "Figure5_TMB_Distribution", height_mm=180)

# ============================================================================
# Figure 6: Forest Plot of Cancer-Specific Cox Models
# ============================================================================
cat("\n--- Figure 6: Forest Plot ---\n")

forest_data <- forest_data[order(HR)]
forest_data[, CANCER_TYPE := factor(CANCER_TYPE, levels=CANCER_TYPE)]
forest_data[, CI_Text := sprintf("%.2f (%.2f–%.2f)", HR, CI_Lower, CI_Upper)]

p6 <- ggplot(forest_data, aes(x=HR, y=CANCER_TYPE)) +
  geom_vline(xintercept=1, linetype="dashed", color="grey50", linewidth=0.5) +
  geom_errorbarh(aes(xmin=CI_Lower, xmax=CI_Upper), height=0.2, linewidth=0.8) +
  geom_point(aes(color=Significant, size=N), shape=18) +
  scale_color_manual(values=c("Yes"="#D73027", "No"="grey60"), name="FDR<0.05") +
  scale_x_log10(breaks=c(0.5, 0.75, 1, 1.5, 2, 3)) +
  labs(x="Hazard Ratio (per log10 TMB increase, 95% CI)", y="",
       title="Figure 6: Cancer-Type-Specific TMB Survival Associations",
       subtitle="Multivariate Cox model adjusted for age and sex; significant (FDR<0.05) shown in red") +
  theme_lo

save_fig(p6, "Figure6_Forest_Plot", height_mm=220)

# ============================================================================
# Figure 7: Ultra-High TMB Survival
# ============================================================================
cat("\n--- Figure 7: TMB Group Survival ---\n")

km_tmb_data <- data.frame(
  time = fit_tmb$time,
  surv = fit_tmb$surv,
  group = rep(gsub("TMB_GROUP=", "", names(fit_tmb$strata)), fit_tmb$strata)
)
km_tmb_data$group <- factor(km_tmb_data$group, levels=names(pal_tmb3))

p7 <- ggplot(km_tmb_data, aes(x=time, y=surv, color=group)) +
  geom_step(linewidth=1) +
  scale_color_manual(values=pal_tmb3, name="TMB Group") +
  scale_x_continuous(breaks=seq(0, 60, 12), limits=c(0, 60)) +
  scale_y_continuous(breaks=seq(0, 1, 0.2), labels=percent) +
  labs(x="Time (months)", y="Overall Survival",
       title="Figure 7: Survival by TMB Stratum",
       subtitle="Ultra-high TMB (>100) vs High (10-100) vs Low (<10); pan-cancer KM") +
  theme_lo + theme(legend.position=c(0.75, 0.85))

save_fig(p7, "Figure7_TMB_Group_Survival", height_mm=150)

# ============================================================================
# Figure 8: Clinical Decision Framework
# ============================================================================
cat("\n--- Figure 8: Clinical Decision Framework ---\n")

# Summary heatmap
summ_data <- final[, .(
  N = .N,
  TMB_Median = median(TMB_SCORE),
  MSI_H_Pct = sum(MSI_STATUS=="MSI-H")/.N*100,
  TMB_H_Pct = sum(TMB_SCORE>=10)/.N*100,
  TMB_UH_Pct = sum(TMB_SCORE>=100)/.N*100
), by=CANCER_TYPE][N >= 200]

# Create clinical actionability matrix
summ_data[, Actionability := fifelse(MSI_H_Pct > 5 | TMB_H_Pct > 20, "High",
                                     fifelse(TMB_H_Pct > 5, "Moderate", "Limited"))]

p8 <- ggplot(summ_data, aes(x=TMB_H_Pct, y=MSI_H_Pct, size=N, color=Actionability)) +
  geom_point(alpha=0.7) +
  geom_text(aes(label=CANCER_TYPE), size=2, vjust=-1, show.legend=FALSE) +
  scale_color_manual(values=c("High"="#D73027", "Moderate"="#FC8D59", "Limited"="#4575B4")) +
  scale_size_continuous(range=c(2, 12), name="Sample Size") +
  labs(x="TMB-High Prevalence (%)", y="MSI-H Prevalence (%)",
       title="Figure 8: Clinical Decision Framework for TMB/MSI Testing",
       subtitle="Bubble plot of cancer types by biomarker prevalence; color indicates actionability for immunotherapy testing") +
  theme_lo

save_fig(p8, "Figure8_Clinical_Framework", height_mm=160)

# ============================================================================
# Extended Data Figures
# ============================================================================
cat("\n--- Extended Data Figures ---\n")

# ED Fig 1: MSI-H subgroup characterization
ed1 <- final[MSI_STATUS=="MSI-H"]
p_ed1 <- ggplot(ed1, aes(x=TMB_SCORE+0.01, fill=CANCER_TYPE)) +
  geom_histogram(bins=50, alpha=0.6) +
  geom_vline(xintercept=10, linetype="dashed", color="red") +
  scale_x_log10() +
  facet_wrap(~CANCER_TYPE, scales="free_y", ncol=4) +
  labs(x="TMB (mut/Mb)", y="Count",
       title="Extended Data Figure 1: TMB Distribution in MSI-H Tumors by Cancer Type") +
  theme_lo + theme(legend.position="none")
save_fig(p_ed1, "EDFig1_MSIH_TMB_Distribution", height_mm=200, width_mm=168)

# ED Fig 2: TMB-L/MSI-H discordant cases
tml_msih <- final[GROUP4_CS == "TMB-L/MSI-H"]
if(nrow(tml_msih) > 0) {
  p_ed2 <- ggplot(tml_msih, aes(x=CANCER_TYPE, y=TMB_SCORE)) +
    geom_jitter(aes(color=CANCER_TYPE), width=0.2, alpha=0.8, show.legend=FALSE) +
    geom_hline(yintercept=10, linetype="dashed") +
    labs(x="", y="TMB (mut/Mb)",
         title=sprintf("Extended Data Figure 2: TMB-L/MSI-H Discordant Cases (N=%d)", nrow(tml_msih))) +
    theme_lo + theme(axis.text.x=element_text(angle=45, hjust=1, size=6))
  save_fig(p_ed2, "EDFig2_TMB_L_MSIH", height_mm=120)
}

# ED Fig 3: Signature-TMB correlation
p_ed3 <- ggplot(final, aes(x=TMB_SCORE+0.01, y=SIG_MMR+0.01)) +
  geom_point(alpha=0.1, size=0.5) +
  geom_smooth(method="lm", se=TRUE, color="#D73027") +
  scale_x_log10() + scale_y_log10() +
  facet_wrap(~MSI_STATUS) +
  labs(x="TMB (mut/Mb)", y="MMR Signature Contribution",
       title="Extended Data Figure 3: Correlation Between TMB and MMR Mutational Signature",
       subtitle="Stratified by MSI status") +
  theme_lo
save_fig(p_ed3, "EDFig3_TMB_MMR_Correlation", height_mm=140)

# ED Fig 4: TMB by sample type
p_ed4 <- ggplot(final, aes(x=SAMPLE_TYPE, y=TMB_SCORE+0.01, fill=SAMPLE_TYPE)) +
  geom_boxplot(outlier.size=0.3, show.legend=FALSE) +
  scale_y_log10() +
  facet_wrap(~MSI_STATUS, scales="free_x") +
  labs(x="", y="TMB (mut/Mb)",
       title="Extended Data Figure 4: TMB by Sample Type and MSI Status") +
  theme_lo
save_fig(p_ed4, "EDFig4_TMB_SampleType", height_mm=120)

cat(sprintf("\n========== All figures saved to %s ==========\n", FIG_DIR))
cat(sprintf("Total figures: 8 main + %d extended data\n", 4))

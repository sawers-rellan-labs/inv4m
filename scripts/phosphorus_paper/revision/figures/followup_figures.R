#!/usr/bin/env Rscript
# S10 Fig (leaf-age score, interaction against leaf and low-P effects) and S11 Fig (P1BS in promoters)
# redrawn in the common style of the paper from the tables the two follow-up analyses saved
# (followup_analyses/scripts/age_vs_amplification.R and p1bs_enrichment.R). No model is refitted here.
#
# usage: Rscript followup_figures.R <age_vs_amplification.rds> <gene_effects_and_classes.csv[.gz]>
#                                   <p1bs_by_lowP_effect.csv> <p1bs_enrichment.csv> <p1bs_positions.csv> <out dir>
suppressMessages({library(ggplot2); library(cowplot)})
a <- commandArgs(trailingOnly = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(here, "paper_style.R"))
out <- a[6]; dir.create(out, showWarnings = FALSE, recursive = TRUE)

W <- 11                      # canvas, inches; printed at the full text width
S  <- function(what) style_pt(what, W)
MM <- function(what) style_mm(what, W)
k  <- style_k(W)
th <- theme_paper(W) + theme(legend.key.height = unit(0.9 * S("legend"), "pt"),
                             legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
                             legend.justification = c(0, 1), plot.title.position = "plot",
                             plot.margin = margin(4 * k, 6 * k, 3 * k, 8 * k))
letters_grid <- function(..., widths, labels) plot_grid(..., nrow = 1, rel_widths = widths, labels = labels,
                                                        label_size = S("letter"), label_fontface = "bold",
                                                        label_x = 0, label_y = 1, hjust = -0.15, vjust = 1.1)

## ---------------------------------------------------------------------------------------------- S10 Fig
x  <- readRDS(a[1]); tg <- x$tg; est <- x$est
tg$trt <- factor(as.character(tg$trt), names(PAL_TREATMENT))
B  <- read.csv(a[2])[, c("leaf", "P", "int")]
dg <- position_dodge(0.15)
pA <- ggplot(tg, aes(leaf, apparent_leaf, colour = trt)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2, linewidth = 0.35 * k) +
  geom_line(aes(group = plant), alpha = 0.35, linewidth = 0.3 * k) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.12, position = dg, linewidth = 0.4 * k) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.7 * k, position = dg) +
  stat_summary(fun = mean, geom = "point", size = 1.7 * k, position = dg) +
  scale_colour_manual(values = PAL_TREATMENT, name = NULL) +
  labs(x = "Leaf position", y = "Apparent leaf age\n(position of a matching +P leaf)",
       title = "Leaf-age score") +
  th + theme(legend.position = c(0.03, 1))
set.seed(20261212)
df <- B[sample(nrow(B), 12000), ]
mk <- function(xv, slope, xl, tt) ggplot(df, aes(.data[[xv]], int)) +
  geom_point(size = 0.4 * k, alpha = 0.25, colour = "grey30", stroke = 0) +
  geom_abline(slope = slope, intercept = 0, colour = "black", linewidth = 0.55 * k) +
  coord_cartesian(xlim = quantile(B[, xv], c(0.002, 0.998)), ylim = quantile(B[, "int"], c(0.002, 0.998))) +
  labs(x = xl, y = "Leaf × P interaction\n(log2 FC per leaf)", title = tt) + th
pB <- mk("leaf", est["a_leaf"], "Leaf effect (log2 FC per leaf)", "Interaction and leaf effect")
pC <- mk("P", est["b_P"], "Low-P effect (log2 FC)", "Interaction and low-P effect")
ggsave(file.path(out, "Figure_S10.png"), letters_grid(pA, pB, pC, widths = c(1, 1, 1), labels = c("A", "B", "C")),
       width = W, height = 4.0, dpi = 300, bg = "white")

## ---------------------------------------------------------------------------------------------- S11 Fig
dose <- read.csv(a[3]); res <- read.csv(a[4]); pp <- read.csv(a[5])
kinds <- c("P1BS (GNATATNC)" = "purple4", "Control motifs" = "grey65")
dose$bin  <- factor(dose$bin, unique(dose$bin))
dose$kind <- factor(ifelse(dose$motif == "P1BS", names(kinds)[1], names(kinds)[2]), names(kinds))
qA <- ggplot(dose, aes(bin, pct, group = motif, colour = kind)) +
  geom_line(aes(linewidth = kind)) + geom_point(data = dose[dose$motif == "P1BS", ], size = 1.3 * k) +
  geom_errorbar(data = dose[dose$motif == "P1BS", ], aes(ymin = pct - se, ymax = pct + se), width = 0.15, linewidth = 0.4 * k) +
  scale_colour_manual(values = kinds, name = NULL) +
  scale_linewidth_manual(values = c(0.7, 0.3) * k, guide = "none") +
  labs(x = "Low-P effect (log2 FC; FDR < 0.05)", y = "Promoters with at least one site (%)",
       title = "Sites by low-P response") +
  th + theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = c(0.03, 1))
sets7 <- unique(res$set)[1:7]
fr <- res[res$set %in% sets7 & res$window == "1 kb" & res$motif != "P1BS, two or more sites", ]
fr$set  <- factor(gsub(" x ", " \u00d7 ", fr$set), gsub(" x ", " \u00d7 ", rev(sets7)))
fr$kind <- factor(ifelse(fr$motif == "P1BS", names(kinds)[1], names(kinds)[2]), names(kinds))
qB <- ggplot(fr, aes(or_gc_adjusted, set, colour = kind)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50", linewidth = 0.35 * k) +
  geom_point(data = fr[fr$motif != "P1BS", ], size = 0.9 * k, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  geom_errorbar(data = fr[fr$motif == "P1BS", ], aes(xmin = or_lo, xmax = or_hi), width = 0.2, linewidth = 0.4 * k, orientation = "y") +
  geom_point(data = fr[fr$motif == "P1BS", ], size = 1.6 * k) + scale_x_log10() +
  scale_colour_manual(values = kinds, guide = "none") +
  labs(x = "Odds ratio against other expressed\ngenes (adjusted for promoter GC)", y = NULL, title = "Enrichment by gene set") +
  th + theme(axis.title.x = element_text(hjust = 1))
groups <- c("Low P: strongly induced" = "purple4", "All other expressed genes" = "grey50")
pp$group <- factor(pp$group, names(groups))
qC <- ggplot(pp, aes(mid, per_gene, colour = group)) + geom_line(linewidth = 0.6 * k) +
  scale_colour_manual(values = groups, name = NULL) +
  labs(x = "Position from the\ntranscription start (bp)", y = "P1BS per gene per 100 bp", title = "Position of the sites") +
  th + theme(legend.position = c(0.03, 1))
ggsave(file.path(out, "Figure_S11.png"), letters_grid(qA, qB, qC, widths = c(1, 1.35, 1), labels = c("A", "B", "C")),
       width = W, height = 4.0, dpi = 300, bg = "white")
cat("done\n")

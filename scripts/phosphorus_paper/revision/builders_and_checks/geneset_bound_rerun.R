# Response of gene sets to low P by genotype (plant-level mixed model), for the gene sets of the rerun.
# Same model as inv4m_reanalysis/scripts/13_final_model.R part C. The first row reproduces the 34-gene row.
# Usage: Rscript geneset_bound_rerun.R <final_lab_counts dir> <psr34.csv> <minusP_0016036_genes.csv> <effects.csv.gz> <out.csv>
suppressMessages(library(nlme))
a <- commandArgs(TRUE)
E <- readRDS(file.path(a[1], "final_normalized_expression_logCPM.rds"))
lib <- read.csv(file.path(a[1], "final_libraries_42.csv"), stringsAsFactors = FALSE)
stopifnot(all(lib$library %in% colnames(E))); E <- E[, lib$library]
dd <- lib; dd$plant <- factor(dd$plant)
dd$leaf_c <- dd$leaf - mean(dd$leaf); dd$row_c <- dd$Plot_Row - mean(dd$Plot_Row)
dd$p <- ifelse(dd$Treatment == "-P", 0.5, -0.5); dd$g <- ifelse(dd$Genotype == "Inv4m", 0.5, -0.5)
psr34 <- read.csv(a[2])$gene; psr30 <- read.csv(a[3])$gene
eff <- read.csv(gzfile(a[4])); eff <- eff[eff$predictor == "-P" & eff$is_strong_DEG, ]
full <- read.csv(file.path(a[1], "final_gene_effects_all.csv"))
up526 <- full$gene[full$P_fdr < 0.05 & full$P > 1.5]; dn112 <- full$gene[full$P_fdr < 0.05 & full$P < -1.5]
sets <- list(PSR_table_34 = psr34, PSR_rerun_30 = psr30, P_up_strong_526 = up526,
             P_up_strong_on_chromosomes_524 = eff$gene[eff$logFC > 0], P_down_strong_112 = dn112,
             P_down_strong_on_chromosomes = eff$gene[eff$logFC < 0])
score <- function(s) {
  gs <- intersect(sets[[s]], rownames(E)); z <- dd; z$y <- colMeans(E[gs, , drop = FALSE])
  mm <- lme(y ~ row_c + leaf_c * p + g * p + g * leaf_c, random = ~ 1 | plant, data = z, method = "REML", control = lmeControl(opt = "optim"))
  tb <- summary(mm)$tTable; b <- fixef(mm); k <- "p:g"; dfk <- tb[k, "DF"]
  pc <- b["p"] - 0.5 * b[k]; pi <- b["p"] + 0.5 * b[k]
  lo <- tb[k, "Value"] - qt(.975, dfk) * tb[k, "Std.Error"]; hi <- tb[k, "Value"] + qt(.975, dfk) * tb[k, "Std.Error"]
  data.frame(set = s, n = length(gs), P_in_CTRL = pc, P_in_Inv4m = pi, PxG = tb[k, "Value"], lo95 = lo, hi95 = hi, df = dfk, p = tb[k, "p-value"],
             ratio_pct = 100 * pi / pc, ratio_lo = 100 * (pc + ifelse(pc > 0, lo, hi)) / pc, ratio_hi = 100 * (pc + ifelse(pc > 0, hi, lo)) / pc)
}
st <- do.call(rbind, lapply(names(sets), score)); rownames(st) <- NULL
print(format(st, digits = 3), row.names = FALSE)
write.csv(st, a[5], row.names = FALSE)

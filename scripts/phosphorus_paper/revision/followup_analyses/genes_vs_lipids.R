# Follow-up analysis 3: genes against lipids measured in the same leaf samples
#
# Each leaf sample (tube) was split for RNA-seq and lipid profiling, so the two layers can be compared sample by sample.
#   1. Is the lipid response to low phosphorus amplified with leaf age in the same proportion as the transcript response?
#      (regression of the leaf x P coefficient on the leaf and low-P coefficients across 132 lipids, as in analysis 1)
#   2. Within the same treatment, leaf stage and genotype, do samples with a stronger transcript starvation response
#      carry more remodelled lipids? (indices, design-adjusted correlations, mixed models with the plant as random effect)
#   3. The gene and lipid pairs that the Discussion links (pah1 and polyunsaturated TG, peamt2 and PC34:2, ...).
#   4. Gene set and lipid set tests of the same question (limma fry with the plant as block).
#
# Usage: Rscript genes_vs_lipids.R <RNA voom object .rds> <lipid_model_inputs_rerun.rds> <gene effects table .csv>
#                                  <gene_sets.rds> <output folder> [<interaction_decomposition.csv of analysis 1>]
suppressMessages({library(limma); library(edgeR); library(nlme); library(ggplot2)})
args <- commandArgs(TRUE)
v <- readRDS(args[1]); L <- readRDS(args[2]); eff <- read.csv(args[3]); sets <- readRDS(args[4]); out <- args[5]
dec1 <- if (length(args) > 5) read.csv(args[6]) else NULL
dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(1)
se_of <- function(fit, coef) fit$stdev.unscaled[, coef] * sqrt(fit$s2.post)
bh <- function(p) p.adjust(p, "BH")

## ------------------------------------------------------------------ 0. the two models as in the figures
# lipids: 43 samples, 12 plants, 132 lipids (voom on scaled ion fractions, plant as block, robust eBayes)
d <- L$d; d$plant <- factor(d$rowid); Dl <- L$design
vl <- voom(L$y_ion, design = Dl, normalize.method = "none", plot = FALSE)
fit_l <- function(vv, D, block) {
  cf <- duplicateCorrelation(vv, D, block = block)$consensus.correlation
  eBayes(lmFit(vv, D, block = block, correlation = cf), robust = TRUE)
}
fl <- fit_l(vl, Dl, d$plant)
cL <- "leaf_tissue_c"; cP <- "Treatment-P"; cI <- "leaf_tissue_c:Treatment-P"
get3 <- function(f) {
  b <- f$coefficients[, c(cL, cP, cI)]; s <- sapply(c(cL, cP, cI), function(k) se_of(f, k))
  r <- cov2cor(f$cov.coefficients)[c(cL, cP, cI), c(cL, cP, cI)]
  colnames(b) <- colnames(s) <- c("leaf", "P", "int"); dimnames(r) <- list(colnames(b), colnames(b))
  list(B = b, SE = s, R = r)
}
g3 <- get3(fl); Bl <- g3$B
fdr_l <- sapply(c(cL, cP, cI), function(k) bh(fl$p.value[, k])); colnames(fdr_l) <- colnames(Bl)
cat("lipids:", nrow(Bl), " samples:", ncol(vl), " plants:", nlevels(d$plant), " FDR<0.05 leaf / P / int:", colSums(fdr_l < 0.05), "\n")
lip <- data.frame(lipid = rownames(Bl), class = sub("_.*", "", rownames(Bl)), Bl, se = g3$SE, fdr = fdr_l, row.names = NULL)

## ------------------------------------------------------------------ 1. is the lipid response amplified with leaf age?
eiv <- function(B, SE, Rerr) {
  S <- cov(B); E <- matrix(0, 3, 3, dimnames = dimnames(S))
  for (i in 1:3) for (j in 1:3) E[i, j] <- mean(SE[, i] * SE[, j]) * Rerr[i, j]
  Tm <- S - E; x <- c("leaf", "P")
  beta <- solve(Tm[x, x], Tm[x, "int"])
  r2 <- as.numeric(t(beta) %*% Tm[x, x] %*% beta) / Tm["int", "int"]
  nv <- coef(lm(B[, "int"] ~ B[, "leaf"] + B[, "P"]))
  c(a_leaf = unname(beta[1]), b_P = unname(beta[2]), R2_both = r2,
    R2_leaf_alone = Tm["leaf", "int"]^2 / (Tm["leaf", "leaf"] * Tm["int", "int"]),
    R2_P_alone = Tm["P", "int"]^2 / (Tm["P", "P"] * Tm["int", "int"]),
    b_P_only = Tm["P", "int"] / Tm["P", "P"],
    cor_true_leaf_P = Tm["leaf", "P"] / sqrt(Tm["leaf", "leaf"] * Tm["P", "P"]),
    share_int_var_true = Tm["int", "int"] / S["int", "int"], naive_a = unname(nv[2]), naive_b = unname(nv[3]))
}
est <- eiv(g3$B, g3$SE, g3$R)
jk <- t(sapply(levels(d$plant), function(p) {
  k <- d$plant != p
  g <- get3(fit_l(vl[, k], Dl[k, ], droplevels(d$plant[k]))); eiv(g$B, g$SE, g$R)
}))
n <- nrow(jk); jk_se <- sqrt((n - 1) / n * colSums(sweep(jk, 2, colMeans(jk))^2))
dec <- data.frame(quantity = names(est), lipids = est, jackknife_se = jk_se[names(est)])
if (!is.null(dec1)) dec$transcripts <- dec1$estimate[match(dec$quantity, dec1$quantity)]
if (!is.null(dec1)) dec$transcripts_se <- dec1$jackknife_se[match(dec$quantity, dec1$quantity)]
write.csv(dec, file.path(out, "lipid_interaction_decomposition.csv"), row.names = FALSE)
cat("\n== lipids: interaction = a x leaf effect + b x low-P effect (132 lipids, corrected for estimation error)\n")
print(format(dec, digits = 3), row.names = FALSE)
# the same, restricted to the lipids that respond to low P: size of the low-P effect at leaf 1 and at leaf 4
sgP <- fdr_l[, "P"] < 0.05
amp <- function(B, k) { s <- sign(B[k, "P"]); c(leaf1 = mean(s * (B[k, "P"] - 1.5 * B[k, "int"])), leaf4 = mean(s * (B[k, "P"] + 1.5 * B[k, "int"]))) }
a_all <- amp(Bl, sgP)
a_jk <- t(sapply(levels(d$plant), function(p) { k <- d$plant != p; amp(get3(fit_l(vl[, k], Dl[k, ], droplevels(d$plant[k])))$B, sgP) }))
a_ratio <- a_all["leaf4"] / a_all["leaf1"]; r_jk <- a_jk[, "leaf4"] / a_jk[, "leaf1"]
cat(sprintf("\n%d low-P responsive lipids: mean size of the low-P effect %.2f log2 at leaf 1 and %.2f at leaf 4 (ratio %.2f, jackknife se %.2f)\n",
            sum(sgP), a_all["leaf1"], a_all["leaf4"], a_ratio, sqrt((n - 1) / n * sum((r_jk - mean(r_jk))^2))))
write.csv(data.frame(n_lipids = sum(sgP), leaf1 = a_all["leaf1"], leaf4 = a_all["leaf4"], ratio = a_ratio,
                     ratio_jackknife_se = sqrt((n - 1) / n * sum((r_jk - mean(r_jk))^2))),
          file.path(out, "lipid_lowP_effect_by_leaf.csv"), row.names = FALSE)
write.csv(lip, file.path(out, "lipid_effects_three_coefficients.csv"), row.names = FALSE)

## ------------------------------------------------------------------ 1b. the same question on indices, all samples of each layer
z <- function(E) (E - rowMeans(E)) / apply(E, 1, sd)
upL <- rownames(Bl)[fdr_l[, "P"] < 0.05 & Bl[, "P"] > 0]; dnL <- rownames(Bl)[fdr_l[, "P"] < 0.05 & Bl[, "P"] < 0]
frac_all <- sweep(L$y_ion$counts, 2, colSums(L$y_ion$counts), "/"); cls <- sub("_.*", "", rownames(frac_all))
phospho <- c("PC", "PE", "PG", "PI", "LPC", "LPE"); glyco <- c("MGDG", "DGDG", "SQDG", "DGGA")
csum_all <- function(k) log2(colSums(frac_all[cls %in% k, , drop = FALSE]))
eP <- eff[eff$predictor == "-P", ]
induced <- eP$gene[eP$is_strong_DEG & eP$logFC > 0 & eP$CHR %in% 1:10]
la <- data.frame(plant = d$plant, leaf_c = Dl[, cL], P = Dl[, cP], geno = Dl[, "GenotypeINV4M"], row = Dl[, "Plot_Row"], batch = Dl[, "run_batch"],
                 lipid_remodelling = colMeans(z(vl$E)[upL, ]) - colMeans(z(vl$E)[dnL, ]),
                 lipid_glyco_to_phospho = csum_all(glyco) - csum_all(phospho), lipid_TG_share = csum_all("TG"))
ra <- data.frame(plant = factor(v$targets$row), leaf_c = v$design[, cL], P = v$design[, cP], geno = v$design[, "GenotypeInv4m"], row = v$design[, "Plot_Row"],
                 rna_starvation = colMeans(z(v$E)[induced, ]))
idx_model <- function(dd, y, batch) {
  f <- lme(as.formula(paste(y, "~ leaf_c * P + geno + row", if (batch) "+ batch" else "")), random = ~ 1 | plant, data = dd, control = lmeControl(opt = "optim"))
  b <- fixef(f); V <- vcov(f); k <- c("P", "leaf_c:P")
  at <- function(x) { w <- c(1, x); c(sum(w * b[k]), sqrt(as.numeric(t(w) %*% V[k, k] %*% w))) }
  l1 <- at(-1.5); l4 <- at(1.5); tt <- summary(f)$tTable
  data.frame(index = y, samples = nrow(dd), plants = nlevels(dd$plant), lowP_effect = b["P"], lowP_se = sqrt(V["P", "P"]),
             interaction_per_leaf = b["leaf_c:P"], interaction_se = sqrt(V["leaf_c:P", "leaf_c:P"]), interaction_p = tt["leaf_c:P", "p-value"],
             lowP_at_leaf1 = l1[1], se_leaf1 = l1[2], lowP_at_leaf4 = l4[1], se_leaf4 = l4[2],
             relative_amplification_per_leaf = b["leaf_c:P"] / b["P"], row.names = NULL)
}
im <- rbind(idx_model(ra, "rna_starvation", FALSE), idx_model(la, "lipid_remodelling", TRUE),
            idx_model(la, "lipid_glyco_to_phospho", TRUE), idx_model(la, "lipid_TG_share", TRUE))
write.csv(im, file.path(out, "index_interaction_models.csv"), row.names = FALSE)
cat("\n== indices, all samples of each layer: low-P effect by leaf (mixed model, plant random)\n"); print(format(im, digits = 3), row.names = FALSE)

## ------------------------------------------------------------------ 2. samples measured in both layers
tg <- v$targets
both <- intersect(d$tube_n, tg$tube_n)
il <- match(both, d$tube_n); ir <- match(both, tg$tube_n)
stopifnot(all(d$rowid[il] == tg$row[ir]), all(as.character(d$Treatment[il]) == as.character(tg$Treatment[ir])),
          all(as.character(d$leaf_tissue[il]) == as.character(tg$leaf_tissue[ir])))
m <- data.frame(tube = both, plant = factor(d$rowid[il]), trt = factor(as.character(d$Treatment[il]), levels = c("+P", "-P")),
                leaf = as.numeric(as.character(d$leaf_tissue[il])), geno = toupper(as.character(d$Genotype[il])),
                run_batch = d$run_batch[il])
cat("\nsamples with RNA and lipids:", nrow(m), " plants:", nlevels(m$plant), "\n"); print(table(m$trt, m$leaf))
Dm <- Dl[il, ]                                         # design of the lipid model (includes the run batch)
Dcell <- model.matrix(~ 0 + interaction(m$trt, factor(m$leaf)) + Dm[, "run_batch"] + Dm[, "GenotypeINV4M"] + Dm[, "Plot_Row"])
El <- vl$E[, il]; Er <- v$E[, ir]

# transcript indices (mean of gene-wise z scores; z over all RNA libraries)
Zr <- z(v$E)[, ir]; Zl <- z(vl$E)[, il]
repressed <- eP$gene[eP$is_strong_DEG & eP$logFC < 0 & eP$CHR %in% 1:10]
eI <- eff[eff$predictor == "Leaf:-P", ]
int_pos <- eI$gene[eI$is_strong_DEG & eI$logFC > 0 & eI$CHR %in% 1:10]; int_neg <- eI$gene[eI$is_strong_DEG & eI$logFC < 0 & eI$CHR %in% 1:10]
cat("strongly induced:", length(induced), " repressed:", length(repressed), " leaf x P pos / neg:", length(int_pos), length(int_neg), "\n")
psr <- intersect(sets[[grep("phosphate starvation", names(sets))]], induced)
gsets <- list("Strongly induced by low P" = induced, "Strongly repressed by low P" = repressed,
              "Positive leaf x P" = int_pos, "Negative leaf x P" = int_neg,
              "PSR GO set (GO:0016036)" = sets[[grep("phosphate starvation", names(sets))]],
              "Photosynthesis index genes" = sets[[grep("Photosynthesis index", names(sets))]],
              "Senescence hub genes" = sets[[grep("Senescence hub", names(sets))]])
gsets <- lapply(gsets, intersect, rownames(v$E))
m$rna_starvation <- colMeans(Zr[induced, ])
m$rna_psr_go <- colMeans(Zr[psr, ])
m$rna_photosynthesis <- colMeans(Zr[gsets[["Photosynthesis index genes"]], ])
m$rna_senescence <- colMeans(Zr[gsets[["Senescence hub genes"]], ])
# lipid indices
cat("lipids up / down under low P:", length(upL), length(dnL), "\n")
m$lipid_remodelling <- colMeans(Zl[upL, ]) - colMeans(Zl[dnL, ])
frac <- frac_all[, il]
csum <- function(k) log2(colSums(frac[cls %in% k, , drop = FALSE]))
m$lipid_glyco_to_phospho <- csum(glyco) - csum(phospho)
m$lipid_TG_share <- csum("TG")
classes <- sapply(c("TG", "DG", "PC", "PE", "PG", "MGDG", "DGDG", "SQDG", "DGGA", "LPC", "LPE"), csum)
colnames(classes) <- paste0(colnames(classes), "_total"); classes <- cbind(classes, phospholipid_total = csum(phospho))

# association of y (lipid side) with x (transcript side): raw, within treatment, design-adjusted
resid_on <- function(y, D) lm.fit(D, y)$residuals
assoc <- function(x, y) {
  r_raw <- cor(x, y)
  r_wt <- cor(resid_on(x, model.matrix(~ m$trt)), resid_on(y, model.matrix(~ m$trt)))
  rx <- resid_on(x, Dm); ry <- resid_on(y, Dm); r_adj <- cor(rx, ry)
  rxc <- resid_on(x, Dcell); ryc <- resid_on(y, Dcell); r_cell <- cor(rxc, ryc)
  dd <- data.frame(y = as.numeric(scale(y)), x = as.numeric(scale(x)), plant = m$plant, Dm[, -1]); names(dd) <- make.names(names(dd))
  f <- tryCatch(lme(as.formula(paste("y ~ x +", paste(setdiff(names(dd), c("y", "x", "plant")), collapse = " + "))), random = ~ 1 | plant, data = dd,
                    control = lmeControl(opt = "optim")), error = function(e) NULL)
  tt <- if (is.null(f)) c(NA, NA, NA, NA, NA) else summary(f)$tTable["x", ]
  # between and within plants, after the design
  pm_x <- tapply(rx, m$plant, mean); pm_y <- tapply(ry, m$plant, mean)
  wx <- rx - pm_x[as.character(m$plant)]; wy <- ry - pm_y[as.character(m$plant)]
  c(r_raw = r_raw, r_within_treatment = r_wt, r_design_adjusted = r_adj, r_cell_means_adjusted = r_cell,
    lme_slope = unname(tt[1]), lme_se = unname(tt[2]), lme_df = unname(tt[3]), lme_p = unname(tt[5]),
    r_between_plants = cor(pm_x, pm_y), r_within_plants = cor(wx, wy))
}
idx_pairs <- expand.grid(transcript = c("rna_starvation", "rna_psr_go", "rna_photosynthesis", "rna_senescence"),
                         lipid = c("lipid_remodelling", "lipid_glyco_to_phospho", "lipid_TG_share"), stringsAsFactors = FALSE)
idx <- cbind(idx_pairs, t(mapply(function(a, b) assoc(m[[a]], m[[b]]), idx_pairs$transcript, idx_pairs$lipid)))
rownames(idx) <- NULL
write.csv(idx, file.path(out, "index_associations.csv"), row.names = FALSE)
cat("\n== indices in the", nrow(m), "samples measured in both layers (design-adjusted: lipid model design, 9 columns)\n")
print(format(idx, digits = 2), row.names = FALSE)
write.csv(m, file.path(out, "indices_by_sample.csv"), row.names = FALSE)

## ------------------------------------------------------------------ 3. gene and lipid pairs named in the manuscript
lv <- function(nm) if (nm %in% colnames(classes)) classes[, nm] else El[nm, ]
pairs <- read.csv(text = "symbol,gene,lipid,expected,link
pah1,Zm00001eb289800,TG_54_9,+,phosphatidate phosphatase: diacylglycerol for TG
pah1,Zm00001eb289800,TG_52_6,+,phosphatidate phosphatase: diacylglycerol for TG
pah1,Zm00001eb289800,TG_total,+,phosphatidate phosphatase: diacylglycerol for TG
pah1,Zm00001eb289800,DG_total,+,phosphatidate phosphatase: product
PDAT (Zm00001eb314300),Zm00001eb314300,TG_54_9,+,acyl transfer from phospholipid to TG
PDAT (Zm00001eb314300),Zm00001eb314300,TG_total,+,acyl transfer from phospholipid to TG
PDAT (Zm00001eb100310),Zm00001eb100310,TG_54_9,+,acyl transfer from phospholipid to TG
PDAT (Zm00001eb100310),Zm00001eb100310,TG_total,+,acyl transfer from phospholipid to TG
DGAT (Zm00001eb295350),Zm00001eb295350,TG_total,+,last step of TG synthesis
pld16,Zm00001eb339870,PC_total,-,phospholipase D: substrate
pld16,Zm00001eb339870,PE_total,-,phospholipase D: substrate
pld16,Zm00001eb339870,TG_total,+,phospholipid breakdown feeding TG
plc6,Zm00001eb063230,PC_total,-,phospholipase C: substrate
plc6,Zm00001eb063230,PE_total,-,phospholipase C: substrate
plc6,Zm00001eb063230,DG_total,+,phospholipase C: product
gpx1,Zm00001eb241920,phospholipid_total,-,glycerophosphodiester phosphodiesterase: phospholipid breakdown
peamt2,Zm00001eb294690,PC_34_2,+,phosphocholine synthesis for PC
peamt2,Zm00001eb294690,PC_total,+,phosphocholine synthesis for PC
mgd2,Zm00001eb034810,MGDG_total,+,MGDG synthase
mgd2,Zm00001eb034810,DGDG_total,+,MGDG synthase: substrate for DGDG
mgd3,Zm00001eb258130,MGDG_total,+,MGDG synthase
mgd3,Zm00001eb258130,DGDG_total,+,MGDG synthase: substrate for DGDG
dgd1,Zm00001eb083520,DGDG_total,+,DGDG synthase
sqd1,Zm00001eb347070,SQDG_total,+,UDP-sulfoquinovose synthase
sqd2,Zm00001eb297970,SQDG_total,+,sulfoquinovosyl transferase
sqd2,Zm00001eb297970,DGGA_total,+,SQD2 also makes glucuronosyl diacylglycerol
sqd3,Zm00001eb335670,SQDG_total,+,sulfoquinovosyl transferase
sqd3,Zm00001eb335670,DGGA_total,+,SQD2 also makes glucuronosyl diacylglycerol", stringsAsFactors = FALSE)
stopifnot(all(pairs$gene %in% rownames(Er)), all(pairs$lipid %in% c(colnames(classes), rownames(El))))
pr <- cbind(pairs, t(mapply(function(g, l) assoc(Er[g, ], lv(l)), pairs$gene, pairs$lipid)))
pr$lme_fdr <- bh(pr$lme_p); rownames(pr) <- NULL
pr$sign_as_expected <- ifelse(pr$expected == "+", pr$r_design_adjusted > 0, pr$r_design_adjusted < 0)
write.csv(pr, file.path(out, "named_gene_lipid_pairs.csv"), row.names = FALSE)
cat("\n== named gene and lipid pairs\n")
print(format(pr[, c("symbol", "lipid", "expected", "r_raw", "r_within_treatment", "r_design_adjusted", "r_cell_means_adjusted", "lme_slope", "lme_p", "lme_fdr")], digits = 2), row.names = FALSE)
cat("pairs with the expected sign after design adjustment:", sum(pr$sign_as_expected), "of", nrow(pr), "\n")

## ------------------------------------------------------------------ 4. set tests with the plant as block
# 4a. genes: expression ~ design + run batch + lipid remodelling index (30 samples)
vr <- v[, ir]
Dg <- cbind(Dm, lipid_index = as.numeric(scale(m$lipid_remodelling)))
cg <- duplicateCorrelation(vr, Dg, block = m$plant)$consensus.correlation
fg <- eBayes(lmFit(vr, Dg, block = m$plant, correlation = cg), robust = TRUE)
tg_tab <- topTable(fg, coef = "lipid_index", number = Inf, sort.by = "P")
cat("\n== genes associated with the lipid remodelling index beyond the design: FDR<0.05:", sum(tg_tab$adj.P.Val < 0.05),
    " FDR<0.10:", sum(tg_tab$adj.P.Val < 0.10), " (within-plant correlation", round(cg, 3), ")\n")
sym <- eP$locus_label[match(rownames(tg_tab), eP$gene)]
tg_out <- data.frame(gene = rownames(tg_tab), symbol = sym, tg_tab[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")],
                     lowP_logFC = eP$logFC[match(rownames(tg_tab), eP$gene)], strongly_induced = rownames(tg_tab) %in% induced)
write.csv(tg_out, gzfile(file.path(out, "genes_by_lipid_remodelling_index.csv.gz")), row.names = FALSE)
print(format(head(tg_out, 15), digits = 3), row.names = FALSE)
fr_g <- fry(vr, index = ids2indices(gsets, rownames(vr)), design = Dg, contrast = ncol(Dg), block = m$plant, correlation = cg, sort = "none")
fr_g$mean_t <- sapply(gsets, function(g) mean(fg$t[g, "lipid_index"])); fr_g$set <- rownames(fr_g)
# competitive view: are the set's t statistics higher than those of the other genes? (rank test; genes are not independent)
fr_g$share_positive_t <- sapply(gsets, function(g) mean(fg$t[g, "lipid_index"] > 0)); fr_g$share_positive_t_all_genes <- mean(fg$t[, "lipid_index"] > 0)
write.csv(fr_g, file.path(out, "gene_sets_by_lipid_remodelling_index.csv"), row.names = FALSE)
cat("\n== gene sets against the lipid remodelling index (fry, plant as block)\n"); print(format(fr_g[, c("set", "NGenes", "Direction", "PValue", "FDR", "PValue.Mixed", "mean_t", "share_positive_t")], digits = 3), row.names = FALSE)

# 4b. lipids: abundance ~ design + transcript starvation index (30 samples)
vls <- vl[, il]
Dx <- cbind(Dm, rna_index = as.numeric(scale(m$rna_starvation)))
cl <- duplicateCorrelation(vls, Dx, block = m$plant)$consensus.correlation
fx <- eBayes(lmFit(vls, Dx, block = m$plant, correlation = cl), robust = TRUE)
tl_tab <- topTable(fx, coef = "rna_index", number = Inf, sort.by = "P")
tl_out <- data.frame(lipid = rownames(tl_tab), tl_tab[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")],
                     lowP_logFC = Bl[rownames(tl_tab), "P"], lowP_fdr = fdr_l[rownames(tl_tab), "P"])
write.csv(tl_out, file.path(out, "lipids_by_transcript_starvation_index.csv"), row.names = FALSE)
cat("\n== lipids associated with the transcript starvation index beyond the design: FDR<0.05:", sum(tl_tab$adj.P.Val < 0.05),
    " FDR<0.10:", sum(tl_tab$adj.P.Val < 0.10), " p<0.05:", sum(tl_tab$P.Value < 0.05), "of", nrow(tl_tab), "\n")
print(format(head(tl_out, 12), digits = 3), row.names = FALSE)
lsets <- list("Lipids higher under low P" = upL, "Lipids lower under low P" = dnL,
              "TG" = rownames(vl)[cls == "TG"], "Phospholipids" = rownames(vl)[cls %in% phospho], "Glycolipids" = rownames(vl)[cls %in% glyco])
fr_l <- fry(vls, index = ids2indices(lsets, rownames(vls)), design = Dx, contrast = ncol(Dx), block = m$plant, correlation = cl, sort = "none")
fr_l$mean_t <- sapply(lsets, function(g) mean(fx$t[g, "rna_index"])); fr_l$set <- rownames(fr_l)
write.csv(fr_l, file.path(out, "lipid_sets_by_transcript_starvation_index.csv"), row.names = FALSE)
cat("\n== lipid sets against the transcript starvation index (fry, plant as block)\n"); print(format(fr_l[, c("set", "NGenes", "Direction", "PValue", "FDR", "PValue.Mixed", "mean_t")], digits = 3), row.names = FALSE)
cat("correlation across lipids between the low-P effect (t) and the association with the transcript index (t):",
    round(cor(fl$t[, cP], fx$t[rownames(fl$t), "rna_index"]), 3), "\n")

## ------------------------------------------------------------------ 5. figure
theme_set(theme_classic(base_size = 11))
col_trt <- c("+P" = "#1b7837", "-P" = "#762a83"); tt <- theme(plot.title = element_text(face = "bold", size = 11))
lipd <- data.frame(Bl, sig = ifelse(fdr_l[, "int"] < 0.05, "leaf x P, FDR < 0.05", ifelse(fdr_l[, "P"] < 0.05, "low P, FDR < 0.05", "other")), cls = lip$class)
pA <- ggplot(lipd, aes(P, int)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(aes(colour = sig), size = 1.4, alpha = 0.8) +
  geom_abline(slope = est["b_P_only"], intercept = 0, colour = "#d95f02", linewidth = 0.8) +
  scale_colour_manual(values = c("leaf x P, FDR < 0.05" = "#d95f02", "low P, FDR < 0.05" = "grey25", "other" = "grey70"), name = NULL) +
  labs(x = "Low-P effect on the lipid (log2 FC)", y = "Leaf x P interaction\n(log2 FC per leaf)", title = "A  132 lipids") +
  theme(legend.position = c(0.27, 0.9), legend.background = element_blank(), legend.key.height = unit(0.35, "cm")) + tt
mm <- m; mm$Leaf <- factor(mm$leaf)
pB <- ggplot(mm, aes(rna_starvation, lipid_remodelling, colour = trt, shape = Leaf)) + geom_point(size = 2.4) +
  scale_colour_manual(values = col_trt, name = NULL) + scale_shape_manual(values = c(16, 17, 15, 18), name = "Leaf") +
  labs(x = "Transcript starvation index\n(mean z of the strongly induced genes)", y = "Lipid remodelling index\n(z of lipids up minus z of lipids down)",
       title = "B  Leaf samples with both layers") + theme(legend.position = "right", legend.key.height = unit(0.4, "cm")) + tt
rd <- data.frame(x = resid_on(m$rna_starvation, Dm), y = resid_on(m$lipid_remodelling, Dm), trt = m$trt, Leaf = factor(m$leaf))
i1 <- idx[idx$transcript == "rna_starvation" & idx$lipid == "lipid_remodelling", ]
pC <- ggplot(rd, aes(x, y)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey40", linewidth = 0.6) +
  geom_point(aes(colour = trt, shape = Leaf), size = 2.4) + scale_colour_manual(values = col_trt, guide = "none") +
  scale_shape_manual(values = c(16, 17, 15, 18), guide = "none") +
  labs(x = "Transcript starvation index\n(after removing the design)", y = "Lipid remodelling index\n(after removing the design)",
       title = "C  After removing the design", subtitle = sprintf("r = %.2f, mixed model p = %.2g", i1$r_design_adjusted, i1$lme_p)) + tt +
  theme(plot.subtitle = element_text(size = 9))
png(file.path(out, "genes_vs_lipids.png"), width = 3500, height = 1150, res = 300)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 100)))
print(pA, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1:31))
print(pB, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 32:69))
print(pC, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 70:100))
invisible(dev.off())
saveRDS(list(est = est, jk = jk, m = m, idx = idx, pairs = pr), file.path(out, "genes_vs_lipids.rds"))


## ------------------------------------------------------------------ 6. how much the design-adjusted index correlation depends on single samples or plants
loo <- function(keep) { D <- Dm[keep, ]; D <- D[, apply(D, 2, sd) > 0 | colnames(D) == "(Intercept)", drop = FALSE]
  cor(lm.fit(D, m$rna_starvation[keep])$residuals, lm.fit(D, m$lipid_remodelling[keep])$residuals) }
r_s <- sapply(seq_len(nrow(m)), function(i) loo(-i)); r_p <- sapply(levels(m$plant), function(p) loo(m$plant != p))
rob <- rbind(data.frame(left_out = paste("sample", m$tube), r_design_adjusted = r_s), data.frame(left_out = paste("plant", levels(m$plant)), r_design_adjusted = r_p))
write.csv(rob, file.path(out, "index_association_leave_one_out.csv"), row.names = FALSE)
cat("\n== design-adjusted r of the two main indices: leaving out one sample", paste(round(range(r_s), 2), collapse = " to "),
    "; leaving out one plant", paste(round(range(r_p), 2), collapse = " to "), "\n")
cat("\ndone\n")

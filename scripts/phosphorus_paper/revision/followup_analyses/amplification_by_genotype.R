#!/usr/bin/env Rscript
# Is the leaf age amplification of the low-P response seen in each of the two near-isogenic genotypes?
# Usage: Rscript amplification_by_genotype.R <RNA voom rds> <lipid_model_inputs_rerun.rds> <predictor effects csv> <out dir>
suppressPackageStartupMessages({ library(limma); library(edgeR); library(nlme) })
args <- commandArgs(TRUE)
v <- readRDS(args[1]); L <- readRDS(args[2]); eff <- read.csv(args[3]); out <- args[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
bh <- function(p) p.adjust(p, "BH")
se_of <- function(fit, coef) fit$stdev.unscaled[, coef] * sqrt(fit$s2.post)
cL <- "leaf_tissue_c"; cP <- "Treatment-P"; cI <- "leaf_tissue_c:Treatment-P"
tg <- v$targets; tg$plant <- factor(tg$row); D <- v$design
cat("RNA design columns:", colnames(D), "\n")
gcol <- grep("^Genotype", colnames(D), value = TRUE)[1]
geno <- ifelse(D[, gcol] > 0, "Inv4m", "CTRL"); P <- ifelse(D[, cP] > 0, "-P", "+P")
cat("libraries by genotype and treatment:\n"); print(table(geno, P))
cat("plants by genotype and treatment:\n"); print(table(tapply(geno, tg$plant, unique), tapply(P, tg$plant, unique)))

## ---------------------------------------------------------------- A. indices: leaf x P x genotype mixed models
z <- function(E) (E - rowMeans(E)) / apply(E, 1, sd)
eP <- eff[eff$predictor == "-P", ]
induced <- eP$gene[eP$is_strong_DEG & eP$logFC > 0 & eP$CHR %in% 1:10]
d <- L$d; d$plant <- factor(d$rowid); Dl <- L$design
vl <- voom(L$y_ion, design = Dl, normalize.method = "none", plot = FALSE)
cfl <- duplicateCorrelation(vl, Dl, block = d$plant)$consensus.correlation
fl <- eBayes(lmFit(vl, Dl, block = d$plant, correlation = cfl), robust = TRUE)
fdrP <- bh(fl$p.value[, cP]); upL <- rownames(fl)[fdrP < 0.05 & fl$coefficients[, cP] > 0]; dnL <- rownames(fl)[fdrP < 0.05 & fl$coefficients[, cP] < 0]
frac_all <- sweep(L$y_ion$counts, 2, colSums(L$y_ion$counts), "/"); cls <- sub("_.*", "", rownames(frac_all))
phospho <- c("PC", "PE", "PG", "PI", "LPC", "LPE"); glyco <- c("MGDG", "DGDG", "SQDG", "DGGA")
csum_all <- function(k) log2(colSums(frac_all[cls %in% k, , drop = FALSE]))
la <- data.frame(plant = d$plant, leaf_c = Dl[, cL], P = Dl[, cP], geno = Dl[, "GenotypeINV4M"], row = Dl[, "Plot_Row"], batch = Dl[, "injection_order"],
                 lipid_remodelling = colMeans(z(vl$E)[upL, ]) - colMeans(z(vl$E)[dnL, ]),
                 lipid_glyco_to_phospho = csum_all(glyco) - csum_all(phospho), lipid_TG_share = csum_all("TG"))
ra <- data.frame(plant = tg$plant, leaf_c = D[, cL], P = D[, cP], geno = D[, gcol], row = D[, "Plot_Row"],
                 rna_starvation = colMeans(z(v$E)[induced, ]))
cat("\ncoding of genotype (RNA):", sort(unique(ra$geno)), " lipids:", sort(unique(la$geno)), "\n")
cat("lipid samples by genotype and treatment:\n"); print(table(ifelse(la$geno > 0, "Inv4m", "CTRL"), ifelse(la$P > 0, "-P", "+P")))
idx3 <- function(dd, y, batch) {
  f <- lme(as.formula(paste(y, "~ leaf_c * P * geno + row", if (batch) "+ batch" else "")), random = ~ 1 | plant, data = dd, control = lmeControl(opt = "optim"))
  b <- fixef(f); V <- vcov(f); tt <- summary(f)$tTable
  gl <- sort(unique(dd$geno))
  est <- function(w) { k <- names(w); c(sum(w * b[k]), sqrt(as.numeric(t(w) %*% V[k, k] %*% w))) }
  rows <- lapply(gl, function(g) {
    int <- est(c("leaf_c:P" = 1, "leaf_c:P:geno" = g))
    at <- function(x) est(c("P" = 1, "leaf_c:P" = x, "P:geno" = g, "leaf_c:P:geno" = x * g))
    l1 <- at(-1.5); l4 <- at(1.5); mid <- at(0)
    data.frame(index = y, genotype = ifelse(g > 0, "Inv4m", "CTRL"), samples = sum(dd$geno == g), plants = length(unique(dd$plant[dd$geno == g])),
               lowP_effect_mid = mid[1], lowP_se_mid = mid[2], lowP_at_leaf1 = l1[1], se_leaf1 = l1[2], lowP_at_leaf4 = l4[1], se_leaf4 = l4[2],
               interaction_per_leaf = int[1], interaction_se = int[2], interaction_p = 2 * pt(-abs(int[1] / int[2]), tt["leaf_c:P:geno", "DF"]),
               relative_amplification_per_leaf = int[1] / mid[1])
  })
  r <- do.call(rbind, rows)
  r$three_way_estimate <- b["leaf_c:P:geno"]; r$three_way_se <- sqrt(V["leaf_c:P:geno", "leaf_c:P:geno"]); r$three_way_p <- tt["leaf_c:P:geno", "p-value"]
  r$P_by_geno_p <- tt["P:geno", "p-value"]; r
}
im <- rbind(idx3(ra, "rna_starvation", FALSE), idx3(la, "lipid_remodelling", TRUE), idx3(la, "lipid_glyco_to_phospho", TRUE), idx3(la, "lipid_TG_share", TRUE))
write.csv(im, file.path(out, "index_amplification_by_genotype.csv"), row.names = FALSE)
cat("\n== A. indices: low-P effect by leaf within each genotype (mixed model with leaf x P x genotype, plant random)\n"); print(format(im, digits = 3), row.names = FALSE)

## ---------------------------------------------------------------- B. genes: three-way term in the full model
RHO <- duplicateCorrelation(v, D, block = tg$plant)$consensus.correlation
fit <- function(vv, DD, block) eBayes(lmFit(vv, DD, block = block, correlation = RHO), robust = TRUE)
full <- fit(v, D, tg$plant)
fdr_full <- bh(full$p.value[, cI]); int_genes <- rownames(full)[fdr_full < 0.05]
cat("\n== B. genes. within-plant correlation:", round(RHO, 3), " leaf x P genes at FDR<0.05 in the full model:", length(int_genes), "\n")
D3 <- cbind(D, three_way = D[, cL] * D[, cP] * D[, gcol])
f3 <- fit(v, D3, tg$plant)
fdr3 <- bh(f3$p.value[, "three_way"])
cat("leaf x P x genotype: genes at FDR<0.05:", sum(fdr3 < 0.05), " at FDR<0.1:", sum(fdr3 < 0.1), " smallest FDR:", signif(min(fdr3), 3),
    " share of p<0.05:", round(mean(f3$p.value[, "three_way"] < 0.05), 4), "\n")
cat("leaf x P genes in the three-way model (FDR<0.05):", sum(bh(f3$p.value[, cI]) < 0.05), "\n")

## ---------------------------------------------------------------- C. genes: each genotype fitted alone, selection in one and test in the other
per <- lapply(c(CTRL = "CTRL", Inv4m = "Inv4m"), function(g) {
  k <- geno == g
  Dg <- cbind("(Intercept)" = 1, leaf = D[k, cL], P = D[k, cP], int = D[k, cL] * D[k, cP])
  if ("Plot_Row" %in% colnames(D)) {
    Dr <- cbind(Dg, Plot_Row = D[k, "Plot_Row"])
    if (qr(Dr)$rank == ncol(Dr) && abs(cor(Dr[, "Plot_Row"], Dr[, "P"])) < 0.95) Dg <- Dr
  }
  cat(g, ": libraries", sum(k), " plants", nlevels(droplevels(tg$plant[k])), " design columns:", colnames(Dg), "\n")
  f <- fit(v[, k], Dg, droplevels(tg$plant[k]))
  list(b = f$coefficients[, c("leaf", "P", "int")], se = sapply(c("leaf", "P", "int"), function(cc) se_of(f, cc)),
       p = f$p.value[, c("leaf", "P", "int")], R = cov2cor(f$cov.coefficients)[c("leaf", "P", "int"), c("leaf", "P", "int")], df = f$df.residual[1])
})
cross <- function(sel, test, label) {
  fdr <- bh(per[[sel]]$p[, "int"]); g <- rownames(per[[sel]]$b)[fdr < 0.05]
  if (length(g) < 5) return(data.frame(selection = label, genes = length(g), same_sign = NA, share_same_sign = NA, r = NA, slope = NA, p_below_0.05_same_sign = NA))
  x <- per[[sel]]$b[g, "int"]; y <- per[[test]]$b[g, "int"]
  data.frame(selection = label, genes = length(g), same_sign = sum(sign(x) == sign(y)), share_same_sign = mean(sign(x) == sign(y)),
             r = cor(x, y), slope = unname(coef(lm(y ~ 0 + x))), p_below_0.05_same_sign = mean(per[[test]]$p[g, "int"] < 0.05 & sign(x) == sign(y)))
}
cr <- rbind(cross("CTRL", "Inv4m", "leaf x P at FDR<0.05 in CTRL plants, tested in Inv4m plants"),
            cross("Inv4m", "CTRL", "leaf x P at FDR<0.05 in Inv4m plants, tested in CTRL plants"))
# genes of the full model, for description only (selection uses both genotypes)
x <- per$CTRL$b[int_genes, "int"]; y <- per$Inv4m$b[int_genes, "int"]
cr <- rbind(cr, data.frame(selection = "leaf x P at FDR<0.05 in the full model (selection uses both genotypes)", genes = length(int_genes),
                           same_sign = sum(sign(x) == sign(y)), share_same_sign = mean(sign(x) == sign(y)), r = cor(x, y), slope = NA, p_below_0.05_same_sign = NA))
xa <- per$CTRL$b[, "int"]; ya <- per$Inv4m$b[, "int"]
# correlation of the two interaction estimates over all genes, corrected for estimation error (independent plants)
tv <- function(b, se) var(b) - mean(se^2)
r_all <- cor(xa, ya); r_corr <- cov(xa, ya) / sqrt(tv(xa, per$CTRL$se[, "int"]) * tv(ya, per$Inv4m$se[, "int"]))
cr <- rbind(cr, data.frame(selection = "all genes (no selection)", genes = length(xa), same_sign = sum(sign(xa) == sign(ya)), share_same_sign = mean(sign(xa) == sign(ya)),
                           r = r_all, slope = NA, p_below_0.05_same_sign = NA))
write.csv(cr, file.path(out, "leafxP_replication_between_genotypes.csv"), row.names = FALSE)
cat("\n== C. leaf x P interaction estimated in each genotype alone\n"); print(format(cr, digits = 3), row.names = FALSE)
cat("correlation of the interaction estimates over all genes:", round(r_all, 3), " corrected for estimation error:", round(r_corr, 3), "\n")
cat("genes at FDR<0.05 for leaf x P: CTRL alone", sum(bh(per$CTRL$p[, "int"]) < 0.05), " Inv4m alone", sum(bh(per$Inv4m$p[, "int"]) < 0.05), "\n")

## ---------------------------------------------------------------- D. amplification slope across genes within each genotype
eiv <- function(B, SE, Rerr) {
  S <- cov(B); E <- matrix(0, 3, 3, dimnames = dimnames(S))
  for (i in 1:3) for (j in 1:3) E[i, j] <- mean(SE[, i] * SE[, j]) * Rerr[i, j]
  Tm <- S - E; xx <- c("leaf", "P"); beta <- solve(Tm[xx, xx], Tm[xx, "int"])
  c(a_leaf = unname(beta[1]), b_P = unname(beta[2]), b_P_only = Tm["P", "int"] / Tm["P", "P"],
    R2_P_alone = Tm["P", "int"]^2 / (Tm["P", "P"] * Tm["int", "int"]))
}
sl <- t(sapply(per, function(q) eiv(q$b, q$se, q$R)))
write.csv(data.frame(genotype = rownames(sl), sl), file.path(out, "amplification_slope_by_genotype.csv"), row.names = FALSE)
cat("\n== D. interaction = a x leaf effect + b x low-P effect across genes, corrected for estimation error, each genotype alone\n"); print(round(sl, 3))
# strongly induced genes: low-P effect at leaf 1 and leaf 4 within each genotype
for (g in names(per)) {
  b <- per[[g]]$b[induced, ]
  cat(g, ": 524 strongly induced genes, mean low-P effect at leaf 1", round(mean(b[, "P"] - 1.5 * b[, "int"]), 2), " at leaf 4", round(mean(b[, "P"] + 1.5 * b[, "int"]), 2),
      " share with positive interaction", round(mean(b[, "int"] > 0), 3), "\n")
}
cat("\ndone\n")

## ---------------------------------------------------------------- E. lipids: three-way term for each lipid, and the TG share checked by plant
Dl3 <- cbind(Dl, three_way = Dl[, cL] * Dl[, cP] * Dl[, "GenotypeINV4M"])
cf3 <- duplicateCorrelation(vl, Dl3, block = d$plant)$consensus.correlation
fl3 <- eBayes(lmFit(vl, Dl3, block = d$plant, correlation = cf3), robust = TRUE)
t3 <- topTable(fl3, coef = "three_way", number = Inf, sort.by = "P")
cat("\n== E. lipids, leaf x P x genotype for each of", nrow(t3), "lipids: FDR<0.05:", sum(t3$adj.P.Val < 0.05), " FDR<0.1:", sum(t3$adj.P.Val < 0.1), " share p<0.05:", round(mean(t3$P.Value < 0.05), 3), "\n")
print(format(head(data.frame(lipid = rownames(t3), t3[, c("logFC", "t", "P.Value", "adj.P.Val")]), 12), digits = 3), row.names = FALSE)
write.csv(data.frame(lipid = rownames(t3), t3), file.path(out, "lipid_three_way_terms.csv"), row.names = FALSE)
tgc <- table(sub("_.*", "", rownames(t3)), sign(t3$logFC) * (t3$P.Value < 0.05)); cat("lipids with p<0.05 by class and sign of the three-way term:\n"); print(tgc[rowSums(tgc[, colnames(tgc) != "0", drop = FALSE]) > 0, , drop = FALSE])
la$g <- ifelse(la$geno > 0, "Inv4m", "CTRL"); la$trt <- ifelse(la$P > 0, "-P", "+P"); la$leaf <- la$leaf_c - min(la$leaf_c) + 1
cat("\nTG share (log2 of the summed TG fraction), cell means by genotype, treatment and leaf (n):\n")
print(round(tapply(la$lipid_TG_share, list(paste(la$g, la$trt), la$leaf), mean), 2)); print(table(paste(la$g, la$trt), la$leaf))
f0 <- function(dd) { f <- lme(lipid_TG_share ~ leaf_c * P * geno + row + batch, random = ~ 1 | plant, data = dd, control = lmeControl(opt = "optim"))
  tt <- summary(f)$tTable; c(est = tt["leaf_c:P:geno", "Value"], p = tt["leaf_c:P:geno", "p-value"]) }
loo <- t(sapply(levels(la$plant), function(p) f0(droplevels(la[la$plant != p, ]))))
cat("\nTG share, three-way term leaving out one plant at a time:\n"); print(round(cbind(loo, n_left = sapply(levels(la$plant), function(p) sum(la$plant != p))), 4))
# without the run batch term, and with batch x leaf
f1 <- lme(lipid_TG_share ~ leaf_c * P * geno + row, random = ~ 1 | plant, data = la, control = lmeControl(opt = "optim"))
cat("without the run batch term: p =", signif(summary(f1)$tTable["leaf_c:P:geno", "p-value"], 3), "\n")
cat("run batch by genotype, treatment:\n"); print(table(paste(la$g, la$trt), la$batch))
cat("\ndone (E)\n")

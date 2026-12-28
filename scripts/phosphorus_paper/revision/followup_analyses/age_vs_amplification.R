# Follow-up analysis 1: is the leaf x P interaction "faster ageing" or "a stronger starvation response in older leaves"?
#
# Input : the voom object written by the lab notebook differential_expression_leaf_treatment_model.Rmd
#         (reanalysis model: 42 libraries, 24,249 genes, TMM, voom weights)
# Output: tables and one figure in the output folder
#
# Usage: Rscript age_vs_amplification.R <voom object .rds> <output folder> [<gene table with symbols>]
suppressMessages({library(limma); library(nlme); library(ggplot2)})
args <- commandArgs(TRUE)
v <- readRDS(args[1]); out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

tg <- v$targets
tg$plant <- factor(tg$row)
tg$leaf <- as.numeric(as.character(tg$leaf_tissue))
tg$leaf_c <- tg$leaf - 2.5
tg$trt <- factor(tg$Treatment, levels = c("+P", "-P"))
tg$geno_c <- ifelse(tg$Genotype == "CTRL", -0.5, 0.5)
# consensus within-plant correlation of the reanalysis model, estimated once on the full model and kept fixed in all refits
rho_file <- file.path(out, "consensus_correlation.txt")
if (!file.exists(rho_file)) writeLines(format(duplicateCorrelation(v, v$design, block = factor(v$targets$row))$consensus.correlation, digits = 12), rho_file)
RHO <- as.numeric(readLines(rho_file))

fit_model <- function(v, design, block) {
  eBayes(lmFit(v, design, block = block, correlation = RHO), robust = TRUE)
}
se_of <- function(fit, coef) fit$stdev.unscaled[, coef] * sqrt(fit$s2.post)

## ------------------------------------------------------------------ 1. full model, three coefficients
cL <- "leaf_tissue_c"; cP <- "Treatment-P"; cI <- "leaf_tissue_c:Treatment-P"
full <- fit_model(v, v$design, tg$plant)
B  <- full$coefficients[, c(cL, cP, cI)]
SE <- sapply(c(cL, cP, cI), function(k) se_of(full, k))
colnames(B) <- colnames(SE) <- c("leaf", "P", "int")
Rerr <- cov2cor(full$cov.coefficients)[c(cL, cP, cI), c(cL, cP, cI)]
dimnames(Rerr) <- list(colnames(B), colnames(B))
fdr <- sapply(c(cL, cP, cI), function(k) p.adjust(full$p.value[, k], "BH")); colnames(fdr) <- colnames(B)
cat("genes:", nrow(B), " FDR<0.05 leaf / P / int:", colSums(fdr < 0.05), "\n")
cat("correlation of estimation errors between coefficients (design):\n"); print(round(Rerr, 3))

# Errors-in-variables regression of the interaction on the leaf effect and the low-P effect.
# The observed covariances are corrected for estimation error (mean of SE products times the error correlation).
eiv <- function(B, SE, Rerr, keep = rep(TRUE, nrow(B))) {
  B <- B[keep, ]; SE <- SE[keep, ]
  S <- cov(B)
  E <- matrix(0, 3, 3, dimnames = dimnames(S))
  for (i in 1:3) for (j in 1:3) E[i, j] <- mean(SE[, i] * SE[, j]) * Rerr[i, j]
  Tm <- S - E                                   # covariance of the true effects
  x <- c("leaf", "P")
  beta <- solve(Tm[x, x], Tm[x, "int"])
  r2 <- as.numeric(t(beta) %*% Tm[x, x] %*% beta) / Tm["int", "int"]
  r2_leaf <- Tm["leaf", "int"]^2 / (Tm["leaf", "leaf"] * Tm["int", "int"])
  r2_P    <- Tm["P", "int"]^2 / (Tm["P", "P"] * Tm["int", "int"])
  c(a_leaf = unname(beta[1]), b_P = unname(beta[2]), R2_both = r2, R2_leaf_alone = r2_leaf, R2_P_alone = r2_P,
    unique_leaf = r2 - r2_P, unique_P = r2 - r2_leaf,
    cor_true_leaf_P = Tm["leaf", "P"] / sqrt(Tm["leaf", "leaf"] * Tm["P", "P"]),
    share_int_var_true = Tm["int", "int"] / S["int", "int"],
    naive_a = unname(coef(lm(B[, "int"] ~ B[, "leaf"] + B[, "P"]))[2]),
    naive_b = unname(coef(lm(B[, "int"] ~ B[, "leaf"] + B[, "P"]))[3]))
}
est <- eiv(B, SE, Rerr)
hi <- full$Amean > median(full$Amean)
est_hi <- eiv(B, SE, Rerr, hi)

# jackknife over plants (the plant is the experimental unit)
plants <- levels(tg$plant)
jk <- t(sapply(plants, function(p) {
  k <- tg$plant != p
  f <- fit_model(v[, k], v$design[k, ], droplevels(tg$plant[k]))
  b <- f$coefficients[, c(cL, cP, cI)]; s <- sapply(c(cL, cP, cI), function(z) se_of(f, z))
  colnames(b) <- colnames(s) <- c("leaf", "P", "int")
  r <- cov2cor(f$cov.coefficients)[c(cL, cP, cI), c(cL, cP, cI)]; dimnames(r) <- list(colnames(b), colnames(b))
  eiv(b, s, r)
}))
n <- nrow(jk)
jk_se <- sqrt((n - 1) / n * colSums(sweep(jk, 2, colMeans(jk))^2))
gene_reg <- data.frame(quantity = names(est), estimate = est, jackknife_se = jk_se[names(est)],
                       high_expression_half = est_hi[names(est)])
write.csv(gene_reg, file.path(out, "interaction_decomposition.csv"), row.names = FALSE)
cat("\n== interaction = a x leaf effect + b x low-P effect (all genes, corrected for estimation error)\n")
print(format(gene_reg, digits = 3), row.names = FALSE)

## ------------------------------------------------------------------ 2. classes of interaction genes
sgn <- function(b, f) ifelse(f < 0.05, sign(b), 0)
cls <- data.frame(gene = rownames(B), B, fdr_leaf = fdr[, "leaf"], fdr_P = fdr[, "P"], fdr_int = fdr[, "int"])
cls$strong_int <- cls$fdr_int < 0.05 & abs(cls$int) > 0.5
cls$with_leaf <- sgn(cls$leaf, cls$fdr_leaf) * sign(cls$int)   # +1 interaction goes the way of the leaf effect
cls$with_P    <- sgn(cls$P, cls$fdr_P) * sign(cls$int)         # +1 interaction goes the way of the low-P effect
lab <- function(x) c("-1" = "opposite", "0" = "no effect", "1" = "same direction")[as.character(x)]
tab <- with(cls[cls$strong_int, ], table(direction = ifelse(int > 0, "positive", "negative"),
                                         leaf_effect = lab(with_leaf), lowP_effect = lab(with_P)))
tabd <- as.data.frame(tab); tabd <- tabd[tabd$Freq > 0, ]
write.csv(tabd, file.path(out, "interaction_gene_classes.csv"), row.names = FALSE)
cat("\n== strong leaf x P DEGs (", sum(cls$strong_int), ") by the direction of their main effects\n"); print(tabd, row.names = FALSE)
cls$class <- ifelse(!cls$strong_int, "not a strong leaf x P DEG",
               ifelse(cls$with_P == 1 & cls$with_leaf == 1, "follows both effects",
               ifelse(cls$with_P == 1, "follows the low-P effect only",
               ifelse(cls$with_leaf == 1 & cls$with_P == 0, "follows the leaf effect only", "other"))))
write.csv(cls, file.path(out, "gene_effects_and_classes.csv"), row.names = FALSE)
cl_tab <- as.data.frame(table(class = cls$class[cls$strong_int], direction = ifelse(cls$int[cls$strong_int] > 0, "positive", "negative")))
write.csv(cl_tab, file.path(out, "interaction_gene_classes_summary.csv"), row.names = FALSE); print(cl_tab, row.names = FALSE)
if (length(args) > 2) {
  sets <- readRDS(args[3])
  st <- do.call(rbind, lapply(names(sets), function(n) {
    g <- intersect(sets[[n]], cls$gene); x <- cls[match(g, cls$gene), ]
    data.frame(set = n, expressed = length(g), mean_leaf = mean(x$leaf), mean_P = mean(x$P), mean_int = mean(x$int),
               predicted_int = est["a_leaf"] * mean(x$leaf) + est["b_P"] * mean(x$P),
               strong_int_pos = sum(x$strong_int & x$int > 0), strong_int_neg = sum(x$strong_int & x$int < 0),
               follows_both = sum(x$class == "follows both effects"), follows_P_only = sum(x$class == "follows the low-P effect only"),
               follows_leaf_only = sum(x$class == "follows the leaf effect only"))
  }))
  write.csv(st, file.path(out, "gene_sets_in_decomposition.csv"), row.names = FALSE)
  cat("\n== gene sets\n"); print(format(st, digits = 2), row.names = FALSE)
}

## ------------------------------------------------------------------ 3. leaf-age score trained on +P plants
isP <- tg$trt == "+P"
geno_deg <- p.adjust(full$p.value[, "GenotypeInv4m"], "BH") < 0.05   # left out of the score
train_fit <- function(keep) {
  d <- cbind(Intercept = 1, leaf_c = tg$leaf_c[keep], geno_c = tg$geno_c[keep])
  fit_model(v[, keep], d, droplevels(tg$plant[keep]))
}
score <- function(f, cols, fdr_cut = 0.05) {
  q <- p.adjust(f$p.value[, "leaf_c"], "BH")
  g <- which(q < fdr_cut & !geno_deg)
  b <- f$coefficients[g, "leaf_c"]; m <- f$coefficients[g, "Intercept"]; w <- 1 / f$s2.post[g]
  x <- v$E[g, cols, drop = FALSE]
  list(a = colSums(w * b * (x - m)) / sum(w * b^2), n = length(g))
}
tg$age_raw <- NA_real_; ngenes <- c()
for (p in unique(tg$plant[isP])) {                      # +P leaves: predicted from the other five +P plants
  f <- train_fit(isP & tg$plant != p)
  s <- score(f, which(tg$plant == p)); tg$age_raw[tg$plant == p] <- s$a; ngenes <- c(ngenes, s$n)
}
fP <- train_fit(isP)                                     # -P leaves: predicted from all six +P plants
sP <- score(fP, which(!isP)); tg$age_raw[!isP] <- sP$a
cat("\n== leaf-age score: genes used", sP$n, "(all +P plants);", paste(range(ngenes), collapse = " to "), "in the leave-one-plant-out fits\n")
cal <- coef(lm(age_raw ~ leaf_c, tg[isP, ]))
cat("calibration on held-out +P leaves: intercept", round(cal[1], 3), "slope", round(cal[2], 3),
    " r =", round(cor(tg$age_raw[isP], tg$leaf_c[isP]), 3), "\n")
tg$apparent_leaf <- 2.5 + (tg$age_raw - cal[1]) / cal[2]
m_age <- lme(apparent_leaf ~ leaf_c * trt + geno_c, random = ~ 1 | plant, data = tg, method = "REML")
tt <- as.data.frame(summary(m_age)$tTable); tt$term <- rownames(tt)
write.csv(tt, file.path(out, "age_score_mixed_model.csv"), row.names = FALSE)
cat("mixed model, apparent leaf ~ leaf position x treatment + genotype, plant random:\n"); print(round(summary(m_age)$tTable, 4))
per_leaf <- aggregate(apparent_leaf ~ leaf + trt, tg, function(x) c(mean = mean(x), sem = sd(x) / sqrt(length(x)), n = length(x)))
per_leaf <- do.call(data.frame, per_leaf); names(per_leaf) <- c("leaf", "treatment", "mean_apparent_leaf", "sem", "n")
write.csv(per_leaf, file.path(out, "age_score_by_leaf.csv"), row.names = FALSE)
print(per_leaf, row.names = FALSE)
write.csv(tg[, c("library", "row", "Treatment", "Genotype", "leaf", "age_raw", "apparent_leaf")],
          file.path(out, "age_score_by_library.csv"), row.names = FALSE)

# the same score without the genes that respond to low phosphorus at FDR < 0.05 (in the full model)
noP <- fdr[, "P"] >= 0.05 & fdr[, "int"] >= 0.05
score_sub <- function(f, cols, ok) {
  q <- p.adjust(f$p.value[, "leaf_c"], "BH"); g <- which(q < 0.05 & !geno_deg & ok)
  b <- f$coefficients[g, "leaf_c"]; m <- f$coefficients[g, "Intercept"]; w <- 1 / f$s2.post[g]
  list(a = colSums(w * b * (v$E[g, cols, drop = FALSE] - m)) / sum(w * b^2), n = length(g))
}
tg$age2 <- NA_real_
for (p in unique(tg$plant[isP])) { f <- train_fit(isP & tg$plant != p); tg$age2[tg$plant == p] <- score_sub(f, which(tg$plant == p), noP)$a }
s2 <- score_sub(fP, which(!isP), noP); tg$age2[!isP] <- s2$a
cal2 <- coef(lm(age2 ~ leaf_c, tg[isP, ])); tg$apparent_leaf_noP <- 2.5 + (tg$age2 - cal2[1]) / cal2[2]
m2 <- lme(apparent_leaf_noP ~ leaf_c * trt + geno_c, random = ~ 1 | plant, data = tg, method = "REML")
cat("\n== score from", s2$n, "leaf genes without a low-P effect or interaction (FDR >= 0.05):\n"); print(round(summary(m2)$tTable, 4))
write.csv(as.data.frame(summary(m2)$tTable), file.path(out, "age_score_mixed_model_noP_genes.csv"))

## ------------------------------------------------------------------ 4. figure
theme_set(theme_classic(base_size = 11))
col_trt <- c("+P" = "#1b7837", "-P" = "#762a83")
pA <- ggplot(tg, aes(leaf, apparent_leaf, colour = trt, shape = trt)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey70", linetype = 2) +
  geom_line(aes(group = plant), alpha = 0.25) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.12, position = position_dodge(0.15)) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.9, position = position_dodge(0.15)) +
  stat_summary(fun = mean, geom = "point", size = 2.6, position = position_dodge(0.15)) +
  scale_colour_manual(values = col_trt, name = NULL) + scale_shape_manual(values = c("+P" = 16, "-P" = 17), name = NULL) +
  labs(x = "Leaf position", y = "Apparent leaf age\n(position of a +P leaf with the same expression)", title = "A  Leaf-age score") +
  theme(legend.position = c(0.2, 0.9), plot.title = element_text(face = "bold", size = 11))
smp <- sample(nrow(B), 12000)
df <- data.frame(B[smp, ])
mk <- function(xv, slope, xl, tt) ggplot(df, aes(.data[[xv]], int)) +
  geom_point(size = 0.25, alpha = 0.15, colour = "grey30") +
  geom_abline(slope = slope, intercept = 0, colour = "#d95f02", linewidth = 0.8) +
  coord_cartesian(xlim = quantile(B[, xv], c(0.002, 0.998)), ylim = quantile(B[, "int"], c(0.002, 0.998))) +
  labs(x = xl, y = "Leaf x P interaction\n(log2 FC per leaf)", title = tt) + theme(plot.title = element_text(face = "bold", size = 11))
pB <- mk("leaf", est["a_leaf"], "Leaf effect (log2 FC per leaf)", "B  Interaction against the leaf effect")
pC <- mk("P", est["b_P"], "Low-P effect (log2 FC)", "C  Interaction against the low-P effect")
png(file.path(out, "age_vs_amplification.png"), width = 3300, height = 1150, res = 300)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 3)))
print(pA, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
print(pC, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 3))
invisible(dev.off())
saveRDS(list(est = est, jk = jk, tg = tg, Rerr = Rerr), file.path(out, "age_vs_amplification.rds"))
cat("\ndone\n")

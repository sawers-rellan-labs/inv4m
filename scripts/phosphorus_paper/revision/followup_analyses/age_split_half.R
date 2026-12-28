# Check of the interaction decomposition that needs no standard errors: the plants are split into two halves
# (each with half of the +P and half of the -P plants), the three effects are estimated in each half, and
# covariances are taken ACROSS halves, so that estimation errors (independent between halves) drop out.
# Usage: Rscript age_split_half.R <voom object .rds> <output folder> [n splits]
suppressMessages(library(limma))
args <- commandArgs(TRUE)
v <- readRDS(args[1]); out <- args[2]; NS <- if (length(args) > 2) as.integer(args[3]) else 200
set.seed(7)
tg <- v$targets; tg$plant <- factor(tg$row)
tg$leaf_c <- as.numeric(as.character(tg$leaf_tissue)) - 2.5
tg$trt_c <- ifelse(tg$Treatment == "-P", 0.5, -0.5)
tg$geno_c <- ifelse(tg$Genotype == "CTRL", -0.5, 0.5)
RHO <- as.numeric(readLines(file.path(out, "consensus_correlation.txt")))
pl <- unique(tg[, c("plant", "Treatment", "Genotype")])
half_fit <- function(keep) {
  d <- cbind(Intercept = 1, leaf = tg$leaf_c[keep], P = tg$trt_c[keep], int = tg$leaf_c[keep] * tg$trt_c[keep], geno = tg$geno_c[keep])
  f <- lmFit(v[, keep], d, block = droplevels(tg$plant[keep]), correlation = RHO)
  f$coefficients[, c("leaf", "P", "int")]
}
one <- function() {
  repeat {
    h1 <- unlist(lapply(split(as.character(pl$plant), pl$Treatment), function(x) sample(x, floor(length(x) / 2 + runif(1)))))
    k1 <- tg$plant %in% h1; k2 <- !k1
    ok <- function(k) all(table(tg$Treatment[k], tg$Genotype[k]) > 0) && length(unique(tg$leaf_c[k & tg$trt_c > 0])) > 2
    if (ok(k1) && ok(k2)) break
  }
  b1 <- half_fit(k1); b2 <- half_fit(k2)
  Tm <- (cov(b1, b2) + cov(b2, b1)) / 2            # cross-half covariance = covariance of the true effects
  x <- c("leaf", "P")
  beta <- solve(Tm[x, x], Tm[x, "int"])
  c(a_leaf = unname(beta[1]), b_P = unname(beta[2]),
    R2_both = as.numeric(t(beta) %*% Tm[x, x] %*% beta) / Tm["int", "int"],
    R2_leaf_alone = Tm["leaf", "int"]^2 / (Tm["leaf", "leaf"] * Tm["int", "int"]),
    R2_P_alone = Tm["P", "int"]^2 / (Tm["P", "P"] * Tm["int", "int"]),
    cor_true_leaf_P = Tm["leaf", "P"] / sqrt(Tm["leaf", "leaf"] * Tm["P", "P"]))
}
res <- t(replicate(NS, one()))
s <- data.frame(quantity = colnames(res), median = apply(res, 2, median),
                q10 = apply(res, 2, quantile, 0.1), q90 = apply(res, 2, quantile, 0.9))
write.csv(s, file.path(out, "interaction_decomposition_split_half.csv"), row.names = FALSE)
print(format(s, digits = 3), row.names = FALSE)

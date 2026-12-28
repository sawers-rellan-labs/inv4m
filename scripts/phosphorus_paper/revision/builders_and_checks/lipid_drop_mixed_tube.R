# Lipid model with injection order (PSU-PHO22_ms_order.csv) as covariate.
# Check asked for in the draft: does the lipid result depend on the tube whose RNA library was a
# mixture of two samples (leaf 1 of plant 3059)? Refit the final lipid model without that tube.
# Usage: Rscript lipid_drop_mixed_tube.R <lipid_model_inputs_rerun.rds> <out.csv>
suppressMessages({library(limma); library(edgeR)})
a <- commandArgs(TRUE)
x <- readRDS(a[1]); y <- x$y_ion; d <- x$d
cat("columns:", paste(colnames(d), collapse = " "), "\n")
id <- which(d$row == 3059 & d$leaf_tissue == 1)
cat("tube(s) of plant 3059 leaf 1 among the lipid samples:", length(id), "\n")
print(d[d$row == 3059, intersect(c("tube", "top_tag", "row", "leaf_tissue", "Treatment", "Genotype", "injection_order", "RNA_Plant"), colnames(d))])
fitm <- function(keep) {
  dd <- d[keep, ]; yy <- y[, keep]
  lc <- as.numeric(dd$leaf_tissue) - mean(as.numeric(d$leaf_tissue))
  p <- ifelse(dd$Treatment == "-P", .5, -.5); g <- ifelse(dd$Genotype == "CTRL", -.5, .5)
  des <- cbind(Intercept = 1, Plot_Row = dd$Plot_Row, injection_order = dd$injection_order,
               Leaf = lc, P = p, G = g, LeafP = lc * p, PG = p * g, LeafG = lc * g)
  v <- voom(yy, design = des, normalize.method = "none")
  block <- factor(dd$RNA_Plant)
  cf <- duplicateCorrelation(v, des, block = block)
  eBayes(lmFit(v, des, block = block, correlation = cf$consensus.correlation), robust = TRUE)
}
full <- fitm(rep(TRUE, nrow(d)))
ks <- c("Leaf", "P", "LeafP", "G", "PG", "LeafG")
cnt <- function(f) sapply(ks, function(k) sum(p.adjust(f$p.value[, k], "BH") < 0.05))
res <- data.frame(model = "all 43 samples", t(cnt(full)))
if (length(id) == 1) {
  red <- fitm(seq_len(nrow(d)) != id)
  res <- rbind(res, data.frame(model = "without leaf 1 of plant 3059", t(cnt(red))))
  for (k in c("Leaf", "P", "LeafP")) {
    s1 <- p.adjust(full$p.value[, k], "BH") < 0.05; s2 <- p.adjust(red$p.value[, k], "BH") < 0.05
    cat(k, ": significant in both", sum(s1 & s2), " only with", sum(s1 & !s2), " only without", sum(!s1 & s2),
        " cor of effects", round(cor(full$coefficients[, k], red$coefficients[, k]), 4), "\n")
    cat("   interaction lipids without the tube:", paste(rownames(red$p.value)[s2][seq_len(min(5, sum(s2)))], collapse = " "), "\n")
  }
}
print(res, row.names = FALSE)
write.csv(res, a[2], row.names = FALSE)

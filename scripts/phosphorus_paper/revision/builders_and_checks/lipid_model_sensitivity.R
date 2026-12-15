# Which model change moves the lipid counts? Each row changes one thing at a time.
# Usage: Rscript lipid_model_sensitivity.R <lipid_model_inputs_rerun.rds> <out.csv>
suppressMessages({library(limma); library(edgeR)})
a <- commandArgs(TRUE)
x <- readRDS(a[1]); y <- x$y_ion; d <- x$d
lc <- as.numeric(d$leaf_tissue_c)
cat("samples per plant:\n"); print(table(d$RNA_Plant, useNA = "ifany"))
cat("plant by treatment and genotype:\n")
print(unique(d[, c("RNA_Plant", "Treatment", "Genotype", "Plot_Row", "Plot_Column")]))
cat("leaf by treatment:\n"); print(table(d$leaf_tissue, d$Treatment))
cat("run batch by treatment:\n"); print(table(d$run_batch, d$Treatment))
cat("run batch by leaf:\n"); print(table(d$run_batch, d$leaf_tissue))

mk <- function(coding) {
  if (coding == "averaged") { p <- ifelse(d$Treatment == "-P", .5, -.5); g <- ifelse(d$Genotype == "CTRL", -.5, .5) }
  else { p <- as.numeric(d$Treatment == "-P"); g <- as.numeric(d$Genotype != "CTRL") }
  cbind(Intercept = 1, Plot_Row = d$Plot_Row, run_batch = as.numeric(d$run_batch == levels(d$run_batch)[2]),
        Leaf = lc, P = p, G = g, LeafP = lc * p, PG = p * g, LeafG = lc * g)
}
run <- function(coding, blk, robust) {
  des <- mk(coding)
  v <- voom(y, design = des, normalize.method = "none")
  block <- if (blk == "plant") factor(d$RNA_Plant) else interaction(d$Treatment, d$Plot_Column, drop = TRUE)
  cf <- duplicateCorrelation(v, des, block = block)
  fit <- eBayes(lmFit(v, des, block = block, correlation = cf$consensus.correlation), robust = robust)
  n <- sapply(c("Leaf", "P", "LeafP", "G", "PG", "LeafG"), function(k) sum(p.adjust(fit$p.value[, k], "BH") < 0.05))
  data.frame(coding = coding, block = blk, robust = robust, n_blocks = nlevels(block),
             consensus_cor = round(cf$consensus.correlation, 3), t(n))
}
g <- expand.grid(coding = c("reference", "averaged"), blk = c("treatment_x_column", "plant"), robust = c(FALSE, TRUE),
                 stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) run(g$coding[i], g$blk[i], g$robust[i])))
print(res, row.names = FALSE)
write.csv(res, a[2], row.names = FALSE)

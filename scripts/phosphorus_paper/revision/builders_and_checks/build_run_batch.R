# Two-level mass spectrometry run batch for the lipid samples, in place of the injection order
# (PSU-PHO22_ms_order.csv was not found). Source of the grouping: Fausto Rodriguez's list of the
# samples in the "yellow cluster" (Slack #ncsu_lipids, 2024-05-01), which he found to match the
# injection order "almost perfectly"; Allison Barnes (2024-05-02): random run order, overnight run
# 13-14 Jan 2023, signal step at midnight.
# Usage: Rscript build_run_batch.R <MS-DIAL csv> <out csv>
suppressMessages({library(edgeR); library(limma)})
a <- commandArgs(TRUE)
cluster_a <- sprintf("R%02d", c(4, 6, 12, 13, 16, 18, 20, 21, 24, 25, 29, 50, 51, 53, 54, 56, 57, 58, 60, 61, 63))
raw <- read.csv(a[1], na.strings = c("", "#N/A", "NA", "Inf"))
raw <- raw[!grepl("Methanol|Pool", raw$sampleID), ]
tag <- gsub(".*_|.raw", "", raw$sampleID, perl = TRUE)
out <- data.frame(top_tag = tag, run_batch = ifelse(tag %in% cluster_a, "A", "B"))
stopifnot(all(cluster_a %in% tag))
# check against the data: the same lipid matrix and MDS as the lab notebook
internal_standards <- c("CUDA", "LPE_17_1", "Sphingosine_17_1", "PC_25_0", "DG_18_1", "PG_34_0",
                        "DG_12_0", "TG_17_0", "LPC_17_0", "PE_34", "Cholesterol")
odd_carbon <- c("PG_17_0", "SM_35_1", "TG_57_6")
is_std <- raw[, intersect(internal_standards, names(raw)), drop = FALSE]
m <- as.matrix(raw[, setdiff(names(raw), c("sampleID", internal_standards, odd_carbon))])
m <- m[, sapply(as.data.frame(m), is.numeric), drop = FALSE]
counts <- t(m); colnames(counts) <- tag
counts <- counts[rowSums(is.na(counts) | counts == 0) / ncol(counts) < 0.20, ]
y <- DGEList(counts = counts)
mds <- plotMDS(y, plot = FALSE)
out$mds_dim1 <- mds$x
cat("samples:", nrow(out), " lipids:", nrow(counts), "\n")
print(table(out$run_batch))
cat("MDS dim 1 by batch:\n"); print(tapply(out$mds_dim1, out$run_batch, function(x) round(c(min = min(x), median = median(x), max = max(x)), 2)))
cat("variance of dim 1 explained by the batch (R2):", round(summary(lm(mds_dim1 ~ run_batch, out))$r.squared, 3), "\n")
cat("samples on the wrong side of the midpoint between the batch medians:",
    with(out, { mid <- mean(tapply(mds_dim1, run_batch, median)); s <- sign(diff(tapply(mds_dim1, run_batch, median)));
                sum((run_batch == "B") != (s * (mds_dim1 - mid) > 0)) }), "\n")
if ("LPC_17_0" %in% names(is_std)) {
  out$LPC_17_0 <- is_std$LPC_17_0
  cat("internal standard LPC 17:0, log2 area by batch:\n"); print(tapply(log2(out$LPC_17_0), out$run_batch, function(x) round(summary(x)[c(1, 3, 6)], 2)))
}
write.csv(out, a[2], row.names = FALSE)

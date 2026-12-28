# Gene labels for draft v15: all of Fausto's curated labels (selected_DEGs_curated_locus_label_2.csv, delivered
# 2026-12-28), and, for genes he does not list, the labels of the rerun stand-in (taken from the tables, text and
# figures of the submitted manuscript). His file lists only Leaf, -P and Inv4m DEGs, so without the stand-in rows
# the leaf x P genes that the submitted Figure 5 labels (tat, pk, fbpase, cab, ...) would lose their names.
# For the 38 genes in both files the labels agree.
# Usage: Rscript merge_labels.R <his file> <stand-in file> <out csv>
a <- commandArgs(TRUE)
h <- read.csv(a[1]); s <- read.csv(a[2])
h2 <- data.frame(gene = h$gene, locus_label = h$locus_label, desc_merged = h$desc_merged, source = "Fausto")
s2 <- s[!s$gene %in% h$gene, c("gene", "locus_label", "desc_merged")]; s2$source <- "submitted manuscript (stand-in)"
both <- intersect(h$gene, s$gene)
chk <- merge(unique(h[, c("gene", "locus_label")]), s[, c("gene", "locus_label")], by = "gene")
cat("his rows", nrow(h), "genes", length(unique(h$gene)), "| stand-in genes", length(unique(s$gene)), "| in both", length(both),
    "| label differs", sum(chk$locus_label.x != chk$locus_label.y), "| stand-in genes added", nrow(s2), "\n")
out <- rbind(h2, s2)
write.csv(out, a[3], row.names = FALSE)
cat("written", nrow(out), "rows,", length(unique(out$gene)), "genes\n")

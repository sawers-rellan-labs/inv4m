# Follow-up analysis 4, second published study: low-P response of the B73 source leaf (Schlueter et al. 2013)
#
# Published data: Schlueter et al. 2013, BMC Genomics 14:442 (doi 10.1186/1471-2164-14-442).
#   B73, pots with peat soil in a growth chamber, leaf 6 (source leaf) at 30 days, low P (0.1 mM) against control (0.5 mM),
#   Agilent array 025271, four replicates. Additional file 4 (Table S3) lists the transcripts with a significant change
#   (more than two-fold, FDR < 0.05) under low temperature, low N and low P; Additional file 5 (Table S4) gives the fold changes of
#   selected pathways whether significant or not. Gene identifiers are those of the 4a.53 gene set (GRMZM...), read here as B73 v3 models.
# Only significant transcripts are published, and the list of genes on the array is not, so shares of field lists found in the
# published lists are lower bounds.
#
# Usage: Rscript published_lowP_comparison_schluter.R <folder with S3_*.tsv and S4_*.tsv> <B73v3_to_B73v5.tsv>
#          <gene_effects_and_classes.csv of analysis 1> <predictor effects table> <field_and_seedling_effects_by_gene.csv.gz> <output folder>
suppressMessages(library(ggplot2))
a <- commandArgs(TRUE)
dir_in <- a[1]; xr <- read.delim(a[2], header = FALSE, col.names = c("v3", "v5")); ours <- read.csv(a[3]); eff <- read.csv(a[4]); tor <- read.csv(a[5]); out <- a[6]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
bh <- function(p) p.adjust(p, "BH")

## ------------------------------------------------------------------ 1. published lists, one row per gene
xl <- strsplit(xr$v5, ","); n5 <- lengths(xl)
one <- data.frame(v3 = xr$v3[n5 == 1], v5 = unlist(xl[n5 == 1])); back <- table(unlist(xl)); one <- one[back[one$v5] == 1, ]
read_s3 <- function(stress) {
  d <- read.delim(file.path(dir_in, paste0("S3_low_", stress, ".tsv")), header = TRUE, quote = "", check.names = FALSE)
  names(d)[1:6] <- c("probe", "logFC", "p_corr", "v3", "description", "group")
  d <- d[d$probe != "", ]; d$logFC <- as.numeric(d$logFC)
  named <- grepl("^(GRMZM|AC|AF|EF)", d$v3)
  g <- do.call(rbind, lapply(split(d[named, ], d$v3[named]), function(x)
    data.frame(v3 = x$v3[1], probes = nrow(x), logFC = mean(x$logFC), mixed_sign = length(unique(sign(x$logFC))) > 1, description = x$description[1], group = x$group[1])))
  g <- g[!g$mixed_sign, ]; g$v5 <- one$v5[match(g$v3, one$v3)]
  cat(sprintf("low %s: transcripts %d (up %d, down %d); with a gene model %d; genes %d (mixed sign dropped %d); in the cross-reference %d; one to one v5 model %d; expressed in the field %d\n",
              stress, nrow(d), sum(d$logFC > 0), sum(d$logFC < 0), sum(named), length(unique(d$v3[named])), length(unique(d$v3[named])) - nrow(g),
              sum(g$v3 %in% xr$v3), sum(!is.na(g$v5)), sum(g$v5 %in% ours$gene)))
  g
}
S <- list(P = read_s3("P"), N = read_s3("N"), T = read_s3("T"))

## ------------------------------------------------------------------ 2. field genes that have a one to one v3 model (the genes that can be compared)
eP <- eff[eff$predictor == "-P", ]; eI <- eff[eff$predictor == "Leaf:-P", ]
f <- ours[ours$gene %in% one$v5, ]
f$up <- f$fdr_P < 0.05 & f$P > 0; f$dn <- f$fdr_P < 0.05 & f$P < 0
f$strong_up <- f$gene %in% eP$gene[eP$is_strong_DEG & eP$logFC > 0 & eP$CHR %in% 1:10]; f$strong_dn <- f$gene %in% eP$gene[eP$is_strong_DEG & eP$logFC < 0 & eP$CHR %in% 1:10]
f$int_pos <- f$gene %in% eI$gene[eI$is_strong_DEG & eI$logFC > 0 & eI$CHR %in% 1:10]; f$int_neg <- f$gene %in% eI$gene[eI$is_strong_DEG & eI$logFC < 0 & eI$CHR %in% 1:10]
for (s in names(S)) { k <- match(f$gene, S[[s]]$v5); f[[paste0("pub", s)]] <- S[[s]]$logFC[k] }
f$pubP_up <- !is.na(f$pubP) & f$pubP > 0; f$pubP_dn <- !is.na(f$pubP) & f$pubP < 0
cat("\nfield genes:", nrow(ours), " with a one to one v3 model:", nrow(f), " of the 524 strongly induced:", sum(f$strong_up), " of the 112 strongly repressed:", sum(f$strong_dn),
    " of the 486 positive leaf x P:", sum(f$int_pos), "\n")

## ------------------------------------------------------------------ 3. published lists in the field
base <- c(induced = mean(f$up), repressed = mean(f$dn))
pl <- do.call(rbind, lapply(names(S), function(s) do.call(rbind, lapply(c(1, -1), function(dir) {
  x <- f[!is.na(f[[paste0("pub", s)]]) & sign(f[[paste0("pub", s)]]) == dir, ]; rest <- f[!(f$gene %in% x$gene), ]
  same <- if (dir > 0) x$up else x$dn; opp <- if (dir > 0) x$dn else x$up; same_rest <- if (dir > 0) rest$up else rest$dn
  ft <- fisher.test(matrix(c(sum(same), sum(!same), sum(same_rest), sum(!same_rest)), 2))
  data.frame(published_list = paste0("low ", s, ", ", ifelse(dir > 0, "up", "down")), genes_compared = nrow(x), field_same_direction_FDR05 = sum(same), share_same = mean(same),
             share_expected = if (dir > 0) base["induced"] else base["repressed"], field_opposite_FDR05 = sum(opp), share_opposite = mean(opp),
             share_same_sign = mean(sign(x$P) == dir), field_strong_same = sum(if (dir > 0) x$strong_up else x$strong_dn),
             odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2], p = ft$p.value, row.names = NULL)
}))))
write.csv(pl, file.path(out, "schluter_lists_in_the_field.csv"), row.names = FALSE)
cat("\n== published lists (source leaf of B73) in the field data; expected = share among all", nrow(f), "comparable field genes\n"); print(format(pl, digits = 3), row.names = FALSE)

## ------------------------------------------------------------------ 4. field lists in the published low-P lists (lower bounds: the array's gene list is not published)
ov <- function(a, b, la, lb) { tb <- table(factor(a, c(TRUE, FALSE)), factor(b, c(TRUE, FALSE))); ft <- fisher.test(tb)
  data.frame(field_list = la, published_list = lb, n_field = sum(a), n_published = sum(b), both = tb[1, 1], expected = sum(a) * sum(b) / length(a),
             share_of_field_list = tb[1, 1] / sum(a), odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2], p = ft$p.value) }
fl <- rbind(ov(f$strong_up, f$pubP_up, "strongly induced", "source leaf, low P up"), ov(f$up, f$pubP_up, "induced, FDR<0.05", "source leaf, low P up"),
            ov(f$int_pos, f$pubP_up, "positive leaf x P", "source leaf, low P up"), ov(f$strong_dn, f$pubP_dn, "strongly repressed", "source leaf, low P down"),
            ov(f$dn, f$pubP_dn, "repressed, FDR<0.05", "source leaf, low P down"), ov(f$int_neg, f$pubP_dn, "negative leaf x P", "source leaf, low P down"),
            ov(f$strong_up, !is.na(f$pubN) & f$pubN > 0, "strongly induced", "source leaf, low N up"), ov(f$strong_up, !is.na(f$pubT) & f$pubT > 0, "strongly induced", "source leaf, low temperature up"))
write.csv(fl, file.path(out, "field_lists_in_schluter.csv"), row.names = FALSE)
cat("\n== field lists in the published lists\n"); print(format(fl, digits = 3), row.names = FALSE)

## ------------------------------------------------------------------ 5. sizes of the effects among the published low-P genes
x <- f[!is.na(f$pubP), ]
cat("\npublished low-P genes compared:", nrow(x), " r(published log2 FC, field low-P effect) =", round(cor(x$pubP, x$P), 3), " spearman", round(cor(x$pubP, x$P, method = "spearman"), 3),
    "; with the field leaf x P interaction r =", round(cor(x$pubP, x$int), 3), "; with the field leaf effect r =", round(cor(x$pubP, x$leaf), 3), "\n")
sg <- x$fdr_P < 0.05; cat("of them significant in the field:", sum(sg), " same sign:", sum(sign(x$P[sg]) == sign(x$pubP[sg])), sprintf("(%.0f%%)", 100 * mean(sign(x$P[sg]) == sign(x$pubP[sg]))), "\n")
write.csv(data.frame(genes = nrow(x), r_lowP = cor(x$pubP, x$P), r_interaction = cor(x$pubP, x$int), r_leaf = cor(x$pubP, x$leaf), significant_in_field = sum(sg),
                     same_sign = sum(sign(x$P[sg]) == sign(x$pubP[sg]))), file.path(out, "schluter_effect_agreement.csv"), row.names = FALSE)

## ------------------------------------------------------------------ 6. the two published studies together
tor$seedling_up <- tor$seedling_leaf_lowP_FDR < 0.05 & tor$seedling_leaf_lowP_log2FC > 0
f$in_torres <- f$gene %in% tor$gene; f$seedling_up <- f$gene %in% tor$gene[tor$seedling_up]; f$seedling_class <- tor$seedling_class[match(f$gene, tor$gene)]
three <- function(sel, label) { d <- f[sel, ]
  data.frame(field_list = label, with_v3_model = nrow(d), in_source_leaf_list = sum(d$pubP_up), in_seedling_data = sum(d$in_torres), induced_in_seedlings = sum(d$seedling_up),
             in_both = sum(d$pubP_up & d$seedling_up), in_either = sum(d$pubP_up | d$seedling_up), share_either = mean(d$pubP_up | d$seedling_up)) }
tw <- rbind(three(f$strong_up, "strongly induced by low P"), three(f$int_pos, "positive leaf x P"), three(f$up & !f$strong_up, "induced, FDR<0.05, not strong"), three(f$fdr_P >= 0.05, "no low-P effect in the field"))
write.csv(tw, file.path(out, "field_lists_in_both_published_studies.csv"), row.names = FALSE)
cat("\n== field lists against both published studies (genes with a one to one v3 model)\n"); print(format(tw, digits = 3), row.names = FALSE)
nc <- f[f$strong_up & !is.na(f$seedling_class) & f$seedling_class == "no change (-0.5 to 0.5)", ]
cat("strongly induced in the field without a change in seedling leaves:", nrow(nc), " of them in the source leaf low-P up list:", sum(nc$pubP_up), "\n")
sym <- eP[match(f$gene, eP$gene), c("locus_label", "desc_merged")]
gt <- data.frame(gene = f$gene, v3 = one$v3[match(f$gene, one$v5)], symbol = sym$locus_label, description = sym$desc_merged, field_lowP_log2FC = f$P, field_lowP_FDR = f$fdr_P,
                 field_leaf_x_P = f$int, strongly_induced = f$strong_up, strongly_repressed = f$strong_dn, positive_leaf_x_P = f$int_pos,
                 source_leaf_lowP_log2FC = f$pubP, source_leaf_lowN_log2FC = f$pubN, source_leaf_lowT_log2FC = f$pubT, in_seedling_data = f$in_torres, induced_in_seedlings = f$seedling_up, seedling_class = f$seedling_class)
write.csv(gt[order(-gt$field_lowP_log2FC), ], gzfile(file.path(out, "field_and_source_leaf_effects_by_gene.csv.gz")), row.names = FALSE)
newg <- gt[gt$strongly_induced & is.na(gt$source_leaf_lowP_log2FC) & !gt$induced_in_seedlings, ]; newg <- newg[order(-newg$field_lowP_log2FC), ]
write.csv(newg, file.path(out, "strongly_induced_in_neither_published_study.csv"), row.names = FALSE)
cat("strongly induced in the field and in neither published list:", nrow(newg), "of", sum(f$strong_up), "\n")
print(format(head(newg[, c("gene", "symbol", "description", "field_lowP_log2FC", "field_leaf_x_P", "seedling_class")], 15), digits = 2), row.names = FALSE)

## ------------------------------------------------------------------ 7. Table S4: pathway genes with their fold change whether significant or not
s4 <- do.call(rbind, lapply(list.files(dir_in, "^S4_.*tsv$", full.names = TRUE), function(p) {
  d <- read.delim(p, header = TRUE, quote = "", check.names = FALSE); names(d)[1:9] <- c("probe", "v3", "description", "lowT", "sigT", "lowN", "sigN", "lowP", "sigP")
  d <- d[grepl("^Opti", d$probe) & grepl("^(GRMZM|AC)", d$v3), ]; d$sheet <- sub("^S4_(.*)\\.tsv$", "\\1", basename(p)); d$lowP <- as.numeric(d$lowP); d$lowN <- as.numeric(d$lowN); d$lowT <- as.numeric(d$lowT); d }))
s4g <- aggregate(cbind(lowP, lowN, lowT) ~ v3 + sheet, s4, mean); s4g$sigP <- s4g$v3 %in% s4$v3[s4$sigP == "*"]; s4g$v5 <- one$v5[match(s4g$v3, one$v3)]
s4g <- merge(s4g, ours, by.x = "v5", by.y = "gene")
p4 <- do.call(rbind, lapply(c(sort(unique(s4g$sheet)), "all sheets"), function(sh) { d <- if (sh == "all sheets") s4g[!duplicated(s4g$v5), ] else s4g[s4g$sheet == sh, ]
  ct <- cor.test(d$lowP, d$P)
  data.frame(sheet = sh, genes = nrow(d), r_lowP = unname(ct$estimate), p = ct$p.value, r_spearman = cor(d$lowP, d$P, method = "spearman"), share_same_sign = mean(sign(d$lowP) == sign(d$P)),
             r_field_lowP_with_published_lowN = cor(d$lowN, d$P), r_published_lowP_with_field_interaction = cor(d$lowP, d$int), significant_in_source_leaf = sum(d$sigP)) }))
write.csv(p4, file.path(out, "schluter_pathway_table_agreement.csv"), row.names = FALSE)
cat("\n== Table S4 (pathway genes, fold changes whether significant or not) against the field low-P effect\n"); print(format(p4, digits = 2), row.names = FALSE)
write.csv(s4g, file.path(out, "schluter_pathway_genes_with_field_effects.csv"), row.names = FALSE)

## ------------------------------------------------------------------ 8. figure
theme_set(theme_classic(base_size = 11)); tt <- theme(plot.title = element_text(face = "bold", size = 11))
x$grp <- ifelse(x$strong_up, "strongly induced in the field", ifelse(x$strong_dn, "strongly repressed in the field", "other genes")); xo <- x[order(x$grp != "other genes"), ]
pA <- ggplot(xo, aes(P, pubP, colour = grp)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") + geom_point(size = 0.7, alpha = 0.6) +
  scale_colour_manual(values = c("other genes" = "grey55", "strongly induced in the field" = "#762a83", "strongly repressed in the field" = "#1b7837"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = "Field leaves: low-P effect (log2 FC)", y = "B73 source leaf: low P against\ncontrol (log2 FC, significant genes)", title = sprintf("A  %s published low-P genes (r = %.2f)", format(nrow(x), big.mark = ","), cor(x$pubP, x$P))) +
  theme(legend.position = c(0.72, 0.12), legend.background = element_blank(), legend.key.height = unit(0.35, "cm")) + tt
pb <- pl; pb$stress <- sub(",.*", "", pb$published_list); pb$direction <- sub(".*, ", "", pb$published_list)
pb$stress <- factor(pb$stress, c("low P", "low N", "low T"), c("low P", "low N", "low temperature")); pb$direction <- factor(pb$direction, c("up", "down"), c("Published up, induced in the field", "Published down, repressed in the field"))
exp_d <- data.frame(direction = levels(pb$direction), e = 100 * base)
pB <- ggplot(pb, aes(stress, share_same * 100)) + geom_col(aes(fill = stress == "low P"), width = 0.65) + geom_hline(data = exp_d, aes(yintercept = e), linetype = 2, colour = "grey30") +
  facet_wrap(~ direction) + scale_fill_manual(values = c("TRUE" = "#762a83", "FALSE" = "grey70"), guide = "none") +
  labs(x = "Published list (B73 source leaf)", y = "Genes of the published list with the same\nresponse to low P in the field (FDR < 0.05, %)", title = "B  Published lists in the field (dashed: all comparable field genes)") +
  theme(strip.background = element_blank()) + tt
png(file.path(out, "published_lowP_comparison_schluter.png"), width = 3300, height = 1200, res = 300)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 100)))
print(pA, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1:42)); print(pB, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 43:100))
invisible(dev.off())
cat("\ndone\n")

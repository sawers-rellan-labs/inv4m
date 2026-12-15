# Follow-up analysis 4: how much of the low-P response of field leaves is already known from a published maize leaf transcriptome?
#
# Published data: Torres-Rodriguez et al. 2021, BMC Plant Biology 21:259 (doi 10.1186/s12870-021-02997-5), Additional file 8.
#   W22 seedlings, sand culture in a greenhouse, 25 days after emergence, leaves and roots, full nutrients, low N, low P, low N and P,
#   two libraries per group, B73 RefGen v3 gene models, kallisto counts.
# Here the published counts are analysed again (limma voom, one mean per group) so that every gene has a test for the contrast
# "leaves, low P against full nutrients"; the gene lists of the paper (444 up, 259 down) are used as they were published.
#
# Usage: Rscript published_lowP_comparison.R <MZ67_Counts.tsv> <MZ67_DEG_Set.tsv> <MZ67_Leaf_Pairwise.tsv> <B73v3_to_B73v5.tsv>
#                <gene_effects_and_classes.csv(.gz) of analysis 1> <predictor effects table of the reanalysis model> <output folder>
suppressMessages({library(limma); library(edgeR); library(ggplot2)})
a <- commandArgs(TRUE)
cnt <- read.delim(a[1], check.names = FALSE); degset <- read.delim(a[2], check.names = FALSE, quote = ""); lp <- read.delim(a[3], check.names = FALSE)
xr <- read.delim(a[4], header = FALSE, col.names = c("v3", "v5")); ours <- read.csv(a[5]); eff <- read.csv(a[6]); out <- a[7]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
bh <- function(p) p.adjust(p, "BH")
set.seed(1)

## ------------------------------------------------------------------ 1. the published counts, one test per gene
m <- as.matrix(cnt[, -1]); rownames(m) <- cnt$GeneID
sm <- data.frame(lib = colnames(m), tissue = sub("_.*", "", colnames(m)), np = sub(".*_(N[13]P[13])_.*", "\\1", colnames(m)))
sm$trt <- c(N3P3 = "Full", N3P1 = "LowP", N1P3 = "LowN", N1P1 = "LowNP")[sm$np]; sm$group <- factor(paste(sm$tissue, sm$trt, sep = "_"))
print(table(sm$tissue, sm$trt))
y <- DGEList(round(m)); keep <- filterByExpr(y, group = sm$group); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
D <- model.matrix(~ 0 + group, sm); colnames(D) <- levels(sm$group)
vv <- voom(y, D); fit <- lmFit(vv, D)
C <- makeContrasts(leaf_LowP = leaf_LowP - leaf_Full, leaf_LowN = leaf_LowN - leaf_Full, root_LowP = root_LowP - root_Full, levels = D)
f2 <- eBayes(contrasts.fit(fit, C), robust = TRUE)
pub <- data.frame(v3 = rownames(f2), lfc = f2$coefficients, t = f2$t, fdr = apply(f2$p.value, 2, bh), check.names = FALSE)
names(pub) <- sub("\\.", "_", names(pub))
cat("published counts: genes", nrow(m), " kept", nrow(y), " residual df", fit$df.residual[1], "\n")
cat("FDR<0.05 up/down: leaf low P", sum(pub$fdr_leaf_LowP < 0.05 & pub$lfc_leaf_LowP > 0), sum(pub$fdr_leaf_LowP < 0.05 & pub$lfc_leaf_LowP < 0),
    "; leaf low N", sum(pub$fdr_leaf_LowN < 0.05 & pub$lfc_leaf_LowN > 0), sum(pub$fdr_leaf_LowN < 0.05 & pub$lfc_leaf_LowN < 0),
    "; root low P", sum(pub$fdr_root_LowP < 0.05 & pub$lfc_root_LowP > 0), sum(pub$fdr_root_LowP < 0.05 & pub$lfc_root_LowP < 0), "\n")
k <- match(pub$v3, lp$GeneID)
cat("agreement with the published leaf low-P log2 FC: genes in both", sum(!is.na(k)), " r =", round(cor(pub$lfc_leaf_LowP, lp$leaf.LowP[k], use = "complete"), 4), "\n")
paper_up <- degset$GeneID[degset$leaf.LowP > 1]; paper_dn <- degset$GeneID[degset$leaf.LowP < -1]
cat("gene lists of the paper: up", length(paper_up), " down", length(paper_dn), "\n")
pub$paper_up <- pub$v3 %in% paper_up; pub$paper_down <- pub$v3 %in% paper_dn

## ------------------------------------------------------------------ 2. gene models: one v3 model for one v5 model
xl <- strsplit(xr$v5, ","); n5 <- lengths(xl)
one <- data.frame(v3 = xr$v3[n5 == 1], v5 = unlist(xl[n5 == 1]))
back <- table(unlist(xl)); one <- one[back[one$v5] == 1, ]
cat("cross-reference: v3 models", nrow(xr), " with one v5 model", sum(n5 == 1), " one to one", nrow(one), "\n")
pub$v5 <- one$v5[match(pub$v3, one$v3)]
both <- merge(ours, pub[!is.na(pub$v5), ], by.x = "gene", by.y = "v5")
eP <- eff[eff$predictor == "-P", ]; eI <- eff[eff$predictor == "Leaf:-P", ]
pos10 <- eP$gene[eP$CHR %in% 1:10]
strong_up <- eP$gene[eP$is_strong_DEG & eP$logFC > 0 & eP$CHR %in% 1:10]; strong_dn <- eP$gene[eP$is_strong_DEG & eP$logFC < 0 & eP$CHR %in% 1:10]
int_pos <- eI$gene[eI$is_strong_DEG & eI$logFC > 0 & eI$CHR %in% 1:10]; int_neg <- eI$gene[eI$is_strong_DEG & eI$logFC < 0 & eI$CHR %in% 1:10]
both$strong_up <- both$gene %in% strong_up; both$strong_dn <- both$gene %in% strong_dn
both$up <- both$fdr_P < 0.05 & both$P > 0; both$dn <- both$fdr_P < 0.05 & both$P < 0
both$int_pos <- both$gene %in% int_pos; both$int_neg <- both$gene %in% int_neg
both$P_leaf1 <- both$P - 1.5 * both$int; both$P_leaf4 <- both$P + 1.5 * both$int
both$pub_up <- both$fdr_leaf_LowP < 0.05 & both$lfc_leaf_LowP > 0; both$pub_dn <- both$fdr_leaf_LowP < 0.05 & both$lfc_leaf_LowP < 0
cat("genes expressed in the field leaves:", nrow(ours), " tested in the published data:", nrow(pub), " comparable (one to one, tested in both):", nrow(both), "\n")
cover <- function(g) c(n = length(g), comparable = sum(g %in% both$gene))
cv <- rbind("strongly induced" = cover(strong_up), "strongly repressed" = cover(strong_dn), "positive leaf x P" = cover(int_pos), "negative leaf x P" = cover(int_neg),
            "published leaf low-P up (444)" = c(length(paper_up), sum(both$paper_up)), "published leaf low-P down (259)" = c(length(paper_dn), sum(both$paper_down)))
cat("\n== how many genes of each list can be compared\n"); print(cv)
write.csv(data.frame(list = rownames(cv), cv), file.path(out, "comparable_genes.csv"), row.names = FALSE)

## ------------------------------------------------------------------ 3. genome-wide agreement of the low-P effects
cr <- function(x, y) c(pearson = cor(x, y), spearman = cor(x, y, method = "spearman"))
ag <- rbind("field low-P effect, averaged over leaves x seedling leaf low P" = cr(both$P, both$lfc_leaf_LowP),
            "field low-P effect at leaf 1 x seedling leaf low P" = cr(both$P_leaf1, both$lfc_leaf_LowP),
            "field low-P effect at leaf 4 x seedling leaf low P" = cr(both$P_leaf4, both$lfc_leaf_LowP),
            "field low-P effect x seedling leaf low N" = cr(both$P, both$lfc_leaf_LowN),
            "field low-P effect x seedling root low P" = cr(both$P, both$lfc_root_LowP),
            "field leaf x P interaction x seedling leaf low P" = cr(both$int, both$lfc_leaf_LowP),
            "field leaf effect x seedling leaf low P" = cr(both$leaf, both$lfc_leaf_LowP))
sg <- both$fdr_P < 0.05 & both$fdr_leaf_LowP < 0.05
ag2 <- c(significant_in_both = sum(sg), same_sign = sum(sign(both$P[sg]) == sign(both$lfc_leaf_LowP[sg])), r = cor(both$P[sg], both$lfc_leaf_LowP[sg]))
cat("\n== correlation of log2 fold changes across", nrow(both), "genes\n"); print(round(ag, 3))
cat("genes significant in both (FDR<0.05):", ag2["significant_in_both"], " same sign:", ag2["same_sign"], sprintf("(%.0f%%)", 100 * ag2["same_sign"] / ag2["significant_in_both"]), " r =", round(ag2["r"], 3), "\n")
write.csv(data.frame(comparison = rownames(ag), ag), file.path(out, "genome_wide_agreement.csv"), row.names = FALSE)
# correlation of the true effects: the observed variances are reduced by the mean squared standard error of each study
se_field <- eP$std_err[match(both$gene, eP$gene)]; se_pub <- both$lfc_leaf_LowP / both$t_leaf_LowP
vt_f <- var(both$P) - mean(se_field^2); vt_p <- var(both$lfc_leaf_LowP) - mean(se_pub^2)
r_true <- cov(both$P, both$lfc_leaf_LowP) / sqrt(vt_f * vt_p)
bt <- replicate(500, { i <- sample(nrow(both), replace = TRUE)
  cov(both$P[i], both$lfc_leaf_LowP[i]) / sqrt((var(both$P[i]) - mean(se_field[i]^2)) * (var(both$lfc_leaf_LowP[i]) - mean(se_pub[i]^2))) })
cat(sprintf("correlation of the true low-P effects (corrected for estimation error): %.2f (bootstrap over genes %.2f to %.2f); share of the observed variance that is true effect: field %.2f, seedlings %.2f\n",
            r_true, quantile(bt, 0.025), quantile(bt, 0.975), vt_f / var(both$P), vt_p / var(both$lfc_leaf_LowP)))
write.csv(data.frame(r_observed = ag[1, 1], r_true = r_true, boot_low = quantile(bt, 0.025), boot_high = quantile(bt, 0.975),
                     true_share_field = vt_f / var(both$P), true_share_seedlings = vt_p / var(both$lfc_leaf_LowP)), file.path(out, "correlation_corrected_for_error.csv"), row.names = FALSE)
# which combination of the three field effects predicts the seedling response best
ml <- lm(lfc_leaf_LowP ~ P + int + leaf, both); cat("\nregression of the seedling response on the three field effects:\n"); print(round(summary(ml)$coefficients, 4)); cat("R2", round(summary(ml)$r.squared, 3), "\n")

## ------------------------------------------------------------------ 4. overlap of the gene lists
ov <- function(a, b, la, lb) {
  tb <- table(factor(a, c(TRUE, FALSE)), factor(b, c(TRUE, FALSE))); ft <- fisher.test(tb)
  data.frame(field_list = la, published_list = lb, n_field = sum(a), n_published = sum(b), both = tb[1, 1], expected = sum(a) * sum(b) / length(a),
             share_of_field_list = tb[1, 1] / sum(a), share_of_published_list = tb[1, 1] / sum(b), odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2], p = ft$p.value)
}
ovt <- rbind(
  ov(both$strong_up, both$paper_up, "strongly induced", "paper: up in leaves (444)"),
  ov(both$strong_up, both$pub_up, "strongly induced", "reanalysis: up in leaves, FDR<0.05"),
  ov(both$up, both$paper_up, "induced, FDR<0.05", "paper: up in leaves (444)"),
  ov(both$up, both$pub_up, "induced, FDR<0.05", "reanalysis: up in leaves, FDR<0.05"),
  ov(both$strong_dn, both$paper_down, "strongly repressed", "paper: down in leaves (259)"),
  ov(both$strong_dn, both$pub_dn, "strongly repressed", "reanalysis: down in leaves, FDR<0.05"),
  ov(both$dn, both$paper_down, "repressed, FDR<0.05", "paper: down in leaves (259)"),
  ov(both$dn, both$pub_dn, "repressed, FDR<0.05", "reanalysis: down in leaves, FDR<0.05"),
  ov(both$int_pos, both$paper_up, "positive leaf x P", "paper: up in leaves (444)"),
  ov(both$int_pos, both$pub_up, "positive leaf x P", "reanalysis: up in leaves, FDR<0.05"),
  ov(both$int_neg, both$pub_dn, "negative leaf x P", "reanalysis: down in leaves, FDR<0.05"),
  ov(both$strong_up, both$fdr_leaf_LowN < 0.05 & both$lfc_leaf_LowN > 0, "strongly induced", "reanalysis: up in leaves under low N, FDR<0.05"),
  ov(both$strong_up, both$fdr_root_LowP < 0.05 & both$lfc_root_LowP > 0, "strongly induced", "reanalysis: up in roots under low P, FDR<0.05"))
ovt$p_fdr <- bh(ovt$p)
write.csv(ovt, file.path(out, "list_overlaps.csv"), row.names = FALSE)
cat("\n== overlaps among the", nrow(both), "comparable genes\n"); print(format(ovt, digits = 3), row.names = FALSE)

## ------------------------------------------------------------------ 5. how much of the field response is new
cls <- function(d) cut(d$lfc_leaf_LowP, c(-Inf, -0.5, 0.5, 1, Inf), labels = c("lower in seedlings (log2 FC < -0.5)", "no clear change (-0.5 to 0.5)", "higher (0.5 to 1)", "higher (more than 1)"))
both$seedling_class <- ifelse(both$pub_up, "induced in seedling leaves (FDR<0.05)", ifelse(both$pub_dn, "repressed in seedling leaves (FDR<0.05)",
                        ifelse(both$lfc_leaf_LowP > 0.5, "same direction, not significant (log2 FC > 0.5)", ifelse(both$lfc_leaf_LowP < -0.5, "lower, not significant (log2 FC < -0.5)", "no change (-0.5 to 0.5)"))))
nw <- function(sel, label) { tb <- table(both$seedling_class[sel]); data.frame(field_list = label, n = sum(sel), seedling = names(tb), genes = as.integer(tb), share = as.numeric(tb) / sum(sel)) }
new_tab <- rbind(nw(both$strong_up, "strongly induced by low P"), nw(both$up & !both$strong_up, "induced, FDR<0.05, not strong"),
                 nw(both$int_pos, "positive leaf x P"), nw(both$strong_dn, "strongly repressed by low P"), nw(both$fdr_P >= 0.05, "no low-P effect in the field"))
write.csv(new_tab, file.path(out, "field_lists_by_seedling_response.csv"), row.names = FALSE)
cat("\n== field gene lists by their response in seedling leaves\n"); print(format(new_tab, digits = 2), row.names = FALSE)
# is replication related to the size of the field effect and to the leaf x P interaction?
su <- both[both$strong_up, ]
su$replicated <- su$pub_up
g1 <- glm(replicated ~ P + int, binomial, su)
cat("\namong the strongly induced genes: replication in seedlings against the size of the field effect and the interaction (logistic regression)\n"); print(round(summary(g1)$coefficients, 4))
qs <- quantile(su$P, c(0, 1/3, 2/3, 1)); su$P_third <- cut(su$P, qs, include.lowest = TRUE)
by_size <- aggregate(cbind(replicated, int_pos) ~ P_third, su, mean); by_size$n <- as.integer(table(su$P_third))
cat("share replicated by third of the field low-P effect:\n"); print(format(by_size, digits = 2), row.names = FALSE)
write.csv(by_size, file.path(out, "replication_by_effect_size.csv"), row.names = FALSE)
# strongly induced genes with a positive interaction: replicated or not
tb <- with(su, table(positive_leaf_x_P = int_pos, replicated)); cat("\nstrongly induced genes, positive leaf x P against replication:\n"); print(tb); print(fisher.test(tb)$p.value)
# the reverse: published genes in the field
rv <- function(sel, label, dir) { d <- both[sel, ]; s <- if (dir > 0) d$up else d$dn; st <- if (dir > 0) d$strong_up else d$strong_dn
  data.frame(published_list = label, comparable = nrow(d), same_direction_FDR05 = sum(s), share = mean(s), strong = sum(st), opposite_FDR05 = sum(if (dir > 0) d$dn else d$up),
             same_sign = mean(sign(d$P) == dir)) }
rev_tab <- rbind(rv(both$paper_up, "paper: up in leaves under low P (444)", 1), rv(both$paper_down, "paper: down in leaves under low P (259)", -1),
                 rv(both$pub_up, "reanalysis: up in leaves, FDR<0.05", 1), rv(both$pub_dn, "reanalysis: down in leaves, FDR<0.05", -1))
write.csv(rev_tab, file.path(out, "published_lists_in_the_field.csv"), row.names = FALSE)
cat("\n== published lists in the field data\n"); print(format(rev_tab, digits = 3), row.names = FALSE)

## ------------------------------------------------------------------ 6. tables of genes
sym <- eP[match(both$gene, eP$gene), c("locus_label", "desc_merged")]
gt <- data.frame(gene = both$gene, v3 = both$v3, symbol = sym$locus_label, description = sym$desc_merged,
                 field_lowP_log2FC = both$P, field_lowP_FDR = both$fdr_P, field_leaf_x_P = both$int, field_leaf_x_P_FDR = both$fdr_int,
                 strongly_induced = both$strong_up, strongly_repressed = both$strong_dn, positive_leaf_x_P = both$int_pos,
                 seedling_leaf_lowP_log2FC = both$lfc_leaf_LowP, seedling_leaf_lowP_FDR = both$fdr_leaf_LowP, in_paper_up_list = both$paper_up, in_paper_down_list = both$paper_down,
                 seedling_leaf_lowN_log2FC = both$lfc_leaf_LowN, seedling_root_lowP_log2FC = both$lfc_root_LowP, seedling_class = both$seedling_class)
write.csv(gt[order(-gt$field_lowP_log2FC), ], gzfile(file.path(out, "field_and_seedling_effects_by_gene.csv.gz")), row.names = FALSE)
newg <- gt[gt$strongly_induced & gt$seedling_class == "no change (-0.5 to 0.5)", ]; newg <- newg[order(-newg$field_lowP_log2FC), ]
write.csv(newg, file.path(out, "strongly_induced_not_responding_in_seedlings.csv"), row.names = FALSE)
cat("\n== strongly induced in the field, no change in seedling leaves:", nrow(newg), "; the 20 largest field effects\n")
print(format(head(newg[, c("gene", "symbol", "description", "field_lowP_log2FC", "field_leaf_x_P", "seedling_leaf_lowP_log2FC")], 20), digits = 2), row.names = FALSE)
write.csv(pub, gzfile(file.path(out, "published_counts_reanalysis.csv.gz")), row.names = FALSE)

## ------------------------------------------------------------------ 7. figure
theme_set(theme_classic(base_size = 11)); tt <- theme(plot.title = element_text(face = "bold", size = 11))
both$grp <- ifelse(both$strong_up, "strongly induced in the field", ifelse(both$strong_dn, "strongly repressed in the field", "other genes"))
bo <- both[order(both$grp != "other genes"), ]
pA <- ggplot(bo, aes(P, lfc_leaf_LowP, colour = grp)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(aes(size = grp, alpha = grp)) + scale_size_manual(values = c("other genes" = 0.2, "strongly induced in the field" = 0.8, "strongly repressed in the field" = 0.8), guide = "none") +
  scale_alpha_manual(values = c("other genes" = 0.15, "strongly induced in the field" = 0.8, "strongly repressed in the field" = 0.8), guide = "none") +
  scale_colour_manual(values = c("other genes" = "grey40", "strongly induced in the field" = "#762a83", "strongly repressed in the field" = "#1b7837"), name = NULL) +
  coord_cartesian(xlim = c(-6, 11), ylim = c(-7, 11)) + guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = "Field leaves: low-P effect (log2 FC)", y = "Seedling leaves: low P against\nfull nutrients (log2 FC)", title = sprintf("A  %s genes compared (r = %.2f)", format(nrow(both), big.mark = ","), ag[1, 1])) +
  theme(legend.position = c(0.3, 0.92), legend.background = element_blank(), legend.key.height = unit(0.35, "cm")) + tt
lv <- c("induced in seedling leaves (FDR<0.05)", "same direction, not significant (log2 FC > 0.5)", "no change (-0.5 to 0.5)", "lower, not significant (log2 FC < -0.5)", "repressed in seedling leaves (FDR<0.05)")
nb <- new_tab[new_tab$field_list %in% c("strongly induced by low P", "induced, FDR<0.05, not strong", "positive leaf x P", "no low-P effect in the field"), ]
nb$seedling <- factor(nb$seedling, rev(lv)); nb$field_list <- factor(paste0(nb$field_list, "\n(n = ", trimws(format(nb$n, big.mark = ",")), ")"))
nb$field_list <- factor(nb$field_list, rev(levels(nb$field_list)[c(4, 1, 3, 2)]))
pB <- ggplot(nb, aes(share * 100, field_list, fill = seedling)) + geom_col(width = 0.7) +
  scale_fill_manual(values = setNames(c("#762a83", "#c2a5cf", "grey85", "#a6dba0", "#1b7837"), lv), name = "Response in seedling leaves", breaks = lv,
                    labels = c("induced (FDR < 0.05)", "higher, not significant", "no change", "lower, not significant", "repressed (FDR < 0.05)")) +
  labs(x = "Genes of the field list (%)", y = NULL, title = "B  Field gene lists in seedling leaves") + theme(legend.key.size = unit(0.35, "cm")) + tt
png(file.path(out, "published_lowP_comparison.png"), width = 3300, height = 1200, res = 300)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 100)))
print(pA, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1:40)); print(pB, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 41:100))
invisible(dev.off())
cat("\ndone\n")

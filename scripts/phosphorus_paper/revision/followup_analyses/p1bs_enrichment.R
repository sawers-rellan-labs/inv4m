# Follow-up analysis 2, step 2: are PHR1 binding sites (P1BS, GNATATNC) over-represented in the promoters of the
# genes that respond to low phosphorus, and of the genes whose response changes with leaf age?
#
# Usage: Rscript p1bs_enrichment.R <promoter_motif_counts.tsv> <gene_effects_and_classes.csv> <gene_sets.rds> <output folder>
suppressMessages(library(ggplot2))
args <- commandArgs(TRUE)
m <- read.delim(args[1], stringsAsFactors = FALSE)
g <- read.csv(args[2], stringsAsFactors = FALSE)
sets_ext <- readRDS(args[3]); out <- args[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

d <- merge(g, m, by = "gene")                      # expressed genes with a promoter on chromosomes 1 to 10
cat("expressed genes:", nrow(g), " with a promoter on chromosomes 1 to 10:", nrow(d), "\n")
MOTIFS <- c(P1BS = "ATAT", "GNTATANC" = "TATA", "GNAATTNC" = "AATT", "GNTTAANC" = "TTAA", "GNATTANC/GNTAATNC" = "ATTA")

sets <- list(
  "Low P: strongly induced"        = d$fdr_P < 0.05 & d$P > 1.5,
  "Low P: strongly repressed"      = d$fdr_P < 0.05 & d$P < -1.5,
  "Leaf x P: positive"             = d$fdr_int < 0.05 & d$int > 0.5,
  "Leaf x P: negative"             = d$fdr_int < 0.05 & d$int < -0.5,
  "Leaf age: increasing"           = d$fdr_leaf < 0.05 & d$leaf > 0.5,
  "Leaf age: decreasing"           = d$fdr_leaf < 0.05 & d$leaf < -0.5,
  "GO: response to phosphate starvation" = d$gene %in% sets_ext[["Cellular response to phosphate starvation (GO:0016036)"]],
  "Positive leaf x P: follows both effects"     = d$strong_int & d$int > 0 & d$class == "follows both effects",
  "Positive leaf x P: follows low-P effect only" = d$strong_int & d$int > 0 & d$class == "follows the low-P effect only",
  "Positive leaf x P: follows leaf effect only"  = d$strong_int & d$int > 0 & d$class == "follows the leaf effect only",
  "Positive leaf x P: other"                     = d$strong_int & d$int > 0 & d$class == "other")
cat("set sizes:\n"); print(sapply(sets, sum))

one <- function(inset, core, win = "_1kb", min_sites = 1) {
  has <- d[[paste0(core, win)]] >= min_sites
  tab <- table(factor(inset, c(FALSE, TRUE)), factor(has, c(FALSE, TRUE)))
  ft <- fisher.test(tab)
  gl <- summary(glm(has ~ inset + gc_1kb, family = binomial, data = cbind(d, has = has, inset = inset)))$coefficients["insetTRUE", ]
  data.frame(n_set = sum(inset), with_site_set = sum(has & inset), pct_set = 100 * mean(has[inset]),
             pct_other = 100 * mean(has[!inset]), odds_ratio = unname(ft$estimate), p_fisher = ft$p.value,
             or_gc_adjusted = exp(gl[1]), or_lo = exp(gl[1] - 1.96 * gl[2]), or_hi = exp(gl[1] + 1.96 * gl[2]), p_gc_adjusted = gl[4])
}
res <- do.call(rbind, lapply(names(sets), function(s) do.call(rbind, lapply(names(MOTIFS), function(mn)
  cbind(set = s, motif = mn, window = "1 kb", one(sets[[s]], MOTIFS[[mn]]))))))
res500 <- do.call(rbind, lapply(names(sets), function(s) cbind(set = s, motif = "P1BS", window = "500 bp", one(sets[[s]], "ATAT", "_500"))))
res2 <- do.call(rbind, lapply(names(sets), function(s) cbind(set = s, motif = "P1BS, two or more sites", window = "1 kb", one(sets[[s]], "ATAT", "_1kb", 2))))
main <- res$motif == "P1BS" & res$set %in% names(sets)[1:7]
res$fdr_gc_adjusted <- NA; res$fdr_gc_adjusted[main] <- p.adjust(res$p_gc_adjusted[main], "BH")
all_res <- rbind(res, cbind(res500, fdr_gc_adjusted = NA), cbind(res2, fdr_gc_adjusted = NA))
write.csv(all_res, file.path(out, "p1bs_enrichment.csv"), row.names = FALSE)
cat("\n== P1BS, 1 kb promoter\n")
print(format(res[res$motif == "P1BS", c("set", "n_set", "pct_set", "pct_other", "or_gc_adjusted", "or_lo", "or_hi", "p_gc_adjusted", "fdr_gc_adjusted")], digits = 3), row.names = FALSE)
cat("\n== control motifs, GC-adjusted odds ratios (1 kb)\n")
w <- reshape(res[, c("set", "motif", "or_gc_adjusted")], idvar = "set", timevar = "motif", direction = "wide")
print(format(w, digits = 3), row.names = FALSE)
cat("\n== P1BS in the proximal 500 bp, and two or more sites in 1 kb\n")
print(format(rbind(res500, res2)[, c("set", "motif", "window", "pct_set", "pct_other", "or_gc_adjusted", "p_gc_adjusted")], digits = 3), row.names = FALSE)

## dose-response: share of promoters with a site by size of the low-P effect
d$bin <- cut(ifelse(d$fdr_P < 0.05, d$P, 0), c(-Inf, -1.5, -0.5, -1e-9, 1e-9, 0.5, 1, 1.5, 3, Inf),
             labels = c("< -1.5", "-1.5 to -0.5", "-0.5 to 0", "not significant", "0 to 0.5", "0.5 to 1", "1 to 1.5", "1.5 to 3", "> 3"))
dose <- do.call(rbind, lapply(names(MOTIFS), function(mn) {
  has <- d[[paste0(MOTIFS[[mn]], "_1kb")]] >= 1
  a <- aggregate(has, list(bin = d$bin), function(x) c(n = length(x), k = sum(x)))
  data.frame(motif = mn, bin = a$bin, n = a$x[, "n"], with_site = a$x[, "k"], pct = 100 * a$x[, "k"] / a$x[, "n"])
}))
dose$se <- sqrt(dose$pct * (100 - dose$pct) / dose$n)
write.csv(dose, file.path(out, "p1bs_by_lowP_effect.csv"), row.names = FALSE)
cat("\n== share of promoters with P1BS by low-P effect\n"); print(format(dose[dose$motif == "P1BS", ], digits = 3), row.names = FALSE)
ind <- d$fdr_P < 0.05 & d$P > 0
tr <- summary(glm(I(ATAT_1kb >= 1) ~ P + gc_1kb, binomial, d[ind, ]))$coefficients
cat("trend among induced genes (logistic, per log2 unit of induction, GC-adjusted): OR", round(exp(tr["P", 1]), 3), " p", signif(tr["P", 4], 3), "\n")

## does a P1BS go with a larger increase of the response with leaf age?
x <- d[d$fdr_P < 0.05 & d$P > 0.5, ]
x$has <- x$ATAT_1kb >= 1
f <- summary(lm(int ~ P + has, x))$coefficients
cat("\n== induced genes (FDR < 0.05, log2FC > 0.5; n =", nrow(x), "): interaction ~ low-P effect + P1BS\n"); print(signif(f, 3))
cat("mean interaction with / without P1BS:", round(tapply(x$int, x$has, mean), 3), "\n")
write.csv(as.data.frame(f), file.path(out, "interaction_by_p1bs_among_induced.csv"))

## position of the sites
pos <- function(k) as.numeric(unlist(strsplit(d$P1BS_positions_2kb[k & d$P1BS_positions_2kb != ""], ",")))
br <- seq(-2000, 0, 100)
pp <- rbind(data.frame(group = "Low P: strongly induced", mid = br[-1] - 50, per_gene = as.numeric(table(cut(pos(sets[[1]]), br))) / sum(sets[[1]])),
            data.frame(group = "All other expressed genes", mid = br[-1] - 50, per_gene = as.numeric(table(cut(pos(!sets[[1]]), br))) / sum(!sets[[1]])))
write.csv(pp, file.path(out, "p1bs_positions.csv"), row.names = FALSE)

## figure
theme_set(theme_classic(base_size = 11))
dose$kind <- ifelse(dose$motif == "P1BS", "P1BS (GNATATNC)", "Control motifs")
pA <- ggplot(dose, aes(bin, pct, group = motif, colour = kind)) +
  geom_line(aes(linewidth = kind)) + geom_point(data = dose[dose$motif == "P1BS", ], size = 2) +
  geom_errorbar(data = dose[dose$motif == "P1BS", ], aes(ymin = pct - se, ymax = pct + se), width = 0.15) +
  scale_colour_manual(values = c("P1BS (GNATATNC)" = "#762a83", "Control motifs" = "grey65"), name = NULL) +
  scale_linewidth_manual(values = c("P1BS (GNATATNC)" = 0.9, "Control motifs" = 0.4), guide = "none") +
  labs(x = "Low-P effect (log2 FC; FDR < 0.05)", y = "Promoters with at least one site (%)", title = "A  Sites by size of the low-P response") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = c(0.3, 0.9), plot.title = element_text(face = "bold", size = 11))
fr <- res[res$set %in% names(sets)[1:7], ]
fr$set <- factor(fr$set, rev(names(sets)[1:7])); fr$kind <- ifelse(fr$motif == "P1BS", "P1BS (GNATATNC)", "Control motifs")
pB <- ggplot(fr, aes(or_gc_adjusted, set, colour = kind)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_point(data = fr[fr$motif != "P1BS", ], size = 1.3, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  geom_errorbarh(data = fr[fr$motif == "P1BS", ], aes(xmin = or_lo, xmax = or_hi), height = 0.2) +
  geom_point(data = fr[fr$motif == "P1BS", ], size = 2.4) + scale_x_log10() +
  scale_colour_manual(values = c("P1BS (GNATATNC)" = "#762a83", "Control motifs" = "grey65"), guide = "none") +
  labs(x = "Odds ratio against other expressed\ngenes (adjusted for promoter GC)", y = NULL, title = "B  Enrichment by gene set") +
  theme(plot.title = element_text(face = "bold", size = 11))
pC <- ggplot(pp, aes(mid, per_gene, colour = group)) + geom_line(linewidth = 0.8) +
  scale_colour_manual(values = c("Low P: strongly induced" = "#762a83", "All other expressed genes" = "grey50"), name = NULL) +
  labs(x = "Position from the transcription start (bp)", y = "P1BS per gene per 100 bp", title = "C  Position of the sites") +
  theme(legend.position = c(0.35, 0.9), plot.title = element_text(face = "bold", size = 11))
png(file.path(out, "p1bs_enrichment.png"), width = 3600, height = 1200, res = 300)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 3, widths = c(1, 1.35, 1))))
print(pA, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
print(pC, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 3))
invisible(dev.off())
write.csv(d[, c("gene", "chr", "strand", "tss", "gc_1kb", "ATAT_500", "ATAT_1kb", "ATAT_2kb", "P1BS_positions_2kb", "leaf", "P", "int", "fdr_leaf", "fdr_P", "fdr_int", "class")],
          file.path(out, "p1bs_per_gene.csv"), row.names = FALSE)
cat("\ndone\n")

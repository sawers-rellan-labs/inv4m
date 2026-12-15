# Computed stand-in for the lab's curated GO term list (slim_to_plot.csv), used to choose which
# enriched GO BP terms are shown in Fig 4A.
#
# Rule (two steps, applied to the same DEG sets, universe and annotation as the GO notebook):
#  1. elim (Alexa et al. 2006, Bioinformatics 22:1600; threshold 0.01): terms are tested from the most
#     specific to the most general; the genes of a significant term are removed from all its ancestors
#     before these are tested. A term passes when its elim p-value is below 0.01 in at least one DEG set.
#     This keeps the most specific enriched terms and drops parents that are significant only because
#     of a child term.
#  2. among the terms that pass, going down from the most significant (classic test), a term is dropped
#     when its semantic similarity (Wang method, GOSemSim) to an already kept term is above 0.7.
# The GO notebook then plots, for each DEG set, the four most significant terms of this list, with the
# statistics of its own (classic) test.
#
# Usage: Rscript build_slim_to_plot.R <project root> <out csv>
suppressMessages({library(dplyr); library(tidyr); library(GOSemSim); library(GO.db)})
a <- commandArgs(TRUE)
root <- a[1]; out <- a[2]
elim_cutoff <- 0.01; sim_cutoff <- 0.7
source(file.path(root, "scripts/utils/rerun_shims.R"))
if (requireNamespace("clusterProfiler", quietly = TRUE)) suppressMessages(library(clusterProfiler))
effects_df <- read.csv(file.path(root, "results/phosphorus_paper/intermediate/predictor_effects_leaf_interaction_model.csv"))
TERM2NAME <- readRDS(file.path(root, "data/TERM2NAME.rds"))
TERM2GENE <- readRDS(file.path(root, "data/TERM2GENE_Fattel_2024_full.rds"))
universe <- union(effects_df$gene[effects_df$predictor == "Leaf"], effects_df$gene[effects_df$predictor == "-P"])
DEGs <- with(effects_df %>% filter(is_strong_DEG), list(
  Leaf.Down = gene[predictor == "Leaf" & regulation == "Downregulated"],
  Leaf.Up = gene[predictor == "Leaf" & regulation == "Upregulated"],
  `-P.Down` = gene[predictor == "-P" & regulation == "Downregulated"],
  `-P.Up` = gene[predictor == "-P" & regulation == "Upregulated"],
  `Leaf:-P.Down` = gene[predictor == "Leaf:-P" & regulation == "Downregulated"],
  `Leaf:-P.Up` = gene[predictor == "Leaf:-P" & regulation == "Upregulated"]))
DEGs <- lapply(DEGs, unique)

# classic test, exactly as in the GO notebook
ego <- function(x, ontology = "BP") enricher(gene = x, pvalueCutoff = 0.05, pAdjustMethod = "none",
  universe = universe, minGSSize = 10, maxGSSize = 500, qvalueCutoff = 0.2,
  TERM2GENE = TERM2GENE[TERM2GENE$GO %in% TERM2NAME[[ontology]]$go_id, ], TERM2NAME = TERM2NAME[[ontology]])
comp <- compareCluster(geneCluster = DEGs, fun = ego)
classic <- comp@compareClusterResult %>% mutate(Cluster = as.character(Cluster))
cat("DEGs per set:\n"); print(sapply(DEGs, length))
cat("Enriched terms per set (classic test):\n"); print(table(factor(classic$Cluster, names(DEGs))))

# step 1: elim
t2g <- TERM2GENE[TERM2GENE$GO %in% TERM2NAME$BP$go_id & TERM2GENE$gene %in% universe, ]
bg <- unique(t2g$gene); N <- length(bg)
sets <- split(t2g$gene, t2g$GO)
anc <- as.list(GOBPANCESTOR)
# a descendant always has more ancestors than any of its ancestors, so this order tests children first
ord <- names(sets)[order(-lengths(anc[names(sets)]))]
elim <- function(query) {
  q <- intersect(query, bg); n <- length(q)
  removed <- new.env(); res <- list()
  for (t in ord) {
    g_all <- sets[[t]]
    if (length(g_all) < 10 || length(g_all) > 500) next     # size filter of the classic test
    rm <- removed[[t]]
    g <- if (is.null(rm)) g_all else setdiff(g_all, rm)
    k <- sum(g %in% q); M <- length(g)
    if (k == 0) next
    p <- phyper(k - 1, M, N - M, n, lower.tail = FALSE)
    res[[t]] <- data.frame(ID = t, M_elim = M, k_elim = k, p_elim = p)
    if (p < elim_cutoff) for (x in anc[[t]]) if (!is.null(sets[[x]])) removed[[x]] <- union(removed[[x]], g)
  }
  bind_rows(res)
}
el <- bind_rows(lapply(DEGs, elim), .id = "Cluster")
tab <- classic %>% inner_join(el, by = c("Cluster", "ID")) %>% mutate(pass_elim = p_elim < elim_cutoff)
cat("Terms that pass elim per set:\n"); print(table(factor(tab$Cluster[tab$pass_elim], names(DEGs))))

# step 2: semantic similarity among the terms that pass
cand <- tab %>% filter(pass_elim) %>% group_by(ID, Description) %>%
  summarise(min_p = min(pvalue), sets = paste(Cluster, collapse = ";"), .groups = "drop") %>% arrange(min_p)
sem <- godata(ont = "BP")
sim <- mgoSim(cand$ID, cand$ID, semData = sem, measure = "Wang", combine = NULL); sim[is.na(sim)] <- 0
kept <- character(0); rep_of <- setNames(rep(NA_character_, nrow(cand)), cand$ID)
for (id in cand$ID) {
  if (length(kept) && any(sim[id, kept] > sim_cutoff)) rep_of[id] <- kept[which.max(sim[id, kept])]
  else { kept <- c(kept, id); rep_of[id] <- id }
}
cand$kept <- cand$ID %in% kept
cand$similar_to <- ifelse(cand$kept, NA, cand$Description[match(rep_of[cand$ID], cand$ID)])
cat("Terms that pass elim (union):", nrow(cand), "; kept after the similarity step:", length(kept), "\n")
slim <- cand %>% filter(kept) %>% dplyr::select(ID, Description, min_p, sets)
write.csv(slim, out, row.names = FALSE)
all_terms <- tab %>% left_join(cand %>% dplyr::select(ID, kept, similar_to), by = "ID") %>%
  mutate(in_term_list = !is.na(kept) & kept) %>%
  dplyr::select(Cluster, ID, Description, GeneRatio, BgRatio, pvalue, qvalue, Count, p_elim, pass_elim, in_term_list, similar_to, geneID)
write.csv(all_terms, sub("\\.csv$", "_all_enriched_terms.csv", out), row.names = FALSE)
cat("Listed terms per set:\n"); print(table(factor(classic$Cluster[classic$ID %in% kept], names(DEGs))))

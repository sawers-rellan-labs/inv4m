# Full GO and KEGG enrichment tables of the rerun (same calls as the notebooks), for the manuscript text.
suppressMessages({library(dplyr); library(tidyr)})
source(here::here("scripts", "utils", "setup_paths.R"))
paths <- setup_project_paths("phosphorus_paper")
source(here::here("scripts/utils/rerun_shims.R"))
out <- commandArgs(TRUE)[1]
effects_df <- read.csv(file.path(paths$intermediate, "predictor_effects_leaf_interaction_model.csv"))
redundant_DEGs <- with(effects_df %>% filter(is_strong_DEG), {
  list(
    Leaf.Down = gene[predictor == "Leaf" & regulation == "Downregulated"],
    Leaf.Up = gene[predictor == "Leaf" & regulation == "Upregulated"],
    `-P.Down` = gene[predictor == "-P" & regulation == "Downregulated"],
    `-P.Up` = gene[predictor == "-P" & regulation == "Upregulated"],
    `Leaf:-P.Down` = gene[predictor == "Leaf:-P" & regulation == "Downregulated"],
    `Leaf:-P.Up` = gene[predictor == "Leaf:-P" & regulation == "Upregulated"]
  )
})
DEGs <- lapply(redundant_DEGs, unique)
# KEGG
id_map <- read.csv(file.path(paths$data, "Gene_xRef.csv"), header = FALSE); colnames(id_map) <- c("gene", "v5")
conv <- function(g) as.character(na.omit(unique(id_map$gene[id_map$v5 %in% g])))
DEGs_kegg <- lapply(DEGs, conv)
kegg <- lapply(names(DEGs_kegg), function(x) {
  r <- enrichKEGG(gene = DEGs_kegg[[x]], organism = "zma", pvalueCutoff = 0.05, keyType = "ncbi-geneid")
  if (is.null(r)) return(NULL)
  r@result %>% mutate(Cluster = x) %>% select(Cluster, everything())
}) %>% bind_rows()
write.csv(kegg, file.path(out, "kegg_all_tested_pathways.csv"), row.names = FALSE)
cat("KEGG rows", nrow(kegg), " enriched (p.adjust<0.05):", sum(kegg$p.adjust < 0.05), "\n")
print(table(kegg$Cluster[kegg$p.adjust < 0.05]))
# GO
TERM2NAME <- readRDS(file.path(paths$data, "TERM2NAME.rds"))
TERM2GENE <- readRDS(file.path(paths$data, "TERM2GENE_Fattel_2024_full.rds"))
universe <- unique(effects_df$gene)
cat("universe", length(universe), "\n")
ego <- function(x, ontology = "BP") {
  enricher(gene = x, pvalueCutoff = 0.05, pAdjustMethod = "none", universe = universe, minGSSize = 10,
           maxGSSize = 500, qvalueCutoff = 0.2,
           TERM2GENE = TERM2GENE[TERM2GENE$GO %in% TERM2NAME[[ontology]]$go_id, ], TERM2NAME = TERM2NAME[[ontology]])
}
go <- lapply(names(DEGs), function(x) {
  r <- ego(DEGs[[x]]); if (is.null(r)) return(NULL)
  d <- r@result; if (nrow(d) == 0) return(NULL)
  d$BH <- NA_real_
  d %>% mutate(Cluster = x) %>% select(Cluster, everything())
}) %>% bind_rows()
write.csv(go, file.path(out, "go_bp_all_tested_terms.csv"), row.names = FALSE)
cat("GO enriched rows", nrow(go), "\n"); print(table(go$Cluster))
cat("GO terms with q<0.05:\n"); print(table(go$Cluster[go$qvalue < 0.05]))

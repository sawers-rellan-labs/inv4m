# Stand-in for the lab's senesence_hubs_ojeda2026.tab (63 hub genes, received from Jonathan Ojeda-Rivera
# before publication). Built from the public repository github.com/jonathan-or/grass-senescence-atlas
# (commit b4ddd3e): the 40 orthogroups with the highest module membership (kME) in the leaf senescence
# module m2_blue (557 orthogroups; module eigengene vs photosynthetic index rho = -0.78), mapped to maize
# genes. Check: the 16 hub genes flagged in the submitted S1 File are all in this module, at kME ranks 1 to 39.
# Usage: Rscript build_senescence_hubs.R <repo dir> <gene_symbol.tab> <S1_File.csv> <out tab>
suppressMessages(library(dplyr))
a <- commandArgs(TRUE)
res <- file.path(a[1], "06_gene_network_analysis/results")
k <- read.csv(file.path(res, "07_gene_kME_table_leaf.csv"))
z <- read.csv(file.path(res, "06b_gene_module_assignments_with_Zea.csv"))
sym <- read.delim(file.path(a[1], "06_gene_network_analysis/data/OG_symbols_m2_blue.txt"))
n_top <- 40
top <- k %>% filter(module_color == "blue") %>% arrange(desc(kME_blue)) %>% mutate(hub_rank = row_number()) %>%
  slice_head(n = n_top) %>% select(OG, kME = kME_blue, hub_rank)
out <- top %>% inner_join(z %>% filter(module_color == "blue") %>% select(OG, gene = GeneID), by = "OG") %>%
  left_join(sym, by = "OG") %>%
  transmute(gene, symbol = OG_symbol, functional_process = "leaf senescence module m2_blue", OG, hub_rank, kME) %>%
  arrange(hub_rank, gene)
s1 <- read.csv(a[3]); known <- unique(s1$gene[s1$is_hub])
cat("orthogroups:", n_top, " maize genes:", n_distinct(out$gene), "\n")
cat("hub genes flagged in the submitted S1 File:", length(known), "; in this list:", sum(known %in% out$gene), "\n")
write.table(out, a[4], sep = "\t", quote = FALSE, row.names = FALSE, na = "")

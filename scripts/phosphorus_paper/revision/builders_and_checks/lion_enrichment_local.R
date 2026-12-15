# Local LION lipid enrichment (stand-in for the LION/web run, whose output file was not available).
#
# Same procedure as LION/web "ranking mode" with the two-sided Kolmogorov-Smirnov test
# (Molenaar et al. 2019, GigaScience 8:giz061; app source github.com/martijnmolenaar/LION-web):
#   1. lipids are matched to LION by name, or else by the term of their lipid class; unmatched
#      lipids (LION has no plant glycolipids) are left out of the test universe;
#   2. each lipid inherits the LION terms of all ancestors of its node in the LION graph;
#   3. lipids are ranked by a statistic; for every term with more than 2 lipids a two-sided KS test
#      compares the ranks of the term's lipids with the ranks of all other lipids; the enrichment
#      score (ES) is the signed maximum of the running difference of the two rank distributions;
#   4. a parent term with exactly the same lipids as a term one level below it is dropped;
#   5. FDR = Benjamini-Hochberg over the reported terms.
# Only data files of the LION project are read (association table and term graph); no LION or
# topOnto code is run.
#
# Usage:
#   Rscript lion_enrichment_local.R <LION_association.txt> <DB.sqlite> <mode> <input> <out.csv> [detail.csv]
#   mode "model": <input> = lipid effect table (predictor, response, t, logFC); ranks by the
#                 moderated t of the -P effect (or logFC with LION_RANK=logFC)
#   mode "rawfc": <input> = raw peak area table + model inputs rds, "a.csv;b.rds"; ranks all raw
#                 columns by log2(mean low P / mean high P)  (check against the lab's own LION run)
suppressMessages({library(DBI); library(RSQLite)})
a <- commandArgs(TRUE)
assoc_file <- a[1]; db_file <- a[2]; mode <- a[3]; input <- a[4]; out <- a[5]
detail <- if (length(a) > 5) a[6] else NA

## ---- LION data ----
assoc <- read.delim(assoc_file, header = FALSE, quote = "", stringsAsFactors = FALSE,
                    col.names = c("lipid", "node"))
assoc$lipid <- gsub(" ", "", assoc$lipid)                       # the app removes spaces
con <- dbConnect(SQLite(), db_file, flags = SQLITE_RO)
term <- dbGetQuery(con, "select _id, id, term from term")
par <- dbGetQuery(con, "select _id, _parent_id from parents")
dbDisconnect(con)
id_of <- setNames(term$id, term$`_id`)
name_of <- setNames(term$term, term$id)
parents <- split(id_of[as.character(par$`_parent_id`)], id_of[as.character(par$`_id`)])
anc_cache <- new.env()
ancestors <- function(n) {                                       # node and all its ancestors
  if (!is.null(anc_cache[[n]])) return(anc_cache[[n]])
  r <- unique(c(n, unlist(lapply(parents[[n]], ancestors))))
  assign(n, r, envir = anc_cache); r
}

## ---- lipid names: MS-DIAL column names to LION notation ----
to_lion <- function(x) {
  p <- regmatches(x, regexec("^([A-Za-z]+)_([0-9]+)_([0-9]+)$", x))
  sapply(p, function(m) {
    if (length(m) < 4) return(NA_character_)
    cls <- m[2]; fa <- paste0(m[3], ":", m[4])
    if (cls %in% c("LPC", "LPE", "LPG", "LPI")) sprintf("%s(%s/0:0)", sub("^L", "", cls), fa)   # lyso lipids
    else sprintf("%s(%s)", cls, fa)
  })
}

## ---- ranking statistic (higher = higher under low P) ----
if (mode == "model") {
  eff <- read.csv(input, stringsAsFactors = FALSE)
  eff <- eff[eff$predictor == "-P", ]
  how <- Sys.getenv("LION_RANK", "t")
  stat <- setNames(eff[[how]], eff$response)
} else {
  f <- strsplit(input, ";")[[1]]
  raw <- read.csv(f[1], check.names = FALSE)
  d <- readRDS(f[2])$d
  raw$tube <- sub(".*_(R[0-9]+)$", "\\1", raw$sampleID)
  m <- raw[match(sub("^S", "R", rownames(d)), raw$tube), ]
  lip <- setdiff(colnames(raw), c("sampleID", "tube"))
  M <- t(as.matrix(m[, lip])); storage.mode(M) <- "numeric"
  low <- d$Treatment == "-P"
  stat <- apply(M, 1, function(r) log2(mean(r[low]) / mean(r[!low])))
  how <- "log2 ratio of raw means"
}
lion_name <- to_lion(names(stat))
node <- assoc$node[match(lion_name, assoc$lipid)]
matched_by <- ifelse(is.na(node), NA, "name")
# As in the app's "smart matching": a lipid whose name is not in LION gets the LION term of its
# lipid class (head group rule table of the app, diacyl / triacyl linkage). Fatty acid terms are
# not added for these lipids.
rules <- read.csv(file.path(dirname(assoc_file), "20191008 LIONterms_rules.csv"), stringsAsFactors = FALSE)
rules <- rules[rules$RULE2 %in% c("", "D"), ]
cls_of <- sub("\\(.*", "", lion_name)
by_rule <- is.na(node) & !is.na(lion_name) & cls_of %in% rules$RULE1
node[by_rule] <- rules$LION[match(cls_of[by_rule], rules$RULE1)]
matched_by[by_rule] <- "class rule"
tab <- data.frame(lipid = names(stat), lion_name = lion_name, node = node, matched_by = matched_by,
                  stat = stat, stringsAsFactors = FALSE)
cat(sprintf("Ranking: %s. Lipids: %d, matched to LION: %d (by name %d, by class rule %d)\n", how,
            nrow(tab), sum(!is.na(node)), sum(matched_by %in% "name"), sum(matched_by %in% "class rule")))
cat("Unmatched by class:\n"); print(table(sub("_.*", "", tab$lipid[is.na(tab$node)])))
m <- tab[!is.na(tab$node), ]
m$rank <- rank(-m$stat)                                          # rank 1 = most increased under low P
ann <- lapply(m$node, ancestors)
terms <- unique(unlist(ann))
members <- lapply(setNames(terms, terms), function(tm) vapply(ann, function(x) tm %in% x, logical(1)))
n_ann <- vapply(members, sum, numeric(1))

## ---- KS test and enrichment score (ks.test.2 of topOnto, written out) ----
ks2 <- function(rk, mem) {
  x <- rk[mem]; y <- rk[!mem]; nx <- length(x); ny <- length(y)
  w <- c(x, y)
  z <- cumsum(ifelse(order(w) <= nx, 1 / nx, -1 / ny))
  if (length(unique(w)) < nx + ny) z <- z[c(which(diff(sort(w)) != 0), nx + ny)]
  es <- z[which.max(abs(z))]
  p <- suppressWarnings(ks.test(x, y, alternative = "two.sided", exact = (nx * ny < 10000))$p.value)
  c(es = es, p = p)
}
keep <- grepl("^LION", terms) & n_ann > 2 & n_ann < nrow(m)
res <- t(vapply(terms[keep], function(tm) ks2(m$rank, members[[tm]]), numeric(2)))
res <- data.frame(term_id = terms[keep], discription = unname(name_of[terms[keep]]),
                  annotated = n_ann[keep], p = res[, "p"], es = res[, "es"], stringsAsFactors = FALSE)

## ---- drop a parent term that holds the same lipids as a term one level below ----
used <- unique(unlist(ann))
lev_cache <- new.env()
level <- function(n) {                                           # 1 + longest path to the root
  if (!is.null(lev_cache[[n]])) return(lev_cache[[n]])
  p <- intersect(parents[[n]], used)
  r <- if (length(p) == 0) 1 else 1 + max(vapply(p, level, numeric(1)))
  assign(n, r, envir = lev_cache); r
}
res$level <- vapply(res$term_id, level, numeric(1))
key <- vapply(res$term_id, function(tm) paste(which(members[[tm]]), collapse = ","), character(1))
drop <- character(0)
for (k in unique(key[duplicated(key)])) {
  g <- res[key == k, ]
  for (i in seq_len(nrow(g))) for (j in seq_len(nrow(g)))
    if (g$level[i] - g$level[j] == 1) drop <- c(drop, g$term_id[j])
}
res <- res[!res$term_id %in% drop, ]
res$fdr <- p.adjust(res$p, "fdr")
res$regulated <- ifelse(res$es > 0, "UP", "DOWN")
res <- res[order(res$p), ]
cat(sprintf("Terms reported: %d (dropped as redundant parents: %d). FDR < 0.05: %d (UP %d, DOWN %d)\n",
            nrow(res), length(unique(drop)), sum(res$fdr < 0.05),
            sum(res$fdr < 0.05 & res$es > 0), sum(res$fdr < 0.05 & res$es < 0)))
outdf <- data.frame("Term ID" = res$term_id, Discription = res$discription, Annotated = res$annotated,
                    "p-value" = res$p, "FDR q-value" = res$fdr, ES = res$es, Regulated = res$regulated,
                    check.names = FALSE)
write.csv(outdf, out, row.names = FALSE)
print(head(data.frame(res[, c("term_id", "discription", "annotated")], p = signif(res$p, 3),
                      fdr = signif(res$fdr, 3), es = round(res$es, 3)), 28), row.names = FALSE)
if (!is.na(detail)) {
  tab$in_test <- !is.na(tab$node)
  tab$rank <- m$rank[match(tab$lipid, m$lipid)]
  write.csv(tab, detail, row.names = FALSE)
}

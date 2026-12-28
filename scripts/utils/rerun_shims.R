# Stand-ins used only when a package of the lab's notebooks is not installed in the
# cloud workspace (2026-12 figure rerun). With the real packages installed nothing here is used.

# ggfx::with_shadow draws a soft black glow under a layer. Stand-in: the layer without glow.
if (!requireNamespace("ggfx", quietly = TRUE)) {
  with_shadow <- function(x, ...) x
}

# janitor::clean_names: lower-case snake_case column names.
if (!requireNamespace("janitor", quietly = TRUE)) {
  clean_names <- function(df) {
    n <- names(df)
    n <- gsub("([a-z0-9])([A-Z])", "\\1_\\2", n)
    n <- tolower(gsub("[^A-Za-z0-9]+", "_", n))
    n <- gsub("^_+|_+$", "", n)
    names(df) <- make.unique(n, sep = "_")
    df
  }
}

# ---------------------------------------------------------------------------------------
# clusterProfiler / DOSE stand-ins (Bioconductor is not reachable from the cloud workspace).
# enricher(), compareCluster() and enrichKEGG() below follow the algorithm of
# DOSE:::enricher_internal (clusterProfiler 4.x): hypergeometric test, background = annotated
# genes intersected with the universe, query = annotated query genes, set size filter applied
# after the intersection, only terms hit by at least one query gene are tested, q-values from
# qvalue::qvalue(lambda = 0.05, pi0.method = "bootstrap"), and the result filtered with
# pvalue <= cutoff, p.adjust <= cutoff, qvalue <= qvalueCutoff.
# ---------------------------------------------------------------------------------------
if (!requireNamespace("clusterProfiler", quietly = TRUE)) {

  methods::setClass("enrichResult_standin", representation(
    result = "data.frame", pvalueCutoff = "numeric", qvalueCutoff = "numeric",
    pAdjustMethod = "character", gene = "character", universe = "character"))
  methods::setClass("compareClusterResult_standin", representation(
    compareClusterResult = "data.frame", geneClusters = "list"))

  .enrich_core <- function(gene, term2gene, term2name = NULL, universe = NULL,
                           pvalueCutoff = 0.05, pAdjustMethod = "BH",
                           minGSSize = 10, maxGSSize = 500, qvalueCutoff = 0.2) {
    gene <- as.character(unique(gene))
    t2g <- unique(data.frame(term = as.character(term2gene[[1]]),
                             gene = as.character(term2gene[[2]]), stringsAsFactors = FALSE))
    t2g <- t2g[!is.na(t2g$term) & !is.na(t2g$gene), ]
    ext_id <- unique(t2g$gene)
    q_annotated <- intersect(gene, ext_id)            # query genes with an annotation
    if (length(q_annotated) == 0) return(NULL)
    if (!is.null(universe)) ext_id <- intersect(ext_id, as.character(universe))
    t2g_bg <- t2g[t2g$gene %in% ext_id, ]
    term_sets <- split(t2g_bg$gene, t2g_bg$term)
    q_sets <- lapply(term_sets, intersect, q_annotated)
    # terms that hold at least one query gene (before the universe intersection, as in DOSE)
    q_terms <- unique(t2g$term[t2g$gene %in% q_annotated])
    term_sets <- term_sets[names(term_sets) %in% q_terms]
    q_sets <- q_sets[names(term_sets)]
    sizes <- lengths(term_sets)
    keep <- sizes >= minGSSize & sizes <= maxGSSize
    if (!any(keep)) return(NULL)
    term_sets <- term_sets[keep]; q_sets <- q_sets[keep]
    k <- lengths(q_sets); M <- lengths(term_sets)
    N <- length(ext_id); n <- length(q_annotated)
    pvalues <- stats::phyper(k - 1, M, N - M, n, lower.tail = FALSE)
    over <- data.frame(
      ID = names(term_sets),
      GeneRatio = paste0(k, "/", n), BgRatio = paste0(M, "/", N),
      RichFactor = k / M, FoldEnrichment = (k / n) / (M / N),
      pvalue = pvalues, stringsAsFactors = FALSE)
    over$p.adjust <- stats::p.adjust(over$pvalue, method = pAdjustMethod)
    qobj <- tryCatch(qvalue::qvalue(p = over$pvalue, lambda = 0.05, pi0.method = "bootstrap"),
                     error = function(e) NULL)
    over$qvalue <- if (inherits(qobj, "qvalue")) qobj$qvalues else NA_real_
    over$geneID <- vapply(q_sets, paste, character(1), collapse = "/")
    over$Count <- as.integer(k)
    desc <- over$ID
    if (!is.null(term2name)) {
      tn <- unique(data.frame(term = as.character(term2name[[1]]),
                              name = as.character(term2name[[2]]), stringsAsFactors = FALSE))
      m <- match(over$ID, tn$term)
      desc <- ifelse(is.na(m), over$ID, tn$name[m])
    }
    over <- data.frame(ID = over$ID, Description = desc, over[, -1], stringsAsFactors = FALSE)
    over <- over[order(over$pvalue), ]
    rownames(over) <- over$ID
    methods::new("enrichResult_standin", result = over, pvalueCutoff = pvalueCutoff,
                 qvalueCutoff = qvalueCutoff, pAdjustMethod = pAdjustMethod, gene = gene,
                 universe = ext_id)
  }

  .get_enriched <- function(x) {
    over <- x@result
    over <- over[over$pvalue <= x@pvalueCutoff, ]
    over <- over[over$p.adjust <= x@pvalueCutoff, ]
    if (!any(is.na(over$qvalue))) over <- over[over$qvalue <= x@qvalueCutoff, ]
    over
  }
  as.data.frame.enrichResult_standin <- function(x, ...) .get_enriched(x)

  enricher <- function(gene, pvalueCutoff = 0.05, pAdjustMethod = "BH", universe = NULL,
                       minGSSize = 10, maxGSSize = 500, qvalueCutoff = 0.2,
                       TERM2GENE, TERM2NAME = NULL) {
    .enrich_core(gene, TERM2GENE, TERM2NAME, universe, pvalueCutoff, pAdjustMethod,
                 minGSSize, maxGSSize, qvalueCutoff)
  }

  compareCluster <- function(geneCluster, fun, ...) {
    res <- lapply(geneCluster, function(g) {
      x <- tryCatch(fun(g, ...), error = function(e) NULL)
      if (is.null(x)) return(NULL)
      .get_enriched(x)
    })
    res <- res[!vapply(res, is.null, logical(1))]
    df <- dplyr::bind_rows(res, .id = "Cluster")
    df$Cluster <- factor(df$Cluster, levels = names(geneCluster))
    rownames(df) <- NULL
    methods::new("compareClusterResult_standin", compareClusterResult = df,
                 geneClusters = as.list(geneCluster))
  }

  # KEGG: reads a dated local copy of the KEGG REST tables (data/kegg/, see SOURCES.md):
  #   link_zma_pathway.txt (pathway, KEGG gene), list_pathway_zma.txt (pathway, name),
  #   conv_ncbi-geneid_zma.txt (KEGG gene, NCBI GeneID)
  enrichKEGG <- function(gene, organism = "zma", keyType = "kegg", pvalueCutoff = 0.05,
                         pAdjustMethod = "BH", universe = NULL, minGSSize = 10,
                         maxGSSize = 500, qvalueCutoff = 0.2,
                         kegg_dir = here::here("data", "kegg")) {
    link <- utils::read.delim(file.path(kegg_dir, sprintf("link_%s_pathway.txt", organism)),
                              header = FALSE, col.names = c("path", "kegg"),
                              stringsAsFactors = FALSE)
    link$path <- sub("^path:", "", link$path)
    nm <- utils::read.delim(file.path(kegg_dir, sprintf("list_pathway_%s.txt", organism)),
                            header = FALSE, col.names = c("path", "name"), quote = "",
                            stringsAsFactors = FALSE)
    nm$name <- sub(" - Zea mays \\(maize\\)$", "", nm$name)
    if (keyType == "ncbi-geneid") {
      conv <- utils::read.delim(file.path(kegg_dir, sprintf("conv_ncbi-geneid_%s.txt", organism)),
                                header = FALSE, col.names = c("kegg", "ncbi"),
                                stringsAsFactors = FALSE)
      link$gene <- sub("^ncbi-geneid:", "", conv$ncbi[match(link$kegg, conv$kegg)])
    } else {
      link$gene <- sub(paste0("^", organism, ":"), "", link$kegg)
    }
    link <- link[!is.na(link$gene), ]
    .enrich_core(gene, link[, c("path", "gene")], nm, universe, pvalueCutoff, pAdjustMethod,
                 minGSSize, maxGSSize, qvalueCutoff)
  }
}

# DOSE::theme_dose (same definition as in DOSE)
if (!requireNamespace("DOSE", quietly = TRUE)) {
  theme_dose <- function(font.size = 14) {
    ggplot2::theme_bw() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(colour = "black", size = font.size, vjust = 1),
        axis.text.y = ggplot2::element_text(colour = "black", size = font.size, hjust = 1),
        axis.title = ggplot2::element_text(margin = ggplot2::margin(10, 5, 0, 0),
                                           color = "black", size = font.size),
        axis.title.y = ggplot2::element_text(angle = 90))
  }
} else {
  theme_dose <- DOSE::theme_dose
}

# Euler diagrams: place each set label just outside its own circle, on a stretch of the circle's
# outline that no other set covers. Among those points the rule prefers one that is well clear of
# the other circles and close to straight above or below (labels above and below need no extra
# width). `angles` (named, degrees, 0 = right, 90 = top) overrides the rule for single sets.
# The submitted figure was finished by hand in a vector editor.
# `v` is the object returned by plot(<euler fit>) (eulerr 7.x), `fit` the euler fit.
euler_labels_outside <- function(v, fit, pad = 0.02, n = 720, angles = NULL) {
  e <- fit$ellipses
  k <- nrow(e)
  diagram <- v$children[[1]]$children[[1]]
  tags <- diagram$children$tags$children
  size <- max(diff(range(c(e$h - e$a, e$h + e$a))), diff(range(c(e$k - e$b, e$k + e$b))))
  th <- seq(0, 2 * pi, length.out = n + 1)[-1]
  for (i in seq_len(k)) {
    px <- e$h[i] + e$a[i] * cos(th) * cos(e$phi[i]) - e$b[i] * sin(th) * sin(e$phi[i])
    py <- e$k[i] + e$a[i] * cos(th) * sin(e$phi[i]) + e$b[i] * sin(th) * cos(e$phi[i])
    clear <- rep(Inf, n)
    for (j in setdiff(seq_len(k), i)) {
      dx <- px - e$h[j]; dy <- py - e$k[j]
      xr <- dx * cos(e$phi[j]) + dy * sin(e$phi[j])
      yr <- -dx * sin(e$phi[j]) + dy * cos(e$phi[j])
      clear <- pmin(clear, (sqrt((xr / e$a[j])^2 + (yr / e$b[j])^2) - 1) * min(e$a[j], e$b[j]))
    }
    set <- rownames(e)[i]
    ang <- atan2(py - e$k[i], px - e$h[i])
    if (!is.null(angles) && set %in% names(angles)) {
      want <- angles[[set]] * pi / 180
      mid <- which.max(cos(ang - want))
    } else {
      if (!any(clear > 0.01 * size)) next
      cap <- 0.08 * size
      score <- pmin(pmax(clear, 0), cap) / cap + abs(sin(ang))
      score[clear <= 0.01 * size] <- -Inf
      mid <- which.max(score)
    }
    ux <- (px[mid] - e$h[i]); uy <- (py[mid] - e$k[i]); ul <- sqrt(ux^2 + uy^2)
    ux <- ux / ul; uy <- uy / ul
    lab <- tags[[i]]$children[[1]]
    lab$x <- grid::unit(px[mid] + pad * size * ux, "native")
    lab$y <- grid::unit(py[mid] + pad * size * uy, "native")
    lab$hjust <- 0.5 - 0.5 * ux
    lab$vjust <- 0.5 - 0.5 * uy
    lab$just <- NULL
    tags[[i]]$children[[1]] <- lab
  }
  diagram$children$tags$children <- tags
  v$children[[1]]$children[[1]] <- diagram
  v
}

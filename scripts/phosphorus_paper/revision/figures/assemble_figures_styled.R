#!/usr/bin/env Rscript
# Assemble the composite figures of the phosphorus paper from the panels that
# the notebooks write, and draw the two Manhattan plots of Figure S7.
#
# Usage: Rscript assemble_figures.R <repo working copy> <output folder>
#
# Panels come from <repo>/results/phosphorus_paper/figures and the gene
# statistics from <repo>/results/phosphorus_paper/intermediate.
# Nothing here fits a model: it only arranges images and plots one table.
#
# STYLE (12 December 2026): this copy sets the letters, headings and the Manhattan plots in the common style of
# the paper (paper_style.R, beside this file). The panels must come from the notebooks patched by
# style_patches.py. Sizes are given in points at the printed size and scaled by the canvas width.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  library(cowplot)
  library(magick)
})

args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
out  <- args[2]
fig  <- file.path(root, "results", "phosphorus_paper", "figures")
int  <- file.path(root, "results", "phosphorus_paper", "intermediate")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(here, "paper_style.R"))

# ---------------------------------------------------------------- helpers ----

panel <- function(name) {
  f <- file.path(fig, name)
  if (!file.exists(f)) stop("panel not found: ", f)
  image_read(f)
}

# Draw an image so that it fills the box it is given (the box has its shape).
img <- function(im) ggdraw() + draw_image(im, scale = 1)

shape <- function(im) {
  i <- image_info(im)
  i$height / i$width
}

letter <- function(p, labels, x, y, size = 30) {
  p + draw_plot_label(labels, x = x, y = y, size = size, fontface = "bold",
                      hjust = 0, vjust = 1)
}

save_fig <- function(p, name, width, height, dpi = 300) {
  ggsave(file.path(out, paste0(name, ".png")), p, width = width,
         height = height, units = "in", dpi = dpi, bg = "white")
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = width,
         height = height, units = "in", bg = "white")
  cat(sprintf("%s: %.1f x %.1f in\n", name, width, height))
}

# --------------------------------------------------------------- Figure 3 ----
# A transcript MDS, B transcript volcanoes (top_panel.png)
# C lipid MDS, D lipid volcanoes (bottom_panel.png)
# E lipid trajectories (lipid_trajectory_6panel.png)

top    <- panel("top_panel.png")
bottom <- panel("bottom_panel.png")
traj   <- panel("lipid_trajectory_6panel.png")

w3   <- 18
gap  <- 0.35                      # room for the x axis title under panel D
h3   <- w3 * (shape(top) + shape(bottom) + shape(traj)) + gap
r3   <- c(w3 * shape(top), w3 * shape(bottom), gap, w3 * shape(traj)) / h3
xlab <- ggdraw() +
  draw_label(expression(log[2] * "(Fold Change)"), x = 2 / 3, y = 0.55,
             size = style_pt("axis_title", w3))
fig3 <- plot_grid(img(top), img(bottom), xlab, img(traj), ncol = 1,
                  rel_heights = r3)
y_top    <- 1
y_bottom <- 1 - r3[1]
y_traj   <- 1 - sum(r3[1:3])
fig3 <- letter(fig3, c("A", "B", "C", "D", "E"),
               x = c(0.003, 0.335, 0.003, 0.335, 0.003),
               y = c(y_top, y_top, y_bottom, y_bottom, y_traj + 0.004),
               size = style_pt("letter", w3))
save_fig(fig3, "Figure_3", w3, h3, dpi = 150)

# --------------------------------------------------------------- Figure 4 ----
# Written whole by Annotation_assembly.Rmd.
file.copy(file.path(fig, "combined_enrichment_figure.png"),
          file.path(out, "Figure_4.png"), overwrite = TRUE)
file.copy(file.path(fig, "combined_enrichment_figure.svg"),
          file.path(out, "Figure_4.svg"), overwrite = TRUE)

# --------------------------------------------------------------- Figure 5 ----
# A, B gene set trends and example genes (left_panel2.png)
# C Leaf x -P volcano, D gene set trends by treatment
# E, F Leaf x -P gene trajectories and example genes (right_panel.png)

left  <- panel("left_panel2.png")
volc  <- panel("volcano_plot_LeafxP.png")
trt   <- panel("combined_by_treatment_xpindex.png")
right <- panel("right_panel.png")

h5      <- 15
w_left  <- h5 / shape(left)
w_right <- h5 / shape(right)
w_mid   <- h5 / (shape(volc) + shape(trt))
w5      <- w_left + w_mid + w_right
mid <- plot_grid(img(volc), img(trt), ncol = 1,
                 rel_heights = c(shape(volc), shape(trt)))
body5 <- plot_grid(img(left), mid, img(right), nrow = 1,
                   rel_widths = c(w_left, w_mid, w_right))
x_mid   <- w_left / w5
x_right <- (w_left + w_mid) / w5
# Headings. The notebooks draw the panels without them; the submitted figure
# carried the same headings. "Negative" and "Positive" name the two groups of
# Leaf x -P genes in panel E (left and right facet).
head_h <- 1.7
times  <- "\u00D7"
head5 <- ggdraw() +
  draw_label("Gene Set Transcription\nMean Trend", x = x_mid * 0.55, y = 0.5,
             size = style_pt("strip", w5), fontface = "bold", lineheight = 0.9) +
  draw_label(paste("Leaf", times, "-P"), x = x_mid + (x_right - x_mid) * 0.55,
             y = 0.62, size = style_pt("strip", w5), fontface = "bold") +
  draw_label(paste("Leaf", times, "-P"), x = x_right + (1 - x_right) * 0.57,
             y = 0.72, size = style_pt("strip", w5), fontface = "bold") +
  draw_label("Negative", x = x_right + (1 - x_right) * 0.36, y = 0.2, size = style_pt("axis_title", w5)) +
  draw_label("Positive", x = x_right + (1 - x_right) * 0.79, y = 0.2, size = style_pt("axis_title", w5))
fig5 <- plot_grid(head5, body5, ncol = 1, rel_heights = c(head_h, h5))
hb   <- h5 / (h5 + head_h)            # share of the height below the headings
y_d  <- hb * (1 - shape(volc) / (shape(volc) + shape(trt)))
fig5 <- letter(fig5, c("A", "B", "C", "D", "E", "F"),
               x = c(0.002, 0.002, x_mid, x_mid, x_right, x_right),
               y = c(1, hb * 0.6, 1, y_d, 1, hb * 0.6), size = style_pt("letter", w5))
save_fig(fig5, "Figure_5", w5, h5 + head_h, dpi = 150)

# -------------------------------------------------------------- Figure S6 ----
file.copy(file.path(fig, "FigS_DEG_analysis.png"),
          file.path(out, "Figure_S6.png"), overwrite = TRUE)
file.copy(file.path(fig, "FigS_DEG_analysis.svg"),
          file.path(out, "Figure_S6.svg"), overwrite = TRUE)

# -------------------------------------------------------------- Figure S7 ----
# A, B Manhattan plots of the low phosphorus effect and of Inv4m x -P;
# C lipid Leaf x -P volcano. The Manhattan plots are drawn here from the
# exported gene statistics (the submitted ones came from an interactive
# script that is not part of the notebooks).

effects <- read.csv(file.path(int, "predictor_effects_leaf_interaction_model.csv"),
                    check.names = FALSE)
effects <- effects[effects$CHR %in% as.character(1:10) & !is.na(effects$BP), ]
effects$CHR <- as.integer(effects$CHR)

chr_len <- effects %>% group_by(CHR) %>%
  summarise(len = max(BP), .groups = "drop") %>% arrange(CHR) %>%
  mutate(offset = cumsum(as.numeric(len)) - len, mid = offset + len / 2)

w7 <- 16.5                       # canvas of S7 Fig, inches
chr_cols <- rep(c("#D95319", "#EDB120", "#7E2F8E", "#77AC30", "#4DBEEE"), 2)

manhattan <- function(pred, title, n_label = 5, label_genes = NULL,
                      show_x = TRUE, y_min_top = NULL) {
  d <- effects %>% filter(predictor == pred) %>%
    inner_join(chr_len, by = "CHR") %>%
    mutate(x = BP + offset, y = -log10(adj.P.Val))
  n_deg <- sum(d$adj.P.Val < 0.05)
  lab <- d %>% filter(!is.na(locus_label), locus_label != "")
  if (is.null(label_genes)) {
    lab <- lab %>% arrange(adj.P.Val) %>% head(n_label)
  } else {
    lab <- lab %>% filter(locus_label %in% label_genes)
  }
  y_top <- max(d$y, y_min_top, na.rm = TRUE)
  p <- ggplot(d, aes(x, y, colour = factor(CHR))) +
    geom_point(size = 0.35, alpha = 0.8) +
    geom_hline(yintercept = -log10(0.05), colour = "red", linewidth = 0.4) +
    geom_text_repel(data = lab, aes(label = locus_label), colour = "black",
                    fontface = "italic", size = style_mm("label", w7), nudge_y = 0.12 * y_top,
                    min.segment.length = 0, segment.size = 0.3,
                    box.padding = 0.4, max.overlaps = Inf, seed = 1) +
    scale_colour_manual(values = chr_cols, guide = "none") +
    scale_x_continuous(breaks = chr_len$mid, labels = chr_len$CHR,
                       expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(0, y_top * 1.3),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(x = if (show_x) "Chromosome" else NULL,
         y = expression(-log[10] * "(" * italic(FDR) * ")"),
         title = title(n_deg)) +
    theme_paper(w7) +
    theme(plot.title = ggtext::element_markdown(hjust = 1, face = "bold",
                                                size = style_pt("strip", w7)),
          axis.line.x = element_blank(), axis.ticks.x = element_blank())
  if (!show_x) p <- p + theme(axis.text.x = element_blank())
  attr(p, "n_deg") <- n_deg
  p
}

fmt <- function(n) format(n, big.mark = ",")
man_p <- manhattan("-P", function(n) paste0("-P: ", fmt(n), " DEGs"),
                   show_x = FALSE)
man_gp <- manhattan(
  "Inv4m:-P",
  function(n) paste0("*Inv4m* \u00D7 -P: ", fmt(n), " DEGs"),
  n_label = 1, y_min_top = 2
)
cat("Manhattan -P DEGs plotted:", attr(man_p, "n_deg"),
    " Inv4m:-P DEGs plotted:", attr(man_gp, "n_deg"), "\n")
cat("smallest FDR for Inv4m:-P:",
    signif(min(effects$adj.P.Val[effects$predictor == "Inv4m:-P"]), 3), "\n")

lip   <- panel("lipid_volcano_leafP_TIC.png")
left7 <- plot_grid(man_p, man_gp, ncol = 1, rel_heights = c(1, 1.12),
                   align = "v", axis = "lr")
# heading of the lipid panel, as in the submitted figure
lip_head <- ggdraw() + draw_label("Leaf \u00D7 -P", x = 0.58, y = 0.45, size = style_pt("strip", w7),
                                  fontface = "bold")
right7 <- plot_grid(lip_head, img(lip), ncol = 1, rel_heights = c(0.09, 1))
figS7 <- plot_grid(left7, right7, nrow = 1, rel_widths = c(1.35, 1))
figS7 <- letter(figS7, c("A", "B", "C"), x = c(0.002, 0.002, 0.58),
                y = c(1, 0.53, 1), size = style_pt("letter", w7))
save_fig(figS7, "Figure_S7", w7, 7, dpi = 200)

# -------------------------------------------------------- Figures S8, S9 ----
file.copy(file.path(fig, "lipid_composition_combined_final.png"),
          file.path(out, "Figure_S8.png"), overwrite = TRUE)
file.copy(file.path(fig, "lipid_composition_combined_final.svg"),
          file.path(out, "Figure_S8.svg"), overwrite = TRUE)
file.copy(file.path(fig, "sup_fig_7.png"),
          file.path(out, "Figure_S9.png"), overwrite = TRUE)

cat("done\n")

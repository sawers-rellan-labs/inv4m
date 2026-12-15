#!/usr/bin/env Rscript
# Field trait figures in the common style of the paper (paper_style.R):
#   Figure_1.png    panels A, B (cut from the submitted figure, labels set again) and C to H, lines pooled
#   Figure_S1.png   plant height and kernel traits, lines pooled
#   Figure_S2.png   Inv4m against CTRL within each treatment: anthesis and plant height
#   Figure_S12.png  the data panels of Figure 1 for each line
#
# Usage:
#   Rscript field_figures.R <corrected phenotypes csv> <bracket contrasts csv> <fitted curves csv> \
#       <submitted Figure_1.png> <out dir>
#
# Inputs are the outputs of the lab notebooks (see ../../figure1/figure1_tight.R, from which this script is
# derived; data, models and contrasts are unchanged). Brackets are contrasts of the lab's family of 144
# field trait tests (Benjamini-Hochberg): "marginal" for the pooled panels, "per_Genotype" for S12 and
# "per_Treatment" for S2.
#
# What differs from figure1_tight.R is the type only: sizes come from paper_style.R, axis text is plain,
# panel letters are 12 pt at the printed size, and the labels that were part of the cut image of panels
# A and B (set in another face at 11 to 18 pt) are painted over and set again.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggpubr); library(ggbeeswarm)
  library(ggtext); library(ggfx); library(cowplot); library(magick)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("five arguments needed, see the header")
corrected_csv <- args[1]; bracket_csv <- args[2]; curves_file <- args[3]; old_fig <- args[4]; out_dir <- args[5]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "paper_style.R"))

# ---------------------------------------------------------------- settings --
fig_w    <- 12                         # canvas of a full-width figure, inches
dpi      <- 375
S  <- function(what) style_pt(what, fig_w)
MM <- function(what) style_mm(what, fig_w)
h_box    <- 2.9      # height of a row of box plot panels
h_ts     <- 3.0      # height of the stover row (has an x axis title)
h_pool   <- 3.2      # height of the single data row of the pooled version
top_let  <- 26       # top margin (pt) that holds a panel letter
pal      <- PAL_TREATMENT
shp      <- SHAPE_LINE
leaf_pal <- c("#00954A", "#A4DF56", "#D7E23C", "#FF9A1F")
ylim_stw <- c(0, 172)

glow <- function(layer) with_shadow(layer, colour = "black", x_offset = 0, y_offset = 0, sigma = 1)

theme_field <- theme_paper(fig_w) +
  theme(
    legend.position  = "none",
    axis.title.x     = element_blank(),
    strip.text       = element_markdown(size = S("strip"), face = "bold", colour = "black"),
    plot.margin      = margin(t = top_let, r = 6, b = 2, l = 4)
  )

# -------------------------------------------------------------------- data --
geno_label <- function(g) factor(ifelse(g == "Inv4m", "<i>Inv4m</i>", "CTRL"), levels = c("CTRL", "<i>Inv4m</i>"))

pheno <- read.csv(corrected_csv) %>%
  filter(genotype %in% c("CTRL", "Inv4m")) %>%
  transmute(plotId,
            Genotype  = factor(genotype, levels = c("CTRL", "Inv4m")),
            Genotype_label = geno_label(genotype),
            Treatment = factor(Treatment, levels = c("+P", "-P")),
            DTA, DTS, KW50, CD, PH, TKN, TKW, STW40, STW50, STW60, STWHV)

brackets <- read.csv(bracket_csv) %>% mutate(Genotype_label = geno_label(Genotype))

curves <- read.csv(curves_file) %>%
  transmute(sample = as.character(sample),
            Genotype = factor(as.character(Genotype), levels = c("CTRL", "Inv4m")),
            Genotype_label = geno_label(as.character(Genotype)),
            Treatment = factor(as.character(Treatment), levels = c("+P", "-P")),
            time, fittedDW)

bracket_layer <- function(br, tip = 0.02) {
  geom_bracket(data = br, aes(xmin = xmin, xmax = xmax, y.position = y.position, label = p.adj.signif),
               inherit.aes = FALSE, label.size = MM("stars"), size = 0.5, tip.length = tip,
               vjust = ifelse(br$p.adj.signif == "ns", -0.1, 0.4))
}

# ------------------------------------------- box plot panel, -P against +P --
box_panel <- function(tr, ylab, pooled, ylim = NULL, breaks = NULL) {
  if (is.null(breaks)) breaks <- scales::breaks_extended(5)
  d <- pheno %>% filter(!is.na(.data[[tr]])) %>% mutate(y = .data[[tr]])
  rng <- if (is.null(ylim)) range(d$y) else ylim
  if (pooled) {
    br <- brackets %>% filter(trait == tr, contrast_level == "marginal") %>%
      mutate(y.position = max(d$y) + 0.05 * diff(rng))
  } else {
    top <- d %>% group_by(Genotype) %>% summarise(ymax = max(y))
    br <- brackets %>% filter(trait == tr, contrast_level == "per_Genotype") %>%
      left_join(top, by = "Genotype") %>% mutate(y.position = ymax + 0.05 * diff(rng))
  }
  br <- br %>% mutate(xmin = 1, xmax = 2)
  stopifnot(nrow(br) == if (pooled) 1 else 2)
  p <- ggplot(d, aes(x = Treatment, y = y, colour = Treatment)) + theme_field +
    glow(geom_boxplot(width = 0.5, linewidth = 1, outlier.shape = NA, fill = NA))
  if (pooled) {
    p <- p + glow(geom_quasirandom(aes(shape = Genotype, group = Treatment), size = 1.5, width = 0.32)) +
      scale_shape_manual(values = shp)
  } else {
    p <- p + glow(geom_quasirandom(size = 1.3, width = 0.3)) + facet_wrap(~ Genotype_label) +
      theme(plot.margin = margin(t = 12, r = 6, b = 2, l = 4))
  }
  p + bracket_layer(br) +
    scale_colour_manual(values = pal) +
    scale_y_continuous(breaks = breaks, limits = ylim, expand = expansion(mult = c(0.04, 0.12))) +
    labs(y = ylab)
}

# ------------------------------- box plot panel, Inv4m against CTRL (S2) ----
# The lines have their own colours (PAL_LINE: CTRL grey, Inv4m blue) and symbols; gold and purple mean +P and -P.
genotype_panel <- function(tr, title, ylab) {
  d <- pheno %>% filter(!is.na(.data[[tr]])) %>% mutate(y = .data[[tr]])
  top <- d %>% group_by(Treatment) %>% summarise(ymax = max(y))
  br <- brackets %>% filter(trait == tr, contrast_level == "per_Treatment")
  stopifnot(nrow(br) == 2)
  br$Treatment <- factor(c(Genotype_at_plusP = "+P", Genotype_at_minusP = "-P")[br$contrast_name], levels = c("+P", "-P"))
  stopifnot(!anyNA(br$Treatment))
  br <- br %>% left_join(top, by = "Treatment") %>%
    mutate(xmin = 1, xmax = 2, y.position = ymax + 0.05 * diff(range(d$y)))
  ggplot(d, aes(x = Genotype_label, y = y, colour = Genotype)) + theme_field +
    glow(geom_boxplot(width = 0.5, linewidth = 1, outlier.shape = NA, fill = NA)) +
    glow(geom_quasirandom(aes(shape = Genotype), size = 1.5, width = 0.3)) +
    facet_wrap(~ Treatment) +
    bracket_layer(br) +
    scale_colour_manual(values = PAL_LINE) + scale_shape_manual(values = SHAPE_LINE) +
    scale_y_continuous(breaks = scales::breaks_extended(6), expand = expansion(mult = c(0.04, 0.12))) +
    labs(y = ylab, title = title) +
    theme(axis.text.x = element_markdown(size = S("tick"), colour = "black"),
          plot.title = element_text(size = S("head"), face = "bold", hjust = 0.5),
          plot.margin = margin(t = 4, r = 6, b = 2, l = 22))
}

# ------------------------------------------------------- stover time course --
dw <- pheno %>%
  select(plotId, Genotype, Genotype_label, Treatment, STW40, STW50, STW60, STWHV) %>%
  pivot_longer(starts_with("STW"), names_to = "trait", values_to = "STW") %>%
  filter(!is.na(STW)) %>%
  mutate(DAP = factor(c(STW40 = "40", STW50 = "50", STW60 = "60", STWHV = "121")[trait],
                      levels = c("40", "50", "60", "121")))

stover_panel <- function(pooled) {
  dodge <- 0.8
  lev <- if (pooled) "marginal" else "per_Genotype"
  top <- if (pooled) {
    dw %>% group_by(trait) %>% summarise(ymax = max(STW), .groups = "drop")
  } else {
    dw %>% group_by(trait, Genotype) %>% summarise(ymax = max(STW), .groups = "drop")
  }
  br <- brackets %>%
    filter(trait %in% c("STW40", "STW50", "STW60", "STWHV"), contrast_level == lev, p.adj.signif != "ns") %>%
    left_join(top, by = if (pooled) "trait" else c("trait", "Genotype")) %>%
    mutate(x = match(trait, c("STW40", "STW50", "STW60", "STWHV")),
           xmin = x - dodge / 4, xmax = x + dodge / 4, y.position = ymax + 5)
  p <- ggplot(dw, aes(x = DAP, y = STW, colour = Treatment)) +
    glow(geom_boxplot(width = 0.6, linewidth = 0.9, outlier.shape = NA, fill = NA,
                      position = position_dodge(dodge)))
  if (pooled) {
    p <- p + glow(geom_quasirandom(aes(shape = Genotype, group = Treatment), size = 1.4, width = 0.13,
                                   dodge.width = dodge)) +
      scale_shape_manual(values = shp, labels = c("CTRL", "<i>Inv4m</i>"))
  } else {
    p <- p + glow(geom_quasirandom(size = 1.3, width = 0.13, dodge.width = dodge)) +
      facet_wrap(~ Genotype_label)
  }
  p + bracket_layer(br, tip = 0.01) +
    scale_colour_manual(values = pal) +
    scale_y_continuous(breaks = seq(0, 150, 50), limits = ylim_stw, expand = expansion(mult = c(0.02, 0))) +
    labs(x = "Days after planting", y = "Stover dry weight [g]", colour = NULL, shape = NULL) +
    guides(colour = guide_legend(order = 1, override.aes = list(shape = 15, size = 3, linetype = 0)),
           shape = guide_legend(order = 2, override.aes = list(size = 2.5))) +
    theme_field +
    theme(
      axis.title.x = element_text(colour = "black", size = S("axis_title")),
      legend.position = "inside", legend.position.inside = c(0.01, 1.0), legend.justification = c(0, 1),
      legend.background = element_blank(), legend.key.size = unit(11, "pt"),
      legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0),
      legend.text = element_markdown(size = S("legend")),
      plot.margin = margin(t = if (pooled) top_let else 12, r = 6, b = 2, l = 4)
    )
}

curve_panel <- function(pooled) {
  p <- ggplot(curves, aes(x = time, y = fittedDW, colour = Treatment, group = sample)) +
    glow(geom_line(linewidth = 0.6)) +
    scale_colour_manual(values = pal) +
    scale_x_continuous(breaks = c(40, 60, 80, 100, 120), limits = c(38, 123), expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = seq(0, 150, 50), limits = ylim_stw, expand = expansion(mult = c(0.02, 0))) +
    labs(x = "Days after planting", y = "Fitted stover dry weight [g]") +
    theme_field +
    theme(axis.title.x = element_text(colour = "black", size = S("axis_title")),
          panel.spacing.x = unit(14, "pt"),
          plot.margin = margin(t = if (pooled) top_let else 12, r = 6, b = 2, l = 4))
  if (!pooled) p <- p + facet_wrap(~ Genotype_label)
  p
}

# ------------------------------------------------------ panels A and B ------
# Cut from the submitted figure (rows 0 to 444 of 1109 x 1264 px). The labels of the cut image are painted
# over (boxes in pixels of the cut image, checked not to touch the drawing) and set again in the common type.
old <- image_read(old_fig)
old_info <- image_info(old)
stopifnot(old_info$width == 1109, old_info$height == 1264)
ab_w <- 1109; ab_h <- 445
# the plant drawing sits on a box of very light grey (252 of 255); it is turned white so that the
# painted boxes do not show
ab <- image_crop(old, sprintf("%dx%d+0+0", ab_w, ab_h)) %>% image_background("white", flatten = TRUE) %>%
  image_level(black_point = 0, white_point = 98)
boxes <- rbind(                       # left, top, right, bottom
  A = c(5, 8, 40, 43), B = c(505, 8, 536, 43), Leaf = c(174, 22, 232, 47),
  n1 = c(214, 60, 233, 85), n2 = c(214, 118, 233, 143), n3 = c(214, 164, 233, 189), n4 = c(214, 224, 233, 249),
  plusP = c(419, 101, 472, 139), minusP = c(419, 297, 468, 335),
  lines1 = c(268, 169, 418, 196), lines2 = c(268, 376, 418, 401),
  Genotype = c(280, 406, 402, 438), Treatment = c(475, 146, 500, 274), reps = c(73, 396, 176, 429))
ab_img <- image_draw(ab)
rect(boxes[, 1], boxes[, 2], boxes[, 3], boxes[, 4], col = "white", border = NA)
dev.off()
ab_img <- image_resize(ab_img, sprintf("%dx", fig_w * dpi), filter = "Lanczos")
h_ab <- fig_w * ab_h / ab_w
lab <- function(x, y, label, what = "axis_title", face = "plain", angle = 0, colour = "black") {
  data.frame(x = x, y = -y, label = label, size = MM(what), face = face, angle = angle, colour = colour)
}
txt <- rbind(
  lab(203, 34.5, "Leaf", "strip", "bold"),
  lab(312, 182, "Inv4m", face = "italic"), lab(381, 182, "CTRL"),
  lab(312, 389, "Inv4m", face = "italic"), lab(381, 389, "CTRL"),
  lab(445, 120, "+P"), lab(445, 316, "-P"),
  lab(341, 421, "Genotype", "strip", "bold"),
  lab(488, 210, "Treatment", "strip", "bold", angle = 90),
  lab(124, 412, "x 4 reps"))
nums <- data.frame(x = 223, y = -c(72.5, 130.5, 176, 236.5), label = as.character(1:4), colour = leaf_pal)
p_ab <- ggplot() +
  annotation_raster(as.raster(ab_img), xmin = 0, xmax = ab_w, ymin = -ab_h, ymax = 0, interpolate = TRUE) +
  geom_text(data = txt, aes(x, y, label = label, size = size, fontface = face, angle = angle), colour = "black") +
  glow(geom_text(data = nums, aes(x, y, label = label, colour = colour), size = MM("strip"), fontface = "bold")) +
  scale_size_identity() + scale_colour_identity() +
  coord_fixed(xlim = c(0, ab_w), ylim = c(-ab_h, 0), expand = FALSE) +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0))

# --------------------------------------------------------------- compose ----
add_letters <- function(canvas, letters, x_in, y_top_in, fig_h, width = fig_w) {
  for (i in seq_along(letters)) {
    canvas <- canvas +
      draw_label(letters[i], x = (x_in[i] + 0.06) / width, y = 1 - (y_top_in[i] + 0.06) / fig_h,
                 hjust = 0, vjust = 1, size = S("letter"), fontface = "bold")
  }
  canvas
}
save_fig <- function(fig, name, h, width = fig_w) {
  ggsave(file.path(out_dir, name), fig, width = width, height = h, dpi = dpi, bg = "white")
  cat(sprintf("%s: %.2f x %.2f in, print at %.3f of the text width\n", name, width, h, width / fig_w))
}

ylab <- c(DTA = "Anthesis [days]", DTS = "Silking [days]", KW50 = "50 kernel weight [g]",
          CD = "Cob diameter [mm]", PH = "Plant height [cm]", TKN = "Total kernel number",
          TKW = "Total kernel weight [g]")
flower_lim <- c(68.5, 80.6); flower_brk <- seq(70, 80, 2)

# Figure 1 (pooled) -------------------------------------------------------------
pC <- box_panel("DTA", ylab["DTA"], TRUE, ylim = flower_lim, breaks = flower_brk)
pD <- box_panel("DTS", ylab["DTS"], TRUE, ylim = flower_lim, breaks = flower_brk)
pE <- box_panel("KW50", ylab["KW50"], TRUE, breaks = scales::breaks_width(2))
pF <- box_panel("CD", ylab["CD"], TRUE, breaks = scales::breaks_width(2))
w <- c(1.6, 1.6, 1.6, 1.6, 3.0, 2.6)
row2 <- plot_grid(pC, pD, pE, pF, stover_panel(TRUE), curve_panel(TRUE), nrow = 1, rel_widths = w,
                  align = "h", axis = "tb")
fig <- plot_grid(p_ab, row2, ncol = 1, rel_heights = c(h_ab, h_pool))
fig <- add_letters(ggdraw(fig), c("A", "B", "C", "D", "E", "F", "G", "H"),
                   c(0.03, 509 / ab_w * fig_w - 0.06, c(0, cumsum(w)[-6])), c(0.04, 0.04, rep(h_ab, 6)),
                   h_ab + h_pool)
save_fig(fig, "Figure_1.png", h_ab + h_pool)

# S1 Fig: plant height and kernel traits, pooled; four panels of the width they have in Figure 1 ----------
w1 <- 4 * 1.75
s1 <- plot_grid(box_panel("PH", ylab["PH"], TRUE), box_panel("KW50", ylab["KW50"], TRUE, breaks = scales::breaks_width(2)),
                box_panel("TKN", ylab["TKN"], TRUE), box_panel("TKW", ylab["TKW"], TRUE),
                nrow = 1, align = "h", axis = "tb")
s1 <- add_letters(ggdraw(s1), LETTERS[1:4], (0:3) * 1.75, rep(0, 4), h_pool, width = w1)
save_fig(s1, "Figure_S1.png", h_pool, width = w1)

# S2 Fig: Inv4m against CTRL within each treatment ---------------------------------------------------------
w2 <- 2 * 3.3; h2 <- 3.3
s2 <- plot_grid(genotype_panel("DTA", "Anthesis", "Days"), genotype_panel("PH", "Plant height", "cm"),
                nrow = 1, align = "h", axis = "tb")
s2 <- add_letters(ggdraw(s2), c("A", "B"), c(0, 3.3), c(0, 0), h2, width = w2)
save_fig(s2, "Figure_S2.png", h2, width = w2)

# S12 Fig: the data panels of Figure 1 for each line --------------------------------------------------------
bl <- function(tr, ...) box_panel(tr, ylab[tr], FALSE, ...) + theme(plot.margin = margin(t = top_let - 8, r = 6, b = 2, l = 4))
r2 <- plot_grid(bl("DTA", ylim = flower_lim, breaks = flower_brk), bl("DTS", ylim = flower_lim, breaks = flower_brk),
                bl("KW50", breaks = scales::breaks_width(2)), bl("CD", breaks = scales::breaks_width(2)),
                nrow = 1, align = "h", axis = "tb")
r3 <- plot_grid(stover_panel(FALSE) + theme(plot.margin = margin(t = top_let - 8, r = 6, b = 2, l = 4)),
                curve_panel(FALSE) + theme(plot.margin = margin(t = top_let - 8, r = 6, b = 2, l = 4)),
                nrow = 1, align = "h", axis = "tb")
s12 <- plot_grid(r2, r3, ncol = 1, rel_heights = c(h_box, h_ts))
s12 <- add_letters(ggdraw(s12), LETTERS[1:6], c(0, 3, 6, 9, 0, 6), c(rep(0, 4), rep(h_box, 2)), h_box + h_ts)
save_fig(s12, "Figure_S12.png", h_box + h_ts)

shown <- brackets %>%
  filter((trait %in% c("DTA", "DTS", "KW50", "CD", "STW40", "STW50", "STW60", "STWHV", "PH", "TKN", "TKW") &
            contrast_level %in% c("marginal", "per_Genotype")) |
           (trait %in% c("DTA", "PH") & contrast_level == "per_Treatment")) %>%
  select(trait, contrast_level, contrast_name, estimate, SE, p, p.adj, p.adj.signif) %>%
  arrange(contrast_level, trait)
write.csv(shown, file.path(out_dir, "field_figures_bracket_statistics.csv"), row.names = FALSE)
cat("done\n")

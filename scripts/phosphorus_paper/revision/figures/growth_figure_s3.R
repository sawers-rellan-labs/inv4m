#!/usr/bin/env Rscript
# S3 Fig redrawn with the two near-isogenic lines pooled.
#   A  logistic growth parameters of stover dry weight per plot, +P against -P,
#      both lines together (circles CTRL, triangles Inv4m). Brackets: -P vs +P
#      averaged over the two lines, from lm(parameter ~ Genotype * Treatment)
#      (emmeans), Benjamini-Hochberg over the four parameters. These are the
#      marginal contrasts the lab notebook PSU2022_growthcurves.Rmd reports.
#   B  stover biomass lag, the lab's own panel (p_stw_lag of
#      PSU2022_phenotype_marginal_means.Rmd); only its type sizes are changed.
# Copy of ../../figure_s3/figure_s3_pooled.R in the common type of the paper (paper_style.R).
#
# Usage:
#   Rscript growth_figure_s3.R <growth parameters csv> <rds with p_stw_lag> <out dir>
# The csv has one row per plot: plotId, Genotype, Treatment, AUCE, AUCL,
# STWMAX, TMID (AUC in kg x day), as computed by PSU2022_growthcurves.Rmd.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(ggbeeswarm)
  library(ggtext)
  library(ggfx)
  library(cowplot)
  library(emmeans)
  library(magick)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("three arguments needed, see the header")
params_csv <- args[1]; lag_rds <- args[2]; out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "paper_style.R"))

fig_w <- 12; dpi <- 300
S  <- function(what) style_pt(what, fig_w)
MM <- function(what) style_mm(what, fig_w)
h_a <- 3.3; h_b <- 4.4
pal <- PAL_TREATMENT
shp <- SHAPE_LINE
glow <- function(layer) {
  with_shadow(layer, colour = "black", x_offset = 0, y_offset = 0, sigma = 1)
}

d <- read.csv(params_csv, check.names = FALSE) %>%
  mutate(Genotype  = factor(Genotype, levels = c("CTRL", "Inv4m")),
         Treatment = factor(Treatment, levels = c("+P", "-P")))
traits <- c("AUCE", "AUCL", "STWMAX", "TMID")
titles <- c(AUCE = "AUC<sub>empirical</sub>", AUCL = "AUC<sub>logistic</sub>",
            STWMAX = "STW<sub>max</sub>",
            # "1/2" in one run is drawn as a single fraction glyph: split it
            TMID = "T<sub>1</sub><sub>/</sub><sub>2</sub>")
ylabs  <- c(AUCE = "kg × day", AUCL = "kg × day", STWMAX = "g",
            TMID = "Days")

cat("plots with a fitted curve, per line and treatment:\n")
print(table(d$Genotype[!is.na(d$AUCE)], d$Treatment[!is.na(d$AUCE)]))

# -P vs +P averaged over the two lines, and the interaction, per parameter
stats <- bind_rows(lapply(traits, function(tr) {
  m <- lm(as.formula(paste(tr, "~ Genotype * Treatment")), data = d)
  marg <- as.data.frame(contrast(emmeans(m, ~ Treatment), "revpairwise"))
  byl  <- as.data.frame(contrast(emmeans(m, ~ Treatment | Genotype),
                                 "revpairwise"))
  ref  <- mean(c(mean(d[[tr]][d$Treatment == "+P" & d$Genotype == "CTRL"],
                      na.rm = TRUE),
                 mean(d[[tr]][d$Treatment == "+P" & d$Genotype == "Inv4m"],
                      na.rm = TRUE)))
  co <- summary(m)$coefficients
  data.frame(trait = tr, n = nobs(m),
             estimate = marg$estimate, SE = marg$SE, p = marg$p.value,
             percent_of_plusP = 100 * marg$estimate / ref,
             CTRL_estimate = byl$estimate[byl$Genotype == "CTRL"],
             CTRL_SE = byl$SE[byl$Genotype == "CTRL"],
             Inv4m_estimate = byl$estimate[byl$Genotype == "Inv4m"],
             Inv4m_SE = byl$SE[byl$Genotype == "Inv4m"],
             interaction_p = co["GenotypeInv4m:Treatment-P", "Pr(>|t|)"])
}))
stats$FDR <- p.adjust(stats$p, method = "BH")
stats$interaction_FDR <- p.adjust(stats$interaction_p, method = "BH")
stats$signif <- as.character(cut(stats$FDR, c(-Inf, 1e-4, 1e-3, 1e-2, 0.05, Inf),
                                 labels = c("****", "***", "**", "*", "ns")))
print(stats, digits = 4)
write.csv(stats, file.path(out_dir, "figure_s3_growth_parameter_contrasts.csv"),
          row.names = FALSE)

theme_s3 <- theme_paper(fig_w) +
  theme(
    legend.position  = "none",
    plot.title       = element_markdown(hjust = 0.5, face = "bold", size = S("strip")),
    axis.title.x     = element_blank(),
    plot.margin      = margin(t = 22, r = 8, b = 2, l = 6)
  )

param_panel <- function(tr, legend = FALSE) {
  dd <- d %>% filter(!is.na(.data[[tr]])) %>% mutate(y = .data[[tr]])
  br <- stats %>% filter(trait == tr) %>%
    mutate(xmin = 1, xmax = 2,
           y.position = max(dd$y) + 0.05 * diff(range(dd$y)))
  p <- ggplot(dd, aes(x = Treatment, y = y, colour = Treatment)) +
    theme_s3 +
    glow(geom_boxplot(width = 0.5, linewidth = 1, outlier.shape = NA,
                      fill = NA)) +
    glow(geom_quasirandom(aes(shape = Genotype, group = Treatment),
                          size = 1.7, width = 0.32)) +
    geom_bracket(data = br,
                 aes(xmin = xmin, xmax = xmax, y.position = y.position,
                     label = signif),
                 inherit.aes = FALSE, label.size = MM("stars"), size = 0.5,
                 tip.length = 0.02,
                 vjust = ifelse(br$signif == "ns", -0.1, 0.4)) +
    scale_colour_manual(values = pal, guide = "none") +
    scale_shape_manual(values = shp, labels = c("CTRL", "<i>Inv4m</i>")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    labs(title = titles[tr], y = ylabs[tr], shape = NULL)
  if (legend) {
    p <- p + guides(shape = guide_legend(override.aes = list(size = 2.5,
                                                             colour = "black"))) +
      theme(legend.position = "inside",
            legend.position.inside = c(1, 0.80),
            legend.justification = c(1, 1),
            legend.background = element_blank(),
            legend.key.size = unit(12, "pt"),
            legend.margin = margin(0, 0, 0, 0),
            legend.text = element_markdown(size = S("legend")))
  }
  p
}

row_a <- plot_grid(param_panel("AUCE", legend = TRUE), param_panel("AUCL"),
                   param_panel("STWMAX"), param_panel("TMID"),
                   nrow = 1, align = "h", axis = "tb")

lag <- readRDS(lag_rds)
p_lag <- if (inherits(lag, "ggplot")) lag else lag$p_stw_lag
stopifnot(inherits(p_lag, "ggplot"))
# The lab's panel has base size 30 for a larger canvas. Its type is set to the common sizes here; the two
# annotations (R squared and p of the trend lines) are text layers 5 and 6 of the object.
for (i in which(vapply(p_lag$layers, function(l) inherits(l$geom, "GeomText"), logical(1)))) {
  p_lag$layers[[i]]$aes_params$size <- MM("tick")
}
# title and legend text of the stored object are markdown elements of an older ggtext, which the current
# ggplot2 cannot merge with new settings: they are taken out and set again as a whole
p_lag$theme$plot.title <- NULL
p_lag$theme$legend.text <- NULL
# marks drawn for the larger canvas are thinned in proportion (the canvas was 20 in wide, this one is 12)
for (i in seq_along(p_lag$layers)) {
  ap <- p_lag$layers[[i]]$aes_params
  if (!is.null(ap$linewidth)) p_lag$layers[[i]]$aes_params$linewidth <- ap$linewidth * 0.6
  if (inherits(p_lag$layers[[i]]$geom, "GeomPointrange")) p_lag$layers[[i]]$aes_params$size <- ap$size * 0.6
}
row_b <- p_lag +
  labs(title = "Stover biomass lag", x = "Days after planting") +
  theme(text = element_text(size = S("axis_title")),
        line = element_line(linewidth = S("axis_title") / 22),
        axis.text.x = element_text(size = S("tick"), colour = "black"),
        axis.text.y = element_text(size = S("tick"), colour = "black"),
        axis.title.x = element_text(size = S("axis_title"), colour = "black"),
        axis.title.y = element_text(size = S("axis_title"), colour = "black"),
        plot.title = element_markdown(size = S("strip"), face = "bold", hjust = 0.5),
        legend.text = element_markdown(size = S("legend")),
        plot.margin = margin(t = 22, r = 20, b = 6, l = 6))

fig <- plot_grid(row_a, row_b, ncol = 1, rel_heights = c(h_a, h_b))
fig <- ggdraw(fig) +
  draw_label("A", x = 0.06 / fig_w, y = 1 - 0.06 / (h_a + h_b), hjust = 0,
             vjust = 1, size = S("letter"), fontface = "bold") +
  draw_label("B", x = 0.06 / fig_w, y = 1 - (h_a + 0.06) / (h_a + h_b),
             hjust = 0, vjust = 1, size = S("letter"), fontface = "bold")
f <- file.path(out_dir, "Figure_S3.png")
ggsave(f, fig, width = fig_w, height = h_a + h_b, dpi = dpi, bg = "white")
cat(sprintf("Figure_S3.png: %.1f x %.2f in, %d x %d px\n", fig_w,
            h_a + h_b, round(fig_w * dpi), round((h_a + h_b) * dpi)))
cat("done\n")

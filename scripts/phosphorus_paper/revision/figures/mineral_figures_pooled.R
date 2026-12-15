#!/usr/bin/env Rscript
# Figure 2 (P, Zn, Ca, S) and S4 Fig (Mg, Mn, K, Fe) with the two near-isogenic lines combined:
# +P against -P only, CTRL plots drawn as circles and Inv4m plots as triangles.
# Copy of ../../figure2/figure2_pooled.R in the common type of the paper (paper_style.R): data, models and
# contrasts are unchanged; axis text is plain, sizes are those of the other figures at the printed size.
#
# Usage:
#   Rscript mineral_figures_pooled.R <spatially corrected plot table csv> <out dir> [<by-line contrast csv dir>]
#
# Input: PSU2022_spatially_corrected_both_treatments_with_ionome.csv, written by the lab notebook
# spatial_correction_for_INV4MXP.Rmd from the mineral table.
#
# Statistics: the lab's model for every response, lm(response ~ Genotype * Treatment) on the corrected plot
# values of the CTRL and Inv4m plots, and the -P against +P contrast averaged over the two lines (emmeans).
# The 48 contrasts (8 minerals x concentration in stover and grain, grain/stover ratio, content in stover and
# grain, harvest index) form one Benjamini-Hochberg family. The by-line figure uses the same models with the
# contrast within each line (96 tests).

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggpubr); library(ggbeeswarm)
  library(ggtext); library(ggfx); library(cowplot); library(emmeans)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("see the header for usage")
in_csv <- args[1]; out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "paper_style.R"))

fig_w <- 15; dpi <- 300
S  <- function(what) style_pt(what, fig_w)
MM <- function(what) style_mm(what, fig_w)
lab_size <- S("letter")
pal <- PAL_TREATMENT
shp <- SHAPE_LINE
reliable <- c("Ca", "Fe", "K", "Mg", "Mn", "P", "S", "Zn")
glow <- function(layer) with_shadow(layer, colour = "black", x_offset = 0, y_offset = 0, sigma = 1)

d <- read.csv(in_csv) %>%
  filter(genotype %in% c("CTRL", "Inv4m")) %>%
  mutate(Genotype = factor(genotype, levels = c("CTRL", "Inv4m")),
         Treatment = factor(Treatment, levels = c("+P", "-P")))

# ------------------------------------------------------------------ responses --
resp <- bind_rows(
  expand.grid(mineral = reliable, pool = c("stover", "grain"), metric = "conc", stringsAsFactors = FALSE) %>%
    mutate(response = paste0(mineral, "_", pool)),
  data.frame(mineral = reliable, pool = NA, metric = "ratio", response = paste0(reliable, "_ratio")),
  expand.grid(mineral = reliable, pool = c("stover", "grain"), metric = "content", stringsAsFactors = FALSE) %>%
    mutate(response = paste0(mineral, "_", pool, "_mg")),
  data.frame(mineral = reliable, pool = NA, metric = "hi", response = paste0(reliable, "_HI"))
)
stopifnot(all(resp$response %in% names(d)), nrow(resp) == 48)

# ----------------------------------------------------------------- statistics --
fit_one <- function(r) {
  m <- lm(as.formula(paste(r, "~ Genotype * Treatment")), data = d)
  marg <- as.data.frame(pairs(emmeans(m, ~ Treatment), reverse = TRUE))
  byg  <- as.data.frame(pairs(emmeans(m, ~ Treatment | Genotype), reverse = TRUE))
  co <- summary(m)$coefficients
  mu <- as.data.frame(emmeans(m, ~ Treatment))
  data.frame(
    response = r, n = nobs(m),
    mean_plusP = mu$emmean[mu$Treatment == "+P"], mean_minusP = mu$emmean[mu$Treatment == "-P"],
    pooled_estimate = marg$estimate, pooled_SE = marg$SE, pooled_p = marg$p.value,
    CTRL_estimate = byg$estimate[byg$Genotype == "CTRL"], CTRL_SE = byg$SE[byg$Genotype == "CTRL"],
    CTRL_p = byg$p.value[byg$Genotype == "CTRL"],
    Inv4m_estimate = byg$estimate[byg$Genotype == "Inv4m"], Inv4m_SE = byg$SE[byg$Genotype == "Inv4m"],
    Inv4m_p = byg$p.value[byg$Genotype == "Inv4m"],
    interaction_estimate = co["GenotypeInv4m:Treatment-P", "Estimate"],
    interaction_p = co["GenotypeInv4m:Treatment-P", "Pr(>|t|)"]
  )
}
stars <- function(p) as.character(cut(p, c(-Inf, 1e-4, 1e-3, 1e-2, 0.05, Inf),
                                      labels = c("****", "***", "**", "*", "ns")))
st <- suppressMessages(bind_rows(lapply(resp$response, fit_one))) %>%
  left_join(resp, by = "response") %>%
  mutate(pooled_FDR = p.adjust(pooled_p, "fdr"),
         pooled_signif = stars(pooled_FDR),
         interaction_FDR = p.adjust(interaction_p, "fdr"))
by_fdr <- p.adjust(c(st$CTRL_p, st$Inv4m_p), "fdr")           # the 96-test family of the by-line figure
st$CTRL_FDR <- by_fdr[seq_len(nrow(st))]; st$Inv4m_FDR <- by_fdr[nrow(st) + seq_len(nrow(st))]
st <- st %>% select(mineral, metric, pool, response, n, mean_plusP, mean_minusP,
                    pooled_estimate, pooled_SE, pooled_p, pooled_FDR, pooled_signif,
                    CTRL_estimate, CTRL_SE, CTRL_p, CTRL_FDR, Inv4m_estimate, Inv4m_SE, Inv4m_p, Inv4m_FDR,
                    interaction_estimate, interaction_p, interaction_FDR)
write.csv(st, file.path(out_dir, "ionome_contrasts_pooled_and_by_line.csv"), row.names = FALSE)
cat("pooled contrasts at FDR < 0.05:", sum(st$pooled_FDR < 0.05), "of", nrow(st), "\n")
cat("genotype x phosphorus terms with p < 0.05:", paste(st$response[st$interaction_p < 0.05], collapse = ", "),
    "| at FDR < 0.05:", sum(st$interaction_FDR < 0.05), "\n")

# optional check against the contrast tables of the lab notebook
if (length(args) >= 3) {
  lab <- bind_rows(lapply(c("ionome_content_conc_treatment_ttests.csv", "ionome_content_treatment_ttests.csv",
                            "ionome_content_ratio_treatment_ttests.csv", "ionome_content_hi_treatment_ttests.csv"),
                          function(f) read.csv(file.path(args[3], f)) %>% mutate(Genotype = gsub("<.?i>", "", Genotype)) %>%
                            select(response, Genotype, estimate, p, p.adj)))
  chk <- lab %>% left_join(st, by = "response") %>%
    mutate(mine = ifelse(Genotype == "CTRL", CTRL_estimate, Inv4m_estimate),
           mine_fdr = ifelse(Genotype == "CTRL", CTRL_FDR, Inv4m_FDR))
  cat("check against the lab notebook's by-line contrasts:", nrow(chk), "rows, largest difference of estimates",
      signif(max(abs(chk$estimate - chk$mine)), 2), ", of adjusted p", signif(max(abs(chk$p.adj - chk$mine_fdr)), 2), "\n")
}

# -------------------------------------------------------------------- drawing --
theme_ion <- theme_paper(fig_w) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = S("head"), hjust = 0.5),
    # the stover and grain facets are narrow: their titles are set one point smaller than other facet titles
    strip.text = element_text(face = "bold", size = S("strip") * 8 / 9, colour = "black"),
    panel.spacing = unit(0.1, "lines"),
    plot.margin = margin(4, 4, 2, 4)
  )
ylab <- c(conc = "Concentration [mg / kg]", ratio = "Grain / stover ratio",
          content = "Content [mg / plant]", hi = "Mineral HI [grain / total]")
log_breaks <- c(0.1, 0.2, 0.5, 1, 2, 5, 10, 25, 50, 100, 200, 400, 800, 1600, 3200, 6400)

panel <- function(mineral, metric, log_scale = FALSE, title = TRUE, ytitle = TRUE) {
  rs <- resp[resp$mineral == mineral & resp$metric == metric, ]
  long <- bind_rows(lapply(seq_len(nrow(rs)), function(i)
    data.frame(Genotype = d$Genotype, Treatment = d$Treatment, y = d[[rs$response[i]]],
               pool = rs$pool[i], response = rs$response[i]))) %>%
    filter(is.finite(y))
  two <- !all(is.na(rs$pool))
  if (two) long$pool <- factor(long$pool, levels = c("stover", "grain"))
  tf <- if (log_scale) log2 else identity
  rng <- diff(range(tf(long$y)))
  br <- long %>% group_by(response, pool) %>% summarise(top = max(tf(y)), .groups = "drop") %>%
    left_join(st[, c("response", "pooled_signif")], by = "response") %>%
    filter(pooled_signif != "ns") %>%
    mutate(xmin = 1, xmax = 2, y.position = top + 0.06 * rng)
  p <- ggplot(long, aes(x = Treatment, y = y, colour = Treatment)) +
    glow(geom_boxplot(width = 0.5, linewidth = 1, outlier.shape = NA, fill = NA)) +
    glow(geom_quasirandom(aes(shape = Genotype, group = Treatment), size = 1.4, width = 0.3)) +
    scale_colour_manual(values = pal) + scale_shape_manual(values = shp) +
    labs(title = if (title) mineral else NULL, x = NULL, y = if (ytitle) ylab[metric] else NULL) +
    theme_ion
  if (nrow(br) > 0 && !log_scale) {
    p <- p + geom_bracket(data = br, aes(xmin = xmin, xmax = xmax, y.position = y.position, label = pooled_signif),
                          inherit.aes = FALSE, label.size = MM("stars"), size = 0.8, tip.length = 0.02, vjust = 0.45)
  }
  if (nrow(br) > 0 && log_scale) {
    # geom_bracket maps y.position to y as well, which a log scale transforms a second time
    # (a bracket below 1 on the axis is then dropped), so on log axes the bracket is drawn
    # from segments, with positions worked out on the log scale and turned back to data units
    tip <- 0.02 * 1.21 * rng
    seg <- bind_rows(
      transmute(br, pool, x = xmin, xend = xmin, y = 2^(y.position - tip), yend = 2^y.position),
      transmute(br, pool, x = xmin, xend = xmax, y = 2^y.position, yend = 2^y.position),
      transmute(br, pool, x = xmax, xend = xmax, y = 2^y.position, yend = 2^(y.position - tip)))
    p <- p +
      geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
                   linewidth = 0.8, lineend = "square", colour = "black") +
      geom_text(data = br, aes(x = (xmin + xmax) / 2, y = 2^y.position, label = pooled_signif),
                inherit.aes = FALSE, size = MM("stars"), vjust = 0.22, colour = "black")
  }
  p <- p + if (log_scale) {
    scale_y_continuous(trans = "log2", breaks = log_breaks, expand = expansion(mult = c(0.05, 0.16)))
  } else {
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.16)), breaks = scales::breaks_extended(5))
  }
  if (two) p <- p + facet_wrap(~ pool, nrow = 1)
  p
}

legend_row <- function() {
  ld <- data.frame(x = c(1, 2), y = 1, Genotype = factor(c("CTRL", "Inv4m"), levels = c("CTRL", "Inv4m")))
  g <- ggplot(ld, aes(x, y, shape = Genotype)) + geom_point(size = 3.5) +
    scale_shape_manual(values = shp, labels = c("CTRL", "<i>Inv4m</i>"), name = NULL) +
    theme_void(base_size = S("axis_title")) +
    theme(legend.position = "bottom", legend.text = element_markdown(size = S("legend")))
  cowplot::get_plot_component(g, "guide-box-bottom", return_all = TRUE)
}

figure <- function(minerals, log_minerals, file) {
  block <- function(metric, title) {
    ps <- lapply(seq_along(minerals), function(i)
      panel(minerals[i], metric, log_scale = minerals[i] %in% log_minerals && metric %in% c("conc", "content"),
            title = title, ytitle = i == 1))
    plot_grid(plotlist = ps, nrow = 1, align = "h", axis = "tb", rel_widths = c(1.13, 1, 1, 1))
  }
  wA <- 9.3; wB <- fig_w - wA; h1 <- 4.55; h2 <- 4.05; hl <- 0.45; pad <- 0.35
  # the left pad of every block holds the panel letter
  with_pad <- function(g) plot_grid(NULL, g, nrow = 1, rel_widths = c(pad, 1 - pad))
  row1 <- plot_grid(plot_grid(NULL, block("conc", TRUE), nrow = 1, rel_widths = c(pad, wA - pad)),
                    plot_grid(NULL, block("ratio", TRUE), nrow = 1, rel_widths = c(pad, wB - pad)),
                    nrow = 1, rel_widths = c(wA, wB))
  row2 <- plot_grid(plot_grid(NULL, block("content", FALSE), nrow = 1, rel_widths = c(pad, wA - pad)),
                    plot_grid(NULL, block("hi", FALSE), nrow = 1, rel_widths = c(pad, wB - pad)),
                    nrow = 1, rel_widths = c(wA, wB))
  fig <- plot_grid(row1, row2, ggdraw(legend_row()), ncol = 1, rel_heights = c(h1, h2, hl))
  H <- h1 + h2 + hl
  fig <- ggdraw(fig) +
    draw_label("A", x = 0.06 / fig_w, y = 1 - 0.08 / H, hjust = 0, vjust = 1, size = lab_size, fontface = "bold") +
    draw_label("B", x = (wA + 0.06) / fig_w, y = 1 - 0.08 / H, hjust = 0, vjust = 1, size = lab_size, fontface = "bold") +
    draw_label("C", x = 0.06 / fig_w, y = 1 - (h1 + 0.02) / H, hjust = 0, vjust = 1, size = lab_size, fontface = "bold") +
    draw_label("D", x = (wA + 0.06) / fig_w, y = 1 - (h1 + 0.02) / H, hjust = 0, vjust = 1, size = lab_size, fontface = "bold")
  ggsave(file.path(out_dir, file), fig, width = fig_w, height = H, dpi = dpi, bg = "white")
  cat(sprintf("%s: %.0f x %.2f in\n", file, fig_w, H))
}

figure(c("P", "Zn", "Ca", "S"), "Ca", "Figure_2.png")
figure(c("Mg", "Mn", "K", "Fe"), "Mn", "Figure_S4.png")
cat("done\n")

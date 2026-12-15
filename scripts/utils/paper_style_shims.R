# STYLE (12 December 2026): axis numbers in black in every panel of the paper.
# ggplot2 draws them in grey30 by default; the field and mineral figures use black. The notebooks build their
# themes from theme_classic() or ggpubr's theme_classic2(), so both are wrapped here. Sourced by the notebooks
# after library(ggplot2) (see style_patches.py). Nothing else is changed.
.paper_black_axis <- function() ggplot2::theme(axis.text = ggplot2::element_text(colour = "black"))
theme_classic  <- function(...) ggplot2::theme_classic(...) + .paper_black_axis()
theme_classic2 <- function(...) ggpubr::theme_classic2(...) + .paper_black_axis()

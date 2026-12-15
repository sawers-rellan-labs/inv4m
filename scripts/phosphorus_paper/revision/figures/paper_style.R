# One style for every figure of the phosphorus paper (12 December 2026).
#
# Sizes are points at the printed size. The manuscript class prints a full-width figure 7.28 in wide, so a
# figure drawn on a canvas `canvas_in` inches wide and included at `frac` of the text width is scaled by
# k = canvas_in / (7.28 * frac), and a text that should print at s pt is written as s * k in the code.
#
#   font            Liberation Sans (metric twin of Arial / Helvetica), set by fontconfig as "sans"
#   tick labels     7 pt, plain, black
#   axis titles     8.5 pt, plain, black
#   legend          text 7 pt, title 8.5 pt
#   facet and panel titles  9 pt bold; column heads (mineral symbols)  10 pt bold
#   panel letters   12 pt bold, capital
#   in-plot labels  6 to 7 pt; significance stars 8.5 pt
#   treatments      +P gold, -P purple4 ; leaf 1 to 4 green to orange ; CTRL circles, Inv4m triangles
#   lines compared  CTRL grey40, Inv4m blue #0072B2 (own colours, not the treatment colours)
#   theme           classic (axis lines, no grid, no strip boxes)

PRINT_WIDTH_IN <- 7.28
STYLE_PT <- c(tick = 7, axis_title = 8.5, legend = 7, legend_title = 8.5, strip = 9, head = 10,
              letter = 12, label = 6.5, stars = 8.5)
PAL_TREATMENT <- c("+P" = "gold", "-P" = "purple4")
SHAPE_LINE    <- c("CTRL" = 16, "Inv4m" = 17)
# the two lines where they are compared with each other (S2, S5, S9 Fig); decided by Ruben on 12 December 2026
PAL_LINE      <- c("CTRL" = "grey40", "Inv4m" = "#0072B2")

style_k  <- function(canvas_in, frac = 1) canvas_in / (PRINT_WIDTH_IN * frac)
# size to write in the code so that the text prints at STYLE_PT[what]
style_pt <- function(what, canvas_in, frac = 1) unname(STYLE_PT[what]) * style_k(canvas_in, frac)
# the same for geom_text / geom_label / geom_bracket sizes, which ggplot2 takes in mm
style_mm <- function(what, canvas_in, frac = 1) style_pt(what, canvas_in, frac) / ggplot2::.pt

theme_paper <- function(canvas_in, frac = 1) {
  s <- function(what) style_pt(what, canvas_in, frac)
  ggplot2::theme_classic(base_size = s("axis_title")) +
    ggplot2::theme(
      axis.text        = ggplot2::element_text(size = s("tick"), colour = "black"),
      axis.title       = ggplot2::element_text(size = s("axis_title"), colour = "black"),
      legend.text      = ggplot2::element_text(size = s("legend")),
      legend.title     = ggplot2::element_text(size = s("legend_title")),
      strip.text       = ggplot2::element_text(size = s("strip"), face = "bold", colour = "black"),
      strip.background = ggplot2::element_blank(),
      plot.title       = ggplot2::element_text(size = s("strip"), face = "bold", hjust = 0.5)
    )
}

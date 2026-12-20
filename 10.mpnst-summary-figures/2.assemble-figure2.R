# Figure 2: NF1/MPNST cell lines align with DepMap as expected
#
# Composes the five panels cached by 1.depmap-alignment-figure.R into one
# figure with patchwork. Nothing is recomputed here: change a panel in the
# panel script, re-run it, then re-run this.
#
#   A  per-line Chronos gene-effect ridgelines over the DepMap 24Q2 envelope
#   B  projection into DepMap PCA space, DepMap MPNST lines highlighted
#   C  profile similarity to DepMap MPNST lines vs chance
#   D  common-essential vs non-essential recovery (positive control)
#   E  context-specific TP53 and RAS/MAPK dependencies
#   F  the strongest line-specific dependencies, against DepMap per gene
#
# Run with 10.mpnst-summary-figures/ as the working directory.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

source("utils/figure_theme.R")

panel_dir <- file.path("visualize", "panels")
load_panel <- function(name) readRDS(file.path(panel_dir, sprintf("%s.rds", name)))

panel_a <- load_panel("panel_a_chronos_alignment")
panel_b <- load_panel("panel_b_depmap_pca")
panel_c <- load_panel("panel_c_mpnst_similarity")
panel_d <- load_panel("panel_d_essential_recovery")
panel_e <- load_panel("panel_e_context_dependencies")
panel_f <- load_panel("panel_f_line_specific")



# Every panel is wrapped in free(). On a shared grid patchwork pads each axis
# gutter to the widest one in its grid column -- C's two-line y title pushed
# A's panel right, E's facet strips pushed both -- leaving dead space.
layout <- "
AAAAABBBBBBB
CCCCCDDDDDDD
EEEEEEEEEEEE
FFFFFFFFFFFF
"

figure2 <- free(panel_a) + free(panel_b) + free(panel_c) + free(panel_d) +
  free(panel_e) + free(panel_f) +
  plot_layout(design = layout, heights = c(1, 0.95, 1.2, 0.95)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 18, face = "bold"))

out_base <- file.path("visualize", "figure_2_depmap_alignment")
ggsave(paste0(out_base, ".png"), figure2,
       width = 13.5, height = 17, dpi = 300, bg = "white")
ggsave(paste0(out_base, ".pdf"), figure2,
       width = 13.5, height = 17, device = cairo_pdf, bg = "white")
cat("wrote", out_base, "{.png,.pdf}\n")

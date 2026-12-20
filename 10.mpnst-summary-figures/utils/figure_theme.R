# Shared plotting constants and theme for the Module 10 MPNST summary figure.
#
# Every panel script sources this file, so a colour or label changed here
# changes it everywhere. The palette is the R-side mirror of the icon palette
# in utils/workflow_icons.py (used by 0.workflow-diagram.ipynb); the two must
# stay in step so the diagram and the data panels read as one figure.
#
# Usage:
#   source("utils/figure_theme.R")

suppressPackageStartupMessages(library(ggplot2))

# --- Cell-type palette -----------------------------------------------------
# Colour encodes tissue of origin. Matches workflow_icons.py: TEAL_DARK for
# peripheral nerve, AMBER for Schwann-cell myelin, CORAL for MPNST.
ORIGIN_BASE <- c(
  immortalized_peripheral_nerve = "#00695c",
  immortalized_human_schwann_cell = "#d97706",
  tumor_derived = "#be123c"
)
ORIGIN_LABELS <- c(
  immortalized_peripheral_nerve = "Peripheral nerve (iPN)",
  immortalized_human_schwann_cell = "Schwann cell (iHSC)",
  tumor_derived = "MPNST (tumor-derived)"
)

# --- Mutation burden -------------------------------------------------------
# Mapped to alpha rather than baked into the colour, so ggplot can draw it as
# its own legend and colour is free to mean cell type and nothing else.
TIER_ORDER <- c("Wild-type", "Single-hit", "Double-hit")
TIER_ALPHA <- c(`Wild-type` = 0.42, `Single-hit` = 0.68, `Double-hit` = 1.0)
TIER_LABELS <- c(
  `Wild-type` = "Wild-type (NF1+ SUZ12+)",
  `Single-hit` = "Single-hit (NF1− SUZ12+)",
  `Double-hit` = "Double-hit (NF1− SUZ12−)"
)

# --- DepMap reference styling ----------------------------------------------
DEPMAP_GREY <- "#cbd5e1"       # SD ribbon fill
DEPMAP_POINT <- "#b8c2cf"      # background cell lines in scatter panels
DEPMAP_MEAN_COL <- "#334155"   # mean line
DEPMAP_EDGE_COL <- "#2563eb"   # +/- 1 SD edges
DEPMAP_HIGHLIGHT_FILL <- "#fde68a"
INK <- "#0f172a"
NEUTRAL_COL <- "#64748b"

# --- Dependency colours ----------------------------------------------------
# "Essential" is blue everywhere in this module, matching the dependency end of
# the diverging heat scale below, so one idea carries one colour across panels.
# It used to be crimson, which is the MPNST cell-type colour -- the same red
# then meant "tumour-derived line" in one panel and "common essential gene" in
# the next.
ESSENTIAL_COL <- "#2f5fae"
NONESSENTIAL_COL <- "#9fadbd"   # grey: a knockout where nothing happens

# Panel C contrasts two SOURCES of comparison, not two cell types, so it gets a
# palette of its own. Reusing the MPNST crimson there would claim a cell-type
# meaning the groups do not have, and it collided with panel D besides.
# Dark slate and purple: neither is in the cell-type palette, and neither is
# the pale grey panel D uses for its non-essential set.
WITHIN_DEPMAP_COL <- "#475569"
NEW_VS_DEPMAP_COL <- "#7e22ce"

# --- Diverging heatmap scale ----------------------------------------------
# Centred on 0: deep blue for the strongest dependencies, gold where a
# knockout confers a growth advantage. Shared by every heatmap in the module
# so one gene effect means one colour across figures.
HEAT_COLS <- c("#16306e", "#4a74c4", "#f7f7f7", "#f2cf5b", "#c99a06")

heat_fill <- function(limit, name = "Chronos\ngene effect", ...) {
  scale_fill_gradientn(
    colours = HEAT_COLS,
    values = scales::rescale(c(-limit, -limit / 2, 0, limit / 2, limit)),
    limits = c(-limit, limit), oob = scales::squish, name = name, ...
  )
}

# --- Theme -----------------------------------------------------------------
# theme_bw() with only the legend adjusted: keys sized for the one wrapped
# label we have, and text scaled down so a four-block legend does not crowd
# the panel it belongs to.
theme_panel <- function(base_size = 12.5) {
  theme_bw(base_size = base_size) +
    theme(
      legend.key.height = unit(1.0, "lines"),
      legend.key.width = unit(1.1, "lines"),
      legend.box.just = "left",
      legend.box.spacing = unit(0.4, "lines"),
      legend.margin = margin(t = 0, r = 2, b = 0, l = 0),
      # Gap BETWEEN guide blocks, so "Cell type" / "Mutation status" /
      # "DepMap 24Q2" read as three groups rather than one long list.
      legend.spacing.y = unit(0.9, "lines"),
      legend.title = element_text(size = 11, margin = margin(b = 3)),
      legend.text = element_text(size = 9.6, lineheight = 0.95)
    )
}

# --- Inside legends --------------------------------------------------------
# Legends sit in a panel's own empty region rather than beside it, so the
# assembled figure spends no width on them. x / y are npc of the panel; just
# is the legend corner anchored there.
legend_inside <- function(x, y, just = c(0, 1)) {
  theme(
    legend.position = "inside",
    legend.position.inside = c(x, y),
    legend.justification.inside = just,
    legend.background = element_rect(fill = scales::alpha("white", 0.85),
                                      color = NA),
    legend.margin = margin(3, 4, 3, 4)
  )
}

# --- Beeswarm offsets ------------------------------------------------------
# ggbeeswarm is not in the figure environment, so the swarm is built here: bin
# the values, fan each bin out symmetrically, and scale the fan by how full the
# bin is relative to the fullest one. The result follows the density the way a
# violin does, instead of the flat rectangle a jitter would give, so points can
# sit over a violin without hiding its shape.
swarm_offset <- function(y, width = 0.3, nbins = 64, jitter = 0.45) {
  y <- as.numeric(y)
  out <- numeric(length(y))
  ok <- is.finite(y)
  if (sum(ok) < 2 || diff(range(y[ok])) == 0) return(out)
  breaks <- seq(min(y[ok]), max(y[ok]), length.out = nbins + 1)
  bin <- .bincode(y, breaks, include.lowest = TRUE)
  counts <- table(bin)
  max_n <- max(counts)
  for (k in names(counts)) {
    idx <- which(bin == as.integer(k))
    n <- length(idx)
    fan <- if (n == 1) 0 else seq(-1, 1, length.out = n)
    # A pure fan lays every bin out on an even grid, which reads as horizontal
    # stripes rather than as a cloud. Blending in a jitter breaks the rows up
    # while the fan still keeps the overall width proportional to the density.
    pos <- fan * (1 - jitter) + stats::runif(n, -jitter, jitter)
    pos <- pmax(pmin(pos, 1), -1)
    # sqrt keeps a half-full bin visibly narrower than a full one without
    # collapsing sparse bins onto the centre line.
    out[idx[order(y[idx])]] <- pos * sqrt(n / max_n)
  }
  out * width
}

# --- Panel output ----------------------------------------------------------
# Panels are cached as .rds only; the figure is assembled (and sized) in one
# place by 2.assemble-figure2.R, so no panel is rendered on its own.
save_panel <- function(p, name, panel_dir = file.path("visualize", "panels")) {
  dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(p, file.path(panel_dir, sprintf("%s.rds", name)))
  cat("cached", name, "\n")
}

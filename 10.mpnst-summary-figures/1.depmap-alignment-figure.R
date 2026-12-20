# Figure: NF1/MPNST cell lines align with DepMap as expected
#
# Panel A: ridgeline per cell line of Chronos gene-effect scores after alignment to the
#   DepMap 24Q2 gene space, per cell line, against the mean +/- 1 SD envelope
#   of all 958 DepMap lines.
# Panel B: the same cell lines projected into the PCA space learned from the
#   DepMap lines, with DepMap's own MPNST lines highlighted.
# Panel C: whether the new lines resemble DepMap's MPNST lines more than
#   chance, by a neighbour-rank permutation test.
# Panel D: recovery of DepMap's common-essential genes against its
#   non-essential genes -- the universal positive control.
# Panel E: context-specific dependencies (TP53/MDM2 and RAS/MAPK) that the
#   NF1/MPNST system predicts.
#
# Panels are cached as .rds only; 2.assemble-figure2.R composes them into
# Figure 2 without recomputing anything.
#
# Run with 10.mpnst-summary-figures/ as the working directory.

suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
})

# Palette, labels, theme_panel() and save_panel() live in one place so every
# panel in this module -- and the workflow diagram it sits next to -- share
# exactly one set of colours.
source("utils/figure_theme.R")

m8_dir <- "../8.apply-biobombe-new-data/data/largaespada"

meta_df <- read_parquet(file.path(m8_dir, "NF1_metadata.parquet")) %>%
  mutate(
    tier = case_when(
      NF1 == "pos" & SUZ12 == "pos" ~ "Wild-type",
      NF1 == "neg" & SUZ12 == "pos" ~ "Single-hit",
      TRUE ~ "Double-hit"
    ),
    tier = factor(tier, levels = TIER_ORDER),
    origin = factor(type, levels = names(ORIGIN_LABELS))
  ) %>%
  arrange(origin, tier, ModelID)

sample_levels <- meta_df$ModelID

# Short genotype strings, used by panels A, E and F. The mutation-status
# shading says how many hits a line carries; this says which genes.
GENOTYPE_SHORT <- c(`Wild-type` = "NF1+ SUZ12+",
                    `Single-hit` = "NF1\u2212 SUZ12+",
                    `Double-hit` = "NF1\u2212 SUZ12\u2212")

# --- Gene space shared between the new data and DepMap ----------------------
# Every gene the two datasets have in common, NOT the 2,718-gene BioBombe
# feature subset: these panels ask whether Chronos alignment worked across the
# screen as a whole, so restricting to the model's QC-selected inputs would
# understate the comparison by roughly six-fold.
aligned_df <- read_parquet(file.path(m8_dir, "results/NF1_data_depmap_aligned.parquet"))
dep_df <- bind_rows(
  read_parquet("../1.data-exploration/data/VAE_train_df.parquet"),
  read_parquet("../1.data-exploration/data/VAE_test_df.parquet"),
  read_parquet("../1.data-exploration/data/VAE_val_df.parquet")
)

candidate_genes <- setdiff(intersect(names(aligned_df), names(dep_df)), "ModelID")
shared_genes <- candidate_genes[
  vapply(candidate_genes, function(g) !all(is.na(aligned_df[[g]])), logical(1))
]
cat(sprintf(
  "shared genes: %d (of %d in common; %d dropped as all-missing in the new data) | DepMap lines: %d | new lines: %d\n",
  length(shared_genes), length(candidate_genes),
  length(candidate_genes) - length(shared_genes), nrow(dep_df), nrow(aligned_df)
))

dep_mat <- as.matrix(dep_df[, shared_genes])
rownames(dep_mat) <- dep_df$ModelID
new_mat <- as.matrix(aligned_df[, shared_genes])
rownames(new_mat) <- aligned_df$ModelID

# =============================================================================
# Panel A: gene-effect score distributions
# =============================================================================

# One bandwidth for every line (ours and DepMap's) so differences between
# curves are differences in the data, not in smoothing.
GRID_FROM <- -2.6
GRID_TO <- 1.5
GRID_N <- 512

set.seed(42)
bw_shared <- bw.nrd0(sample(as.vector(dep_mat[is.finite(dep_mat)]), 50000))

line_density <- function(x) {
  x <- x[is.finite(x)]
  density(x, bw = bw_shared, from = GRID_FROM, to = GRID_TO, n = GRID_N)$y
}

dep_curves <- t(apply(dep_mat, 1, line_density))
grid_x <- seq(GRID_FROM, GRID_TO, length.out = GRID_N)

dep_summary <- tibble(
  x = grid_x,
  mean_density = colMeans(dep_curves),
  sd_density = apply(dep_curves, 2, sd),
  n = nrow(dep_curves)
) %>%
  mutate(lower = pmax(mean_density - sd_density, 0), upper = mean_density + sd_density)

new_long <- lapply(sample_levels, function(sid) {
  tibble(ModelID = sid, x = grid_x, density = line_density(new_mat[sid, ]))
}) %>%
  bind_rows() %>%
  left_join(meta_df %>% select(ModelID, origin, tier), by = "ModelID") %>%
  mutate(ModelID = factor(ModelID, levels = sample_levels))

# Ridgeline layout: overlaid, the eight curves are indistinguishable at the
# mode, so each line gets its own row drawn over the DepMap mean +/- 1 SD
# envelope, and the top row shows that reference envelope alone. Rows are
# coloured by cell type in their axis labels, so the panel needs no legend.
DEP_ROW <- sprintf("DepMap 24Q2\n(n = %d)", dep_summary$n[1])
RIDGE_ROWS <- c(DEP_ROW, sample_levels)
# Rows of one cell type sit a full step apart; a wider step separates the
# groups, so the three blocks read as blocks without a second encoding.
ROW_GAP <- 0.55
row_group <- c(DEP_ROW, as.character(meta_df$origin))
row_step <- c(0, ifelse(row_group[-1] == head(row_group, -1), 1, 1 + ROW_GAP))
row_pos <- cumsum(row_step)
row_off <- setNames(max(row_pos) - row_pos, RIDGE_ROWS)  # first row highest
# Tallest curve spans 2 rows: tight, overlapping only at the sharpest peaks.
RIDGE_K <- 2.0 / max(c(new_long$density, dep_summary$upper))

band_rows <- tidyr::crossing(row = RIDGE_ROWS, dep_summary) %>%
  mutate(
    off = unname(row_off[row]),
    ymin = off + lower * RIDGE_K,
    ymax = off + upper * RIDGE_K,
    ymean = off + mean_density * RIDGE_K
  )

ridge_df <- new_long %>%
  mutate(
    off = unname(row_off[as.character(ModelID)]),
    ymax = off + density * RIDGE_K
  )

# Axis breaks run bottom-up, so label colours follow the same order.
breaks_up <- sort(row_off)
row_cols <- c(setNames(NEUTRAL_COL, DEP_ROW),
              setNames(ORIGIN_BASE[as.character(meta_df$origin)], sample_levels))

# Genotype goes in the empty space over each row's long left tail, where the
# shading alone does not say which of the three tiers a row is. The y axis
# already carries the line name, so only the genotype is repeated here.
A_GENOTYPE_X <- -1.78
# Panel B spells out which colour is which cell type in its legend. Here the
# same mapping is given as a label floating above each block of rows, which
# costs no panel width and sits where the reader is already looking. It goes
# on the left, over the far tail: every curve is flat below about -1.2, while
# the right of the panel is where the modes are.
A_GROUP_X <- -1.80
group_df <- meta_df %>%
  mutate(off = unname(row_off[ModelID])) %>%
  group_by(origin) %>%
  summarise(y = max(off) + 1.02, .groups = "drop") %>%
  mutate(
    label = unname(ORIGIN_LABELS[as.character(origin)]),
    col = unname(ORIGIN_BASE[as.character(origin)])
  )

geno_df <- tibble(
  x = A_GENOTYPE_X,
  y = unname(row_off[sample_levels]) + 0.22,
  label = unname(GENOTYPE_SHORT[as.character(meta_df$tier)]),
  col = unname(ORIGIN_BASE[as.character(meta_df$origin)])
)

panel_a <- ggplot() +
  geom_vline(xintercept = -1, linetype = "dotted", color = ESSENTIAL_COL, linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dotted", color = NEUTRAL_COL, linewidth = 0.5) +
  geom_ribbon(
    data = band_rows,
    aes(x = x, ymin = ymin, ymax = ymax, group = row),
    fill = DEPMAP_GREY, alpha = 0.85
  ) +
  geom_line(
    data = band_rows,
    aes(x = x, y = ymean, group = row),
    color = DEPMAP_MEAN_COL, linewidth = 0.4
  ) +
  geom_ribbon(
    data = ridge_df,
    aes(x = x, ymin = off, ymax = ymax, group = ModelID, fill = origin,
        alpha = tier)
  ) +
  geom_line(
    data = ridge_df,
    aes(x = x, y = ymax, group = ModelID, color = origin),
    linewidth = 0.7
  ) +
  geom_text(
    data = geno_df,
    aes(x = x, y = y, label = label, color = I(col)),
    hjust = 0, vjust = 0, size = 2.8, show.legend = FALSE
  ) +
  geom_text(
    data = group_df,
    aes(x = !!A_GROUP_X, y = y, label = label, color = I(col)),
    hjust = 0, vjust = 0, size = 3.1, fontface = "bold", show.legend = FALSE
  ) +
  scale_fill_manual(values = ORIGIN_BASE, guide = "none") +
  scale_color_manual(values = ORIGIN_BASE, guide = "none") +
  # Same colour = cell type, same shading = mutation burden as panels B, E and
  # F. Scaled down from TIER_ALPHA so even a double-hit fill stays translucent
  # enough to read the DepMap envelope through it. Panel B carries the legend
  # for both encodings, so this panel spends no space on one.
  scale_alpha_manual(values = TIER_ALPHA * 0.55, guide = "none") +
  scale_y_continuous(breaks = unname(breaks_up), labels = names(breaks_up),
                     expand = expansion(add = c(0.1, 0))) +
  annotate("text", x = -1.05, y = Inf, label = "Essential (−1)", hjust = 1,
           vjust = 1.4, size = 3.3, color = ESSENTIAL_COL) +
  annotate("text", x = 0.04, y = Inf, label = "Non-essential (0)", hjust = 0,
           vjust = 1.4, size = 3.3, color = "#475569") +
  labs(
    x = sprintf("Aligned Chronos gene-effect score (%s shared genes)",
                format(length(shared_genes), big.mark = ",")),
    y = NULL
  ) +
  coord_cartesian(xlim = c(-1.85, 1.05),
                  ylim = c(0, max(row_off) + 2.5), expand = FALSE) +
  theme_panel() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(vjust = 0, face = "bold", lineheight = 0.9,
                               color = unname(row_cols[names(breaks_up)]))
  )

save_panel(panel_a, "panel_a_chronos_alignment")

cat(sprintf(
  "DepMap band width at mode: SD = %.4f\n",
  2 * dep_summary$sd_density[which.max(dep_summary$mean_density)]
))

# =============================================================================
# Panel B: PCA of DepMap, with the new lines projected in
# =============================================================================
# The PCA is fit on the DepMap lines ALONE and the new lines are projected
# through it. Fitting on the pooled matrix would let the 8 new lines influence
# the axes they are being judged against, which is the thing this panel is
# supposed to test.

model_meta <- readr::read_csv("../0.data-download/data/Model.csv",
                              show_col_types = FALSE, progress = FALSE) %>%
  select(ModelID, StrippedCellLineName, OncotreeLineage, OncotreeSubtype)

dep_pca <- prcomp(dep_mat, center = TRUE, scale. = FALSE, rank. = 10)
pct_var <- 100 * dep_pca$sdev^2 / sum(dep_pca$sdev^2)

dep_scores <- as_tibble(dep_pca$x[, 1:2], rownames = "ModelID") %>%
  left_join(model_meta, by = "ModelID") %>%
  mutate(
    is_mpnst = !is.na(OncotreeSubtype) &
      grepl("Malignant Peripheral Nerve Sheath", OncotreeSubtype, fixed = TRUE)
  )

new_scores <- as_tibble(
  scale(new_mat, center = dep_pca$center, scale = FALSE) %*% dep_pca$rotation[, 1:2],
  rownames = "ModelID"
) %>%
  left_join(meta_df %>% select(ModelID, origin, tier), by = "ModelID") %>%
  mutate(ModelID = factor(ModelID, levels = sample_levels))

# DepMap screened 5 MPNST lines, but module 1's split keeps only lines whose
# AgeCategory is Adult or Pediatric, which silently drops S462 and MPNST724
# (both "Unknown"). Those two are the most relevant comparators in the whole
# panel -- S462 is in the Largaespada set as well -- so they are read back from
# the raw release and projected through the same rotation as everything else.
# They did not influence the PCA fit, exactly like the 8 NF1 lines.
mpnst_ids <- model_meta %>%
  filter(grepl("Malignant Peripheral Nerve Sheath", OncotreeSubtype, fixed = TRUE)) %>%
  pull(ModelID)

raw_ge <- read.csv("../0.data-download/data/CRISPRGeneEffect.csv",
                   check.names = FALSE)
names(raw_ge)[1] <- "ModelID"
extra_ids <- setdiff(intersect(mpnst_ids, raw_ge$ModelID), dep_df$ModelID)

project_rows <- function(mat) {
  scale(mat, center = dep_pca$center, scale = FALSE) %*% dep_pca$rotation[, 1:2]
}

extra_mpnst <- NULL
if (length(extra_ids) > 0) {
  extra_mat <- as.matrix(raw_ge[match(extra_ids, raw_ge$ModelID), shared_genes])
  rownames(extra_mat) <- extra_ids
  # A handful of genes are unscreened in these lines; imputing the DepMap mean
  # makes them contribute zero to the projection rather than dropping the line.
  n_na <- sum(is.na(extra_mat))
  if (n_na > 0) {
    na_idx <- which(is.na(extra_mat), arr.ind = TRUE)
    extra_mat[na_idx] <- dep_pca$center[na_idx[, "col"]]
  }
  cat(sprintf(
    "recovered %d MPNST line(s) dropped by the age filter: %s (%d/%d gene values imputed to the DepMap mean)\n",
    length(extra_ids),
    paste(model_meta$StrippedCellLineName[match(extra_ids, model_meta$ModelID)],
          collapse = ", "),
    n_na, length(extra_mat)
  ))
  extra_mpnst <- as_tibble(project_rows(extra_mat), rownames = "ModelID") %>%
    left_join(model_meta, by = "ModelID") %>%
    mutate(in_pca_fit = FALSE)
}

dep_mpnst <- bind_rows(
  dep_scores %>% filter(is_mpnst) %>% mutate(in_pca_fit = TRUE),
  extra_mpnst
) %>%
  arrange(StrippedCellLineName)

cat(sprintf(
  "DepMap MPNST lines shown: %d (%s)\n",
  nrow(dep_mpnst), paste(dep_mpnst$StrippedCellLineName, collapse = ", ")
))

mpnst_label <- sprintf("MPNST (n = %d)", nrow(dep_mpnst))
other_label <- sprintf("Other lineages (n = %d)",
                       nrow(dep_scores) - sum(dep_scores$is_mpnst))

# Both sets of labels go through ONE repel layer: separate layers cannot see
# each other's boxes, which is what let the DepMap and NF1 names collide.
DEPMAP_LABEL_KEY <- "depmap_mpnst"
pca_labels <- bind_rows(
  new_scores %>%
    transmute(PC1, PC2, label = as.character(ModelID),
              label_group = as.character(origin), face = "bold"),
  dep_mpnst %>%
    transmute(PC1, PC2,
              # S462 appears in both panels of data; without the suffix the
              # plot would carry two identical labels on different points.
              label = ifelse(StrippedCellLineName %in% sample_levels,
                             paste0(StrippedCellLineName, " (DepMap)"),
                             StrippedCellLineName),
              label_group = DEPMAP_LABEL_KEY, face = "italic")
)

# The same nominal cell line screened twice: join the two S462 points so the
# distance between them is readable as the replicate-screen distance it is.
shared_name_pairs <- dep_mpnst %>%
  filter(StrippedCellLineName %in% sample_levels) %>%
  transmute(StrippedCellLineName, dep_PC1 = PC1, dep_PC2 = PC2) %>%
  inner_join(
    new_scores %>% transmute(StrippedCellLineName = as.character(ModelID),
                             new_PC1 = PC1, new_PC2 = PC2),
    by = "StrippedCellLineName"
  )
LABEL_COLORS <- c(ORIGIN_BASE, setNames(INK, DEPMAP_LABEL_KEY))

panel_b <- ggplot() +
  geom_point(
    data = dep_scores %>% filter(!is_mpnst),
    aes(x = PC1, y = PC2, shape = !!other_label),
    color = DEPMAP_POINT, size = 1.1, alpha = 0.7
  ) +
  geom_segment(
    data = shared_name_pairs,
    aes(x = dep_PC1, y = dep_PC2, xend = new_PC1, yend = new_PC2),
    linetype = "dashed", color = NEUTRAL_COL, linewidth = 0.4
  ) +
  geom_point(
    data = dep_mpnst,
    aes(x = PC1, y = PC2, shape = !!mpnst_label),
    color = INK, fill = DEPMAP_HIGHLIGHT_FILL, size = 2.8, stroke = 0.7
  ) +
  geom_point(
    data = new_scores,
    aes(x = PC1, y = PC2, color = origin, alpha = tier),
    size = 3.4
  ) +
  geom_text_repel(
    data = pca_labels,
    aes(x = PC1, y = PC2, label = label, color = label_group, fontface = face),
    size = 3.3, show.legend = FALSE,
    min.segment.length = 0, segment.size = 0.3, segment.alpha = 0.6,
    box.padding = 0.7, point.padding = 0.4, force = 12, force_pull = 0.5,
    max.overlaps = Inf, max.iter = 20000, seed = 13
  ) +
  scale_color_manual(
    values = LABEL_COLORS, labels = ORIGIN_LABELS, breaks = names(ORIGIN_LABELS),
    name = "Cell type",
    guide = guide_legend(order = 1, ncol = 1, override.aes = list(alpha = 1, size = 3))
  ) +
  scale_discrete_identity(aesthetics = "fontface") +
  scale_alpha_manual(
    values = TIER_ALPHA, labels = TIER_LABELS, name = "Mutation status",
    guide = guide_legend(order = 2, ncol = 1,
                         override.aes = list(color = INK, size = 3))
  ) +
  scale_shape_manual(
    values = setNames(c(16, 23), c(other_label, mpnst_label)),
    breaks = c(other_label, mpnst_label), name = "DepMap 24Q2",
    guide = guide_legend(
      order = 3,
      override.aes = list(color = c(DEPMAP_POINT, INK),
                          fill = c(DEPMAP_POINT, DEPMAP_HIGHLIGHT_FILL),
                          size = c(1.6, 2.8))
    )
  ) +
  labs(
    x = sprintf("PC1 (%.1f%% of variance)", pct_var[1]),
    y = sprintf("PC2 (%.1f%% of variance)", pct_var[2])
  ) +
  theme_panel()

save_panel(panel_b, "panel_b_depmap_pca")

# =============================================================================
# Panel C: is the resemblance to DepMap MPNST lines better than chance?
# =============================================================================
# Similarity metric: plain Pearson correlation between gene-effect profiles
# over the 2,000 most variable genes, after z-scoring each gene with DepMap's
# own mean and SD. The z-scoring matters: raw dependency profiles are
# dominated by common essential genes, which make EVERY pair of cell lines
# correlate at r ~ 0.85 regardless of lineage and swamp any lineage signal.
# After z-scoring, an unrelated pair of lines sits at r ~ 0, which is the
# number a reader can check against intuition.

N_VAR_GENES <- 2000
gene_sd <- apply(dep_mat, 2, sd)
var_genes <- order(gene_sd, decreasing = TRUE)[seq_len(N_VAR_GENES)]
z_profile <- function(M) {
  sweep(sweep(M[, var_genes, drop = FALSE], 2, dep_pca$center[var_genes], "-"),
        2, gene_sd[var_genes], "/")
}

dep_z <- z_profile(dep_mat)
new_z <- z_profile(new_mat)
ref_z <- if (is.null(extra_mpnst)) dep_z else rbind(dep_z, z_profile(extra_mat))
ref_is_mpnst <- rownames(ref_z) %in% mpnst_ids

profile_cor <- function(A, B) cor(t(A), t(B))

# --- The test ---------------------------------------------------------------
# For each new line, rank all DepMap lines by distance and record where the
# MPNST lines land. 0.5 is chance. The null permutes WHICH 5 DepMap lines are
# called MPNST, which is the right null: it holds our 8 lines' own noise and
# batch offset fixed and asks only whether the MPNST label picks out close
# neighbours.
r_new_ref <- profile_cor(new_z, ref_z)
# Rank on -r so that rank 1 is the most similar line, keeping "low percentile
# = close neighbour" and leaving the test identical to a distance ranking.
rank_pct <- t(apply(-r_new_ref, 1, function(d) rank(d) / length(d)))
per_line_rank <- rowMeans(rank_pct[, ref_is_mpnst, drop = FALSE])
obs_rank <- mean(per_line_rank)

set.seed(99)
N_PERM <- 20000
null_rank <- replicate(N_PERM, mean(rowMeans(
  rank_pct[, sample(ncol(rank_pct), sum(ref_is_mpnst)), drop = FALSE]
)))
perm_p <- (sum(null_rank <= obs_rank) + 1) / (N_PERM + 1)

cat(sprintf(
  "\nMPNST neighbour rank: observed %.3f vs chance 0.500 | permutation p = %.4f (z = %.2f)\n",
  obs_rank, perm_p, (obs_rank - mean(null_rank)) / sd(null_rank)
))
cat("per-line mean MPNST percentile rank:\n")
print(round(per_line_rank, 3))

# --- Similarity distributions for the panel -----------------------------------
mpnst_z <- ref_z[ref_is_mpnst, , drop = FALSE]
other_z <- ref_z[!ref_is_mpnst, , drop = FALSE]

upper_vals <- function(M) M[upper.tri(M)]
set.seed(7)
other_sub <- other_z[sample(nrow(other_z), 300), , drop = FALSE]

GROUP_ORDER <- c(
  "DepMap MPNST\nvs DepMap MPNST",
  "DepMap random pair",
  "NF1/MPNST lines\nvs DepMap MPNST",
  "NF1/MPNST lines\nvs other DepMap"
)
sim_df <- bind_rows(
  tibble(group = GROUP_ORDER[1], r = upper_vals(profile_cor(mpnst_z, mpnst_z))),
  tibble(group = GROUP_ORDER[2], r = upper_vals(profile_cor(other_sub, other_sub))),
  tibble(group = GROUP_ORDER[3], r = as.vector(r_new_ref[, ref_is_mpnst])),
  tibble(group = GROUP_ORDER[4], r = as.vector(r_new_ref[, !ref_is_mpnst]))
) %>%
  mutate(
    group = factor(group, levels = GROUP_ORDER),
    source = ifelse(grepl("^DepMap", group), "Within DepMap",
                    "New lines\nvs DepMap")
  )

group_summary <- sim_df %>%
  group_by(group, source) %>%
  summarise(n = n(), med = median(r), .groups = "drop")
cat("\nmedian profile correlation by comparison:\n")
print(as.data.frame(group_summary %>% mutate(med = round(med, 3))))

GROUP_FILL <- c("Within DepMap" = WITHIN_DEPMAP_COL,
                "New lines\nvs DepMap" = NEW_VS_DEPMAP_COL)

# The groups run to ~45,000 pairs; drawing every one would be a solid block
# that tells the reader nothing. A fixed subsample per group shows the shape of
# the data without hiding the violin, and the printed n is still the full count.
C_SWARM_N <- 350
set.seed(21)
c_swarm <- sim_df %>%
  group_by(group) %>%
  slice(sample(n(), min(C_SWARM_N, n()))) %>%
  mutate(x = as.integer(group) + swarm_offset(r, width = 0.26)) %>%
  ungroup()

panel_c <- ggplot(sim_df, aes(x = group, y = r, fill = source)) +
  geom_hline(yintercept = median(sim_df$r[sim_df$group == GROUP_ORDER[2]]),
             linetype = "dashed", color = NEUTRAL_COL, linewidth = 0.4) +
  # The swarm's x is numeric, so some discrete layer has to come first or
  # ggplot types the x scale as continuous and the categorical values fail to
  # map. geom_blank() does that without drawing anything, which leaves the box
  # free to sit on top of the points where its median and hinges stay crisp.
  geom_blank() +
  geom_point(data = c_swarm, aes(x = x, y = r, color = source),
             inherit.aes = FALSE, size = 0.5, alpha = 0.45,
             show.legend = FALSE) +
  geom_boxplot(width = 0.42, outlier.shape = NA, color = INK,
               linewidth = 0.5, alpha = 0.35) +
  scale_color_manual(values = GROUP_FILL, guide = "none") +
  geom_text(
    data = group_summary,
    aes(x = group, y = -Inf,
        label = sprintf("n = %s", formatC(n, big.mark = ",", format = "d"))),
    inherit.aes = FALSE, vjust = -0.8, size = 3.1, color = NEUTRAL_COL
  ) +
  scale_fill_manual(values = GROUP_FILL, name = NULL,
                    guide = guide_legend(ncol = 1)) +
  labs(
    x = NULL,
    y = sprintf("Gene-effect profile correlation (r)\nover %s most variable genes",
                formatC(N_VAR_GENES, big.mark = ",", format = "d"))
  ) +
  theme_panel() +
  # Short tick labels: the legend already says which pairs involve the new lines.
  scale_x_discrete(labels = setNames(
    c("Within\nDepMap\nMPNST", "Random\nDepMap\npair",
      "New vs\nDepMap\nMPNST", "New vs\nother\nDepMap"),
    GROUP_ORDER
  )) +
  legend_inside(0.99, 0.99, c(1, 1)) +
  theme(axis.text.x = element_text(size = 9.5, lineheight = 0.95))

save_panel(panel_c, "panel_c_mpnst_similarity")

# =============================================================================
# Panel D: does the screen recover genes that every screen must recover?
# =============================================================================
# The most basic positive control there is. Reference sets are derived from
# DepMap itself rather than from an external list, so the comparison is
# internal and reproducible from the data in this repo:
#   common essential -- effect < -0.5 in at least 90% of DepMap lines
#   non-essential    -- |mean| < 0.05 and SD < 0.15 across DepMap lines
# A screen that worked separates these two sets; a screen that failed does not.

ESS_CUT <- -0.5
dep_frac_dep <- colMeans(dep_mat < ESS_CUT)
dep_mean <- dep_pca$center  # column means of dep_mat, already computed

essential_genes <- shared_genes[dep_frac_dep >= 0.90]
nonessential_genes <- shared_genes[abs(dep_mean) < 0.05 & gene_sd < 0.15]

GENESET_ORDER <- c("Common essential", "Non-essential")
cat(sprintf(
  "\nreference gene sets: %s common essential, %s non-essential\n",
  formatC(length(essential_genes), big.mark = ",", format = "d"),
  formatC(length(nonessential_genes), big.mark = ",", format = "d")
))

# Mann-Whitney AUC = P(a non-essential gene scores above a common essential
# gene). 1.0 is perfect separation, 0.5 is noise.
separation_auc <- function(v) {
  ess <- v[essential_genes]
  ne <- v[nonessential_genes]
  ess <- ess[!is.na(ess)]
  ne <- ne[!is.na(ne)]
  r <- rank(c(ne, ess))
  (sum(r[seq_along(ne)]) - length(ne) * (length(ne) + 1) / 2) /
    (length(ne) * length(ess))
}

new_auc <- vapply(sample_levels, function(s) separation_auc(new_mat[s, ]),
                  numeric(1))

# DepMap's own lines give the band this control should be judged against: the
# question is not "is the AUC 1.0" but "is it where a real screen sits".
set.seed(11)
dep_ref_lines <- sample(rownames(dep_mat), 100)
dep_auc <- vapply(dep_ref_lines, function(s) separation_auc(dep_mat[s, ]),
                  numeric(1))
cat(sprintf(
  "separation AUC -- new lines %.3f-%.3f | DepMap reference median %.4f (%.3f-%.3f over %d lines)\n",
  min(new_auc), max(new_auc), median(dep_auc), min(dep_auc), max(dep_auc),
  length(dep_auc)
))
print(round(new_auc, 4))

# --- Distributions for the panel --------------------------------------------
long_sets <- function(M, lines, label_fun) {
  bind_rows(lapply(lines, function(s) {
    bind_rows(
      tibble(line = label_fun(s), geneset = GENESET_ORDER[1],
             effect = M[s, essential_genes]),
      tibble(line = label_fun(s), geneset = GENESET_ORDER[2],
             effect = M[s, nonessential_genes])
    )
  }))
}

DEPMAP_REF_KEY <- "DepMap 24Q2"
set.seed(12)
ess_df <- bind_rows(
  long_sets(dep_mat, sample(dep_ref_lines, 30), function(s) DEPMAP_REF_KEY),
  long_sets(new_mat, sample_levels, identity)
) %>%
  filter(!is.na(effect)) %>%
  mutate(
    line = factor(line, levels = c(DEPMAP_REF_KEY, sample_levels)),
    geneset = factor(geneset, levels = GENESET_ORDER)
  )

auc_df <- tibble(
  line = factor(c(DEPMAP_REF_KEY, sample_levels),
                levels = c(DEPMAP_REF_KEY, sample_levels)),
  auc = c(median(dep_auc), new_auc)
) %>%
  mutate(label = sprintf("%.3f", auc))

# Colour the x labels by tissue of origin, keeping the panel consistent with
# A and B without spending a legend slot on it.
axis_cols <- c(DEPMAP_REF_KEY = NEUTRAL_COL,
               setNames(ORIGIN_BASE[as.character(meta_df$origin)], sample_levels))

AUC_Y <- 0.88   # clear of the panel's top rule

# Two reference sets dodged into each column, so the swarm has to be placed by
# hand at the same offsets the dodge uses: +/- dodge_width / 4 for two groups.
D_DODGE <- 0.82
D_SWARM_N <- 160
set.seed(22)
d_swarm <- ess_df %>%
  group_by(line, geneset) %>%
  slice(sample(n(), min(D_SWARM_N, n()))) %>%
  mutate(
    x = as.integer(line) +
      ifelse(geneset == GENESET_ORDER[1], -D_DODGE / 4, D_DODGE / 4) +
      swarm_offset(effect, width = 0.11)
  ) %>%
  ungroup()

# The common-essential tail runs well past -2.3, where the old limit cut it
# off mid-violin. A low quantile rather than the minimum: one gene at -5 would
# otherwise push every violin into the top third of the panel.
D_Y_MIN <- floor(quantile(ess_df$effect, 0.0005) * 10) / 10

panel_d <- ggplot(ess_df, aes(x = line, y = effect, fill = geneset)) +
  geom_hline(yintercept = 0, color = NEUTRAL_COL, linewidth = 0.3) +
  geom_hline(yintercept = ESS_CUT, linetype = "dashed",
             color = NEUTRAL_COL, linewidth = 0.4) +
  # Same ordering as panel C, and for the same reason.
  geom_blank() +
  geom_point(data = d_swarm, aes(x = x, y = effect, color = geneset),
             inherit.aes = FALSE, size = 0.35, alpha = 0.45,
             show.legend = FALSE) +
  geom_boxplot(width = 0.34, outlier.shape = NA, color = INK, alpha = 0.35,
               linewidth = 0.4, position = position_dodge(width = D_DODGE)) +
  geom_vline(xintercept = 1.5, color = INK, linewidth = 0.35) +
  geom_text(data = auc_df, aes(x = line, y = !!AUC_Y, label = label),
            inherit.aes = FALSE, vjust = 1, size = 3.1, color = INK) +
  scale_fill_manual(values = setNames(c(ESSENTIAL_COL, NONESSENTIAL_COL),
                                      GENESET_ORDER),
                    name = "DepMap reference") +
  scale_color_manual(values = setNames(c(ESSENTIAL_COL, "#8c99a8"),
                                       GENESET_ORDER), guide = "none") +
  scale_y_continuous(expand = expansion(mult = 0)) +
  labs(x = NULL, y = "Chronos gene effect",
       title = "Mann-Whitney AUC, common essential vs non-essential") +
  coord_cartesian(ylim = c(D_Y_MIN, 1.02)) +
  theme_panel() +
  theme(
    axis.text.x = element_text(size = 8.6, color = axis_cols, angle = 40,
                               hjust = 1, vjust = 1),
    plot.title = element_text(size = 10, face = "bold", color = INK,
                              hjust = 0, margin = margin(b = 2))
  )

save_panel(panel_d, "panel_d_essential_recovery")

# =============================================================================
# Panel E: context-specific dependencies track the lines' own genotypes
# =============================================================================
# Panel D shows the screen works. This asks whether it recovers the biology
# the NF1/MPNST system predicts, using two axes that are self-validating --
# the genes within each axis must agree with each other, so the panel does not
# rest on externally annotated mutation calls.
#
#   TP53 axis   -- a line where knocking out TP53 confers an ADVANTAGE must be
#                  a line where knocking out its negative regulator MDM2 HURTS.
#   RAS/MAPK    -- NF1 is a RAS-GAP, so NF1-null lines should lean harder on
#                  RAS effectors (SHOC2, SOS1, PTPN11) than NF1 wild-type ones.
AXIS_SETS <- list(
  "TP53 axis" = c("TP53", "MDM2", "MDM4", "USP7", "CDK4", "CDKN1A", "CCND1"),
  "RAS / MAPK axis" = c("NF1", "SHOC2", "SOS1", "PTPN11", "RAF1", "MAP2K1",
                        "MAPK1", "MAPK3", "KRAS", "NRAS", "HRAS")
)

# DepMap column names are "SYMBOL (entrez)", so candidates are matched on the
# symbol alone.
gene_symbol <- sub(" \\(\\d+\\)$", "", shared_genes)
symbol_to_col <- setNames(shared_genes, gene_symbol)

axis_tbl <- bind_rows(lapply(names(AXIS_SETS), function(a) {
  tibble(axis = a, gene = AXIS_SETS[[a]])
}))
missing_genes <- setdiff(axis_tbl$gene, gene_symbol)
if (length(missing_genes)) {
  cat(sprintf("\npanel E: %d candidate gene(s) absent from the shared gene space: %s\n",
              length(missing_genes), paste(missing_genes, collapse = ", ")))
}
axis_tbl <- axis_tbl %>%
  filter(gene %in% gene_symbol) %>%
  mutate(col = unname(symbol_to_col[gene]))

E_REF_KEY <- "DepMap mean"
# The RAS-axis prediction is a statement about NF1 status, so the genotype sits
# under each line's name rather than in a separate legend the reader has to
# cross-check.

# Columns are placed by hand rather than left on a discrete axis so the cell
# types can be set apart by whitespace, the way panel A's rows are. A wider gap
# still separates the DepMap reference column from the screened lines.
E_TYPE_GAP <- 0.30
E_REF_GAP <- 0.35
e_lines <- c(E_REF_KEY, sample_levels)
e_group <- c("DepMap reference", as.character(meta_df$origin))
e_step <- c(
  0,
  ifelse(seq_along(e_group)[-1] == 2, 1 + E_REF_GAP,
         ifelse(e_group[-1] == head(e_group, -1), 1, 1 + E_TYPE_GAP))
)
e_x <- setNames(cumsum(e_step), e_lines)
E_SPLIT_X <- mean(e_x[1:2])          # the rule between reference and screen
E_NEW_X <- e_x[sample_levels]        # screened columns only

axis_df <- axis_tbl %>%
  mutate(
    vals = lapply(col, function(g) c(unname(dep_mean[g]), unname(new_mat[sample_levels, g]))),
    line = list(e_lines)
  ) %>%
  tidyr::unnest(c(vals, line)) %>%
  mutate(
    axis = factor(axis, levels = names(AXIS_SETS)),
    gene = factor(gene, levels = rev(axis_tbl$gene)),
    x = unname(e_x[line]),
    label = sprintf("%.2f", vals)
  )

# Header: a shaded band carrying each line's name. The band gives panel E the
# same cell-type colour and mutation-status shading as A, B and F, and solid
# lettering on a filled band reads far better than coloured text on white.
n_top_genes <- length(AXIS_SETS[[1]][AXIS_SETS[[1]] %in% gene_symbol])
E_BAND_Y <- n_top_genes + 1.75
E_GENO_Y <- n_top_genes + 0.85
header_df <- tibble(
  x = unname(e_x),
  name = c("DepMap", sample_levels),
  genotype = c("mean", unname(GENOTYPE_SHORT[as.character(meta_df$tier)])),
  origin = factor(c(NA, as.character(meta_df$origin)),
                  levels = names(ORIGIN_LABELS)),
  tier = factor(c(NA, as.character(meta_df$tier)), levels = TIER_ORDER),
  band_fill = c(NEUTRAL_COL, unname(ORIGIN_BASE[as.character(meta_df$origin)])),
  band_alpha = c(0.30, unname(TIER_ALPHA[as.character(meta_df$tier)])),
  # Pale bands need dark lettering; a full-strength double-hit band needs white.
  text_col = ifelse(c(0.30, unname(TIER_ALPHA[as.character(meta_df$tier)])) > 0.8,
                    "white", INK),
  geno_col = c(NEUTRAL_COL, unname(ORIGIN_BASE[as.character(meta_df$origin)])),
  axis = factor(names(AXIS_SETS)[1], levels = names(AXIS_SETS))
)

E_LIM <- 1.8
panel_e <- ggplot(axis_df, aes(x = x, y = gene, fill = vals)) +
  geom_tile(width = 0.92, height = 0.92, color = "white", linewidth = 0.4) +
  geom_text(aes(label = label, color = vals < -1.1),
            size = 2.9, show.legend = FALSE) +
  geom_tile(data = header_df,
            aes(x = x, y = !!E_BAND_Y, fill = I(band_fill),
                alpha = I(band_alpha)),
            inherit.aes = FALSE, width = 0.92, height = 0.80) +
  geom_text(data = header_df,
            aes(x = x, y = !!E_BAND_Y, label = name, color = I(text_col)),
            inherit.aes = FALSE, size = 3.33, fontface = "bold",
            show.legend = FALSE) +
  geom_text(data = header_df,
            aes(x = x, y = !!E_GENO_Y, label = genotype, color = I(geno_col)),
            inherit.aes = FALSE, vjust = 0, size = 3.0, show.legend = FALSE) +
  facet_grid(axis ~ ., scales = "free_y", space = "free_y", switch = "y") +
  # The one thing a reader has to know to read any heatmap in this figure, put
  # under the colour bar itself rather than in a paragraph below the panel.
  # Wrapped narrow on purpose: the legend title was the widest thing in the
  # legend block, and every character of it came out of the grid's width.
  heat_fill(E_LIM, name = "Chronos\ngene effect\n\nlower =\nstronger\ndependency",
            guide = guide_colorbar(barheight = unit(5, "lines"))) +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = INK)) +
  # The expansion is added to the tiles' own edges, not to their centres, so
  # anything near the tile half-width (0.46) doubles the margin and pushes the
  # grid away from the gene names. A hair is all a heatmap needs.
  scale_x_continuous(expand = expansion(add = 0.04)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.3))) +
  labs(x = NULL, y = NULL) +
  coord_cartesian(clip = "off") +
  theme_panel() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_blank(),
    strip.placement = "outside",
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text.y.left = element_text(angle = 90, size = 11),
    axis.ticks.length = unit(0, "pt"),
    axis.text.y = element_text(size = 10, face = "italic",
                               margin = margin(r = 2)),
    panel.spacing.y = unit(0.35, "lines"),
    plot.margin = margin(2, 2, 2, 2),
    legend.title = element_text(size = 10.5, lineheight = 1.15,
                                margin = margin(b = 5)),
    legend.box.spacing = unit(0.2, "lines")
  )

save_panel(panel_e, "panel_e_context_dependencies")

# =============================================================================
# Panel F: the strongest dependencies in each line
# =============================================================================
# Selection: the N_TOP_F most negative Chronos gene effects in that line, after
# dropping pan-essential genes. Without that exclusion every facet is the same
# six ribosome genes -- RPL17, RPS8, RAN, FAU -- because those are the
# strongest knockouts in any cell line, so the panel would say nothing about
# these eight.
#
# The exclusion is NOT panel D's common-essential set. That set needs a gene to
# be a dependency in 90% of DepMap lines, and the threshold is a cliff: RPL10
# (89.4%), COPG1 (89.5%) and NELFB (89.1%) clear it by a hair and are
# pan-essential in every practical sense. Half of DepMap's lines is the
# threshold that matches what the exclusion is for.
# Ordering: by gene effect, strongest at the top. Nothing here is scaled or
# compared against DepMap; the axis is the measured value.
N_TOP_F <- 6
F_PANESSENTIAL_FRAC <- 0.50

f_genes <- shared_genes[dep_frac_dep < F_PANESSENTIAL_FRAC]
cat(sprintf("\npanel F: %s genes after dropping those that are a dependency in >= %.0f%% of DepMap lines\n",
            formatC(length(f_genes), big.mark = ",", format = "d"),
            100 * F_PANESSENTIAL_FRAC))

top_df <- bind_rows(lapply(sample_levels, function(sid) {
  eff <- sort(new_mat[sid, f_genes])
  eff <- eff[is.finite(eff)][seq_len(N_TOP_F)]
  tibble(line = sid, gene = sub(" \\(\\d+\\)$", "", names(eff)),
         effect = unname(eff))
})) %>%
  left_join(meta_df %>% select(ModelID, origin, tier), by = c("line" = "ModelID")) %>%
  mutate(
    line = factor(line, levels = sample_levels),
    # One row per line/gene pair, strongest at the top of each facet.
    row = factor(sprintf("%s__%s", line, gene),
                 levels = rev(sprintf("%s__%s", line, gene)))
  )

# --- Genes that recur across lines -------------------------------------------
# A gene in more than one line's top N is the panel's only cross-line signal,
# and it is worth saying whether the lines that share it also share a cell type
# or a genotype.
recur_df <- top_df %>%
  group_by(gene) %>%
  summarise(
    n_lines = n(),
    lines = paste(as.character(line), collapse = ", "),
    types = paste(sort(unique(as.character(origin))), collapse = " + "),
    tiers = paste(sort(unique(as.character(tier))), collapse = " + "),
    .groups = "drop"
  ) %>%
  filter(n_lines > 1) %>%
  arrange(desc(n_lines), gene)

cat("\npanel F: strongest dependencies per line\n")
print(as.data.frame(top_df %>% mutate(effect = round(effect, 2)) %>%
                      select(line, gene, effect)))
cat("\npanel F: genes in more than one line's top", N_TOP_F, "\n")
print(as.data.frame(recur_df))

top_df <- top_df %>%
  left_join(recur_df %>% select(gene, n_lines), by = "gene") %>%
  mutate(recurs = !is.na(n_lines))

# Two lines per strip, so the strip carries the genotype as well as the name.
# Done as the facet variable's own levels rather than a labeller, because a
# labeller closure would be looking for this script's globals by the time
# 2.assemble-figure2.R renders the cached panel.
f_strip <- sprintf("%s\n%s", sample_levels,
                   GENOTYPE_SHORT[as.character(meta_df$tier)])

f_plot <- top_df %>%
  mutate(facet = factor(f_strip[match(as.character(line), sample_levels)],
                        levels = f_strip))

panel_f <- ggplot(f_plot, aes(x = effect, y = row, fill = origin, alpha = tier)) +
  geom_vline(xintercept = 0, color = NEUTRAL_COL, linewidth = 0.3) +
  geom_vline(xintercept = -1, linetype = "dotted", color = ESSENTIAL_COL,
             linewidth = 0.4) +
  geom_col(width = 0.68) +
  facet_wrap(~ facet, scales = "free_y", nrow = 2) +
  # Genes shared with another line are set bold and carry the number of lines
  # that share them. element_text() cannot weight one label differently from
  # the next, so the labels are plotmath expressions, which can.
  # local() so the labeller holds its own lookup rather than reaching for a
  # global that will not exist when the cached panel is drawn.
  scale_y_discrete(labels = local({
    lookup <- setNames(
      ifelse(is.na(top_df$n_lines),
             sprintf('italic("%s")', top_df$gene),
             sprintf('bolditalic("%s")~"(%d)"', top_df$gene, top_df$n_lines)),
      as.character(top_df$row)
    )
    function(v) parse(text = unname(lookup[as.character(v)]))
  })) +
  scale_x_continuous(expand = expansion(mult = c(0.04, 0))) +
  scale_fill_manual(values = ORIGIN_BASE, guide = "none") +
  scale_alpha_manual(values = TIER_ALPHA, guide = "none") +
  labs(x = "Chronos gene effect",
       y = "Strongest non-pan-essential\ndependencies") +
  theme_panel() +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 9),
    axis.title.y = element_text(size = 10.5, margin = margin(r = 10)),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 9.5, face = "bold", lineheight = 1.1)
  )

save_panel(panel_f, "panel_f_line_specific")

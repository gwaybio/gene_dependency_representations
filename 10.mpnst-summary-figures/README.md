# NF1 / MPNST summary figures (`10.mpnst-summary-figures`)

This module generates publication summary figures for the Largaespada lab *NF1* / *SUZ12* malignant peripheral nerve sheath tumor (MPNST) CRISPR knockout screen, synthesizing the BioBombe encoding ([8.apply-biobombe-new-data](../8.apply-biobombe-new-data/)) and connectivity search + PRISM drug correlation analyses ([9.network-projection](../9.network-projection/)).

Draft legends for the figures below live in [figure_legends.md](figure_legends.md).

## Figure 1: workflow overview

![Workflow overview: 8 peripheral nerve, Schwann cell, and MPNST cell line models spanning increasing NF1 and SUZ12 mutation severity undergo a genome-wide CRISPR gene dependency assay, are normalized and aligned with Chronos to DepMap 24Q2, encoded with the pretrained BioBombe model into gene process dependencies, and interpreted via Reactome/CORUM connectivity search, PRISM drug viability correlation, and single-gene comparisons to nominate potential new targets and cytotoxic drugs for NF1](visualize/figure_1_workflow.png)

## Figure 2: alignment with DepMap

![Figure 2: aligned Chronos gene-effect distributions per cell line against the DepMap 24Q2 envelope, projection of the eight new lines into the DepMap PCA space, gene-effect profile similarity to DepMap MPNST lines, recovery of common essential versus non-essential reference gene sets, TP53 and RAS/MAPK context-specific dependencies, and the strongest non-pan-essential dependencies per line](visualize/figure_2_depmap_alignment.png)

## Figures and notebooks

Run notebooks and scripts with `10.mpnst-summary-figures/` as the working directory. R scripts use the `gene_dependency_figures` conda environment ([figure_environment.yml](../figure_environment.yml)).

| Order | Notebook / Script | Outputs | Description |
| :---- | :---------------- | :------ | :---------- |
| 0 | [0.workflow-diagram.ipynb](0.workflow-diagram.ipynb) (`nbconverted/0.workflow-diagram.py`) | `visualize/figure_1_workflow.{png,pdf}` | One-glance experimental and computational workflow schematic built with the official BioBombe logo (`assets/biobombe_logo.png`) and custom vector biological icons (`utils/workflow_icons.py`) |
| 1 | [1.depmap-alignment-figure.R](1.depmap-alignment-figure.R) | `visualize/panels/panel_{a..f}_*.rds` | Builds the six Figure 2 panels (per-line Chronos ridgelines against the DepMap 24Q2 envelope, DepMap PCA projection, similarity to DepMap MPNST lines, common-essential recovery, TP53 and RAS/MAPK context dependencies, strongest line-specific dependencies) and caches each as a ggplot `.rds`; no images are written here |
| 2 | [2.assemble-figure2.R](2.assemble-figure2.R) | `visualize/figure_2_depmap_alignment.{png,pdf}` | Assembles the cached panels into Figure 2 with patchwork |

Shared palette, theme, and panel-caching helpers live in [utils/figure_theme.R](utils/figure_theme.R), so every panel in this module — and the workflow diagram beside it — uses one set of colors: hue encodes cell type and shading encodes *NF1* / *SUZ12* mutation burden.

The cached panel objects in `visualize/panels/` are regenerable intermediates and are not tracked; run script 1 before script 2.

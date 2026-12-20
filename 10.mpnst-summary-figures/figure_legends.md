# Figure legends

Draft legends for the Module 10 summary figures. Numbers are taken from the
current output of `0.workflow-diagram.ipynb` and `1.depmap-alignment-figure.R`;
re-check them if either script is re-run with different parameters.

---

## Figure 1

**Figure 1. Study design: CRISPR gene-dependency profiling of an NF1/SUZ12
mutation series across the MPNST cell lineage.**
**(1)** Eight human cell line models span three tissue origins — immortalized
peripheral nerve (iPN, teal), immortalized human Schwann cells (iHSC, amber),
and tumour-derived malignant peripheral nerve sheath tumour lines (MPNST,
crimson) — and three mutation states of increasing severity (light-to-dark
ramp): wild-type (NF1+ SUZ12+), single-hit (NF1− SUZ12+), and double-hit
(NF1− SUZ12−). Dashes mark genotype/origin combinations for which no line was
available. **(2)** We screened each line with genome-wide CRISPR knockout,
cultured and sequenced the cells, and scored the viability impact of every
single-gene knockout as a gene-essentiality value. **(3)** Chronos normalizes
the raw screen data and aligns it to the DepMap 24Q2 reference corpus, placing
the eight new lines in the same gene-effect space as 958 DepMap cell lines. We
then encode the aligned profiles with BioBombe, a compression-model ensemble
pretrained on DepMap 24Q2 (Curd et al., 2026), whose latent features capture
*gene process dependencies*: groups of co-essential genes whose knockouts
covary across cell lines. **(4)** We interpret these process dependencies along
two axes. Connectivity search — network projection against Reactome pathways
and CORUM protein complexes — names the biological process each latent feature
represents and nominates candidate pathway- and complex-level vulnerabilities;
correlating the same features with PRISM pooled drug-viability profiles
nominates compounds whose activity tracks those vulnerabilities. In parallel,
we analyse the aligned single-gene dependency scores directly and compare them
across cell types and mutation states. Together these analyses surface
candidate NF1-associated targets and candidate cytotoxic compounds for
downstream validation.

---

## Figure 2

**Figure 2. Chronos-aligned NF1/MPNST dependency profiles agree with the DepMap
reference corpus and recover expected dependency biology.**
Throughout, hue denotes cell type (teal, immortalized peripheral nerve; amber,
immortalized Schwann cell; crimson, tumour-derived MPNST) and shading denotes
mutation burden (light, wild-type NF1+ SUZ12+; medium, single-hit NF1− SUZ12+;
dark, double-hit NF1− SUZ12−), as in Figure 1. Every analysis uses the 16,850
genes that the new screen and DepMap 24Q2 share after alignment; the two
datasets have 17,107 genes in common, and we drop the 257 that the new data
leave entirely unmeasured.

**(A)** Ridgelines show the distribution of aligned Chronos gene-effect scores
for each of the eight screened lines, drawn over the mean ± 1 SD envelope of
all 958 DepMap 24Q2 lines (grey, repeated behind every row; the top row shows
the reference envelope alone). Every curve uses one common kernel bandwidth, so
differences between rows reflect the data rather than the smoothing. Dotted
reference lines mark the canonical non-essential (0) and essential (−1) gene
effects. Each line reproduces the expected unimodal distribution centred near 0
with a left tail of essential genes, and none departs appreciably from the
DepMap envelope.

**(B)** We project the eight new lines (filled circles) into the principal
component space that the 958 DepMap lines define. Fitting the PCA on the DepMap
matrix alone keeps the new lines from influencing the axes that judge them.
Small grey points mark DepMap lines of other lineages (n = 955); yellow
diamonds mark all five MPNST lines in DepMap 24Q2 (n = 5, italic labels). The
dashed segment joins the two independent screens of S462 — one in DepMap, one
in this study — and so sets the scale of replicate-screen displacement in this
space. The new lines fall inside the DepMap point cloud rather than forming a
separate cluster. Axis labels give the proportion of total variance each
component captures (PC1, 4.1%; PC2, 2.5%).

**(C)** We quantify pairwise profile similarity as the Pearson correlation over
the 2,000 most variable genes, after z-scoring each gene to its DepMap mean and
SD. The z-scoring matters: common essential genes dominate raw profiles and
correlate any two lines at r ≈ 0.85 whatever their lineage. Boxes give the
median and interquartile range, whiskers extend to 1.5× IQR, and the overlaid
points are a random subsample of up to 350 pairs per group (text below each
group reports the full pair count). The dashed line marks the median of random
DepMap pairs. Comparisons involving the new lines (purple) sit slightly above
that baseline — median r = 0.087 against DepMap MPNST lines and r = 0.011
against other DepMap lineages, versus r = −0.005 for random DepMap pairs — but
a permutation test that reassigns the MPNST label to five random DepMap lines
(20,000 permutations) does not reach significance at α = 0.05: the new lines
rank MPNST lines at a mean percentile proximity of 0.317, where 0.5 is chance
(p = 0.07). The resemblance to DepMap's MPNST lines is therefore directional,
and this test does not establish it.

**(D)** Every screen recovers the universal positive control, separating
DepMap-derived common essential genes (n = 1,002; gene effect < −0.5 in ≥ 90%
of DepMap lines) from non-essential genes (n = 5,411; |mean| < 0.05 and
SD < 0.15 across DepMap lines). Boxes follow (C), with up to 160 subsampled
genes per set overlaid; the dashed line marks the −0.5 essentiality cut-off.
The leftmost column summarizes 30 randomly chosen DepMap lines as a reference,
the eight screened lines follow, and the x-axis labels take each line's cell
type colour. Values above each column give the Mann-Whitney AUC — the
probability that a randomly chosen non-essential gene scores above a randomly
chosen common essential gene, where 1.0 is perfect separation and 0.5 is noise.
All eight lines separate the two sets nearly completely (AUC 0.956–0.998)
against a DepMap median of 0.9996 (range 0.979–1.000, n = 100 lines).

**(E)** Aligned Chronos gene effects for two sets of context-specific
dependencies that the NF1/MPNST system predicts, shown per line beside the
DepMap mean. Each axis validates itself — its genes must agree with one another
— so the panel does not rest on external mutation calls. *TP53 axis*: a line in
which TP53 knockout confers an advantage (positive effect) should be a line in
which knocking out its negative regulator MDM2 hurts. *RAS/MAPK axis*: NF1
encodes a RAS-GAP, so NF1-null lines should lean harder on RAS effectors
(SHOC2, SOS1, PTPN11) than NF1 wild-type lines do. Column headers carry each
line's name on a band coloured by cell type and shaded by mutation burden, with
the genotype beneath, and the column spacing groups lines by cell type. Fill
colour encodes the gene effect (blue, stronger dependency; yellow, growth
advantage on knockout), and each cell prints its value.

**(F)** The six strongest dependencies in each line, ranked by aligned Chronos
gene effect. We exclude genes that are a dependency in ≥ 50% of DepMap lines
before ranking, leaving 15,328 genes; without that filter the same pan-essential
ribosomal and translational genes fill every facet and the panel says nothing
line-specific. The x axis shows the measured gene effect — we neither scale it
nor compare it against DepMap. Facet strips name the cell line and its genotype
and follow the colours in (E). Bold type marks genes that appear in more than
one line's top six, with the number of sharing lines in parentheses; MBTPS2 and
PPP6C each recur in 4 lines, and DOHH, ENO1 and HMGB1 each recur in 3.
Recurrence crosses both cell-type and genotype boundaries — immortalized
peripheral nerve and tumour-derived lines share PPP6C across all three mutation
states — whereas the strongest tumour-derived dependencies, such as RELA, MEN1,
FOSL1 and JUN in STS-26T, belong to single lines.

Abbreviations: iPN, immortalized peripheral nerve; iHSC, immortalized human
Schwann cell; MPNST, malignant peripheral nerve sheath tumour; AUC, area under
the receiver operating characteristic curve; IQR, interquartile range; PC,
principal component; SD, standard deviation.

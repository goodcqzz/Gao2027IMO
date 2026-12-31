# Figure 3 — Population-scale characterization of the CCRP (A–F)

Code and source data for Figure 3.

- **A–C** (variant-type composition, MAF spectrum, chromosome distribution):
  `code/Figure3_panels.R`.
- **D–F** (breed tree, PCA, ADMIXTURE): `code/Figure3_pop.R`. The tree in panel D
  was rendered in iTOL (web version) from `source_data/pop/breed_NJ_tree.nwk` with
  the colour dataset `source_data/pop/tree_anno_iTOL.txt`; `Figure3_pop.R` also draws
  the same tree with ggtree.
- `code/Figure3_combined.R` runs both panel scripts and assembles the composite.

## Contents

```
Figure3/
├── code/
│   ├── 00_common.R            paths, palettes (variant types + population groups), save helper
│   ├── Figure3_panels.R       A–C
│   ├── Figure3_pop.R          D–F (+ ADMIXTURE CV-error curve, K = 1–25)
│   ├── Figure3_combined.R     composite A–F -> figure/Figure3_combined.*
│   └── admixture.sh           PLINK -> ADMIXTURE --cv K = 1…N (produces the .Q files)
├── source_data/
│   ├── Final_SV_stats.xlsx         SV 43,384 / INDEL 1,366,863 / SNP 16,035,764   [A]
│   ├── SV_maf_bins.tsv, Indel_maf_bins.tsv, SNP_maf_bins.tsv                     [B]
│   ├── Final_Chr_variant.xlsx      per-chromosome SNP / INDEL counts (1–39, W, Z) [C]
│   ├── SV_chr_counts.tsv           per-chromosome counts of the 43,384-SV set     [C]
│   └── pop/
│       ├── breed_NJ_tree.nwk       78-breed neighbour-joining tree (Newick)       [D]
│       ├── tree_anno_iTOL.txt      iTOL TREE_COLORS dataset (breed → colour → group) [D]
│       ├── breed_Dm.genedist.txt   78 × 78 breed genetic distances (input of the NJ tree)
│       ├── 2063_pop_info.xlsx      breed metadata: code, name, n, lat/long, group
│       ├── 2063_pca.eigenvec       2,063 samples × 20 PCs (cols: ID, 3-group, 9-group, PC1..PC20) [E]
│       ├── 2063_pca.eigenval       20 eigenvalues                                 [E]
│       ├── pop.sort.tsv            sample → group (2,063 rows, ADMIXTURE .fam order) [F]
│       ├── Q/…LD.{2..6}.Q          ADMIXTURE Q matrices, K = 2–6                  [F]
│       └── ADMIXTURE_CVerror.txt   CV error, K = 1–25 (Figure S6)
└── figure/   Fig3A–F single panels (.pdf/.png), Fig3F_CVerror.*, Figure3_combined.*,
              Figure3.Pub.jpg/.pdf
```

## Panel ↔ code ↔ data

| Panel | Content | Code | Source data |
|---|---|---|---|
| **A** | Variant types in the CCRP — Nightingale (rose) chart, sector radius = log10(count): SNP 91.92 %, INDEL 7.83 %, SV 0.25 % | `p3A` | `Final_SV_stats.xlsx` |
| **B** | Percentage of each variant type across ten MAF bins (0–0.05 … 0.45–0.5) | `p3B` | `SV/Indel/SNP_maf_bins.tsv` |
| **C** | Count per chromosome (log10 scale) for INDEL, SNP and SV (chromosomes 1–39, W, Z); SNP and INDEL from `Final_Chr_variant.xlsx`, SV counts of the 43,384-SV set from `SV_chr_counts.tsv` | `p3C` | `Final_Chr_variant.xlsx`, `SV_chr_counts.tsv` |
| **D** | Circular neighbour-joining tree of the 78 breeds; branches and outer breed ring coloured by group (Native, Com_Bro, Com_Fan, Com_Dual, Com_lay, Wild) | iTOL (figure); `pD` — ggtree drawing, `figure/Fig3D_breed_tree.*` | `pop/breed_NJ_tree.nwk`, `pop/tree_anno_iTOL.txt`, `pop/2063_pop_info.xlsx` |
| **E** | PCA of the 2,063 samples (PC1 16.59 %, PC2 10.57 %), nine groups | `pE` | `pop/2063_pca.eigenvec`, `pop/2063_pca.eigenval` |
| **F** | ADMIXTURE ancestry proportions, K = 2–6; samples ordered Wild → Native → Com_lay → Com_Fan → Com_Dual → Com_Bro, breed boundaries dotted | `pF` | `pop/Q/*.Q`, `pop/pop.sort.tsv` |

## Checks built into the scripts

- Counts: SV 43,384; INDEL 1,366,863; SNP 16,035,764; MAF-bin totals equal the type
  totals; first MAF bin (0–0.05): SNP 25.5 %, INDEL 32.1 %, SV 20.7 %; the SV
  per-chromosome counts sum to 43,384.
- Tree: 78 tips, identical to the 78 breed codes of `2063_pop_info.xlsx`.
- PCA variance from `2063_pca.eigenval`: PC1 16.59 %, PC2 10.57 %.
- `pop.sort.tsv`: Com_Bro 153, Com_Dual 214, Com_Fancy 43, Com_lay 100, Native 1,477,
  Wild 76 = 2,063; every Q row sums to 1.

## Reproduce

```bash
Rscript code/Figure3_combined.R      # runs both panel scripts (~40 s) and writes
                                     # figure/Figure3_combined.pdf/.png + all panels
```

Requires R ≥ 4.4 with `ggplot2`, `dplyr`, `tidyr`, `scales`, `readxl`, `ggrepel`,
`patchwork` (A–C, E, composite), `ape`, `ggtree`, `treeio`, `colorspace` (D), and
`ggsci` for the CV-error curve. All paths are resolved relative to the scripts.

## Notes on panel D

- The Newick tree is unrooted (trifurcating root); it is drawn rooted on the wild
  outgroup (RJF, GJF, GYJF, CJF).
- A node takes a group colour when all its descendant tips belong to that group
  (iTOL "range" rule); branches use the colours of `tree_anno_iTOL.txt`, the outer
  ring the same colours blended 60 % over white.
- The ggtree drawing is a cladogram (branch lengths ignored) and is oriented with
  the Wild block at ~10:30 o'clock and the commercial clades down the left side.

## Upstream step

`code/admixture.sh <panel.vcf.gz> <maxK>` produced the Q matrices: PLINK `--make-bed`
on the LD-pruned autosomal panel, then ADMIXTURE `--cv` for K = 1…maxK (5 in
parallel), writing `<K>.Q`, `.P`, `pop.sort` (sample → group, from the `.fam`) and
`CVerror.txt`. Panels E and F start from these outputs; re-running it needs the
genotype panel (data release).

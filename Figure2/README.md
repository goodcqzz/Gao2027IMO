# Figure 2 — Chicken SV atlas (panels A–D)

Source data and plotting code for Figure 2. All four panels are produced by
`code/Figure2_panels.R` from the tables in `source_data/`.

## Contents

```
Figure2/
├── code/
│   ├── 00_common.R          paths, palettes, theme, save helper
│   └── Figure2_panels.R     panels A–D + composite
├── source_data/
│   ├── 2063.sv.all.SV.length.tsv   43,384 SVs x (Type, Length)   [A, B, C]
│   ├── Final.SV.plot.xlsx          counts by type (DEL 25,198 / DIV 151 / INS 18,035) [A]
│   └── SV_annotation.variant_level.tsv  variant-level annotation, one count per SV (n = 43,384) [D]
└── figure/                  Fig2A–D .pdf/.png, Figure2_combined.pdf/.png, Figure2.Pub.jpg/.pdf
```

## Panel ↔ code ↔ data

| Panel | Content | Built in `Figure2_panels.R` | Source data |
|---|---|---|---|
| **A** | Count and average length of SVs by type (left: count; right: mean length) | `pA1`, `pA2` | `2063.sv.all.SV.length.tsv`; counts identical to `Final.SV.plot.xlsx` (checked by `stopifnot`) |
| **B** | Proportion of SVs across seven length categories (50–100 … >10,000 bp) | `pB` | `2063.sv.all.SV.length.tsv` |
| **C** | Cumulative percentage curves of SV length by type (DEL / INS / DIV), log10 x-axis | `pC` | `2063.sv.all.SV.length.tsv` |
| **D** | Genomic annotation of SVs — variant level, one count per SV by most severe effect (Intron, Upstream, Intergenic, Downstream, Exon/UTR, Splice) | `pD` | `SV_annotation.variant_level.tsv` |

## Key numbers

- Counts: DEL 25,198; INS 18,035; DIV 151 (DEL 58.1%, INS 41.6%, DIV 0.3%).
- Mean length: DEL 464.2 bp, INS 480.0 bp, DIV 1,035.7 bp.
- Annotation (n = 43,384 SVs, most severe effect): Intron 41.2%, Upstream 21.1%,
  Intergenic 19.1%, Downstream 11.2%, Exon/UTR 6.9%, Splice 0.5%.

## Reproduce

```bash
Rscript code/Figure2_panels.R      # ~10 s
```

Requires R ≥ 4.4 with `ggplot2`, `dplyr`, `tidyr`, `scales`, `readxl`, `patchwork`,
`ggrepel`. Paths are resolved relative to the script, so it can be run from any
directory. The composite `figure/Figure2_combined.*` has the layout of the figure
(A top-left, B top-right, C bottom-left, D bottom-right; 300–400 dpi).

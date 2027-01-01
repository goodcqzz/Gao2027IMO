# Figure 4 — Imputation benchmark (lcWGS and 40K SNP chip)

Code and source data for Figure 4 (panels A–K).

All eleven panels are produced by **one script**, `code/09_combined_figure.R`,
which reads the plotting-ready tables in `derived/` plus two small per-sample
tables in `source_data/`. The per-site benchmark tables from which `derived/` is
built are described in [`raw/README.md`](raw/README.md).

---

## 1. Folder contents

```
Figure4/
├── code/
│   ├── 00_theme.R              shared theme, palettes, save_main()/save_panel()
│   ├── 09_combined_figure.R    ★ assembles panels A–K -> figure/Fig4_benchmark_combined.*,
│   │                             figure/Figure4.Pub.{pdf,png,jpg}
│   ├── 01_prepare_data.R       lcWGS per-sample/per-site tables -> derived/panel_*.tsv
│   ├── 06_chip_prepare.py      chip tables -> derived/chip_*.tsv
│   ├── 14_genome_E_F.py        genome-wide DR2 bins + threshold fold -> derived/genome_*.tsv
│   └── 10_supp_lcwgs_maf.R     supplementary MAF spectrum of lcWGS vs chip (Figure S2)
├── source_data/
│   ├── per_sample/             chr5_v8.8.{all,sv,indel,snp}.per_sample.tsv,
│   │                           chip_DR0.9_v8.7.per_sample.tsv
│   └── summaries/              chr5_v8.8.maf_summary.tsv, chr5_v8.8.retention_summary.tsv,
│                               chr5_v8.7.maf_summary.tsv
├── derived/                    plotting-ready tables (panel_*.tsv, chip_*.tsv, genome_*.tsv)
├── tables/                     summary tables (Table_benchmark_summary.xlsx, Table_chip_summary.xlsx,
│                               Table_S3_metric_distributions.xlsx/tsv, Table_genome_thresholds.tsv, …)
├── figure/                     Fig4_benchmark_combined.{pdf,png}, figure/panels/Combined_*.{pdf,png},
│                               Figure4.Pub.{pdf,png,jpg} (the figure)
└── raw/                        README describing the per-site benchmark tables
```

---

## 2. Panel ↔ code ↔ data

| Panel | Plotted quantity | Code in `code/09_combined_figure.R` | Input used |
|---|---|---|---|
| **A** | lcWGS: cumulative mean accuracy of the 201 F2 samples ranked by GC (3 variant classes × 3 metrics) | `pA` | `derived/panel_A_curves.tsv` ← `01_prepare_data.R` |
| **B** | lcWGS: per-sample GC / NRC / dosage R² boxplots (3 classes) | `pB` | `derived/panel_B_samples.tsv` ← `01_prepare_data.R` |
| **C** | lcWGS: per-site accuracy-bin composition, 9 × 100% stacked bars (4 bins) | `pC` | `derived/panel_C_bins.tsv` ← `01_prepare_data.R` |
| **D** | lcWGS: per-sample heatmap GC / NRC / dosage R² (raw values, sorted by GC) | `pD` | `source_data/per_sample/chr5_v8.8.per_sample.tsv` |
| **E** | Genome-wide Beagle DR² distribution, 10 bins (16,786,141 imputed sites) | `pE` | `derived/genome_dr2_hist.tsv` ← `14_genome_E_F.py` |
| **F** | Beagle DR² cut-offs: chr5-truth accuracy bars (GC/NRC/dosage R²) + genome-wide fold (÷ 39,133 chip sites) | `pF` | `derived/genome_thresholds.tsv` ← `14_genome_E_F.py` |
| **G** | chip (DR² ≥ 0.90): cumulative mean accuracy of 201 samples (3 classes × 3 metrics) | `pG` | `derived/chip_per_sample.tsv` ← `06_chip_prepare.py` |
| **H** | chip: per-sample boxplots (3 classes) | `pH` | `derived/chip_per_sample.tsv` |
| **I** | chip: per-site accuracy-bin composition, 9 × 100% stacked bars | `pI` | `derived/chip_site_bins.tsv` ← `06_chip_prepare.py` |
| **J** | chip: per-sample heatmap GC / NRC / dosage R² (sorted by GC) | `pJ` | `source_data/per_sample/chip_DR0.9_v8.7.per_sample.tsv` |
| **K** | lcWGS (v8.8) vs chip (v8.7, DR² ≥ 0.90): 3 classes × 3 metrics | `pK` | `derived/chip_platform_comparison.tsv` ← `06_chip_prepare.py` |

Output files (written by `save_main()` / `save_panel()`):

- `figure/Figure4.Pub.pdf`, `.png` and `.jpg` — the figure, 210 × 204 mm, 500 dpi.
- `figure/Fig4_benchmark_combined.pdf` and `.png` — the same layout at 210 × 210 mm, 500 dpi.
- `figure/panels/Combined_{A..K}_*.{pdf,png}` — the single panels.

---

## 3. Definitions

| Item | Definition |
|---|---|
| lcWGS | benchmark set **v8.8**; 201 F2 validation samples; truth-overlap on chromosome 5 |
| chip | **v8.7**, Beagle v5.2 DR² ≥ 0.90 filter; same 201 samples |
| chr5 benchmark | 1,079,261 imputed sites; 2,303 original chip sites on chr5 (per-site panels C/F/I/K only) |
| E / F genome-wide set | 16,786,141 imputed sites; fold denominator = 39,133 original 40K chip sites |
| GC | genotype concordance |
| NRC | non-reference genotype concordance |
| Dosage R² (B–D, F–K; labelled `R²` in the figure) | squared Pearson correlation between imputed and true allele dosages (observed accuracy; **not** Beagle DR²) |
| Beagle DR² (E, F x-axis) | Beagle v5.2 filter statistic |
| Per-sample vs per-site | A, B, D, G, H, J = per-sample; C, F, I, K = per-site |

At DR² ≥ 0.90 the genome-wide set retains 1,250,656 sites (32.0×), of which
86,816 chr5 truth-overlap sites were benchmarked (79,564 SNP / 7,174 INDEL / 78 SV).

---

## 4. Reproduce

Requirements: R ≥ 4.4 (`ggplot2`, `patchwork`, `data.table`, `dplyr`, `tidyr`,
`scales`, `ggrepel`, `ggh4x`, `ggnewscale`, `ragg`, `systemfonts`) and Python ≥ 3.9
(`pandas`, `numpy`) for the data-preparation scripts.

From the `Figure4/` directory:

```bash
# main figure A–K (about 20 s)
# -> figure/Fig4_benchmark_combined.{pdf,png}
# -> figure/Figure4.Pub.{pdf,png,jpg}
# -> figure/panels/Combined_*.{pdf,png}
Rscript code/09_combined_figure.R

# supplementary Figure S2 (lcWGS vs chip MAF spectrum)
Rscript code/10_supp_lcwgs_maf.R
```

To build `derived/` from the per-site benchmark tables (in `raw/`, see
`raw/README.md`):

```bash
Rscript code/01_prepare_data.R     # reads raw/chr5_v8.8.*.per_site.tsv
python  code/06_chip_prepare.py    # reads raw/chip/All_DR2_type.tsv + chip_DR*_v8.7.*.tsv
python  code/14_genome_E_F.py      # reads raw/chip/All_DR2_type.tsv + chip_DR*_v8.7.retention_summary.tsv
```

All scripts resolve their paths relative to their own location (`00_theme.R`
defines `FIG_DIR`, `SRC_DIR`, `DATD`, `OUTD`, `TABD`, `RAW_DIR`), so they can be
run from any working directory.

### Colour palette

- **Metrics:** GC `#0072B2` (blue), NRC `#E69F00` (amber), dosage R² `#CC79A7`
  (magenta); the figure uses the short label `R²`.
- **Variant class** (side bars of C / I): SNP `#1B7837`, INDEL `#D95F02`, SV `#7570B3`.
- **Site-quality bins** (C / I): `<0.5` `#B2182B`, `0.5-0.7` `#EF8A62`,
  `0.7-0.9` `#67A9CF`, `0.9-1` `#2166AC`.
- **Heatmaps D / J:** yellow–green–blue ramp (`HEAT_COL`).
- **E:** red → yellow → green ramp from low to high DR² (`colors_dr2`).
  **F:** bars in the metric colours; the 0.90 cut-off band is neutral grey.
- **K:** LcWGS `#4393C3`, Chip `#D6604D`.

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
│   ├── 16_chr5_E_F.py          chr5 DR2 bins + threshold fold -> derived/chr5_*.tsv
│   └── 10_supp_lcwgs_maf.R     supplementary MAF spectrum of lcWGS vs chip (Figure S2)
├── source_data/
│   ├── per_sample/             chr5.per_sample.tsv, chr5.{sv,indel,snp}.per_sample.tsv,
│   │                           chip_DR0.9.per_sample.tsv
│   └── summaries/              chr5.maf_summary.tsv, chr5.retention_summary.tsv,
│                               chr5.maf_summary_6bins.tsv (same lcWGS summary in the six
│                               0.05-wide MAF bins of the chip, used for Figure S2)
├── derived/                    plotting-ready tables (panel_*.tsv, chip_*.tsv, chr5_*.tsv)
├── tables/                     summary tables (Table_benchmark_summary.xlsx, Table_chip_summary.xlsx,
│                               Table_S3_metric_distributions.xlsx/tsv, Table_chr5_thresholds.tsv, …)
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
| **D** | lcWGS: per-sample heatmap GC / NRC / dosage R² (raw values, sorted by GC) | `pD` | `source_data/per_sample/chr5.per_sample.tsv` |
| **E** | Beagle DR² distribution of the 1,079,261 chr5 imputed sites, 10 bins | `pE` | `derived/chr5_dr2_hist.tsv` ← `16_chr5_E_F.py` |
| **F** | Beagle DR² cut-offs: accuracy bars on the chr5 truth-overlap sites (GC / NRC / dosage R²) + fold = retained chr5 sites ÷ the 2,322 chr5 chip sites | `pF` | `derived/chr5_thresholds.tsv` ← `16_chr5_E_F.py` |
| **G** | chip (DR² ≥ 0.90): cumulative mean accuracy of 201 samples (3 classes × 3 metrics) | `pG` | `derived/chip_per_sample.tsv` ← `06_chip_prepare.py` |
| **H** | chip: per-sample boxplots (3 classes) | `pH` | `derived/chip_per_sample.tsv` |
| **I** | chip: per-site accuracy-bin composition, 9 × 100% stacked bars | `pI` | `derived/chip_site_bins.tsv` ← `06_chip_prepare.py` |
| **J** | chip: per-sample heatmap GC / NRC / dosage R² (sorted by GC) | `pJ` | `source_data/per_sample/chip_DR0.9.per_sample.tsv` |
| **K** | lcWGS vs chip (DR² ≥ 0.90): 3 classes × 3 metrics | `pK` | `derived/chip_platform_comparison.tsv` ← `06_chip_prepare.py` |

Output files (written by `save_main()` / `save_panel()`):

- `figure/Figure4.Pub.pdf`, `.png` and `.jpg` — the figure, 210 × 204 mm, 500 dpi.
- `figure/Fig4_benchmark_combined.pdf` and `.png` — the same layout at 210 × 210 mm, 500 dpi.
- `figure/panels/Combined_{A..K}_*.{pdf,png}` — the single panels.

---

## 3. Definitions

| Item | Definition |
|---|---|
| lcWGS | 1× low-coverage WGS imputation benchmark; 201 F2 validation samples; truth-overlap on chromosome 5 |
| chip | SNP-chip imputation benchmark, Beagle v5.2 DR² ≥ 0.90 filter; same 201 samples |
| chr5 benchmark | 1,079,261 imputed sites; 2,322 Shennong 1 40K chip sites on chr5 (G7b coordinates) — per-site panels C, E, F, I, K; fold denominator in F |
| GC | genotype concordance |
| NRC | non-reference genotype concordance |
| Dosage R² (B–D, F–K; labelled `R²` in the figure) | squared Pearson correlation between imputed and true allele dosages (observed accuracy; **not** Beagle DR²) |
| Beagle DR² (E, F x-axis) | Beagle v5.2 filter statistic |
| Per-sample vs per-site | A, B, D, G, H, J = per-sample; C, F, I, K = per-site |

At DR² ≥ 0.90 the chr5 set retains 88,375 sites (38.1×), of which 86,816 chr5
truth-overlap sites were benchmarked (79,564 SNP / 7,174 INDEL / 78 SV).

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
Rscript code/01_prepare_data.R     # reads raw/chr5.*.per_site.tsv
python  code/06_chip_prepare.py    # reads raw/chip/All_DR2_type.tsv + chip_DR*.*.tsv
python  code/16_chr5_E_F.py        # reads raw/chip/All_DR2_type.tsv + chip_DR*.retention_summary.tsv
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

# Figure 5 — GWAS evaluation on the chromosome 1 growth locus (A–D)

Source data and plotting code for Figure 5 (shank circumference at 12 weeks,
SC12, in the F2 population).

## Contents

```
Figure5/
├── code/
│   ├── CMplot.gwas.v2.R                ★ 5A  rectangular Manhattan + Q-Q plot (CMplot)
│   ├── Fig5B_gwas_zoom.R               ★ 5B  GWAS zoom + LD (ggplot2)
│   ├── Fig5C_violin_black_correlation.R ★ 5C  genotype–phenotype association panels
│   ├── Fig5D_hap.sh                    ★ 5D  wrapper for the haplotype heatmap
│   └── vcf2heatmap_hap_click.py        ★ 5D  haplotype/heatmap renderer (scikit-allel)
├── source_data/
│   ├── raw-chip-gwas.txt               40K chip before imputation, 36,707 SNPs   [5A]
│   ├── chr169_172.sv_snp.tsv           GWAS table chr1:169.3–172 Mb, 65,731 rows [5B]
│   ├── chr169_172.sv_snp.ld.tsv        LD table, lead SNP as anchor, 79,722 rows  [5B]
│   ├── fig5C_data.tsv                  201 F2 birds: genotypes + SC12           [5C]
│   ├── hap.vcf.gz                      phased VCF, 201 samples, 686 variants    [5D]
│   ├── region2.tsv, group3.txt, groupcolor2.txt                           [5D]
└── figure/
    ├── Fig5A_*_Rect_Manhtn.pdf         Manhattan plots of the four genotype resources (5A)
    ├── Rect_Manhtn.p12.*, QQplot.p12qq.*  Manhattan + Q-Q of the chip-before-imputation table (5A)
    ├── Fig5B_gwas_zoom.pdf, Fig5B_ld.pdf, Fig5B_combined.*                   (5B)
    ├── Fig5C_SC12_violin_black.* (+ _stats.tsv)                              (5C)
    ├── Fig5D_hap_Hap10_3.pdf/.png, Fig5D_hap_Hap10_4.pdf/.png                (5D)
    └── Figure5.Pub.jpg / .pdf           the figure
```

## Panel ↔ code ↔ data

| Panel | Content | Code | Inputs | Outputs |
|---|---|---|---|---|
| **A** | Manhattan plot (SC12) on four genotype resources: WGS (10× truth), 40K chip before imputation, lcWGS-imputed, 40K chip after imputation; chr1:169.3–170.6 Mb highlighted, genes labelled (ATP7B, NEK3, CKAP2, DCLK1, FOXO1) | `code/CMplot.gwas.v2.R <table> <P_threshold> <tag> [out_dir]` | `source_data/raw-chip-gwas.txt` (`Chr_bp, Chr, bp, p`); the WGS / lcWGS / chip-imputed GWAS tables (10⁷–10⁸ variants) are in the data release | `figure/Fig5A_{WGS,lcWGS,chip40k_before_imputation,chip40k_after_imputation}_Rect_Manhtn.pdf`; `Rect_Manhtn.<tag>.pdf`, `QQplot.<tag>qq.pdf` |
| **B** | top: GWAS zoom chr1:170,499,237–170,699,237 (colour and size = −log10 *P*, shape = SNP/INDEL/SV; INS_213 and Lead_SNP labelled); bottom: LD *R*² of the lead SNP against all variants in the window | `code/Fig5B_gwas_zoom.R` | `chr169_172.sv_snp.tsv` (ID, CHR, POS, P, Type); `chr169_172.sv_snp.ld.tsv` (anchor BP_A = 170,599,237) | `figure/Fig5B_*` |
| **C** | Violin plots of log10(SC12) by genotype dosage (0/1/2) for INS_213 and Lead_SNP; one-way ANOVA *P*, regression line with *r* and *R*², pairwise Welch *t*-test brackets | `code/Fig5C_violin_black_correlation.R <data.tsv> <out_dir> SC12` | `fig5C_data.tsv` (`ID, INS_213, Lead_SNP, Tag_SNP, SC12`) | `figure/Fig5C_SC12_violin_black.pdf/.png/_stats.tsv` |
| **D** | Haplotype heatmaps ±3 kb around INS_213 (`Hap10_4`, chr1:170,551,568–170,557,568) and the lead SNP (`Hap10_3`, chr1:170,596,237–170,602,237); 100 birds (50 H / 50 L), MAF ≥ 0.01 | `bash code/Fig5D_hap.sh <vcf.gz> <regions> <groups> <colours> figure` | `hap.vcf.gz`, `region2.tsv`, `group3.txt`, `groupcolor2.txt` | `figure/Fig5D_hap_Hap10_{3,4}.pdf` (+ `.png`) |

## Key statistics

| Variant | n (0/1/2) | ANOVA *P* | Pearson *r* | *R*², unadjusted regression (95% CI) | *P* (GWAS, LOCO mixed model, n = 187) | PVE in the LOCO mixed model (95% CI) | LD *R*² with lead SNP |
|---|---|---|---|---|---|---|---|
| INS_213 (chr1:170,554,568 INS, 213 bp) | 129 / 47 / 12 | 7.72 × 10⁻⁶ | 0.346 | 0.119 (0.044–0.221) | 1.83 × 10⁻⁶ | 11.4% (4.0–22.8%) | 0.529 |
| Lead_SNP (chr1:170,599,237) | 89 / 87 / 12 | 9.38 × 10⁻⁶ | 0.307 | 0.095 (0.025–0.193) | 4.84 × 10⁻⁸ | 20.5% (8.4–38.0%) | 1 |

*R*² is the coefficient of determination of the least-squares regression of SC12
(untransformed) on genotype dosage without covariates (n = 188); its 95% CI is the
percentile bootstrap (10,000 resamples of birds). The difference between the two
variants is 2.5 percentage points (95% CI −3.0 to 8.1). PVE in the mixed model is
2β²f(1−f)/V_P computed from the GCTA `--mlma-loco` output of chromosome 1 left out
(V(G) = 0.04009, V(e) = 0.01190); 95% CI from the Wald interval of β. Because both
variants were selected in this population, the R² and PVE estimates are in-sample
and are expected to be biased upwards.

## Reproduce

```bash
# from figures/Figure5
Rscript code/CMplot.gwas.v2.R source_data/raw-chip-gwas.txt 1e-5 p12 figure
Rscript code/Fig5B_gwas_zoom.R
Rscript code/Fig5C_violin_black_correlation.R source_data/fig5C_data.tsv figure SC12
bash   code/Fig5D_hap.sh source_data/hap.vcf.gz source_data/region2.tsv \
       source_data/group3.txt source_data/groupcolor2.txt figure
```

- 5A requires `CMplot`; 5B requires `ggplot2`, `patchwork`, `scales`, `ggrepel`, `dplyr`;
  5C requires `ggplot2`, `patchwork`, `ragg` (Arial or a metric-compatible font).
- 5D requires Python ≥ 3.9 with `scikit-allel`, `click`, `seaborn`, `pandas`,
  `numpy`, `matplotlib`. Pass the interpreter as the 6th argument of the wrapper if
  it is not `python`.

## Data notes

- **5A.** `figure/Fig5A_*.pdf` are the Manhattan plots of the four genotype
  resources; the chip-before-imputation track is regenerated from
  `source_data/raw-chip-gwas.txt`, the other three need the full GWAS tables
  (data release). The GWAS model is the GCTA mixed linear model (GRM + sex + batch +
  PC1–PC2 as covariates; MAF > 0.01, missing < 0.05). The WGS track comes from an
  earlier run of this model; its *P* values differ from the 5B table only in the
  third significant digit.
- **5B.** *P* values come from the GCTA `--mlma-loco` run on the WGS truth set
  including SVs (15,830,011 variants, 201 birds, 187 with complete covariates);
  `chr169_172.sv_snp.tsv` was regenerated from this run on 2027-01-01. The 213-bp
  insertion is `1_170554568_INS_2834854` (*P* = 1.83 × 10⁻⁶), in LD with the lead SNP
  chr1:170,599,237 (*P* = 4.84 × 10⁻⁸) at *R*² = 0.53. The zoom panel plots
  −log10(*P*).
- **5C.** The phenotype column is **SC12** (log10 values as plotted).
- **5D.** `hap.vcf.gz` holds 201 samples; `group3.txt` selects 100 (50 H, 50 L), so
  each block shows 200 haplotypes. In the figure `Hap10_4` (INS_213) is the upper
  block and `Hap10_3` (lead SNP) the lower one.

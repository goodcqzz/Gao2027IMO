# raw/ — per-site benchmark tables

`01_prepare_data.R`, `06_chip_prepare.py` and `16_chr5_E_F.py` read the per-site
benchmark tables listed below and write the plotting tables in `../derived/`.
Each table is 20–400 MB and is provided in the data release (figshare,
<https://doi.org/10.6084/m9.figshare.35275294>); the scripts read them from this
folder under the names below. All paths are resolved relative to `Figure4/`.

```
raw/
├── chr5.sv.per_site.tsv                # lcWGS, chr5 truth-overlap, SV
├── chr5.indel.per_site.tsv             # lcWGS, chr5 truth-overlap, INDEL
├── chr5.snp.per_site.tsv               # lcWGS, chr5 truth-overlap, SNP
└── chip/
    ├── All_DR2_type.tsv                # CHROM, POS, Beagle DR², MAF bin (genome-wide, 16,786,141 sites)
    ├── chip_DR{0.8,0.85,0.9,0.95}.{retention_summary,per_sample,per_site,maf_summary}.tsv
    └── chip_DR0.9.{snp,indel,sv}.{per_sample,per_site}.tsv
```

## Columns

chr5.*.per_site.tsv: VariantClass, GC, NRC, Dosage_R2 (plus coordinates)

All_DR2_type.tsv: no header; tab-separated CHROM  POS  Beagle_DR2  MAF_bin

chip_DR*.*: produced by the benchmark pipeline; retention_summary.tsv has
VariantClass, N_truth_unique_sites, N_benchmarked, GC, Dosage_R2, NRC

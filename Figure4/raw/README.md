# raw/ — per-site benchmark tables

`01_prepare_data.R`, `06_chip_prepare.py` and `14_genome_E_F.py` read the per-site
benchmark tables listed below and write the plotting tables in `../derived/`.
Each table is 20–400 MB and is provided in the data release (figshare,
<https://doi.org/10.6084/m9.figshare.35275294>); the scripts read them from this
folder. All paths are resolved relative to `Figure4/`.

```
raw/
├── chr5_v8.8.sv.per_site.tsv           # lcWGS v8.8, chr5 truth-overlap, SV
├── chr5_v8.8.indel.per_site.tsv        # lcWGS v8.8, chr5 truth-overlap, INDEL
├── chr5_v8.8.snp.per_site.tsv          # lcWGS v8.8, chr5 truth-overlap, SNP
└── chip/
    ├── All_DR2_type.tsv                # CHROM, POS, Beagle DR², MAF bin (genome-wide, 16,786,141 sites)
    └── chip_DR{0.8,0.85,0.9,0.95}_v8.7.{retention_summary,per_sample,per_site,maf_summary}.tsv
```

## Columns

chr5_v8.8.*.per_site.tsv: VariantClass, GC, NRC, Dosage_R2 (plus coordinates)

All_DR2_type.tsv: no header; tab-separated CHROM  POS  Beagle_DR2  MAF_bin

chip_DR*_v8.7.*: produced by the benchmark pipeline; retention_summary.tsv has
VariantClass, N_truth_unique_sites, N_benchmarked, GC, Dosage_R2, NRC

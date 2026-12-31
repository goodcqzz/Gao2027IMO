#!/usr/bin/env bash
# =============================================================================
# Fig5D_hap.sh  --  Figure 5D: haplotype heatmaps around INS_213 and Lead_SNP
#
# Wrapper around vcf2heatmap_hap_click.py (scikit-allel): phased haplotypes are
# drawn for two +/-3 kb regions, samples are grouped (H / L), haplotypes are
# sorted by frequency within group, and sites with MAF < 0.01 are dropped.
#
# Usage (from figures/Figure5):
#   bash code/Fig5D_hap.sh source_data/hap.vcf.gz source_data/region2.tsv \
#        source_data/group3.txt source_data/groupcolor2.txt figure
#
# Arguments:
#   $1  hap.vcf.gz         phased VCF (beagle output; 100 samples)
#   $2  region2.tsv        chrom:start-end <tab> region name
#                          (Hap10_4 = INS_213 +/-3 kb; Hap10_3 = Lead_SNP +/-3 kb)
#   $3  group3.txt         sample ID <tab> group (H / L)
#   $4  groupcolor2.txt    group <tab> #hex colour
#   $5  output directory   default: figure
#   $6  python interpreter default: python  (needs scikit-allel, click, seaborn,
#                          pandas, numpy, matplotlib)
#
# Outputs: <out_dir>/Fig5D_hap_<region name>.pdf
# =============================================================================
set -euo pipefail

VCF=${1:?usage: Fig5D_hap.sh <vcf.gz> <regions.tsv> <groups.txt> <group_colors.txt> [out_dir] [python]}
REGION=${2:?regions.tsv required}
GROUP=${3:?groups.txt required}
COLOR=${4:?group_colors.txt required}
OUTDIR=${5:-figure}
PY=${6:-python}
HERE=$(cd "$(dirname "$0")" && pwd)

mkdir -p "$OUTDIR"

"$PY" "$HERE/vcf2heatmap_hap_click.py" \
  --vcffile     "$VCF" \
  --regionfile  "$REGION" \
  --mafcutoff   0.01 \
  --groupfile   "$GROUP" \
  --groupcolor  "$COLOR" \
  --outprefix   "$OUTDIR/Fig5D_hap"

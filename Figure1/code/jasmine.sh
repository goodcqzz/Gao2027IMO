#!/usr/bin/env bash
# =============================================================================
# jasmine.sh — merge SV call sets with Jasmine v1.15 (the "Jasmine caller>=2"
#              step of the Figure 1 roadmap)
#
# Two modes, same parameters as described in the Methods
# (max_dist = 50, spec_len = 50, spec_reads = 1, min_support = 2):
#
#   bash jasmine.sh <file_list.txt>          per-sample merge: the three callers of
#                                            one sample (HiFi reads: Sniffles2 / cuteSV /
#                                            SVIM; assembly: Minigraph / SVIM-asm / PAV)
#                                            -> <file_list>.jasmine.ind.vcf
#                                            (--allow_intrasample lets records of the same
#                                            sample merge; min_support = 2 keeps SVs that
#                                            at least two callers support)
#   bash jasmine.sh <file_list.txt> -pop     population merge: the per-sample call sets
#                                            across samples, and the integration of the
#                                            assembly-based and HiFi-based sets
#                                            -> <file_list>.jasmine.pop.vcf
#                                            (--output_genotypes writes the genotype matrix)
#
#   <file_list.txt>: one VCF path per line (the call sets to be merged).
#   Jasmine v1 writes its output to its default out_dir (the directory of the
#   first file of the list) unless its own --out_dir is given.
#
# The calling and genotyping scripts of the same pipeline sit next to this file
# (hifi.SVcaller.sh, svim_asm.sh, minigraph.sh, pav.sh, paragraph.sh); see README.md.
# =============================================================================
set -euo pipefail

usage() {
  echo "usage: bash jasmine.sh <file_list.txt> [-pop]" >&2
  exit 1
}
[ $# -ge 1 ] && [ $# -le 2 ] || usage

list=${1:?}
mode=${2:-}
case "$mode" in
  ""|-pop) ;;
  *) echo "unknown option: $mode" >&2; usage ;;
esac
[ -f "$list" ] || { echo "file list not found: $list" >&2; exit 1; }
command -v jasmine >/dev/null 2>&1 || { echo "jasmine (v1.15) not on PATH" >&2; exit 1; }

out=${list##*/}          # output prefix = basename of the file list
out=${out%.*}

# parameters shared by both modes
params=(--ignore_strand --nonlinear_dist --allow_intrasample
        max_dist=50 spec_len=50 spec_reads=1 min_support=2)

if [ "$mode" = "-pop" ]; then
  jasmine file_list="${list}" out_file="${out}.jasmine.pop.vcf" \
    --output_genotypes "${params[@]}"
else
  jasmine file_list="${list}" out_file="${out}.jasmine.ind.vcf" "${params[@]}"
fi

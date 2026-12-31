# Figure 1 — code: SV discovery, merge and graph-based genotyping

This folder holds the SV discovery, merge and genotyping pipeline of the Figure 1 roadmap:

```
24 assemblies ─┬─► Minigraph / SVIM-asm / PAV  ──┐
               │                                  ├─► Jasmine (caller ≥ 2) ─► final SV callset ─► graph-based genotyping (Paragraph) ─► SV genotypes
16 HiFi reads ─┴─► Sniffles2 / cuteSV / SVIM  ───┘
```

Everything else drawn in Figure 1 (the CCRP panel and the ChickenSVA
knowledge-agent block) is vector artwork without code; the platform software it
depicts is a separate project and is not part of this repository.

## Scripts

| Step | Script | Input | Tools | Output |
|---|---|---|---|---|
| 1a. read-based calling | `hifi.SVcaller.sh <sample_list.txt>` | HiFi reads (FASTQ) | minimap2 (`map-hifi`), Sniffles2, cuteSV, SVIM, bcftools (QUAL ≥ 5) | `04.merge.sv/<id>.sniffles.vcf`, `<id>.cuteSV.vcf`, `<id>.q5.svim.vcf` |
| 1b. assembly-based calling | `svim_asm.sh <genome_list.txt>` | genome assemblies (FASTA) | minimap2 (`asm5`), SVIM-asm (haploid) | `svim-asm/02.results/<id>_svimasm.vcf.gz` (+ `.tbi`) |
| 1c. assembly-based calling | `minigraph.sh <genome_list.txt>` | genome assemblies (FASTA) | Minigraph, vg (convert → autoindex → snarls → deconstruct) | `minigraph/03.VCF/<id>.vg48.vcf` |
| 1d. assembly-based calling | `pav.sh` | genome assemblies (inside the container's bind mount) | Pav (Apptainer image `pav.sif`) | Pav call set |
| 2. merge | `jasmine.sh <file_list.txt> [-pop]` | VCFs of steps 1a–1d, one path per line | Jasmine v1.15 | `<file_list>.jasmine.ind.vcf` (per sample, ≥ 2 callers) or `<file_list>.jasmine.pop.vcf` (population, with genotypes) |
| 3. graph-based genotyping | `paragraph.sh <bam> <reference.fa> <out_prefix> <threads> <final_sv_set.vcf> <sample_id>` | sorted BAM + the final SV callset | Paragraph v2.4a (`idxdepth`, `multigrmpy.py`) | Paragraph genotypes for the sample |

All paths are configured in the `Configuration` block at the top of each script
(`<YOUR_DATA_DIR>`, `<YOUR_REF_DIR>`, `<YOUR_SOFTWARE_DIR>`, …).

## Order of use

```bash
# 1a. read-based calls, one HiFi library after another (list: one FASTQ name per line)
ls /path/to/fastq/*.fq > sample_list.txt
bash hifi.SVcaller.sh sample_list.txt

# 1b–1c. assembly-based calls (list: "<sample_id> <assembly.fasta>" per line)
bash svim_asm.sh genome_list.txt
bash minigraph.sh genome_list.txt
# 1d. assembly-based calls with Pav (edit PAV_SIF / BIND_DIR first)
bash pav.sh

# 2. merge — per sample: the three callers of that sample (or assembly), SVs kept
#    when at least two callers support them
printf '%s\n' 04.merge.sv/<id>.sniffles.vcf 04.merge.sv/<id>.cuteSV.vcf 04.merge.sv/<id>.q5.svim.vcf > <id>.filelist.txt
bash jasmine.sh <id>.filelist.txt                 # -> <id>.filelist.jasmine.ind.vcf
# 2. merge — population: the per-sample call sets across samples (and the
#    integration of the assembly-based and HiFi-based sets)
bash jasmine.sh samples.filelist.txt -pop         # -> samples.filelist.jasmine.pop.vcf

# 3. graph-based genotyping of the final SV set in each WGS sample
bash paragraph.sh <sample>.sort.bam reference.fa <out_prefix> 8 final_sv_set.vcf <sample_id>
```

Merge parameters (identical in both modes, as in the Methods):
`--ignore_strand --nonlinear_dist --allow_intrasample max_dist=50 spec_len=50
spec_reads=1 min_support=2`; `-pop` adds `--output_genotypes`. Jasmine v1 writes
to its default output directory (the directory of the first file in the list).

## Software

| Tool | Version | Used by |
|---|---|---|
| minimap2 | ≥ 2.24 | `hifi.SVcaller.sh`, `svim_asm.sh` |
| samtools | ≥ 1.15 | `hifi.SVcaller.sh`, `svim_asm.sh`, `paragraph.sh` |
| Sniffles2 | 2.6.1 | `hifi.SVcaller.sh` |
| cuteSV | 2.1.2 | `hifi.SVcaller.sh` |
| SVIM | 2.0.0 | `hifi.SVcaller.sh` |
| SVIM-asm | latest | `svim_asm.sh` |
| Minigraph | ≥ 0.20 | `minigraph.sh` |
| vg | ≥ 1.48 | `minigraph.sh` |
| Pav | latest (Apptainer ≥ 1.0 image) | `pav.sh` |
| bgzip / tabix (htslib) | — | `svim_asm.sh` |
| bcftools | ≥ 1.15 | `hifi.SVcaller.sh` |
| Jasmine | 1.15 | `jasmine.sh` |
| Paragraph | 2.4a | `paragraph.sh` |
| graphvcf | 1.0 | builds the graph from the final SV set (not scripted here) |

## Input formats

```
sample_list.txt   (hifi.SVcaller.sh)      genome_list.txt  (svim_asm.sh, minigraph.sh)
sample01_R1.fq.gz                          sample01    /path/to/sample01.assembly.fa
sample02_R1.fq.gz                          sample02    /path/to/sample02.assembly.fa
```

`hifi.SVcaller.sh` runs mapping and SV calling as a producer–consumer pair
(`THREAD_MAP` concurrent mappings, `THREAD_CALL` concurrent calls); `svim_asm.sh`
and `minigraph.sh` limit their parallel jobs with `MAX_CONCURRENT`.

## Files

```
code/
├── README.md            this file
├── hifi.SVcaller.sh     read-based SV calling (Sniffles2 / cuteSV / SVIM)
├── svim_asm.sh          assembly-based SV calling (SVIM-asm)
├── minigraph.sh         assembly-based SV calling (Minigraph + vg)
├── pav.sh               assembly-based SV calling (Pav)
├── jasmine.sh           ★ merge with Jasmine v1.15 (caller ≥ 2)
└── paragraph.sh         graph-based SV genotyping (Paragraph)
```

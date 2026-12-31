# Figure 1 — Technical roadmap of CCRP and ChickenSVA

Figure 1 is a schematic of the workflow behind the CCRP and the ChickenSVA agent.
The SV discovery → merge → genotyping block is implemented by the scripts in
`code/`; every other block (the CCRP panel and the ChickenSVA knowledge-agent block:
database, agents, imputation evaluation, LLM-driven MCP execution) is vector artwork
drawn in Adobe Illustrator and has no code. The ChickenSVA platform itself is a
separate project.

```
Figure1/
├── README.md
├── code/                      SV discovery → merge → genotyping
│   ├── README.md              script map, order of use, software versions, input formats
│   ├── hifi.SVcaller.sh       read-based calling:  Sniffles2 / cuteSV / SVIM on HiFi reads
│   ├── svim_asm.sh            assembly-based calling: SVIM-asm
│   ├── minigraph.sh           assembly-based calling: Minigraph + vg
│   ├── pav.sh                 assembly-based calling: Pav
│   ├── jasmine.sh             merge with Jasmine v1.15 (caller ≥ 2)
│   └── paragraph.sh           graph-based genotyping of the final SV set (Paragraph)
└── figure/
    └── Figure1.Pub.jpg / .pdf  the figure
```

The editable artwork (`Fig1-v3.ai`, Adobe Illustrator) is part of the data release
(figshare, <https://doi.org/10.6084/m9.figshare.35275294>).

## SV caller → Jasmine (caller ≥ 2) → final SV callset → graph-based

`code/README.md` describes the six scripts and the order in which they are used
(calling per sample → merge with Jasmine → Paragraph genotyping). The merge step
corresponding to the "Jasmine caller≥2" box of the figure is:

```bash
bash code/jasmine.sh sampleA.filelist.txt          # per sample: the three callers, ≥ 2 must agree
bash code/jasmine.sh samples.filelist.txt -pop     # population: across samples / both source sets
```

Both modes call Jasmine v1.15 with `max_dist = 50`, `spec_len = 50`,
`spec_reads = 1`, `min_support = 2`; see `code/README.md`.

## Roadmap block ↔ what is in this folder

| Roadmap block (Figure 1) | In this folder |
|---|---|
| 24 chromosome-level assemblies + 16 HiFi read sets → six SV callers (Minigraph, SVIM-asm, PAV, SVIM, Sniffles2, cuteSV) | `code/hifi.SVcaller.sh` (reads), `code/svim_asm.sh`, `code/minigraph.sh`, `code/pav.sh` (assemblies) |
| Jasmine caller ≥ 2 → final SV callset | `code/jasmine.sh` |
| Graph-based (graphvcf + Paragraph) → SV genotypes | `code/paragraph.sh` (genotyping); building the graph with graphvcf v1.0 is not scripted |
| CCRP: 2,063 chicken WGS, 78 breeds, 4 continents; 16.04 M SNPs / 1.37 M INDELs / 43.3 K SVs (GRCg7b); characterization | artwork; the data and statistics are the subject of Figures 2–3 |
| ChickenSVA database, database / query / imputation agents, task-orchestration agent on an LLM-driven MCP server | artwork; the platform interface is shown in Figure 6 |
| Imputation evaluation (1× lcWGS, 40K SNP chip; GLIMPSE / Beagle) | artwork; the benchmark is the subject of Figure 4 |

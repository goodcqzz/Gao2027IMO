# =============================================================================
# 06_chip_prepare.py  --  chip (Beagle v5.2) benchmark tables
# Inputs : 01.benchmark_11.16_chip/All_DR2_type.tsv  (chr5 subset: 1,079,261 sites)
#          chip_DR{0.8,0.85,0.9,0.95}_v8.7.*.tsv
# Outputs: data/chip_*.tsv
# =============================================================================
import os
import math
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.dirname(HERE)
RAW = os.path.join(FIG_DIR, "raw")          # large raw benchmark tables (see raw/README.md)
CHIP = os.path.join(RAW, "chip")            # All_DR2_type.tsv, chip_DR{0.8,0.85,0.9,0.95}_v8.7.*
DATD = os.path.join(FIG_DIR, "derived")
os.makedirs(DATD, exist_ok=True)

CHR5_CHIP_SITES = 2303      # original chip sites on chromosome 5 (chip1555.bim)
THRESHOLDS = [0.80, 0.85, 0.90, 0.95]

# ---------------------------------------------------------------------------
# 1. DR2 histogram (0.025 bins) + threshold counts, streamed
# ---------------------------------------------------------------------------
bins = np.zeros(40, dtype=np.int64)
thr_counts = {t: 0 for t in THRESHOLDS}
n_total = 0
dr2_min, dr2_max = 1.0, 0.0
with open(os.path.join(CHIP, "All_DR2_type.tsv"), encoding="utf-8", errors="replace") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 4 or parts[0] != "5":
            continue
        v = float(parts[2])
        n_total += 1
        if v < dr2_min:
            dr2_min = v
        if v > dr2_max:
            dr2_max = v
        i = int(v / 0.025)
        if i >= 40:
            i = 39
        bins[i] += 1
        for t in THRESHOLDS:
            if v >= t:
                thr_counts[t] += 1

hist = pd.DataFrame({
    "bin_start": np.arange(40) * 0.025,
    "bin_end": np.arange(1, 41) * 0.025,
    "mid": np.arange(40) * 0.025 + 0.0125,
    "n_sites": bins,
})
hist.to_csv(os.path.join(DATD, "chip_dr2_hist.tsv"), sep="\t", index=False)
print("chr5 DR2 sites", n_total, "range", dr2_min, dr2_max)
print(hist.to_string(index=False))

# ---------------------------------------------------------------------------
# 2. threshold table (fold + accuracy at each Beagle DR2 cut-off)
# ---------------------------------------------------------------------------
rows = []
for t in THRESHOLDS:
    tag = f"{t:.2f}".rstrip("0").rstrip(".")
    ret = pd.read_csv(os.path.join(CHIP, f"chip_DR{tag}_v8.7.retention_summary.tsv"), sep="\t")
    for _, r in ret.iterrows():
        rows.append({
            "VariantClass": r["VariantClass"],
            "Threshold": t,
            # the all-imputed count is global (All_DR2_type has no class column);
            # keep it only on the ALL row so class rows cannot be misread
            "Retained_all": thr_counts[t] if r["VariantClass"] == "ALL" else np.nan,
            "Fold": (thr_counts[t] / CHR5_CHIP_SITES) if r["VariantClass"] == "ALL" else np.nan,
            "Benchmarked_truth_overlap": int(r["N_benchmarked"]),
            "Pct_truth_benchmarked": 100 * r["N_benchmarked"] / r["N_truth_unique_sites"],
            "GC": r["GC"],
            "Dosage_R2": r["Dosage_R2"],
            "NRC": r["NRC"],
        })
thr = pd.DataFrame(rows)
thr.to_csv(os.path.join(DATD, "chip_thresholds.tsv"), sep="\t", index=False)
print("\nthresholds:\n", thr[thr.VariantClass == "ALL"].to_string(index=False))
print(thr[thr.VariantClass != "ALL"][["VariantClass", "Threshold", "Retained_all", "Fold",
                                      "Benchmarked_truth_overlap", "GC", "Dosage_R2", "NRC"]].to_string(index=False))

# ---------------------------------------------------------------------------
# 3. per-sample table at DR2 >= 0.9
# ---------------------------------------------------------------------------
ps = pd.concat([
    pd.read_csv(os.path.join(CHIP, f"chip_DR0.9_v8.7.{c}.per_sample.tsv"), sep="\t")
    for c in ["snp", "indel", "sv"]
], ignore_index=True)
ps["VariantClass"] = pd.Categorical(ps["VariantClass"], ["SNP", "INDEL", "SV"], ordered=True)
ps = ps.sort_values(["VariantClass", "TruthSample"])
ps.to_csv(os.path.join(DATD, "chip_per_sample.tsv"), sep="\t", index=False)
print("\nper-sample rows", len(ps), ps.groupby("VariantClass", observed=True).size().to_dict())

# ---------------------------------------------------------------------------
# 4. per-site table at DR2 >= 0.9 and four-bin composition
# ---------------------------------------------------------------------------
site = pd.concat([
    pd.read_csv(os.path.join(CHIP, f"chip_DR0.9_v8.7.{c}.per_site.tsv"), sep="\t",
                usecols=["VariantClass", "GC", "Dosage_R2", "NRC"])
    for c in ["snp", "indel", "sv"]
], ignore_index=True)
site["VariantClass"] = pd.Categorical(site["VariantClass"], ["SNP", "INDEL", "SV"], ordered=True)
site.to_csv(os.path.join(DATD, "chip_sites.tsv"), sep="\t", index=False)
print("per-site rows", len(site), site.groupby("VariantClass", observed=True).size().to_dict())

bins_lab = ["<0.5", "0.5-0.7", "0.7-0.9", "0.9-1"]
cuts = [-np.inf, 0.5, 0.7, 0.9, np.inf]
bl = []
for cl in ["SNP", "INDEL", "SV"]:
    for m in ["GC", "NRC", "Dosage_R2"]:
        x = site.loc[site.VariantClass == cl, m].dropna()
        b = pd.cut(x, cuts, labels=bins_lab, right=False)
        vc = b.value_counts().reindex(bins_lab, fill_value=0)
        for lab, n in vc.items():
            bl.append({"VariantClass": cl, "Metric": m, "Bin": lab,
                       "n": int(n), "Pct": 100 * n / len(x)})
site_bins = pd.DataFrame(bl)
site_bins.to_csv(os.path.join(DATD, "chip_site_bins.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------------------
# 5. MAF summary at DR2 >= 0.9
# ---------------------------------------------------------------------------
maf = pd.read_csv(os.path.join(CHIP, "chip_DR0.9_v8.7.maf_summary.tsv"), sep="\t")
maf.to_csv(os.path.join(DATD, "chip_maf_summary.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------------------
# 6. platform comparison at chip DR2 >= 0.9 vs lcWGS
# ---------------------------------------------------------------------------
lc = pd.read_csv(os.path.join(DATD, "table_overall.tsv"), sep="\t")
chip_all = thr[(thr.Threshold == 0.90) & (thr.VariantClass != "ALL")].set_index("VariantClass")
comp = []
for cl in ["SNP", "INDEL", "SV"]:
    l = lc[lc.VariantClass == cl].iloc[0]
    c = chip_all.loc[cl]
    for m, lcol, ccol in [("GC", "GC_site", "GC"),
                          ("NRC", "NRC_site", "NRC"),
                          ("Dosage_R2", "Dosage_R2_site", "Dosage_R2")]:
        comp.append({"VariantClass": cl, "Metric": m,
                     "lcWGS": l[lcol], "Chip_DR0.9": c[ccol],
                     "Delta_lcWGS_minus_chip": l[lcol] - c[ccol]})
comp = pd.DataFrame(comp)
comp.to_csv(os.path.join(DATD, "chip_platform_comparison.tsv"), sep="\t", index=False)
print("\nplatform comparison:\n", comp.pivot(index="VariantClass", columns="Metric",
                                             values="Delta_lcWGS_minus_chip").to_string())

print("\nwrote chip derived tables to", DATD)

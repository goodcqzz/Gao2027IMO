# =============================================================================
# 16_chr5_E_F.py  --  chr5-only DR2 distribution and threshold fold for E/F
# E: chr5 imputed sites (denominator = all chr5 imputed sites, 1,079,261)
# F: retained chr5 sites / 2,322 chr5 sites of the Shennong 1 40K chip (G7b);
#    accuracy from the chr5 truth-overlap benchmark
#    (chip_DR*_v8.7.retention_summary.tsv)
# =============================================================================
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.dirname(HERE)
CHIP = os.path.join(FIG_DIR, "raw", "chip")
DATD = os.path.join(FIG_DIR, "derived")
TABD = os.path.join(FIG_DIR, "tables")
os.makedirs(DATD, exist_ok=True)
os.makedirs(TABD, exist_ok=True)

CHR = "5"
CHR5_CHIP_SITES = 2322  # Shennong 1 40K chip sites on chr5 (G7b)
THRESHOLDS = [0.80, 0.85, 0.90, 0.95]
TAGS = {0.80: "0.8", 0.85: "0.85", 0.90: "0.9", 0.95: "0.95"}

bins = np.zeros(10, dtype=np.int64)
thr_counts = {t: 0 for t in THRESHOLDS}
n_total = 0
dr2_min, dr2_max = 1.0, 0.0
with open(os.path.join(CHIP, "All_DR2_type.tsv"), encoding="utf-8", errors="replace") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3 or parts[0].strip() != CHR:
            continue
        v = float(parts[2])
        n_total += 1
        if v < dr2_min:
            dr2_min = v
        if v > dr2_max:
            dr2_max = v
        i = int(v / 0.1)
        if i > 9:
            i = 9
        bins[i] += 1
        for t in THRESHOLDS:
            if v >= t:
                thr_counts[t] += 1

labels = [f"{i/10:.1f}-{(i+1)/10:.1f}" for i in range(10)]
hist = pd.DataFrame({
    "bin": labels,
    "bin_start": np.arange(10) / 10,
    "bin_end": np.arange(1, 11) / 10,
    "n": bins,
    "pct": 100 * bins / n_total,
})
hist.to_csv(os.path.join(DATD, "chr5_dr2_hist.tsv"), sep="\t", index=False)

rows = []
for t in THRESHOLDS:
    ret = pd.read_csv(os.path.join(CHIP, f"chip_DR{TAGS[t]}_v8.7.retention_summary.tsv"),
                      sep="\t")
    r = ret[ret.VariantClass == "ALL"].iloc[0]
    rows.append({
        "Threshold": t,
        "Threshold_f": f"{t:.2f}",
        "Retained": int(thr_counts[t]),
        "Fold": thr_counts[t] / CHR5_CHIP_SITES,
        "GC": r["GC"],
        "NRC": r["NRC"],
        "Dosage_R2": r["Dosage_R2"],
        "N_benchmarked": int(r["N_benchmarked"]),
    })
thr = pd.DataFrame(rows)
thr.to_csv(os.path.join(DATD, "chr5_thresholds.tsv"), sep="\t", index=False)
thr.to_csv(os.path.join(TABD, "Table_chr5_thresholds.tsv"), sep="\t", index=False)

print("chr5 imputed sites:", n_total, "range", dr2_min, dr2_max)
print(hist.to_string(index=False))
print("\nthresholds (fold / 2,322 chr5 chip sites):")
print(thr.to_string(index=False))

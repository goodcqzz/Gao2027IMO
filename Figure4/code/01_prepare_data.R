# =============================================================================
# 01_prepare_data.R  --  derive every panel's data from the benchmark tables
# Inputs : chr5_v8.8.{sv,indel,snp}.per_sample.tsv
#          chr5_v8.8.{sv,indel,snp}.per_site.tsv
#          chr5_v8.8.maf_summary.tsv
#          chr5_v8.8.retention_summary.tsv
# Outputs: data/panel_*.tsv and data/table_overall.tsv
# =============================================================================
CODE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(CODE_DIR, "00_theme.R"))
setwd(FIG_DIR)

# ---------------------------------------------------------------------------
# 1. per-sample table (201 samples x 3 variant classes)
# ---------------------------------------------------------------------------
ps <- rbindlist(lapply(c("sv", "indel", "snp"), function(v) {
  fread(file.path(SRC_DIR, "per_sample", sprintf("chr5_v8.8.%s.per_sample.tsv", v)))
}), use.names = TRUE)
ps[, VariantClass := factor(VariantClass, levels = CLASS)]
stopifnot(nrow(ps) == 603, uniqueN(ps$TruthSample) == 201)

# long format, metrics only
ps_long <- ps %>%
  select(TruthSample, ImputedSample, VariantClass, all_of(METRIC)) %>%
  pivot_longer(cols = all_of(METRIC), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = METRIC),
         VariantClass = factor(VariantClass, levels = CLASS))

# Panel A: samples ranked by GC (the headline metric); the same sample order is
# used for all three metrics so the curves are paired within a variant class.
gc_order <- ps_long %>%
  filter(Metric == "GC") %>%
  arrange(VariantClass, Value) %>%
  group_by(VariantClass) %>%
  mutate(Rank = row_number()) %>%
  ungroup() %>%
  select(VariantClass, TruthSample, Rank)

dat_curve <- ps_long %>%
  left_join(gc_order, by = c("VariantClass", "TruthSample")) %>%
  arrange(VariantClass, Metric, Rank) %>%
  group_by(VariantClass, Metric) %>%
  mutate(CumMean = cumsum(Value) / Rank) %>%
  ungroup()

# Panel B: per-sample values (boxplots + jitter)
dat_sample <- ps_long

# ---------------------------------------------------------------------------
# 2. per-site table (779,004 benchmarked sites)
# ---------------------------------------------------------------------------
site <- rbindlist(lapply(c("sv", "indel", "snp"), function(v) {
  fread(file.path(RAW_DIR, sprintf("chr5_v8.8.%s.per_site.tsv", v)),
        select = c("VariantClass", "GC", "Dosage_R2", "NRC"))
}), use.names = TRUE)
site[, VariantClass := factor(VariantClass, levels = CLASS)]
stopifnot(nrow(site) == 779004)

site_long <- site %>%
  pivot_longer(cols = all_of(METRIC), names_to = "Metric", values_to = "Value") %>%
  filter(!is.na(Value)) %>%
  mutate(Metric = factor(Metric, levels = METRIC),
         VariantClass = factor(VariantClass, levels = CLASS))

# Panel C: per-site quality-bin composition
dat_bins <- site_long %>%
  mutate(Bin = cut(Value, breaks = c(-Inf, 0.5, 0.7, 0.9, Inf),
                   labels = BIN_LAB, right = FALSE, include.lowest = TRUE)) %>%
  count(VariantClass, Metric, Bin, .drop = FALSE) %>%
  group_by(VariantClass, Metric) %>%
  mutate(Pct = 100 * n / sum(n),
         Ymax = cumsum(Pct),
         Ymin = c(0, head(Ymax, -1)),
         Mid = (Ymin + Ymax) / 2) %>%
  ungroup()

# Panel D: per-sample z-score within each class x metric
dat_heat <- ps_long %>%
  group_by(VariantClass, Metric) %>%
  mutate(Z = as.numeric(scale(Value))) %>%
  ungroup()
sample_order <- dat_heat %>%
  group_by(TruthSample) %>%
  summarise(M = mean(Z, na.rm = TRUE), .groups = "drop") %>%
  arrange(M) %>%
  pull(TruthSample)
dat_heat <- dat_heat %>%
  mutate(TruthSample = factor(TruthSample, levels = sample_order))

# Panel E: accuracy-retention trade-off across dosage-R2 thresholds
thresholds <- c(0, 0.80, 0.85, 0.90, 0.95)
dat_thresh <- rbindlist(lapply(CLASS, function(cl) {
  d <- site[VariantClass == cl]
  n0 <- nrow(d)
  rbindlist(lapply(thresholds, function(th) {
    # threshold 0 = no filter (all benchmarked sites); stricter cut-offs drop
    # the few sites with a missing dosage R2
    dd <- if (th == 0) d else d[!is.na(Dosage_R2) & Dosage_R2 >= th]
    data.table(VariantClass = cl, Threshold = th, N_retained = nrow(dd),
               Pct_retained = 100 * nrow(dd) / n0,
               GC = mean(dd$GC), NRC = mean(dd$NRC),
               Dosage_R2 = mean(dd$Dosage_R2, na.rm = TRUE))
  }))
}))
dat_thresh[, VariantClass := factor(VariantClass, levels = CLASS)]

# Panel F: MAF-stratified means from the provided summary
maf <- fread(file.path(SRC_DIR, "summaries", "chr5_v8.8.maf_summary.tsv"))
maf <- maf[VariantClass %in% CLASS & N_variants > 0]
bin_mid <- c("0.01-0.02" = 0.015, "0.02-0.05" = 0.035, "0.05-0.1" = 0.075,
             "0.1-0.2" = 0.15, "0.2-0.4" = 0.30, "0.4-0.5" = 0.45)
maf[, Mid := bin_mid[MAF_bin]]
stopifnot(!any(is.na(maf$Mid)))
dat_maf <- maf %>%
  select(VariantClass, MAF_bin, Mid, N_variants, all_of(METRIC)) %>%
  pivot_longer(cols = all_of(METRIC), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = METRIC),
         VariantClass = factor(VariantClass, levels = CLASS))

# ---------------------------------------------------------------------------
# 3. overall summary table (pooled site-level values + per-sample means)
# ---------------------------------------------------------------------------
ret <- fread(file.path(SRC_DIR, "summaries", "chr5_v8.8.retention_summary.tsv"))
ps_mean <- ps_long %>%
  group_by(VariantClass, Metric) %>%
  summarise(SampleMean = mean(Value), SampleSD = sd(Value),
            SampleMin = min(Value), SampleMax = max(Value), .groups = "drop")

tab_overall <- rbindlist(lapply(CLASS, function(cl) {
  r <- ret[VariantClass == cl]
  data.table(
    VariantClass = cl,
    N_truth_sites = r$N_truth_unique_sites,
    N_benchmarked = r$N_benchmarked,
    Evaluated_pct_truth = 100 * r$N_benchmarked / r$N_truth_unique_sites,
    GC_site = r$GC, Dosage_R2_site = r$Dosage_R2, NRC_site = r$NRC,
    GC_sample_mean = ps_mean$SampleMean[ps_mean$VariantClass == cl & ps_mean$Metric == "GC"],
    Dosage_R2_sample_mean = ps_mean$SampleMean[ps_mean$VariantClass == cl & ps_mean$Metric == "Dosage_R2"],
    NRC_sample_mean = ps_mean$SampleMean[ps_mean$VariantClass == cl & ps_mean$Metric == "NRC"]
  )
}))

# ---------------------------------------------------------------------------
# 4. write derived tables
# ---------------------------------------------------------------------------
fwrite(dat_curve,  file.path(DATD, "panel_A_curves.tsv"), sep = "\t")
fwrite(dat_sample, file.path(DATD, "panel_B_samples.tsv"), sep = "\t")
fwrite(dat_bins,   file.path(DATD, "panel_C_bins.tsv"), sep = "\t")
fwrite(dat_heat,   file.path(DATD, "panel_D_heat.tsv"), sep = "\t")
fwrite(dat_thresh, file.path(DATD, "panel_E_threshold.tsv"), sep = "\t")
fwrite(dat_maf,    file.path(DATD, "panel_F_maf.tsv"), sep = "\t")
fwrite(tab_overall, file.path(DATD, "table_overall.tsv"), sep = "\t")
fwrite(ps, file.path(DATD, "per_sample_all_classes.tsv"), sep = "\t")
fwrite(ret, file.path(DATD, "retention_summary.tsv"), sep = "\t")

cat("rows: per-sample", nrow(ps), "| per-site", nrow(site), "\n")
print(tab_overall)
print(dat_bins %>% filter(Bin == "0.9-1") %>% select(VariantClass, Metric, Pct) %>% pivot_wider(names_from = Metric, values_from = Pct))
print(dat_thresh %>% filter(Threshold %in% c(0.9, 0.95)))

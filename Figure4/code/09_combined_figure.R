# =============================================================================
# 09_combined_figure.R  --  main benchmark figure (A-K)
# A  lcWGS: 3 rows (SV/INDEL/SNP) cumulative sample curves
# B  lcWGS: 3 rows, 3 metric boxplots
# C  lcWGS: 3 x 3 100% stacked bars of per-site accuracy bins
# D  lcWGS: 3-column sample heatmap (GC/NRC/Dosage R2), rows sorted by GC
# E  genome-wide: 10-bin Beagle DR2 distribution
# F  genome-wide fold + accuracy bars (accuracy on chr5 truth)
# G  chip: 3 rows cumulative sample curves
# H  chip: 3 rows, 3 metric boxplots
# I  chip: 3 x 3 100% stacked bars of per-site accuracy bins
# J  chip: 3-column sample heatmap, rows sorted by GC
# K  lcWGS vs chip comparison
# =============================================================================
CODE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(CODE_DIR, "00_theme.R"))
suppressMessages(library(ggnewscale))
setwd(FIG_DIR)

# ---- lcWGS ------------------------------------------------------------------
lc_curve <- fread(file.path(DATD, "panel_A_curves.tsv"))
lc_sample <- fread(file.path(DATD, "panel_B_samples.tsv"))
lc_bins <- fread(file.path(DATD, "panel_C_bins.tsv"))
lc_all <- fread(file.path(SRC_DIR, "per_sample", "chr5_v8.8.per_sample.tsv"))

for (d in list(lc_curve, lc_sample)) {
  d[, `:=`(VariantClass = factor(VariantClass, levels = rev(CLASS)),
           Metric = factor(Metric, levels = METRIC))]
}
lc_bins[, `:=`(VariantClass = factor(VariantClass, levels = rev(CLASS)),
               Metric = factor(Metric, levels = METRIC),
               Bin = factor(Bin, levels = BIN_LAB))]

# ---- chip -------------------------------------------------------------------
ch_hist <- fread(file.path(DATD, "chip_dr2_hist.tsv"))
ch_thr <- fread(file.path(DATD, "chip_thresholds.tsv"))
genome_hist <- fread(file.path(DATD, "genome_dr2_hist.tsv"))
genome_thr <- fread(file.path(DATD, "genome_thresholds.tsv"))
ch_ps <- fread(file.path(DATD, "chip_per_sample.tsv"))
ch_bins <- fread(file.path(DATD, "chip_site_bins.tsv"))
ch_comp <- fread(file.path(DATD, "chip_platform_comparison.tsv"))
ch_all_ps <- fread(file.path(SRC_DIR, "per_sample", "chip_DR0.9_v8.7.per_sample.tsv"))

ch_thr[, Threshold_f := factor(sprintf("%.2f", Threshold),
                               levels = sprintf("%.2f", c(0.80, 0.85, 0.90, 0.95)))]
ch_all <- ch_thr[VariantClass == "ALL"]
ch_thr[, VariantClass := factor(VariantClass, levels = rev(CLASS))]
ch_ps[, VariantClass := factor(VariantClass, levels = rev(CLASS))]
ch_bins[, `:=`(VariantClass = factor(VariantClass, levels = rev(CLASS)),
               Metric = factor(Metric, levels = METRIC),
               Bin = factor(Bin, levels = BIN_LAB))]
ch_comp[, `:=`(VariantClass = factor(VariantClass, levels = CLASS),
               Metric = factor(Metric, levels = METRIC))]

ch_long <- melt(ch_ps, id.vars = c("TruthSample", "VariantClass"),
                measure.vars = METRIC, variable.name = "Metric", value.name = "Value")
ch_long[, Metric := factor(Metric, levels = METRIC)]

# chip cumulative curves, ranked by GC
ch_gc_order <- ch_long[Metric == "GC"][order(VariantClass, Value)]
ch_gc_order[, Rank := seq_len(.N), by = VariantClass]
ch_curve <- merge(ch_long, ch_gc_order[, .(VariantClass, TruthSample, Rank)],
                  by = c("VariantClass", "TruthSample"))
setorder(ch_curve, VariantClass, Metric, Rank)
ch_curve[, CumMean := cumsum(Value) / Rank, by = .(VariantClass, Metric)]

# =============================================================================
# shared helpers
# =============================================================================
make_stack <- function(d, base = 7) {
  d <- copy(d)
  type_order <- c("SV", "INDEL", "SNP")
  top <- unlist(lapply(type_order, function(cl) paste(MET_LAB[METRIC], cl, sep = " | ")))
  d[, Row := factor(paste(MET_LAB[as.character(Metric)], VariantClass, sep = " | "),
                    levels = rev(top))]
  d[, Pct := round(Pct, 4)]
  d[, Pct := Pct + (100 - sum(Pct)) * (as.character(Bin) == "0.9-1"),
    by = .(VariantClass, Metric)]
  d[, Ymax := cumsum(Pct), by = .(VariantClass, Metric)]
  d[, Ymin := c(0, head(Ymax, -1)), by = .(VariantClass, Metric)]
  d[, Mid := (Ymin + Ymax) / 2]
  d[, Label := ifelse(Pct >= 8 | (Bin == "0.9-1" & Pct >= 5),
                      sprintf("%.1f", Pct), "")]
  d[, TxtCol := ifelse(Bin %in% c("<0.5", "0.9-1"), "white", "black")]

  strip <- data.table(Row = factor(top, levels = rev(top)),
                      VariantClass = factor(rep(type_order, each = 3), levels = type_order))
  strip[, `:=`(Ymin = as.numeric(Row) - 0.5, Ymax = as.numeric(Row) + 0.5)]

  ggplot(d, aes(x = Pct, y = Row, fill = Bin)) +
    geom_col(width = 0.70, position = position_stack(reverse = TRUE),
             colour = "white", linewidth = 0.16) +
    annotate("segment", x = 0, xend = 100, y = 3.5, yend = 3.5,
             colour = LGY, linewidth = 0.20) +
    annotate("segment", x = 0, xend = 100, y = 6.5, yend = 6.5,
             colour = LGY, linewidth = 0.20) +
    geom_text(aes(x = Ymax - Pct / 2, label = Label, colour = TxtCol),
              size = 1.55, fontface = "bold", family = "Arial",
              show.legend = FALSE) +
    scale_fill_manual(values = BIN_COL, name = NULL, drop = FALSE,
                      labels = BIN_LAB,
                      guide = guide_legend(nrow = 1, order = 1)) +
    scale_colour_identity() +
    new_scale_fill() +
    geom_rect(data = strip, aes(xmin = 102.2, xmax = 105.4,
                                ymin = Ymin, ymax = Ymax, fill = VariantClass),
              colour = NA, inherit.aes = FALSE) +
    scale_fill_manual(values = CLS_COL, breaks = type_order, name = NULL,
                      guide = guide_legend(nrow = 1, order = 2)) +
    geom_vline(xintercept = 100.8, colour = "black", linewidth = 0.18) +
    scale_x_continuous(limits = c(0, 106), breaks = seq(0, 100, 25),
                       expand = expansion(mult = c(0, 0.005))) +
    scale_y_discrete(breaks = rev(top),
                     labels = sub(" \\|.*$", "", rev(top)),
                     expand = c(0, 0)) +
    labs(x = "Benchmarked sites (%)", y = NULL) +
    theme_R(base) +
    theme(axis.text.x = element_text(size = 5.6),
          axis.text.y = element_text(size = 5.0),
          axis.ticks.y = element_blank(),
          axis.title.x = element_text(size = 6.5),
          legend.position = "bottom",
          legend.box = "vertical",
          legend.direction = "horizontal",
          legend.text = element_text(size = 4.8),
          legend.key.size = unit(1.9, "mm"),
          legend.spacing.x = unit(0.3, "mm"),
          legend.spacing.y = unit(0, "mm"),
          legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(-1, 0, -1, 0),
          plot.margin = margin(0.8, 0.8, 0.8, 0.8, "mm"))
}

# 3-column per-sample heatmap, raw accuracy values, rows sorted by GC
prep_heat_raw <- function(file) {
  d <- fread(file, select = c("TruthSample", METRIC))
  l <- melt(d, id.vars = "TruthSample", measure.vars = METRIC,
            variable.name = "Metric", value.name = "Value")
  l[, Metric := factor(Metric, levels = METRIC)]
  ord <- l[Metric == "GC"][order(Value), TruthSample]
  l[, TruthSample := factor(TruthSample, levels = ord)]
  l
}

make_heat_raw <- function(d, limits, breaks, base = 7) {
  heatmapcols <- c("#ffffd9", "#eff8b5", "#d0ecb3", "#97d6b8", "#5dc0bf",
                   "#30a5c2", "#1e80b8", "#2253a3", "#21318c", "#081d58")
  ggplot(d, aes(Metric, TruthSample, fill = Value)) +
    geom_tile(width = 1, height = 1, colour = NA) +
    scale_fill_gradientn(colors = heatmapcols, limits = limits, breaks = breaks,
                         oob = squish, name = "Accuracy",
                         guide = guide_colourbar(barheight = unit(15, "mm"),
                                                 barwidth = unit(1.7, "mm"),
                                                 ticks.colour = "black",
                                                 frame.colour = "black",
                                                 frame.linewidth = 0.22)) +
    scale_x_discrete(labels = c(GC = "GC", NRC = "NRC", Dosage_R2 = "DR\u00b2"),
                     expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0), breaks = NULL) +
    labs(x = NULL, y = "Samples") +
    theme_R(base) +
    theme(axis.text.x = element_text(size = 5.8),
          axis.title.y = element_text(size = 6.5),
          axis.ticks.x = element_blank(),
          axis.ticks.y = element_blank(),
          legend.position = "right",
          legend.title = element_text(size = 5.4),
          legend.text = element_text(size = 5.0),
          legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(0, "mm"),
          legend.spacing.x = unit(0, "mm"),
          plot.margin = margin(0.5, 0.0, 0.5, 0.5, "mm"))
}

# =============================================================================
# A. lcWGS cumulative sample curves, 3 rows
# =============================================================================
lab_hi <- data.table(VariantClass = factor(CLASS, levels = CLASS), y = 1.015)
lab_mid <- data.table(VariantClass = factor(CLASS, levels = CLASS), y = 0.995)
pA <- ggplot(lc_curve, aes(Rank, CumMean, colour = Metric)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = GRY, linewidth = 0.22) +
  geom_line(linewidth = 0.46) +
  geom_point(data = lc_curve[Rank == 201], size = 0.7, show.legend = FALSE) +
  geom_text(data = lab_hi, aes(x = 2, y = y, label = VariantClass),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.1,
            fontface = "bold", family = "Arial") +
  facet_grid(VariantClass ~ ., switch = "y") +
  scale_colour_manual(values = MET_COL, labels = MET_LAB, name = NULL) +
  scale_x_continuous(breaks = c(1, 50, 100, 150, 200),
                     expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(limits = c(0.80, 1.03), breaks = c(0.90, 1.00),
                     labels = number_format(accuracy = 0.01),
                     expand = expansion(mult = c(0, 0.01))) +
  labs(x = "Samples ranked by GC (n)", y = "Accuracy") +
  theme_R(8) +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -2.5, 0),
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text.y.left = element_blank(),
        panel.spacing.y = unit(0.8, "mm"),
        plot.margin = margin(1.0, 1.0, 1.0, 1.0, "mm"))

# =============================================================================
# B. lcWGS per-sample boxplots, 3 rows x 3 metrics
# =============================================================================
pB <- ggplot(lc_sample, aes(Metric, Value, fill = Metric)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = GRY, linewidth = 0.22) +
  geom_boxplot(width = 0.58, outlier.shape = NA, colour = "black",
               linewidth = 0.20, alpha = 0.80) +
  geom_point(position = position_jitter(width = 0.12), size = 0.18,
             alpha = 0.24, colour = "black", stroke = 0,
             show.legend = FALSE) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 0.7,
               fill = "white", colour = "black", stroke = 0.22,
               show.legend = FALSE) +
  geom_text(data = lab_hi, aes(x = 0.55, y = y, label = VariantClass),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 1.95,
            fontface = "bold", family = "Arial") +
  facet_grid(VariantClass ~ ., switch = "y") +
  scale_fill_manual(values = MET_COL, name = NULL) +
  scale_x_discrete(labels = c(GC = "GC", NRC = "NRC", Dosage_R2 = "DR\u00b2")) +
  scale_y_continuous(limits = c(0.80, 1.03), breaks = c(0.90, 1.00),
                     labels = number_format(accuracy = 0.01)) +
  labs(x = NULL, y = "Accuracy") +
  theme_R(7) +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 5.4),
        axis.text.y = element_text(size = 5.4),
        axis.title.y = element_text(size = 6.5),
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text.y.left = element_blank(),
        panel.spacing.y = unit(0.7, "mm"),
        plot.margin = margin(1.0, 0.8, 1.0, 0.8, "mm"))

# =============================================================================
# C. lcWGS 3 x 3 donuts
# =============================================================================
pC <- make_stack(lc_bins)

# =============================================================================
# D. lcWGS 3-column heatmap, rows clustered
# =============================================================================
pD <- make_heat_raw(prep_heat_raw(file.path(SRC_DIR, "per_sample", "chr5_v8.8.per_sample.tsv")),
                   limits = c(0.85, 1.00), breaks = seq(0.85, 1.00, 0.05))

# =============================================================================
# E. genome-wide 10-bin DR2 distribution (all imputed sites)
# =============================================================================
e_dat <- copy(genome_hist)
e_dat[, bin := factor(bin, levels = c("0.0-0.1", "0.1-0.2", "0.2-0.3",
                                      "0.3-0.4", "0.4-0.5", "0.5-0.6",
                                      "0.6-0.7", "0.7-0.8", "0.8-0.9", "0.9-1.0"))]
colors_RdYlGn <- c("#A50026", "#D73027", "#F46D43", "#FDAE61", "#FEE08B",
                   "#D9EF8B", "#A6D96A", "#66BD63", "#1A9850", "#006837")

pE <- ggplot(e_dat, aes(bin, n / 1e6, fill = bin)) +
  geom_col(width = 0.82, colour = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2fM\n%.1f%%", n / 1e6, pct)),
            vjust = -0.15, size = 1.55, lineheight = 0.85,
            family = "Arial", fontface = "bold") +
  scale_fill_manual(values = setNames(colors_RdYlGn, levels(e_dat$bin)),
                    guide = "none") +
  scale_y_continuous(limits = c(0, 4.0), breaks = seq(0, 4, 1),
                     labels = number_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_x_discrete(expand = expansion(add = 0.35)) +
  labs(x = "Beagle DR\u00b2 bin", y = "Variants (\u00d710\u2076)") +
  theme_R(7.5) +
  theme(axis.text.x = element_text(size = 5.2),
        axis.text.y = element_text(margin = margin(r = 0.2)),
        axis.ticks.length = unit(0.4, "mm"),
        axis.title.x = element_text(size = 7),
        axis.title.y = element_text(size = 7, margin = margin(r = 0.3)),
        plot.margin = margin(0.6, 1.0, 0.6, 0.2, "mm"))

# =============================================================================
# F. genome-wide fold + threshold accuracy (accuracy on chr5 truth overlap)
# =============================================================================
g_all <- copy(genome_thr)
g_all[, Threshold_f := factor(sprintf("%.2f", Threshold),
                              levels = sprintf("%.2f", c(0.80, 0.85, 0.90, 0.95)))]
g_bar <- melt(g_all, id.vars = c("Threshold", "Threshold_f"),
              measure.vars = METRIC, variable.name = "Metric", value.name = "Value")
g_bar[, Metric := factor(Metric, levels = METRIC)]
FOLD_MAX <- 120
g_all[, FoldY := Fold / FOLD_MAX]

pF <- ggplot(g_bar, aes(Threshold_f, Value, fill = Metric)) +
  annotate("rect", xmin = 2.55, xmax = 3.45, ymin = 0, ymax = 1.0,
           fill = "#E31A1C", alpha = 0.06, colour = NA) +
  geom_col(position = position_dodge(width = 0.74), width = 0.68,
           colour = "black", linewidth = 0.18) +
  geom_line(data = g_all, aes(Threshold_f, FoldY, group = 1),
            inherit.aes = FALSE, colour = "black", linetype = "dashed",
            linewidth = 0.45) +
  geom_point(data = g_all, aes(Threshold_f, FoldY),
             inherit.aes = FALSE, shape = 21, size = 1.15,
             fill = "white", colour = "black", stroke = 0.28) +
  geom_text(data = g_all, aes(Threshold_f, FoldY + 0.055,
                              label = ifelse(Fold < 10, sprintf("%.1f\u00d7", Fold),
                                             sprintf("%.0f\u00d7", Fold))),
            inherit.aes = FALSE, size = 1.85, family = "Arial", fontface = "bold") +
  scale_fill_manual(values = MET_COL, labels = MET_LAB, name = NULL) +
  scale_y_continuous(limits = c(0, 1.0), breaks = seq(0, 1.0, 0.20),
                     labels = number_format(accuracy = 0.1),
                     sec.axis = sec_axis(~ . * FOLD_MAX,
                                         breaks = seq(0, 120, 30),
                                         name = "Fold (genome / 39,133)")) +
  labs(x = "Beagle DR\u00b2 cut-off", y = "Accuracy") +
  theme_R(7.5) +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -2.5, 0),
        axis.title.y.right = element_text(angle = 90, vjust = 1.5, size = 7),
        plot.margin = margin(1.0, 1.0, 1.0, 1.0, "mm"))

# =============================================================================
# G. chip cumulative sample curves, 3 rows
# =============================================================================
pG <- ggplot(ch_curve, aes(Rank, CumMean, colour = Metric)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = GRY, linewidth = 0.22) +
  geom_line(linewidth = 0.46) +
  geom_point(data = ch_curve[Rank == 201], size = 0.7, show.legend = FALSE) +
  geom_text(data = lab_hi, aes(x = 2, y = y, label = VariantClass),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.1,
            fontface = "bold", family = "Arial") +
  facet_grid(VariantClass ~ ., switch = "y") +
  scale_colour_manual(values = MET_COL, labels = MET_LAB, name = NULL) +
  scale_x_continuous(breaks = c(1, 50, 100, 150, 200),
                     expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(limits = c(0.55, 1.03), breaks = c(0.80, 1.00),
                     labels = number_format(accuracy = 0.01),
                     expand = expansion(mult = c(0, 0.01))) +
  labs(x = "Samples ranked by GC (n)", y = "Accuracy") +
  theme_R(8) +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -2.5, 0),
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text.y.left = element_blank(),
        panel.spacing.y = unit(0.8, "mm"),
        plot.margin = margin(1.0, 1.0, 1.0, 1.0, "mm"))

# =============================================================================
# H. chip per-sample boxplots, 3 rows x 3 metrics
# =============================================================================
pH <- ggplot(ch_long, aes(Metric, Value, fill = Metric)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = GRY, linewidth = 0.22) +
  geom_boxplot(width = 0.58, outlier.shape = NA, colour = "black",
               linewidth = 0.20, alpha = 0.80) +
  geom_point(position = position_jitter(width = 0.12), size = 0.18,
             alpha = 0.24, colour = "black", stroke = 0,
             show.legend = FALSE) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 0.7,
               fill = "white", colour = "black", stroke = 0.22,
               show.legend = FALSE) +
  geom_text(data = lab_hi, aes(x = 0.55, y = y, label = VariantClass),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 1.95,
            fontface = "bold", family = "Arial") +
  facet_grid(VariantClass ~ ., switch = "y") +
  scale_fill_manual(values = MET_COL, name = NULL) +
  scale_x_discrete(labels = c(GC = "GC", NRC = "NRC", Dosage_R2 = "DR\u00b2")) +
  scale_y_continuous(limits = c(0.55, 1.03), breaks = c(0.80, 1.00),
                     labels = number_format(accuracy = 0.01)) +
  labs(x = NULL, y = "Accuracy") +
  theme_R(7) +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 5.4),
        axis.text.y = element_text(size = 5.4),
        axis.title.y = element_text(size = 6.5),
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text.y.left = element_blank(),
        panel.spacing.y = unit(0.7, "mm"),
        plot.margin = margin(1.0, 0.8, 1.0, 0.8, "mm"))

# =============================================================================
# I. chip 3 x 3 donuts
# =============================================================================
pI <- make_stack(ch_bins)

# =============================================================================
# J. chip 3-column heatmap, rows clustered
# =============================================================================
pJ <- make_heat_raw(prep_heat_raw(file.path(SRC_DIR, "per_sample", "chip_DR0.9_v8.7.per_sample.tsv")),
                   limits = c(0.60, 1.00), breaks = seq(0.60, 1.00, 0.10))

# =============================================================================
# K. lcWGS vs chip DR2>=0.90
# =============================================================================
ch_comp_long <- melt(ch_comp, id.vars = c("VariantClass", "Metric"),
                     measure.vars = c("lcWGS", "Chip_DR0.9"),
                     variable.name = "Platform", value.name = "Value")
# ASCII factor levels; the Unicode goes into the scale *labels* only (scale
# names with non-native characters fail to match under a non-UTF-8 locale such
# as C/GBK on Windows and the bars fall back to grey)
ch_comp_long[, Platform := factor(Platform, levels = c("lcWGS", "Chip_DR0.9"),
                                  labels = c("LcWGS", "Chip"))]
pK <- ggplot(ch_comp_long, aes(VariantClass, Value, fill = Platform)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = GRY, linewidth = 0.22) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64,
           colour = "black", linewidth = 0.20) +
  geom_text(aes(label = sprintf("%.3f", Value)),
            position = position_dodge(width = 0.72), vjust = -0.30,
            size = 1.9, family = "Arial", fontface = "bold") +
  facet_wrap(~ Metric, nrow = 1,
             labeller = labeller(Metric = as_labeller(MET_LAB))) +
  scale_fill_manual(values = c(LcWGS = "#4393C3", Chip = "#D6604D"), name = NULL,
                    labels = c(LcWGS = "LcWGS", Chip = "Chip (DR\u00b2\u22650.9)")) +
  scale_y_continuous(breaks = seq(0.75, 1.00, 0.05),
                     labels = number_format(accuracy = 0.01),
                     expand = c(0, 0)) +
  scale_x_discrete(expand = expansion(add = 0.35)) +
  coord_cartesian(ylim = c(0.75, 1.00)) +
  labs(x = NULL, y = "Accuracy") +
  theme_R(7.5) +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -2.5, 0),
        panel.spacing = unit(1.2, "mm"),
        panel.border = element_blank(),
        strip.background = element_blank(),
        axis.line.y = element_line(colour = "black", linewidth = 0.25),
        axis.text.y = element_text(margin = margin(r = 0.1)),
        axis.title.y = element_text(margin = margin(r = 0.1)),
        axis.ticks.length = unit(0.4, "mm"),
        plot.margin = margin(0.8, 1.0, 0.8, 0.1, "mm"))

# =============================================================================
# assemble, 12-column design
# =============================================================================
design <- "
AAAAAAAAAAABBBBCCCCCCCDDDD
EEEEEEEEEEEEEEEEFFFFFFFFFF
GGGGGGGGGGGHHHHIIIIIIIJJJJ
KKKKKKKKKKKKKKKKKKKKKKKKKK
"
fig <- pA + pB + pC + pD + pE + pF + pG + pH + pI + pJ + pK +
  plot_layout(design = design, heights = c(1.48, 1.00, 1.48, 0.92)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = "Arial", face = "bold", size = 11,
                                colour = "black"),
        plot.tag.position = c(0.005, 0.995))

save_main(fig, "Fig4_benchmark_combined", 210, 210, dpi = 500)

save_panel(pA, "Combined_A_lcWGS_curves", 88.8, 63)
save_panel(pB, "Combined_B_lcWGS_boxes", 32.3, 63)
save_panel(pC, "Combined_C_lcWGS_stacked", 56.5, 63)
save_panel(pD, "Combined_D_lcWGS_heatmap", 32.3, 63)
save_panel(pE, "Combined_E_genome_DR2_bins", 129.2, 42)
save_panel(pF, "Combined_F_genome_threshold", 80.8, 42)
save_panel(pG, "Combined_G_chip_curves", 88.8, 63)
save_panel(pH, "Combined_H_chip_boxes", 32.3, 63)
save_panel(pI, "Combined_I_chip_stacked", 56.5, 63)
save_panel(pJ, "Combined_J_chip_heatmap", 32.3, 63)
save_panel(pK, "Combined_K_platform_comparison", 210, 40)

cat("combined square figure saved\n")

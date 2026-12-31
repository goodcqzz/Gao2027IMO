# =============================================================================
# 10_supp_lcwgs_maf.R  --  supplementary MAF figure, lcWGS (v8.7) and chip
# A  lcWGS MAF-stratified accuracy (chr5_v8.7.maf_summary.tsv)
# B  chip DR2>=0.90 MAF-stratified accuracy (same 0.05/0.1 bins)
# No retained/threshold panel in this supplement.
# =============================================================================
CODE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(CODE_DIR, "00_theme.R"))
setwd(FIG_DIR)

lc_maf <- fread(file.path(SRC_DIR, "summaries", "chr5_v8.7.maf_summary.tsv"))
ch_maf <- fread(file.path(DATD, "chip_maf_summary.tsv"))

maf_levels <- c("0-0.05", "0.05-0.1", "0.1-0.2", "0.2-0.3", "0.3-0.4", "0.4-0.5")
maf_labels <- c("0-5", "5-10", "10-20", "20-30", "30-40", "40-50")

lc_long <- melt(lc_maf[VariantClass %in% CLASS],
                id.vars = c("VariantClass", "MAF_bin", "N_variants"),
                measure.vars = METRIC, variable.name = "Metric", value.name = "Value")
lc_long[, `:=`(VariantClass = factor(VariantClass, levels = CLASS),
               Metric = factor(Metric, levels = METRIC),
               MAF_bin = factor(MAF_bin, levels = maf_levels))]

ch_long <- melt(ch_maf[VariantClass %in% CLASS],
                id.vars = c("VariantClass", "MAF_bin", "N_variants"),
                measure.vars = METRIC, variable.name = "Metric", value.name = "Value")
ch_long[, `:=`(VariantClass = factor(VariantClass, levels = CLASS),
               Metric = factor(Metric, levels = METRIC),
               MAF_bin = factor(MAF_bin, levels = maf_levels))]

plot_maf <- function(d, title, base = 8) {
  ggplot(d, aes(MAF_bin, Value, colour = VariantClass, group = VariantClass)) +
    geom_hline(yintercept = 0.90, linetype = "dashed", colour = GRY, linewidth = 0.24) +
    geom_line(linewidth = 0.50) +
    geom_point(aes(fill = VariantClass, size = N_variants), shape = 21,
               colour = "black", stroke = 0.22) +
    facet_wrap(~ Metric, nrow = 1, scales = "free_y",
               labeller = labeller(Metric = as_labeller(MET_LAB))) +
    scale_colour_manual(values = CLS_COL, name = NULL) +
    scale_fill_manual(values = CLS_COL, name = NULL) +
    scale_size_continuous(range = c(0.8, 2.8), trans = "log10", guide = "none") +
    scale_x_discrete(labels = maf_labels, expand = expansion(mult = c(0.03, 0.03))) +
    scale_y_continuous(labels = number_format(accuracy = 0.01),
                       expand = expansion(mult = c(0.08, 0.10))) +
    labs(x = "Minor allele frequency (%)", y = "Mean accuracy", title = title) +
    theme_R(base) +
    theme(legend.position = "top", legend.direction = "horizontal",
          legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(0, 0, -2.5, 0),
          plot.title = element_text(size = 9, face = "bold", hjust = 0.5,
                                    family = "Arial", colour = "black"),
          panel.spacing = unit(1.8, "mm")) +
    guides(fill = "none",
           colour = guide_legend(override.aes = list(size = 2.2, shape = 21,
                                                     fill = unname(CLS_COL))))
}

pA <- plot_maf(lc_long, title = "LcWGS (v8.7)")
pB <- plot_maf(ch_long, title = "Chip (DR\u00b2\u22650.90, v8.7)")

fig <- pA / pB +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = "Arial", face = "bold", size = 11,
                                colour = "black"),
        plot.tag.position = c(0.005, 0.995))

save_main(fig, "FigS2_MAF_lcWGS_chip", 180, 170, dpi = 500)
cat("MAF supplement saved (v8.7 lcWGS)\n")

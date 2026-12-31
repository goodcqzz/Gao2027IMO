# =============================================================================
# Figure3_panels.R  --  Figure 3 (A-C): population-scale characterization of CCRP
#   A  proportion of variant types (SV / INDEL / SNP)  -> Nightingale (rose) chart
#   B  distribution of variant types across MAF bins   -> line plot
#   C  distribution of variant types across chromosomes -> lollipop, 3 facets
#
# Panels D-F (tree / PCA / ADMIXTURE) are built by code/Figure3_pop.R; the
# composite is assembled by code/Figure3_combined.R.
#
# Inputs (source_data/):
#   Final_SV_stats.xlsx  (SV, INDEL, SNP counts)        -> A
#   SV_maf_bins.tsv, Indel_maf_bins.tsv, SNP_maf_bins.tsv -> B
#   Final_Chr_variant.xlsx (per-chromosome SNP/INDEL/SV counts) -> C
# Outputs (figure/): Fig3A_variant_type_rose.*, Fig3B_maf_distribution.*,
#                    Fig3C_chromosome_lollipop.*
# =============================================================================
CODE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(CODE_DIR, "00_common.R"))

# ---------------------------------------------------------------------------
# A. variant-type proportions -- Nightingale (rose) chart: sector radius =
#    log10(count)
# ---------------------------------------------------------------------------
vt <- read_excel(file.path(SRC_DIR, "Final_SV_stats.xlsx")) %>%
  mutate(Type = factor(Type, levels = c("INDEL", "SNP", "SV")),   # clockwise from 12
         Pct = 100 * Count / sum(Count),
         Lab = sprintf("%.2f%%", Pct))
stopifnot(vt$Count[vt$Type == "SV"] == 43384, vt$Count[vt$Type == "INDEL"] == 1366863,
          vt$Count[vt$Type == "SNP"] == 16035764)

p3A <- ggplot(vt, aes(x = Type, y = log10(Count), fill = Type, label = Lab)) +
  geom_col(width = 1, colour = "white", linewidth = 0.8) +
  geom_text(aes(y = log10(Count) / 2), colour = "white", size = 5) +
  coord_polar(start = -0.15) +
  scale_fill_manual(values = TYPE_COL, guide = "none") +
  scale_y_continuous(breaks = 5:7) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 11, colour = "black"),
        panel.grid.major.x = element_line(colour = "grey80", linewidth = 0.3),
        panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.35),
        panel.grid.minor = element_blank())
save_panel3(p3A + labs(tag = "A") &
              theme(plot.tag = element_text(face = "bold", size = 15)),
            "Fig3A_variant_type_rose", w = 4.6, h = 4.6)

# ---------------------------------------------------------------------------
# B. variant types across MAF bins
# ---------------------------------------------------------------------------
maf <- bind_rows(
  read.delim(file.path(SRC_DIR, "SV_maf_bins.tsv"),    check.names = FALSE),
  read.delim(file.path(SRC_DIR, "Indel_maf_bins.tsv"), check.names = FALSE),
  read.delim(file.path(SRC_DIR, "SNP_maf_bins.tsv"),   check.names = FALSE)
) %>%
  mutate(Type = factor(Type, levels = c("INDEL", "SNP", "SV")),
         Bin = factor(Bin, levels = unique(Bin)[1:10])) %>%
  group_by(Type) %>%
  mutate(Pct = 100 * Count / sum(Count)) %>%
  ungroup()

p3B <- ggplot(maf, aes(Bin, Pct, colour = Type, group = Type)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.6) +
  scale_colour_manual(values = TYPE_COL) +
  scale_y_continuous(breaks = seq(0, 30, 10), limits = c(0, 34)) +
  labs(x = "MAF", y = "Percentage (%)", colour = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top",
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"),
        axis.text.y = element_text(colour = "black"))
save_panel3(p3B, "Fig3B_maf_distribution", w = 9, h = 4.5)

# ---------------------------------------------------------------------------
# C. variant types across chromosomes (lollipop, 3 facets)
#    SNP and INDEL from Final_Chr_variant.xlsx; SV counts of the 43,384-SV set
#    from SV_chr_counts.tsv
# ---------------------------------------------------------------------------
chr <- read_excel(file.path(SRC_DIR, "Final_Chr_variant.xlsx")) %>%
  select(Chr, SNP, INDEL) %>%
  mutate(Chr = as.character(Chr)) %>%
  left_join(read.delim(file.path(SRC_DIR, "SV_chr_counts.tsv"), check.names = FALSE) %>%
              mutate(Chr = as.character(Chr)), by = "Chr") %>%
  pivot_longer(cols = c(SNP, INDEL, SV), names_to = "Type", values_to = "Count") %>%
  mutate(Type = factor(Type, levels = c("INDEL", "SNP", "SV")),
         Chr = factor(Chr, levels = rev(c(as.character(1:39), "W", "Z"))))
stopifnot(sum(chr$Count[chr$Type == "SV"]) == 43384)

p3C <- ggplot(chr, aes(x = log10(Count), y = Chr, colour = Type)) +
  geom_segment(aes(x = 0, xend = log10(Count), yend = Chr), linewidth = 1) +
  geom_point(size = 3) +
  facet_wrap(~ Type, scales = "free_x", nrow = 1) +
  scale_x_continuous(breaks = 1:6, labels = math_format(10^.x)) +
  scale_colour_manual(values = TYPE_COL, guide = "none") +
  labs(x = "Count", y = "Chromosome") +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        axis.text.y = element_text(face = "bold", size = 8),
        axis.text.x = element_text(size = 8),
        axis.title = element_text(size = 10))
save_panel3(p3C, "Fig3C_chromosome_lollipop", w = 7.5, h = 11)

cat("Figure 3 panels A-C saved to", OUT_DIR, "\n")

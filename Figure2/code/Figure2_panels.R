# =============================================================================
# Figure2_panels.R  --  Figure 2 (A-D): characterization of the chicken SV set
#   A  count and average length of SVs by type (DEL / INS / DIV)
#   B  proportion of SVs across length categories
#   C  cumulative length distribution of each SV type
#   D  annotation of SVs within genome structures
#
# Inputs (source_data/):
#   2063.sv.all.SV.length.tsv   43,384 SVs x (Type, Length)         -> A, B, C
#   Final.SV.plot.xlsx          counts by type (checked against A)  -> A
#   Final.SV.anno.xlsx          annotation counts / percentages     -> D
# Outputs (figure/): Fig2A_SV_count_length.*, Fig2B_SV_length_pie.*,
#                    Fig2C_length_cumulative.*, Fig2D_annotation.*, Figure2_combined.*
# =============================================================================
CODE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(CODE_DIR, "00_common.R"))

# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------
sv <- read.delim(file.path(SRC_DIR, "2063.sv.all.SV.length.tsv"),
                 header = FALSE, col.names = c("Type", "Length")) %>%
  mutate(Type = factor(Type, levels = c("DEL", "INS", "DIV")))
stopifnot(nrow(sv) == 43384, all(sv$Length > 0))

stats <- sv %>%
  group_by(Type) %>%
  summarise(Count = n(), MeanLength = mean(Length), .groups = "drop")

# check the type counts against Final.SV.plot.xlsx
cnt_xlsx <- read_excel(file.path(SRC_DIR, "Final.SV.plot.xlsx"))
stopifnot(nrow(cnt_xlsx) == 3,
          all(cnt_xlsx$Count == stats$Count[match(cnt_xlsx$Type, stats$Type)]))

# ---------------------------------------------------------------------------
# A. SV type count + average length
# ---------------------------------------------------------------------------
pA1 <- ggplot(stats, aes(x = reorder(Type, -Count), y = Count, fill = Type)) +
  geom_col(width = 0.68) +
  geom_text(aes(label = comma(Count)), vjust = -0.35, size = 3.6) +
  scale_fill_manual(values = SV_COL, guide = "none") +
  scale_y_continuous(limits = c(0, 29000), breaks = seq(0, 20000, 10000),
                     labels = comma, expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Count", title = "SV Type Count Distribution") +
  theme_fig2(11) +
  theme(plot.title = element_text(hjust = 0.5, size = 11))

pA2 <- ggplot(stats, aes(x = reorder(Type, -MeanLength), y = MeanLength, fill = Type)) +
  geom_col(width = 0.68) +
  geom_text(aes(label = round(MeanLength)), vjust = -0.35, size = 3.6) +
  scale_fill_manual(values = SV_COL, guide = "none") +
  scale_y_continuous(limits = c(0, 1150), breaks = seq(0, 900, 300),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Mean Length (bp)", title = "Average SV Length by Type") +
  theme_fig2(11) +
  theme(plot.title = element_text(hjust = 0.5, size = 11),
        plot.margin = margin(8, 8, 8, 14, "pt"))

pA <- (pA1 + pA2) + plot_layout(widths = c(1, 1))
pA_tag <- ((pA1 + labs(tag = "A") +
              theme(plot.tag = element_text(face = "bold", size = 15),
                    plot.tag.position = c(-0.08, 1.04))) + pA2) +
  plot_layout(widths = c(1, 1))
save_panel2(pA_tag, "Fig2A_SV_count_length", w = 7.6, h = 3.4)

# ---------------------------------------------------------------------------
# B. proportion of SVs across length categories
# ---------------------------------------------------------------------------
brk <- c(50, 100, 200, 500, 1000, 5000, 10000, Inf)
lvl <- c("50-100", "100-200", "200-500", "500-1000", "1000-5000",
         "5000-10000", ">10000")
pie <- sv %>%
  mutate(Category = cut(Length, breaks = brk, labels = lvl, right = FALSE,
                        include.lowest = TRUE)) %>%
  count(Category, .drop = FALSE) %>%
  mutate(Pct = 100 * n / sum(n),
         Lab = sprintf("%.1f%%", Pct),
         Inside = Pct >= 5) %>%
  # ggplot stacks the last factor level at angle 0: the wedges run
  # >10000 -> 5000-10000 -> ... -> 50-100, so the mids follow the reversed order
  arrange(desc(Category)) %>%
  mutate(ymax = cumsum(Pct), ymin = c(0, head(ymax, -1)),
         mid = (ymin + ymax) / 2)

# rotate the pie so that the >10000 wedge ends at 12 o'clock (5000-10000 starts there)
start_ang <- -2 * pi * pie$Pct[pie$Category == ">10000"] / 100

pB <- ggplot(pie, aes(x = "", y = Pct, fill = Category)) +
  geom_col(width = 1, colour = "white", linewidth = 0.6) +
  coord_polar(theta = "y", start = start_ang) +
  geom_text(data = filter(pie, Inside), aes(y = mid, label = Lab), size = 4.2) +
  geom_text_repel(data = filter(pie, !Inside), aes(y = mid, label = Lab),
                  x = 1.45, size = 4, direction = "both", nudge_x = 0.35,
                  box.padding = 0.25, point.padding = 0.15, force = 2,
                  segment.size = 0.4, segment.colour = "grey30",
                  min.segment.length = 0, max.overlaps = Inf, seed = 7) +
  scale_fill_manual(values = LEN_COL, name = "Length Category") +
  guides(fill = guide_legend(ncol = 1, keyheight = unit(5, "mm"))) +
  theme_void(base_size = 11) +
  theme(plot.margin = margin(4, 8, 4, 4, "mm"))
save_panel2(pB + labs(tag = "B") &
              theme(plot.tag = element_text(face = "bold", size = 15)),
            "Fig2B_SV_length_pie", w = 5.2, h = 4.6)

# ---------------------------------------------------------------------------
# C. cumulative distribution of SV length by type
# ---------------------------------------------------------------------------
ecdf_dat <- sv %>%
  group_by(Type) %>%
  arrange(Length) %>%
  mutate(Cum = 100 * row_number() / n()) %>%
  ungroup()

pC <- ggplot(ecdf_dat, aes(Length, Cum, colour = Type)) +
  geom_line(linewidth = 1) +
  scale_x_log10(breaks = 10^(2:5),
                 labels = trans_format("log10", math_format(10^.x))) +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 100)) +
  scale_colour_manual(values = SV_COL) +
  labs(x = "SV Length (bp)", y = "Cumulative Percentage (%)", colour = NULL) +
  theme_fig2(11) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.80, 0.20),
        legend.background = element_blank())
save_panel2(pC + labs(tag = "C") &
              theme(plot.tag = element_text(face = "bold", size = 15),
                    plot.margin = margin(10, 10, 10, 16, "pt")),
            "Fig2C_length_cumulative", w = 6.6, h = 3.6)

# ---------------------------------------------------------------------------
# D. genomic annotation of SVs
# ---------------------------------------------------------------------------
anno <- read_excel(file.path(SRC_DIR, "Final.SV.anno.xlsx")) %>%
  mutate(Percent = 100 * Percentage,
         Label = recode(Type,
                        INTRON = "Intron", DOWNSTREAM = "Downstream",
                        UPSTREAM = "Upstream", INTERGENIC = "Intergenic",
                        EXON = "Exon", GENE = "Gene", TRANSCRIPT = "Transcript",
                        UTR_3_PRIME = "3'-UTR", UTR_5_PRIME = "5'-UTR",
                        .default = Type)) %>%
  arrange(Percent) %>%
  mutate(Label = factor(Label, levels = Label))

pD <- ggplot(anno, aes(x = Label, y = Percent, fill = Type)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = sprintf("%.1f%%", Percent)), hjust = -0.15, size = 3.6) +
  coord_flip() +
  scale_fill_manual(values = ANNO_COL, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(x = NULL, y = "Percentage (%)") +
  theme_fig2(11) +
  theme(axis.ticks.y = element_blank())
save_panel2(pD + labs(tag = "D") &
              theme(plot.tag = element_text(face = "bold", size = 15),
                    plot.margin = margin(10, 10, 10, 16, "pt")),
            "Fig2D_annotation", w = 6.6, h = 3.6)

# ---------------------------------------------------------------------------
# composite (A | B) / (C | D); tags are attached explicitly because A is itself
# a two-panel patchwork
# ---------------------------------------------------------------------------
tag_theme <- theme(plot.tag = element_text(face = "bold", size = 15),
                   plot.margin = margin(10, 10, 10, 16, "pt"))
pB_tag <- pB + labs(tag = "B") + tag_theme
pC_tag <- pC + labs(tag = "C") + tag_theme
pD_tag <- pD + labs(tag = "D") + tag_theme
fig2 <- (pA_tag | pB_tag) / (pC_tag | pD_tag) +
  plot_layout(widths = c(1.25, 1), heights = c(1, 1.05))
save_panel2(fig2, "Figure2_combined", w = 11, h = 7.2, dpi = 400)

cat("Figure 2 panels saved to", OUT_DIR, "\n")

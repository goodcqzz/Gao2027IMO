#!/usr/bin/env Rscript
# =============================================================================
# Fig5B_gwas_zoom.R  --  Figure 5B: GWAS zoom and LD at the chr1 growth locus
#   header  region label (chr1:170,499,237-170,699,237)
#   top     GWAS zoom (point colour / size = -log10 P, shape = SNP / INDEL / SV;
#           INS_213 and Lead_SNP labelled)
#   bottom  LD (R2) of the lead SNP against all variants in the same window
#
#
# Inputs (source_data/):
#   chr169_172.sv_snp.tsv     5 columns, no header: ID  CHR  POS  P  Type
#   chr169_172.sv_snp.ld.tsv  header: CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2 Type
# Outputs (figure/): Fig5B_gwas_zoom.pdf, Fig5B_ld.pdf, Fig5B_combined.pdf/.png
# =============================================================================
CODE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})
FIG_DIR <- normalizePath(file.path(CODE_DIR, ".."))
SRC_DIR <- file.path(FIG_DIR, "source_data")
OUT_DIR <- file.path(FIG_DIR, "figure")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

suppressMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggrepel)
  library(dplyr)
  library(rlang)
})

gwas_zoom <- read.table(file.path(SRC_DIR, "chr169_172.sv_snp.tsv"), header = FALSE,
                        col.names = c("ID", "CHR", "POS", "P", "Type"))
ld_zoom   <- read.table(file.path(SRC_DIR, "chr169_172.sv_snp.ld.tsv"), header = TRUE)
gwas_zoom <- gwas_zoom %>% filter(P > 0) %>% mutate(LOGP = -log10(P))
WIN   <- c(170499237, 170699237)

# the 213-bp insertion is the SV record at chr1:170,554,568 (p = 1.8e-6,
# R2 = 0.53 with the lead SNP); the lead SNP is chr1:170,599,237.
INS_ID  <- "1_170554568_INS_2834854"
LEAD_ID <- "1_170599237_SNP"
ins_pt  <- filter(gwas_zoom, ID == INS_ID)
lead_pt <- filter(gwas_zoom, ID == LEAD_ID)
stopifnot(nrow(ins_pt) == 1, nrow(lead_pt) == 1,
          sum(gwas_zoom$POS == ins_pt$POS & gwas_zoom$Type == "SV") == 1)
ins_ld  <- filter(ld_zoom, BP_B == ins_pt$POS)     # 213-bp INS (unique at this position)
lead_ld <- filter(ld_zoom, BP_B == lead_pt$POS, R2 == 1)
stopifnot(nrow(ins_ld) == 1, nrow(lead_ld) == 1)

# navy -> blue -> cyan -> green -> tan -> rose
COLS <- c("#1A1A6C", "#2F6FB5", "#5FC6CF", "#8FD19E", "#C9B98A", "#EE9A90", "#E46A6A")
theme5 <- function(base_size = 9) {
  theme_bw(base_size = base_size) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
          axis.text = element_text(colour = "black"),
          plot.title = element_text(face = "plain", size = base_size + 1, hjust = 0))
}
lab_box <- list(label.padding = unit(0.12, "lines"), label.r = unit(0.25, "lines"),
                label.size = 0.25, fill = "white",
                segment.colour = "#D4556A", segment.linetype = "dashed",
                segment.size = 0.4, min.segment.length = 0, seed = 1,
                size = 2.9, colour = "#B8324A")
call_ins  <- function(df, lab, nx, ny)
  inject(geom_label_repel(data = df, aes(label = lab), nudge_x = nx, nudge_y = ny,
                          direction = "both", !!!lab_box))

## top: GWAS zoom ------------------------------------------------------------
p2 <- ggplot(gwas_zoom, aes(POS, LOGP)) +
  geom_point(aes(colour = LOGP, size = LOGP, shape = Type)) +
  scale_colour_gradientn(colours = COLS, guide = "none") +
  scale_size_continuous(range = c(0.5, 3.6), guide = "none") +
  scale_shape_manual(values = c(INDEL = 15, SNP = 16, SV = 17), name = NULL) +
  call_ins(ins_pt, "INS_213 (Chr1:170,554,568)", -8e4, 0.9) +
  call_ins(lead_pt, "Lead_SNP (Chr1:170,599,237)", 5e4, -0.2) +
  coord_cartesian(xlim = WIN) +
  scale_x_continuous(labels = label_comma()) +
  labs(x = "Physical position (bp)", y = expression(-log[10]*(italic(p))),
       title = "GWAS zoom") +
  theme5() +
  theme(legend.position = "right", legend.key.size = unit(0.9, "lines"))
ggsave(file.path(OUT_DIR, "Fig5B_gwas_zoom.pdf"), p2, width = 9, height = 3.6)

## bottom: LD ----------------------------------------------------------------
p3 <- ggplot(ld_zoom, aes(BP_B, R2)) +
  geom_point(aes(colour = R2, size = R2, shape = Type)) +
  scale_colour_gradientn(colours = COLS, limits = c(0, 1), guide = "none") +
  scale_size_continuous(range = c(0.5, 3.6), guide = "none") +
  scale_shape_manual(values = c(INDEL = 15, SNP = 16, SV = 17), name = NULL) +
  call_ins(ins_ld, "INS_213", -8e4, 0.35) +
  call_ins(lead_ld, "Lead_SNP", 5e4, -0.1) +
  coord_cartesian(xlim = WIN, ylim = c(0, 1.05)) +
  scale_x_continuous(labels = label_comma()) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  labs(x = "Physical position (bp)", y = expression(italic(R)^2), title = "LD analysis") +
  theme5() +
  theme(legend.position = "right", legend.key.size = unit(0.9, "lines"))
ggsave(file.path(OUT_DIR, "Fig5B_ld.pdf"), p3, width = 9, height = 3.6)

## header strip ---------------------------------------------------------------
pH <- ggplot() +
  annotate("rect", xmin = WIN[1], xmax = WIN[2], ymin = 0, ymax = 1,
           fill = "#FDEBD0", colour = NA) +
  annotate("text", x = mean(WIN), y = 0.5,
           label = sprintf("170.%.0f Mb \u2013 170.%.0f Mb", (WIN[1] / 1e6 - 170) * 1000,
                           (WIN[2] / 1e6 - 170) * 1000),
           size = 3.6, colour = "grey15") +
  coord_cartesian(xlim = WIN, ylim = c(0, 1)) +
  theme_void()
fig5b <- pH / p2 / p3 + plot_layout(heights = c(0.25, 1, 1))
ggsave(file.path(OUT_DIR, "Fig5B_combined.pdf"), fig5b, width = 9, height = 8,
       device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig5B_combined.png"), fig5b, width = 9, height = 8,
       dpi = 400, bg = "white")

cat("Figure 5B written to", OUT_DIR, "\n")

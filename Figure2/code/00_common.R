# =============================================================================
# 00_common.R  --  shared paths, palettes and theme for Figure 2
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
  library(dplyr)
  library(tidyr)
  library(scales)
  library(readxl)
  library(patchwork)
  library(ggrepel)
})

# DEL blue, INS pink, DIV teal
SV_COL <- c(DEL = "#80b1d3", INS = "#e77381", DIV = "#85C8BD")

# length-category palette (red -> yellow -> green -> blue)
LEN_COL <- c(
  "50-100"    = "#d73027",
  "100-200"   = "#f46d43",
  "200-500"   = "#fdae61",
  "500-1000"  = "#fee08b",
  "1000-5000" = "#d9ef8b",
  "5000-10000" = "#a6d96a",
  ">10000"    = "#4575b4"
)

# annotation palette
ANNO_COL <- c(
  "INTRON"      = "#3D405B",
  "DOWNSTREAM"  = "#81B29A",
  "UPSTREAM"    = "#81B29A",
  "INTERGENIC"  = "#EAAE9C",
  "EXON"        = "#E07A5F",
  "GENE"        = "#D4A373",
  "TRANSCRIPT"  = "#A3C9B8",
  "UTR_3_PRIME" = "#9C89B8",
  "UTR_5_PRIME" = "#B3D1BE"
)

theme_fig2 <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      text = element_text(colour = "black"),
      axis.text = element_text(colour = "black"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      legend.key = element_blank(),
      plot.tag = element_text(face = "bold", size = 15)
    )
}

save_panel2 <- function(p, name, w = 6, h = 4, dpi = 300) {
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = w, height = h,
         units = "in", device = cairo_pdf)
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = w, height = h,
         units = "in", dpi = dpi, bg = "white")
  invisible(NULL)
}

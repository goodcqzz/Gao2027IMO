# =============================================================================
# 00_common.R  --  shared paths, palettes and helpers for Figure 3
# =============================================================================
CODE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})
FIG_DIR <- normalizePath(file.path(CODE_DIR, ".."))
SRC_DIR <- file.path(FIG_DIR, "source_data")
POP_DIR <- file.path(SRC_DIR, "pop")        # population-genetics inputs (D-F)
OUT_DIR <- file.path(FIG_DIR, "figure")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(readxl)
  library(ggrepel)
  library(patchwork)
})

# variant-type colours used across Figure 3 (A-C)
TYPE_COL <- c(SV = "#e77381", INDEL = "#85C8BD", SNP = "#80b1d3")

# population groups used in D-F and their colours (iTOL TREE_COLORS dataset
# source_data/pop/tree_anno_iTOL.txt; the same colours are used in the PCA)
GROUP_LEVELS <- c("Native", "Com_Bro", "Com_Fancy", "Com_Dual", "Com_lay", "Wild")
GROUP_COL <- c(Native = "#00468B", Com_Bro = "#0099B4", Com_Fancy = "#925E9F",
               Com_Dual = "#FDAF91", Com_lay = "#42B540", Wild = "#e77381",
               Mixed = "grey25")
# display names
GROUP_LABEL <- c(Native = "Native", Com_Bro = "Com_Bro", Com_Fancy = "Com_Fan",
                 Com_Dual = "Com_Dual", Com_lay = "Com_lay", Wild = "Wild")

save_panel3 <- function(p, name, w = 6, h = 4, dpi = 300) {
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = w, height = h,
         units = "in", device = cairo_pdf)
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = w, height = h,
         units = "in", dpi = dpi, bg = "white")
  invisible(NULL)
}

# blend hex colours over white (the "99" alpha suffix of the palette)
over_white <- function(hex, alpha = 0.6) {
  v <- col2rgb(hex)
  out <- round(alpha * v + (1 - alpha) * 255)
  rgb(out[1, ], out[2, ], out[3, ], maxColorValue = 255)
}

# =============================================================================
# 00_theme.R  --  shared theme, palettes and output helpers
# Benchmark figure for ChickenSVA lcWGS imputation (chr5, v8.8)
# Style: bold black Arial, white panel, thin black border, no grid.
# =============================================================================
suppressMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(data.table)
  library(scales)
  library(ggrepel)
  library(ggh4x)
  library(ragg)
  library(systemfonts)
})

if (!exists("CODE_DIR")) {
  CODE_DIR <- local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    if (length(f)) dirname(normalizePath(f[1])) else getwd()
  })
}
FIG_DIR <- normalizePath(file.path(CODE_DIR, ".."))
RAW_DIR <- file.path(FIG_DIR, "raw")        # per-site benchmark tables (data release, see raw/README.md)
SRC_DIR <- file.path(FIG_DIR, "source_data")  # small per-sample tables and summaries
DATD    <- file.path(FIG_DIR, "derived")    # plotting-ready tables
OUTD    <- file.path(FIG_DIR, "figure")     # output figures
TABD    <- file.path(FIG_DIR, "tables")
BASE    <- RAW_DIR
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUTD, "panels"), showWarnings = FALSE, recursive = TRUE)
dir.create(DATD, showWarnings = FALSE, recursive = TRUE)
dir.create(TABD, showWarnings = FALSE, recursive = TRUE)

# ---- ordering ---------------------------------------------------------------
CLASS  <- c("SNP", "INDEL", "SV")
METRIC <- c("GC", "NRC", "Dosage_R2")
BIN_LAB <- c("<0.5", "0.5-0.7", "0.7-0.9", "0.9-1")
MET_LAB <- c(GC = "GC", NRC = "NRC", Dosage_R2 = "R\u00b2")

# ---- palettes ---------------------------------------------------------------
# metric colours: GC blue, NRC amber, dosage R2 magenta
MET_COL <- c(GC = "#0072B2", NRC = "#E69F00", Dosage_R2 = "#CC79A7")
# variant-class colours (Dark2-like; used where class, not metric, is the colour)
CLS_COL <- c(SNP = "#1B7837", INDEL = "#D95F02", SV = "#7570B3")
# site-quality bins: red -> orange -> light blue -> deep blue
BIN_COL <- c("<0.5" = "#B2182B", "0.5-0.7" = "#EF8A62",
             "0.7-0.9" = "#67A9CF", "0.9-1" = "#2166AC")
# yellow-green-blue ramp for the D/J heatmaps
HEAT_COL <- c("#ffffd9", "#eff8b5", "#d0ecb3", "#97d6b8", "#5dc0bf",
              "#30a5c2", "#1e80b8", "#2253a3", "#21318c", "#081d58")

INK <- "black"
GRY <- "#8C8C8C"
LGY <- "#D9D9D9"

# ---- theme ------------------------------------------------------------------
theme_R <- function(base = 8, family = "Arial") {
  theme_classic(base_size = base, base_family = family) +
    theme(
      text = element_text(colour = INK, face = "bold", family = family),
      axis.text = element_text(colour = INK, face = "bold", family = family,
                               size = base - 0.5),
      axis.title = element_text(colour = INK, face = "bold", family = family,
                                size = base),
      axis.ticks = element_line(colour = INK, linewidth = 0.25),
      axis.ticks.length = unit(1.0, "mm"),
      axis.minor.ticks.length = unit(0.6, "mm"),
      panel.background = element_rect(fill = "white", colour = NA),
      panel.border = element_rect(colour = INK, fill = NA, linewidth = 0.30),
      axis.line = element_blank(),
      panel.grid = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(face = "bold", family = family, size = base - 0.8),
      legend.title = element_text(face = "bold", family = family, size = base - 0.4),
      legend.key.size = unit(3.4, "mm"),
      legend.spacing.x = unit(1.2, "mm"),
      legend.spacing.y = unit(0.6, "mm"),
      strip.background = element_rect(fill = "white", colour = INK, linewidth = 0.30),
      strip.text = element_text(face = "bold", colour = INK, family = family,
                                size = base - 0.5),
      plot.margin = margin(1.5, 2.0, 1.5, 1.5, "mm"),
      plot.tag = element_text(face = "bold", family = family, size = 12,
                              colour = INK),
      plot.tag.position = c(0, 1)
    )
}

theme_donut <- function(base = 8, family = "Arial") {
  theme_void(base_size = base, base_family = family) +
    theme(
      text = element_text(colour = INK, face = "bold", family = family),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", colour = INK, family = family,
                                size = base - 0.5),
      legend.text = element_text(face = "bold", family = family, size = base - 0.8),
      legend.title = element_blank(),
      legend.key.size = unit(3.0, "mm"),
      legend.spacing.x = unit(1.0, "mm"),
      plot.margin = margin(0.5, 1.0, 0.5, 0.5, "mm"),
      plot.tag = element_text(face = "bold", family = family, size = 12,
                              colour = INK),
      plot.tag.position = c(0, 1)
    )
}

# ---- output -----------------------------------------------------------------
save_panel <- function(p, name, w, h, dpi = 450, tag = NULL) {
  if (!is.null(tag)) p <- p + labs(tag = tag)
  ggsave(file.path(OUTD, "panels", paste0(name, ".pdf")), p,
         width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path(OUTD, "panels", paste0(name, ".png")), p,
         width = w, height = h, units = "mm", dpi = dpi, device = ragg::agg_png,
         bg = "white")
  invisible(NULL)
}

save_main <- function(p, name, w, h, dpi = 500) {
  ggsave(file.path(OUTD, paste0(name, ".pdf")), p,
         width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path(OUTD, paste0(name, ".png")), p,
         width = w, height = h, units = "mm", dpi = dpi, device = ragg::agg_png,
         bg = "white")
  invisible(NULL)
}

# small helper: format a proportion as a 0-100 percentage
pct1 <- function(x) sprintf("%.1f", 100 * x)

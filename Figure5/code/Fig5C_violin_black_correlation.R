#!/usr/bin/env Rscript
# =====================================================================================================
# Figure 5C | genotype-phenotype association (violin plots)
# -----------------------------------------------------------------------------------------------------
# One violin panel each for INS_213 and Lead_SNP, with genotype dosage 0 / 1 / 2 on the x axis.
# * Black Arial Bold text, black panel borders / axes, white background, no grid.
# * The dashed black diagonal is the linear regression of phenotype on allele dosage
#   (the standard additive-model correlation line); Pearson r and R^2 are printed in-panel.
# * Pairwise Welch t-test brackets: * < 0.05, ** < 0.01, *** < 0.001; ns = not significant.
# * Individual birds are shown as jittered black points; a narrow white boxplot marks the median/IQR.
#
# Usage (from RStudio or a terminal):
#   Rscript Fig5C_violin_black_correlation.R \
#       /path/to/fig5C_data.tsv /path/to/output_dir [SC12]
# With no arguments it reads ./fig5C_data.tsv and writes beside it. The phenotype column
# is SC12 (shank circumference at 12 weeks; values are log10 as plotted on the y axis).
# =====================================================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args     <- commandArgs(trailingOnly = TRUE)
data_file <- if (length(args) >= 1L) args[[1L]] else "fig5C_data.tsv"
out_dir   <- if (length(args) >= 2L) args[[2L]] else dirname(normalizePath(data_file))
phenos    <- if (length(args) >= 3L) args[seq.int(3L, length(args))] else "SC12"

if (!file.exists(data_file)) stop("Data file not found: ", data_file, call. = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dat <- read.delim(data_file, stringsAsFactors = FALSE, na.strings = c("NA", ""), check.names = FALSE)

FONT    <- "Arial"
GROUP_FILL <- c(`0` = "#5B9AC6", `1` = "#FF9F40", `2` = "#66B962")
FIG_W_MM <- 90
FIG_H_MM <- 160
DPI      <- 600
JITTER_SEED <- 20261214L
VARIANTS <- c("INS_213", "Lead_SNP")

# Format "ANOVA P = 7.72 × 10^-6" as an all-bold Arial plotmath expression.
# Numbers are inserted as strings so the PDF embeds Arial-BoldMT only (not ArialMT/SymbolMT).
p_expr <- function(p) {
  e <- floor(log10(p))
  m <- p / 10^e
  parse(text = sprintf('bold("ANOVA P = %s × " * bold("10")^bold("%d"))',
                       formatC(m, format = "f", digits = 2L), as.integer(e)))[[1L]]
}

stars <- function(p) {
  ifelse(p < 1e-4, "****", ifelse(p < 1e-3, "***",
         ifelse(p < 1e-2, "**", ifelse(p < 0.05, "*", "ns"))))
}

pub_theme <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(
      text             = element_text(family = FONT, face = "bold", colour = "black"),
      panel.background = element_rect(fill = "white", colour = NA),
      panel.border     = element_rect(fill = NA, colour = "black", linewidth = 0.30),
      axis.line        = element_blank(),
      panel.grid       = element_blank(),
      axis.ticks       = element_line(colour = "black", linewidth = 0.28),
      axis.ticks.length = unit(1.0, "mm"),
      axis.text.x      = element_text(family = FONT, face = "bold", colour = "black",
                                      size = 7, lineheight = 0.85, margin = margin(t = 1.5)),
      axis.text.y      = element_text(family = FONT, face = "bold", colour = "black", size = 7),
      axis.title.y     = element_text(family = FONT, face = "bold", colour = "black",
                                      size = 8, margin = margin(r = 2.5)),
      plot.title       = element_text(family = FONT, face = "bold", colour = "black",
                                      size = 8.5, hjust = 0.5, margin = margin(b = 1)),
      plot.subtitle    = element_text(family = FONT, face = "bold", colour = "black",
                                      size = 7.5, hjust = 0.5, margin = margin(b = 3.5)),
      plot.margin      = margin(t = 8, r = 4, b = 3, l = 3)
    )
}

panel_plot <- function(d, pheno, variant) {
  x <- data.frame(
    y = as.numeric(d[[pheno]]),
    G = factor(d[[variant]], levels = c("0", "1", "2"))
  )
  x <- x[!is.na(x$y) & !is.na(x$G), , drop = FALSE]

  fit   <- lm(y ~ as.numeric(G), data = x)
  b0    <- unname(coef(fit)[1L])
  b1    <- unname(coef(fit)[2L])
  r_val <- cor(x$y, as.numeric(x$G))
  r2    <- summary(fit)$r.squared
  aov_p <- summary(aov(y ~ G, data = x))[[1L]][["Pr(>F)"]][1L]
  n     <- table(x$G)

  pw <- function(a, b) t.test(x$y[x$G == a], x$y[x$G == b])$p.value
  pair_p <- c(pw("0", "1"), pw("0", "2"), pw("1", "2"))

  span <- diff(range(x$y))
  lo   <- floor((min(x$y) - 0.04 * span) * 20) / 20
  yb1  <- max(x$y) + 0.06 * span
  yb2  <- yb1 + 0.10 * span
  hi   <- yb2 + 0.07 * span

  br <- data.frame(
    x    = c(1, 1, 2),
    xend = c(2, 3, 3),
    y    = c(yb1, yb2, yb1),
    label = stars(pair_p)
  )
  tip <- 0.015 * (hi - lo)

  # Bracket segments: horizontal line plus the two short vertical tips.
  segments_long <- rbind(
    data.frame(x = br$x, xend = br$xend, y = br$y, yend = br$y),
    data.frame(x = br$x, xend = br$x, y = br$y, yend = br$y - tip),
    data.frame(x = br$xend, xend = br$xend, y = br$y, yend = br$y - tip)
  )

  xlabs <- sprintf("%s\n(n = %d)", levels(x$G), as.integer(n))

  p <- ggplot(x, aes(x = G, y = y)) +
    geom_violin(aes(fill = G), width = 0.78, scale = "width", trim = TRUE,
                adjust = 1, colour = "black", linewidth = 0.35) +
    geom_abline(intercept = b0, slope = b1, linetype = "dashed",
                colour = "black", linewidth = 0.50) +
    geom_boxplot(width = 0.12, fill = "white", colour = "black", linewidth = 0.32,
                 outlier.shape = NA, fatten = 1.8) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = JITTER_SEED),
               size = 0.48, colour = "black", alpha = 0.38, stroke = 0) +
    geom_segment(data = segments_long,
                 aes(x = x, xend = xend, y = y, yend = yend),
                 inherit.aes = FALSE, colour = "black", linewidth = 0.25) +
    geom_text(data = br, aes(x = (x + xend) / 2, y = y + 0.022 * (hi - lo), label = label),
              inherit.aes = FALSE, family = FONT, fontface = "bold",
              colour = "black", size = 7.2 / .pt) +
    annotate("text", x = 3.33, y = lo + 0.055 * (hi - lo),
             label = sprintf("r = %.3f; R² = %.3f", r_val, r2),
             hjust = 1, family = FONT, fontface = "bold", colour = "black",
             size = 7 / .pt) +
    scale_fill_manual(values = GROUP_FILL, guide = "none") +
    scale_x_discrete(labels = xlabs, drop = FALSE) +
    scale_y_continuous(breaks = seq(ceiling(lo * 2) / 2, floor(hi * 2) / 2, by = 0.5)) +
    coord_cartesian(xlim = c(0.5, 3.5), ylim = c(lo, hi), expand = FALSE, clip = "off") +
    labs(
      title    = variant,
      subtitle = p_expr(aov_p),
      x        = NULL,
      y        = parse(text = 'bold(log[bold("10")] * "(" * P * ")")')[[1L]]
    ) +
    pub_theme(8)

  attr(p, "stats") <- data.frame(
    phenotype = pheno,
    variant   = variant,
    n0 = as.integer(n[["0"]]), n1 = as.integer(n[["1"]]), n2 = as.integer(n[["2"]]),
    mean0 = mean(x$y[x$G == "0"]), mean1 = mean(x$y[x$G == "1"]), mean2 = mean(x$y[x$G == "2"]),
    sd0 = sd(x$y[x$G == "0"]), sd1 = sd(x$y[x$G == "1"]), sd2 = sd(x$y[x$G == "2"]),
    anova_P = aov_p, pearson_r = r_val, R2 = r2,
    p_0_1 = pair_p[1L], p_0_2 = pair_p[2L], p_1_2 = pair_p[3L],
    stringsAsFactors = FALSE
  )
  p
}

for (pheno in phenos) {
  if (!pheno %in% names(dat)) stop("Phenotype column not found: ", pheno, call. = FALSE)
  d <- dat[!is.na(dat[[pheno]]), , drop = FALSE]
  for (v in VARIANTS) {
    if (!v %in% names(d)) stop("Genotype column not found: ", v, call. = FALSE)
  }
  plots <- lapply(VARIANTS, function(v) panel_plot(d, pheno, v))
  plots[[1L]] <- plots[[1L]] +
    labs(tag = "(C)") +
    theme(
      plot.tag = element_text(family = FONT, face = "bold", colour = "black", size = 9.5),
      plot.tag.position = c(0, 1)
    )

  fig <- (plots[[1L]] / plots[[2L]]) +
    plot_layout(heights = c(1, 1))

  stem <- file.path(out_dir, paste0("Fig5C_", pheno, "_violin_black"))
  ggsave(paste0(stem, ".pdf"), fig, width = FIG_W_MM, height = FIG_H_MM,
         units = "mm", device = cairo_pdf)
  ggsave(paste0(stem, ".png"), fig, width = FIG_W_MM, height = FIG_H_MM,
         units = "mm", dpi = DPI, device = ragg::agg_png, bg = "white")

  stats <- do.call(rbind, lapply(plots, attr, which = "stats"))
  num <- setdiff(names(stats), c("phenotype", "variant"))
  stats[num] <- lapply(stats[num], formatC, format = "g", digits = 4)
  write.table(stats, paste0(stem, "_stats.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE)
  cat("Wrote", paste0(stem, ".pdf"), "and", paste0(stem, ".png"), "\n")
}

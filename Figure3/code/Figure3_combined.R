# =============================================================================
# Figure3_combined.R  --  assemble Figure 3 (A-F)
#
#   A (rose)   B (MAF)    C (chromosomes, full height)
#   D (tree)   E (PCA)    C
#   F (ADMIXTURE, K = 2-6)          C
#
# Sources code/Figure3_panels.R (A-C) and code/Figure3_pop.R (D-F), which also
# write the single-panel files; this script only adds the composite.
# Output: figure/Figure3_combined.pdf/.png
# =============================================================================
CODE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(CODE_DIR, "Figure3_panels.R"))
source(file.path(CODE_DIR, "Figure3_pop.R"))

tag_theme <- theme(plot.tag = element_text(face = "bold", size = 15))
pA <- (p3A + labs(tag = "A") + tag_theme) &
  theme(plot.margin = margin(4, 4, 4, 4, "pt"))
pB <- (p3B + labs(tag = "B") + tag_theme) &
  theme(plot.margin = margin(4, 4, 4, 4, "pt"), legend.text = element_text(size = 8),
        axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 8),
        axis.title = element_text(size = 9))
pC <- (p3C + labs(tag = "C") + tag_theme) &
  theme(plot.margin = margin(4, 4, 4, 4, "pt"), axis.text.y = element_text(size = 6),
        axis.text.x = element_text(size = 7), axis.title = element_text(size = 9))
# the circular tree is wrapped as an atomic element so that patchwork does not
# shrink it to the (shorter) panel height of the PCA next to it
pD_ <- wrap_elements(full = (pD + labs(tag = "D") + tag_theme) &
                        theme(plot.margin = margin(2, 2, 2, 2, "pt"),
                              plot.tag.position = c(0.02, 1)))
pE_ <- (pE + labs(tag = "E") + tag_theme) &
  theme(plot.margin = margin(2, 2, 2, 2, "pt"), legend.text = element_text(size = 7),
        axis.text = element_text(size = 8), axis.title = element_text(size = 9))
pF_ <- (pF + labs(tag = "F") + tag_theme) &
  theme(plot.margin = margin(2, 2, 2, 2, "pt"), axis.text.x = element_text(size = 7),
        strip.text.y = element_text(size = 7))

row_top  <- (pA | pB) + plot_layout(widths = c(1, 1.15))
row_mid  <- (pD_ | pE_) + plot_layout(widths = c(1.15, 1))
left <- row_top / row_mid / pF_ + plot_layout(heights = c(0.95, 1.5, 1.1))
fig3 <- (left | pC) + plot_layout(widths = c(1.6, 1))
save_panel3(fig3, "Figure3_combined", w = 13, h = 10, dpi = 400)
cat("Figure 3 composite saved to", OUT_DIR, "
")

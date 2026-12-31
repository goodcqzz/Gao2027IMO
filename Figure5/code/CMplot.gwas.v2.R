#!/usr/bin/env Rscript
# =============================================================================
# CMplot.gwas.v2.R  --  generic Manhattan + QQ plot for a GWAS summary table
#                        (used for Figure 5A; one track per imputation resource)
#
# Usage:
#   Rscript CMplot.gwas.v2.R <gwas_table> <P_threshold> <output_tag> [out_dir]
#
#   gwas_table    tab-delimited with header: Chr_bp  Chr  bp  p   (p = raw P value;
#                 the script passes LOG10 = TRUE, so CMplot draws -log10(P))
#   P_threshold   genome-wide threshold, e.g. 1e-5 (drawn as a horizontal line)
#   output_tag    prefix of the output files (CMplot `file.name`), e.g. p12
#   out_dir       optional output directory; default = current directory
#
# Outputs (CMplot naming):
#   Rect_Manhtn.<output_tag>.pdf     Manhattan plot (20 x 5 in, 300 dpi)
#   QQplot.<output_tag>qq.pdf        QQ plot
#
# Requires: CMplot (install.packages("CMplot"))
#
# Figure 5A consists of four such tracks: WGS, 40K SNP chip before imputation,
# lcWGS, and 40K SNP chip after imputation. Only the small chip-raw table
# (source_data/raw-chip-gwas.txt, 36,707 SNPs) is bundled with the repository;
# the other three summary tables are too large and are available on request.
# =============================================================================
library(CMplot)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript CMplot.gwas.v2.R <gwas_table> <P_threshold> <output_tag> [out_dir]")
}
data_file <- normalizePath(args[[1]], mustWork = TRUE)
p_threshold <- as.numeric(args[[2]])
tag <- args[[3]]
if (length(args) >= 4) {
  dir.create(args[[4]], showWarnings = FALSE, recursive = TRUE)
  setwd(args[[4]])
}

x <- read.table(data_file, sep = "\t", header = TRUE)

# Manhattan
CMplot(x, plot.type = "m", LOG10 = TRUE, threshold = c(p_threshold),
       ylab = expression(-log[10](p)), ylim = NULL,
       col = c("#BC3C29FF", "#0072B5FF"),
       width = 20, height = 5, file = "pdf", file.name = tag, dpi = 300,
       file.output = TRUE, verbose = TRUE)

# QQ
CMplot(x, plot.type = "q", file = "pdf", file.name = paste0(tag, "qq"),
       file.output = TRUE)

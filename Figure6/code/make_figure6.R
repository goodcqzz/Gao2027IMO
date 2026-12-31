# ============================================================================
# make_figure6.R
# Re-generate Figure 6 panels D, E, F using real data (ChickenSVA manuscript)
#
# 数据来源:
#   - Table_S4.xlsx        : Top 50 SV loci  -> Figure 6D
#   - 18_1585822_DEL.xlsx  : 92 品种 x top-2 SV 频率 -> Figure 6E / 6F
#
# 依赖包 (运行前先安装):
#   install.packages(c("readxl", "dplyr", "tidyr", "ggplot2", "ggrepel",
#                      "ggridges", "scales", "patchwork"))
#
# 运行方式:
#   Rscript make_figure6.R          # 命令行直接运行
#   source("make_figure6.R")        # 在 RStudio 中运行 (interactive 自动执行)
#
# 输出 (300 dpi):
#   Figure6D_Manhattan.pdf / .png
#   Figure6E_Scatter.pdf    / .png
#   Figure6F_Ridge.pdf      / .png
#   Figure6_D_E_F.pdf       / .png   (组合图)
# ============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggridges)
library(scales)
library(patchwork)

# ---------------------------------------------------------------------------
# 0. 全局设置
# ---------------------------------------------------------------------------
CODE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})
FIG_DIR  <- normalizePath(file.path(CODE_DIR, ".."))
SRC_DIR  <- file.path(FIG_DIR, "source_data")
OUT_DIR  <- file.path(FIG_DIR, "figure")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
setwd(OUT_DIR)
S4_FILE   <- file.path(SRC_DIR, "Table_S4_Top50_SV_loci.xlsx")
TOP2_FILE <- file.path(SRC_DIR, "18_1585822_DEL.xlsx")

# 六个鸡群配色 (与稿件 Figure 6 一致)
GROUP_COLORS <- c(
  "Broiler" = "#E64B35",
  "Layer"   = "#F39B7F",
  "Dual"    = "#4DBBD5",
  "Fancy"   = "#F2C037",
  "Native"  = "#6A3D9A",
  "Wild"    = "#3A7D44"
)
GROUP_ORDER <- c("Broiler", "Layer", "Dual", "Fancy", "Native", "Wild")

# GRCg7b 近似染色体长度 (Mb) —— 用于 Figure 6D 的 X 轴物理排布
CHR_LEN_MB <- c(
  "1" = 200,  "2" = 155,  "3" = 113,  "4" = 95,  "5" = 60,
  "6" = 38,   "7" = 38,   "8" = 31,   "9" = 24,  "10" = 21,
  "11" = 21,  "12" = 20,  "13" = 18,  "14" = 16, "15" = 13,
  "16" = 0.4, "17" = 11,  "18" = 11,  "19" = 10, "20" = 14,
  "21" = 7,   "22" = 5,   "23" = 6,   "24" = 6,  "25" = 4,
  "26" = 5,   "27" = 5,   "28" = 5,   "29" = 0,  "30" = 1.5,
  "31" = 1.7, "32" = 0.1, "33" = 0.1, "Z" = 73, "W" = 0
)

theme_pub <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border     = element_rect(linewidth = 0.8),
      axis.line        = element_line(colour = "black"),
      axis.text        = element_text(colour = "black"),
      legend.background = element_blank(),
      legend.key       = element_blank()
    )
}

save_pub <- function(p, basename) {
  ggsave(paste0(basename, ".pdf"), p, width = 10, height = 4, units = "in",
         dpi = 300)
  ggsave(paste0(basename, ".png"), p, width = 10, height = 4, units = "in",
         dpi = 300)
  cat("  saved:", basename, "\n")
}

# ---------------------------------------------------------------------------
# 1. 读取 Table_S4 (Top 50 SV loci)
# ---------------------------------------------------------------------------
load_top50 <- function() {
  df <- read_excel(S4_FILE, sheet = 1, skip = 2,
                   col_names = c("rank", "sv_id", "chromosome", "position",
                                 "sv_type", "gene", "correlation",
                                 "p_value", "fdr"))
  df <- df %>%
    filter(!is.na(rank) & !is.na(sv_id)) %>%
    mutate(chromosome = as.character(chromosome),
           p_value = as.numeric(p_value),
           fdr = as.numeric(fdr))
  df
}

# ---------------------------------------------------------------------------
# 2. 读取 18_1585822_DEL.xlsx (92 品种 x top-2 位点频率)
# ---------------------------------------------------------------------------
load_top2 <- function() {
  df <- read_excel(TOP2_FILE, sheet = 1,
                   col_names = c("breed", "label", "group1", "group2",
                                 "pav503", "pav326"))
  # 过滤元数据占位行 / 空行 (ID/Chr/POS/... 与无 group2 标签的行)
  df <- df %>%
    filter(!is.na(breed),
           !breed %in% c("ID", "Chr", "POS", "End", "REF", "ALT",
                         "SV_Type", "Region", "Gene", "Mean_fre"),
           !is.na(label), !is.na(group1), !is.na(group2)) %>%
    # 元数据行会使列被推断为字符型, 强制转 numeric
    mutate(pav503 = as.numeric(pav503),
           pav326 = as.numeric(pav326),
           group  = group2)
  df
}

# ---------------------------------------------------------------------------
# 3. Figure 6D — Top-50 Manhattan-style 散点图
# ---------------------------------------------------------------------------
make_x_positions <- function(df) {
  # 染色体顺序: 1..33, Z (等宽排布, 不再按物理长度)
  chrom_order <- names(CHR_LEN_MB)
  chrom_order <- chrom_order[chrom_order %in% unique(df$chromosome)]
  chrom_order <- c(chrom_order[!chrom_order %in% c("Z", "W")],
                   chrom_order[chrom_order %in% c("Z", "W")])
  n <- length(chrom_order)

  # 每条染色体等宽 = 1, 间隔 0.25
  chr_meta <- data.frame(
    chromosome = chrom_order,
    x0      = seq(0, by = 1.25, length.out = n),
    xcenter = seq(0, by = 1.25, length.out = n) + 0.5,
    stringsAsFactors = FALSE
  )
  total_len <- max(chr_meta$x0) + 1

  df <- df %>% left_join(chr_meta, by = "chromosome")
  df <- df %>% mutate(
    # position 在染色体内的相对位置, 钳到 [0.05, 0.95] 避免顶格
    len_mb = CHR_LEN_MB[chromosome],
    frac = pmin(pmax(position / (len_mb * 1e6), 0.05), 0.95),
    x = x0 + frac
  )
  list(df = df, chr_meta = chr_meta, total_len = total_len)
}

plot_figure6D <- function(df_top50) {
  out <- make_x_positions(df_top50)
  df  <- out$df
  chr_meta <- out$chr_meta

  df <- df %>% mutate(
    neglogp  = -log10(p_value),
    sv_type2 = factor(sv_type, levels = c("DEL", "INS"))
  )

  p <- ggplot(df, aes(x = x, y = neglogp)) +
    # 染色体分隔线
    geom_vline(data = chr_meta, aes(xintercept = x0),
               colour = "grey90", linewidth = 0.4) +
    # 散点: 颜色 = correlation, 形状 = SV 类型
    geom_point(aes(fill = correlation, shape = sv_type2),
               size = 2.6, colour = "black", stroke = 0.25) +
    scale_shape_manual(values = c("DEL" = 21, "INS" = 24),
                       name = "SV type") +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                         midpoint = 0, limits = c(-0.72, 0.72),
                         name = "Correlation") +
    # 高亮 top-2 位点
    geom_point(data = df %>% filter(rank %in% c(1, 2)),
               shape = 21, size = 5.5, fill = NA, colour = "black",
               stroke = 1.2) +
    geom_label_repel(
      data = df %>% filter(rank %in% c(1, 2)) %>%
        mutate(tag = ifelse(rank == 1, "PAV_503 (MYOCD)", "PAV_326 (GAS7)")),
      aes(label = tag), size = 3.2, fontface = "bold",
      box.padding = 0.6, seed = 42, fill = "white", max.overlaps = 10
    ) +
    # 染色体数字标签放各区段中间 (X 轴刻度)
    scale_x_continuous(limits = c(-0.6, out$total_len + 0.6),
                       breaks = chr_meta$xcenter,
                       labels = chr_meta$chromosome,
                       expand = c(0, 0)) +
    scale_y_continuous(limits = c(6, 16), breaks = seq(6, 16, 2)) +
    labs(x = "Chromosome", y = expression(-log[10](P))) +
    theme_pub() +
    theme(axis.text.x = element_text(size = 8.5, colour = "black"),
          legend.position = "bottom",
          legend.direction = "horizontal")

  save_pub(p, file.path(OUT_DIR, "Figure6D_Manhattan"))
  p
}

# ---------------------------------------------------------------------------
# 4. Figure 6E — top-2 位点联合频率散点图
# ---------------------------------------------------------------------------
plot_figure6E <- function(df_top2) {
  # 气泡大小映射两位点平均频率 (联合频率越高气泡越大)
  df <- df_top2 %>%
    mutate(group     = factor(group, levels = GROUP_ORDER),
           mean_freq = (pav326 + pav503) / 2)

  # 标注代表性品种
  hl <- df %>% filter(breed %in% c("White Plymouth Rock", "Cornish", "Cobb"))

  p <- ggplot(df, aes(y = pav326, x = pav503, colour = group,
                      size = mean_freq)) +
    # x = pav503 = 18_1585822_DEL (MYOCD; high in broilers, rho = +0.71 with body
    # weight), y = pav326 = 18_908142_INS (GAS7; rho = -0.71)
    geom_abline(slope = 1, intercept = 0, linetype = "dotted",
                colour = "grey60", linewidth = 0.6) +
    geom_jitter(width = 0.012, height = 0.012, alpha = 0.8) +
    geom_text_repel(data = hl, aes(label = breed, size = NULL), size = 3,
                    colour = "black", seed = 7, max.overlaps = 10) +
    scale_colour_manual(values = GROUP_COLORS) +
    scale_size_continuous(range = c(1.2, 8.5), name = "Mean freq.",
                          breaks = c(0.2, 0.4, 0.6)) +
    scale_x_continuous(limits = c(-0.03, 1.05), breaks = seq(0, 1, 0.25)) +
    scale_y_continuous(limits = c(-0.03, 1.05), breaks = seq(0, 1, 0.25)) +
    labs(x = "Frequency of PAV_503 (MYOCD, chr18:1,585,822 DEL)",
         y = "Frequency of PAV_326 (GAS7, chr18:908,142 INS)",
         colour = NULL) +
    # 图例: Mean freq. 在前 (上方一行), Group 在后 (下方一行),
    # Group 图例点大小统一, 避免被 size scale 影响
    guides(colour = guide_legend(override.aes = list(size = 3.5),
                                 order = 2),
           size   = guide_legend(order = 1)) +
    theme_pub() +
    theme(legend.position = "bottom",
          legend.box      = "vertical",
          legend.spacing.y = unit(0.1, "cm"))

  ggsave(file.path(OUT_DIR, "Figure6E_Scatter.pdf"), p,
         width = 6.0, height = 5.4, units = "in", dpi = 300)
  ggsave(file.path(OUT_DIR, "Figure6E_Scatter.png"), p,
         width = 6.0, height = 5.4, units = "in", dpi = 300)
  cat("  saved: Figure6E_Scatter\n")
  p
}


# ---------------------------------------------------------------------------

# 5. Figure 6F — 六鸡群 x 两位点 ridge 密度图
# ---------------------------------------------------------------------------
plot_figure6F <- function(df_top2) {
  df <- df_top2 %>%
    mutate(group = factor(group, levels = GROUP_ORDER)) %>%
    pivot_longer(c(pav326, pav503), names_to = "locus", values_to = "freq") %>%
    mutate(locus = factor(locus,
                          levels = c("pav326", "pav503"),
                          labels = c("PAV_326 (GAS7)", "PAV_503 (MYOCD)")))

  p <- ggplot(df, aes(x = freq, y = group, fill = group)) +
    geom_density_ridges(alpha = 0.8, scale = 0.9, rel_min_height = 0.01,
                        colour = "white", linewidth = 0.3) +
    scale_fill_manual(values = GROUP_COLORS) +
    scale_x_continuous(limits = c(-0.02, 1.05), breaks = seq(0, 1, 0.25)) +
    facet_wrap(~ locus, ncol = 2, scales = "free_x") +
    labs(x = "Frequency", y = NULL, fill = NULL) +
    theme_pub() +
    theme(legend.position = "none",
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"))

  ggsave(file.path(OUT_DIR, "Figure6F_Ridge.pdf"), p,
         width = 8.4, height = 4.6, units = "in", dpi = 300)
  ggsave(file.path(OUT_DIR, "Figure6F_Ridge.png"), p,
         width = 8.4, height = 4.6, units = "in", dpi = 300)
  cat("  saved: Figure6F_Ridge\n")
  p
}

# ---------------------------------------------------------------------------
# 6. 组合图 Figure 6 D/E/F
# ---------------------------------------------------------------------------
plot_composite <- function(pD, pE, pF) {
  # 子图编号 D / E / F
  pD <- pD + labs(tag = "D")
  pE <- pE + labs(tag = "E")
  pF <- pF + labs(tag = "F")

  # 拼接: D 全宽一行, E + F 并排一行
  p <- pD / (pE | pF) + plot_layout(heights = c(1, 1.15))
  ggsave(file.path(OUT_DIR, "Figure6_D_E_F.pdf"), p,
         width = 10, height = 9, units = "in", dpi = 300)
  ggsave(file.path(OUT_DIR, "Figure6_D_E_F.png"), p,
         width = 10, height = 9, units = "in", dpi = 300)
  cat("  saved: Figure6_D_E_F\n")
  p
}

# ---------------------------------------------------------------------------
# 7. Main
# ---------------------------------------------------------------------------
main <- function() {
  cat("-> loading Top50 ...\n")
  df_top50 <- load_top50()
  cat("   loci:", nrow(df_top50), "\n")

  cat("-> loading top-2 frequencies ...\n")
  df_top2 <- load_top2()
  cat("   breeds:", nrow(df_top2), "\n")
  print(table(df_top2$group2))

  cat("-> Figure 6D (Manhattan)\n")
  pD <- plot_figure6D(df_top50)

  cat("-> Figure 6E (scatter)\n")
  pE <- plot_figure6E(df_top2)

  cat("-> Figure 6F (ridge)\n")
  pF <- plot_figure6F(df_top2)

  cat("-> Composite Figure 6 D/E/F\n")
  plot_composite(pD, pE, pF)

  cat("done.\n")
}

if (interactive() || identical(Sys.getenv("RUN_MAIN"), "1")) {
  main()
}


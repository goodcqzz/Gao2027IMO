# =============================================================================
# Figure3_pop.R  --  Figure 3 (D-F): population-genetic structure of the CCRP
#   D  neighbour-joining tree of the 78 breeds, drawn with ggtree from
#      breed_NJ_tree.nwk (the tree in the figure was rendered in iTOL from the
#      same file with the TREE_COLORS dataset source_data/pop/tree_anno_iTOL.txt)
#   E  PCA of the 2,063 samples (PC1 16.59 %, PC2 10.57 %)
#   F  ADMIXTURE ancestry proportions, K = 2-6 (2,063 samples, six groups)
#      (+ CV error curve K = 1-25 as a side output)
#
# Inputs (source_data/pop/):
#   breed_NJ_tree.nwk      78-tip NJ tree (popnjtree.nwk)              -> D
#   breed_Dm.genedist.txt  78 x 78 breed genetic distances (input of the NJ tree)
#   2063_pop_info.xlsx     breed metadata (ID, name, n, lat/long, group) -> D
#   2063_pca.eigenvec/.eigenval  PLINK/SMARTPCA output                   -> E
#   pop.sort.tsv           sample -> group (2,063 rows, ADMIXTURE order) -> F
#   Q/2063.12.16.autosome.LD.{2..6}.Q  ADMIXTURE Q matrices              -> F
#   ADMIXTURE_CVerror.txt  CV error K = 1-25                             -> F (side output)
# Outputs (figure/): Fig3D_breed_tree.*, Fig3E_PCA.*,
#                    Fig3F_ADMIXTURE.*, Fig3F_CVerror.*
# =============================================================================
CODE_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})
source(file.path(CODE_DIR, "00_common.R"))
suppressMessages({
  library(ape)
  library(ggtree)
  library(colorspace)
})

# ---------------------------------------------------------------------------
# D. circular NJ tree of the 78 breeds (ggtree)
# ---------------------------------------------------------------------------
tr_raw <- read.tree(file.path(POP_DIR, "breed_NJ_tree.nwk"))
info <- read_excel(file.path(POP_DIR, "2063_pop_info.xlsx"))
names(info) <- c("ID", "Breed", "N", "lat", "long", "Group3", "blank",
                 "Group", "Code", "NameCN")
info <- info %>%
  select(ID, Breed, N, lat, long, Group3, Group, NameCN) %>%
  mutate(Group = factor(Group, levels = GROUP_LEVELS))
stopifnot(Ntip(tr_raw) == 78, setequal(tr_raw$tip.label, info$ID))

# the Newick tree is unrooted (trifurcating root); root it on the wild outgroup
wild_tips <- info$ID[info$Group == "Wild"]
tr <- root(tr_raw, outgroup = wild_tips, resolve.root = TRUE)
stopifnot(Ntip(tr) == 78, is.rooted(tr))

# breed -> group; a node is assigned to a group when *all* its descendant tips
# belong to that group (iTOL "range" rule), otherwise it is "Mixed"
grp_of_tip <- setNames(as.character(info$Group), info$ID)
n_node <- Nnode(tr, internal.only = FALSE)
parent <- integer(n_node)
parent[tr$edge[, 2]] <- tr$edge[, 1]
cnt <- matrix(0, n_node, length(GROUP_LEVELS), dimnames = list(NULL, GROUP_LEVELS))
node_group <- rep(NA_character_, n_node)
for (t in seq_len(Ntip(tr))) {
  g <- grp_of_tip[tr$tip.label[t]]
  node_group[t] <- g
  cnt[t, g] <- 1
  a <- parent[t]
  while (a != 0) {
    cnt[a, g] <- cnt[a, g] + 1
    a <- parent[a]
  }
}
for (n in (Ntip(tr) + 1):n_node) {
  w <- which(cnt[n, ] > 0)
  if (length(w) == 1) node_group[n] <- GROUP_LEVELS[w]
}
node_group[is.na(node_group)] <- "Mixed"
node_df <- data.frame(node = seq_len(n_node),
                      node.group = factor(node_group, levels = c(GROUP_LEVELS, "Mixed")))
root_node <- setdiff(tr$edge[, 1], tr$edge[, 2])
stopifnot(length(root_node) == 1)

tree <- ggtree(tr, layout = "circular", branch.length = "none",
               aes(colour = node.group), linewidth = 1.1) %<+% node_df +
  scale_colour_manual(values = GROUP_COL, guide = "none") +
  theme_void(base_size = 11) +
  theme(aspect.ratio = 1, plot.margin = margin(0, 0, 0, 0))

# orientation: ggtree lays tips out counter-clockwise; mirror the circle and
# rotate it so that the Wild block starts at ~10:30 o'clock with the commercial
# clades down the left side. Internal nodes are re-placed on the circular mean
# of their children.
N_TIP <- Ntip(tr)
td <- tree$data
tip_rows <- which(td$isTip)
is_wild <- td$label[tip_rows] %in% wild_tips
# mirror: slot' = N + 1 - slot ; the Wild block then occupies the highest slots
td$y[tip_rows] <- N_TIP + 1 - td$y[tip_rows]
wild_slots <- sort(td$y[tip_rows][is_wild])
# the slot that should sit at 10:30 (135 deg): (s - 0.5) / N * 360 = 135
first_wild <- wild_slots[1]              # going counter-clockwise after Wild = Com_Bro side
ROT_SLOTS <- ((135 / 360 * N_TIP + 0.5) - first_wild) %% N_TIP
td$y[tip_rows] <- (td$y[tip_rows] + ROT_SLOTS - 0.5) %% N_TIP + 0.5
place_node <- function(n) {
  ky <- vapply(tr$edge[tr$edge[, 1] == n, 2], function(k) {
    if (k <= N_TIP) td$y[td$node == k] else place_node(k)
  }, numeric(1))
  a <- (ky - 0.5) / N_TIP * 2 * pi
  yv <- (atan2(mean(sin(a)), mean(cos(a))) / (2 * pi)) * N_TIP + 0.5
  if (yv < 0.5) yv <- yv + N_TIP
  td$y[td$node == n] <<- yv
  yv
}
invisible(place_node(root_node))
# text rotation for outward-reading tip labels (theta measured CCW from 3 o'clock)
td$angle[tip_rows] <- ((td$y[tip_rows] - 0.5) / N_TIP * 360) - 90
tree$data <- td

r_max <- max(td$x)
tip_df <- td %>%
  filter(isTip) %>%
  mutate(Group = factor(as.character(node.group), levels = GROUP_LEVELS))
ring_in  <- r_max * 1.06
ring_w   <- r_max * 0.075
tree_df  <- tip_df %>%
  mutate(x_end = ring_in, x_mid = ring_in + ring_w / 2)
ring_col <- setNames(over_white(GROUP_COL[GROUP_LEVELS], 0.6), GROUP_LEVELS)

pD_tree <- tree +
  geom_segment(data = tree_df, aes(x = x, xend = x_end, y = y, yend = y),
               linetype = "dashed", colour = "grey70", linewidth = 0.25,
               inherit.aes = FALSE) +
  geom_tile(data = tree_df,
            aes(x = x_mid, y = y, width = ring_w, height = 1, fill = Group),
            colour = "grey25", linewidth = 0.25, inherit.aes = FALSE) +
  geom_text(data = tree_df, aes(x = x_mid, y = y, label = label, angle = angle),
            size = 2.25, colour = "black", inherit.aes = FALSE) +
  geom_nodepoint(aes(subset = isTip, colour = node.group), size = 1.6) +
  geom_nodepoint(aes(subset = .data$node == root_node), size = 3.5,
                 colour = "black") +
  scale_fill_manual(values = ring_col, guide = "none")

# centre legend (two columns)
leg_df <- data.frame(Group = factor(GROUP_LEVELS, levels = GROUP_LEVELS),
                     col = c(1, 2, 1, 2, 1, 2),
                     row = c(3, 3, 2, 2, 1, 1))
p_leg <- ggplot(leg_df) +
  geom_point(aes(col, row, fill = Group), shape = 21, size = 3.6,
             colour = "grey20") +
  geom_text(aes(col + 0.2, row, label = GROUP_LABEL[Group]), hjust = 0,
            size = 2.9) +
  scale_fill_manual(values = ring_col, guide = "none") +
  scale_x_continuous(limits = c(0.75, 2.85)) +
  scale_y_continuous(limits = c(0.55, 3.45)) +
  theme_void()
# the box sits just below the centre so that the root dot and the Wild branch
# (which runs from the root to the upper-left) stay visible
pD <- pD_tree + inset_element(p_leg, left = 0.33, right = 0.67,
                              bottom = 0.27, top = 0.53)
save_panel3(pD + labs(tag = "D") &
              theme(plot.tag = element_text(face = "bold", size = 15),
                    plot.margin = margin(4, 4, 4, 4, "pt")),
            "Fig3D_breed_tree", w = 7.2, h = 7.2)

# ---------------------------------------------------------------------------
# E. PCA of the 2,063 samples
# ---------------------------------------------------------------------------
ev <- read.table(file.path(POP_DIR, "2063_pca.eigenvec"), header = FALSE)
va <- read.table(file.path(POP_DIR, "2063_pca.eigenval"), header = FALSE)
pct <- 100 * va$V1 / sum(va$V1)
stopifnot(nrow(ev) == 2063, round(pct[1], 2) == 16.59, round(pct[2], 2) == 10.57)

# column layout of the eigenvec file: ID, 3-group label, 9-group label, PC1..PC20
PCA_GROUPS <- c("CJF", "RJF", "Native", "Com_Fan", "Com_lay", "GJF",
                "GYJF", "Com_Dual", "Com_Bro")
pca <- ev %>%
  transmute(ID = V1, Group = V3, PC1 = V4, PC2 = V5) %>%
  mutate(Group = factor(recode(Group, Com_Fancy = "Com_Fan"), levels = PCA_GROUPS))
stopifnot(!any(is.na(pca$Group)))

# palette: ggsci NPG colours with alpha, alphabetical by group
PCA_COL <- c(CJF = "#ED000099", `Com_Bro` = "#AD002A99", `Com_Dual` = "#0099B499",
             `Com_Fan` = "#925E9F99", `Com_lay` = "#FDAF9199", GJF = "#42B54099",
             GYJF = "#ADB6B699", Native = "#00468B99", RJF = "#fb6a4a")
PCA_COL <- PCA_COL[levels(pca$Group)]
PCA_SHAPE <- c(CJF = 15, RJF = 18, Native = 15, `Com_Fan` = 18, `Com_lay` = 16,
               GJF = 16, GYJF = 16, `Com_Dual` = 17, `Com_Bro` = 16)[levels(pca$Group)]

pE <- ggplot(pca, aes(PC1, PC2)) +
  geom_point(aes(colour = Group, shape = Group), size = 3, stroke = 0.8) +
  scale_colour_manual(values = PCA_COL, name = NULL,
                      guide = guide_legend(nrow = 2, override.aes = list(size = 3.2))) +
  scale_shape_manual(values = PCA_SHAPE, name = NULL) +
  scale_y_continuous(breaks = seq(-0.025, 0.075, 0.025)) +
  labs(x = sprintf("PC1(%.2f%%)", pct[1]), y = sprintf("PC2(%.2f%%)", pct[2])) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
        legend.position = "top", legend.text = element_text(size = 9),
        axis.text = element_text(colour = "black"))
save_panel3(pE + labs(tag = "E") &
              theme(plot.tag = element_text(face = "bold", size = 15)),
            "Fig3E_PCA", w = 5.6, h = 6.2)

# ---------------------------------------------------------------------------
# F. ADMIXTURE K = 2-6
# ---------------------------------------------------------------------------
K_VALS <- 2:6
pop <- read.table(file.path(POP_DIR, "pop.sort.tsv"), header = FALSE,
                  col.names = c("ID", "Group"))
stopifnot(nrow(pop) == 2063, !any(duplicated(pop$ID)))
pop_order <- c("Wild", "Native", "Com_lay", "Com_Fancy", "Com_Dual", "Com_Bro")
pop <- pop %>%
  mutate(Group = factor(Group, levels = pop_order),
         Breed = sub("_.*$", "", ID))
# group blocks in pop_order; the breed order inside a group is kept as in pop.sort
ord <- order(pop$Group, method = "radix")
pop <- pop[ord, ] %>% mutate(idx = seq_len(nrow(pop)))

qlist <- lapply(K_VALS, function(k)
  read.table(file.path(POP_DIR, "Q", sprintf("2063.12.16.autosome.LD.%d.Q", k)),
             header = FALSE)[ord, ])
stopifnot(all(vapply(qlist, nrow, 1L) == 2063))
q_long <- bind_rows(lapply(seq_along(K_VALS), function(i) {
  q <- as.matrix(qlist[[i]])
  data.frame(K = paste0("K=", K_VALS[i]),
             idx = pop$idx,
             Group = pop$Group,
             Breed = pop$Breed,
             cluster = factor(rep(seq_len(ncol(q)), each = nrow(q)), levels = 1:6),
             q = as.vector(q))               # column-major = sample-fastest, as in the .Q file
}))
q_long <- q_long %>% mutate(K = factor(K, levels = paste0("K=", K_VALS)))
stopifnot(all(abs(tapply(q_long$q, list(q_long$K, q_long$idx), sum) - 1) < 1e-4))

# palette: six ggsci NPG colours, desaturated / lightened
ADM_COL <- c("#00468B", "#0099B4", "#925E9F", "#42B540", "#FDAF91", "#ED0000")
ADM_COL <- lighten(desaturate(ADM_COL, 0.25), 0.08)

# breed boundaries (dotted white lines) and group ticks / labels
n_samp <- nrow(pop)
breed_br <- which(pop$Breed[-1] != pop$Breed[-n_samp])
grp_br <- c(0.5, which(pop$Group[-1] != pop$Group[-n_samp]) + 0.5, n_samp + 0.5)
grp_lab <- pop %>% group_by(Group) %>%
  summarise(mid = mean(range(idx)), .groups = "drop") %>%
  mutate(lab = GROUP_LABEL[as.character(Group)],
         col = GROUP_COL[as.character(Group)])

pF <- ggplot(q_long, aes(idx, q, fill = cluster)) +
  geom_col(width = 1) +
  geom_vline(xintercept = breed_br + 0.5, linetype = "dotted",
             colour = "white", linewidth = 0.6) +
  facet_grid(K ~ .) +
  scale_fill_manual(values = ADM_COL, guide = "none") +
  scale_x_continuous(breaks = grp_lab$mid, labels = grp_lab$lab,
                     expand = expansion(add = c(0, 0))) +
  scale_y_continuous(expand = expansion(add = c(0, 0))) +
  annotate("segment", x = grp_br, xend = grp_br, y = -0.035, yend = -0.005,
           colour = "grey20", linewidth = 0.4) +
  annotate("segment", x = 0.5, xend = n_samp + 0.5, y = -0.035, yend = -0.035,
           colour = "grey20", linewidth = 0.4) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                                   colour = grp_lab$col, size = 9),
        axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        panel.grid = element_blank(),
        panel.spacing.y = unit(0.25, "lines"),
        strip.text.y = element_text(angle = 0, face = "bold", size = 9),
        strip.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(4, 4, 16, 4, "pt"))
save_panel3(pF + labs(tag = "F") &
              theme(plot.tag = element_text(face = "bold", size = 15)),
            "Fig3F_ADMIXTURE", w = 7.4, h = 4.6)

# side output: ADMIXTURE CV error, K = 1-25 (Figure S6)
cv <- read.table(file.path(POP_DIR, "ADMIXTURE_CVerror.txt"), header = TRUE)
pCV <- ggplot(cv, aes(K, CV)) +
  geom_line(colour = "grey50", linewidth = 1) +
  geom_point(colour = ggsci::pal_npg()(6)[4], size = 2.4) +
  geom_vline(xintercept = c(2, 6), linetype = "dashed", colour = "grey30",
             linewidth = 0.4) +
  scale_x_continuous(breaks = cv$K) +
  labs(x = "K", y = "Cross-validation error") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank())
save_panel3(pCV, "Fig3F_CVerror", w = 7, h = 3.6, dpi = 300)

cat("Figure 3 panels D-F saved to", OUT_DIR, "\n")

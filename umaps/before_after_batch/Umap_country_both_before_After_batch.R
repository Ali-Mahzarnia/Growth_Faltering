# ── 0. Required Libraries ─────────────────────────────────────────────────
library(uwot)
library(ggplot2)
library(dplyr)
library(vroom)
library(scales)



# ── 1. Load Data ──────────────────────────────────────────────────────────
set.seed(234)                               # reproducible RNG

data <- data_orig[!is.na(data_orig$coh), ]
y <- data$z_score_weight
X <- as.matrix(data[, c(11:(ncol(data)-1))])

# ── 2. UMAP ───────────────────────────────────────────────────────────────
set.seed(234)                               # same seed before UMAP
umap_result <- umap(
  X,
  n_neighbors = 30,
  min_dist    = 0.1,
  metric      = "euclidean",
  ret_model   = TRUE                        # keep full model for determinism
)

# ★★ extract the embedding matrix ★★
umap_df <- as.data.frame(umap_result$embedding)
colnames(umap_df) <- c("UMAP1", "UMAP2")
umap_df$Country <- factor(data$coh, levels = c("Bangladesh", "Zimbabwe"))

# ── 3. Compute Country Centroids ──────────────────────────────────────────
centroids <- umap_df %>%
  group_by(Country) %>%
  summarize(Centroid1 = mean(UMAP1),
            Centroid2 = mean(UMAP2),
            .groups   = "drop")

# ── 4. Plot UMAP with Correlation-Based Connections ──────────────────────
cor_matrix <- cor(t(X), method = "pearson", use = "pairwise.complete.obs")
idx <- which(upper.tri(cor_matrix), arr.ind = TRUE)
filtered_idx <- idx[abs(cor_matrix[idx]) >= 1, ]

umap_df$UMAP1 <- -umap_df$UMAP1
umap_df$UMAP2 <- -umap_df$UMAP2


lines_df <- data.frame(
  x    = umap_df$UMAP1[filtered_idx[, 1]],
  y    = umap_df$UMAP2[filtered_idx[, 1]],
  xend = umap_df$UMAP1[filtered_idx[, 2]],
  yend = umap_df$UMAP2[filtered_idx[, 2]]
)

umap_plot_old <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Country)) +
  geom_segment(data = lines_df,
               aes(x = x, y = y, xend = xend, yend = yend),
               inherit.aes = FALSE,
               color = "grey70", size = 0.5, alpha = 0.3) +
  geom_point(alpha = 0.8, size = 4) +
  labs(title = "UMAP of neonatal metabolome by Country") +
  theme_minimal(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_blank(),
    axis.title = element_blank(),      # remove axis labels
    axis.text  = element_blank(),      # remove axis numbers
    axis.ticks = element_blank(),      # remove tick marks
    plot.title = element_text(size = 20, face = "bold"),
    legend.title = element_blank(),
    legend.text = element_text(size = 16),
    legend.position = "top"
  )

# ggsave("umap_zscoreweight_plot_discrete.png", umap_plot, width = 8, height = 6, dpi = 300)









# ── 1. Load Data ──────────────────────────────────────────────────────────
set.seed(234)                               # reproducible RNG

colnames(data_orig)[colnames(data_orig) == "zimb"] = "coh"
data_orig$coh = ifelse(data_orig$coh==1, "Zimbabwe", "Bangladesh" )

data <- data_orig[!is.na(data_orig$coh), ]
y <- data$z_score_weight
X <- as.matrix(data[, c(11:(ncol(data)-1))])

# ── 2. UMAP ───────────────────────────────────────────────────────────────
set.seed(234)                               # same seed before UMAP
umap_result <- umap(
  X,
  n_neighbors = 30,
  min_dist    = 0.1,
  metric      = "euclidean",
  ret_model   = TRUE                        # keep full model for determinism
)

# ★★ extract the embedding matrix ★★
umap_df <- as.data.frame(umap_result$embedding)
colnames(umap_df) <- c("UMAP1", "UMAP2")
umap_df$Country <- factor(data$coh, levels = c("Bangladesh", "Zimbabwe"))

# ── 3. Compute Country Centroids ──────────────────────────────────────────
centroids <- umap_df %>%
  group_by(Country) %>%
  summarize(Centroid1 = mean(UMAP1),
            Centroid2 = mean(UMAP2),
            .groups   = "drop")

# ── 4. Plot UMAP with Correlation-Based Connections ──────────────────────
cor_matrix <- cor(t(X), method = "pearson", use = "pairwise.complete.obs")
idx <- which(upper.tri(cor_matrix), arr.ind = TRUE)
filtered_idx <- idx[abs(cor_matrix[idx]) >= 1, ]

umap_df$UMAP1 <- -umap_df$UMAP1
umap_df$UMAP2 <- -umap_df$UMAP2


lines_df <- data.frame(
  x    = umap_df$UMAP1[filtered_idx[, 1]],
  y    = umap_df$UMAP2[filtered_idx[, 1]],
  xend = umap_df$UMAP1[filtered_idx[, 2]],
  yend = umap_df$UMAP2[filtered_idx[, 2]]
)

umap_plot <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Country)) +
  geom_segment(data = lines_df,
               aes(x = x, y = y, xend = xend, yend = yend),
               inherit.aes = FALSE,
               color = "grey70", size = 0.5, alpha = 0.3) +
  geom_point(alpha = 0.8, size = 4) +
  labs(title = "UMAP of neonatal metabolome by Country") +
  theme_minimal(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_blank(),
    axis.title = element_blank(),      # remove axis labels
    axis.text  = element_blank(),      # remove axis numbers
    axis.ticks = element_blank(),      # remove tick marks
    plot.title = element_text(size = 20, face = "bold"),
    legend.title = element_blank(),
    legend.text = element_text(size = 16),
    legend.position = "top"
  )

# ggsave("umap_zscoreweight_plot_discrete_after_batch.png", umap_plot, width = 8, height = 6, dpi = 300)

# ── Combine UMAP Plots ───────────────────────────────────────────────
library(patchwork)

# Add panel labels
umap_plot_old_labeled <- umap_plot_old + ggtitle("")
umap_plot_labeled     <- umap_plot     + ggtitle("")

# Combine side by side with a shared legend (patchwork auto-handles it)
combined_umap <- umap_plot_old_labeled + umap_plot_labeled +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

# ── Save Combined Figure ─────────────────────────────────────────────
ggsave("UMAP_heel_BeforeAfterBatch.png",
       combined_umap,
       width = 14, height = 6, dpi = 300)



# ── Save Combined Figure ─────────────────────────────────────────────
ggsave("UMAP_heel_Before.png",
       umap_plot_old_labeled,
       width = 7, height = 6, dpi = 300)



# ── Save Combined Figure ─────────────────────────────────────────────
ggsave("UMAP_heel_AfterBatch.png",
       umap_plot_labeled,
       width = 7, height = 6, dpi = 300)


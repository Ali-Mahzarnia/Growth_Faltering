library(dplyr)
library(readr)
library(mice)
library(ggplot2)
library(gridExtra)
library(stringr)
set.seed(123, kind = "L'Ecuyer-CMRG")        # stable RNG stream
Sys.setenv("OMP_NUM_THREADS"="1", "MKL_NUM_THREADS"="1")  # tame BLAS/OpenMP
#### zimb
start <- which(colnames(lipid_df) == "CE.14:0")
end <- which(colnames(lipid_df) == "TG.60:12-FA22:6")
lipid_df <- lipid_df[, c(1, start:end)]
colnames(lipid_df)[-1] <- paste0(colnames(lipid_df)[-1], "_lipid")
lipid_df <- lipid_df %>% distinct(STUDY.ID, .keep_all = TRUE)

start <- which(colnames(metabol_df) == "M75T402_2_POS_RPLC")
end <- which(colnames(metabol_df) == "M834T303_NEG_HILIC")
metabol_df <- metabol_df[, c(1, start:end)]
colnames(metabol_df)[-1] <- paste0(colnames(metabol_df)[-1], "_metabol")
metabol_df <- metabol_df %>% distinct(STUDY.ID, .keep_all = TRUE)
merged_lipid_metabol_df <- inner_join(lipid_df, metabol_df, by = "STUDY.ID")

bang_cord <- bang_cord_hill[bang_cord_hill$Source == "CORD", ]
colnames(bang_cord)
start <- which(colnames(bang_cord) == "TSH")
end <- which(colnames(bang_cord) == "HGB_Other")
bang_cord <- bang_cord[, c(4, start:end)]
bang_cord <- bang_cord[, colMeans(is.na(bang_cord)) < 0.20]
set.seed(123); imputed <- mice(bang_cord, m = 1, maxit = 5, method = 'pmm', printFlag = FALSE, seed = 123)
bang_cord <- complete(imputed, 1)
colnames(bang_cord)[-1] <- paste0(colnames(bang_cord)[-1], "_cord")
colnames(bang_cord)[1] <- "STUDY.ID"
bang_cord <- bang_cord %>% distinct(STUDY.ID, .keep_all = TRUE)

bang_heel <- bang_cord_hill[bang_cord_hill$Source == "HEEL", ]
colnames(bang_heel)
start <- which(colnames(bang_heel) == "TSH")
end <- which(colnames(bang_heel) == "HGB_Other")
bang_heel <- bang_heel[, c(4, start:end)]
bang_heel <- bang_heel[, colMeans(is.na(bang_heel)) < 0.20]
set.seed(123); imputed <- mice(bang_heel, m = 1, maxit = 5, method = 'pmm', printFlag = FALSE, seed = 123)
bang_heel <- complete(imputed, 1)
colnames(bang_heel)[-1] <- paste0(colnames(bang_heel)[-1], "_heel")
colnames(bang_heel)[1] <- "STUDY.ID"
bang_heel <- bang_heel %>% distinct(STUDY.ID, .keep_all = TRUE)

merged_cord_heel_bang <- inner_join(bang_cord, bang_heel, by = "STUDY.ID")


zimb_cord <- zimb_cord_hill %>% filter(grepl("-C1($|-[12])", StudyID))
start <- which(colnames(zimb_cord) == "TSH")
end <- which(colnames(zimb_cord) == "HGB_Other")
zimb_cord <- zimb_cord[, c(2, start:end)]
zimb_cord <- zimb_cord[, colMeans(is.na(zimb_cord)) < 0.20]
set.seed(123); imputed <- mice(zimb_cord, m = 1, maxit = 5, method = 'pmm', printFlag = FALSE, seed = 123)
zimb_cord <- complete(imputed, 1)
colnames(zimb_cord)[-1] <- paste0(colnames(zimb_cord)[-1], "_cord")
colnames(zimb_cord)[1] <- "STUDY.ID"
zimb_cord$STUDY.ID <- gsub("-C1(-\\d+)?$", "", zimb_cord[, 1])
zimb_cord$STUDY.ID <- gsub("-", " ", zimb_cord$STUDY.ID)
zimb_cord <- zimb_cord %>% distinct(STUDY.ID, .keep_all = TRUE)

zimb_heel <- zimb_cord_hill %>% filter(grepl("-H1($|-[12])", StudyID))
start <- which(colnames(zimb_heel) == "TSH")
end <- which(colnames(zimb_heel) == "HGB_Other")
zimb_heel <- zimb_heel[, c(2, start:end)]
zimb_heel <- zimb_heel[, colMeans(is.na(zimb_heel)) < 0.20]
set.seed(123); imputed <- mice(zimb_heel, m = 1, maxit = 5, method = 'pmm', printFlag = FALSE, seed = 123)
zimb_heel <- complete(imputed, 1)
colnames(zimb_heel)[-1] <- paste0(colnames(zimb_heel)[-1], "_heel")
colnames(zimb_heel)[1] <- "STUDY.ID"
zimb_heel$STUDY.ID <- gsub("-H1(-\\d+)?$", "", zimb_heel[, 1])
zimb_heel$STUDY.ID <- gsub("-", " ", zimb_heel$STUDY.ID)
zimb_heel <- zimb_heel %>% distinct(STUDY.ID, .keep_all = TRUE)

merged_cord_heel_zimb <- inner_join(zimb_cord, zimb_heel, by = "STUDY.ID")

merged_cord_heel_bang$STUDY.ID <- as.character(merged_cord_heel_bang$STUDY.ID)
merged_cord_heel_zimb$STUDY.ID <- as.character(merged_cord_heel_zimb$STUDY.ID)

merged_cord_heel <- bind_rows(merged_cord_heel_bang, merged_cord_heel_zimb)
final_merged_df <- inner_join(merged_cord_heel, merged_lipid_metabol_df, by = "STUDY.ID")

library(uwot)
library(ggplot2)
library(dplyr)

data_only <- final_merged_df[, -1]
data_t <- t(data_only)
data_t <- data_t[apply(data_t, 1, function(x) all(is.finite(as.numeric(x)))), ]
colnames(data_t) <- final_merged_df$STUDY.ID
rownames(data_t) <- colnames(data_only)

set.seed(123)
# umap_result <- umap(data_t)
# --- Z-score each feature before UMAP ---
# Remove zero-variance features, then z-score rows and run UMAP
rowsd <- apply(data_t, 1, sd, na.rm = TRUE)
data_t2 <- data_t[rowsd > 0 & is.finite(rowsd), , drop = FALSE]
data_t_scaled <- t(scale(t(data_t2)))
data_t = data_t_scaled
set.seed(123)
umap_result <- umap(data_t_scaled)

umap_df <- as.data.frame(umap_result)  # 
# umap_df <- as.data.frame(umap_result$layout)
colnames(umap_df) <- c("UMAP1", "UMAP2")
umap_df$Feature <- rownames(data_t)
umap_df$Omic <- case_when(
  grepl("_cord$", umap_df$Feature) ~ "Cord",
  grepl("_heel$", umap_df$Feature) ~ "Heel",
  grepl("_lipid$", umap_df$Feature) ~ "Lipidome",
  grepl("_metabol$", umap_df$Feature) ~ "Metabolome",
  TRUE ~ "Other"
)

corr_threshold <- 0.80
feature_corr <- cor(t(data_t), use = "pairwise.complete.obs")
corr_idx <- which(abs(feature_corr) >= corr_threshold & upper.tri(feature_corr), arr.ind = TRUE)
edges_df <- data.frame(
  x = umap_df$UMAP1[corr_idx[, 1]],
  y = umap_df$UMAP2[corr_idx[, 1]],
  xend = umap_df$UMAP1[corr_idx[, 2]],
  yend = umap_df$UMAP2[corr_idx[, 2]]
)

p_no_labels <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Omic)) +
  geom_segment(data = edges_df, aes(x = x, y = y, xend = xend, yend = yend),
               inherit.aes = FALSE, color = "grey70", alpha = 0.3) +
  geom_point(size = 4, alpha = 0.5) +
  theme_minimal(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 16),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 16),
    plot.title = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 16)
  ) +
  labs(title = "UMAP of Omics Features", subtitle = "Colored by Omic Type with Correlation Lines")

ggsave("umap_omics_transposed_no_name.png", plot = p_no_labels, width = 10, height = 6, dpi = 300)

######################  check 
# Filter out cord features but keep UMAP coordinates unchanged
umap_df_no_cord <- umap_df %>% filter(Omic != "Cord")

# Also filter edges so they don’t include cord features
edges_df_no_cord <- edges_df %>%
  filter(
    umap_df$Omic[corr_idx[,1]] != "Cord" &
      umap_df$Omic[corr_idx[,2]] != "Cord"
  )

# Plot without cord
p_no_cord <- ggplot(umap_df_no_cord, aes(x = UMAP1, y = UMAP2, color = Omic)) +
  geom_segment(data = edges_df_no_cord, aes(x = x, y = y, xend = xend, yend = yend),
               inherit.aes = FALSE, color = "grey70", alpha = 0.3) +
  geom_point(size = 4, alpha = 0.5) +
  theme_minimal(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 16),
    # axis.title = element_text(size = 18, face = "bold"),
    # axis.text = element_text(size = 16),
    plot.title = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 16),
    axis.title = element_blank(),      # remove axis labels
    axis.text  = element_blank(),      # remove axis numbers
    axis.ticks = element_blank(),      # remove tick marks
  ) +
  labs(title = "UMAP of Omics Features")

ggsave("umap_omics_no_cord.png", plot = p_no_cord, width = 10, height = 6, dpi = 300)


# 
# 
# ################# 
# 
# 
# # Extract feature groups
# lipid_features <- grep("_lipid$", colnames(data_only), value = TRUE)
# metabol_features <- grep("_metabol$", colnames(data_only), value = TRUE)
# heel_features   <- grep("_heel$", colnames(data_only), value = TRUE)
# cord_features   <- grep("_cord$", colnames(data_only), value = TRUE)
# 
# # Compute average absolute correlation between groups
# group_corr <- function(group1, group2, mat) {
#   idx1 <- match(group1, rownames(mat))
#   idx2 <- match(group2, rownames(mat))
#   mean(abs(mat[idx1, idx2]), na.rm = TRUE)
# }
# 
# avg_lipid_heel   <- group_corr(lipid_features, heel_features, feature_corr)
# avg_lipid_metab  <- group_corr(lipid_features, metabol_features, feature_corr)
# avg_metab_heel   <- group_corr(metabol_features, heel_features, feature_corr)
# 
# avg_lipid_heel
# avg_lipid_metab
# avg_metab_heel
# 
# 
# 
# 
# get_top_corr <- function(g1, g2, mat, n = 5) {
#   idx1 <- match(g1, rownames(mat))
#   idx2 <- match(g2, rownames(mat))
#   corr_vals <- mat[idx1, idx2, drop = FALSE]
#   corr_df <- as.data.frame(as.table(corr_vals))
#   corr_df <- corr_df[order(-abs(corr_df$Freq)), ]
#   head(corr_df, n)
# }
# 
# top_lipid_heel  <- get_top_corr(lipid_features, heel_features, feature_corr)
# top_lipid_metab <- get_top_corr(lipid_features, metabol_features, feature_corr)
# top_metab_heel  <- get_top_corr(metabol_features, heel_features, feature_corr)
# 
# top_lipid_heel
# top_lipid_metab
# top_metab_heel
# 
# #######check continue 
# 
# 
# # ================================
# # A–D. VALIDATION / DIAGNOSTICS
# # ================================
# suppressPackageStartupMessages({
#   library(dplyr); library(tidyr); library(ggplot2); library(e1071)
# })
# 
# # ---- Helpers ---------------------------------------------------------------
# omic_of <- function(v) {
#   case_when(
#     grepl("_cord$",   v) ~ "Cord",
#     grepl("_heel$",   v) ~ "Heel",
#     grepl("_lipid$",  v) ~ "Lipidome",
#     grepl("_metabol$",v) ~ "Metabolome",
#     TRUE ~ "Other"
#   )
# }
# 
# # Features (rows) and samples (cols)
# stopifnot(nrow(data_t) == ncol(data_only))
# feat_names <- rownames(data_t)
# omic_vec   <- omic_of(feat_names)
# omic_df    <- data.frame(Feature = feat_names, Omic = omic_vec, stringsAsFactors = FALSE)
# 
# # Reuse your feature-feature correlation if present; else compute
# if (!exists("feature_corr")) {
#   feature_corr <- cor(t(data_t), use = "pairwise.complete.obs")
# }
# 
# # ---------------------------------------------------------------------------
# # (a) PCA of FEATURES (same orientation you used for UMAP)
# # ---------------------------------------------------------------------------
# pca_obj <- prcomp(data_t, center = TRUE, scale. = FALSE)  # raw-scale PCA
# pca_df  <- data.frame(PC1 = pca_obj$x[,1], PC2 = pca_obj$x[,2], Feature = feat_names) %>%
#   left_join(omic_df, by = "Feature")
# 
# p_pca_raw <- ggplot(pca_df, aes(PC1, PC2, color = Omic)) +
#   geom_point(alpha = 0.6, size = 2) +
#   theme_minimal(base_size = 14) +
#   theme(panel.grid = element_blank(), legend.title = element_blank()) +
#   labs(title = "PCA (features) – raw scale", subtitle = "Same orientation as UMAP (features as observations)")
# 
# ggsave("PCA_features_raw.png", p_pca_raw, width = 9, height = 6, dpi = 300)
# 
# # ---------------------------------------------------------------------------
# # (b) BLOCK HEATMAP OF FEATURE–FEATURE CORRELATIONS BY SOURCE
# #   (i) compact 4×4 matrix of group-mean |r|
# #   (ii) optional sampled heatmap of feature–feature r (keeps runtime sane)
# # ---------------------------------------------------------------------------
# groups <- c("Lipidome","Metabolome","Heel","Cord")
# grp_idx <- lapply(groups, function(g) which(omic_vec == g))
# names(grp_idx) <- groups
# 
# # 4x4 matrix of mean absolute correlations
# block_mean <- matrix(NA_real_, nrow = 4, ncol = 4, dimnames = list(groups, groups))
# for (i in seq_along(groups)) {
#   for (j in seq_along(groups)) {
#     if (length(grp_idx[[i]]) > 0 && length(grp_idx[[j]]) > 0) {
#       block_mean[i,j] <- mean(abs(feature_corr[grp_idx[[i]], grp_idx[[j]]]), na.rm = TRUE)
#     }
#   }
# }
# block_df <- as.data.frame(as.table(block_mean))
# colnames(block_df) <- c("Group1","Group2","MeanAbsR")
# 
# p_block <- ggplot(block_df, aes(Group1, Group2, fill = MeanAbsR)) +
#   geom_tile() +
#   geom_text(aes(label = sprintf("%.3f", MeanAbsR)), size = 4) +
#   scale_fill_gradient(low = "white", high = "black") +
#   coord_equal() +
#   theme_minimal(base_size = 14) +
#   theme(panel.grid = element_blank(), axis.title = element_blank()) +
#   labs(title = "Mean |correlation| by group", fill = "|r|")
# 
# ggsave("block_mean_abs_cor.png", p_block, width = 6.5, height = 5.5, dpi = 300)
# 
# # OPTIONAL: sampled feature–feature heatmap (keeps size manageable)
# # pick up to 100 features per group by highest variance across samples
# set.seed(123)
# var_per_feat <- apply(data_t, 1, var, na.rm = TRUE)
# pick_from_group <- function(g, k = 100) {
#   idx <- grp_idx[[g]]
#   if (length(idx) == 0) return(integer(0))
#   take <- min(k, length(idx))
#   idx[order(var_per_feat[idx], decreasing = TRUE)][seq_len(take)]
# }
# idx_sample <- c(
#   pick_from_group("Lipidome",   100),
#   pick_from_group("Metabolome", 100),
#   pick_from_group("Heel",       100),
#   pick_from_group("Cord",       100)
# )
# idx_sample <- unique(idx_sample)
# 
# if (length(idx_sample) >= 10) {
#   corr_small <- feature_corr[idx_sample, idx_sample]
#   ord <- order(omic_vec[idx_sample])  # group order
#   corr_small_ord <- corr_small[ord, ord]
#   omic_ord <- omic_vec[idx_sample][ord]
#   # quick ggplot heatmap (no clustering to keep group blocks visible)
#   corr_melt <- reshape2::melt(corr_small_ord)
#   p_heat <- ggplot(corr_melt, aes(Var1, Var2, fill = value)) +
#     geom_tile() +
#     scale_fill_gradient2(limits = c(-1,1)) +
#     theme_minimal(base_size = 10) +
#     theme(
#       axis.text.x = element_blank(),
#       axis.text.y = element_blank(),
#       panel.grid = element_blank(),
#       legend.position = "right"
#     ) +
#     labs(title = "Feature–feature correlation (sampled)", fill = "r")
#   ggsave("feature_feature_corr_sampled.png", p_heat, width = 8, height = 7, dpi = 300)
# }
# 
# # ---------------------------------------------------------------------------
# # (c) Z-SCORE PER FEATURE, then recompute PCA & group means
# # ---------------------------------------------------------------------------
# scale_row <- function(x) {
#   s <- sd(x, na.rm = TRUE)
#   m <- mean(x, na.rm = TRUE)
#   if (is.finite(s) && s > 0) (x - m) / s else x*0
# }
# data_t_z <- t(apply(data_t, 1, scale_row))
# 
# # PCA on z-scored features
# pca_z <- prcomp(data_t_z, center = FALSE, scale. = FALSE)
# pca_z_df <- data.frame(PC1 = pca_z$x[,1], PC2 = pca_z$x[,2], Feature = feat_names) %>%
#   left_join(omic_df, by = "Feature")
# 
# p_pca_z <- ggplot(pca_z_df, aes(PC1, PC2, color = Omic)) +
#   geom_point(alpha = 0.6, size = 2) +
#   theme_minimal(base_size = 14) +
#   theme(panel.grid = element_blank(), legend.title = element_blank()) +
#   labs(title = "PCA (features) – z-scored per feature")
# 
# ggsave("PCA_features_zscore.png", p_pca_z, width = 9, height = 6, dpi = 300)
# 
# # Group mean |cor| after z-scoring
# feature_corr_z <- cor(t(data_t_z), use = "pairwise.complete.obs")
# block_mean_z <- matrix(NA_real_, nrow = 4, ncol = 4, dimnames = list(groups, groups))
# for (i in seq_along(groups)) {
#   for (j in seq_along(groups)) {
#     if (length(grp_idx[[i]]) > 0 && length(grp_idx[[j]]) > 0) {
#       block_mean_z[i,j] <- mean(abs(feature_corr_z[grp_idx[[i]], grp_idx[[j]]]), na.rm = TRUE)
#     }
#   }
# }
# write.csv(block_mean,   "block_mean_abs_cor_raw.csv", row.names = TRUE)
# write.csv(block_mean_z, "block_mean_abs_cor_zscore.csv", row.names = TRUE)
# 
# # ---------------------------------------------------------------------------
# # (d) BASIC BATCH / TECHNICAL CHECKS
# #   (i) Variance distribution by group (raw & zscore)
# #   (ii) Skewness by group (raw)
# #   (iii) Median pairwise feature distance between groups
# # ---------------------------------------------------------------------------
# 
# # (i) variance distributions
# var_raw <- data.frame(Feature = feat_names,
#                       Omic = omic_vec,
#                       Var = apply(data_t, 1, var, na.rm = TRUE))
# p_var_raw <- ggplot(var_raw, aes(Omic, Var)) +
#   geom_boxplot(outlier.shape = NA) +
#   coord_cartesian(ylim = quantile(var_raw$Var, c(0.01, 0.99), na.rm = TRUE)) +
#   theme_minimal(base_size = 14) + labs(title = "Feature variance by group (raw)")
# 
# ggsave("variance_by_group_raw.png", p_var_raw, width = 8, height = 5, dpi = 300)
# 
# var_z <- data.frame(Feature = feat_names,
#                     Omic = omic_vec,
#                     Var = apply(data_t_z, 1, var, na.rm = TRUE))
# p_var_z <- ggplot(var_z, aes(Omic, Var)) +
#   geom_boxplot(outlier.shape = NA) +
#   theme_minimal(base_size = 14) + labs(title = "Feature variance by group (z-scored)")
# ggsave("variance_by_group_zscore.png", p_var_z, width = 8, height = 5, dpi = 300)
# 
# # (ii) skewness (raw) – high skew suggests need for log/transform
# sk_raw <- data.frame(Feature = feat_names,
#                      Omic = omic_vec,
#                      Skew = apply(data_t, 1, function(x) { x <- x[is.finite(x)]; if(length(x)>2) skewness(x) else NA }))
# p_skew <- ggplot(sk_raw, aes(Omic, Skew)) +
#   geom_boxplot(outlier.shape = NA) +
#   coord_cartesian(ylim = quantile(sk_raw$Skew, c(0.01, 0.99), na.rm = TRUE)) +
#   theme_minimal(base_size = 14) + labs(title = "Feature skewness by group (raw)")
# ggsave("skewness_by_group_raw.png", p_skew, width = 8, height = 5, dpi = 300)
# 
# # (iii) median inter-feature distance between groups (Euclidean across samples)
# #      Lower cross-group distances => groups are more similar in the sample space
# feat_dist <- function(A, B, X) {
#   if (length(A) == 0 || length(B) == 0) return(NA_real_)
#   # Euclidean distances between rows of X (features)
#   D <- as.matrix(dist(rbind(X[A, , drop=FALSE], X[B, , drop=FALSE])))
#   a <- seq_along(A)
#   b <- length(A) + seq_along(B)
#   median(D[a, b, drop = FALSE], na.rm = TRUE)
# }
# dist_mat <- matrix(NA_real_, nrow = 4, ncol = 4, dimnames = list(groups, groups))
# for (i in seq_along(groups)) {
#   for (j in seq_along(groups)) {
#     dist_mat[i,j] <- feat_dist(grp_idx[[i]], grp_idx[[j]], data_t)
#   }
# }
# write.csv(dist_mat, "median_inter_feature_distance_raw.csv", row.names = TRUE)
# 
# # Quick visualization of distance matrix
# dist_df <- as.data.frame(as.table(dist_mat))
# colnames(dist_df) <- c("Group1","Group2","MedianDist")
# p_dist <- ggplot(dist_df, aes(Group1, Group2, fill = MedianDist)) +
#   geom_tile() +
#   geom_text(aes(label = sprintf("%.2f", MedianDist)), size = 4) +
#   scale_fill_gradient(low = "white", high = "black") +
#   coord_equal() +
#   theme_minimal(base_size = 14) +
#   theme(panel.grid = element_blank(), axis.title = element_blank()) +
#   labs(title = "Median inter-feature Euclidean distance (raw)", fill = "Distance")
# ggsave("median_inter_feature_distance_raw.png", p_dist, width = 6.5, height = 5.5, dpi = 300)
# 
# # ------------------- Outputs you’ll get -------------------
# # PCA_features_raw.png, PCA_features_zscore.png
# # block_mean_abs_cor.png, feature_feature_corr_sampled.png (if enough features)
# # block_mean_abs_cor_raw.csv, block_mean_abs_cor_zscore.csv
# # variance_by_group_raw.png, variance_by_group_zscore.png
# # skewness_by_group_raw.png
# # median_inter_feature_distance_raw.png, median_inter_feature_distance_raw.csv
# 
# 
# 
# Compute variance per feature
var_df <- data.frame(
  Feature = rownames(data_t),
  Omic = case_when(
    grepl("_cord$", rownames(data_t))   ~ "Cord",
    grepl("_heel$", rownames(data_t))   ~ "Heel",
    grepl("_lipid$", rownames(data_t))  ~ "Lipidome",
    grepl("_metabol$", rownames(data_t))~ "Metabolome"
  ),
  Var = apply(data_t, 1, var, na.rm = TRUE)
)

# Boxplot with log10 y-scale
p_var <- ggplot(var_df, aes(Omic, Var)) +
  geom_boxplot(outlier.shape = NA) +
  scale_y_log10() +
  theme_minimal(base_size = 14) +
  labs(title = "Feature variance distributions (raw scale)",
       y = "Variance (log10)", x = NULL)

# Save plot and table
ggsave("variance_by_group_log10.png", plot = p_var, width = 8, height = 5, dpi = 300)
write.csv(var_df, "feature_variance_by_group.csv", row.names = FALSE)


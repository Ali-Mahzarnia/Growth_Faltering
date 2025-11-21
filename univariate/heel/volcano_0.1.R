# -------------------- Load Libraries --------------------
library(vroom)
library(openxlsx)
library(dplyr)
library(stringr)
library(EnhancedVolcano)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(xlsx)
library(tidyr)

# -------------------- 1. READ & PREPARE DATA --------------------
## (a) Underweight & Stunted  -------------------------------
data_us  %>%
  mutate(
    Underweight_zscore = ifelse(z_score_weight  < -2, 1, 0),
    Stunted_zscore     = ifelse(z_score_length < -2, 1, 0)
  )

# Outcome matrix & features
y_us <- as.matrix(data_us[, c("Underweight_zscore", "Stunted_zscore")])
data_us <- data_us[complete.cases(y_us), ]
y_us    <- y_us[complete.cases(y_us), ]
X_us    <- as.matrix(data_us[, 10:(ncol(data_us) - 3)])

## (b) Wasted ---------------------------------------------
data_w  %>%
  mutate(
    Wasted_zscore = ifelse(z_score < -2, 1, 0)
  )

y_w <- as.matrix(data_w[, "Wasted_zscore", drop = FALSE])
data_w <- data_w[complete.cases(y_w), ]
y_w    <- y_w[complete.cases(y_w), , drop = FALSE]
X_w    <- as.matrix(data_w[, 9:(ncol(data_w) - 2)])

# -------------------- 2. HELPER TO COMPUTE STATS --------------------
calc_stats <- function(X, y_mat, resp_name) {
  df <- data.frame(
    Metabolite = colnames(X),
    log2FC     = NA_real_,
    P_value    = NA_real_,
    Response   = resp_name,
    stringsAsFactors = FALSE
  )
  for (i in seq_along(colnames(X))) {
    m  <- X[, i]
    g1 <- m[y_mat[, resp_name] == 1]
    g0 <- m[y_mat[, resp_name] == 0]
    
    mean_g1 <- mean(g1, na.rm = TRUE)
    mean_g0 <- mean(g0, na.rm = TRUE)
    
    df$log2FC[i] <- if (mean_g0 > 0 && mean_g1 > 0) log2(mean_g1 / mean_g0) else NA_real_
    df$P_value[i] <- tryCatch(wilcox.test(m ~ y_mat[, resp_name])$p.value,
                              error = function(e) NA_real_)
  }
  df$Adj_P <- p.adjust(df$P_value, "fdr")
  df$Z     <- scale(df$log2FC)[, 1]
  df
}

# -------------------- 3. CALCULATE STATS FOR ALL THREE OUTCOMES -------
stats_list <- list(
  calc_stats(X_us, y_us, "Underweight_zscore"),
  calc_stats(X_us, y_us, "Stunted_zscore"),
  calc_stats(X_w,  y_w,  "Wasted_zscore")
)
volc_df <- bind_rows(stats_list)

# -------------------- 4. COUNT SIGNIFICANT METABOLITES -----------------
volc_df <- volc_df %>%
  mutate(
    Significant = P_value < 0.1,
    LabelShown  = ifelse(Significant, Metabolite, "")
  )

sig_counts <- volc_df %>%
  group_by(Response) %>%
  summarise(
    Total_Significant = sum(Significant, na.rm = TRUE),
    With_Label        = sum(LabelShown != "", na.rm = TRUE)
  )
print(sig_counts)

# -------------------- 5. VOLCANO PLOT FUNCTION ------------------------
make_volcano <- function(df, resp_label) {
  ymax <- max(-log10(df$P_value), na.rm = TRUE)
  xmax <- max(abs(df$log2FC),     na.rm = TRUE)
  
  EnhancedVolcano(
    df,
    lab            = df$LabelShown,
    selectLab      = df$LabelShown[df$LabelShown != ""],
    x              = "log2FC",
    y              = "P_value",
    pCutoff        = 0.1,
    FCcutoff       = 1,
    title          = resp_label,
    subtitle       = "",
    caption        = NULL,
    pointSize      = 4,
    labSize        = 10,
    boxedLabels    = FALSE,
    drawConnectors = TRUE,
    max.overlaps   = Inf,
    legendLabSize  = 14,
    legendIconSize = 14,
    axisLabSize    = 24,
    ylim           = c(0, ymax),
    xlim           = c(-xmax, xmax)
  ) +
    theme(
      axis.text     = element_text(size = 20),
      plot.title    = element_text(size = 26),
      plot.subtitle = element_text(size = 20),
      legend.text   = element_text(size = 16),
      # legend.title  = element_text(size = 18)
    )
}

plot_under  <- make_volcano(filter(volc_df, Response == "Underweight_zscore"),
                            "Underweight")
plot_stunt  <- make_volcano(filter(volc_df, Response == "Stunted_zscore"),
                            "Stunting")
plot_waste  <- make_volcano(filter(volc_df, Response == "Wasted_zscore"),
                            "Wasting")

# -------------------- 6. COMBINE & SAVE -------------------------------
combined <- plot_under + plot_stunt + plot_waste + plot_layout(ncol = 3)
ggsave("EnhancedVolcano_Underweight_Stunted_Wasted_0.1.png",
       combined, width = 30, height = 10, dpi = 300)

# -------------------- 7. SUMMARY STATS --------------------------------
volc_df %>%
  group_by(Response) %>%
  summarise(
    P_under_0.1 = sum(P_value < 0.1, na.rm = TRUE),
    absFC_over_1 = sum(abs(log2FC) > 1, na.rm = TRUE),
    P_and_FC     = sum(P_value < 0.1 & abs(log2FC) > 1, na.rm = TRUE)
  )

# Labels for verification (optional; remove if not needed)
volc_df$LabelShown[volc_df$Response == "Underweight_zscore" & volc_df$LabelShown != ""]
volc_df$LabelShown[volc_df$Response == "Stunted_zscore"    & volc_df$LabelShown != ""]
volc_df$LabelShown[volc_df$Response == "Wasted_zscore"     & volc_df$LabelShown != ""]



volc_df %>%
  group_by(Response) %>%
  summarise(
    # nominal
    P_under_0.1     = sum(P_value < 0.1, na.rm = TRUE),
    absFC_over_1     = sum(abs(log2FC) > 1, na.rm = TRUE),
    P_and_FC         = sum(P_value < 0.1 & abs(log2FC) > 1, na.rm = TRUE),
    
    # FDR-adjusted
    FDR_under_0.1   = sum(Adj_P < 0.1, na.rm = TRUE),
    FDR_and_FC       = sum(Adj_P < 0.1 & abs(log2FC) > 1, na.rm = TRUE)
  )

# # --- Build FDR-significant Underweight table (same as before) ---
# df_under <- volc_df %>%
#   dplyr::filter(Response == "Underweight_zscore", !is.na(P_value), !is.na(Adj_P)) %>%
#   dplyr::filter(Adj_P < 0.1) %>%
#   dplyr::mutate(
#     neglog10_p = -log10(P_value),
#     Direction  = dplyr::case_when(
#       log2FC > 0  ~ "Higher in Underweight",
#       log2FC < 0  ~ "Higher in Non-Underweight",
#       TRUE        ~ "No change"
#     )
#   ) %>%
#   dplyr::filter(is.finite(neglog10_p)) %>%
#   dplyr::slice_max(order_by = neglog10_p, n = 15, with_ties = FALSE) %>%
#   dplyr::mutate(
#     Metabolite = forcats::fct_reorder(Metabolite, neglog10_p),
#     stars = dplyr::case_when(
#       P_value < 0.001 ~ "***",
#       P_value < 0.01  ~ "**",
#       P_value < 0.05  ~ "*",
#       TRUE            ~ ""
#     )
#   )
# 
# # For placing stars a bit to the right of the point
# max_x  <- max(df_under$neglog10_p, na.rm = TRUE)
# buffer <- 0.03 * max_x
# df_under <- df_under %>%
#   dplyr::mutate(label_x = neglog10_p + buffer)
# 
# # --- Plot with stars ---
# ggplot(df_under, aes(x = neglog10_p, y = Metabolite, color = Direction)) +
#   geom_segment(aes(x = 0, xend = neglog10_p, y = Metabolite, yend = Metabolite),
#                linewidth = 0.6, alpha = 0.5) +
#   geom_point(size = 3) +
#   # significance stars (from Wilcoxon p-values)
#   geom_text(aes(x = label_x, y = Metabolite, label = stars),
#             size = 5, hjust = 0, show.legend = FALSE) +
#   labs(
#     title = "Underweight (FDR < 0.1): Metabolites",
#     subtitle = "Stars from Wilcoxon p-value between Underweight vs Non-Underweight",
#     x = expression(-log[10](p)),
#     y = NULL
#   ) +
#   scale_color_manual(
#     values = c("Higher in Underweight"      = "#e31a1c",
#                "Higher in Non-Underweight"  = "#1f78b4",
#                "No change"                  = "grey50")
#   ) +
#   # ensure room on the right for stars
#   coord_cartesian(xlim = c(0, max_x * 1.15)) +
#   theme_minimal(base_size = 14) +
#   theme(
#     legend.position = "top",
#     axis.text.y = element_text(size = 10)
#   )
# 
# # Optional: save
# ggsave("Underweight_FDRsig_metabolites_dotplot_with_stars_0.1.png",
#        width = 8, height = 6, dpi = 300)

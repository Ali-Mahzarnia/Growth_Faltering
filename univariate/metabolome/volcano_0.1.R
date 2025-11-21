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

# -------------------- Read & Prepare Main Data --------------------
# -- Underweight & Stunted --
data_us  %>%
  mutate(
    Underweight_zscore = ifelse(z_score_weight < -2, 1, 0),
    Stunted_zscore     = ifelse(z_score_length < -2, 1, 0)
  )

y_us <- as.matrix(data_us[, c("Underweight_zscore", "Stunted_zscore")])
data_us <- data_us[complete.cases(y_us), ]
y_us    <- y_us[complete.cases(y_us), ]
X_us    <- as.matrix(data_us[, 10:(ncol(data_us) - 3)])

# -- Wasted --
data_w  %>%
  mutate(Wasted_zscore = ifelse(z_score < -2, 1, 0))

y_w <- as.matrix(data_w[, "Wasted_zscore", drop = FALSE])
data_w <- data_w[complete.cases(y_w), ]
y_w    <- y_w[complete.cases(y_w), , drop = FALSE]
X_w    <- as.matrix(data_w[, 9:(ncol(data_w) - 2)])

# -------------------- Compute Stats for Each Outcome --------------------
calc_stats <- function(X, y_mat, resp_name) {
  df <- data.frame(
    Metabolite = colnames(X),
    log2FC     = NA_real_,
    P_value    = NA_real_,
    Response   = resp_name,
    stringsAsFactors = FALSE
  )
  
  for (i in seq_along(colnames(X))) {
    m <- X[, i]
    g1 <- m[y_mat[, resp_name] == 1]
    g0 <- m[y_mat[, resp_name] == 0]
    
    mean_g1 <- mean(g1, na.rm = TRUE)
    mean_g0 <- mean(g0, na.rm = TRUE)
    
    if (mean_g0 > 0 && mean_g1 > 0) {
      df$log2FC[i] <- log2(mean_g1 / mean_g0)
    }
    
    df$P_value[i] <- tryCatch(wilcox.test(m ~ y_mat[, resp_name])$p.value, error = function(e) NA_real_)
  }
  
  df$Adj_P <- p.adjust(df$P_value, "fdr")
  df$Z <- scale(df$log2FC)[, 1]
  return(df)
}

# -------------------- Run for All Three Outcomes --------------------
stats_list <- list(
  calc_stats(X_us, y_us, "Underweight_zscore"),
  calc_stats(X_us, y_us, "Stunted_zscore"),
  calc_stats(X_w,  y_w,  "Wasted_zscore")
)
volc_df <- bind_rows(stats_list)

# -------------------- Label Top 20 Significant Features --------------------
volc_df <- volc_df %>%
  group_by(Response) %>%
  arrange(P_value) %>%
  mutate(
    Rank        = row_number(),
    Significant = P_value < 0.1,
    LabelShown  = ifelse((Rank <= 10 | (P_value < 0.1 & abs(log2FC) > 1)), Metabolite, "")
  ) %>%
  ungroup()

# -------------------- Count Significant Features --------------------
sig_counts <- volc_df %>%
  group_by(Response) %>%
  summarise(
    Total_Significant = sum(Significant, na.rm = TRUE),
    With_Label        = sum(LabelShown != "", na.rm = TRUE)
  )
print(sig_counts)

# -------------------- Read Variable Info for Label Replacement --------------------
var_info <- read.csv("variable_info.csv", stringsAsFactors = FALSE)
name_lookup <- setNames(var_info$Compound.name, var_info$variable_id)

# Replace Metabolite names in LabelShown with compound names
volc_df$LabelShown <- ifelse(
  volc_df$LabelShown %in% names(name_lookup),
  name_lookup[volc_df$LabelShown],
  volc_df$LabelShown
)

# -------------------- Volcano Plot Function --------------------
make_volcano <- function(df, resp_label) {
  ymax <- max(-log10(df$P_value), na.rm = TRUE)
  xmax <- max(abs(df$log2FC),     na.rm = TRUE)
  
  EnhancedVolcano(
    df,
    lab              = df$LabelShown,
    selectLab        = df$LabelShown[df$LabelShown != ""],
    x                = "log2FC",
    y                = "P_value",
    pCutoff          = 0.1,
    FCcutoff         = 1,
    title            = paste(resp_label),
    subtitle         = "",
    caption          = NULL,
    pointSize        = 4,
    labSize          = 7,
    drawConnectors   = TRUE,
    boxedLabels      = FALSE,
    max.overlaps     = Inf,
    legendLabSize    = 14,
    legendIconSize   = 14,
    ylim             = c(0, ymax),
    xlim             = c(-xmax, xmax),
    axisLabSize      = 24
  ) +
    theme(
      axis.text     = element_text(size = 20),
      plot.title    = element_text(size = 26),
      plot.subtitle = element_text(size = 20),
      legend.text   = element_text(size = 16),
      legend.title  = element_text(size = 18)
    )
}

# -------------------- Generate and Save Plots --------------------
plot_under  <- make_volcano(filter(volc_df, Response == "Underweight_zscore"), "Underweight")
plot_stunt  <- make_volcano(filter(volc_df, Response == "Stunted_zscore"), "Stunting")
plot_waste  <- make_volcano(filter(volc_df, Response == "Wasted_zscore"), "Wasting")

combined <- plot_under + plot_stunt + plot_waste + plot_layout(ncol = 3)

ggsave("EnhancedVolcano_combined_metabolome_Underweight_Stunted_Wasted_0.1.png",
       combined, width = 30, height = 10, dpi = 300)

# -------------------- Summary Table --------------------
volc_df %>%
  group_by(Response) %>%
  summarise(
    P_under_0.1 = sum(P_value < 0.1, na.rm = TRUE),
    absFC_over_1 = sum(abs(log2FC) > 1, na.rm = TRUE),
    P_and_FC     = sum(P_value < 0.1 & abs(log2FC) > 1, na.rm = TRUE)
  )

# -------------------- Labels (Optional) --------------------
volc_df$LabelShown[volc_df$Response == "Underweight_zscore" & volc_df$LabelShown != ""]
volc_df$LabelShown[volc_df$Response == "Stunted_zscore"     & volc_df$LabelShown != ""]
volc_df$LabelShown[volc_df$Response == "Wasted_zscore"      & volc_df$LabelShown != ""]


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


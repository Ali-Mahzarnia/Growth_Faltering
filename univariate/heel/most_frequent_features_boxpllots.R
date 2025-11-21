# ==================== LIBRARIES ====================
library(dplyr)
library(tidyr)
library(vroom)
library(xlsx)
library(ggplot2)
library(patchwork)
library(purrr)
library(cowplot)




freq_weight <- read.xlsx2("Stacked_features_neg2_heel_underweight.xlsx", 1)
freq_length <- read.xlsx2("Stacked_features_neg2_heel_stunted.xlsx", 1)
freq_wasted <- read.xlsx2("Stacked_features_neg2_heel_wasted.xlsx", 1)

# ==================== 2. PREP & BINARISE ====================
freq_weight$Frequency <- as.numeric(freq_weight$Frequency)
freq_length$Frequency <- as.numeric(freq_length$Frequency)
freq_wasted$Frequency <- as.numeric(freq_wasted$Frequency)

keep <- complete.cases(data_orig$z_score_weight, data_orig$z_score_length)
data <- data_orig[keep, ] %>%
  mutate(
    Underweight = ifelse(z_score_weight < -2, 1, 0),
    Stunted     = ifelse(z_score_length < -2, 1, 0)
  )

data_wasted <- data_wasted %>%
  mutate(Wasted = ifelse(z_score < -2, 1, 0))

# ==================== 3. TOP FEATURES ====================
top_weight <- freq_weight %>% arrange(desc(Frequency)) %>% slice_head(n = 7) %>% pull(Feature)
top_length <- freq_length %>% arrange(desc(Frequency)) %>% slice_head(n = 7) %>% pull(Feature)
top_wasted <- freq_wasted %>% arrange(desc(Frequency)) %>% slice_head(n = 7) %>% pull(Feature)

# ==================== 4. LONG FORMAT FUNCTION ====================
longify <- function(df, outcome_col, outcome_label, features, freq_df) {
  df %>%
    select(all_of(features), !!sym(outcome_col)) %>%
    pivot_longer(all_of(features), names_to = "Feature", values_to = "Value") %>%
    rename(Group = !!sym(outcome_col)) %>%
    mutate(
      Group = factor(Group, levels = c(0, 1), labels = c("Control", "Case")),
      Outcome = outcome_label,
      Frequency = freq_df$Frequency[match(Feature, freq_df$Feature)]
    )
}

long_df <- bind_rows(
  longify(data, "Underweight", "Underweight", top_weight, freq_weight),
  longify(data, "Stunted",     "Stunted",     top_length, freq_length),
  longify(data_wasted, "Wasted", "Wasted",     top_wasted, freq_wasted)
)

# ==================== 5. BOXPLOT FUNCTION ====================
make_box <- function(df, trim = 0.01) {
  ylims <- quantile(df$Value, c(trim, 1 - trim), na.rm = TRUE)
  p     <- wilcox.test(Value ~ Group, df)$p.value
  star  <- case_when(
    p <= 0.001 ~ "***",
    p <= 0.01  ~ "**",
    p <= 0.05  ~ "*",
    TRUE       ~ "ns"
  )
  feature_name <- unique(df$Feature)
  freq_text <- paste0("Freq: ", unique(df$Frequency))
  
  ggplot(df, aes(x = Group, y = Value, fill = Group)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.75) +
    scale_y_continuous(limits = ylims, expand = c(0, 0)) +
    labs(title = feature_name, subtitle = freq_text, x = NULL, y = NULL) +
    annotate("text", x = 1.5, y = ylims[2] - 0.04 * diff(ylims),
             label = star, size = 7, fontface = "bold") +
    theme_minimal(base_size = 18) +
    theme(
      plot.title      = element_text(face = "bold", size = 20, hjust = 0.5),
      plot.subtitle   = element_text(size = 14, hjust = 0.5),
      axis.text       = element_text(face = "bold", size = 16),
      axis.title      = element_text(size = 14),
      panel.grid      = element_blank(),
      axis.line       = element_line(color = "black", linewidth = 0.5),
      legend.position = "none"
    )
}

# ==================== 6. GENERATE PLOTS ====================
plots_weight <- top_weight %>%
  set_names() %>%
  map(~ make_box(filter(long_df, Outcome == "Underweight", Feature == .x)))

plots_length <- top_length %>%
  set_names() %>%
  map(~ make_box(filter(long_df, Outcome == "Stunted", Feature == .x)))

plots_wasted <- top_wasted %>%
  set_names() %>%
  map(~ make_box(filter(long_df, Outcome == "Wasted", Feature == .x)))

row_weight <- plot_grid(plotlist = plots_weight, ncol = 7)
row_length <- plot_grid(plotlist = plots_length, ncol = 7)
row_wasted <- plot_grid(plotlist = plots_wasted, ncol = 7)

title_length <- ggdraw() + draw_label("Stunted (Z < −2)", fontface = "bold", size = 24, hjust = 0)
title_wasted <- ggdraw() + draw_label("Wasted (Z < −2)", fontface = "bold", size = 24, hjust = 0)

# ==================== 7. FINAL PLOT ====================
title_weight <- ggdraw() + draw_label("Underweight (Z < −2)", fontface = "bold", size = 24, hjust = 0)
title_stunted <- ggdraw() + draw_label("Stunted (Z < −2)", fontface = "bold", size = 24, hjust = 0)
title_wasted <- ggdraw() + draw_label("Wasted (Z < −2)", fontface = "bold", size = 24, hjust = 0)

final_plot <- plot_grid(
  title_weight, row_weight,
  title_stunted, row_length,
  title_wasted, row_wasted,
  ncol = 1,
  rel_heights = c(0.07, 1, 0.07, 1, 0.07, 1)
)
# ==================== 8. SAVE FIGURE ====================
ggsave("Boxplots_Top7_Underweight_Stunted_Wasted.png",
       plot   = final_plot,
       width  = 50,
       height = 27,
       units  = "cm",
       dpi    = 300)

# ==================== 9. REPORT EXACT P-VALUES ====================
get_pvals_consistent <- function(var_list, outcome_label) {
  map_df(var_list, function(feat) {
    df <- filter(long_df, Feature == feat, Outcome == outcome_label)
    ylims <- quantile(df$Value, c(0.05, 0.95), na.rm = TRUE)
    trimmed_df <- df
    p <- wilcox.test(Value ~ Group, data = trimmed_df)$p.value
    star <- case_when(
      p <= 0.001 ~ "***",
      p <= 0.01  ~ "**",
      p <= 0.05  ~ "*",
      TRUE       ~ "ns"
    )
    tibble(
      Outcome = outcome_label,
      Feature = feat,
      p_value = signif(p, 3),
      Significance = star
    )
  })
}

pvals_final <- bind_rows(
  get_pvals_consistent(top_weight, "Underweight"),
  get_pvals_consistent(top_length, "Stunted"),
  get_pvals_consistent(top_wasted, "Wasted")
)

print(pvals_final)

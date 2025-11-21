# ==================== LIBRARIES ====================
library(dplyr);  library(tidyr);  library(vroom);  library(xlsx)
library(ggplot2);  library(patchwork);  library(purrr);  library(cowplot);
library(readr)




freq_weight <- read.xlsx2("Stacked_features_neg2_met_underweight.xlsx", 1)
freq_length <- read.xlsx2("Stacked_features_neg2_met_stunted.xlsx", 1)
freq_wasted <- read.xlsx2("Stacked_features_neg2_met_wasted.xlsx", 1)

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

# ==================== 3. TOP-7 FEATURES ====================
top7_weight <- freq_weight %>% arrange(desc(Frequency)) %>% slice_head(n = 7) %>% pull(Feature)
top7_length <- freq_length %>% arrange(desc(Frequency)) %>% slice_head(n = 7) %>% pull(Feature)
top7_wasted <- freq_wasted %>% arrange(desc(Frequency)) %>% slice_head(n = 7) %>% pull(Feature)

# ==================== NEW: COMPOUND LOOK-UP ====================
variable_info <- read_csv("variable_info.csv") |>
  select(variable_id, Compound.name)

lookup_compound <- setNames(variable_info$Compound.name, variable_info$variable_id)


lookup_compound[ lookup_compound =="Yohimban-16-carboxylic acid, 11,17-dimethoxy-18-[(3,4,5-trimethoxybenzoyl)oxy]-, methyl ester, (3beta,16beta,17alpha,18beta,20alpha)-" ] <- "Yohimban methyl ester"






get_title <- function(id, max_chars = 18) {
  name <- lookup_compound[id]
  if (is.na(name) || name == "") return(id)
  
  if (nchar(name) > max_chars) {
    break_positions <- gregexpr("[- ]", name)[[1]]
    if (length(break_positions) > 0 && break_positions[1] != -1) {
      mid <- nchar(name) / 2
      best_break <- break_positions[which.min(abs(break_positions - mid))]
      line1 <- substr(name, 1, best_break)
      line2 <- substr(name, best_break + 1, nchar(name))
      if (nchar(line1) > max_chars || nchar(line2) > max_chars) {
        target_line <- if (nchar(line1) >= nchar(line2)) line1 else line2
        bp <- gregexpr("[- ]", target_line)[[1]]
        if (length(bp) > 0 && bp[1] != -1) {
          mid2 <- nchar(target_line) / 2
          best_break2 <- bp[which.min(abs(bp - mid2))]
          part1 <- substr(target_line, 1, best_break2)
          part2 <- substr(target_line, best_break2 + 1, nchar(target_line))
          if (nchar(line1) >= nchar(line2)) {
            name <- paste0(part1, "\n", part2, "\n", line2)
          } else {
            name <- paste0(line1, "\n", part1, "\n", part2)
          }
        } else {
          name <- paste0(line1, "\n", line2)
        }
      } else {
        name <- paste0(line1, "\n", line2)
      }
    }
  }
  return(name)
}

# ==================== 4. LONG FORMAT MAKER ====================
longify <- function(df, outcome_col, label, features, freq_df) {
  df %>%
    select(all_of(features), !!sym(outcome_col)) %>%
    pivot_longer(all_of(features), names_to = "Feature", values_to = "Value") %>%
    rename(Group = !!sym(outcome_col)) %>%
    mutate(
      Group     = factor(Group, 0:1, c("Control", "Case")),
      Outcome   = label,
      Frequency = freq_df$Frequency[match(Feature, freq_df$Feature)]
    )
}

long_df <- bind_rows(
  longify(data, "Underweight", "Underweight", top7_weight, freq_weight),
  longify(data, "Stunted",     "Stunted",     top7_length, freq_length),
  longify(data_wasted, "Wasted", "Wasted",     top7_wasted, freq_wasted)
)

# ==================== 5. BOXPLOT FUNCTION (EXTRA-LARGE TEXT) ====================
make_box <- function(df, trim = 0.05) {
  ylims <- quantile(df$Value, c(trim, 1 - trim), na.rm = TRUE)
  p     <- wilcox.test(Value ~ Group, df)$p.value
  star  <- case_when(
    p <= 0.001 ~ "***",
    p <= 0.01  ~ "**",
    p <= 0.05  ~ "*",
    TRUE       ~ "ns"
  )
  freq_text <- paste0("Freq: ", unique(df$Frequency))
  
  ggplot(df, aes(Group, Value, fill = Group)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.75) +
    scale_y_continuous(limits = ylims, expand = c(0, 0)) +
    labs(title = get_title(unique(df$Feature)), subtitle = freq_text, x = NULL, y = NULL) +
    theme_minimal(base_size = 18) +
    theme(
      plot.title      = element_text(face = "bold", size = 28, hjust = 0.5),
      plot.subtitle   = element_text(size = 18, hjust = 0.5),
      axis.text       = element_text(face = "bold", size = 28),
      axis.title      = element_text(size = 16),
      panel.grid      = element_blank(),
      axis.line       = element_line(color = "black", linewidth = 0.5),
      legend.position = "none"
    ) +
    annotate("text", x = 1.5, y = ylims[2] - 0.25 * diff(ylims),
             label = star, size = 14, fontface = "bold")
}

# ==================== 6. GENERATE PLOTS ====================
plots_weight <- top7_weight %>%
  set_names() %>%
  map(~ make_box(filter(long_df, Outcome == "Underweight", Feature == .x)))

plots_length <- top7_length %>%
  set_names() %>%
  map(~ make_box(filter(long_df, Outcome == "Stunted", Feature == .x)))

plots_wasted <- top7_wasted %>%
  set_names() %>%
  map(~ make_box(filter(long_df, Outcome == "Wasted", Feature == .x)))

row_weight <- plot_grid(plotlist = plots_weight, ncol = 7)
row_length <- plot_grid(plotlist = plots_length, ncol = 7)
row_wasted <- plot_grid(plotlist = plots_wasted, ncol = 7)

title_underweight <- ggdraw() + draw_label("Underweight (Z < -2)", fontface = "bold", size = 32, hjust = 0)
title_length <- ggdraw() + draw_label("Stunting (Z < −2)", fontface = "bold", size = 32, hjust = 0)
title_wasted <- ggdraw() + draw_label("Wasting (Z < −2)", fontface = "bold", size = 32, hjust = 0)

# ==================== 7. FINAL PLOT ====================
final_plot <- plot_grid(
  title_underweight, row_weight,
  title_length,     row_length,
  title_wasted,     row_wasted,
  ncol = 1,
  rel_heights = c(0.08, 1, 0.08, 1, 0.08, 1)
)
# ==================== 8. SAVE FIGURE ====================
ggsave("Boxplots_Top7_Underweight_Stunted_Wasted_Metabolome.png",
       plot   = final_plot,
       width  = 90,
       height = 50,
       units  = "cm",
       dpi    = 300)

# ==================== 9. REPORT P-VALUES ====================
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
  get_pvals_consistent(top7_weight, "Underweight"),
  get_pvals_consistent(top7_length, "Stunted"),
  get_pvals_consistent(top7_wasted, "Wasted")
)

##########



# Get matching compound names for the features
matched_compounds <- lookup_compound[pvals_final$Feature]



# Combine into a data frame showing Feature → Compound name (if exists)
feature_compound_map <- tibble(
  # Feature        = pvals_final$Feature,
  Compound_name  = ifelse(!is.na(matched_compounds) & matched_compounds != "",
                          matched_compounds,
                          NA),
  Significance = pvals_final$Significance
)

print(feature_compound_map)
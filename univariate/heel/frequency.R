# -------------------- Load Libraries --------------------
library(vroom)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(xlsx)
library(stringr)
library(forcats)

# -------------------- 1) READ & PREPARE DATA --------------------
# Underweight & Stunted dataset

data_us$Underweight_zscore <- ifelse(data_us$z_score_weight  < -2, 1, 0)
data_us$Stunted_zscore     <- ifelse(data_us$z_score_length < -2, 1, 0)

# Feature matrix (adjust column range if needed)
X_us <- as.matrix(data_us[, 10:(ncol(data_us) - 3)])
y_under <- data_us$Underweight_zscore
y_stunt <- data_us$Stunted_zscore
feature_names_us <- colnames(X_us)

# Wasted dataset

data_w$Wasted_zscore <- ifelse(data_w$z_score < -2, 1, 0)
X_w <- as.matrix(data_w[, 9:(ncol(data_w) - 2)])
y_waste <- data_w$Wasted_zscore
feature_names_w <- colnames(X_w)

# -------------------- 2) READ FREQUENCY TABLES (Feature, Frequency) ----
# Make sure the Excel files have columns exactly: "Feature", "Frequency"
circ_under <- xlsx::read.xlsx2("Stacked_features_neg2_heel_underweight.xlsx", 1,
                               stringsAsFactors = FALSE)
circ_stunt <- xlsx::read.xlsx2("Stacked_features_neg2_heel_stunted.xlsx",   1,
                               stringsAsFactors = FALSE)
circ_waste <- xlsx::read.xlsx2("Stacked_features_neg2_heel_wasted.xlsx",    1,
                               stringsAsFactors = FALSE)

# Coerce types & clean names
circ_under$Feature   <- as.character(circ_under$Feature)
circ_stunt$Feature   <- as.character(circ_stunt$Feature)
circ_waste$Feature   <- as.character(circ_waste$Feature)
circ_under$Frequency <- suppressWarnings(as.numeric(circ_under$Frequency))
circ_stunt$Frequency <- suppressWarnings(as.numeric(circ_stunt$Frequency))
circ_waste$Frequency <- suppressWarnings(as.numeric(circ_waste$Frequency))

# If Frequency is 0–100, convert to 0–1 (auto-detect)
scale_if_100 <- function(x) {
  if (max(x, na.rm = TRUE) > 1.5) x/100 else x
}
circ_under$Frequency <- scale_if_100(circ_under$Frequency)
circ_stunt$Frequency <- scale_if_100(circ_stunt$Frequency)
circ_waste$Frequency <- scale_if_100(circ_waste$Frequency)

# -------------------- 3) PER-FEATURE STATS (no big functions) -----------
# Helper tiny snippet: compute stats for a matrix X and binary y
compute_stats <- function(X, y, feature_names) {
  log2FC  <- rep(NA_real_, ncol(X))
  pvalue  <- rep(NA_real_, ncol(X))
  
  for (j in seq_len(ncol(X))) {
    m  <- X[, j]
    g1 <- m[y == 1]
    g0 <- m[y == 0]
    
    m1 <- mean(g1, na.rm = TRUE)
    m0 <- mean(g0, na.rm = TRUE)
    if (is.finite(m1) && is.finite(m0) && m1 > 0 && m0 > 0) {
      log2FC[j] <- log2(m1 / m0)
    } else {
      log2FC[j] <- NA_real_
    }
    
    wtest <- try(stats::wilcox.test(m ~ y), silent = TRUE)
    pvalue[j] <- if (inherits(wtest, "try-error")) NA_real_ else wtest$p.value
  }
  
  out <- data.frame(
    Feature = feature_names,
    log2FC  = log2FC,
    P_value = pvalue,
    stringsAsFactors = FALSE
  )
  out$Adj_P <- p.adjust(out$P_value, method = "fdr")
  out$Direction <- dplyr::case_when(
    out$log2FC >  0 ~ "Higher in Case",
    out$log2FC <  0 ~ "Higher in Control",
    TRUE            ~ "No change"
  )
  out
}

stats_under <- compute_stats(X_us, y_under, feature_names_us)
stats_stunt <- compute_stats(X_us, y_stunt, feature_names_us)
stats_waste <- compute_stats(X_w,  y_waste, feature_names_w)

# -------------------- 4) MERGE WITH FREQUENCY (x-axis = Frequency) ------
df_under <- dplyr::left_join(circ_under, stats_under, by = "Feature")
df_stunt <- dplyr::left_join(circ_stunt, stats_stunt, by = "Feature")
df_waste <- dplyr::left_join(circ_waste, stats_waste, by = "Feature")

# Add stars for nominal p
make_stars <- function(p) {
  dplyr::case_when(
    is.na(p)        ~ "",
    p < 0.001       ~ "***",
    p < 0.01        ~ "**",
    p < 0.05        ~ "*",
    TRUE            ~ ""
  )
}
df_under$stars <- make_stars(df_under$P_value)
df_stunt$stars <- make_stars(df_stunt$P_value)
df_waste$stars <- make_stars(df_waste$P_value)

# Order by frequency (or by -log10 p); limit to top-N to keep plots readable
# topN <- 20


# ---- helper: order first by Frequency (desc), then P_value (asc), NAs last; keep that order on y ----
order_and_factor <- function(df, topN) {
  df %>%
    dplyr::arrange(dplyr::desc(Frequency), is.na(P_value), P_value) %>%  # tie-breaker on smaller p
    dplyr::slice_head(n = topN) %>%
    dplyr::mutate(Feature = factor(Feature, levels = rev(Feature)))      # keep arranged order in plot
}

# apply
topN <- 20
df_under <- order_and_factor(df_under, topN)
df_stunt <- order_and_factor(df_stunt, topN)
df_waste <- order_and_factor(df_waste, topN)


# 
# 
# df_under <- df_under %>% arrange(desc(Frequency)) %>% slice_head(n = topN)
# df_stunt <- df_stunt %>% arrange(desc(Frequency)) %>% slice_head(n = topN)
# df_waste <- df_waste %>% arrange(desc(Frequency)) %>% slice_head(n = topN)

# Factor for nice y ordering
# df_under$Feature <- forcats::fct_reorder(df_under$Feature, df_under$Frequency)
# df_stunt$Feature <- forcats::fct_reorder(df_stunt$Feature, df_stunt$Frequency)
# df_waste$Feature <- forcats::fct_reorder(df_waste$Feature, df_waste$Frequency)

# -------------------- 5) PLOTS (x = Frequency 0–1) ----------------------
# You can nudge star position up/down with vjust, and move right via hjust/x+offset
star_dx <- 0.02   # moves stars slightly to the right of the point
star_vj <- 0.8   # lowers/raises stars so you can write extra text on next line if needed

plot_under <- ggplot(df_under, aes(x = Frequency, y = Feature, color = Direction)) +
  geom_segment(aes(x = 0, xend = Frequency, y = Feature, yend = Feature),
               linewidth = 0.6, alpha = 0.5) +
  geom_point(size = 3) +
  geom_text(aes(x = pmin(Frequency + star_dx, 1), y = Feature, label = stars),
            size = 15, hjust = 0, vjust = star_vj, show.legend = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_color_manual(values = c("Higher in Case"="firebrick",
                                "Higher in Control"="steelblue",
                                "No change"="grey50")) +
  labs(title = "Underweight",
       # subtitle = "x = selection frequency",
       x = "Frequency", y = NULL) +
  theme_minimal(base_size = 20) +   # bigger base size
  theme(
    legend.position = "top",
    axis.text.y     = element_text(size = 26, face = "bold"),
    axis.text.x     = element_text(size = 18),
    plot.title      = element_text(size = 28, face = "bold"),
    plot.subtitle   = element_text(size = 22),
    legend.text     = element_text(size = 26, face = "bold"),
    legend.title    = element_text(size = 26, face = "bold"),  # bigger + bold
  )
plot_stunt <- ggplot(df_stunt, aes(x = Frequency, y = Feature, color = Direction)) +
  geom_segment(aes(x = 0, xend = Frequency, y = Feature, yend = Feature),
               linewidth = 0.6, alpha = 0.5) +
  geom_point(size = 3) +
  geom_text(aes(x = pmin(Frequency + star_dx, 1), y = Feature, label = stars),
            size = 15, hjust = 0, vjust = star_vj, show.legend = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_color_manual(values = c("Higher in Case"="firebrick",
                                "Higher in Control"="steelblue",
                                "No change"="grey50")) +
  labs(title = "Stunting ",
       # subtitle = " x = selection frequency",
       x = "Frequency", y = NULL) +
  theme_minimal(base_size = 20) +   # bigger base size
  theme(
    legend.position = "top",
    axis.text.y     = element_text(size = 26, face = "bold"),
    axis.text.x     = element_text(size = 18),
    plot.title      = element_text(size = 28, face = "bold"),
    plot.subtitle   = element_text(size = 22),
    legend.text     = element_text(size = 26, face = "bold"),
    legend.title    = element_text(size = 26, face = "bold"),  # bigger + bold
  )

plot_waste <- ggplot(df_waste, aes(x = Frequency, y = Feature, color = Direction)) +
  geom_segment(aes(x = 0, xend = Frequency, y = Feature, yend = Feature),
               linewidth = 0.6, alpha = 0.5) +
  geom_point(size = 3) +
  geom_text(aes(x = pmin(Frequency + star_dx, 1), y = Feature, label = stars),
            size = 15, hjust = 0, vjust = star_vj, show.legend = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_color_manual(values = c("Higher in Case"="firebrick",
                                "Higher in Control"="steelblue",
                                "No change"="grey50")) +
  labs(title = "Wasting",
       # subtitle = "x = selection frequency",
       x = "Frequency", y = NULL) +
  theme_minimal(base_size = 20) +   # bigger base size
  theme(
    legend.position = "top",
    axis.text.y     = element_text(size = 26, face = "bold"),
    axis.text.x     = element_text(size = 18),
    plot.title      = element_text(size = 28, face = "bold"),
    plot.subtitle   = element_text(size = 22),
    legend.text     = element_text(size = 26, face = "bold"),
    legend.title    = element_text(size = 26, face = "bold"),  # bigger + bold
  )

# -------------------- 6) COMBINE & SAVE -------------------------------
plot_under <- plot_under +
  scale_x_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(10, 40, 10, 10))

plot_stunt <- plot_stunt +
  scale_x_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(10, 40, 10, 10))

plot_waste <- plot_waste +
  scale_x_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(10, 40, 10, 10))


combined <- plot_under + plot_stunt + plot_waste + plot_layout(ncol = 3)
ggsave("Freq_vs_Feature_Under_Stunt_Waste.png", combined, width = 30, height = 10, dpi = 300)

# -------------------- 7) OPTIONAL: EXPORT MERGED TABLES ----------------
openxlsx::write.xlsx(df_under, "Underweight_freq_stats.xlsx", overwrite = TRUE)
openxlsx::write.xlsx(df_stunt, "Stunted_freq_stats.xlsx",    overwrite = TRUE)
openxlsx::write.xlsx(df_waste, "Wasted_freq_stats.xlsx",     overwrite = TRUE)






######### 



# -------------------- 8) EXTRACT NAMES IN FIGURE ORDER (top -> bottom) ----
get_figure_order <- function(df) {
  # If the plot used a factor for y, ggplot puts the first level at the BOTTOM.
  # So the visual order TOP->BOTTOM is rev(levels). Fallback: rev(unique()).
  if (is.factor(df$Feature)) rev(levels(df$Feature)) else rev(unique(df$Feature))
}

# Underweight
under_ord <- get_figure_order(df_under)
under_names <- df_under %>%
  dplyr::distinct(Feature, Direction) %>%
  dplyr::slice(match(under_ord, Feature)) %>%
  dplyr::mutate(FigureOrder = dplyr::row_number())  # 1 = top
# cat("\nUnderweight (top -> bottom):\n")
# print(under_names)

# Stunted
stunt_ord <- get_figure_order(df_stunt)
stunt_names <- df_stunt %>%
  dplyr::distinct(Feature, Direction) %>%
  dplyr::slice(match(stunt_ord, Feature)) %>%
  dplyr::mutate(FigureOrder = dplyr::row_number())
# cat("\nStunted (top -> bottom):\n")
# print(stunt_names)

# Wasted
waste_ord <- get_figure_order(df_waste)
waste_names <- df_waste %>%
  dplyr::distinct(Feature, Direction) %>%
  dplyr::slice(match(waste_ord, Feature)) %>%
  dplyr::mutate(FigureOrder = dplyr::row_number())
# cat("\nWasted (top -> bottom):\n")
# print(waste_names)

# Optional: as plain character lines you can paste into captions
under_list <- paste0(seq_along(under_ord), ". ", under_ord, " (", under_names$Direction, ")")
stunt_list <- paste0(seq_along(stunt_ord), ". ", stunt_ord, " (", stunt_names$Direction, ")")
waste_list <- paste0(seq_along(waste_ord), ". ", waste_ord, " (", waste_names$Direction, ")")

cat("\nUnderweight list:\n", paste(under_list[1:5], collapse = "\n"), "\n", sep = "")
cat("\nStunted list:\n",    paste(stunt_list[1:5], collapse = "\n"), "\n", sep = "")
cat("\nWasted list:\n",     paste(waste_list[1:5], collapse = "\n"), "\n", sep = "")

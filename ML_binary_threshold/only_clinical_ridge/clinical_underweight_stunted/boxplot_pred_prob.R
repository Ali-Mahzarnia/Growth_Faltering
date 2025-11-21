# ── Libraries ─────────────────────────────────────────────────────────────
library(ggplot2)
library(readxl)
library(stringr)

# ── File List ─────────────────────────────────────────────────────────────
files <- c(
  "EN_avg_probabilities_stunted.xlsx",
  "EN_raw_probabilities_stunted.xlsx",
  "EN_avg_probabilities_underweight.xlsx",
  "EN_raw_probabilities_underweight.xlsx"
)

# ── Loop Over Each File ───────────────────────────────────────────────────
for (file in files) {
  # Read the Excel file
  df <- read_excel(file)
  
  # Convert label to factor for boxplot grouping (lock order 0,1)
  df$TrueLabel <- factor(df$TrueLabel, levels = c(0, 1), labels = c("0", "1"))
  
  # Wilcoxon Test for significance
  pval <- wilcox.test(Probability ~ TrueLabel, data = df)$p.value
  sig_label <- ifelse(pval < 0.001, "***",
                      ifelse(pval < 0.01,  "**",
                             ifelse(pval < 0.05,  "*",  "ns")))
  
  # Extract keyword for outcome and type
  outcome <- str_extract(tolower(file), "stunted|underweight")
  outcome_title <- str_to_title(outcome)
  outcome_title <- ifelse(outcome == "stunted", "Stunting", str_to_title(outcome))
  
  type <- if (grepl("avg", file)) "Average" else ""
  
  # ── Dynamic y-limits: zoom to central quantiles so boxes are visible ──
  ylo <- quantile(df$Probability, 0.1, na.rm = TRUE)
  yhi <- quantile(df$Probability, 0.9, na.rm = TRUE)
  if (!is.finite(ylo) || !is.finite(yhi)) {
    ylo <- min(df$Probability, na.rm = TRUE)
    yhi <- max(df$Probability, na.rm = TRUE)
  }
  span <- max(1e-6, yhi - ylo)
  pad  <- if (span < 0.10) 0.05 else 0.08 * span
  y_limits <- c(max(0, ylo - pad), min(1, yhi + pad))
  
  # Place the significance stars just under the top of the zoomed panel
  star_y <- y_limits[2] - 0.04 * (y_limits[2] - y_limits[1])
  
  
  
  # Force evenly spaced breaks every 0.1 within range (one decimal each) #### new 
  brks <- seq(
    from = floor(y_limits[1] * 10) / 10,
    to   = ceiling(y_limits[2] * 10) / 10,
    by   = 0.1
  )
  brks <- round(brks, 1)
  
  # Set PNG filename
  output_file <- str_replace(file, "\\.xlsx$", ".png")
  output_file <- str_replace(output_file, "EN_", "Boxplot_EN_")
  
  # Save to PNG
  png(filename = output_file, width = 12, height = 12, units = "in", res = 300)
  print(
    ggplot(df, aes(x = TrueLabel, y = Probability, fill = TrueLabel)) +
      geom_boxplot(color = "black", linewidth = 1.8, width = 0.5, outlier.shape = NA) +
      scale_fill_manual(values = c("lightblue", "lightcoral")) +
      scale_x_discrete(limits = c("0","1"), drop = FALSE) +
      scale_y_continuous(
        breaks = brks,
        labels = function(x) sprintf("%.1f", x)
      ) +
      labs(
        x = "",
        y = "Predicted Probability",
        title = paste(type, outcome_title)
      ) +
      theme_minimal(base_size = 22) +
      theme(
        plot.title = element_text(size = 60, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 60, face = "bold"),
        axis.text  = element_text(size = 70, face = "bold"),
        axis.line  = element_line(color = "black", linewidth = 1),
        panel.grid = element_blank(),
        legend.position = "none"
      ) +
      stat_summary(fun = mean, geom = "point", shape = 23, size = 12, fill = "white") +
      coord_cartesian(ylim = y_limits) +
      annotate("text", x = 1.5, y = star_y, label = sig_label, size = 40, fontface = "bold")
  )
  dev.off()
}

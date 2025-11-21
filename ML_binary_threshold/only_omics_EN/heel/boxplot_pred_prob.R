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
  
  # Convert label to factor for boxplot grouping
  df$TrueLabel <- factor(df$TrueLabel, levels = c(0, 1), labels = c("0", "1"))
  
  # Wilcoxon Test for significance
  pval <- wilcox.test(Probability ~ TrueLabel, data = df)$p.value
  sig_label <- ifelse(pval < 0.001, "***",
                      ifelse(pval < 0.01, "**",
                             ifelse(pval < 0.05, "*", "ns")))
  
  # Extract keyword for outcome and type
  outcome <- str_extract(tolower(file), "stunted|underweight")
  outcome_title <- str_to_title(outcome)
  
  # type <- if (grepl("avg", file)) "Average" else "Raw"
  type <- if (grepl("avg", file)) "Average" else ""
  
  
  # Set PNG filename
  output_file <- str_replace(file, "\\.xlsx$", ".png")
  output_file <- str_replace(output_file, "EN_", "Boxplot_EN_")
  
  # Save to PNG
  png(filename = output_file, width = 12, height = 18, units = "in", res = 300)
  
  print(
    ggplot(df, aes(x = TrueLabel, y = Probability, fill = TrueLabel)) +
      geom_boxplot(color = "black", linewidth = 1.8, width = 0.5, outlier.shape = NA) +
      scale_fill_manual(values = c("lightblue", "lightcoral")) +
      labs(
        x = "",
        y = "Predicted Probability",
        title = paste( type,  outcome_title)
      ) +
      theme_minimal(base_size = 22) +
      theme(
        plot.title = element_text(size = 60, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 60, face = "bold"),
        axis.text = element_text(size = 70, face = "bold"),
        axis.line = element_line(color = "black", linewidth = 1),
        panel.grid = element_blank(),
        legend.position = "none"
      ) +
      stat_summary(fun = mean, geom = "point", shape = 23, size = 12, fill = "white") +
      annotate("text", x = 1.5, y = 0.95 * max(df$Probability, na.rm = TRUE),
               label = sig_label, size = 40, fontface = "bold")
  )
  
  dev.off()
}

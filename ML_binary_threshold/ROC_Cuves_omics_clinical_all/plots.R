# ── Libraries ───────────────────────────────────────────────
suppressPackageStartupMessages({
  library(openxlsx)
  library(dplyr)
  library(ggplot2)
  library(purrr)
  library(patchwork)   # for combining plots
  library(cowplot)     # just for get_legend()
  library(ragg)        # for crisp Arial/bold rendering (added)
})

# ── 0. Tag size to match magick labels (minimal addition) ───
TAG_SIZE_PX <- 200
SAVE_DPI    <- 300
TAG_SIZE_PT <- TAG_SIZE_PX * 72 / SAVE_DPI  # 140px @ 300dpi => 33.6pt

# ── 1. File map (all outcomes) ───────────────────────────────
files_all <- c(
  # Underweight/Stunted
  "EN_ROC_Heel_Underweight_Stunted_1.xlsx",
  "EN_ROC_Heel_Underweight_Stunted_2.xlsx",
  "EN_ROC_lip_Underweight_Stunted_1.xlsx",
  "EN_ROC_lip_Underweight_Stunted_2.xlsx",
  "EN_ROC_met_Underweight_Stunted_1.xlsx",
  "EN_ROC_met_Underweight_Stunted_2.xlsx",
  "EN_ROC_clinical_Underweight_Stunted_1.xlsx",
  "EN_ROC_clinical_Underweight_Stunted_2.xlsx",
  # Wasted
  "EN_ROC_Heel_Wasted_1.xlsx",
  "EN_ROC_Heel_Wasted_2.xlsx",
  "EN_ROC_lip_Wasted_1.xlsx",
  "EN_ROC_lip_Wasted_2.xlsx",
  "EN_ROC_met_Wasted_1.xlsx",
  "EN_ROC_met_Wasted_2.xlsx",
  "EN_ROC_clinical_Wasted_1.xlsx",
  "EN_ROC_clinical_Wasted_2.xlsx"
)

# ── 1b. Labels (rename + make threshold explicit) ────────────
labels_all <- c(
  # Underweight/Stunted
  "neonatal metabolome, T = −1", "neonatal metabolome, T = −2",
  "maternal lipidome, T = −1",   "maternal lipidome, T = −2",
  "maternal metabolome, T = −1", "maternal metabolome, T = −2",
  "clinical/demographic, T = −1","clinical/demographic, T = −2",
  # Wasted
  "neonatal metabolome, T = −1", "neonatal metabolome, T = −2",
  "maternal lipidome, T = −1",   "maternal lipidome, T = −2",
  "maternal metabolome, T = −1", "maternal metabolome, T = −2",
  "clinical/demographic, T = −1","clinical/demographic, T = −2"
)

palette_all <- c(
  "neonatal metabolome, T = −1"   = "#1f78b4",
  "neonatal metabolome, T = −2"   = "#e31a1c",
  "maternal lipidome, T = −1"     = "#ff7f00",
  "maternal lipidome, T = −2"     = "#6a3d9a",
  "maternal metabolome, T = −1"   = "#33a02c",
  "maternal metabolome, T = −2"   = "#b15928",
  "clinical/demographic, T = −1"  = "#1b9e77",
  "clinical/demographic, T = −2"  = "black"
)

# ── 2. Read & tag data ───────────────────────────────────────
all_df <- purrr::map2_dfr(
  files_all, labels_all,
  function(f, lbl) {
    df <- openxlsx::read.xlsx(xlsxFile = f, sheet = 1)
    df$Source <- lbl
    df
  }
)

all_df$Source <- factor(all_df$Source, levels = unique(labels_all))

# Nice titles as requested
title_map <- c(
  "Underweight" = "ROC Curves for Underweight",
  "Stunted"     = "ROC Curves for Stunting",
  "Wasted"      = "ROC Curves for Wasting"
)

# ── 3. ROC plotting function ─────────────────────────────────
make_roc_plot <- function(df, outcome_label, palette_named, level_order,
                          show_legend = FALSE) {
  sub <- df %>% dplyr::filter(Group == outcome_label)
  
  auc_tbl <- sub %>%
    dplyr::select(Source, AUC, Lower_CI, Upper_CI) %>%
    dplyr::distinct() %>%
    dplyr::arrange(Source)
  
  p <- ggplot(sub, aes(x = FPR, y = TPR, color = Source, fill = Source)) +
    geom_line(size = 0.6) +
    geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.2, color = NA) +
    geom_abline(linetype = "dashed") +
    scale_colour_manual(values = palette_named, breaks = level_order) +
    scale_fill_manual(values = palette_named, breaks = level_order) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(
      title  = title_map[[outcome_label]],
      x      = "False Positive Rate",
      y      = "True Positive Rate",
      colour = "Source and Threshold (T)",
      fill   = "Source and Threshold (T)"
    ) +
    theme_classic(base_size = 22) +
    theme(
      panel.grid       = element_blank(),
      plot.title       = element_text(size = 28, face = "bold"),
      axis.title.x     = element_text(size = 26, face = "bold"),
      axis.title.y     = element_text(size = 26, face = "bold"),
      axis.text        = element_text(size = 25),
      legend.title     = element_text(size = 22, face = "bold"),
      legend.text      = element_text(size = 22, face = "bold"),
      legend.key.size  = unit(1.5, "lines"),
      legend.position  = if (show_legend) "bottom" else "none"
    )
  
  # Bottom-right AUC text block
  y_start   <- 0.35
  y_spacing <- 0.045
  y_pos     <- seq(y_start, y_start - y_spacing * (nrow(auc_tbl) - 1), by = -y_spacing)
  
  for (i in seq_len(nrow(auc_tbl))) {
    row <- auc_tbl[i, ]
    txt <- sprintf("AUC = %.2f (%.2f–%.2f)", row$AUC, row$Lower_CI, row$Upper_CI)
    p <- p + annotate(
      "text",
      x = 1, y = y_pos[i],
      hjust = 1, vjust = 0,
      label = txt,
      colour = palette_named[as.character(row$Source)],
      fontface = "bold",
      size = 7
    )
  }
  
  return(p)
}

# ── 4. Make outcome plots ───────────────────────────────────
p_under <- make_roc_plot(all_df, "Underweight", palette_all, unique(labels_all))
p_stunt <- make_roc_plot(all_df, "Stunted",     palette_all, unique(labels_all))
p_waste <- make_roc_plot(all_df, "Wasted",      palette_all, unique(labels_all))

# ── 5. Extract a shared legend (unchanged behavior) ─────────
p_with_legend <- make_roc_plot(all_df, "Underweight", palette_all, unique(labels_all),
                               show_legend = TRUE)
shared_legend <- cowplot::get_legend(p_with_legend)

# ── 6. Arrange plots + legend with patchwork (tag styled) ───
final_plot <- (p_under + p_stunt + p_waste) +
  plot_layout(ncol = 3, guides = "collect") +
  plot_annotation(tag_levels = 'A') &
  theme(
    plot.tag = element_text(
      family = "Arial",
      face   = "bold",
      size   = TAG_SIZE_PT,    # pixel-matched to your magick labels
      colour = "black"
    ),
    plot.tag.position = c(0.01, 0.99),  # small nudge from corner
    legend.position   = "bottom"
  )

# ── 7. Save result (use ragg for true Arial/Bold) ───────────
ggsave(
  "3_ABC.png",
  final_plot, width = 24, height = 10, dpi = SAVE_DPI,
  device = ragg::agg_png
)


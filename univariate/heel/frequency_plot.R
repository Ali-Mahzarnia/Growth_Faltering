###############################################################################
#   Frequency vs. Significance Volcano Plot with Labeled Top Metabolites      #
#   (Binary Logistic Regression version – Underweight / Stunted / Wasted)     #
###############################################################################

# ── 0. Libraries ────────────────────────────────────────────────────────────
library(pROC)
library(parallel)
library(openxlsx)
library(vroom)
library(ggplot2)
library(gridExtra)
library(dplyr)
library(scales)
library(xlsx)
library(tidyr)
library(ggrepel)

# ── 1. Load data ────────────────────────────────────────────────────────────

## Frequency tables
circles_underweight <- xlsx::read.xlsx2("Stacked_features_neg2_heel_underweight.xlsx", 1)
circles_stunted     <- xlsx::read.xlsx2("Stacked_features_neg2_heel_stunted.xlsx", 1)
circles_wasted      <- xlsx::read.xlsx2("Stacked_features_neg2_heel_wasted.xlsx", 1)

# ── 2. Prepare matrices ─────────────────────────────────────────────────────
## Underweight & Stunted ------------------------------------------------------
y_mat_us <- data_us[, c("z_score_weight", "z_score_length")]
keep_us  <- complete.cases(y_mat_us)
data_us  <- data_us[keep_us, ]

X_mat_us <- as.matrix(data_us[, 10:(ncol(data_us)-1)])

## Wasted ---------------------------------------------------------------------
y_mat_w <- data_w$z_score
keep_w  <- !is.na(y_mat_w)
data_w  <- data_w[keep_w, ]

X_mat_w <- as.matrix(data_w[, 9:(ncol(data_w)-1)])

# ── 3. Binarize outcomes ────────────────────────────────────────────────────
y_bin_us <- data.frame(
  Underweight_zscore = ifelse(data_us$z_score_weight < -2, 1, 0),
  Stunted_zscore     = ifelse(data_us$z_score_length < -2, 1, 0)
)

y_bin_w <- data.frame(
  Wasted_zscore = ifelse(data_w$z_score < -2, 1, 0)
)

# ── 4. Logistic regression function (unchanged) ─────────────────────────────
run_logistic <- function(y_bin_mat, X, fdr = TRUE) {
  out <- vector("list", ncol(y_bin_mat))
  for (k in seq_along(colnames(y_bin_mat))) {
    resp <- colnames(y_bin_mat)[k]
    df <- data.frame(Metabolite = colnames(X),
                     Estimate   = NA_real_,
                     P_value    = NA_real_)
    for (i in seq_along(colnames(X))) {
      tryCatch({
        # --- NEW: use the same rows for both vectors ---
        mask <- !is.na(y_bin_mat[, k]) & !is.na(X[, i])
        y <- y_bin_mat[mask, k]
        x <- X[mask, i]
        
        # --- Wilcoxon p-value (matches Figure 6) ---
        df$P_value[i] <- wilcox.test(x ~ y)$p.value
        
        # effect-size proxy so Z_score still plots sensibly
        df$Estimate[i] <- median(x[y == 1], na.rm = TRUE) - median(x[y == 0], na.rm = TRUE)
      }, error = function(e) {
        df$Estimate[i] <- NA
        df$P_value[i]  <- NA
      })
    }
    
    # for (i in seq_along(colnames(X))) {
    #   tryCatch({
    #     model <- glm(y_bin_mat[, k] ~ X[, i], family = binomial)
    #     summ  <- summary(model)
    #     df$Estimate[i] <- summ$coefficients[2, 1]
    #     df$P_value[i]  <- summ$coefficients[2, 4]
    #   }, error = function(e) {
    #     df$Estimate[i] <- NA
    #     df$P_value[i]  <- NA
    #   })
    # }
    
    df$Adjusted_P_value <- if (fdr) p.adjust(df$P_value, "fdr") else df$P_value
    df$Z_score          <- (df$Estimate -
                              mean(df$Estimate, na.rm = TRUE)) /
      sd(df$Estimate,  na.rm = TRUE)
    df$Response         <- resp
    out[[k]] <- df
  }
  bind_rows(out)
}

# ── 5. Add frequency info ───────────────────────────────────────────────────
add_freq <- function(df, cu, cs, cw) {
  freq_tbl <- bind_rows(
    cu %>% rename(Metabolite = Feature, Frequency = Frequency) %>%
      mutate(Response = "Underweight_zscore"),
    cs %>% rename(Metabolite = Feature, Frequency = Frequency) %>%
      mutate(Response = "Stunted_zscore"),
    cw %>% rename(Metabolite = Feature, Frequency = Frequency) %>%
      mutate(Response = "Wasted_zscore")
  ) %>%
    mutate(Frequency = as.numeric(as.character(Frequency)) / 100)
  
  df %>%
    left_join(freq_tbl, by = c("Metabolite", "Response")) %>%
    replace_na(list(Frequency = 0))
}

# ── 6. Plotting function ────────────────────────────────────────────────────
plot_freq_vs_significance <- function(df, outfile, use_adj = TRUE) {
  y_col <- if (use_adj) "Adjusted_P_value" else "P_value"
  y_lab <- if (use_adj) "-log10(FDR adjusted P-value)" else "-log10(P-value)"
  tag   <- if (use_adj) "(FDR adjusted)" else ""
  
  build_panel <- function(sub, title_label) {
    sub <- sub %>%
      arrange(.data[[y_col]]) %>%
      mutate(label = ifelse(row_number() <= 10, Metabolite, NA))
    
    ggplot(sub, aes(x = Frequency,
                    y = -log10(.data[[y_col]]),
                    size = abs(Z_score),
                    label = label)) +
      geom_point(alpha = 0.8, color = "black", fill = "gray",
                 shape = 21, stroke = 0.5) +
      geom_text_repel(max.overlaps = 20, size = 7.5, fontface = "bold") +
      scale_size_continuous(
        name  = "Effect Size\n(|Z-score|)",
        range = c(2, 12),
        guide = guide_legend(title.position = "top", title.hjust = 0.5)
      ) +
      labs(title = paste0(title_label, " ", tag),
           x = "Frequency",
           y = y_lab) +
      xlim(0.4, 1) +      # <── Add this line
      theme_minimal(base_size = 20) +
      theme(
        axis.title.x = element_text(size = 24, face = "bold"),
        axis.title.y = element_text(size = 24, face = "bold"),
        axis.text.x  = element_text(size = 20, face = "bold"),
        axis.text.y  = element_text(size = 20, face = "bold"),
        legend.title = element_text(size = 20, face = "bold"),
        legend.text  = element_text(size = 18),
        legend.position = "top",
        legend.box      = "horizontal",
        plot.title      = element_text(size = 26, face = "bold", hjust = 0.5)
      )
  }
  
  p1 <- build_panel(df %>% filter(Response == "Underweight_zscore"), "Underweight")+
    theme(plot.margin = margin(20, 15, 10, 150))  # <- extra left padding
  p2 <- build_panel(df %>% filter(Response == "Stunted_zscore"),    "Stunting")
  p3 <- build_panel(df %>% filter(Response == "Wasted_zscore"),     "Wasting")
  
  png(outfile, width = 4200, height = 1200, res = 150)
  grid.arrange(p1, p2, p3, ncol = 3)
  dev.off()
}

# ── 7. Run logistic models ──────────────────────────────────────────────────
## Underweight & Stunted
volc_adj_us <- run_logistic(y_bin_us, X_mat_us, TRUE)
volc_raw_us <- run_logistic(y_bin_us, X_mat_us, FALSE)

## Wasted
volc_adj_w <- run_logistic(y_bin_w, X_mat_w, TRUE)
volc_raw_w <- run_logistic(y_bin_w, X_mat_w, FALSE)

## Combine results
volc_adj_bin <- bind_rows(volc_adj_us, volc_adj_w)
volc_raw_bin <- bind_rows(volc_raw_us, volc_raw_w)

# ── 8. Add frequency information ────────────────────────────────────────────
volc_adj_bin <- add_freq(volc_adj_bin,
                         circles_underweight,
                         circles_stunted,
                         circles_wasted)

volc_raw_bin <- add_freq(volc_raw_bin,
                         circles_underweight,
                         circles_stunted,
                         circles_wasted)

# ── 9. Plot and save ────────────────────────────────────────────────────────
plot_freq_vs_significance(volc_adj_bin,
                          "freq_vs_significance_LOGISTIC_ADJ.png", TRUE)

plot_freq_vs_significance(volc_raw_bin,
                          "freq_vs_significance_LOGISTIC_RAW.png", FALSE)



# ── 10. Convert PNGs to PDF via magick ──────────────────────────────────────
library(magick)

## Adjusted version (optional)
img_adj <- image_read("freq_vs_significance_LOGISTIC_ADJ.png")
image_write(
  image   = img_adj,
  path    = "freq_vs_significance_LOGISTIC_ADJ.pdf",
  format  = "pdf",
  density = 300
)

## RAW version (what you asked for)
img_raw <- image_read("freq_vs_significance_LOGISTIC_RAW.png")
image_write(
  image   = img_raw,
  path    = "freq_vs_significance_LOGISTIC_RAW.pdf",
  format  = "pdf",
  density = 300
)

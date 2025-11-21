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
library(readr)

# -------------------- 0) SETTINGS -----------------------
topN      <- 10
star_dx   <- 0.01   # star horizontal nudge
star_vj   <- 0.25   # star vertical nudge
base_size <- 20     # theme base
axis_y_sz <- 28     # y-axis label size
star_sz   <- 15     # star text size

# -------------------- 1) READ & PREPARE -----------------
# Maternal metabolome datasets

data_us$Underweight_zscore <- ifelse(data_us$z_score_weight  < -2, 1, 0)
data_us$Stunted_zscore     <- ifelse(data_us$z_score_length < -2, 1, 0)

X_us <- as.matrix(data_us[, 10:(ncol(data_us) - 3)])
y_under <- data_us$Underweight_zscore
y_stunt <- data_us$Stunted_zscore
feature_names_us <- colnames(X_us)


data_w$Wasted_zscore <- ifelse(data_w$z_score < -2, 1, 0)

X_w <- as.matrix(data_w[, 9:(ncol(data_w) - 2)])
y_waste <- data_w$Wasted_zscore
feature_names_w <- colnames(X_w)

# Frequency tables (must have columns: Feature, Frequency)
circ_under <- xlsx::read.xlsx2("Stacked_features_neg2_met_underweight.xlsx", 1, stringsAsFactors = FALSE)
circ_stunt <- xlsx::read.xlsx2("Stacked_features_neg2_met_stunted.xlsx",   1, stringsAsFactors = FALSE)
circ_waste <- xlsx::read.xlsx2("Stacked_features_neg2_met_wasted.xlsx",    1, stringsAsFactors = FALSE)

circ_under$Feature   <- as.character(circ_under$Feature)
circ_stunt$Feature   <- as.character(circ_stunt$Feature)
circ_waste$Feature   <- as.character(circ_waste$Feature)
circ_under$Frequency <- suppressWarnings(as.numeric(circ_under$Frequency))
circ_stunt$Frequency <- suppressWarnings(as.numeric(circ_stunt$Frequency))
circ_waste$Frequency <- suppressWarnings(as.numeric(circ_waste$Frequency))

# Auto-scale % to proportion
if (max(circ_under$Frequency, na.rm = TRUE) > 1.5) circ_under$Frequency <- circ_under$Frequency/100
if (max(circ_stunt$Frequency, na.rm = TRUE) > 1.5) circ_stunt$Frequency <- circ_stunt$Frequency/100
if (max(circ_waste$Frequency, na.rm = TRUE) > 1.5) circ_waste$Frequency <- circ_waste$Frequency/100

# Mapping: variable_id -> Compound.name
variable_info <- read_csv("variable_info.csv") |>
  select(variable_id, Compound.name)
variable_info$Compound.name[
  variable_info$Compound.name ==
    "Yohimban-16-carboxylic acid, 11,17-dimethoxy-18-[(3,4,5-trimethoxybenzoyl)oxy]-, methyl ester, (3beta,16beta,17alpha,18beta,20alpha)-"
] <- "Yohimban methyl ester"
variable_info$Compound.name[
  variable_info$Compound.name ==
    "(1S,9S)-11-methyl-7,11-diazatricyclo[7.3.1.0<2,7>]trideca-2,4-dien-6-one"
] <- "Diazatricyclo tridecadienone"

variable_info$Compound.name[
  variable_info$Compound.name == "4-Trimethylammoniobutanoic acid"
] <- "Trimethylbutanoic acid"




replacements <- c(
  "DL-pipecolic acid" = "Pipecolic acid",
  "Phenylethylmalonamide" = "PEMA",
  "Phenylacetylglutamine" = "PAG",
  "Dihydroxyvitamin d3" = "Vit D3 (diOH)",
  "Proline betaine" = "Pro-Bet",
  "Ala-leu" = "Ala-Leu dipeptide",
  "URIDINE-5-MONOPHOSPHATE" = "UMP",
  "Ursodeoxycholic acid" = "UDCA",
  "Succinic acid" = "Succinate",
  "epsilon-Caprolactam" = "Caprolactam",
  "Trimethylbutanoic acid" = "TMB acid",
  "Diazatricyclo tridecadienone" = "Diazatricyclo",
  "C18:1,dc fa" = "C18:1 dicarboxy FA",
  "C14:0 fa" = "C14:0 FA",
  "C12:0 fa" = "C12:0 FA",
  "C18:1,oh fa" = "C18:1 hydroxy FA",
  "Phenol sulphate" = "Phenyl sulfate",
  "3-Hydroxydodecanoic acid" = "3-OH-C12 FA",
  "Yohimban methyl ester" = "Yohimban ester"
)

variable_info$Compound.name <- dplyr::recode(variable_info$Compound.name, !!!replacements)





# -------------------- 2) STATS (INLINE, NO BIG FUNCS) ---
# Underweight stats
log2FC_u <- rep(NA_real_, ncol(X_us))
pval_u   <- rep(NA_real_, ncol(X_us))
for (j in seq_len(ncol(X_us))) {
  m  <- X_us[, j]
  g1 <- m[y_under == 1]
  g0 <- m[y_under == 0]
  m1 <- mean(g1, na.rm = TRUE); m0 <- mean(g0, na.rm = TRUE)
  if (is.finite(m1) && is.finite(m0) && m1 > 0 && m0 > 0) log2FC_u[j] <- log2(m1/m0)
  wt <- try(stats::wilcox.test(m ~ y_under), silent = TRUE)
  pval_u[j] <- if (inherits(wt, "try-error")) NA_real_ else wt$p.value
}
stats_under <- data.frame(Feature = feature_names_us, log2FC = log2FC_u, P_value = pval_u, stringsAsFactors = FALSE)
stats_under$Adj_P <- p.adjust(stats_under$P_value, "fdr")
stats_under$Direction <- ifelse(stats_under$log2FC > 0, "Higher in Case",
                                ifelse(stats_under$log2FC < 0, "Higher in Control", "No change"))

# Stunted stats
log2FC_s <- rep(NA_real_, ncol(X_us))
pval_s   <- rep(NA_real_, ncol(X_us))
for (j in seq_len(ncol(X_us))) {
  m  <- X_us[, j]
  g1 <- m[y_stunt == 1]
  g0 <- m[y_stunt == 0]
  m1 <- mean(g1, na.rm = TRUE); m0 <- mean(g0, na.rm = TRUE)
  if (is.finite(m1) && is.finite(m0) && m1 > 0 && m0 > 0) log2FC_s[j] <- log2(m1/m0)
  wt <- try(stats::wilcox.test(m ~ y_stunt), silent = TRUE)
  pval_s[j] <- if (inherits(wt, "try-error")) NA_real_ else wt$p.value
}
stats_stunt <- data.frame(Feature = feature_names_us, log2FC = log2FC_s, P_value = pval_s, stringsAsFactors = FALSE)
stats_stunt$Adj_P <- p.adjust(stats_stunt$P_value, "fdr")
stats_stunt$Direction <- ifelse(stats_stunt$log2FC > 0, "Higher in Case",
                                ifelse(stats_stunt$log2FC < 0, "Higher in Control", "No change"))

# Wasted stats
log2FC_w <- rep(NA_real_, ncol(X_w))
pval_w   <- rep(NA_real_, ncol(X_w))
for (j in seq_len(ncol(X_w))) {
  m  <- X_w[, j]
  g1 <- m[y_waste == 1]
  g0 <- m[y_waste == 0]
  m1 <- mean(g1, na.rm = TRUE); m0 <- mean(g0, na.rm = TRUE)
  if (is.finite(m1) && is.finite(m0) && m1 > 0 && m0 > 0) log2FC_w[j] <- log2(m1/m0)
  wt <- try(stats::wilcox.test(m ~ y_waste), silent = TRUE)
  pval_w[j] <- if (inherits(wt, "try-error")) NA_real_ else wt$p.value
}
stats_waste <- data.frame(Feature = feature_names_w, log2FC = log2FC_w, P_value = pval_w, stringsAsFactors = FALSE)
stats_waste$Adj_P <- p.adjust(stats_waste$P_value, "fdr")
stats_waste$Direction <- ifelse(stats_waste$log2FC > 0, "Higher in Case",
                                ifelse(stats_waste$log2FC < 0, "Higher in Control", "No change"))

# -------------------- 3) MERGE + LABELS ------------------
df_under <- dplyr::left_join(circ_under, stats_under, by = "Feature")
df_stunt <- dplyr::left_join(circ_stunt, stats_stunt, by = "Feature")
df_waste <- dplyr::left_join(circ_waste, stats_waste, by = "Feature")

df_under <- df_under %>% left_join(variable_info, by = c("Feature" = "variable_id")) %>%
  mutate(Feature_label = if_else(!is.na(Compound.name) & nzchar(Compound.name), Compound.name, Feature))
df_stunt <- df_stunt %>% left_join(variable_info, by = c("Feature" = "variable_id")) %>%
  mutate(Feature_label = if_else(!is.na(Compound.name) & nzchar(Compound.name), Compound.name, Feature))
df_waste <- df_waste %>% left_join(variable_info, by = c("Feature" = "variable_id")) %>%
  mutate(Feature_label = if_else(!is.na(Compound.name) & nzchar(Compound.name), Compound.name, Feature))

# Stars (nominal p)
df_under$stars <- ifelse(is.na(df_under$P_value), "", ifelse(df_under$P_value < 0.001, "***",
                                                             ifelse(df_under$P_value < 0.01, "**", ifelse(df_under$P_value < 0.05, "*", ""))))
df_stunt$stars <- ifelse(is.na(df_stunt$P_value), "", ifelse(df_stunt$P_value < 0.001, "***",
                                                             ifelse(df_stunt$P_value < 0.01, "**", ifelse(df_stunt$P_value < 0.05, "*", ""))))
df_waste$stars <- ifelse(is.na(df_waste$P_value), "", ifelse(df_waste$P_value < 0.001, "***",
                                                             ifelse(df_waste$P_value < 0.01, "**", ifelse(df_waste$P_value < 0.05, "*", ""))))

# -------------------- 4) TOP-10 BY FREQUENCY --------------
df_under <- df_under %>% arrange(desc(Frequency)) %>% slice_head(n = topN)
df_stunt <- df_stunt %>% arrange(desc(Frequency)) %>% slice_head(n = topN)
df_waste <- df_waste %>% arrange(desc(Frequency)) %>% slice_head(n = topN)

# Order labels so highest frequency appears at TOP
df_under$Feature_label <- forcats::fct_reorder(df_under$Feature_label, df_under$Frequency)
df_stunt$Feature_label <- forcats::fct_reorder(df_stunt$Feature_label, df_stunt$Frequency)
df_waste$Feature_label <- forcats::fct_reorder(df_waste$Feature_label, df_waste$Frequency)

# -------------------- 5) PLOTS ---------------------------
plot_under <- ggplot(df_under, aes(x = Frequency, y = Feature_label, color = Direction)) +
  geom_segment(aes(x = 0, xend = Frequency, y = Feature_label, yend = Feature_label),
               linewidth = 1, alpha = 0.6) +
  geom_point(size = 5) +
  geom_text(aes(x = pmin(Frequency + star_dx, 1), y = Feature_label, label = stars),
            size = star_sz, hjust = 0, vjust = star_vj, show.legend = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_color_manual(
    values = c("Higher in Case"="firebrick",
               "Higher in Control"="steelblue",
               "No change"="grey50"),
    labels = c("Higher in Case"    = "Higher in Cases",
               "Higher in Control" = "Higher in Controls",
               "No change"         = "No change"),
    name = NULL
  ) +
  labs(title = "Underweight",
       # subtitle = "x = selection frequency ",
       x = "Frequency ", y = NULL) +
  theme_minimal(base_size = base_size) +
  theme(legend.position = "top",
        axis.text.y   = element_text(size = axis_y_sz, face = "bold"),
        axis.text.x   = element_text(size = 18),
        plot.title    = element_text(size = 28, face = "bold"),
        plot.subtitle = element_text(size = 22),
        legend.text   = element_text(size = 28),
        legend.title  = element_text(size = 20))

plot_stunt <- ggplot(df_stunt, aes(x = Frequency, y = Feature_label, color = Direction)) +
  geom_segment(aes(x = 0, xend = Frequency, y = Feature_label, yend = Feature_label),
               linewidth = 1, alpha = 0.6) +
  geom_point(size = 5) +
  geom_text(aes(x = pmin(Frequency + star_dx, 1), y = Feature_label, label = stars),
            size = star_sz, hjust = 0, vjust = star_vj, show.legend = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_color_manual(
    values = c("Higher in Case"="firebrick",
               "Higher in Control"="steelblue",
               "No change"="grey50"),
    labels = c("Higher in Case"    = "Higher in Cases",
               "Higher in Control" = "Higher in Controls",
               "No change"         = "No change"),
    name = NULL
  ) +
  labs(title = "Stunting",
       # subtitle = "x = selection frequency ",
       x = "Frequency ", y = NULL) +
  theme_minimal(base_size = base_size) +
  theme(legend.position = "top",
        axis.text.y   = element_text(size = axis_y_sz, face = "bold"),
        axis.text.x   = element_text(size = 18),
        plot.title    = element_text(size = 28, face = "bold"),
        plot.subtitle = element_text(size = 22),
        legend.text   = element_text(size = 28),
        legend.title  = element_text(size = 20))

plot_waste <- ggplot(df_waste, aes(x = Frequency, y = Feature_label, color = Direction)) +
  geom_segment(aes(x = 0, xend = Frequency, y = Feature_label, yend = Feature_label),
               linewidth = 1, alpha = 0.6) +
  geom_point(size = 5) +
  geom_text(aes(x = pmin(Frequency + star_dx, 1), y = Feature_label, label = stars),
            size = star_sz, hjust = 0, vjust = star_vj, show.legend = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_color_manual(
    values = c("Higher in Case"="firebrick",
               "Higher in Control"="steelblue",
               "No change"="grey50"),
    labels = c("Higher in Case"    = "Higher in Cases",
               "Higher in Control" = "Higher in Controls",
               "No change"         = "No change"),
    name = NULL
  ) +
  labs(title = "Wasting",
       # subtitle = "x = selection frequency ",
       x = "Frequency ", y = NULL) +
  theme_minimal(base_size = base_size) +
  theme(legend.position = "top",
        axis.text.y   = element_text(size = axis_y_sz, face = "bold"),
        axis.text.x   = element_text(size = 18),
        plot.title    = element_text(size = 28, face = "bold"),
        plot.subtitle = element_text(size = 22),
        legend.text   = element_text(size = 28),
        legend.title  = element_text(size = 20))

# -------------------- 6) SAVE ----------------------------
combined <- plot_under + plot_stunt + plot_waste + plot_layout(ncol = 3)
ggsave("Freq_vs_Feature_Under_Stunt_Waste.png", combined, width = 35, height = 10, dpi = 300)

# -------------------- 7) EXPORT TABLES -------------------
openxlsx::write.xlsx(df_under, "Underweight_freq_stats.xlsx", overwrite = TRUE)
openxlsx::write.xlsx(df_stunt, "Stunted_freq_stats.xlsx",    overwrite = TRUE)
openxlsx::write.xlsx(df_waste, "Wasted_freq_stats.xlsx",     overwrite = TRUE)







######### 
# -------------------- 8) EXTRACT COMPOUND NAMES IN FIGURE ORDER ----------
get_figure_order <- function(df, label_col = "Feature_label") {
  lab <- df[[label_col]]
  # ggplot puts the *first* factor level at the BOTTOM, so TOP->BOTTOM = rev(levels)
  if (is.factor(lab)) rev(levels(lab)) else rev(unique(lab))
}

# Underweight (compound label + Direction)
under_ord_lbl <- get_figure_order(df_under, "Feature_label")
under_names_lbl <- df_under %>%
  dplyr::select(Feature_label, Direction) %>%
  dplyr::distinct() %>%
  dplyr::slice(match(under_ord_lbl, Feature_label)) %>%
  dplyr::mutate(FigureOrder = dplyr::row_number())  # 1 = top

cat("\nUnderweight (compound names; top -> bottom):\n")
print(under_names_lbl)

# Stunted
stunt_ord_lbl <- get_figure_order(df_stunt, "Feature_label")
stunt_names_lbl <- df_stunt %>%
  dplyr::select(Feature_label, Direction) %>%
  dplyr::distinct() %>%
  dplyr::slice(match(stunt_ord_lbl, Feature_label)) %>%
  dplyr::mutate(FigureOrder = dplyr::row_number())

cat("\nStunted (compound names; top -> bottom):\n")
print(stunt_names_lbl)

# Wasted
waste_ord_lbl <- get_figure_order(df_waste, "Feature_label")
waste_names_lbl <- df_waste %>%
  dplyr::select(Feature_label, Direction) %>%
  dplyr::distinct() %>%
  dplyr::slice(match(waste_ord_lbl, Feature_label)) %>%
  dplyr::mutate(FigureOrder = dplyr::row_number())

cat("\nWasted (compound names; top -> bottom):\n")
print(waste_names_lbl)

# Optional: plain lines to paste into a caption
under_list_lbl <- paste0(seq_along(under_ord_lbl), ". ",
                         under_ord_lbl, " (", under_names_lbl$Direction, ")")
stunt_list_lbl <- paste0(seq_along(stunt_ord_lbl), ". ",
                         stunt_ord_lbl, " (", stunt_names_lbl$Direction, ")")
waste_list_lbl <- paste0(seq_along(waste_ord_lbl), ". ",
                         waste_ord_lbl, " (", waste_names_lbl$Direction, ")")

cat("\nUnderweight (caption lines):\n", paste(under_list_lbl[1:5], collapse = "\n"), "\n", sep = "")
cat("\nStunted (caption lines):\n",    paste(stunt_list_lbl[1:5], collapse = "\n"), "\n", sep = "")
cat("\nWasted (caption lines):\n",     paste(waste_list_lbl[1:5], collapse = "\n"), "\n", sep = "")

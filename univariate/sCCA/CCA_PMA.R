

suppressPackageStartupMessages({
  library(vroom); library(dplyr); library(tidyr); library(readr)
  library(ggplot2); library(PMA)
})

# variable renaming for clinical variables
clin_rename <- c(
  "zimb"            = "Site (Zimbabwe)",
  "GAdelivery"      = "GA delivery",
  "AgeDelivery"     = "Age Delivery",
  "Multiple.Birth"  = "Multiple Birth",
  "months_age"      = NA_character_   # drop this variable entirely
)


clean_loadings <- function(df) {
  df %>%
    filter(!variable %in% names(clin_rename[clin_rename %in% NA])) %>%  # drop months_age
    mutate(variable = dplyr::recode(variable, !!!clin_rename))
}



set.seed(123, kind = "L'Ecuyer-CMRG")
cat(sprintf("PMA version: %s\n", as.character(utils::packageVersion("PMA"))))


clinical_vars <- c("Sex","Multiple.Birth","BirthWeight","AgeDelivery","BMI","GAdelivery","zimb")
omic_exclude  <- c("z_score_weight","z_score_length", "months_age")

# Penalties MUST be in (0,1] for PMA::CCA with type="standard"
penX_default <- 0.30
penY_default <- 0.70
clip01 <- function(x) pmin(pmax(x, 1e-3), 0.99)  # keep strictly (0,1)

K_pairs <- 3

# ===================== HEEL ======================
cat("\n================ HEEL (Neonatal metabolome) ================\n")
stopifnot(file.exists(files$heel))
df <- vroom::vroom(files$heel, show_col_types = FALSE)

# Ensure Sex exists and recode to 0/1
if (!"Sex" %in% names(df)) {
  sex_aliases <- intersect(c("Sex.of.infant","sex","newborn_sex","infant_sex"), names(df))
  if (length(sex_aliases) >= 1) df$Sex <- df[[sex_aliases[1]]]
}
z <- tolower(trimws(as.character(df$Sex)))
z[z %in% c("male","m","1","boy")]        <- "1"
z[z %in% c("female","f","0","2","girl")] <- "0"
z[z %in% c("", "na","n/a","unknown","u")] <- NA
suppressWarnings(df$Sex <- as.numeric(z))
drop_cols <- intersect(c("Sex.of.infant","sex","newborn_sex","infant_sex"), names(df))
if (length(drop_cols)) df <- df[, setdiff(names(df), drop_cols)]

# Clinical coercion to numeric (Sex left as-is)
present_clin <- intersect(clinical_vars, names(df))
for (nm in present_clin) {
  if (tolower(nm) == "sex") next
  x <- df[[nm]]
  if (!is.numeric(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) == 2) df[[nm]] <- as.numeric(factor(x, levels = ux)) - 1
    else                 df[[nm]] <- suppressWarnings(as.numeric(as.character(x)))
  }
}

# X (omics) and Y (clinicals)
omic_cols <- setdiff(names(df), present_clin)
omic_cols <- setdiff(omic_cols, omic_exclude)
omic_cols <- omic_cols[vapply(df[omic_cols], is.numeric, logical(1))]
X <- as.matrix(df[, omic_cols, drop = FALSE])
Y <- as.matrix(df[, present_clin, drop = FALSE])

# Complete cases, standardize, drop zero-variance
keep <- complete.cases(X) & complete.cases(Y)
X <- X[keep,, drop=FALSE]; Y <- Y[keep,, drop=FALSE]
sx <- apply(X, 2, sd, na.rm = TRUE); sy <- apply(Y, 2, sd, na.rm = TRUE)
X <- scale(X[, sx > 0, drop = FALSE])
Y <- scale(Y[, sy > 0, drop = FALSE])

n <- nrow(X); pX <- ncol(X); pY <- ncol(Y)
cat(sprintf("[HEEL-PMA] n=%d, pX=%d, pY=%d\n", n, pX, pY))

penX <- clip01(penX_default)
penY <- clip01(penY_default)

cca_heel <- PMA::CCA(x = X, z = Y, typex = "standard", typez = "standard",
                     K = K_pairs, penaltyx = penX, penaltyz = penY,
                     trace = FALSE, standardize = FALSE)

U <- X %*% cca_heel$u
V <- Y %*% cca_heel$v
heel_cc <- sapply(1:K_pairs, function(k) cor(U[,k], V[,k]))
cat("[HEEL-PMA] sparse canonical correlations:\n"); print(heel_cc)

heel_u1 <- tibble(variable = colnames(X), loading = as.numeric(cca_heel$u[,1])) %>%
  arrange(desc(abs(loading)))
heel_v1 <- tibble(variable = colnames(Y), loading = as.numeric(cca_heel$v[,1])) %>%
  arrange(desc(abs(loading)))
write_csv(heel_u1, "PMA_heel_U1_weights.csv")
write_csv(heel_v1, "PMA_heel_V1_weights.csv")

ggplot(heel_u1 %>% slice_max(abs(loading), n = min(25, nrow(heel_u1))),
       aes(x = reorder(variable, abs(loading)), y = abs(loading))) +
  geom_col() + coord_flip() + labs(x = NULL, y = "|U1 loading|", title = "HEEL U1 (sCCA)") +
  theme_minimal(base_size = 12)
ggsave("PMA_heel_U1_top25.png", width = 8, height = 7, dpi = 300)

ggplot(heel_v1 %>% slice_max(abs(loading), n = min(8, nrow(heel_v1))),
       aes(x = reorder(variable, abs(loading)), y = abs(loading))) +
  geom_col() + coord_flip() + labs(x = NULL, y = "|V1 loading|", title = "Clinicals V1 — HEEL (sCCA)") +
  theme_minimal(base_size = 12)
ggsave("PMA_heel_V1.png", width = 6, height = 5, dpi = 300)

# ===================== LIPID ======================
cat("\n================ LIPID (Maternal lipidome) ================\n")
stopifnot(file.exists(files$lipid))
df <- vroom::vroom(files$lipid, show_col_types = FALSE)

if (!"Sex" %in% names(df)) {
  sex_aliases <- intersect(c("Sex.of.infant","sex","newborn_sex","infant_sex"), names(df))
  if (length(sex_aliases) >= 1) df$Sex <- df[[sex_aliases[1]]]
}
z <- tolower(trimws(as.character(df$Sex)))
z[z %in% c("male","m","1","boy")]        <- "1"
z[z %in% c("female","f","0","2","girl")] <- "0"
z[z %in% c("", "na","n/a","unknown","u")] <- NA
suppressWarnings(df$Sex <- as.numeric(z))
drop_cols <- intersect(c("Sex.of.infant","sex","newborn_sex","infant_sex"), names(df))
if (length(drop_cols)) df <- df[, setdiff(names(df), drop_cols)]

present_clin <- intersect(clinical_vars, names(df))
for (nm in present_clin) {
  if (tolower(nm) == "sex") next
  x <- df[[nm]]
  if (!is.numeric(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) == 2) df[[nm]] <- as.numeric(factor(x, levels = ux)) - 1
    else                 df[[nm]] <- suppressWarnings(as.numeric(as.character(x)))
  }
}

omic_cols <- setdiff(names(df), present_clin)
omic_cols <- setdiff(omic_cols, omic_exclude)
omic_cols <- omic_cols[vapply(df[omic_cols], is.numeric, logical(1))]
X <- as.matrix(df[, omic_cols, drop = FALSE])
Y <- as.matrix(df[, present_clin, drop = FALSE])

keep <- complete.cases(X) & complete.cases(Y)
X <- X[keep,, drop=FALSE]; Y <- Y[keep,, drop=FALSE]
sx <- apply(X, 2, sd, na.rm = TRUE); sy <- apply(Y, 2, sd, na.rm = TRUE)
X <- scale(X[, sx > 0, drop = FALSE])
Y <- scale(Y[, sy > 0, drop = FALSE])

n <- nrow(X); pX <- ncol(X); pY <- ncol(Y)
cat(sprintf("[LIPID-PMA] n=%d, pX=%d, pY=%d\n", n, pX, pY))

penX <- clip01(penX_default)
penY <- clip01(penY_default)

cca_lipid <- PMA::CCA(x = X, z = Y, typex = "standard", typez = "standard",
                      K = K_pairs, penaltyx = penX, penaltyz = penY,
                      trace = FALSE, standardize = FALSE)

U <- X %*% cca_lipid$u
V <- Y %*% cca_lipid$v
lipid_cc <- sapply(1:K_pairs, function(k) cor(U[,k], V[,k]))
cat("[LIPID-PMA] sparse canonical correlations:\n"); print(lipid_cc)

lipid_u1 <- tibble(variable = colnames(X), loading = as.numeric(cca_lipid$u[,1])) %>%
  arrange(desc(abs(loading)))
lipid_v1 <- tibble(variable = colnames(Y), loading = as.numeric(cca_lipid$v[,1])) %>%
  arrange(desc(abs(loading)))
write_csv(lipid_u1, "PMA_lipid_U1_weights.csv")
write_csv(lipid_v1, "PMA_lipid_V1_weights.csv")

ggplot(lipid_u1 %>% slice_max(abs(loading), n = min(25, nrow(lipid_u1))),
       aes(x = reorder(variable, abs(loading)), y = abs(loading))) +
  geom_col() + coord_flip() + labs(x = NULL, y = "|U1 loading|", title = "Lipid U1 (sCCA)") +
  theme_minimal(base_size = 12)
ggsave("PMA_lipid_U1_top25.png", width = 8, height = 7, dpi = 300)

ggplot(lipid_v1 %>% slice_max(abs(loading), n = min(8, nrow(lipid_v1))),
       aes(x = reorder(variable, abs(loading)), y = abs(loading))) +
  geom_col() + coord_flip() + labs(x = NULL, y = "|V1 loading|", title = "Clinicals V1 — Lipid (sCCA)") +
  theme_minimal(base_size = 12)
ggsave("PMA_lipid_V1.png", width = 6, height = 5, dpi = 300)

# ==================== METABOL ====================
cat("\n================ METABOL (Maternal metabolome) ================\n")
stopifnot(file.exists(files$metabol))
df <- vroom::vroom(files$metabol, show_col_types = FALSE)

if (!"Sex" %in% names(df)) {
  sex_aliases <- intersect(c("Sex.of.infant","sex","newborn_sex","infant_sex"), names(df))
  if (length(sex_aliases) >= 1) df$Sex <- df[[sex_aliases[1]]]
}
z <- tolower(trimws(as.character(df$Sex)))
z[z %in% c("male","m","1","boy")]        <- "1"
z[z %in% c("female","f","0","2","girl")] <- "0"
z[z %in% c("", "na","n/a","unknown","u")] <- NA
suppressWarnings(df$Sex <- as.numeric(z))
drop_cols <- intersect(c("Sex.of.infant","sex","newborn_sex","infant_sex"), names(df))
if (length(drop_cols)) df <- df[, setdiff(names(df), drop_cols)]

present_clin <- intersect(clinical_vars, names(df))
for (nm in present_clin) {
  if (tolower(nm) == "sex") next
  x <- df[[nm]]
  if (!is.numeric(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) == 2) df[[nm]] <- as.numeric(factor(x, levels = ux)) - 1
    else                 df[[nm]] <- suppressWarnings(as.numeric(as.character(x)))
  }
}

omic_cols <- setdiff(names(df), present_clin)
omic_cols <- setdiff(omic_cols, omic_exclude)
omic_cols <- omic_cols[vapply(df[omic_cols], is.numeric, logical(1))]
X <- as.matrix(df[, omic_cols, drop = FALSE])
Y <- as.matrix(df[, present_clin, drop = FALSE])

keep <- complete.cases(X) & complete.cases(Y)
X <- X[keep,, drop=FALSE]; Y <- Y[keep,, drop=FALSE]
sx <- apply(X, 2, sd, na.rm = TRUE); sy <- apply(Y, 2, sd, na.rm = TRUE)
X <- scale(X[, sx > 0, drop = FALSE])
Y <- scale(Y[, sy > 0, drop = FALSE])

n <- nrow(X); pX <- ncol(X); pY <- ncol(Y)
cat(sprintf("[METABOL-PMA] n=%d, pX=%d, pY=%d\n", n, pX, pY))

penX <- clip01(penX_default)
penY <- clip01(penY_default)

cca_metabol <- PMA::CCA(x = X, z = Y, typex = "standard", typez = "standard",
                        K = K_pairs, penaltyx = penX, penaltyz = penY,
                        trace = FALSE, standardize = FALSE)

U <- X %*% cca_metabol$u
V <- Y %*% cca_metabol$v
metabol_cc <- sapply(1:K_pairs, function(k) cor(U[,k], V[,k]))
cat("[METABOL-PMA] sparse canonical correlations:\n"); print(metabol_cc)

metabol_u1 <- tibble(variable = colnames(X), loading = as.numeric(cca_metabol$u[,1])) %>%
  arrange(desc(abs(loading)))
metabol_v1 <- tibble(variable = colnames(Y), loading = as.numeric(cca_metabol$v[,1])) %>%
  arrange(desc(abs(loading)))
write_csv(metabol_u1, "PMA_metabol_U1_weights.csv")
write_csv(metabol_v1, "PMA_metabol_V1_weights.csv")

ggplot(metabol_u1 %>% slice_max(abs(loading), n = min(25, nrow(metabol_u1))),
       aes(x = reorder(variable, abs(loading)), y = abs(loading))) +
  geom_col() + coord_flip() + labs(x = NULL, y = "|U1 loading|", title = "Metabolome U1 (sCCA)") +
  theme_minimal(base_size = 12)
ggsave("PMA_metabol_U1_top25.png", width = 8, height = 7, dpi = 300)

ggplot(metabol_v1 %>% slice_max(abs(loading), n = min(8, nrow(metabol_v1))),
       aes(x = reorder(variable, abs(loading)), y = abs(loading))) +
  geom_col() + coord_flip() + labs(x = NULL, y = "|V1 loading|", title = "Clinicals V1 — Metabolome (sCCA)") +
  theme_minimal(base_size = 12)
ggsave("PMA_metabol_V1.png", width = 6, height = 5, dpi = 300)

# --------------- Save combined correlations ---------------
scca_summary <- bind_rows(
  tibble(source = "heel",    dim = 1:K_pairs, cancor = as.numeric(heel_cc)),
  tibble(source = "lipid",   dim = 1:K_pairs, cancor = as.numeric(lipid_cc)),
  tibble(source = "metabol", dim = 1:K_pairs, cancor = as.numeric(metabol_cc))
)
write_csv(scca_summary, "PMA_sparseCCA_correlations_summary.csv")
print(scca_summary)



suppressPackageStartupMessages({library(dplyr); library(ggplot2)})

src_map <- c(heel="Neonatal metabolome", lipid="Maternal lipidome", metabol="Maternal metabolome")

plot_df <- scca_summary %>%
  mutate(source_lab = recode(source, !!!src_map))

ggplot(plot_df, aes(x = dim, y = cancor, color = source_lab, group = source_lab)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_text(data = plot_df %>% group_by(source_lab) %>% slice_max(cancor, n=1),
            aes(label = sprintf("%.2f", cancor)), vjust = -1, show.legend = FALSE) +
  scale_x_continuous(breaks = 1:3, labels = paste("Pair", 1:3)) +
  scale_y_continuous(limits = c(0,0.6)) +
  labs(x = "Canonical pair", y = "Canonical correlation",
       color = "Omic source",
       title = "sCCA of clinical/demographic and omics") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face="bold", hjust=0))

ggsave("PMA_3trials.png", width = 7, height = 4, dpi = 300)


######## 

suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(readr)})

# Example for NEONATAL metabolome (repeat for lipid/metabolome with your *_u1, *_v1 tables)
top_clin <- heel_v1 %>%
  slice_max(abs(loading), n = 5) %>%
  mutate(block = "Clinical")

top_omic <- heel_u1 %>%
  slice_max(abs(loading), n = 10) %>%
  mutate(block = "Neonatal metabolome")

plot_df <- bind_rows(top_clin, top_omic)

ggplot(plot_df, aes(x = reorder(variable, abs(loading)), y = loading, fill = block)) +
  geom_col() +
  coord_flip() +
  labs(x = NULL, y = "Canonical weight",
       title = "Sparse CCA drivers — Neonatal metabolome vs Clinical") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")
ggsave("PMA_loadings.png", width = 7, height = 4, dpi = 300)

######### 

# ── Fig 2B: sCCA Pair-1 top loadings (clean names) ────────────────────────────
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})

# 1) Clinical rename map (drop months_age)
clin_rename <- c(
  "zimb"           = "Site (Zimbabwe)",
  "GAdelivery"     = "GA delivery",
  "AgeDelivery"    = "Age Delivery",
  "Multiple.Birth" = "Multiple Birth",
  "months_age"     = NA_character_  # drop
)

# 2) Helper to clean clinical loadings (V1)
clean_clin <- function(v_df) {
  v_df %>%
    filter(!(variable %in% names(clin_rename[is.na(clin_rename)]))) %>%  # drop months_age if present
    mutate(variable = dplyr::recode(variable, !!!clin_rename))
}

# 3) One small plotting function
panel_loadings <- function(u_df, v_df, omic_label, r_value, top_omic = 10, top_clin = 5) {
  df <- dplyr::bind_rows(
    clean_clin(v_df) %>% dplyr::slice_max(abs(loading), n = top_clin) %>% dplyr::mutate(block = "Clinical"),
    u_df             %>% dplyr::slice_max(abs(loading), n = top_omic) %>% dplyr::mutate(block = omic_label)
  ) %>%
    dplyr::mutate(block = factor(block, levels = c("Clinical", omic_label)))  # order in legend
  
  # dynamic color map (names must match the *actual* levels)
  vals <- c("#e76f51", "#2a9d8f"); names(vals) <- levels(df$block)
  
  ggplot2::ggplot(df, ggplot2::aes(x = reorder(variable, abs(loading)), y = loading, fill = block)) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(values = vals, breaks = levels(df$block), drop = FALSE, name = "") +
    ggplot2::labs(x = NULL, y = "Canonical weight",
                  title = sprintf("%s (r = %.2f)", omic_label, r_value)) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
}


suppressPackageStartupMessages({
  library(vroom); library(dplyr); library(tidyr); library(readr)
  library(ggplot2); library(PMA); library(stringr)  # 🔧 stringr needed
})

# ── OPTIONAL: variable_info mapping (only used for maternal metabolome IDs) ── 🔧
variable_info_file <- "variable_info.csv"
if (file.exists(variable_info_file)) {
  var_info    <- read.csv(variable_info_file, stringsAsFactors = FALSE)
  # Assumes columns: variable_id, Compound.name
  name_lookup <- setNames(var_info$Compound.name, var_info$variable_id)
} else {
  name_lookup <- setNames(character(), character())
}

# ── HELPERS (only what’s needed) ────────────────────────────────────────────
apply_manual_short_names <- function(v) {
  v <- stringr::str_replace(
    v,
    fixed("4-Hydroxy-1-(2-hydroxyethyl)-2,2,6,6-tetramethylpiperidine"),
    "4-OH-HE-TMPip"
  )
  v <- stringr::str_replace(
    v,
    regex("n-\\[?\\(2r\\)\\-?1-?phenylpropan-2-yl\\]?prop-2-yn-1-amine", ignore_case = TRUE),
    "(2R)-Ph-iPr-propargyl-amine"
  )
  v <- stringr::str_replace(
    v, fixed("Tetrahydroaldosterone-3-glucuronide"), "TH-Aldo-3-GlcA"
  )
  v <- stringr::str_replace(
    v, fixed("1-Stearoyl-2-oleoyl-sn-glycerol 3-phosphocholine (SOPC)"), "SOPC"
  )
  v
}

# Map metabolome IDs -> human names with fallback; then apply manual short labels 🔧
map_metabolome_names <- function(ids) {
  nm <- unname(name_lookup[ids])               # look up by variable_id
  nm[is.na(nm) | nm == ""] <- ids              # fallback to original if missing
  nm <- apply_manual_short_names(nm)           # apply your short labels
  nm <- make.unique(nm, sep = "_")             # avoid duplicate labels for plotting
  nm
}

metabol_u1 <- tibble(variable = colnames(X), loading = as.numeric(cca_metabol$u[,1])) %>%
  mutate(variable = map_metabolome_names(variable)) %>%   # 🔧 rename here
  arrange(desc(abs(loading)))









# 4) Build the three panels
p1 <- panel_loadings(heel_u1,    heel_v1,    "Neonatal metabolome", heel_cc[1])
p2 <- panel_loadings(lipid_u1,   lipid_v1,   "Maternal lipidome",   lipid_cc[1])
p3 <- panel_loadings(metabol_u1, metabol_v1, "Maternal metabolome", metabol_cc[1])

# 5) Assemble & save
# 5) Assemble & save with shared x-axis label only once
# Make the shared label bold & big on the LEFT panel only
p1 <- panel_loadings(heel_u1, heel_v1, "Neonatal metabolome", heel_cc[1]) +
  labs(x = "Top variables ordered by \n |canonical weight|") +
  theme(axis.title.y = element_text(face = "bold", size = 16, margin = margin(r = 8)))

fig2B <- (
  p1 + labs(x = "Top variables ordered by \n |canonical weight|") +
    p2 + labs(x = NULL) +
    p3 + labs(x = NULL)
) + plot_layout(nrow = 1, guides = "collect") &
  theme(
    legend.position = "bottom",
    axis.text.y  = element_text(face = "bold", size = 13),  # variable labels
    axis.title.x = element_text(face = "bold", size = 16, margin = margin(t = 8))  # Canonical weight
  )
ggsave("Fig2B_loadings.png", fig2B, width = 14, height = 5, dpi = 300)





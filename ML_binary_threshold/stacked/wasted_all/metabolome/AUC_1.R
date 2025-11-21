# ── Libraries ───────────────────────────────────────
suppressPackageStartupMessages({
  library(pROC)
  library(glmnet)
  library(caret)
  library(vroom)
  library(openxlsx)
})



# ── Settings ───────────────────────────────────────
n_trials   <- 100
EN_ALPHAS  <- seq(0, 1, by = 0.1)
fpr_grid   <- seq(0, 1, length.out = 100)

logit <- function(p, eps = 1e-6) { p <- pmin(pmax(p, eps), 1 - eps); log(p/(1 - p)) }

# NOTE: fold helper now matches your second snippet (simple deterministic modulo)
foldid_mod5 <- function(n) (seq_len(n) %% 5) + 1

results_list <- list()

# ── Main loop for outcomes ─────────────────────────
for (outcome in c("z_score")) {
  cat("\n=== Outcome:", outcome, "===\n")
  data <- data_orig[!is.na(data_orig[[outcome]]), ]
  y <- ifelse(data[[outcome]] < -1, 1, 0)
  
  clinical_cols <- 1:7
  site_col      <- ncol(data)
  out_cols      <- which(colnames(data) %in% c("z_score"))
  omics_cols    <- setdiff(seq_len(ncol(data)), c(clinical_cols, out_cols, site_col))
  
  Xc_full <- as.matrix(data[, c(clinical_cols, site_col), drop = FALSE])
  XO_full <- as.matrix(data[, omics_cols, drop = FALSE])
  
  # robust {0,1} site encoding in clinical matrix (unchanged)
  site_vec <- as.numeric(factor(data[[site_col]])) - 1L
  Xc_full[, ncol(Xc_full)] <- site_vec
  
  AUCs_clin <- numeric(n_trials)
  AUCs_meta <- numeric(n_trials)
  
  tpr_matrix <- matrix(NA_real_, nrow = n_trials, ncol = length(fpr_grid))
  all_predictions <- data.frame(Probability = numeric(0), TrueLabel = numeric(0))
  all_probs <- numeric(length(y))
  prob_counts <- numeric(length(y))
  
  sel_counts_en <- setNames(integer(ncol(XO_full)), colnames(XO_full))
  
  # === Seed placement to match your second script ===
  set.seed(234)
  
  for (trial in 1:n_trials) {
    
    # ── Train/test split (matches second script behavior) ───────
    # train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
    train_ok <- FALSE
    while (!train_ok) {
      train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
      print("here")
      y_train <- y[train_idx]
      y_test  <- y[-train_idx]
      
      if (sum(y_train)>2 && sum(y_test)>2) {
        train_ok <- TRUE
      }
    }
    
    y_train <- y[train_idx]; y_test <- y[-train_idx]
    Xc_train <- Xc_full[train_idx, , drop = FALSE]
    Xc_test  <- Xc_full[-train_idx, , drop = FALSE]
    XO_train <- XO_full[train_idx, , drop = FALSE]
    XO_test  <- XO_full[-train_idx, , drop = FALSE]
    
    pos_n <- sum(y_train == 1)
    imb_ratio <- if (pos_n > 0) round(length(y_train) / pos_n) else 1
    
    # ── Clinical ridge (unchanged) ──────────────────────────────
    cvfit_c <- cv.glmnet(
      Xc_train, y_train, family = "binomial",
      alpha = 0, type.measure = "auc", nfolds = 5,
      weights = ifelse(y_train == 1, imb_ratio, 1)
    )
    mod_c <- glmnet(
      Xc_train, y_train, family = "binomial",
      alpha = 0, lambda = cvfit_c$lambda.min,
      weights = ifelse(y_train == 1, imb_ratio, 1)
    )
    p_c_test_prob <- as.numeric(predict(mod_c, newx = Xc_test, type = "response"))
    roc_c <- suppressMessages(roc(y_test, p_c_test_prob))
    AUCs_clin[trial] <- as.numeric(auc(roc_c))
    
    # ── Preserve RNG right after clinical (unchanged) ───────────
    rng_after_clin <- if (exists(".Random.seed", inherits = FALSE)) .Random.seed else NULL
    
    # ── Omics EN with deterministic modulo folds ────────────────
    foldid_det <- foldid_mod5(length(y_train))
    auc_per_alpha <- sapply(EN_ALPHAS, function(a) {
      fit <- try(cv.glmnet(
        XO_train, y_train, family = "binomial",
        alpha = a, type.measure = "auc", foldid = foldid_det,
        weights = ifelse(y_train == 1, imb_ratio, 1)
      ), silent = TRUE)
      if (inherits(fit, "try-error")) return(NA_real_)
      max(fit$cvm, na.rm = TRUE)
    })
    best_alpha <- if (all(is.na(auc_per_alpha))) 0 else EN_ALPHAS[which.max(auc_per_alpha)]
    
    cvfit_o <- cv.glmnet(
      XO_train, y_train, family = "binomial",
      alpha = best_alpha, type.measure = "auc", foldid = foldid_det,
      weights = ifelse(y_train == 1, imb_ratio, 1)
    )
    mod_o <- glmnet(
      XO_train, y_train, family = "binomial",
      alpha = best_alpha, lambda = cvfit_o$lambda.min,
      weights = ifelse(y_train == 1, imb_ratio, 1)
    )
    p_o_test_prob <- as.numeric(predict(mod_o, newx = XO_test, type = "response"))
    
    # Selection freq (unchanged)
    co <- as.vector(coef(mod_o))
    sel_idx <- which(co[-1] != 0)
    if (length(sel_idx) > 0) {
      sel_names <- colnames(XO_train)[sel_idx]
      sel_counts_en[sel_names] <- sel_counts_en[sel_names] + 1L
    }
    
    # ── OOF predictions using deterministic modulo folds ────────
    K <- 5
    fold_meta <- foldid_mod5(length(y_train))
    
    oof_c <- rep(NA_real_, length(y_train))
    oof_o <- rep(NA_real_, length(y_train))
    site_train <- site_vec[train_idx]
    site_test  <- site_vec[-train_idx]
    
    for (k in 1:K) {
      idx_tr <- which(fold_meta != k)
      idx_va <- which(fold_meta == k)
      
      # clinical OOF (refit with same λ)
      mod_ck <- glmnet(
        Xc_train[idx_tr, , drop = FALSE], y_train[idx_tr],
        family = "binomial", alpha = 0, lambda = cvfit_c$lambda.min,
        weights = ifelse(y_train[idx_tr] == 1, imb_ratio, 1)
      )
      oof_c[idx_va] <- as.numeric(predict(mod_ck, newx = Xc_train[idx_va, , drop = FALSE], type = "response"))
      
      # omics OOF (inner CV with deterministic modulo folds)
      foldid_inner_o <- foldid_mod5(length(idx_tr))
      cvfit_ok <- cv.glmnet(
        XO_train[idx_tr, , drop = FALSE], y_train[idx_tr], family = "binomial",
        alpha = best_alpha, type.measure = "auc", foldid = foldid_inner_o,
        weights = ifelse(y_train[idx_tr] == 1, imb_ratio, 1)
      )
      mod_ok <- glmnet(
        XO_train[idx_tr, , drop = FALSE], y_train[idx_tr], family = "binomial",
        alpha = best_alpha, lambda = cvfit_ok$lambda.min,
        weights = ifelse(y_train[idx_tr] == 1, imb_ratio, 1)
      )
      oof_o[idx_va] <- as.numeric(predict(mod_ok, newx = XO_train[idx_va, , drop = FALSE], type = "response"))
    }
    
    # ── Dynamic offset logic (unchanged) ─────────────────────────
    auc_oof_c <- as.numeric(auc(suppressMessages(roc(y_train, oof_c, quiet = TRUE))))
    auc_oof_o <- as.numeric(auc(suppressMessages(roc(y_train, oof_o, quiet = TRUE))))
    
    logit_o  <- logit(oof_o)
    logit_c  <- logit(oof_c)
    extreme_o <- mean(abs(logit_o))
    extreme_c <- mean(abs(logit_c))
    
    if (extreme_o < extreme_c) {
      use_clin_as_offset <- FALSE; reason <- sprintf("omics less saturated (o=%.3f, c=%.3f)", extreme_o, extreme_c)
    } else if (extreme_c < extreme_o) {
      use_clin_as_offset <- TRUE;  reason <- sprintf("clinical less saturated (c=%.3f, o=%.3f)", extreme_c, extreme_o)
    } else {
      if (is.finite(auc_oof_c) && ( !is.finite(auc_oof_o) || auc_oof_c >= auc_oof_o)) {
        use_clin_as_offset <- TRUE;  reason <- sprintf("sat equal; higher OOF AUC is clinical (c=%.3f, o=%.3f)", auc_oof_c, auc_oof_o)
      } else {
        use_clin_as_offset <- FALSE; reason <- sprintf("sat equal; higher OOF AUC is omics (o=%.3f, c=%.3f)", auc_oof_o, auc_oof_c)
      }
    }
    cat("clin as offset", use_clin_as_offset, reason, "\n")
    # use_clin_as_offset = F
    
    if (use_clin_as_offset) {
      off_train <- logit(oof_c); oth_train <- logit(oof_o)
      off_test  <- logit(p_c_test_prob); oth_test <- logit(p_o_test_prob)
      offset_name <- "clin"
    } else {
      off_train <- logit(oof_o); oth_train <- logit(oof_c)
      off_test  <- logit(p_o_test_prob); oth_test <- logit(p_c_test_prob)
      offset_name <- "omics"
    }
    
    build_resid_X <- function(oth, sitev) {
      m <- cbind(
        p_other = oth,
        site    = as.numeric(sitev),
        inter   = oth * as.numeric(sitev)
      )
      
    }
    Xtr_res <- build_resid_X(oth_train, site_train)
    Xte_res <- build_resid_X(oth_test,  site_test)
    
    pf_res <- rep(1, ncol(Xtr_res)); names(pf_res) <- colnames(Xtr_res)
    if ("inter" %in% colnames(Xtr_res)) pf_res["inter"] <- 2
    
    # META CV/fits with deterministic modulo folds
    foldid_det2 <- foldid_mod5(length(y_train))
    cvfit_meta_off <- cv.glmnet(
      x = Xtr_res, y = y_train, family = "binomial", alpha = 0,
      # lambda = exp(seq(log(1e-4), log(10), length=100)),
      type.measure = "auc", foldid = foldid_det2,
      weights = ifelse(y_train == 1, imb_ratio, 1),
      offset = off_train, penalty.factor = pf_res
    )
    mod_meta_off <- glmnet(
      x = Xtr_res, y = y_train, family = "binomial", alpha = 0,
      lambda = cvfit_meta_off$lambda.min,
      weights = ifelse(y_train == 1, imb_ratio, 1),
      offset = off_train, penalty.factor = pf_res
    )
    
    p_m_test <- as.numeric(predict(mod_meta_off, newx = Xte_res, type = "response",
                                   newoffset = off_test))
    roc_m <- suppressMessages(roc(y_test, p_m_test))
    AUCs_meta[trial] <- as.numeric(auc(roc_m))
    
    # ROC at fixed FPR grid (unchanged)
    tpr_matrix[trial, ] <- approx(1 - roc_m$specificities, roc_m$sensitivities,
                                  xout = fpr_grid, rule = 2)$y
    
    # Raw predictions for this test split (unchanged)
    all_predictions <- rbind(all_predictions, data.frame(Probability = p_m_test, TrueLabel = y_test))
    all_probs[-train_idx]   <- all_probs[-train_idx] + p_m_test
    prob_counts[-train_idx] <- prob_counts[-train_idx] + 1
    
    # ── Restore RNG state right after clinical ──────────────────
    if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
    
    cat(sprintf(
      "Trial %03d | Clin AUC: %.3f | Meta(offset=%s) AUC: %.3f | λ_clin=%.3g | OOF AUCs (clin=%.3f, omics=%.3f)\n",
      trial, AUCs_clin[trial], offset_name, AUCs_meta[trial], cvfit_c$lambda.min,
      auc_oof_c, auc_oof_o
    ))
  }
  
  # ── Summary (unchanged) ───────────────────────────
  z <- qnorm(0.975)
  mC <- mean(AUCs_clin); sC <- sd(AUCs_clin) / sqrt(n_trials)
  mM <- mean(AUCs_meta); sM <- sd(AUCs_meta) / sqrt(n_trials)
  
  label <- ifelse(outcome == "z_score", "Wasted")
  
  cat(sprintf("[%s] Clinical Ridge: %.3f [%.3f–%.3f]\n", label, mC, mC - z*sC, mC + z*sC))
  cat(sprintf("[%s] Meta (Offset residual, p_other+site+inter): %.3f [%.3f–%.3f]\n", label, mM, mM - z*sM, mM + z*sM))
  
  # ── Save ROC band data (unchanged) ────────────────
  mean_tpr   <- colMeans(tpr_matrix, na.rm = TRUE)
  stderr_tpr <- apply(tpr_matrix, 2, sd, na.rm = TRUE) / sqrt(n_trials)
  lower_tpr  <- mean_tpr - z * stderr_tpr
  upper_tpr  <- mean_tpr + z * stderr_tpr
  
  results_list[[label]] <- data.frame(
    FPR      = fpr_grid,
    TPR      = mean_tpr,
    Lower    = lower_tpr,
    Upper    = upper_tpr,
    Group    = label,
    AUC      = mM,
    Lower_CI = mM - z * sM,
    Upper_CI = mM + z * sM
  )
  
  # ── Feature frequency table (unchanged) ───────────
  picked <- which(sel_counts_en > 0)
  if (length(picked) > 0) {
    feats <- names(sel_counts_en)[picked]
    mean_0 <- vapply(feats, function(fn) mean(XO_full[y == 0, fn], na.rm = TRUE), numeric(1))
    mean_1 <- vapply(feats, function(fn) mean(XO_full[y == 1, fn], na.rm = TRUE), numeric(1))
    selected_features_df <- data.frame(
      Feature   = feats,
      Frequency = as.integer(sel_counts_en[feats]),
      mean_0    = mean_0,
      mean_1    = mean_1,
      stringsAsFactors = FALSE
    )
    selected_features_df <- selected_features_df[order(-selected_features_df$Frequency, selected_features_df$Feature), ]
    out_xlsx <- paste0("Stacked_features_neg2_met_", tolower(label), ".xlsx")
    # write.xlsx(selected_features_df, out_xlsx, rowNames = FALSE)
    cat(sprintf("Saved feature selection table: %s (n=%d)\n", out_xlsx, nrow(selected_features_df)))
  } else {
    cat("No omics features were selected across trials; nothing to save.\n")
  }
  
  # ── Save raw & averaged probabilities (unchanged) ─
  # write.xlsx(all_predictions,
  #            paste0("Stack_raw_probabilities_", tolower(label), ".xlsx"),
  #            row.names = FALSE)
  
  avg_prob <- all_probs / prob_counts
  avg_df <- data.frame(Probability = avg_prob, TrueLabel = y)
  avg_df <- na.omit(avg_df)
  # write.xlsx(avg_df,
  #            paste0("Stack_avg_probabilities_", tolower(label), ".xlsx"),
  #            row.names = FALSE)
}

# ── Combine & Save ROC grid for plotting ───────────
plot_df <- do.call(rbind, results_list)
write.xlsx(plot_df, "Stack_ROC_met_Wasted_1.xlsx", row.names = FALSE)


# 
# 
# ## ---- EXACT RNG FAST-FORWARD TO TRIAL 38 ----
# target_trial <- 100
# 
# ## This must be the ONLY set.seed before the trial(s)
# set.seed(234)
# 
# ## Burn RNG for trials 1..(target_trial-1) exactly as your loop does
# for (i in seq_len(target_trial - 1L)) {
#   # 1) stratified split burn (IDENTICAL call you use in the loop)
#   tr_idx <- createDataPartition(y, p = 0.8, list = FALSE)
# 
#   # 2) clinical CV fold assignment burn that cv.glmnet does internally
#   #    (fold ids = random permutation of 1:5 recycled to train size)
#   idx_len <- length(tr_idx)
#   invisible(sample(rep(1:5, length.out = idx_len)))
# }

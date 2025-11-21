# ── Libraries ───────────────────────────────────────
suppressPackageStartupMessages({
  library(pROC)
  library(glmnet)
  library(caret)
  library(vroom)
  library(openxlsx)
  library(ggplot2)
})


# ── Parameters ─────────────────────────────────────
n_trials <- 100
alphas <- seq(0, 1, by = 0.1)            # (kept for compatibility; ridge uses alpha=0)
fpr_grid <- seq(0, 1, length.out = 100)

# Importance knobs
compute_permutation_importance <- TRUE   # set FALSE for speed
permute_max_features <- Inf              # e.g., 50 to subsample features per trial

# ── Initialize Storage for Both Outcomes ───────────
results_list <- list()

# Keep your original global seed; all added randomness will snapshot/restore around it

for (outcome in c("z_score_weight", "z_score_length")) {
  cat("\n=== Outcome:", outcome, "===\n")
  
  data <- data_orig[!is.na(data_orig[[outcome]]), ]
  y <- ifelse(data[[outcome]] < -2, 1, 0)
  X <- as.matrix(data[, c(1:7, ncol(data))])
  
  AUCs <- numeric(n_trials)
  tpr_matrix <- matrix(NA, nrow = n_trials, ncol = length(fpr_grid))
  all_predictions <- data.frame(Probability = numeric(0), TrueLabel = numeric(0))
  
  # For averaged prediction summary
  all_probs <- numeric(length(y))
  prob_counts <- numeric(length(y))
  
  # Importance accumulators
  p <- ncol(X)
  feature_names <- colnames(X)
  imp_coef_sum  <- numeric(p)   # sum |standardized beta| over trials
  imp_perm_sum  <- numeric(p)   # sum AUC drop over trials (if enabled)
  set.seed(234)
  
  for (trial in 1:n_trials) {
    # ── Split (caret uses stratification) ──────────
    train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
    y_train <- y[train_idx]
    y_test  <- y[-train_idx]
    X_train <- X[train_idx, , drop = FALSE]
    X_test  <- X[-train_idx, , drop = FALSE]
    
    # Guardrail: ensure both classes in test (very rare with stratification)
    if (length(unique(y_test)) < 2L) {
      AUCs[trial] <- NA_real_
      next
    }
    
    # ── Standardize using TRAIN stats (ridge on z-scored X) ──
    mu <- colMeans(X_train)
    sdv <- apply(X_train, 2, sd); sdv[sdv == 0] <- 1
    Xtr_s <- scale(X_train, center = mu, scale = sdv)
    Xte_s <- scale(X_test,  center = mu, scale = sdv)
    
    imb_ratio <- round(length(y_train) / sum(y_train == 1))
    
    # ── CV + Fit Ridge (alpha=0), no internal standardization ──
    cvfit <- cv.glmnet(
      Xtr_s, y_train, family = "binomial",
      alpha = 0, type.measure = "auc", nfolds = 5,
      weights = ifelse(y_train == 1, imb_ratio, 1)
    )
    
    model <- glmnet(
      Xtr_s, y_train, family = "binomial",
      alpha = 0, lambda = cvfit$lambda.min,
      weights = ifelse(y_train == 1, imb_ratio, 1)
    )
    
    # ── Predict + Baseline AUC ─────────────────────
    prob <- predict(model, newx = Xte_s, type = "response")[, 1]
    roc_obj <- suppressMessages(roc(y_test, prob))
    AUCs[trial] <- as.numeric(auc(roc_obj))
    
    # ── Interpolate ROC to common FPR grid ─────────
    interp <- approx(1 - roc_obj$specificities, roc_obj$sensitivities,
                     xout = fpr_grid, rule = 2)$y
    tpr_matrix[trial, ] <- interp
    
    # ── Collect raw + averaged predictions ─────────
    all_predictions <- rbind(all_predictions,
                             data.frame(Probability = prob, TrueLabel = y_test))
    all_probs[-train_idx] <- all_probs[-train_idx] + prob
    prob_counts[-train_idx] <- prob_counts[-train_idx] + 1
    
    # ── Coefficient-based importance (fast) ────────
    betas <- as.numeric(coef(model))[-1]  # drop intercept
    imp_coef_sum <- imp_coef_sum + (betas)
    
    # ── Preserve RNG right after clinical (unchanged) ───────────
    rng_after_clin <- if (exists(".Random.seed", inherits = FALSE)) .Random.seed else NULL
    
    # ── Permutation importance (AUC drop), RNG-safe ─────────────
    if (compute_permutation_importance) {
      base_auc <- AUCs[trial]
      
      # Restore RNG so added ops don't affect your stream
      if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
      
      # Choose which features to permute this trial (optional subsample)
      permute_features_idx <- if (is.finite(permute_max_features) && permute_max_features < p) {
        sample.int(p, permute_max_features)
      } else {
        seq_len(p)
      }
      
      # Loop features; each permutation also restores a deterministic substream
      for (j in permute_features_idx) {
        if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
        Xperm <- Xte_s
        # Deterministic permutation for this feature within this trial
        if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
        Xperm[, j] <- sample(Xperm[, j], replace = FALSE)
        
        prob_perm <- predict(model, newx = Xperm, type = "response")[, 1]
        auc_perm  <- suppressMessages(auc(roc(y_test, prob_perm)))
        drop_auc  <- max(0, base_auc - as.numeric(auc_perm))
        imp_perm_sum[j] <- imp_perm_sum[j] + drop_auc
      }
      
      # Final restore so the rest of your loop sees the same RNG as before
      if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
    }
    
    cat(sprintf("Trial %d AUC: %.4f\n", trial, AUCs[trial]))
  } # end trials
  
  # ── Summary stats for ROC and AUC ────────────────
  mean_auc <- mean(AUCs, na.rm = TRUE)
  z_crit <- qnorm(0.975)
  stderr_auc <- sd(AUCs, na.rm = TRUE) / sqrt(sum(!is.na(AUCs)))
  z_ci <- c(mean_auc - z_crit * stderr_auc, mean_auc + z_crit * stderr_auc)
  
  mean_tpr <- colMeans(tpr_matrix, na.rm = TRUE)
  stderr_tpr <- apply(tpr_matrix, 2, sd, na.rm = TRUE) / sqrt(sum(!is.na(AUCs)))
  lower_tpr <- mean_tpr - z_crit * stderr_tpr
  upper_tpr <- mean_tpr + z_crit * stderr_tpr
  
  label <- ifelse(outcome == "z_score_weight", "Underweight", "Stunted")
  
  results_list[[label]] <- data.frame(
    FPR = fpr_grid,
    TPR = mean_tpr,
    Lower = lower_tpr,
    Upper = upper_tpr,
    Group = label,
    AUC = mean_auc,
    Lower_CI = z_ci[1],
    Upper_CI = z_ci[2]
  )
  
  # ── Save raw and averaged probabilities (as before) ──────────
  # write.xlsx(all_predictions,
  #            paste0("EN_raw_probabilities_", tolower(label), ".xlsx"),
  #            row.names = FALSE)
  
  avg_prob <- all_probs / prob_counts
  avg_df <- data.frame(
    Probability = avg_prob,
    TrueLabel = y
  )
  avg_df <- na.omit(avg_df)
  # write.xlsx(avg_df,
  #            paste0("EN_avg_probabilities_", tolower(label), ".xlsx"),
  #            row.names = FALSE)
  
  # ── Build and save importance table ──────────────
  mean0 <- colMeans(X[y == 0, , drop = FALSE])
  mean1 <- colMeans(X[y == 1, , drop = FALSE])
  AvgCoef     <- imp_coef_sum / n_trials
  AvgAUCDecrease <- if (compute_permutation_importance) imp_perm_sum / n_trials else rep(NA_real_, p)
  
  importance_df <- data.frame(
    Feature        = feature_names,
    Mean0          = as.numeric(mean0),
    Mean1          = as.numeric(mean1),
    AvgCoef     = AvgCoef,
    AvgAUCDecrease = AvgAUCDecrease,
    stringsAsFactors = FALSE
  )
  
  ord <- if (compute_permutation_importance) {
    order(-importance_df$AvgAUCDecrease, -importance_df$AvgCoef)
  } else {
    order(-importance_df$AvgCoef)
  }
  importance_df <- importance_df[ord, , drop = FALSE]
  
  outfile_imp <- paste0("EN_importance_neg2_clinical_ave_coef_", tolower(label), ".xlsx")
  write.xlsx(importance_df, outfile_imp, row.names = FALSE)
}

# ── Combine & Plot (export ROC data) ───────────────
# plot_df <- do.call(rbind, results_list)
# write.xlsx(plot_df, "EN_ROC_clinical_Underweight_Stunted_2.xlsx", row.names = FALSE)

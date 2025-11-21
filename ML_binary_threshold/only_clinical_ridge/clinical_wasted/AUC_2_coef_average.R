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
fpr_grid <- seq(0, 1, length.out = 100)

# Importance knobs (does NOT affect RNG stream thanks to snapshot/restore)
compute_permutation_importance <- TRUE   # set FALSE for speed
permute_max_features <- Inf              # e.g., 50 to subsample per trial

# ── Initialize Storage for Both Outcomes ───────────
results_list <- list()

for (outcome in c("z_score")) {
  cat("\n=== Outcome:", outcome, "===\n")
  
  data <- data_orig[!is.na(data_orig[[outcome]]), ]
  y <- ifelse(data[[outcome]] < -2, 1, 0)
  X <- as.matrix(data[, c(1:7, ncol(data))])
  
  AUCs <- numeric(n_trials)
  best_alphas <- numeric(n_trials)
  tpr_matrix <- matrix(NA, nrow = n_trials, ncol = length(fpr_grid))
  all_predictions <- data.frame(Probability = numeric(0), TrueLabel = numeric(0))
  
  # For averaged prediction summary
  all_probs <- numeric(length(y))
  prob_counts <- numeric(length(y))
  
  # Importance accumulators
  p <- ncol(X)
  feature_names <- colnames(X)
  imp_coef_sum  <- numeric(p)   # sum of |beta * sd_train| proxy
  imp_perm_sum  <- numeric(p)   # sum of AUC drops (if enabled)
  
  set.seed(234)
  
  for (trial in 1:n_trials) {
    train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
    y_train <- y[train_idx]
    y_test  <- y[-train_idx]
    X_train <- X[train_idx, , drop = FALSE]
    X_test  <- X[-train_idx, , drop = FALSE]
    
    # ── NEW safeguard for single-class partitions ──
    while (length(unique(y_train)) < 2 || length(unique(y_test)) < 2) {
      train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
      y_train <- y[train_idx]
      y_test  <- y[-train_idx]
      X_train <- X[train_idx, , drop = FALSE]
      X_test  <- X[-train_idx, , drop = FALSE]
    }
    
    imb_ratio <- round(length(y_train) / sum(y_train == 1))
    
    # Keep original glmnet behavior (standardize=TRUE by default)
    cvfit <- cv.glmnet(
      X_train, y_train, family = "binomial",
      alpha = 0, type.measure = "auc", nfolds = 5,
      weights = ifelse(y_train == 1, imb_ratio, 1)
    )
    
    model <- glmnet(
      X_train, y_train, family = "binomial",
      alpha = 0, lambda = cvfit$lambda.min,
      weights = ifelse(y_train == 1, imb_ratio, 1)
    )
    
    # ---- Predict + baseline AUC (unchanged path) ----
    prob <- predict(model, newx = X_test, type = "response")[, 1]
    roc_obj <- suppressMessages(roc(y_test, prob))
    AUCs[trial] <- auc(roc_obj)
    
    interp <- approx(1 - roc_obj$specificities, roc_obj$sensitivities,
                     xout = fpr_grid, rule = 2)$y
    tpr_matrix[trial, ] <- interp
    
    # Raw prediction collection
    all_predictions <- rbind(all_predictions, data.frame(
      Probability = prob,
      TrueLabel = y_test
    ))
    
    # Averaged prediction collection
    all_probs[-train_idx] <- all_probs[-train_idx] + prob
    prob_counts[-train_idx] <- prob_counts[-train_idx] + 1
    
    # ---- Coefficient-based importance (does not change RNG) ----
    # Proxy standardized effect by multiplying by train SD (on original X)
    sd_train <- apply(X_train, 2, sd); sd_train[sd_train == 0] <- 1
    betas <- as.numeric(coef(model))[-1]               # glmnet coef on original scale (std=TRUE internally)
    imp_coef_sum <- imp_coef_sum + (betas * sd_train)
    
    # ---- Preserve RNG right after baseline path (unchanged) ----
    rng_after_clin <- if (exists(".Random.seed", inherits = FALSE)) .Random.seed else NULL
    
    # ---- Permutation importance (AUC drop), RNG-safe ----
    if (compute_permutation_importance) {
      base_auc <- as.numeric(AUCs[trial])
      
      # choose features (do not advance RNG overall)
      permute_features_idx <- if (is.finite(permute_max_features) && permute_max_features < p) {
        if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
        idx <- sample.int(p, permute_max_features)
        if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
        idx
      } else {
        seq_len(p)
      }
      
      for (j in permute_features_idx) {
        # restore -> sample -> restore (no net RNG movement)
        if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
        Xperm <- X_test
        if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
        Xperm[, j] <- sample(Xperm[, j], replace = FALSE)
        if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
        
        prob_perm <- predict(model, newx = Xperm, type = "response")[, 1]
        auc_perm  <- suppressMessages(auc(roc(y_test, prob_perm)))
        drop_auc  <- max(0, base_auc - as.numeric(auc_perm))
        imp_perm_sum[j] <- imp_perm_sum[j] + drop_auc
      }
      
      # Final restore so nothing downstream changes
      if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
    }
    
    cat(sprintf("Trial %d AUC: %.4f\n", trial, AUCs[trial]))
  }
  
  mean_auc <- mean(AUCs)
  z_crit <- qnorm(0.975)
  stderr_auc <- sd(AUCs) / sqrt(n_trials)
  z_ci <- c(mean_auc - z_crit * stderr_auc, mean_auc + z_crit * stderr_auc)
  
  mean_tpr <- colMeans(tpr_matrix, na.rm = TRUE)
  stderr_tpr <- apply(tpr_matrix, 2, sd, na.rm = TRUE) / sqrt(n_trials)
  lower_tpr <- mean_tpr - z_crit * stderr_tpr
  upper_tpr <- mean_tpr + z_crit * stderr_tpr
  
  label <- ifelse(outcome == "z_score", "Wasted")
  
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
  
  # ---- Build and save importance table (replaces frequency table) ----
  mean0 <- colMeans(X[y == 0, , drop = FALSE])
  mean1 <- colMeans(X[y == 1, , drop = FALSE])
  AvgCoef     <- imp_coef_sum / n_trials
  AvgAUCDecrease <- if (compute_permutation_importance) imp_perm_sum / n_trials else rep(NA_real_, p)
  
  importance_df <- data.frame(
    Feature        = feature_names,
    Mean0          = as.numeric(mean0),
    Mean1          = as.numeric(mean1),
    AvgCoef        = AvgCoef,
    AvgAUCDecrease = AvgAUCDecrease,
    stringsAsFactors = FALSE
  )
  
  ord <- if (compute_permutation_importance) {
    order(-importance_df$AvgAUCDecrease, -importance_df$AvgCoef)
  } else {
    order(-importance_df$AvgCoef)
  }
  importance_df <- importance_df[ord, , drop = FALSE]
  
  # Save importance CSV (kept your naming scheme, changing "features"→"importance" and xlsx→csv)
  write.xlsx(importance_df,
            paste0("EN_importance_neg2_clinical_ave_coef_", tolower(label), ".xlsx"),
            row.names = FALSE)
  
  # Save raw predicted probabilities
  # write.xlsx(all_predictions,
  #            paste0("EN_raw_probabilities_", tolower(label), ".xlsx"),
  #            row.names = FALSE)
  
  # Save averaged probabilities
  avg_prob <- all_probs / prob_counts
  avg_df <- data.frame(
    Probability = avg_prob,
    TrueLabel = y
  )
  avg_df <- na.omit(avg_df)
  # write.xlsx(avg_df,
  #            paste0("EN_avg_probabilities_", tolower(label), ".xlsx"),
  #            row.names = FALSE)
}

# ── Combine & Plot ─────────────────────────────────
# plot_df <- do.call(rbind, results_list)
# write.xlsx(plot_df, "EN_ROC_clinical_Wasted_2.xlsx", row.names = FALSE)

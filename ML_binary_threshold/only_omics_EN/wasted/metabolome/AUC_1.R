# ── Libraries ───────────────────────────────────────
library(pROC)
library(glmnet)
library(caret)
library(vroom)
library(openxlsx)
library(ggplot2)


# ── Parameters ─────────────────────────────────────
n_trials <- 100
alphas <- seq(0, 1, by = 0.1)
fpr_grid <- seq(0, 1, length.out = 100)

# ── Initialize Storage for Both Outcomes ───────────
results_list <- list()

for (outcome in c("z_score")) {
  cat("\n=== Outcome:", outcome, "===\n")
  
  data <- data_orig[!is.na(data_orig[[outcome]]), ]
  y <- ifelse(data[[outcome]] < -1, 1, 0)
  X         <- as.matrix(data[, c(9:(ncol(data)))])
  
  AUCs <- numeric(n_trials)
  best_alphas <- numeric(n_trials)
  tpr_matrix <- matrix(NA, nrow = n_trials, ncol = length(fpr_grid))
  feature_frequency <- numeric(ncol(X))
  all_predictions <- data.frame(Probability = numeric(0), TrueLabel = numeric(0))
  
  # For averaged prediction summary
  all_probs <- numeric(length(y))
  prob_counts <- numeric(length(y))
  
  set.seed(234)
  
  for (trial in 1:n_trials) {
    repeat {
      train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
      y_test <- y[-train_idx]
      if (length(unique(y_test)) == 2) break
    }
    
    y_train <- y[train_idx]
    y_test  <- y[-train_idx]
    X_train <- X[train_idx, ]
    X_test  <- X[-train_idx, ]
    
    imb_ratio <- round(length(y_train) / sum(y_train == 1))
    
    auc_per_alpha <- sapply(alphas, function(alpha) {
      tryCatch({
        cvfit <- cv.glmnet(X_train, y_train, family = "binomial",
                           alpha = alpha, type.measure = "auc", nfolds = 3,
                           weights = ifelse(y_train == 1, imb_ratio, 1))
        max(cvfit$cvm)
      }, error = function(e) NA)
    })
    
    best_alpha <- alphas[which.max(auc_per_alpha)]
    best_alphas[trial] <- best_alpha
    
    cvfit <- cv.glmnet(X_train, y_train, family = "binomial",
                       alpha = best_alpha, type.measure = "auc", nfolds = 5,
                       weights = ifelse(y_train == 1, imb_ratio, 1))
    
    model <- glmnet(X_train, y_train, family = "binomial",
                    alpha = best_alpha, lambda = cvfit$lambda.min,
                    weights = ifelse(y_train == 1, imb_ratio, 1))
    
    selected <- coef(model)[-1] != 0
    feature_frequency <- feature_frequency + as.numeric(selected)
    
    prob <- predict(model, newx = X_test, type = "response")[, 1]
    roc_obj <- suppressMessages(roc(y_test, prob))
    AUCs[trial] <- auc(roc_obj)
    
    interp <- approx(1 - roc_obj$specificities, roc_obj$sensitivities,
                     xout = fpr_grid, rule = 2)$y
    tpr_matrix[trial, ] <- interp
    
    # Raw prediction collection
    trial_pred_df <- data.frame(
      Probability = prob,
      TrueLabel = y_test
    )
    all_predictions <- rbind(all_predictions, trial_pred_df)
    
    # Averaged prediction collection
    all_probs[-train_idx] <- all_probs[-train_idx] + prob
    prob_counts[-train_idx] <- prob_counts[-train_idx] + 1
    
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
  
  # Save selected feature frequencies
  selected_features_df <- data.frame(
    Feature = colnames(X)[feature_frequency > 0],
    Frequency = feature_frequency[feature_frequency > 0]
  )
  
  selected_features_df$mean_0 <- NA
  selected_features_df$mean_1 <- NA
  
  for (i in seq_len(nrow(selected_features_df))) {
    fname <- selected_features_df$Feature[i]
    j <- which(colnames(X) == fname)
    selected_features_df$mean_0[i] <- mean(X[y == 0, j])
    selected_features_df$mean_1[i] <- mean(X[y == 1, j])
  }
  
  selected_features_df <- selected_features_df[order(-selected_features_df$Frequency), ]
  
  # Save feature table to Excel
  # write.xlsx(selected_features_df,
  #            paste0("EN_features_neg2_heel_", tolower(label), ".xlsx"),
  #            row.names = FALSE)
  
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
plot_df <- do.call(rbind, results_list)
write.xlsx(plot_df, "EN_ROC_met_Wasted_1.xlsx", row.names = FALSE)


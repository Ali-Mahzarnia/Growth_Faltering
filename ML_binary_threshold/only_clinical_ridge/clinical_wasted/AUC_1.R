# ── Libraries ───────────────────────────────────────
library(pROC)
library(glmnet)
library(caret)
library(vroom)
library(openxlsx)
library(ggplot2)


# ── Parameters ─────────────────────────────────────
n_trials <- 100
# alphas <- seq(0, 1, by = 0.1)
fpr_grid <- seq(0, 1, length.out = 100)

# ── Initialize Storage for Both Outcomes ───────────
results_list <- list()

for (outcome in c("z_score")) {
  cat("\n=== Outcome:", outcome, "===\n")
  
  data <- data_orig[!is.na(data_orig[[outcome]]), ]
  y <- ifelse(data[[outcome]] < -1, 1, 0)
  X <- as.matrix(data[, c(1:7, ncol(data))])
  
  AUCs <- numeric(n_trials)
  best_alphas <- numeric(n_trials)
  tpr_matrix <- matrix(NA, nrow = n_trials, ncol = length(fpr_grid))
  feature_frequency <- numeric(ncol(X))
  
  set.seed(234)
  
  for (trial in 1:n_trials) {
    # cat("Trial", trial, "\n")
    
    train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
    y_train <- y[train_idx]
    y_test  <- y[-train_idx]
    X_train <- X[train_idx, ]
    X_test  <- X[-train_idx, ]
    
    
    # ── NEW safeguard for single-class partitions ──
    while (length(unique(y_train)) < 2 || length(unique(y_test)) < 2) {
      train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
      y_train <- y[train_idx]
      y_test  <- y[-train_idx]
      X_train <- X[train_idx, ]
      X_test  <- X[-train_idx, ]
    }
    
    
    
    imb_ratio <- round(length(y_train) / sum(y_train == 1))
    
    # auc_per_alpha <- sapply(alphas, function(alpha) {
    #   tryCatch({
    #     cvfit <- cv.glmnet(X_train, y_train, family = "binomial",
    #                        alpha = alpha, type.measure = "auc", nfolds = 3,
    #                        weights = ifelse(y_train == 1, imb_ratio, 1))
    #     max(cvfit$cvm)
    #   }, error = function(e) NA)
    # })
    # 
    # best_alpha <- alphas[which.max(auc_per_alpha)]
    # best_alphas[trial] <- best_alpha
    
    cvfit <- cv.glmnet(X_train, y_train, family = "binomial",
                       alpha = 0, type.measure = "auc", nfolds = 5,
                       weights = ifelse(y_train == 1, imb_ratio, 1))
    
    model <- glmnet(X_train, y_train, family = "binomial",
                    alpha = 0, lambda = cvfit$lambda.min,
                    weights = ifelse(y_train == 1, imb_ratio, 1))
    
    selected <- coef(model)[-1] != 0
    feature_frequency <- feature_frequency + as.numeric(selected)
    
    prob <- predict(model, newx = X_test, type = "response")[, 1]
    roc_obj <- suppressMessages(roc(y_test, prob))
    AUCs[trial] <- auc(roc_obj)
    
    interp <- approx(1 - roc_obj$specificities, roc_obj$sensitivities,
                     xout = fpr_grid, rule = 2)$y
    tpr_matrix[trial, ] <- interp
    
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
}

# ── Combine & Plot ─────────────────────────────────
plot_df <- do.call(rbind, results_list)
write.xlsx(plot_df, "EN_ROC_clinical_Wasted_1.xlsx", row.names = FALSE)

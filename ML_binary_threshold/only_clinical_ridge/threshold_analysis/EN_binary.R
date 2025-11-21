# ──────────────────────────────────────────────────────────────────────────────
# Elastic‑Net Classification Across Z‑Score Thresholds (3 Outcomes, 1 Workbook)
# • Fully reproducible (deterministic RNG, no parallel variability)
# • Outputs:  AvgAUC, Lower95CI, Upper95CI  (one sheet per outcome)
# ──────────────────────────────────────────────────────────────────────────────

## 0. Libraries ----
library(pROC)
library(glmnet)
library(parallel)        # kept for dependency consistency
library(xlsx)
library(caret)



thres_values <- seq(0.9, 2.2, by = 0.1)
n_thres      <- length(thres_values)
n_trials     <- 10

RNGkind("L'Ecuyer-CMRG")   # robust, parallel‑safe generator
set.seed(234)              # master seed

## 2. Helper: run one outcome ----
run_outcome <- function(dat_path, outcome_col, outcome_name) {
  message("\n===========  ", outcome_name, "  ===========")
  
  # --- Read & Clean ---
  data_orig <- read.csv(dat_path, stringsAsFactors = FALSE)
  if ("BMI" %in% names(data_orig)) {
    data_orig$BMI[data_orig$BMI > 50] <-
      mean(data_orig$BMI[data_orig$BMI <= 50], na.rm = TRUE)
  }
  
  y_orig    <- data_orig[[outcome_col]]
  valid_idx <- !is.na(y_orig)
  data      <- data_orig[valid_idx, ]
  y_orig    <- data[[outcome_col]]
  
  X <- if (grepl("wasted", dat_path, ignore.case = TRUE)) {
    as.matrix(data[, c(1:7,ncol(data))])
  } else {
    as.matrix(data[, c(1:7,ncol(data))])
  }  
  # --- Storage ---
  avg_auc_at_thres <- numeric(n_thres)
  lower_auc_ci     <- numeric(n_thres)
  upper_auc_ci     <- numeric(n_thres)
  
  # --- Threshold loop ---
  for (k in seq_along(thres_values)) {
    # set.seed(234 + k)                # deterministic per‑threshold seed
    set.seed(234 )                # deterministic per‑threshold seed
    
    thres <- thres_values[k]
    y     <- ifelse(y_orig < -thres, 1, 0)
    N     <- nrow(X)
    AUCs  <- numeric(n_trials)
    
    for (trial in seq_len(n_trials)) {
      # set.seed(5000 + k*100 + trial) # deterministic per‑trial seed
      # set.seed(5000 + trial) # deterministic per‑trial seed
      
      ## Stratified 80/20 split
      repeat {
        train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
        if (length(unique(y[-train_idx])) == length(unique(y))) break
      }
      imb_ratio <- round(length(train_idx) / sum(y[train_idx] == 1))
      
      ## α‑grid search (deterministic loop)
      alphas  <- seq(0, 1, by = 0.1)
      cv_aucs <- numeric(length(alphas))
      
      for (a in seq_along(alphas)) {
        # set.seed(100000 + k*10000 + trial*100 + a)
        # set.seed(100000 + trial*100 + a)      # per-(trial, alpha) CV, same across k
        
        cvfit <- cv.glmnet(
          X[train_idx, ], y[train_idx],
          family       = "binomial",
          alpha        = alphas[a],
          type.measure = "auc",
          nfolds       = 3,
          nlambda      = 10,
          weights      = ifelse(y[train_idx] == 1, imb_ratio, 1)
        )
        cv_aucs[a] <- max(cvfit$cvm)
      }
      best_alpha <- alphas[which.max(cv_aucs)]
      
      ## Final λ tuning with 5‑fold CV
      # set.seed(200000 + k*100 + trial)
      # set.seed(200000 + trial)              # per-trial final CV, same across k
      
      cvfit <- cv.glmnet(
        X[train_idx, ], y[train_idx],
        family       = "binomial",
        alpha        = best_alpha,
        type.measure = "auc",
        nfolds       = 5,
        weights      = ifelse(y[train_idx] == 1, imb_ratio, 1)
      )
      
      ## Train final model & predict
      model <- glmnet(
        X[train_idx, ], y[train_idx],
        family = "binomial",
        alpha  = best_alpha,
        lambda = cvfit$lambda.min,
        weights= ifelse(y[train_idx] == 1, imb_ratio, 1)
      )
      test_idx  <- setdiff(seq_len(N), train_idx)
      prob_test <- as.numeric(predict(model, newx = X[test_idx, ], type = "response"))
      
      AUCs[trial] <- auc(roc(y[test_idx], prob_test, quiet = TRUE))
      cat(sprintf("Outcome = %-12s | Threshold = %.1f | Trial = %2d | AUC = %.3f\n",
                  outcome_name, thres, trial, AUCs[trial]))
    }
    
    ## Aggregate AUC across trials
    mean_auc          <- mean(AUCs)
    sd_auc            <- sd(AUCs)
    ci_half           <- 1.96 * sd_auc / sqrt(n_trials)
    avg_auc_at_thres[k] <- mean_auc
    lower_auc_ci[k]     <- mean_auc - ci_half
    upper_auc_ci[k]     <- mean_auc + ci_half
    
    cat(sprintf("** %-12s | Threshold = %.1f | Avg AUC = %.4f (95%% CI %.4f–%.4f) **\n\n",
                outcome_name, thres, mean_auc, lower_auc_ci[k], upper_auc_ci[k]))
  }
  
  ## Summary table for this outcome
  data.frame(
    Threshold = thres_values,
    AvgAUC    = round(avg_auc_at_thres, 4),
    Lower95CI = round(lower_auc_ci,   4),
    Upper95CI = round(upper_auc_ci,   4)
  )
}

## 3. Run all categories & write workbook ----
out_path <- "ElasticNet_AUC_Summary_AllOutcomes.xlsx"

for (i in seq_along(categories)) {
  cat_info <- categories[[i]]
  res_df   <- run_outcome(cat_info$file, cat_info$outcome, cat_info$name)
  
  write.xlsx(
    res_df,
    file      = out_path,
    sheetName = cat_info$name,
    row.names = FALSE,
    append    = i > 1        # overwrite on first, append thereafter
  )
}




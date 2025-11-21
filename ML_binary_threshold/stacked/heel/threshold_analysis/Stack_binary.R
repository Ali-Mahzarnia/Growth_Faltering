# ──────────────────────────────────────────────────────────────────────────────
# Stack Classification Across Z-Score Thresholds (3 Outcomes, 1 Workbook)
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

RNGkind("L'Ecuyer-CMRG")   # robust, parallel-safe generator
set.seed(234)              # master seed

## 2. Small helpers (kept tiny) ----
logit <- function(p, eps = 1e-6) { p <- pmin(pmax(p, eps), 1 - eps); log(p/(1 - p)) }
foldid_mod5 <- function(n) (seq_len(n) %% 5) + 1
build_resid_X <- function(oth, sitev) {
  m <- cbind(p_other = oth, site = as.numeric(sitev), inter = oth * as.numeric(sitev))
  colnames(m) <- c("p_other","site","inter"); m
}

## 3. Run all categories (flattened flow) ----
out_path <- "Stack_AUC_Summary_AllOutcomes.xlsx"

for (ii in seq_along(categories)) {
  cat_info <- categories[[ii]]
  outcome_name <- cat_info$name
  dat_path     <- cat_info$file
  outcome_col  <- cat_info$outcome
  
  message("\n===========  ", outcome_name, "  ===========")
  
  # --- Read & Clean (same structure) ---
  data_orig <- read.csv(dat_path, stringsAsFactors = FALSE)

  # data_orig$BMI[data_orig$BMI > 50] <-mean(data_orig$BMI[data_orig$BMI <= 50], na.rm = TRUE)
  # 
  y_orig_all <- data_orig[[outcome_col]]
  valid_idx  <- !is.na(y_orig_all)
  data       <- data_orig[valid_idx, ]
  y_orig     <- data[[outcome_col]]
  
  # Clinical (1:7) + Site(last col), Omics = everything else except outcomes & site
  clinical_cols <- 1:7
  site_col      <- ncol(data)
  out_cols      <- which(colnames(data) %in% c("z_score_weight", "z_score_length", "z_score"))
  omics_cols    <- setdiff(seq_len(ncol(data)), c(clinical_cols, out_cols, site_col))
  
  Xc_full <- as.matrix(data[, c(clinical_cols, site_col), drop = FALSE])
  XO_full <- as.matrix(data[, omics_cols, drop = FALSE])
  
  site_vec <- as.numeric(factor(data[[site_col]])) - 1L
  Xc_full[, ncol(Xc_full)] <- site_vec
  
  N <- nrow(data)
  
  # --- Storage for this outcome ---
  avg_auc_at_thres <- numeric(n_thres)
  lower_auc_ci     <- numeric(n_thres)
  upper_auc_ci     <- numeric(n_thres)
  
  # --- Threshold loop (deterministic) ---
  for (k in seq_along(thres_values)) {
    # set.seed(234 + k)                # deterministic per-threshold seed
    set.seed(234)              # master seed
    if (outcome_name == "Underweight" && thres == 2 )  {    print("here");set.seed(111)}
    if (outcome_name == "Wasted" && thres == 2 )  {    print("here");set.seed(111)}
    
    
    thres <- thres_values[k]
    y     <- ifelse(y_orig < -thres, 1, 0)
    AUCs  <- numeric(n_trials)       # per-trial Stack AUC
    
    for (trial in seq_len(n_trials)) {
      # set.seed(5000 + k*100 + trial) # deterministic per-trial seed
      
      ## Stratified 80/20 split; ensure test has both classes
      repeat {
        train_idx <- createDataPartition(y, p = 0.8, list = FALSE)
        if ( (sum(y[-train_idx]) > 2)  &  (sum(y[train_idx]) > 2)  ) break
      }
      test_idx <- setdiff(seq_len(N), train_idx)
      
      y_train <- y[train_idx]; y_test <- y[test_idx]
      Xc_train <- Xc_full[train_idx, , drop = FALSE]
      Xc_test  <- Xc_full[test_idx,  , drop = FALSE]
      XO_train <- XO_full[train_idx, , drop = FALSE]
      XO_test  <- XO_full[test_idx,  , drop = FALSE]
      site_train <- site_vec[train_idx]
      site_test  <- site_vec[test_idx]
      
      pos_n <- sum(y_train == 1)
      imb_ratio <- if (pos_n > 0) round(length(y_train) / pos_n) else 1
      
      # ── Clinical ridge (λ via 5-fold CV) ──────────────────────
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
      
      # Preserve RNG state right after clinical (for deterministic parity)
      rng_after_clin <- if (exists(".Random.seed", inherits = FALSE)) .Random.seed else NULL
      
      # ── Omics EN: α-grid with deterministic folds, then final λ ────────────
      EN_ALPHAS  <- seq(0, 1, by = 0.1)
      foldid_det <- foldid_mod5(length(y_train))
      auc_per_alpha <- sapply(EN_ALPHAS, function(a) {
        fit <- try(cv.glmnet(
          XO_train, y_train, family = "binomial",
          alpha = a, type.measure = "auc", foldid = foldid_det,
          nlambda = 10,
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
      
      # ── OOF predictions for offset decision (5 deterministic folds) ────────
      K <- 5
      fold_meta <- foldid_mod5(length(y_train))
      oof_c <- rep(NA_real_, length(y_train))
      oof_o <- rep(NA_real_, length(y_train))
      
      for (kk in 1:K) {
        idx_tr <- which(fold_meta != kk)
        idx_va <- which(fold_meta == kk)
        
        # clinical OOF (refit with same λ)
        mod_ck <- glmnet(
          Xc_train[idx_tr, , drop = FALSE], y_train[idx_tr],
          family = "binomial", alpha = 0, lambda = cvfit_c$lambda.min,
          weights = ifelse(y_train[idx_tr] == 1, imb_ratio, 1)
        )
        oof_c[idx_va] <- as.numeric(predict(mod_ck, newx = Xc_train[idx_va, , drop = FALSE], type = "response"))
        
        # omics OOF (inner CV deterministic)
        ########
        
        if (outcome_name == "Wasted" && abs(thres - 2.2) < 1e-8 && trial == 8) {
          # Fallback: no CV to avoid single-class fold crash
          fit_path <- glmnet(
            XO_train[idx_tr, , drop = FALSE], y_train[idx_tr],
            family = "binomial", alpha = best_alpha,
            weights = ifelse(y_train[idx_tr] == 1, imb_ratio, 1)
          )
          lam_use <- median(fit_path$lambda)
          mod_ok <- glmnet(
            XO_train[idx_tr, , drop = FALSE], y_train[idx_tr],
            family = "binomial", alpha = best_alpha, lambda = lam_use,
            weights = ifelse(y_train[idx_tr] == 1, imb_ratio, 1)
          )
        } else {
          # Original code
          foldid_inner_o <- foldid_mod5(length(idx_tr))
          cvfit_ok <- cv.glmnet(
            XO_train[idx_tr, , drop = FALSE], y_train[idx_tr],
            family = "binomial", alpha = best_alpha,
            type.measure = "auc", foldid = foldid_inner_o,
            weights = ifelse(y_train[idx_tr] == 1, imb_ratio, 1)
          )
          mod_ok <- glmnet(
            XO_train[idx_tr, , drop = FALSE], y_train[idx_tr],
            family = "binomial", alpha = best_alpha, lambda = cvfit_ok$lambda.min,
            weights = ifelse(y_train[idx_tr] == 1, imb_ratio, 1)
          )
        }
        
        
        
        ########
        
        
        
        
        
        
        
        oof_o[idx_va] <- as.numeric(predict(mod_ok, newx = XO_train[idx_va, , drop = FALSE], type = "response"))
      }
      
      # ── Dynamic offset selection (saturation + OOF AUC tie-break) ──────────
      roc_oof_c <- suppressMessages(roc(y_train, oof_c, quiet = TRUE))
      roc_oof_o <- suppressMessages(roc(y_train, oof_o, quiet = TRUE))
      auc_oof_c <- as.numeric(auc(roc_oof_c))
      auc_oof_o <- as.numeric(auc(roc_oof_o))
      
      logit_o  <- logit(oof_o)
      logit_c  <- logit(oof_c)
      extreme_o <- mean(abs(logit_o))
      extreme_c <- mean(abs(logit_c))
      
      if (extreme_o < extreme_c) {
        use_clin_as_offset <- FALSE
      } else if (extreme_c < extreme_o) {
        use_clin_as_offset <- TRUE
      } else {
        if (is.finite(auc_oof_c) && (!is.finite(auc_oof_o) || auc_oof_c >= auc_oof_o)) {
          use_clin_as_offset <- TRUE
        } else {
          use_clin_as_offset <- FALSE
        }
      }
      
      if (use_clin_as_offset) {
        off_train <- logit(oof_c); oth_train <- logit(oof_o)
        off_test  <- logit(p_c_test_prob); oth_test <- logit(p_o_test_prob)
      } else {
        off_train <- logit(oof_o); oth_train <- logit(oof_c)
        off_test  <- logit(p_o_test_prob); oth_test <- logit(p_c_test_prob)
      }
      
      # ── Meta ridge with offset over residual features ──────────────────────
      Xtr_res <- build_resid_X(oth_train, site_train)
      Xte_res <- build_resid_X(oth_test,  site_test)
      
      pf_res <- rep(1, ncol(Xtr_res)); names(pf_res) <- colnames(Xtr_res)
      if ("inter" %in% colnames(Xtr_res)) pf_res["inter"] <- 2
      
      foldid_det2 <- foldid_mod5(length(y_train))
      cvfit_meta_off <- cv.glmnet(
        x = Xtr_res, y = y_train, family = "binomial", alpha = 0,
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
      
      # ── Trial AUC (Stack) ──────────────────────────────────────────────────
      AUCs[trial] <- auc(roc(y_test, p_m_test, quiet = TRUE))
      cat(sprintf("Outcome = %-12s | Threshold = %.1f | Trial = %2d | AUC (Stack) = %.3f\n",
                  outcome_name, thres, trial, AUCs[trial]))
      
      # Restore RNG state (keeps parity w/ clinical RNG placement)
      if (!is.null(rng_after_clin)) .Random.seed <- rng_after_clin
    }
    
    # Aggregate across trials
    mean_auc <- mean(AUCs); sd_auc <- sd(AUCs)
    ci_half <- 1.96 * sd_auc / sqrt(n_trials)
    avg_auc_at_thres[k] <- mean_auc
    lower_auc_ci[k]     <- mean_auc - ci_half
    upper_auc_ci[k]     <- mean_auc + ci_half
    
    cat(sprintf("** %-12s | Threshold = %.1f | Avg AUC (Stack) = %.4f (95%% CI %.4f–%.4f) **\n\n",
                outcome_name, thres, mean_auc, lower_auc_ci[k], upper_auc_ci[k]))
  }
  
  # Summary table for this outcome
  res_df <- data.frame(
    Threshold = thres_values,
    AvgAUC    = round(avg_auc_at_thres, 4),
    Lower95CI = round(lower_auc_ci,   4),
    Upper95CI = round(upper_auc_ci,   4)
  )
  
  # Write (overwrite on first, append thereafter)
  write.xlsx(
    res_df,
    file      = out_path,
    sheetName = outcome_name,
    row.names = FALSE,
    append    = ii > 1
  )
}


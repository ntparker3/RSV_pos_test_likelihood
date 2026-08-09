q95fn <- function(x) quantile(x, c(0.025, 0.975))



#########
### changepoint model for time since first ARI visit, no covariates
#########
run_changepoint_model_penalty_2cp_first_ARI <- function(data){
  #### no change point 
  
  cp <- 1:13
  n_draws <- 1000
  time_pts <- 0:14
  n_time <- length(time_pts)
  
  # --- 0-Change-Point Model ---
  mod0 <- glm(status ~ time_from_visit, data = data, family = binomial)
  bic0 <- BIC(mod0)
  pars0 <- coef(mod0)
  vcov0 <- vcov(mod0)
  
  xmat0 <- model.matrix(~ time_from_visit, 
                        data = data.frame(time_from_visit = time_pts))
  preds0 <- mvrnorm(n_draws, pars0, vcov0) %*% t(xmat0)
  
  # --- 1-Change-Point Models ---
  pars1 <- array(NA, dim = c(length(cp), 3))
  vcovs1 <- array(NA, dim = c(length(cp), dim(pars1)[2], dim(pars1)[2]))
  bic1 <- rep(NA, length(cp))
  preds1_list <- vector("list", length(cp))
  
  for (i in seq_along(cp)) {
    df <- data
    df$x1 <- df$time_from_visit
    df$x2 <- pmax(df$x1 - cp[i], 0)
    
    mod <- glm(status ~ x1 + x2, data = df, family = binomial)
    pars1[i, ] <- coef(mod)
    vcovs1[i, , ] <- vcov(mod)
    bic1[i] <- BIC(mod)
    
    pred_df <- data.frame(
      x1 = time_pts,
      x2 = pmax(time_pts - cp[i], 0))
    xmat <- model.matrix(~ x1 + x2, data = pred_df)
    preds1_list[[i]] <- mvrnorm(n_draws, pars1[i, ], vcovs1[i, , ]) %*% t(xmat)
  }
  
  # --- 2-Change-Point Models ---
  pars2_list <- list()
  vcovs2_list <- list()
  bic2_list <- list()
  preds2_list <- list()
  ij_list <- list()
  idx <- 1
  
  for (i in 1:11) {
    for (j in (i + 1):13) {
      df <- data
      df$x1 <- df$time_from_visit
      df$x2 <- pmax(df$x1 - i, 0)
      df$x3 <- pmax(df$x1 - j, 0)
      
      mod <- glm(status ~ x1 + x2 + x3, data = df, family = binomial)
      pars2 <- coef(mod)
      vcov2 <- vcov(mod)
      bic2 <- BIC(mod)
      
      pred_df <- data.frame(
        x1 = time_pts,
        x2 = pmax(time_pts - i, 0),
        x3 = pmax(time_pts - j, 0))
      
      xmat <- model.matrix(~ x1 + x2 + x3, data = pred_df)
      preds <- mvrnorm(n_draws, pars2, vcov2) %*% t(xmat)
      
      pars2_list[[idx]] <- pars2
      vcovs2_list[[idx]] <- vcov2
      bic2_list[[idx]] <- bic2
      preds2_list[[idx]] <- preds
      ij_list[[idx]] <- c(i, j)
      
      idx <- idx + 1
    }
  }
  
  # --- Combine All Predictions & Weights ---
  all_preds_list <- c(list(preds0), preds1_list, preds2_list)
  all_bics <- c(bic0, bic1, unlist(bic2_list))
  model_weights <- exp((min(all_bics) - all_bics) / 2)
  model_weights <- model_weights / sum(model_weights)
  
  # --- Sample model predictions according to weights ---
  sampled_model_ids <- sample(1:length(all_preds_list), size = 10000, replace = TRUE, prob = model_weights)
  
  # Draw rows from selected models
  merged <- array(NA, dim = c(10000, n_time))
  for (k in 1:10000) {
    model_id <- sampled_model_ids[k]
    row_id <- sample(1:n_draws, 1)
    merged[k, ] <- all_preds_list[[model_id]][row_id, ]
  }
  
  # --- Final Formatting ---
  merged_probs <- exp(merged)
  
  
  
  # --- Simple 1CP vs 2CP sampling (category-level) ---
  # Average over model predictions with model-specific weights
  predsWt0 <- exp(preds0)
  
  w1 <- exp((min(bic1) - bic1) / 2)
  w1 <- w1 / sum(w1)
  predsWt1 <- matrix(NA, nrow = n_draws, ncol = n_time)
  for (i in 1:n_draws) {
    for (j in 1:n_time) {
      predsWt1[i, j] <- sum(sapply(1:length(preds1_list), function(k) preds1_list[[k]][i, j] * w1[k]))
    }
  }
  predsWt1 <- exp(predsWt1)
  
  w2 <- exp((min(unlist(bic2_list)) - unlist(bic2_list)) / 2)
  w2 <- w2 / sum(w2)
  predsWt2 <- matrix(NA, nrow = n_draws, ncol = n_time)
  for (i in 1:n_draws) {
    for (j in 1:n_time) {
      predsWt2[i, j] <- sum(sapply(1:length(preds2_list), function(k) preds2_list[[k]][i, j] * w2[k]), na.rm = TRUE)
    }
  }
  predsWt2 <- exp(predsWt2) 
  
  # Rescale weights
  sum0 <- exp((min(all_bics) - bic0) / 2)
  sum1 <- sum(w1)
  sum2 <- sum(w2) * length(w1) / length(w2)
  draw_simple <- sample(c(0,1,2), 1000, replace = TRUE, prob = c(sum0, sum1, sum2))
  draw_labels <- c("0CP", "1CP", "2CP")[draw_simple + 1]
  merged_simple <- matrix(NA, nrow = 1000, ncol = n_time)
  merged_simple[which(draw_simple == 0), ] <- predsWt0[which(draw_simple == 0), ]
  merged_simple[which(draw_simple == 1), ] <- predsWt1[which(draw_simple == 1), ]
  merged_simple[which(draw_simple == 2), ] <- predsWt2[which(draw_simple == 2), ]
  
  make_summary_df <- function(pred_matrix, method_label) {
    data.frame(
      time = time_pts,
      mean = apply(pred_matrix, 2, mean),
      lower = apply(pred_matrix, 2, q95fn)[1, ],
      upper = apply(pred_matrix, 2, q95fn)[2, ],
      method = method_label
    )
  }
  
  df_simple <- make_summary_df(merged_simple, "Penalty on 2CP")
  return(df_simple)
}




#########
### changepoint model for time since symptom, no covariates
#########

run_changepoint_model_penalty_2cp_sym_onset <- function(data){
  #### no change point 
  
  cp <- 1:13
  n_draws <- 1000
  time_pts <- 0:14
  n_time <- length(time_pts)
  
  # --- 0-Change-Point Model ---
  mod0 <- glm(status ~ time_from_sym_clean, data = data, family = binomial)
  bic0 <- BIC(mod0)
  pars0 <- coef(mod0)
  vcov0 <- vcov(mod0)
  
  xmat0 <- model.matrix(~ time_from_sym_clean, 
                        data = data.frame(time_from_sym_clean = time_pts))
  preds0 <- mvrnorm(n_draws, pars0, vcov0) %*% t(xmat0)
  
  # --- 1-Change-Point Models ---
  pars1 <- array(NA, dim = c(length(cp), 3))
  vcovs1 <- array(NA, dim = c(length(cp), dim(pars1)[2], dim(pars1)[2]))
  bic1 <- rep(NA, length(cp))
  preds1_list <- vector("list", length(cp))
  
  for (i in seq_along(cp)) {
    df <- data
    df$x1 <- df$time_from_sym_clean
    df$x2 <- pmax(df$x1 - cp[i], 0)
    
    mod <- glm(status ~ x1 + x2, data = df, family = binomial)
    pars1[i, ] <- coef(mod)
    vcovs1[i, , ] <- vcov(mod)
    bic1[i] <- BIC(mod)
    
    pred_df <- data.frame(
      x1 = time_pts,
      x2 = pmax(time_pts - cp[i], 0))
    xmat <- model.matrix(~ x1 + x2, data = pred_df)
    preds1_list[[i]] <- mvrnorm(n_draws, pars1[i, ], vcovs1[i, , ]) %*% t(xmat)
  }
  
  # --- 2-Change-Point Models ---
  pars2_list <- list()
  vcovs2_list <- list()
  bic2_list <- list()
  preds2_list <- list()
  ij_list <- list()
  idx <- 1
  
  for (i in 1:11) {
    for (j in (i + 1):13) {
      df <- data
      df$x1 <- df$time_from_sym_clean
      df$x2 <- pmax(df$x1 - i, 0)
      df$x3 <- pmax(df$x1 - j, 0)
      
      mod <- glm(status ~ x1 + x2 + x3, data = df, family = binomial)
      pars2 <- coef(mod)
      vcov2 <- vcov(mod)
      bic2 <- BIC(mod)
      
      pred_df <- data.frame(
        x1 = time_pts,
        x2 = pmax(time_pts - i, 0),
        x3 = pmax(time_pts - j, 0))
      
      xmat <- model.matrix(~ x1 + x2 + x3, data = pred_df)
      preds <- mvrnorm(n_draws, pars2, vcov2) %*% t(xmat)
      
      pars2_list[[idx]] <- pars2
      vcovs2_list[[idx]] <- vcov2
      bic2_list[[idx]] <- bic2
      preds2_list[[idx]] <- preds
      ij_list[[idx]] <- c(i, j)
      
      idx <- idx + 1
    }
  }
  
  # --- Combine All Predictions & Weights ---
  all_preds_list <- c(list(preds0), preds1_list, preds2_list)
  all_bics <- c(bic0, bic1, unlist(bic2_list))
  model_weights <- exp((min(all_bics) - all_bics) / 2)
  model_weights <- model_weights / sum(model_weights)
  
  # --- Sample model predictions according to weights ---
  sampled_model_ids <- sample(1:length(all_preds_list), size = 10000, replace = TRUE, prob = model_weights)
  
  # Draw rows from selected models
  merged <- array(NA, dim = c(10000, n_time))
  for (k in 1:10000) {
    model_id <- sampled_model_ids[k]
    row_id <- sample(1:n_draws, 1)
    merged[k, ] <- all_preds_list[[model_id]][row_id, ]
  }
  
  # --- Final Formatting ---
  merged_probs <- exp(merged)
  
  
  
  # --- Simple 1CP vs 2CP sampling (category-level) ---
  # Average over model predictions with model-specific weights
  predsWt0 <- exp(preds0)
  
  w1 <- exp((min(bic1) - bic1) / 2)
  w1 <- w1 / sum(w1)
  predsWt1 <- matrix(NA, nrow = n_draws, ncol = n_time)
  for (i in 1:n_draws) {
    for (j in 1:n_time) {
      predsWt1[i, j] <- sum(sapply(1:length(preds1_list), function(k) preds1_list[[k]][i, j] * w1[k]))
    }
  }
  predsWt1 <- exp(predsWt1)
  
  w2 <- exp((min(unlist(bic2_list)) - unlist(bic2_list)) / 2)
  w2 <- w2 / sum(w2)
  predsWt2 <- matrix(NA, nrow = n_draws, ncol = n_time)
  for (i in 1:n_draws) {
    for (j in 1:n_time) {
      predsWt2[i, j] <- sum(sapply(1:length(preds2_list), function(k) preds2_list[[k]][i, j] * w2[k]), na.rm = TRUE)
    }
  }
  predsWt2 <- exp(predsWt2) 
  
  # Rescale weights
  sum0 <- exp((min(all_bics) - bic0) / 2)
  sum1 <- sum(w1)
  sum2 <- sum(w2) * length(w1) / length(w2)
  draw_simple <- sample(c(0,1,2), 1000, replace = TRUE, prob = c(sum0, sum1, sum2))
  draw_labels <- c("0CP", "1CP", "2CP")[draw_simple + 1]
  merged_simple <- matrix(NA, nrow = 1000, ncol = n_time)
  merged_simple[which(draw_simple == 0), ] <- predsWt0[which(draw_simple == 0), ]
  merged_simple[which(draw_simple == 1), ] <- predsWt1[which(draw_simple == 1), ]
  merged_simple[which(draw_simple == 2), ] <- predsWt2[which(draw_simple == 2), ]
  
  make_summary_df <- function(pred_matrix, method_label) {
    data.frame(
      time = time_pts,
      mean = apply(pred_matrix, 2, mean),
      lower = apply(pred_matrix, 2, q95fn)[1, ],
      upper = apply(pred_matrix, 2, q95fn)[2, ],
      method = method_label
    )
  }
  
  df_simple <- make_summary_df(merged_simple, "Penalty on 2CP")
  return(df_simple)
}










#########
### changepoint model for time since first ARI visit, WITH covariates
#########
run_changepoint_model_penalty_2cp_first_ARI_covariates <- function(data){
  covariate_results <- data.frame()
  
  age_levels = levels(data$age_group)
  test_type_level = levels(data$type_of_test)
  test_setting_level = levels(data$test_setting)
  
  for(age in age_levels){  
    for(test_type in test_type_level){
      for(test_setting in test_setting_level){
        cp <- 1:13
        n_draws <- 1000
        time_pts <- 0:14
        n_time <- length(time_pts)
        
        # --- 0-Change-Point Model ---
        cov_mod0 <- glm(status ~ time_from_visit + age_group + type_of_test + test_setting, data = data, family = binomial)
        cov_bic0 <- BIC(cov_mod0)
        cov_pars0 <- coef(cov_mod0)
        cov_vcov0 <- vcov(cov_mod0)
        
        cov_xmat0 <- model.matrix(~ time_from_visit + age_group + type_of_test + test_setting, 
                                  data = data.frame(time_from_visit = time_pts,
                                                    age_group = factor(age, levels = levels(data$age_group)),
                                                    type_of_test = factor(test_type, levels = levels(data$type_of_test)),
                                                    test_setting = factor(test_setting, levels = levels(data$test_setting))))
        cov_preds0 <- mvrnorm(n_draws, cov_pars0, cov_vcov0) %*% t(cov_xmat0)
        
        # --- 1-Change-Point Models ---
        cov_pars1 <- array(NA, dim = c(length(cp), 8))
        cov_vcovs1 <- array(NA, dim = c(length(cp), dim(cov_pars1)[2], dim(cov_pars1)[2]))
        cov_bic1 <- rep(NA, length(cp))
        cov_preds1_list <- vector("list", length(cp))
        
        for (i in seq_along(cp)) {
          df <- data
          df$x1 <- df$time_from_visit
          df$x2 <- pmax(df$x1 - cp[i], 0)
          
          mod <- glm(status ~ x1 + x2 + age_group + type_of_test + test_setting, data = df, family = binomial)
          cov_pars1[i, ] <- coef(mod)
          cov_vcovs1[i, , ] <- vcov(mod)
          cov_bic1[i] <- BIC(mod)
          
          pred_df <- data.frame(
            x1 = time_pts,
            x2 = pmax(time_pts - cp[i], 0),
            age_group = factor(age, levels = levels(data$age_group)),
            type_of_test = factor(test_type, levels = levels(data$type_of_test)),
            test_setting = factor(test_setting, levels = levels(data$test_setting)))
          
          xmat <- model.matrix(~ x1 + x2 + age_group + type_of_test + test_setting, data = pred_df)
          cov_preds1_list[[i]] <- mvrnorm(n_draws, cov_pars1[i, ], cov_vcovs1[i, , ]) %*% t(xmat)
        }
        
        # --- 2-Change-Point Models ---
        cov_pars2_list <- list()
        cov_vcovs2_list <- list()
        cov_bic2_list <- list()
        cov_preds2_list <- list()
        cov_ij_list <- list()
        idx <- 1
        
        for (i in 1:11) {
          for (j in (i + 1):13) {
            df <- data
            df$x1 <- df$time_from_visit
            df$x2 <- pmax(df$x1 - i, 0)
            df$x3 <- pmax(df$x1 - j, 0)
            
            mod <- glm(status ~ x1 + x2 + x3 + age_group + type_of_test + test_setting, data = df, family = binomial)
            cov_pars2 <- coef(mod)
            cov_vcov2 <- vcov(mod)
            cov_bic2 <- BIC(mod)
            
            pred_df <- data.frame(
              x1 = time_pts,
              x2 = pmax(time_pts - i, 0),
              x3 = pmax(time_pts - j, 0),
              age_group = factor(age, levels = levels(data$age_group)),
              type_of_test = factor(test_type, levels = levels(data$type_of_test)),
              test_setting = factor(test_setting, levels = levels(data$test_setting)))
            
            xmat <- model.matrix(~ x1 + x2 + x3 + age_group + type_of_test + test_setting, data = pred_df)
            cov_preds <- mvrnorm(n_draws, cov_pars2, cov_vcov2) %*% t(xmat)
            
            cov_pars2_list[[idx]] <- cov_pars2
            cov_vcovs2_list[[idx]] <- cov_vcov2
            cov_bic2_list[[idx]] <- cov_bic2
            cov_preds2_list[[idx]] <- cov_preds
            cov_ij_list[[idx]] <- c(i, j)
            
            idx <- idx + 1
          }
        }
        
        # --- Combine All Predictions & Weights ---
        cov_all_preds_list <- c(list(cov_preds0), cov_preds1_list, cov_preds2_list)
        cov_all_bics <- c(cov_bic0, cov_bic1, unlist(cov_bic2_list))
        cov_model_weights <- exp((min(cov_all_bics) - cov_all_bics) / 2)
        cov_model_weights <- cov_model_weights / sum(cov_model_weights)
        
        # --- Sample model predictions according to weights ---
        cov_sampled_model_ids <- sample(1:length(cov_all_preds_list), size = 10000, replace = TRUE, prob = cov_model_weights)
        
        # Draw rows from selected models
        cov_merged <- array(NA, dim = c(10000, n_time))
        for (k in 1:10000) {
          cov_model_id <- cov_sampled_model_ids[k]
          cov_row_id <- sample(1:n_draws, 1)
          cov_merged[k, ] <- cov_all_preds_list[[cov_model_id]][cov_row_id, ]
        }
        
        # --- Final Formatting ---
        cov_merged_probs <- exp(cov_merged)
        
        
        # --- Simple 1CP vs 2CP sampling (category-level) ---
        # Average over model predictions with model-specific weights
        cov_predsWt0 <- exp(cov_preds0)
        
        cov_w1 <- exp((min(cov_bic1) - cov_bic1) / 2)
        cov_w1 <- cov_w1 / sum(cov_w1)
        cov_predsWt1 <- matrix(NA, nrow = n_draws, ncol = n_time)
        for (i in 1:n_draws) {
          for (j in 1:n_time) {
            cov_predsWt1[i, j] <- sum(sapply(1:length(cov_preds1_list), function(k) cov_preds1_list[[k]][i, j] * cov_w1[k]))
          }
        }
        cov_predsWt1 <- exp(cov_predsWt1)
        
        cov_w2 <- exp((min(unlist(cov_bic2_list)) - unlist(cov_bic2_list)) / 2)
        cov_w2 <- cov_w2 / sum(cov_w2)
        cov_predsWt2 <- matrix(NA, nrow = n_draws, ncol = n_time)
        for (i in 1:n_draws) {
          for (j in 1:n_time) {
            cov_predsWt2[i, j] <- sum(sapply(1:length(cov_preds2_list), function(k) cov_preds2_list[[k]][i, j] * cov_w2[k]), na.rm = TRUE)
          }
        }
        cov_predsWt2 <- exp(cov_predsWt2) 
        
        # Rescale weights
        cov_sum0 <- exp((min(cov_all_bics) - cov_bic0) / 2)
        cov_sum1 <- sum(cov_w1)
        cov_sum2 <- sum(cov_w2) * length(cov_w1) / length(cov_w2)
        cov_draw_simple <- sample(c(0,1,2), 1000, replace = TRUE, prob = c(cov_sum0, cov_sum1,cov_sum2))
        cov_draw_labels <- c("0CP", "1CP", "2CP")[cov_draw_simple + 1]
        cov_merged_simple <- matrix(NA, nrow = 1000, ncol = n_time)
        cov_merged_simple[which(cov_draw_simple == 0), ] <- cov_predsWt0[which(cov_draw_simple == 0), ]
        cov_merged_simple[which(cov_draw_simple == 1), ] <- cov_predsWt1[which(cov_draw_simple == 1), ]
        cov_merged_simple[which(cov_draw_simple == 2), ] <- cov_predsWt2[which(cov_draw_simple == 2), ]
        
        
        make_summary_df <- function(pred_matrix, method_label) {
          data.frame(
            time = time_pts,
            mean = apply(pred_matrix, 2, mean),
            lower = apply(pred_matrix, 2, q95fn)[1, ],
            upper = apply(pred_matrix, 2, q95fn)[2, ],
            method = method_label,
            age_group = age,
            test_type = test_type,
            test_setting = test_setting
          )}
        
        cov_df_fine <- make_summary_df(cov_merged_simple, "Penalty on 2 CP")
        
        covariate_results <- bind_rows(covariate_results, cov_df_fine)
      }
    }
  }
  return(covariate_results)
}

















#########
### changepoint model for time since symptom onset, WITH covariates
#########
run_changepoint_model_penalty_2cp_sym_onset_covariates <- function(data){
  covariate_results <- data.frame()
  
  age_levels = levels(data$age_group)
  test_type_level = levels(data$type_of_test)
  test_setting_level = levels(data$test_setting)
  
  for(age in age_levels){  
    for(test_type in test_type_level){
      for(test_setting in test_setting_level){
        cp <- 1:13
        n_draws <- 1000
        time_pts <- 0:14
        n_time <- length(time_pts)
        
        # --- 0-Change-Point Model ---
        cov_mod0 <- glm(status ~ time_from_sym + age_group + type_of_test + test_setting, data = data, family = binomial)
        cov_bic0 <- BIC(cov_mod0)
        cov_pars0 <- coef(cov_mod0)
        cov_vcov0 <- vcov(cov_mod0)
        
        cov_xmat0 <- model.matrix(~ time_from_sym + age_group + type_of_test + test_setting, 
                                  data = data.frame(time_from_sym = time_pts,
                                                    age_group = factor(age, levels = levels(data$age_group)),
                                                    type_of_test = factor(test_type, levels = levels(data$type_of_test)),
                                                    test_setting = factor(test_setting, levels = levels(data$test_setting))))
        cov_preds0 <- mvrnorm(n_draws, cov_pars0, cov_vcov0) %*% t(cov_xmat0)
        
        # --- 1-Change-Point Models ---
        cov_pars1 <- array(NA, dim = c(length(cp), 8))
        cov_vcovs1 <- array(NA, dim = c(length(cp), dim(cov_pars1)[2], dim(cov_pars1)[2]))
        cov_bic1 <- rep(NA, length(cp))
        cov_preds1_list <- vector("list", length(cp))
        
        for (i in seq_along(cp)) {
          df <- data
          df$x1 <- df$time_from_sym
          df$x2 <- pmax(df$x1 - cp[i], 0)
          
          mod <- glm(status ~ x1 + x2 + age_group + type_of_test + test_setting, data = df, family = binomial)
          cov_pars1[i, ] <- coef(mod)
          cov_vcovs1[i, , ] <- vcov(mod)
          cov_bic1[i] <- BIC(mod)
          
          pred_df <- data.frame(
            x1 = time_pts,
            x2 = pmax(time_pts - cp[i], 0),
            age_group = factor(age, levels = levels(data$age_group)),
            type_of_test = factor(test_type, levels = levels(data$type_of_test)),
            test_setting = factor(test_setting, levels = levels(data$test_setting)))
          
          xmat <- model.matrix(~ x1 + x2 + age_group + type_of_test + test_setting, data = pred_df)
          cov_preds1_list[[i]] <- mvrnorm(n_draws, cov_pars1[i, ], cov_vcovs1[i, , ]) %*% t(xmat)
        }
        
        # --- 2-Change-Point Models ---
        cov_pars2_list <- list()
        cov_vcovs2_list <- list()
        cov_bic2_list <- list()
        cov_preds2_list <- list()
        cov_ij_list <- list()
        idx <- 1
        
        for (i in 1:11) {
          for (j in (i + 1):13) {
            df <- data
            df$x1 <- df$time_from_sym
            df$x2 <- pmax(df$x1 - i, 0)
            df$x3 <- pmax(df$x1 - j, 0)
            
            mod <- glm(status ~ x1 + x2 + x3 + age_group + type_of_test + test_setting, data = df, family = binomial)
            cov_pars2 <- coef(mod)
            cov_vcov2 <- vcov(mod)
            cov_bic2 <- BIC(mod)
            
            pred_df <- data.frame(
              x1 = time_pts,
              x2 = pmax(time_pts - i, 0),
              x3 = pmax(time_pts - j, 0),
              age_group = factor(age, levels = levels(data$age_group)),
              type_of_test = factor(test_type, levels = levels(data$type_of_test)),
              test_setting = factor(test_setting, levels = levels(data$test_setting)))
            
            xmat <- model.matrix(~ x1 + x2 + x3 + age_group + type_of_test + test_setting, data = pred_df)
            cov_preds <- mvrnorm(n_draws, cov_pars2, cov_vcov2) %*% t(xmat)
            
            cov_pars2_list[[idx]] <- cov_pars2
            cov_vcovs2_list[[idx]] <- cov_vcov2
            cov_bic2_list[[idx]] <- cov_bic2
            cov_preds2_list[[idx]] <- cov_preds
            cov_ij_list[[idx]] <- c(i, j)
            
            idx <- idx + 1
          }
        }
        
        # --- Combine All Predictions & Weights ---
        cov_all_preds_list <- c(list(cov_preds0), cov_preds1_list, cov_preds2_list)
        cov_all_bics <- c(cov_bic0, cov_bic1, unlist(cov_bic2_list))
        cov_model_weights <- exp((min(cov_all_bics) - cov_all_bics) / 2)
        cov_model_weights <- cov_model_weights / sum(cov_model_weights)
        
        # --- Sample model predictions according to weights ---
        cov_sampled_model_ids <- sample(1:length(cov_all_preds_list), size = 10000, replace = TRUE, prob = cov_model_weights)
        
        # Draw rows from selected models
        cov_merged <- array(NA, dim = c(10000, n_time))
        for (k in 1:10000) {
          cov_model_id <- cov_sampled_model_ids[k]
          cov_row_id <- sample(1:n_draws, 1)
          cov_merged[k, ] <- cov_all_preds_list[[cov_model_id]][cov_row_id, ]
        }
        
        # --- Final Formatting ---
        cov_merged_probs <- exp(cov_merged)
        
        
        # --- Simple 1CP vs 2CP sampling (category-level) ---
        # Average over model predictions with model-specific weights
        cov_predsWt0 <- exp(cov_preds0)
        
        cov_w1 <- exp((min(cov_bic1) - cov_bic1) / 2)
        cov_w1 <- cov_w1 / sum(cov_w1)
        cov_predsWt1 <- matrix(NA, nrow = n_draws, ncol = n_time)
        for (i in 1:n_draws) {
          for (j in 1:n_time) {
            cov_predsWt1[i, j] <- sum(sapply(1:length(cov_preds1_list), function(k) cov_preds1_list[[k]][i, j] * cov_w1[k]))
          }
        }
        cov_predsWt1 <- exp(cov_predsWt1)
        
        cov_w2 <- exp((min(unlist(cov_bic2_list)) - unlist(cov_bic2_list)) / 2)
        cov_w2 <- cov_w2 / sum(cov_w2)
        cov_predsWt2 <- matrix(NA, nrow = n_draws, ncol = n_time)
        for (i in 1:n_draws) {
          for (j in 1:n_time) {
            cov_predsWt2[i, j] <- sum(sapply(1:length(cov_preds2_list), function(k) cov_preds2_list[[k]][i, j] * cov_w2[k]), na.rm = TRUE)
          }
        }
        cov_predsWt2 <- exp(cov_predsWt2) 
        
        # Rescale weights
        cov_sum0 <- exp((min(cov_all_bics) - cov_bic0) / 2)
        cov_sum1 <- sum(cov_w1)
        cov_sum2 <- sum(cov_w2) * length(cov_w1) / length(cov_w2)
        cov_draw_simple <- sample(c(0,1,2), 1000, replace = TRUE, prob = c(cov_sum0, cov_sum1,cov_sum2))
        cov_draw_labels <- c("0CP", "1CP", "2CP")[cov_draw_simple + 1]
        cov_merged_simple <- matrix(NA, nrow = 1000, ncol = n_time)
        cov_merged_simple[which(cov_draw_simple == 0), ] <- cov_predsWt0[which(cov_draw_simple == 0), ]
        cov_merged_simple[which(cov_draw_simple == 1), ] <- cov_predsWt1[which(cov_draw_simple == 1), ]
        cov_merged_simple[which(cov_draw_simple == 2), ] <- cov_predsWt2[which(cov_draw_simple == 2), ]
        
        
        make_summary_df <- function(pred_matrix, method_label) {
          data.frame(
            time = time_pts,
            mean = apply(pred_matrix, 2, mean),
            lower = apply(pred_matrix, 2, q95fn)[1, ],
            upper = apply(pred_matrix, 2, q95fn)[2, ],
            method = method_label,
            age_group = age,
            test_type = test_type,
            test_setting = test_setting
          )}
        
        cov_df_fine <- make_summary_df(cov_merged_simple, "Penalty on 2 CP")
        
        covariate_results <- bind_rows(covariate_results, cov_df_fine)
      }
    }
  }
  return(covariate_results)
}











#############
##### bootstrap time from frist ARI model
#############
bootstrap_changepoint_ari <- function(data, chagepoint_function, iterations, observed_positives){
  results_df <- data.frame(iteration = as.integer(),
                           missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
  
  for(i in 1:iterations){
    
    sampled_data <- data[sample(nrow(data), replace=TRUE),]
    
    penalty_summary <- chagepoint_function(sampled_data)
    
    data_summary <- sampled_data %>% group_by(time_from_visit) %>%
      summarize(pos_tests = sum(status == 1),
                num_tests = n()) %>%
      mutate(positivity = pos_tests/num_tests)
    
    summary_with_model_results <- left_join(data_summary, penalty_summary, by = join_by("time_from_visit" == "time"))
    
    day0_stats <- penalty_summary[1,] %>% dplyr::select(mean)
    
    RR <- summary_with_model_results %>% mutate(mean_day0 = day0_stats$mean)
    
    RR2 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                         RR = mean_day0/mean,
                         missed_positives = (RR - 1) * obs_prev * num_tests)
    
    missed_positives <- sum(RR2$missed_positives)
    
    new_test_pos <- (observed_positives + missed_positives) / sum(RR2$num_tests)
    relative_change <- (observed_positives + missed_positives) / observed_positives
    
    results_df <- rbind(results_df, data.frame(integer = i,
                                               missed_positives = missed_positives,
                                               new_test_pos = new_test_pos,
                                               relative_change = relative_change))
    if(i %% 10 == 0){
      print(i)
    }
  }
  return(results_df)
}




#############
##### bootstrap time from symptom model for 2 days (COVID + flu)
#############
bootstrap_changepoint_sym_2day <- function(data, chagepoint_function, iterations, observed_positives){
  results_df <- data.frame(iteration = as.integer(),
                           missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
  
  for(i in 1:iterations){
    
    sampled_data <- data[sample(nrow(data), replace=TRUE),]
    
    penalty_summary <- chagepoint_function(sampled_data)
    
    data_summary <- sampled_data %>% group_by(time_from_sym) %>%
      summarize(pos_tests = sum(status == 1),
                num_tests = n()) %>%
      mutate(positivity = pos_tests/num_tests)
    
    summary_with_model_results <- left_join(data_summary, penalty_summary, by = join_by("time_from_sym" == "time"))
    
    day2_stats <- penalty_summary[3,] %>% dplyr::select(mean)
    
    RR <- summary_with_model_results %>% mutate(mean_day2 = day2_stats$mean)
    
    RR2 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                         RR = mean_day2/mean,
                         missed_positives = (RR - 1) * obs_prev * num_tests)
    
    missed_positives <- sum(RR2$missed_positives)
    
    new_test_pos <- (observed_positives + missed_positives) / sum(RR2$num_tests)
    relative_change <- (observed_positives + missed_positives) / observed_positives
    
    results_df <- rbind(results_df, data.frame(integer = i,
                                               missed_positives = missed_positives,
                                               new_test_pos = new_test_pos,
                                               relative_change = relative_change))
    if(i %% 10 == 0){
      print(i)
    }
  }
  return(results_df)
}


#############
##### bootstrap time from symptom model for 4 days (RSV)
#############
bootstrap_changepoint_sym_4day <- function(data, chagepoint_function, iterations, observed_positives){
  results_df <- data.frame(iteration = as.integer(),
                           missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
  
  for(i in 1:iterations){
    
    sampled_data <- data[sample(nrow(data), replace=TRUE),]
    
    penalty_summary <- chagepoint_function(sampled_data)
    
    data_summary <- sampled_data %>% group_by(time_from_sym) %>%
      summarize(pos_tests = sum(status == 1),
                num_tests = n()) %>%
      mutate(positivity = pos_tests/num_tests)
    
    summary_with_model_results <- left_join(data_summary, penalty_summary, by = join_by("time_from_sym" == "time"))
    
    day4_stats <- penalty_summary[5,] %>% dplyr::select(mean)
    
    RR <- summary_with_model_results %>% mutate(mean_day4 = day4_stats$mean)
    
    RR4 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                         RR = mean_day4/mean,
                         missed_positives = (RR - 1) * obs_prev * num_tests)
    
    missed_positives <- sum(RR4$missed_positives)
    
    new_test_pos <- (observed_positives + missed_positives) / sum(RR4$num_tests)
    relative_change <- (observed_positives + missed_positives) / observed_positives
    
    results_df <- rbind(results_df, data.frame(integer = i,
                                               missed_positives = missed_positives,
                                               new_test_pos = new_test_pos,
                                               relative_change = relative_change))
    if(i %% 10 == 0){
      print(i)
    }
  }
  return(results_df)
}













#############
##### bootstrap time from first ARI covariate model
#############

bootstrap_changepoint_ari_covariate <- function(data, chagepoint_function, iterations, observed_positives){
  results_df <- data.frame(iteration = as.integer(),
                           missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
  
  for(i in 1:iterations){
    sampled_data <- data[sample(nrow(data), replace=TRUE),]
    
    penalty_summary <- chagepoint_function(sampled_data)
 
    data_summary <- sampled_data %>% group_by(time_from_visit, age_group, type_of_test, test_setting) %>%
      summarize(pos_tests = sum(status == 1),
                num_tests = n(), .groups = "drop") %>%
      mutate(positivity = pos_tests/num_tests)
    
    summary_with_model_results <- right_join(data_summary, penalty_summary, by = c(join_by("time_from_visit" == "time", "age_group", "test_setting", "type_of_test" == "test_type"))) %>% mutate(num_tests = ifelse(is.na(num_tests), 0, num_tests), pos_tests = ifelse(is.na(pos_tests), 0, pos_tests), positivity = ifelse(is.na(positivity), 0, positivity))
    
    day0_stats <- penalty_summary %>% filter(time == 0, test_type == "Molecular") %>% group_by(age_group, test_type, test_setting) %>% slice(1) %>% dplyr::select(mean_day0 = mean)
    
    RR <- summary_with_model_results %>% left_join(day0_stats, by = c(join_by("age_group", "test_setting")))
    
    RR2 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                         RR = mean_day0/mean,
                         missed_positives = (RR - 1) * obs_prev * num_tests)
    
    missed_positives <- sum(RR2$missed_positives, na.rm = T)
    
    new_test_pos <- (observed_positives + missed_positives) / sum(RR2$num_tests)
    relative_change <- (observed_positives + missed_positives) / observed_positives
    
    results_df <- rbind(results_df, data.frame(integer = i,
                                               missed_positives = missed_positives,
                                               new_test_pos = new_test_pos,
                                               relative_change = relative_change))
    if(i %% 1 == 0){
      print(i)
    }
  }
  return(results_df)
}











#############
##### bootstrap time from symptom covariate model
#############

bootstrap_changepoint_sym_covariate <- function(data, chagepoint_function, iterations, observed_positives){
  results_df <- data.frame(iteration = as.integer(),
                           missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
  
  for(i in 1:iterations){
    
    sampled_data <- data[sample(nrow(data), replace=TRUE),]
    
    penalty_summary <- chagepoint_function(sampled_data)
    
    data_summary <- sampled_data %>% group_by(time_from_sym, age_group, type_of_test, test_setting) %>%
      summarize(pos_tests = sum(status == 1),
                num_tests = n(), .groups = "drop") %>%
      mutate(positivity = pos_tests/num_tests)
    
    summary_with_model_results <- right_join(data_summary, penalty_summary, by = c(join_by("time_from_sym" == "time", "age_group", "test_setting", "type_of_test" == "test_type"))) %>% mutate(num_tests = ifelse(is.na(num_tests), 0, num_tests), pos_tests = ifelse(is.na(pos_tests), 0, pos_tests), positivity = ifelse(is.na(positivity), 0, positivity))
    
    day2_stats <- penalty_summary %>% filter(time == 2, test_type == "Molecular") %>% group_by(age_group, test_type, test_setting) %>% slice(1) %>% dplyr::select(mean_day2 = mean)
    
    RR <- summary_with_model_results %>% left_join(day2_stats, by = c(join_by("age_group", "test_setting")))
    
    RR2 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                         RR = mean_day2/mean,
                         missed_positives = (RR - 1) * obs_prev * num_tests)
    
    missed_positives <- sum(RR2$missed_positives, na.rm = T)
    
    new_test_pos <- (observed_positives + missed_positives) / sum(RR2$num_tests)
    relative_change <- (observed_positives + missed_positives) / observed_positives
    
    results_df <- rbind(results_df, data.frame(integer = i,
                                               missed_positives = missed_positives,
                                               new_test_pos = new_test_pos,
                                               relative_change = relative_change))
    if(i %% 1 == 0){
      print(i)
    }
  }
  return(results_df)
}

















run_parallel_bootstrap <- function(data, bootstrap_function, changepoint_function, iterations, observed_pos) {
  
  n_cores <- availableCores() - 1
  
  cat(sprintf("Running %d bootstrap iterations\n", iterations))
  tic()  # Start timer
  
  plan(multisession, workers = n_cores)
  
  
  # Wrap in with_progress()
  results <- future_map_dfr(
      1:iterations,
      function(i) {
        result <- bootstrap_function(data, changepoint_function, iteration = 1, observed_pos)
        result
      },
      .progress = T,
      .options = furrr_options(seed = T,
                               packages = c("dplyr", "MASS"),
                               globals = TRUE)
    )
  
  plan(sequential)
  toc()
  return(results)
}





#############
##### point estimate time from frist ARI model
#############
point_changepoint_ari <- function(data, chagepoint_function){
  results_df <- data.frame(missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
    
  penalty_summary <- chagepoint_function(data)
    
  data_summary <- data %>% group_by(time_from_visit) %>%
      summarize(pos_tests = sum(status == 1),
                num_tests = n()) %>%
      mutate(positivity = pos_tests/num_tests)
    
    summary_with_model_results <- left_join(data_summary, penalty_summary, by = join_by("time_from_visit" == "time"))
    
    day0_stats <- penalty_summary[1,] %>% dplyr::select(mean)
    
    RR <- summary_with_model_results %>% mutate(mean_day0 = day0_stats$mean)
    
    RR2 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                         RR = mean_day0/mean,
                         missed_positives = (RR - 1) * obs_prev * num_tests)
    
    missed_positives <- sum(RR2$missed_positives)
    observed_positives <- sum(RR2$pos_tests)
    
    new_test_pos <- (observed_positives + missed_positives) / sum(RR2$num_tests)
    relative_change <- (observed_positives + missed_positives) / observed_positives
    
    results_df <- rbind(results_df, data.frame(missed_positives = missed_positives,
                                               new_test_pos = new_test_pos,
                                               relative_change = relative_change))
    return(results_df)
}



#############
##### point estimate time from covariate first ARI model
#############
point_changepoint_ari_covariate <- function(data, chagepoint_function){
  results_df <- data.frame(iteration = as.integer(),
                           missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
    
    penalty_summary <- chagepoint_function(data)
    
    data_summary <- data %>% group_by(time_from_visit, age_group, type_of_test, test_setting) %>%
      summarize(pos_tests = sum(status == 1),
                num_tests = n(), .groups = "drop") %>%
      mutate(positivity = pos_tests/num_tests)
    
    summary_with_model_results <- right_join(data_summary, penalty_summary, by = c(join_by("time_from_visit" == "time", "age_group", "test_setting", "type_of_test" == "test_type"))) %>% mutate(num_tests = ifelse(is.na(num_tests), 0, num_tests), pos_tests = ifelse(is.na(pos_tests), 0, pos_tests), positivity = ifelse(is.na(positivity), 0, positivity))
    
    day0_stats <- penalty_summary %>% filter(time == 0, test_type == "Molecular") %>% group_by(age_group, test_type, test_setting) %>% slice(1) %>% dplyr::select(mean_day0 = mean)
    
    RR <- summary_with_model_results %>% left_join(day0_stats, by = c(join_by("age_group", "test_setting")))
    
    RR2 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                         RR = mean_day0/mean,
                         missed_positives = (RR - 1) * obs_prev * num_tests)
    
    missed_positives <- sum(RR2$missed_positives, na.rm = T)
    observed_positives <-  sum(RR2$pos_tests)
    
    new_test_pos <- (observed_positives + missed_positives) / sum(RR2$num_tests)
    relative_change <- (observed_positives + missed_positives) / observed_positives
    
    results_df <- rbind(results_df, data.frame(missed_positives = missed_positives,
                                               new_test_pos = new_test_pos,
                                               relative_change = relative_change))

  return(results_df)
}










#############
##### point estimate time from symptom onset model at 2 days (COVID + flu)
#############
point_changepoint_sym_2day <- function(data, chagepoint_function){
  results_df <- data.frame(missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
  
  penalty_summary <- chagepoint_function(data)
  
  data_summary <- data %>% group_by(time_from_sym) %>%
    summarize(pos_tests = sum(status == 1),
              num_tests = n()) %>%
    mutate(positivity = pos_tests/num_tests)
  
  summary_with_model_results <- left_join(data_summary, penalty_summary, by = join_by("time_from_sym" == "time"))
  
  day2_stats <- penalty_summary[3,] %>% dplyr::select(mean)
  
  RR <- summary_with_model_results %>% mutate(mean_day2 = day2_stats$mean)
  
  RR2 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                       RR = mean_day2/mean,
                       missed_positives = (RR - 1) * obs_prev * num_tests)
  
  missed_positives <- sum(RR2$missed_positives)
  observed_positives <- sum(RR2$pos_tests)
  
  new_test_pos <- (observed_positives + missed_positives) / sum(RR2$num_tests)
  relative_change <- (observed_positives + missed_positives) / observed_positives
  
  results_df <- rbind(results_df, data.frame(missed_positives = missed_positives,
                                             new_test_pos = new_test_pos,
                                             relative_change = relative_change))
  return(results_df)
}



#############
##### point estimate time from symptom onset model at 4 days (RSV)
#############
point_changepoint_sym_4day <- function(data, chagepoint_function){
  results_df <- data.frame(missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
  
  penalty_summary <- chagepoint_function(data)
  
  data_summary <- data %>% group_by(time_from_sym) %>%
    summarize(pos_tests = sum(status == 1),
              num_tests = n()) %>%
    mutate(positivity = pos_tests/num_tests)
  
  summary_with_model_results <- left_join(data_summary, penalty_summary, by = join_by("time_from_sym" == "time"))
  
  day4_stats <- penalty_summary[5,] %>% dplyr::select(mean)
  
  RR <- summary_with_model_results %>% mutate(mean_day4 = day4_stats$mean)
  
  RR4 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                       RR = mean_day4/mean,
                       missed_positives = (RR - 1) * obs_prev * num_tests)
  
  missed_positives <- sum(RR4$missed_positives)
  observed_positives <- sum(RR4$pos_tests)
  
  new_test_pos <- (observed_positives + missed_positives) / sum(RR4$num_tests)
  relative_change <- (observed_positives + missed_positives) / observed_positives
  
  results_df <- rbind(results_df, data.frame(missed_positives = missed_positives,
                                             new_test_pos = new_test_pos,
                                             relative_change = relative_change))
  return(results_df)
}



#############
##### point estimate time from symptom covariate model at 2 days (COVID + flu)
#############
point_changepoint_sym_covariate_2day <- function(data, chagepoint_function){
  results_df <- data.frame(missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
  penalty_summary <- chagepoint_function(data)
  
  data_summary <- data %>% group_by(time_from_sym, age_group, type_of_test, test_setting) %>%
    summarize(pos_tests = sum(status == 1),
              num_tests = n(), .groups = "drop") %>%
    mutate(positivity = pos_tests/num_tests)
  
  summary_with_model_results <- right_join(data_summary, penalty_summary, by = c(join_by("time_from_sym" == "time", "age_group", "test_setting", "type_of_test" == "test_type"))) %>% mutate(num_tests = ifelse(is.na(num_tests), 0, num_tests), pos_tests = ifelse(is.na(pos_tests), 0, pos_tests), positivity = ifelse(is.na(positivity), 0, positivity))
  
  day2_stats <- penalty_summary %>% filter(time == 2, test_type == "Molecular") %>% group_by(age_group, test_type, test_setting) %>% slice(1) %>% dplyr::select(mean_day2 = mean)
  
  RR <- summary_with_model_results %>% left_join(day2_stats, by = c(join_by("age_group", "test_setting")))
  
  RR2 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                       RR = mean_day2/mean,
                       missed_positives = (RR - 1) * obs_prev * num_tests)
  
  missed_positives <- sum(RR2$missed_positives, na.rm = T)
  observed_positives <- sum(RR2$pos_tests)
  
  new_test_pos <- (observed_positives + missed_positives) / sum(RR2$num_tests)
  relative_change <- (observed_positives + missed_positives) / observed_positives
  
  results_df <- rbind(results_df, data.frame(missed_positives = missed_positives,
                                             new_test_pos = new_test_pos,
                                             relative_change = relative_change))
  
  return(results_df)
}





#############
##### point estimate time from symptom covariate model at 4 days (RSV)
#############
point_changepoint_sym_covariate_4day <- function(data, chagepoint_function){
  results_df <- data.frame(missed_positives = as.integer(),
                           new_test_pos = as.integer(),
                           relative_change = as.integer())
  penalty_summary <- chagepoint_function(data)
  
  data_summary <- data %>% group_by(time_from_sym, age_group, type_of_test, test_setting) %>%
    summarize(pos_tests = sum(status == 1),
              num_tests = n(), .groups = "drop") %>%
    mutate(positivity = pos_tests/num_tests)
  
  summary_with_model_results <- right_join(data_summary, penalty_summary, by = c(join_by("time_from_sym" == "time", "age_group", "test_setting", "type_of_test" == "test_type"))) %>% mutate(num_tests = ifelse(is.na(num_tests), 0, num_tests), pos_tests = ifelse(is.na(pos_tests), 0, pos_tests), positivity = ifelse(is.na(positivity), 0, positivity))
  
  day4_stats <- penalty_summary %>% filter(time == 4, test_type == "Molecular") %>% group_by(age_group, test_type, test_setting) %>% slice(1) %>% dplyr::select(mean_day4 = mean)
  
  RR <- summary_with_model_results %>% left_join(day4_stats, by = c(join_by("age_group", "test_setting")))
  
  RR4 <- RR %>% mutate(obs_prev = pos_tests / num_tests,
                       RR = mean_day4/mean,
                       missed_positives = (RR - 1) * obs_prev * num_tests)
  
  missed_positives <- sum(RR4$missed_positives, na.rm = T)
  observed_positives <- sum(RR4$pos_tests)
  
  new_test_pos <- (observed_positives + missed_positives) / sum(RR4$num_tests)
  relative_change <- (observed_positives + missed_positives) / observed_positives
  
  results_df <- rbind(results_df, data.frame(missed_positives = missed_positives,
                                             new_test_pos = new_test_pos,
                                             relative_change = relative_change))
  
  return(results_df)
}













##############
###### function for running chagepoint model on one covaraite for graphing SYM
##############

run_changepoint_model_penalty_2cp_sym_onset_one_covariate_graphing <- function(data, variable){
  covariate_results <- data.frame()
  
  covariate_levels = levels(data[[variable]])
  
  for(covariate in covariate_levels){  
        cp <- 1:13
        n_draws <- 1000
        time_pts <- 0:14
        n_time <- length(time_pts)
        
        # --- 0-Change-Point Model ---
        f0 <- as.formula(paste("status ~ time_from_sym +", variable))
        cov_mod0 <- glm(f0, data = data, family = binomial)
        cov_bic0 <- BIC(cov_mod0)
        cov_pars0 <- coef(cov_mod0)
        cov_vcov0 <- vcov(cov_mod0)
        
        cov_xmat0 <- model.matrix(as.formula(paste("~ time_from_sym +", variable)), 
                                  data = data.frame(time_from_sym = time_pts,
                                                    paste(variable) = factor(covariate, levels = levels(data[[variable]]))))
        cov_preds0 <- mvrnorm(n_draws, cov_pars0, cov_vcov0) %*% t(cov_xmat0)
        
        # --- 1-Change-Point Models ---
        cov_pars1 <- array(NA, dim = c(length(cp), 3 + nlevels(data[[variable]]) - 1))
        cov_vcovs1 <- array(NA, dim = c(length(cp), dim(cov_pars1)[2], dim(cov_pars1)[2]))
        cov_bic1 <- rep(NA, length(cp))
        cov_preds1_list <- vector("list", length(cp))
        
        for (i in seq_along(cp)) {
          df <- data
          df$x1 <- df$time_from_sym
          df$x2 <- pmax(df$x1 - cp[i], 0)
          
          f1 <- as.formula(paste("status ~ x1 + x2 +", variable))
          mod <- glm(f1, data = df, family = binomial)
          cov_pars1[i, ] <- coef(mod)
          cov_vcovs1[i, , ] <- vcov(mod)
          cov_bic1[i] <- BIC(mod)
          
          pred_df <- data.frame(
            x1 = time_pts,
            x2 = pmax(time_pts - cp[i], 0),
            paste(variable) = factor(covariate, levels = levels(data[[variable]])))
          
          xmat <- model.matrix(as.formula(paste("~ x1 + x2 +", variable)), data = pred_df)
          cov_preds1_list[[i]] <- mvrnorm(n_draws, cov_pars1[i, ], cov_vcovs1[i, , ]) %*% t(xmat)
        }
        
        # --- 2-Change-Point Models ---
        cov_pars2_list <- list()
        cov_vcovs2_list <- list()
        cov_bic2_list <- list()
        cov_preds2_list <- list()
        cov_ij_list <- list()
        idx <- 1
        
        for (i in 1:11) {
          for (j in (i + 1):13) {
            df <- data
            df$x1 <- df$time_from_sym
            df$x2 <- pmax(df$x1 - i, 0)
            df$x3 <- pmax(df$x1 - j, 0)
            
            f2 <- as.formula(paste("status ~ x1 + x2 + x3 +", variable))
            mod <- glm(f2, data = df, family = binomial)
            cov_pars2 <- coef(mod)
            cov_vcov2 <- vcov(mod)
            cov_bic2 <- BIC(mod)
            
            pred_df <- data.frame(
              x1 = time_pts,
              x2 = pmax(time_pts - i, 0),
              x3 = pmax(time_pts - j, 0),
              paste(variable) = factor(covariate, levels = levels(data[[variable]])))
            
            xmat <- model.matrix(as.formula(paste("~ x1 + x2 + x3 +", variable)), data = pred_df)
            cov_preds <- mvrnorm(n_draws, cov_pars2, cov_vcov2) %*% t(xmat)
            
            cov_pars2_list[[idx]] <- cov_pars2
            cov_vcovs2_list[[idx]] <- cov_vcov2
            cov_bic2_list[[idx]] <- cov_bic2
            cov_preds2_list[[idx]] <- cov_preds
            cov_ij_list[[idx]] <- c(i, j)
            
            idx <- idx + 1
          }
        }
        
        # --- Combine All Predictions & Weights ---
        cov_all_preds_list <- c(list(cov_preds0), cov_preds1_list, cov_preds2_list)
        cov_all_bics <- c(cov_bic0, cov_bic1, unlist(cov_bic2_list))
        cov_model_weights <- exp((min(cov_all_bics) - cov_all_bics) / 2)
        cov_model_weights <- cov_model_weights / sum(cov_model_weights)
        
        # --- Sample model predictions according to weights ---
        cov_sampled_model_ids <- sample(1:length(cov_all_preds_list), size = 10000, replace = TRUE, prob = cov_model_weights)
        
        # Draw rows from selected models
        cov_merged <- array(NA, dim = c(10000, n_time))
        for (k in 1:10000) {
          cov_model_id <- cov_sampled_model_ids[k]
          cov_row_id <- sample(1:n_draws, 1)
          cov_merged[k, ] <- cov_all_preds_list[[cov_model_id]][cov_row_id, ]
        }
        
        # --- Final Formatting ---
        cov_merged_probs <- exp(cov_merged)
        
        
        # --- Simple 1CP vs 2CP sampling (category-level) ---
        # Average over model predictions with model-specific weights
        cov_predsWt0 <- exp(cov_preds0)
        
        cov_w1 <- exp((min(cov_bic1) - cov_bic1) / 2)
        cov_w1 <- cov_w1 / sum(cov_w1)
        cov_predsWt1 <- matrix(NA, nrow = n_draws, ncol = n_time)
        for (i in 1:n_draws) {
          for (j in 1:n_time) {
            cov_predsWt1[i, j] <- sum(sapply(1:length(cov_preds1_list), function(k) cov_preds1_list[[k]][i, j] * cov_w1[k]))
          }
        }
        cov_predsWt1 <- exp(cov_predsWt1)
        
        cov_w2 <- exp((min(unlist(cov_bic2_list)) - unlist(cov_bic2_list)) / 2)
        cov_w2 <- cov_w2 / sum(cov_w2)
        cov_predsWt2 <- matrix(NA, nrow = n_draws, ncol = n_time)
        for (i in 1:n_draws) {
          for (j in 1:n_time) {
            cov_predsWt2[i, j] <- sum(sapply(1:length(cov_preds2_list), function(k) cov_preds2_list[[k]][i, j] * cov_w2[k]), na.rm = TRUE)
          }
        }
        cov_predsWt2 <- exp(cov_predsWt2) 
        
        # Rescale weights
        cov_sum0 <- exp((min(cov_all_bics) - cov_bic0) / 2)
        cov_sum1 <- sum(cov_w1)
        cov_sum2 <- sum(cov_w2) * length(cov_w1) / length(cov_w2)
        cov_draw_simple <- sample(c(0,1,2), 1000, replace = TRUE, prob = c(cov_sum0, cov_sum1,cov_sum2))
        cov_draw_labels <- c("0CP", "1CP", "2CP")[cov_draw_simple + 1]
        cov_merged_simple <- matrix(NA, nrow = 1000, ncol = n_time)
        cov_merged_simple[which(cov_draw_simple == 0), ] <- cov_predsWt0[which(cov_draw_simple == 0), ]
        cov_merged_simple[which(cov_draw_simple == 1), ] <- cov_predsWt1[which(cov_draw_simple == 1), ]
        cov_merged_simple[which(cov_draw_simple == 2), ] <- cov_predsWt2[which(cov_draw_simple == 2), ]
        
        
        make_summary_df <- function(pred_matrix, method_label) {
          data.frame(
            time = time_pts,
            mean = apply(pred_matrix, 2, mean),
            lower = apply(pred_matrix, 2, q95fn)[1, ],
            upper = apply(pred_matrix, 2, q95fn)[2, ],
            method = method_label,
            paste(variable) = covariate
          )}
        
        cov_df_fine <- make_summary_df(cov_merged_simple, "Penalty on 2 CP")
        
        covariate_results <- bind_rows(covariate_results, cov_df_fine)
      }
  return(covariate_results)
}






##############
###### function for running chagepoint model on one covaraite for graphing ARI
##############

run_changepoint_model_penalty_2cp_ARI_one_covariate_graphing <- function(data, variable){
  covariate_results <- data.frame()
  
  covariate_levels = levels(data[[variable]])
  
  for(covariate in covariate_levels){  
    cp <- 1:13
    n_draws <- 1000
    time_pts <- 0:14
    n_time <- length(time_pts)
    
    # --- 0-Change-Point Model ---
    f0 <- as.formula(paste("status ~ time_from_visit +", variable))
    cov_mod0 <- glm(f0, data = data, family = binomial)
    cov_bic0 <- BIC(cov_mod0)
    cov_pars0 <- coef(cov_mod0)
    cov_vcov0 <- vcov(cov_mod0)
    
    cov_xmat0 <- model.matrix(as.formula(paste("~ time_from_visit +", variable)), 
                              data = data.frame(time_from_visit = time_pts,
                                                paste(variable) = factor(covariate, levels = levels(data[[variable]]))))
    cov_preds0 <- mvrnorm(n_draws, cov_pars0, cov_vcov0) %*% t(cov_xmat0)
    
    # --- 1-Change-Point Models ---
    cov_pars1 <- array(NA, dim = c(length(cp), 3 + nlevels(data[[variable]]) - 1))
    cov_vcovs1 <- array(NA, dim = c(length(cp), dim(cov_pars1)[2], dim(cov_pars1)[2]))
    cov_bic1 <- rep(NA, length(cp))
    cov_preds1_list <- vector("list", length(cp))
    
    for (i in seq_along(cp)) {
      df <- data
      df$x1 <- df$time_from_visit
      df$x2 <- pmax(df$x1 - cp[i], 0)
      
      f1 <- as.formula(paste("status ~ x1 + x2 +", variable))
      mod <- glm(f1, data = df, family = binomial)
      cov_pars1[i, ] <- coef(mod)
      cov_vcovs1[i, , ] <- vcov(mod)
      cov_bic1[i] <- BIC(mod)
      
      pred_df <- data.frame(
        x1 = time_pts,
        x2 = pmax(time_pts - cp[i], 0),
        paste(variable) = factor(covariate, levels = levels(data[[variable]])))
      
      xmat <- model.matrix(as.formula(paste("~ x1 + x2 +", variable)), data = pred_df)
      cov_preds1_list[[i]] <- mvrnorm(n_draws, cov_pars1[i, ], cov_vcovs1[i, , ]) %*% t(xmat)
    }
    
    # --- 2-Change-Point Models ---
    cov_pars2_list <- list()
    cov_vcovs2_list <- list()
    cov_bic2_list <- list()
    cov_preds2_list <- list()
    cov_ij_list <- list()
    idx <- 1
    
    for (i in 1:11) {
      for (j in (i + 1):13) {
        df <- data
        df$x1 <- df$time_from_visit
        df$x2 <- pmax(df$x1 - i, 0)
        df$x3 <- pmax(df$x1 - j, 0)
        
        f2 <- as.formula(paste("status ~ x1 + x2 + x3 +", variable))
        mod <- glm(f2, data = df, family = binomial)
        cov_pars2 <- coef(mod)
        cov_vcov2 <- vcov(mod)
        cov_bic2 <- BIC(mod)
        
        pred_df <- data.frame(
          x1 = time_pts,
          x2 = pmax(time_pts - i, 0),
          x3 = pmax(time_pts - j, 0),
          paste(variable) = factor(covariate, levels = levels(data[[variable]])))
        
        xmat <- model.matrix(as.formula(paste("~ x1 + x2 + x3 +", variable)), data = pred_df)
        cov_preds <- mvrnorm(n_draws, cov_pars2, cov_vcov2) %*% t(xmat)
        
        cov_pars2_list[[idx]] <- cov_pars2
        cov_vcovs2_list[[idx]] <- cov_vcov2
        cov_bic2_list[[idx]] <- cov_bic2
        cov_preds2_list[[idx]] <- cov_preds
        cov_ij_list[[idx]] <- c(i, j)
        
        idx <- idx + 1
      }
    }
    
    # --- Combine All Predictions & Weights ---
    cov_all_preds_list <- c(list(cov_preds0), cov_preds1_list, cov_preds2_list)
    cov_all_bics <- c(cov_bic0, cov_bic1, unlist(cov_bic2_list))
    cov_model_weights <- exp((min(cov_all_bics) - cov_all_bics) / 2)
    cov_model_weights <- cov_model_weights / sum(cov_model_weights)
    
    # --- Sample model predictions according to weights ---
    cov_sampled_model_ids <- sample(1:length(cov_all_preds_list), size = 10000, replace = TRUE, prob = cov_model_weights)
    
    # Draw rows from selected models
    cov_merged <- array(NA, dim = c(10000, n_time))
    for (k in 1:10000) {
      cov_model_id <- cov_sampled_model_ids[k]
      cov_row_id <- sample(1:n_draws, 1)
      cov_merged[k, ] <- cov_all_preds_list[[cov_model_id]][cov_row_id, ]
    }
    
    # --- Final Formatting ---
    cov_merged_probs <- exp(cov_merged)
    
    
    # --- Simple 1CP vs 2CP sampling (category-level) ---
    # Average over model predictions with model-specific weights
    cov_predsWt0 <- exp(cov_preds0)
    
    cov_w1 <- exp((min(cov_bic1) - cov_bic1) / 2)
    cov_w1 <- cov_w1 / sum(cov_w1)
    cov_predsWt1 <- matrix(NA, nrow = n_draws, ncol = n_time)
    for (i in 1:n_draws) {
      for (j in 1:n_time) {
        cov_predsWt1[i, j] <- sum(sapply(1:length(cov_preds1_list), function(k) cov_preds1_list[[k]][i, j] * cov_w1[k]))
      }
    }
    cov_predsWt1 <- exp(cov_predsWt1)
    
    cov_w2 <- exp((min(unlist(cov_bic2_list)) - unlist(cov_bic2_list)) / 2)
    cov_w2 <- cov_w2 / sum(cov_w2)
    cov_predsWt2 <- matrix(NA, nrow = n_draws, ncol = n_time)
    for (i in 1:n_draws) {
      for (j in 1:n_time) {
        cov_predsWt2[i, j] <- sum(sapply(1:length(cov_preds2_list), function(k) cov_preds2_list[[k]][i, j] * cov_w2[k]), na.rm = TRUE)
      }
    }
    cov_predsWt2 <- exp(cov_predsWt2) 
    
    # Rescale weights
    cov_sum0 <- exp((min(cov_all_bics) - cov_bic0) / 2)
    cov_sum1 <- sum(cov_w1)
    cov_sum2 <- sum(cov_w2) * length(cov_w1) / length(cov_w2)
    cov_draw_simple <- sample(c(0,1,2), 1000, replace = TRUE, prob = c(cov_sum0, cov_sum1,cov_sum2))
    cov_draw_labels <- c("0CP", "1CP", "2CP")[cov_draw_simple + 1]
    cov_merged_simple <- matrix(NA, nrow = 1000, ncol = n_time)
    cov_merged_simple[which(cov_draw_simple == 0), ] <- cov_predsWt0[which(cov_draw_simple == 0), ]
    cov_merged_simple[which(cov_draw_simple == 1), ] <- cov_predsWt1[which(cov_draw_simple == 1), ]
    cov_merged_simple[which(cov_draw_simple == 2), ] <- cov_predsWt2[which(cov_draw_simple == 2), ]
    
    
    make_summary_df <- function(pred_matrix, method_label) {
      data.frame(
        time = time_pts,
        mean = apply(pred_matrix, 2, mean),
        lower = apply(pred_matrix, 2, q95fn)[1, ],
        upper = apply(pred_matrix, 2, q95fn)[2, ],
        method = method_label,
        paste(variable) = covariate
      )}
    
    cov_df_fine <- make_summary_df(cov_merged_simple, "Penalty on 2 CP")
    
    covariate_results <- bind_rows(covariate_results, cov_df_fine)
  }
  return(covariate_results)
}


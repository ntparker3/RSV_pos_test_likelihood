################
################
#########COVID-19
################
################
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)


##### create big dataset

###read in the dataset
ari.combined <- read.csv("~/Documents/Cal/Lewnard/RespTime/General/ari_updated_symp.csv")

########
###make first wide dataset with anyone who had a test for COVID - negative or positive RSV result
any.COVID.test <- ari.combined %>% group_by(studyid) %>%
  filter(any(str_detect(COVID, 'POSITIVE')) |
           any(str_detect(COVID, 'NEGATIVE')))

#Clean the COVID test datset - add an event variable that combines lab, ventilation, with setting variable. 

clean.any.COVID.test <- any.COVID.test %>% mutate(event = ifelse(event_type == "Lab", "LAB", 
                                                             ifelse(event_type == "Ventilation", "VENTILATION",
                                                                    ifelse(event_type == "Death", "DEATH", setting))))

clean.any.COVID.test <- clean.any.COVID.test %>% mutate(event = ifelse(event == "URGENT CARE", "URGENTCARE", event))

#take only the useful variables
colnames(clean.any.COVID.test)
any.COVID.test.clean <- clean.any.COVID.test[, c(1:6, 24, 45:48, 41, 36, 42, 38, 39, 28, 26, 37)]

#remove any exact duplicates
any.COVID.test.unique <- any.COVID.test.clean[!duplicated(any.COVID.test.clean), ]



############
######## for first ARI event
############ 

### get dataframe of every test and its first ARI event associated with it
### group into event ids where subsequent encounters need to be 30 or more days apart to count as seperate event ids
COVID_df_tests <- any.COVID.test.unique %>%
  arrange(studyid, event_days) %>%
  group_by(studyid) %>%
  # define disease event groups
  mutate(event_id = cumsum(c(0, diff(event_days) > 30))) %>%
  group_by(studyid, event_id) %>%
  # first visit in each event
  mutate(first_visit = min(event_days[event != "LAB"])) %>%
  ungroup() %>%
  # keep only tests
  filter(event == "LAB" & COVID != "") %>%
  mutate(time_from_visit = event_days - first_visit) %>%
  dplyr::select(studyid, event, event_days, event_id, test_date = event_days, COVID, first_visit, time_from_visit) %>%
  mutate(status = ifelse(COVID == "POSITIVE", 1, 0)) %>% 
  mutate(status = ifelse(is.na(status), 0, status))

table(COVID_df_tests$time_from_visit)

nrow(COVID_df_tests)
n_distinct(COVID_df_tests$studyid)


table(COVID_df_tests$status, useNA = "ifany")

### make clean version with a status variable for if test was positive. Filter to only ones within 14 days of first ARI visit
COVID_test_status_pos <- COVID_df_tests %>%
  filter(!is.infinite(first_visit)) %>%
  filter(time_from_visit >= 0 & time_from_visit <= 14)


COVID.actual.hist <- COVID_test_status_pos %>% group_by(time_from_visit) %>% summarize(n = n(), percent_pos = sum(status == 1)/sum(status == 0), N = n())

ggplot(COVID.actual.hist, aes(x = time_from_visit, y = percent_pos)) +
  geom_bar(stat = "identity") +
  geom_text(
    aes(label = n),                # put counts as labels
    vjust = -0.5                   # move slightly above the bar
  ) +
  xlim(-0.8, 15) +
  ylim(0, 0.25) + labs(x = "Days from first visit", y = "Percent positive")


################
#######run the changepoint model
################

run_changepoint_model_penalty_2cp <- function(data){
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
  
  return(merged_simple) 
}



COVID_2cp_penalty_draws <- run_changepoint_model_penalty_2cp(COVID_test_status_pos)

COVID_2cp_penalty_summary <- make_summary_df(COVID_2cp_penalty_draws, "Penalty on 2CP")


# --- Plot both ---
ggplot(COVID_2cp_penalty_summary, aes(x = time, y = mean)) +
  geom_line() +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.2) +
  ylim(0, 0.25) +
  scale_x_continuous(limits = c(0, 14), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 
                                                   9, 10, 11, 12, 13, 14)) +
  labs(
    title = "Model-averaged predictions (0, 1, 2 CP)",
    x = "Days from first ARI visit", y = "Predicted likelihood of positive test"
  ) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank())



###############
###### getting RR/positivity if everyone got tested at Day 0
###############


###################
###################
############ RR of time from first ARI diagnosis
###################
###################

library(purrr)

### merge summary with pos and num tests
### get summary of tests and positives
COVID_test_status_summary <- COVID_test_status_pos %>% group_by(time_from_visit) %>%
  summarize(pos_tests = sum(status == 1),
            num_tests = n()) %>%
  mutate(positivity = pos_tests/num_tests)

COVID_test_status_summary_with_model_results <- left_join(COVID_test_status_summary, COVID_2cp_penalty_summary, by = join_by("time_from_visit" == "time"))

### take only day 0 stats
COVID_day0_stats <- COVID_2cp_penalty_summary[1,] %>% select(mean, lower, upper)

COVID_RR_CI <- COVID_test_status_summary_with_model_results %>% mutate(mean_day0 = COVID_day0_stats$mean,
                                                                   lower_day0 = COVID_day0_stats$lower,
                                                                   upper_day0 = COVID_day0_stats$upper)


# Function to compute RR, CI, and draws for one row
calc_rr_draws <- function(p1, l1, u1, p2, l2, u2, n_draws = 1000) {
  # skip invalid rows
  if (any(is.na(c(p1, l1, u1, p2, l2, u2))) || p1 <= 0 || p2 <= 0) {
    return(list(RR = NA, LCI = NA, UCI = NA, draws = NA))
  }
  
  # Point estimate
  RR <- p2 / p1
  logRR <- log(RR)
  
  # Approximate SEs (delta method)
  se1 <- ((u1 - l1) / (2 * 1.96)) / p1
  se2 <- ((u2 - l2) / (2 * 1.96)) / p2
  se_logRR <- sqrt(se1^2 + se2^2)
  
  # 95% CI
  logRR_CI <- logRR + c(-1.96, 1.96) * se_logRR
  RR_CI <- exp(logRR_CI)
  
  # Simulation draws
  RR_draws <- exp(rnorm(n_draws, mean = logRR, sd = se_logRR))
  
  list(RR = RR,
       LCI = RR_CI[1],
       UCI = RR_CI[2],
       log_se = se_logRR)
}

# Apply function rowwise
COVID_RR_CI2 <- COVID_RR_CI %>%
  rowwise() %>%
  mutate(results = list(calc_rr_draws(mean, lower, upper, mean_day0, lower_day0, upper_day0))) %>%
  mutate(RR = results$RR,
         LCI = results$LCI,
         UCI = results$UCI,
         log_se = results$log_se) %>%
  select(-results) %>%
  ungroup()

COVID_RR_CI2$LCI[1] <- 1
COVID_RR_CI2$UCI[1] <- 1


COVID_missed_positive_draws <- array(NA, dim = c(10000, 1))
for(i in 1:10000){
  instance <- COVID_RR_CI2 
  instance <- instance %>% rowwise() %>% mutate(obs_prev = rbeta(1, pos_tests, num_tests - pos_tests),
                                                RR_draw = exp(rnorm(1, log(RR), log_se)),
                                                missed_positives = (RR_draw - 1) * obs_prev * num_tests)
  
  missed_positives <- sum(instance$missed_positives)
  COVID_missed_positive_draws[i, ] <- missed_positives
}



quantile(COVID_missed_positive_draws, 0.025)
quantile(COVID_missed_positive_draws, 0.975)
mean(COVID_missed_positive_draws)

nrow(COVID_test_status_pos)
sum(COVID_RR_CI2$num_tests)
sum(COVID_RR_CI2$pos_tests)


(36305+1612.618)/36305
(36305+1074.469)/36305
(36305+2161.367)/36305

36305/226391
(36305+1612.618)/226391
(36305+1074.469)/226391
(36305+2161.367)/226391





COVID.actual.hist <- COVID_test_status_pos %>% group_by(time_from_visit) %>% summarize(n = n(), percent_pos = sum(status == 1)/sum(status == 0), N = n(), prop_of_day_0 = n / 172737)

ggplot(COVID.actual.hist, aes(x = time_from_visit, y = percent_pos)) +
  geom_bar(stat = "identity") +
  geom_text(
    aes(label = n),                # put counts as labels
    vjust = -0.5                   # move slightly above the bar
  ) +
  xlim(-0.8, 15) +
  ylim(0, 0.25) + labs(x = "Days from first visit", y = "Percent positive")

COVID_graph_df <- merge(COVID_2cp_penalty_summary, COVID.actual.hist,
                           by.x = "time", by.y = "time_from_visit")

ggplot(COVID_graph_df) +
  geom_bar(aes(x = time, y = percent_pos), stat = "identity", alpha = 0.5, 
           color = "white", fill = "gray70") +
  geom_text(
    aes(x = time, y = percent_pos, label = n),           
    vjust = -0.5) +
  geom_line(aes(x = time, y = mean), color = "blue", linewidth = 1) +
  geom_ribbon(aes(x = time, ymin = lower, ymax = upper), fill = "blue", alpha = 0.25) +
  ylim(0, 0.30) +
  scale_x_continuous(limits = c(-0.5, 14.5), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 
                                                      9, 10, 11, 12, 13, 14)) +
  labs(
    title = "Model-averaged predictions (0, 1, 2 CP)",
    x = "Days from first ARI visit", y = "Predicted likelihood of positive test"
  ) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank())




###############
###############
######## time from symptom onset
###############
###############


#### create time from symptom onset to test data and add coviarates
COVID.time_from_test <- any.COVID.test.clean %>% mutate(COVID_test_time = ifelse(!is.na(COVID), event_days, NA)) %>% mutate(status = ifelse(COVID == "POSITIVE", 1, 0)) %>% mutate(status = ifelse(is.na(status), 0, status))

#make sure event variable is in the correct order, so Lab is last
COVID.time_from_test$event = factor(COVID.time_from_test$event, levels = c("DEATH", "VENTILATION", "INPATIENT", "EMERGENCY",  "URGENTCARE", "OUTPATIENT", "VIRTUAL", "LAB"))
COVID.time_from_test <- COVID.time_from_test %>% group_by(studyid) %>% arrange(event_days, event, .by_group = T)

#create an indicatorish variable called inpatient.until which lists the time until someone is an inpatient (for each inpatient event, add the length of stay to see when they are in the hospital until)
COVID.inpatient.coverage <- COVID.time_from_test %>% mutate(inpatient.until = ifelse(event == "INPATIENT", los + event_days, NA)) %>% group_by(studyid) %>% fill(inpatient.until, .direction = "down")

#make a categorical variable that describes whether a test was in a hospital or outside a hospital
COVID.sym.test.setting <- COVID.inpatient.coverage %>% mutate(test_setting = ifelse(COVID_test_time <= inpatient.until, "Hospital", "Non Hospital")) %>% mutate(test_setting = ifelse(is.na(inpatient.until) & !is.na(COVID_test_time), "Non Hospital", test_setting))
COVID.sym.test.setting$test_setting = factor(COVID.sym.test.setting$test_setting)

#filter the dataset so that only observtions of tests are included
COVID.sym.test.setting.only.test <- COVID.sym.test.setting %>% filter((COVID %in% c("POSITIVE", "NEGATIVE")))

COVID_covariate_dat <- COVID.sym.test.setting.only.test %>% mutate(time_from_sym = sym_onset_days_event * -1) %>% mutate(time_from_sym_clean = time_from_sym) %>% filter(!is.na(time_from_sym_clean))

COVID_covariate_dat$age_group <- cut(COVID_covariate_dat$age, c(0, 1, 4, 64, Inf), 
                                   c("0-1", "2-4", "5-64", "65+"), include.lowest = T)
table(COVID_covariate_dat$age, COVID_covariate_dat$age_group)
COVID_covariate_dat$age_group <- factor(COVID_covariate_dat$age_group)


COVID_covariate_dat <- COVID_covariate_dat %>% mutate(type_of_test = ifelse(PROCDESC %in% c("INFLUENZA A, INFLUENZA B AND RSV, MULTIPLEX PCR", "RESPIRATORY PATHOGEN PANEL W COVID-19, MULTIPLEX NAA"), "Molecular", "Antigen/Non-Molecular"), NA)
table(COVID_covariate_dat$type_of_test, useNA = "ifany")
COVID_covariate_dat$type_of_test <- factor(COVID_covariate_dat$type_of_test)

COVID_covariate_dat$test_setting <- factor(COVID_covariate_dat$test_setting)



################
#######run the changepoint model
################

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
  
  return(merged_simple) 
}



COVID_2cp_penalty_draws_sym_onset <- run_changepoint_model_penalty_2cp_sym_onset(COVID_covariate_dat)

COVID_2cp_penalty_summary_sym_onset <- make_summary_df(COVID_2cp_penalty_draws_sym_onset, "Penalty on 2CP")


# plot
ggplot(COVID_2cp_penalty_summary_sym_onset, aes(x = time, y = mean)) +
  geom_line() +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.2) +
  ylim(0, 0.30) +
  scale_x_continuous(limits = c(0, 14), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 
                                                   9, 10, 11, 12, 13, 14)) +
  labs(
    title = "Model-averaged predictions (0, 1, 2 CP)",
    x = "Days from symptom onset", y = "Predicted likelihood of positive test"
  ) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank())



###############
###### getting RR/positivity if everyone got tested at Day 2 of symptoms
###############


###################
###################
############ RR of time from symptom onset
###################
###################

library(purrr)

### merge summary with pos and num tests
### get summary of tests and positives
COVID_test_status_summary_so <- COVID_covariate_dat %>% group_by(time_from_sym_clean) %>%
  summarize(pos_tests = sum(status == 1),
            num_tests = n()) %>%
  mutate(positivity = pos_tests/num_tests)

COVID_test_status_summary_with_model_results_so <- left_join(COVID_test_status_summary_so, COVID_2cp_penalty_summary_sym_onset, by = join_by("time_from_sym_clean" == "time"))

### take only day 2 stats
COVID_day2_stats_so <- COVID_2cp_penalty_summary_sym_onset[3,] %>% select(mean, lower, upper)

COVID_RR_CI_so <- COVID_test_status_summary_with_model_results_so %>% mutate(mean_day2 = COVID_day2_stats_so$mean, lower_day2 = COVID_day2_stats_so$lower, upper_day2 = COVID_day2_stats_so$upper)


# Function to compute RR, CI, and draws for one row
calc_rr_draws <- function(p1, l1, u1, p2, l2, u2, n_draws = 1000) {
  # skip invalid rows
  if (any(is.na(c(p1, l1, u1, p2, l2, u2))) || p1 <= 0 || p2 <= 0) {
    return(list(RR = NA, LCI = NA, UCI = NA, draws = NA))
  }
  
  # Point estimate
  RR <- p2 / p1
  logRR <- log(RR)
  
  # Approximate SEs (delta method)
  se1 <- ((u1 - l1) / (2 * 1.96)) / p1
  se2 <- ((u2 - l2) / (2 * 1.96)) / p2
  se_logRR <- sqrt(se1^2 + se2^2)
  
  # 95% CI
  logRR_CI <- logRR + c(-1.96, 1.96) * se_logRR
  RR_CI <- exp(logRR_CI)
  
  # Simulation draws
  RR_draws <- exp(rnorm(n_draws, mean = logRR, sd = se_logRR))
  
  list(RR = RR,
       LCI = RR_CI[1],
       UCI = RR_CI[2],
       log_se = se_logRR)
}

# Apply function rowwise
COVID_RR_CI2_so <- COVID_RR_CI_so %>%
  rowwise() %>%
  mutate(results = list(calc_rr_draws(mean, lower, upper, mean_day2, lower_day2, upper_day2))) %>%
  mutate(RR = results$RR,
         LCI = results$LCI,
         UCI = results$UCI,
         log_se = results$log_se) %>%
  select(-results) %>%
  ungroup()

COVID_RR_CI2_so$LCI[3] <- 1
COVID_RR_CI2_so$UCI[3] <- 1


COVID_missed_positive_draws_so <- array(NA, dim = c(10000, 1))
for(i in 1:10000){
  instance <- COVID_RR_CI2_so
  instance <- instance %>% rowwise() %>% mutate(obs_prev = rbeta(1, pos_tests, num_tests - pos_tests),
                                                RR_draw = exp(rnorm(1, log(RR), log_se)),
                                                missed_positives = (RR_draw - 1) * obs_prev * num_tests)
  
  missed_positives <- sum(instance$missed_positives)
  COVID_missed_positive_draws_so[i, ] <- missed_positives
}



quantile(COVID_missed_positive_draws_so, 0.025)
quantile(COVID_missed_positive_draws_so, 0.975)
mean(COVID_missed_positive_draws_so)

nrow(COVID_covariate_dat)
sum(COVID_RR_CI2_so$num_tests)
sum(COVID_RR_CI2_so$pos_tests)


(60480+18081.16)/60480
(60480+16759.26)/60480
(60480+19421.37)/60480

60480/429272
(60480+18081.16)/429272
(60480+16759.26)/429272
(60480+19421.37)/429272



COVID.actual.hist.so <- COVID_covariate_dat %>% group_by(time_from_sym_clean) %>% summarize(n = n(), percent_pos = sum(status == 1)/sum(status == 0), N = n())

ggplot(COVID.actual.hist.so, aes(x = time_from_sym_clean, y = percent_pos)) +
  geom_bar(stat = "identity") +
  geom_text(
    aes(label = n),                # put counts as labels
    vjust = -0.5                   # move slightly above the bar
  ) +
  xlim(-0.8, 15) +
  ylim(0, 0.25) + labs(x = "Days from first visit", y = "Percent positive")


COVID_so_graph_df <- merge(COVID_2cp_penalty_summary_sym_onset, COVID.actual.hist.so,
                           by.x = "time", by.y = "time_from_sym_clean")

ggplot(COVID_so_graph_df) +
  geom_bar(aes(x = time, y = percent_pos), stat = "identity", alpha = 0.5, 
           color = "white", fill = "gray70") +
  geom_text(
    aes(x = time, y = percent_pos, label = n),           
    vjust = -0.5) +
  geom_line(aes(x = time, y = mean), color = "blue", linewidth = 1) +
  geom_ribbon(aes(x = time, ymin = lower, ymax = upper), fill = "blue", alpha = 0.25) +
  ylim(0, 0.30) +
  scale_x_continuous(limits = c(-0.5, 14), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 
                                                   9, 10, 11, 12, 13, 14)) +
  labs(
    title = "Model-averaged predictions (0, 1, 2 CP)",
    x = "Days from symptom onset", y = "Predicted likelihood of positive test"
  ) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank())

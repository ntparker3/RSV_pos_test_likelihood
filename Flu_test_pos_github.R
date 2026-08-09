################
################
######### FLU
################
################
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(future)
library(furrr)
library(progressr)
library(tictoc)
library(MASS)

detach("package:future", unload = TRUE)
library(future)


##### create big dataset

###read in the dataset
ari.combined <- read.csv("~/Documents/Cal/Lewnard/RespTime/General/ari_updated_symp.csv")

########
###make first wide dataset with anyone who had a test for rsv - negative or positive RSV result
any.flu.test <- ari.combined %>% group_by(studyid) %>%
  filter(any(str_detect(Flu_A, 'POSITIVE')) | any(str_detect(Flu_B, 'POSITIVE')) | any(str_detect(Flu, 'POSITIVE')) |
           any(str_detect(Flu_A, 'NEGATIVE')) | any(str_detect(Flu_B, 'NEGATIVE')) | any(str_detect(Flu, 'NEGATIVE')))

#Clean the flu test datset - add an event variable that combines lab, ventilation, with setting variable. 

clean.any.flu.test <- any.flu.test %>% mutate(event = ifelse(event_type == "Lab", "LAB", 
                                                             ifelse(event_type == "Ventilation", "VENTILATION",
                                                                    ifelse(event_type == "Death", "DEATH", setting))))

clean.any.flu.test <- clean.any.flu.test %>% mutate(event = ifelse(event == "URGENT CARE", "URGENTCARE", event))

#take only the useful variables
colnames(clean.any.flu.test)
any.flu.test.clean <- clean.any.flu.test[, c(1:6, 24, 45:48, 41, 36, 42, 38, 39, 34, 29, 30, 26, 37)]

#remove any exact duplicates
any.flu.test.unique <- any.flu.test.clean[!duplicated(any.flu.test.clean), ]


############
######## for first ARI event
############ 

### get dataframe of every test and its first ARI event associated with it
### group into event ids where subsequent encounters need to be 30 or more days apart to count as seperate event ids
flu_df_tests <- any.flu.test.unique %>%
  arrange(studyid, event_days) %>%
  group_by(studyid) %>%
  # define disease event groups
  mutate(event_id = cumsum(c(0, diff(event_days) > 30))) %>%
  group_by(studyid, event_id) %>%
  # first visit in each event
  mutate(first_visit = min(event_days[event != "LAB"])) %>%
  ungroup() %>% mutate(inpatient.until = ifelse(event == "INPATIENT", los + event_days, NA)) %>% 
  group_by(studyid) %>% fill(inpatient.until, .direction = "down") %>%
  # keep only tests
  filter(event == "LAB" & (Flu != "" | Flu_A != "" | Flu_B != "")) %>%
  mutate(time_from_visit = event_days - first_visit) %>%
  dplyr::select(studyid, event, event_days, event_id, test_date = event_days, Flu, Flu_A, Flu_B, first_visit, time_from_visit, age, inpatient.until, PROCDESC) %>% 
  mutate(status = ifelse((Flu_B == "POSITIVE" | Flu_A == "POSITIVE" | Flu == "POSITIVE"), 1, 0)) %>% mutate(status = ifelse(is.na(status), 0, status))

table(flu_df_tests$time_from_visit)


nrow(flu_df_tests)
n_distinct(flu_df_tests$studyid)


table(flu_df_tests$status, useNA = "ifany")

### make clean version with a status variable for if test was positive. Filter to only ones within 14 days of first ARI visit
flu_test_status_pos <- flu_df_tests %>% filter(!is.infinite(first_visit)) %>%
  filter(time_from_visit >= 0 & time_from_visit <= 14)


flu.actual.hist <- flu_test_status_pos %>% group_by(time_from_visit) %>% summarize(n = n(), percent_pos = sum(status == 1)/sum(status == 0), N = n(), prop_of_day_0 = n / 150669)

ggplot(flu.actual.hist, aes(x = time_from_visit, y = percent_pos)) +
  geom_bar(stat = "identity") +
  geom_text(
    aes(label = n),                # put counts as labels
    vjust = -0.5                   # move slightly above the bar
  ) +
  xlim(-0.8, 15) +
  ylim(0, 0.1) + labs(x = "Days from first visit", y = "Percent positive")

ggplot(flu.actual.hist, aes(x = time_from_visit, y = prop_of_day_0)) +
  geom_bar(stat = "identity") +
  geom_text(
    aes(label = n),                # put counts as labels
    vjust = -0.5                   # move slightly above the bar
  ) +
  xlim(0, 15) +
  ylim(0, 0.5) + labs(x = "Days from first visit", y = "Percent positive")






#### get point estimate
flu_time_from_first_ARI_point_estimate <- point_changepoint_ari(flu_test_status_pos, run_changepoint_model_penalty_2cp_first_ARI)


###############
###############
###### bootstrap and find summary stats from 1000 bootstrapped samples 
###############
###############
flu_first_ARI_obs_pos <- sum(flu_test_status_pos$status == 1)

flu_time_from_first_ARI_bootstrap <- run_parallel_bootstrap(flu_test_status_pos, bootstrap_function = bootstrap_changepoint_ari, changepoint_function = run_changepoint_model_penalty_2cp_first_ARI, iterations = 1000, observed_pos = flu_first_ARI_obs_pos)


flu_time_from_first_ARI_bootstrap

quantile(flu_time_from_first_ARI_bootstrap$new_test_pos, 0.025)
quantile(flu_time_from_first_ARI_bootstrap$new_test_pos, 0.975)

quantile(flu_time_from_first_ARI_bootstrap$relative_change, 0.025)
quantile(flu_time_from_first_ARI_bootstrap$relative_change, 0.975)

save(flu_time_from_first_ARI_bootstrap, file = "~/Desktop/flu_time_from_first_ARI_bootstrap")


##############
#######create covariate groups from data and get summary stats
##############

#make a categorical variable that describes whether a test was in a hospital or outside a hospital
flu_test_status_pos_covs <- flu_test_status_pos %>% mutate(test_setting = ifelse(test_date <= inpatient.until, "Hospital", "Non Hospital")) %>% mutate(test_setting = ifelse(is.na(inpatient.until) & !is.na(test_date), "Non Hospital", test_setting))
flu_test_status_pos_covs$test_setting = factor(flu_test_status_pos_covs$test_setting)


flu_test_status_pos_covs$age_group <- cut(flu_test_status_pos_covs$age, c(0, 1, 4, 64, Inf), 
                                          c("0-1", "2-4", "5-64", "65+"), include.lowest = T)
table(flu_test_status_pos_covs$age, flu_test_status_pos_covs$age_group)
flu_test_status_pos_covs$age_group <- factor(flu_test_status_pos_covs$age_group)


flu_test_status_pos_covs <- flu_test_status_pos_covs %>% mutate(type_of_test = ifelse(PROCDESC %in% c("INFLUENZA A, INFLUENZA B AND RSV, MULTIPLEX PCR", "RESPIRATORY PATHOGEN PANEL W COVID-19, MULTIPLEX NAA"), "Molecular", "Antigen/Non-Molecular"), NA)
table(flu_test_status_pos_covs$type_of_test, useNA = "ifany")
flu_test_status_pos_covs$type_of_test <- factor(flu_test_status_pos_covs$type_of_test)




flu_first_ARI_obs_pos_covs <- sum(flu_test_status_pos_covs$status == 1)



#### first get a point estimate

flu_time_from_first_ARI_covs_point_estimate <- point_changepoint_ari_covariate(flu_test_status_pos_covs,run_changepoint_model_penalty_2cp_first_ARI_covariates)
flu_time_from_first_ARI_covs_point_estimate

#### now bootstrap 1000 samples to get error
flu_time_from_first_ARI_bootstrap_covs <- run_parallel_bootstrap(flu_test_status_pos_covs, bootstrap_function = bootstrap_changepoint_ari_covariate, changepoint_function = run_changepoint_model_penalty_2cp_first_ARI_covariates, iterations = 1000, observed_pos = flu_first_ARI_obs_pos_covs)

flu_time_from_first_ARI_bootstrap_covs

quantile(flu_time_from_first_ARI_bootstrap_covs$new_test_pos, 0.025)
quantile(flu_time_from_first_ARI_bootstrap_covs$new_test_pos, 0.975)

quantile(flu_time_from_first_ARI_bootstrap_covs$relative_change, 0.025)
quantile(flu_time_from_first_ARI_bootstrap_covs$relative_change, 0.975)

save(flu_time_from_first_ARI_bootstrap_covs, file = "~/Desktop/flu_time_from_first_ARI_bootstrap_covs")









###############
###############
######## time from symptom onset
###############
###############


#### create time from symptom onset to test data and add coviarates
flu.time_from_test <- any.flu.test.clean %>% mutate(flu_test_time = ifelse(!is.na(Flu_A) | !is.na(Flu_B) | !is.na(Flu), event_days, NA)) %>% mutate(status = ifelse((Flu_A == "POSITIVE" | Flu_B == "POSITIVE" | Flu == "POSITIVE"), 1, 0)) %>% mutate(status = ifelse(is.na(status), 0, status))

#make sure event variable is in the correct order, so Lab is last
flu.time_from_test$event = factor(flu.time_from_test$event, levels = c("DEATH", "VENTILATION", "INPATIENT", "EMERGENCY",  "URGENTCARE", "OUTPATIENT", "VIRTUAL", "LAB"))
flu.time_from_test <- flu.time_from_test %>% group_by(studyid) %>% arrange(event_days, event, .by_group = T)

#create an indicatorish variable called inpatient.until which lists the time until someone is an inpatient (for each inpatient event, add the length of stay to see when they are in the hospital until)
flu.inpatient.coverage <- flu.time_from_test %>% mutate(inpatient.until = ifelse(event == "INPATIENT", los + event_days, NA)) %>% group_by(studyid) %>% fill(inpatient.until, .direction = "down")

#make a categorical variable that describes whether a test was in a hospital or outside a hospital
flu.sym.test.setting <- flu.inpatient.coverage %>% mutate(test_setting = ifelse(flu_test_time <= inpatient.until, "Hospital", "Non Hospital")) %>% mutate(test_setting = ifelse(is.na(inpatient.until) & !is.na(flu_test_time), "Non Hospital", test_setting))
flu.sym.test.setting$test_setting = factor(flu.sym.test.setting$test_setting)

#filter the dataset so that only observtions of tests are included
flu.sym.test.setting.only.test <- flu.sym.test.setting %>% filter((Flu_A %in% c("POSITIVE", "NEGATIVE")) | (Flu_B %in% c("POSITIVE", "NEGATIVE")) | (Flu %in% c("POSITIVE", "NEGATIVE")))

flu_time_from_sym_dat <- flu.sym.test.setting.only.test %>% mutate(time_from_sym = sym_onset_days_event * -1) %>% mutate(time_from_sym_clean = time_from_sym) %>% filter(!is.na(time_from_sym_clean))

flu_time_from_sym_dat$age_group <- cut(flu_time_from_sym_dat$age, c(0, 1, 4, 64, Inf), 
                                       c("0-1", "2-4", "5-64", "65+"), include.lowest = T)
table(flu_time_from_sym_dat$age, flu_time_from_sym_dat$age_group)
flu_time_from_sym_dat$age_group <- factor(flu_time_from_sym_dat$age_group)


flu_time_from_sym_dat <- flu_time_from_sym_dat %>% mutate(type_of_test = ifelse(PROCDESC %in% c("INFLUENZA A, INFLUENZA B AND RSV, MULTIPLEX PCR", "RESPIRATORY PATHOGEN PANEL W COVID-19, MULTIPLEX NAA"), "Molecular", "Antigen/Non-Molecular"), NA)
table(flu_time_from_sym_dat$type_of_test, useNA = "ifany")
flu_time_from_sym_dat$type_of_test <- factor(flu_time_from_sym_dat$type_of_test)

flu_time_from_sym_dat$test_setting <- factor(flu_time_from_sym_dat$test_setting)




#### get point estimate with no covariates
flu_time_from_sym_point_estimate <- point_changepoint_sym(flu_time_from_sym_dat, run_changepoint_model_penalty_2cp_sym_onset)
flu_time_from_sym_point_estimate

###############
###############
###### bootstrap and find summary stats from 1000 bootstrapped samples 
###############
###############
flu_sym_obs_pos <- sum(flu_time_from_sym_dat$status == 1)

flu_time_from_sym_bootstrap <- run_parallel_bootstrap(flu_time_from_sym_dat, bootstrap_function = bootstrap_changepoint_sym, changepoint_function = run_changepoint_model_penalty_2cp_sym_onset, iterations = 1000, observed_pos = flu_sym_obs_pos)


flu_time_from_sym_bootstrap

quantile(flu_time_from_sym_bootstrap$new_test_pos, 0.025)
quantile(flu_time_from_sym_bootstrap$new_test_pos, 0.975)

quantile(flu_time_from_sym_bootstrap$relative_change, 0.025)
quantile(flu_time_from_sym_bootstrap$relative_change, 0.975)

save(flu_time_from_sym_bootstrap, file = "~/Desktop/flu_time_from_sym_bootstrap")

load(file = "~/Desktop/flu_time_from_sym_bootstrap")

##############
####### now adjust for covariates
##############

#### first get a point estimate

flu_time_from_sym_covs_point_estimate <- point_changepoint_sym_covariate(flu_time_from_sym_dat, run_changepoint_model_penalty_2cp_sym_onset_covariates)


run_changepoint_model_penalty_2cp_sym_onset_covariates(flu_time_from_sym_dat)
#### now bootstrap 1000 samples to get error
flu_time_from_sym_bootstrap_covs_1 <- run_parallel_bootstrap(flu_time_from_sym_dat, bootstrap_function = bootstrap_changepoint_sym_covariate, changepoint_function = run_changepoint_model_penalty_2cp_sym_onset_covariates, iterations = 500, observed_pos = flu_sym_obs_pos)

flu_time_from_sym_bootstrap_covs_2 <- run_parallel_bootstrap(flu_time_from_sym_dat, bootstrap_function = bootstrap_changepoint_sym_covariate, changepoint_function = run_changepoint_model_penalty_2cp_sym_onset_covariates, iterations = 500, observed_pos = flu_sym_obs_pos)

flu_time_from_sym_bootstrap_covs <- rbind(flu_time_from_sym_bootstrap_covs_1, flu_time_from_sym_bootstrap_covs_2)



quantile(flu_time_from_sym_bootstrap_covs$new_test_pos, 0.025)
quantile(flu_time_from_sym_bootstrap_covs$new_test_pos, 0.975)

quantile(flu_time_from_sym_bootstrap_covs$relative_change, 0.025)
quantile(flu_time_from_sym_bootstrap_covs$relative_change, 0.975)

save(flu_time_from_sym_bootstrap_covs, file = "~/Desktop/flu_time_from_sym_bootstrap_covs")


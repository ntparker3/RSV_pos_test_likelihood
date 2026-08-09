################
################
######### RSV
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
any.rsv.test <- ari.combined %>% group_by(studyid) %>%
  filter(any(str_detect(RSV_A, 'POSITIVE')) | any(str_detect(RSV_B, 'POSITIVE')) | any(str_detect(RSV, 'POSITIVE')) |
           any(str_detect(RSV_A, 'NEGATIVE')) | any(str_detect(RSV_B, 'NEGATIVE')) | any(str_detect(RSV, 'NEGATIVE')))

#Clean the rsv test datset - add an event variable that combines lab, ventilation, with setting variable. 

clean.any.rsv.test <- any.rsv.test %>% mutate(event = ifelse(event_type == "Lab", "LAB", 
                                                             ifelse(event_type == "Ventilation", "VENTILATION",
                                                                    ifelse(event_type == "Death", "DEATH", setting))))

clean.any.rsv.test <- clean.any.rsv.test %>% mutate(event = ifelse(event == "URGENT CARE", "URGENTCARE", event))

#take only the useful variables
colnames(clean.any.rsv.test)
any.rsv.test.clean <- clean.any.rsv.test[, c(1:6, 24, 45:48, 41, 36, 42, 38, 39, 31, 32, 33, 26, 37)]

#remove any exact duplicates
any.rsv.test.unique <- any.rsv.test.clean[!duplicated(any.rsv.test.clean), ]



############
######## for first ARI event
############ 

### get dataframe of every test and its first ARI event associated with it
### group into event ids where subsequent encounters need to be 30 or more days apart to count as seperate event ids
rsv_df_tests <- any.rsv.test.unique %>%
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
  filter(event == "LAB" & (RSV != "" | RSV_A != "" | RSV_B != "")) %>%
  mutate(time_from_visit = event_days - first_visit) %>%
  dplyr::select(studyid, event, event_days, event_id, test_date = event_days, RSV, RSV_A, RSV_B, first_visit, time_from_visit, age, inpatient.until, PROCDESC) %>% 
  mutate(status = ifelse((RSV_B == "POSITIVE" | RSV_A == "POSITIVE" | RSV == "POSITIVE"), 1, 0))


table(rsv_df_tests$time_from_visit)

nrow(rsv_df_tests)
n_distinct(rsv_df_tests$studyid)


table(rsv_df_tests$status, useNA = "ifany")

### make clean version with a status variable for if test was positive. Filter to only ones within 14 days of first ARI visit
rsv_test_status_pos <- rsv_df_tests %>%
  filter(!is.infinite(first_visit)) %>%
  filter(time_from_visit >= 0 & time_from_visit <= 14)



rsv.actual.hist <- rsv_test_status_pos %>% group_by(time_from_visit) %>% summarize(n = n(), percent_pos = sum(status == 1)/sum(status == 0), N = n(), prop_of_day_0 = n / 14287)

ggplot(rsv.actual.hist, aes(x = time_from_visit, y = percent_pos)) +
  geom_bar(stat = "identity") +
  geom_text(
    aes(label = n),                # put counts as labels
    vjust = -0.5                   # move slightly above the bar
  ) +
  xlim(-0.8, 15) +
  ylim(0, 0.1) + labs(x = "Days from first visit", y = "Percent positive")

ggplot(rsv.actual.hist, aes(x = time_from_visit, y = prop_of_day_0)) +
  geom_bar(stat = "identity") +
  geom_text(
    aes(label = n),                # put counts as labels
    vjust = -0.5                   # move slightly above the bar
  ) +
  xlim(0, 15) +
  ylim(0, 0.5) + labs(x = "Days from first visit", y = "Percent positive")

actual.hist <- bind_rows(rsv.actual.hist %>% mutate(disease = "RSV"),
                     COVID.actual.hist %>% mutate(disease = "COVID-19"),
                     flu.actual.hist %>% mutate(disease = "Flu"))

actual.hist$disease <- factor(actual.hist$disease, levels = c("RSV", "COVID-19", "Flu"))

ggplot(actual.hist, aes(x = time_from_visit, y = prop_of_day_0)) +
  facet_grid(cols = vars(disease)) +
  geom_bar(stat = "identity") +
  xlim(-0.5, 15) +
  ylim(0, 1) + labs(x = "Days from first visit", y = "Proportion of day 1 tests performed")








#### get point estimate
rsv_time_from_first_ARI_point_estimate <- point_changepoint_ari(rsv_test_status_pos, run_changepoint_model_penalty_2cp_first_ARI)


###############
###############
###### bootstrap and find summary stats from 1000 bootstrapped samples 
###############
###############
rsv_first_ARI_obs_pos <- sum(rsv_test_status_pos$status == 1)

rsv_time_from_first_ARI_bootstrap <- run_parallel_bootstrap(rsv_test_status_pos, bootstrap_function = bootstrap_changepoint_ari, changepoint_function = run_changepoint_model_penalty_2cp_first_ARI, iterations = 1000, observed_pos = rsv_first_ARI_obs_pos)


rsv_time_from_first_ARI_bootstrap

quantile(rsv_time_from_first_ARI_bootstrap$new_test_pos, 0.025)
quantile(rsv_time_from_first_ARI_bootstrap$new_test_pos, 0.975)

quantile(rsv_time_from_first_ARI_bootstrap$relative_change, 0.025)
quantile(rsv_time_from_first_ARI_bootstrap$relative_change, 0.975)

save(rsv_time_from_first_ARI_bootstrap, file = "~/Desktop/rsv_time_from_first_ARI_bootstrap")


##############
#######create covariate groups from data and get summary stats
##############

#make a categorical variable that describes whether a test was in a hospital or outside a hospital
rsv_test_status_pos_covs <- rsv_test_status_pos %>% mutate(test_setting = ifelse(test_date <= inpatient.until, "Hospital", "Non Hospital")) %>% mutate(test_setting = ifelse(is.na(inpatient.until) & !is.na(test_date), "Non Hospital", test_setting))
rsv_test_status_pos_covs$test_setting = factor(rsv_test_status_pos_covs$test_setting)


rsv_test_status_pos_covs$age_group <- cut(rsv_test_status_pos_covs$age, c(0, 2, 17, 64, Inf), 
                                   c("0-2", "2-17", "18-64", "65+"), include.lowest = T)
table(rsv_test_status_pos_covs$age, rsv_test_status_pos_covs$age_group)
rsv_test_status_pos_covs$age_group <- factor(rsv_test_status_pos_covs$age_group)


rsv_test_status_pos_covs <- rsv_test_status_pos_covs %>% mutate(type_of_test = ifelse(PROCDESC %in% c("INFLUENZA A, INFLUENZA B AND RSV, MULTIPLEX PCR", "RESPIRATORY PATHOGEN PANEL W COVID-19, MULTIPLEX NAA"), "Molecular", "Antigen/Non-Molecular"), NA)
table(rsv_test_status_pos_covs$type_of_test, useNA = "ifany")
rsv_test_status_pos_covs$type_of_test <- factor(rsv_test_status_pos_covs$type_of_test)




rsv_first_ARI_obs_pos_covs <- sum(rsv_test_status_pos_covs$status == 1)



#### first get a point estimate

rsv_time_from_first_ARI_covs_point_estimate <- point_changepoint_ari_covariate(rsv_test_status_pos_covs,run_changepoint_model_penalty_2cp_first_ARI_covariates)

#### now bootstrap 1000 samples to get error
rsv_time_from_first_ARI_bootstrap_covs <- run_parallel_bootstrap(rsv_test_status_pos_covs, 
                                                                 bootstrap_function = bootstrap_changepoint_ari_covariate, 
                                                                 changepoint_function = run_changepoint_model_penalty_2cp_first_ARI_covariates, 
                                                                 iterations = 1000, 
                                                                 observed_pos = rsv_first_ARI_obs_pos_covs)

rsv_time_from_first_ARI_bootstrap_covs

quantile(rsv_time_from_first_ARI_bootstrap_covs$new_test_pos, 0.025)
quantile(rsv_time_from_first_ARI_bootstrap_covs$new_test_pos, 0.975)

quantile(rsv_time_from_first_ARI_bootstrap_covs$relative_change, 0.025)
quantile(rsv_time_from_first_ARI_bootstrap_covs$relative_change, 0.975)

save(rsv_time_from_first_ARI_bootstrap_covs, file = "~/Desktop/rsv_time_from_first_ARI_bootstrap_covs")









###############
###############
######## time from symptom onset
###############
###############


#### create time from symptom onset to test data and add coviarates
rsv.time_from_test <- any.rsv.test.unique %>% mutate(rsv_test_time = ifelse(!is.na(RSV_A) | !is.na(RSV_B) | !is.na(RSV), event_days, NA)) %>% mutate(status = ifelse((RSV_A == "POSITIVE" | RSV_B == "POSITIVE" | RSV == "POSITIVE"), 1, 0)) %>% mutate(status = ifelse(is.na(status), 0, status))

#make sure event variable is in the correct order, so Lab is last
rsv.time_from_test$event = factor(rsv.time_from_test$event, levels = c("DEATH", "VENTILATION", "INPATIENT", "EMERGENCY",  "URGENTCARE", "OUTPATIENT", "VIRTUAL", "LAB"))
rsv.time_from_test <- rsv.time_from_test %>% group_by(studyid) %>% arrange(event_days, event, .by_group = T)

#create an indicatorish variable called inpatient.until which lists the time until someone is an inpatient (for each inpatient event, add the length of stay to see when they are in the hospital until)
rsv.inpatient.coverage <- rsv.time_from_test %>% mutate(inpatient.until = ifelse(event == "INPATIENT", los + event_days, NA)) %>% group_by(studyid) %>% fill(inpatient.until, .direction = "down")

#make a categorical variable that describes whether a test was in a hospital or outside a hospital
rsv.sym.test.setting <- rsv.inpatient.coverage %>% mutate(test_setting = ifelse(rsv_test_time <= inpatient.until, "Hospital", "Non Hospital")) %>% mutate(test_setting = ifelse(is.na(inpatient.until) & !is.na(rsv_test_time), "Non Hospital", test_setting))
rsv.sym.test.setting$test_setting = factor(rsv.sym.test.setting$test_setting)

#filter the dataset so that only observtions of tests are included
rsv.sym.test.setting.only.test <- rsv.sym.test.setting %>% filter((RSV_A %in% c("POSITIVE", "NEGATIVE")) | (RSV_B %in% c("POSITIVE", "NEGATIVE")) | (RSV %in% c("POSITIVE", "NEGATIVE")))

rsv_time_from_sym_dat <- rsv.sym.test.setting.only.test %>% mutate(time_from_sym = sym_onset_days_event * -1) %>% mutate(time_from_sym_clean = time_from_sym) %>% filter(!is.na(time_from_sym_clean))

rsv_time_from_sym_dat$age_group <- cut(rsv_time_from_sym_dat$age, c(0, 2, 17, 64, Inf), 
                                   c("0-2", "2-17", "18-64", "65+"), include.lowest = T)
table(rsv_time_from_sym_dat$age, rsv_time_from_sym_dat$age_group)
rsv_time_from_sym_dat$age_group <- factor(rsv_time_from_sym_dat$age_group)


rsv_time_from_sym_dat <- rsv_time_from_sym_dat %>% mutate(type_of_test = ifelse(PROCDESC %in% c("INFLUENZA A, INFLUENZA B AND RSV, MULTIPLEX PCR", "RESPIRATORY PATHOGEN PANEL W COVID-19, MULTIPLEX NAA"), "Molecular", "Antigen/Non-Molecular"), NA)
table(rsv_time_from_sym_dat$type_of_test, useNA = "ifany")
rsv_time_from_sym_dat$type_of_test <- factor(rsv_time_from_sym_dat$type_of_test)

rsv_time_from_sym_dat$test_setting <- factor(rsv_time_from_sym_dat$test_setting)


rsv.actual.hist.symp <- rsv_time_from_sym_dat %>% group_by(time_from_sym_clean) %>% summarize(n = n(), percent_pos = sum(status == 1)/sum(status == 0), N = n())

ggplot(rsv.actual.hist.symp, aes(x = time_from_sym_clean, y = percent_pos)) +
  geom_bar(stat = "identity") +
  geom_text(
    aes(label = n),                # put counts as labels
    vjust = -0.5                   # move slightly above the bar
  ) +
  xlim(-0.8, 15) +
  ylim(0, 0.1) + labs(x = "Days from symptom onset", y = "Percent positive")

table(rsv_time_from_sym_dat$status)


#### get point estimate with no covariates
rsv_time_from_sym_point_estimate <- point_changepoint_sym_4day(rsv_time_from_sym_dat, run_changepoint_model_penalty_2cp_sym_onset)


###############
###############
###### bootstrap and find summary stats from 1000 bootstrapped samples 
###############
###############
rsv_sym_obs_pos <- sum(rsv_time_from_sym_dat$status == 1)

rsv_time_from_sym_bootstrap <- run_parallel_bootstrap(rsv_time_from_sym_dat, 
                                                      bootstrap_function = bootstrap_changepoint_sym_4day, 
                                                      changepoint_function = run_changepoint_model_penalty_2cp_sym_onset, 
                                                      iterations = 1000, observed_pos = rsv_sym_obs_pos)


rsv_time_from_sym_bootstrap

quantile(rsv_time_from_sym_bootstrap$new_test_pos, 0.025)
quantile(rsv_time_from_sym_bootstrap$new_test_pos, 0.975)

quantile(rsv_time_from_sym_bootstrap$relative_change, 0.025)
quantile(rsv_time_from_sym_bootstrap$relative_change, 0.975)

save(rsv_time_from_sym_bootstrap, file = "~/Desktop/rsv_time_from_sym_bootstrap")


##############
####### now adjust for covariates
##############

#### first get a point estimate

rsv_time_from_sym_covs_point_estimate <- point_changepoint_sym_covariate_4day(rsv_time_from_sym_dat, run_changepoint_model_penalty_2cp_sym_onset_covariates)

#### now bootstrap 1000 samples to get error
rsv_time_from_sym_bootstrap_covs_1 <- run_parallel_bootstrap(rsv_time_from_sym_dat, 
                                                             bootstrap_function = bootstrap_changepoint_sym_4day, 
                                                             changepoint_function = run_changepoint_model_penalty_2cp_sym_onset_covariates, 
                                                             iterations = 500, observed_pos = rsv_sym_obs_pos)

rsv_time_from_sym_bootstrap_covs_2 <- run_parallel_bootstrap(rsv_time_from_sym_dat, 
                                                             bootstrap_function = bootstrap_changepoint_sym_4day, 
                                                             changepoint_function = run_changepoint_model_penalty_2cp_sym_onset_covariates, 
                                                             iterations = 500, 
                                                             observed_pos = rsv_sym_obs_pos)

rsv_time_from_sym_bootstrap_covs <- rbind(rsv_time_from_sym_bootstrap_covs_1, rsv_time_from_sym_bootstrap_covs_2)



quantile(rsv_time_from_sym_bootstrap_covs$new_test_pos, 0.025)
quantile(rsv_time_from_sym_bootstrap_covs$new_test_pos, 0.975)

quantile(rsv_time_from_sym_bootstrap_covs$relative_change, 0.025)
quantile(rsv_time_from_sym_bootstrap_covs$relative_change, 0.975)

save(rsv_time_from_sym_bootstrap_covs, file = "~/Desktop/rsv_time_from_sym_bootstrap_covs")







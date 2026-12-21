############################################################################################

#Setup
library(tidyverse)
library(aurum)
library(EHRBiomarkr)
rm(list=ls())

cprd = CPRDData$new(cprdEnv = "diabetes-jun2024",cprdConf = "C:\\Users\\rk535\\OneDrive\\1 - PhD\\Data Science\\CPRD\\.aurum.yaml")
codesets = cprd$codesets()
codes = codesets$getAllCodeSetVersion(v = "01/06/2024")

analysis_prefix = "rk_ckd"
draft_suffix <- "pen1_eGFR60+_alldem" # age penalty = 1, all controls have eGFR 60 on most recent reading pre_index, 3/12 dementia exclusion removed

############################################################################################

## Cohort and patient characteristics
analysis = cprd$analysis("all")
ckd_cohort <- ckd_cohort %>% analysis$cached("diabetes_ckd_cohort")
diabetes_cohort <- diabetes_cohort %>% analysis$cached("diabetes_cohort")
death_causes <- death_causes %>% analysis$cached("death_causes")

townsend_analysis <- cprd$analysis("all_patid")
townsend_score <- townsend_score %>%
  townsend_analysis$cached("townsend_score")

analysis = cprd$analysis(analysis_prefix)
matched_cohort <- matched_cohort %>% analysis$cached(paste0("matched_cohort", draft_suffix))

# create empty dataframe for counts of total population / subset with CKD
counts <- data.frame()

## Biomarkers and CKD stages

ckd_stages <- ckd_stages %>% analysis$cached("ckd_stages") #this may need to be amended
baseline_biomarkers <- baseline_biomarkers %>% analysis$cached("baseline_biomarkers")

## Comorbidities
comorbidities <- comorbidities %>% analysis$cached("comorbidities")
  
## Smoking status
smoking <- smoking %>% analysis$cached("smoking")
  
## Medications
medications <- medications %>% analysis$cached("medications")

## EFI
efi <- efi %>% analysis$cached("efi")

## Alcohol 

alcohol <- alcohol %>% analysis$cached("alcohol")

############################

# Final merge of all datasets to create final cohort for analysis

  rk_final_merge <- matched_cohort %>%
    left_join(ckd_stages, by = c("patid", "index_date")) %>%
    left_join(diabetes_cohort %>% select(patid, diabetes_diagnosis_date = dm_diag_date_all), by = "patid") %>%
    left_join(baseline_biomarkers, by = c("patid", "index_date")) %>%
    left_join(comorbidities, by = c("patid", "index_date")) %>%
    left_join(smoking, by = c("patid", "index_date")) %>%
    left_join(alcohol, by = c("patid","index_date")) %>%
    left_join(medications, by = c("patid", "index_date")) %>%
    left_join(efi, by = c("patid", "index_date")) %>%
    left_join(townsend_score %>% select(patid, tds_2011), by = "patid") %>%
    left_join(death_causes, by = "patid") %>%
    mutate(index_date_age=datediff(index_date, dob)/365.25,
           dm_dur_all=datediff(index_date, diabetes_diagnosis_date)/365.25) %>%
    relocate(c(index_date_age), .before=gender) %>%
    analysis$cached("rk_final_merge", unique_indexes=list(c("match_record_id")))
  
  ############################################################################################
  
  # Export to R data object
  ## Convert integer64 datatypes to double
  
# Preserve all integer64 identifiers exactly as character strings.

prev_cohort <- rk_final_merge %>%
  collect() %>%
  mutate(
    across(where(bit64::is.integer64), as.character),
    index_date = as.Date(index_date)
  )

today <- format(Sys.Date(), "%d%m%Y")

save(prev_cohort, file = paste0("C:/Users/rk535/OneDrive - University of Exeter/","CPRD/2024/Raw data/", today, "_matched_ckd_cohort_dm.Rda"))
  
  rm(medications)
  rm(baseline_biomarkers)
  rm(comorbidities)
  rm(ckd_stages)
  rm(smoking)
  rm(alcohol)
  rm(rk_final_merge)

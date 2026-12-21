#Setup
library(dplyr)
library(tidyr)
rm(list=ls())

# Load in combined cohort (NB may need to update cohort names if the files are updated)

cohort_file <- "C:/Users/rk535/OneDrive - University of Exeter/CPRD/2024/Raw data/21122026_combined_ckd_cohort.Rda"
output_dir <- "C:/Users/rk535/OneDrive/1 - PhD/Data Science/CPRD/Github clone/CPRDKidneyFailureCognitive/CPRD-RobertK-CKD-cohort/Outputs/R tables"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!"combined_2024" %in% load(cohort_file)) stop("Expected combined_2024 in ", cohort_file)
cause_levels <- c("Control", "Renal-limited", "Presumed diabetic nephropathy (diabetes 10+ years)", "Other advanced CKD")
if (!"advanced_ckd_cause_group" %in% names(combined_2024))
  stop("Select the cohort saved after adding advanced_ckd_cause_group in script 09.")
combined_2024$advanced_ckd_cause_group <- factor(
  combined_2024$advanced_ckd_cause_group, levels = cause_levels, ordered = FALSE)
stopifnot(!anyNA(combined_2024$advanced_ckd_cause_group),
          all((combined_2024$advanced_ckd_cause_group == "Control") == (combined_2024$is_case == 0)))

today <- format(Sys.Date(), "%d%m%Y")

##########

# Check for pre-index dementia (this should have been excluded prior to matching)

pre_dementia_check <- combined_2024 %>%
  group_by(is_case) %>%
  summarise(
    n_records = n(),
    n_pre_index_dementia =
      sum(!is.na(pre_index_date_earliest_alldementia)),
    .groups = "drop"
  )

print(pre_dementia_check)

combined_summary <- combined_2024 %>%
  filter(is.na(pre_index_date_earliest_alldementia) & is.na(pre_index_date_latest_dementia_medications))

# Show how many records were excluded
tibble(
  original_records = nrow(combined_2024),
  included_records = nrow(combined_summary),
  excluded_records = nrow(combined_2024) - nrow(combined_summary)
)

# Create dementia, duration and follow-up variables

combined_summary <- combined_summary %>%
  mutate(
    post_index_alldementia =
      as.integer(!is.na(post_index_date_first_alldementia) | !(is.na(post_index_date_first_dementia_medications))),

    follow_up_end_date = pmin(gp_end_date, death_date, hes_end_date, na.rm = TRUE),

    follow_up_length = as.numeric(
      difftime(follow_up_end_date, index_date, units = "days")
    ),

    follow_up_years = follow_up_length / 365.25
  )

# Prepare variables for the summary table

summary_data <- combined_summary %>%
  mutate(
    cohort = case_when(
      is_case == 1 ~ "Advanced CKD",
      is_case == 0 ~ "Control",
      TRUE ~ NA_character_
    ),

    dementia_group = if_else(
      post_index_alldementia == 1,
      "Post-index dementia",
      "No dementia"
    ),

    male = as.character(gender) == 1,

# Treat the ethnicity "Missing" category as missing data
    white = na_if(
      as.character(ethnicity_5cat), "Missing"
    ) == 0,

# Use QRISK2 because smoking_cat has no explicit never-smoker category
    never_smoker = qrisk2_smoking_cat == 0,

# Baseline hypertension: at least one pre-index diagnosis
    hypertension_present =
      (pre_index_hypertension_dx_or_med == 1),

    # Missing dm_at_index denotes no diabetes in the merged cohort.
    diabetes_present = coalesce(dm_at_index == 1, FALSE),

    imd_numeric = as.numeric(as.character(imd_decile)),

    imd_group = case_when(
      imd_numeric %in% 1:2  ~ "1–2",
      imd_numeric %in% 3:4  ~ "3–4",
      imd_numeric %in% 5:6  ~ "5–6",
      imd_numeric %in% 7:8  ~ "7–8",
      imd_numeric %in% 9:10 ~ "9–10",
      TRUE ~ NA_character_
    ),

    column = paste(cohort, dementia_group, sep = ": ")
  )

if (any(is.na(summary_data$cohort))) {
  stop("Some records have missing or unexpected is_case values.")
}

# Formatting functions

# Count (%) using all records in the subgroup as denominator

n_percent <- function(x) {
  if (length(x) == 0L || all(is.na(x))) {
    return(NA_character_)
  }

  count <- sum(x, na.rm = TRUE)

  sprintf(
    "%s (%.1f%%)",
    format(count, big.mark = ",", trim = TRUE),
    100 * count / length(x)
  )
}

# Count (%) using a specified denominator

n_percent_denominator <- function(x, denominator) {
  count <- sum(x, na.rm = TRUE)

  sprintf(
    "%s (%.1f%%)",
    format(count, big.mark = ",", trim = TRUE),
    100 * count / denominator
  )
}

# Mean (SD), excluding missing values
mean_sd <- function(x) {
  if (all(is.na(x))) {
    return(NA_character_)
  }

  sprintf(
    "%.1f (%.1f)",
    mean(x, na.rm = TRUE),
    sd(x, na.rm = TRUE)
  )
}

# Median [lower quartile, upper quartile], excluding missing values
median_iqr <- function(x) {
  if (all(is.na(x))) {
    return(NA_character_)
  }

  q <- quantile(
    x,
    probs = c(0.25, 0.5, 0.75),
    na.rm = TRUE
  )

  sprintf("%.1f [%.1f, %.1f]", q[2], q[1], q[3])
}

# Calculate cohort totals 

cohort_totals <- summary_data %>%
  group_by(cohort) %>%
  summarise(
    cohort_n = n(),
    n_unique_participants = n_distinct(patid),
    .groups = "drop"
  )

print(cohort_totals)

# Calculate denominators for CKD cause group row percentages

cause_totals <- table(summary_data$advanced_ckd_cause_group)

# Calculate statistics for the four groups

baseline_stats <- function(grouped_data) grouped_data %>%
  summarise(
    subgroup_n = n(),
    `CKD group: Control` = n_percent_denominator(advanced_ckd_cause_group == "Control", cause_totals[["Control"]]),
    `CKD group: Renal-limited` = n_percent_denominator(advanced_ckd_cause_group == "Renal-limited", cause_totals[["Renal-limited"]]),
    `CKD group: Presumed diabetic nephropathy` = n_percent_denominator(advanced_ckd_cause_group == "Presumed diabetic nephropathy (diabetes 10+ years)", cause_totals[["Presumed diabetic nephropathy (diabetes 10+ years)"]]),
    `CKD group: Other advanced CKD` = n_percent_denominator(advanced_ckd_cause_group == "Other advanced CKD", cause_totals[["Other advanced CKD"]]),

    `Mean age (SD)` =
      mean_sd(index_date_age),

    `Mean BMI, kg/m² (SD)` =
      mean_sd(prebmi),

    `BMI: <20` =
      n_percent(bmi_cat == "<20"),

    `BMI: 20-25` =
      n_percent(bmi_cat == "20-25"),

    `BMI: 25-30` =
      n_percent(bmi_cat == "25-30"),

    `BMI: 30-40` =
      n_percent(bmi_cat == "30-40"),

    `BMI: 40+` =
      n_percent(bmi_cat == "40+"),

    `BMI: Missing` =
      n_percent(bmi_cat == "Missing"),

    `Male` =
      n_percent(male),

    `White ethnicity` =
      n_percent(white),

    `Never smoker` =
      n_percent(never_smoker),

    `Alcohol: None` =
      n_percent(alcohol_cat %in% "None"),

    `Alcohol: Within limits` =
      n_percent(alcohol_cat %in% "Within limits"),

    `Alcohol: Excess` =
      n_percent(alcohol_cat %in% "Excess"),

    `Alcohol: Harmful` =
      n_percent(alcohol_cat %in% "Harmful"),

    `Hypertension` =
      n_percent(hypertension_present),

    `Hearing impairment` =
      n_percent(pre_index_date_efi_hearing_impairment %in% "1"),

    `Visual impairment` =
      n_percent(pre_index_date_efi_visual_impairment %in% "1"),

    `Stroke/TIA` =
      n_percent(pre_index_date_stroke_tia %in% 1L),

    `High LDL` =
      n_percent(high_ldl_combined %in% 1L),

    `Traumatic brain injury` =
      n_percent(pre_index_date_tbi %in% 1L),

    `Depression` =
      n_percent(pre_index_date_depression_all %in% 1L),

    `Mean pre-index non-HDL cholesterol (SD)` =
      mean_sd(prenonhdlcholesterol),

    `Diabetes n (%)` =
      n_percent(diabetes_present),

    `No diabetes` =
      n_percent(diabetes_duration_cat %in% "No diabetes"),

    `Diabetes duration 0-2 years` =
      n_percent(diabetes_duration_cat %in% "0-2"),

    `Diabetes duration 2-5 years` =
      n_percent(diabetes_duration_cat %in% "2-5"),

    `Diabetes duration 5-10 years` =
      n_percent(diabetes_duration_cat %in% "5-10"),

    `Diabetes duration 10-20 years` =
      n_percent(diabetes_duration_cat %in% "10-20"),

    `Diabetes duration 20+ years` =
      n_percent(diabetes_duration_cat %in% "20+"),

    `IMD decile 1–2` =
      n_percent(imd_group == "1–2"),

    `IMD decile 3–4` =
      n_percent(imd_group == "3–4"),

    `IMD decile 5–6` =
      n_percent(imd_group == "5–6"),

    `IMD decile 7–8` =
      n_percent(imd_group == "7–8"),

    `IMD decile 9–10` =
      n_percent(imd_group == "9–10"),

    `Median follow-up duration, years [IQR]` =
      median_iqr(follow_up_years),

    .groups = "drop"
  )

group_statistics <- summary_data %>%
  group_by(cohort, dementia_group, column) %>%
  baseline_stats() %>%
  left_join(
    cohort_totals %>% select(cohort, cohort_n),
    by = "cohort"
  ) %>%
  mutate(
    # For this row, the percentage denominator is the whole cohort.
    n = sprintf(
      "%s (%.1f%%)",
      format(subgroup_n, big.mark = ",", trim = TRUE),
      100 * subgroup_n / cohort_n
    )
  )

# Arrange the final table

column_order <- c(
  "Advanced CKD: Post-index dementia",
  "Advanced CKD: No dementia",
  "Control: Post-index dementia",
  "Control: No dementia"
)

summary_table <- group_statistics %>%
  select(
    column,
    n,
    starts_with("CKD group:"),
    `Mean age (SD)`,
    `Mean BMI, kg/m² (SD)`,
    starts_with("BMI: "),
    `Male`,
    `White ethnicity`,
    `Never smoker`,
    starts_with("Alcohol: "),
    `Hypertension`,
    `Hearing impairment`,
    `Visual impairment`,
    `Stroke/TIA`,
    `High LDL`,
    `Traumatic brain injury`,
    `Depression`,
    `Mean pre-index non-HDL cholesterol (SD)`,
    `Diabetes n (%)`,
    `No diabetes`,
    starts_with("Diabetes duration"),
    starts_with("IMD decile"),
    `Median follow-up duration, years [IQR]`
  ) %>%
  mutate(
    column = factor(column, levels = column_order)
  ) %>%
  pivot_longer(
    cols = -column,
    names_to = "Characteristic",
    values_to = "Value"
  ) %>%
  pivot_wider(
    names_from = column,
    values_from = Value,
    names_expand = TRUE
  ) %>%
  select(Characteristic, all_of(column_order))

print(summary_table, n = Inf, width = Inf)

# Same statistics and record denominators, without stratifying by subsequent dementia.
baseline_by_cause <- summary_data %>%
  group_by(advanced_ckd_cause_group, .drop = FALSE) %>%
  baseline_stats() %>%
  select(-starts_with("CKD group:")) %>%
  mutate(Records = format(subgroup_n, big.mark = ",", trim = TRUE), .before = subgroup_n) %>%
  select(-subgroup_n) %>%
  pivot_longer(-advanced_ckd_cause_group, names_to = "Characteristic", values_to = "Value") %>%
  pivot_wider(names_from = advanced_ckd_cause_group, values_from = Value) %>%
  select(Characteristic, all_of(cause_levels))

print(baseline_by_cause, n = Inf, width = Inf)
saveRDS(baseline_by_cause, file.path(output_dir, paste0(today, "_baseline_by_cause.rds")))

saveRDS(summary_table, file.path(output_dir, paste0(today, "_baseline_characteristics.rds")))

# Report missing data separately

missing_data_table <- summary_data %>%
  group_by(cohort, dementia_group) %>%
  summarise(
    n_records = n(),
    missing_age = sum(is.na(index_date_age)),
    missing_bmi = sum(is.na(prebmi)),    
    missing_gender = sum(is.na(male)),
    missing_ethnicity = sum(is.na(white)),
    missing_smoking = sum(is.na(never_smoker)),
    missing_or_invalid_duration_among_diabetes =
      sum(diabetes_present & is.na(diabetes_duration_cat)),
    missing_alcohol_cat = sum(is.na(alcohol_cat)),
    missing_prenonhdlcholesterol = sum(is.na(prenonhdlcholesterol)),
    missing_imd = sum(is.na(imd_group)),
    missing_follow_up = sum(is.na(follow_up_years)),
    .groups = "drop"
  )

print(missing_data_table, n = Inf, width = Inf)

saveRDS(missing_data_table, file.path(output_dir, paste0(today, "_missing_data.rds")))

dementia_concordance <- with(
  combined_2024,
  table(
    `Post-index dementia code` = factor(
      !is.na(post_index_date_first_alldementia),
      levels = c(FALSE, TRUE),
      labels = c("Absent", "Present")
    ),
    `Post-index dementia medication` = factor(
      !is.na(post_index_date_first_dementia_medications),
      levels = c(FALSE, TRUE),
      labels = c("Absent", "Present")
    )
  )
)

dementia_concordance_df <- data.frame(
  `Post-index dementia code` = rownames(dementia_concordance),
  `Medication absent`  = as.integer(dementia_concordance[, "Absent"]),
  `Medication present` = as.integer(dementia_concordance[, "Present"]),
  check.names = FALSE
)

saveRDS(dementia_concordance_df, file.path(output_dir, paste0(today, "_dementia_concordance.rds")))


# Keep the report tables together and select them using the cohort filename.
saveRDS(list(overall = summary_table, by_cause = baseline_by_cause,
             missing = missing_data_table, concordance = dementia_concordance_df,
             cohort = basename(cohort_file), records = nrow(combined_2024)),
        file.path(output_dir, paste0(basename(cohort_file), "_baseline.rds")))

library(dplyr)
library(ggplot2)
library(survival)

# Preferences - may need to change input file when dataset updated

endpoint <- "diagnosis_or_medication" # use either (dementia) "diagnosis_only" or "diagnosis_or_medication"
cohort_file <- "C:/Users/rk535/OneDrive - University of Exeter/CPRD/2024/Raw data/18112026_combined_ckd_cohort_dm.Rda"
output_dir <- "C:/Users/rk535/OneDrive/1 - PhD/Data Science/CPRD/Github clone/CPRDKidneyFailureCognitive/CPRD-RobertK-CKD-cohort/Outputs/R tables"

save_output <- function(object, name) {
  saveRDS(object, file.path(output_dir, paste0("dementia_", endpoint, "_", name, ".rds")))
}

# Load the cohort
cohort_objects <- new.env()
loaded_names <- load(cohort_file, envir = cohort_objects)
if ("combined_2024" %in% loaded_names) {
  combined_2024 <- cohort_objects$combined_2024
} else if (length(loaded_names) == 1L) {
  combined_2024 <- cohort_objects[[loaded_names]]
} else {
  stop("The Rda contains multiple objects and none is named combined_2024.")
}
rm(cohort_objects)

# Each row is a patient-index record. A patient can contribute at multiple dates.
date_vars <- c(
  "index_date", "gp_end_date", "hes_end_date", "death_date",
  "earliest_all_dementia", "pre_index_date_earliest_alldementia",
  "pre_index_date_latest_dementia_medications", "post_index_date_first_alldementia",
  "post_index_date_first_dementia_medications"
)
flag_vars <- c(
  "pre_index_date_hypertension", "pre_index_date_efi_hearing_impairment",
  "pre_index_date_efi_visual_impairment", "pre_index_date_stroke", "pre_index_date_tia"
)
sociodemographic <- c("index_date_age", "gender", "ethnicity_5cat", "imd_decile")
risk_factors <- c(
  "pre_index_date_hypertension", "pre_index_hearing_impairment",
  "pre_index_visual_impairment", "pre_index_date_stroke_TIA", "alcohol_cat",
  "qrisk2_smoking_cat", "diabetes_duration_cat"
)

required <- c(date_vars, flag_vars, sociodemographic, "patid", "is_case",
              "qrisk2_smoking_cat", "diabetes_duration_cat")
missing_cols <- setdiff(required, names(combined_2024))
if (length(missing_cols)) stop("Missing cohort columns: ", paste(missing_cols, collapse = ", "))

# Only 1 denotes a recorded condition. Accept 0/1, their factor/character
# equivalents, and logicals. Stop on actual dates or unexpected codes.
recorded_flag <- function(x, column) {
  if (inherits(x, c("Date", "POSIXt"))) stop(column, " contains dates. Check the input flag.")
  if (is.logical(x)) x <- as.integer(x)
  value <- as.character(x)
  if (any(!is.na(value) & !(value %in% c("0", "1")))) {
    stop(column, " contains values other than 0, 1 or NA. Check the input flag.")
  }
  as.integer(!is.na(value) & value == "1")
}

combined_summary <- combined_2024 %>%
  select(all_of(unique(required))) %>%
  mutate(across(all_of(date_vars), as.Date)) %>%
  filter(is.na(pre_index_date_earliest_alldementia),
         is.na(pre_index_date_latest_dementia_medications)) %>%
  mutate(
    across(all_of(flag_vars), ~ recorded_flag(.x, cur_column())),
    pre_index_hearing_impairment = pre_index_date_efi_hearing_impairment,
    pre_index_visual_impairment = pre_index_date_efi_visual_impairment,
    pre_index_date_stroke_TIA = as.integer(pre_index_date_stroke == 1L | pre_index_date_tia == 1L),
    is_case = factor(is_case, levels = c(0, 1)),
    gender = factor(gender),
    # Retain existing model coding/reference levels for the remaining predictors.
    # Either diagnosis field can supply the earliest recorded diagnosis.
    diagnosis_date = pmin(earliest_all_dementia, post_index_date_first_alldementia, na.rm = TRUE),
    dementia_date = if (endpoint == "diagnosis_only") diagnosis_date else
      pmin(diagnosis_date, post_index_date_first_dementia_medications, na.rm = TRUE),
    censor_date = pmin(gp_end_date, hes_end_date)
  )

# Require both administrative end dates. The selected endpoint and death must
# occur strictly after index. Events on the last observed day count.
competing_data <- combined_summary %>%
  filter(!is.na(index_date), !is.na(censor_date), censor_date > index_date,
         is.na(dementia_date) | dementia_date > index_date,
         is.na(death_date) | death_date > index_date,
         !is.na(is_case)) %>%
  mutate(
    end_date = pmin(dementia_date, death_date, censor_date, na.rm = TRUE),
    # Preserve the original priority on same-day dementia and death.
    event_status = case_when(
      !is.na(dementia_date) & dementia_date == end_date ~ 1L,
      !is.na(death_date) & death_date == end_date ~ 2L,
      TRUE ~ 0L
    ),
    event_type = factor(event_status, levels = 0:2, labels = c("Censored", "Dementia", "Death")),
    follow_up_years = as.numeric(end_date - index_date) / 365.25,
    # All-cause mortality follow-up continues after a dementia event.
    death_observed = !is.na(death_date) & death_date <= censor_date,
    mortality_years = as.numeric(pmin(death_date, censor_date, na.rm = TRUE) - index_date) / 365.25,
    record_id = row_number()
  )

# Plots use all eligible records. All Cox models use the same complete cases.
model_data <- competing_data %>%
  filter(if_all(all_of(c("patid", sociodemographic, risk_factors)), ~ !is.na(.x)))

record_counts <- tibble(
  stage = c("Original cohort", "After pre-index exclusions", "Eligible for plots", "Common Cox sample"),
  records = c(nrow(combined_2024), nrow(combined_summary), nrow(competing_data), nrow(model_data))
)
print(record_counts)
save_output(record_counts, "cohort_counts")

event_counts <- bind_rows(
  mutate(select(competing_data, is_case, event_status, death_observed), sample = "Plots"),
  mutate(select(model_data, is_case, event_status, death_observed), sample = "Cox models")
) %>%
  group_by(sample, is_case) %>%
  summarise(records = n(), dementia = sum(event_status == 1L),
            death_before_dementia = sum(event_status == 2L), censored = sum(event_status == 0L),
            all_deaths = sum(death_observed), .groups = "drop")
print(event_counts)
save_output(event_counts, "event_counts")

# Unadjusted curves ----------------------------------------------------------
# Use patient-index records as the analysis unit, as in the supplied model.
# Plot point estimates only. Add the origin explicitly for both groups.
if (n_distinct(competing_data$is_case) != 2L) stop("Both CKD groups are required for plotting.")
curve_data <- function(fit, probability) {
  groups <- sub("^is_case=", "", names(fit$strata))
  points <- tibble(group = rep(groups, as.integer(fit$strata)), time = fit$time,
                   probability = as.numeric(probability))
  bind_rows(tibble(group = groups, time = 0, probability = 0), points) %>%
    mutate(group = factor(group, levels = c("0", "1"), labels = c("Matched controls", "Advanced CKD")))
}
curve_plot <- function(points, y_label) {
  ggplot(points, aes(time, probability, colour = group)) +
    geom_step(direction = "hv", linewidth = 0.8) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
    scale_colour_manual(values = c("Matched controls" = "#0072B2", "Advanced CKD" = "#D55E00")) +
    labs(x = "Years since index date", y = y_label, colour = NULL) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "bottom")
}

km_dementia <- survfit(Surv(follow_up_years, event_status == 1L) ~ is_case,
                       data = competing_data, se.fit = FALSE)
p_km_dementia <- curve_plot(curve_data(km_dementia, 1 - km_dementia$surv), "Dementia (1 − KM)")
save_output(p_km_dementia, "km_dementia")

km_death <- survfit(Surv(mortality_years, death_observed) ~ is_case,
                    data = competing_data, se.fit = FALSE)
p_km_death <- curve_plot(curve_data(km_death, 1 - km_death$surv), "All-cause mortality (1 − KM)")
save_output(p_km_death, "km_death")

aj <- survfit(Surv(follow_up_years, event_type) ~ is_case, data = competing_data,
              id = record_id, se.fit = FALSE)
p_cif <- curve_plot(curve_data(aj, aj$pstate[, match("Dementia", aj$states)]),
                    "Cumulative incidence of dementia")
save_output(p_cif, "cif_dementia")

# Cause-specific Cox models --------------------------------------------------
# Death before dementia ends time at risk. All four models retain the original
# unweighted specification, Efron ties and patient-clustered robust SEs.
fit_cox <- function(adjust_for, keep_x = FALSE) {
  f <- reformulate(c("is_case", adjust_for), response = "Surv(follow_up_years, event_status == 1L)")
  coxph(f, data = model_data, cluster = patid, robust = TRUE, ties = "efron",
        x = keep_x, na.action = na.fail)
}
cox_table <- function(fit) {
  s <- summary(fit)
  tibble(predictor = rownames(s$coefficients),
         hazard_ratio = unname(s$conf.int[, "exp(coef)"]),
         lower_95_CI = unname(s$conf.int[, "lower .95"]),
         upper_95_CI = unname(s$conf.int[, "upper .95"]),
         p_value = unname(s$coefficients[, "Pr(>|z|)"]))
}

cox_unadjusted <- cox_table(fit_cox(character(0)))
save_output(cox_unadjusted, "cox_unadjusted")

cox_sociodemographic <- cox_table(fit_cox(sociodemographic))
save_output(cox_sociodemographic, "cox_sociodemographic")

cox_risk_factors <- cox_table(fit_cox(risk_factors))
save_output(cox_risk_factors, "cox_risk_factors")

dementia_cox <- fit_cox(c(sociodemographic, risk_factors), keep_x = TRUE)
cox_results <- cox_table(dementia_cox)
save_output(cox_results, "cox_full")
print(cox_results, width = Inf, n = Inf)

# Full-model proportional-hazards check. The object supports plot(ph_check)
# interactively, or plot(ph_check["is_case"]) for CKD status alone.
ph_check <- cox.zph(dementia_cox)
print(ph_check)
save_output(ph_check, "ph_check")

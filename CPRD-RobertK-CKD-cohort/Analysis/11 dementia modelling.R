library(dplyr)
library(ggplot2)
library(survival)
library(patchwork)

# Preferences - may need to change input file when dataset updated

cohort_file <- "C:/Users/rk535/OneDrive - University of Exeter/CPRD/2024/Raw data/21122026_combined_ckd_cohort.Rda"
endpoint <- "diagnosis_or_medication" # use either (dementia) "diagnosis_only" or "diagnosis_or_medication"
max_follow_up_years <- Inf # use Inf for full follow-up, or a finite number of years such as 5L
output_suffix <- if (is.infinite(max_follow_up_years)) {"_full_followup"} else {paste0("_", max_follow_up_years, "y")}
output_dir <- "C:/Users/rk535/OneDrive/1 - PhD/Data Science/CPRD/Github clone/CPRDKidneyFailureCognitive/CPRD-RobertK-CKD-cohort/Outputs/R tables"
risk_table_interval <- 2      # years between number-at-risk columns

summary_years <- c(1, 5, 10)
summary_years <- summary_years[summary_years <= max_follow_up_years]
stopifnot(endpoint %in% c("diagnosis_only", "diagnosis_or_medication"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

save_output <- function(object, name) {

  outcome_prefix <- if (outcome == "alldementia") {
    ""
  } else {
    paste0(outcome, "_")
  }

  filename <- paste0(
    "dementia_", endpoint, "_", outcome_prefix,
    name, output_suffix, ".rds"
  )

  saveRDS(object, file.path(output_dir, filename))
}

# Load the cohort
load(cohort_file)

# Extract existing CKD cause group factor levels
cause_levels <- levels(combined_2024$advanced_ckd_cause_group)

# Each row is a patient-index record. A patient can contribute at multiple dates.
date_vars <- c(
  "index_date", "gp_end_date", "hes_end_date", "death_date",
  "earliest_all_dementia", "pre_index_date_earliest_alldementia",
  "pre_index_date_latest_dementia_medications", "post_index_date_first_alldementia",
  "post_index_date_first_dementia_medications", "post_index_date_first_alzheimers", "post_index_date_first_vascular_dementia"
)
flag_vars <- c(
  "pre_index_date_hypertension", "pre_index_date_efi_hearing_impairment",
  "pre_index_date_efi_visual_impairment", "pre_index_date_stroke_tia", 
  "pre_index_date_depression_all", "pre_index_date_tbi", "high_ldl_combined"
)

sociodemographic <- c("index_date_age", "gender", "ethnicity_5cat", "imd_quintile")

risk_factors <- c("index_date_age", "bmi_cat", "hypertension_duration_cat", "pre_index_date_efi_hearing_impairment",
  "pre_index_date_efi_visual_impairment", "pre_index_date_stroke_tia", "alcohol_cat",
  "smoking_cat_for_model", "diabetes_duration_cat", "pre_index_date_depression_all",
  "pre_index_date_tbi", "high_ldl_combined")

# Placeholder subset for playing around

for_modification <- c("index_date_age")

# Full list of covariates for the final model

full <- c("index_date_age", "gender", "ethnicity_5cat", "imd_quintile", "bmi_cat",
  "hypertension_duration_cat", "pre_index_date_efi_hearing_impairment",
  "pre_index_date_efi_visual_impairment", "pre_index_date_stroke_tia",
  "alcohol_cat", "smoking_cat_for_model", "diabetes_duration_cat",
  "pre_index_date_depression_all", "pre_index_date_tbi", "high_ldl_combined")

required <- c(date_vars, flag_vars, sociodemographic, risk_factors, "patid", "is_case", "advanced_ckd_subgroup", "advanced_ckd_cause_group")
missing_cols <- setdiff(required, names(combined_2024))
if (length(missing_cols)) stop("Missing cohort columns: ", paste(missing_cols, collapse = ", "))

combined_summary <- combined_2024 %>%
  select(all_of(unique(required))) %>%
  mutate(across(all_of(date_vars), as.Date)) %>%
  filter(is.na(pre_index_date_earliest_alldementia),
         is.na(pre_index_date_latest_dementia_medications)) %>%
  mutate(
    across(all_of(flag_vars), ~ as.integer(.x %in% 1L)),
    is_case = factor(is_case, levels = c(0, 1)),
    gender = factor(gender),
    # Combine dialysis modalities for subgroup modelling
    advanced_ckd_subgroup = case_when(
      advanced_ckd_subgroup %in% c(
        "haemodialysis",
        "peritoneal_dialysis"
      ) ~ "dialysis",
      TRUE ~ as.character(advanced_ckd_subgroup)
    ),
    advanced_ckd_subgroup = factor(
      advanced_ckd_subgroup,
      levels = c(
        "control",
        "ckd4",
        "ckd5_nokrt",
        "dialysis",
        "transplant"
      )
    ),    
    # Unorder diabetes factor
    diabetes_duration_cat = relevel(factor(diabetes_duration_cat, ordered = FALSE), ref = "No diabetes"),
    # Retain existing model coding/reference levels for the remaining predictors.
    # Either diagnosis field can supply the earliest recorded diagnosis.
    diagnosis_date = pmin(earliest_all_dementia, post_index_date_first_alldementia, na.rm = TRUE),
    dementia_date = if (endpoint == "diagnosis_only") diagnosis_date else
      pmin(diagnosis_date, post_index_date_first_dementia_medications, na.rm = TRUE),
    censor_date = pmin(gp_end_date, hes_end_date),
    censor_date = if (is.finite(max_follow_up_years)) {
      pmin(censor_date, lubridate::add_with_rollback(index_date, lubridate::years(max_follow_up_years)))} else {
        censor_date
      }
  )

# Define outcomes for separate analyses

outcome_dates <- c(
  alldementia = "dementia_date",
  alzheimers = "post_index_date_first_alzheimers",
  vascular = "post_index_date_first_vascular_dementia"
)

for (outcome in names(outcome_dates)) {

  message("Running analysis for: ", outcome)

  outcome_column <- outcome_dates[[outcome]]

  outcome_label <- c(alldementia = "dementia",
                     alzheimers  = "Alzheimer's dementia",
                     vascular    = "vascular dementia")[[outcome]]

# Require both administrative end dates. The selected endpoint and death must
# occur strictly after index. Events on the last observed day count.
competing_data <- combined_summary %>%
  filter(is.na(diagnosis_date) | diagnosis_date > index_date) %>%
  mutate(dementia_date = .data[[outcome_column]]) %>%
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
group_colours <- c("Matched controls" = "#0072B2", "Advanced CKD" = "#D55E00")

curve_data <- function(fit, probability, lower = NULL, upper = NULL) {
  groups <- sub("^is_case=", "", names(fit$strata))
  n_rows <- length(fit$time)
  points <- tibble(group = rep(groups, as.integer(fit$strata)), time = fit$time,
                   probability = as.numeric(probability),
                   lower = if (is.null(lower)) rep(NA_real_, n_rows) else as.numeric(lower),
                   upper = if (is.null(upper)) rep(NA_real_, n_rows) else as.numeric(upper))
  if (!is.null(lower)) {
    # CI limits can be undefined while the estimate is still 0
    points <- mutate(points, lower = coalesce(lower, probability),
                     upper = coalesce(upper, probability))
  }
  origin <- tibble(group = groups, time = 0, probability = 0,
                   lower = if (is.null(lower)) NA_real_ else 0,
                   upper = if (is.null(upper)) NA_real_ else 0)
  bind_rows(origin, points) %>%
    mutate(group = factor(group, levels = c("0", "1"), labels = c("Matched controls", "Advanced CKD")))
}

# Duplicate each change point so the confidence band steps with the curve
step_ribbon <- function(points) {
  points <- points %>%
    arrange(group, time) %>%
    group_by(group) %>%
    mutate(prev_lower = lag(lower), prev_upper = lag(upper)) %>%
    ungroup()
  bind_rows(
    points %>% filter(!is.na(prev_lower)) %>%
      transmute(group, time, lower = prev_lower, upper = prev_upper, step = 0L),
    points %>% transmute(group, time, lower, upper, step = 1L)
  ) %>%
    arrange(group, time, step)
}

# Records still under follow-up at each time (same definition as the summary tables)
risk_counts <- function(follow_up, times) {
  bind_rows(lapply(c("0", "1"), function(code) {
    t_g <- follow_up[competing_data$is_case == code]
    tibble(group = code, time = times,
           n = vapply(times, function(t) sum(t_g >= t), integer(1)))
  })) %>%
    mutate(group = factor(group, levels = c("0", "1"), labels = c("Matched controls", "Advanced CKD")))
}

risk_plot <- function(counts, max_time, palette = group_colours) {
  ggplot(counts, aes(time, group, label = prettyNum(n, big.mark = ","), colour = group)) +
    geom_text(size = 3, show.legend = FALSE) +
    scale_colour_manual(values = palette) +
    scale_x_continuous(breaks = unique(counts$time)) +
    scale_y_discrete(limits = rev) +
    coord_cartesian(xlim = c(0, max_time), clip = "off") +
    labs(x = NULL, y = NULL, title = "Number at risk") +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(),
          plot.title = element_text(size = 10))
}

curve_plot <- function(points, y_label, counts = NULL, palette = group_colours) {
  max_time <- max(points$time)
  breaks <- if (is.null(counts)) waiver() else unique(counts$time)
  p <- ggplot(points, aes(time, probability, colour = group))
  if (any(!is.na(points$lower))) {
    p <- p + geom_ribbon(data = step_ribbon(points),
                         aes(x = time, ymin = lower, ymax = upper, fill = group),
                         inherit.aes = FALSE, alpha = 0.2, colour = NA)
  }
  p <- p +
    geom_step(direction = "hv", linewidth = 0.8) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
    scale_x_continuous(breaks = breaks) +
    scale_colour_manual(values = palette) +
    scale_fill_manual(values = palette) +
    coord_cartesian(xlim = c(0, max_time)) +
    labs(x = "Years since index date", y = y_label, colour = NULL, fill = NULL) +
    theme_minimal(base_size = 12) +
    theme(legend.position = if (is.null(counts)) "bottom" else "top")
  if (is.null(counts)) return(p)
  p / risk_plot(counts, max_time, palette) + plot_layout(heights = c(4, length(palette) / 2))
}

# Save a plot and estimates at the chosen years. The risk set includes
# events and censorings on the landmark day. Omit estimates beyond follow-up.
save_curve <- function(fit, probability, follow_up, name, y_label,
                       lower = NULL, upper = NULL, risk_table = TRUE) {
  points <- curve_data(fit, probability, lower, upper)
  counts <- if (risk_table) {
    risk_counts(follow_up, seq(0, floor(max(follow_up)), by = risk_table_interval))
  } else NULL
  save_output(curve_plot(points, y_label, counts), name)
  estimates <- bind_rows(lapply(levels(points$group), function(g) {
    curve <- points[points$group == g, ]
    group_code <- if (g == "Advanced CKD") "1" else "0"
    times <- follow_up[competing_data$is_case == group_code]
    at_risk <- vapply(summary_years, function(t) sum(times >= t), integer(1))
    idx <- findInterval(summary_years, curve$time)
    tibble(group = g, years = summary_years, at_risk = at_risk,
           probability = if_else(at_risk > 0L, curve$probability[idx], NA_real_),
           lower = if_else(at_risk > 0L, curve$lower[idx], NA_real_),
           upper = if_else(at_risk > 0L, curve$upper[idx], NA_real_))
  }))
  save_output(estimates, paste0(name, "_summary"))
}

km_dementia <- survfit(Surv(follow_up_years, event_status == 1L) ~ is_case,
                       data = competing_data,
                       cluster = patid, robust = TRUE, conf.type = "log-log")
save_curve(km_dementia, 1 - km_dementia$surv, competing_data$follow_up_years,
           "km_dementia", paste0("Recorded ", outcome_label, " (1 − KM)"),
           lower = 1 - km_dementia$upper,   # see "Why the limits swap" below
           upper = 1 - km_dementia$lower)

km_death <- survfit(Surv(mortality_years, death_observed) ~ is_case,
                    data = competing_data,
                    cluster = patid, robust = TRUE, conf.type = "log-log")
save_curve(km_death, 1 - km_death$surv, competing_data$mortality_years,
           "km_death", "All-cause mortality (1 − KM)",
           lower = 1 - km_death$upper,
           upper = 1 - km_death$lower)

# Robust (infinitesimal jackknife) variance clustered on patid, matching the Cox
# models; logit-transformed pointwise 95% CIs stay within 0 to 1.
aj <- survfit(Surv(follow_up_years, event_type) ~ is_case, data = competing_data,
              id = record_id, cluster = patid, conf.type = "logit")
k <- match("Dementia", aj$states)
save_curve(aj, aj$pstate[, k], competing_data$follow_up_years,
           "cif_dementia", paste0("Cumulative incidence of ", outcome_label),
           lower = aj$lower[, k], upper = aj$upper[, k])

# Cause-specific Cox models --------------------------------------------------
# Death before dementia ends time at risk. All four models retain the original
# unweighted specification, Efron ties and patient-clustered robust SEs.
fit_cox <- function(adjust_for, keep_x = FALSE, exposure = "is_case") {
  f <- reformulate(c(exposure, adjust_for), response = "Surv(follow_up_years, event_status == 1L)")
  coxph(f, data = model_data, cluster = patid, robust = TRUE, ties = "efron",
        x = keep_x, na.action = na.fail)
}

coeff_names <- c(
  "is_case1"                      = "Advanced CKD (vs control)",
  "index_date_age"                = "Age at index (per year)",
  "bmi_cat<20"                    = "BMI <20 (vs 20–25)",
  "bmi_cat25-30"                  = "BMI 25–30 (vs 20–25)",
  "bmi_cat30-40"                  = "BMI 30–40 (vs 20–25)",
  "bmi_cat40+"                    = "BMI ≥40 (vs 20–25)",
  "bmi_catMissing"                = "BMI missing (vs 20–25)",
# "pre_index_date_hypertension"   = "Hypertension",
  "pre_index_date_efi_hearing_impairment"  = "Hearing impairment",
  "pre_index_date_efi_visual_impairment"   = "Visual impairment",
  "pre_index_date_stroke_tia"     = "Previous stroke or TIA",
  "alcohol_catWithin limits"      = "Alcohol use within recommended limits (vs none)",
  "alcohol_catExcess"             = "Alcohol use above recommended limits (vs none)",
  "alcohol_catHarmful"            = "Previous harmful alcohol use (vs none)",
  "alcohol_catMissing"            = "Missing alcohol use (vs none)",
  "smoking_cat_for_model1"        = "Ex-smoker (vs never)",
  "smoking_cat_for_model2"        = "Light smoker (vs never)",
  "smoking_cat_for_model3"        = "Moderate smoker (vs never)",
  "smoking_cat_for_model4"        = "Heavy smoker (vs never)",
  "smoking_cat_for_modelUnknown"  = "Missing smoking status (vs never)",
  "gender2"                       = "Female (vs male)",
  "ethnicity_5cat1"               = "South Asian (vs White)",
  "ethnicity_5cat2"               = "Black (vs White)",
  "ethnicity_5cat3"               = "Other ethnicity (vs White)",
  "ethnicity_5cat4"               = "Mixed ethnicity (vs White)",
  "ethnicity_5catMissing"         = "Missing ethnicity (vs White)",
  "imd_quintile"                  = "IMD quintile (per quintile increase)",
  "diabetes_duration_cat0-2"      = "Diabetes duration 0-2 years (vs no diabetes)",
  "diabetes_duration_cat2-5"      = "Diabetes duration 2-5 years (vs no diabetes)",
  "diabetes_duration_cat5-10"     = "Diabetes duration 5-10 years (vs no diabetes)",
  "diabetes_duration_cat10-20"    = "Diabetes duration 10-20 years (vs no diabetes)",
  "diabetes_duration_cat20+"      = "Diabetes duration 20+ years (vs no diabetes)",
  "hypertension_duration_cat0-5"  = "Hypertension duration 0-5 years (vs no hypertension)",
  "hypertension_duration_cat5-10" = "Hypertension duration 5-10 years (vs no hypertension)",
  "hypertension_duration_cat10-20" = "Hypertension duration 10-20 years (vs no hypertension)",
  "hypertension_duration_cat20+"   = "Hypertension duration 20+ years (vs no hypertension)",
  "pre_index_date_depression_all" = "History of depression",
  "pre_index_date_tbi"            = "History of traumatic brain injury",
  "high_ldl_combined"             = "High LDL cholesterol",
  "advanced_ckd_subgroupckd4"     = "CKD stage 4 (vs control)",
  "advanced_ckd_subgroupckd5_nokrt"           = "CKD stage 5 without KRT (vs control)",
  "advanced_ckd_subgroupdialysis" = "Dialysis (vs control)",
  "advanced_ckd_subgrouptransplant"           = "Kidney transplant (vs control)"
)

cox_table <- function(fit) {
  s <- summary(fit)
  terms <- rownames(s$coefficients)
  tibble(
    predictor = coalesce(unname(coeff_names[terms]), terms),
    hazard_ratio = unname(s$conf.int[, "exp(coef)"]),
    lower_95_CI  = unname(s$conf.int[, "lower .95"]),
    upper_95_CI  = unname(s$conf.int[, "upper .95"]),
    p_value     = unname(s$coefficients[, "Pr(>|z|)"])
  )
}

# Build plots from the coefficient tables so Quarto need not load a fitted model.
forest_plot <- function(results) {
  results <- results %>%
    mutate(label = if_else(predictor == "is_case1", "Advanced CKD (vs control)", predictor),
           label = factor(label, levels = rev(label)))
  ggplot(results, aes(x = hazard_ratio, y = label)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55") +
    geom_segment(aes(x = lower_95_CI, xend = upper_95_CI, yend = label)) +
    geom_point() +
    scale_x_log10() +
    labs(x = "Cause-specific hazard ratio (95% CI)", y = NULL) +
    theme_minimal(base_size = 11)
}

save_cox <- function(fit, name) {
  results <- cox_table(fit)
  save_output(results, name)
  save_output(forest_plot(results), paste0(name, "_plot"))
  invisible(results)
}

unadjusted_cox <- fit_cox(character(0), keep_x = TRUE)
save_cox(unadjusted_cox, "cox_unadjusted")
ph_check_unadjusted <- cox.zph(unadjusted_cox)
print(ph_check_unadjusted)
save_output(ph_check_unadjusted, "ph_check_unadjusted")
save_cox(fit_cox(sociodemographic), "cox_sociodemographic")
save_cox(fit_cox(risk_factors), "cox_risk_factors")
for_modification_cox <- fit_cox(for_modification, keep_x = TRUE)
save_cox(for_modification_cox, "cox_for_modification")
ph_check_for_modification <- cox.zph(for_modification_cox)
print(ph_check_for_modification)
save_output(ph_check_for_modification, "ph_check_for_modification")

dementia_cox <- fit_cox(c(full), keep_x = TRUE)
cox_results <- save_cox(dementia_cox, "cox_full")
print(cox_results, width = Inf, n = Inf)

# Full-model proportional-hazards check. The object supports plot(ph_check)
# interactively, or plot(ph_check["is_case"]) for CKD status alone.
ph_check <- cox.zph(dementia_cox)
print(ph_check)
save_output(ph_check, "ph_check")

# Advanced CKD subgroup analysis ----------------------------------------------------------

save_cox(fit_cox(character(0), exposure = "advanced_ckd_subgroup"),
  "cox_subgroup_unadjusted"
)

save_cox(fit_cox(sociodemographic, exposure = "advanced_ckd_subgroup"),
  "cox_subgroup_sociodemographic"
)

save_cox(fit_cox(risk_factors, exposure = "advanced_ckd_subgroup"),
  "cox_subgroup_risk_factors"
)

dementia_cox_subgroup <- fit_cox(full,
  keep_x = TRUE,
  exposure = "advanced_ckd_subgroup"
)

cox_results_subgroup <- save_cox(dementia_cox_subgroup,
  "cox_subgroup_full"
)

print(cox_results_subgroup, width = Inf, n = Inf)

# Proportional hazards check
ph_check_subgroup <- cox.zph(dementia_cox_subgroup)

print(ph_check_subgroup)

save_output(ph_check_subgroup, "ph_check_subgroup")

# CKD cause groups, all-cause dementia only. No duration requirement in this sample.
if (outcome == "alldementia") {
  cause_risk <- setdiff(risk_factors, "diabetes_duration_cat")
  cause_full <- setdiff(full, "diabetes_duration_cat")
  cause_models <- list(unadjusted = character(), sociodemographic = sociodemographic,
                       risk_factors = cause_risk, full = cause_full)
  cause_data <- competing_data %>%
    filter(if_all(all_of(unique(c("patid", unlist(cause_models)))), ~ !is.na(.x)))
  stopifnot(all(table(cause_data$advanced_ckd_cause_group) > 0))

  count_cause <- function(d, sample_name) {
    d %>% group_by(advanced_ckd_cause_group) %>%
      summarise(Sample = sample_name, Records = n(), Patients = n_distinct(patid),
                Dementia = sum(event_status == 1L), Death = sum(event_status == 2L),
                Censored = sum(event_status == 0L), .groups = "drop")
  }
  cause_counts <- bind_rows(count_cause(competing_data, "Curves"),
                            count_cause(cause_data, "Cox"))
  print(cause_counts)
  save_output(cause_counts, "cause_counts")

  cause_palette <- setNames(c("#0072B2", "#009E73", "#D55E00", "#8053A3"), cause_levels)
  save_cause_curve <- function(fit, follow, name, label, state = NULL) {
    groups <- sub("^[^=]*=", "", names(fit$strata))
    stopifnot(setequal(groups, cause_levels))
    prob <- if (is.null(state)) 1 - fit$surv else fit$pstate[, state]
    lo <- if (is.null(state)) 1 - fit$upper else fit$lower[, state]
    hi <- if (is.null(state)) 1 - fit$lower else fit$upper[, state]
    pts <- bind_rows(tibble(group = groups, time = 0, probability = 0, lower = 0, upper = 0),
                     tibble(group = rep(groups, fit$strata), time = fit$time,
                            probability = prob, lower = lo, upper = hi)) %>%
      mutate(group = factor(group, levels = cause_levels))
    times <- split(follow, competing_data$advanced_ckd_cause_group)
    risk <- function(t) bind_rows(lapply(cause_levels, function(g) {
      tibble(group = factor(g, levels = cause_levels), time = t,
             n = vapply(t, function(y) sum(times[[g]] >= y), integer(1)))
    }))
    counts <- risk(seq(0, floor(max(follow)), by = risk_table_interval))
    save_output(curve_plot(pts, label, counts, cause_palette), name)
    estimates <- bind_rows(lapply(cause_levels, function(g) {
      z <- pts[pts$group == g, ]
      ix <- findInterval(summary_years, z$time)
      ix[summary_years > max(times[[g]])] <- NA_integer_
      tibble(group = g, years = summary_years, probability = z$probability[ix],
             lower = z$lower[ix], upper = z$upper[ix])
    }))
    estimates$at_risk <- risk(summary_years)$n
    save_output(estimates, paste0(name, "_summary"))
  }

  cause_km <- survfit(Surv(follow_up_years, event_status == 1L) ~ advanced_ckd_cause_group,
                      data = competing_data, cluster = patid, robust = TRUE, conf.type = "log-log")
  save_cause_curve(cause_km, competing_data$follow_up_years, "cause_km", "Dementia (1 - KM)")
  cause_mort <- survfit(Surv(mortality_years, death_observed) ~ advanced_ckd_cause_group,
                        data = competing_data, cluster = patid, robust = TRUE, conf.type = "log-log")
  save_cause_curve(cause_mort, competing_data$mortality_years, "cause_mortality", "Mortality (1 - KM)")
  cause_aj <- survfit(Surv(follow_up_years, event_type) ~ advanced_ckd_cause_group,
                      data = competing_data, id = record_id, cluster = patid, conf.type = "logit")
  save_cause_curve(cause_aj, competing_data$follow_up_years, "cause_aj",
                   "Cumulative incidence of dementia", match("Dementia", cause_aj$states))

  # Difference of two log HRs from the same fit, using the patient-clustered covariance.
  cause_terms <- paste0("advanced_ckd_cause_group", cause_levels[-1])
  cause_comparisons <- function(fit) {
    b <- coef(fit)[cause_terms]
    V <- vcov(fit)[cause_terms, cause_terms, drop = FALSE]
    L <- rbind(diag(3), c(-1, 1, 0))
    beta <- drop(L %*% b)
    se <- sqrt(diag(L %*% V %*% t(L)))
    stopifnot(all(is.finite(beta)), all(is.finite(se)), all(se > 0))
    tibble(predictor = c(paste(cause_levels[-1], "vs control"),
                         "Presumed diabetic nephropathy vs renal-limited"),
           hazard_ratio = exp(beta), lower_95_CI = exp(beta - qnorm(.975) * se),
           upper_95_CI = exp(beta + qnorm(.975) * se),
           p_value = 2 * pnorm(-abs(beta / se)))
  }
  direct_results <- list()
  for (key in names(cause_models)) {
    fm <- reformulate(c("advanced_ckd_cause_group", cause_models[[key]]),
                      response = "Surv(follow_up_years, event_status == 1L)")
    fit_cause <- coxph(fm, data = cause_data, cluster = patid, robust = TRUE,
                       ties = "efron", x = TRUE, na.action = na.fail)
    comparisons <- cause_comparisons(fit_cause)
    direct_results[[key]] <- comparisons[4, ]
    prefix <- paste0("cause_cox_", key)
    save_output(comparisons, prefix)
    save_output(forest_plot(comparisons), paste0(prefix, "_plot"))
    adjusted_terms <- cox_table(fit_cause)[!names(coef(fit_cause)) %in% cause_terms, ]
    save_output(adjusted_terms, paste0(prefix, "_covariates"))
    zph <- cox.zph(fit_cause, terms = TRUE)
    save_output(zph$table, paste0(prefix, "_ph"))
  }
  direct <- bind_rows(direct_results)
  direct$predictor <- c("1. Unadjusted", "2. Sociodemographic", "3. Age and risk factors",
                        "4. Fully adjusted")
  print(direct)
  save_output(direct, "cause_direct")
  save_output(basename(cohort_file), "cause_source")
  rm(cause_data, fit_cause, cause_km, cause_mort, cause_aj, zph)
}

} # End of outcome loop

# Render the Quarto report with the specified parameters. The report will read the saved RDS files.
quarto::quarto_render(
  input = file.path(dirname(output_dir), "Analysis outputs.qmd"),
  output_format = "html",
  output_file = paste0(format(Sys.Date(), "%Y%m%d"),"dementia_cause_", endpoint, output_suffix, ".html"),
  execute_params = list(
    report_endpoint = endpoint,
    report_suffix   = output_suffix
  )
)
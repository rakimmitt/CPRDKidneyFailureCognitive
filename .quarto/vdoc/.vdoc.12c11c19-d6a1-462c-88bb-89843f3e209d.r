#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#| eval: false
#| label: matching-setup
#| include: false
library(ggplot2)
matching_dir <- "C:/Users/rk535/OneDrive/1 - PhD/Data Science/CPRD/Github clone/CPRDKidneyFailureCognitive/CPRD-RobertK-CKD-cohort/Outputs/R tables"
matching_suffix <- "pen1_eGFR60+_no_dementia_exclusion"   # no leading underscore

read_matching <- function(source) {
  path <- file.path(matching_dir, paste0("matching_", source, "_", matching_suffix, "_quality.rds"))
  if (!file.exists(path)) stop("Missing matching output: ", path, ". Re-run the 01d script for this environment.")
  readRDS(path)
}

matching_dm    <- read_matching("diabetes_2024")
matching_nondm <- read_matching("nondiabetes_2024")

show_matching_tables <- function(q) {
  op <- options(knitr.kable.NA = ""); on.exit(options(op))
  out <- function(title, tab, ...) {
    cat("\n\n**", title, "**\n\n", sep = "")
    print(knitr::kable(tab, ...))
    cat("\n\n")
  }
  out("Matching flow", q$overview, col.names = c("", "Value"))
  out("Controls per eligible case", q$set_sizes, digits = 1,
      col.names = c("Controls matched", "Cases", "% of eligible cases"))
  out("Re-use of control patients", q$control_reuse, digits = 1,
      col.names = c("Times used as a control", "Patients", "% of control patients", "% of control records"))
  out("Control re-use summary", q$control_reuse_summary, digits = 2,
      col.names = c("Distinct control patients", "Control records", "Mean uses",
                    "Median uses", "99th centile", "Maximum"))
  bal <- q$balance
  bal$variable[duplicated(bal$variable)] <- ""
  out("Baseline balance at matching", bal, digits = 3,
      col.names = c("Characteristic", "Category", "Advanced CKD", "Controls (records)",
                    "Controls (set-weighted)", "SMD (records)", "SMD (set-weighted)"))
  out("Balance summary", q$balance_overview, digits = 3,
      col.names = c("Terms", "Max |SMD| (records)", "Max |SMD| (set-weighted)",
                    "Mean |SMD| (records)", "Mean |SMD| (set-weighted)",
                    "|SMD| > 0.1 (records)", "|SMD| > 0.1 (set-weighted)"))
  out("Case-control pair agreement", q$pair_quality, col.names = c("Measure", "Value"))
  out("Matched versus unmatched eligible cases", q$case_status, digits = 1,
      col.names = c("Status", "Cases", "Mean age", "SD age", "% female",
                    "Mean IMD decile (observed)", "% IMD missing", "% ethnicity missing"))
}
#
#
#
#
#
#
#
#
#
#| eval: false
#| echo: false
#| results: asis
show_matching_tables(matching_dm)
#
#
#
#| eval: false
#| echo: false
#| fig-width: 8
#| fig-height: 8
#| fig-cap: "Absolute standardised mean differences at matching, diabetes cohort. Dashed line at 0.1."
print(matching_dm$love_plot)
#
#
#
#
#
#| eval: false
#| echo: false
#| results: asis
show_matching_tables(matching_nondm)
#
#
#
#| eval: false
#| echo: false
#| fig-width: 8
#| fig-height: 8
#| fig-cap: "Absolute standardised mean differences at matching, non-diabetes cohort. Dashed line at 0.1."
print(matching_nondm$love_plot)
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#| label: tbl-baseline
#| tbl-cap: "Baseline characteristics by advanced CKD and dementia status"
#| echo: false
#| warning: false
#| message: false

# Filenames will be printed by 10 baseline characteristics upon saving table

readRDS("C:\\Users\\rk535\\OneDrive\\1 - PhD\\Data Science\\CPRD\\Github clone\\CPRDKidneyFailureCognitive\\CPRD-RobertK-CKD-cohort\\Outputs\\R tables\\07122026_baseline_characteristics.rds") |>
  flextable::flextable() |>
  flextable::theme_booktabs() |>
  flextable::autofit()
#
#
#
#
#
#
#
#| label: tbl-missing
#| tbl-cap: "Missing data from baseline table"
#| echo: false
#| warning: false
#| message: false

# Filenames will be printed by 10 baseline characteristics upon saving table

readRDS("C:\\Users\\rk535\\OneDrive\\1 - PhD\\Data Science\\CPRD\\Github clone\\CPRDKidneyFailureCognitive\\CPRD-RobertK-CKD-cohort\\Outputs\\R tables\\07122026_missing_data.rds") |>
  flextable::flextable() |>
  flextable::theme_booktabs() |>
  flextable::autofit()
#
#
#
#
#
#
#
#
#
#| label: dementia-results-setup
#| include: false
library(ggplot2)
library(survival)

# These outputs produced by 12 dementia_modelling.R:

report_suffix <- params$report_suffix
report_endpoint <- params$report_endpoint
dementia_output_dir <- "C:/Users/rk535/OneDrive/1 - PhD/Data Science/CPRD/Github clone/CPRDKidneyFailureCognitive/CPRD-RobertK-CKD-cohort/Outputs/R tables"
stopifnot(report_endpoint %in% c("diagnosis_or_medication", "diagnosis_only"))
read_dementia <- function(name) {
  filename <- paste0("dementia_", report_endpoint, "_", name, report_suffix, ".rds")
  path <- file.path(dementia_output_dir, filename)
  if (!file.exists(path)) stop("Missing output: ", path, ". Run the modelling script for this endpoint.")
  readRDS(path)
}
endpoint_description <- if (report_endpoint == "diagnosis_only") {
  "first recorded dementia diagnosis"
} else {
  "first recorded dementia diagnosis or dementia medication prescription"
}
dementia_curve_table <- function(name) {
  x <- read_dementia(paste0(name, "_summary"))
  x$probability <- ifelse(is.na(x$probability), "—", sprintf("%.1f%%", 100 * x$probability))
  knitr::kable(x, col.names = c("Group", "Years", "Records at risk", "Estimate"))
}
dementia_hr_table <- function(name) {
  x <- read_dementia(name)
  x$predictor[x$predictor == "is_case1"] <- "Advanced CKD vs matched controls"
  knitr::kable(data.frame(
    Predictor = x$predictor,
    `Hazard ratio (95% CI)` = sprintf("%.2f (%.2f to %.2f)", x$hazard_ratio, x$lower_95_CI, x$upper_95_CI),
    `p-value` = format.pval(x$p_value, digits = 3, eps = 0.001),
    check.names = FALSE
  ))
}
#
#
#
#
#
#
#
#| echo: false
knitr::kable(read_dementia("cohort_counts"), col.names = c("Stage", "Records"))
#
#
#
#| echo: false
dementia_counts <- read_dementia("event_counts")
dementia_counts$is_case <- ifelse(dementia_counts$is_case == "1", "Advanced CKD", "Matched controls")
knitr::kable(dementia_counts, col.names = c(
  "Sample", "Group", "Records", "Dementia", "Death before dementia", "Censored", "All deaths during follow-up"
))
#
#
#
#
#
#
#
#| echo: false
print(read_dementia("km_dementia"))
dementia_curve_table("km_dementia")
#
#
#
#
#
#
#
#| echo: false
print(read_dementia("km_death"))
dementia_curve_table("km_death")
#
#
#
#
#
#
#
#| echo: false
print(read_dementia("cif_dementia"))
dementia_curve_table("cif_dementia")
#
#
#
#
#
#
#
#
#
#| echo: false
dementia_hr_table("cox_unadjusted")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 2
print(read_dementia("cox_unadjusted_plot"))
#
#
#
#
#
#| echo: false
dementia_hr_table("cox_for_modification")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 2
print(read_dementia("cox_for_modification_plot"))
#
#
#
#
#
#
#
#| echo: false
dementia_hr_table("cox_sociodemographic")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 6
print(read_dementia("cox_sociodemographic_plot"))
#
#
#
#
#
#
#
#| echo: false
dementia_hr_table("cox_risk_factors")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 8
print(read_dementia("cox_risk_factors_plot"))
#
#
#
#
#
#
#
#| echo: false
dementia_hr_table("cox_full")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 11
print(read_dementia("cox_full_plot"))
#
#
#
#
#
#| echo: false
dementia_ph <- read_dementia("ph_check")
dementia_ph_table <- as.data.frame(dementia_ph$table)
dementia_ph_table$p <- format.pval(dementia_ph_table$p, digits = 3, eps = 0.001)
knitr::kable(dementia_ph_table, digits = 2, row.names = TRUE,
             col.names = c("Chi-squared", "df", "p-value"))
#
#
#
#| echo: false
#| fig-cap: "Scaled Schoenfeld residuals for advanced CKD in the full model."
plot_ph_term <- function(term) {
  i <- match(term, colnames(dementia_ph$y))
  if (is.na(i)) stop("Term missing from saved PH check: ", term)
  plot(dementia_ph, var = i, resid = FALSE, se = TRUE)
  abline(h = 0, lty = 2, col = "red")
}

plot_ph_term("is_case")
#
#
#
#| echo: false
#| fig-cap: "Scaled Schoenfeld residuals for pre-index hypertension in the full model."
plot_ph_term("pre_index_date_hypertension")
#
#
#
#| echo: false
#| fig-cap: "Scaled Schoenfeld residuals for pre-index stroke or TIA in the full model."
plot_ph_term("pre_index_date_stroke_tia")
#
#
#
#| echo: false
#| fig-cap: "Scaled Schoenfeld residuals for age in the full model."
plot_ph_term("index_date_age")
#
#
#
#| echo: false
#| fig-cap: "Scaled Schoenfeld residuals for alcohol category in the full model."
plot_ph_term("alcohol_cat")
#
#
#
#| echo: false
#| fig-cap: "Scaled Schoenfeld residuals for diabetes duration in the full model."
plot_ph_term("diabetes_duration_cat")
#
#
#
#| echo: false
#| fig-cap: "Scaled Schoenfeld residuals for pre-index depression in the full model."
plot_ph_term("pre_index_date_depression_all")
#
#
#
#
#
#
#
#
#
#| echo: false
#| include: false
subtype_counts <- function(prefix) {
  x <- read_dementia(paste0(prefix, "_event_counts"))
  x$is_case <- ifelse(x$is_case == "1", "Advanced CKD", "Matched controls")
  knitr::kable(x, col.names = c(
    "Sample", "Group", "Records", "Subtype diagnoses",
    "Death before subtype diagnosis", "Censored", "All deaths"
  ))
}
#
#
#
#
#
#| echo: false
subtype_counts("alzheimers")
#
#
#
#
#
#| echo: false
print(read_dementia("alzheimers_km_dementia") +
        labs(y = "Alzheimer’s dementia (1 − KM)"))
dementia_curve_table("alzheimers_km_dementia")
#
#
#
#
#
#| echo: false
print(read_dementia("alzheimers_cif_dementia") +
        labs(y = "Cumulative incidence of Alzheimer’s dementia"))
dementia_curve_table("alzheimers_cif_dementia")
#
#
#
#
#
#
#
#| echo: false
dementia_hr_table("alzheimers_cox_unadjusted")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 2
print(read_dementia("alzheimers_cox_unadjusted_plot") +
        labs(title = "Alzheimer’s dementia – unadjusted"))
#
#
#
#
#
#| echo: false
dementia_hr_table("alzheimers_cox_for_modification")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 3
print(read_dementia("alzheimers_cox_for_modification_plot") +
        labs(title = "Alzheimer’s dementia – exploratory model"))
#
#
#
#
#
#| echo: false
dementia_hr_table("alzheimers_cox_sociodemographic")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 6
print(read_dementia("alzheimers_cox_sociodemographic_plot") +
        labs(title = "Alzheimer’s dementia – sociodemographic factors"))
#
#
#
#
#
#| echo: false
dementia_hr_table("alzheimers_cox_risk_factors")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 8
print(read_dementia("alzheimers_cox_risk_factors_plot") +
        labs(title = "Alzheimer’s dementia – age and dementia risk factors"))
#
#
#
#
#
#| echo: false
dementia_hr_table("alzheimers_cox_full")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 11
print(read_dementia("alzheimers_cox_full_plot") +
        labs(title = "Alzheimer’s dementia – fully adjusted"))
#
#
#
#
#
#| echo: false
subtype_ph <- read_dementia("alzheimers_ph_check")
ph_table <- as.data.frame(subtype_ph$table)
ph_table$p <- format.pval(ph_table$p, digits = 3, eps = 0.001)
knitr::kable(ph_table, digits = 2, row.names = TRUE,
             col.names = c("Chi-squared", "df", "p-value"))
#
#
#
#| echo: false
#| fig-cap: "Alzheimer’s dementia – estimated effect of advanced CKD over time with approximate 95% confidence bands."
ckd_term <- match("is_case", colnames(subtype_ph$y))
stopifnot(!is.na(ckd_term))
plot(subtype_ph, var = ckd_term, resid = FALSE, se = TRUE)
abline(h = 0, lty = 2, col = "red")
#
#
#
#
#
#| echo: false
subtype_counts("vascular")
#
#
#
#
#
#| echo: false
print(read_dementia("vascular_km_dementia") +
        labs(y = "Vascular dementia (1 − KM)"))
dementia_curve_table("vascular_km_dementia")
#
#
#
#
#
#| echo: false
print(read_dementia("vascular_cif_dementia") +
        labs(y = "Cumulative incidence of vascular dementia"))
dementia_curve_table("vascular_cif_dementia")
#
#
#
#
#
#
#
#| echo: false
dementia_hr_table("vascular_cox_unadjusted")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 2
print(read_dementia("vascular_cox_unadjusted_plot") +
        labs(title = "Vascular dementia – unadjusted"))
#
#
#
#
#
#| echo: false
dementia_hr_table("vascular_cox_for_modification")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 3
print(read_dementia("vascular_cox_for_modification_plot") +
        labs(title = "Vascular dementia – exploratory model"))
#
#
#
#
#
#| echo: false
dementia_hr_table("vascular_cox_sociodemographic")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 6
print(read_dementia("vascular_cox_sociodemographic_plot") +
        labs(title = "Vascular dementia – sociodemographic factors"))
#
#
#
#
#
#| echo: false
dementia_hr_table("vascular_cox_risk_factors")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 8
print(read_dementia("vascular_cox_risk_factors_plot") +
        labs(title = "Vascular dementia – age and dementia risk factors"))
#
#
#
#
#
#| echo: false
dementia_hr_table("vascular_cox_full")
#
#
#
#| echo: false
#| fig-width: 10
#| fig-height: 11
print(read_dementia("vascular_cox_full_plot") +
        labs(title = "Vascular dementia – fully adjusted"))
#
#
#
#
#
#| echo: false
subtype_ph <- read_dementia("vascular_ph_check")
ph_table <- as.data.frame(subtype_ph$table)
ph_table$p <- format.pval(ph_table$p, digits = 3, eps = 0.001)
knitr::kable(ph_table, digits = 2, row.names = TRUE,
             col.names = c("Chi-squared", "df", "p-value"))
#
#
#
#| echo: false
#| fig-cap: "Vascular dementia – estimated effect of advanced CKD over time with approximate 95% confidence bands."
ckd_term <- match("is_case", colnames(subtype_ph$y))
stopifnot(!is.na(ckd_term))
plot(subtype_ph, var = ckd_term, resid = FALSE, se = TRUE)
abline(h = 0, lty = 2, col = "red")
#
#
#
#
#
#
#
#
#
#
#| label: tbl-dementia-concordance
#| tbl-cap: "Dementia Concordance"
#| echo: false
#| warning: false
#| message: false

# Filenames will be printed by 10 baseline characteristics upon saving table

readRDS("C:\\Users\\rk535\\OneDrive\\1 - PhD\\Data Science\\CPRD\\Github clone\\CPRDKidneyFailureCognitive\\CPRD-RobertK-CKD-cohort\\Outputs\\R tables\\07122026_dementia_concordance.rds") |>
  flextable::flextable() |>
  flextable::theme_booktabs() |>
  flextable::autofit()
#
#
#
#
#
#| label: tbl-hypertension-concordance
#| tbl-cap: "Hypertension Concordance"
#| echo: false
#| warning: false
#| message: false

readRDS("C:\\Users\\rk535\\OneDrive\\1 - PhD\\Data Science\\CPRD\\Github clone\\CPRDKidneyFailureCognitive\\CPRD-RobertK-CKD-cohort\\Outputs\\R tables\\07122026_hypertension_concordance.rds") |>
  flextable::flextable() |>
  flextable::theme_booktabs() |>
  flextable::autofit()
#
#
#
#

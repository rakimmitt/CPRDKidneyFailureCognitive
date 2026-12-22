# 11   Dementia incidence in advanced CKD | Annotated reading copy --------------
#
# Source  11_dementia_cause(1).R    •    All original statements preserved
#
# READ THIS BEFORE RUNNING
# This copy documents the uploaded file. It writes to the same output directory as the
# original. Running two copies together can replace results while Quarto reads them. Use
# this as a reading companion during a live analysis.
#
# The uploaded version needs cause_levels in memory before section 10. A fresh session
# will otherwise stop. See the commented example at load(cohort_file). The exploratory
# model repeats model 1 here, and HD and PD have separate labels. Your working copy may
# already have changed.
#
# HOW TO READ THIS FILE
# Start at 01–04 to see how a record enters the analysis. For a first pass, skip the
# drawing details in 05–06 and go straight to 07–09. Read 10–12 to understand the
# comparison between presumed diabetic nephropathy and renal-limited disease. Section 13
# links the files to Quarto. The numbered headings are searchable in VS Code.
#
# THREE QUESTIONS TO KEEP SEPARATE
# 1. How often is dementia recorded before death by year five? Read the Aalen–Johansen
# estimate.
# 2. At a given time, how do dementia rates compare among people still alive, followed and
# free of this endpoint? Read the cause-specific Cox hazard ratio.
# 3. How much mortality occurs even after a dementia event? Read the separate mortality
# curve.
#
# FOLLOW ONE RECORD
# Imagine a patient indexed twice, once as a control and later with advanced CKD. The two
# rows can have different ages, exposures and follow-up. Each starts at its own index
# date. The rows share patid. A model with cluster = patid allows their contributions to
# be correlated when estimating uncertainty. It does not remove a row or give each person
# equal total weight.
#
# READING R
# <- stores a result under a name. A name in quotes is text. An unquoted name usually asks
# R to find an object or a column. Parentheses call a function, commas separate its
# arguments and braces collect statements. In a call, name = value sets an argument. In a
# comparison, == asks whether two values are equal.
#
# A line beginning with # is ignored. Examples headed TRY are optional console commands.
# Run them while the named objects exist. They are not part of this analysis. Bare
# functions such as c() come from R itself or an attached package. package::function()
# picks a function explicitly without attaching the package.
# 01   Packages, choices and filenames ------------------------------------------
#
# library() makes a package's functions available by name. dplyr handles rows, columns and
# summaries. ggplot2 draws the figures. survival supplies survival objects, curves, Cox
# models and diagnostics. patchwork combines the main chart and the risk table. Later
# calls also use scales, lubridate for a finite cap, and quarto.
library(dplyr)
library(ggplot2)
library(survival)
library(patchwork)

# Preferences - may need to change input file when dataset updated

# A file path is just text until load() or another function uses it. R accepts these
# forward slashes on Windows. The selected file fixes the cohort version. Changing
# endpoint changes the all-cause dementia definition. It does not turn a medication into a
# subtype diagnosis.
cohort_file <- "C:/Users/rk535/OneDrive - University of Exeter/CPRD/2024/Raw data/21122026_combined_ckd_cohort.Rda"
endpoint <- "diagnosis_or_medication" # use either (dementia) "diagnosis_only" or "diagnosis_or_medication"

# Inf means no extra time limit. GP and hospital coverage still limit observation.
# is.infinite() returns a single TRUE or FALSE. An if expression chooses one value.
# paste0() joins text without spaces, so a five-year cap gives the suffix _5y.
max_follow_up_years <- Inf # use Inf for full follow-up, or a finite number of years such as 5L
output_suffix <- if (is.infinite(max_follow_up_years)) {"_full_followup"} else {paste0("_", max_follow_up_years, "y")}
output_dir <- "C:/Users/rk535/OneDrive/1 - PhD/Data Science/CPRD/Github clone/CPRDKidneyFailureCognitive/CPRD-RobertK-CKD-cohort/Outputs/R tables"

# These are two separate time grids. risk_table_interval controls the labels below each
# graph. summary_years controls the numeric estimates. c() combines values into a vector.
# Using [condition] keeps only entries for which the condition is TRUE. With a five-year
# cap this retains years 1 and 5.
risk_table_interval <- 2      # years between number-at-risk columns

summary_years <- c(1, 5, 10)
summary_years <- summary_years[summary_years <= max_follow_up_years]

# %in% tests membership. stopifnot() halts if the check fails. dir.create() attempts to
# create the directory and, with recursive = TRUE, any missing parents. Silencing warnings
# also hides permission problems. A later save can still fail.
stopifnot(endpoint %in% c("diagnosis_only", "diagnosis_or_medication"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# HELPER  save_output(object, name)
# Defining a function stores instructions. Saving happens only when the function is
# called. object is a table, graph or other R object. name is a short description such as
# cox_full.
#
# This function also looks outside its brackets for outcome, endpoint, output_suffix and
# output_dir. R looks these up when the function runs. This is why it can be defined
# before the outcome loop. Calling it after the loop may use the last outcome
# inadvertently.
save_output <- function(object, name) {

  outcome_prefix <- if (outcome == "alldementia") {
    ""
  } else {
    paste0(outcome, "_")
  }

  # Worked example for the all-cause full model with the current settings
  # dementia_diagnosis_or_medication_cox_full_full_followup.rds
  # The two occurrences of full refer to adjustment and follow-up respectively. A subtype
  # adds alzheimers_ or vascular_ before the output name.
  filename <- paste0(
    "dementia_", endpoint, "_", outcome_prefix,
    name, output_suffix, ".rds"
  )

  # file.path() combines a directory and filename. saveRDS() serialises one object.
  # readRDS() later returns that object under any name you choose. Repeating the endpoint,
  # outcome, output name and suffix reuses the same path, even with a different cohort.
  saveRDS(object, file.path(output_dir, filename))
}

# INPUT CHECK FOR THIS UPLOAD
# load() restores the object names saved inside the .Rda into the current environment. Its
# return value is a vector of names. This script expects one of them to be combined_2024.
# Check the cohort path if the object or its new columns are absent.
# Load the cohort
load(cohort_file)

# IMPORTANT  The supplied file reads cause_levels later but never assigns it. If your
# working version still needs it, these are the lines to run immediately after loading.
# They are examples only. Script 09 must have saved an unordered factor in the intended
# order.
#   cause_levels <- levels(combined_2024$advanced_ckd_cause_group)
#   print(cause_levels)
#   stopifnot(identical(cause_levels, c(
#     "Control", "Renal-limited",
#     "Presumed diabetic nephropathy (diabetes 10+ years)",
#     "Other advanced CKD"
#   )), !anyNA(combined_2024$advanced_ckd_cause_group))
# levels() retrieves the possible factor labels in order. $ extracts a named column or
# component. identical() checks both values and order. anyNA() detects missing entries.
# The exclamation mark reverses a logical result. Never rely on a leftover cause_levels
# from another cohort.

# 02   Build the common cohort and define the adjustment sets -------------------
#
# The next vectors contain column names. They organise repeated operations and make it
# possible to specify a model once, even when the outcome changes. date_vars lists dates.
# flag_vars lists indicators, despite the word date in some column names.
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

# Model 2 uses sociodemographic variables. Model 3 uses age plus selected risk factors.
# Model 4 contains both sets. Age appears once in each fitted formula. A numeric age term
# assumes a constant change in log hazard per additional year. A factor estimates
# contrasts between levels.
#
# bmi_cat is carried forward from script 09. The intended reference is 20–<25 kg/m². A
# text level called Missing survives complete-case selection. A genuine NA does not. The
# missing-level coefficient compares records with unrecorded BMI against the reference
# group. It cannot recover their actual BMI.
sociodemographic <- c("index_date_age", "gender", "ethnicity_5cat", "imd_quintile")

risk_factors <- c("index_date_age", "bmi_cat", "hypertension_duration_cat", "pre_index_date_efi_hearing_impairment",
  "pre_index_date_efi_visual_impairment", "pre_index_date_stroke_tia", "alcohol_cat",
  "smoking_cat_for_model", "diabetes_duration_cat", "pre_index_date_depression_all",
  "pre_index_date_tbi", "high_ldl_combined")

# This vector expresses the intended exploratory adjustment. Check the actual function
# call in section 08 to see what reaches the model. Creating a vector alone does not put
# it in a formula.
# Placeholder subset for playing around

for_modification <- c("index_date_age")

# Full list of covariates for the final model

full <- c("index_date_age", "gender", "ethnicity_5cat", "imd_quintile", "bmi_cat",
  "hypertension_duration_cat", "pre_index_date_efi_hearing_impairment",
  "pre_index_date_efi_visual_impairment", "pre_index_date_stroke_tia",
  "alcohol_cat", "smoking_cat_for_model", "diabetes_duration_cat",
  "pre_index_date_depression_all", "pre_index_date_tbi", "high_ldl_combined")

# required is the list of columns retained for analysis. setdiff(A, B) finds names in A
# absent from B. names() lists data-frame columns. length() returns how many names are
# absent. In if(), zero acts as FALSE. paste(..., collapse = ", ") makes one readable
# error message. stop() ends execution.
#
# If a future covariate appears only in full or for_modification, it also needs to enter
# required and the relevant missing-data rule. The current full terms are already covered
# by the other vectors.
required <- c(date_vars, flag_vars, sociodemographic, risk_factors, "patid", "is_case", "advanced_ckd_subgroup", "advanced_ckd_cause_group")
missing_cols <- setdiff(required, names(combined_2024))
if (length(missing_cols)) stop("Missing cohort columns: ", paste(missing_cols, collapse = ", "))

# Read %>% as “then give that result to the next function”. select() keeps columns.
# unique() removes repeated names, not repeated patient records. all_of() converts text
# names to an exact selection and raises an error if a column is absent.
#
# mutate() creates or replaces columns while retaining the other columns. across() applies
# as.Date to every selected date column. Passing as.Date without parentheses supplies the
# function itself. filter() keeps rows meeting every comma-separated condition. is.na()
# tests for missing values. Both pre-index disease indicators here are dates whose absence
# is treated as no prior record.
combined_summary <- combined_2024 %>%
  select(all_of(unique(required))) %>%
  mutate(across(all_of(date_vars), as.Date)) %>%
  filter(is.na(pre_index_date_earliest_alldementia),
         is.na(pre_index_date_latest_dementia_medications)) %>%
  mutate(

    # ~ starts a short anonymous function in across(). .x stands for the current column.
    # 1L means integer one. as.integer() maps TRUE to 1 and FALSE to 0. Here NA %in% 1L is
    # FALSE, so a missing flag becomes zero. This assumes absence of coding can be treated
    # as absence of a recorded diagnosis.
    across(all_of(flag_vars), ~ as.integer(.x %in% 1L)),

    # factor() gives values named levels. Under standard treatment coding the first level
    # is the reference, so is_case1 compares advanced CKD with controls. gender inherits
    # its ordering from the data. relevel() moves No diabetes to the front. ordered =
    # FALSE avoids polynomial trend contrasts for diabetes duration.
    is_case = factor(is_case, levels = c(0, 1)),
    gender = factor(gender),
    # Unorder diabetes factor
    diabetes_duration_cat = relevel(factor(diabetes_duration_cat, ordered = FALSE), ref = "No diabetes"),
    # Retain existing model coding/reference levels for the remaining predictors.
    # Either diagnosis field can supply the earliest recorded diagnosis.

    # pmin() compares corresponding entries across vectors, so each record gets its own
    # earliest date. min() would instead find one minimum for an entire vector. na.rm =
    # TRUE uses whichever date is known. If both are missing the result is missing.
    #
    # Within mutate(), a newly created column is immediately available to later
    # expressions. diagnosis_date uses either source of diagnosis. dementia_date can
    # additionally use the first dementia prescription.
    diagnosis_date = pmin(earliest_all_dementia, post_index_date_first_alldementia, na.rm = TRUE),
    dementia_date = if (endpoint == "diagnosis_only") diagnosis_date else
      pmin(diagnosis_date, post_index_date_first_dementia_medications, na.rm = TRUE),

    # The earlier of GP and HES coverage limits observation. Here na.rm is omitted, so a
    # missing date makes the administrative end unknown. Those records are excluded in
    # section 03. Death is handled separately as an event.
    #
    # is.finite() activates the optional cap. years() creates a calendar period.
    # add_with_rollback() handles awkward anniversaries such as 29 February. pmin()
    # selects the earlier of the cap and the coverage limit. The cap uses calendar years,
    # while durations below use days divided by 365.25.
    censor_date = pmin(gp_end_date, hes_end_date),
    censor_date = if (is.finite(max_follow_up_years)) {
      pmin(censor_date, lubridate::add_with_rollback(index_date, lubridate::years(max_follow_up_years)))} else {
        censor_date
      }
  )

# 03   Repeat the analysis for three outcomes -----------------------------------
#
# outcome_dates is a named vector. Each name identifies an analysis. Its value gives the
# column from which to take the event date. names() returns the three keys. for assigns
# one key at a time to outcome and executes everything inside its braces. The outer loop
# finishes just before the Quarto call.
#
# A loop does not create a fresh workspace on each pass. The next pass overwrites
# model_data and most fitted objects. After a successful run they usually describe
# vascular dementia. Use the RDS files for earlier results.
# Define outcomes for separate analyses

outcome_dates <- c(
  alldementia = "dementia_date",
  alzheimers = "post_index_date_first_alzheimers",
  vascular = "post_index_date_first_vascular_dementia"
)

for (outcome in names(outcome_dates)) {

  # message() reports progress. Double brackets [[ ]] extract one value by its name. With
  # outcome equal to alzheimers, outcome_column becomes post_index_date_first_alzheimers.
  # outcome_label provides the corresponding human-readable wording.
  message("Running analysis for: ", outcome)

  outcome_column <- outcome_dates[[outcome]]

  outcome_label <- c(alldementia = "dementia",
                     alzheimers  = "Alzheimer's dementia",
                     vascular    = "vascular dementia")[[outcome]]

# The data flow is combined_2024, then combined_summary, then competing_data, then
# model_data. A separate branch later creates cause_data from competing_data. At each step
# ask which rows are still present and which endpoint is being analysed.
# Require both administrative end dates. The selected endpoint and death must
# occur strictly after index. Events on the last observed day count.

# First exclude a known all-dementia diagnosis on or before index, even in the subtype
# analyses. The vertical bar means OR. A missing diagnosis date is allowed.
# .data[[outcome_column]] reads a column whose name is stored as text. This replaces
# dementia_date only in the new pipeline.
#
# For a subtype, another subtype diagnosis does not end follow-up. The same record can
# therefore have events in two separate subtype analyses. Do not add those event counts to
# estimate all dementia.
competing_data <- combined_summary %>%
  filter(is.na(diagnosis_date) | diagnosis_date > index_date) %>%
  mutate(dementia_date = .data[[outcome_column]]) %>%

  # > means strictly later. !is.na() means observed. Each record needs an index date,
  # positive available follow-up and a known group. A known selected event or death on or
  # before index leads to exclusion. filter() also drops rows where a required comparison
  # is indeterminate.
  filter(!is.na(index_date), !is.na(censor_date), censor_date > index_date,
         is.na(dementia_date) | dementia_date > index_date,
         is.na(death_date) | death_date > index_date,
         !is.na(is_case)) %>%
  mutate(

    # The earliest of the three dates ends follow-up for this endpoint. case_when() uses
    # the first true condition for each row. & means both conditions must hold. TRUE ~ 0L
    # is the default. An event on the final observed day counts. A tie between dementia
    # and death is assigned to dementia.
    end_date = pmin(dementia_date, death_date, censor_date, na.rm = TRUE),
    # Preserve the original priority on same-day dementia and death.
    event_status = case_when(
      !is.na(dementia_date) & dementia_date == end_date ~ 1L,
      !is.na(death_date) & death_date == end_date ~ 2L,
      TRUE ~ 0L
    ),

    # 0:2 generates 0, 1 and 2. The order of the labels matters because Surv() treats the
    # first factor level as censoring. Subtracting Date values gives elapsed days here.
    # as.numeric() extracts the number before conversion to years.
    event_type = factor(event_status, levels = 0:2, labels = c("Censored", "Dementia", "Death")),
    follow_up_years = as.numeric(end_date - index_date) / 365.25,

    # Worked example  A record has dementia in year 2, death in year 4 and GP/HES coverage
    # to year 6. The dementia analysis sees an event after two years. The mortality
    # analysis observes death after four years. Reversing the first two dates would give
    # status 2 after two years for the dementia analysis.
    #
    # row_number() assigns a new sequential ID to each eligible row. This distinguishes
    # follow-up episodes, including repeat entries from the same patient. patid links
    # those episodes for variance estimation.
    # All-cause mortality follow-up continues after a dementia event.
    death_observed = !is.na(death_date) & death_date <= censor_date,
    mortality_years = as.numeric(pmin(death_date, censor_date, na.rm = TRUE) - index_date) / 365.25,
    record_id = row_number()
  )

# 04   Count eligible records and define the Cox sample -------------------------
#
# if_all() requires the supplied test to be true for every selected column in a row. This
# creates a common sample for the primary and stage/KRT models within this outcome. Even
# the unadjusted model excludes records missing required adjustment data. This makes those
# models comparable on sample composition. The cause analysis defines its own sample in
# section 10.
#
# advanced_ckd_subgroup itself is not checked by if_all here. If it contains missing
# values, na.fail in the subgroup fit can halt the analysis.
# Plots use all eligible records. All Cox models use the same complete cases.
model_data <- competing_data %>%
  filter(if_all(all_of(c("patid", sociodemographic, risk_factors)), ~ !is.na(.x)))

# tibble() builds a table from parallel vectors. nrow() counts records. print() displays
# it and save_output() writes it for the report. Differences between adjacent totals tell
# you how many index records were excluded at each step.
record_counts <- tibble(
  stage = c("Original cohort", "After pre-index exclusions", "Eligible for plots", "Common Cox sample"),
  records = c(nrow(combined_2024), nrow(combined_summary), nrow(competing_data), nrow(model_data))
)
print(record_counts)
save_output(record_counts, "cohort_counts")

# bind_rows() stacks the two samples after labelling them. They overlap, so never add the
# Plots and Cox models rows. group_by() specifies which combinations to summarise.
# summarise() makes one row per combination. n() counts rows in that group. sum() counts
# TRUE values because they act like ones. .groups = "drop" removes grouping from the
# result.
#
# CHECK  Dementia + death before dementia + censored should equal records. All deaths also
# includes deaths after a recorded dementia event and can exceed deaths before dementia.
#
# TRY inside the loop, after event_counts has been created
#   print(event_counts, n = Inf, width = Inf)
#   table(model_data$bmi_cat, model_data$event_status, useNA = "ifany")
# table() cross-tabulates categories. Check the outcome printed at the start of the pass
# before interpreting the numbers.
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

# 05   Convert fitted curves into plotting data ---------------------------------
#
# The next functions prepare and draw figures. They do not estimate the survival
# probabilities. The actual fits start in section 07. Despite the original point-estimates
# comment below, the calls supply confidence limits and the plotting function draws bands
# when available.
#
# n_distinct() counts distinct observed codes. != means “does not equal”. The explicit
# stop prevents a misleading two-group comparison with one group missing. The named colour
# vector maps the same labels to the same colours throughout.
# Unadjusted curves ----------------------------------------------------------
# Use patient-index records as the analysis unit, as in the supplied model.
# Plot point estimates only. Add the origin explicitly for both groups.
if (n_distinct(competing_data$is_case) != 2L) stop("Both CKD groups are required for plotting.")
group_colours <- c("Matched controls" = "#0072B2", "Advanced CKD" = "#D55E00")

# HELPER  curve_data(fit, probability, lower, upper)
# Input is a fitted survival object plus a vector of probabilities and optional confidence
# limits. Output is a tidy table with one row per group and time, including an added
# origin. NULL denotes an omitted object. NA_real_ denotes one missing numeric value.
#
# fit$strata stores how many time rows belong to each stratum. sub() removes the first
# matching pattern in each label. The caret anchors the match at the beginning, so
# is_case=0 becomes 0. rep() repeats each group label as many times as there are rows for
# it. An example with lengths 3 and 2 would give 0, 0, 0, 1, 1.
curve_data <- function(fit, probability, lower = NULL, upper = NULL) {
  groups <- sub("^is_case=", "", names(fit$strata))
  n_rows <- length(fit$time)
  points <- tibble(group = rep(groups, as.integer(fit$strata)), time = fit$time,
                   probability = as.numeric(probability),

                   # is.null() tests whether an argument was omitted or explicitly NULL.
                   # The scalar if chooses which whole vector to use. as.numeric() removes
                   # attributes to give plain numbers for plotting.
                   lower = if (is.null(lower)) rep(NA_real_, n_rows) else as.numeric(lower),
                   upper = if (is.null(upper)) rep(NA_real_, n_rows) else as.numeric(upper))

  # coalesce() takes the first non-missing value at each position. Missing limits are
  # replaced here by the point estimate. This helps draw the start of a curve. Equal
  # limits created this way do not demonstrate perfect precision. These same values feed
  # the saved two-group summaries.
  if (!is.null(lower)) {
    # CI limits can be undefined while the estimate is still 0
    points <- mutate(points, lower = coalesce(lower, probability),
                     upper = coalesce(upper, probability))
  }

  # The artificial origin makes every event curve start at probability zero at time zero.
  # It adds no participants. bind_rows() stacks it above the actual estimates. The last
  # expression in an R function is returned automatically.
  origin <- tibble(group = groups, time = 0, probability = 0,
                   lower = if (is.null(lower)) NA_real_ else 0,
                   upper = if (is.null(upper)) NA_real_ else 0)
  bind_rows(origin, points) %>%
    mutate(group = factor(group, levels = c("0", "1"), labels = c("Matched controls", "Advanced CKD")))
}

# Duplicate each change point so the confidence band steps with the curve

# HELPER  step_ribbon(points)
# arrange() sorts by group and time. Within each group lag() retrieves the previous limit.
# ungroup() ends that group-specific calculation. transmute() keeps only the columns it
# constructs or names.
#
# At each change time, the first row carries the old limits forward and the next row
# supplies the new limits. Ordering those rows by step creates a vertical edge. Without
# this preparation a filled band could join change points with sloped lines while the
# central curve takes steps.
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

# 06   Draw the figures and save estimates at fixed times -----------------------
#
# HELPER  risk_counts(follow_up, times)
# follow_up has one duration per eligible row, in the same order as competing_data. times
# lists the points at which counts are wanted. The function reads is_case from the
# enclosing environment. Reordering one input alone would assign durations to the wrong
# group.
#
# lapply() repeats an anonymous function for the two group codes and returns a list.
# Logical indexing in [ ] takes only the current group's durations. vapply() repeats a
# calculation for each time but also checks the result against integer(1), a template for
# one integer.
#
# If durations are 1, 3 and 5 years, the count just before year 3 is two. The >= includes
# the record whose follow-up ends exactly then. The curves use the estimate after any
# events at that instant.
# Records still under follow-up at each time (same definition as the summary tables)
risk_counts <- function(follow_up, times) {
  bind_rows(lapply(c("0", "1"), function(code) {
    t_g <- follow_up[competing_data$is_case == code]
    tibble(group = code, time = times,
           n = vapply(times, function(t) sum(t_g >= t), integer(1)))
  })) %>%
    mutate(group = factor(group, levels = c("0", "1"), labels = c("Matched controls", "Advanced CKD")))
}

# HELPER  risk_plot(counts, max_time, palette)
# ggplot() starts a graphic. aes() maps columns to positions and appearance. prettyNum()
# adds thousands separators. geom_text() prints counts as text. Outside aes(), size and
# show.legend are fixed settings. A plus sign adds a layer or setting to the chart.
risk_plot <- function(counts, max_time, palette = group_colours) {
  ggplot(counts, aes(time, group, label = prettyNum(n, big.mark = ","), colour = group)) +
    geom_text(size = 3, show.legend = FALSE) +

    # scale_colour_manual() assigns the named colours. scale_x_continuous() sets numeric
    # tick positions. scale_y_discrete() controls the categorical axis. Passing rev asks
    # it to reverse the level order. coord_cartesian() sets the visible range. clip =
    # "off" lets edge labels extend beyond the panel.
    scale_colour_manual(values = palette) +
    scale_x_continuous(breaks = unique(counts$time)) +
    scale_y_discrete(limits = rev) +
    coord_cartesian(xlim = c(0, max_time), clip = "off") +

    # labs() supplies titles. NULL removes an unwanted title. theme_minimal() starts from
    # a simple design. theme() adjusts individual parts. element_blank() hides them.
    # element_text() changes type size. The main chart above supplies the time labels.
    labs(x = NULL, y = NULL, title = "Number at risk") +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(),
          plot.title = element_text(size = 10))
}

# HELPER  curve_plot(points, y_label, counts, palette)
# max() finds the longest plotted duration. waiver() requests ggplot2's default tick
# selection if counts are absent. Otherwise unique() keeps each risk-table time once. p
# stores a plot that can be extended in stages.
curve_plot <- function(points, y_label, counts = NULL, palette = group_colours) {
  max_time <- max(points$time)
  breaks <- if (is.null(counts)) waiver() else unique(counts$time)
  p <- ggplot(points, aes(time, probability, colour = group))

  # any() tests whether at least one lower bound is available. geom_ribbon() shades the
  # space between ymin and ymax. inherit.aes = FALSE supplies independent mappings. alpha
  # controls transparency. colour = NA removes the outline. Group fill comes from the
  # named palette.
  if (any(!is.na(points$lower))) {
    p <- p + geom_ribbon(data = step_ribbon(points),
                         aes(x = time, ymin = lower, ymax = upper, fill = group),
                         inherit.aes = FALSE, alpha = 0.2, colour = NA)
  }

  # geom_step(direction = "hv") goes horizontally to each time and then vertically to the
  # new probability. label_percent() supplies a formatting function for
  # scale_y_continuous(). For example, 0.13 is printed as 13%. scale_fill_manual() matches
  # the shaded bands to the group colours.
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

  # return(p) exits early if there is no table. For plots, patchwork uses / to stack one
  # above another. plot_layout() sets relative heights. Two colours give a 4 to 1 layout.
  # Four colours give a 4 to 2 layout for the larger table.
  if (is.null(counts)) return(p)
  p / risk_plot(counts, max_time, palette) + plot_layout(heights = c(4, length(palette) / 2))
}

# HELPER  save_curve(fit, probability, follow_up, name, y_label, ...)
# This coordinates the two-group helpers. The first file contains a chart. The second
# contains numeric results with a _summary suffix. Both are based on the same fit.
# risk_table = FALSE would hide the displayed counts but still calculate landmark
# summaries.
# Save a plot and estimates at the chosen years. The risk set includes
# events and censorings on the landmark day. Omit estimates beyond follow-up.
save_curve <- function(fit, probability, follow_up, name, y_label,
                       lower = NULL, upper = NULL, risk_table = TRUE) {
  points <- curve_data(fit, probability, lower, upper)

  # seq() generates regularly spaced values. floor() rounds the longest follow-up down to
  # a whole year. With a maximum of 7.8 years and a two-year interval the displayed times
  # are 0, 2, 4 and 6.
  counts <- if (risk_table) {
    risk_counts(follow_up, seq(0, floor(max(follow_up)), by = risk_table_interval))
  } else NULL
  save_output(curve_plot(points, y_label, counts), name)

  # levels() supplies group labels. In table[rows, columns], a blank after the comma keeps
  # all columns. Here the row condition extracts one curve. group_code translates the
  # display label back to the original code used to identify the corresponding observation
  # times.
  estimates <- bind_rows(lapply(levels(points$group), function(g) {
    curve <- points[points$group == g, ]
    group_code <- if (g == "Advanced CKD") "1" else "0"
    times <- follow_up[competing_data$is_case == group_code]
    at_risk <- vapply(summary_years, function(t) sum(times >= t), integer(1))

    # findInterval() locates the last curve time at or before each requested year. If the
    # curve changed at 4.7 and 5.2 years, the five-year summary uses 4.7. It neither
    # interpolates nor selects the nearest point. The added time zero gives an initial
    # value before the first event.
    #
    # if_else() makes a decision separately for each requested year. When nobody remains
    # under observation the result is NA, even if the last probability could be carried
    # forward numerically. The summary uses exact duration comparisons, so a calendar
    # anniversary and a year of 365.25 days can differ slightly.
    idx <- findInterval(summary_years, curve$time)
    tibble(group = g, years = summary_years, at_risk = at_risk,
           probability = if_else(at_risk > 0L, curve$probability[idx], NA_real_),
           lower = if_else(at_risk > 0L, curve$lower[idx], NA_real_),
           upper = if_else(at_risk > 0L, curve$upper[idx], NA_real_))
  }))
  save_output(estimates, paste0(name, "_summary"))
}

# 07   Fit the three unadjusted survival curves ---------------------------------
#
# READ THE FORMULA
# Surv() packages times and event indicators. survfit() estimates curves. The left side of
# ~ is the survival response. The right side specifies the groups. Here is_case divides
# the data into two curves. There is no covariate adjustment. cluster = patid groups
# related records for variance estimation. It does not change their weights.
#
# A. Dementia using Kaplan–Meier
# event_status == 1L is a logical vector. Only this endpoint counts as an event. Death
# ends follow-up as censoring. fit$surv estimates the product of the conditional chances
# of remaining event-free at successive event times. Subtracting it from one gives the
# plotted complement. Do not interpret that value as the observed probability of dementia
# before death.
#
# conf.type = "log-log" selects the scale used to construct confidence limits. These are
# pointwise intervals at each time, not a simultaneous band covering the entire curve.
km_dementia <- survfit(Surv(follow_up_years, event_status == 1L) ~ is_case,
                       data = competing_data,
                       cluster = patid, robust = TRUE, conf.type = "log-log")
save_curve(km_dementia, 1 - km_dementia$surv, competing_data$follow_up_years,
           "km_dementia", paste0("Recorded ", outcome_label, " (1 − KM)"),
           lower = 1 - km_dementia$upper,   # see "Why the limits swap" below
           upper = 1 - km_dementia$lower)

# WHY THE LIMITS SWAP
# If survival is 0.90 with bounds 0.87 to 0.93, then 1 minus survival is 0.10 with bounds
# 1 − 0.93 to 1 − 0.87, or 0.07 to 0.13. Subtraction from one reverses the order.

# B. All-cause mortality using Kaplan–Meier
# The same machinery now receives the longer mortality clock. A dementia diagnosis does
# not censor this outcome. Eligibility was still defined for the current dementia
# endpoint, so groups of eligible records can change between passes.
km_death <- survfit(Surv(mortality_years, death_observed) ~ is_case,
                    data = competing_data,
                    cluster = patid, robust = TRUE, conf.type = "log-log")
save_curve(km_death, 1 - km_death$surv, competing_data$mortality_years,
           "km_death", "All-cause mortality (1 − KM)",
           lower = 1 - km_death$upper,
           upper = 1 - km_death$lower)

# C. Dementia before death using Aalen–Johansen
# The factor event_type tells Surv() to distinguish several states. Everyone starts alive
# without the selected event. An observed transition goes to dementia or death. The model
# follows only the first transition. A later death cannot undo a prior dementia event in
# the cumulative incidence.
#
# Imagine ten records. Two die, then one of the remaining eight develops dementia. With no
# other censoring before then, 1 − KM for dementia is 1/8 or 12.5%. Aalen–Johansen
# multiplies 1/8 by the 8/10 still alive and dementia-free, giving 10%. This difference
# explains why higher dementia hazards can coexist with lower cumulative incidence.
#
# id distinguishes episodes. cluster links episodes for the same person. logit specifies a
# confidence-limit transformation. match() finds the numbered column named Dementia. In
# matrix[, k], the empty first position selects every time row and k selects the desired
# state. pstate holds state probabilities. The same column of lower and upper provides the
# corresponding limits.
# Robust (infinitesimal jackknife) variance clustered on patid, matching the Cox
# models; logit-transformed pointwise 95% CIs stay within 0 to 1.
aj <- survfit(Surv(follow_up_years, event_type) ~ is_case, data = competing_data,
              id = record_id, cluster = patid, conf.type = "logit")
k <- match("Dementia", aj$states)
save_curve(aj, aj$pstate[, k], competing_data$follow_up_years,
           "cif_dementia", paste0("Cumulative incidence of ", outcome_label),
           lower = aj$lower[, k], upper = aj$upper[, k])

# 08   Fit, interpret and display the Cox models --------------------------------
#
# HELPER  fit_cox(adjust_for, keep_x, exposure)
# The main question is how the instantaneous rate of a first recorded event differs
# between groups at the same elapsed time, among people still under observation, alive and
# free of that endpoint. Each event contributes information by comparing the record with
# others at risk at its event time. A death removes the record from subsequent risk sets.
#
# The Cox model leaves the underlying time pattern of the baseline hazard unspecified. It
# estimates coefficients on a log hazard scale. For example, a coefficient of about 0.182
# gives exp(0.182) ≈ 1.20. At the same values of the adjustment variables, this is a 20%
# higher hazard. It does not mean an extra 20 diagnoses per 100 people.
# Cause-specific Cox models --------------------------------------------------
# Death before dementia ends time at risk. All four models retain the original
# unweighted specification, Efron ties and patient-clustered robust SEs.
fit_cox <- function(adjust_for, keep_x = FALSE, exposure = "is_case") {

  # reformulate() builds a formula from text. If adjust_for is c("index_date_age",
  # "gender") and the default exposure is used, f is equivalent to the following formula
  #   Surv(follow_up_years, event_status == 1L) ~ is_case + index_date_age + gender
  # Inside a formula, + adds terms to the model. No interaction is specified. The
  # association of age with log hazard is assumed to have the same slope in both groups.
  f <- reformulate(c(exposure, adjust_for), response = "Surv(follow_up_years, event_status == 1L)")

  # coxph() fits the model to model_data, which the helper finds outside its argument
  # list. patid is read as a column of that data. robust = TRUE with cluster = patid uses
  # patient-level contributions to calculate sandwich standard errors. The fit has no
  # matching weights and no separate baseline hazard per matched set. Patient clustering
  # alone does not account for every possible dependence within a matched set.
  #
  # ties = "efron" approximates the partial likelihood when several events have the same
  # recorded time. This differs from deciding which endpoint wins when one person has
  # dementia and death on the same day. That rule was applied much earlier.
  #
  # x = keep_x controls whether the expanded numerical predictor matrix is retained in the
  # fit. Saving it helps cox.zph() and uses more memory. na.action = na.fail stops if the
  # model frame has missing values rather than silently fitting on fewer rows.
  coxph(f, data = model_data, cluster = patid, robust = TRUE, ties = "efron",
        x = keep_x, na.action = na.fail)
}

# READING THE LABEL DICTIONARY
# coeff_names is a named character vector. The left side is the exact coefficient name
# that R uses. The right side is the human-readable label. Editing these labels changes
# the output wording only. Neither the coding nor the reference group is set by this
# dictionary.
#
# With ordinary treatment contrasts, a six-level BMI factor supplies five coefficients.
# The implicit reference has no row. For example, bmi_cat40+ compares the 40+ level with
# the first level of the factor. Check levels(model_data$bmi_cat) before trusting the
# printed reference. NA and a literal Missing level behave differently.
#
# A warning about “variable 4” refers to the fourth numerical coefficient in that fit.
# Factors may consume several columns, so counting names in the formula can mislead. The
# exploratory and subgroup fits need not have the same fourth coefficient.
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
  "advanced_ckd_subgrouphaemodialysis"        = "Haemodialysis (vs control)",
  "advanced_ckd_subgroupperitoneal_dialysis"  = "Peritoneal dialysis (vs control)",
  "advanced_ckd_subgrouptransplant"           = "Kidney transplant (vs control)"
)

# HELPER  cox_table(fit)
# summary() dispatches to the method for a fitted Cox model. Two matrices hold the
# results. rownames() reads the coefficient names. The local object terms here is just a
# vector of text. coeff_names[terms] retrieves labels in exactly that order. unname()
# strips the lookup names and coalesce() falls back to the original name when a label is
# absent.
#
# In s$conf.int[, "exp(coef)"], every row of a named column is selected. These ratios and
# limits are already exponentiated. The last column is the two-sided Wald p-value for a
# zero coefficient, equivalent to HR = 1. The output contains individual contrasts. It
# does not give a joint test for a whole multi-level factor.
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

# HELPER  forest_plot(results)
# The input is the results table, so drawing the plot fits no models. rev() reverses the
# display order so the first table row is at the top. geom_vline() marks HR = 1.
# geom_segment() draws each interval horizontally at the row's y position. geom_point()
# places the estimate. scale_x_log10() makes 0.5 and 2 equally distant from 1.
#
# A value displayed as 0.00 can be a rounded tiny estimate. Check warnings before
# interpreting it. A non-positive value cannot be shown on a log axis.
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

# HELPER  save_cox(fit, name)
# One fitted model gives a table and a plot. The second filename adds _plot. invisible()
# still returns results to an assignment, but avoids automatically printing the whole
# table when calling the helper interactively.
save_cox <- function(fit, name) {
  results <- cox_table(fit)
  save_output(results, name)
  save_output(forest_plot(results), paste0(name, "_plot"))
  invisible(results)
}

# MODEL 1  character(0) is an empty character vector. The exposure remains in the model
# because fit_cox always includes it. No adjustment variables are added. keep_x = TRUE
# retains the predictor matrix for diagnostics.
unadjusted_cox <- fit_cox(character(0), keep_x = TRUE)
save_cox(unadjusted_cox, "cox_unadjusted")

# WHAT DOES THE PROPORTIONAL HAZARDS CHECK DO?
# cox.zph() examines whether the estimated association varies systematically with time. At
# each event, a Schoenfeld residual compares the observed covariate with its
# model-weighted expectation among those at risk. The test uses a time transformation, by
# default based on the KM curve.
#
# The printed rows test model terms and GLOBAL tests them jointly where applicable. A
# small p-value suggests time variation. A large one cannot prove proportionality. In a
# plot of the estimated coefficient over time, proportional hazards corresponds to a
# broadly horizontal relationship. A horizontal line at zero additionally represents HR =
# 1. These are different questions.
#
# The robust standard errors used in the fitted HR table do not automatically make cox.zph
# a patient-clustered test. Read this as a diagnostic together with the plots and the
# numbers still at risk.
ph_check_unadjusted <- cox.zph(unadjusted_cox)
print(ph_check_unadjusted)
save_output(ph_check_unadjusted, "ph_check_unadjusted")

# MODELS 2 AND 3  R evaluates the inner fit_cox() first. save_cox() receives its fitted
# object. Both use the same rows as model 1. Comparing 2 and 3 compares different
# adjustment sets. Model 3 does not automatically contain every term in model 2.
save_cox(fit_cox(sociodemographic), "cox_sociodemographic")
save_cox(fit_cox(risk_factors), "cox_risk_factors")

# READ CLOSELY  MODEL 1.5
# The uploaded call passes character(0) again. The earlier vector named for_modification
# is never passed to this call. The fit therefore duplicates model 1 under a different
# filename. For an age-adjusted exploratory model the first argument would have to be
# for_modification. This annotation leaves the actual call unchanged.
for_modification_cox <- fit_cox(character(0), keep_x = TRUE)
save_cox(for_modification_cox, "cox_for_modification")
ph_check_for_modification <- cox.zph(for_modification_cox)
print(ph_check_for_modification)
save_output(ph_check_for_modification, "ph_check_for_modification")

# MODEL 4  c(full) has the same terms as full here. The result stays in dementia_cox and
# its table is returned to cox_results. print() on a tibble with n and width both set to
# Inf asks for all rows and all columns.
#
# TRY just after fitting this model, while the intended outcome is active
#   print(outcome)
#   formula(dementia_cox)
#   head(names(coef(dementia_cox)))
#   levels(model_data$bmi_cat)
# formula() retrieves the fitted specification. head() displays the first few entries.
# coef() returns log hazard ratios. Compare the printed names with the label dictionary.
dementia_cox <- fit_cox(c(full), keep_x = TRUE)
cox_results <- save_cox(dementia_cox, "cox_full")
print(cox_results, width = Inf, n = Inf)

# Saving the whole diagnostic object preserves the residual information for later
# plotting. To select a term directly in the plot method, try plot(ph_check, var =
# "is_case"). A factor term can have several coefficients but a single joint diagnostic
# row.
# Full-model proportional-hazards check. The object supports plot(ph_check)
# interactively, or plot(ph_check["is_case"]) for CKD status alone.
ph_check <- cox.zph(dementia_cox)
print(ph_check)
save_output(ph_check, "ph_check")

# 09   Replace CKD status with baseline stage or KRT modality -------------------
#
# The exposure argument changes the comparison. These calls replace the binary is_case
# term with a factor representing the group at index. They do not add both terms together.
# With control as the first level, each remaining level is compared with the same pooled
# controls. Later changes in treatment do not move a row into a new group.
#
# The calls repeat the four adjustment sets. The last fit is retained for the PH check.
# The outcome loop repeats this entire sequence for all three outcomes.
#
# READ CLOSELY  The uploaded code does not combine HD and PD. It uses whatever group is
# stored in advanced_ckd_subgroup. The label dictionary lists both modalities separately.
# In your example, no dementia events occurred in 167 PD records. A coefficient can drift
# towards minus infinity as the likelihood stabilises. A near-zero HR and its Wald
# interval are then unreliable.
#
# TRY after the subgroup model
#   names(coef(dementia_cox_subgroup))[4]
#   with(model_data, table(advanced_ckd_subgroup, event_status))
# with() evaluates the expression using columns of model_data. The first line checks which
# coefficient the current model calls number 4. The second checks events, deaths and
# censorings by group. Event counts alone do not tell us how long each group was followed.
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

# 10   Define the four cause groups and their own analysis population -----------
#
# This if block runs only during the first pass. “Cause” here means the recorded or
# presumed cause of advanced CKD. “Cause-specific hazard” refers to which outcome is being
# modelled in the presence of death. These two uses of the word cause are independent.
#
# Script 09 supplies the exposure. Control is the reference. Renal-limited denotes
# selected diagnoses without diabetes or specified systemic diagnoses. Presumed diabetic
# nephropathy uses at least ten years of diabetes without a listed alternative cause. The
# last group contains other advanced CKD. Treat the diabetes definition as an operational
# proxy.
# CKD cause groups, all-cause dementia only. No duration requirement in this sample.
if (outcome == "alldementia") {

  # setdiff() removes diabetes_duration_cat because duration helps define the exposure.
  # This changes both the formula and who needs complete data. “No duration requirement”
  # here means no separate non-missing duration covariate is required. Duration still
  # matters when assigning a record to the presumed nephropathy group.
  cause_risk <- setdiff(risk_factors, "diabetes_duration_cat")
  cause_full <- setdiff(full, "diabetes_duration_cat")

  # list() can store vectors of different lengths under names. unlist() flattens their
  # contents. unique() removes duplicate column names. Filtering competing_data afresh
  # allows an otherwise eligible record missing diabetes duration to enter cause_data,
  # even if it was excluded from model_data.
  cause_models <- list(unadjusted = character(), sociodemographic = sociodemographic,
                       risk_factors = cause_risk, full = cause_full)
  cause_data <- competing_data %>%
    filter(if_all(all_of(unique(c("patid", unlist(cause_models)))), ~ !is.na(.x)))

  # table() counts factor levels. all(... > 0) requires every retained level to have at
  # least one record. This does not check event counts, missing group values, level order
  # or estimability.
  stopifnot(all(table(cause_data$advanced_ckd_cause_group) > 0))

  # HELPER  count_cause(d, sample_name)
  # The same counting code runs once for everyone eligible for curves and once for the new
  # Cox sample. n() counts index records while n_distinct(patid) counts distinct patients
  # within that group. A patient can appear in more than one group at different times. Do
  # not sum distinct-person counts across groups to infer unique people in the study.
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

# 11   Draw the four-group curves -----------------------------------------------
#
  # setNames() attaches group names to four colours. This is the first executed use of
  # cause_levels in this upload. Without it the earlier RDS files may already exist when
  # the script stops here.
  cause_palette <- setNames(c("#0072B2", "#009E73", "#D55E00", "#8053A3"), cause_levels)

  # HELPER  save_cause_curve(fit, follow, name, label, state)
  # One function handles two kinds of fitted curve. state = NULL requests 1 − KM.
  # Supplying a state number selects a column of the Aalen–Johansen probability matrix.
  # The function stores both the chart and its numeric summaries.
  #
  # The regular expression ^[^=]*= means “from the beginning, consume characters up to and
  # including the first equals sign”. sub() removes that prefix. setequal() checks that
  # the resulting groups are the expected set, irrespective of order. The order remains
  # important for section 12.
  save_cause_curve <- function(fit, follow, name, label, state = NULL) {
    groups <- sub("^[^=]*=", "", names(fit$strata))
    stopifnot(setequal(groups, cause_levels))
    prob <- if (is.null(state)) 1 - fit$surv else fit$pstate[, state]
    lo <- if (is.null(state)) 1 - fit$upper else fit$lower[, state]
    hi <- if (is.null(state)) 1 - fit$lower else fit$upper[, state]

    # Attach a zero origin and repeat the labels for each stratum's set of times. This
    # branch uses the returned limits directly. Unlike curve_data(), it does not replace
    # missing bounds with point estimates.
    pts <- bind_rows(tibble(group = groups, time = 0, probability = 0, lower = 0, upper = 0),
                     tibble(group = rep(groups, fit$strata), time = fit$time,
                            probability = prob, lower = lo, upper = hi)) %>%
      mutate(group = factor(group, levels = cause_levels))

    # split() partitions the follow-up vector into a named list, one element per group.
    # The nested helper risk(t) can see the local times list. Here t can contain several
    # time points. lapply() loops over groups and vapply() loops over the individual times
    # y. times[[g]] extracts one group's durations.
    times <- split(follow, competing_data$advanced_ckd_cause_group)
    risk <- function(t) bind_rows(lapply(cause_levels, function(g) {
      tibble(group = factor(g, levels = cause_levels), time = t,
             n = vapply(t, function(y) sum(times[[g]] >= y), integer(1)))
    }))

    # The first call to risk() supplies the graph's regular grid. The second supplies the
    # numeric summary years. The graph and the table can therefore show different time
    # points without using different patient records.
    counts <- risk(seq(0, floor(max(follow)), by = risk_table_interval))
    save_output(curve_plot(pts, label, counts, cause_palette), name)

    # The anonymous function extracts each curve and identifies the most recent step by
    # year. NA_integer_ is a missing integer index. Indexing with it yields a missing
    # estimate beyond that group's maximum follow-up. The at_risk assignment relies on the
    # same group order and time order in both calculations.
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

  # The three calls parallel section 07. They change the grouping variable and keep the
  # corresponding outcome clocks. The third call passes the position of Dementia as the
  # fifth argument, which selects the state probability branch of save_cause_curve().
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

# 12   Compare two CKD groups directly using one fitted model -------------------
#
  # HELPER  cause_comparisons(fit)
  # This is the key calculation for your renal-limited versus presumed diabetic
  # nephropathy question. It uses the four-group model, including controls and other
  # advanced CKD. It does not refit on two groups. The other records still contribute to
  # estimating shared covariate effects and the event risk sets.
  #
  # cause_levels[-1] removes the first element, control. paste0() constructs the three
  # expected coefficient names. The calculation assumes ordinary treatment contrasts and
  # the following order for b
  #   1   renal-limited disease relative to control
  #   2   presumed diabetic nephropathy relative to control
  #   3   other advanced CKD relative to control
  # An unexpected order can silently reverse the meaning of the fourth row. A label
  # mismatch can make extraction fail.
  # Difference of two log HRs from the same fit, using the patient-clustered covariance.
  cause_terms <- paste0("advanced_ckd_cause_group", cause_levels[-1])
  cause_comparisons <- function(fit) {

    # coef(fit) contains log HRs. Indexing by name extracts the three exposure
    # coefficients in a known order. vcov(fit) supplies their estimated variances and
    # covariances from the robust fit. The same names select its rows and columns. drop =
    # FALSE preserves the matrix shape even when subsetting.
    b <- coef(fit)[cause_terms]
    V <- vcov(fit)[cause_terms, cause_terms, drop = FALSE]

    # HOW TO READ L
    # diag(3) makes a three-by-three identity matrix. rbind() appends one row. A row gives
    # the weights applied to the three coefficients. The first three simply copy one
    # coefficient each. The last gives −1 to renal-limited, +1 to presumed diabetic
    # nephropathy and 0 to other CKD.
    #
    # %*% is matrix multiplication. drop() removes a redundant one-column dimension. beta
    # therefore has four entries. The last is b[2] − b[1]. On exponentiating, subtraction
    # becomes division.
    #
    # ILLUSTRATION ONLY  Suppose the adjusted HRs versus controls are 0.80 for
    # renal-limited CKD and 1.20 for presumed nephropathy. Then the direct HR is 1.20 /
    # 0.80 = 1.50. At the same covariate values this means a 50% higher cause-specific
    # hazard in presumed nephropathy. It does not give an absolute five-year risk
    # difference.
    L <- rbind(diag(3), c(-1, 1, 0))
    beta <- drop(L %*% b)

    # WHY THE COVARIANCE MATTERS
    # t(L) transposes the matrix, swapping rows and columns. L %*% V %*% t(L) is the
    # covariance matrix for the four requested comparisons. With a matrix argument diag()
    # extracts its diagonal. sqrt() turns each variance into a standard error on the log
    # scale.
    #
    # For the direct comparison the variance equals V[2,2] + V[1,1] − 2 × V[1,2]. The
    # final term matters because both estimates use the same fitted data and control
    # group. Dividing endpoints of the two original confidence intervals would not produce
    # this interval.
    se <- sqrt(diag(L %*% V %*% t(L)))

    # is.finite() rules out missing or infinite results. Positive standard errors allow
    # division. These checks cannot detect every unstable estimate, so still inspect
    # convergence warnings.
    stopifnot(all(is.finite(beta)), all(is.finite(se)), all(se > 0))

    # paste() inserts spaces when making display labels. exp() converts log HRs to HRs.
    # qnorm(.975) gives about 1.96. Form the two limits on the log scale first, then
    # exponentiate them. abs() removes the sign of the z statistic. pnorm() gives a
    # standard normal tail area and multiplying by two gives the two-sided Wald p-value.
    tibble(predictor = c(paste(cause_levels[-1], "vs control"),
                         "Presumed diabetic nephropathy vs renal-limited"),
           hazard_ratio = exp(beta), lower_95_CI = exp(beta - qnorm(.975) * se),
           upper_95_CI = exp(beta + qnorm(.975) * se),
           p_value = 2 * pnorm(-abs(beta / se)))
  }

  # THE INNER LOOP
  # direct_results starts as an empty list. Each key is one named adjustment set. Use
  # [[key]] to retrieve that vector, build a formula with one common exposure and fit a
  # new model. During this loop outcome is still alldementia. Only the adjustment changes.
  direct_results <- list()
  for (key in names(cause_models)) {
    fm <- reformulate(c("advanced_ckd_cause_group", cause_models[[key]]),
                      response = "Surv(follow_up_years, event_status == 1L)")
    fit_cause <- coxph(fm, data = cause_data, cluster = patid, robust = TRUE,
                       ties = "efron", x = TRUE, na.action = na.fail)

    # The full four-row table goes into comparisons. [4, ] picks the direct comparison and
    # keeps every column. [[key]] stores that row for the eventual across-model table.
    # prefix creates distinct file stems so model 4 does not overwrite model 1.
    comparisons <- cause_comparisons(fit_cause)
    direct_results[[key]] <- comparisons[4, ]
    prefix <- paste0("cause_cox_", key)
    save_output(comparisons, prefix)
    save_output(forest_plot(comparisons), paste0(prefix, "_plot"))

    # %in% identifies the exposure coefficients and ! reverses the selection. The
    # remaining rows of the full coefficient table are the adjustment variables. For the
    # unadjusted model there are no such rows. terms = TRUE tests each factor jointly.
    # Only the PH table is saved here, so this file alone cannot recreate a residual plot.
    adjusted_terms <- cox_table(fit_cause)[!names(coef(fit_cause)) %in% cause_terms, ]
    save_output(adjusted_terms, paste0(prefix, "_covariates"))
    zph <- cox.zph(fit_cause, terms = TRUE)
    save_output(zph$table, paste0(prefix, "_ph"))
  }

  # bind_rows() stacks the four direct comparisons in the order of the list. The next
  # assignment replaces their common comparison label with the four model names. The
  # Quarto heading supplies the direction of comparison. The display names rely on the
  # loop order staying the same.
  direct <- bind_rows(direct_results)
  direct$predictor <- c("1. Unadjusted", "2. Sociodemographic", "3. Age and risk factors",
                        "4. Fully adjusted")
  print(direct)
  save_output(direct, "cause_direct")

  # basename() strips the directory from the cohort path. The report uses the resulting
  # filename to find the corresponding baseline bundle from script 10. rm() removes named
  # working objects from the current environment. It leaves the written RDS files intact.
  save_output(basename(cohort_file), "cause_source")
  rm(cause_data, fit_cause, cause_km, cause_mort, cause_aj, zph)
}

# The preceding brace closed the cause-group condition. The next brace closes the outcome
# loop. On the second and third passes R skips the cause-group block. After the final
# pass, outcome is vascular.
} # End of outcome loop

# 13   Build the HTML report from saved results ---------------------------------
#
# quarto::quarto_render() asks Quarto to execute the .qmd and produce HTML. dirname()
# moves up one directory from R tables to Outputs. file.path() adds the expected report
# filename. Sys.Date() reads the local date. format() turns it into year, month and day
# without spaces. paste0() adds the endpoint, follow-up suffix and extension.
#
# execute_params supplies a named list matching the report's parameters. The report uses
# those settings to select the RDS files. Rendering can fail even after modelling succeeds
# if the .qmd, baseline bundle, matching tables or other report inputs are missing.
#
# TRACE ONE RESULT  The all-cause direct comparison starts with cause_data, then
# fit_cause, then cause_comparisons(), then row 4 of each fit, then direct and finally
# save_output(). With the current defaults the file is
#   dementia_diagnosis_or_medication_cause_direct_full_followup.rds
# TRY reading it without fitting models again
#   f <- file.path(output_dir, paste0("dementia_", endpoint,
#                                    "_cause_direct", output_suffix, ".rds"))
#   print(readRDS(f))
# Render the Quarto report with the specified parameters. The report will read the saved RDS files.
quarto::quarto_render(
  input = file.path(dirname(output_dir), "Analysis_outputs_cause.qmd"),
  output_format = "html",
  output_file = paste0(format(Sys.Date(), "%Y%m%d"),"dementia_cause_", endpoint, output_suffix, ".html"),
  execute_params = list(
    report_endpoint = endpoint,
    report_suffix   = output_suffix
  )
)

# 14   Reading checklist and R help ---------------------------------------------
#
# When explaining the analysis to a colleague, try answering each question from the named
# section before inspecting the results.
#
# 03  If dementia and death share a date, which is counted first?
# 04  Why can model 1 exclude a record whose exposure and outcome are known?
# 07  What happens to someone who dies before dementia in each curve?
# 08  What does a horizontal Schoenfeld curve above zero suggest?
# 10  Why might cause_data have more records than model_data?
# 12  Which two entries in b determine the sign of the direct comparison?
#
# R's help pages give the argument definitions for the version installed on your computer.
# Try these at the console.
#   help("across", package = "dplyr")
#   help("Surv", package = "survival")
#   help("survfit.formula", package = "survival")
#   help("coxph", package = "survival")
#   help("cox.zph", package = "survival")
#   help("geom_step", package = "ggplot2")
#   help("plot_layout", package = "patchwork")
#   help("quarto_render", package = "quarto")
#
# End of reading notes. No patient data or fitted results are included in this file.

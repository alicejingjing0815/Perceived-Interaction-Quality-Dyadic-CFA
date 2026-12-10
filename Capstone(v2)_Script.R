##9545 Capstone (V2: Revised)
#Title: Perceived Interaction Quality_v2
#Subtitle: Dyadic Confirmatory Factor Analysis & Measurement Invariance

# Part 1. Introduction and Research Questions
## 1.1 Background
## 1.2 Research Questions
## 1.3 Expectations and Analytic Approach
## 1.4 Dataset
## 1.5 Conceptual Dyadic Model

# Part 2. Data Preparation and Validation
## 2.1 Load Packages and Import Data
#| label: setup
library(readr)
library(dplyr)
library(tidyr)
library(tibble)
library(psych)
library(gt)
library(lavaan)
library(ggplot2)
library(semPlot)

options(dplyr.summarise.inform = FALSE)

piq_raw <- readr::read_csv(
  "piq_scored_all.csv",
  show_col_types = FALSE
)


## 2.2 Define Variables and Analysis Helpers
#| label: helpers
qi_items_9 <- paste0("QI", 1:9)

id_columns <- c(
  "StudySessionID",
  "ConversationNum",
  "PID",
  "ptrID"
)

required_columns <- c(id_columns, qi_items_9)
missing_columns <- setdiff(required_columns, names(piq_raw))

if (length(missing_columns) > 0L) {
  stop(
    "Required columns are missing: ",
    paste(missing_columns, collapse = ", ")
  )
}

fit_indices <- c(
  "chisq", "df", "pvalue",
  "cfi", "tli", "rmsea",
  "rmsea.ci.lower", "rmsea.ci.upper",
  "srmr"
)

fit_row <- function(fit, label) {
  values <- lavaan::fitMeasures(fit, fit_indices)
  tibble::as_tibble_row(as.list(values)) |>
    mutate(
      Model = label,
      N = as.integer(lavaan::lavInspect(fit, "nobs")),
      .before = 1
    )
}

show_fit <- function(table) {
  table |>
    gt::gt() |>
    gt::cols_label(
      N = "Records",
      chisq = "Chi-square",
      df = "df",
      pvalue = "p",
      cfi = "CFI",
      tli = "TLI",
      rmsea = "RMSEA",
      rmsea.ci.lower = "90% CI lower",
      rmsea.ci.upper = "90% CI upper",
      srmr = "SRMR"
    ) |>
    gt::fmt_integer(columns = c(N, df)) |>
    gt::fmt_number(columns = chisq, decimals = 2) |>
    gt::fmt_number(
      columns = c(
        pvalue, cfi, tli, rmsea,
        rmsea.ci.lower, rmsea.ci.upper, srmr
      ),
      decimals = 3
    ) |>
    gt::sub_missing(missing_text = "—")
}


partner_correlation <- function(fit) {
  unname(
    lavaan::lavInspect(fit, "cor.lv")["quality_A", "quality_B"]
  )
}



# Check whether the model converged
check_fit <- function(fit) {
  if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
    stop("A model did not converge. Inspect it before interpreting results.")
  }
  invisible(fit)
}

## 2.3 Select IDs and Item Responses
#| label: select-data
# Select the required analysis columns (824 individual rating records)
piq_dat <- piq_raw |>
  select(all_of(required_columns))

numeric_items <- vapply(piq_dat[qi_items_9], is.numeric, logical(1))
if (!all(numeric_items)) {
  stop("All QI items must be numeric before analysis.")
}

glimpse(piq_dat)


## 2.4 Check ID Completeness and Self-Ratings
#| label: id-checks
id_check <- piq_dat |>
  summarise(
    rating_records = n(),
    missing_session = sum(is.na(StudySessionID)),
    missing_round = sum(is.na(ConversationNum)),
    missing_PID = sum(is.na(PID)),
    missing_partner = sum(is.na(ptrID)),
    self_ratings = sum(PID == ptrID, na.rm = TRUE)
  )

id_check |>
  gt::gt() |>
  gt::tab_header(title = "ID and Rating-Record Checks")



## 2.5 Summarize Item Responses
#| label: item-descriptives
item_descriptives <- piq_dat |>
  select(all_of(qi_items_9)) |>
  psych::describe() |>
  as.data.frame() |>
  tibble::rownames_to_column("Item") |>
  select(Item, n, mean, sd, median, min, max, skew, kurtosis)

item_descriptives |>
  gt::gt() |>
  gt::tab_header(
    title = "Item Descriptive Statistics",
    subtitle = "Perceived interaction quality (9 items)"
  ) |>
  gt::cols_label(
    n = "N", mean = "M", sd = "SD", median = "Median",
    min = "Min", max = "Max", skew = "Skewness", kurtosis = "Kurtosis"
  ) |>
  gt::fmt_number(
    columns = c(mean, sd, median, skew, kurtosis),
    decimals = 2
  ) |>
  gt::tab_source_note(
    source_note = "N represents nonmissing rating records, not independent participants."
  )


# Part 3. Preliminary One-Factor CFA (Individual Rating Records)
## 3.1 Test 1: Initial Nine-Item One-Factor Model
#| label: prelim-test1
qi_model1 <- "
  perceived_interaction_quality =~
    QI1 + QI2 + QI3 + QI4 + QI5 + QI6 + QI7 + QI8 + QI9
"

qi_fit1 <- lavaan::cfa(
  model = qi_model1,
  data = piq_dat,
  estimator = "ML",
  missing = "ML",
  std.lv = TRUE
) |>
  check_fit()

summary(qi_fit1, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)



lavaan::modindices(qi_fit1) |>
  filter(op == "~~", lhs != rhs) |>
  arrange(desc(mi)) |>
  select(lhs, op, rhs, mi, epc, sepc.all) |>
  slice_head(n = 10) |>
  gt::gt() |>
  gt::tab_header(title = "Top Modification Indices (Test 1)") |>
  gt::fmt_number(columns = c(mi, epc, sepc.all), decimals = 3)


## 3.2 Test 2: Nine-Item Model with QI8–QI9 Residual Covariance
#| label: prelim-test2
qi_model2 <- "
  perceived_interaction_quality =~
    QI1 + QI2 + QI3 + QI4 + QI5 + QI6 + QI7 + QI8 + QI9
    
  QI8 ~~ QI9
"

qi_fit2 <- lavaan::cfa(
  model = qi_model2,
  data = piq_dat,
  estimator = "ML",
  missing = "ML",
  std.lv = TRUE
) |>
  check_fit()

summary(qi_fit2, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


## 3.3 Test 3 (Revised): Nine-Item Bifactor / Specific-Factor Model for QI8–QI9
#| label: prelim-bifactor
qi_model_bi <- "
  perceived_interaction_quality =~
    QI1 + QI2 + QI3 + QI4 + QI5 + QI6 + QI7 + QI8 + QI9

  # Specific Factor for QI8-QI9
  affect_specific =~ s1*QI8 + s1*QI9

  # Constrain the general and specific factors to be orthogonal
  perceived_interaction_quality ~~ 0*affect_specific
"

qi_fit_bi <- lavaan::cfa(
  model = qi_model_bi,
  data = piq_dat,
  estimator = "ML",
  missing = "ML",
  std.lv = TRUE
) |>
  check_fit()

summary(qi_fit_bi, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


## 3.4 Summarize Preliminary Model Fit and Standardized Loadings
#| label: prelim-summary
individual_fit_table <- bind_rows(
  fit_row(qi_fit1, "Test 1: Nine-item one-factor CFA"),
  fit_row(qi_fit2, "Test 2: Nine-item CFA + QI8–QI9 residual covariance"),
  fit_row(qi_fit_bi, "Test 3 (Revised): Nine-item bifactor (QI8–QI9 specific factor)")
)

individual_fit_table |>
  show_fit() |>
  gt::tab_header(title = "Preliminary Nine-Item CFA Results") |>
  gt::tab_source_note(
    source_note = "Rows represent individual rating records (N = 824)."
  )


# Part 4. Construct the Dyadic Dataset
## 4.1 Assign Partner Labels (Indistinguishable Dyads)
#| label: assign-partners
piq_pair_long <- piq_dat |>
  mutate(
    A_ID = pmin(PID, ptrID),
    B_ID = pmax(PID, ptrID),
    member = if_else(PID == A_ID, "A", "B")
  )


## 4.2 Check Reciprocal Pair Completeness
#| label: pair-completeness
pair_check <- piq_pair_long |>
  group_by(StudySessionID, ConversationNum, A_ID, B_ID) |>
  summarise(
    n_records = n(),
    n_A = sum(member == "A"),
    n_B = sum(member == "B"),
    .groups = "drop"
  )

pair_check |>
  count(n_records, n_A, n_B, name = "Conversations") |>
  gt::gt() |>
  gt::tab_header(title = "Reciprocal Pair Completeness")

incomplete_pairs <- pair_check |>
  filter(n_records != 2L | n_A != 1L | n_B != 1L)

if (nrow(incomplete_pairs) > 0L) {
  print(incomplete_pairs)
  stop("Some conversations do not have exactly one rating per partner.")
}


## 4.3 Reshape to Wide Format (piq_dyad)
#| label: reshape-dyad
piq_dyad <- piq_pair_long |>
  select(
    StudySessionID, ConversationNum, A_ID, B_ID, member,
    all_of(qi_items_9)
  ) |>
  pivot_wider(
    id_cols = c(StudySessionID, ConversationNum, A_ID, B_ID),
    names_from = member,
    values_from = all_of(qi_items_9),
    names_glue = "{.value}_{member}"
  ) |>
  arrange(StudySessionID, ConversationNum, A_ID, B_ID)

stopifnot(
  nrow(piq_dyad) == nrow(pair_check),
  nrow(piq_dat) == 2L * nrow(piq_dyad)
)

glimpse(piq_dyad)


#4.4 Summarize the Analytic Sample
#| label: sample-summary
sample_summary <- tibble(
  Unit = c(
    "Individual rating records",
    "Participants (session–PID combinations)",
    "Sessions",
    "Reciprocally matched conversations"
  ),
  N = c(
    nrow(piq_dat),
    piq_dat |> distinct(StudySessionID, PID) |> nrow(),
    n_distinct(piq_dat$StudySessionID),
    nrow(piq_dyad)
  )
)

sample_summary |>
  gt::gt() |>
  gt::tab_header(title = "Analytic Sample Summary") |>
  gt::fmt_integer(columns = N)


# Part 5. Dyadic Confirmatory Factor Analysis
## 5.1 Model D1: Initial Nine-Item Dyadic CFA (Baseline)
#| label: dyad-d1
qi_dyad_model_d1 <- "
  quality_A =~
    QI1_A + QI2_A + QI3_A + QI4_A + QI5_A + QI6_A + QI7_A + QI8_A + QI9_A
  quality_B =~
    QI1_B + QI2_B + QI3_B + QI4_B + QI5_B + QI6_B + QI7_B + QI8_B + QI9_B

  quality_A ~~ quality_B
"

qi_dyad_fit_d1 <- lavaan::cfa(
  model = qi_dyad_model_d1,
  data = piq_dyad,
  estimator = "ML",
  missing = "ML",
  std.lv = TRUE
) |>
  check_fit()

summary(qi_dyad_fit_d1, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


## 5.2 Model D2: Dyadic CFA with Cross-Partner Item Residual Covariances (Modeling by Design)
#| label: dyad-d2
qi_dyad_model_d2 <- "
  quality_A =~
    QI1_A + QI2_A + QI3_A + QI4_A + QI5_A + QI6_A + QI7_A + QI8_A + QI9_A
  quality_B =~
    QI1_B + QI2_B + QI3_B + QI4_B + QI5_B + QI6_B + QI7_B + QI8_B + QI9_B

  quality_A ~~ quality_B

  # Cross-Partner Covariances（Modeling by design）
  QI1_A ~~ QI1_B
  QI2_A ~~ QI2_B
  QI3_A ~~ QI3_B
  QI4_A ~~ QI4_B
  QI5_A ~~ QI5_B
  QI6_A ~~ QI6_B
  QI7_A ~~ QI7_B
  QI8_A ~~ QI8_B
  QI9_A ~~ QI9_B
"

qi_dyad_fit_d2 <- lavaan::cfa(
  model = qi_dyad_model_d2,
  data = piq_dyad,
  estimator = "ML",
  missing = "ML",
  std.lv = TRUE
) |>
  check_fit()

summary(qi_dyad_fit_d2, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


## 5.3 Model D3: Dyadic CFA with Cross-Partner Covariances + Within-Partner QI8–QI9 Residual Covariances
#| label: dyad-d3
qi_dyad_model_d3 <- "
# General interaction quality factor
  quality_A =~
    QI1_A + QI2_A + QI3_A + QI4_A + QI5_A + QI6_A + QI7_A + QI8_A + QI9_A
  quality_B =~
    QI1_B + QI2_B + QI3_B + QI4_B + QI5_B + QI6_B + QI7_B + QI8_B + QI9_B

  quality_A ~~ quality_B

  # Cross-Partner Covariances
  QI1_A ~~ QI1_B
  QI2_A ~~ QI2_B
  QI3_A ~~ QI3_B
  QI4_A ~~ QI4_B
  QI5_A ~~ QI5_B
  QI6_A ~~ QI6_B
  QI7_A ~~ QI7_B
  QI8_A ~~ QI8_B
  QI9_A ~~ QI9_B

  # Within-Partner QI8–QI9 Residual Covariances
  QI8_A ~~ QI9_A
  QI8_B ~~ QI9_B
"

qi_dyad_fit_d3 <- lavaan::cfa(
  model = qi_dyad_model_d3,
  data = piq_dyad,
  estimator = "ML",
  missing = "ML",
  std.lv = TRUE
) |>
  check_fit()

summary(qi_dyad_fit_d3, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


## 5.4 Model D4: Dyadic Bifactor / Specific-Factor Model (QI8–QI9 Specific Factors)
#| label: dyad-d4-bifactor
qi_dyad_model_d4 <- "
  # General interaction quality factor
  quality_A =~
    QI1_A + QI2_A + QI3_A + QI4_A + QI5_A + QI6_A + QI7_A + QI8_A + QI9_A
  quality_B =~
    QI1_B + QI2_B + QI3_B + QI4_B + QI5_B + QI6_B + QI7_B + QI8_B + QI9_B

  # Specific factor for QI8–QI9
  spec_A =~ sA*QI8_A + sA*QI9_A
  spec_B =~ sB*QI8_B + sB*QI9_B

  # General factors are correlated
  # Specific factors are orthogonal to the general factors
  quality_A ~~ quality_B
  quality_A ~~ 0*spec_A + 0*spec_B
  quality_B ~~ 0*spec_A + 0*spec_B
  spec_A ~~ 0*spec_B

  # Cross-Partner Covariances
  QI1_A ~~ QI1_B
  QI2_A ~~ QI2_B
  QI3_A ~~ QI3_B
  QI4_A ~~ QI4_B
  QI5_A ~~ QI5_B
  QI6_A ~~ QI6_B
  QI7_A ~~ QI7_B
  QI8_A ~~ QI8_B
  QI9_A ~~ QI9_B
"

qi_dyad_fit_d4 <- lavaan::cfa(
  model = qi_dyad_model_d4,
  data = piq_dyad,
  estimator = "ML",
  missing = "ML",
  std.lv = TRUE
) |>
  check_fit()

summary(qi_dyad_fit_d4, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)



library(semPlot)
semPaths(
  qi_dyad_fit_d4,
  whatLabels = "std",               
  layout = "tree2",                
  bifactor = c("quality_A", "quality_B"), 
  nCharNodes = 0,                   
  edge.label.cex = 0.65,            
  edge.label.position = 0.6,        
  sizeMan = 4.5,                    
  sizeLat = 7,                      
  residuals = FALSE,                
  intercepts = FALSE,               
  mar = c(4, 2, 4, 2)               
)


## 5.5 Compare Dyadic Model Fit and Partner Latent Correlations
#| label: dyad-compare
dyadic_fit_table <- bind_rows(
  fit_row(qi_dyad_fit_d1, "D1: Nine-item dyadic CFA (baseline)"),
  fit_row(qi_dyad_fit_d2, "D2: + Cross-partner item residual covariances"),
  fit_row(qi_dyad_fit_d3, "D3: + Cross-partner & QI8–QI9 residual covariances"),
  fit_row(qi_dyad_fit_d4, "D4: + Cross-partner cov & QI8–QI9 specific factors")
) |>
  mutate(
    Partner_latent_r = c(
      partner_correlation(qi_dyad_fit_d1),
      partner_correlation(qi_dyad_fit_d2),
      partner_correlation(qi_dyad_fit_d3),
      partner_correlation(qi_dyad_fit_d4)
    )
  )

dyadic_fit_table |>
  show_fit() |>
  gt::fmt_number(columns = Partner_latent_r, decimals = 3) |>
  gt::cols_label(Partner_latent_r = "Partner latent r") |>
  gt::tab_header(title = "Dyadic CFA Model Fit & Partner Latent Correlations")


## 5.6 Nested Model Chi-Square Comparison (D1 vs D2 vs D3)
anova(qi_dyad_fit_d1, qi_dyad_fit_d2, qi_dyad_fit_d3)

# Part 6. Dyadic Measurement Invariance (Partner A vs. Partner B)
## 6.1 Configural Invariance Model
#| label: inv-configural
qi_inv_config_model <- "
 # General interaction quality factor
  quality_A =~
    QI1_A + QI2_A + QI3_A + QI4_A + QI5_A + QI6_A + QI7_A + QI8_A + QI9_A
  quality_B =~
    QI1_B + QI2_B + QI3_B + QI4_B + QI5_B + QI6_B + QI7_B + QI8_B + QI9_B

  quality_A ~~ 1*quality_A
  quality_B ~~ 1*quality_B
  quality_A ~~ quality_B

 # Cross-Partner Covariances
  QI1_A ~~ QI1_B
  QI2_A ~~ QI2_B
  QI3_A ~~ QI3_B
  QI4_A ~~ QI4_B
  QI5_A ~~ QI5_B
  QI6_A ~~ QI6_B
  QI7_A ~~ QI7_B
  QI8_A ~~ QI8_B
  QI9_A ~~ QI9_B
  
 # Within-Partner QI8-QI9 Residual Covariances
  QI8_A ~~ QI9_A
  QI8_B ~~ QI9_B
"

qi_inv_config_fit <- lavaan::cfa(
  model = qi_inv_config_model,
  data = piq_dyad,
  estimator = "ML",
  missing = "ML",
  meanstructure = TRUE,
  auto.fix.first = FALSE
) |>
  check_fit()


## 6.2 Metric (Loading) Invariance Model
#| label: inv-metric
qi_inv_metric_model <- "
  # Use identical labels l1–l9 to constrain corresponding loadings to be equal across Partner A and Partner B
  quality_A =~
    l1*QI1_A + l2*QI2_A + l3*QI3_A + l4*QI4_A + l5*QI5_A +
    l6*QI6_A + l7*QI7_A + l8*QI8_A + l9*QI9_A
  quality_B =~
    l1*QI1_B + l2*QI2_B + l3*QI3_B + l4*QI4_B + l5*QI5_B +
    l6*QI6_B + l7*QI7_B + l8*QI8_B + l9*QI9_B

  # Fix Partner A's latent variance to 1 as the reference; freely estimate Partner B's latent variance
  quality_A ~~ 1*quality_A
  quality_B ~~ NA*quality_B
  quality_A ~~ quality_B

  # Cross-Partner Covariances
  QI1_A ~~ QI1_B
  QI2_A ~~ QI2_B
  QI3_A ~~ QI3_B
  QI4_A ~~ QI4_B
  QI5_A ~~ QI5_B
  QI6_A ~~ QI6_B
  QI7_A ~~ QI7_B
  QI8_A ~~ QI8_B
  QI9_A ~~ QI9_B
  
   # Within-Partner QI8-QI9 Residual Covariances
  QI8_A ~~ QI9_A
  QI8_B ~~ QI9_B
"

qi_inv_metric_fit <- lavaan::cfa(
  model = qi_inv_metric_model,
  data = piq_dyad,
  estimator = "ML",
  missing = "ML",
  meanstructure = TRUE,
  auto.fix.first = FALSE
) |>
  check_fit()


## 6.3 Scalar (Intercept) Invariance Model
#| label: inv-scalar
qi_inv_scalar_model <- "
  # Equal factor loadings (l1–l9)
  quality_A =~
    l1*QI1_A + l2*QI2_A + l3*QI3_A + l4*QI4_A + l5*QI5_A +
    l6*QI6_A + l7*QI7_A + l8*QI8_A + l9*QI9_A
  quality_B =~
    l1*QI1_B + l2*QI2_B + l3*QI3_B + l4*QI4_B + l5*QI5_B +
    l6*QI6_B + l7*QI7_B + l8*QI8_B + l9*QI9_B

  # Equal intercepts (i1–i9)
  QI1_A ~ i1*1
  QI1_B ~ i1*1
  QI2_A ~ i2*1
  QI2_B ~ i2*1
  QI3_A ~ i3*1
  QI3_B ~ i3*1
  QI4_A ~ i4*1
  QI4_B ~ i4*1
  QI5_A ~ i5*1
  QI5_B ~ i5*1
  QI6_A ~ i6*1
  QI6_B ~ i6*1
  QI7_A ~ i7*1
  QI7_B ~ i7*1
  QI8_A ~ i8*1
  QI8_B ~ i8*1
  QI9_A ~ i9*1
  QI9_B ~ i9*1

  # Fix A latent mean to 0 and variance to 1; free B latent mean and variance
  quality_A ~ 0*1
  quality_B ~ NA*1
  quality_A ~~ 1*quality_A
  quality_B ~~ NA*quality_B
  quality_A ~~ quality_B

  # Cross-Partner Covariances
  QI1_A ~~ QI1_B
  QI2_A ~~ QI2_B
  QI3_A ~~ QI3_B
  QI4_A ~~ QI4_B
  QI5_A ~~ QI5_B
  QI6_A ~~ QI6_B
  QI7_A ~~ QI7_B
  QI8_A ~~ QI8_B
  QI9_A ~~ QI9_B
  
  # Within-Partner QI8-QI9 Residual Covariance
  QI8_A ~~ QI9_A
  QI8_B ~~ QI9_B
"

qi_inv_scalar_fit <- lavaan::cfa(
  model = qi_inv_scalar_model,
  data = piq_dyad,
  estimator = "ML",
  missing = "ML",
  meanstructure = TRUE,
  auto.fix.first = FALSE
) |>
  check_fit()


### Check
lavaan::parTable(qi_inv_config_fit) |>
  filter(op == "=~") |>
  select(lhs, op, rhs, free, ustart, label)


## 6.4 Evaluate Measurement Invariance
#| label: inv-compare
invariance_fit_table <- bind_rows(
  fit_row(qi_inv_config_fit, "1. Configural invariance"),
  fit_row(qi_inv_metric_fit, "2. Metric (loading) invariance"),
  fit_row(qi_inv_scalar_fit, "3. Scalar (intercept) invariance")
) |>
  mutate(
    Delta_CFI = c(NA_real_, diff(cfi)),
    Delta_RMSEA = c(NA_real_, diff(rmsea))
  )

invariance_fit_table |>
  show_fit() |>
  gt::fmt_number(columns = c(Delta_CFI, Delta_RMSEA), decimals = 3) |>
  gt::cols_label(
    Delta_CFI = "ΔCFI",
    Delta_RMSEA = "ΔRMSEA"
  ) |>
  gt::tab_header(title = "Dyadic Measurement Invariance (Partner A vs. Partner B)")

lavaan::lavTestLRT(
  qi_inv_config_fit,
  qi_inv_metric_fit,
  qi_inv_scalar_fit
) |>
  as.data.frame() |>
  tibble::rownames_to_column("Model") |>
  gt::gt() |>
  gt::tab_header(title = "Measurement Invariance LRT Comparison") |>
  gt::fmt_number(columns = where(is.numeric), decimals = 3)


# Part 7. Visualize the Findings
## 7.1 Observed Partner Mean Scores (All 9 Items)
#| label: plot-observed-means
partner_scores <- piq_dyad |>
  mutate(
    mean_A = rowMeans(as.matrix(pick(all_of(paste0(qi_items_9, "_A")))), na.rm = TRUE),
    mean_B = rowMeans(as.matrix(pick(all_of(paste0(qi_items_9, "_B")))), na.rm = TRUE)
  ) |>
  filter(is.finite(mean_A), is.finite(mean_B))

ggplot(partner_scores, aes(x = mean_A, y = mean_B)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.40, colour = "#216869", size = 2) +
  scale_x_continuous(breaks = 1:7) +
  scale_y_continuous(breaks = 1:7) +
  coord_fixed(xlim = c(1, 7), ylim = c(1, 7)) +
  labs(
    title = "Observed Nine-Item Mean Scores Across Partners",
    x = "Partner A observed mean QI score",
    y = "Partner B observed mean QI score"
  ) +
  theme_minimal(base_size = 12)


## 7.2 Path Diagram of the Final Invariant Dyadic CFA Model
#| label: plot-sempaths
#| fig-width: 8
#| fig-height: 8

semPlot::semPaths(
  object = qi_inv_scalar_fit,
  what = "paths",
  whatLabels = "std",
  layout = "tree",
  style = "ram",
  rotation = 2,
  nCharNodes = 0,
  intercepts = FALSE,
  residuals = FALSE,
  exoCov = TRUE,
  sizeMan = 6,        
  sizeMan2 = 3.2,      
  sizeLat = 8,
  edge.label.cex = 0.75,
  nDigits = 2,
  fade = FALSE,
  mar = c(2, 4, 2, 6)   
)


# Part 8. Results, Interpretation, and Limitations
## 8.1 Measurement Structure
## 8.2 Partner Association and Measurement Invariance
## 8.3 Limitations and Next Steps



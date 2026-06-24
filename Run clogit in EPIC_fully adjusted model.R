# =============================================================================
# Fully Adjusted Conditional Logistic Regression (clogit) Models
# Study:   EPIC (European Prospective Investigation into Cancer and Nutrition)
# Design:  Nested case-control | Matched pairs

# Purpose: Run fully adjusted clogit models for each protein across multiple
#          subgroup stratifications (overall, grade, stage, aggressiveness,
#          time-to-diagnosis, age at diagnosis). Export pooled results as CSV.
#
# Adjustment variables:
#   age_blood, BMI (bmig4), education (educ), diabetes (diabetic),
#   alcohol (alcg), smoking (smok), matched set (strata)
#
# Input:   WS_QC_Proteomics_Nov14.RData  (contains: comb_dat)
# Outputs: Fully_adjusted_clogit_results.csv
#          WS_fully_adj_clogit.RData
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Setup
# -----------------------------------------------------------------------------

rm(list = ls())

libs <- c("tidyverse", "data.table", "survival", "lubridate")
lapply(libs, require, character.only = TRUE)

# !! Update these paths before running !!
data_wd   <- "path-to-data"
output_wd <- "path-to-output"

setwd(data_wd)
load("your_workspace.RData")  # replace with your actual filename


# -----------------------------------------------------------------------------
# 1. Data preparation
# -----------------------------------------------------------------------------

# --- Recode diabetic: treat "Unknown" as NA, then drop the empty level -------
comb_dat <- comb_dat %>%
  mutate(diabetic = fct_relevel(diabetic, "No", "Yes", "Unknown"),
         diabetic = na_if(as.character(diabetic), "Unknown"),
         diabetic = as.factor(diabetic),
         diabetic = droplevels(diabetic))

# --- Recode alcohol: category 5 treated as missing --------------------------
comb_dat$alcg[comb_dat$alcg == 5] <- NA

# --- Recode smoking: category 4 treated as missing --------------------------
comb_dat$smok[comb_dat$smok == 4] <- NA

# --- Standardise protein columns (z-score, columns 3:370) -------------------
# Each protein is scaled to mean=0, SD=1 so ORs reflect a 1-SD increase.
protein_cols <- 3:370

comb_dat <- as.data.frame(comb_dat)

for (i in protein_cols) {
  scaled_vals  <- scale(comb_dat[, i])
  comb_dat[, i] <- ifelse(!is.na(scaled_vals), scaled_vals, NA)
}

# Sanity check: SD of first protein should equal 1
stopifnot(abs(sd(comb_dat[, 3], na.rm = TRUE) - 1) < 1e-6)

# --- Keep only complete matched pairs (sets with exactly 2 members) ----------
comb_dat <- comb_dat %>%
  group_by(set) %>%
  filter(n() == 2) %>%
  ungroup()

cat("Rows after pairing filter:", nrow(comb_dat), "\n")
cat("Case / control counts:\n")
print(table(comb_dat$cc))


# -----------------------------------------------------------------------------
# 2. Fully adjusted clogit function
# -----------------------------------------------------------------------------
#
# Univariate_Clogit()
#
# Fits a fully adjusted clogit model for one protein within each level of a
# stratification variable (e.g., each tumour grade, each follow-up category).
#
# Arguments:
#   Protein  - character; column name of the protein to test
#   strata   - character; column name of the stratification variable
#   df       - data.frame to use
#
# Returns a data.frame with one row per stratum containing:
#   Protein, N_Cases, Stratified Variable, Strata, Beta, SE, P_Value
# -----------------------------------------------------------------------------

Univariate_Clogit <- function(Protein, strata, df) {

  results <- data.frame()

  for (stratum in unique(df[[strata]])) {

    df_sub <- df[df[[strata]] == stratum, ]

    fit <- tryCatch(
      {
        formula <- as.formula(paste0(
          "cc ~ `", Protein, "` + age_blood +",
          " as.factor(bmig4) + as.factor(educ) +",
          " as.factor(diabetic) + as.factor(alcg) +",
          " as.factor(smok) + strata(set)"
        ))

        temp <- summary(clogit(formula, data = df_sub))

        data.frame(
          Protein              = Protein,
          N_Cases              = as.numeric(temp$nevent),
          `Stratified Variable` = strata,
          Strata               = stratum,
          Beta                 = as.numeric(temp$coefficients[1, 1]),
          SE                   = as.numeric(temp$coefficients[1, 3]),
          P_Value              = as.numeric(temp$coefficients[1, 5]),
          stringsAsFactors     = FALSE,
          check.names          = FALSE
        )
      },
      error = function(e) {
        message("Model failed | Protein: ", Protein, " | Stratum: ", stratum,
                " | Error: ", conditionMessage(e))
        data.frame(
          Protein              = Protein,
          N_Cases              = NA,
          `Stratified Variable` = strata,
          Strata               = stratum,
          Beta                 = NA,
          SE                   = NA,
          P_Value              = NA,
          stringsAsFactors     = FALSE,
          check.names          = FALSE
        )
      }
    )

    results <- rbind(results, fit)
  }

  return(results)
}


# -----------------------------------------------------------------------------
# 3. Run models across all stratifications
# -----------------------------------------------------------------------------
#
# Stratifications:
#   "All"          - overall analysis (single stratum)
#   "Grade"        - tumour grade
#   "Stage"        - tumour stage
#   "agg"          - aggressiveness
#   "ttd_cat"      - time-to-diagnosis category
#   "age_diag_cat" - age at diagnosis category
# -----------------------------------------------------------------------------

protein_names <- colnames(comb_dat)[protein_cols]

run_stratified <- function(strata_var) {
  cat("Running stratification:", strata_var, "\n")
  res <- data.frame()
  for (prot in protein_names) {
    temp <- Univariate_Clogit(Protein = prot, strata = strata_var, df = comb_dat)
    res  <- rbind(res, temp)
  }
  return(res)
}

overall_res   <- run_stratified("All")
grade_res     <- run_stratified("Grade")
stage_res     <- run_stratified("Stage")
agg_res       <- run_stratified("agg")
age_ttd_res   <- run_stratified("ttd_cat")
age_diag_res  <- run_stratified("age_diag_cat")


# -----------------------------------------------------------------------------
# 4. Combine results and compute OR with 95% CI
# -----------------------------------------------------------------------------

res_all <- rbind(
  overall_res, grade_res, stage_res,
  agg_res, age_ttd_res, age_diag_res
) %>%
  rename(P_EPIC = P_Value) %>%
  mutate(
    Beta_EPIC   = as.numeric(Beta),
    SE_EPIC     = as.numeric(SE),
    OR_EPIC     = exp(Beta_EPIC),
    OR_LL_EPIC  = exp(Beta_EPIC - 1.96 * SE_EPIC),
    OR_UL_EPIC  = exp(Beta_EPIC + 1.96 * SE_EPIC)
  ) %>%
  dplyr::select(
    Protein, N_Cases, `Stratified Variable`, Strata,
    OR_EPIC, OR_LL_EPIC, OR_UL_EPIC,
    Beta_EPIC, SE_EPIC, P_EPIC
  )

cat("\nResults summary:\n")
cat("  Total rows:", nrow(res_all), "\n")
cat("  Proteins:  ", n_distinct(res_all$Protein), "\n")
cat("  Strata:    ", n_distinct(res_all$Strata), "\n")


# -----------------------------------------------------------------------------
# 5. Save outputs
# -----------------------------------------------------------------------------

output_csv <- file.path(output_wd, "Fully_adjusted_clogit_results.csv")
write.csv(res_all, output_csv, row.names = FALSE)
cat("Results saved:", output_csv, "\n")

output_ws <- file.path(output_wd, "WS_fully_adj_clogit.RData")
save.image(output_ws)
cat("Workspace saved:", output_ws, "\n")


# -----------------------------------------------------------------------------
# 6. Session info (for reproducibility)
# -----------------------------------------------------------------------------

cat("\n--- Session Info ---\n")
sessionInfo()

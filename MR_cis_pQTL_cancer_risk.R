# =============================================================================
# Mendelian Randomisation (MR) Analysis of Plasma Proteins and Cancer Risk
# =============================================================================
# Study: "Prospective and genetic analyses implicate lower immunosurveillance
#         in the aetiology of prostate cancer"
#
# Description:
#   This script performs cis-pQTL-based Wald ratio MR analyses to estimate
#   the effect of genetically predicted plasma protein levels on cancer risk.
#   For each cancer GWAS outcome, the script:
#     1. Identifies exposure SNPs (cis-pQTLs) present in the outcome GWAS
#     2. Searches for proxy SNPs (via PLINK LD) for any missing instruments
#     3. Harmonises exposure and outcome data
#     4. Runs MR analyses (Wald ratio / IVW / weighted median)
#     5. Saves per-outcome and combined results to disk
#
# Dependencies: TwoSampleMR, data.table, dplyr, stringr, parallel
# =============================================================================


# -----------------------------------------------------------------------------
# SECTION 1: Format Exposure Data (cis-pQTL Protein Instruments)
# -----------------------------------------------------------------------------

# Format into TwoSampleMR-compatible exposure object
exp_dat <- TwoSampleMR::format_data(
  exp_dat,
  type                = "exposure",
  chr_col             = "CHROM",
  pos_col             = "Pos",
  snp_col             = "SNP",
  beta_col            = "BETA",
  se_col              = "SE",
  eaf_col             = "EAF",
  effect_allele_col   = "EA",
  other_allele_col    = "OA",
  phenotype_col       = "Assay",   # Protein assay name (e.g. NME3)
  info_col            = "cis_trans"
)


# -----------------------------------------------------------------------------
# SECTION 2: Initialise Storage and Parallelisation Settings
# -----------------------------------------------------------------------------
library(parallel)

# Lists to accumulate results across all cancer outcomes
all_SNPs_we_need      <- list()   # Proxy SNP results per outcome
all_SNPs_we_have_harm <- list()   # Harmonised directly-matched SNPs per outcome
all_temp_returns      <- list()   # MR results per outcome

# Initialise working data frames
SNPs_we_have      <- data.frame()
SNPs_we_have_harm <- data.frame()

# Use available cores minus 4 to avoid overloading the system
num_cores <- max(1, detectCores() - 4)


# -----------------------------------------------------------------------------
# SECTION 3: Define Proxy SNP Lookup Function
# -----------------------------------------------------------------------------
# Wraps find_proxy_snps() for a single SNP row; returns empty data.frame if
# no proxy is found. Uses PLINK to search a 100kb window in the reference panel.

find_proxy_snps_wrapper <- function(snp_dat) {
  temp_snp <- find_proxy_snps(
    plink_path     = plink_loc,       # Path to PLINK executable
    bfile_prefix   = bfile_loc,       # Path prefix for reference panel (.bim/.bed/.fam)
    snp_dat        = snp_dat,
    window_size_kb = 100,
    exp_dat        = exp_dat,
    outcome_dat    = outcome_dat,
    bim_df         = bim_temp         # Pre-loaded .bim file as data frame
  )

  if (is.data.frame(temp_snp) && nrow(temp_snp) > 0) {
    return(temp_snp)
  } else {
    return(data.frame())
  }
}


# -----------------------------------------------------------------------------
# SECTION 4: Main Loop — Process Each Cancer GWAS Outcome
# -----------------------------------------------------------------------------

for (file in gwas_files) {

  cat("Processing file:", file, "\n")

  # --- 4.1: Load and format the outcome GWAS data ----------------------------
  temp <- fread(file)

  # Derive a clean outcome label from the filename (strip extensions)
  file_name <- basename(file)
  file_name <- sub("\\.tsv\\.gz$|\\.tsv$|\\.txt$|\\.csv$", "", file_name)

  # Add outcome identifier column
  sub_temp <- temp %>%
    mutate(outcome = file_name)

  # Format into TwoSampleMR-compatible outcome object
  # Uses FinnGen-style column names for GWAS summary statistics
  formatted_df <- TwoSampleMR::format_data(
    sub_temp,
    type                = "outcome",
    chr_col             = "#CHR",
    pos_col             = "POS",
    snp_col             = "rsid",
    beta_col            = "all_inv_var_meta_beta",
    se_col              = "all_inv_var_meta_sebeta",
    pval_col            = "all_inv_var_meta_p",
    log_pval            = FALSE,
    eaf_col             = "FINNGEN_af_alt",
    effect_allele_col   = "ALT",
    other_allele_col    = "REF"
  )

  # Ensure outcome ID is consistently set to the file name
  formatted_df$outcome    <- file_name
  formatted_df$id.outcome <- file_name
  outcome_dat <- formatted_df

  # Set output directory for this cancer outcome
  file_path_can <- file.path(base_file_path, unique(outcome_dat$outcome))
  cat("Saving results in", file_path_can, "\n")


  # --- 4.2: Identify directly matched SNPs (present in both datasets) --------
  SNPs_we_have <- exp_dat %>%
    filter(SNP %in% outcome_dat$SNP) %>%
    mutate(query_snp = SNP) %>%
    filter(!is.na(effect_allele.exposure))

  # Harmonise alleles and effect directions
  SNPs_we_have_harm <- TwoSampleMR::harmonise_data(SNPs_we_have, outcome_dat)

  # Save harmonised directly-matched SNPs
  if (!dir.exists(file.path(file_path_can, "MR_Results"))) {
    dir.create(file.path(file_path_can, "MR_Results"), recursive = TRUE)
  }
  fwrite(SNPs_we_have_harm, file.path(file_path_can, "MR_Results", "Available_SNPs.csv"))

  # Store for later combination with proxy SNPs
  all_SNPs_we_have_harm[[file_name]] <- SNPs_we_have_harm


  # --- 4.3: Find proxy SNPs for instruments missing from outcome GWAS --------
  # Instruments not present in the outcome GWAS but available in the reference panel
  SNPs_we_need <- exp_dat %>%
    filter(!SNP %in% outcome_dat$SNP) %>%
    filter(SNP %in% bim_temp$SNP) %>%
    distinct(SNP, .keep_all = TRUE)

  cat("Running Proxies; N:", nrow(SNPs_we_need), "\n")

  proxy_snps_list <- list()
  error_list      <- list()

  # Iterate over missing SNPs and attempt proxy lookup individually
  for (i in seq_len(nrow(SNPs_we_need))) {
    tryCatch({
      temp_file <- find_proxy_snps_wrapper(SNPs_we_need[i, ])
      if (!is.null(temp_file) && nrow(temp_file) > 0) {
        proxy_snps_list[[length(proxy_snps_list) + 1]] <- temp_file
      }
    }, error = function(e) {
      cat("Error in iteration", i, "for outcome", file_name, ":", conditionMessage(e), "\n")
      error_list[[length(error_list) + 1]] <- list(
        snp           = SNPs_we_need[i, ],
        snp_number    = i,
        outcome       = file_name,
        error_message = conditionMessage(e)
      )
    })
  }

  # Combine proxy results into a single data frame (empty if none found)
  if (length(proxy_snps_list) > 0) {
    proxy_snps_list <- do.call(rbind, proxy_snps_list)
  } else {
    proxy_snps_list <- data.frame()
  }

  # Clean up any temporary files generated by PLINK in the temp directory
  files_to_delete <- list.files(tempdir())
  for (f in files_to_delete) {
    fp <- file.path(tempdir(), f)
    if (file.exists(fp)) file.remove(fp)
  }

  # Save any proxy lookup errors to file for review
  if (length(error_list) > 0) {
    error_df        <- do.call(rbind, lapply(error_list, as.data.frame))
    error_file_path <- file.path(file_path_can, "MR_Results", "Errors.csv")
    cat("Saving error file to:", error_file_path, "\n")
    tryCatch(
      { fwrite(error_df, error_file_path); cat("Error file saved successfully.\n") },
      error = function(e) cat("Error saving error file:", conditionMessage(e), "\n")
    )
  }


  # --- 4.4: Combine directly-matched and proxy SNPs --------------------------

  if (is.data.frame(proxy_snps_list) && nrow(proxy_snps_list) > 0) {

    tryCatch({
      output_dir <- file.path(file_path_can, "MR_Results")
      if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

      # Save proxy SNP results
      fwrite(proxy_snps_list, file.path(output_dir, "Proxy_SNPs.csv"))
      cat("Proxy SNPs list saved successfully.\n")

      # Harmonise proxy SNPs with outcome data
      SNPs_we_need_harm <- TwoSampleMR::harmonise_data(proxy_snps_list, outcome_dat)

      # Ensure chromosome column type is consistent before binding
      SNPs_we_need_harm$chr.exposure <- as.character(SNPs_we_need_harm$chr.exposure)
      SNPs_we_have_harm              <- all_SNPs_we_have_harm[[file_name]]
      SNPs_we_have_harm$chr.exposure <- as.character(SNPs_we_have_harm$chr.exposure)

      # Combine all harmonised SNPs (direct + proxy)
      harm_dat <- bind_rows(SNPs_we_have_harm, SNPs_we_need_harm)

      # Save final combined harmonised dataset
      fwrite(harm_dat, file.path(output_dir, "Total_SNPs_Harmonized.csv"))
      cat("Harmonized SNPs data saved successfully.\n")

    }, error = function(e) {
      cat("Error during processing for outcome", file_name, ":", conditionMessage(e), "\n")
    })

  } else {
    # No proxies found — use only directly-matched SNPs
    tryCatch({
      harm_dat               <- all_SNPs_we_have_harm[[file_name]]
      harm_dat$chr.exposure  <- as.character(harm_dat$chr.exposure)

      results_dir <- file.path(file_path_can, "MR_Results")
      if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

      fwrite(harm_dat, file.path(results_dir, "Total_SNPs_Harmonized.csv"))
      cat("SNPs_we_have_harm saved successfully.\n")

    }, error = function(e) {
      cat("Error saving SNPs_we_have_harm for outcome", file_name, ":", conditionMessage(e), "\n")
    })
  }

  # Store proxy SNP results for this outcome
  all_SNPs_we_need[[file_name]] <- proxy_snps_list


  # --- 4.5: Run MR Analyses --------------------------------------------------
  Cis_Res   <- data.frame()
  n_prot    <- NULL

  cat("Running MR for outcome:", file_name, "\n")

  # Cis-pQTL analysis: single-SNP Wald ratio for each cis instrument
  # Filters to SNPs labelled as "Cis" in the exposure info column
  Cis_Res <- harm_dat %>%
    mutate(mr_keep = TRUE) %>%
    filter(info.exposure == "Cis") %>%
    TwoSampleMR::mr_singlesnp(.) %>%
    dplyr::select(exposure, outcome, SNP, b, se, p) %>%
    dplyr::rename(method = SNP) %>%
    filter(!method == "All - MR Egger") %>%   # Remove multi-SNP Egger summary row
    mutate(Assay = exposure, analysis = "Cis")

  # Overall MR: Wald ratio (single instrument), IVW, and weighted median
  Total_Res <- mr(
    harm_dat,
    method_list = c("mr_wald_ratio", "mr_ivw", "mr_weighted_median")
  ) %>%
    dplyr::select(exposure, outcome, method, b, se, pval) %>%
    dplyr::rename(p = pval) %>%
    mutate(Assay = exposure, analysis = "Overall")


  # --- 4.6: Format MR Results and Compute Odds Ratios -----------------------
  # Loop retained for compatibility with per-protein formatting logic;
  # n_prot is used to set the Bonferroni threshold across tested proteins.

  for (prot in unique(Cis_Res$exposure)) {

    n_prot <- length(unique(Cis_Res$exposure))

    # Individual SNP-level cis results (rows matching rsID pattern)
    temp_cis_single <- Cis_Res %>%
      filter(!is.na(b) & str_detect(method, "^rs")) %>%
      arrange(b) %>%
      mutate(
        is_sig = ifelse(p < 0.05, "Yes", "No"),
        OR     = exp(b),
        LCI    = exp(b - 1.96 * se),
        UCI    = exp(b + 1.96 * se)
      ) %>%
      select(Assay, outcome, method, analysis, b, se, p, OR, LCI, UCI, is_sig)

    # Aggregated cis summary rows (e.g. "All - IVW")
    temp_cis <- Cis_Res %>%
      filter(!is.na(b) & !str_detect(method, "^rs")) %>%
      arrange(b) %>%
      mutate(
        is_sig = ifelse(p < 0.05, "Yes", "No"),
        OR     = exp(b),
        LCI    = exp(b - 1.96 * se),
        UCI    = exp(b + 1.96 * se)
      ) %>%
      select(Assay, outcome, method, analysis, b, se, p, OR, LCI, UCI, is_sig)

    # Overall MR results (Wald ratio / IVW / weighted median)
    temp_overall <- Total_Res %>%
      filter(!is.na(b)) %>%
      arrange(b) %>%
      mutate(
        is_sig = case_when(p < 0.05 ~ "Yes", TRUE ~ "No"),
        OR     = exp(b),
        LCI    = exp(b - 1.96 * se),
        UCI    = exp(b + 1.96 * se)
      ) %>%
      select(Assay, outcome, method, analysis, b, se, p, OR, LCI, UCI, is_sig)
  }

  # Combine all result rows and apply Bonferroni evidence-strength labelling
  temp_return <- rbind(temp_cis_single, temp_cis, temp_overall) %>%
    mutate(
      Strength_Evidence = case_when(
        between(p, 0.05 / n_prot, 0.05)  ~ "P < 0.05",
        p < 0.05 / n_prot                ~ paste0("P < 0.05/", n_prot, " [Bonferroni]"),
        TRUE                             ~ "P > 0.05"
      ),
      # Order factor levels for consistent plotting
      Strength_Evidence = factor(
        Strength_Evidence,
        levels = c("P > 0.05", "P < 0.05", paste0("P < 0.05/", n_prot, " [Bonferroni]"))
      )
    )

  # Save per-outcome results
  fwrite(temp_return, file.path(file_path_can, "MR_Results", "Out_Result.csv"))

  all_temp_returns[[file_name]] <- temp_return

} # End of outcome loop


# -----------------------------------------------------------------------------
# SECTION 5: Combine and Save Results Across All Outcomes
# -----------------------------------------------------------------------------

# Combine proxy SNP results across all cancer outcomes
combined_all_SNPs_we_need <- do.call(rbind, all_SNPs_we_need)

# Combine MR results across all cancer outcomes into a single data frame
combined_temp_return <- do.call(rbind, all_temp_returns)

# Save the combined results file
combined_temp_return_path <- file.path(base_file_path, "Out_Results_Total.csv")
write.csv(combined_temp_return, combined_temp_return_path, row.names = FALSE)

cat("All analyses complete. Combined results saved to:", combined_temp_return_path, "\n")

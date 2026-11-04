# Non-imputed protein covariation: mclust EVI sensitivity analysis.
# Run from any directory:
#   Rscript Cs_non_imputed_mclust.R
# To regenerate outputs using the saved, verified fit instead of refitting:
#   Rscript Cs_non_imputed_mclust.R --use-saved-fit
# Requires mclust, dplyr, tidyr, and tibble. No abundance values are imputed.
# EVI is held fixed for comparison with the original imputed EVI model.
# The nine-cluster result is the BIC optimum WITHIN EVI, not across all families.

run_non_imputed_covariation <- function(input_file, output_dir = dirname(input_file),
                                       refit = TRUE) {
  local_library <- "C:/Users/dawa726/AppData/Local/R/win-library/4.5"
  if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))
  suppressPackageStartupMessages({
    library(mclust)
    library(dplyr)
    library(tidyr)
    library(tibble)
  })
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  saved <- new.env(parent = baseenv())
  load(input_file, envir = saved)
  protein_wide_filtered <- as.matrix(saved$protein_wide_filtered)
  storage.mode(protein_wide_filtered) <- "double"
  original_clust_df1 <- saved$original_clust_df1
  one_tenth_specific_ids <- saved$one_tenth_specific_ids
  provenance <- saved$provenance
  u_cut <- 0.1

  # mclust needs complete observations. Make the complete-case subset explicit.
  complete_profiles <- protein_wide_filtered %>%
    as_tibble(rownames = "Gene") %>%
    drop_na()
  complete_profile <- rownames(protein_wide_filtered) %in% complete_profiles$Gene
  protein_non_imputed <- complete_profiles %>%
    column_to_rownames("Gene") %>%
    as.matrix()
  protein_non_imputed_scaled <- t(scale(t(protein_non_imputed)))
  if (any(!is.finite(protein_non_imputed_scaled))) {
    stop("Non-finite standardized values: check for constant protein profiles.")
  }
  stopifnot(!anyDuplicated(rownames(protein_non_imputed_scaled)))
  selection_settings <- list(model = "EVI", G = 1:40, seed = 444,
                             shrinkage = 0.01, uncertainty_cutoff = u_cut)
  if (refit) {
    set.seed(selection_settings$seed)
    previous_options <- mclust::mclust.options()
    on.exit(mclust::mclust.options(previous_options), add = TRUE)
    mclust::mclust.options(subset = 4000)
    message("Selecting G = 1:40 within EVI using complete, row-standardized profiles...")
    bic_evi <- mclust::mclustBIC(
      protein_non_imputed_scaled, G = selection_settings$G,
      modelNames = "EVI", prior = mclust::priorControl(shrinkage = 0.01),
      verbose = FALSE)
    if (!any(is.finite(bic_evi))) stop("No finite EVI BIC values were obtained.")
    best_G <- as.integer(rownames(bic_evi)[which.max(bic_evi[, "EVI"])])
    if (best_G == max(selection_settings$G)) {
      warning("The optimum is on the upper search boundary; consider extending G.")
    }
    non_imputed_fit <- mclust::Mclust(
      protein_non_imputed_scaled, G = best_G, modelNames = "EVI",
      x = bic_evi, verbose = FALSE)
  } else {
    non_imputed_fit <- saved$non_imputed_fit
    bic_evi <- saved$bic_evi
    stopifnot(isTRUE(all.equal(unname(non_imputed_fit$data),
                              unname(protein_non_imputed_scaled),
                              check.attributes = FALSE)))
  }
  stopifnot(non_imputed_fit$modelName == "EVI",
            length(non_imputed_fit$classification) == nrow(protein_non_imputed))
  fit_ids <- names(non_imputed_fit$classification)
  if (is.null(fit_ids)) fit_ids <- rownames(non_imputed_fit$data)
  stopifnot(identical(fit_ids, rownames(protein_non_imputed)))

  # These probabilities describe classification certainty within the fitted model.
  clust_df1 <- tibble(
    Gene = fit_ids, Cluster = as.integer(non_imputed_fit$classification),
    uncertainty = as.numeric(non_imputed_fit$uncertainty))
  clust_df <- clust_df1 %>%
    filter(uncertainty <= u_cut)
  original_assignments <- original_clust_df1 %>%
    transmute(
      Protein_ID = as.character(Gene),
      Original_cluster = as.integer(as.character(Cluster)),
      Original_uncertainty = as.numeric(uncertainty))
  assignments <- clust_df1 %>%
    transmute(
      Protein_ID = Gene,
      UniProt_accession = sub("^[^|]*\\|([^|]*)\\|.*$", "\\1", Gene),
      New_cluster = Cluster, New_uncertainty = uncertainty,
      New_pass_uncertainty_0.1 = uncertainty <= u_cut) %>%
    left_join(original_assignments, by = "Protein_ID", relationship = "one-to-one")
  comparison <- original_assignments %>%
    left_join(assignments %>% select(Protein_ID, New_cluster, New_uncertainty,
                                     New_pass_uncertainty_0.1),
              by = "Protein_ID", relationship = "one-to-one") %>%
    mutate(Retained_as_complete_input = !is.na(New_cluster))
  original_cluster8_comparison <- comparison %>%
    filter(Original_cluster == 8, Original_uncertainty <= u_cut)
  cluster8_destination_counts <- original_cluster8_comparison %>%
    filter(Retained_as_complete_input) %>%
    group_by(New_cluster) %>%
    summarise(
      Original_cluster8_assigned = n(),
      Original_cluster8_pass_new_cutoff = sum(New_pass_uncertainty_0.1),
      .groups = "drop") %>%
    complete(New_cluster = seq_len(non_imputed_fit$G),
             fill = list(Original_cluster8_assigned = 0,
                         Original_cluster8_pass_new_cutoff = 0)) %>%
    arrange(New_cluster)

  # Pairwise-complete Pearson correlations from measured values only.
  # The correlation universe here is the complete-case clustering input (1,865
  # proteins in this dataset). Correlation is not used to fill missing values.
  cor_mat <- stats::cor(t(protein_non_imputed), use = "pairwise.complete.obs",
                        method = "pearson")
  cor_mat_high_certainty <- cor_mat[clust_df$Gene, clust_df$Gene, drop = FALSE]
  analysis_summary <- list(
    total_proteins = nrow(protein_wide_filtered),
    complete_proteins = nrow(protein_non_imputed),
    excluded_missing_profiles = sum(!complete_profile), samples = ncol(protein_non_imputed),
    model = non_imputed_fit$modelName, selected_G = non_imputed_fit$G,
    BIC = non_imputed_fit$bic, uncertainty_cutoff = u_cut,
    high_certainty_proteins = nrow(clust_df),
    original_high_certainty_cluster8 = nrow(original_cluster8_comparison),
    original_cluster8_complete = sum(original_cluster8_comparison$Retained_as_complete_input),
    original_cluster8_pass_new_cutoff = sum(original_cluster8_comparison$New_pass_uncertainty_0.1,
                                            na.rm = TRUE),
    one_tenth_specific_proteins = length(one_tenth_specific_ids),
    one_tenth_specific_complete = sum(one_tenth_specific_ids %in% fit_ids))
  session_info <- utils::sessionInfo()
  save(protein_wide_filtered, protein_non_imputed, protein_non_imputed_scaled,
       complete_profile, original_clust_df1, one_tenth_specific_ids, provenance,
       selection_settings, non_imputed_fit, bic_evi, clust_df1, clust_df, assignments,
       comparison, original_cluster8_comparison, cluster8_destination_counts,
       cor_mat, cor_mat_high_certainty, analysis_summary, u_cut, session_info,
       file = file.path(output_dir, "Cs_non_imputed_mclust_results.RData"), compress = "gzip")
  utils::write.csv(assignments, file.path(output_dir, "non_imputed_assignments.csv"), row.names = FALSE)
  utils::write.csv(clust_df, file.path(output_dir, "non_imputed_assignments_uncertainty_le_0.1.csv"),
                   row.names = FALSE)
  utils::write.csv(original_cluster8_comparison,
                   file.path(output_dir, "original_cluster8_non_imputed_comparison.csv"),
                   row.names = FALSE, na = "")
  utils::write.csv(cluster8_destination_counts,
                   file.path(output_dir, "original_cluster8_non_imputed_destinations.csv"), row.names = FALSE)
  capture.output({
    print(analysis_summary)
    print(cluster8_destination_counts, row.names = FALSE)
    cat("\nEVI is fixed; BIC selects the number of clusters within this family.\n")
    cat("Cluster labels are arbitrary. Complete-case exclusion is not imputation.\n")
    cat("BIC model selection and per-protein uncertainty filtering are separate steps.\n")
    cat("\n"); print(session_info)
  }, file = file.path(output_dir, "non_imputed_analysis_summary.txt"))
  print(analysis_summary)
  print(cluster8_destination_counts, row.names = FALSE)
  invisible(list(summary = analysis_summary, fit = non_imputed_fit,
                 cluster8_counts = cluster8_destination_counts))
}

if (sys.nframe() == 0) {
  command_args <- commandArgs(trailingOnly = FALSE)
  script_arg <- grep("^--file=", command_args, value = TRUE)
  script_dir <- if (length(script_arg)) {
    dirname(normalizePath(sub("^--file=", "", script_arg[1]), mustWork = TRUE))
  } else getwd()
  run_non_imputed_covariation(
    input_file = file.path(script_dir, "Cs_non_imputed_mclust.RData"),
    output_dir = script_dir,
    refit = !("--use-saved-fit" %in% commandArgs(trailingOnly = TRUE)))
}

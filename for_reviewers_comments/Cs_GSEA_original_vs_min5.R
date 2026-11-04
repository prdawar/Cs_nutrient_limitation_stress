# GSEA sensitivity analysis: saved original (minGSSize = 0) versus minGSSize = 5.
# Uses the saved ranked lists and saved KEGG annotations; no live KEGG download.
# All three PDA comparisons are included. maxGSSize remains 1000.
# Command line: Rscript Cs_GSEA_original_vs_min5.R
# Saved-fit mode: Rscript Cs_GSEA_original_vs_min5.R --use-saved-results
# RStudio: source this script, then run_gsea_size_comparison(input_file).

run_gsea_size_comparison <- function(input_file, output_dir = dirname(input_file),
                                     refit = TRUE) {
  local_library <- "C:/Users/dawa726/AppData/Local/R/win-library/4.5"
  if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))
  suppressPackageStartupMessages({
    library(clusterProfiler)
    library(dplyr)
    library(tidyr)
    library(tibble)
    library(BiocParallel)
  })
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  saved <- new.env(parent = baseenv())
  load(input_file, envir = saved)
  original_gsea <- saved$original_gsea
  saved_reruns <- saved$saved_reruns
  kegg_cache <- saved$kegg_cache
  annotation_mapping <- saved$annotation_mapping
  provenance <- saved$provenance
  contrasts <- saved$contrasts
  settings <- list(minGSSize_original = 0, minGSSize_new = 5,
                   maxGSSize = 1000, organism = "chig", keyType = "uniprot",
                   backend = "fgsea", FDR_cutoff = 0.05)

  # Supply the original cache to gseKEGG, restoring any previous cache on exit.
  cache_name <- ".KEGG_clusterProfiler_Env"
  had_cache <- exists(cache_name, envir = .GlobalEnv, inherits = FALSE)
  if (had_cache) previous_cache <- get(cache_name, envir = .GlobalEnv)
  on.exit({
    if (had_cache) assign(cache_name, previous_cache, envir = .GlobalEnv)
    else if (exists(cache_name, envir = .GlobalEnv, inherits = FALSE)) {
      rm(list = cache_name, envir = .GlobalEnv)
    }
  }, add = TRUE)
  stopifnot(kegg_cache$organism == "chig", kegg_cache$key == "uniprot",
            kegg_cache[["_type_"]] == "KEGG")
  assign(cache_name, kegg_cache, envir = .GlobalEnv)
  annotation <- getFromNamespace("prepare_KEGG", "clusterProfiler")("chig", "KEGG", "uniprot")
  cached_sets <- getFromNamespace("getGeneSet", "DOSE")(annotation)
  gsea_runs <- list()
  run_warnings <- list()
  result_tables <- list()
  ranked_input_tables <- list()

  for (i in seq_len(nrow(contrasts))) {
    comparison <- contrasts$Comparison[i]
    original <- original_gsea[[comparison]]
    ranked <- original@geneList
    stopifnot(original@params$minGSSize == 0, original@params$maxGSSize == 1000,
              !anyDuplicated(names(ranked)), all(is.finite(ranked)),
              !is.unsorted(-ranked),
              setequal(names(cached_sets), names(original@geneSets)),
              all(vapply(names(original@geneSets), function(id)
                setequal(cached_sets[[id]], original@geneSets[[id]]), logical(1))))
    ranked_input_tables[[comparison]] <- tibble(
      Comparison = comparison, Reference_UniProt = names(ranked),
      Ranking_statistic = as.numeric(ranked))
    runs <- list(original = original)

    for (minimum in c(0, 5)) {
      run_name <- if (minimum == 0) "control_min0" else "min5"
      if (refit) {
        message(comparison, ": running minGSSize = ", minimum)
        set.seed(contrasts$Seed[i])
        current_warnings <- character()
        result <- withCallingHandlers(
          clusterProfiler::gseKEGG(
            geneList = ranked, organism = "chig", keyType = "uniprot",
            exponent = original@params$exponent, eps = original@params$eps,
            minGSSize = minimum, maxGSSize = 1000,
            pAdjustMethod = original@params$pAdjustMethod,
            pvalueCutoff = original@params$pvalueCutoff,
            verbose = FALSE, seed = FALSE, by = "fgsea",
            BPPARAM = BiocParallel::SerialParam()),
          warning = function(w) {
            current_warnings <<- c(current_warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
          })
        run_warnings[[paste(comparison, run_name, sep = "_")]] <- current_warnings
      } else {
        result <- saved_reruns[[comparison]][[run_name]]
      }
      stopifnot(!is.null(result), identical(result@geneList, ranked),
                result@params$minGSSize == minimum,
                result@params$maxGSSize == 1000)
      runs[[run_name]] <- result
    }
    gsea_runs[[comparison]] <- runs
    for (run_name in names(runs)) {
      result_tables[[paste(comparison, run_name, sep = "_")]] <- runs[[run_name]]@result %>%
        as_tibble() %>%
        mutate(
          Comparison = comparison, Run = run_name,
          Significant = !is.na(p.adjust) & p.adjust < settings$FDR_cutoff & is.finite(NES),
          Leading_edge_count = lengths(strsplit(coalesce(core_enrichment, ""), "/", fixed = TRUE)),
          .before = 1)
    }
  }

  ranked_inputs <- bind_rows(ranked_input_tables)
  gsea_results_long <- bind_rows(result_tables)
  pathway_names <- gsea_results_long %>% select(ID, Description) %>% distinct()
  stopifnot(!anyDuplicated(pathway_names$ID))
  comparison_table <- gsea_results_long %>%
    select(Comparison, ID, Run, setSize, enrichmentScore, NES, pvalue, p.adjust,
           Significant, Leading_edge_count, core_enrichment) %>%
    pivot_wider(
      names_from = Run,
      values_from = c(setSize, enrichmentScore, NES, pvalue, p.adjust, Significant,
                      Leading_edge_count, core_enrichment),
      names_glue = "{.value}_{Run}") %>%
    left_join(pathway_names, by = "ID", relationship = "many-to-one") %>%
    mutate(
      Significant_original = coalesce(Significant_original, FALSE),
      Significant_min5 = coalesce(Significant_min5, FALSE),
      Excluded_by_minimum_5 = coalesce(setSize_original < 5, FALSE),
      Change_from_saved = case_when(
        Excluded_by_minimum_5 ~ "Excluded: matched set size <5",
        Significant_original & Significant_min5 ~ "Significant in both",
        !Significant_original & Significant_min5 ~ "Newly significant",
        Significant_original & !Significant_min5 ~ "Lost significance",
        TRUE ~ "Not significant in either"),
      NES_change_from_saved = NES_min5 - NES_original,
      NES_change_from_control = NES_min5 - NES_control_min0,
      Leading_edge_unchanged = if_else(
        !is.na(core_enrichment_min5), core_enrichment_original == core_enrichment_min5, NA)) %>%
    relocate(Comparison, ID, Description) %>%
    arrange(Comparison, p.adjust_min5, p.adjust_original)

  # Separate fewer BH tests from fgsea Monte Carlo differences: keep original
  # nominal p-values fixed, remove small sets, and recompute BH within each contrast.
  fixed_pvalue_BH <- gsea_results_long %>%
    filter(Run == "original", setSize >= 5, setSize <= 1000) %>%
    group_by(Comparison) %>%
    mutate(BH_min5_with_saved_pvalues = p.adjust(pvalue, method = "BH")) %>%
    ungroup() %>%
    select(Comparison, ID, BH_min5_with_saved_pvalues)
  comparison_table <- comparison_table %>%
    left_join(fixed_pvalue_BH, by = c("Comparison", "ID"), relationship = "one-to-one")
  comparison_summary <- gsea_results_long %>%
    group_by(Comparison, Run) %>%
    summarise(Pathways = n(), Significant_FDR_0.05 = sum(Significant), .groups = "drop") %>%
    pivot_wider(names_from = Run, values_from = c(Pathways, Significant_FDR_0.05),
                names_glue = "{.value}_{Run}") %>%
    left_join(
      comparison_table %>%
        group_by(Comparison) %>%
        summarise(
          Excluded_small_sets = sum(Excluded_by_minimum_5),
          Significant_small_sets_removed = sum(Excluded_by_minimum_5 & Significant_original),
          Newly_significant = sum(Change_from_saved == "Newly significant"),
          Lost_significance_retained_sets = sum(Change_from_saved == "Lost significance"),
          Changed_leading_edges_retained_sets = sum(!Leading_edge_unchanged, na.rm = TRUE),
          NES_direction_flips = sum(sign(NES_original) != sign(NES_min5), na.rm = TRUE),
          .groups = "drop"),
      by = "Comparison", relationship = "one-to-one")

  leading_edge_proteins <- gsea_results_long %>%
    select(Comparison, Run, ID, Description, setSize, p.adjust, Significant, core_enrichment) %>%
    separate_longer_delim(core_enrichment, delim = "/") %>%
    rename(Reference_UniProt = core_enrichment) %>%
    filter(!is.na(Reference_UniProt), Reference_UniProt != "") %>%
    left_join(annotation_mapping, by = "Reference_UniProt", relationship = "many-to-many")
  leading_edge_Cs_lists <- leading_edge_proteins %>%
    group_by(Comparison, Run, ID) %>%
    summarise(Leading_edge_Cs = paste(unique(na.omit(Cs_UniProt)), collapse = "/"),
              .groups = "drop")
  target_pathways <- crossing(
    Comparison = contrasts$Comparison, Run = c("original", "min5"),
    ID = c("chig04113", "chig00563")) %>%
    left_join(gsea_results_long %>%
                select(Comparison, Run, ID, setSize, NES, p.adjust,
                       Leading_edge_count, core_enrichment),
              by = c("Comparison", "Run", "ID"), relationship = "one-to-one") %>%
    left_join(pathway_names, by = "ID", relationship = "many-to-one") %>%
    left_join(leading_edge_Cs_lists, by = c("Comparison", "Run", "ID"),
              relationship = "one-to-one") %>%
    mutate(Status = if_else(Run == "min5" & is.na(setSize),
                            "Excluded: matched set size <5", "Tested")) %>%
    relocate(Comparison, Run, ID, Description)
  changed_pathways <- comparison_table %>%
    filter(Change_from_saved %in% c("Newly significant", "Lost significance") |
             (Excluded_by_minimum_5 & Significant_original))
  session_info <- sessionInfo()
  results_mode <- if (refit) "Fresh controlled reruns" else "Previously saved controlled reruns"
  save(original_gsea, saved_reruns, gsea_runs, kegg_cache, annotation_mapping,
       provenance, contrasts, settings, ranked_inputs, gsea_results_long,
       comparison_table, comparison_summary, leading_edge_proteins,
       target_pathways, changed_pathways, run_warnings, results_mode, session_info,
       file = file.path(output_dir, "Cs_GSEA_original_vs_min5_results.RData"))
  output_tables <- list(
    GSEA_comparison_summary = comparison_summary,
    GSEA_all_pathway_comparisons = comparison_table,
    GSEA_changed_significant_pathways = changed_pathways,
    GSEA_results_long = gsea_results_long,
    GSEA_leading_edge_proteins = leading_edge_proteins,
    GSEA_meiosis_GPI_comparison = target_pathways,
    GSEA_ranked_inputs = ranked_inputs)
  for (table_name in names(output_tables)) {
    write.csv(output_tables[[table_name]], file.path(output_dir, paste0(table_name, ".csv")),
              row.names = FALSE, na = "")
  }
  capture.output({
    cat("Original saved GSEA (minimum 0) versus minimum 5; maximum 1000.\n")
    cat("Mode:", results_mode, "\n")
    cat("Original ranked inputs and cached KEGG annotations preserved.\n")
    cat("Controls at minimum 0 and minimum 5 use the same seed per contrast.\n")
    cat("Original pre-run seeds were not saved; original p-values remain unchanged.\n")
    cat("Differences can reflect both the BH testing family and fgsea Monte Carlo estimation.\n\n")
    print(comparison_summary, width = Inf)
    cat("\nMeiosis-yeast and GPI-anchor biosynthesis:\n")
    print(target_pathways, width = Inf)
    cat("\nWarnings from fresh reruns:\n"); print(run_warnings)
    cat("\n"); print(session_info)
  }, file = file.path(output_dir, "GSEA_comparison_summary.txt"))
  print(comparison_summary, width = Inf)
  invisible(list(summary = comparison_summary, comparison = comparison_table,
                 targets = target_pathways, runs = gsea_runs))
}

if (sys.nframe() == 0) {
  command_args <- commandArgs(trailingOnly = FALSE)
  script_arg <- grep("^--file=", command_args, value = TRUE)
  script_dir <- if (length(script_arg)) {
    dirname(normalizePath(sub("^--file=", "", script_arg[1]), mustWork = TRUE))
  } else getwd()
  run_gsea_size_comparison(
    input_file = file.path(script_dir, "Cs_GSEA_original_vs_min5.RData"),
    output_dir = script_dir,
    refit = !("--use-saved-results" %in% commandArgs(trailingOnly = TRUE)))
}

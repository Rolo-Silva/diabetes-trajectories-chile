# _targets.R
# Pipeline for Chilean municipal diabetes-care trajectories analysis (2011-2023)
#
# Configuration (environment variables; no machine-specific paths here):
#   REM_DIR          folder with the verified DEIS REM copy: manifest.csv and
#                    P/<year>/SerieP_<year>.* (the "SERIES REM" folder)
#   COVARIATE_DIR    folder with indice_desarrollo_comunal_pdf_excel.xlsx and
#                    comunas_pndr.xlsx (only needed for targets after the grid)
#   LCMM_WORKERS     parallel workers for the model grid (default 1; needs crew)
#   LCMM_REP         random departures per gridsearch (default 20, Appendix A)
#   LCMM_MAXITER     iterations per departure (default 1000, Appendix A)
#   LCMM_SMOKE       "true": fit only structure A, 1-2 classes (smoke test)
# See RUNNING.md.

library(targets)
library(tarchetypes)

lcmm_workers <- as.integer(Sys.getenv("LCMM_WORKERS", "1"))
controller <- if (lcmm_workers > 1 && requireNamespace("crew", quietly = TRUE)) {
  crew::crew_controller_local(workers = lcmm_workers)
} else {
  NULL
}

tar_option_set(
  packages = c(
    "targets", "dplyr", "tidyr", "readr", "stringr", "stringi",
    "lubridate", "forcats",
    "ggplot2", "glue", "purrr", "janitor", "readxl",
    "lcmm", "LCTMtools",
    "patchwork", "cowplot",
    "ggsci", "scales", "psych", "grid", "MASS",
    "tibble", "rlang",
    "nnet", "broom",
    "lme4", "lmerTest", "glmmTMB", "splines"
  ),
  controller = controller,
  seed = 20261209
)

# Packages for the effective-coverage and primary care performance targets
# (sections 2, 19, 20). Set per target with tar_option_with() so that these
# targets run without the chapter 1 modelling packages (lcmm, LCTMtools...).
effcov_packages <- c("dplyr", "tidyr", "readxl", "stringi", "survey", "haven", "glmmTMB", "splines", "ggplot2")

# Source all function files in R/
tar_source("R")

rem_dir       <- Sys.getenv("REM_DIR", "")
covariate_dir <- Sys.getenv("COVARIATE_DIR", "")

# LCMM_VARIANTS: tier numbers and/or variant names, comma-separated
# (e.g. "1", "1,2", "main,covid"). Default: tier 1 (main).
lcmm_variant_setting <- function() {
  x <- trimws(strsplit(Sys.getenv("LCMM_VARIANTS", "1"), ",")[[1]])
  unique(unlist(lapply(x, function(v) if (v %in% names(lcmm_tiers)) lcmm_tiers[[v]] else v)))
}
study_years   <- 2011:2023
effcov_years  <- 2011:2025   # effective coverage context (R/13): latest REM year held

# Effective coverage inputs (local copies, RUNNING.md section 7)
ens_2016_file <- Sys.getenv("ENS_2016_FILE", "")         # ENS 2016-17 .sav
ens_2010_file <- Sys.getenv("ENS_2010_FILE", "")         # ENS 2009-10 .sav
ine_file      <- Sys.getenv("INE_POPULATION_FILE", "")   # INE base 2017, comuna x sex x 5-year group
ine_2024_file <- Sys.getenv("INE_2024_FILE", "")         # INE base 2024, national (optional)
fonasa_file   <- Sys.getenv("FONASA_FILE", "")           # optional

list(

  # -------------------------------------------------------------------------
  # 1. Verified REM series P files (MD5 against manifest.csv)
  # -------------------------------------------------------------------------

  tar_target(rem_p4_manifest, {
    if (!nzchar(rem_dir)) stop("Set REM_DIR to the SERIES REM folder (see RUNNING.md)", call. = FALSE)
    rem_p4_files(rem_dir, study_years)
  }),

  tar_target(rem_p4_paths, rem_p4_manifest$full_path, format = "file"),

  # -------------------------------------------------------------------------
  # 2. DPA2018 lookup table (in the repository)
  # -------------------------------------------------------------------------

  tar_option_with(list(
  tar_target(dpa2018_file, "DPA2018.xls", format = "file"),

  tar_target(dpa2018,
             readxl::read_excel(dpa2018_file, skip = 1) |>
               dplyr::rename(
                 comuna         = `Nombre Comuna`,
                 id_comuna      = `Código Comuna desde 2010`,
                 id_comuna2     = `Código Comuna desde 2018`,
                 region         = `Nombre Región desde 2008`,
                 region2        = `Nombre Región desde 2018`,
                 id_region      = `Código Región desde 2008`,
                 id_region2     = `Código Región desde 2018`,
                 servicio_salud = `Nombre Servicio de Salud desde 2008`,
                 id_servicio2   = `Código Servicio Salud desde 2008`
               ) |>
               dplyr::mutate(
                 servicio_salud = dplyr::case_when(
                   servicio_salud == "Viña Del Mar Quillota" ~ "Viña del Mar Quillota",
                   TRUE ~ servicio_salud
                 ),
                 id_region = as.numeric(id_region)
               ) |>
               dplyr::slice(-dplyr::n()) |>
               as.data.frame()
  )
  ), packages = effcov_packages),

  # -------------------------------------------------------------------------
  # 3. Establishment rows -> cut selection -> comuna harmonisation
  # -------------------------------------------------------------------------

  tar_target(p4_establishments, {
    force(rem_p4_paths)
    build_p4_establishments(rem_p4_manifest)
  }),

  tar_target(p4_selected_cut, select_cut(p4_establishments)),

  tar_target(june_substitutions, attr(p4_selected_cut, "june_substitutions")),

  tar_target(all_series_diabetes, harmonise_comuna(p4_selected_cut, dpa2018)),

  # -------------------------------------------------------------------------
  # 4. Municipality-year indicators
  #    coverage_data: published exclusion rules (pooled lowest quintile of
  #    registrations; at least two years). coverage_data_all_years: no
  #    quintile exclusion, for sensitivity.
  # -------------------------------------------------------------------------

  tar_target(coverage_data, make_coverage_data(all_series_diabetes, q1_exclusion = TRUE)),

  tar_target(coverage_data_all_years, make_coverage_data(all_series_diabetes, q1_exclusion = FALSE)),

  tar_target(idc,
             readxl::read_excel(file.path(covariate_dir, "indice_desarrollo_comunal_pdf_excel.xlsx")) |>
               janitor::clean_names()
  ),

  tar_target(comunas_pndr,
             readxl::read_excel(file.path(covariate_dir, "comunas_pndr.xlsx")) |>
               janitor::clean_names()
  ),

  # -------------------------------------------------------------------------
  # 5. Trajectory models: the Appendix A grid
  #    9 structures (A to I) x 7 classes x 2 outcomes = 126 models per
  #    variant, one dynamic branch each, fitted with the published procedure
  #    (hlme; for 2+ classes, gridsearch from the one-class model). Each
  #    branch has a fixed seed. Variants run in tiers (LCMM_VARIANTS, a
  #    tier number or variant names): tier 1 = main (126, default); tier 2
  #    = covid, reporting, all_comunas (315); tier 3 = beta_link (126).
  #    Finished models are never refitted, so tiers can be added later.
  #    LCMM is descriptive; the primary analysis (section 18) does not
  #    depend on any LCMM target.
  #    all_named_models collects the main variant under the published names
  #    (e.g. "4class_cubic_nre_drsc_model") so that the targets below run
  #    unchanged; all_variant_models holds the others. A failed fit is
  #    stored as NULL with its error message.
  # -------------------------------------------------------------------------

  tar_target(
    model_grid,
    make_model_grid(
      smoke    = identical(tolower(Sys.getenv("LCMM_SMOKE")), "true"),
      variants = lcmm_variant_setting()
    )
  ),

  # Fits each model, or, when LCMM_IMPORT_DIR is set (analysis machine),
  # reads the fit exported from the fitting machine instead of refitting.
  tar_target(
    lcmm_fit,
    if (nzchar(Sys.getenv("LCMM_IMPORT_DIR"))) {
      import_lcmm_task(model_grid, Sys.getenv("LCMM_IMPORT_DIR"))
    } else {
      fit_lcmm_task(
        task    = model_grid,
        data    = list(main = coverage_data, all_comunas = coverage_data_all_years),
        rep     = as.integer(Sys.getenv("LCMM_REP", "20")),
        maxiter = as.integer(Sys.getenv("LCMM_MAXITER", "1000"))
      )
    },
    pattern   = map(model_grid),
    iteration = "list",
    error     = "continue"
  ),

  # One .rds per model in LCMM_EXPORT_DIR (default lcmm_export/), to carry
  # from the fitting machine to the analysis machine.
  tar_target(
    lcmm_export,
    export_lcmm_fit(lcmm_fit, Sys.getenv("LCMM_EXPORT_DIR", "lcmm_export")),
    pattern   = map(lcmm_fit),
    format    = "file",
    error     = "continue"
  ),

  tar_target(previous_lcmm_runtimes_file, "data/previous_lcmm_runtimes.csv", format = "file"),

  # After the smoke test: estimated hours per tier on this machine.
  tar_target(
    lcmm_runtime_estimate,
    {
      grids <- c(lapply(lcmm_tiers, function(v) make_model_grid(variants = v)),
                 list(resampling = make_resampling_grid(as.integer(Sys.getenv("RESAMPLING_SEEDS", "20")))))
      do.call(rbind, lapply(names(grids), function(t) cbind(tier = t, estimate_lcmm_runtime(
        smoke_log = summarise_lcmm_fits(lcmm_fit),
        previous  = utils::read.csv(previous_lcmm_runtimes_file),
        grid      = grids[[t]],
        workers   = max(1L, as.integer(Sys.getenv("LCMM_WORKERS", "1"))),
        rep       = as.integer(Sys.getenv("LCMM_REP", "20")),
        maxiter   = as.integer(Sys.getenv("LCMM_MAXITER", "1000"))
      ))))
    }
  ),

  tar_target(lcmm_fit_log, summarise_lcmm_fits(lcmm_fit)),

  # Stops the pipeline if any class id is not a comuna code of its data.
  tar_target(
    lcmm_class_keys,
    check_class_keys(lcmm_fit, list(main = coverage_data, all_comunas = coverage_data_all_years))
  ),

  # 3 vs 4 classes side by side, and the pre-specified selection
  # (docs/model_selection_protocol.md).
  tar_target(lcmm_class_count_comparison, compare_class_counts(lcmm_fit_log, model_grid)),
  tar_target(lcmm_selected, select_lcmm_models(lcmm_fit_log, model_grid)),

  tar_target(all_variant_models, collect_lcmm_fits(lcmm_fit, variant = setdiff(names(lcmm_variants), "main"))),

  tar_target(all_named_models, {
    lcmm_class_keys
    collect_lcmm_fits(lcmm_fit, variant = "main")
  }),
  
  tar_target(
    model_inventory,
    tibble::tibble(
      model_name  = names(all_named_models),
      model_class = purrr::map_chr(all_named_models, ~ paste(class(.x), collapse = "; ")),
      converged   = purrr::map_int(all_named_models,
                                   ~ if (is.null(.x$conv)) NA_integer_ else .x$conv)
    )
  ),
  
  # -------------------------------------------------------------------------
  # 6. Model adequacy table
  # -------------------------------------------------------------------------
  
  # Same adequacy table (summarytable, postprob, LCTMtools APPA/OCC/
  # mismatch, VLMR-LRT, DoS) for every variant, on each model's own data.
  tar_target(model_adequacy_table_variants, make_variant_adequacy_table(all_variant_models)),

  tar_target(
    model_adequacy_table,
    make_model_adequacy_table(all_named_models, coverage_data)
  ),
  
  # -------------------------------------------------------------------------
  # 7. BIC elbow plots — Figure 2
  # -------------------------------------------------------------------------
  
  tar_target(
    bic_elbow_plot,
    make_bic_elbow_plot(
      model_adequacy_table,
      out_path = "outputs/figures/fig2_bic_elbow.png",
      width = 12, height = 8, dpi = 300
    ),
    format = "file"
  ),
  
  # -------------------------------------------------------------------------
  # 8. Predicted mean trajectory plots — Figure 3
  # -------------------------------------------------------------------------
  
  tar_target(
    predicted_means_plot,
    make_predicted_means_plot(
      all_named_models,
      out_path = "outputs/figures/fig3_predicted_means.png",
      width = 12, height = 8, dpi = 300
    ),
    format = "file"
  ),
  
  # -------------------------------------------------------------------------
  # 9. Spaghetti plots — Figure 4
  # -------------------------------------------------------------------------
  
  tar_target(
    spaghetti_plot,
    make_spaghetti_plot(
      all_named_models,
      trajectory_labels = list(
        "4class_cubic_nre_dgcc_model" = c("Lowest", "Highest", "Stable upper medium", "Stable medium"),
        "4class_cubic_nre_drsc_model" = c("Increasing", "Stable medium", "Predominantly Highest", "Lowest")
      ),
      out_path = "outputs/figures/fig4_spaghetti.png",
      width = 12, height = 7, dpi = 300
    ),
    format = "file"
  ),
  
  # -------------------------------------------------------------------------
  # 10. Elsensohn residual envelope plots — Figure 5
  # -------------------------------------------------------------------------
  
  tar_target(
    elsensohn_plot,
    make_elsensohn_plot(
      all_named_models,
      trajectory_labels = list(
        "4class_cubic_nre_dgcc_model" = c("Lowest", "Highest", "Stable upper medium", "Stable medium"),
        "4class_cubic_nre_drsc_model" = c("Increasing", "Stable medium", "Predominantly Highest", "Lowest")
      ),
      out_path = "outputs/figures/fig5_elsensohn.png",
      width = 12, height = 5, dpi = 300
    ),
    format = "file"
  ),
  
  # -------------------------------------------------------------------------
  # 11. Standardised residual benchmark plots — Figure 6
  # -------------------------------------------------------------------------
  
  tar_target(
    residual_benchmark_plot,
    make_residual_benchmark_plot(
      all_named_models,
      out_path = "outputs/figures/fig6_residual_benchmark.png",
      width = 12, height = 7, dpi = 300
    ),
    format = "file"
  ),
  
  # -------------------------------------------------------------------------
  # 12. Enrichment: coverage_data + IDC + PNDR + classes
  # -------------------------------------------------------------------------
  
  tar_target(
    coverage_data_enriched,
    make_coverage_data_enriched(coverage_data, idc, comunas_pndr)
  ),
  
  tar_target(
    coverage_classes,
    make_coverage_classes(all_named_models)
  ),
  
  tar_target(
    coverage_demographics_class,
    make_coverage_demographics_class(coverage_data_enriched, coverage_classes)
  ),
  
  # -------------------------------------------------------------------------
  # 13. Trajectory plots for manuscript — SF3 + Figure 1B/2B
  # -------------------------------------------------------------------------
  
  tar_target(
    sf3_mean_trends,
    make_mean_trends_plot(
      coverage_data = coverage_data,
      out_path      = "outputs/figures/sf3_mean_trends.png"
    ),
    format = "file"
  ),
  
  tar_target(
    coverage_data_with_classes,
    coverage_data |> dplyr::left_join(coverage_classes, by = "id")
  ),
  
  tar_target(
    figure_1b_egcc_trajectories,
    make_class_trajectories_plot(
      coverage_data_with_classes = coverage_data_with_classes,
      outcome      = dgcc,
      class_var    = class_dgcc,
      class_labels = c(
        "Lowest: n=26 (8.7%)",
        "Highest: n=27 (9.0%)",
        "Stable upper-medium: n=134 (44.8%)",
        "Stable medium: n=112 (37.5%)"
      ),
      y_axis_label = "Municipality mean EGCC",
      out_path     = "outputs/figures/figure_1b_egcc_trajectories.png"
    ),
    format = "file"
  ),
  
  tar_target(
    figure_2b_drsc_trajectories,
    make_class_trajectories_plot(
      coverage_data_with_classes = coverage_data_with_classes,
      outcome      = drsc,
      class_var    = class_drsc,
      class_labels = c(
        "Increasing: n=43 (14.4%)",
        "Stable medium: n=97 (32.4%)",
        "Predominantly highest: n=58 (19.4%)",
        "Lowest: n=101 (33.8%)"
      ),
      y_axis_label = "Municipality mean DRSC",
      out_path     = "outputs/figures/figure_2b_drsc_trajectories.png"
    ),
    format = "file"
  ),
  
  # -------------------------------------------------------------------------
  # 14. Appendix A stability analyses (R/12_resampling.R), up front:
  #     7 scenarios (keep 90/80/70% of comunas; remove 5/10/15/20% of
  #     comuna-years) x RESAMPLING_SEEDS seeds (default 20) x 2 outcomes x
  #     3 and 4 classes x main and covid = 1,120 fits of structure C
  #     (LCMM_RESAMPLING_STRUCTURE). One branch per fit, exported like the
  #     grid; compared with the full-sample fit afterwards. Tolerance in
  #     docs/model_selection_protocol.md.
  # -------------------------------------------------------------------------

  tar_target(
    resampling_grid,
    make_resampling_grid(
      n_seeds   = as.integer(Sys.getenv("RESAMPLING_SEEDS", "20")),
      structure = Sys.getenv("LCMM_RESAMPLING_STRUCTURE", "C")
    )
  ),

  tar_target(
    resampling_fit,
    if (nzchar(Sys.getenv("LCMM_IMPORT_DIR"))) {
      import_lcmm_task(resampling_grid, file.path(Sys.getenv("LCMM_IMPORT_DIR"), "resampling"))
    } else {
      fit_resampling_task(
        resampling_grid, coverage_data,
        rep     = as.integer(Sys.getenv("LCMM_REP", "20")),
        maxiter = as.integer(Sys.getenv("LCMM_MAXITER", "1000"))
      )
    },
    pattern   = map(resampling_grid),
    iteration = "list",
    error     = "continue"
  ),

  tar_target(
    resampling_export,
    export_lcmm_fit(resampling_fit, file.path(Sys.getenv("LCMM_EXPORT_DIR", "lcmm_export"), "resampling")),
    pattern = map(resampling_fit),
    format  = "file",
    error   = "continue"
  ),

  tar_target(
    resampling_comparison,
    compare_resampling(resampling_fit, c(all_named_models, all_variant_models))
  ),
  tar_target(resampling_summary, summarise_resampling(resampling_comparison)),

  # GLMM counterpart (analysis machine; ~0.5 min per fit)
  tar_target(glmm_resampling_grid, make_glmm_resampling_grid(as.integer(Sys.getenv("RESAMPLING_SEEDS", "20")))),
  tar_target(
    glmm_resampling,
    fit_glmm_resampling_task(glmm_resampling_grid, glmm_panel),
    pattern = map(glmm_resampling_grid),
    error   = "continue"
  ),
  tar_target(glmm_resampling_summary, summarise_glmm_resampling(glmm_resampling, glmm_coefficients)),

  # -------------------------------------------------------------------------
  # 15. Multinomial validation: Supplementary Table ST7
  # Runs 4 ref_class × 2 outcomes = 8 multinomial models with
  # pseudo-class MI and Rubin's rules pooling.
  # -------------------------------------------------------------------------
  
  tar_target(
    multinom_validation,
    make_multinom_validation(
      coverage_demographics_class = coverage_demographics_class,
      zone_ref  = "Centre",
      urban_ref = "Mixed",
      n_imp     = 10
    )
  ),
  
  # -------------------------------------------------------------------------
  # 16. Cross-classification: Supplementary Figure 9
  # 4×4 contingency table of EGCC × DRSC trajectory classes with
  # chi-square (Monte Carlo), Cramér's V, and heatmap figure.
  # -------------------------------------------------------------------------
  
  tar_target(
    cross_classification,
    make_cross_classification(
      coverage_demographics_class = coverage_demographics_class,
      out_path  = "outputs/figures/sf9_cross_classification.png",
      chi_sim_B = 10000
    )
  ),
  
  # -------------------------------------------------------------------------
  # 17. Mixed-effects analysis: Supplementary Table 8
  # Fits MAIN and INTERACTION lmer models for both outcomes; returns the
  # four fits, tidy coefficient tables with Wald 95% CIs, LRT comparison
  # (main vs interaction), and preformatted Supplementary Table 8.
  # -------------------------------------------------------------------------
  
  tar_target(
    mixed_effects_analysis,
    make_mixed_effects_analysis(
      coverage_data_enriched = coverage_data_enriched
    )
  ),

  # -------------------------------------------------------------------------
  # 18. Primary analysis and every sensitivity analysis (decisions of
  #     2026-12-10; docs/model_selection_protocol.md). All are explicit
  #     targets so the external run produces them in one pass.
  #   - binomial (beta-binomial) GLMM, every comuna, comuna in Servicio:
  #     primary + 9 sensitivity specifications x outcome (glmm_fit)
  #   - bivariate GLMM: correlation of DRSC and EGCC comuna effects, on all
  #     comunas and on the quintile-restricted sample
  #   - distance to 80% coverage by year
  #   - Gaussian interaction model weighted by registrants, Servicio level
  #   - multinomial (pseudo-class) and ML three-step, CR1 by Servicio
  #   - replication of the previous result with the comuna-code join
  # -------------------------------------------------------------------------

  tar_target(
    coverage_data_all_enriched,
    make_coverage_data_enriched(coverage_data_all_years, idc, comunas_pndr)
  ),

  tar_target(glmm_panel, make_glmm_panel(coverage_data_all_enriched, coverage_data)),

  tar_target(glmm_tasks, glmm_spec_grid()),

  tar_target(
    glmm_fit,
    fit_glmm(glmm_tasks, glmm_panel),
    pattern   = map(glmm_tasks),
    iteration = "list",
    error     = "continue"
  ),

  tar_target(glmm_fit_summary, summarise_glmm_fits(glmm_fit)),
  tar_target(glmm_coefficients, do.call(rbind, lapply(glmm_fit, tidy_glmm))),
  tar_target(glmm_spec_comparison, compare_glmm_specs(glmm_fit)),

  tar_target(glmm_bivariate, fit_glmm_bivariate(glmm_panel)),
  tar_target(glmm_bivariate_q1, fit_glmm_bivariate(glmm_panel, filter = quote(in_q1_sample))),
  tar_target(
    glmm_re_correlations,
    list(primary = glmm_re_correlation(glmm_bivariate), q1_exclusion = glmm_re_correlation(glmm_bivariate_q1))
  ),

  tar_target(coverage_gap_80, make_coverage_gap_80(glmm_panel)),

  tar_target(
    mixed_effects_sensitivity,
    make_mixed_effects_sensitivity(coverage_data_enriched)
  ),

  tar_target(
    multinom_servicio_clustered,
    make_multinom_validation(
      coverage_demographics_class = coverage_demographics_class,
      zone_ref    = "Centre",
      urban_ref   = "Mixed",
      n_imp       = 10,
      cluster_col = "id_servicio"
    )
  ),

  # Vermunt ML three-step, CR1 by Servicio (ported from scripts/review_02)
  tar_target(three_step_servicio, make_three_step(coverage_demographics_class)),

  # -------------------------------------------------------------------------
  # 19. Effective coverage of type 2 diabetes care, national and regional
  #     (R/13; context for chapter 1, not a comuna analysis). REM 2011-2025.
  #     Prevalence: ENS 2016-17 (ENS_2016_FILE) and ENS 2009-10
  #     (ENS_2010_FILE) microdata, same case definition.
  #     Population: INE base 2017 by region (INE_POPULATION_FILE, primary),
  #     INE base 2024 national (INE_2024_FILE), optional FONASA share.
  #     Decisions approved by Rolando 2026-12-11: fpg_or_dx primary, INE
  #     total primary, linear 2010-2017 then flat, ages 15-79.
  # -------------------------------------------------------------------------

  tar_option_with(list(
  tar_target(rem_p4_manifest_effcov, {
    if (!nzchar(rem_dir)) stop("Set REM_DIR to the SERIES REM folder (see RUNNING.md)", call. = FALSE)
    rem_p4_files(rem_dir, effcov_years)
  }),
  tar_target(rem_p4_paths_effcov, rem_p4_manifest_effcov$full_path, format = "file"),
  # December cut (June where December holds < half of June's establishments)
  tar_target(p4_cut_effcov, {
    force(rem_p4_paths_effcov)
    select_cut(build_p4_establishments(rem_p4_manifest_effcov))
  }),
  tar_target(p4_june_effcov, attr(p4_cut_effcov, "june_substitutions")),
  tar_target(p4_est_effcov, harmonise_comuna(p4_cut_effcov, dpa2018)),
  tar_target(p4_region_cascade, make_p4_region_cascade(p4_est_effcov)),

  tar_target(ens_published_file, "data/ens_published_prevalence.csv", format = "file"),
  tar_target(ens_published, read_ens_published(ens_published_file)),
  tar_target(ens_2010_path, {
    if (!nzchar(ens_2010_file)) stop("Set ENS_2010_FILE (RUNNING.md section 7)", call. = FALSE)
    ens_2010_file
  }, format = "file"),
  tar_target(ens_2010, read_ens_2010(ens_2010_path)),
  tar_target(ens_prevalence_2010, estimate_ens_prevalence(ens_2010, 2010)),
  tar_target(ens_2016_path, {
    if (!nzchar(ens_2016_file)) stop("Set ENS_2016_FILE (RUNNING.md section 7)", call. = FALSE)
    ens_2016_file
  }, format = "file"),
  tar_target(ens_2016, read_ens_2017(ens_2016_path)),
  tar_target(ens_prevalence_2017, estimate_ens_prevalence(ens_2016, 2017)),
  tar_target(ens_cascade_2017, estimate_ens_cascade(ens_2016)),
  tar_target(ens_hba1c_shift, estimate_hba1c_shift(ens_2010, ens_2016)),
  # Waves by definition: fpg_or_dx = microdata of both surveys by sex x age
  # (primary); official = 2016-17 first-results figures, both waves,
  # both sexes (sensitivity).
  tar_target(ens_prevalence,
             rbind(ens_prevalence_2017,
                   ens_prevalence_2010,
                   transform(ens_published, se = NA_real_, n = NA_real_)[names(ens_prevalence_2017)])),
  # fpg_or_dx_fast8 (sensitivity, Rolando 2026-12-18): glucose counted only
  # after >= 8 h fasting in both surveys; present only when
  # the fasting variable is found (ens_fasting_check).
  tar_target(ens_definitions, c(intersect(c("fpg_or_dx", "fpg_or_dx_fast8"), unique(ens_prevalence_2017$definition)), "official")),
  tar_target(ens_fasting_check, {
    v <- attr(ens_2016, "fasting_variable")
    h <- ens_2016$fasting_hours
    list(variable = v, candidates = attr(ens_2016, "fasting_candidates"),
         values = if (all(is.na(h))) NULL else table(h, useNA = "ifany"),
         crude_15_79 = attr(ens_prevalence_2017, "crude"))
  }),
  tar_target(prevalence_by_year,
             interpolate_prevalence(ens_prevalence, effcov_years, ens_definitions,
                                    ci_factors = if (ens_definitions %in% c("fpg_or_dx", "fpg_or_dx_fast8"))
                                      ens_ci_factors(ens_prevalence_2010, ens_prevalence_2017, ens_definitions)),
             pattern = map(ens_definitions)),

  tar_target(ine_population, {
    if (!nzchar(ine_file)) stop("Set INE_POPULATION_FILE (RUNNING.md section 7)", call. = FALSE)
    read_ine_population(ine_file, dpa2018, effcov_years[effcov_years >= first_year_age_bands])
  }),
  tar_target(fonasa_population, {
    if (!nzchar(fonasa_file)) return(NULL)
    apply_fonasa_share(ine_population, utils::read.csv(fonasa_file, colClasses = c(id_region = "character")))
  }),

  tar_target(ine_population_2024, {
    if (!nzchar(ine_2024_file)) return(NULL)
    read_ine_national_2024(ine_2024_file, effcov_years[effcov_years >= first_year_age_bands])
  }),

  # One row per region (and Chile) x year x prevalence scenario x
  # definition x population source (INE base 2017 by region [primary]; INE
  # base 2024 national; FONASA when given).
  tar_target(effective_coverage, {
    pops <- list(ine_base2017 = ine_population, ine_base2024_national = ine_population_2024,
                 fonasa = fonasa_population)
    pops <- pops[!vapply(pops, is.null, logical(1))]
    do.call(rbind, lapply(names(pops), function(nm)
      make_effective_coverage(p4_region_cascade, prevalence_by_year, pops[[nm]], nm)))
  }),
  # National effective coverage (ENS 2016-17, all sectors) and the public
  # PSCV contribution in 2017 (requested by Rolando 2026-12-20)
  tar_target(ens_national_ec, {
    r <- effective_coverage[effective_coverage$id_region == "00" & effective_coverage$year == 2017 &
                              effective_coverage$scenario == "linear" & effective_coverage$definition == "fpg_or_dx" &
                              effective_coverage$population_source == "ine_base2017", ]
    estimate_ens_national_ec(ens_2016, rem_2017 = list(population = r$population, controlled = r$controlled))
  }),
  # Joint uncertainty of national effective coverage, the public contribution
  # and the part outside the programme, from the same ENS replicate (Rolando
  # 2026-12-21), and the direct ENS estimate of the non-FONASA part
  tar_target(national_ec_bootstrap, {
    r <- effective_coverage[effective_coverage$id_region == "00" & effective_coverage$scenario == "linear" &
                              effective_coverage$definition == "fpg_or_dx" &
                              effective_coverage$population_source == "ine_base2017", ]
    bootstrap_national_ec(ens_2016, ens_2010, ine_population, r, hba1c_shift = ens_hba1c_shift$estimate,
                          reps = 1000, seed = 20261221)
  }),
  tar_target(ens_non_public_direct, estimate_ens_non_public_direct(ens_2016)),
  # Sensitivity to people with diabetes without an HbA1c result (Rolando 2026-12-29)
  tar_target(ens_missing_hba1c, {
    r <- effective_coverage[effective_coverage$id_region == "00" & effective_coverage$year == 2017 &
                              effective_coverage$scenario == "linear" & effective_coverage$definition == "fpg_or_dx" &
                              effective_coverage$population_source == "ine_base2017", ]
    estimate_ens_missing_hba1c(ens_2016, rem_2017 = list(population = r$population, controlled = r$controlled))
  }),
  tar_target(national_ec_bootstrap_files, {
    dir.create("outputs/effective_coverage", recursive = TRUE, showWarnings = FALSE)
    f <- c("outputs/effective_coverage/national_ec_joint_bootstrap.csv",
           "outputs/effective_coverage/ens_non_public_direct_2017.csv",
           "outputs/effective_coverage/ens_missing_hba1c_2017.csv")
    b <- national_ec_bootstrap
    b$cor_public_outside_2017 <- attr(b, "cor_public_outside_ref")
    utils::write.csv(b, f[1], row.names = FALSE)
    utils::write.csv(ens_non_public_direct, f[2], row.names = FALSE)
    utils::write.csv(ens_missing_hba1c, f[3], row.names = FALSE)
    f
  }, format = "file"),
  tar_target(ens_national_ec_file, {
    path <- "outputs/effective_coverage/ens_national_ec_2017.csv"
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(ens_national_ec, path, row.names = FALSE)
    path
  }, format = "file"),
  tar_target(ens_effcov_files, {
    dir.create("outputs/effective_coverage", recursive = TRUE, showWarnings = FALSE)
    f <- c("outputs/effective_coverage/ens_prevalence.csv", "outputs/effective_coverage/ens_cascade_2017.csv",
           "outputs/effective_coverage/ens_hba1c_shift.csv",
           "outputs/effective_coverage/tableS7_ens_prevalence_by_survey.csv")
    utils::write.csv(ens_prevalence, f[1], row.names = FALSE)
    utils::write.csv(ens_cascade_2017, f[2], row.names = FALSE)
    utils::write.csv(ens_hba1c_shift, f[3], row.names = FALSE)
    utils::write.csv(effcov_table_prevalence(ens_prevalence_2010, ens_prevalence_2017), f[4], row.names = FALSE)
    f
  }, format = "file"),
  tar_target(effective_coverage_file, {
    path <- "outputs/effective_coverage/effective_coverage_region_year.csv"
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(effective_coverage, path, row.names = FALSE)
    path
  }, format = "file"),
  tar_target(p4_region_totals_file, {
    path <- "outputs/effective_coverage/p4_region_totals.csv"
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(p4_region_cascade$totals, path, row.names = FALSE)
    path
  }, format = "file"),

  # -------------------------------------------------------------------------
  # 20. Primary care performance by comuna and contribution to effective
  #     coverage (R/14). Ages 15-79, 2014-2025. Need is indirect (national
  #     ENS sex x age prevalence x INE base 2017 comuna population).
  #     Decisions approved by Rolando 2026-12-13 (docs/phc_performance_plan.md).
  # -------------------------------------------------------------------------

  tar_target(comuna_cascade, make_comuna_cascade(p4_est_effcov)),
  # Panel completeness: absent comunas, missing comuna-years, June cuts (2026-12-18)
  tar_target(effcov_panel, effcov_panel_report(comuna_cascade, p4_est_effcov, dpa2018, p4_june_effcov)),
  tar_target(ine_comuna_population, {
    if (!nzchar(ine_file)) stop("Set INE_POPULATION_FILE (RUNNING.md section 7)", call. = FALSE)
    read_ine_comuna_population(ine_file, dpa2018, effcov_years[effcov_years >= first_year_age_bands])
  }),
  tar_target(comuna_performance,
             make_comuna_performance(comuna_cascade,
                                     prevalence_by_year[prevalence_by_year$year >= first_year_age_bands, ],
                                     ine_comuna_population)),
  tar_target(effective_change_2014_2025, decompose_effective_change(comuna_performance, 2014, 2025)),
  tar_target(effective_change_2014_2019, decompose_effective_change(comuna_performance, 2014, 2019)),
  tar_target(joint_specs, joint_trajectory_specs()),
  tar_target(joint_trajectories, {
    j <- fit_joint_trajectories(comuna_performance, scenario = joint_specs$scenario,
                                definition = joint_specs$definition,
                                exclude_over_need = joint_specs$exclude_over_need, level = joint_specs$level)
    j$spec <- joint_specs$spec
    j
  }, pattern = map(joint_specs), iteration = "list"),
  tar_target(joint_trajectories_summary, summarise_joint_trajectories(joint_trajectories)),
  # Checks of the rate model for Q (approved by Rolando 2026-12-15): fitted
  # Q bound in every comuna spec, and the variance partition with Q refitted
  # as log-binomial (beta-binomial logit fallback) against a univariate rate refit.
  tar_target(joint_q_bound, do.call(rbind, lapply(Filter(function(j) j$level == "comuna", joint_trajectories), check_q_bound))),
  # Parametric bootstrap of the primary joint fit: 200 replicates, seeds
  # 1-200, in 20 batches of 10 (approved by Rolando 2026-12-15).
  tar_target(boot_batches, 1:20),
  tar_target(joint_bootstrap,
             bootstrap_joint(Filter(function(j) identical(j$spec, "primary"), joint_trajectories)[[1]],
                             seeds = (boot_batches - 1L) * 10L + 1:10),
             pattern = map(boot_batches)),
  tar_target(joint_bootstrap_summary,
             summarise_bootstrap_joint(joint_bootstrap,
                                       Filter(function(j) identical(j$spec, "primary"), joint_trajectories)[[1]])),
  # Same bootstrap for the 29-Servicio fit (2026-12-18)
  tar_target(joint_bootstrap_servicio,
             bootstrap_joint(Filter(function(j) identical(j$spec, "servicio"), joint_trajectories)[[1]],
                             seeds = (boot_batches - 1L) * 10L + 1:10),
             pattern = map(boot_batches)),
  tar_target(joint_bootstrap_servicio_summary,
             summarise_bootstrap_joint(joint_bootstrap_servicio,
                                       Filter(function(j) identical(j$spec, "servicio"), joint_trajectories)[[1]])),
  # Same bootstrap for the fit without comunas where C > 1 (2026-12-18:
  # every Table 3 estimate shows a 95% interval)
  tar_target(joint_bootstrap_exclude,
             bootstrap_joint(Filter(function(j) identical(j$spec, "exclude_over_need"), joint_trajectories)[[1]],
                             seeds = (boot_batches - 1L) * 10L + 1:10),
             pattern = map(boot_batches)),
  tar_target(joint_bootstrap_exclude_summary,
             summarise_bootstrap_joint(joint_bootstrap_exclude,
                                       Filter(function(j) identical(j$spec, "exclude_over_need"), joint_trajectories)[[1]])),
  tar_target(q_families, c("nbinom_rate", "binomial_log", "betabinomial_logit", "binomial_logit")),
  tar_target(q_family_sensitivity,
             fit_q_family_sensitivity(comuna_performance,
                                      Filter(function(j) identical(j$spec, "primary"), joint_trajectories)[[1]],
                                      family = q_families),
             pattern = map(q_families)),
  # Bootstrap of the beta-binomial Q refit, 200 replicates (approved by
  # Rolando 2026-12-18)
  tar_target(q_family_bootstrap,
             bootstrap_q_family(comuna_performance,
                                Filter(function(j) identical(j$spec, "primary"), joint_trajectories)[[1]],
                                seeds = (boot_batches - 1L) * 10L + 1:10),
             pattern = map(boot_batches)),
  tar_target(q_family_bootstrap_summary,
             summarise_bootstrap_q_family(q_family_bootstrap,
                                          q_family_sensitivity[q_family_sensitivity$family == "betabinomial_logit", ])),
  tar_target(phc_performance_files, {
    dir.create("outputs/phc_performance", recursive = TRUE, showWarnings = FALSE)
    f <- c("outputs/phc_performance/comuna_performance.csv",
           "outputs/phc_performance/effective_change_2014_2025_comuna.csv",
           "outputs/phc_performance/effective_change_national.csv",
           "outputs/phc_performance/joint_trajectories_variance.csv",
           "outputs/phc_performance/joint_q_bound.csv",
           "outputs/phc_performance/q_family_sensitivity.csv",
           "outputs/phc_performance/joint_bootstrap_summary.csv",
           "outputs/phc_performance/joint_bootstrap_replicates.csv",
           "outputs/phc_performance/joint_bootstrap_servicio_summary.csv",
           "outputs/phc_performance/joint_bootstrap_servicio_replicates.csv",
           "outputs/phc_performance/panel_absent_comunas.csv",
           "outputs/phc_performance/panel_missing_comuna_years.csv",
           "outputs/phc_performance/panel_june_cuts.csv",
           "outputs/phc_performance/joint_bootstrap_exclude_summary.csv",
           "outputs/phc_performance/joint_bootstrap_exclude_replicates.csv",
           "outputs/phc_performance/q_family_bootstrap_summary.csv",
           "outputs/phc_performance/q_family_bootstrap_replicates.csv")
    utils::write.csv(comuna_performance, f[1], row.names = FALSE)
    utils::write.csv(effective_change_2014_2025$comuna, f[2], row.names = FALSE)
    utils::write.csv(rbind(effective_change_2014_2025$national, effective_change_2014_2019$national), f[3], row.names = FALSE)
    utils::write.csv(joint_trajectories_summary, f[4], row.names = FALSE)
    utils::write.csv(joint_q_bound, f[5], row.names = FALSE)
    utils::write.csv(q_family_sensitivity, f[6], row.names = FALSE)
    utils::write.csv(joint_bootstrap_summary, f[7], row.names = FALSE)
    utils::write.csv(joint_bootstrap, f[8], row.names = FALSE)
    utils::write.csv(joint_bootstrap_servicio_summary, f[9], row.names = FALSE)
    utils::write.csv(joint_bootstrap_servicio, f[10], row.names = FALSE)
    utils::write.csv(effcov_panel$absent, f[11], row.names = FALSE)
    utils::write.csv(effcov_panel$missing_years, f[12], row.names = FALSE)
    utils::write.csv(if (is.null(effcov_panel$june)) data.frame() else effcov_panel$june, f[13], row.names = FALSE)
    utils::write.csv(joint_bootstrap_exclude_summary, f[14], row.names = FALSE)
    utils::write.csv(joint_bootstrap_exclude, f[15], row.names = FALSE)
    utils::write.csv(q_family_bootstrap_summary, f[16], row.names = FALSE)
    utils::write.csv(q_family_bootstrap, f[17], row.names = FALSE)
    f
  }, format = "file"),

  # Figure 1 style (paper and IDF abstract): "two_panel", "need" (need, met
  # and unmet need) or "need_split" (unmet need split into enrolled without
  # HbA1c < 7% and not enrolled), "cascade_2017" (ENS 2017 care cascade
  # bars), "cascade_2025" (projected 2025 cascade in millions; default, Rolando 2026-12-21),
  # "cascade_2025_trend" (A: that cascade, B: 2014-2025 trend in %) or "icons_2017" (100-person icon array, 2017)
  # Set with Sys.setenv(EFFCOV_FIG1_STYLE = "...") before tar_make(); checked every run
  tar_target(effcov_fig1_style, Sys.getenv("EFFCOV_FIG1_STYLE", "cascade_2025"), cue = tar_cue("always")),

  # Tables 1-3 and Figures 1-3 (R/15) in outputs/effcov_paper/
  tar_target(effcov_paper_files,
             effcov_write_outputs(
               ec = effective_coverage,
               change_list = list(effective_change_2014_2019, effective_change_2014_2025),
               joint_summary = joint_trajectories_summary,
               joint_primary = Filter(function(j) identical(j$spec, "primary"), joint_trajectories)[[1]],
               comuna_names = unique(comuna_performance[c("id_comuna", "comuna")]),
               boot_summaries = list(primary = joint_bootstrap_summary,
                                     exclude_over_need = joint_bootstrap_exclude_summary,
                                     servicio = joint_bootstrap_servicio_summary),
               national_ec = ens_national_ec,
               national_boot = national_ec_bootstrap,
               fig1_style = effcov_fig1_style,
               ens_cascade = ens_cascade_2017
             ),
             format = "file"),

  # Modelled national effective coverage 2014-2025 (R/15)
  tar_target(national_ec_series, effcov_national_series(effective_coverage, national_ec_bootstrap)),
  tar_target(national_ec_series_file, {
    path <- "outputs/effcov_paper/national_effective_coverage_series.csv"
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(national_ec_series, path, row.names = FALSE)
    path
  }, format = "file"),

  # IDF 2027 late-breaking abstract figure (R/15)
  tar_target(effcov_idf_figure,
             effcov_write_idf_figure(effective_coverage, ens_national_ec, national_ec_bootstrap,
                                     style = effcov_fig1_style, cascade = ens_cascade_2017),
             format = "file")
  ), packages = c(effcov_packages, "patchwork")),

  tar_target(previous_run_file, "data/previous_run_classes.csv", format = "file"),
  tar_target(
    published_replication,
    make_published_replication(
      previous_run     = utils::read.csv(previous_run_file, colClasses = c(id_comuna = "character")),
      all_named_models = all_named_models,
      rep     = as.integer(Sys.getenv("LCMM_REP", "20")),
      maxiter = as.integer(Sys.getenv("LCMM_MAXITER", "1000"))
    )
  )

)

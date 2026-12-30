# _targets.R
# Pipeline for Chilean municipal diabetes-care trajectories analysis (2011-2023)

library(targets)
library(tarchetypes)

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
    "lme4", "lmerTest"
  )
)

# Packages for the effective-coverage and primary care performance targets
# (sections 18 and 19). Set per target with tar_option_with() so that these
# targets run without the chapter 1 modelling packages (lcmm, LCTMtools...).
effcov_packages <- c("dplyr", "tidyr", "readxl", "stringi", "survey", "haven", "glmmTMB", "splines", "ggplot2")

# Source all function files in R/
tar_source("R")

base_dir <- "/Users/rolo/Documents/trajectories"

# Effective coverage, sections 18 and 19 (RUNNING.md). REM_DIR: folder with the
# verified DEIS REM copy (manifest.csv and P/<year>/SerieP_<year>.*)
rem_dir       <- Sys.getenv("REM_DIR", "")
effcov_years  <- 2011:2025   # effective coverage context (R/13): latest REM year held

# Effective coverage inputs (local copies, RUNNING.md)
ens_2016_file <- Sys.getenv("ENS_2016_FILE", "")         # ENS 2016-17 .sav
ens_2010_file <- Sys.getenv("ENS_2010_FILE", "")         # ENS 2009-10 .sav
ine_file      <- Sys.getenv("INE_POPULATION_FILE", "")   # INE base 2017, comuna x sex x 5-year group
ine_2024_file <- Sys.getenv("INE_2024_FILE", "")         # INE base 2024, national (optional)
fonasa_file   <- Sys.getenv("FONASA_FILE", "")           # optional

list(
  
  # -------------------------------------------------------------------------
  # 1. Load raw annual series (2011-2023)
  # -------------------------------------------------------------------------
  
  tar_target(SerieP2011,
             read.csv(file.path(base_dir, "SerieP2011.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(
                 id_establecimiento = as.numeric(stringr::str_remove_all(id_establecimiento, "-")),
                 id_establecimiento = sprintf("1%05d", id_establecimiento)
               ) |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2012,
             read.csv(file.path(base_dir, "SerieP2012.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(
                 id_establecimiento = as.numeric(stringr::str_remove_all(id_establecimiento, "-")),
                 id_establecimiento = sprintf("1%05d", id_establecimiento)
               ) |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2013,
             read.csv(file.path(base_dir, "SerieP2013.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(
                 id_establecimiento = as.numeric(stringr::str_remove_all(id_establecimiento, "-")),
                 id_establecimiento = sprintf("1%05d", id_establecimiento)
               ) |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2014,
             read.csv(file.path(base_dir, "SerieP2014.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2015,
             read.csv(file.path(base_dir, "SerieP2015.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2016,
             read.csv(file.path(base_dir, "SerieP2016.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2017_pre,
             read.csv(file.path(base_dir, "SerieP2017.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2018,
             read.csv(file.path(base_dir, "SerieP2018.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2019,
             read.csv(file.path(base_dir, "SerieP2019.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2020,
             read.csv(file.path(base_dir, "SerieP2020.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2021,
             read.csv(file.path(base_dir, "SerieP2021.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2022,
             read.csv(file.path(base_dir, "SerieP2022.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2023,
             read.csv(file.path(base_dir, "SerieP2023.txt"), sep = ";") |>
               janitor::clean_names() |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  # -------------------------------------------------------------------------
  # 2. Patch for SerieP2017
  # -------------------------------------------------------------------------
  
  tar_target(datosf_2017,
             readxl::read_excel(file.path(base_dir, "datosf_2017.xlsx")) |>
               tidyr::separate(
                 col = id_establecimiento,
                 into = c("id_establecimiento", "consultorio"),
                 sep = "-"
               ) |>
               dplyr::select(-consultorio) |>
               tidyr::gather(
                 -id_establecimiento, -id_servicio, -id_comuna, -id_region,
                 key = codigo_prestacion,
                 value = col01,
                 2:3
               ) |>
               dplyr::mutate(
                 mes = rep(12, 282),
                 ano = rep(2017, 282)
               ) |>
               dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
  ),
  
  tar_target(SerieP2017,
             dplyr::bind_rows(SerieP2017_pre, datosf_2017)
  ),
  
  # -------------------------------------------------------------------------
  # 3. DPA2018 lookup table
  # -------------------------------------------------------------------------
  
  tar_target(dpa2018,
             readxl::read_excel(file.path(base_dir, "DPA2018.xls"), skip = 1) |>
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
               dplyr::slice(-dplyr::n())
  ),
  
  # -------------------------------------------------------------------------
  # 4. Combine all series → filter for diabetes → build coverage_data
  # -------------------------------------------------------------------------
  
  tar_target(all_series,
             make_all_series(list(
               SerieP2011, SerieP2012, SerieP2013, SerieP2014, SerieP2015, SerieP2016,
               SerieP2017, SerieP2018, SerieP2019, SerieP2020, SerieP2021, SerieP2022,
               SerieP2023
             ))
  ),
  
  tar_target(all_series_diabetes,
             make_all_series_diabetes(all_series, dpa2018)
  ),
  
  tar_target(coverage_data,
             make_coverage_data(all_series_diabetes)
  ),
  
  tar_target(idc,
             readxl::read_excel(file.path(base_dir, "indice_desarrollo_comunal_pdf_excel.xlsx")) |>
               janitor::clean_names()
  ),
  
  tar_target(comunas_pndr,
             readxl::read_excel(file.path(base_dir, "comunas_pndr.xlsx")) |>
               janitor::clean_names()
  ),
  
  # -------------------------------------------------------------------------
  # 5. Trajectory models (LCMM fitting)
  #
  # If `all_named_models.rds` exists in the project root, the pipeline
  # loads it directly (seconds).
  #
  # If it does NOT exist, the pipeline runs `scripts/fit_models.R`
  # automatically (approximately 4 days on a multi-core machine), then
  # loads the resulting file.
  #
  # To force a re-fit on a machine that already has the file:
  #     file.remove("all_named_models.rds")
  #     targets::tar_invalidate(all_named_models)
  #     targets::tar_make()
  # -------------------------------------------------------------------------
  
  tar_target(
    all_named_models,
    {
      rds_path <- "all_named_models.rds"
      
      # Explicit dependency on coverage_data so targets resolves it first
      # (fit_models.R reads it from the targets cache via tar_load).
      coverage_data_dep <- coverage_data
      
      if (!file.exists(rds_path)) {
        message("[targets] all_named_models.rds not found.")
        message("[targets] Running scripts/fit_models.R to fit 140 LCMM models.")
        message("[targets] This will take approximately 4 days on a multi-core machine.")
        source("scripts/fit_models.R")
      } else {
        message("[targets] all_named_models.rds found. Loading existing models.")
      }
      
      if (!file.exists(rds_path))
        stop("scripts/fit_models.R ran but did not produce all_named_models.rds.")
      
      obj <- readRDS(rds_path)
      
      if (!is.list(obj))
        stop("all_named_models.rds must contain a list of fitted lcmm models.")
      if (is.null(names(obj)))
        stop("all_named_models.rds must be a named list. names(obj) is NULL.")
      
      required_models <- c(
        "4class_cubic_nre_dgcc_model",
        "4class_cubic_nre_drsc_model",
        "4class_linear_nre_homocedastic_dgcc_model",
        "4class_linear_nre_homocedastic_drsc_model"
      )
      missing_models <- setdiff(required_models, names(obj))
      if (length(missing_models) > 0)
        stop(paste0("Missing required models in all_named_models.rds: ",
                    paste(missing_models, collapse = ", ")))
      
      obj
    }
  ),
  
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
  # 14. Sensitivity validation: Stage 1 + Stage 2 (Figures 7 + 8)
  # Default: 1 seed each (fast pipeline).
  # For production: change `sensitivity_seeds` to 1:20 (or any vector).
  # -------------------------------------------------------------------------
  
  tar_target(sensitivity_seeds, 1L),
  
  tar_target(
    subsampling_validation,
    make_subsampling_validation(
      coverage_data    = coverage_data,
      all_named_models = all_named_models,
      seed_vec         = sensitivity_seeds,
      out_path         = "outputs/figures/fig7_subsampling.png"
    )
  ),
  
  tar_target(
    perturbation_validation,
    make_perturbation_validation(
      coverage_data    = coverage_data,
      all_named_models = all_named_models,
      seed_vec         = sensitivity_seeds,
      out_path         = "outputs/figures/fig8_perturbation.png"
    )
  ),
  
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
  # 18. Effective coverage of type 2 diabetes care, national and regional
  #     (R/13). REM 2011-2025.
  #     Prevalence: ENS 2016-17 (ENS_2016_FILE) and ENS 2009-10
  #     (ENS_2010_FILE) microdata, same case definition.
  #     Population: INE base 2017 by region (INE_POPULATION_FILE, primary),
  #     INE base 2024 national (INE_2024_FILE), optional FONASA share.
  #     Decisions approved by Rolando 2026-12-11: fpg_or_dx primary, INE
  #     total primary, linear 2010-2017 then flat, ages 15-79.
  # -------------------------------------------------------------------------

  tar_option_with(list(
  tar_target(dpa2018_effcov_file, "DPA2018.xls", format = "file"),

  tar_target(dpa2018_effcov,
             readxl::read_excel(dpa2018_effcov_file, skip = 1) |>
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
  ),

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
  tar_target(p4_est_effcov, harmonise_comuna(p4_cut_effcov, dpa2018_effcov)),
  tar_target(p4_region_cascade, make_p4_region_cascade(p4_est_effcov)),

  tar_target(ens_published_file, "data/ens_published_prevalence.csv", format = "file"),
  tar_target(ens_published, read_ens_published(ens_published_file)),
  tar_target(ens_2010_path, {
    if (!nzchar(ens_2010_file)) stop("Set ENS_2010_FILE (RUNNING.md)", call. = FALSE)
    ens_2010_file
  }, format = "file"),
  tar_target(ens_2010, read_ens_2010(ens_2010_path)),
  tar_target(ens_prevalence_2010, estimate_ens_prevalence(ens_2010, 2010)),
  tar_target(ens_2016_path, {
    if (!nzchar(ens_2016_file)) stop("Set ENS_2016_FILE (RUNNING.md)", call. = FALSE)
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
    if (!nzchar(ine_file)) stop("Set INE_POPULATION_FILE (RUNNING.md)", call. = FALSE)
    read_ine_population(ine_file, dpa2018_effcov, effcov_years[effcov_years >= first_year_age_bands])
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
  # 19. Primary care performance by comuna and contribution to effective
  #     coverage (R/14). Ages 15-79, 2014-2025. Need is indirect (national
  #     ENS sex x age prevalence x INE base 2017 comuna population).
  #     Decisions approved by Rolando 2026-12-13 (docs/phc_performance_plan.md).
  # -------------------------------------------------------------------------

  tar_target(comuna_cascade, make_comuna_cascade(p4_est_effcov)),
  # Panel completeness: absent comunas, missing comuna-years, June cuts (2026-12-18)
  tar_target(effcov_panel, effcov_panel_report(comuna_cascade, p4_est_effcov, dpa2018_effcov, p4_june_effcov)),
  tar_target(ine_comuna_population, {
    if (!nzchar(ine_file)) stop("Set INE_POPULATION_FILE (RUNNING.md)", call. = FALSE)
    read_ine_comuna_population(ine_file, dpa2018_effcov, effcov_years[effcov_years >= first_year_age_bands])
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
  ), packages = c(effcov_packages, "patchwork"))

)

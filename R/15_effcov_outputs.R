# R/15_effcov_outputs.R
# -------------------------------------------------------------------------
# Tables and figures for effective coverage of type 2 diabetes care and the
# primary care performance analysis (R/13, R/14). Primary specification:
# fpg_or_dx, linear prevalence, INE base 2017, ages 15-79.
#   Figures carry no caption (Lancet style): legends and footnotes are in the manuscript text.
#
#   effcov_table_national()   Table 1: national cascade by year
#   effcov_table_change()     Table 2: log decomposition of the change in E
#   effcov_table_joint()      Table 3: joint model, primary and structural specs
#   effcov_table_joint_scenarios()  Table 3 footnote: range over prevalence scenarios
#   effcov_table_sensitivity()      Table S1: national E, official prevalence / INE 2024
#   effcov_table_prevalence()       Table S7: prevalence in both surveys
#   effcov_fig_national()     Figure 1: C, Q and E, Chile 2014-2025
#   effcov_fig_regions()      Figure 2: E by region, 2017 and 2025
#   effcov_fig_slopes()       Figure 3: comuna slopes of C and Q
#   effcov_write_outputs()    writes everything to outputs/effcov_paper/
#   effcov_fig_idf()          IDF 2027 abstract figure: A national C, Q, E and need;
#                             B between-comuna shares of the E-slope variance
#   effcov_write_idf_figure() writes the IDF 2027 figure (PNG, 300 dpi)
# Colours: categorical slots 1-3 of the project palette (blue, orange,
# aqua); text inks #191919 / #666666.
# -------------------------------------------------------------------------

effcov_colours <- c(blue = "#257de0", orange = "#f47230", aqua = "#00b894")
effcov_ink <- c(primary = "#191919", secondary = "#666666", grid = "#e6e6e6")

effcov_theme <- function() {
  ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = effcov_ink[["primary"]]),
      axis.text = ggplot2::element_text(colour = effcov_ink[["secondary"]]),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = effcov_ink[["grid"]], linewidth = 0.3),
      plot.caption = ggplot2::element_text(colour = effcov_ink[["secondary"]], hjust = 0, size = 8),
      plot.caption.position = "plot",
      legend.position = "top", legend.title = ggplot2::element_blank()
    )
}

primary_rows <- function(ec, scenario = "linear") {
  ec[ec$definition == "fpg_or_dx" & ec$scenario == scenario & ec$population_source == "ine_base2017", ]
}

# Bootstrap interval bounds of one quantity for the given years
# (boot: bootstrap_national_ec(), R/13).
effcov_boot_bounds <- function(boot, quantity, years) {
  b <- boot[boot$quantity == quantity, ]
  b <- b[match(years, b$year), ]
  if (anyNA(b$lower)) stop("boot lacks ", quantity, "; rerun national_ec_bootstrap", call. = FALSE)
  b
}

# boot = NULL: need, C and E carry the prevalence uncertainty range
# (ci_low / ci_high); with boot, the joint survey bootstrap 95% interval,
# the one reported for every national figure in the manuscript.
effcov_table_national <- function(ec, boot = NULL) {
  p <- primary_rows(ec); lo <- primary_rows(ec, "ci_low"); hi <- primary_rows(ec, "ci_high")
  p <- p[p$id_region == "00", ]
  lo <- lo[lo$id_region == "00", ]; hi <- hi[hi$id_region == "00", ]
  m <- function(x, col) x[[col]][match(p$year, x$year)]
  # Q is a complete count of the register (no sampling interval)
  out <- data.frame(
    year = p$year,
    need = round(p$need),
    need_low = round(m(lo, "need")),
    need_high = round(m(hi, "need")),
    in_care = p$in_care,
    controlled = p$controlled,
    care_coverage_pct = round(100 * p$care_coverage, 1),
    care_coverage_low_pct = round(100 * m(hi, "care_coverage"), 1),
    care_coverage_high_pct = round(100 * m(lo, "care_coverage"), 1),
    control_in_care_pct = round(100 * p$control_in_care, 1),
    effective_coverage_pct = round(100 * p$effective_coverage, 1),
    # ci_high prevalence gives the lower coverage bound and vice versa
    effective_coverage_low_pct = round(100 * hi$effective_coverage[match(p$year, hi$year)], 1),
    effective_coverage_high_pct = round(100 * lo$effective_coverage[match(p$year, lo$year)], 1)
  )
  if (!is.null(boot)) {
    b <- effcov_boot_bounds(boot, "need", p$year)
    out$need_low <- round(b$lower); out$need_high <- round(b$upper)
    b <- effcov_boot_bounds(boot, "care_coverage", p$year)
    out$care_coverage_low_pct <- round(100 * b$lower, 1); out$care_coverage_high_pct <- round(100 * b$upper, 1)
    b <- effcov_boot_bounds(boot, "public_contribution", p$year)
    out$effective_coverage_low_pct <- round(100 * b$lower, 1); out$effective_coverage_high_pct <- round(100 * b$upper, 1)
  }
  out
}

# Table 1, panel A: national effective coverage in 2017 (ENS 2016-17, all
# sectors) and the public programme's contribution (REM 2017).
# With boot, intervals are the joint survey bootstrap ones (the manuscript's);
# without it, the linearised survey CIs. HbA1c < 7% regardless of treatment
# (national_ec_any) is not in the bootstrap and keeps its linearised CI.
effcov_table_national_ec <- function(national_ec, boot = NULL) {
  x <- national_ec
  if (!is.null(boot)) {
    q <- c("All national_ec_treated" = "national_ec_survey_ratio", "FONASA national_ec_treated" = "national_ec_survey_ratio_fonasa",
           "ISAPRE national_ec_treated" = "national_ec_survey_ratio_isapre", "All national_controlled_treated_n" = "national_treated_controlled_n",
           "All public_share_of_national_ec" = "public_share_of_treated_controlled")
    for (k in names(q)) {
      i <- which(paste(x$group, x$quantity) == k); b <- effcov_boot_bounds(boot, q[[k]], 2017)
      if (length(i) != 1 || abs(x$estimate[i] / b$estimate - 1) > 1e-8) stop("Survey and bootstrap estimates differ: ", k, call. = FALSE)
      x$lower[i] <- b$lower; x$upper[i] <- b$upper
    }
  }
  keep <- c("national_ec_treated", "national_ec_any", "national_controlled_treated_n", "public_controlled_n",
            "public_share_of_national_ec")
  x <- x[x$quantity %in% keep, ]
  pct <- x$quantity %in% c("national_ec_treated", "national_ec_any", "public_share_of_national_ec")
  data.frame(group = x$group, quantity = x$quantity,
             estimate = ifelse(pct, round(100 * x$estimate, 1), round(x$estimate)),
             lower = ifelse(pct, round(100 * x$lower, 1), round(x$lower)),
             upper = ifelse(pct, round(100 * x$upper, 1), round(x$upper)),
             unit = ifelse(pct, "percent", "people"), row.names = NULL)
}

# With boot, the primary scenario also carries bootstrap 95% intervals
# (periods must start in the first year of the bootstrap).
effcov_table_change <- function(change_list, boot = NULL) {
  x <- do.call(rbind, lapply(change_list, function(d) d$national))
  x <- x[x$definition == "fpg_or_dx" & x$scenario %in% c("linear", "ci_low", "ci_high", "flat2017", "flat2010", "extrap"), ]
  out <- data.frame(period = paste(x$year0, x$year1, sep = "-"), scenario = x$scenario,
                    E0_pct = round(100 * x$E0, 1), E1_pct = round(100 * x$E1, 1),
                    dlog_E = round(x$dlog_effective, 3), dlog_C = round(x$dlog_care, 3), dlog_Q = round(x$dlog_control, 3))
  if (!is.null(boot)) {
    if (any(x$year0 != min(boot$year[boot$quantity == "dlog_care_coverage"]))) stop("Periods must start in the first bootstrap year", call. = FALSE)
    primary <- x$scenario == "linear"
    add <- function(name, quantity, years, scale, digits) {
      b <- effcov_boot_bounds(boot, quantity, years)
      out[[paste0(name, "_low")]] <<- ifelse(primary, round(scale * b$lower, digits), NA)
      out[[paste0(name, "_high")]] <<- ifelse(primary, round(scale * b$upper, digits), NA)
    }
    add("E0_pct", "public_contribution", x$year0, 100, 1)
    add("E1_pct", "public_contribution", x$year1, 100, 1)
    add("dlog_E", "dlog_public_contribution", x$year1, 1, 3)
    add("dlog_C", "dlog_care_coverage", x$year1, 1, 3)
  }
  out
}

effcov_prevalence_specs <- c("flat2017", "flat2010", "extrap", "ci_low", "ci_high")

# Table 3: each quantity with its parametric-bootstrap 95% interval
# (boot_summaries: named list, spec -> summarise_bootstrap_joint() output).
effcov_table_joint <- function(summary, boot_summaries = list()) {
  x <- summary[!summary$spec %in% effcov_prevalence_specs, ]
  q <- c(share_care = "share_care", share_control = "share_control", share_cov = "share_cov",
         slope_cor = "slope_correlation", level_slope_cor_C = "baseline_slope_cor_care",
         level_slope_cor_Q = "baseline_slope_cor_control")
  out <- x[c("spec", "level", "units", "converged")]
  for (nm in names(q)) {
    out[[nm]] <- round(x[[q[[nm]]]], 2)
    b <- lapply(x$spec, function(s) { bs <- boot_summaries[[s]]; if (is.null(bs)) c(NA, NA) else
      { r <- bs[bs$quantity == q[[nm]], c("lower", "upper")]; if (nrow(r)) unlist(r) else c(NA, NA) } })
    out[[paste0(nm, "_low")]] <- round(vapply(b, `[`, numeric(1), 1), 2)
    out[[paste0(nm, "_high")]] <- round(vapply(b, `[`, numeric(1), 2), 2)
  }
  out$boot_converged <- vapply(x$spec, function(s) { bs <- boot_summaries[[s]]; if (is.null(bs)) NA_integer_ else
    as.integer(bs$converged[1]) }, integer(1))
  out$prop_care_gt_control <- vapply(x$spec, function(s) { bs <- boot_summaries[[s]]; if (is.null(bs)) NA_real_ else
    round(bs$estimate[bs$quantity == "prop_care_gt_control"], 3) }, numeric(1))
  out
}

# Footnote to Table 3: range of each quantity over the prevalence scenarios.
effcov_table_joint_scenarios <- function(summary) {
  x <- summary[summary$spec %in% effcov_prevalence_specs, ]
  q <- c(share_care = "share_care", share_control = "share_control", share_cov = "share_cov",
         slope_cor = "slope_correlation")
  data.frame(quantity = names(q), specs = paste(x$spec, collapse = ", "),
             all_converged = all(x$converged),
             min = sapply(q, function(v) round(min(x[[v]]), 2)),
             max = sapply(q, function(v) round(max(x[[v]]), 2)), row.names = NULL)
}

# Table S1: national E by year, primary vs sensitivity inputs (official
# published prevalence; INE base 2024 population where available).
effcov_table_sensitivity <- function(ec) {
  x <- ec[ec$id_region == "00" & ec$scenario == "linear" & ec$definition %in% c("fpg_or_dx", "official", "fpg_or_dx_fast8"), ]
  x$input <- ifelse(x$definition == "official", "official_prevalence",
             ifelse(x$definition == "fpg_or_dx_fast8", "fasting_8h",
                    ifelse(x$population_source == "ine_base2017", "primary", x$population_source)))
  x <- x[x$definition == "fpg_or_dx" | x$population_source == "ine_base2017", ]
  # prevalence uncertainty range (ci_high prevalence gives the lower E);
  # the official published prevalence has no CI by age band, so no range
  rng <- ec[ec$id_region == "00" & ec$scenario %in% c("ci_low", "ci_high"), ]
  key <- function(d) paste(d$year, d$definition, d$population_source)
  lo <- rng[rng$scenario == "ci_high", ]; hi <- rng[rng$scenario == "ci_low", ]
  w <- stats::reshape(data.frame(year = x$year, input = x$input, E_pct = round(100 * x$effective_coverage, 1),
                                 low = round(100 * lo$effective_coverage[match(key(x), key(lo))], 1),
                                 high = round(100 * hi$effective_coverage[match(key(x), key(hi))], 1)),
                      idvar = "year", timevar = "input", direction = "wide")
  w <- w[, colSums(!is.na(w)) > 0]
  w[order(w$year), ]
}

# Table S7: diabetes prevalence by sex and age group in the two surveys,
# same case definition, linearised survey 95% CI (truncated at 0).
# prev2010, prev2017: estimate_ens_prevalence().
effcov_table_prevalence <- function(prev2010, prev2017) {
  one <- function(p) {
    x <- p[p$definition == "fpg_or_dx", ]
    cr <- attr(p, "crude")[, "fpg_or_dx"]
    x <- rbind(x[c("wave_year", "sex", "age_lower", "age_upper", "n", "prevalence", "se")],
               data.frame(wave_year = x$wave_year[1], sex = "both", age_lower = min(x$age_lower), age_upper = max(x$age_upper),
                          n = sum(x$n), prevalence = cr[["prevalence"]], se = cr[["se"]]))
    x <- x[order(match(x$sex, c("men", "women", "both")), x$age_lower), ]
    data.frame(survey = ifelse(x$wave_year == 2010, "2009-2010", "2016-2017"), x[c("sex", "age_lower", "age_upper", "n")],
               prevalence_pct = round(100 * x$prevalence, 1), lower_pct = round(100 * pmax(x$prevalence - 1.96 * x$se, 0), 1),
               upper_pct = round(100 * (x$prevalence + 1.96 * x$se), 1), row.names = NULL)
  }
  rbind(one(prev2010), one(prev2017))
}

effcov_fig_national <- function(ec, national_ec = NULL) {
  p <- primary_rows(ec); p <- p[p$id_region == "00", ]
  lo <- primary_rows(ec, "ci_high"); lo <- lo[lo$id_region == "00", ]
  hi <- primary_rows(ec, "ci_low"); hi <- hi[hi$id_region == "00", ]
  long <- rbind(
    data.frame(year = p$year, value = 100 * p$care_coverage, series = "Care coverage (C = in care / need)"),
    data.frame(year = p$year, value = 100 * p$control_in_care, series = "Glycaemic control among people in care (Q)"),
    data.frame(year = p$year, value = 100 * p$effective_coverage, series = "Public programme contribution (E = controlled in programme / need)")
  )
  # prevalence uncertainty range for C and E; Q is a complete count
  band <- rbind(
    data.frame(year = p$year, series = "Care coverage (C = in care / need)",
               lo = 100 * lo$care_coverage[match(p$year, lo$year)], hi = 100 * hi$care_coverage[match(p$year, hi$year)]),
    data.frame(year = p$year, series = "Public programme contribution (E = controlled in programme / need)",
               lo = 100 * lo$effective_coverage[match(p$year, lo$year)], hi = 100 * hi$effective_coverage[match(p$year, hi$year)]))
  long$series <- factor(long$series, levels = unique(long$series))
  band$series <- factor(band$series, levels = levels(long$series))
  cols <- stats::setNames(unname(effcov_colours), levels(long$series))
  ends <- long[long$year == max(long$year), ]
  ggplot2::ggplot(long, ggplot2::aes(year, value, colour = series)) +
    ggplot2::geom_ribbon(data = band, ggplot2::aes(year, ymin = lo, ymax = hi, fill = series), inherit.aes = FALSE,
                         alpha = 0.15, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(size = 1.6) +
    ggplot2::geom_text(data = ends, ggplot2::aes(label = sprintf("%.1f%%", value)), hjust = -0.25, size = 3,
                       colour = effcov_ink[["primary"]]) +
    ggplot2::scale_colour_manual(values = cols) +
    (if (!is.null(national_ec)) {
      n <- national_ec[national_ec$group == "All" & national_ec$quantity == "national_ec_treated", ]
      list(ggplot2::geom_errorbar(data = n, ggplot2::aes(x = 2017, ymin = 100 * lower, ymax = 100 * upper),
                                  inherit.aes = FALSE, width = 0.15, colour = effcov_ink[["primary"]]),
           ggplot2::geom_point(data = n, ggplot2::aes(x = 2017, y = 100 * estimate), inherit.aes = FALSE,
                               shape = 23, size = 2.6, fill = "white", colour = effcov_ink[["primary"]]),
           ggplot2::annotate("text", x = 2016.8, y = 100 * n$estimate, hjust = 1, vjust = 0.5, size = 3,
                             colour = effcov_ink[["primary"]], lineheight = 0.9,
                             label = sprintf("National effective\ncoverage, 2017: %.1f%%", 100 * n$estimate)))
    }) +
    ggplot2::scale_x_continuous(breaks = seq(2014, 2025, 1), expand = ggplot2::expansion(add = c(0.3, 1.2))) +
    ggplot2::scale_y_continuous(limits = c(0, 60), labels = function(x) paste0(x, "%")) +
    ggplot2::labs(x = NULL, y = "Percentage of people with diabetes or in care") +
    effcov_theme() + ggplot2::guides(colour = ggplot2::guide_legend(nrow = 3))
}

# Short region names, as in the text
effcov_region_short <- c(
  "Arica y Parinacota" = "Arica y Parinacota", "Tarapacá" = "Tarapacá", "Antofagasta" = "Antofagasta",
  "Atacama" = "Atacama", "Coquimbo" = "Coquimbo", "Valparaíso" = "Valparaíso",
  "Metropolitana de Santiago" = "Metropolitan Region", "Libertador B. O'Higgins" = "O'Higgins",
  "Maule" = "Maule", "Ñuble" = "Ñuble", "Bíobío" = "Biobío", "La Araucanía" = "La Araucanía",
  "Los Ríos" = "Los Ríos", "Los Lagos" = "Los Lagos", "Aisén del Gral. C. Ibáñez del Campo" = "Aysén",
  "Magallanes y de La Antártica Chilena" = "Magallanes")

effcov_fig_regions <- function(ec) {
  p <- primary_rows(ec); p <- p[p$id_region != "00" & p$year %in% c(2017, 2025), ]
  p$region <- sub("^(Del |De )", "", p$region)
  p$region <- ifelse(p$region %in% names(effcov_region_short), effcov_region_short[p$region], p$region)
  ord <- p$region[p$year == 2025][order(p$effective_coverage[p$year == 2025])]
  p$region <- factor(p$region, levels = ord)
  p$year <- factor(p$year)
  nat <- primary_rows(ec); nat <- nat[nat$id_region == "00" & nat$year == 2025, ]
  # prevalence uncertainty range (ci_high prevalence gives the lower E)
  k <- function(d) paste(d$id_region, d$year)
  lo <- primary_rows(ec, "ci_high"); hi <- primary_rows(ec, "ci_low")
  p$lo <- 100 * lo$effective_coverage[match(k(p), k(lo))]
  p$hi <- 100 * hi$effective_coverage[match(k(p), k(hi))]
  dodge <- ggplot2::position_dodge(width = 0.5)
  ggplot2::ggplot(p, ggplot2::aes(100 * effective_coverage, region)) +
    ggplot2::geom_vline(xintercept = 100 * nat$effective_coverage, colour = effcov_ink[["secondary"]],
                        linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi, colour = year), width = 0, linewidth = 0.5,
                           orientation = "y", position = dodge) +
    ggplot2::geom_point(ggplot2::aes(colour = year), size = 2.2, position = dodge) +
    ggplot2::annotate("text", x = 100 * nat$effective_coverage, y = length(ord) + 0.6,
                      label = sprintf("Chile 2025: %.1f%%", 100 * nat$effective_coverage),
                      hjust = -0.05, size = 3, colour = effcov_ink[["secondary"]]) +
    ggplot2::scale_colour_manual(values = c("2017" = effcov_colours[["blue"]], "2025" = effcov_colours[["orange"]])) +
    ggplot2::scale_x_continuous(labels = function(x) paste0(x, "%")) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = "Public programme contribution to effective coverage", y = NULL) +
    effcov_theme()
}
# Predicted comuna random slopes (shrunken), per year; the n_label comunas
# with the largest |care slope| are named.
effcov_fig_slopes <- function(joint_primary, comuna_names = NULL, n_label = 2, boot_summary = NULL) {
  re <- joint_primary$ranef
  d <- data.frame(id_comuna = rownames(re), care = re[["tc"]] / 10, control = re[["tq"]] / 10)
  # 95% conditional intervals of each comuna's predicted slope deviation
  cv <- attr(glmmTMB::ranef(joint_primary$fit, condVar = TRUE)$cond$id_comuna, "condVar")
  d$care_se <- sqrt(cv[3, 3, ]) / 10; d$control_se <- sqrt(cv[4, 4, ]) / 10
  d$label <- ""
  if (!is.null(comuna_names) && n_label > 0) {
    # label the extremes: the n_label largest care slopes, the lowest care
    # slope and the lowest control slope
    top <- unique(c(order(-d$care)[seq_len(n_label)], which.min(d$care), which.min(d$control)))
    d$label[top] <- comuna_names$comuna[match(d$id_comuna[top], comuna_names$id_comuna)]
  }
  # labels point inwards so they stay inside the panel
  d$hjust <- ifelse(d$care > 0, 1.1, -0.1)
  g <- ggplot2::ggplot(d, ggplot2::aes(care, control)) +
    ggplot2::geom_hline(yintercept = 0, colour = effcov_ink[["secondary"]], linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = effcov_ink[["secondary"]], linewidth = 0.3) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = control - 1.96 * control_se, ymax = control + 1.96 * control_se),
                           width = 0, colour = effcov_colours[["blue"]], alpha = 0.15, linewidth = 0.3) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = care - 1.96 * care_se, xmax = care + 1.96 * care_se),
                           width = 0, orientation = "y", colour = effcov_colours[["blue"]], alpha = 0.15, linewidth = 0.3) +
    ggplot2::geom_point(colour = effcov_colours[["blue"]], size = 1.6, alpha = 0.7) +
    ggplot2::geom_text(data = d[d$label != "", ], ggplot2::aes(label = label, hjust = hjust), vjust = -0.5,
                       size = 3, colour = effcov_ink[["primary"]]) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = "Comuna deviation, slope of log care coverage C (per year)",
                  y = "Comuna deviation, slope of log glycaemic control Q (per year)") +
    effcov_theme()
  if (!is.null(boot_summary)) {
    f <- function(v) { r <- boot_summary[boot_summary$quantity == v, ]; sprintf("%.2f (%.2f to %.2f)", r$estimate, r$lower, r$upper) }
    lab <- paste0("Share of E-slope variance, 95% bootstrap interval\n",
                  "C: ", f("share_care"), "\nQ: ", f("share_control"), "\n2 cov(C, Q): ", f("share_cov"),
                  "\nC-Q slope correlation: ", f("slope_correlation"))
    g <- g + ggplot2::annotate("label", x = -Inf, y = -Inf, label = lab, hjust = 0, vjust = 0, size = 2.6,
                               colour = effcov_ink[["primary"]], fill = "white", linewidth = 0)
  }
  g
}
effcov_write_outputs <- function(ec, change_list, joint_summary, joint_primary, comuna_names = NULL,
                                 boot_summaries = list(), national_ec = NULL, national_boot = NULL,
                                 fig1_style = "two_panel", ens_cascade = NULL, dir = "outputs/effcov_paper") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(dir, c("table1_national_cascade.csv", "table2_change_decomposition.csv",
                        "table3_joint_model_specs.csv", "figure1_national.png",
                        "figure2_regions.png", "figure3_comuna_slopes.png",
                        "table3_footnote_prevalence_scenarios.csv", "tableS1_national_sensitivity.csv",
                        "table1a_national_effective_coverage_2017.csv", "figureS1_national_series.png",
                        "figure1_health_policy.png", "figure2_health_policy.png"))
  utils::write.csv(effcov_table_national(ec, national_boot), f[1], row.names = FALSE)
  utils::write.csv(effcov_table_change(change_list, national_boot), f[2], row.names = FALSE)
  utils::write.csv(effcov_table_joint(joint_summary, boot_summaries), f[3], row.names = FALSE)
  # Figure 1: national effective coverage 2017 and the public programme (same figure as the IDF 2027 abstract)
  if (is.null(national_ec) || is.null(national_boot)) {
    ggplot2::ggsave(f[4], effcov_fig_national(ec), width = 7, height = 4.5, dpi = 300, bg = "white")
  } else {
    sz <- effcov_fig1_size(fig1_style)
    ggplot2::ggsave(f[4], effcov_fig1(ec, national_ec, national_boot, fig1_style, ens_cascade, counts = "full"), width = sz[1], height = sz[2], dpi = 300, bg = "white")
  }
  ggplot2::ggsave(f[5], effcov_fig_regions(ec), width = 6.5, height = 5, dpi = 300, bg = "white")
  ggplot2::ggsave(f[6], effcov_fig_slopes(joint_primary, comuna_names, boot_summary = boot_summaries[["primary"]]), width = 6.5, height = 5, dpi = 300, bg = "white")
  utils::write.csv(effcov_table_joint_scenarios(joint_summary), f[7], row.names = FALSE)
  utils::write.csv(effcov_table_sensitivity(ec), f[8], row.names = FALSE)
  if (!is.null(national_ec)) utils::write.csv(effcov_table_national_ec(national_ec, national_boot), f[9], row.names = FALSE)
  # Figure S1 (Additional file 1): 2014-2025 series, no title in the image
  if (!is.null(national_ec) && !is.null(national_boot)) {
    ggplot2::ggsave(f[10], effcov_fig_two_panel(ec, national_ec, national_boot) + ggplot2::labs(title = NULL, subtitle = NULL),
                    width = 10, height = 5.4, dpi = 300, bg = "white")
    # Figures 1 and 2 of the short version (Health Policy)
    ggplot2::ggsave(f[12], effcov_fig_cascade_steps(ec, national_boot), width = 7.5, height = 4.6, dpi = 300, bg = "white")
    ggplot2::ggsave(f[11], effcov_fig_care_control(ec, national_boot), width = 7.5, height = 3.7, dpi = 300, bg = "white")
  }
  f[c(rep(TRUE, 8), !is.null(national_ec), rep(!is.null(national_ec) && !is.null(national_boot), 3))]
}

# Modelled national effective coverage, 2014-2025: the yearly public
# programme contribution plus the contribution of care outside the programme,
# held at its 2017 survey value (people treated and controlled in the ENS
# 2016-17 minus the 2017 programme count, divided by 2017 need). All intervals
# come from the joint ENS replicate bootstrap (bootstrap_national_ec(), R/13),
# in which need, the public part and the outside part move with the same draw.
effcov_national_series <- function(ec, boot, year_ref = 2017) {
  p <- primary_rows(ec); p <- p[p$id_region == "00", ]; p <- p[order(p$year), ]
  pub <- effcov_boot_bounds(boot, "public_contribution", p$year)
  b <- function(x) boot[boot$quantity == x, ]
  o <- b("outside_programme_points"); o <- o[o$year == year_ref, ]
  n <- b("national_ec_modelled"); n <- n[match(p$year, n$year), ]
  if (any(abs(n$estimate - (p$effective_coverage + o$estimate)) > 1e-10)) stop("Bootstrap point estimates differ from the primary series", call. = FALSE)
  data.frame(year = p$year,
             public = p$effective_coverage,
             public_lower = pub$lower, public_upper = pub$upper,
             outside = o$estimate, outside_lower = o$lower, outside_upper = o$upper,
             national = n$estimate, national_lower = n$lower, national_upper = n$upper)
}

# Figure 1 (manuscript and IDF 2027 abstract): every term of the effective
# coverage formula on one percentage scale, 2014-2025 (Rolando 2026-12-21):
# modelled national effective coverage (joint bootstrap 95% interval), the
# public programme contribution E and care coverage C (prevalence
# uncertainty ranges), glycaemic control among people in care Q (complete
# count, no interval) and the ENS 2016-17 survey estimate of national
# effective coverage (95% CI). Lines are labelled at their right end.
# national_ec: estimate_ens_national_ec(); boot: bootstrap_national_ec().
effcov_fig_idf <- function(ec, national_ec, boot) {
  p <- primary_rows(ec); p <- p[p$id_region == "00", ]; p <- p[order(p$year), ]
  lo <- primary_rows(ec, "ci_high"); lo <- lo[lo$id_region == "00", ]   # higher prevalence, lower coverage
  hi <- primary_rows(ec, "ci_low"); hi <- hi[hi$id_region == "00", ]
  m <- function(x, col) 100 * x[[col]][match(p$year, x$year)]
  ns <- effcov_national_series(ec, boot)
  lev <- c("National effective coverage (modelled)", "Care coverage", "Glycaemic control", "Public contribution")
  long <- data.frame(year = rep(p$year, 4), series = factor(rep(lev, each = nrow(p)), levels = lev),
                     value = c(100 * ns$national, 100 * p$care_coverage, 100 * p$control_in_care, 100 * p$effective_coverage),
                     lo = c(100 * ns$national_lower, m(lo, "care_coverage"), rep(NA, nrow(p)), m(lo, "effective_coverage")),
                     hi = c(100 * ns$national_upper, m(hi, "care_coverage"), rep(NA, nrow(p)), m(hi, "effective_coverage")))
  ink <- effcov_ink[["primary"]]
  cols <- stats::setNames(c(ink, effcov_colours[["blue"]], effcov_colours[["orange"]], effcov_colours[["aqua"]]), lev)
  last <- long[long$year == max(long$year), ]
  last$label <- sprintf("%s %.1f%%", c("National effective coverage (modelled)", "Care coverage", "Glycaemic control",
                                        "Public contribution"), last$value)
  last$definition <- c("% of people with diabetes treated with HbA1c <7%",
                       "% of people with diabetes enrolled in the public programme",
                       "% of enrolled people with HbA1c <7%",
                       "% of people with diabetes enrolled with HbA1c <7%")
  nat <- national_ec[national_ec$group == "All" & national_ec$quantity == "national_ec_treated", ]
  sv <- data.frame(year = 2017.3, value = 100 * nat$estimate, lo = 100 * nat$lower, hi = 100 * nat$upper)
  ggplot2::ggplot(long, ggplot2::aes(year, value, colour = series)) +
    ggplot2::geom_ribbon(data = long[!is.na(long$lo), ], ggplot2::aes(ymin = lo, ymax = hi, fill = series),
                         colour = NA, alpha = 0.13) +
    ggplot2::geom_line(ggplot2::aes(linetype = series), linewidth = 0.9) +
    ggplot2::geom_point(size = 1.5) +
    ggplot2::geom_errorbar(data = sv, ggplot2::aes(x = year, ymin = lo, ymax = hi), inherit.aes = FALSE,
                           width = 0.25, linewidth = 0.7, colour = ink) +
    ggplot2::geom_point(data = sv, ggplot2::aes(year, value), inherit.aes = FALSE, shape = 23, size = 3,
                        fill = "white", colour = ink, stroke = 1) +
    ggplot2::annotate("segment", x = sv$year, xend = sv$year, y = sv$lo - 0.5, yend = 12.5, colour = ink,
                      linewidth = 0.3, linetype = "dotted") +
    ggplot2::annotate("text", x = sv$year, y = 11.5, vjust = 1, size = 3, colour = ink, lineheight = 0.9,
                      label = sprintf("Survey estimate, 2017\n%.1f%% (%.1f to %.1f)", sv$value, sv$lo, sv$hi)) +
    ggplot2::geom_text(data = last, ggplot2::aes(x = year + 0.25, y = value + 1.4, label = label), hjust = 0, size = 3.2,
                       fontface = "bold", show.legend = FALSE) +
    ggplot2::geom_text(data = last, ggplot2::aes(x = year + 0.25, y = value - 1.4, label = definition), hjust = 0,
                       size = 2.8, show.legend = FALSE) +
    ggplot2::annotate("label", x = 2013.8, y = 69, hjust = 0, vjust = 1, size = 3, colour = ink, linewidth = 0,
                      fill = "white", lineheight = 0.95,
                      label = paste("Public contribution = care coverage \u00d7 glycaemic control",
                                    "National effective coverage = public contribution + care outside the programme",
                                    sep = "\n")) +
    ggplot2::scale_colour_manual(values = cols) + ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_linetype_manual(values = stats::setNames(c("22", "solid", "solid", "solid"), lev)) +
    ggplot2::scale_x_continuous(breaks = seq(2014, 2025, 1), expand = ggplot2::expansion(add = c(0.3, 0.3))) +
    ggplot2::scale_y_continuous(limits = c(0, 70), breaks = seq(0, 70, 10), labels = function(x) paste0(x, "%")) +
    ggplot2::coord_cartesian(xlim = c(2014, 2025), clip = "off") +
    ggplot2::labs(title = "Effective coverage of type 2 diabetes care, Chile, national, people aged 15 to 79 years",
                  x = NULL, y = "Share (%)") +
    effcov_theme() +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(8, 250, 5, 5),
                   plot.title = ggplot2::element_text(face = "bold", size = 11),
                   axis.text = ggplot2::element_text(size = 9.5))
}

# Figure 1 alternatives (Rolando 2026-12-21: one denominator, readable by a
# non-expert). Both show the national cascade 2014-2025, ages 15-79.
# effcov_fig_cascade_pct(): % of all people with diabetes who are enrolled
#   in the public programme (care coverage, prevalence range), enrolled with
#   HbA1c < 7% (public contribution, prevalence range) and treated with
#   HbA1c < 7% in any care (modelled national effective coverage, joint
#   bootstrap interval), the ENS 2017 estimate (95% CI); control among the
#   enrolled is written as a ratio, not drawn on the same axis.
# effcov_fig_cascade_n(): the same in millions of people: people with
#   diabetes (need, prevalence range), enrolled and enrolled with HbA1c < 7%
#   (complete counts), treated with HbA1c < 7% (modelled, joint bootstrap),
#   the ENS 2017 count (bootstrap interval).
effcov_cascade_data <- function(ec, boot) {
  p <- primary_rows(ec); p <- p[p$id_region == "00", ]; p <- p[order(p$year), ]
  lo <- primary_rows(ec, "ci_high"); lo <- lo[lo$id_region == "00", ]   # higher prevalence: more need, lower coverage
  hi <- primary_rows(ec, "ci_low"); hi <- hi[hi$id_region == "00", ]
  ns <- effcov_national_series(ec, boot)
  nn <- boot[boot$quantity == "national_treated_controlled_n_modelled", ]
  list(p = p, lo = lo[match(p$year, lo$year), ], hi = hi[match(p$year, hi$year), ], ns = ns,
       nn = if (nrow(nn)) nn[match(p$year, nn$year), ] else NULL)
}

effcov_cascade_plot <- function(long, last, point, ylab, ylim, title, extra = NULL) {
  lev <- levels(long$series)
  cols <- stats::setNames(c(effcov_ink[["secondary"]], effcov_colours[["blue"]], effcov_ink[["primary"]],
                            effcov_colours[["aqua"]])[seq_along(lev)], lev)
  if (length(lev) == 3) cols <- stats::setNames(c(effcov_colours[["blue"]], effcov_ink[["primary"]], effcov_colours[["aqua"]]), lev)
  ink <- effcov_ink[["primary"]]
  g <- ggplot2::ggplot(long, ggplot2::aes(year, value, colour = series)) +
    ggplot2::geom_ribbon(data = long[!is.na(long$lo), ], ggplot2::aes(ymin = lo, ymax = hi, fill = series),
                         colour = NA, alpha = 0.13) +
    ggplot2::geom_line(ggplot2::aes(linetype = series), linewidth = 0.9) +
    ggplot2::geom_point(size = 1.5) +
    ggplot2::geom_errorbar(data = point, ggplot2::aes(x = year, ymin = lo, ymax = hi), inherit.aes = FALSE,
                           width = 0.25, linewidth = 0.7, colour = ink) +
    ggplot2::geom_point(data = point, ggplot2::aes(year, value), inherit.aes = FALSE, shape = 23, size = 3,
                        fill = "white", colour = ink, stroke = 1) +
    ggplot2::annotate("text", x = point$year, y = point$lab_y, vjust = 1, size = 3, colour = ink, lineheight = 0.9,
                      label = point$label) +
    ggplot2::geom_text(data = last, ggplot2::aes(x = year + 0.25, y = value + dy, label = label), hjust = 0,
                       size = 3.2, fontface = "bold", lineheight = 0.9, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = cols) + ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_linetype_manual(values = stats::setNames(ifelse(grepl("any care", lev), "22", "solid"), lev)) +
    ggplot2::scale_x_continuous(breaks = seq(2014, 2025, 1), expand = ggplot2::expansion(add = c(0.3, 0.3))) +
    ggplot2::coord_cartesian(xlim = c(2014, 2025), ylim = ylim, clip = "off") +
    ggplot2::labs(title = title, x = NULL, y = ylab) +
    effcov_theme() +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(8, 215, 5, 5),
                   plot.title = ggplot2::element_text(face = "bold", size = 11),
                   axis.text = ggplot2::element_text(size = 9.5))
  if (!is.null(extra)) g <- g + extra
  g
}

effcov_fig_cascade_pct <- function(ec, national_ec, boot) {
  d <- effcov_cascade_data(ec, boot); p <- d$p; n <- nrow(p)
  lev <- c("Enrolled in the public programme", "Treated with HbA1c <7%, any care (modelled)",
           "Enrolled with HbA1c <7%")
  long <- data.frame(year = rep(p$year, 3), series = factor(rep(lev, each = n), levels = lev),
                     value = 100 * c(p$care_coverage, d$ns$national, p$effective_coverage),
                     lo = 100 * c(d$lo$care_coverage, d$ns$national_lower, d$lo$effective_coverage),
                     hi = 100 * c(d$hi$care_coverage, d$ns$national_upper, d$hi$effective_coverage))
  last <- long[long$year == max(p$year), ]
  last$label <- sprintf("%s\n%.1f%%", sub(", any care", ",\nany care", lev), last$value); last$dy <- 0
  nat <- national_ec[national_ec$group == "All" & national_ec$quantity == "national_ec_treated", ]
  pt <- data.frame(year = 2017.3, value = 100 * nat$estimate, lo = 100 * nat$lower, hi = 100 * nat$upper, lab_y = 11)
  pt$label <- sprintf("Measured in the 2017 survey\n%.1f%% (%.1f to %.1f)", pt$value, pt$lo, pt$hi)
  q1 <- 100 * p$control_in_care[1]; qn <- 100 * p$control_in_care[n]
  extra <- list(
    ggplot2::annotate("segment", x = pt$year, xend = pt$year, y = pt$lo - 0.5, yend = 12, colour = effcov_ink[["primary"]],
                      linewidth = 0.3, linetype = "dotted"),
    ggplot2::annotate("label", x = 2013.8, y = 69, hjust = 0, vjust = 1, size = 3.1, linewidth = 0, fill = "white",
                      lineheight = 0.95, colour = effcov_ink[["primary"]],
                      label = sprintf(paste0("Of those enrolled, %.0f%% had HbA1c <7%% in %d and %.0f%% in %d.\n",
                                             "Shaded bands and the bar: 95%% uncertainty intervals."),
                                      q1, min(p$year), qn, max(p$year))),
    ggplot2::scale_y_continuous(breaks = seq(0, 70, 10), labels = function(x) paste0(x, "%")))
  effcov_cascade_plot(long, last, pt, "% of all people with diabetes", c(0, 70),
                      "Out of all people with diabetes in Chile (national, ages 15 to 79)", extra)
}

effcov_fig_cascade_n <- function(ec, national_ec, boot) {
  d <- effcov_cascade_data(ec, boot); p <- d$p; n <- nrow(p)
  if (is.null(d$nn)) stop("boot lacks national_treated_controlled_n_modelled; rerun national_ec_bootstrap", call. = FALSE)
  lev <- c("People with diabetes", "Enrolled in the public programme", "Treated with HbA1c <7%, any care (modelled)",
           "Enrolled with HbA1c <7%")
  long <- data.frame(year = rep(p$year, 4), series = factor(rep(lev, each = n), levels = lev),
                     value = c(p$need, p$in_care, d$nn$estimate, p$controlled) / 1e6,
                     lo = c(d$hi$need, rep(NA, n), d$nn$lower, rep(NA, n)) / 1e6,
                     hi = c(d$lo$need, rep(NA, n), d$nn$upper, rep(NA, n)) / 1e6)
  last <- long[long$year == max(p$year), ]
  last$label <- sprintf("%s\n%.2f million", sub(", any care", ",\nany care", lev), last$value)
  last$dy <- c(0, 0, 0.1, -0.1)
  tc <- boot[boot$quantity == "national_treated_controlled_n" & boot$year == 2017, ]
  pt <- data.frame(year = 2017.3, value = tc$estimate / 1e6, lo = tc$lower / 1e6, hi = tc$upper / 1e6, lab_y = 0.25)
  pt$label <- sprintf("Measured in the 2017 survey\n%.2f million (%.2f to %.2f)", pt$value, pt$lo, pt$hi)
  extra <- list(
    ggplot2::annotate("segment", x = pt$year, xend = pt$year, y = pt$lo - 0.01, yend = 0.27, colour = effcov_ink[["primary"]],
                      linewidth = 0.3, linetype = "dotted"),
    ggplot2::annotate("label", x = 2013.8, y = 2.75, hjust = 0, vjust = 1, size = 3.1, linewidth = 0, fill = "white",
                      lineheight = 0.95, colour = effcov_ink[["primary"]],
                      label = "Shaded bands and the bar: 95% uncertainty intervals.\nEnrolled counts are complete registers (no interval)."),
    ggplot2::scale_y_continuous(breaks = seq(0, 2.5, 0.5), labels = function(x) format(x, nsmall = 1)))
  effcov_cascade_plot(long, last, pt, "Millions of people", c(0, 2.75),
                      "People with diabetes in Chile and their care (national, ages 15 to 79)", extra)
}

# effcov_fig_combined(): Figure 1 (Rolando 2026-12-21). Left axis, % of all
# people with diabetes: enrolled in the public programme, enrolled with
# HbA1c < 7%, treated with HbA1c < 7% in any care (modelled) and the 2017
# survey estimate, with their intervals. Right axis, millions of people:
# bars for people with diabetes (need, prevalence range as error bars) and,
# inside them, people enrolled (complete count). Bars are grey and the
# right axis is labelled, so they are not read against the % axis.
effcov_fig_combined <- function(ec, national_ec, boot, k = 20) {
  d <- effcov_cascade_data(ec, boot); p <- d$p; n <- nrow(p)
  lev <- c("Enrolled in the public programme", "Treated with HbA1c <7%, any care (modelled)",
           "Enrolled with HbA1c <7%")
  long <- data.frame(year = rep(p$year, 3), series = factor(rep(lev, each = n), levels = lev),
                     value = 100 * c(p$care_coverage, d$ns$national, p$effective_coverage),
                     lo = 100 * c(d$lo$care_coverage, d$ns$national_lower, d$lo$effective_coverage),
                     hi = 100 * c(d$hi$care_coverage, d$ns$national_upper, d$hi$effective_coverage))
  last <- long[long$year == max(p$year), ]
  last$label <- sprintf("%s\n%.1f%%", sub(", any care", ",\nany care", lev), last$value); last$dy <- 0
  nat <- national_ec[national_ec$group == "All" & national_ec$quantity == "national_ec_treated", ]
  pt <- data.frame(year = 2017.3, value = 100 * nat$estimate, lo = 100 * nat$lower, hi = 100 * nat$upper, lab_y = 7)
  pt$label <- sprintf("Measured in the 2017 survey\n%.1f%% (%.1f to %.1f)", pt$value, pt$lo, pt$hi)
  bars <- data.frame(year = p$year, need = k * p$need / 1e6, need_lo = k * d$hi$need / 1e6,
                     need_hi = k * d$lo$need / 1e6, enrolled = k * p$in_care / 1e6)
  grey_need <- "#e3e3e3"; grey_enr <- "#bdbdbd"; ink <- effcov_ink[["primary"]]
  extra <- list(
    ggplot2::annotate("segment", x = pt$year, xend = pt$year, y = pt$lo - 0.5, yend = 8, colour = ink,
                      linewidth = 0.3, linetype = "dotted"),
    ggplot2::scale_y_continuous(breaks = seq(0, 70, 10), labels = function(x) paste0(x, "%"),
                                sec.axis = ggplot2::sec_axis(~ . / k, breaks = seq(0, 3.5, 0.5),
                                                             name = "People, millions (grey bars)")),
    ggplot2::annotate("rect", xmin = 2013.85, xmax = 2014.15, ymin = 65.5, ymax = 68, fill = grey_need),
    ggplot2::annotate("text", x = 2014.3, y = 66.75, hjust = 0, size = 3, colour = ink,
                      label = "People with diabetes, millions (right axis; error bar = 95% range)"),
    ggplot2::annotate("rect", xmin = 2013.85, xmax = 2014.15, ymin = 61.5, ymax = 64, fill = grey_enr),
    ggplot2::annotate("text", x = 2014.3, y = 62.75, hjust = 0, size = 3, colour = ink,
                      label = "Enrolled in the public programme, millions (right axis)"),
    ggplot2::annotate("text", x = 2014.3, y = 58.5, hjust = 0, size = 3, colour = ink,
                      label = "Lines: % of all people with diabetes (left axis); bands = 95% intervals"),
    ggplot2::theme(axis.title.y.right = ggplot2::element_text(colour = effcov_ink[["secondary"]]),
                   axis.text.y.right = ggplot2::element_text(colour = effcov_ink[["secondary"]])))
  g <- effcov_cascade_plot(long, last, pt, "% of all people with diabetes (lines)", c(0, 70),
                           "People with diabetes in Chile and their care (national, ages 15 to 79)", extra)
  # bars first so the lines are drawn over them
  g$layers <- c(list(
    ggplot2::geom_col(data = bars, ggplot2::aes(year, need), inherit.aes = FALSE, fill = grey_need, width = 0.7),
    ggplot2::geom_col(data = bars, ggplot2::aes(year, enrolled), inherit.aes = FALSE, fill = grey_enr, width = 0.35),
    ggplot2::geom_errorbar(data = bars, ggplot2::aes(x = year, ymin = need_lo, ymax = need_hi), inherit.aes = FALSE,
                           width = 0.2, linewidth = 0.35, colour = "#9e9e9e")), g$layers)
  # direct labels inside the panel, left of the right axis
  suppressMessages(g + ggplot2::coord_cartesian(xlim = c(2014, 2029.9), ylim = c(0, 70), clip = "off") +
    ggplot2::theme(plot.margin = ggplot2::margin(8, 8, 5, 5)))
}

# effcov_fig_stacked(): Figure 1 (Rolando 2026-12-21), one axis, no lines.
# One bar per year = people with diabetes aged 15-79 (need, millions; error
# bar = prevalence uncertainty range), split into enrolled with HbA1c < 7%,
# enrolled without HbA1c < 7% (counts from the programme register) and not
# enrolled. Percentages of the bar (with prevalence ranges) are written for
# 2014, 2017 and 2025. The 2017 survey estimate of people treated with HbA1c
# < 7% in any care (bootstrap 95% interval) is marked on the 2017 bar, and
# the modelled national count of people treated with HbA1c < 7% in any care
# (joint bootstrap 95% interval) is a black dash on every bar.
effcov_fig_stacked <- function(ec, national_ec, boot, label_years = c(2014, 2017, 2025)) {
  d <- effcov_cascade_data(ec, boot); p <- d$p; lo <- d$lo; hi <- d$hi
  segs <- c("Not enrolled in the public programme", "Enrolled, HbA1c not below 7%", "Enrolled, HbA1c below 7%")
  cols <- stats::setNames(c("#d9d9d9", "#a1d99b", "#238b45"), segs)
  long <- data.frame(year = rep(p$year, 3), seg = factor(rep(segs, each = nrow(p)), levels = segs),
                     n = c(p$need - p$in_care, p$in_care - p$controlled, p$controlled) / 1e6)
  # shares and their prevalence ranges (higher prevalence -> lower shares)
  sh <- function(x) data.frame(e = x$effective_coverage, m = x$care_coverage - x$effective_coverage, o = 1 - x$care_coverage)
  s0 <- sh(p); sl <- sh(lo); su <- sh(hi)
  lab <- do.call(rbind, lapply(label_years, function(y) {
    i <- which(p$year == y)
    y_e <- p$controlled[i] / 2e6; y_m <- (p$controlled[i] + (p$in_care[i] - p$controlled[i]) / 2) / 1e6
    y_o <- (p$in_care[i] + (p$need[i] - p$in_care[i]) / 2) / 1e6
    f <- function(a, b, c) sprintf("%.0f%%\n(%.0f-%.0f)", 100 * a, 100 * min(b, c), 100 * max(b, c))
    # middle label near the top of its segment, clear of the modelled dash
    y_m <- p$in_care[i] / 1e6 - 0.085
    data.frame(year = y, y = c(y_e, y_m, y_o), colour = c("white", "black", "black"),
               label = c(f(s0$e[i], sl$e[i], su$e[i]), f(s0$m[i], sl$m[i], su$m[i]), f(s0$o[i], sl$o[i], su$o[i])))
  }))
  err <- data.frame(year = p$year, lo = hi$need / 1e6, hi = lo$need / 1e6)
  ink <- effcov_ink[["primary"]]
  i25 <- which(p$year == max(p$year))
  side <- data.frame(y = c((p$in_care[i25] + (p$need[i25] - p$in_care[i25]) / 2), p$controlled[i25] + (p$in_care[i25] - p$controlled[i25]) / 2,
                           p$controlled[i25] / 2) / 1e6,
                     label = c("Not enrolled in the\npublic programme", "Enrolled, HbA1c\nnot below 7%", "Enrolled and\nHbA1c below 7%"),
                     colour = c("#7f7f7f", "#41ab5d", "#238b45"))
  tc <- boot[boot$quantity == "national_treated_controlled_n" & boot$year == 2017, ]
  nat <- national_ec[national_ec$group == "All" & national_ec$quantity == "national_ec_treated", ]
  mod <- data.frame(year = p$year, n = d$nn$estimate / 1e6, lo = d$nn$lower / 1e6, hi = d$nn$upper / 1e6)
  ggplot2::ggplot(long, ggplot2::aes(year, n, fill = seg)) +
    ggplot2::geom_col(width = 0.72, colour = "white", linewidth = 0.3) +
    ggplot2::geom_errorbar(data = err, ggplot2::aes(x = year, ymin = lo, ymax = hi), inherit.aes = FALSE,
                           width = 0.25, linewidth = 0.4, colour = "#7f7f7f") +
    ggplot2::geom_text(data = lab, ggplot2::aes(year, y, label = label), inherit.aes = FALSE, colour = lab$colour,
                       size = 2.6, lineheight = 0.85, fontface = "bold") +
    # modelled national: people treated with HbA1c < 7% in any care (joint bootstrap 95% interval)
    ggplot2::geom_errorbar(data = mod, ggplot2::aes(x = year, ymin = lo, ymax = hi), inherit.aes = FALSE,
                           width = 0, linewidth = 0.5, colour = ink) +
    ggplot2::geom_segment(data = mod, ggplot2::aes(x = year - 0.3, xend = year + 0.3, y = n, yend = n),
                          inherit.aes = FALSE, colour = ink, linewidth = 1.1) +
    # 2017 survey estimate (bootstrap 95% interval)
    ggplot2::annotate("errorbar", x = 2017.48, ymin = tc$lower / 1e6, ymax = tc$upper / 1e6, width = 0.12,
                      colour = ink, linewidth = 0.5) +
    ggplot2::annotate("point", x = 2017.48, y = tc$estimate / 1e6, shape = 23, size = 2.8, fill = "white",
                      colour = ink, stroke = 0.9) +
    # key
    ggplot2::annotate("segment", x = 2013.7, xend = 2014.3, y = 2.47, yend = 2.47, colour = ink, linewidth = 1.1) +
    ggplot2::annotate("text", x = 2014.45, y = 2.47, hjust = 0, size = 3, colour = ink,
                      label = "Treated with HbA1c below 7% in or outside the public programme (modelled; line = 95% interval)") +
    ggplot2::annotate("point", x = 2014, y = 2.35, shape = 23, size = 2.8, fill = "white", colour = ink, stroke = 0.9) +
    ggplot2::annotate("text", x = 2014.45, y = 2.35, hjust = 0, size = 3, colour = ink,
                      label = sprintf("Same, measured in the 2017 survey: %.1f%% of people with diabetes (%.1f to %.1f)",
                                      100 * nat$estimate, 100 * nat$lower, 100 * nat$upper)) +
    ggplot2::geom_text(data = side, ggplot2::aes(x = max(p$year) + 0.5, y = y, label = label), inherit.aes = FALSE,
                       hjust = 0, size = 3, fontface = "bold", lineheight = 0.9, colour = side$colour) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_x_continuous(breaks = p$year, expand = ggplot2::expansion(add = c(0.5, 0.3))) +
    ggplot2::scale_y_continuous(breaks = seq(0, 2.5, 0.5), labels = function(x) format(x, nsmall = 1),
                                expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::coord_cartesian(xlim = c(2013.6, 2027.6), ylim = c(0, 2.6), clip = "off") +
    ggplot2::labs(title = "People with diabetes in Chile, aged 15 to 79, and their care in the public programme",
                  subtitle = "Bar height = people with diabetes (error bar = 95% range). Numbers in the bars = % of all people with diabetes (95% range).",
                  x = NULL, y = "Millions of people") +
    effcov_theme() +
    ggplot2::theme(legend.position = "none", plot.title = ggplot2::element_text(face = "bold", size = 11),
                   plot.subtitle = ggplot2::element_text(size = 9), panel.grid.major.x = ggplot2::element_blank(),
                   axis.text = ggplot2::element_text(size = 9.5))
}

# effcov_fig_two_panel(): Figure 1 (Rolando 2026-12-21). Two panels with
# the same series, 2014-2025, ages 15-79: (A) % of people with diabetes,
# (B) millions of people. Series: national effective coverage (modelled;
# people treated with HbA1c < 7% in any care), public programme
# contribution (people enrolled with HbA1c < 7%; complete count in B), and
# in B all people with diabetes, with joint bootstrap 95% intervals. The gap between the two is shaded as control outside
# the public programme. The 2017 survey estimate is a diamond in both.
effcov_fig_two_panel <- function(ec, national_ec, boot) {
  d <- effcov_cascade_data(ec, boot); p <- d$p; n <- nrow(p)
  if (is.null(d$nn)) stop("boot lacks national_treated_controlled_n_modelled; rerun national_ec_bootstrap", call. = FALSE)
  b_need <- effcov_boot_bounds(boot, "need", p$year)
  pa <- "A  Share of all people with diabetes (%)"; pb <- "B  Number of people (millions)"
  s_nat <- "Treated with HbA1c below 7%, in or outside the public programme (national, modelled)"
  s_pub <- "Enrolled in the public programme with HbA1c below 7%"
  s_dm <- "All people with diabetes"
  lines <- rbind(
    data.frame(panel = pa, series = s_nat, year = p$year, value = 100 * d$ns$national,
               lo = 100 * d$ns$national_lower, hi = 100 * d$ns$national_upper),
    data.frame(panel = pa, series = s_pub, year = p$year, value = 100 * p$effective_coverage,
               lo = 100 * d$ns$public_lower, hi = 100 * d$ns$public_upper),
    data.frame(panel = pb, series = s_nat, year = p$year, value = d$nn$estimate / 1e6,
               lo = d$nn$lower / 1e6, hi = d$nn$upper / 1e6),
    data.frame(panel = pb, series = s_pub, year = p$year, value = p$controlled / 1e6, lo = NA, hi = NA),
    data.frame(panel = pb, series = s_dm, year = p$year, value = p$need / 1e6,
               lo = b_need$lower / 1e6, hi = b_need$upper / 1e6))
  lines$panel <- factor(lines$panel, c(pa, pb)); lines$series <- factor(lines$series, c(s_nat, s_pub, s_dm))
  gap <- merge(lines[lines$series == s_pub, c("panel", "year", "value")],
               lines[lines$series == s_nat, c("panel", "year", "value")], by = c("panel", "year"), suffixes = c("_pub", "_nat"))
  nat <- effcov_boot_bounds(boot, "national_ec_survey_ratio", 2017)
  tc <- boot[boot$quantity == "national_treated_controlled_n" & boot$year == 2017, ]
  ens <- data.frame(panel = factor(c(pa, pb), c(pa, pb)), year = 2017, value = c(100 * nat$estimate, tc$estimate / 1e6),
                    lo = c(100 * nat$lower, tc$lower / 1e6), hi = c(100 * nat$upper, tc$upper / 1e6),
                    what = "Measured in the 2017 national health survey")
  blank <- data.frame(panel = factor(c(pa, pb), c(pa, pb)), year = 2014, value = c(40, 2.4))   # y-axis tops
  cols <- stats::setNames(c(effcov_ink[["primary"]], effcov_colours[["aqua"]], "#9e9e9e"), c(s_nat, s_pub, s_dm))
  ink <- effcov_ink[["primary"]]
  ggplot2::ggplot(lines, ggplot2::aes(year, value)) +
    ggplot2::geom_blank(data = blank) +
    ggplot2::geom_ribbon(data = gap, ggplot2::aes(year, ymin = value_pub, ymax = value_nat,
                                                  fill = "Controlled outside the public programme"),
                         inherit.aes = FALSE, alpha = 0.35) +
    ggplot2::geom_ribbon(data = lines[!is.na(lines$lo), ], ggplot2::aes(ymin = lo, ymax = hi, group = series),
                         fill = "#000000", alpha = 0.07, colour = NA) +
    ggplot2::geom_line(ggplot2::aes(colour = series, linewidth = series)) +
    ggplot2::geom_point(ggplot2::aes(colour = series), size = 1.3) +
    ggplot2::geom_errorbar(data = ens, ggplot2::aes(x = year + 0.3, ymin = lo, ymax = hi), inherit.aes = FALSE,
                           width = 0.2, linewidth = 0.5, colour = ink) +
    ggplot2::geom_point(data = ens, ggplot2::aes(x = year + 0.3, y = value, shape = what), inherit.aes = FALSE,
                        size = 2.8, fill = "white", colour = ink, stroke = 0.9) +
    ggplot2::facet_wrap(~panel, scales = "free_y") +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_linewidth_manual(values = stats::setNames(c(1, 1, 0.5), c(s_nat, s_pub, s_dm)), guide = "none") +
    ggplot2::scale_fill_manual(values = c("Controlled outside the public programme" = "#fdae6b"), name = NULL) +
    ggplot2::scale_shape_manual(values = c("Measured in the 2017 national health survey" = 23), name = NULL) +
    ggplot2::scale_x_continuous(breaks = seq(2014, 2025, 2)) +
    ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, 0.03))) +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1, ncol = 1), fill = ggplot2::guide_legend(order = 2),
                    shape = ggplot2::guide_legend(order = 3)) +
    ggplot2::labs(title = "Effective coverage of diabetes care in Chile and the public programme's part, ages 15 to 79",
                  subtitle = "Shaded bands and error bars: 95% intervals", x = NULL, y = NULL) +
    effcov_theme() +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = ggplot2::unit(0, "pt"),
                   legend.text = ggplot2::element_text(size = 9.5), strip.text = ggplot2::element_text(face = "bold", size = 10, hjust = 0),
                   plot.title = ggplot2::element_text(face = "bold", size = 11), plot.subtitle = ggplot2::element_text(size = 9),
                   axis.text = ggplot2::element_text(size = 9.5))
}

# effcov_fig_need(): need, met need and unmet need, ages 15-79, in millions of
# people, as stacked areas 2014-2025. The top edge is need (all people with
# diabetes) with its 95% uncertainty range (prevalence range, dashed). Met
# need = treated with HbA1c < 7%: enrolled in the public programme (REM
# count) plus outside the programme (modelled national minus public).
# split_unmet = TRUE splits unmet need into enrolled without HbA1c < 7% and
# not enrolled (need minus enrolled minus the outside part). Labels: % of
# need with 95% intervals (joint bootstrap; prevalence range for the public
# layers when the bootstrap lacks a quantity).
effcov_fig_need <- function(ec, national_ec, boot, split_unmet = FALSE, label_years = c(2014, 2017, 2025)) {
  d <- effcov_cascade_data(ec, boot); p <- d$p
  if (is.null(d$nn)) stop("boot lacks national_treated_controlled_n_modelled; rerun national_ec_bootstrap", call. = FALSE)
  M <- 1e6
  pub <- p$controlled; nat_n <- d$nn$estimate; out <- nat_n - pub
  l_pub <- "Met need, public programme:\nenrolled with HbA1c below 7%"
  l_out <- "Met need outside the public\nprogramme: treated with\nHbA1c below 7% (modelled)"
  l_un <- "Unmet need: not treated,\nor treated with HbA1c 7% or more"
  l_enc <- "Unmet need: enrolled in the\nprogramme, HbA1c not below 7%"
  l_nen <- "Unmet need: not enrolled and\nnot controlled outside it"
  if (split_unmet) {
    enc <- p$in_care - pub; nen <- p$need - p$in_care - out
    if (any(nen < 0)) stop("Not-enrolled unmet need is negative in ", paste(p$year[nen < 0], collapse = ", "), call. = FALSE)
    lay <- list(pub, out, enc, nen); labs <- c(l_pub, l_out, l_enc, l_nen)
    fills <- c(effcov_colours[["aqua"]], "#fdae6b", "#9ecae1", "#d9d9d9")
  } else {
    lay <- list(pub, out, p$need - nat_n); labs <- c(l_pub, l_out, l_un)
    fills <- c(effcov_colours[["aqua"]], "#fdae6b", "#d9d9d9")
  }
  if (any(abs(Reduce(`+`, lay) / p$need - 1) > 1e-8)) stop("Layers do not sum to need", call. = FALSE)
  k <- length(lay); top <- Reduce(`+`, lay, accumulate = TRUE); bot <- c(list(0 * pub), top[-k])
  area <- do.call(rbind, lapply(seq_len(k), function(i) data.frame(year = p$year, ymin = bot[[i]] / M, ymax = top[[i]] / M,
                                                                  layer = factor(labs[i], labs))))
  # % of need with 95% intervals, by layer
  bq <- function(q) { b <- boot[boot$quantity == q, ]; if (nrow(b)) b[match(p$year, b$year), ] else NULL }
  share <- function(i) {
    pick <- function(est, lo, hi) data.frame(est = est, lo = lo, hi = hi)
    switch(c("pub", "out", if (split_unmet) c("enc", "nen") else "un")[i],
      pub = { b <- bq("public_contribution"); if (!is.null(b)) pick(b$estimate, b$lower, b$upper) else
                pick(p$effective_coverage, d$lo$effective_coverage, d$hi$effective_coverage) },
      out = { b <- boot[boot$quantity == "outside_programme_points", ]
              pick(rep(b$estimate, nrow(p)), rep(b$lower, nrow(p)), rep(b$upper, nrow(p))) },
      un  = { b <- bq("unmet_points"); if (!is.null(b)) pick(b$estimate, b$lower, b$upper) else
                pick(1 - d$ns$national, 1 - d$ns$national_upper, 1 - d$ns$national_lower) },
      enc = { b <- bq("enrolled_not_controlled_points"); if (!is.null(b)) pick(b$estimate, b$lower, b$upper) else
                pick(p$care_coverage - p$effective_coverage, d$lo$care_coverage - d$lo$effective_coverage,
                     d$hi$care_coverage - d$hi$effective_coverage) },
      nen = { b <- bq("not_enrolled_unmet_points"); if (!is.null(b)) pick(b$estimate, b$lower, b$upper) else
                pick(nen / p$need, NA, NA) })
  }
  fmt <- function(s) ifelse(is.na(s$lo), sprintf("%.1f%%", 100 * s$est),
                            sprintf("%.1f%% (%.1f to %.1f)", 100 * s$est, 100 * s$lo, 100 * s$hi))
  txt <- do.call(rbind, lapply(seq_len(k), function(i) {
    s <- share(i); j <- match(label_years, p$year)
    data.frame(year = label_years, y = (bot[[i]][j] + top[[i]][j]) / 2 / M, label = fmt(s[j, ]))
  }))
  txt$x <- txt$year + ifelse(txt$year == min(p$year), 0.1, ifelse(txt$year == max(p$year), -0.1, 0.25))
  txt$hjust <- ifelse(txt$year == max(p$year), 1, 0)
  side <- data.frame(y = (vapply(bot, `[`, 0, nrow(p)) + vapply(top, `[`, 0, nrow(p))) / 2 / M, label = labs)
  nd <- data.frame(year = p$year, need = p$need / M, lo = d$hi$need / M, hi = d$lo$need / M)
  tc <- boot[boot$quantity == "national_treated_controlled_n" & boot$year == 2017, ]
  ens <- data.frame(year = 2017, value = tc$estimate / M, lo = tc$lower / M, hi = tc$upper / M)
  nat <- national_ec[national_ec$group == "All" & national_ec$quantity == "national_ec_treated", ]
  ink <- effcov_ink[["primary"]]
  ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = area, ggplot2::aes(year, ymin = ymin, ymax = ymax, fill = layer), colour = "white", linewidth = 0.5) +
    ggplot2::geom_line(data = nd, ggplot2::aes(year, lo), linetype = "22", linewidth = 0.4, colour = ink) +
    ggplot2::geom_line(data = nd, ggplot2::aes(year, hi), linetype = "22", linewidth = 0.4, colour = ink) +
    ggplot2::geom_line(data = nd, ggplot2::aes(year, need), linewidth = 0.8, colour = ink) +
    ggplot2::geom_text(data = txt, ggplot2::aes(x, y, label = label, hjust = hjust), size = 2.7, colour = ink) +
    ggplot2::geom_errorbar(data = ens, ggplot2::aes(x = year, ymin = lo, ymax = hi), width = 0.18, linewidth = 0.5, colour = ink) +
    ggplot2::geom_point(data = ens, ggplot2::aes(year, value), shape = 23, size = 2.6, fill = "white", colour = ink, stroke = 0.9) +
    ggplot2::annotate("text", x = max(p$year) + 0.25, y = nd$need[nrow(nd)], hjust = 0, vjust = 0.5, size = 3.1, fontface = "bold",
                      lineheight = 0.9, colour = ink,
                      label = sprintf("Need: all people with\ndiabetes, %.2f million\nin %d (dashed: 95%% range)", nd$need[nrow(nd)], max(p$year))) +
    ggplot2::geom_text(data = side, ggplot2::aes(x = max(p$year) + 0.25, y = y, label = label), hjust = 0, size = 2.9,
                       lineheight = 0.9, colour = ink) +
    ggplot2::scale_fill_manual(values = stats::setNames(fills, labs), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(2014, 2025, 1), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.04)), limits = c(0, NA)) +
    ggplot2::coord_cartesian(xlim = c(min(p$year), max(p$year)), clip = "off") +
    ggplot2::labs(title = "People aged 15 to 79 with diabetes in Chile: need, met need and unmet need",
                  subtitle = sprintf(paste0("Labels: %% of need with 95%% intervals. Diamond: met need measured in the 2017 national ",
                                            "health survey, %.1f%% (%.1f to %.1f)"), 100 * nat$estimate, 100 * nat$lower, 100 * nat$upper),
                  x = NULL, y = "Millions of people") +
    effcov_theme() +
    ggplot2::theme(plot.margin = ggplot2::margin(8, 215, 5, 5), plot.title = ggplot2::element_text(face = "bold", size = 11),
                   plot.subtitle = ggplot2::element_text(size = 9), axis.text = ggplot2::element_text(size = 9.5))
}

# 2017 snapshot figures (ENS 2016-17, ages 15-79). Shared numbers:
# care cascade among all people with diabetes (survey means, 95% CI), the
# public programme contribution (REM count / modelled need, joint bootstrap
# or prevalence range) and the part outside the programme (joint bootstrap).
effcov_snapshot_2017 <- function(ec, national_ec, boot, cascade, year = 2017) {
  cs <- cascade[cascade$group == "All", ]
  g <- function(i) { r <- cs[cs$indicator == i, ]; if (nrow(r) != 1) stop("ENS cascade lacks ", i, call. = FALSE); r }
  nat <- national_ec[national_ec$group == "All" & national_ec$quantity == "national_ec_treated", ]
  b <- function(q) { r <- boot[boot$quantity == q & boot$year == year, ]; if (nrow(r)) r else NULL }
  pub <- b("public_contribution")
  if (is.null(pub)) {
    p <- primary_rows(ec); lo <- primary_rows(ec, "ci_high"); hi <- primary_rows(ec, "ci_low")
    k <- function(x) x[x$id_region == "00" & x$year == year, "effective_coverage"]
    pub <- data.frame(estimate = k(p), lower = k(lo), upper = k(hi))
  }
  out <- b("outside_programme_points")
  list(diagnosed = g("aware"), treated = g("treated_any"), controlled = nat, public = pub, outside = out)
}
effcov_ci <- function(e, l, u) sprintf("%.1f%% (95%% CI %.1f to %.1f)", 100 * e, 100 * l, 100 * u)

# Option 1: care cascade bars, 2017, in people (millions). Counts: need and
# the survey shares times modelled need (joint bootstrap 95% intervals); the
# public programme part is the REM count (complete count, no interval); the
# part outside it is the survey count of treated with HbA1c < 7% minus the
# REM count. Secondary labels: % of people with diabetes (survey, 95% CI).
effcov_fig_cascade_2017 <- function(ec, national_ec, boot, cascade, year = 2017) {
  s <- effcov_snapshot_2017(ec, national_ec, boot, cascade, year)
  b <- function(q) { r <- boot[boot$quantity == q & boot$year == year, ]
    if (nrow(r) != 1) stop("Bootstrap lacks ", q, " for ", year, "; rerun national_ec_bootstrap", call. = FALSE); r }
  p <- primary_rows(ec); p <- p[p$id_region == "00" & p$year == year, ]
  nd <- b("need"); dg <- b("diagnosed_n"); tr <- b("treated_n"); tc <- b("national_treated_controlled_n"); ou <- b("outside_programme_n")
  K <- 1e6
  st <- c("People with diabetes", "Diagnosed\n(told by a health\nprofessional)", "Receiving\ntreatment",
          "Treated with\nHbA1c below 7%\n(effective coverage)")
  bars <- data.frame(x = 1:4, est = c(nd$estimate, dg$estimate, tr$estimate, tc$estimate) / K,
                     lo = c(nd$lower, dg$lower, tr$lower, tc$lower) / K, hi = c(nd$upper, dg$upper, tr$upper, tc$upper) / K,
                     pct = c(NA, s$diagnosed$estimate, s$treated$estimate, s$controlled$estimate),
                     plo = c(NA, s$diagnosed$lower, s$treated$lower, s$controlled$lower),
                     phi = c(NA, s$diagnosed$upper, s$treated$upper, s$controlled$upper))
  bars$label <- sprintf("%s\n(%s to %s)%s", sprintf("%.2f", bars$est), sprintf("%.2f", bars$lo),
                        sprintf("%.2f", bars$hi),
                        ifelse(is.na(bars$pct), "\n100%", sprintf("\n%.1f%% (%.1f to %.1f)", 100 * bars$pct, 100 * bars$plo, 100 * bars$phi)))
  l_pub <- "In the public programme"; l_out <- "Outside the public programme"
  pub_n <- p$controlled / K; out_n <- ou$estimate / K
  if (abs(pub_n + out_n - bars$est[4]) > 1e-6) stop("Public and outside parts do not add to the bar", call. = FALSE)
  seg <- data.frame(x = c(1:3, 4, 4), part = factor(c(rep("all", 3), l_pub, l_out), c(l_out, l_pub, "all")),
                    y = c(bars$est[1:3], pub_n, out_n))
  segl <- data.frame(x = 4, y = c(pub_n / 2, pub_n + out_n / 2),
                     label = c(sprintf("Public programme\n%s\n%.1f%%\n(%.1f to %.1f)", sprintf("%.2f", pub_n),
                                       100 * s$public$estimate, 100 * s$public$lower, 100 * s$public$upper),
                               sprintf("Outside\n%s (%s to %s)\n%.1f%% (%.1f to %.1f)", sprintf("%.2f", out_n),
                                       sprintf("%.2f", ou$lower / K), sprintf("%.2f", ou$upper / K),
                                       100 * s$outside$estimate, 100 * s$outside$lower, 100 * s$outside$upper)))
  fills <- c(all = "#9e9e9e", stats::setNames(c("#1a9850", "#a6d96a"), c(l_pub, l_out)))
  ink <- effcov_ink[["primary"]]
  ggplot2::ggplot() +
    ggplot2::geom_col(data = seg, ggplot2::aes(x, y, fill = part), width = 0.62, colour = "white", linewidth = 0.4) +
    ggplot2::geom_errorbar(data = bars, ggplot2::aes(x + ifelse(x == 4, 0.38, 0), ymin = lo, ymax = hi),
                           width = 0.1, linewidth = 0.5, colour = ink) +
    ggplot2::geom_text(data = bars, ggplot2::aes(x, hi + 0.025, label = label), vjust = 0, size = 3.1, lineheight = 0.9, colour = ink) +
    ggplot2::geom_text(data = segl, ggplot2::aes(x, y, label = label), size = 2.5, lineheight = 0.88, colour = c("white", ink)) +
    ggplot2::scale_fill_manual(values = fills, guide = "none") +
    ggplot2::scale_x_continuous(breaks = 1:4, labels = st, expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_continuous(limits = c(0, max(bars$hi) * 1.22), labels = function(x) format(x, big.mark = ",", trim = TRUE),
                                expand = c(0, 0)) +
    ggplot2::labs(title = sprintf("People with diabetes aged 15 to 79 in Chile, %d: care cascade", year),
                  subtitle = paste0("Millions of people, with 95% intervals; below each count, % of people with diabetes.\n",
                                    "National health survey 2016-17 and population estimates; the public programme count is a complete record (no interval)."),
                  x = NULL, y = "People with diabetes aged 15 to 79 (millions)") +
    effcov_theme() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), plot.title = ggplot2::element_text(face = "bold", size = 11),
                   plot.subtitle = ggplot2::element_text(size = 8.5), axis.text.x = ggplot2::element_text(size = 9.5, colour = ink))
}

# Projected care cascade for a recent year (default 2025), in millions.
# People with diabetes = modelled need (prevalence held after 2017).
# Diagnosed and treated = 2016-17 survey proportions x need (projected; joint
# bootstrap). Enrolled = REM count. Treated with HbA1c < 7% = modelled
# national (REM public count + the outside part held at its 2017 share of
# need; joint bootstrap), split into public programme (REM) and outside.
# Projected or modelled bars have a dashed outline. Secondary labels: % of
# need with 95% intervals.
# steps = "full": people with diabetes, diagnosed, treated, enrolled, treated
# with HbA1c < 7%; steps = "short": people with diabetes, enrolled, treated
# with HbA1c < 7% (public / outside), with glycaemic control among enrolled;
# steps = "nested": people with diabetes, diagnosed, treated, treated with
# HbA1c < 7% (public / outside); enrolment left out (not a cascade step).
# counts = "millions" (IDF 2027 abstract) or "full": complete numbers of
# people, for the manuscript (Rolando 2026-12-26).
effcov_fig_cascade_year <- function(ec, national_ec, boot, cascade, year = 2025, steps = "full", counts = "millions") {
  full <- identical(counts, "full")
  p <- primary_rows(ec); p <- p[p$id_region == "00" & p$year == year, ]
  lo <- primary_rows(ec, "ci_high"); lo <- lo[lo$id_region == "00" & lo$year == year, ]
  hi <- primary_rows(ec, "ci_low"); hi <- hi[hi$id_region == "00" & hi$year == year, ]
  b <- function(q) { r <- boot[boot$quantity == q & boot$year == year, ]
    if (nrow(r) != 1) stop("Bootstrap lacks ", q, " for ", year, "; rerun national_ec_bootstrap", call. = FALSE); r }
  bo <- function(q) { r <- boot[boot$quantity == q & boot$year == year, ]; if (nrow(r) == 1) r else NULL }
  cs <- cascade[cascade$group == "All", ]; cg <- function(i) cs[cs$indicator == i, ]
  M <- 1e6
  nd <- bo("need"); if (is.null(nd)) nd <- data.frame(estimate = p$need, lower = hi$need, upper = lo$need)
  dg <- b("diagnosed_n_projected"); tr <- b("treated_n_projected")
  tc <- b("national_treated_controlled_n_modelled"); ou <- b("outside_programme_n_modelled")
  nat <- b("national_ec_modelled"); op <- boot[boot$quantity == "outside_programme_points", ]
  pubp <- bo("public_contribution"); if (is.null(pubp))
    pubp <- data.frame(estimate = p$effective_coverage, lower = lo$effective_coverage, upper = hi$effective_coverage)
  if (abs((p$controlled + ou$estimate) - tc$estimate) > 1e-6 * tc$estimate) stop("Public and outside parts do not add to the bar", call. = FALSE)
  f2 <- function(x) if (full) format(round(x), big.mark = ",", trim = TRUE) else sprintf("%.2f", x / M)
  pc <- function(e, l, u) sprintf("%.1f%% (%.1f\u2013%.1f)", 100 * e, 100 * l, 100 * u)
  st <- c("People with\ndiabetes\n(projected)", "Diagnosed\n(projected, 2017\nproportions)", "Receiving\ntreatment\n(projected, 2017\nproportions)",
          "Enrolled in\nthe public\nprogramme", "Treated with\nHbA1c below 7%\n(projected)")
  bars <- data.frame(x = 1:5, est = c(nd$estimate, dg$estimate, tr$estimate, p$in_care, tc$estimate) / M,
                     lo = c(nd$lower, dg$lower, tr$lower, NA, tc$lower) / M, hi = c(nd$upper, dg$upper, tr$upper, NA, tc$upper) / M,
                     modelled = c(TRUE, TRUE, TRUE, FALSE, TRUE))
  bars$label <- c(sprintf("%s\n(%s\u2013%s)\n100%%", f2(nd$estimate), f2(nd$lower), f2(nd$upper)),
                  sprintf("%s\n(%s\u2013%s)\n%s", f2(dg$estimate), f2(dg$lower), f2(dg$upper),
                          pc(cg("aware")$estimate, cg("aware")$lower, cg("aware")$upper)),
                  sprintf("%s\n(%s\u2013%s)\n%s", f2(tr$estimate), f2(tr$lower), f2(tr$upper),
                          pc(cg("treated_any")$estimate, cg("treated_any")$lower, cg("treated_any")$upper)),
                  sprintf("%s\n(complete count)\n%s", f2(p$in_care), pc(p$care_coverage, lo$care_coverage, hi$care_coverage)),
                  sprintf("%s\n(%s\u2013%s)\n%s", f2(tc$estimate), f2(tc$lower), f2(tc$upper), pc(nat$estimate, nat$lower, nat$upper)))
  l_pub <- "In the public programme"; l_out <- "Outside the public programme"
  seg <- data.frame(x = c(1:4, 5, 5), part = factor(c("grey", "grey", "grey", "enrolled", l_pub, l_out),
                                                     c(l_out, l_pub, "enrolled", "grey")),
                    y = c(bars$est[1:4], p$controlled / M, ou$estimate / M))
  segl <- data.frame(x = 5, y = c(p$controlled / M / 2, (p$controlled + ou$estimate / 2) / M),
                     label = c(sprintf("Public programme:\n%s (registry count,\nno sampling error)\n%.1f%% (%.1f\u2013%.1f)", f2(p$controlled),
                                       100 * pubp$estimate, 100 * pubp$lower, 100 * pubp$upper),
                               sprintf("Outside the programme:\n%s (%s\u2013%s)\n%.1f%% (%.1f\u2013%.1f)", f2(ou$estimate), f2(ou$lower), f2(ou$upper),
                                       100 * op$estimate, 100 * op$lower, 100 * op$upper)))
  fills <- c(grey = "#9e9e9e", enrolled = "#6baed6", stats::setNames(c("#1a9850", "#a6d96a"), c(l_pub, l_out)))
  ink <- effcov_ink[["primary"]]
  ctrl <- NULL; arr <- NULL; big <- NULL
  cap <- paste0("Projected: prevalence, diagnosis and treatment proportions from the 2016-17 national health survey ",
                "applied to ", year, " population;\ncontrol outside the public programme held at its 2017 share of ",
                "people with diabetes. Diagnosis and treatment were not measured after 2017.")
  ctrl_lab <- sprintf("Glycaemic\ncontrol:\n%.1f%% of\nenrolled have\nHbA1c below 7%%\n(complete\ncount)", 100 * p$control_in_care)
  ctrl <- data.frame(x = 4, y = p$in_care / M * 0.5, label = ctrl_lab)
  st[4] <- "Enrolled in\nthe public\nprogramme\n(records)"
  cap <- paste0(cap, "\nEnrolment comes from programme records and is not a subset of the survey-based treated bar.")
  if (identical(steps, "nested")) {
    keep <- c(1, 2, 3, 5); remap <- stats::setNames(seq_along(keep), keep)
    bars <- bars[keep, ]; bars$x <- seq_along(keep); st <- st[keep]
    seg <- seg[seg$x %in% keep, ]; seg$x <- unname(remap[as.character(seg$x)])
    segl$x <- length(keep)
    ctrl <- NULL
    stp <- list(boot[boot$quantity == "step_diagnosed_of_need", ][1, ], boot[boot$quantity == "step_treated_of_diagnosed", ][1, ],
                bo("step_controlled_of_treated"))
    if (any(vapply(stp, function(r) is.null(r) || nrow(r) != 1 || is.na(r$estimate), logical(1))))
      stop("Bootstrap lacks cascade step proportions; rerun national_ec_bootstrap", call. = FALSE)
    top <- pmax(bars$est, bars$hi, na.rm = TRUE) + 0.05
    arr <- data.frame(x = 1:3 + 0.05, xend = 2:4 - 0.08, y = top[1:3], yend = top[2:4],
                      lx = 1:3 + 0.45, ly = top[1:3] + 0.10,
                      label = vapply(stp, function(r) sprintf("%.0f%%", 100 * r$estimate), ""))
    # counts inside the tall bars (below the interval), last bar's count to its right
    # single source: the joint bootstrap (Rolando 2026-12-21)
    sdx <- bo("step_diagnosed_of_need"); if (is.null(sdx)) sdx <- boot[boot$quantity == "step_diagnosed_of_need", ][1, ]
    stx <- bo("treated_of_need"); if (is.null(stx)) stx <- boot[boot$quantity == "treated_of_need", ][1, ]
    if (nrow(stx) != 1 || is.na(stx$estimate)) stop("Bootstrap lacks treated_of_need; rerun national_ec_bootstrap", call. = FALSE)
    bars$label[2] <- sprintf("%s\n%.1f%%", f2(dg$estimate), 100 * sdx$estimate)
    bars$label[3] <- sprintf("%s\n%.1f%%", f2(tr$estimate), 100 * stx$estimate)
    # first bar: crude prevalence among all people aged 15 to 79 (Rolando 2026-12-21)
    bars$label[1] <- sprintf("%s\n%.1f%%\nprevalence", f2(nd$estimate), 100 * nd$estimate / p$population)
    bars$lx <- bars$x; bars$ly <- bars$lo - 0.05; bars$vj <- 1; bars$hj <- 0.5; bars$lcol <- "white"
    bars[4, c("lx", "ly", "vj", "hj", "lcol")] <- list(4.46, bars$est[4] + 0.10, 0, 0, ink)
    bars$label[4] <- f2(tc$estimate)
    # main result, large
    # the two results in the title, highlighted (Rolando 2026-12-21): national effective
    # coverage (black) and the public programme's contribution (dark green, as its bar part)
    psh <- bo("public_share_modelled")
    if (is.null(psh)) stop("Bootstrap lacks public_share_modelled; rerun national_ec_bootstrap", call. = FALSE)
    e4 <- bars$est[4]; pc4 <- p$controlled / M
    big <- data.frame(x = 4.46, sz = c(3.6, 8, 3.8, 3.6, 8, 3.3),
                      y = c(2.26, 2.00, 1.96, 1.51, 1.26, 1.22),
                      vj = c(0, 0, 1, 0, 0, 1),
                      col = c(ink, ink, ink, "#1a9850", "#1a9850", "#1a9850"),
                      label = c("Effective coverage", sprintf("%.1f%%", 100 * nat$estimate),
                                sprintf("(%.1f\u2013%.1f)", 100 * nat$lower, 100 * nat$upper),
                                "Public programme", sprintf("%.1f%%", 100 * pubp$estimate),
                                sprintf("(%.1f\u2013%.1f)\n%.0f%% (%.0f\u2013%.0f) of total",
                                        100 * pubp$lower, 100 * pubp$upper,
                                        100 * psh$estimate, 100 * psh$lower, 100 * psh$upper)))
    segl <- segl[2, ]  # outside label only; the public part is labelled in big type
    segl$label <- sprintf("Outside\nprogramme\n%s", f2(ou$estimate))
    # the public part is a count: label it inside its segment
    if (full) ctrl <- data.frame(x = length(keep), y = pc4 / 2, label = f2(p$controlled), col = "white")
    st <- c("With\ndiabetes", "Diagnosed", "Treated", "Treated,\nHbA1c <7%")
    cap <- "% of people with diabetes below counts; arrows: % reaching next bar. HbA1c <7%: proxy."
  }
  if (identical(steps, "short")) {
    keep <- c(1, 4, 5); remap <- stats::setNames(seq_along(keep), keep)
    bars <- bars[keep, ]; bars$x <- seq_along(keep); st <- st[keep]
    st[1] <- "People with\ndiabetes\n(projected)"
    seg <- seg[seg$x %in% keep, ]; seg$x <- unname(remap[as.character(seg$x)])
    segl$x <- length(keep)
    ctrl$x <- 2
    cap <- paste0("Projected: prevalence from the 2016-17 national health survey applied to ", year,
                  " population; control outside the public programme held at its 2017 share of people with diabetes.")
  }
  ggplot2::ggplot() +
    ggplot2::geom_col(data = seg, ggplot2::aes(x, y, fill = part), width = 0.72, colour = "white", linewidth = 0.4) +
    ggplot2::geom_col(data = bars[bars$modelled, ], ggplot2::aes(x, est), width = 0.72, fill = NA, colour = ink,
                      linetype = "22", linewidth = 0.5) +
    ggplot2::geom_errorbar(data = bars[!is.na(bars$lo), ], ggplot2::aes(x, ymin = lo, ymax = hi),
                           width = 0.12, linewidth = 0.5, colour = ink) +
    (if (is.null(bars$lx)) ggplot2::geom_text(data = bars, ggplot2::aes(x, pmax(est, hi, na.rm = TRUE) + 0.04, label = label), vjust = 0, size = 2.9,
                       lineheight = 0.9, colour = ink)
     else ggplot2::geom_text(data = bars, ggplot2::aes(lx, ly, label = label, vjust = vj, hjust = hj, colour = I(lcol)), size = if (full) 2.5 else 2.9,
                             lineheight = 0.9, fontface = "bold")) +
    ggplot2::geom_segment(data = segl, ggplot2::aes(x = x + 0.33, xend = x + 0.43, y = y, yend = y), colour = ink, linewidth = 0.3) +
    ggplot2::geom_text(data = segl, ggplot2::aes(x + 0.46, y, label = label), hjust = 0, size = 2.7, lineheight = 0.88, colour = ink) +
    (if (!is.null(arr)) list(
      ggplot2::geom_curve(data = arr, ggplot2::aes(x = x, xend = xend, y = y, yend = yend), colour = ink, linewidth = 0.6,
                          curvature = -0.45, angle = 90, ncp = 10,
                          arrow = grid::arrow(length = grid::unit(0.18, "cm"), type = "closed")),
      ggplot2::geom_text(data = arr, ggplot2::aes(x = lx, y = ly, label = label), size = 3, colour = ink, vjust = 0, hjust = 0,
                         fontface = "bold"))) +
    (if (!is.null(big)) ggplot2::geom_text(data = big, ggplot2::aes(x, y, label = label, size = I(sz), vjust = vj, colour = I(col)), hjust = 0,
                                            lineheight = 0.9, fontface = "bold")) +
    (if (!is.null(ctrl)) ggplot2::geom_text(data = ctrl, ggplot2::aes(x, y, label = label), size = 2.9, lineheight = 0.9,
                                             fontface = "bold", colour = if (is.null(ctrl$col)) ink else ctrl$col)) +
    ggplot2::scale_fill_manual(values = fills, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_along(st), labels = st, expand = ggplot2::expansion(add = c(0.5, 1.6))) +
    ggplot2::scale_y_continuous(limits = c(0, max(bars$hi, na.rm = TRUE) * 1.25),
                                labels = function(x) if (full) format(x * M, big.mark = ",", trim = TRUE, scientific = FALSE) else sprintf("%.1f", x),
                                expand = c(0, 0)) +
    ggplot2::labs(title = if (identical(steps, "nested")) sprintf("Diabetes care cascade, Chile, %d", year) else sprintf("Diabetes care cascade, Chile, ages 15 to 79, %d", year),
                  subtitle = if (identical(steps, "nested")) paste0(if (full) "Number of people" else "Millions", ", ages 15\u201379. Dashed: projected or modelled.\nError bars, parentheses: 95% ", if (full) "intervals." else "uncertainty ranges.") else paste0(if (FALSE) ""
                                    else "Millions of people, with 95% intervals; below each count, % of people with diabetes. ",
                                    if (identical(steps, "nested")) "Dashed: projected. " else "Dashed outline: projected.\n",
                                    if (identical(steps, "nested")) "Public programme: registry count."
                                    else "Programme counts (enrolled; public programme with HbA1c below 7%) are complete records."),
                  caption = cap, x = NULL, y = if (identical(steps, "nested")) NULL else "People with diabetes aged 15 to 79 (millions)") +
    effcov_theme() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), plot.title = ggplot2::element_text(face = "bold", size = 11),
                   plot.subtitle = ggplot2::element_text(size = 8.5), plot.caption = ggplot2::element_text(size = 8, hjust = 0),
                   axis.text.x = ggplot2::element_text(size = 9, colour = ink))
}

# Trend panel 2014-2025, % of people with diabetes: care coverage
# (enrolled / need, prevalence range), public programme contribution
# (enrolled with HbA1c < 7% / need, prevalence range) and modelled national
# effective coverage (joint bootstrap), with the 2017 survey estimate.
# Colours match the projected cascade (blue enrolled, dark green public,
# light green outside the programme).
effcov_fig_trend_pct <- function(ec, national_ec, boot) {
  d <- effcov_cascade_data(ec, boot); p <- d$p
  s_c <- "Enrolled in the public programme"
  s_n <- "Treated with HbA1c below 7%, in or\noutside the public programme (projected)"
  s_p <- "Enrolled with HbA1c below 7%\n(public programme)"
  lines <- rbind(
    data.frame(series = s_c, year = p$year, value = 100 * p$care_coverage, lo = 100 * d$lo$care_coverage, hi = 100 * d$hi$care_coverage),
    data.frame(series = s_n, year = p$year, value = 100 * d$ns$national, lo = 100 * d$ns$national_lower, hi = 100 * d$ns$national_upper),
    data.frame(series = s_p, year = p$year, value = 100 * p$effective_coverage, lo = 100 * d$lo$effective_coverage,
               hi = 100 * d$hi$effective_coverage))
  lines$series <- factor(lines$series, c(s_c, s_n, s_p))
  cols <- stats::setNames(c("#3182bd", "#66bd63", "#1a9850"), c(s_c, s_n, s_p))
  gap <- data.frame(year = p$year, ymin = 100 * p$effective_coverage, ymax = 100 * d$ns$national)
  nat <- national_ec[national_ec$group == "All" & national_ec$quantity == "national_ec_treated", ]
  ens <- data.frame(year = 2017, value = 100 * nat$estimate, lo = 100 * nat$lower, hi = 100 * nat$upper)
  last <- lines[lines$year == max(p$year), ]
  last$label <- sprintf("%s\n%.1f%% (%.1f to %.1f)", last$series, last$value, last$lo, last$hi)
  last$dy <- c(0, 2.5, -2.5)
  ink <- effcov_ink[["primary"]]
  ggplot2::ggplot(lines, ggplot2::aes(year, value)) +
    ggplot2::geom_ribbon(data = gap, ggplot2::aes(year, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "#a6d96a", alpha = 0.45) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi, fill = series), alpha = 0.15) +
    ggplot2::geom_line(ggplot2::aes(colour = series), linewidth = 1) +
    ggplot2::geom_point(ggplot2::aes(colour = series), size = 1.3) +
    ggplot2::geom_errorbar(data = ens, ggplot2::aes(x = year, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0.25, linewidth = 0.5, colour = ink) +
    ggplot2::geom_point(data = ens, ggplot2::aes(year, value), inherit.aes = FALSE, shape = 23, size = 2.8, fill = "white", colour = ink, stroke = 0.9) +
    ggplot2::annotate("text", x = 2017.25, y = ens$hi + 1, hjust = 0, vjust = 0, size = 2.7, colour = ink, lineheight = 0.9,
                      label = sprintf("Measured in the 2016-17\nnational health survey:\n%.1f%% (%.1f to %.1f)", ens$value, ens$lo, ens$hi)) +
    ggplot2::geom_text(data = last, ggplot2::aes(x = year + 0.3, y = value + dy, label = label, colour = series), hjust = 0, size = 2.7,
                       lineheight = 0.9, fontface = "bold") +
    ggplot2::scale_colour_manual(values = cols, guide = "none") + ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(2014, 2025, 2)) +
    ggplot2::scale_y_continuous(limits = c(0, 62), breaks = seq(0, 60, 10), labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
    ggplot2::coord_cartesian(xlim = c(2014, 2025), clip = "off") +
    ggplot2::labs(title = "Share of people with diabetes aged 15 to 79, 2014 to 2025",
                  subtitle = "Shaded: 95% uncertainty ranges; light green: treated with HbA1c below 7% outside the public programme",
                  x = NULL, y = "% of people with diabetes") +
    effcov_theme() +
    ggplot2::theme(plot.margin = ggplot2::margin(5, 175, 5, 5), plot.title = ggplot2::element_text(face = "bold", size = 11),
                   plot.subtitle = ggplot2::element_text(size = 8.5))
}

# Figure 1, two panels: (A) projected care cascade in millions for one year,
# (B) the 2014-2025 trend in % of people with diabetes
effcov_fig_cascade_trend <- function(ec, national_ec, boot, cascade, year = 2025) {
  a <- effcov_fig_cascade_year(ec, national_ec, boot, cascade, year, steps = "nested") +
    ggplot2::labs(title = sprintf("Projected care cascade, %d", year), caption = NULL,
                  subtitle = "Millions of people with 95% intervals; below each count, %\nof people with diabetes. Dashed outline: projected.")
  b <- effcov_fig_trend_pct(ec, national_ec, boot)
  patchwork::wrap_plots(a, b, widths = c(1.3, 1)) +
    patchwork::plot_annotation(
      tag_levels = "A",
      title = "Diabetes care in Chile, people aged 15 to 79",
      caption = paste0("Projected: prevalence, diagnosis and treatment proportions from the 2016-17 national health survey applied to each year's population; ",
                       "control outside the public programme held at its 2017 share of people with diabetes,\n",
                       "so the projected national line moves only with the public programme. Public programme counts are complete records."),
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13),
                             plot.caption = ggplot2::element_text(size = 8, hjust = 0)))
}

# Option 2: icon array of 100 people, 2017 (rounded to whole people; the
# three groups add to 100)
effcov_fig_icons_2017 <- function(ec, national_ec, boot, cascade = NULL) {
  s <- effcov_snapshot_2017(ec, national_ec, boot, if (is.null(cascade)) data.frame(group = "All",
         indicator = c("aware", "treated_any"), estimate = NA, lower = NA, upper = NA) else cascade)
  n_pub <- round(100 * s$public$estimate); n_out <- round(100 * s$outside$estimate); n_un <- 100 - n_pub - n_out
  l_pub <- sprintf("%d controlled in the\npublic programme", n_pub)
  l_out <- sprintf("%d controlled outside\nthe public programme", n_out)
  l_un <- sprintf("%d not controlled\n(no treatment, or HbA1c 7%%\nor more, or not measured)", n_un)
  grp <- factor(rep(c(l_pub, l_out, l_un), c(n_pub, n_out, n_un)), c(l_pub, l_out, l_un))
  i <- 0:99; d <- data.frame(x = i %% 10, y = 9 - i %/% 10, g = grp)
  cols <- stats::setNames(c("#1a9850", "#a6d96a", "#cfcfcf"), levels(grp))
  key <- data.frame(y = c(8.5, 6.2, 3.6), g = factor(levels(grp), levels(grp)))
  ink <- effcov_ink[["primary"]]
  ggplot2::ggplot(d) +
    ggplot2::geom_rect(ggplot2::aes(xmin = x - 0.26, xmax = x + 0.26, ymin = y - 0.42, ymax = y + 0.06, fill = g), colour = NA) +
    ggplot2::geom_point(ggplot2::aes(x, y + 0.24, colour = g), size = 3.6) +
    ggplot2::geom_point(data = key, ggplot2::aes(10.2, y, colour = g), size = 5, shape = 15) +
    ggplot2::geom_text(data = key, ggplot2::aes(10.55, y, label = g), hjust = 0, size = 3.6, lineheight = 0.9, colour = ink) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") + ggplot2::scale_colour_manual(values = cols, guide = "none") +
    ggplot2::coord_fixed(xlim = c(-0.5, 14.5), ylim = c(-0.6, 9.5), clip = "off") +
    ggplot2::labs(title = "Of every 100 people with diabetes aged 15 to 79 in Chile, 2017",
                  subtitle = paste0("Controlled = treated with HbA1c below 7%. National health survey 2016-17: ",
                                    effcov_ci(s$controlled$estimate, s$controlled$lower, s$controlled$upper),
                                    ".\nPublic programme ", effcov_ci(s$public$estimate, s$public$lower, s$public$upper),
                                    "; outside it ", effcov_ci(s$outside$estimate, s$outside$lower, s$outside$upper),
                                    ". Icons are rounded to whole people."),
                  x = NULL, y = NULL) +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11), plot.subtitle = ggplot2::element_text(size = 8.5),
                   plot.margin = ggplot2::margin(8, 8, 8, 8))
}

# Figure 2 of the short version (Health Policy): projected 2025 cascade in
# numbers of people, with the percentage reaching each step and its interval
# between the bars, and the last bar split into the public programme and care
# outside it. All values come from the joint bootstrap and the programme count.
effcov_fig_cascade_steps <- function(ec, boot, year = 2025, year_survey = 2017) {
  b <- function(q, y = year) {
    r <- boot[boot$quantity == q & boot$year == y, ]
    if (nrow(r) != 1) stop("Bootstrap lacks ", q, " for ", y, "; rerun national_ec_bootstrap", call. = FALSE)
    r
  }
  p <- primary_rows(ec); public <- p$controlled[p$id_region == "00" & p$year == year]
  outside <- b("outside_programme_n_modelled")$estimate
  n <- rbind(b("need"), b("diagnosed_n_projected"), b("treated_n_projected"), b("national_treated_controlled_n_modelled"))
  if (length(public) != 1 || abs(public + outside - n$estimate[4]) > 1e-6 * n$estimate[4]) stop("Public and outside parts do not add to the bar", call. = FALSE)
  num <- function(x) format(round(x), big.mark = ",", trim = TRUE)
  pct <- function(r, sep = " ") sprintf("%.1f%%%s(%.1f\u2013%.1f)", 100 * r$estimate, sep, 100 * r$lower, 100 * r$upper)
  ink <- effcov_ink[["primary"]]; green <- "#1a7a43"
  bars <- data.frame(x = 1:4, y = n$estimate, lo = n$lower, hi = n$upper)
  seg <- data.frame(x = c(1:3, 4, 4), y = c(n$estimate[1:3], public, outside),
                    part = factor(c("all", "all", "all", "public", "outside"), c("all", "outside", "public")))
  steps <- list(b("step_diagnosed_of_need", year_survey), b("step_treated_of_diagnosed", year_survey), b("step_controlled_of_treated"))
  st <- data.frame(x = 1:3 + 0.5, y = n$estimate[2:4], label = vapply(steps, pct, "", sep = "\n"))
  ggplot2::ggplot() +
    ggplot2::geom_col(data = seg, ggplot2::aes(x, y, fill = part), width = 0.55) +
    ggplot2::geom_errorbar(data = bars, ggplot2::aes(x, ymin = lo, ymax = hi), width = 0.1, linewidth = 0.45, colour = ink) +
    ggplot2::geom_segment(data = st, ggplot2::aes(x = x - 0.225, xend = x + 0.225, y = y, yend = y), linetype = "22", colour = "grey45", linewidth = 0.4) +
    ggplot2::geom_text(data = st, ggplot2::aes(x, y + 25000, label = label), vjust = 0, size = 2.5, lineheight = 0.95, colour = ink) +
    ggplot2::geom_text(data = bars, ggplot2::aes(x, hi + 35000, label = num(y)), vjust = 0, size = 3.1, fontface = "bold", colour = ink) +
    ggplot2::annotate("text", x = 4.36, y = c(public + outside / 2, public / 2), hjust = 0, size = 2.8, lineheight = 1,
                      colour = c(ink, green), fontface = c("plain", "bold"),
                      label = c(sprintf("Outside the programme\n%s people\n%s", num(outside), pct(b("outside_programme_points", year_survey))),
                                sprintf("Public programme\n%s people\n%s", num(public), pct(b("public_contribution"))))) +
    ggplot2::annotate("text", x = 4.36, y = 1350000, hjust = 0, vjust = 1, size = 3.3, lineheight = 1, fontface = "bold", colour = ink,
                      label = paste0("Effective coverage\n", pct(b("national_ec_modelled")))) +
    ggplot2::scale_fill_manual(values = c(all = "#b3b3b3", public = green, outside = "#a6d96a"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = 1:4, labels = c("With\ndiabetes", "Diagnosed", "Treated", "Treated, HbA1c\nbelow 7.0%"),
                                limits = c(0.6, 5.55), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(labels = num, limits = c(0, 1.1 * max(bars$hi)), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = "People aged 15 to 79 years") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                   axis.text = ggplot2::element_text(colour = ink))
}

# Figure 1 of the short version (Health Policy): (A) people in care in the
# programme each year; (B) the two shares behind the programme contribution on
# one % axis: people with diabetes who are in care (95% bootstrap interval) and
# people in care with HbA1c < 7% (complete count, no interval).
effcov_fig_care_control <- function(ec, boot) {
  p <- primary_rows(ec); p <- p[p$id_region == "00" & p$year >= 2014, ]; p <- p[order(p$year), ]
  cv <- effcov_boot_bounds(boot, "care_coverage", p$year)
  if (any(abs(cv$estimate - p$in_care / p$need) > 1e-8)) stop("Care coverage differs between ec and boot", call. = FALSE)
  ink <- effcov_ink[["primary"]]; blue <- "#2b6cb0"; green <- "#1a7a43"
  num <- function(x) format(round(x), big.mark = ",", trim = TRUE, scientific = FALSE)
  n <- nrow(p); ends <- c(1, n)
  th <- ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                   axis.text = ggplot2::element_text(colour = ink), plot.title = ggplot2::element_text(size = 10, face = "bold"),
                   plot.title.position = "plot")
  yr <- ggplot2::scale_x_continuous(breaks = c(2014, 2017, 2020, 2023, 2025), minor_breaks = NULL)
  a <- ggplot2::ggplot(data.frame(year = p$year, y = p$in_care), ggplot2::aes(year, y)) +
    ggplot2::geom_col(fill = "#b3b3b3", width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(y = y - 20000, label = num(y)), angle = 90, hjust = 1, size = 2.9, colour = ink) +
    ggplot2::scale_y_continuous(labels = num, limits = c(0, 1.05 * max(p$in_care)), expand = c(0, 0)) + yr +
    ggplot2::labs(x = NULL, y = "People aged 15 to 79 years", title = "A. People with diabetes in care") + th
  q <- p$controlled / p$in_care
  d <- data.frame(year = rep(p$year, 2), y = 100 * c(cv$estimate, q), part = rep(c("care", "control"), each = n))
  band <- data.frame(year = p$year, lo = 100 * cv$lower, hi = 100 * cv$upper)
  lab <- d[d$year %in% p$year[ends] | (d$part == "control" & d$year == 2020), ]
  lab$h <- ifelse(lab$year == 2014, 0.1, ifelse(lab$year == 2020, 0.5, 0.9))
  b <- ggplot2::ggplot(d, ggplot2::aes(year, y)) +
    ggplot2::geom_ribbon(data = band, ggplot2::aes(year, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = blue, alpha = 0.18) +
    ggplot2::geom_line(ggplot2::aes(colour = part), linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(colour = part, shape = part), size = 1.9) +
    ggplot2::geom_text(data = lab, ggplot2::aes(label = sprintf("%.1f%%", y), colour = part, hjust = h, vjust = ifelse(part == "care", -0.9, 1.9)),
                       size = 3.1, fontface = "bold") +
    ggplot2::annotate("text", x = 2014.2, y = 55.5, hjust = 0, size = 3, colour = blue, lineheight = 1,
                      label = "In care, share of people\nwith diabetes (95% interval)") +
    ggplot2::annotate("text", x = 2014, y = 23.6, hjust = 0, size = 3, colour = green, lineheight = 1,
                      label = "HbA1c below 7.0%, share of\npeople in care (complete count)") +
    ggplot2::scale_colour_manual(values = c(care = blue, control = green), guide = "none") +
    ggplot2::scale_shape_manual(values = c(care = 16, control = 17), guide = "none") +
    ggplot2::scale_y_continuous(labels = function(x) paste0(x, "%"), limits = c(0, 62), expand = c(0, 0)) + yr +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = NULL, y = NULL, title = "B. Enrolment and control") + th
  patchwork::wrap_plots(a, b, widths = c(1, 1.15))
}

# effcov_fig1(): Figure 1 by style ("two_panel", "need", "need_split"); one
# switch used by the paper outputs and the IDF abstract figure
effcov_fig1 <- function(ec, national_ec, boot, style = "two_panel", cascade = NULL, counts = "millions") {
  if (style %in% c("cascade_2017", "cascade_2025", "cascade_2025_trend") && is.null(cascade)) stop("Style cascade_2017 needs the ENS cascade", call. = FALSE)
  switch(style,
         cascade_2017 = effcov_fig_cascade_2017(ec, national_ec, boot, cascade),
         cascade_2025 = effcov_fig_cascade_year(ec, national_ec, boot, cascade, 2025, steps = "nested", counts = counts),
         cascade_2025_trend = effcov_fig_cascade_trend(ec, national_ec, boot, cascade, 2025),
         icons_2017 = effcov_fig_icons_2017(ec, national_ec, boot, cascade),
         two_panel = effcov_fig_two_panel(ec, national_ec, boot),
         need = effcov_fig_need(ec, national_ec, boot, split_unmet = FALSE),
         need_split = effcov_fig_need(ec, national_ec, boot, split_unmet = TRUE),
         stop("Unknown Figure 1 style: ", style, call. = FALSE))
}
effcov_fig1_size <- function(style) switch(style, two_panel = c(10, 5.6), cascade_2017 = c(8.5, 6), cascade_2025 = c(6, 4.7), cascade_2025_trend = c(16, 7), icons_2017 = c(9.5, 6), c(10, 5.8))

effcov_write_idf_figure <- function(ec, national_ec, boot, file = "outputs/effcov_paper/idf2027_figure1.png",
                                    style = "two_panel", cascade = NULL) {
  set.seed(2027)  # no random step; fixed for the project rule
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  sz <- effcov_fig1_size(style)
  ggplot2::ggsave(file, effcov_fig1(ec, national_ec, boot, style, cascade), width = sz[1], height = sz[2], dpi = 300, bg = "white")
  file
}

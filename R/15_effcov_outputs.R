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

effcov_table_national <- function(ec) {
  p <- primary_rows(ec); lo <- primary_rows(ec, "ci_low"); hi <- primary_rows(ec, "ci_high")
  p <- p[p$id_region == "00", ]
  lo <- lo[lo$id_region == "00", ]; hi <- hi[hi$id_region == "00", ]
  m <- function(x, col) x[[col]][match(p$year, x$year)]
  # Q is a complete count of the register (no sampling interval); need, C
  # and E carry the prevalence uncertainty range (ci_low / ci_high)
  data.frame(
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
}

# Table 1, panel A: national effective coverage in 2017 (ENS 2016-17, all
# sectors) and the public programme's contribution (REM 2017).
effcov_table_national_ec <- function(national_ec) {
  x <- national_ec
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

effcov_table_change <- function(change_list) {
  x <- do.call(rbind, lapply(change_list, function(d) d$national))
  x <- x[x$definition == "fpg_or_dx" & x$scenario %in% c("linear", "ci_low", "ci_high", "flat2017", "flat2010", "extrap"), ]
  data.frame(period = paste(x$year0, x$year1, sep = "-"), scenario = x$scenario,
             E0_pct = round(100 * x$E0, 1), E1_pct = round(100 * x$E1, 1),
             dlog_E = round(x$dlog_effective, 3), dlog_C = round(x$dlog_care, 3), dlog_Q = round(x$dlog_control, 3))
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
    ggplot2::labs(x = "Effective coverage", y = NULL) +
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
                                 boot_summaries = list(), national_ec = NULL, national_boot = NULL, dir = "outputs/effcov_paper") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(dir, c("table1_national_cascade.csv", "table2_change_decomposition.csv",
                        "table3_joint_model_specs.csv", "figure1_national.png",
                        "figure2_regions.png", "figure3_comuna_slopes.png",
                        "table3_footnote_prevalence_scenarios.csv", "tableS1_national_sensitivity.csv",
                        "table1a_national_effective_coverage_2017.csv"))
  utils::write.csv(effcov_table_national(ec), f[1], row.names = FALSE)
  utils::write.csv(effcov_table_change(change_list), f[2], row.names = FALSE)
  utils::write.csv(effcov_table_joint(joint_summary, boot_summaries), f[3], row.names = FALSE)
  # Figure 1: national effective coverage 2017 and the public programme (same figure as the IDF 2027 abstract)
  if (is.null(national_ec) || is.null(national_boot)) {
    ggplot2::ggsave(f[4], effcov_fig_national(ec), width = 7, height = 4.5, dpi = 300, bg = "white")
  } else {
    ggplot2::ggsave(f[4], effcov_fig_idf(ec, national_ec, national_boot), width = 9, height = 4, dpi = 300, bg = "white")
  }
  ggplot2::ggsave(f[5], effcov_fig_regions(ec), width = 6.5, height = 5, dpi = 300, bg = "white")
  ggplot2::ggsave(f[6], effcov_fig_slopes(joint_primary, comuna_names, boot_summary = boot_summaries[["primary"]]), width = 6.5, height = 5, dpi = 300, bg = "white")
  utils::write.csv(effcov_table_joint_scenarios(joint_summary), f[7], row.names = FALSE)
  utils::write.csv(effcov_table_sensitivity(ec), f[8], row.names = FALSE)
  if (!is.null(national_ec)) utils::write.csv(effcov_table_national_ec(national_ec), f[9], row.names = FALSE) else f <- f[-9]
  f
}

# Modelled national effective coverage, 2014-2025: the yearly public
# programme contribution plus the contribution of care outside the programme,
# held at its 2017 survey value (people treated and controlled in the ENS
# 2016-17 minus the 2017 programme count, divided by 2017 need). Intervals for
# the outside part and the national series come from the joint ENS replicate
# bootstrap (bootstrap_national_ec(), R/13), in which need, the public part and
# the outside part move with the same draw; the public part keeps its
# prevalence uncertainty range, as in Table 1B.
effcov_national_series <- function(ec, boot, year_ref = 2017) {
  p <- primary_rows(ec); p <- p[p$id_region == "00", ]; p <- p[order(p$year), ]
  lo <- primary_rows(ec, "ci_high"); lo <- lo[lo$id_region == "00", ]   # higher prevalence, lower coverage
  hi <- primary_rows(ec, "ci_low"); hi <- hi[hi$id_region == "00", ]
  b <- function(x) boot[boot$quantity == x, ]
  o <- b("outside_programme_points"); o <- o[o$year == year_ref, ]
  n <- b("national_ec_modelled"); n <- n[match(p$year, n$year), ]
  if (any(abs(n$estimate - (p$effective_coverage + o$estimate)) > 1e-10)) stop("Bootstrap point estimates differ from the primary series", call. = FALSE)
  data.frame(year = p$year,
             public = p$effective_coverage,
             public_lower = lo$effective_coverage[match(p$year, lo$year)],
             public_upper = hi$effective_coverage[match(p$year, hi$year)],
             outside = o$estimate, outside_lower = o$lower, outside_upper = o$upper,
             national = n$estimate, national_lower = n$lower, national_upper = n$upper)
}

# Figure 1 (manuscript and IDF 2027 abstract), legible at small size.
# Panel A: national effective coverage in 2017 as a stacked bar (share of
# need controlled in the public programme and outside it; the error bar is
# the joint bootstrap 95% interval of modelled national coverage) beside
# the public programme contribution 2014-2025 with its prevalence uncertainty
# range. Panel B: care coverage and control among people in care (left axis)
# and estimated need (right axis, millions; 1 million = 40 points).
# national_ec: output of estimate_ens_national_ec() (group, quantity,
# estimate, lower, upper).
effcov_fig_idf <- function(ec, national_ec, boot) {
  p <- primary_rows(ec); p <- p[p$id_region == "00", ]
  lo <- primary_rows(ec, "ci_high"); lo <- lo[lo$id_region == "00", ]   # higher prevalence, lower coverage
  hi <- primary_rows(ec, "ci_low"); hi <- hi[hi$id_region == "00", ]
  m <- function(x, col, f = 100) f * x[[col]][match(p$year, x$year)]
  n <- nrow(p)
  base <- effcov_theme() + ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 11),
    axis.text = ggplot2::element_text(size = 9.5), axis.title = ggplot2::element_text(size = 10),
    legend.position = "none")
  col_pub <- effcov_colours[["aqua"]]; col_out <- "#b3b3b3"; ink <- effcov_ink[["primary"]]

  # panel A
  q <- function(x) national_ec[national_ec$group == "All" & national_ec$quantity == x, ]
  nat <- q("national_ec_treated"); tot <- q("national_controlled_treated_n"); pub_n <- q("public_controlled_n")$estimate
  y0 <- 2017; need0 <- p$need[p$year == y0]
  pub <- 100 * pub_n / need0
  ns <- effcov_national_series(ec, boot)
  out <- 100 * ns$outside[1]
  out_lo <- 100 * ns$outside_lower[1]; out_hi <- 100 * ns$outside_upper[1]
  nat_lo <- 100 * ns$national_lower[ns$year == y0]; nat_hi <- 100 * ns$national_upper[ns$year == y0]
  pub_lo <- m(lo, "effective_coverage")[p$year == y0]; pub_hi <- m(hi, "effective_coverage")[p$year == y0]
  series <- data.frame(year = p$year, value = 100 * p$effective_coverage,
                       lo = m(lo, "effective_coverage"), hi = m(hi, "effective_coverage"))
  natl <- data.frame(year = ns$year, value = 100 * ns$national, lo = 100 * ns$national_lower,
                     hi = 100 * ns$national_upper)
  w <- 0.32
  bars <- data.frame(xmin = y0 - w, xmax = y0 + w, ymin = c(0, pub), ymax = c(pub, pub + out),
                     part = c("public", "outside"))
  a <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = natl, ggplot2::aes(year, ymin = lo, ymax = hi), fill = ink, alpha = 0.08) +
    ggplot2::geom_line(data = natl, ggplot2::aes(year, value), colour = ink, linewidth = 0.8, linetype = "22") +
    ggplot2::annotate("text", x = 2021.2, y = 32, hjust = 0, size = 3.2, fontface = "bold", colour = ink,
                      lineheight = 0.85, label = "National effective\ncoverage (modelled)") +
    ggplot2::geom_ribbon(data = series, ggplot2::aes(year, ymin = lo, ymax = hi), fill = col_pub, alpha = 0.18) +
    ggplot2::geom_line(data = series, ggplot2::aes(year, value), colour = col_pub, linewidth = 0.9) +
    ggplot2::geom_point(data = series, ggplot2::aes(year, value), colour = col_pub, size = 1.7) +
    ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = part),
                       colour = "white", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = c(public = col_pub, outside = col_out)) +
    ggplot2::annotate("errorbar", x = y0, ymin = nat_lo, ymax = nat_hi, width = 0.25,
                      linewidth = 0.7, colour = ink) +
    ggplot2::annotate("text", x = y0, y = nat_hi + 1.2, vjust = 0, size = 3.2, fontface = "bold", colour = ink,
                      lineheight = 0.85,
                      label = sprintf("National effective coverage, 2017\n%.1f%% (%.1f to %.1f)",
                                      100 * nat$estimate, 100 * nat$lower, 100 * nat$upper)) +
    ggplot2::annotate("text", x = y0 - w - 0.15, y = 25, hjust = 1, size = 3, colour = "#555555", fontface = "bold",
                      lineheight = 0.85,
                      label = sprintf("Outside the\nprogramme\n%.1f (%.1f to %.1f)", out, out_lo, out_hi)) +
    ggplot2::annotate("text", x = 2021.2, y = 9, hjust = 0, size = 3.2, fontface = "bold", colour = col_pub,
                      lineheight = 0.85, label = "Public programme\ncontribution") +
    ggplot2::annotate("text", x = y0 - w - 0.15, y = 7, hjust = 1, size = 3, colour = col_pub, fontface = "bold", lineheight = 0.85,
                      label = sprintf("Public programme\n%.1f (%.1f to %.1f)", pub, pub_lo, pub_hi)) +
    ggplot2::scale_x_continuous(breaks = seq(2014, 2025, 2), expand = ggplot2::expansion(add = c(0.3, 0.3))) +
    ggplot2::scale_y_continuous(limits = c(0, 48), breaks = seq(0, 40, 10), labels = function(x) paste0(x, "%")) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = "A  Effective coverage", x = NULL, y = "Share of people with diabetes (15 to 79 years)") +
    base

  # panel B
  k <- 40  # percentage points per million people
  lev <- c("Estimated need", "Care coverage", "Control among people in care")
  long <- data.frame(year = rep(p$year, 3), series = factor(rep(lev, each = n), levels = lev),
                     value = c(k * p$need / 1e6, 100 * p$care_coverage, 100 * p$control_in_care),
                     lo = c(m(hi, "need", k / 1e6), m(lo, "care_coverage"), rep(NA, n)),
                     hi = c(m(lo, "need", k / 1e6), m(hi, "care_coverage"), rep(NA, n)))
  cols <- stats::setNames(c(effcov_ink[["secondary"]], effcov_colours[["blue"]], effcov_colours[["orange"]]), lev)
  labs_df <- data.frame(year = c(2014, 2019.6, 2014), series = factor(lev, levels = lev), value = c(93, 56, 36),
                        label = c(sprintf("Estimated need (%.2f million in %d)", p$need[n] / 1e6, max(p$year)),
                                  "Care coverage", "Control in care"))
  b <- ggplot2::ggplot(long, ggplot2::aes(year, value, colour = series, linetype = series)) +
    ggplot2::geom_ribbon(data = long[!is.na(long$lo), ], ggplot2::aes(ymin = lo, ymax = hi, fill = series),
                         colour = NA, alpha = 0.15) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_point(size = 1.7) +
    ggplot2::geom_text(data = labs_df, ggplot2::aes(year, value, label = label, colour = series),
                       inherit.aes = FALSE, hjust = 0, size = 3.2, fontface = "bold") +
    ggplot2::scale_colour_manual(values = cols) + ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_linetype_manual(values = stats::setNames(c("22", "solid", "solid"), lev)) +
    ggplot2::scale_x_continuous(breaks = seq(2014, 2025, 2), expand = ggplot2::expansion(add = c(0.3, 0.3))) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), labels = function(x) paste0(x, "%"),
                                sec.axis = ggplot2::sec_axis(~ . / k, breaks = seq(0, 2.5, 0.5),
                                                             name = "Estimated need (millions)")) +
    ggplot2::labs(title = "B  Public programme", x = NULL, y = "Coverage or control") +
    base + ggplot2::theme(axis.title.y.right = ggplot2::element_text(colour = effcov_ink[["secondary"]]))
  patchwork::wrap_plots(a, b, ncol = 2)
}

effcov_write_idf_figure <- function(ec, national_ec, boot, file = "outputs/effcov_paper/idf2027_figure1.png") {
  set.seed(2027)  # no random step; fixed for the project rule
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file, effcov_fig_idf(ec, national_ec, boot), width = 9, height = 4, dpi = 300, bg = "white")
  file
}

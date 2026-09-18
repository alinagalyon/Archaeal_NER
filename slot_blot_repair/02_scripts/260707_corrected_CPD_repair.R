# % CPDs repaired, corrected for +UV growth dilution 
# Author: Alina Galyon / adapted from the dX/dT = dG/dT + dR/dT template
#
# APPROACH:
#   For each CPD interval [t0, t1], only a FRACTION of the observed change in %CPD
#   remaining is attributed to repair - the rest is attributed to growth dilution.
#   That fraction is 1/fold_growth, where fold_growth = OD(t1)/OD(t0) over the interval:
#
#     delta_observed   = X_obs(t1) - X_obs(t0)
#     fold_growth       = OD(t1) / OD(t0)              (from a smoothed OD fit, see below)
#     delta_repair      = delta_observed / fold_growth   <- repair's share of the change
#     delta_dilution    = delta_observed - delta_repair  <- dilution's share of the change
#     X_corrected(t1)   = X_corrected(t0) + delta_repair  (built up interval by interval)
#
#   Worked example: X goes 30% -> 20% (delta = -10) while cells
#   double (fold_growth = 2). Repair's share = -10 / 2 = -5. Corrected value = 30 + (-5) = 25.
#
#   OD(t) is taken from a smoothed, monotonic per-strain fit (loess on log(OD) vs
#   hour, degree 1) rather than raw point-to-point values, so a single noisy/near-floor
#   OD read doesn't distort the fold_growth for one interval.
#
# Inputs expected:
#   1) CPD repair CSV with columns: Strain, Sample, Intensity, Rep
#      - Sample is time post-UV in minutes
#      - Intensity is CPDs remaining, normalized to t = 0 as 100%
#   2) +UV growth XLSX/CSV with columns: Strain, Replicate, OD, Hour
#      - Hour is time post-UV in hours
#
# Outputs:
#   - cpd_growth_od_diagnostic_plot.pdf           (raw OD + smoothed fit, log scale, for QC)
#   - cpd_interval_growth_correction.csv          (every interval: delta_observed, fold_growth,
#                                                    delta_repair, delta_dilution, running X_corrected)
#   - cpd_growth_corrected_repair_plot.pdf        (observed vs corrected, by strain)
#
# NOTE: all faceted plots now use a SHARED y-axis across facets (no free_y),
# so panels are directly comparable at a glance.

library(tidyverse)
library(readxl)

# Guard against dplyr verbs being masked later in the session by other packages

select  <- dplyr::select
recode  <- dplyr::recode
filter  <- dplyr::filter
lag     <- dplyr::lag
rename  <- dplyr::rename
mutate  <- dplyr::mutate
arrange <- dplyr::arrange

# -----------------------------
# User-editable file paths
# -----------------------------
cpd_file    <- "slot_blot_repair/01_input/250924_compiled_repair.csv"
growth_file <- "slot_blot_repair/01_input/plusUV_growth_260618.csv"
out_dir     <- "slot_blot_repair/03_output"

# -----------------------------
# Analysis settings
# -----------------------------
od_floor    <- 0.001         # floor applied after blank subtraction, avoids log(0)
od_blank    <- 0             # media/blank OD to subtract before log; set to your actual blank if known
use_strain_mean_cpd <- TRUE
loess_span  <- 0.75          # smoothing span for log(OD) vs hour; tighten (e.g. 0.4-0.5) if a strain's fit looks over-smoothed
loess_min_n <- 5             # minimum growth timepoints required to smooth; falls back to raw log-linear interp below this
flag_fold_growth_over <- 10  # informational only now (correction is bounded either way): flags intervals with unusually large single-interval fold growth, worth eyeballing against the OD diagnostic plot

# -----------------------------
# Shared strain palette / theme (matches CPD_Repair_Efficiency_Fitted_Facets.pdf)
# -----------------------------
# Keyed to the OUTPUT of standardize_strain() (no delta, underscores), since that's
# what ends up in the `strain` column throughout this script.
strain_colors <- c(
  "TS559"     = "black",
  "aXPB"      = "darkturquoise",
  "aXPD"      = "palegreen4",
  "aXPF"      = "gold1",
  "Eta"       = "plum",
  "HAN"       = "steelblue3",
  "aRNase_J"  = "red2",
  "PolB"      = "lightsalmon",
  "Fen1"       = "#D98B5F",
  "AP_lyase"  = "mediumpurple3"
)
strain_shapes <- setNames(c(16, 17, 15, 18, 8, 3, 4, 11, 7, 10), names(strain_colors))
strain_facet_order <- names(strain_colors)

# Re-display standardized names with the delta prefix / original spacing for facet strips
strain_display_labels <- c(
  "TS559"     = "TS559",
  "aXPB"      = "\u0394aXPB",
  "aXPD"      = "\u0394aXPD",
  "aXPF"      = "\u0394aXPF",
  "Eta"       = "\u0394Eta",
  "HAN"       = "\u0394HAN",
  "aRNase_J"  = "\u0394aRNase J",
  "PolB"      = "\u0394PolB",
  "Fen1"      = "\u0394Fen1",
  "AP_lyase"  = "\u0394AP lyase"
)

kinetics_theme <- theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b = 15)),
    axis.title = element_text(face = "bold", size = 18),
    axis.text  = element_text(size = 14, face = "bold", color = "black"),
    legend.position = "none",
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold", size = 18),
    panel.grid.minor = element_blank()
  )

# -----------------------------
# Helper functions
# -----------------------------
standardize_strain <- function(x) {
  x <- as.character(x)
  x <- str_replace_all(x, "∆", "")
  x <- str_replace_all(x, "Δ", "")
  x <- str_replace_all(x, "delta", "")
  x <- str_replace_all(x, "\\s+", "_")
  x <- str_replace_all(x, "-", "_")
  x <- str_replace_all(x, "__+", "_")
  x <- str_trim(x, side = "both")
  x
}

# -----------------------------
# Read and clean CPD data
# -----------------------------
cpd_raw <- read_csv(cpd_file, show_col_types = FALSE) %>%
  transmute(
    strain_original = as.character(Strain),
    strain = standardize_strain(Strain),
    rep = as.integer(Rep),
    time_min = as.numeric(Sample),
    time_hr = time_min / 60,
    X = as.numeric(Intensity)
  ) %>%
  filter(!is.na(strain), !is.na(time_hr), !is.na(X))

if (use_strain_mean_cpd) {
  cpd <- cpd_raw %>%
    group_by(strain, time_min, time_hr) %>%
    summarise(X = mean(X, na.rm = TRUE), X_sd = sd(X, na.rm = TRUE), X_n = n(), .groups = "drop")
} else {
  cpd <- cpd_raw %>%
    group_by(strain, rep, time_min, time_hr) %>%
    summarise(X = mean(X, na.rm = TRUE), X_sd = NA_real_, X_n = n(), .groups = "drop")
}

# -----------------------------
# Read and clean +UV growth data (with blank subtraction + floor)
# -----------------------------
growth_raw <- read_csv(growth_file, show_col_types = FALSE) %>%
  rename_with(~ "condition", matches("^Unnamed|^\\.\\.\\.")) %>%
  transmute(
    strain_original = as.character(Strain),
    strain = standardize_strain(Strain),
    growth_rep = as.integer(Replicate),
    hour = as.numeric(Hour),
    OD_raw = as.numeric(OD),
    OD = pmax(OD_raw - od_blank, od_floor),
    condition = as.character(condition)
  ) %>%
  filter(!is.na(strain), !is.na(hour), !is.na(OD_raw))

growth_mean <- growth_raw %>%
  group_by(strain, hour) %>%
  summarise(
    OD_mean = mean(OD, na.rm = TRUE),
    OD_raw_mean = mean(OD_raw, na.rm = TRUE),
    OD_sd = sd(OD, na.rm = TRUE),
    OD_n = n(),
    .groups = "drop"
  ) %>%
  arrange(strain, hour)

# -----------------------------
# Plot: +UV growth curves by strain (raw OD, mean +/- SEM), same palette/theme as repair plots
# -----------------------------
growth_raw_summary <- growth_raw %>%
  group_by(strain, hour) %>%
  summarise(
    OD_raw_mean = mean(OD_raw, na.rm = TRUE),
    OD_raw_sem = sd(OD_raw, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  ) %>%
  arrange(strain, hour)

growth_raw_summary_styled <- growth_raw_summary %>%
  filter(strain %in% strain_facet_order) %>%
  mutate(strain = factor(strain, levels = strain_facet_order))

p_growth_curves <- ggplot(growth_raw_summary_styled, aes(x = hour, y = OD_raw_mean, color = strain)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  geom_errorbar(
    aes(ymin = OD_raw_mean - OD_raw_sem, ymax = OD_raw_mean + OD_raw_sem),
    width = 0.15,
    linewidth = 0.6
  ) +
  scale_color_manual(values = strain_colors, guide = "none") +
  facet_wrap(~ strain, ncol = 2,
             labeller = as_labeller(strain_display_labels)) +
  labs(
    title = "+UV Growth Curves by Strain",
    x = "Hours post-UV irradiation",
    y = "OD"
  ) +
  kinetics_theme +
  theme(legend.text = element_text(size = 16))

ggsave(file.path(out_dir, "cpd_growth_curves_by_strain_plot.pdf"), p_growth_curves, width = 12, height = 16,
       device = cairo_pdf)

# -----------------------------
# Diagnostic plot: raw OD (by replicate) + smoothed fit, log scale, BEFORE any correction
# -----------------------------
strain_list <- unique(growth_mean$strain)

fit_smoothed_logOD <- function(g_tbl) {
  g_tbl <- g_tbl %>% arrange(hour)
  if (nrow(g_tbl) >= loess_min_n) {
    fit <- loess(log(OD_mean) ~ hour, data = g_tbl, span = loess_span, degree = 1)
    hour_fine <- seq(min(g_tbl$hour), max(g_tbl$hour), length.out = 300)
    logOD_fit <- predict(fit, newdata = data.frame(hour = hour_fine))
    logOD_fit <- cummax(logOD_fit)  # OD can't un-grow; treat apparent dips as noise
    tibble(hour = hour_fine, logOD_fit = logOD_fit)
  } else {
    tibble(hour = g_tbl$hour, logOD_fit = cummax(log(g_tbl$OD_mean)))
  }
}

od_fit_curves <- growth_mean %>%
  group_by(strain) %>%
  group_modify(~ fit_smoothed_logOD(.x)) %>%
  ungroup() %>%
  mutate(OD_fit = exp(logOD_fit))

# Warn about any strains present in the data but missing from the shared palette
unmapped_strains <- setdiff(unique(growth_mean$strain), strain_facet_order)
if (length(unmapped_strains) > 0) {
  warning("Strain(s) not in strain_colors palette (will be dropped from styled plots): ",
          paste(unmapped_strains, collapse = ", "))
}

od_fit_curves_styled <- od_fit_curves %>%
  filter(strain %in% strain_facet_order) %>%
  mutate(strain = factor(strain, levels = strain_facet_order))
growth_raw_styled <- growth_raw %>%
  filter(strain %in% strain_facet_order) %>%
  mutate(strain = factor(strain, levels = strain_facet_order))

p_od_diagnostic <- ggplot() +
  geom_point(data = growth_raw_styled, aes(x = hour, y = OD_raw, shape = factor(growth_rep)),
             color = "grey30", alpha = 0.6, size = 1.8) +
  geom_line(data = od_fit_curves_styled, aes(x = hour, y = OD_fit, color = strain), linewidth = 1) +
  geom_hline(yintercept = od_floor, linetype = "dashed", linewidth = 0.3, color = "grey40") +
  scale_y_log10() +
  scale_color_manual(values = strain_colors, guide = "none") +
  labs(
    title = "Growth curves post UV-irradiation",
    #subtitle = "Dashed grey line = od_floor. Points sitting on/near this line make that interval's fold_growth unreliable.",
    x = "Hours post-UV irradiation",
    y = "OD (log scale)",
    shape = "Replicate"
  ) +
  kinetics_theme +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 16)) +
  facet_wrap(~ strain, ncol = 2,
             labeller = as_labeller(strain_display_labels))

ggsave(file.path(out_dir, "cpd_growth_od_diagnostic_plot.pdf"), p_od_diagnostic, width = 12, height = 16,
       device = cairo_pdf)

# -----------------------------
# OD lookup from the smoothed fit
# -----------------------------
build_OD_fn <- function(strain_i) {
  fit_tbl <- od_fit_curves %>% filter(strain == strain_i) %>% arrange(hour)
  approxfun(fit_tbl$hour, fit_tbl$OD_fit, rule = 2)
}
OD_fns <- set_names(map(strain_list, build_OD_fn), strain_list)

get_OD <- function(strain_i, t) {
  fn <- OD_fns[[strain_i]]
  if (is.null(fn)) return(NA_real_)
  fn(t)
}

# fold_growth for an interval [t0, t1]: growth is counted across the full interval,
# with no assumption that dilution is zero before some fixed hour.
fold_growth_interval <- function(strain_i, t0, t1) {
  get_OD(strain_i, t1) / get_OD(strain_i, t0)
}

# -----------------------------
# Interval-by-interval correction: subtract dilution's share of each observed delta
# -----------------------------
cpd_growth_corrected <- cpd %>%
  arrange(strain, time_hr) %>%
  group_by(strain) %>%
  mutate(
    t0_hr = lag(time_hr),
    X0 = lag(X),
    delta_observed = X - X0
  ) %>%
  rowwise() %>%
  dplyr::mutate(
    fold_growth = if (is.na(t0_hr)) NA_real_ else fold_growth_interval(strain, t0_hr, time_hr),
    delta_repair = if (is.na(fold_growth)) NA_real_ else delta_observed / fold_growth,
    delta_dilution = if (is.na(fold_growth)) NA_real_ else delta_observed - delta_repair,
    high_fold_flag = !is.na(fold_growth) && fold_growth > flag_fold_growth_over
  ) %>%
  ungroup() %>%
  group_by(strain) %>%
  mutate(
    delta_repair_filled = replace_na(delta_repair, 0),
    X_growth_corrected = dplyr::first(X) + cumsum(delta_repair_filled),
    percent_repaired_raw = dplyr::first(X) - X,
    percent_repaired_growth_corrected = dplyr::first(X) - X_growth_corrected
  ) %>%
  ungroup() %>%
  dplyr::select(-delta_repair_filled)

write_csv(cpd_growth_corrected, file.path(out_dir, "cpd_interval_growth_correction.csv"))

# -----------------------------
# Plot: observed vs growth-corrected %CPD remaining, by strain
# -----------------------------
cpd_growth_corrected_styled <- cpd_growth_corrected %>%
  filter(strain %in% strain_facet_order) %>%
  mutate(strain = factor(strain, levels = strain_facet_order))

plot_df <- cpd_growth_corrected_styled %>%
  dplyr::select(strain, time_hr, X, X_growth_corrected, high_fold_flag) %>%
  pivot_longer(cols = c(X, X_growth_corrected), names_to = "curve", values_to = "percent_remaining") %>%
  mutate(
    curve = dplyr::recode(curve, X = "Observed (raw)", X_growth_corrected = "Growth-dilution corrected"),
    flagged = if_else(curve == "Growth-dilution corrected" & coalesce(high_fold_flag, FALSE), TRUE, FALSE)
  )

# TS559's raw curve, duplicated into every other facet as a black reference curve
# (matches the reference kinetics plot convention)
ts559_ref <- plot_df %>%
  filter(strain == "TS559", curve == "Growth-dilution corrected") %>%
  dplyr::select(time_hr, percent_remaining)
mutant_facets <- setdiff(strain_facet_order, "TS559")
ts559_overlay <- purrr::map_dfr(mutant_facets, ~ ts559_ref %>% mutate(strain = .x)) %>%
  mutate(strain = factor(strain, levels = strain_facet_order))

p_corrected <- ggplot() +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_line(data = ts559_overlay, aes(x = time_hr, y = percent_remaining), color = "black", linewidth = 1) +
  geom_point(data = ts559_overlay, aes(x = time_hr, y = percent_remaining), color = "black", size = 2) +
  geom_line(data = plot_df, aes(x = time_hr, y = percent_remaining, color = strain, linetype = curve)) +
  geom_point(data = plot_df, aes(x = time_hr, y = percent_remaining, color = strain, shape = flagged), size = 2) +
  scale_color_manual(values = strain_colors, guide = "none") +
  scale_linetype_manual(values = c("Observed (raw)" = "dashed", "Growth-dilution corrected" = "solid")) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), guide = "none") +
  scale_y_continuous(breaks = c(25, 50, 75)) +
  facet_wrap(~ strain, ncol = 2,
             labeller = as_labeller(strain_display_labels)) +
  labs(
    title = "CPDs remaining: observed vs growth-dilution corrected",
    #subtitle = "Solid = growth-dilution corrected; dashed colored = observed (raw); black = TS559 reference (raw). X = unusually large single-interval fold_growth.",
    x = "Hours post-UV irradiation",
    y = "CPDs remaining (%)",
    linetype = NULL
  ) +
  kinetics_theme +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 16))

ggsave(file.path(out_dir, "cpd_growth_corrected_repair_plot.pdf"), p_corrected, width = 12, height = 16,
       device = cairo_pdf)


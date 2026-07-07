# % CPDs repaired, corrected for +UV growth dilution (v3 - interval delta-scaling)
# Author: Alina Galyon / adapted from the dX/dT = dG/dT + dR/dT template
#
# APPROACH (replaces v1/v2's cumulative multiplicative G(t) correction):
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
#   Worked example (matches your TS559 case): X goes 30% -> 20% (delta = -10) while cells
#   double (fold_growth = 2). Repair's share = -10 / 2 = -5. Corrected value = 30 + (-5) = 25.
#
#   This is fundamentally different from, and safer than, the v1/v2 approach of dividing
#   the whole curve by a single cumulative growth factor since t0: here, each interval's
#   correction can only ever SHRINK the magnitude of that interval's observed change
#   (since fold_growth >= 1), so the corrected curve can't run away to values like 5000%
#   the way the cumulative multiplicative version did when growth was fast or noisy.
#
#   OD(t) is still taken from a smoothed, monotonic per-strain fit (loess on log(OD) vs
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

library(tidyverse)
library(readxl)

# -----------------------------
# User-editable file paths
# -----------------------------
cpd_file    <- "slot_blot_repair/01_input/250924_compiled_repair.csv"
growth_file <- "slot_blot_repair/01_input/plusUV_growth_260618.csv"
out_dir     <- "slot_blot_repair/03_output"

# -----------------------------
# Analysis settings
# -----------------------------
no_growth_until_hr <- 4      # assume zero growth-driven dilution through this time
od_floor    <- 0.001         # floor applied after blank subtraction, avoids log(0)
od_blank    <- 0             # media/blank OD to subtract before log; set to your actual blank if known
use_strain_mean_cpd <- TRUE
loess_span  <- 0.75          # smoothing span for log(OD) vs hour; tighten (e.g. 0.4-0.5) if a strain's fit looks over-smoothed
loess_min_n <- 5             # minimum growth timepoints required to smooth; falls back to raw log-linear interp below this
flag_fold_growth_over <- 10  # informational only now (correction is bounded either way): flags intervals with unusually large single-interval fold growth, worth eyeballing against the OD diagnostic plot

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

p_od_diagnostic <- ggplot() +
  geom_point(data = growth_raw, aes(x = hour, y = OD_raw, color = factor(growth_rep)), alpha = 0.5, size = 1.5) +
  geom_line(data = od_fit_curves, aes(x = hour, y = OD_fit), color = "black", linewidth = 0.7) +
  geom_hline(yintercept = od_floor, linetype = "dashed", linewidth = 0.3, color = "grey40") +
  scale_y_log10() +
  facet_wrap(~ strain, scales = "free_y") +
  labs(
    title = "OD diagnostic: raw replicates vs smoothed fit used for growth correction",
    subtitle = "Dashed line = od_floor. Points sitting on/near this line make that interval's fold_growth unreliable.",
    x = "Hours post-UV irradiation",
    y = "OD (log scale)",
    color = "Replicate"
  ) +
  theme_bw()

ggsave(file.path(out_dir, "cpd_growth_od_diagnostic_plot.pdf"), p_od_diagnostic, width = 12, height = 8)

# -----------------------------
# OD lookup from the smoothed fit, with the no_growth_until_hr floor applied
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

# fold_growth for an interval [t0, t1]: only counts growth occurring after
# no_growth_until_hr, matching the "assume zero dilution through this time" setting.
# If the interval straddles the threshold, growth is only counted for the portion after it.
fold_growth_interval <- function(strain_i, t0, t1) {
  if (t1 <= no_growth_until_hr) return(1)
  ref_t <- max(t0, no_growth_until_hr)
  get_OD(strain_i, t1) / get_OD(strain_i, ref_t)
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
  mutate(
    fold_growth = if (is.na(t0_hr)) NA_real_ else fold_growth_interval(strain, t0_hr, time_hr),
    delta_repair = if (is.na(fold_growth)) NA_real_ else delta_observed / fold_growth,
    delta_dilution = if (is.na(fold_growth)) NA_real_ else delta_observed - delta_repair,
    high_fold_flag = !is.na(fold_growth) && fold_growth > flag_fold_growth_over
  ) %>%
  ungroup() %>%
  group_by(strain) %>%
  mutate(
    delta_repair_filled = replace_na(delta_repair, 0),   # first row of each strain (t0) has no prior interval
    X_growth_corrected = first(X) + cumsum(delta_repair_filled),
    percent_repaired_raw = first(X) - X,
    percent_repaired_growth_corrected = first(X) - X_growth_corrected
  ) %>%
  ungroup() %>%
  select(-delta_repair_filled)

write_csv(cpd_growth_corrected, file.path(out_dir, "cpd_interval_growth_correction.csv"))

# -----------------------------
# Plot: observed vs growth-corrected %CPD remaining, by strain
# -----------------------------
plot_df <- cpd_growth_corrected %>%
  select(strain, time_hr, X, X_growth_corrected, high_fold_flag) %>%
  pivot_longer(cols = c(X, X_growth_corrected), names_to = "curve", values_to = "percent_remaining") %>%
  mutate(
    curve = recode(curve, X = "Observed (raw)", X_growth_corrected = "Growth-dilution corrected"),
    flagged = if_else(curve == "Growth-dilution corrected" & coalesce(high_fold_flag, FALSE), TRUE, FALSE)
  )

p_corrected <- ggplot(plot_df, aes(x = time_hr, y = percent_remaining, color = curve)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_line() +
  geom_point(aes(shape = flagged), size = 2) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), guide = "none") +
  facet_wrap(~ strain, scales = "free_y") +
  labs(
    title = "CPDs remaining: observed vs growth-dilution corrected",
    subtitle = "Corrected = each interval's observed change, minus dilution's share (1 - 1/fold_growth) of that change. X = unusually large single-interval fold_growth, worth checking against the OD diagnostic plot.",
    x = "Hours post-UV irradiation",
    y = "CPDs remaining (%)",
    color = NULL
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "cpd_growth_corrected_repair_plot.pdf"), p_corrected, width = 12, height = 8)
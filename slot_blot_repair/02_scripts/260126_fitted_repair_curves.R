# ==============================================================================
# Script Name: CPD Repair Kinetics Fitting & x50 Analysis
# Project: Archaeal NER – CPD Repair Dynamics
# Description:
#   1) Fits single- vs bi-exponential decay models to CPD repair kinetics
#      (AIC-based selection; bi-exp only if >2 AIC points better)
#   2) Computes x50 (time to 50% CPD signal remaining) using root-finding
#      on the selected model
#   3) Calculates x50 per biological replicate and summarizes across replicates
#      (Standard Error of the Mean derived from replicate-level x50 values)
#   4) Performs statistical comparisons vs TS559 using a two-tailed T-test 
#      (unpooled variance/Welch-style logic with actual degrees of freedom)
#   5) Generates faceted repair kinetics plots with
#      fitted curves, x50 vertical lines, and annotations
#   6) Exports summary statistics table (x50, SEM, p-value, significance)
#   7) Produces normalized bar plot of relative repair time (x50 / TS559)
#
# Notes:
#   - Fits are performed using nonlinear least squares (nlsLM)
#   - Model selection is automated via AIC to prevent overfitting
#   - x50 defined as time at which fitted curve crosses 50% of t0 intensity
#   - Statistics utilize actual sample sizes (n) for degree of freedom 
#     calculations
#   - TS559 curve duplicated across facets for visual comparison
# ==============================================================================
# ==============================================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(minpack.lm)
  library(ggtext)
  library(car)
  library(MASS)
  library(ggpubr)
})

# ------------------------------- 1. SETUP -------------------------------------
infile   <- "slot_blot_repair/01_input/250924_compiled_repair.csv"
out_pdf  <- "slot_blot_repair/03_output/CPD_Repair_Efficiency_Fitted_Facets.pdf"

# YOUR EXACT COLOR PALETTE
strain_colors <- c(
  "TS559"      = "black", 
  "∆aXPB"      = "darkturquoise", 
  "∆aXPD"      = "palegreen4", 
  "∆aXPF"      = "gold1",
  "∆Eta"       = "plum",
  "∆HAN"       = "steelblue3",
  "∆aRNase J"  = "red2", 
  "∆PolB"      = "lightsalmon",
  "∆Fen1"       = "#D98B5F",
  "∆AP lyase"  =  "mediumpurple3"
)

raw <- read.csv(infile)

# Clean data and add ∆ prefix to mutants 
df <- raw %>%
  drop_na(Intensity) %>%
  filter(!is.na(Strain)) %>%
  mutate(Strain = stringr::str_trim(as.character(Strain))) %>%
  mutate(Strain = if_else(Strain == "TS559", Strain, paste0("∆", Strain))) %>%
  mutate(Strain = stringr::str_replace_all(Strain, "_", " ")) %>%
  mutate(Strain = factor(
    Strain,
    levels = stringr::str_replace_all(names(strain_colors), "_", " ")
  ))

# Strain-level means for plot points
df_ss <- df %>%
  group_by(Strain, Sample) %>%
  summarise(
    mean_int = mean(Intensity),
    sd_int   = sd(Intensity),
    n        = n(),
    sem_int  = sd_int / sqrt(n),
    .groups = "drop"
  )

mutants <- setdiff(names(strain_colors), "TS559")
facet_order <- c("TS559", mutants)

# --------------------------- 2. MODEL FUNCTIONS -------------------------------
f_single <- function(t, A, k, C) A * exp(-k * t) + C
f_bi     <- function(t, A1, k1, A2, k2, C) A1 * exp(-k1 * t) + A2 * exp(-k2 * t) + C

.safe_uniroot <- function(fun, lower, upper) {
  out <- try(uniroot(fun, interval = c(lower, upper))$root, silent = TRUE)
  if (inherits(out, "try-error")) return(upper + 1) 
  as.numeric(out)
}

# --------------------------- 3. FITTING ENGINE --------------------------------
fit_logic <- function(d, is_replicate = TRUE) {
  val_col <- if(is_replicate) "Intensity" else "mean_int"
  d <- arrange(d, Sample)
  y0 <- d[[val_col]][1]; yend <- d[[val_col]][nrow(d)]
  A0 <- max(y0 - yend, 1); C0 <- max(min(yend, y0), 0); k0 <- 0.002
  
  m1 <- try(nlsLM(as.formula(paste(val_col, "~ f_single(Sample, A, k, C)")), 
                  data = d, start = list(A = A0, k = k0, C = C0)), silent = TRUE)
  m2 <- try(nlsLM(as.formula(paste(val_col, "~ f_bi(Sample, A1, k1, A2, k2, C)")), 
                  data = d, start = list(A1 = A0*0.5, k1 = k0*2, A2 = A0*0.5, k2 = k0/5, C = C0)), silent = TRUE)
  
  get_aic <- function(f) if (inherits(f, "nls")) AIC(f) else Inf
  fit <- if (get_aic(m2) + 2 < get_aic(m1)) m2 else m1
  best <- if (identical(fit, m2)) "bi" else "single"
  
  if(!inherits(fit, "nls")) return(list(x50=NA, preds=tibble()))
  
  par_hat <- coef(fit)
  f_root <- function(x, par) {
    if (best == "bi") f_bi(x, par["A1"], par["k1"], par["A2"], par["k2"], par["C"]) - 50
    else f_single(x, par["A"], par["k"], par["C"]) - 50
  }
  
  x50 <- .safe_uniroot(function(x) f_root(x, par_hat), 0, 1000)
  tgrid <- seq(0, 1000, length.out = 200)
  preds <- tibble(Sample = tgrid, 
                  y = if(best=="bi") f_bi(tgrid, par_hat["A1"], par_hat["k1"], par_hat["A2"], par_hat["k2"], par_hat["C"])
                  else f_single(tgrid, par_hat["A"], par_hat["k"], par_hat["C"]))
  
  list(
    x50 = x50,
    preds = preds,
    model = best,
    AIC_single = get_aic(m1),
    AIC_bi = get_aic(m2),
    fit = fit
  )
}

# ------------------------- 4. STATS & LABELS ----------------------------------

rep_results <- df %>%
  group_by(Strain, Rep) %>%
  group_modify(~ tibble(x50 = fit_logic(.x, is_replicate = TRUE)$x50)) %>%
  ungroup()

strain_fits <- df_ss %>%
  group_by(Strain) %>%
  group_map(~ {
    res <- fit_logic(.x, is_replicate = FALSE)
    tibble(
      Strain = .y$Strain,
      x50_strain = res$x50,
      AIC_single = res$AIC_single,
      AIC_bi = res$AIC_bi,
      ModelUsed = if_else(res$model == "bi", "Bi-exponential", "Single Exponential"),
      preds = list(res$preds)
    )
  }) %>%
  bind_rows()

results <- rep_results %>%
  group_by(Strain) %>%
  summarise(
    n_reps = sum(!is.na(x50)),
    SE = sd(x50, na.rm = TRUE) / sqrt(n_reps),
    .groups = "drop"
  ) %>%
  left_join(strain_fits, by = "Strain")

x50_ts <- results$x50_strain[results$Strain == "TS559"]
SE_ts  <- results$SE[results$Strain == "TS559"]

results <- results %>%
  mutate(
    se_diff  = sqrt(SE^2 + SE_ts^2),
    t_stat   = (x50_strain - x50_ts) / se_diff,
    df_actual = n_reps + results$n_reps[results$Strain == "TS559"] - 2,
    pval = case_when(
      Strain == "TS559" ~ NA_real_,
      TRUE ~ 2 * pt(abs(t_stat), df = df_actual, lower.tail = FALSE)
    ),
    stars = case_when(
      Strain == "TS559" ~ "",
      pval < 0.001 ~ "***",
      pval < 0.01  ~ "**",
      pval < 0.05  ~ "*",
      TRUE         ~ "ns"
    ),
    x50_display = if_else(x50_strain > 1000, "> 1000", as.character(round(x50_strain, 0))),
    label_html = paste0(
      "<b>", Strain, "</b>: x<sub>50</sub> = ", x50_display, " min",
      if_else(Strain == "TS559", "", paste0("<br>", stars))
    )
  )
# ------------------------- 5. FACET MAPPING -----------------------------------

facet_order <- c( "TS559", mutants)

preds_facets <- bind_rows(
  results %>% dplyr::select(Strain, preds) %>% unnest(preds) %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  results %>% dplyr::select(Strain, preds) %>% unnest(preds) %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  results %>% dplyr::select(Strain, preds) %>% unnest(preds) %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>% mutate(Facet = factor(Facet, levels = facet_order))

df_facets <- bind_rows(
  df_ss %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  df_ss %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  df_ss %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>% mutate(Facet = factor(Facet, levels = facet_order))

x50_facets <- bind_rows(
  results %>% dplyr::select(Strain, x50 = x50_strain) %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  results %>% dplyr::select(Strain, x50 = x50_strain) %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  results %>% dplyr::select(Strain, x50 = x50_strain) %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>% filter(x50 <= 1000) %>% mutate(Facet = factor(Facet, levels = facet_order))

facet_annote <- bind_rows(
  results %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559", y_pos = 122),
  results %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain), y_pos = 122),
  #results %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants) %>% mutate(y_pos = 122)
) %>% mutate(Facet = factor(Facet, levels = facet_order))

# --------------------------- 6. PLOTTING --------------------------------------

kinetics_plot <- ggplot() +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_line(data = preds_facets, aes(x = Sample, y = y, color = Strain, group = Strain), linewidth = 1.3) +
  geom_errorbar(data = df_facets,aes(x = Sample, ymin = mean_int - sem_int,ymax = mean_int + sem_int,color = Strain),
    width = 15,
    linewidth = 0.7,
    alpha = 0.8
  ) +
  geom_point(data = df_facets, aes(x = Sample, y = mean_int, color = Strain, shape = Strain), size = 3) +
  geom_vline(data = x50_facets, aes(xintercept = x50, color = Strain), linetype = "dotted", linewidth = 0.8, alpha = 0.7, show.legend = FALSE) +
  
  geom_richtext(data = facet_annote, aes(x = 950, y = y_pos, label = label_html, color = "black"),
                hjust = 1, vjust = 1, fill = NA, label.color = NA, size = 7, fontface = "bold", color = "black", show.legend = FALSE) +
  
  scale_color_manual(values = strain_colors) +
  # Added one extra shape (10) to match the 9 strains in your palette
  scale_shape_manual(values = c(16, 17, 15, 18, 8, 3, 4, 11, 10, 9)) + 
  scale_x_continuous(breaks = seq(0, 1000, 200), expand = c(0.02, 0)) +
  scale_y_continuous(breaks = seq(0, 120, 20), limits = c(0, 125), expand = c(0, 2)) +
  labs(title = "CPD Repair Kinetics", 
       y = expression(bold("Blot Intensity (% of t"[0]*")")), 
       x = "Repair Time (minutes)") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b=15)),
        axis.title = element_text(face = "bold", size = 18),
        axis.text = element_text(size = 14, face = "bold", color = "black"),
        # REMOVE LEGEND
        legend.position = "none",
        strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold", size = 18),
        panel.grid.minor = element_blank()) +
  # drop = FALSE ensures the empty " " facet is displayed
  facet_wrap(~ Facet, ncol = 2, drop = FALSE, labeller = as_labeller(setNames(facet_order, facet_order)))

print(kinetics_plot)

ggsave(out_pdf, plot = kinetics_plot, width = 16, height = 14, units = "in", device = cairo_pdf)

# --------------------------- 8. EXPORT CSV DATA -------------------------------

csv_output <- results %>%
  mutate(
    # Use the strain-level x50 as the x50 value
    x50 = round(x50_strain, 2),
    # SEM is the SE we calculated from replicates
    SEM = round(SE, 2),
    # Round p-value for readability, but keep scientific for small numbers
    `p-value` = format.pval(pval, digits = 3)
  ) %>%
  dplyr::select(Strain, x50, SEM, `p-value`, stars)

# Define the output path
out_csv <- "slot_blot_repair/03_output/Repair_Kinetics_Stats_Summary.csv"

# Save the file
write.csv(csv_output, out_csv, row.names = FALSE)


print("--- Summary of Kinetics Statistics ---")
print(csv_output)


# --------------------------- 9. NORMALIZED BAR PLOT ---------------------------

# 1. Prepare Normalized Data
x50_ts_val <- results$x50_strain[results$Strain == "TS559"]

# Replicate-level normalized points
repair_norm_points <- rep_results %>%
  mutate(
    x50_norm_rep = x50 / x50_ts_val,
    Strain = factor(Strain, levels = names(strain_colors))
  ) %>%
  filter(!is.na(x50_norm_rep)) %>%
  group_by(Strain) %>%
  mutate(point_id = row_number()) %>%
  ungroup()

repair_norm_data <- results %>%
  mutate(
    # Normalize the x50 and the SE
    x50_norm = x50_strain / x50_ts_val,
    SE_norm  = SE / x50_ts_val,
    # Clean up names for the X-axis 
    Strain_Label = gsub("∆", "", Strain)
  ) %>%
  # Ensure TS559 is first
  mutate(Strain = factor(Strain, levels = names(strain_colors)))

repair_norm_data <- repair_norm_data %>%
  mutate(
    star_y = x50_norm + SE_norm + 1.3,
    value_y = x50_norm + SE_norm + 1,
    
    # shift specific strains downward
    star_y = case_when(
      Strain %in% c("∆AP_lyase", "∆aXPB") ~ star_y - 0.65,
      TRUE ~ star_y
    ),
    
    value_y = case_when(
      Strain %in% c("∆AP_lyase", "∆aXPB") ~ value_y - 0.65,
      TRUE ~ value_y
    )
  )

# 2. Plotting
plot_repair_bars <- ggplot(repair_norm_data, aes(x = Strain, y = x50_norm, fill = Strain)) +
  geom_col(color = "black", alpha = 0.85, linewidth = 0.8, width = 0.6) + 
  geom_errorbar(
    aes(ymin = pmax(0, x50_norm - SE_norm), ymax = x50_norm + SE_norm), 
    width = 0.2, linewidth = 1, color = "black"
  ) +
  geom_text(
    aes(y = star_y, label = stars), 
    size = 7,
    fontface = "bold",
    vjust = 0
  ) +
  geom_text(
    aes(y = value_y, label = round(x50_norm, digits = 3)),
    size = 8,
    fontface = "bold"
  ) +
  geom_point(
    data = repair_norm_points,
    aes(
      x = Strain,
      y = x50_norm_rep,
      fill = Strain
    ),
    position = position_jitter(width = 0.3, height = 0),
    inherit.aes = FALSE,
    shape = 21,
    size = 2,
    stroke = 1,
    color = "black"
  ) +
  
  # Add a reference line at 1.0 (TS559 level)
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.8, alpha = 0.6) +
                  
  scale_fill_manual(values = strain_colors) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.1)), 
    limits = c(0, 10) # Let it auto-scale based on the slowest repairer
  ) +
  labs(
    #title = "Relative CPD Repair Efficiency",
    #subtitle = "Normalized to TS559",
    y = "<b>Relative x<sub>50</sub> Repair Time</b>"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    plot.title    = element_text(face = 'bold', size = 26, hjust = 0.5),
    plot.subtitle = element_text(size = 14, hjust = 0.5, face = "italic"),
    axis.title.y = element_markdown(size = 28, face = "bold"), 
    axis.text     = element_text(size = 23, face = 'bold', color = "black"),
    axis.text.x   = element_text(angle = 45, hjust = 1),
    axis.title.x = element_blank(),
    legend.position = "none",
    panel.border    = element_blank(),              
    axis.line       = element_line(color = "black", linewidth = 1), 
    panel.grid.minor = element_blank()
  )

print(plot_repair_bars)
# 3. Save the Plot
ggsave(
  filename = "slot_blot_repair/03_output/Normalized_Repair_x50_BarPlot.pdf",
  plot = plot_repair_bars,
  device = cairo_pdf, 
  units = "in",
  width = 16,
  height = 10
)

library(gt)

# ---------------------- SUPPLEMENTARY TABLE: REPAIR ----------------------
repair_table_data <- results %>%
  mutate(
    x50_mean = round(x50_strain, 1),
    x50_sem  = round(SE, 1),
    p_value = if_else(
      Strain == "TS559",
      NA_character_,
      sprintf("%.4f", pval)
    ),
    t_stat = round(t_stat, 2),
    df_actual = round(df_actual, 2),
    AIC_Single = if_else(is.infinite(AIC_single), "Inf", sprintf("%.1f", AIC_single)),
    AIC_Bi     = if_else(is.infinite(AIC_bi), "Inf", sprintf("%.1f", AIC_bi)),
    ModelUsed  = if_else(ModelUsed == "Bi-exponential", "Bi-exponential", "Single exponential")
  ) %>%
  dplyr::select(
    Strain,
    n_reps,
    x50_mean,
    x50_sem,
    p_value,
    stars,
    t_stat,
    df_actual,
    AIC_Single,
    AIC_Bi,
    ModelUsed
  )

pub_table_repair <- repair_table_data %>%
  gt() %>%
  tab_header(
    title = "Supplementary Table 2. CPD Repair Kinetics Parameters",
    subtitle = html("x<sub>50</sub> values computed from strain-level fitted repair curves; AIC from mean fits")
  ) %>%
  cols_label(
    Strain     = "Strain",
    n_reps     = "n (bio reps)",
    x50_mean   = html("x<sub>50</sub> mean (min)"),
    x50_sem    = html("x<sub>50</sub> SEM"),
    p_value    = html("<i>P</i> vs TS559"),
    stars      = "Sig.",
    t_stat     = html("<i>t</i>"),
    df_actual  = "df",
    AIC_Single = "AIC (single-exp)",
    AIC_Bi     = "AIC (bi-exp)",
    ModelUsed  = "Selected model"
  ) %>%
  fmt_missing(
    columns = everything(),
    missing_text = "NA"
  ) %>%
  tab_source_note(
    source_note = html(
      "x<sub>50</sub> values were calculated from fitted strain-level repair curves. SEM was derived from replicate-level x<sub>50</sub> values. Statistical comparisons to TS559 were performed using the original two-tailed t-test framework from the analysis script, with reported t statistics, degrees of freedom, and P values. Model selection was performed by AIC using fits to the mean repair curve for each strain; bi-exponential models were selected only when the AIC improved by >2 units relative to the single-exponential model."
    )
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_column_labels()
  )

print(pub_table_repair)

gtsave(
  pub_table_repair,
  "slot_blot_repair/03_output/Table_2_CPD_Repair_Kinetics.png"
)

print(pub_table_repair)

gtsave(
  pub_table_repair,
  "slot_blot_repair/03_output/Table_2_CPD_Repair_Kinetics.png"
)

# ==============================================================================
# 8. EXPORT COMPLETE CPD REPAIR STATISTICAL SUMMARY CSV
# ==============================================================================

# TS559 reference values
x50_ts_val <- results$x50_strain[results$Strain == "TS559"]

# Calculate replicate-level x50 descriptive statistics separately
rep_x50_summary <- rep_results %>%
  group_by(Strain) %>%
  summarise(
    n_reps_with_x50 = sum(!is.na(x50)),
    x50_rep_mean = mean(x50, na.rm = TRUE),
    x50_rep_median = median(x50, na.rm = TRUE),
    x50_rep_sd = sd(x50, na.rm = TRUE),
    x50_rep_sem = x50_rep_sd / sqrt(n_reps_with_x50),
    .groups = "drop"
  )


# ------------------------------------------------------------------------------
# Combine strain-level fit information with replicate-level statistics
# ------------------------------------------------------------------------------

repair_stats_csv <- results %>%
  
  left_join(
    rep_x50_summary,
    by = "Strain"
  ) %>%
  
  mutate(
    
    # Relative repair time compared with TS559
    x50_fold_change_vs_TS559 =
      x50_strain / x50_ts_val,
    
    x50_difference_vs_TS559 =
      x50_strain - x50_ts_val,
    
    # Difference between AIC values
    Delta_AIC_single_minus_bi =
      AIC_single - AIC_bi,
    
    # Clean model name
    Selected_model = case_when(
      ModelUsed == "Bi-exponential" ~ "Bi-exponential",
      ModelUsed == "Single Exponential" ~ "Single exponential",
      TRUE ~ NA_character_
    ),
    
    # Whether x50 was outside the fitted/root-finding range
    x50_status = case_when(
      x50_strain > 1000 ~ ">1000 min",
      is.na(x50_strain) ~ "Not determined",
      TRUE ~ "Determined"
    )
  ) %>%
  
  transmute(
    
    Strain = as.character(Strain),
    
    # --------------------------------------------------
    # Biological replicates
    # --------------------------------------------------
    
    n_reps = n_reps_with_x50,
    
    
    # --------------------------------------------------
    # x50 from strain-level fitted mean curve
    # --------------------------------------------------
    
    x50_strain_curve_min =
      round(x50_strain, 3),
    
    x50_status =
      x50_status,
    
    
    # --------------------------------------------------
    # Replicate-level x50 statistics
    # --------------------------------------------------
    
    x50_replicate_mean_min =
      round(x50_rep_mean, 3),
    
    x50_replicate_median_min =
      round(x50_rep_median, 3),
    
    x50_replicate_SD_min =
      round(x50_rep_sd, 3),
    
    x50_replicate_SEM_min =
      round(x50_rep_sem, 3),
    
    
    # --------------------------------------------------
    # Effect relative to TS559
    # --------------------------------------------------
    
    x50_difference_vs_TS559_min =
      round(x50_difference_vs_TS559, 3),
    
    x50_fold_change_vs_TS559 =
      round(x50_fold_change_vs_TS559, 4),
    
    
    # --------------------------------------------------
    # Statistical comparison with TS559
    # --------------------------------------------------
    
    p_value =
      pval,
    
    Significance =
      case_when(
        as.character(Strain) == "TS559" ~ NA_character_,
        TRUE ~ stars
      ),
    
    t_statistic =
      round(t_stat, 5),
    
    df =
      round(df_actual, 5),
    
    
    # --------------------------------------------------
    # Model selection
    # --------------------------------------------------
    
    AIC_single_exp =
      round(AIC_single, 3),
    
    AIC_bi_exp =
      round(AIC_bi, 3),
    
    Delta_AIC_single_minus_bi =
      round(Delta_AIC_single_minus_bi, 3),
    
    Selected_model =
      Selected_model,
    
    
    # --------------------------------------------------
    # Analysis metadata
    # --------------------------------------------------
    
    x50_definition =
      "Time at which fitted CPD signal reaches 50%",
    
    Statistical_test =
      if_else(
        as.character(Strain) == "TS559",
        NA_character_,
        "Two-sided comparison vs TS559"
      ),
    
    Model_selection_rule =
      "Bi-exponential selected only if AIC >2 units lower than single-exponential"
  )


# ------------------------------------------------------------------------------
# Export CSV
# ------------------------------------------------------------------------------

out_csv <-
  "slot_blot_repair/03_output/CPD_Repair_Complete_Statistics.csv"

readr::write_csv(
  repair_stats_csv,
  out_csv,
  na = "NA"
)

print(repair_stats_csv)

message(
  "CPD repair statistical summary saved to: ",
  out_csv
)



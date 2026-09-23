# ==============================================================================
# Script Name: 5-FOA Survival Assay (5 mM) - Box & Whisker Plot
# Project: Archaeal NER Manuscript
# Description: Calculates p-values (Mutants vs. TS559) via one-sided Welch test
#   based on a priori hypothesis of inc mutagenesis and visualizes median survival 
#   and variance in 5 mM 5-FOA.
#   Statistical testing uses log10-transformed data + ANOVA + Dunnett's test.
# ==============================================================================

library(ggplot2)
library(tidyverse)
library(ggtext)
library(emmeans)
library(gt)

# 1. SETUP ORDER AND COLORS ---------------------------------------------------

# Define order and colors:
strain_order <- c("TS559", "∆aXPB", "∆aXPD", "∆aXPF", "∆Eta",
                  "∆HAN",  "∆aRNase J", "∆PolB", "∆Fen1", "∆AP lyase", "∆m5C RNA Mtase")

strain_colors <- c(
  "TS559"          = "black", 
  "∆aXPB"          = "darkturquoise", 
  "∆aXPD"          = "palegreen4", 
  "∆aXPF"          = "gold1", 
  "∆HAN"           = "steelblue3", 
  "∆Eta"           = "plum",
  "∆aRNase J"      = "red2", 
  "∆PolB"          = "lightsalmon",
  "∆Fen1"       = "#D98B5F",
  "∆AP lyase"      = "mediumpurple3", 
  "∆m5C RNA Mtase" = "darkolivegreen4"
)

# 2. DATA LOADING AND STANDARDIZATION -----------------------------------------

# Read the 5-FOA data and normalize names
df <- read.csv("mutagenesis_assays/01_input/250912_5foa_data.csv") %>%
  mutate(
    Strain = stringr::str_trim(Strain),
    # Recode underscores to spaces
    Strain = dplyr::recode(Strain, 
                           "∆aRNase_J" = "∆aRNase J",
                           "∆AP_lyase" = "∆AP lyase",
                           "∆m5c_RNA_Mtase" = "∆m5C RNA Mtase"),
    Surv   = as.numeric(Surv)
  ) %>%
  drop_na(Strain, Surv) %>%
  mutate(
    Strain = factor(Strain, levels = strain_order),
    logSurv = log10(Surv + 1)
  )

# 3. CALCULATE P-VALUES AND SIGNIFICANCE STARS ---------------------------------

ts559_data <- df %>% filter(Strain == "TS559") %>% pull(logSurv)

sig_data <- df %>%
  filter(Strain != "TS559") %>%
  group_by(Strain) %>%
  summarise(
    p_val = t.test(
      logSurv,
      ts559_data,
      alternative = "greater",   #  one-sided test
      var.equal = FALSE          # Welch
    )$p.value,
    max_val = max(Surv),
    .groups = 'drop'
  ) %>%
  mutate(
    stars = case_when(
      p_val < 0.001 ~ "***",
      p_val < 0.01  ~ "**",
      p_val < 0.05  ~ "*",
      TRUE          ~ ""
    ),
    y_pos = max_val + 50
  )

# 4. SUMMARY STATISTICS FOR MEDIAN LABELS -------------------------------------

df_ss <- df %>%
  group_by(Strain) %>%
  summarise(median_surv = median(Surv), .groups = 'drop') %>%
  mutate(
    label_txt = sprintf("%.0f", median_surv),
    label_y = case_when(
      Strain %in% c("TS559", "∆Eta") ~ median_surv + 50, 
      Strain %in% c("∆aXPB", "∆aXPD") ~ median_surv + 90,
      Strain %in% c("∆aXPF") ~ median_surv + 60,
      TRUE                   ~ median_surv + 30 
    )
  )

# 5. VISUALIZATION -------------------------------------------------------------
x_labels <- c(
  "TS559" = "TS559",
  "∆Eta" = "∆Eta",
  "∆aXPB" = "∆aXPB",
  "∆aXPD" = "∆aXPD",
  "∆aXPF" = "∆aXPF",
  "∆HAN" = "∆HAN",
  "∆aRNase J" = "∆aRNase J",
  "∆PolB" = "∆PolB",
  "∆Fen1" = "∆Fen1",
  "∆AP lyase" = "∆AP lyase",
  "∆m5C RNA Mtase" = "∆m5C\nRNA Mtase"
)

foa_survival_plot <- ggplot(df, aes(x = Strain, y = Surv, fill = Strain)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, color = "black", linewidth = 0.8) +
  geom_jitter(aes(color = Strain), width = 0.15, size = 3, alpha = 0.7) +
  geom_text(
    data = df_ss,
    aes(x = Strain, y = label_y, label = label_txt),
    size = 7, fontface = "bold", vjust = 0.5, color = "black"
  ) +
  geom_text(
    data = sig_data,
    aes(x = Strain, y = y_pos, label = stars),
    size = 10, fontface = "bold", color = "black", inherit.aes = FALSE
  ) +
  scale_fill_manual(values = strain_colors) +
  scale_color_manual(values = strain_colors) +
  scale_x_discrete(labels = x_labels) +
  scale_y_continuous(
    limits = c(0, 1150),
    breaks = seq(0, 1000, 200),
    expand = c(0, 0)
  ) +
  labs(
    x = "",
    y = "5-FOA-resistant colonies <br><span style='font-weight:700;'>(per 10<sup>7</sup> cells)</span>"
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(face = "bold", size = 26, hjust = 0.5),
    plot.subtitle = element_text(size = 14, hjust = 0.5, face = "italic"),
    axis.title.y  = ggtext::element_markdown(size = 28, face = "bold"),
    axis.title.x  = element_text(face = "bold", size = 28),
    axis.text.y   = element_text(size = 23, face = "bold", color = "black"),
    axis.text.x   = element_text(
      size = 23,
      face = "bold",
      color = "black",
      angle = 45,
      hjust = 1,
      lineheight = 0.9
    ),
    legend.position = "none",
    panel.border    = element_blank(),
    axis.line       = element_line(color = "black", linewidth = 1),
    panel.grid.minor = element_blank()
  )

print(foa_survival_plot)

# Save as PDF
ggsave("mutagenesis_assays/03_output/5foa_survival_boxplot.pdf", 
       plot = foa_survival_plot, 
       device = cairo_pdf, 
       width = 16, 
       height = 10)

# 6. EXPORT STATISTICAL SUMMARY CSV + SUPPLEMENTARY TABLE ----------------------

# Recalculate full Welch statistics
ts559_data <- df %>%
  dplyr::filter(Strain == "TS559") %>%
  dplyr::pull(logSurv)

foa_stats <- df %>%
  dplyr::group_by(Strain) %>%
  dplyr::summarise(
    n_reps = dplyr::n(),
    
    mean_surv = mean(Surv, na.rm = TRUE),
    median_surv = median(Surv, na.rm = TRUE),
    sem_surv = sd(Surv, na.rm = TRUE) / sqrt(n_reps),
    
    stats_obj = list({
      x <- logSurv[!is.na(logSurv)]
      
      if (as.character(dplyr::first(Strain)) == "TS559" ||
          length(x) < 2 ||
          length(ts559_data) < 2) {
        NULL
      } else {
        tryCatch(
          t.test(
            x,
            ts559_data,
            alternative = "greater",
            var.equal = FALSE
          ),
          error = function(e) NULL
        )
      }
    }),
    
    .groups = "drop"
  ) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    p_val = ifelse(is.null(stats_obj), NA_real_, stats_obj$p.value),
    
    t_stat = ifelse(
      is.null(stats_obj),
      NA_real_,
      unname(stats_obj$statistic)
    ),
    
    df = ifelse(
      is.null(stats_obj),
      NA_real_,
      unname(stats_obj$parameter)
    ),
    
    stars = dplyr::case_when(
      Strain == "TS559" ~ "",
      p_val < 0.001 ~ "***",
      p_val < 0.01  ~ "**",
      p_val < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(-stats_obj)

# CSV export
final_csv_foa <- foa_stats %>%
  dplyr::mutate(
    mean_surv = round(mean_surv, 2),
    median_surv = round(median_surv, 2),
    sem_surv = round(sem_surv, 2),
    p_val = format.pval(p_val, digits = 3),
    Significance = dplyr::if_else(stars == "" | is.na(stars), "ns", stars)
  ) %>%
  dplyr::select(
    Strain,
    n_reps,
    mean_surv,
    median_surv,
    sem_surv,
    p_val,
    t_stat,
    df,
    Significance
  )

write.csv(
  final_csv_foa,
  "mutagenesis_assays/03_output/5foa_survival_stats.csv",
  row.names = FALSE
)

print("--- 5-FOA Survival Assay Statistical Summary ---")
print(final_csv_foa)

# ---------------------- SUPPLEMENTARY TABLE: 5-FOA ----------------------

foa_table_data <- foa_stats %>%
  dplyr::mutate(
    mean_surv = round(mean_surv, 1),
    median_surv = round(median_surv, 1),
    sem_surv = round(sem_surv, 1),
    
    p_val = dplyr::if_else(
      Strain == "TS559",
      NA_character_,
      sprintf("%.4f", p_val)
    ),
    
    t_stat = round(t_stat, 2),
    df = round(df, 2)
  ) %>%
  dplyr::select(
    Strain,
    n_reps,
    mean_surv,
    median_surv,
    sem_surv,
    p_val,
    t_stat,
    df,
    stars
  )

pub_table_foa <- foa_table_data %>%
  gt() %>%
  tab_header(
    title = "Supplementary Table X. 5-FOA Resistance Mutagenesis Assay",
    subtitle = html("5-FOA-resistant colonies quantified per 10<sup>7</sup> cells")
  ) %>%
  cols_label(
    Strain      = "Strain",
    n_reps      = "n (bio reps)",
    
    mean_surv   = html("Mean colonies<br>(per 10<sup>7</sup> cells)"),
    
    median_surv = html("Median colonies<br>(per 10<sup>7</sup> cells)"),
    
    sem_surv    = "SEM",
    
    p_val       = html("<i>P</i> vs TS559"),
    
    t_stat      = html("Welch’s <i>t</i>"),
    
    df          = "df",
    
    stars       = "Sig."
  ) %>%
  fmt_missing(
    columns = everything(),
    missing_text = "NA"
  ) %>%
  tab_source_note(
    source_note = html(
      "Summary of 5-FOA-resistance mutagenesis assay parameters. Resistant colonies were quantified per 10<sup>7</sup> cells. 
      Statistical comparisons to TS559 were performed on log<sub>10</sub>(colonies + 1)-transformed values using one-sided Welch’s t-tests based on the a priori hypothesis of increased mutagenesis in repair-deficient strains. 
      Exact P values, Welch’s t statistics, and degrees of freedom are reported."
    )
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_column_labels()
  )

print(pub_table_foa)

gtsave(
  pub_table_foa,
  "mutagenesis_assays/03_output/Table_X_5FOA_Mutagenesis.png"
)

# ==============================================================================
# 6. EXPORT COMPLETE STATISTICAL SUMMARY CSV
# ==============================================================================

# TS559 reference data on the log10-transformed scale
ts559_data <- df %>%
  dplyr::filter(Strain == "TS559") %>%
  dplyr::pull(logSurv)

# TS559 reference values on the original scale
ts559_mean <- df %>%
  dplyr::filter(Strain == "TS559") %>%
  dplyr::summarise(mean_surv = mean(Surv, na.rm = TRUE)) %>%
  dplyr::pull(mean_surv)

ts559_median <- df %>%
  dplyr::filter(Strain == "TS559") %>%
  dplyr::summarise(median_surv = median(Surv, na.rm = TRUE)) %>%
  dplyr::pull(median_surv)


# ------------------------------------------------------------------------------
# Calculate descriptive statistics and Welch's t-test statistics
# ------------------------------------------------------------------------------

foa_stats <- df %>%
  dplyr::group_by(Strain) %>%
  dplyr::summarise(
    
    # Sample size
    n_reps = dplyr::n(),
    
    # Descriptive statistics on original scale
    mean_surv   = mean(Surv, na.rm = TRUE),
    median_surv = median(Surv, na.rm = TRUE),
    sd_surv     = sd(Surv, na.rm = TRUE),
    sem_surv    = sd_surv / sqrt(n_reps),
    
    # Descriptive statistics on log10-transformed scale
    mean_log10_surv = mean(logSurv, na.rm = TRUE),
    
    # Statistical comparison with TS559
    stats_obj = list({
      
      x <- logSurv[!is.na(logSurv)]
      
      if (
        as.character(dplyr::first(Strain)) == "TS559" ||
        length(x) < 2 ||
        length(ts559_data) < 2
      ) {
        
        NULL
        
      } else {
        
        tryCatch(
          t.test(
            x,
            ts559_data,
            alternative = "greater",
            var.equal = FALSE,
            conf.level = 0.95
          ),
          error = function(e) NULL
        )
      }
    }),
    
    .groups = "drop"
  ) %>%
  
  dplyr::rowwise() %>%
  
  dplyr::mutate(
    
    # Exact p-value
    p_value = ifelse(
      is.null(stats_obj),
      NA_real_,
      stats_obj$p.value
    ),
    
    # Welch's t statistic
    t_statistic = ifelse(
      is.null(stats_obj),
      NA_real_,
      unname(stats_obj$statistic)
    ),
    
    # Welch-Satterthwaite degrees of freedom
    df = ifelse(
      is.null(stats_obj),
      NA_real_,
      unname(stats_obj$parameter)
    ),
    
    # Confidence interval returned by one-sided Welch test
    conf_low = ifelse(
      is.null(stats_obj),
      NA_real_,
      stats_obj$conf.int[1]
    ),
    
    conf_high = ifelse(
      is.null(stats_obj),
      NA_real_,
      stats_obj$conf.int[2]
    ),
    
    # Effect relative to TS559 on original scale
    mean_difference_vs_TS559 =
      mean_surv - ts559_mean,
    
    median_difference_vs_TS559 =
      median_surv - ts559_median,
    
    fold_change_mean_vs_TS559 =
      mean_surv / ts559_mean,
    
    fold_change_median_vs_TS559 =
      median_surv / ts559_median,
    
    # Significance
    significance = dplyr::case_when(
      as.character(Strain) == "TS559" ~ NA_character_,
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      TRUE            ~ "ns"
    )
  ) %>%
  
  dplyr::ungroup() %>%
  dplyr::select(-stats_obj)


# ------------------------------------------------------------------------------
# Prepare final CSV
# ------------------------------------------------------------------------------

foa_stats_csv <- foa_stats %>%
  
  dplyr::transmute(
    
    Strain = as.character(Strain),
    
    # Replicates
    n_reps = n_reps,
    
    # Descriptive statistics
    Mean_colonies_per_1e7_cells   = round(mean_surv, 3),
    Median_colonies_per_1e7_cells = round(median_surv, 3),
    SD_colonies                    = round(sd_surv, 3),
    SEM_colonies                   = round(sem_surv, 3),
    
    # Transformed data used for statistical testing
    Mean_log10_colonies_plus_1 =
      round(mean_log10_surv, 5),
    
    # Effect relative to TS559
    Mean_difference_vs_TS559 =
      round(mean_difference_vs_TS559, 3),
    
    Median_difference_vs_TS559 =
      round(median_difference_vs_TS559, 3),
    
    Mean_fold_change_vs_TS559 =
      round(fold_change_mean_vs_TS559, 4),
    
    Median_fold_change_vs_TS559 =
      round(fold_change_median_vs_TS559, 4),
    
    # Welch's t-test
    p_value = p_value,
    
    Significance = significance,
    
    Welch_t = round(t_statistic, 5),
    
    Welch_df = round(df, 5),
    
    One_sided_95CI_lower_log10_difference =
      round(conf_low, 5),
    
    One_sided_95CI_upper_log10_difference =
      round(conf_high, 5),
    
    # Statistical method
    Transformation =
      "log10(colonies + 1)",
    
    Statistical_test =
      dplyr::if_else(
        Strain == "TS559",
        NA_character_,
        "One-sided Welch t-test vs TS559"
      ),
    
    Alternative_hypothesis =
      dplyr::if_else(
        Strain == "TS559",
        NA_character_,
        "Mutant > TS559"
      )
  )


# ------------------------------------------------------------------------------
# Export CSV
# ------------------------------------------------------------------------------

out_csv_foa <-
  "mutagenesis_assays/03_output/5FOA_Complete_Statistics.csv"

readr::write_csv(
  foa_stats_csv,
  out_csv_foa,
  na = "NA"
)

print(foa_stats_csv)

message(
  "5-FOA statistical summary saved to: ",
  out_csv_foa
)
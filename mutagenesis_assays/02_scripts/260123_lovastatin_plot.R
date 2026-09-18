# ==============================================================================
# Script Name: Lovastatin Survival Assay - Box & Whisker Plot
# Project: Archaeal NER Manuscript
# Description: Calculates p-values (Mutants vs. TS559) and visualizes (median)  
#              survival trends and variance using a boxplot.
#              Statistical testing uses log10-transformed data + one-sided
#              Welch's t-tests (mutant > TS559).
# ==============================================================================

library(ggplot2)
library(tidyverse)
library(ggtext)
library(gt)

# 1. DATA LOADING AND STANDARDIZATION -----------------------------------------

# Define order and colors:
strain_order <- c("TS559", "∆aXPB", "∆aXPD", "∆aXPF", 
                  "∆Eta", "∆HAN", "∆aRNase J", "∆PolB", "∆Fen1", "∆AP lyase", "∆m5C RNA Mtase")

strain_colors <- c(
  "TS559"          = "black", 
  "∆aXPB"          = "darkturquoise", 
  "∆aXPD"          = "palegreen4", 
  "∆aXPF"          = "gold1", 
  "∆HAN"           = "steelblue3", 
  "∆Eta"           = "plum",
  "∆aRNase J"      = "red2", 
  "∆PolB"          = "lightsalmon",
  "∆Fen1"           = "#D98B5F",
  "∆AP lyase"      = "mediumpurple3", 
  "∆m5C RNA Mtase" = "darkolivegreen4"
)

# Load the data and normalize strain names 
df <- read.csv("mutagenesis_assays/01_input/250326_lova_data.csv") %>%
  mutate(
    Strain = stringr::str_trim(Strain),
    Strain = dplyr::recode(
      Strain,
      "∆aRNase_J" = "∆aRNase J",
      "∆m5c_RNA_Mtase" = "∆m5C RNA Mtase",
      "∆AP_lyase" = "∆AP lyase"
    ),
    Surv = as.numeric(Surv)
  ) %>%
  drop_na(Strain, Surv) %>%
  mutate(
    Strain = factor(Strain, levels = strain_order),
    logSurv = log10(Surv + 1)
  )

# 2. CALCULATE P-VALUES AND SIGNIFICANCE STARS --------------------------------

ts559_data <- df %>%
  filter(Strain == "TS559") %>%
  pull(logSurv)

# Perform one-sided Welch t-tests on log10-transformed data
sig_data <- df %>%
  filter(Strain != "TS559") %>%
  group_by(Strain) %>%
  summarise(
    p_val = t.test(
      logSurv,
      ts559_data,
      alternative = "greater",
      var.equal = FALSE
    )$p.value,
    max_val = max(Surv),
    .groups = "drop"
  ) %>%
  mutate(
    stars = case_when(
      p_val < 0.001 ~ "***",
      p_val < 0.01  ~ "**",
      p_val < 0.05  ~ "*",
      TRUE          ~ ""
    ),
    y_pos = max_val + 10
  )

# 3. SUMMARY STATISTICS FOR MEDIAN LABELS -------------------------------------

df_ss <- df %>%
  group_by(Strain) %>%
  summarise(median_surv = median(Surv), .groups = "drop") %>%
  mutate(
    label_txt = sprintf("%.0f", median_surv),
    label_y = case_when(
      Strain %in% c("∆aXPB") ~ median_surv - 6,
      Strain %in% c("∆Eta", "∆HAN") ~ median_surv + 7,
      Strain %in% c("∆PolB", "∆aXPD", "∆aXPF", "∆aRNase J") ~ median_surv + 6,
      Strain %in% c("TS559", "∆5mC RNA Mtase", "∆AP lyase") ~ median_surv + 15, 
      TRUE ~ median_surv + 7
    )
  )

# 4. VISUALIZATION -------------------------------------------------------------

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

lova_survival_plot <- ggplot(df, aes(x = Strain, y = Surv, fill = Strain)) +
  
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
  scale_y_continuous(
    limits = c(0, 200),
    breaks = seq(0, 210, 25),
    expand = c(0, 0)
  ) +
  scale_x_discrete(labels = x_labels) +
  
  labs(
    x = "", 
    y = "Lovastatin-resistant colonies <br><span style='font-weight:700;'>(per 10<sup>6</sup> cells)</span>"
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
      hjust = 1
    ),
    legend.position = "none",
    panel.border = element_blank(),              
    axis.line = element_line(color = "black", linewidth = 1),  
    panel.grid.minor = element_blank()
  )

print(lova_survival_plot)

ggsave(
  "mutagenesis_assays/03_output/lovastatin_survival.pdf", 
  plot = lova_survival_plot, 
  device = cairo_pdf, 
  width = 16, 
  height = 10
)


# 5. EXPORT STATISTICAL SUMMARY CSV + SUPPLEMENTARY TABLE ----------------------

# Recalculate stats with full Welch t-test output
ts559_data <- df %>%
  dplyr::filter(Strain == "TS559") %>%
  dplyr::pull(logSurv)

lova_stats <- df %>%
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
    t_stat = ifelse(is.null(stats_obj), NA_real_, unname(stats_obj$statistic)),
    df = ifelse(is.null(stats_obj), NA_real_, unname(stats_obj$parameter)),
    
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
final_csv <- lova_stats %>%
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
  final_csv,
  "mutagenesis_assays/03_output/lova_survival_stats.csv",
  row.names = FALSE
)

print(final_csv)

# Supplementary table
lova_table_data <- lova_stats %>%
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

pub_table_lova <- lova_table_data %>%
  gt() %>%
  tab_header(
    title = "Supplementary Table X. Lovastatin-Resistance Mutagenesis Assay",
    subtitle = html("Lovastatin-resistant colonies quantified per 10<sup>6</sup> cells")
  ) %>%
  cols_label(
    Strain      = "Strain",
    n_reps      = "n (bio reps)",
    mean_surv   = html("Mean colonies<br>(per 10<sup>6</sup> cells)"),
    median_surv = html("Median colonies<br>(per 10<sup>6</sup> cells)"),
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
      "Summary of lovastatin-resistance mutagenesis assay parameters. Resistant colonies were quantified per 10<sup>6</sup> cells. 
      Statistical comparisons to TS559 were performed on log<sub>10</sub>(colonies + 1)-transformed values using one-sided Welch’s t-tests based on the a priori hypothesis of increased mutagenesis in repair-deficient strains. 
      Exact P values, Welch’s t statistics, and degrees of freedom are reported."
    )
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_column_labels()
  )

print(pub_table_lova)

gtsave(
  pub_table_lova,
  "mutagenesis_assays/03_output/Table_X_Lovastatin_Mutagenesis.png"
)

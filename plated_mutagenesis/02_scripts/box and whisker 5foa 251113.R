# ==============================================================================
# Script Name: 5-FOA Survival Assay (5 mM) - Box & Whisker Plot
# Project: Archaeal NER Manuscript
# Description: Calculates p-values (Mutants vs. TS559) and visualizes median survival 
#              and variance in 5 mM 5-FOA. 
# ==============================================================================

library(ggplot2)
library(tidyverse)

# 1. SETUP ORDER AND COLORS ---------------------------------------------------


# Updated order to include all strains present in the 5-FOA dataset
strain_order <- c("TS559", "∆aXPB", "∆aXPD", "∆aXPF", 
                  "∆HAN", "∆Eta", "∆aRNase J", "∆PolB", "∆AP lyase", "∆5mC RNA Mtase")

# Manually set strain order and colors
strain_order <- c("TS559", "∆Eta", "∆aXPB", "∆aXPD", "∆aXPF", 
                  "∆HAN", "∆aRNase J", "∆PolB", "∆AP lyase", "∆5mC RNA Mtase")


strain_colors <- c(
  "TS559"          = "black", 
  "∆aXPB"          = "darkturquoise", 
  "∆aXPD"          = "palegreen4", 
  "∆aXPF"          = "gold1", 
  "∆HAN"           = "steelblue3", 
  "∆Eta"           = "plum",
  "∆aRNase J"      = "coral1", 
  "∆PolB"          = "lightsalmon",
  "∆AP lyase"      = "mediumpurple4", 
  "∆5mC RNA Mtase" = "darkolivegreen4"
)

# 2. DATA LOADING AND STANDARDIZATION -----------------------------------------

# Read the 5-FOA data and normalize names
df <- read.csv("plated_mutagenesis/01_input/250912_5foa_data.csv") %>%
  mutate(
    Strain = stringr::str_trim(Strain),
    # Recode underscores to spaces
    Strain = dplyr::recode(Strain, 
                           "∆aRNase_J" = "∆aRNase J",
                           "∆AP_lyase" = "∆AP lyase",
                           "∆5mc_RNA_Mtase" = "∆5mC RNA Mtase"),
    Surv   = as.numeric(Surv)
  ) %>%
  drop_na(Strain, Surv) %>%
  mutate(Strain = factor(Strain, levels = strain_order))

# 3. CALCULATE P-VALUES AND SIGNIFICANCE STARS ---------------------------------

ts559_data <- df %>% filter(Strain == "TS559") %>% pull(Surv)

# Perform t-tests vs WT and assign stars
sig_data <- df %>%
  filter(Strain != "TS559") %>%
  group_by(Strain) %>%
  summarise(
    p_val = t.test(Surv, ts559_data)$p.value,
    max_val = max(Surv),
    .groups = 'drop'
  ) %>%
  mutate(
    stars = case_when(
      p_val < 0.001 ~ "***",
      p_val < 0.01  ~ "**",
      p_val < 0.05  ~ "*",
      TRUE          ~ "" # Leave blank if not significant
    ),
    # Increase offset (50) for stars because data goes up to 1000
    y_pos = max_val + 50 
  )

# 4. SUMMARY STATISTICS FOR MEDIAN LABELS -------------------------------------

df_ss <- df %>%
  group_by(Strain) %>%
  summarise(median_surv = median(Surv), .groups = 'drop') %>%
  mutate(
    label_txt = sprintf("%.0f", median_surv),
    # Adjusted label positioning for the higher 5-FOA scale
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
  "∆AP lyase" = "∆AP lyase",
  "∆5mC RNA Mtase" = "∆5mC\nRNA Mtase"
)

foa_survival_plot <- ggplot(df, aes(x = Strain, y = Surv, fill = Strain)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = "black", linewidth = 0.8) +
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
    y = "Survival Count<br><span style='font-weight:700;'>(per 10<sup>7</sup> cells)</span>"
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
# Display
print(foa_survival_plot)

# Save as publication-quality PDF
ggsave("plated_mutagenesis/03_output/5foa_survival_boxplot.pdf", 
       plot = foa_survival_plot, 
       device = cairo_pdf, 
       width = 16, 
       height = 10)

# 6. EXPORT STATISTICAL SUMMARY CSV --------------------------------------------

# 1. Calculate Mean and SEM for all strains
df_stats_foa <- df %>%
  group_by(Strain) %>%
  summarise(
    Avg_Survival = mean(Surv),
    SEM = sd(Surv) / sqrt(n()),
    .groups = 'drop'
  )

# 2. Prepare significance data (including TS559 as "ns")
# Using dplyr::select to prevent conflicts with MASS
sig_summary_foa <- sig_data %>%
  dplyr::select(Strain, p_val, stars) %>%
  add_row(Strain = factor("TS559", levels = strain_order), p_val = 1, stars = "ns")

# 3. Merge, format, and final selection
final_csv_foa <- df_stats_foa %>%
  left_join(sig_summary_foa, by = "Strain") %>%
  mutate(
    Avg_Survival = round(Avg_Survival, 2),
    SEM = round(SEM, 2),
    p_val = format.pval(p_val, digits = 3),
    # If stars is empty (p > 0.05), label as ns
    Significance = if_else(stars == "" | is.na(stars), "ns", stars)
  ) %>%
  dplyr::select(Strain, Avg_Survival, SEM, p_val, Significance)

# 4. Save to CSV
write.csv(final_csv_foa, "plated_mutagenesis/03_output/5foa_survival_stats.csv", row.names = FALSE)

# Preview in console
print("--- 5-FOA Survival Assay Statistical Summary ---")
print(final_csv_foa)

# ==============================================================================
# Script Name: Lovastatin Survival Assay - Box & Whisker Plot
# Project: Archaeal NER Manuscript
# Description: Calculates p-values (Mutants vs. WT) and visualizes survival 
#              variance using a publication-quality boxplot.
# ==============================================================================

library(ggplot2)
library(tidyverse)

# 1. DATA LOADING AND STANDARDIZATION -----------------------------------------

# Define order and colors:
strain_order <- c("TS559", "∆aXPB", "∆aXPD", "∆aXPF", 
                  "∆HAN","∆Eta", "∆aRNase J", "∆PolB")

strain_colors <- c(
  "TS559"     = "black", 
  "∆aXPB"     = "darkturquoise", 
  "∆aXPD"     = "palegreen4", 
  "∆aXPF"     = "gold1", 
  "∆HAN"      = "steelblue3",
  "∆Eta"      = "plum",
  "∆aRNase J" = "coral1", 
  "∆PolB"     = "lightsalmon"
)
# Load the data and normalize strain names to ensure they match our factor order
df <- read.csv("plated_mutagenesis/01_input/250326_lova_data.csv") %>%
  mutate(
    Strain = stringr::str_trim(Strain),
    # Ensure the CSV names match your requested order names exactly
    Strain = dplyr::recode(Strain, "∆aRNase_J" = "∆aRNase J"),
    Surv   = as.numeric(Surv)
  ) %>%
  drop_na(Strain, Surv) %>%
  # THIS LINE ENFORCES THE ORDER
  mutate(Strain = factor(Strain, levels = strain_order))

# 2. CALCULATE P-VALUES AND SIGNIFICANCE STARS ---------------------------------
ts559_data <- df %>% filter(Strain == "TS559") %>% pull(Surv)

# Perform t-tests and assign stars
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
      TRUE          ~ ""
    ),
    # Position stars slightly above the highest point in each group
    y_pos = max_val + 10 
  )

# 3. SUMMARY STATISTICS FOR MEDIAN LABELS -------------------------------------
df_ss <- df %>%
  group_by(Strain) %>%
  summarise(median_surv = median(Surv), .groups = 'drop') %>%
  mutate(
    label_txt = sprintf("%.0f", median_surv),
    # Use Case-When for specific positioning logic
    label_y = case_when(
      # Strains where you want the 1.5x multiplier
      Strain %in% c("∆aXPB") ~ median_surv +6,
      Strain %in% c("∆PolB", "∆aXPD", "∆aXPF", "∆aRNase J") ~ median_surv + 8,
      Strain %in% c("TS559") ~ median_surv + 15, 
      TRUE ~ median_surv + 7
    )
  )

# 4. VISUALIZATION -------------------------------------------------------------
lova_survival_plot <- ggplot(df, aes(x = Strain, y = Surv, fill = Strain)) +
  
  # Boxplot & Jitter
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = "black", linewidth = 0.8) +
  geom_jitter(aes(color = Strain), width = 0.15, size = 3, alpha = 0.7) +
  
  # Median Labels (Numeric)
  geom_text(data = df_ss, aes(x = Strain, y = label_y, label = label_txt),
            size = 7, fontface = "bold", vjust = 01, color = "black") +
  
  # Significance Stars (Added layer)
  geom_text(data = sig_data, aes(x = Strain, y = y_pos, label = stars),
            size = 8, fontface = "bold", color = "black", inherit.aes = FALSE) +
  
  # Scales
  scale_fill_manual(values = strain_colors) +
  scale_color_manual(values = strain_colors) +
  scale_y_continuous(limits = c(0, 200), breaks = seq(0, 175, 25), expand = c(0, 0)) +
  
  # Labels
  labs(
    title = bquote(bold("Lovastatin Survival (3 \u03BCM) per Million Cells")),
    subtitle = "Significance relative to WT (TS559): *p < 0.05, **p < 0.01, ***p < 0.001",
    x = "", 
    y = "Survival Count"
  ) +
  
  # High-Impact Theme
  theme_minimal() +
  theme(
    plot.title    = element_text(face = 'bold', size = 22, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5, face = "italic"),
    axis.title    = element_text(face = 'bold', size = 24),
    axis.text     = element_text(size = 20, face = 'bold', color = "black"),
    axis.text.x   = element_text(angle = 45, hjust = 1),
    legend.position = "none", # Legend hidden because X-axis labels are clear
    panel.border  = element_rect(colour = "black", fill = NA, linewidth = 1.2),
    panel.grid.minor = element_blank()
  )

print(lova_survival_plot)

ggsave("plated_mutagenesis/03_output/lovastatin_survival.pdf", 
       plot = lova_survival_plot, 
       device = cairo_pdf, 
       width = 16, 
       height = 10)
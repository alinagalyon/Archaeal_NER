# ==============================================================================
# Script Name: UV Survival Analysis - ΔNER Strains
# Project: UV Sensitivity Publication
# Date: 2026-01-23
# Description: This script processes UV survival data, calculates summary 
#              statistics (Mean, SE), and generates a multi-panel facet plot 
#              comparing the TS559 control against various mutant strains
#              using the raw data (unfitted curve).
# ==============================================================================

# Load required libraries
library(ggplot2)    # Visualization
library(dplyr)      # Data manipulation
library(tidyverse)  # Collection of R packages for data science
library(ggh4x)      # Extended facets and guide utilities

# 1. DATA LOADING AND CLEANING -------------------------------------------------

# Import compiled UV survival data
df <- read.csv("UV_sensitivity/∆NER/01_input/250923_compiled_uvsurvival_NER.csv")

# Remove rows with missing values
df <- df %>% na.omit() 

# 2. DATA AGGREGATION & STATISTICS ---------------------------------------------

# Define the biological order for strains in the analysis
strain_order <- c("TS559", "aXPB", "aXPD", "aXPF", "HAN", "Eta", "aRNase_J", "PolB")

df_ss <- df %>% 
  # Set Strain as factor to maintain specific plotting order
  mutate(Strain = factor(Strain, levels = strain_order)) %>%
  group_by(UV, Strain) %>% 
  # Calculate summary stats (Converting survival to percentage)
  summarise(mean_surv = mean(Avg_surv * 100),
            sd_surv   = sd(Avg_surv * 100),
            n_surv    = n(),
            se_surv   = (sd_surv / sqrt(n_surv)),
            UL        = (mean_surv + se_surv), # Upper Limit for error ribbon
            LL        = (mean_surv - se_surv), # Lower Limit for error ribbon
            .groups   = 'drop')

# 3. FACET PREPARATION ---------------------------------------------------------
# Goal: Duplicate the control (TS559) data across every facet for direct comparison

# Identify all mutant strains
mutants <- df_ss %>% filter(Strain != "TS559") %>% distinct(Strain) %>% pull(Strain)

# Create a faceted dataframe: 
# Combine the mutants (each assigned to their own facet) with the control 
# (duplicated across all mutant facets)
df_facets <- bind_rows(
  df_ss %>% filter(Strain != "TS559") %>% mutate(Facet = Strain),
  df_ss %>% filter(Strain == "TS559") %>% crossing(Facet = mutants)
)

# Create custom labels for facet headers using the Delta (Δ) symbol
facet_labels <- setNames(
  # gsub replaces the underscore "_" with a space " " in the mutant names
  paste0("TS559 vs \u2206", gsub("_", " ", mutants)), 
  mutants
)


# 4. DATA VISUALIZATION --------------------------------------------------------

uv_sens_plot <- ggplot(df_facets, aes(x = UV, y = mean_surv, color = Strain, fill = Strain, group = Strain)) +
  # Add individual points and connecting lines
  geom_point(size = 1.5, alpha = 0.8) +
  geom_line() +
  
  # Add Standard Error (SE) ribbons for confidence intervals
  geom_ribbon(aes(ymin = LL, ymax = UL), alpha = 0.35, show.legend = FALSE, color = NA) +
  
  # Define custom color palette for strains
  scale_color_manual(
    breaks = strain_order,
    values = c("black", "darkturquoise", "palegreen4", "gold1", 
               "steelblue3", "plum", "coral1", "lightsalmon"),
    labels = c("TS559", "\u2206aXPB", "\u2206aXPD", "\u2206aXPF", 
               "\u2206HAN", "\u2206Eta", "\u2206aRNase J", "\u2206PolB")
  ) +
  scale_fill_manual(breaks = strain_order,
                    values = c("black", "darkturquoise", "palegreen4", "gold1", 
                               "steelblue3", "plum", "coral1", "lightsalmon")) +
  
  # Labeling and Titles
  labs(title = "UV Sensitivity: TS559 vs putative ΔNER strains",
       y = "% Survival",
       x = expression(bold("UV Dose (J/m"^"2"*")"))) + 
  
  # Formatting Theme
  theme_minimal(base_size = 16) +
  theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
        axis.title    = element_text(face = "bold"),
        axis.text     = element_text(face = "bold", color = "black"),
        legend.position = "none",
        strip.text    = element_text(face = "bold", size = 16),
        panel.border  = element_rect(colour = "black", fill = NA, size = 1)) +
  
  # Axis Scales
  scale_x_continuous(breaks = seq(0, 90, 10)) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 105)) +
  
  # Faceting: 2 columns, using the custom Delta labels
  facet_wrap(~ Facet, ncol = 2, labeller = labeller(Facet = facet_labels))

# Display plot
print(uv_sens_plot)

# 5. EXPORT---------------------------------------------------------
ggsave("UV_sensitivity/∆NER/03_output/UV_RawSurvival_Plot.pdf", 
       plot = uv_sens_plot, 
       device = cairo_pdf, 
       width = 12, 
       height = 10)

  
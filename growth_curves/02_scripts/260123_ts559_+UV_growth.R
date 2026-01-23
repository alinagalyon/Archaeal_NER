# ==============================================================================
# Script Name: TS559 +/- UV Growth Curve Analysis
# Project: Archaeal NER Manuscript
# Description: Compares growth rates of TS559 under control (no UV) and 
#              experimental (+ UV) conditions.
# ==============================================================================

library(ggplot2)
library(tidyverse)

# 1. DATA LOADING AND CLEANING -------------------------------------------------
df <- read.csv("growth_curves/01_input/TS559_UV_growth_85C.csv") %>%
  na.omit() # Fixed: removed 'data' argument which causes errors in pipes

# 2. DATA AGGREGATION & STATISTICS ---------------------------------------------
df_ss <- df %>% 
  group_by(Sample, Hour) %>% # Grouping by Sample and Hour for mean trends
  summarise(
    mean_OD = mean(OD),
    sd_OD   = sd(OD),
    n_OD    = n(),       # Dynamic n() calculation for accuracy
    se_OD   = sd_OD / sqrt(n_OD),
    UL      = mean_OD + se_OD,
    LL      = mean_OD - se_OD,
    .groups = 'drop'
  ) %>%
  # Factoring 'Sample' to ensure legend order (Control first, then UV)
  mutate(Sample = factor(Sample, levels = c("no_UV", "UV")))

# 3. VISUALIZATION -------------------------------------------------------------

# Define cleaner labels for publication
legend_labels <- c("no_UV" = "Control (-UV)", "UV" = "Irradiated (+UV)")

uv_growth_plot <- ggplot(df_ss, aes(x = Hour, y = mean_OD, color = Sample, fill = Sample, group = Sample)) +
  
  # Standard Error Ribbons (from raw stats)
  geom_ribbon(aes(ymin = LL, ymax = UL), alpha = 0.3, color = NA, show.legend = FALSE) +
  
  # Smoothed Growth Curves with 95% Confidence Intervals
  geom_smooth(method = "loess", se = TRUE, level = 0.95, linewidth = 1.5, na.rm = TRUE) +
  
  # Manual Aesthetics
  scale_color_manual(values = c("black", "darkgrey"), labels = legend_labels) +
  scale_fill_manual(values = c("black", "darkgrey"), labels = legend_labels) +
  
  # Axis Scaling (Matching your specific breaks/limits)
  scale_x_continuous(breaks = seq(0, 16, 1)) +
  scale_y_continuous(
    breaks = c(0.01, 0.1, 1.0, 1.5), 
    limits = c(0.01, 1.7), 
    expand = c(0,0),
    minor_breaks = seq(0.05, 1.7, 0.1)
  ) +
  
  # Titles and Labels
  labs(
    title = bquote(bold("TS559 +/- 70 J/m"^"2"*" UV Growth Curves")),
    y = expression(bold("OD"["600"])),
    x = bquote(bold('Hour'))
  ) +
  
  # Publication Theme
  theme_minimal() +
  theme(
    plot.title    = element_text(face = 'bold', size = 30, hjust = 0.5),
    axis.title    = element_text(face = 'bold', size = 30),
    axis.text     = element_text(size = 18, face = 'bold', color = "black"),
    legend.title  = element_blank(),
    legend.text   = element_text(face = 'bold', size = 20),
    legend.position = "right",
    panel.border  = element_rect(colour = "black", fill = NA, linewidth = 1.5),
    panel.grid.minor = element_line(color = "grey95") 
  )

# Display plot
print(uv_growth_plot)

ggsave("growth_curves/03_output/TS559_plusUV_growth.pdf", 
       plot = uv_growth_plot, 
       device = cairo_pdf, 
       width = 16, 
       height = 10)

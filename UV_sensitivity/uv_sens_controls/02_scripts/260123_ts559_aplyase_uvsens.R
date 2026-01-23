# ==============================================================================
# Script Name: UV Survival Comparison - TS559 vs. ∆0353
# Project: UV Sensitivity Publication
# Description: Analysis of survival between wild-type TS559 and ∆AP lyase (∆TK0353) 
#              as a positive control. This shows that merely deleting a gene
#              from the Tko genome does not results in enhanced UV sensitivity.
# ==============================================================================

library(ggplot2)
library(tidyverse)

# 1. DATA LOADING AND CLEANING -------------------------------------------------

# Import experimental survival data
df <- read.csv("UV_sensitivity/uv_sens_controls/01_input/TS559_0353_uvsens.csv") %>%
  na.omit()

# 2. DATA AGGREGATION & STATISTICS ---------------------------------------------

df_ss <- df %>% 
  group_by(UV, Strain) %>% 
  summarise(
    mean_surv = mean(Avg_surv),
    sd_surv   = sd(Avg_surv),
    n_surv    = n(),
    se_surv   = sd_surv / sqrt(n_surv),
    UL        = mean_surv + se_surv, # Upper Limit for ribbon
    LL        = mean_surv - se_surv, # Lower Limit for ribbon
    .groups   = 'drop'
  )

# 3. VISUALIZATION -------------------------------------------------------------

# Define unified legend labels for right-hand legend
legend_labels <- c("TS559" = "TS559 (WT)", 
                   "353"   = "\u0394AP lyase")

ts559_aplyase_uvsens <- ggplot(df_ss, aes(x = UV, y = mean_surv, color = Strain, fill = Strain, shape = Strain)) +
  
  # Semi-transparent error ribbon (plotted first so it stays in background)
  geom_ribbon(aes(ymin = LL, ymax = UL), alpha = 0.2, color = NA) +
  
  # Connecting line for the mean values
  geom_line(linewidth = 1) +
  
  # Error bars representing Standard Error (SE)
  geom_errorbar(aes(ymin = mean_surv - se_surv, ymax = mean_surv + se_surv), 
                width = 2, linewidth = 0.8) +
  
  # Mean data points (prominent foreground)
  geom_point(size = 4, alpha = 0.9) +
  
  # Unified Aesthetics: Colors, Fills, and Shapes merged into one legend
  scale_color_manual(values = c("TS559" = "black", "353" = "seagreen4"),
                     labels = legend_labels) +
  scale_fill_manual(values = c("TS559" = "black", "353" = "seagreen4"),
                    labels = legend_labels) +
  scale_shape_manual(values = c("TS559" = 16, "353" = 17),
                     labels = legend_labels) +
  
  # Labels and Titles
  labs(title = "TS559 vs. \u2206AP lyase UV curves",
       y = "Survivability",
       x = bquote(bold('+UV Dose'~('J/m'^'2')))) +
  
  # Axis Scaling and Formatting
  scale_x_continuous(breaks = seq(0, 90, by = 10)) +
  scale_y_continuous(expand = c(0, 0), 
                     limits = c(0, 1.3), 
                     breaks = seq(0, 1.3, by = 0.1)) +
  
  # Publication Theme and Legend Position
  theme_minimal() +
  theme(
    plot.title    = element_text(hjust = 0.5, face = 'bold', size = 18),
    axis.title    = element_text(face = 'bold', size = 18, color = "black"),
    axis.text     = element_text(size = 14, face = 'bold', color = "black"),
    legend.title  = element_blank(), 
    legend.text   = element_text(face = 'bold', size = 14),
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

# Display plot
print(ts559_aplyase_uvsens)

ggsave("UV_sensitivity/uv_sens_controls/03_output/TS559_APlyase_uvsens.pdf", 
       plot = ts559_aplyase_uvsens, 
       device = cairo_pdf, 
       width = 12, 
       height = 10)

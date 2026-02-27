# ==============================================================================
# Script Name: UV Survival Control - TS559 Mock UV treatment vs. Experimental (+UV)
# Project: Archaeal NER manuscript 2026
# Description: Survival curves were generated for lamp-on (+UV) and 
#              lamp-off (–UV) conditions to ensure that the drop in survivability 
#              is exclusively attributed to UV dose exposure
# ==============================================================================

library(ggplot2)
library(tidyverse)

# 1. DATA LOADING AND CLEANING -------------------------------------------------
df <- read.csv("UV_sensitivity/uv_sens_controls/01_input/TS559_shamUV_vs_UV.csv") %>%
  na.omit()

# 2. DATA AGGREGATION & STATISTICS ---------------------------------------------
df_ss <- df %>% 
  group_by(UV, Strain) %>% 
  reframe(Avg_surv = Avg_surv,
          mean_surv = mean(Avg_surv),
          sd_surv = sd(Avg_surv),
          n_surv = n(),
          se_surv = (sd_surv/sqrt(n_surv)),
          UL = (mean_surv + se_surv),
          LL = (mean_surv - se_surv),
          .groups = 'drop')

# 3. VISUALIZATION -------------------------------------------------------------
legend_order <- c("TS559_mock", "TS559_exp")

legend_labels <- c(
  "TS559_exp"  = "+ UV (lamp on)",
  "TS559_mock" = "Mock UV (lamp off)"
)
uv_control_plot <- df_ss %>%  
  ggplot(aes(x = UV,
             y = mean_surv,
             color = Strain,
             fill = Strain,
             group = Strain)) + 
  geom_point(aes(x = UV, y = Avg_surv, color = Strain, fill = Strain, group = Strain, shape = Strain), size = 2, alpha = 0.5) +
  geom_point(aes(x = UV, y = mean_surv, color = Strain, fill = Strain, group = Strain, shape = Strain), size = 4, alpha = 0.8) +
  geom_errorbar(aes(x = UV, ymin = mean_surv - se_surv, ymax = mean_surv + se_surv)) + 
  geom_smooth(method = lm) + 
  geom_line(aes(y = mean_surv)) +
  # Use 'breaks' to control the order in the legend
  scale_color_manual(values = c("TS559_mock" = "black", "TS559_exp" = "darkgrey"),
                     breaks = legend_order,
                     labels = legend_labels) +
  scale_fill_manual(values = c("TS559_mock" = "black", "TS559_exp" = "darkgrey"),
                    breaks = legend_order,
                    labels = legend_labels) +
  scale_shape_manual(values = c("TS559_mock" = 16, "TS559_exp" = 17),
                     breaks = legend_order,
                     labels = legend_labels) +
  theme_minimal() +
  labs(title = "TS559 mock vs. experimental UV curves",
       y = "% Survival",
       x = bquote(bold('UV'('J/m'^'2'))),
       fill = "Strain") +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_x_continuous(breaks = seq(0, 90, 10)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 130), breaks = seq(0, 120, 20)) +
  theme(plot.title = element_text(face = 'bold', size = 24),
        axis.title = element_text(face = 'bold', size = 24),
        axis.text = element_text(size = 18, face = 'bold', color = "black"),
        legend.title = element_blank(),
        legend.text = element_text(face = 'bold', size = 18))

# Display plot
print(uv_control_plot)

#Export
ggsave("UV_sensitivity/uv_sens_controls/03_output/mock_vs_plusUV.pdf", 
       plot = uv_control_plot, 
       device = cairo_pdf, 
       width = 16, 
       height = 10)

library(ggplot2)
library(tidyverse)

# Load and clean data
df <- read.csv("UV_sensitivity/uv_sens_controls/01_input/TS559_0353_uvsens.csv") %>% 
  na.omit()

# Summarize survival statistics
df_ss <- df %>% 
  group_by(UV, Strain) %>% 
  summarise(
    mean_surv = mean(Avg_surv),
    sd_surv = sd(Avg_surv),
    n_surv = n(),
    se_surv = sd_surv / sqrt(n_surv),
    UL = mean_surv + se_surv,
    LL = mean_surv - se_surv,
    .groups = 'drop'
  )

# Plot
ggplot(df_ss, aes(x = UV, y = mean_surv, color = Strain, fill = Strain, group = Strain)) +  
  geom_ribbon(aes(ymin = LL, ymax = UL), alpha = 0.3, color = NA) +  # Adds ribbon
  geom_point(aes(shape = Strain), size = 4, alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_surv - se_surv, ymax = mean_surv + se_surv), width = 1) + 
  geom_line() +
  #geom_point(aes(x = UV, y = Avg_surv, color = Strain, fill = Strain, group = Strain, shape = Strain),size = 2, alpha = 0.5) +
  #geom_smooth(method = lm, se = TRUE) + 
  scale_color_manual(
    breaks = c("TS559", "353"),
    values = c("black", "seagreen4"),
    name = "Strain"
  ) +
  scale_fill_manual(
    breaks = c("TS559", "353"),
    values = c("black", "seagreen4")
  ) +
  theme_minimal() +
  labs(
    title = "TS559 vs. ∆0353 UV curves",
    y = "Survivability",
    x = bquote(bold('UV'('J/m'^'2'))),
    fill = "Strain"
  ) +
  scale_x_continuous(breaks = seq(0, 90, by = 10)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1.3), breaks = seq(0, 1.3, by = 0.1)) +
  theme(
    plot.title = element_text(hjust = 0.5, face = 'bold', size = 18),
    axis.title = element_text(face = 'bold', size = 18),
    axis.text = element_text(size = 12, face = 'bold', color = "black"),
    legend.title = element_blank(),
    legend.text = element_text(face = 'bold', size = 16))

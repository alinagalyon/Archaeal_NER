library(ggplot2)
library(tidyverse)
df <- read.csv("UV_sensitivity/uv_sens_controls/01_input/TS559_shamUV_vs_UV.csv")
df <- df %>% 
  na.omit(df)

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
df_ss %>%  
  ggplot(aes(x = UV,
             y = mean_surv,
             color = Strain,
             fill = Strain,
             group = Strain)) + 
  geom_point(aes(x = UV, y = Avg_surv, color = Strain, fill = Strain, group = Strain, shape = Strain),size = 2, alpha = 0.5) +
  geom_point(aes(x = UV, y = mean_surv,color = Strain, fill = Strain, group = Strain, shape = Strain), size = 4, alpha = 0.8)  +
  geom_errorbar(aes(x = UV, ymin = mean_surv - se_surv, ymax = mean_surv + se_surv)) + 
  geom_smooth(method = lm) + 
  geom_line(aes(y = mean_surv)) +
  
  #geom_ribbon(aes(ymin = LL, ymax = UL, x = UV),
              #alpha = 0.4, show.legend = FALSE, color = NA) +
  scale_color_manual(breaks = c("TS559_mock", "TS559_real"),
                     values=c("black", "darkgrey"),
                     name = "Strain") +
  scale_fill_manual(breaks = c("TS559_mock", "TS559_real"),
                    values=c("black", "darkgrey")) +
  theme_minimal() +
  labs(title = "TS559 mock vs. experimental UV curves",
       y = "Survivability",
       x = bquote(bold('UV'('J/m'^'2'))),
       fill = "Strain") +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_x_continuous(breaks =c(0,10,20,30,40,50,60,70,80,90)) +
  scale_y_continuous(expand=c(0, 0), limits=c(0, 1.3), breaks = c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3)) +
  theme(plot.title = element_text(family = '', face = 'bold', size = 18),
        axis.title = element_text(family = '', face = 'bold', size = 18),
        axis.text = element_text(family = "", size = 12, face = 'bold', color = "black"),
        legend.title = element_blank(),
        legend.text = element_text(family = '', face = 'bold', size = 16))
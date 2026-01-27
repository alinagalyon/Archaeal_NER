# ==============================================================================
# Script Name: Archaeal Growth Curves at 85°C
# Project: Archaeal NER Manuscript
# Description: Processes OD600 growth data for TS559 and mutant (∆NER) strains.
#              Generates a growth curve with SE ribbons.
# ==============================================================================

library(ggplot2)
library(tidyverse)

# 1. DATA LOADING AND CLEANING -------------------------------------------------
df <- read.csv("growth_curves/01_input/85C_growth_curves.csv") %>%
  na.omit() # Fixed: na.omit() handles the piped dataframe automatically

# 2. DATA AGGREGATION & STATISTICS ---------------------------------------------
#Define strain order for legend labels
strain_order <- c("TS559", "aXPB", "aXPD", "aXPF", "HAN", "Eta", "PolB", "aRNase_J")

df_ss <- df %>% 
  group_by(Strain, Hour) %>% 
  summarise(
    mean_OD = mean(OD),
    sd_OD   = sd(OD),
    n_OD    = n(),
    se_OD   = sd_OD / sqrt(n_OD),
    UL      = mean_OD + se_OD,
    LL      = mean_OD - se_OD,
    .groups = 'drop'
  ) %>%
  #lock in the order for the legend and plotting
  mutate(Strain = factor(Strain, levels = strain_order))

# 3. VISUALIZATION -------------------------------------------------------------
# Define clean labels for the legend

legend_labels <- c(
  "TS559"    = "TS559 (WT)",
  "aXPB"     = "\u2206aXPB",
  "aXPD"     = "\u2206aXPD",
  "aXPF"      = "\u2206aXPF",
  "HAN"      = "\u2206HAN",
  "Eta"      = "\u2206Eta",
  "PolB"     = "\u2206PolB",
  "aRNase_J" = "\u2206aRNase J"
)

# 2. Plotting
growth_plot <- ggplot(df_ss, aes(x = Hour, y = mean_OD, color = Strain, fill = Strain, group = Strain)) +
  
  # SE ribbons from summary stats
  geom_ribbon(aes(ymin = LL, ymax = UL), alpha = 0.05, show.legend = FALSE, color = NA) +
  
  # Smoothed lines with 95% CI 
  geom_smooth(aes(y = mean_OD), se = TRUE, level = 0.95, na.rm = TRUE, linewidth = 1) +
  
<<<<<<< HEAD
  # Manual Color & Fill Scales
  scale_color_manual(values = c("black", "darkturquoise", "palegreen2", "gold1", 
                                "steelblue3", "plum", "lightsalmon", "coral1"),
=======
  # Manual color & fill scales (consistent)
  scale_color_manual(values = c("black", "darkturquoise", "palegreen2", "plum", 
                                "steelblue3", "gold1", "lightsalmon", "coral1"),
>>>>>>> 832eb711f0150160c658ba1686bfe38e4972cd0a
                     breaks = strain_order,
                     labels = legend_labels) +
  scale_fill_manual(values = c("black", "darkturquoise", "palegreen2", "gold1", 
                               "steelblue3", "plum", "lightsalmon", "coral1"),
                    breaks = strain_order,
                    labels = legend_labels) +
  scale_x_continuous(breaks = 0:14) +
  scale_y_continuous(breaks = c(0.01, 0.1, 1.0, 1.5), 
                     limits = c(0.01, 1.7), 
                     expand = c(0,0),
                     minor_breaks = c(0.05, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)) +
  
  # Titles and labels
  labs(title = "Deletion of archaeal putative NER genes\nresults in impaired growth",
       y = expression(bold("OD"["600"])),
       x = bquote(bold('Hour'))) +
  theme_minimal() +
  theme(
    plot.title    = element_text(face = 'bold', size = 30, hjust = 0.5),
    axis.title    = element_text(face = 'bold', size = 30),
    axis.text     = element_text(size = 18, face = 'bold', color = "black"),
    legend.title  = element_blank(),
    legend.text   = element_text(face = 'bold', size = 20),
    legend.position = "right",
    panel.border  = element_rect(colour = "black", fill = NA, linewidth = 1.5),
    panel.grid.minor = element_line(color = "grey90") # Keeps your specific minor breaks visible
  )

print(growth_plot)

ggsave("growth_curves/03_output/85C_NER_growth_curves.pdf", 
       plot = growth_plot, 
       device = cairo_pdf, 
       width = 18, 
       height = 12)

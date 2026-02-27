# ==============================================================================
# Script Name: Archaeal Growth Curves at 85°C
# Project: Archaeal NER Manuscript
# ==============================================================================

library(ggplot2)
library(tidyverse)

# 1. DATA LOADING AND CLEANING -------------------------------------------------
# Ensure the path is correct for your local machine
df <- read.csv("growth_curves/01_input/85C_growth_curves.csv") %>%
  na.omit()

# 2. DATA AGGREGATION & STATISTICS ---------------------------------------------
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
  mutate(Strain = factor(Strain, levels = strain_order))

# 3. VISUALIZATION -------------------------------------------------------------

# Legend labels with Delta symbols
legend_labels <- c(
  "TS559"    = "TS559",
  "aXPB"     = "\u2206aXPB",
  "aXPD"     = "\u2206aXPD",
  "aXPF"     = "\u2206aXPF",
  "HAN"      = "\u2206HAN",
  "Eta"      = "\u2206Eta",
  "PolB"     = "\u2206PolB",
  "aRNase_J" = "\u2206aRNase J"
)

# Define a named color palette to prevent mapping errors
pal_growth <- c(
  "TS559" = "black", "aXPB" = "darkturquoise", "aXPD" = "palegreen4", 
  "aXPF" = "gold2", "HAN" = "steelblue3", "Eta" = "plum", 
  "PolB" = "lightsalmon", "aRNase_J" = "coral1"
)

growth_plot <- ggplot(df_ss, aes(x = Hour, y = mean_OD, color = Strain, fill = Strain, group = Strain)) +
  # 1. SE ribbons (alpha set low for readability)
  geom_ribbon(aes(ymin = LL, ymax = UL), alpha = 0.4, color = NA, show.legend = FALSE) +
  
  # 2. Smoothed lines (se = FALSE because we are using our own SE ribbons)
  geom_smooth(method = "loess", se = FALSE, linewidth = 1.5, na.rm = TRUE) +
  
  # 3. Scales
  scale_color_manual(values = pal_growth, breaks = strain_order, labels = legend_labels) +
  scale_fill_manual(values = pal_growth, breaks = strain_order, labels = legend_labels) +
  
  scale_x_continuous(breaks = seq(0, 14, 2)) +
  scale_y_continuous(
    breaks = c(0.01, 0.5, 1.0, 1.5), 
    limits = c(0, 1.7), 
    expand = c(0,0)
  ) +
  
  # 4. Styling
  labs(
    title = "Deletion of putative \u2206NER genes results in impaired growth",
    subtitle = "Growth at 85°C",
    y = expression(bold("OD"["600"])),
    x = "Time (Hours)"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title    = element_text(face = 'bold', size = 26, hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, size = 18),
    axis.title    = element_text(face = 'bold'),
    axis.text     = element_text(face = 'bold', color = "black"),
    legend.title  = element_blank(),
    legend.text   = element_text(face = 'bold', size = 18),
    panel.border  = element_rect(colour = "black", fill = NA, linewidth = 1.2),
    panel.grid.minor = element_line(color = "grey95")
  )

# Display and Save
print(growth_plot)

ggsave(
  filename = "growth_curves/03_output/85C_NER_growth_curves.pdf", 
  plot = growth_plot, 
  device = cairo_pdf, 
  width = 14, 
  height = 10
)

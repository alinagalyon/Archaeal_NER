# ==============================================================================
# Finalized script date: 01/26/2026
# Description: (Raw data points)- CPD Repair Slot Blot Analysis: TS559 vs. ∆NER Mutants
# ==============================================================================

library(tidyverse)
library(ggplot2)

# 1. DATA LOADING AND CLEANING -------------------------------------------------
# Reading data and ensuring all strings are clean
raw <- read.csv("slot_blot_repair/01_input/250924_compiled_repair.csv")

df <- raw %>%
  drop_na(Intensity) %>%
  filter(!is.na(Strain)) %>%
  mutate(Strain = stringr::str_trim(as.character(Strain)))

# Standardized strain order for factor levels
strain_order <- c("TS559", "aXPB", "aXPD", "aXPF", "Eta", "PolB")
df$Strain <- factor(df$Strain, levels = strain_order)

# 2. DATA SUMMARIZATION --------------------------------------------------------
df_ss <- df %>%
  group_by(Strain, Sample) %>%
  summarise(
    mean_int = mean(Intensity),
    sd_int   = sd(Intensity),
    n        = n(),
    se_int   = sd_int / sqrt(n),
    .groups  = "drop"
  )

# Extract mutant names for the facet logic
mutants <- setdiff(levels(df$Strain), "TS559")
facet_order <- c("TS559", mutants)

# 3. FACET DATA CONSTRUCTION ---------------------------------------------------
# This logic ensures TS559 appears in every mutant's comparison panel
df_facets <- bind_rows(
  df_ss %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  df_ss %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  df_ss %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>%
  mutate(
    Facet  = factor(Facet, levels = facet_order),
    Strain = factor(Strain, levels = strain_order)
  )

df_facets_raw <- bind_rows(
  df %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  df %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  df %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>%
  mutate(
    Facet  = factor(Facet, levels = facet_order),
    Strain = factor(Strain, levels = strain_order)
  )

# 4. AESTHETICS (COLORS, SHAPES, LABELS) ---------------------------------------
# Use expressions for proper Delta symbol rendering
facet_labels <- setNames(
  c("Wild-type (TS559)", paste0("TS559 vs. \u0394", mutants)),
  facet_order
)

pal <- c("TS559" = "black", "aXPB" = "darkturquoise", "aXPD" = "palegreen4",
         "aXPF" = "gold1", "Eta" = "plum", "PolB" = "lightsalmon")

# Mapping the labels for the legend
legend_labels <- c("TS559" = "TS559",
                   
                   "aXPB" = "\u2206aXPB",
                   
                   "aXPD" = "\u2206aXPD",
                   
                   "aXPF" = "\u2206aXPF",
                   
                   "Eta"  = "\u2206Eta",
                   
                   "PolB" = "\u2206PolB")

# 5. VISUALIZATION -------------------------------------------------------------
raw_repair_plot <- ggplot() +
  # Replicate points (Lower Alpha to emphasize means)
  geom_point(
    data = df_facets_raw,
    aes(x = Sample, y = Intensity, color = Strain, shape = Strain),
    size = 2.5, alpha = 0.3
  ) +
  # Mean points and lines
  geom_line(
    data = df_facets,
    aes(x = Sample, y = mean_int, color = Strain, group = Strain),
    linewidth = 1.2
  ) +
  geom_errorbar(
    data = df_facets,
    aes(x = Sample, ymin = mean_int - se_int, ymax = mean_int + se_int, color = Strain),
    width = 15, linewidth = 0.8
  ) +
  geom_point(
    data = df_facets,
    aes(x = Sample, y = mean_int, color = Strain, shape = Strain),
    size = 4
  ) +
  # Scales
  scale_color_manual(values = pal, labels = legend_labels) +
  scale_shape_manual(values = c(16, 17, 15, 18, 8, 4), labels = legend_labels) +
  scale_x_continuous(breaks = c(0, 120, 240, 480, 720)) +
  scale_y_continuous(breaks = seq(0, 120, 20), limits = c(0, 125), expand = c(0, 2)) +
  # Labels
  labs(
    title = "Genomic CPD Repair Efficiency in TS559 and ∆NER strains",
    y = expression(bold("Blot Intensity (% of t"[0]*")")),
    x = "Repair Time (minutes)"
  ) +
  # Professional Theme
  theme_bw() + # Using theme_bw for panel borders
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b=15)),
    axis.title    = element_text(face = "bold", size = 18),
    axis.text     = element_text(size = 14, face = "bold", color = "black"),
    legend.text   = element_text(face = "bold", size = 14, hjust = 0),
    legend.title  = element_blank(),
    legend.position = "right",
    strip.background = element_rect(fill = "grey95", color = "black"),
    strip.text    = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.2)
  ) +
  facet_wrap(~ Facet, ncol = 2, labeller = labeller(Facet = facet_labels))

# Display plot
print(raw_repair_plot)

# 6. EXPORT --------------------------------------------------------------------
# Saving as a high-res PDF for submission
ggsave("slot_blot_repair/03_output/CPD_Repair_Efficiency_Raw_Facets.pdf", plot = raw_repair_plot, width = 12, height = 10, units = "in", device = cairo_pdf)


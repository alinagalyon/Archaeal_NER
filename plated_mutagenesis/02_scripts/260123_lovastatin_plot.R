# ==============================================================================
# Script Name: Lovastatin Survival Assay - Box & Whisker Plot
# Project: Archaeal NER Manuscript
# Description: Calculates p-values (Mutants vs. WT) and visualizes (median)  
#              survival trends and variance using a  boxplot.
# ==============================================================================

library(ggplot2)
library(tidyverse)

# 1. DATA LOADING AND STANDARDIZATION -----------------------------------------

# Define order and colors:
strain_order <- c("TS559", "∆aXPB", "∆aXPD", "∆aXPF", 
                  "∆HAN", "∆Eta", "∆aRNase J", "∆PolB", "∆AP lyase", "∆5mC RNA Mtase")

# Manually set strain order and colors
strain_order <- c("TS559", "∆aXPB", "∆aXPD", "∆aXPF", "∆Eta", 
                  "∆HAN", "∆aRNase J", "∆PolB", "∆AP lyase", "∆5mC RNA Mtase")


strain_colors <- c(
  "TS559"          = "black", 
  "∆aXPB"          = "darkturquoise", 
  "∆aXPD"          = "palegreen4", 
  "∆aXPF"          = "gold1", 
  "∆HAN"           = "steelblue3", 
  "∆Eta"           = "plum",
  "∆aRNase J"      = "red2", 
  "∆PolB"          = "lightsalmon",
  "∆AP lyase"      = "mediumpurple4", 
  "∆5mC RNA Mtase" = "darkolivegreen4"
)

# Load the data and normalize strain names 
df <- read.csv("plated_mutagenesis/01_input/250326_lova_data.csv") %>%
  mutate(
    Strain = stringr::str_trim(Strain),
    # Ensure the CSV names match your requested order names exactly
    Strain = dplyr::recode(Strain, "∆aRNase_J" = "∆aRNase J", "∆5mc_RNA_Mtase" = "∆5mC RNA Mtase", "∆AP_lyase" = "∆AP lyase"),
    Surv   = as.numeric(Surv)
  ) %>%
  drop_na(Strain, Surv) %>%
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
      Strain %in% c("∆aXPB") ~ median_surv -6,
      Strain %in% c("∆Eta", "∆HAN") ~ median_surv + 7,
      Strain %in% c("∆PolB", "∆aXPD", "∆aXPF", "∆aRNase J") ~ median_surv + 6,
      Strain %in% c("TS559", "∆5mC RNA Mtase", "∆AP lyase") ~ median_surv + 15, 
      TRUE ~ median_surv + 7
    )
  )

# 4. VISUALIZATION -------------------------------------------------------------
x_labels <- c(
  "TS559" = "TS559",
  "∆Eta" = "∆Eta",
  "∆aXPB" = "∆aXPB",
  "∆aXPD" = "∆aXPD",
  "∆aXPF" = "∆aXPF",
  "∆HAN" = "∆HAN",
  "∆aRNase J" = "∆aRNase J",
  "∆PolB" = "∆PolB",
  "∆AP lyase" = "∆AP lyase",
  "∆5mC RNA Mtase" = "∆5mC\nRNA Mtase"
)

lova_survival_plot <- ggplot(df, aes(x = Strain, y = Surv, fill = Strain)) +
  
  # Boxplot & jittered biological replicates
  geom_boxplot(outlier.shape = NA, alpha = 0.85, color = "black", linewidth = 0.8) +
  geom_jitter(aes(color = Strain), width = 0.15, size = 3, alpha = 0.7) +
  
  # Add median labels 
  geom_text(data = df_ss, aes(x = Strain, y = label_y, label = label_txt),
            size = 7, fontface = "bold", vjust = 0.5, color = "black") +
  
  # Add significance stars
  geom_text(data = sig_data, aes(x = Strain, y = y_pos, label = stars),
            size = 10, fontface = "bold", color = "black", inherit.aes = FALSE) +
  
  # Scales
  scale_fill_manual(values = strain_colors) +
  scale_color_manual(values = strain_colors) +
  # Updated y-scale limits for the 0-1000 range
  scale_y_continuous(limits = c(0, 200), breaks = seq(0, 210, 25), expand = c(0, 0)) +
  scale_x_discrete(labels = x_labels) +
  
  # Labels, title, & theme
  labs(
    #title = bquote(bold("Lovastatin survival (3 µM) per million cells")),
    #subtitle = "Significance relative to WT (TS559): *p < 0.05, **p < 0.01, ***p < 0.001",
    x = "", 
    y = "Lovastatin-resistant colonies <br><span style='font-weight:700;'>(per 10<sup>6</sup> cells)</span>"
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(face = 'bold', size = 26, hjust = 0.5),
    plot.subtitle = element_text(size = 14, hjust = 0.5, face = "italic"),
    axis.title.y = ggtext::element_markdown(size = 28, face = "bold"),
    axis.title.x = element_text(face = "bold", size = 28),
    axis.text.y   = element_text(size = 23, face = "bold", color = "black"),
    axis.text.x   = element_text(
      size = 23,
      face = "bold",
      color = "black",
      angle = 45,
      hjust = 1
    ),
    legend.position = "none",
    panel.border    = element_blank(),              
    axis.line       = element_line(color = "black", linewidth = 1),  
    panel.grid.minor = element_blank()
  )

print(lova_survival_plot)

ggsave("plated_mutagenesis/03_output/lovastatin_survival.pdf", 
       plot = lova_survival_plot, 
       device = cairo_pdf, 
       width = 16, 
       height = 10)

# 5. EXPORT STATISTICAL SUMMARY CSV --------------------------------------------

# Calculate Mean and SEM for all strains
df_stats <- df %>%
  group_by(Strain) %>%
  summarise(
    Avg_Survival = mean(Surv),
    SEM = sd(Surv) / sqrt(n()),
    .groups = 'drop'
  )

# Use dplyr::select to avoid the conflict with the MASS package
sig_summary <- sig_data %>%
  dplyr::select(Strain, p_val, stars) %>%
  add_row(Strain = factor("TS559", levels = strain_order), p_val = 1, stars = "ns")

# Merge and Format
final_csv <- df_stats %>%
  left_join(sig_summary, by = "Strain") %>%
  mutate(
    Avg_Survival = round(Avg_Survival, 2),
    SEM = round(SEM, 2),
    p_val = format.pval(p_val, digits = 3),
    Significance = if_else(stars == "" | is.na(stars), "ns", stars)
  ) %>%
  dplyr::select(Strain, Avg_Survival, SEM, p_val, Significance)

# Save to CSV
write.csv(final_csv, "plated_mutagenesis/03_output/lova_survival_stats.csv", row.names = FALSE)

print(final_csv)

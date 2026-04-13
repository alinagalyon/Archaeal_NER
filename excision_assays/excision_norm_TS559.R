# ==============================================================================
# Script Name: Excision assay analysis - ΔNER Strains
# Project: UV Sensitivity Publication
# Date: 2026-02-12
# Description:
#   Processes excision assay signal data after 0, 30, 60, 90, 120, and 240 min
#   of repair at 85°C post UV irradiation. Generates:
#     1) Time-course line plot of excision signal normalized to TS559
#     2) 4-hour bar plot with individual replicate points normalized to TS559
#     3) One-sided Welch tests comparing each mutant to TS559 at 4 hr
# ==============================================================================

# 0. LOAD PACKAGES -------------------------------------------------------------

library(tidyverse)
library(ggplot2)
library(dplyr)
library(purrr)

# 1. DATA LOADING AND CLEANING -------------------------------------------------

infile_timecourse <- "260211_excision_signal.csv"
outfile_timecourse <- "Excision_repair_signal.png"
outfile_barplot <- "Excision_repair_barplot.png"

df <- readr::read_csv(infile_timecourse, show_col_types = FALSE) %>%
  tidyr::drop_na() %>%
  mutate(
    Strain = stringr::str_trim(Strain),
    Recovery_time = as.numeric(Recovery_time)
  )

print(sort(unique(df$Strain)))
print(sort(unique(df$Recovery_time)))

# 2. STRAIN ORDER + COLORS -----------------------------------------------------

strain_order <- c(
  "TS559", "∆aXPB", "∆aXPD", "∆aXPF", "∆Eta",
  "∆HAN",  "∆aRNase J", "∆AP lyase"
)

strain_order <- strain_order[strain_order %in% unique(df$Strain)]

strain_colors <- c(
  "TS559"      = "black",
  "∆aXPB"      = "darkturquoise",
  "∆aXPD"      = "palegreen4",
  "∆aXPF"      = "gold1",
  "∆HAN"       = "steelblue3",
  "∆Eta"       = "plum",
  "∆aRNase J"  = "red2",
  "∆AP lyase"  = "mediumpurple3"
)

strain_colors <- strain_colors[names(strain_colors) %in% strain_order]

df <- df %>%
  mutate(Strain = factor(Strain, levels = strain_order))

# 3. NORMALIZE TO TS559 4-HR MEAN ----------------------------------------------

ts559_4hr_mean <- df %>%
  filter(Strain == "TS559", Recovery_time == 240) %>%
  summarise(mean_4hr = mean(Norm_signal, na.rm = TRUE), .groups = "drop") %>%
  pull(mean_4hr)

print(paste("TS559 4-hr mean =", ts559_4hr_mean))

df <- df %>%
  mutate(Norm_signal = Norm_signal / ts559_4hr_mean)

# 4. SUMMARY STATS -------------------------------------------------------------

df_ss <- df %>%
  group_by(Recovery_time, Strain) %>%
  summarise(
    mean_excision = mean(Norm_signal, na.rm = TRUE),
    sd_excision   = sd(Norm_signal, na.rm = TRUE),
    n_excision    = dplyr::n(),
    se_excision   = sd_excision / sqrt(n_excision),
    UL            = mean_excision + se_excision,
    LL            = mean_excision - se_excision,
    .groups       = "drop"
  )

# 5. TIME-COURSE PLOT ----------------------------------------------------------

time_breaks <- c(0, 30, 60, 90, 120, 240)
time_labels <- c("0", "30", "60", "90", "120", "240")

excision_plot <- ggplot(
  df_ss,
  aes(x = Recovery_time, y = mean_excision, color = Strain, group = Strain)
) +
  geom_line(linewidth = 2.5) +
  geom_errorbar(
    aes(ymin = LL, ymax = UL),
    width = 5,
    linewidth = 0.6,
    alpha = 0.9
  ) +
  geom_point(size = 2) +
  scale_color_manual(values = strain_colors, breaks = strain_order) +
  scale_x_continuous(
    breaks = time_breaks,
    labels = time_labels
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.20),
    limits = c(0, 1.2),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    y = "% of RM normalized to TS559",
    x = "Recovery time (min)"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    axis.title      = element_text(face = "bold", size = 26),
    axis.text       = element_text(face = "bold", color = "black"),
    legend.position = "none",
    legend.title    = element_blank(),
   legend.text     = element_text(face = "bold"),
    panel.border    = element_blank(),
    axis.line       = element_line(color = "black", linewidth = 1)
  )

print(excision_plot)

ggsave(
  filename = outfile_timecourse,
  plot = excision_plot,
  width = 16,
  height = 10,
  units = "in",
  dpi = 600
)

# 6. 4-HOUR SUBSET + SUMMARY ---------------------------------------------------

df_4hr <- df %>%
  filter(Recovery_time == 240)

df_4hr_ss <- df_4hr %>%
  group_by(Strain) %>%
  summarise(
    mean_signal = mean(Norm_signal, na.rm = TRUE),
    sd_signal   = sd(Norm_signal, na.rm = TRUE),
    n           = dplyr::n(),
    se_signal   = sd_signal / sqrt(n),
    UL          = mean_signal + se_signal,
    LL          = mean_signal - se_signal,
    .groups     = "drop"
  ) %>%
  mutate(Strain = factor(Strain, levels = strain_order))

# 7. STATS: TS559 VS EACH STRAIN AT 4 HR ---------------------------------------

n_by_strain <- df_4hr %>%
  count(Strain, name = "n")

ts559_n <- n_by_strain %>%
  filter(Strain == "TS559") %>%
  pull(n)

if (length(ts559_n) == 0 || ts559_n < 2) {
  warning("TS559 has <2 replicates at 4 hr; t-tests will not be valid.")
}

eligible_strains <- n_by_strain %>%
  filter(Strain != "TS559", n >= 3) %>%
  pull(Strain) %>%
  as.character()

pvals <- map_dfr(eligible_strains, function(s) {
  x_ts <- df_4hr %>%
    filter(Strain == "TS559") %>%
    pull(Norm_signal)
  
  x_mut <- df_4hr %>%
    filter(Strain == s) %>%
    pull(Norm_signal)
  
  tt <- t.test(
    x_mut,
    x_ts,
    alternative = "less",   # mutant < TS559
    var.equal = FALSE
  )
  
  tibble(
    group1 = "TS559",
    group2 = s,
    p = tt$p.value
  )
}) %>%
  mutate(
    p.adj = p.adjust(p, method = "holm"),
    p.adj.signif = case_when(
      p.adj <= 0.0001 ~ "****",
      p.adj <= 0.001  ~ "***",
      p.adj <= 0.01   ~ "**",
      p.adj <= 0.05   ~ "*",
      TRUE            ~ "ns"
    )
  )

y_pad <- 0.05 * max(df_4hr_ss$UL, na.rm = TRUE)

pvals <- pvals %>%
  left_join(
    df_4hr_ss %>% dplyr::select(Strain, UL),
    by = c("group2" = "Strain")
  ) %>%
  mutate(y.position = UL + y_pad + 0.05) %>%
  dplyr::select(group1, group2, p, p.adj, p.adj.signif, y.position)

# 8. 4-HOUR BAR PLOT -----------------------------------------------------------

bar_plot_4hr <- ggplot(df_4hr_ss, aes(x = Strain, y = mean_signal, fill = Strain)) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.4,
    alpha = 0.85
  ) +
  geom_errorbar(
    aes(ymin = LL, ymax = UL),
    width = 0.2,
    linewidth = 0.6
  ) +
  geom_point(
    data = df_4hr,
    aes(
      x = Strain,
      y = Norm_signal,
      fill = ifelse(Strain == "TS559", "TS559_grey", as.character(Strain))
    ),
    inherit.aes = FALSE,
    position = position_jitter(width = 0.25, height = 0),
    shape = 21,
    size = 2,
    alpha = 0.7,
    stroke = 0.8,
    color = "black"
  ) +
  scale_fill_manual(
    values = c(
      "TS559_grey" = "grey60",
      strain_colors
    ),
    guide = "none"
  ) +
  geom_text(
    data = pvals,
    mapping = aes(
      x = group2,
      y = y.position,
      label = p.adj.signif
    ),
    inherit.aes = FALSE,
    size = 8,
    fontface = "bold",
    vjust = 0
  ) +
  geom_text(
    aes(
      y = UL + 0.05,
      label = round(mean_signal, 2)
    ),
    size = 10,
    fontface = "bold",
    show.legend = FALSE
  ) +
  scale_fill_manual(values = strain_colors, guide = "none") +
  scale_y_continuous(
    limits = c(0, max(df_4hr_ss$UL) * 1.15),
    expand = expansion(mult = c(0, 0.02)),
    breaks = seq(0, 1.2, 0.20)
  ) +
  labs(
    y = "Relative 4hr excision signal\n(normalized to TS559 4 hr)",
    x = NULL
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title   = element_text(hjust = 0.5, face = "bold"),
    axis.title.y = element_text(face = "bold", size = 26),
    axis.text    = element_text(face = "bold", color = "black", size = 26),
    panel.border = element_blank(),
    axis.line    = element_line(color = "black", linewidth = 1)
  )

print(bar_plot_4hr)

ggsave(
  filename = outfile_barplot,
  plot = bar_plot_4hr,
  width = 17,
  height = 10,
  units = "in",
  dpi = 600
)

print(pvals %>% arrange(p.adj))


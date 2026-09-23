# ==============================================================================
# Script Name: Excision assay analysis - ΔNER strains
# Project: UV Sensitivity Publication
# Date: 2026-02-12
#
# Description:
#   This script processes excision assay signal measurements collected at
#   0, 30, 60, 90, 120, and 240 min of recovery at 85°C following UV treatment.
#   It:
#     1) normalizes excision signal to the mean TS559 240-min signal,
#     2) summarizes excision signal across biological replicates,
#     3) generates a time-course plot of normalized excision signal,
#     4) generates a 120 and 240-min bar plot with biological replicate points, and
#     5) performs Welch's t-tests comparing each mutant to TS559
#        at 240 min, with Holm-adjusted p-values.
# ==============================================================================

# 0. LOAD PACKAGES -------------------------------------------------------------

library(tidyverse)
library(ggpattern)
library(gt)

# 1. INPUT / OUTPUT ------------------------------------------------------------

infile_timecourse  <- "excision_assays/01_input/260211_excision_signal.csv"
outfile_timecourse <- "excision_assays/03_output/Excision_repair_signal.png"
outfile_barplot    <- "excision_assays/03_output/Excision_repair_barplot.png"

# 2. IMPORT AND CLEAN DATA -----------------------------------------------------

df <- read_csv(infile_timecourse, show_col_types = FALSE) %>%
  drop_na() %>%
  mutate(
    Strain = str_trim(Strain),
    Recovery_time = as.numeric(Recovery_time)
  )

# Optional sanity checks
print(sort(unique(df$Strain)))
print(sort(unique(df$Recovery_time)))

# 3. DEFINE STRAIN ORDER AND COLORS --------------------------------------------

strain_order <- c(
  "TS559", "∆aXPB", "∆aXPD", "∆aXPF",
  "∆Eta", "∆HAN", "∆aRNase J", "∆PolB", "∆Fen1", "∆AP lyase"
)

strain_colors <- c(
  "TS559"      = "black",
  "∆aXPB"      = "darkturquoise",
  "∆aXPD"      = "palegreen4",
  "∆aXPF"      = "gold1",
  "∆Eta"       = "plum",
  "∆HAN"       = "steelblue3",
  "∆aRNase J"  = "red2",
  "∆PolB"      = "lightsalmon",
  "∆Fen1"      = "#D98B5F",
  "∆AP lyase"  = "mediumpurple3"
)

strain_order  <- strain_order[strain_order %in% unique(df$Strain)]
strain_colors <- strain_colors[names(strain_colors) %in% strain_order]

df <- df %>%
  mutate(Strain = factor(Strain, levels = strain_order))

# 4. NORMALIZE TO TS559 240-MIN MEAN -------------------------------------------

ts559_240_mean <- df %>%
  filter(Strain == "TS559", Recovery_time == 240) %>%
  summarise(mean_240 = mean(Norm_signal, na.rm = TRUE), .groups = "drop") %>%
  pull(mean_240)

message("TS559 240-min mean = ", round(ts559_240_mean, 4))

df <- df %>%
  mutate(Norm_signal = Norm_signal / ts559_240_mean)

# 5. SUMMARY FUNCTION ----------------------------------------------------------

summarize_signal <- function(data, value_col = Norm_signal) {
  data %>%
    summarise(
      mean_signal = mean({{ value_col }}, na.rm = TRUE),
      sd_signal   = sd({{ value_col }}, na.rm = TRUE),
      n           = n(),
      se_signal   = sd_signal / sqrt(n),
      LL          = pmax(0, mean_signal - se_signal),
      UL          = mean_signal + se_signal,
      .groups     = "drop"
    )
}

# 6. SUMMARIZE TIME-COURSE DATA ------------------------------------------------

df_ss <- df %>%
  group_by(Recovery_time, Strain) %>%
  summarize_signal(Norm_signal)

# 7. TIME-COURSE PLOT ----------------------------------------------------------

time_breaks <- c(0, 30, 60, 90, 120, 240)

excision_plot <- ggplot(
  df_ss,
  aes(x = Recovery_time, y = mean_signal, color = Strain, group = Strain)
) +
  geom_line(linewidth = 1.5) +
  geom_errorbar(
    aes(ymin = LL, ymax = UL),
    width = 5,
    linewidth = 0.7,
    alpha = 0.9
  ) +
  geom_point(size = 2.8) +
  scale_color_manual(values = strain_colors, breaks = strain_order) +
  scale_x_continuous(breaks = time_breaks) +
  scale_y_continuous(
    limits = c(0, 1.2),
    breaks = seq(0, 1.2, 0.2),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = "Recovery time (min)",
    y = "Relative excision signal\n(normalized to TS559 at 240 min)"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.title      = element_text(face = "bold", size = 18),
    axis.text       = element_text(face = "bold", color = "black", size = 20),
    legend.position = "right",
    panel.grid.minor = element_blank(),
    panel.border    = element_blank(),
    axis.line       = element_line(color = "black", linewidth = 0.9)
  )

print(excision_plot)

ggsave(
  filename = outfile_timecourse,
  plot = excision_plot,
  width = 9,
  height = 5,
  units = "in",
  dpi = 600
)

# 8. SUBSET 240-MIN DATA -------------------------------------------------------

df_240 <- df %>%
  filter(Recovery_time == 240)

df_240_ss <- df_240 %>%
  group_by(Strain) %>%
  summarize_signal(Norm_signal) %>%
  mutate(Strain = factor(Strain, levels = strain_order))


# 9. STATISTICS ---------------------------------------------------------------

n_by_strain <- df_240 %>%
  dplyr::count(Strain, name = "n")

ts559_n <- n_by_strain %>%
  filter(Strain == "TS559") %>%
  pull(n)

if (length(ts559_n) == 0 || ts559_n < 2) {
  warning("TS559 has fewer than 2 replicates at 240 min; t-tests may not be valid.")
}

eligible_strains <- n_by_strain %>%
  filter(Strain != "TS559", n >= 2) %>%
  pull(Strain) %>%
  as.character()

x_ts559 <- df_240 %>%
  filter(Strain == "TS559") %>%
  pull(Norm_signal)

df_120_240 <- df %>%
  filter(Recovery_time %in% c(120, 240)) %>%
  mutate(
    Recovery_label = factor(
      Recovery_time,
      levels = c(120, 240),
      labels = c("2 hr", "4 hr")
    )
  )

df_120_240_ss <- df_120_240 %>%
  group_by(Strain, Recovery_label) %>%
  summarize_signal(Norm_signal) %>%
  ungroup() %>%
  mutate(Strain = factor(Strain, levels = strain_order))

pvals <- map_dfr(eligible_strains, function(s) {
  
  x_mut <- df_240 %>%
    filter(Strain == s) %>%
    pull(Norm_signal)
  
  tt <- t.test(
    x = x_mut,
    y = x_ts559,
    alternative = "less",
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
  ) %>%
  left_join(
    df_240_ss %>% dplyr::select(Strain, UL),
    by = c("group2" = "Strain")
  )

y_pad <- 0.05 * max(df_240_ss$UL, na.rm = TRUE)

pvals <- pvals %>%
  mutate(y.position = UL + y_pad + 0.03)

print(pvals %>% arrange(p.adj))


# 11. 120- AND 240-MIN BAR PLOT ------------------------------------------------
# STATISTICS: ONE-SIDED WELCH TESTS VS TS559 AT 120 AND 240 MIN ----------------

eligible_stats_times <- c(120, 240)

pvals_120_240 <- df_120_240 %>%
  filter(Recovery_time %in% eligible_stats_times) %>%
  group_by(Recovery_time) %>%
  group_modify(~ {
    x_ts559 <- .x %>%
      filter(Strain == "TS559") %>%
      pull(Norm_signal)
    
    eligible_strains <- .x %>%
      dplyr::count(Strain, name = "n") %>%
      filter(Strain != "TS559", n >= 2) %>%
      pull(Strain) %>%
      as.character()
    
    map_dfr(eligible_strains, function(s) {
      x_mut <- .x %>%
        filter(Strain == s) %>%
        pull(Norm_signal)
      
      tt <- t.test(
        x = x_mut,
        y = x_ts559,
        alternative = "less",
        var.equal = FALSE
      )
      
      tibble(
        group1 = "TS559",
        group2 = s,
        p = tt$p.value
      )
    })
  }) %>%
  ungroup() %>%
  mutate(
    Recovery_label = factor(
      Recovery_time,
      levels = c(120, 240),
      labels = c("2 hr", "4 hr")
    ),
    p.adj = p.adjust(p, method = "holm"),
    p.adj.signif = case_when(
      p.adj <= 0.0001 ~ "****",
      p.adj <= 0.001  ~ "***",
      p.adj <= 0.01   ~ "**",
      p.adj <= 0.05   ~ "*",
      TRUE            ~ "ns"
    )
  ) %>%
  left_join(
    df_120_240_ss %>% dplyr::select(Strain, Recovery_label, UL),
    by = c("group2" = "Strain", "Recovery_label")
  ) %>%
  mutate(
    group2 = factor(group2, levels = strain_order),
    y.position = UL + 0.10
  )


outfile_barplot_120_240 <- "excision_assays/03_output/Excision_repair_120_240_barplot.png"



text_y_120_240 <- df_120_240 %>%
  group_by(Strain, Recovery_label) %>%
  summarise(
    max_point = max(Norm_signal, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    text_y = max_point + 0.04,
    star_y = max_point + 0.11
  )
df_120_240_ss <- df_120_240_ss %>%
  left_join(text_y_120_240, by = c("Strain", "Recovery_label"))

df_120_240_points <- df_120_240 %>%
  mutate(
    point_fill = if_else(Strain == "TS559", "TS559_point", as.character(Strain))
  )

point_fill_colors <- c(
  "TS559_point" = "grey60",
  strain_colors[names(strain_colors) != "TS559"]
)

df_120_240_ss <- df_120_240_ss %>%
  mutate(
    stripe_fill = if_else(
      Strain == "TS559" & Recovery_label == "2 hr",
      "grey75",
      "black"
    )
  )
bar_plot_120_240 <- ggplot(
  df_120_240_ss,
  aes(
    x = Strain,
    y = mean_signal,
    fill = Strain,
    pattern = Recovery_label,
    group = Recovery_label
  )
) +
  geom_col_pattern(
    aes(
      pattern_fill = stripe_fill,
      pattern_colour = stripe_fill
    ),
    position = position_dodge(width = 0.75),
    width = 0.48,
    color = "black",
    linewidth = 0.5,
    alpha = 0.85,
    pattern_angle = 45,
    pattern_density = 0.25,
    pattern_spacing = 0.035,
    pattern_key_scale_factor = 0.6
  ) +
  scale_pattern_fill_identity() +
  scale_pattern_colour_identity() +
  geom_errorbar(
    aes(
      ymin = LL,
      ymax = UL,
      group = Recovery_label
    ),
    position = position_dodge(width = 0.75),
    width = 0.16,
    linewidth = 0.7
  ) +
  geom_point(
    data = df_120_240_points,
    aes(
      x = Strain,
      y = Norm_signal,
      fill = point_fill,
      group = Recovery_label
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 0.5,
    alpha = 0.8,
    stroke = 0.7,
    color = "black",
    position = position_jitterdodge(
      jitter.width = 0.14,
      jitter.height = -0.02,
      dodge.width = 0.65
    )
  ) +
  geom_text(
    aes(
      y = case_when(
        Strain == "∆AP lyase" & Recovery_label == "2 hr" ~ UL + 0.01,
        Strain == "∆AP lyase" & Recovery_label == "4 hr" ~ UL + 0.09,
        TRUE ~ UL + 0.07
      ),
      label = round(mean_signal, 2),
      group = Recovery_label
    ),
    position = position_dodge(width = 0.75),
    size = 4,
    fontface = "bold",
    vjust = 0
  ) +
  geom_text(
    data = pvals_120_240,
    aes(
      x = group2,
      y = case_when(
        group2 == "∆AP lyase" & Recovery_label == "2 hr" ~ UL + 0.07,
        group2 == "∆AP lyase" & Recovery_label == "4 hr" ~ UL + 0.15,
        TRUE ~ y.position
      ),
      label = p.adj.signif,
      group = Recovery_label
    ),
    inherit.aes = FALSE,
    position = position_dodge(width = 0.75),
    size = 4.5,
    fontface = "bold",
    vjust = 0
  ) +
  scale_fill_manual(
    values = c(strain_colors, point_fill_colors),
    guide = "none"
  ) +
  scale_pattern_manual(
    values = c("2 hr" = "stripe", "4 hr" = "none"),
    name = NULL
  ) +
  guides(
    pattern = guide_legend(
      override.aes = list(
        fill = "grey95"
      )
    )
  ) +
  scale_y_continuous(
    limits = c(0, max(pvals_120_240$y.position, na.rm = TRUE) + 0.12),
    breaks = seq(0, 1.2, 0.2),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = NULL,
    y = "Relative excision signal\n(normalized to TS559 at 4 hr)"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.title       = element_text(face = "bold", size = 18),
    axis.text.y =   element_text(face = "bold", color = "black", size = 20),
    axis.text.x = element_text(
      face = "bold",
      color = "black",
      size = 18,
      angle = 45,
      hjust = 1
    ),
    legend.text      = element_text(face = "bold", size = 20),
    legend.position  = "top",
    legend.key       = element_rect(fill = "pink", color = NA),
    legend.box.margin = margin(b = 8),
    panel.grid.minor = element_blank(),
    panel.border     = element_blank(),
    axis.line        = element_line(color = "black", linewidth = 0.9)
  )

print(bar_plot_120_240)

ggsave(
  filename = outfile_barplot_120_240,
  plot = bar_plot_120_240,
  width = 9,
  height = 6,
  units = "in",
  dpi = 600
)

# ---------------- SUPPLEMENTARY TABLE: EXCISION 120 AND 240 MIN ----------------

excision_120_240_stats <- df_120_240 %>%
  dplyr::group_by(Recovery_time) %>%
  dplyr::group_modify(~ {
    x_ts559 <- .x %>%
      dplyr::filter(Strain == "TS559") %>%
      dplyr::pull(Norm_signal)
    
    eligible_strains <- .x %>%
      dplyr::count(Strain, name = "n") %>%
      dplyr::filter(Strain != "TS559", n >= 2) %>%
      dplyr::pull(Strain) %>%
      as.character()
    
    purrr::map_dfr(eligible_strains, function(s) {
      x_mut <- .x %>%
        dplyr::filter(Strain == s) %>%
        dplyr::pull(Norm_signal)
      
      tt <- t.test(
        x = x_mut,
        y = x_ts559,
        alternative = "less",
        var.equal = FALSE
      )
      
      tibble::tibble(
        Strain = s,
        p = tt$p.value,
        t_stat = unname(tt$statistic),
        df = unname(tt$parameter)
      )
    })
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    Recovery_label = factor(
      Recovery_time,
      levels = c(120, 240),
      labels = c("2 hr", "4 hr")
    ),
    p_adj = p.adjust(p, method = "holm"),
    p_adj_signif = dplyr::case_when(
      p_adj <= 0.0001 ~ "****",
      p_adj <= 0.001  ~ "***",
      p_adj <= 0.01   ~ "**",
      p_adj <= 0.05   ~ "*",
      TRUE            ~ "ns"
    )
  )
format_p <- function(x) {
  case_when(
    is.na(x)   ~ NA_character_,
    x < 0.0001 ~ "<0.0001",
    TRUE       ~ sprintf("%.4f", x)
  )
}

excision_120_240_table_data <- df_120_240_ss %>%
  dplyr::left_join(
    excision_120_240_stats,
    by = c("Strain", "Recovery_label")
  ) %>%
  dplyr::mutate(
    mean_signal = round(mean_signal, 2),
    se_signal   = round(se_signal, 2),
    p           = dplyr::if_else(Strain == "TS559", NA_character_, format_p(p)),
    p_adj       = dplyr::if_else(Strain == "TS559", NA_character_, format_p(p_adj)),
    t_stat      = round(t_stat, 2),
    df          = round(df, 2),
    p_adj_signif = dplyr::if_else(Strain == "TS559", "", p_adj_signif)
  ) %>%
  dplyr::select(
    Recovery_label,
    Strain,
    n,
    mean_signal,
    se_signal,
    p,
    p_adj,
    t_stat,
    df,
    p_adj_signif
  )

pub_table_excision_120_240 <- excision_120_240_table_data %>%
  gt::gt(groupname_col = "Recovery_label") %>%
  gt::tab_header(
    title = "Supplementary Table X. Excision Product Recovery at 120 and 240 min",
    subtitle = gt::html("Relative excision signal normalized to TS559 at 240 min")
  ) %>%
  gt::cols_label(
    Strain       = "Strain",
    n            = "n (bio reps)",
    mean_signal  = "Mean relative signal",
    se_signal    = "SEM",
    p            = gt::html("Raw <i>P</i> vs TS559"),
    p_adj        = gt::html("Holm-adjusted <i>P</i>"),
    t_stat       = gt::html("Welch’s <i>t</i>"),
    df           = "df",
    p_adj_signif = "Sig."
  ) %>%
  gt::fmt_missing(
    columns = everything(),
    missing_text = "NA"
  ) %>%
  gt::tab_source_note(
    source_note = gt::html(
      "Summary of CPD-containing excision product recovery at 120 and 240 min after UV irradiation. 
      Excision signals were normalized to the mean TS559 signal at 240 min. 
      Statistical comparisons to TS559 were performed independently at each recovery time using one-sided Welch’s t-tests based on the a priori hypothesis of reduced excision product recovery in NER-deficient strains. 
      P values were adjusted for multiple comparisons using the Holm method. Exact raw P values, Holm-adjusted P values, Welch’s t statistics, and degrees of freedom are reported."
    )
  ) %>%
  gt::tab_style(
    style = gt::cell_text(weight = "bold"),
    locations = gt::cells_column_labels()
  )

print(pub_table_excision_120_240)

gt::gtsave(
  pub_table_excision_120_240,
  "excision_assays/03_output/Table_X_Excision_Recovery_120_240min.png"
)

# ==============================================================================
# 12. EXPORT COMPLETE 120- AND 240-MIN STATISTICAL SUMMARY CSV
# ==============================================================================

# ------------------------------------------------------------------------------
# Calculate complete Welch test statistics at each recovery time
# ------------------------------------------------------------------------------

excision_120_240_stats <- df_120_240 %>%
  
  dplyr::group_by(Recovery_time) %>%
  
  dplyr::group_modify(~ {
    
    # TS559 reference values for this recovery time
    x_ts559 <- .x %>%
      dplyr::filter(Strain == "TS559") %>%
      dplyr::pull(Norm_signal)
    
    # Strains with enough biological replicates for statistical testing
    eligible_strains <- .x %>%
      dplyr::count(Strain, name = "n") %>%
      dplyr::filter(
        Strain != "TS559",
        n >= 2
      ) %>%
      dplyr::pull(Strain) %>%
      as.character()
    
    # Perform one-sided Welch's t-test for each mutant vs TS559
    purrr::map_dfr(
      eligible_strains,
      function(s) {
        
        x_mut <- .x %>%
          dplyr::filter(Strain == s) %>%
          dplyr::pull(Norm_signal)
        
        tt <- t.test(
          x = x_mut,
          y = x_ts559,
          alternative = "less",
          var.equal = FALSE,
          conf.level = 0.95
        )
        
        tibble::tibble(
          Strain = s,
          
          p_value = tt$p.value,
          
          t_statistic =
            unname(tt$statistic),
          
          df =
            unname(tt$parameter),
          
          conf_low =
            tt$conf.int[1],
          
          conf_high =
            tt$conf.int[2]
        )
      }
    )
  }) %>%
  
  dplyr::ungroup() %>%
  
  # Holm correction across comparisons
  mutate(
    p_value_Holm = p.adjust(
      p_value,
      method = "holm"
    ),
    
    significance_Holm = case_when(
      p_value_Holm <= 0.0001 ~ "****",
      p_value_Holm <= 0.001  ~ "***",
      p_value_Holm <= 0.01   ~ "**",
      p_value_Holm <= 0.05   ~ "*",
      TRUE                   ~ "ns"
    )
  )


# ------------------------------------------------------------------------------
# Calculate descriptive statistics
# ------------------------------------------------------------------------------

excision_120_240_summary <- df_120_240 %>%
  
  group_by(
    Recovery_time,
    Recovery_label,
    Strain
  ) %>%
  
  summarise(
    
    # Biological replicates
    n_reps = sum(!is.na(Norm_signal)),
    
    # Descriptive statistics
    mean_signal =
      mean(Norm_signal, na.rm = TRUE),
    
    median_signal =
      median(Norm_signal, na.rm = TRUE),
    
    sd_signal =
      sd(Norm_signal, na.rm = TRUE),
    
    sem_signal =
      sd_signal / sqrt(n_reps),
    
    .groups = "drop"
  )


# ------------------------------------------------------------------------------
# Add TS559 reference values for effect-size calculations
# ------------------------------------------------------------------------------

ts559_reference <- excision_120_240_summary %>%
  
  filter(Strain == "TS559") %>%
  
  transmute(
    Recovery_time,
    
    TS559_mean =
      mean_signal,
    
    TS559_median =
      median_signal
  )


# ------------------------------------------------------------------------------
# Combine descriptive statistics and statistical tests
# ------------------------------------------------------------------------------

excision_120_240_csv <- excision_120_240_summary %>%
  
  left_join(
    ts559_reference,
    by = "Recovery_time"
  ) %>%
  
  left_join(
    excision_120_240_stats,
    by = c(
      "Recovery_time",
      "Strain"
    )
  ) %>%
  
  mutate(
    
    # Difference relative to TS559
    mean_difference_vs_TS559 =
      mean_signal - TS559_mean,
    
    median_difference_vs_TS559 =
      median_signal - TS559_median,
    
    # Fold-change relative to TS559
    mean_fold_change_vs_TS559 =
      mean_signal / TS559_mean,
    
    median_fold_change_vs_TS559 =
      median_signal / TS559_median
  ) %>%
  
  transmute(
    
    # --------------------------------------------------
    # Sample information
    # --------------------------------------------------
    
    Recovery_time_min =
      Recovery_time,
    
    Recovery_time =
      as.character(Recovery_label),
    
    Strain =
      as.character(Strain),
    
    n_reps =
      n_reps,
    
    
    # --------------------------------------------------
    # Descriptive statistics
    # --------------------------------------------------
    
    Mean_relative_excision_signal =
      round(mean_signal, 4),
    
    Median_relative_excision_signal =
      round(median_signal, 4),
    
    SD_relative_excision_signal =
      round(sd_signal, 4),
    
    SEM_relative_excision_signal =
      round(sem_signal, 4),
    
    
    # --------------------------------------------------
    # Effect relative to TS559
    # --------------------------------------------------
    
    Mean_difference_vs_TS559 =
      round(mean_difference_vs_TS559, 4),
    
    Median_difference_vs_TS559 =
      round(median_difference_vs_TS559, 4),
    
    Mean_fold_change_vs_TS559 =
      round(mean_fold_change_vs_TS559, 4),
    
    Median_fold_change_vs_TS559 =
      round(median_fold_change_vs_TS559, 4),
    
    
    # --------------------------------------------------
    # Welch's t-test
    # --------------------------------------------------
    
    p_value =
      p_value,
    
    Holm_adjusted_p_value =
      p_value_Holm,
    
    Significance_Holm =
      significance_Holm,
    
    Welch_t =
      round(t_statistic, 5),
    
    Welch_df =
      round(df, 5),
    
    One_sided_95CI_lower_difference =
      round(conf_low, 5),
    
    One_sided_95CI_upper_difference =
      round(conf_high, 5),
    
    
    # --------------------------------------------------
    # Analysis metadata
    # --------------------------------------------------
    
    Normalization =
      "Relative to mean TS559 excision signal at 240 min",
    
    Statistical_test =
      if_else(
        Strain == "TS559",
        NA_character_,
        "One-sided Welch t-test vs TS559"
      ),
    
    Alternative_hypothesis =
      if_else(
        Strain == "TS559",
        NA_character_,
        "Mutant < TS559"
      ),
    
    Multiple_testing_correction =
      if_else(
        Strain == "TS559",
        NA_character_,
        "Holm"
      )
  )


# ------------------------------------------------------------------------------
# Export CSV
# ------------------------------------------------------------------------------

out_csv_excision <-
  "excision_assays/03_output/Excision_120_240_Complete_Statistics.csv"

readr::write_csv(
  excision_120_240_csv,
  out_csv_excision,
  na = "NA"
)

print(excision_120_240_csv)

message(
  "Excision 120/240-min statistical summary saved to: ",
  out_csv_excision
)


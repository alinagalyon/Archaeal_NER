# ==============================================================================
# Script Name: UV Sensitivity Curve Fitting & LD50 Analysis
# Description:
#   1) Fits single- vs bi-exponential decay models to UV survival curves
#      (AIC-based selection; bi-exp only if >2 AIC points better)
#   2) Computes LD50 per biological replicate (root-finding on the best model)
#   3) Summarises LD50 across replicates (mean ± SEM) + stats vs TS559 + stars
#   4) Produces faceted plot (TS559 vs each mutant) and normalized barplot of LD50
#   5) Exports a supplemental table (AIC + selected model + LD50 mean±SEM + p)

# ==============================================================================

# 0. PACKAGE MANAGEMENT --------------------------------------------------------

required_packages <- c(
  "ggplot2", "dplyr", "tidyr", "minpack.lm",
  "ggtext", "purrr", "gt", "webshot2", "readr", "stringr"
)

new_packages <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]
if (length(new_packages)) install.packages(new_packages)

library(ggplot2)
library(dplyr)
library(tidyr)
library(minpack.lm)
library(ggtext)
library(purrr)
library(gt)
library(webshot2)
library(readr)
library(stringr)

# 1. DATA INITIALIZATION -------------------------------------------------------

# Input
infile <- "UV_sensitivity/∆NER/01_input/250923_compiled_uvsurvival_NER.csv"

df_raw <- readr::read_csv(infile, show_col_types = FALSE) %>%
  tidyr::drop_na()

# ---- auto-detect key columns ----
pick_first <- function(candidates, cols) {
  hit <- candidates[candidates %in% cols]
  if (length(hit) == 0) NA_character_ else hit[1]
}

cols <- colnames(df_raw)

strain_col <- "Strain"
uv_col     <- "UV"
surv_col   <- "Avg_surv"
rep_col    <- "rep"


# Define global strain order and facet arrangement
strain_order <- c("TS559", "aXPB", "aXPD", "aXPF", "Eta", "HAN", "aRNase_J", "PolB", "Fen1", "AP_lyase")
 
# Clean & standardize
df <- df_raw %>%
  transmute(
    Strain = as.character(.data[[strain_col]]),
    UV     = as.numeric(.data[[uv_col]]),
    Surv   = as.numeric(.data[[surv_col]]),
    BioRep = as.character(.data[[rep_col]])
  ) %>%
  filter(!is.na(Strain), !is.na(UV), !is.na(Surv), !is.na(BioRep)) %>%
  mutate(
    Strain = factor(Strain, levels = strain_order)
  )

# Convert survival to percent 
if (max(df$Surv, na.rm = TRUE) <= 1.5) {
  df <- df %>% mutate(Surv = Surv * 100)
}

# Replicate-level dose means
df_rep <- df %>%
  group_by(Strain, BioRep, UV) %>%
  summarise(Surv = mean(Surv, na.rm = TRUE), .groups = "drop")

# Summary across biological replicates
df_ss <- df_rep %>%
  group_by(Strain, UV) %>%
  summarise(
    mean_surv = mean(Surv, na.rm = TRUE),
    sd_surv   = sd(Surv, na.rm = TRUE),
    n_surv    = sum(!is.na(Surv)),
    se_surv   = sd_surv / sqrt(n_surv),
    .groups   = "drop"
  ) %>%
  mutate(Strain = factor(Strain, levels = strain_order))

mutants     <- df_ss %>% filter(Strain != "TS559") %>% distinct(Strain) %>% pull(Strain) %>% as.character()
facet_order <- c("TS559", mutants)

# 2. MODELING FUNCTIONS --------------------------------------------------------

f_single <- function(d, A, k, C) A * exp(-k * d) + C
f_bi     <- function(d, A1, k1, A2, k2, C) A1 * exp(-k1 * d) + A2 * exp(-k2 * d) + C

safe_aic <- function(fit) if (inherits(fit, "nls")) AIC(fit) else Inf

fit_one <- function(dat, x = "UV", y = "Surv") {
  dat <- dat %>% arrange(.data[[x]])
  xvals <- dat[[x]]
  yvals <- dat[[y]]
  
  if (nrow(dat) < 4 || all(is.na(yvals))) {
    return(list(
      preds = tibble(UV = numeric(0), y = numeric(0)),
      LD50 = NA_real_,
      aic_s = Inf, aic_b = Inf,
      model_type = NA_character_
    ))
  }
  
  y0   <- yvals[1]
  yend <- yvals[length(yvals)]
  A0   <- max(y0 - yend, 1)
  C0   <- max(min(yend, y0, 100), 0)
  k0   <- 0.02
  
  m1 <- try(
    nlsLM(
      yvals ~ f_single(xvals, A, k, C),
      start = list(A = A0, k = k0, C = C0),
      control = nls.lm.control(maxiter = 500)
    ),
    silent = TRUE
  )
  
  m2 <- try(
    nlsLM(
      yvals ~ f_bi(xvals, A1, k1, A2, k2, C),
      start = list(A1 = A0 * 0.6, k1 = k0 * 2, A2 = A0 * 0.4, k2 = k0 / 3, C = C0),
      control = nls.lm.control(maxiter = 500)
    ),
    silent = TRUE
  )
  
  aic_single <- safe_aic(m1)
  aic_bi     <- safe_aic(m2)
  
  if (aic_bi + 2 < aic_single) {
    fit  <- m2
    best <- "bi"
  } else {
    fit  <- m1
    best <- "single"
  }
  
  if (!inherits(fit, "nls")) {
    return(list(
      preds = tibble(UV = numeric(0), y = numeric(0)),
      LD50 = NA_real_,
      aic_s = aic_single, aic_b = aic_bi,
      model_type = best
    ))
  }
  
  dmax  <- max(xvals, na.rm = TRUE)
  dgrid <- seq(0, max(dmax, 90) * 1.2, length.out = 400)
  p <- coef(fit)
  
  preds <- if (best == "bi") {
    tibble(UV = dgrid, y = f_bi(dgrid, p["A1"], p["k1"], p["A2"], p["k2"], p["C"]))
  } else {
    tibble(UV = dgrid, y = f_single(dgrid, p["A"], p["k"], p["C"]))
  }
  
  f_root <- function(xx) {
    if (best == "bi") f_bi(xx, p["A1"], p["k1"], p["A2"], p["k2"], p["C"]) - 50
    else             f_single(xx, p["A"],  p["k"],  p["C"]) - 50
  }
  
  upper <- max(dmax, 90) * 5
  LD50_val <- try(uniroot(f_root, interval = c(0, upper))$root, silent = TRUE)
  LD50_val <- if (inherits(LD50_val, "try-error")) NA_real_ else as.numeric(LD50_val)
  
  list(preds = preds, LD50 = LD50_val, aic_s = aic_single, aic_b = aic_bi, model_type = best)
}

p_to_stars <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE ~ "ns"
  )
}

# 3. FIT LD50 PER BIOLOGICAL REPLICATE ----------------------------------------

# Fit each Strain x BioRep curve (using replicate-level dose means in df_rep)
fits_rep <- df_rep %>%
  group_by(Strain, BioRep) %>%
  group_map(~{
    res <- fit_one(.x, x = "UV", y = "Surv")
    tibble(
      Strain     = .y$Strain,
      BioRep     = .y$BioRep,
      LD50_rep   = res$LD50,
      AIC_Single = res$aic_s,
      AIC_Bi     = res$aic_b,
      ModelUsed  = res$model_type
    )
  }) %>%
  bind_rows() %>%
  mutate(Strain = factor(Strain, levels = strain_order))

# Summarise LD50 across biological replicates (mean ± SEM) + stats vs TS559
ts_ld50 <- fits_rep %>%
  filter(Strain == "TS559") %>%
  pull(LD50_rep) %>%
  na.omit()

ld50_summary <- fits_rep %>%
  group_by(Strain) %>%
  summarise(
    n_reps    = sum(!is.na(LD50_rep)),
    LD50_mean = mean(LD50_rep, na.rm = TRUE),
    LD50_sd   = sd(LD50_rep, na.rm = TRUE),
    LD50_sem  = LD50_sd / sqrt(n_reps),
    
    stats_obj = list({
      x <- na.omit(LD50_rep)
      
      if (as.character(dplyr::first(Strain)) == "TS559" ||
          length(x) < 2 ||
          length(ts_ld50) < 2) {
        NULL
      } else {
        tryCatch(
          t.test(
            x,
            ts_ld50,
            alternative = "less",
            var.equal = FALSE,
            conf.level = 0.95
          ),
          error = function(e) NULL
        )
      }
    }),
    
    .groups = "drop"
  ) %>%
  
  rowwise() %>%
  mutate(
    
    p_value = ifelse(
      is.null(stats_obj),
      NA_real_,
      stats_obj$p.value
    ),
    
    t_statistic = ifelse(
      is.null(stats_obj),
      NA_real_,
      unname(stats_obj$statistic)
    ),
    
    df = ifelse(
      is.null(stats_obj),
      NA_real_,
      unname(stats_obj$parameter)
    ),
    
    conf_low = ifelse(
      is.null(stats_obj),
      NA_real_,
      stats_obj$conf.int[1]
    ),
    
    conf_high = ifelse(
      is.null(stats_obj),
      NA_real_,
      stats_obj$conf.int[2]
    ),
    
    effect_size = LD50_mean - mean(ts_ld50, na.rm = TRUE),
    
    fold_change = LD50_mean / mean(ts_ld50, na.rm = TRUE),
    
    stars = p_to_stars(p_value)
    
  ) %>%
  
  ungroup() %>%
  select(-stats_obj)

# choose a strain-level model used by majority vote across reps
model_by_strain <- fits_rep %>%
  filter(!is.na(ModelUsed)) %>%
  group_by(Strain) %>%
  count(ModelUsed, name = "n") %>%
  slice_max(order_by = n, n = 1, with_ties = FALSE) %>%
  ungroup()

# 4. FIT MEAN CURVES FOR PLOTTING -------------------

fits_mean <- df_ss %>%
  group_by(Strain) %>%
  group_map(~{
    dat <- .x %>% transmute(UV = UV, Surv = mean_surv)
    res <- fit_one(dat, x = "UV", y = "Surv")
    tibble(
      Strain      = .y$Strain,
      LD50_curve  = res$LD50,
      AIC_Single_curve = res$aic_s,
      AIC_Bi_curve     = res$aic_b,
      ModelUsed_curve  = res$model_type,
      preds      = list(res$preds)
    )
  }) %>%
  bind_rows() %>%
  mutate(Strain = factor(Strain, levels = strain_order))

preds_all <- fits_mean %>%
  dplyr::select(Strain, preds) %>%
  tidyr::unnest(preds)

# 5. FACET DATA CONSTRUCTION ---------------------------------------------------

facet_order <- c("TS559", mutants)

# Duplicate TS559 into every mutant facet for direct comparison
preds_facets <- bind_rows(
  preds_all %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  preds_all %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  preds_all %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>%
  mutate(
    Facet  = factor(Facet, levels = facet_order),
    Strain = factor(Strain, levels = strain_order)
  )

means_facets <- bind_rows(
  df_ss %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  df_ss %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  df_ss %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>%
  mutate(
    Facet  = factor(Facet, levels = facet_order),
    Strain = factor(Strain, levels = strain_order)
  )

LD50_facets <- bind_rows(
  ld50_summary %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  ld50_summary %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  ld50_summary %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>%
  mutate(
    Facet  = factor(Facet, levels = facet_order),
    Strain = factor(Strain, levels = strain_order)
  )

# 6. AESTHETICS & LABELS -------------------------------------------------------

pal <- c(
  "TS559" = "black",
  "aXPB" = "darkturquoise",
  "aXPD" = "palegreen4",
  "aXPF" = "gold1",
  "HAN" = "steelblue3",
  "Eta" = "plum",
  "aRNase_J" = "red2",
  "PolB" = "lightsalmon",
  "Fen1" = "#D98B5F",
  "AP_lyase" = "mediumpurple3"
)

shape_map <- c(
  "TS559" = 16, "aXPB" = 17, "aXPD" = 15, "aXPF" = 3,
  "HAN" = 18, "Eta" = 4, "aRNase_J" = 6, "PolB" = 8, "Fen1" = 7,"AP_lyase" = 2
)

legend_labels <- c(
  "TS559" = "TS559",
  "aXPB"  = "\u2206aXPB",
  "aXPD"  = "\u2206aXPD",
  "aXPF"  = "\u2206aXPF",
  "HAN"   = "\u2206HAN",
  "Eta"   = "\u2206Eta",
  "aRNase_J" = "\u2206aRNase J",
  "PolB"  = "\u2206PolB",
  "Fen1" = "\u2206Fen1",
  "AP_lyase" = "\u2206AP lyase"
)

# clean mutant names for facet strips
clean_mutants <- gsub("_", " ", mutants)

# facet strip labels
facet_labels <- c(
  "TS559" = "TS559",
  setNames(
    paste0("TS559 vs \u2206", clean_mutants),
    mutants
  )
)

labels_facets <- bind_rows(
  tibble(Facet = "TS559", Strain_chr = "TS559", y_pos = 100),
  tibble(Facet = mutants, Strain_chr = mutants, y_pos = 100)
) %>%
  left_join(
    ld50_summary %>%
      mutate(Strain_chr = as.character(Strain)),
    by = "Strain_chr"
  ) %>%
  mutate(
    clean_name = gsub("_", " ", Strain_chr),
    display_name = case_when(
      Strain_chr == "TS559" ~ "TS559",
      TRUE ~ paste0("\u0394", clean_name)
    ),
    label_html = paste0(
      "<b>", display_name, ": LD<sub>50</sub> = ",
      round(LD50_mean, 1), " ± ", round(LD50_sem, 1), "</b>",
      if_else(is.na(stars) | stars == "", "", paste0("<br>", stars))
    ),
    Facet = factor(Facet, levels = facet_order)
  )

# 7. FINAL FITTED PLOT ---------------------------------------------------------

uv_sens_fitted <- ggplot() +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  
  geom_line(
    data = preds_facets,
    aes(x = UV, y = y, color = Strain, group = Strain),
    linewidth = 1.3
  ) +
  
  geom_point(
    data = means_facets,
    aes(x = UV, y = mean_surv, color = Strain, shape = Strain),
    size = 3
  ) +
  
  geom_errorbar(
    data = means_facets,
    aes(x = UV, ymin = mean_surv - se_surv, ymax = mean_surv + se_surv, color = Strain),
    width = 0,
    linewidth = 0.7,
    alpha = 0.7,
    show.legend = FALSE
  ) +
  
  geom_vline(
    data = LD50_facets %>% filter(!is.na(LD50_mean)),
    aes(xintercept = LD50_mean, color = Strain),
    linetype = "dotted",
    linewidth = 0.8,
    alpha = 0.7,
    show.legend = FALSE
  ) +
  
  geom_richtext(
    data = labels_facets,
    aes(x = 110, y = y_pos, label = label_html, color = "black"),
    hjust = 1,
    vjust = 1,
    fill = NA,
    label.color = NA,
    size = 7,
    fontface = "bold",
    color ="black",
    show.legend = FALSE
  ) +
  
  scale_color_manual(values = pal, breaks = strain_order, labels = legend_labels) +
  scale_shape_manual(values = shape_map, breaks = strain_order, labels = legend_labels) +
  scale_x_continuous(
    breaks = seq(0, 90, 10),
    limits = c(0, 110),
    expand = c(0.02, 0)
  ) +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    limits = c(0, 105),
    expand = c(0, 2)
  ) +
  labs(
    title = "UV Sensitivity: TS559 vs putative ∆NER strains",
    y = "% Survival",
    x = expression(bold("UV Dose (J/m"^2*")"))
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b = 15)),
    axis.title = element_text(face = "bold", size = 18),
    axis.text = element_text(size = 14, face = "bold", color = "black"),
    legend.position = "none",
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold", size = 18),
    panel.grid.minor = element_blank()
  ) +
  facet_wrap(
    ~ Facet,
    ncol = 2,
    drop = FALSE,
    labeller = labeller(Facet = facet_labels)
  )

print(uv_sens_fitted)
ggsave(
  filename = "UV_sensitivity/∆NER/03_output/Figure_2_UV_Survival_Fitted.pdf",
  plot = uv_sens_fitted,
  device = cairo_pdf,  # Ensures symbols and bold fonts render correctly
  width = 16,          # Width in inches
  height = 14,         # Height in inches
  units = "in",
  dpi = 600            # High resolution
)

# 8. FINAL SUPPLEMENTAL TABLE --------------------------------------------------

# Curve-fit AIC/model info from mean fits, used only for reporting model selection
curve_fit_tbl <- fits_mean %>%
  transmute(
    Strain = as.character(Strain),
    AIC_Single = AIC_Single_curve,
    AIC_Bi     = AIC_Bi_curve,
    ModelUsed  = ifelse(ModelUsed_curve == "bi", "Bi-exponential", "Single exponential")
  )

table_data <- ld50_summary %>%
  mutate(
    Strain = as.character(Strain),
    Strain_pretty = dplyr::case_match(
      Strain,
      "TS559" ~ "TS559",
      "aXPB"  ~ "\u2206aXPB",
      "aXPD"  ~ "\u2206aXPD",
      "aXPF"  ~ "\u2206aXPF",
      "HAN"   ~ "\u2206HAN",
      "Eta"   ~ "\u2206Eta",
      "aRNase_J" ~ "\u2206aRNase J",
      "PolB"  ~ "\u2206PolB",
      "AP_lyase" ~ "\u2206AP lyase",
      .default = Strain
    ),
    LD50_mean  = round(LD50_mean, 1),
    LD50_sem   = round(LD50_sem, 1),
    p_value    = ifelse(is.na(p_value), NA, signif(p_value, 3)),
    t_statistic = round(t_statistic, 2),
    df          = round(df, 2)
  ) %>%
  left_join(curve_fit_tbl, by = "Strain") %>%
  mutate(
    AIC_Single = round(AIC_Single, 1),
    AIC_Bi     = round(AIC_Bi, 1)
  ) %>%
  dplyr::select(
    Strain = Strain_pretty,
    n_reps,
    LD50_mean,
    LD50_sem,
    p_value,
    stars,
    t_statistic,
    df,
    AIC_Single,
    AIC_Bi,
    ModelUsed
  )

pub_table <- table_data %>%
  gt() %>%
  tab_header(
    title = "Supplementary Table 1. UV Sensitivity and Model Selection Parameters",
    subtitle = html("LD<sub>50</sub> values computed per biological replicate; curve-fit model selection based on mean survival curves")
  ) %>%
  cols_label(
    Strain      = "Strain",
    n_reps      = "n (bio reps)",
    LD50_mean   = html("LD<sub>50</sub> mean (J/m<sup>2</sup>)"),
    LD50_sem    = html("LD<sub>50</sub> SEM"),
    p_value     = html("<i>p</i> vs TS559"),
    stars       = "Sig.",
    t_statistic = html("Welch’s <i>t</i>"),
    df          = "df",
    AIC_Single  = "AIC (single-exp)",
    AIC_Bi      = "AIC (bi-exp)",
    ModelUsed   = "Selected model"
  ) %>%
  fmt_missing(
    columns = everything(),
    missing_text = "NA"
  ) %>%
  tab_source_note(
    source_note = html(
      "LD<sub>50</sub> values were calculated independently for each biological replicate and are reported as mean ± SEM. 
      Statistical comparisons were performed using one-sided Welch’s t-tests on replicate LD<sub>50</sub> values relative to TS559. 
      Model selection was performed by AIC using fits to the mean survival curve for each strain; bi-exponential models were selected only when the AIC improved by >2 units relative to the single-exponential model."
    )
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_column_labels()
  )

print(pub_table)

gtsave(
  pub_table,
  "UV_sensitivity/∆NER/03_output/Table_1_UV_Sensitivity.png"
)

# 9. EXPORT STATISTICAL SUMMARY CSV --------------------------------------------

# Prepare data for CSV export
# Note: LD50_mean is the LD50, LD50_sem is the SEM, and p_value is the p-value
uv_stats_csv <- ld50_summary %>%
  mutate(
    Strain_Label = legend_labels[as.character(Strain)],
    # Rounding for clean reporting
    LD50 = round(LD50_mean, 2),
    SEM = round(LD50_sem, 2),
    #scientific notation
    `p-value` = format.pval(p_value, digits = 3),
    Significance = if_else(stars == "" | is.na(stars), "ns", stars)
  ) %>%
  dplyr::select(Strain = Strain_Label, LD50, SEM, `p-value`, Significance)


out_csv_uv <- "UV_sensitivity/∆NER/03_output/UV_Sensitivity_LD50_Stats.csv"

# Save to CSV
write.csv(uv_stats_csv, out_csv_uv, row.names = FALSE)

print(uv_stats_csv)

########## LD50 bar plot generation ##########

# 6. AESTHETICS & NORMALIZED CALCULATIONS --------------------------------------

ts_ref <- ld50_summary %>% filter(Strain == "TS559")
ld_ts  <- ts_ref$LD50_mean
se_ts  <- ts_ref$LD50_sem

ld50_norm_data <- ld50_summary %>%
  mutate(
    LD50_norm = LD50_mean / ld_ts,
    SE_norm = LD50_sem / ld_ts,
    Strain = factor(Strain, levels = strain_order)
  )

# 7. GENERATE BAR PLOT ---------------------------------------------------------
# Reference values from TS559 for normalization 
ts_ref <- ld50_summary %>% filter(Strain == "TS559")
ld_ts  <- ts_ref$LD50_mean
se_ts  <- ts_ref$LD50_sem

# Summary values for bars
ld50_norm_data <- ld50_summary %>%
  mutate(
    LD50_norm = LD50_mean / ld_ts,
    SE_norm   = LD50_sem / ld_ts,
    Strain    = factor(Strain, levels = strain_order)
  )

# Replicate-level normalized points
ld50_norm_points <- fits_rep %>%
  mutate(
    LD50_norm_rep = LD50_rep / ld_ts,
    Strain = factor(Strain, levels = strain_order)
  ) %>%
  filter(!is.na(LD50_norm_rep))

ld50_norm_data <- ld50_norm_data %>%
  mutate(
    label_y_num = LD50_norm + SE_norm +
      if_else(as.character(Strain) %in% c("TS559"), 0.05, 0.14)
  )

plot_bars <- ggplot(ld50_norm_data, aes(x = Strain, y = LD50_norm, fill = Strain)) +
  geom_col(color = "black", alpha = 0.85, linewidth = 0.8, width = 0.6) +
  geom_errorbar(
    aes(
      ymin = pmax(0, LD50_norm - SE_norm),
      ymax = LD50_norm + SE_norm
    ),
    width = 0.2, linewidth = 1, color = "black"
  ) +
  geom_text(
    aes(y = label_y_num + 0.05, label = stars),
    size = 7, fontface = "bold", vjust = 0
  ) +
  geom_text(
    aes(y = label_y_num, label = round(LD50_norm, digits = 3)),
    size = 8, fontface = "bold"
  ) +
  geom_point(
    data = ld50_norm_points,
    aes(x = Strain, y = LD50_norm_rep, fill = Strain),
    inherit.aes = FALSE,
    size = 2,
    shape = 21,
    stroke = 1,
    color = "black"
  ) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.8, alpha = 0.6) +
  scale_fill_manual(values = pal) +
  scale_x_discrete(labels = legend_labels) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.1)),
    limits = c(0, NA)
  ) +
  labs(
    y = "<b>Relative LD<sub>50</sub>", 
    x = NULL
  ) +
  theme_minimal(base_size = 18) +
  theme(
    plot.title    = element_text(face = 'bold', size = 26, hjust = 0.5),
    plot.subtitle = element_text(size = 14, hjust = 0.5, face = "italic"),
    axis.title    = element_text(face = 'bold', size = 28),
    axis.title.y = element_markdown(),
    axis.text     = element_text(size = 23, face = 'bold', color = "black"),
    axis.text.x   = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    panel.border    = element_blank(),              
    axis.line       = element_line(color = "black", linewidth = 1), 
    panel.grid.minor = element_blank()
  )


print(plot_bars)

# Export the plot
ggsave(
  "UV_sensitivity/∆NER/03_output/Normalized_LD50_BarPlot.pdf",
  plot = plot_bars,
  device = cairo_pdf,
  width = 16,
  height = 10
)


# ==============================================================================
# 8. EXPORT COMPLETE STATISTICAL SUMMARY CSV
# ==============================================================================

# Mean-curve model selection information
curve_fit_tbl <- fits_mean %>%
  transmute(
    Strain = as.character(Strain),
    AIC_Single = AIC_Single_curve,
    AIC_Bi = AIC_Bi_curve,
    Delta_AIC = AIC_Single_curve - AIC_Bi_curve,
    Selected_Model = case_when(
      ModelUsed_curve == "bi" ~ "Bi-exponential",
      ModelUsed_curve == "single" ~ "Single exponential",
      TRUE ~ NA_character_
    )
  )

# Combine LD50 statistics, statistical tests, and model selection
uv_stats_csv <- ld50_summary %>%
  mutate(
    Strain = as.character(Strain),
    
    Strain_Label = dplyr::case_match(
      Strain,
      "TS559"      ~ "TS559",
      "aXPB"       ~ "\u0394aXPB",
      "aXPD"       ~ "\u0394aXPD",
      "aXPF"       ~ "\u0394aXPF",
      "HAN"        ~ "\u0394HAN",
      "Eta"        ~ "\u0394Eta",
      "aRNase_J"   ~ "\u0394aRNase J",
      "PolB"       ~ "\u0394PolB",
      "Fen1"       ~ "\u0394Fen1",
      "AP_lyase"   ~ "\u0394AP lyase",
      .default = Strain
    )
  ) %>%
  
  left_join(curve_fit_tbl, by = "Strain") %>%
  
  transmute(
    Strain = Strain_Label,
    
    # Biological replicates
    n_reps = n_reps,
    
    # LD50 statistics
    LD50_mean_J_m2 = round(LD50_mean, 3),
    LD50_SD = round(LD50_sd, 3),
    LD50_SEM = round(LD50_sem, 3),
    
    # Comparison with TS559
    Effect_size_J_m2 = round(effect_size, 3),
    Fold_change_vs_TS559 = round(fold_change, 3),
    
    # Welch's t-test
    p_value = p_value,
    Significance = stars,
    Welch_t = round(t_statistic, 4),
    Welch_df = round(df, 4),
    CI_low = round(conf_low, 3),
    CI_high = round(conf_high, 3),
    
    # Model selection
    AIC_single_exp = round(AIC_Single, 3),
    AIC_bi_exp = round(AIC_Bi, 3),
    Delta_AIC_single_minus_bi = round(Delta_AIC, 3),
    Selected_model = Selected_Model
  )

# Output location
out_csv_uv <- "UV_sensitivity/∆NER/03_output/UV_Sensitivity_Complete_Statistics.csv"

# Export
readr::write_csv(
  uv_stats_csv,
  out_csv_uv,
  na = "NA"
)

# Optional: display in R console
print(uv_stats_csv)

message("Statistical summary saved to: ", out_csv_uv)

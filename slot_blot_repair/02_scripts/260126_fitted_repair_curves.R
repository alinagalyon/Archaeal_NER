# ==============================================================================
# CPD Repair Kinetics — Non-Linear Regression & x50 Comparison
# ==============================================================================

library(tidyverse)
library(minpack.lm)
library(ggtext)
library(car)
library(MASS) # Note: MASS conflicts with dplyr::select

# 1. SETUP & DATA CLEANING -----------------------------------------------------
# (Ensure path is correct for your environment)
raw <- read.csv("slot_blot_repair/01_input/250924_compiled_repair.csv")

df <- raw %>%
  drop_na(Intensity) %>%
  filter(!is.na(Strain)) %>%
  mutate(Strain = stringr::str_trim(as.character(Strain)))

strain_order <- c("TS559","aXPB","aXPD","aXPF","Eta","PolB")
df$Strain <- factor(df$Strain, levels = strain_order)

# Summary for fitting
df_ss <- df %>%
  group_by(Strain, Sample) %>%
  summarise(mean_int = mean(Intensity), .groups = "drop")

mutants <- setdiff(strain_order, "TS559")
facet_order <- c("TS559", mutants)

# 2. MODEL DEFINITIONS ---------------------------------------------------------
f_single <- function(t, A, k, C) A * exp(-k * t) + C
f_bi     <- function(t, A1, k1, A2, k2, C) A1 * exp(-k1 * t) + A2 * exp(-k2 * t) + C

.safe_uniroot <- function(fun, lower, upper) {
  out <- try(uniroot(fun, interval = c(lower, upper))$root, silent = TRUE)
  if (inherits(out, "try-error")) NA_real_ else as.numeric(out)
}

# 3. FITTING & STATISTICAL COMPARISON ------------------------------------------
fit_one <- function(d, n_boot = 500) {
  d <- arrange(d, Sample)
  y0 <- d$mean_int[1]; yend <- d$mean_int[nrow(d)]
  A0 <- max(y0 - yend, 1); C0 <- max(min(yend, y0), 0); k0 <- 0.002
  
  m1 <- try(nlsLM(mean_int ~ f_single(Sample, A, k, C), data = d, 
                  start = list(A = A0, k = k0, C = C0)), silent = TRUE)
  m2 <- try(nlsLM(mean_int ~ f_bi(Sample, A1, k1, A2, k2, C), data = d, 
                  start = list(A1 = A0*0.5, k1 = k0*2, A2 = A0*0.5, k2 = k0/5, C = C0)), silent = TRUE)
  
  get_aic <- function(f) if (inherits(f, "nls")) AIC(f) else Inf
  fit <- if (get_aic(m2) + 2 < get_aic(m1)) m2 else m1
  best <- if (identical(fit, m2)) "bi" else "single"
  
  par_hat <- coef(fit)
  f_root <- function(x, par) {
    if (best == "bi") f_bi(x, par["A1"], par["k1"], par["A2"], par["k2"], par["C"]) - 50
    else f_single(x, par["A"], par["k"], par["C"]) - 50
  }
  
  x50 <- .safe_uniroot(function(x) f_root(x, par_hat), 0, 10000)
  
  # Calculate SE for x50
  SE <- NA
  V <- try(vcov(fit), silent = TRUE)
  if (!inherits(V, "try-error") && !is.na(x50)) {
    if (best == "single") {
      dm <- try(deltaMethod(fit, "log((50 - C)/A)/(-k)"), silent = TRUE)
      if (!inherits(dm, "try-error")) SE <- as.numeric(dm$SE)
    } else {
      draws <- try(MASS::mvrnorm(n = n_boot, mu = par_hat, Sigma = V), silent = TRUE)
      if (!inherits(draws, "try-error")) {
        xboots <- apply(draws, 1, function(p) {
          names(p) <- names(par_hat); .safe_uniroot(function(x) f_root(x, p), 0, 10000)
        })
        SE <- sd(xboots, na.rm = TRUE)
      }
    }
  }
  
  # Generate Prediction Grid
  tgrid <- seq(0, 1000, length.out = 200)
  preds <- tibble(Sample = tgrid, 
                  y = if(best=="bi") f_bi(tgrid, par_hat["A1"], par_hat["k1"], par_hat["A2"], par_hat["k2"], par_hat["C"])
                  else f_single(tgrid, par_hat["A"], par_hat["k"], par_hat["C"]))
  
  list(x50 = x50, SE = SE, preds = preds)
}

# Execute fits
results <- df_ss %>%
  group_by(Strain) %>%
  group_map(~{
    res <- fit_one(.x)
    tibble(Strain = .y$Strain, x50 = res$x50, SE = res$SE, preds = list(res$preds))
  }) %>% bind_rows()

# Calculate significance relative to TS559
x50_ts <- results$x50[results$Strain == "TS559"]
SE_ts  <- results$SE[results$Strain == "TS559"]

results <- results %>%
  mutate(
    z = (x50 - x50_ts) / sqrt(SE^2 + SE_ts^2),
    pval = 2 * pnorm(-abs(z)),
    stars = case_when(
      Strain == "TS559" ~ "",
      pval < 0.001 ~ "***",
      pval < 0.01  ~ "**",
      pval < 0.05  ~ "*",
      TRUE         ~ "ns"
    )
  )

# 4. PLOT DATA PREPARATION (FACETED LOGIC) -------------------------------------


# A. Curves: Duplicate TS559 data into every mutant facet
preds_facets <- bind_rows(
  results %>% dplyr::select(Strain, preds) %>% unnest(preds) %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  results %>% dplyr::select(Strain, preds) %>% unnest(preds) %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  results %>% dplyr::select(Strain, preds) %>% unnest(preds) %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>% mutate(Facet = factor(Facet, levels = facet_order), Strain = factor(Strain, levels = strain_order))

# B. Mean Points: Duplicate TS559 points into every mutant facet
df_facets <- bind_rows(
  df_ss %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  df_ss %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  df_ss %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>% mutate(Facet = factor(Facet, levels = facet_order), Strain = factor(Strain, levels = strain_order))

# C. NEW: x50 Verticals: Duplicate TS559 x50 line into every mutant facet
# This ensures only WT and the respective mutant lines appear in each box
x50_facets <- bind_rows(
  results %>% dplyr::select(Strain, x50) %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  results %>% dplyr::select(Strain, x50) %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  results %>% dplyr::select(Strain, x50) %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>% 
  filter(!is.na(x50)) %>% # Only keep lines for models that actually crossed 50%
  mutate(Facet = factor(Facet, levels = facet_order), Strain = factor(Strain, levels = strain_order))

# 5. LABELS & AESTHETICS -------------------------------------------------------
facet_annote <- bind_rows(
  # Move WT label higher
  label_data %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559", y_pos = 120),
  
  # Move Mutant labels lower
  label_data %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain), y_pos = 100),
  
  # Ensure WT line in mutant facets is also higher
  label_data %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants) %>% mutate(y_pos = 120)
) %>% mutate(Facet = factor(Facet, levels = facet_order))

legend_labels <- c("TS559" = "TS559",
                   
                   "aXPB" = "\u2206aXPB",
                   
                   "aXPD" = "\u2206aXPD",
                   
                   "aXPF" = "\u2206aXPF",
                   
                   "Eta"  = "\u2206Eta",
                   
                   "PolB" = "\u2206PolB")

# 6. VISUALIZATION -------------------------------------------------------------
kinetics_plot <- ggplot() +
  # 50% threshold line
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  
  # Fitted Curves
  geom_line(data = preds_facets, aes(x = Sample, y = y, color = Strain, group = Strain), linewidth = 1.3) +
  
  # Mean points
  geom_point(data = df_facets, aes(x = Sample, y = mean_int, color = Strain, shape = Strain), size = 3) +
  
  # UPDATED: x50 Vertical markers (now uses x50_facets)
  geom_vline(
    data = x50_facets, 
    aes(xintercept = x50, color = Strain), 
    linetype = "dotted", 
    linewidth = 0.8, 
    alpha = 0.7,
    show.legend = FALSE
  ) +
  
  # RichText Annotations
  geom_richtext(data = facet_annote, aes(x = 980, y = y_pos, label = label_html, color = Strain),
                hjust = 1, vjust = 1, fill = NA, label.color = NA, size = 8, fontface = "bold", show.legend = FALSE) +
  
  # Scales & Theme
  scale_color_manual(values = pal, labels = legend_labels) +
  scale_shape_manual(values = c(16, 17, 15, 18, 8, 4), labels = legend_labels) +
  scale_x_continuous(breaks = seq(0, 1000, 200), expand = c(0.02, 0)) +
  scale_y_continuous(breaks = seq(0, 120, 20), limits = c(0, 125), expand = c(0, 2)) +
  labs(title = "CPD Repair Kinetics", y = expression(bold("Blot Intensity (% of t"[0]*")")), x = "Repair Time (minutes)") +
  theme_bw() +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b=15)),
    axis.title    = element_text(face = "bold", size = 18),
    axis.text     = element_text(size = 14, face = "bold", color = "black"),
    legend.text   = element_text(face = "bold", size = 14, hjust = 0),
    legend.title  = element_blank(),
    strip.background = element_rect(fill = "grey95", color = "black"),
    strip.text    = element_text(face = "bold", size = 20),
    panel.grid.minor = element_blank()
  ) +
  facet_wrap(~ Facet, ncol = 2, labeller = labeller(Facet = facet_labeller))

print(kinetics_plot)

# 6. EXPORT --------------------------------------------------------------------
# Saving as a high-res PDF for submission
ggsave("slot_blot_repair/03_output/CPD_Repair_Efficiency_Fitted_Facets.pdf", plot = kinetics_plot, width = 12, height = 10, units = "in", device = cairo_pdf)

###### Model selection justification ########
library(tidyverse)
library(minpack.lm)
library(ggpubr)

# 1. GENERATE THE DATA AND EQUATIONS ------------------------------------------
equation_summary <- df_ss %>%
  group_by(Strain) %>%
  group_modify(~ {
    d <- arrange(.x, Sample)
    y0 <- d$mean_int[1]; yend <- d$mean_int[nrow(d)]
    A0 <- max(y0 - yend, 1); C0 <- max(min(yend, y0), 0); k0 <- 0.002
    
    # Fit Single
    m1 <- try(nlsLM(mean_int ~ f_single(Sample, A, k, C), data = d, 
                    start = list(A = A0, k = k0, C = C0)), silent = TRUE)
    # Fit Bi
    m2 <- try(nlsLM(mean_int ~ f_bi(Sample, A1, k1, A2, k2, C), data = d, 
                    start = list(A1 = A0*0.5, k1 = k0*2, A2 = A0*0.5, k2 = k0/5, C = C0)), silent = TRUE)
    
    aic1 <- if (inherits(m1, "nls")) AIC(m1) else Inf
    aic2 <- if (inherits(m2, "nls")) AIC(m2) else Inf
    delta_aic <- aic1 - aic2
    
    # Selection Logic
    if(delta_aic > 2) {
      fit <- m2
      p <- coef(m2)
      model_type <- "Bi-exponential"
      # Construct Equation String
      eq <- sprintf("I(t) = %.1f·e^{-%.4ft} + %.1f·e^{-%.4ft} + %.1f", 
                    p["A1"], p["k1"], p["A2"], p["k2"], p["C"])
    } else {
      fit <- m1
      p <- coef(m1)
      model_type <- "Single-exponential"
      # Construct Equation String
      eq <- sprintf("I(t) = %.1f·e^{-%.4ft} + %.1f", 
                    p["A"], p["k"], p["C"])
    }
    
    tibble(
      Model = model_type,
      `AIC (Single)` = round(aic1, 1),
      `AIC (Bi)` = round(aic2, 1),
      Equation = eq
    )
  })

# 2. FORMAT AND SAVE AS PNG ---------------------------------------------------
# Using ggtexttable for a professional publication look
table_plot <- ggtexttable(equation_summary, 
                          rows = NULL, 
                          theme = ttheme(
                            base_size = 10,
                            colnames.style = colnames_style(fill = "grey90", face = "bold"),
                            tbody.style = tbody_style(fill = c("white", "grey98"), size = 9)
                          )) %>%
  tab_add_title(text = "Fitted Repair Kinetics Equations by Strain", 
                face = "bold", size = 16, padding = unit(1, "line")) %>%
  tab_add_footnote(text = "Note: Model selection based on AIC (threshold Delta > 2). I(t) represents % intensity at time t.", 
                   size = 9, face = "italic")

# Save the table
ggsave("slot_blot_repair/03_output/Repair_Equations_Table.png", plot = table_plot, width = 11, height = 5, dpi = 300)

# View the table
print(equation_summary)

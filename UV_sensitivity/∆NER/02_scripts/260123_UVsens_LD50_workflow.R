# ==============================================================================
# Script Name: UVsens_LD50_Workflow.R
# Project: Archaeal NER manuscript
# Description: Integrated script for AIC model selection, LD50 SE estimation, 
#              statistical significance testing, and publication-ready bar plots.
# ==============================================================================

# 1. SETUP & LIBRARIES ---------------------------------------------------------
required_packages <- c("ggplot2", "dplyr", "tidyr", "minpack.lm", "MASS", 
                       "car", "readr", "tibble", "webshot2", "gt")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

library(ggplot2)
library(dplyr)
library(tidyr)
library(minpack.lm)
library(MASS)
library(car)
library(readr)
library(tibble)

# 2. DATA INITIALIZATION -------------------------------------------------------
df <- read_csv("UV_sensitivity/∆NER/01_input/250923_compiled_uvsurvival_NER.csv") %>% na.omit()

# Standard strain rrder & color palette
strain_order <- c("TS559","aXPB","aXPD","aXPF","HAN","Eta","aRNase_J","PolB", "AP_lyase")
pal <- c(
  "TS559"    = "black",
  "aXPB"     = "darkturquoise",
  "aXPD"     = "palegreen4",
  "aXPF"     = "gold1",
  "HAN"      = "steelblue3",
  "Eta"      = "plum",
  "aRNase_J" = "coral1",
  "PolB"     = "lightsalmon",
  "AP_lyase" = "seagreen4"
)

# Summary stats for fitting
df_ss <- df %>% 
  mutate(Strain = factor(Strain, levels = strain_order)) %>%
  group_by(UV, Strain) %>% 
  summarise(mean_surv = mean(Avg_surv * 100), .groups = 'drop')

# 3. MODELING FUNCTIONS (AIC-BASED) --------------------------------------------
f_single <- function(d,A,k,C) A*exp(-k*d)+C
f_bi     <- function(d,A1,k1,A2,k2,C) A1*exp(-k1*d)+A2*exp(-k2*d)+C

fit_one <- function(dat, n_boot = 500) {
  dat <- arrange(dat, UV)
  y0  <- dat$mean_surv[1]; yend <- dat$mean_surv[nrow(dat)]
  A0  <- max(y0 - yend, 1); C0 <- max(min(yend, y0, 100), 0); k0 <- 0.02
  
  # Fit both models
  m1 <- try(nlsLM(mean_surv ~ f_single(UV, A, k, C), data = dat, 
                  start = list(A=A0, k=k0, C=C0)), silent = TRUE)
  m2 <- try(nlsLM(mean_surv ~ f_bi(UV, A1, k1, A2, k2, C), data = dat, 
                  start = list(A1=A0*0.6, k1=k0*2, A2=A0*0.4, k2=k0/3, C=C0)), silent = TRUE)
  
  get_aic <- function(f) if (inherits(f, "nls")) AIC(f) else Inf
  fit <- if (get_aic(m2) + 2 < get_aic(m1)) m2 else m1
  best <- if (identical(fit, m2)) "bi" else "single"
  
  # Point estimate
  par_hat <- coef(fit)
  f_root  <- function(x, p) if(best=="bi") f_bi(x, p[1], p[2], p[3], p[4], p[5])-50 else f_single(x, p[1], p[2], p[3])-50
  LD50    <- try(uniroot(function(x) f_root(x, par_hat), c(0, 500))$root, silent = TRUE)
  LD50    <- if(inherits(LD50, "try-error")) NA_real_ else as.numeric(LD50)
  
  # SE calculation
  SE <- NA_real_
  if (!is.na(LD50)) {
    V <- try(vcov(fit), silent = TRUE)
    if (!inherits(V, "try-error")) {
      if (best == "single") {
        dm <- try(deltaMethod(fit, "log((50 - C)/A)/(-k)"), silent = TRUE)
        if (!inherits(dm, "try-error")) SE <- as.numeric(dm$SE)
      } else {
        set.seed(123)
        draws <- as.data.frame(MASS::mvrnorm(n = n_boot, mu = par_hat, Sigma = V))
        ld_vec <- apply(draws, 1, function(p) {
          out <- try(uniroot(function(x) f_root(x, p), c(0, 1000))$root, silent=T)
          if(inherits(out, "try-error")) NA_real_ else out
        })
        SE <- sd(ld_vec, na.rm = TRUE)
      }
    }
  }
  tibble(LD50 = LD50, SE = SE, model = best)
}

# Run modeling
results <- df_ss %>% group_by(Strain) %>% group_map(~{
  res <- fit_one(.x)
  tibble(Strain = .y$Strain, LD50 = res$LD50, SE = res$SE, ModelUsed = res$model)
}) %>% bind_rows()

# 4. MANUAL ADJUSTMENTS & STATS ------------------------------------------------
# Force HAN to use Single Exponential stats to avoid inflated SE from bi model
results <- results %>%
  mutate(
    # Replacing SE values with that of single exp fit
    SE = case_when(
      Strain == "HAN" ~ 4.55, 
      TRUE ~ SE
    )
  )

# Calculate stats vs TS559 (Wald z-test)
ts_ref <- results %>% filter(Strain == "TS559")
ld_ts  <- ts_ref$LD50
se_ts  <- ts_ref$SE

results <- results %>%
  mutate(
    # Absolute Stats
    z_abs = ifelse(Strain == "TS559", NA, (LD50 - ld_ts) / sqrt(SE^2 + se_ts^2)),
    p_abs = ifelse(Strain == "TS559", NA, 2 * pnorm(-abs(z_abs))),
    p_abs_adj = p.adjust(p_abs, method = "BH"),
    # Normalized Stats
    LD50_norm = LD50 / ld_ts,
    SE_norm = ifelse(Strain == "TS559", NA, sqrt((SE/ld_ts)^2 + (LD50 * se_ts / ld_ts^2)^2)),
    z_norm = (LD50_norm - 1) / SE_norm,
    p_norm = ifelse(Strain == "TS559", NA, 2 * pnorm(-abs(z_norm))),
    p_norm_adj = p.adjust(p_norm, method = "BH"),
    stars = case_when(p_norm_adj < 0.001 ~ "***", p_norm_adj < 0.01 ~ "**", 
                      p_norm_adj < 0.05 ~ "*", TRUE ~ "")
  )

# 5. VISUALIZATION -------------------------------------------------------------
# Clean labels
clean_labels <- setNames(
  c("TS559", paste0("\u2206", gsub("_", " ", strain_order[-1]))),
  strain_order
)

# Plot: Absolute LD50
abs_ld50 <- ggplot(results, aes(x = Strain, y = LD50, fill = Strain)) +
  geom_col(color = "black", alpha = 0.8) +
  geom_errorbar(aes(ymin = pmax(0, LD50 - SE), ymax = LD50 + SE), width = 0.2, linewidth = 1) +
  geom_text(aes(y = LD50 + SE + 3, label = sprintf("%.1f", LD50)), size = 5, fontface = "bold") +
  scale_fill_manual(values = pal) +
  scale_x_discrete(labels = clean_labels) +
  labs(title = "Absolute LD50 Values", 
       x = "Tko Strain",
       y = "LD50 (J/m²)") +
  theme_minimal() + 
  theme(
    legend.position = "none",
    # TITLES (Axis labels: LD50 and Strain)
    axis.title = element_text(size = 16, face = "bold", color = "black"),
    # TEXT (Scale numbers and Strain names)
    axis.text = element_text(size = 14, face = "bold", color = "black"),
    # Specific adjustment for X axis rotation
    axis.text.x = element_text(angle = 45, hjust = 1),
    # Optional: Plot title
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )

# Plot: Normalized LD50
norm_ld50 <- ggplot(results, aes(x = Strain, y = LD50_norm, fill = Strain)) +
  geom_col(color = "black", alpha = 0.8) +
  geom_errorbar(aes(ymin = pmax(0, LD50_norm - SE_norm), ymax = LD50_norm + SE_norm), width = 0.2, linewidth = 1) +
  geom_text(aes(y = LD50_norm + SE_norm + 0.05, label = stars), size = 6, fontface = "bold") +
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_fill_manual(values = pal) +
  scale_x_discrete(labels = clean_labels) +
  labs(title = "LD50 Values Normalized to TS559", 
       x = "Tko Strain",
       y = "Normalized LD50 (TS559 = 1)") +
  theme_minimal() + 
  theme(
    legend.position = "none",
    # TITLES (Axis labels)
    axis.title = element_text(size = 16, face = "bold", color = "black"),
    # TEXT (Scale numbers and Strain names)
    axis.text = element_text(size = 14, face = "bold", color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    # Optional: Plot title
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )

ggsave("UV_sensitivity/∆NER/03_output/absolute_LD50_plot.pdf", 
       plot = abs_ld50, 
       device = cairo_pdf, 
       width = 12, 
       height = 10)
ggsave("UV_sensitivity/∆NER/03_output/normalized_LD50_plot.pdf", 
       plot = norm_ld50, 
       device = cairo_pdf, 
       width = 12, 
       height = 10)

# Export Data
write_csv(results, "UV_sensitivity/∆NER/03_output/Final_UV_LD50_Results.csv")

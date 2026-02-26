# ==============================================================================
# CPD Repair Kinetics — Final Version with Custom Palette & "ns" Stats
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(minpack.lm)
  library(ggtext)
  library(car)
  library(MASS)
  library(ggpubr)
})

# ------------------------------- 1. SETUP -------------------------------------
infile   <- "slot_blot_repair/01_input/250924_compiled_repair.csv"
out_pdf  <- "slot_blot_repair/03_output/CPD_Repair_Efficiency_Fitted_Facets.pdf"

# YOUR EXACT COLOR PALETTE
strain_colors <- c(
  "TS559"      = "black", 
  "∆aXPB"      = "darkturquoise", 
  "∆aXPD"      = "palegreen4", 
  "∆aXPF"      = "gold1", 
  "∆HAN"       = "steelblue3",
  "∆Eta"       = "plum",
  "∆aRNase J"  = "coral1", 
  "∆PolB"      = "lightsalmon",
  "AP lyase"  =  "darkgreen"
)

raw <- read.csv(infile)

# Clean data and add ∆ prefix to mutants to match palette names
df <- raw %>%
  drop_na(Intensity) %>%
  filter(!is.na(Strain)) %>%
  mutate(Strain = stringr::str_trim(as.character(Strain))) %>%
  mutate(Strain = if_else(Strain == "TS559", Strain, paste0("∆", Strain))) %>%
  mutate(Strain = factor(Strain, levels = names(strain_colors)))

# Strain-level means for plot points
df_ss <- df %>%
  group_by(Strain, Sample) %>%
  summarise(mean_int = mean(Intensity), .groups = "drop")

mutants <- setdiff(names(strain_colors), "TS559")
facet_order <- c("TS559", mutants)

# --------------------------- 2. MODEL FUNCTIONS -------------------------------
f_single <- function(t, A, k, C) A * exp(-k * t) + C
f_bi     <- function(t, A1, k1, A2, k2, C) A1 * exp(-k1 * t) + A2 * exp(-k2 * t) + C

.safe_uniroot <- function(fun, lower, upper) {
  out <- try(uniroot(fun, interval = c(lower, upper))$root, silent = TRUE)
  if (inherits(out, "try-error")) return(upper + 1) 
  as.numeric(out)
}

# --------------------------- 3. FITTING ENGINE --------------------------------
fit_logic <- function(d, is_replicate = TRUE) {
  val_col <- if(is_replicate) "Intensity" else "mean_int"
  d <- arrange(d, Sample)
  y0 <- d[[val_col]][1]; yend <- d[[val_col]][nrow(d)]
  A0 <- max(y0 - yend, 1); C0 <- max(min(yend, y0), 0); k0 <- 0.002
  
  m1 <- try(nlsLM(as.formula(paste(val_col, "~ f_single(Sample, A, k, C)")), 
                  data = d, start = list(A = A0, k = k0, C = C0)), silent = TRUE)
  m2 <- try(nlsLM(as.formula(paste(val_col, "~ f_bi(Sample, A1, k1, A2, k2, C)")), 
                  data = d, start = list(A1 = A0*0.5, k1 = k0*2, A2 = A0*0.5, k2 = k0/5, C = C0)), silent = TRUE)
  
  get_aic <- function(f) if (inherits(f, "nls")) AIC(f) else Inf
  fit <- if (get_aic(m2) + 2 < get_aic(m1)) m2 else m1
  best <- if (identical(fit, m2)) "bi" else "single"
  
  if(!inherits(fit, "nls")) return(list(x50=NA, preds=tibble()))
  
  par_hat <- coef(fit)
  f_root <- function(x, par) {
    if (best == "bi") f_bi(x, par["A1"], par["k1"], par["A2"], par["k2"], par["C"]) - 50
    else f_single(x, par["A"], par["k"], par["C"]) - 50
  }
  
  x50 <- .safe_uniroot(function(x) f_root(x, par_hat), 0, 1000)
  tgrid <- seq(0, 1000, length.out = 200)
  preds <- tibble(Sample = tgrid, 
                  y = if(best=="bi") f_bi(tgrid, par_hat["A1"], par_hat["k1"], par_hat["A2"], par_hat["k2"], par_hat["C"])
                  else f_single(tgrid, par_hat["A"], par_hat["k"], par_hat["C"]))
  
  list(x50 = x50, preds = preds, model = best, fit = fit)
}

# ------------------------- 4. STATS & LABELS ----------------------------------

rep_results <- df %>%
  group_by(Strain, Rep) %>%
  group_modify(~ tibble(x50 = fit_logic(.x, is_replicate = TRUE)$x50)) %>%
  ungroup()

strain_fits <- df_ss %>%
  group_by(Strain) %>%
  group_map(~ {
    res <- fit_logic(.x, is_replicate = FALSE)
    tibble(Strain = .y$Strain, x50_strain = res$x50, preds = list(res$preds))
  }) %>% bind_rows()

results <- rep_results %>%
  group_by(Strain) %>%
  summarise(SE = sd(x50, na.rm=TRUE) / sqrt(sum(!is.na(x50))), .groups = "drop") %>%
  left_join(strain_fits, by = "Strain")

x50_ts <- results$x50_strain[results$Strain == "TS559"]
SE_ts  <- results$SE[results$Strain == "TS559"]

results <- results %>%
  mutate(
    z = (x50_strain - x50_ts) / sqrt(SE^2 + SE_ts^2),
    pval = 2 * pnorm(-abs(z)),
    stars = case_when(
      Strain == "TS559" ~ "",
      pval < 0.001 ~ "***",
      pval < 0.01  ~ "**",
      pval < 0.05  ~ "*",
      TRUE         ~ "ns"
    ),
    x50_display = if_else(x50_strain > 1000, "> 1000", as.character(round(x50_strain, 0))),
    label_html = paste0(
      "<b>", Strain, "</b>: ", "x50 = ", x50_display, " min",
      if_else(Strain == "TS559", "", paste0("<br>", stars))
    )
  )

# ------------------------- 5. FACET MAPPING -----------------------------------

preds_facets <- bind_rows(
  results %>% dplyr::select(Strain, preds) %>% unnest(preds) %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  results %>% dplyr::select(Strain, preds) %>% unnest(preds) %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  results %>% dplyr::select(Strain, preds) %>% unnest(preds) %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>% mutate(Facet = factor(Facet, levels = facet_order))

df_facets <- bind_rows(
  df_ss %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  df_ss %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  df_ss %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>% mutate(Facet = factor(Facet, levels = facet_order))

x50_facets <- bind_rows(
  results %>% dplyr::select(Strain, x50 = x50_strain) %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559"),
  results %>% dplyr::select(Strain, x50 = x50_strain) %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain)),
  results %>% dplyr::select(Strain, x50 = x50_strain) %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants)
) %>% filter(x50 <= 1000) %>% mutate(Facet = factor(Facet, levels = facet_order))

facet_annote <- bind_rows(
  results %>% filter(Strain == "TS559") %>% mutate(Facet = "TS559", y_pos = 122),
  results %>% filter(Strain != "TS559") %>% mutate(Facet = as.character(Strain), y_pos = 90),
  results %>% filter(Strain == "TS559") %>% tidyr::crossing(Facet = mutants) %>% mutate(y_pos = 122)
) %>% mutate(Facet = factor(Facet, levels = facet_order))

# --------------------------- 6. PLOTTING --------------------------------------



kinetics_plot <- ggplot() +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_line(data = preds_facets, aes(x = Sample, y = y, color = Strain, group = Strain), linewidth = 1.3) +
  geom_point(data = df_facets, aes(x = Sample, y = mean_int, color = Strain, shape = Strain), size = 3) +
  geom_vline(data = x50_facets, aes(xintercept = x50, color = Strain), linetype = "dotted", linewidth = 0.8, alpha = 0.7, show.legend = FALSE) +
  
  geom_richtext(data = facet_annote, aes(x = 950, y = y_pos, label = label_html, color = Strain),
                hjust = 1, vjust = 1, fill = NA, label.color = NA, size = 6, fontface = "bold", show.legend = FALSE) +
  
  scale_color_manual(values = strain_colors) +
  scale_shape_manual(values = c(16, 17, 15, 18, 8, 3, 4, 11)) + 
  scale_x_continuous(breaks = seq(0, 1000, 200), expand = c(0.02, 0)) +
  scale_y_continuous(breaks = seq(0, 120, 20), limits = c(0, 125), expand = c(0, 2)) +
  labs(title = "CPD Repair Kinetics", 
       y = expression(bold("Blot Intensity (% of t"[0]*")")), 
       x = "Repair Time (minutes)") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b=15)),
        axis.title = element_text(face = "bold", size = 18),
        axis.text = element_text(size = 14, face = "bold", color = "black"),
        legend.text = element_text(face = "bold", size = 14),
        legend.position = "bottom",
        strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold", size = 18),
        panel.grid.minor = element_blank()) +
  facet_wrap(~ Facet, ncol = 2, labeller = as_labeller(setNames(facet_order, facet_order)))

print(kinetics_plot)

# --------------------------- 7. SAVE ------------------------------------------
ggsave(out_pdf, plot = kinetics_plot, width = 12, height = 15, units = "in", device = cairo_pdf)

# --------------------------- 8. EXPORT CSV DATA -------------------------------

csv_output <- results %>%
  mutate(
    # Use the strain-level x50 as the LD50 value
    LD50 = round(x50_strain, 2),
    # SEM is the SE we calculated from replicates
    SEM = round(SE, 2),
    # Round p-value for readability, but keep scientific for small numbers
    `p-value` = format.pval(pval, digits = 3)
  ) %>%
  dplyr::select(Strain, LD50, SEM, `p-value`, stars)

# Define the output path
out_csv <- "slot_blot_repair/03_output/Repair_Kinetics_Stats_Summary.csv"

# Save the file
write.csv(csv_output, out_csv, row.names = FALSE)

# Display a preview in the console
print("--- Summary of Kinetics Statistics ---")
print(csv_output)

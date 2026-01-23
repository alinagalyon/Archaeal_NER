# ==============================================================================
# Script Name: UV Sensitivity Curve Fitting & LD50 Analysis
# Project: UV Sensitivity Publication (NER Strains)
# Description: Fits exponential decay models (single vs. bi-exponential) to UV 
#              survival data, calculates LD50 via root-finding, and generates 
#              publication-quality facets with HTML-rendered text annotations.
# ==============================================================================

# 0. PACKAGE MANAGEMENT --------------------------------------------------------

# List of required packages
required_packages <- c("ggplot2", "dplyr", "tidyr", "minpack.lm", 
                       "ggtext", "purrr", "gt", "webshot2")

# Check for missing packages and install them
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

# Load libraries
library(ggplot2)
library(dplyr)
library(tidyr)
library(minpack.lm) # For Levenberg-Marquardt non-linear least squares
library(ggtext)     # For rendering HTML/Markdown in plot labels
library(purrr)
library(gt)         # For publication-ready tables
library(webshot2)   # To save gt tables as images

# 1. DATA INITIALIZATION -------------------------------------------------------

# Load and clean data
df <- read.csv("UV_sensitivity/∆NER/01_input/250923_compiled_uvsurvival_NER.csv") %>%
  na.omit()

# Define global strain order and facet arrangement
strain_order <- c("TS559", "aXPB", "aXPD", "aXPF", "HAN", "Eta", "aRNase_J", "PolB")

# Calculate summary statistics for means-based fitting
df_ss <- df %>% 
  mutate(Strain = factor(Strain, levels = strain_order)) %>%
  group_by(UV, Strain) %>% 
  summarise(mean_surv = mean(Avg_surv * 100),
            sd_surv   = sd(Avg_surv * 100),
            n_surv    = n(),
            se_surv   = sd_surv/sqrt(n_surv),
            .groups   = 'drop')

# Identify mutant strains and set facet display order
mutants     <- df_ss %>% filter(Strain != "TS559") %>% distinct(Strain) %>% pull(Strain) %>% as.character()
facet_order <- c("TS559", mutants)

# 2. MODELING FUNCTIONS --------------------------------------------------------

# Define Single Exponential Decay
f_single <- function(d, A, k, C) A * exp(-k * d) + C

# Define Bi-Exponential Decay (for strains with heterogeneous sensitivity)
f_bi     <- function(d, A1, k1, A2, k2, C) A1 * exp(-k1 * d) + A2 * exp(-k2 * d) + C

# Master Fitting Function: Chooses best model based on AIC
fit_one <- function(dat){
  dat  <- arrange(dat, UV)
  y0   <- dat$mean_surv[1]
  yend <- dat$mean_surv[nrow(dat)]
  A0   <- max(y0 - yend, 1)
  C0   <- max(min(yend, y0, 100), 0)
  k0   <- 0.02
  
  # Attempt Single Exponential Fit
  m1 <- try(nlsLM(mean_surv ~ f_single(UV, A, k, C),
                  data=dat, start=list(A=A0, k=k0, C=C0),
                  control=nls.lm.control(maxiter=500)), silent=TRUE)
  
  # Attempt Bi-Exponential Fit
  m2 <- try(nlsLM(mean_surv ~ f_bi(UV, A1, k1, A2, k2, C),
                  data=dat, start=list(A1=A0*0.6, k1=k0*2, A2=A0*0.4, k2=k0/3, C=C0),
                  control=nls.lm.control(maxiter=500)), silent=TRUE)
  
  # Model Selection Logic (AIC)
  get_aic <- function(f) if(inherits(f, "nls")) AIC(f) else Inf
  
  # Apply parsimony rule: Only use bi-exp if AIC is at least 2 points better
  if (get_aic(m2) + 2 < get_aic(m1)) {
    fit  <- m2
    best <- "bi"
  } else {
    fit  <- m1
    best <- "single"
  }
  
  # Capture the AIC of the winning model
  winning_aic <- get_aic(fit)
  
  # Generate Prediction Grid for smooth lines
  dmax  <- max(dat$UV, na.rm=TRUE)
  dgrid <- seq(0, max(dmax, 90) * 1.2, length.out=400)
  
  p <- coef(fit)
  preds <- if (best == "bi") {
    tibble(UV=dgrid, y=f_bi(dgrid, p["A1"], p["k1"], p["A2"], p["k2"], p["C"]))
  } else {
    tibble(UV=dgrid, y=f_single(dgrid, p["A"], p["k"], p["C"]))
  }
  
  # Solve for LD50: The dose (UV) where survival (y) = 50%
  f_root <- function(x){
    if (best == "bi") { f_bi(x, p["A1"], p["k1"], p["A2"], p["k2"], p["C"]) - 50 }
    else              { f_single(x, p["A"], p["k"], p["C"]) - 50 }
  }
  
  LD50_val <- try(uniroot(f_root, interval=c(0, max(dmax, 90) * 5))$root, silent=TRUE)
  LD50_val <- if (inherits(LD50_val, "try-error")) NA_real_ else as.numeric(LD50_val)
  
  # Return everything as a list
  list(preds = preds, LD50 = LD50_val, aic = winning_aic, model_type = best)
}

# Run modeling across all strains and store results in a tidy table
fits_tbl <- df_ss %>%
  group_by(Strain) %>%
  group_map(~{
    res <- fit_one(.x)
    tibble(
      Strain = .y$Strain, 
      LD50 = res$LD50, 
      AIC = res$aic,             # Captured for publication
      ModelUsed = res$model_type, # Captured for publication
      preds = list(res$preds)
    )
  }) %>% bind_rows()

# Unnest predictions for plotting
preds_all <- fits_tbl %>% unnest(preds)

# QUICK CHECK: Print summary of models used
print(fits_tbl %>% select(Strain, LD50, AIC, ModelUsed))
# 3. FACET DATA CONSTRUCTION ---------------------------------------------------

# Duplicate TS559 data into every mutant facet for direct comparison
preds_facets <- bind_rows(
  preds_all %>% filter(Strain=="TS559") %>% mutate(Facet="TS559"),
  preds_all %>% filter(Strain!= "TS559") %>% mutate(Facet = as.character(Strain)),
  preds_all %>% filter(Strain=="TS559") %>% tidyr::crossing(Facet = mutants)
) %>% mutate(Facet = factor(Facet, levels = facet_order),
             Strain = factor(Strain, levels = strain_order))

means_facets <- bind_rows(
  df_ss %>% filter(Strain=="TS559") %>% mutate(Facet="TS559"),
  df_ss %>% filter(Strain!= "TS559") %>% mutate(Facet = as.character(Strain)),
  df_ss %>% filter(Strain=="TS559") %>% tidyr::crossing(Facet = mutants)
) %>% mutate(Facet = factor(Facet, levels = facet_order),
             Strain = factor(Strain, levels = strain_order))

LD50_facets <- bind_rows(
  fits_tbl %>% filter(Strain=="TS559") %>% mutate(Facet="TS559"),
  fits_tbl %>% filter(Strain!= "TS559") %>% mutate(Facet = as.character(Strain)),
  fits_tbl %>% filter(Strain=="TS559") %>% tidyr::crossing(Facet = mutants)
) %>% mutate(Facet = factor(Facet, levels = facet_order),
             Strain = factor(Strain, levels = strain_order))

# 4. AESTHETICS & PLOT LABELS --------------------------------------------------

# Color and Shape Mappings
pal <- c("TS559"="black", "aXPB"="darkturquoise", "aXPD"="palegreen4", "aXPF"="gold2", 
         "HAN"="steelblue3", "Eta"="plum", "aRNase_J"="coral1", "PolB"="lightsalmon")

shape_map <- c("TS559"=16, "aXPB"=17, "aXPD"=15, "aXPF"=3, "HAN"=18, "Eta"=4, "aRNase_J"=6, "PolB"=8)

legend_labels <- c("TS559"="TS559", "aXPB"="\u2206aXPB", "aXPD"="\u2206aXPD", "aXPF"="\u2206aXPF", 
                   "HAN"="\u2206HAN", "Eta"="\u2206Eta", "aRNase_J"="\u2206aRNase J", "PolB"="\u2206PolB")

facet_labels <- setNames(c("TS559", paste0("TS559 vs \u2206", mutants)), facet_order)

# Build HTML Annotations for LD50
LD50_map <- fits_tbl %>% mutate(Strain=as.character(Strain)) %>% select(Strain, LD50) %>% deframe()

fmt_html <- function(strain_key, LD50_val){
  nm <- legend_labels[strain_key]
  if (is.na(LD50_val)) return(paste0("<b>", nm, " LD<sub>50</sub>: N/A</b>"))
  paste0("<b>", nm, " LD<sub>50</sub> \u2248 ", sprintf('%.1f', LD50_val), " J/m<sup>2</sup></b>")
}

labels_facets <- bind_rows(
  tibble(Facet = facet_order, label_html = fmt_html("TS559", LD50_map["TS559"]), y_pos = 90),
  tibble(Facet = facet_order[-1], label_html = map_chr(facet_order[-1], ~fmt_html(.x, LD50_map[.x])), y_pos = 80)
) %>% mutate(Facet = factor(Facet, levels = facet_order))

# 5. FINAL PUBLICATION-READY FITTED PLOT ---------------------------------------

uv_sens_fitted <- ggplot() +
  # 1. Modeled survival curves (Thicker lines for clarity)
  geom_line(data = preds_facets, 
            aes(x = UV, y = y, color = Strain, group = Strain), 
            linewidth = 1.4) +
  
  # 2. Actual mean data points (Matching the bold style)
  geom_point(data = means_facets, 
             aes(x = UV, y = mean_surv, color = Strain, shape = Strain), 
             size = 3.5, stroke = 1.2) +
  
  # 3. LD50 reference lines (Horizontal 50% line and vertical dose lines)
  geom_hline(yintercept = 50, linetype = "dashed", alpha = 0.5) +
  geom_vline(data = LD50_facets %>% filter(!is.na(LD50)), 
             aes(xintercept = LD50, color = Strain), 
             linetype = "dashed", linewidth = 0.8, show.legend = FALSE) +
  
  # 4. Text annotations for LD50 values (rendered via ggtext)
  geom_richtext(data = labels_facets, 
                aes(x = 100, y = y_pos, label = label_html),
                hjust = 1, size = 4, fill = NA, label.color = NA, 
                inherit.aes = FALSE, fontface = "bold") +
  
  # 5. Color and Shape Scales (Using your specific palette)
  scale_color_manual(values = pal, breaks = strain_order, labels = legend_labels) +
  scale_shape_manual(values = shape_map, breaks = strain_order, labels = legend_labels) +
  
  # 6. Axis Scales (Using the 0-90, 10-step formatting)
  scale_x_continuous(expand = c(0, 0), limits = c(0, 110), breaks = seq(0, 90, 10)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 105), breaks = seq(0, 100, 20)) +
  
  # 7. Labels and Titles
  labs(title = "UV Sensitivity: TS559 vs putative \u2206NER strains",
       y = "% Survival",
       x = expression(bold("UV Dose (J/m"^2*")"))) +
  
  # 8. Unified Formatting Theme
  theme_minimal(base_size = 16) +
  theme(
    legend.position = "none",
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 18),
    axis.title    = element_text(face = "bold"),
    axis.text     = element_text(face = "bold", color = "black"),
    strip.text    = element_text(face = "bold", size = 16),
    panel.border  = element_rect(colour = "black", fill = NA, linewidth = 1.2),
    panel.grid.minor = element_blank() # Cleans up the background
  ) +
  
  # 9. Faceting
  facet_wrap(~ Facet, ncol = 2, labeller = labeller(Facet = facet_labels))

# Display the plot
print(uv_sens_fitted)

ggsave("UV_sensitivity/∆NER/03_output/UV_FittedSurvival_Plot.pdf", 
        plot = uv_sens_fitted, 
        device = cairo_pdf, 
        width = 16, 
        height = 14)

##### Final AIC and LD50 table #####


# 1. Prepare the data for the table
table_data <- fits_tbl %>%
  # Remove the nested list column so we can display the data
  select(-preds) %>%
  # Make the names look like they will in the paper
  mutate(
    Strain = case_match(
      Strain,
      "TS559" ~ "TS559 (WT)",
      "aXPB"  ~ "ΔaXPB",
      "aXPD"  ~ "ΔaXPD",
      "aXPF"  ~ "ΔaXPF",
      "HAN"   ~ "ΔHAN",
      "Eta"   ~ "ΔEta",
      "aRNase_J" ~ "ΔaRNase J",
      "PolB"  ~ "ΔPolB",
      .default = as.character(Strain)
    ),
    # Capitalize model types for professional look
    ModelUsed = ifelse(ModelUsed == "bi", "Bi-exponential", "Single Exponential")
  ) %>%
  # Round numbers to publication standards (1 decimal for LD50/AIC)
  mutate(
    LD50 = round(LD50, 1),
    AIC  = round(AIC, 1)
  )

# 2. Create a professional table object
pub_table <- table_data %>%
  gt() %>%
  tab_header(
    title = "Table 1. UV Sensitivity and Model Selection Parameters",
    subtitle = "Calculated LD50 values and AIC-based model fitting results"
  ) %>%
  cols_label(
    Strain = "Tko Strain",
    LD50 = html("LD<sub>50</sub> (J/m<sup>2</sup>)"),
    AIC = "AIC Score",
    ModelUsed = "Selected Fitting Model"
  ) %>%
  tab_source_note(
    source_note = "Model selection performed via AIC; Bi-exponential selected if ΔAIC > 2."
  ) %>%
  tab_style(
    style = cell_text(weight = "bold"),
    locations = cells_column_labels()
  )

# 3. View the table in the RStudio Viewer
print(pub_table)

# 4. EXPORT OPTIONS ------------------------------------------------------------

# Export to CSV (Standard Supplemental Data)
write.csv(table_data, "UV_sensitivity/∆NER/03_output/UV_Sensitivity_Results_Table.csv", row.names = FALSE)

# Export to PNG for quick insertion into slides

gtsave(pub_table, "UV_sensitivity/∆NER/03_output/Table_1_UV_Sensitivity.png")

# ==============================================================================
# Script Name: Figure 2 Summary table of putative Tko NER strains
# Project: UV Sensitivity Publication
# Date: 2026-02-26
# Description: This script summarizes the LD50 values, the time to repair 50% of
# CPDs after UV irradiation, the cell count/survival when plated on 5 mM 5-FOA,
# and the cell count/survival when plated on 3 mM lovastatin.
# ==============================================================================

library(dplyr)
library(readr)
library(gt)
library(stringr)
library(scales)
library(tidyr)

# 1. HELPER FUNCTIONS ----------------------------------------------------------

fmt_val_sem_stars <- function(val, sem, stars, digits = 1, star_size = "80%") {
  if (is.na(val) || is.null(val)) return("---")
  
  sig <- if (is.na(stars) || stars == "" || stars == "ns") {
    ""
  } else {
    paste0(
      " <span style='font-size:", star_size, "; vertical-align: baseline;'>",
      stars,
      "</span>"
    )
  }
  
  val_txt <- formatC(val, format = "f", digits = digits)
  sem_txt <- formatC(sem, format = "f", digits = digits)
  
  paste0(
    "<div style='display:grid;",
    "grid-template-columns:1fr auto 1fr;",
    "align-items:baseline;",
    "width:100%;",
    "white-space:nowrap;",
    "font-variant-numeric: tabular-nums;'>",
    "<span style='justify-self:end; text-align:right;'>", val_txt, "</span>",
    "<span style='justify-self:center; padding:0 0.15em;'>±</span>",
    "<span style='justify-self:start; text-align:left;'>", sem_txt, sig, "</span>",
    "</div>"
  )
}

# PREPARE COLOR PALETTES -------------------------------------------------------
blue_10  <- colorRampPalette(c("#ffffff", brewer_pal(palette = "Blues")(9)))(10)
green_10 <- colorRampPalette(c("#ffffff", brewer_pal(palette = "Greens")(9)))(10)

# 2. DATA LOADING --------------------------------------------------------------
uv_data <- read_csv(
  "UV_sensitivity/∆NER/03_output/UV_Sensitivity_LD50_Stats.csv",
  show_col_types = FALSE
) %>%
  dplyr::select(Strain, uv_val = LD50, uv_sem = SEM, uv_sig = Significance)

repair_data <- read_csv(
  "slot_blot_repair/03_output/Repair_Kinetics_Stats_Summary.csv",
  show_col_types = FALSE
) %>%
  dplyr::select(Strain, rep_val = x50, rep_sem = SEM, rep_sig = stars)

foa_data <- read_csv(
  "plated_mutagenesis/03_output/5foa_survival_stats.csv",
  show_col_types = FALSE
) %>%
  dplyr::select(Strain, foa_val = Avg_Survival, foa_sem = SEM, foa_sig = Significance)

lova_data <- read_csv(
  "plated_mutagenesis/03_output/lova_survival_stats.csv",
  show_col_types = FALSE
) %>%
  dplyr::select(Strain, lova_val = Avg_Survival, lova_sem = SEM, lova_sig = Significance)

clean_strains <- function(df) {
  df %>%
    mutate(Strain = str_replace_all(Strain, "_", " "))
}

# 3. ASSEMBLE TABLE DATA -------------------------------------------------------
strain_meta <- tibble::tribble(
  ~Strain_key,   ~Tko_strain,   ~Group,
  "TS559",       "TS559",       "Baseline",
  "∆aXPB",       "ΔaXPB",       "Mutants",
  "∆aXPD",       "ΔaXPD",       "Mutants",
  "∆aXPF",       "ΔaXPF",       "Mutants",
  "∆HAN",        "ΔHAN",        "Mutants",
  "∆Eta",        "ΔEta",        "Mutants",
  "∆aRNase J",   "ΔaRNase J",   "Mutants",
  "∆PolB",       "ΔPolB",       "Mutants",
  "∆AP lyase",   "ΔAP lyase",   "Mutants"
)

table_df <- strain_meta %>%
  left_join(clean_strains(uv_data),     by = c("Strain_key" = "Strain")) %>%
  left_join(clean_strains(repair_data), by = c("Strain_key" = "Strain")) %>%
  left_join(clean_strains(foa_data),    by = c("Strain_key" = "Strain")) %>%
  left_join(clean_strains(lova_data),   by = c("Strain_key" = "Strain")) %>%
  mutate(
    txt_uv   = mapply(fmt_val_sem_stars, uv_val,   uv_sem,   uv_sig,
                      MoreArgs = list(digits = 1)),
    txt_rep  = mapply(fmt_val_sem_stars, rep_val,  rep_sem,  rep_sig,
                      MoreArgs = list(digits = 0)),
    txt_foa  = mapply(fmt_val_sem_stars, foa_val,  foa_sem,  foa_sig,
                      MoreArgs = list(digits = 0)),
    txt_lova = mapply(fmt_val_sem_stars, lova_val, lova_sem, lova_sig,
                      MoreArgs = list(digits = 0))
  ) %>%
  dplyr::select(
    Group,
    Tko_strain,
    uv_val, txt_uv,
    rep_val, txt_rep,
    foa_val, txt_foa,
    lova_val, txt_lova
  )

names(table_df)

# 4. GENERATE BINNED HEATMAP TABLE ---------------------------------------------
legend_bins_html <- function(colors, label_left = "Low", label_right = "High", title = "") {
  swatches <- paste0(
    '<span style="display:inline-block;width:16px;height:12px;margin:0 0.5px;',
    'border:1px solid #cfcfcf;background-color:', colors, ';"></span>',
    collapse = ""
  )
  
  paste0(
    '<div style="margin-bottom:6px; display: flex; align-items: center;">',
    '<span style="font-weight:bold; font-size:12px; width: 210px; display: inline-block;">', title, '</span>',
    '<span style="font-size:11px; width: 80px; text-align: right; margin-right: 8px;">', label_left, '</span>',
    '<span style="display:flex; align-items:center;">', swatches, '</span>',
    '<span style="font-size:11px; margin-left:8px;">', label_right, '</span>',
    '</div>'
  )
}

legend_uv_html <- legend_bins_html(
  green_10,
  "Higher LD<sub>50</sub>",
  "Lower LD<sub>50</sub>",
  "UVC LD<sub>50</sub>:"
)
legend_high_html <- legend_bins_html(blue_10, "Lower Value", "Higher Value", "Repair/Survival/Mutagenesis:")

footer_notes_html <- paste0(
  "<div style='margin-top:10px; padding-top:8px; border-top: 1px solid #eee; font-size:11px; color:#444; line-height:1.4;'>",
  "<b>Notes:</b> Bins represent 10% increments of the total data range for each column. ",
  "Values are Mean \u00B1 SEM. ",
  "5-FOA and lovastatin columns represent the number of surviving colonies per ",
  "10<sup>7</sup> CFUs (5-FOA) or 10<sup>6</sup> CFUs (lovastatin). <br>",
  "<b>Significance:</b> Comparisons vs TS559 using Dunnett's test: ",
  "* <i>p</i> < 0.05, ** < 0.01, *** < 0.001, **** < 0.0001, <i>ns</i> = non-significant.",
  "</div>"
)

summary_heatmap <- table_df %>%
  gt(groupname_col = "Group") %>%
  
  # render HTML (smaller stars + tabular nums)
  fmt_markdown(columns = c(txt_uv, txt_rep, txt_foa, txt_lova)) %>%
  
  tab_source_note(
    source_note = html(paste0(
      "<div style='border: 1px solid #ddd; padding: 10px; background-color: #fcfcfc;'>",
      legend_uv_html,
      legend_high_html,
      footer_notes_html,
      "</div>"
    ))
  ) %>%
  cols_hide(columns = c(uv_val, rep_val, foa_val, lova_val)) %>%
  
  # Bold the strain column + group headers
  tab_style(
    style = cell_text(weight = "bold"),
    locations = list(
      cells_body(columns = `Tko_strain`),
      cells_row_groups()
    )
  ) %>%

  
  # Your baseline manual fill (kept)
  tab_style(
    style = cell_fill(color = rev(blue_10)[1]), 
    locations = cells_body(columns = txt_uv, rows = `Tko_strain` == "TS559")
  ) %>%
  tab_style(
    style = cell_fill(color = blue_10[1]), 
    locations = cells_body(columns = c(txt_rep, txt_foa, txt_lova), rows = `Tko_strain` == "TS559")
  ) %>%
  
  # Heatmap Coloring (kept)
  data_color(
    columns = uv_val, target_columns = txt_uv,
    fn = col_bin(palette = rev(green_10), bins = 10, domain = range(table_df$uv_val, na.rm = TRUE)),
    na_color = "white"
  ) %>%
  data_color(
    columns = rep_val, target_columns = txt_rep,
    fn = col_bin(palette = blue_10, bins = 10, domain = range(table_df$rep_val, na.rm = TRUE)),
    na_color = "white"
  ) %>%
  data_color(
    columns = foa_val, target_columns = txt_foa,
    fn = col_bin(palette = blue_10, bins = 10, domain = range(table_df$foa_val, na.rm = TRUE)),
    na_color = "white"
  ) %>%
  data_color(
    columns = lova_val, target_columns = txt_lova,
    fn = col_bin(palette = blue_10, bins = 10, domain = range(table_df$lova_val, na.rm = TRUE)),
    na_color = "white"
  ) %>%
  
  cols_align(
    align = "center",
    columns = c(txt_uv, txt_rep, txt_foa, txt_lova)
  ) %>%
  
  # TOP ALIGNMENT (kept)
  tab_style(
    style = cell_text(v_align = "top"),
    locations = cells_column_labels()
  ) %>%
  
  cols_label(
    `Tko_strain` = html("<i>T. kodakarensis</i><br>strain"),
    #`Gene ID`    = html("Gene ID"),
    txt_uv       = html("UVC<br>LD<sub>50</sub> (J/m<sup>2</sup>)"),
    txt_rep      = html("CPD repair<br>x<sub>50</sub> (min)"),
    txt_foa      = html("5-FOA<br>/10<sup>7</sup> CFUs"),
    txt_lova     = html("Lovastatin<br>/10<sup>6</sup> CFUs")
  ) %>%
  tab_style(
    style = cell_text(align = "center"),
    locations = cells_column_labels(everything())
  ) %>%
  
  cols_width(
    `Tko_strain` ~ px(130),
    #`Gene ID` ~ px(80),
    txt_uv ~ px(110),
    txt_rep ~ px(110),
    txt_foa ~ px(110),
    txt_lova ~ px(110)
  ) %>%
  
  cols_align(align = "center", columns = c(`Tko_strain`)) %>%
  
  tab_options(
    table.font.size = px(13),
    column_labels.font.weight = "bold",
    heading.title.font.size = px(16)
  )

# Display
summary_heatmap

library(webshot2)
summary_heatmap %>%
  gtsave(
    filename = "Figure_2_Summary_Table.pdf",
    path = "Figure_2_table",
    vwidth = 800,
    vheight = 500
  )


######## Printing actual ranges and bins for all strains and all assays #######
uv_range   <- range(table_df$uv_val,   na.rm = TRUE)
rep_range  <- range(table_df$rep_val,  na.rm = TRUE)
foa_range  <- range(table_df$foa_val,  na.rm = TRUE)
lova_range <- range(table_df$lova_val, na.rm = TRUE)

uv_breaks   <- seq(uv_range[1],   uv_range[2],   length.out = 11)
rep_breaks  <- seq(rep_range[1],  rep_range[2],  length.out = 11)
foa_breaks  <- seq(foa_range[1],  foa_range[2],  length.out = 11)
lova_breaks <- seq(lova_range[1], lova_range[2], length.out = 11)

bin_table <- table_df %>%
  mutate(
    uv_bin   = cut(uv_val,   breaks = uv_breaks,   include.lowest = TRUE),
    rep_bin  = cut(rep_val,  breaks = rep_breaks,  include.lowest = TRUE),
    foa_bin  = cut(foa_val,  breaks = foa_breaks,  include.lowest = TRUE),
    lova_bin = cut(lova_val, breaks = lova_breaks, include.lowest = TRUE)
  ) %>%
  select(
    Strain = `Tko_strain`,
    uv_val, uv_bin,
    rep_val, rep_bin,
    foa_val, foa_bin,
    lova_val, lova_bin
  )

print(bin_table, n = Inf)
View(bin_table)

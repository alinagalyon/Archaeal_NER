###### Non-weighted logo plot ##########
############################################################
# T. kodakarensis CPD XR-seq
# Replicate 2
# Excision-product length distribution + sequence logo
#
# Uses processed:
#   1. UMI-deduplicated insert-only read-length distribution
#   2. Nucleotide frequency by product length and position
#
# Sequence logo:
#   deviation = (observed frequency / 0.25) - 1
#
# Therefore:
#    0 = expected nucleotide frequency (25%)
#   +1 = 50% observed frequency
#   +2 = 75% observed frequency
#   -0.5 = 12.5% observed frequency
############################################################


############################################################
# 1. Libraries
############################################################

library(tidyverse)
library(ggplot2)
library(ggseqlogo)
library(patchwork)


############################################################
# 2. Input files
############################################################

input_dir <- "xr-seq/R_analysis/01_input/rep_2"

# CHANGE THESE TWO FILENAMES to the actual filenames
# that you saved from Cansu.

length_file <- file.path(
  input_dir,
  "DDD1o30_R1_001_read_length_distribution.txt"
)

nucleotide_file <- file.path(
  input_dir,
  "DDD1o30_R1_001_monomer_R_df.txt"
)


############################################################
# 3. Output settings
############################################################

output_dir <- "xr-seq/R_analysis/03_output"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Plot positions/product lengths 1–50
max_plot_position <- 50


############################################################
# 4. Read processed read-length distribution
############################################################

# Expected format:
#
# product_length    count
#
# 18                79568
# 19                121367
# 20                81676
# ...

length_data <- read.delim(
  length_file,
  header = FALSE,
  col.names = c(
    "product_length",
    "count"
  )
)

length_data <- length_data %>%
  mutate(
    product_length = as.integer(product_length),
    count = as.numeric(count)
  ) %>%
  arrange(product_length)


############################################################
# 5. Inspect read-length data
############################################################

print(
  head(length_data, 20)
)

cat(
  "\nTotal processed reads:",
  format(
    sum(length_data$count),
    big.mark = ","
  ),
  "\n"
)


############################################################
# 6. Calculate read-length frequency
#


# Only reads >10 nt are included in the denominator.
############################################################

############################################################
# 6. Calculate read-length frequency
#
# Include ALL read lengths so that read length N aligns
# exactly with nucleotide position N in the sequence logo.
############################################################

length_data_plot <- length_data %>%
  mutate(
    frequency = 100 * count / sum(count)
  )


############################################################
# 7. Read nucleotide-frequency-by-length data
############################################################

# Expected format:
#
# product_length    position    base    frequency
#
# 18                1           A       0.18858
# 18                1           T       0.03220
# 18                1           G       0.37892
# 18                1           C       0.40030
# ...

length_composition <- read.delim(
  nucleotide_file,
  header = FALSE,
  col.names = c(
    "product_length",
    "position",
    "base",
    "frequency"
  )
)

length_composition <- length_composition %>%
  mutate(
    product_length = as.integer(product_length),
    position = as.integer(position),
    base = as.character(base),
    frequency = as.numeric(frequency)
  )


############################################################
# 8. Check nucleotide frequencies
#
# For every product length + position, frequencies
# should sum to approximately 1.
############################################################

frequency_check <- length_composition %>%
  group_by(
    product_length,
    position
  ) %>%
  summarise(
    total = sum(frequency),
    .groups = "drop"
  )

print(
  summary(frequency_check$total)
)
############################################################
# 9. Select representative read lengths
#
# Cansu's nucleotide-frequency TXT contains nucleotide
# frequencies calculated independently for each read length.
#
# We therefore DO NOT pool frequencies across read lengths.
#
# Here we show:
#   26 nt = major excision-product population
#   50 nt = representative long excision product
############################################################

selected_lengths <- c(26, 50)


############################################################
# 10. Check that both lengths are present
############################################################

available_lengths <- sort(
  unique(length_composition$product_length)
)

print(
  available_lengths
)

missing_selected_lengths <- selected_lengths[
  !selected_lengths %in% available_lengths
]

if (length(missing_selected_lengths) > 0) {
  
  stop(
    paste(
      "Missing nucleotide-composition data for:",
      paste(
        missing_selected_lengths,
        collapse = ", "
      ),
      "nt"
    )
  )
}


############################################################
# 11. Extract 26-mer and 50-mer nucleotide frequencies
############################################################

composition_26 <- length_composition %>%
  
  filter(
    product_length == 26
  ) %>%
  
  arrange(
    position,
    base
  )


composition_50 <- length_composition %>%
  
  filter(
    product_length == 50
  ) %>%
  
  arrange(
    position,
    base
  )


############################################################
# 12. Inspect positions 7 and 8
############################################################

cat(
  "\n26-mer nucleotide frequencies at positions 7 and 8:\n"
)

print(
  composition_26 %>%
    filter(
      position %in% c(7, 8)
    ) %>%
    arrange(
      position,
      base
    )
)


cat(
  "\n50-mer nucleotide frequencies at positions 7 and 8:\n"
)

print(
  composition_50 %>%
    filter(
      position %in% c(7, 8)
    ) %>%
    arrange(
      position,
      base
    )
)


############################################################
# 13. Calculate observed / expected enrichment separately
#
# Expected nucleotide frequency = 0.25
#
# deviation = observed / expected - 1
#
# 25%   ->  0
# 50%   -> +1
# 75%   -> +2
# 12.5% -> -0.5
############################################################

composition_26 <- composition_26 %>%
  
  mutate(
    obs_expected = frequency / 0.25,
    deviation = obs_expected - 1
  )


composition_50 <- composition_50 %>%
  
  mutate(
    obs_expected = frequency / 0.25,
    deviation = obs_expected - 1
  )


############################################################
# 14. Function to make logo matrix for ONE read length
############################################################

make_logo_matrix <- function(
    composition_df,
    read_length
) {
  
  logo_df <- composition_df %>%
    
    filter(
      position >= 1,
      position <= read_length
    ) %>%
    
    dplyr::select(
      base,
      position,
      deviation
    ) %>%
    
    pivot_wider(
      names_from = position,
      values_from = deviation,
      values_fill = 0
    ) %>%
    
    mutate(
      base = factor(
        base,
        levels = c(
          "A",
          "C",
          "G",
          "T"
        )
      )
    ) %>%
    
    arrange(
      base
    )
  
  
  logo_mat <- as.matrix(
    logo_df[, -1]
  )
  
  
  rownames(
    logo_mat
  ) <- as.character(
    logo_df$base
  )
  
  
  return(
    logo_mat
  )
}


############################################################
# 15. Build independent matrices
############################################################

logo_mat_26 <- make_logo_matrix(
  composition_26,
  26
)


logo_mat_50 <- make_logo_matrix(
  composition_50,
  50
)


############################################################
# 16. Nucleotide colors
############################################################

logo_colors <- make_col_scheme(
  
  chars = c(
    "A",
    "C",
    "G",
    "T"
  ),
  
  groups = c(
    "A",
    "C",
    "G",
    "T"
  ),
  
  cols = c(
    "#008B45",  # A
    "#00EEEE",  # C
    "#0000FF",  # G
    "#CD0000"   # T
  ),
  
  name = "Nucleotide"
)

############################################################
# 17. Read-length distribution
############################################################

plot_lengths <- length_data_plot %>%
  filter(
    product_length <= max_plot_position
  )


p_length <- ggplot(
  plot_lengths,
  aes(
    x = product_length,
    y = frequency
  )
) +
  
  geom_col(
    width = 0.85,
    fill = "grey29"
  ) +
  
  scale_x_continuous(
    limits = c(
      0.5,
      max_plot_position + 0.5
    ),
    breaks = seq(
      1,
      max_plot_position,
      by = 2
    ),
    expand = c(
      0,
      0
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0,
        0.05
      )
    )
  ) +
  
  labs(
    x = "Read length (nt)",
    y = "Read frequency (%)"
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  theme(
    axis.text.x = element_text(
      size = 8
    ),
    plot.margin = margin(
      t = 2,
      r = 5,
      b = 0,
      l = 5
    )
  )


p_length

############################################################
# Function to make observed/expected sequence logo
#
# All plots use the same x-axis: 1–50.
#
# reference_end controls where the grey expected-frequency
# box and dashed zero line terminate.
############################################################

make_sequence_logo <- function(
    logo_mat,
    read_length,
    title_text,
    max_x = 50,
    reference_end = 50
) {
  
  ##########################################################
  # Initial ggseqlogo
  ##########################################################
  
  p_base <- ggseqlogo(
    logo_mat,
    method = "custom",
    col_scheme = logo_colors
  )
  
  
  ##########################################################
  # Extract polygon geometry
  ##########################################################
  
  logo_build <- ggplot_build(
    p_base
  )
  
  logo_polygons <- logo_build$data[[1]]
  
  logo_polygons <- logo_polygons %>%
    mutate(
      position = round(x)
    )
  
  
  ##########################################################
  # Match polygon color to nucleotide
  ##########################################################
  
  color_to_base <- tibble(
    
    fill_upper = toupper(
      c(
        "#008B45",
        "#00EEEE",
        "#0000FF",
        "#CD0000"
      )
    ),
    
    base = c(
      "A",
      "C",
      "G",
      "T"
    )
  )
  
  
  logo_polygons <- logo_polygons %>%
    
    mutate(
      fill_upper = toupper(fill)
    ) %>%
    
    left_join(
      color_to_base,
      by = "fill_upper"
    )
  
  
  ##########################################################
  # Final plot
  ##########################################################
  
  p <- ggplot(
    logo_polygons,
    aes(
      x = x,
      y = y,
      group = group
    )
  ) +
    
    
    ########################################################
  # Grey expected-frequency region
  #
  # Stops at reference_end
  ########################################################
  
  annotate(
    "rect",
    xmin = 0.5,
    xmax = reference_end + 0.5,
    ymin = -0.05,
    ymax = 0.05,
    fill = "grey70",
    alpha = 0.25
  ) +
    
    
    ########################################################
  # Nucleotide polygons
  ########################################################
  
  geom_polygon(
    aes(
      fill = base
    ),
    color = NA
  ) +
    
    
    ########################################################
  # Nucleotide colors
  ########################################################
  
  scale_fill_manual(
    values = c(
      "A" = "#008B45",
      "C" = "#00EEEE",
      "G" = "#0000FF",
      "T" = "#CD0000"
    )
  ) +
    
    
    ########################################################
  # Dashed expected-frequency line
  #
  # Also stops at reference_end
  ########################################################
  
  annotate(
    "segment",
    x = 0.5,
    xend = reference_end + 0.5,
    y = 0,
    yend = 0,
    linetype = "dashed",
    linewidth = 0.5,
    color = "black"
  ) +
    
    
    ########################################################
  # X axis
  #
  # Always 1–50 so all panels remain aligned
  ########################################################
  
  scale_x_continuous(
    
    limits = c(
      0.5,
      max_x + 0.5
    ),
    
    breaks = seq(
      1,
      max_x,
      by = 1
    ),
    
    labels = function(x) {
      ifelse(
        x %% 2 == 1,
        x,
        ""
      )
    },
    
    expand = c(
      0,
      0
    )
  ) +
    
    
    ########################################################
  # Y axis
  #
  # Now extends to +3
  ########################################################
  
  scale_y_continuous(
    
    limits = c(
      -3.1,
      3.1
    ),
    
    breaks = c(
      -2,
      -1,
      0,
      1,
      2,
      3
    ),
    
    expand = c(
      0,
      0
    )
  ) +
    
    
    ########################################################
  # Labels
  ########################################################
  
  labs(
    title = title_text,
    x = "Position within read (nt)",
    y = "Observed / expected - 1",
    fill = "Nucleotide"
  ) +
    
    
    ########################################################
  # Theme
  ########################################################
  
  theme_classic(
    base_size = 14
  ) +
    
    theme(
      
      axis.text.x = element_text(
        size = 7
      ),
      
      legend.position = "none",
      
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0.5
      ),
      
      plot.margin = margin(
        t = 5,
        r = 5,
        b = 5,
        l = 5
      )
    )
  
  
  return(p)
}
############################################################
# 19. Generate 26-mer and 50-mer logos
############################################################

p_logo_26 <- make_sequence_logo(
  logo_mat = logo_mat_26,
  read_length = 26,
  title_text = "26-nt products"
)


p_logo_50 <- make_sequence_logo(
  logo_mat = logo_mat_50,
  read_length = 50,
  title_text = "50-nt products"
)


p_logo_26

p_logo_50

############################################################
# 20. Combine figure
############################################################

final_plot <-
  
  p_length /
  p_logo_26 /
  p_logo_50 +
  
  plot_layout(
    heights = c(
      0.75,
      1.25,
      1.25
    )
  )


final_plot

ggsave(
  filename = file.path(
    output_dir,
    "CPD_read_length_26nt_50nt_logos_rep2.pdf"
  ),
  plot = final_plot,
  device = cairo_pdf,
  width = 9,
  height = 9,
  units = "in"
)


############################################################
# 35. Composition plot: 20-32 nt
############################################################

composition_20_32 <- length_composition %>%
  filter(
    product_length >= 20,
    product_length <= 32
  ) %>%
  mutate(
    # Convert proportion (0-1) to percentage (0-100)
    frequency_percent = frequency * 100,
    
    base = factor(
      base,
      levels = c("T", "C", "A", "G")
    )
  )


p_comp_20_32 <- ggplot(
  composition_20_32,
  aes(
    x = position,
    y = frequency_percent,
    fill = base
  )
) +
  
  geom_col(
    width = 0.9
  ) +
  
  facet_grid(
    rows = vars(product_length)
  ) +
  
  scale_fill_manual(
    values = c(
      "A" = "springgreen4",
      "C" = "cyan2",
      "G" = "blue1",
      "T" = "red3"
    ),
    breaks = c("G", "A", "C", "T"),
    name = "Base"
  ) +
  
  scale_y_continuous(
    limits = c(0, 100.5),
    breaks = c(0, 50, 100),
    expand = c(0, 0)
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 50, by = 10),
    expand = c(0, 0)
  ) +
  
  labs(
    x = "Position within read (nt)",
    y = "Nucleotide frequency (%)"
  ) +
  
  theme_bw(
    base_size = 13
  ) +
  
  theme(
    panel.grid = element_blank(),
    
    strip.text.y = element_text(
      angle = 0
    ),
    
    axis.text.y = element_text(
      size = 6
    ),
    
    legend.position = "right"
  )


p_comp_20_32


ggsave(
  filename = file.path(
    output_dir,
    "Tk-CPDminus_composition_20_32_rep2.pdf"
  ),
  plot = p_comp_20_32,
  device = cairo_pdf,
  width = 8,
  height = 8,
  units = "in"
)


############################################################
# 36. Composition plot: 33-50 nt
############################################################

composition_33_50 <- length_composition %>%
  filter(
    product_length >= 33,
    product_length <= 50
  ) %>%
  mutate(
    # Convert proportion (0-1) to percentage (0-100)
    frequency_percent = frequency * 100,
    
    base = factor(
      base,
      levels = c("T", "C", "A", "G")
    )
  )


p_comp_33_50 <- ggplot(
  composition_33_50,
  aes(
    x = position,
    y = frequency_percent,
    fill = base
  )
) +
  
  geom_col(
    width = 0.9
  ) +
  
  facet_grid(
    rows = vars(product_length)
  ) +
  
  scale_fill_manual(
    values = c(
      "A" = "springgreen4",
      "C" = "cyan2",
      "G" = "blue1",
      "T" = "red3"
    ),
    breaks = c("G", "A", "C", "T"),
    name = "Base"
  ) +
  
  scale_y_continuous(
    limits = c(0, 100.5),
    breaks = c(0, 50, 100),
    expand = c(0, 0)
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 50, by = 10),
    expand = c(0, 0)
  ) +
  
  labs(
    x = "Position within read (nt)",
    y = "Nucleotide frequency (%)"
  ) +
  
  theme_bw(
    base_size = 13
  ) +
  
  theme(
    panel.grid = element_blank(),
    
    strip.text.y = element_text(
      angle = 0,
      size = 5
    ),
    
    axis.text.y = element_text(
      size = 4
    ),
    
    axis.ticks.y = element_line(
      linewidth = 0.2
    ),
    
    legend.position = "right"
  )


p_comp_33_50


ggsave(
  filename = file.path(
    output_dir,
    "Tk-CPDminus_composition_33_50_rep2.pdf"
  ),
  plot = p_comp_33_50,
  device = cairo_pdf,
  width = 8,
  height = 8,
  units = "in"
)




##########

############################################################
# Standalone/full-width 26-mer logo
############################################################

p_logo_26_full <- make_sequence_logo(
  logo_mat = logo_mat_26,
  read_length = 26,
  title_text = "26-nt products",
  max_x = 26,
  reference_end = 26
) +
  scale_x_continuous(
    limits = c(0.5, 26.5),
    breaks = 1:26,
    labels = 1:26,
    expand = c(0, 0)
  )



#######################################
# Frequency distribution products > 10nt
######################################


############################################################
# 2. Read processed read-length distribution
############################################################

# Expected input:
# product_length    count

length_data <- read.delim(
  length_file,
  header = FALSE,
  col.names = c(
    "product_length",
    "count"
  )
) %>%
  mutate(
    product_length = as.integer(product_length),
    count = as.numeric(count)
  ) %>%
  arrange(product_length)


############################################################
# 3. Keep products >10 nt and calculate frequency
############################################################

length_data_plot <- length_data %>%
  filter(
    product_length > 10,
    product_length <= max_plot_position
  ) %>%
  mutate(
    frequency = 100 * count / sum(count)
  )


############################################################
# 4. Check read counts
############################################################

cat(
  "\nTotal reads >10 nt:",
  format(
    sum(length_data_plot$count),
    big.mark = ","
  ),
  "\n"
)

print(length_data_plot)


############################################################
# 5. Plot read-length frequency distribution
############################################################

p_length <- ggplot(
  length_data_plot,
  aes(
    x = product_length,
    y = frequency
  )
) +
  geom_col(
    width = 0.85,
    fill = "grey29"
  ) +
  scale_x_continuous(
    limits = c(
      10.5,
      max_plot_position + 0.5
    ),
    breaks = seq(
      11,
      max_plot_position,
      by = 2
    ),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.05)
    )
  ) +
  labs(
    x = "Read length (nt)",
    y = "Read frequency (%)"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    axis.text.x = element_text(
      size = 8
    ),
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 5,
      l = 5
    )
  )


############################################################
# 6. Display plot
############################################################

p_length


############################################################
# 7. Save plot
############################################################

ggsave(
  filename = file.path(
    output_dir,
    "CPD_read_length_distribution_gt10nt_rep2.pdf"
  ),
  plot = p_length,
  device = cairo_pdf,
  width = 8,
  height = 4,
  units = "in"
)

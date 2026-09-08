############################################################
# XR-seq sequence logo + excision-product length distribution
#
# Two biological replicates are combined by summing counts.
# Sequence logo displays observed nucleotide frequency
# at each position within the excision product.
############################################################

library(Rsamtools)
library(Biostrings)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggseqlogo)

############################################################
# 1. Input files
############################################################

input_dir <- "xr-seq/01_input"

bam_files <- c(
  "Tk-CPDminus" = file.path(
    input_dir,
    "Tk-CPDminus_1.bam"
  ),
  "TS559 60 min" = file.path(
    input_dir,
    "TS559_CP60_2.bam"
  )
)

############################################################
# 2. Settings
############################################################

chunk_size <- 250000

max_plot_position <- 50

############################################################
# 3. Check files
############################################################

print(file.exists(bam_files))

############################################################
# 4. Function to process one BAM
############################################################

get_logo_data <- function(
    bam_file,
    sample_name,
    chunk_size = 250000
) {
  
  cat("\nProcessing:", sample_name, "\n")
  
  bf <- BamFile(
    bam_file,
    yieldSize = chunk_size
  )
  
  open(bf)
  on.exit(close(bf), add = TRUE)
  
  ##########################################################
  # A/C/G/T counts by read position
  ##########################################################
  
  total_counts <- matrix(
    0,
    nrow = 4,
    ncol = 0,
    dimnames = list(
      c("A", "C", "G", "T"),
      NULL
    )
  )
  
  ##########################################################
  # Product-length counts
  ##########################################################
  
  length_counts <- integer(0)
  
  total_reads <- 0
  
  repeat {
    
    ########################################################
    # Read BAM chunk
    ########################################################
    
    bam <- scanBam(
      bf,
      param = ScanBamParam(
        what = c(
          "seq",
          "flag"
        ),
        flag = scanBamFlag(
          isUnmappedQuery = FALSE,
          isSecondaryAlignment = FALSE,
          isSupplementaryAlignment = FALSE
        )
      )
    )[[1]]
    
    if (length(bam$seq) == 0) {
      break
    }
    
    seqs <- bam$seq
    flags <- bam$flag
    
    ########################################################
    # Product-length distribution
    ########################################################
    
    read_lengths <- width(seqs)
    
    if (max(read_lengths) > length(length_counts)) {
      
      length_counts <- c(
        length_counts,
        rep(
          0,
          max(read_lengths) - length(length_counts)
        )
      )
    }
    
    length_counts <- length_counts +
      tabulate(
        read_lengths,
        nbins = length(length_counts)
      )
    
    ########################################################
    # Restore original R1 orientation
    ########################################################
    
    reverse_reads <- bitwAnd(
      flags,
      16
    ) != 0
    
    if (any(reverse_reads)) {
      
      seqs[reverse_reads] <-
        reverseComplement(
          seqs[reverse_reads]
        )
    }
    
    ########################################################
    # Nucleotide counts at each position
    ########################################################
    
    cm <- consensusMatrix(
      seqs,
      as.prob = FALSE,
      baseOnly = TRUE
    )
    
    cm <- cm[
      c("A", "C", "G", "T"),
      ,
      drop = FALSE
    ]
    
    ########################################################
    # Expand running count matrix when necessary
    ########################################################
    
    if (ncol(cm) > ncol(total_counts)) {
      
      extra_cols <-
        ncol(cm) - ncol(total_counts)
      
      total_counts <- cbind(
        total_counts,
        matrix(
          0,
          nrow = 4,
          ncol = extra_cols
        )
      )
      
      rownames(total_counts) <-
        c("A", "C", "G", "T")
    }
    
    ########################################################
    # Add chunk counts
    ########################################################
    
    total_counts[
      ,
      seq_len(ncol(cm))
    ] <-
      total_counts[
        ,
        seq_len(ncol(cm))
      ] + cm
    
    ########################################################
    # Progress
    ########################################################
    
    total_reads <-
      total_reads + length(seqs)
    
    cat(
      "\r",
      format(
        total_reads,
        big.mark = ","
      ),
      "reads processed"
    )
    
    rm(
      bam,
      seqs,
      flags,
      reverse_reads,
      read_lengths,
      cm
    )
  }
  
  cat(
    "\nFinished:",
    format(
      total_reads,
      big.mark = ","
    ),
    "reads\n"
  )
  
  ##########################################################
  # Convert nucleotide counts to tidy table
  ##########################################################
  
  coverage_per_position <-
    colSums(total_counts)
  
  frequency <- sweep(
    total_counts,
    2,
    coverage_per_position,
    "/"
  )
  
  composition <- tibble(
    sample = sample_name,
    
    position = rep(
      seq_len(ncol(total_counts)),
      each = 4
    ),
    
    base = rep(
      c("A", "C", "G", "T"),
      times = ncol(total_counts)
    ),
    
    count = as.vector(total_counts),
    
    frequency = as.vector(frequency)
  )
  
  ##########################################################
  # Product-length table
  ##########################################################
  
  lengths <- tibble(
    sample = sample_name,
    product_length = seq_along(length_counts),
    count = length_counts
  ) %>%
    filter(
      count > 0
    )
  
  ##########################################################
  # Return both
  ##########################################################
  
  list(
    composition = composition,
    lengths = lengths
  )
}

############################################################
# 5. Run both BAMs
############################################################

bam_results <- lapply(
  names(bam_files),
  function(sample_i) {
    
    get_logo_data(
      bam_file = bam_files[[sample_i]],
      sample_name = sample_i,
      chunk_size = chunk_size
    )
  }
)

############################################################
# 6. Extract tables
############################################################

nt_data <- bind_rows(
  lapply(
    bam_results,
    `[[`,
    "composition"
  )
)

length_data <- bind_rows(
  lapply(
    bam_results,
    `[[`,
    "lengths"
  )
)

############################################################
# 7. Combine biological replicates
############################################################

combined_nt <- nt_data %>%
  
  group_by(
    position,
    base
  ) %>%
  
  summarise(
    count = sum(count),
    .groups = "drop"
  ) %>%
  
  group_by(position) %>%
  
  mutate(
    total_count = sum(count),
    frequency = count / total_count
  ) %>%
  
  ungroup()

############################################################
# 8. Combine product-length distributions
############################################################

combined_lengths <- length_data %>%
  
  group_by(product_length) %>%
  
  summarise(
    count = sum(count),
    .groups = "drop"
  ) %>%
  
  mutate(
    frequency = 100 * count / sum(count)
  )

############################################################
# 9. Calculate observed / expected and deviation from expected
############################################################

combined_nt <- combined_nt %>%
  mutate(
    
    # 1 = expected frequency of 25%
    obs_expected = frequency / 0.25,
    
    # Center expectation at zero
    # 0 = 25%
    # +1 = 50%
    # +2 = 75%
    # -0.5 = 12.5%
    deviation = obs_expected - 1
  )


############################################################
# 10. Check positions 7 and 8
############################################################

combined_nt %>%
  filter(position %in% c(7, 8)) %>%
  select(
    position,
    base,
    frequency,
    obs_expected,
    deviation
  )

############################################################
# 9. Build sequence-logo matrix
############################################################

logo_df <- combined_nt %>%
  
  filter(
    position <= max_plot_position
  ) %>%
  
  select(
    base,
    position,
    frequency
  ) %>%
  
  pivot_wider(
    names_from = position,
    values_from = frequency,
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
  
  arrange(base)

logo_mat <- as.matrix(
  logo_df[, -1]
)

rownames(logo_mat) <-
  as.character(
    logo_df$base
  )

############################################################
# 10. Check positions 7 and 8
############################################################

print(
  logo_mat[
    ,
    c("7", "8")
  ]
)

############################################################
# 11. Nucleotide colors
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
    "#45A77A",
    "#64A9D9",
    "#C17BA6",
    "#D99A2B"
  ),
  
  name = "Nucleotide"
)
############################################################
# 11. Create signed observed/expected logo matrix
############################################################

logo_df <- combined_nt %>%
  
  filter(
    position <= max_plot_position
  ) %>%
  
  select(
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
      levels = c("A", "C", "G", "T")
    )
  ) %>%
  
  arrange(base)

logo_mat <- as.matrix(
  logo_df[, -1]
)

rownames(logo_mat) <-
  as.character(logo_df$base)
############################################################
# 12. Top panel: excision-product length distribution
############################################################

plot_lengths <- combined_lengths %>%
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
    fill = "orchid3"
  ) +
  
  scale_x_continuous(
    limits = c(
      0.5,
      max_plot_position + 0.5
    ),
    breaks = seq(
      1,
      max_plot_position,
      by = 1
    ),
    expand = c(0, 0)
  ) +
  
  labs(
    x = NULL,
    y = "Excision-product frequency (%)"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 0,
      l = 5
    )
  )

############################################################
# 13. Observed/expected sequence logo
############################################################

p_logo <- ggseqlogo(
  logo_mat,
  method = "custom",
  col_scheme = logo_colors
) +
  
  ##########################################################
# Expected nucleotide frequency
##########################################################

geom_hline(
  yintercept = 0,
  linetype = "dashed",
  linewidth = 0.6
) +
  
  
  
  scale_x_continuous(
    limits = c(
      0.5,
      max_plot_position + 0.5
    ),
    
    breaks = seq(
      1,
      max_plot_position,
      by = 1
    ),
    
    expand = c(0, 0)
  ) +
  
  labs(
    x = "Position within excision product (5' → 3')",
    y = "Observed / expected - 1"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    axis.text.x = element_text(
      size = 8
    ),
    
    plot.margin = margin(
      t = 0,
      r = 5,
      b = 5,
      l = 5
    )
  )

############################################################
# 14. Combine aligned plots
############################################################

  

logo_combined_plot <-
  p_length /
  p_logo +
  plot_layout(
    heights = c(
      1,
      2.5
    )
  )

logo_combined_plot


############################################################
# 13. Classify nucleotides by ±5 percentage-point threshold
#
# Expected = 25%
# Faded:  20% <= frequency <= 30%
# Opaque: frequency < 20% OR frequency > 30%
############################################################

alpha_df <- combined_nt %>%
  filter(
    position <= max_plot_position
  ) %>%
  mutate(
    outside_5pct =
      frequency < 0.20 |
      frequency > 0.30
  ) %>%
  select(
    position,
    base,
    outside_5pct
  )


############################################################
# 14. Build original sequence logo
############################################################

p_logo_base <- ggseqlogo(
  logo_mat,
  method = "custom",
  col_scheme = logo_colors
)


############################################################
# 15. Extract ggseqlogo polygon data
############################################################

logo_build <- ggplot_build(
  p_logo_base
)

logo_polygons <- logo_build$data[[1]]


############################################################
# Inspect columns once if desired
############################################################

names(logo_polygons)


############################################################
# 16. Determine nucleotide position from polygon x coordinate
#
# Each nucleotide glyph occupies one integer x position.
############################################################

logo_polygons <- logo_polygons %>%
  mutate(
    position = round(x)
  )


############################################################
# ggseqlogo stores the nucleotide identity as the polygon
# group. We therefore need to determine which polygon groups
# correspond to which nucleotide.
#
# Match polygons to their original fill colors.
############################################################

color_to_base <- tibble(
  fill = toupper(c(
    "#45A77A",
    "#64A9D9",
    "#C17BA6",
    "#D99A2B"
  )),
  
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
    by = c(
      "fill_upper" = "fill"
    )
  ) %>%
  
  left_join(
    alpha_df,
    by = c(
      "position",
      "base"
    )
  ) %>%
  
  mutate(
    nt_alpha = ifelse(
      outside_5pct,
      1.0,      # >5 percentage points away
      0.5      # within ±5 percentage points
    )
  )


############################################################
# 17. Draw polygons ourselves
#
# This preserves the EXACT geometry generated by ggseqlogo,
# but now lets us control transparency nucleotide-by-
# nucleotide.
############################################################

p_logo <- ggplot(
  logo_polygons,
  aes(
    x = x,
    y = y,
    group = group
  )
) +
  
  geom_polygon(
    aes(
      fill = base,
      alpha = nt_alpha
    ),
    color = NA
  ) +
  
  ##########################################################
# Nucleotide colors
##########################################################

scale_fill_manual(
  values = c(
    "A" = "#45A77A",
    "C" = "#64A9D9",
    "G" = "#C17BA6",
    "T" = "#D99A2B"
  )
) +
  
  ##########################################################
# Alpha is already explicitly specified
##########################################################

scale_alpha_identity() +
  
  ##########################################################
# Expected nucleotide frequency = 25%
##########################################################

geom_hline(
  yintercept = 0,
  linetype = "dashed",
  linewidth = 0.6,
  color = "black"
) +
  
  ##########################################################
# X axis
##########################################################

scale_x_continuous(
  limits = c(
    0.5,
    max_plot_position + 0.5
  ),
  
  breaks = seq(
    1,
    max_plot_position,
    by = 1
  ),
  
  expand = c(
    0,
    0
  )
) +
  
  ##########################################################
# Labels
##########################################################

labs(
  x = "Position within excision product (5' \u2192 3')",
  y = "Observed / expected - 1",
  fill = "Nucleotide"
) +
  
  ##########################################################
# Theme
##########################################################

theme_classic(
  base_size = 12
) +
  
  theme(
    axis.text.x = element_text(
      size = 8
    ),
    
    legend.position = "right",
    
    plot.margin = margin(
      t = 0,
      r = 5,
      b = 5,
      l = 5
    )
  )


############################################################
# 18. Combine panels
############################################################

logo_combined_plot <-
  p_length /
  p_logo +
  
  plot_layout(
    heights = c(
      1,
      2.5
    )
  )


############################################################
# Show
############################################################

logo_combined_plot


############################################################
# 19. Save
############################################################

ggsave(
  filename =
    "xr-seq/03_output/CPD_combined_length_and_sequence_logo_5pct.pdf",
  
  plot = logo_combined_plot,
  
  width = 10,
  height = 6,
  units = "in"
)


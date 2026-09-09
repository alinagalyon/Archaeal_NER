############################################################
# XR-seq sequence logo + excision-product length distribution
#
# Two biological replicates are combined by summing counts.
#
# Sequence logo:
#   1 = expected nucleotide frequency = 25%
#   2 = 50%
#   3 = 75%
#
# Transparency threshold:
#   faded = 23–27%
#   opaque = <23% or >27%
############################################################


############################################################
# 1. Libraries
############################################################

library(Rsamtools)
library(Biostrings)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggseqlogo)


############################################################
# 2. Input files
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
# 3. Settings
############################################################

chunk_size <- 250000

max_plot_position <- 50


############################################################
# 4. Check files
############################################################

print(
  file.exists(
    bam_files
  )
)


############################################################
# 5. Function to process one BAM
############################################################

get_logo_data <- function(
    bam_file,
    sample_name,
    chunk_size = 250000
) {
  
  cat(
    "\nProcessing:",
    sample_name,
    "\n"
  )
  
  
  ##########################################################
  # Open BAM in chunks
  ##########################################################
  
  bf <- BamFile(
    bam_file,
    yieldSize = chunk_size
  )
  
  open(bf)
  
  on.exit(
    close(bf),
    add = TRUE
  )
  
  
  ##########################################################
  # Running nucleotide-count matrix
  ##########################################################
  
  total_counts <- matrix(
    0,
    nrow = 4,
    ncol = 0,
    dimnames = list(
      c(
        "A",
        "C",
        "G",
        "T"
      ),
      NULL
    )
  )
  
  
  ##########################################################
  # Running product-length counts
  ##########################################################
  
  length_counts <- integer(0)
  
  total_reads <- 0
  
  
  ##########################################################
  # Read BAM chunk-by-chunk
  ##########################################################
  
  repeat {
    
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
    
    
    ########################################################
    # Stop when BAM is finished
    ########################################################
    
    if (
      length(
        bam$seq
      ) == 0
    ) {
      break
    }
    
    
    seqs <- bam$seq
    
    flags <- bam$flag
    
    
    ########################################################
    # Product-length distribution
    ########################################################
    
    read_lengths <- width(
      seqs
    )
    
    
    if (
      max(read_lengths) >
      length(length_counts)
    ) {
      
      length_counts <- c(
        length_counts,
        
        rep(
          0,
          max(read_lengths) -
            length(length_counts)
        )
      )
    }
    
    
    length_counts <-
      length_counts +
      tabulate(
        read_lengths,
        nbins = length(length_counts)
      )
    
    
    ########################################################
    # Restore original sequenced R1 orientation
    #
    # Reverse-strand BAM alignments are stored in reference
    # orientation, so reverse-complement them back to the
    # original excision-product orientation.
    ########################################################
    
    reverse_reads <- bitwAnd(
      flags,
      16
    ) != 0
    
    
    if (
      any(
        reverse_reads
      )
    ) {
      
      seqs[
        reverse_reads
      ] <-
        reverseComplement(
          seqs[
            reverse_reads
          ]
        )
    }
    
    
    ########################################################
    # Count A/C/G/T at each read position
    ########################################################
    
    cm <- consensusMatrix(
      seqs,
      as.prob = FALSE,
      baseOnly = TRUE
    )
    
    
    cm <- cm[
      c(
        "A",
        "C",
        "G",
        "T"
      ),
      ,
      drop = FALSE
    ]
    
    
    ########################################################
    # Expand running matrix if needed
    ########################################################
    
    if (
      ncol(cm) >
      ncol(total_counts)
    ) {
      
      extra_cols <-
        ncol(cm) -
        ncol(total_counts)
      
      
      total_counts <- cbind(
        total_counts,
        
        matrix(
          0,
          nrow = 4,
          ncol = extra_cols
        )
      )
      
      
      rownames(
        total_counts
      ) <- c(
        "A",
        "C",
        "G",
        "T"
      )
    }
    
    
    ########################################################
    # Add chunk counts
    ########################################################
    
    total_counts[
      ,
      seq_len(
        ncol(cm)
      )
    ] <-
      
      total_counts[
        ,
        seq_len(
          ncol(cm)
        )
      ] +
      
      cm
    
    
    ########################################################
    # Progress
    ########################################################
    
    total_reads <-
      total_reads +
      length(
        seqs
      )
    
    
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
    colSums(
      total_counts
    )
  
  
  frequency <- sweep(
    total_counts,
    2,
    coverage_per_position,
    "/"
  )
  
  
  composition <- tibble(
    
    sample = sample_name,
    
    position = rep(
      seq_len(
        ncol(
          total_counts
        )
      ),
      each = 4
    ),
    
    base = rep(
      c(
        "A",
        "C",
        "G",
        "T"
      ),
      times = ncol(
        total_counts
      )
    ),
    
    count = as.vector(
      total_counts
    ),
    
    frequency = as.vector(
      frequency
    )
  )
  
  
  ##########################################################
  # Product-length table
  ##########################################################
  
  lengths <- tibble(
    
    sample = sample_name,
    
    product_length =
      seq_along(
        length_counts
      ),
    
    count =
      length_counts
    
  ) %>%
    
    filter(
      count > 0
    )
  
  
  ##########################################################
  # Return
  ##########################################################
  
  list(
    composition = composition,
    lengths = lengths
  )
}


############################################################
# 6. Process BAM files
############################################################

bam_results <- lapply(
  
  names(
    bam_files
  ),
  
  function(
    sample_i
  ) {
    
    get_logo_data(
      
      bam_file =
        bam_files[
          [sample_i]
        ],
      
      sample_name =
        sample_i,
      
      chunk_size =
        chunk_size
    )
  }
)


############################################################
# 7. Extract result tables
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
# 8. Combine biological replicates
#
# Counts are summed first, then frequencies are calculated.
############################################################

combined_nt <- nt_data %>%
  
  group_by(
    position,
    base
  ) %>%
  
  summarise(
    
    count = sum(
      count
    ),
    
    .groups = "drop"
  ) %>%
  
  group_by(
    position
  ) %>%
  
  mutate(
    
    total_count =
      sum(
        count
      ),
    
    frequency =
      count /
      total_count
  ) %>%
  
  ungroup()


############################################################
# 9. Combine product-length distributions
############################################################

combined_lengths <- length_data %>%
  
  group_by(
    product_length
  ) %>%
  
  summarise(
    
    count = sum(
      count
    ),
    
    .groups = "drop"
  ) %>%
  
  mutate(
    
    frequency =
      100 *
      count /
      sum(
        count
      )
  )


############################################################
# 10. Calculate observed / expected
#
# Expected nucleotide frequency = 25%
#
# obs_expected:
#
#   1 = 25%
#   2 = 50%
#   3 = 75%
############################################################

combined_nt <- combined_nt %>%
  
  mutate(
    
    obs_expected =
      frequency /
      0.25,
    
    deviation =
      obs_expected -
      1
  )


############################################################
# 11. Inspect positions 7 and 8
############################################################

print(
  
  combined_nt %>%
    
    filter(
      
      position %in%
        c(
          7,
          8
        )
    ) %>%
    
    select(
      position,
      base,
      frequency,
      obs_expected,
      deviation
    )
)


############################################################
# 12. Build signed logo matrix
#
# ggseqlogo is given deviation:
#
#   0 = expected
#   +1 = 50%
#   +2 = 75%
#
# After polygon extraction, y is shifted upward by 1 so:
#
#   1 = expected
#   2 = 50%
#   3 = 75%
############################################################

logo_df <- combined_nt %>%
  
  filter(
    position <=
      max_plot_position
  ) %>%
  
  select(
    base,
    position,
    deviation
  ) %>%
  
  pivot_wider(
    
    names_from =
      position,
    
    values_from =
      deviation,
    
    values_fill =
      0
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
  logo_df[
    ,
    -1
  ]
)


rownames(
  logo_mat
) <- as.character(
  logo_df$base
)


############################################################
# 13. ggseqlogo nucleotide colors
#
# These are only used to identify nucleotide polygons after
# extracting the ggseqlogo geometry.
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
# 14. Transparency classification
#
# Expected = 25%
#
# Faded:
#   23–27%
#
# Opaque:
#   <23% or >27%
############################################################

alpha_df <- combined_nt %>%
  
  filter(
    position <=
      max_plot_position
  ) %>%
  
  mutate(
    
    outside_2pct =
      frequency < 0.23 |
      frequency > 0.27
  ) %>%
  
  select(
    position,
    base,
    frequency,
    outside_2pct
  )


############################################################
# 15. Top panel:
# excision-product length distribution
############################################################

plot_lengths <- combined_lengths %>%
  
  filter(
    product_length <=
      max_plot_position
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
      max_plot_position +
        0.5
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
  
  labs(
    
    x = NULL,
    
    y =
      "Excision-product\nfrequency (%)"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    
    axis.text.x =
      element_blank(),
    
    axis.ticks.x =
      element_blank(),
    
    axis.line.x =
      element_blank(),
    
    plot.margin =
      margin(
        t = 5,
        r = 5,
        b = 0,
        l = 5
      )
  )


############################################################
# 16. Generate base sequence logo
############################################################

p_logo_base <- ggseqlogo(
  
  logo_mat,
  
  method = "custom",
  
  col_scheme =
    logo_colors
)


############################################################
# 17. Extract ggseqlogo polygon geometry
############################################################

logo_build <- ggplot_build(
  p_logo_base
)


logo_polygons <-
  logo_build$data[
    [1]
  ]


############################################################
# 18. Determine nucleotide position
#
# Each nucleotide glyph is centered on an integer position.
############################################################

logo_polygons <- logo_polygons %>%
  
  mutate(
    
    position =
      round(
        x
      )
  )


############################################################
# 19. Shift y-axis
#
# ggseqlogo currently uses:
#
#   0 = expected
#
# Shift all polygon coordinates upward by 1:
#
#   1 = expected = 25%
#   2 = 50%
#   3 = 75%
############################################################

logo_polygons <- logo_polygons %>%
  
  mutate(
    
    y =
      y +
      1
  )


############################################################
# 20. Match polygon color to nucleotide identity
############################################################

color_to_base <- tibble(
  
  fill_upper = toupper(
    
    c(
      "#45A77A",
      "#64A9D9",
      "#C17BA6",
      "#D99A2B"
    )
  ),
  
  base = c(
    "A",
    "C",
    "G",
    "T"
  )
)


############################################################
# 21. Join nucleotide identity + transparency
############################################################

logo_polygons <- logo_polygons %>%
  
  mutate(
    
    fill_upper =
      toupper(
        fill
      )
  ) %>%
  
  left_join(
    
    color_to_base,
    
    by =
      "fill_upper"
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
      
      outside_2pct,
      
      1.00,
      
      0.50
    )
  )


############################################################
# 22. Draw final sequence logo
############################################################

p_logo <- ggplot(
  
  logo_polygons,
  
  aes(
    x = x,
    y = y,
    group = group
  )
) +
  
  
  ##########################################################
# Nucleotide letters
##########################################################

geom_polygon(
  
  aes(
    fill = base,
    alpha = nt_alpha
  ),
  
  color = NA
) +
  
  
  ##########################################################
# Final nucleotide colors
##########################################################

scale_fill_manual(
  
  values = c(
    
    "A" = "springgreen4",
    
    "C" = "cyan3",
    
    "G" = "blue1",
    
    "T" = "firebrick4"
  ),
  
  breaks = c(
    "A",
    "C",
    "G",
    "T"
  )
) +
  
  
  ##########################################################
# Apply alpha directly
##########################################################

scale_alpha_identity() +
  
  
  ##########################################################
# Grey reference lines ±0.05 around expectation
#
# Since expected is displayed at 1:
#
#   lower = 0.95
#   upper = 1.05
##########################################################

geom_hline(
  
  yintercept = c(
    0.95,
    1.05
  ),
  
  linewidth = 0.5,
  
  color = "grey70"
) +
  
  
  ##########################################################
# Expected nucleotide frequency = 25%
##########################################################

geom_hline(
  
  yintercept = 1,
  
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
    max_plot_position +
      0.5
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
# Y axis
##########################################################

scale_y_continuous(
  
  breaks = c(
    0,
    0.5,
    1,
    1.5,
    2,
    2.5,
    3
  ),
  
  limits = c(
    0,
    3.1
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
  
  x =
    "Position within excision product (5' → 3')",
  
  y =
    "Observed / expected nucleotide frequency",
  
  fill =
    "Nucleotide"
) +
  
  
  ##########################################################
# Theme
##########################################################

theme_classic(
  base_size = 12
) +
  
  theme(
    
    axis.text.x =
      element_text(
        size = 8
      ),
    
    legend.position =
      "right",
    
    plot.margin =
      margin(
        t = 0,
        r = 5,
        b = 5,
        l = 5
      )
  )


############################################################
# 23. Combine panels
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
# 24. Display
############################################################

logo_combined_plot


############################################################
# 25. Create output directory
############################################################

dir.create(
  
  "xr-seq/03_output",
  
  recursive = TRUE,
  
  showWarnings = FALSE
)


############################################################
# 26. Save
############################################################

ggsave(
  
  filename =
    "xr-seq/03_output/CPD_combined_length_and_sequence_logo_2pct.pdf",
  
  plot =
    logo_combined_plot,
  
  width =
    9,
  
  height =
    7,
  
  units =
    "in"
)
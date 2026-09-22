############################################################
# RANDOM GENOMIC 50-MER CONTROL
#
# Generate 1,000,000 random genomic 50-mers from the
# T. kodakarensis reference genome.
#
# Each possible genomic 50-mer window has equal probability
# of being sampled. For each sampled window, orientation is
# randomized so that 50% are represented as the forward
# sequence and 50% as the reverse complement.
#
# Nucleotide composition is calculated at each position
# using:
#
#       observed frequency
#       ------------------  - 1
#       expected frequency
#
# where expected frequency = 0.25.
############################################################


############################################################
# 0. Load packages
############################################################

library(Biostrings)
library(tidyverse)
library(ggseqlogo)


############################################################
# 1. Settings
############################################################

input_dir <- "xr-seq/R_analysis/01_input"

output_dir <- "xr-seq/03_output"

reference_fasta <- file.path(
  input_dir,
  "TS559_reference_genome.fasta"
)

n_random <- 1000000

random_length <- 50

random_chunk_size <- 100000

set.seed(12345)


############################################################
# 2. Read reference genome
############################################################

genome <- readDNAStringSet(
  reference_fasta
)

cat(
  "Reference sequences loaded:",
  length(genome),
  "\n"
)

cat(
  "Total genome length:",
  format(
    sum(width(genome)),
    big.mark = ","
  ),
  "bp\n\n"
)


############################################################
# 3. Define nucleotide colors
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
# 4. Define color-to-base mapping
#
# Needed after extracting polygons from ggseqlogo.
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
# 5. Function to generate random genomic sequences
############################################################

get_random_genomic_counts <- function(
    genome,
    n_random = 1000000,
    random_length = 50,
    chunk_size = 100000
) {
  
  ##########################################################
  # Number of valid start sites per reference sequence
  ##########################################################
  
  contig_lengths <- width(
    genome
  )
  
  valid_starts <- pmax(
    contig_lengths - random_length + 1,
    0
  )
  
  
  if (
    sum(valid_starts) == 0
  ) {
    
    stop(
      "No reference sequence is long enough for the requested random sequence length."
    )
  }
  
  
  ##########################################################
  # Probability of selecting each reference sequence
  #
  # Weighting by the number of valid starting positions
  # means that every possible genomic window has the same
  # probability of being sampled.
  ##########################################################
  
  contig_prob <- valid_starts /
    sum(valid_starts)
  
  
  ##########################################################
  # Initialize nucleotide-count matrix
  ##########################################################
  
  total_counts <- matrix(
    0,
    nrow = 4,
    ncol = random_length,
    dimnames = list(
      c(
        "A",
        "C",
        "G",
        "T"
      ),
      seq_len(
        random_length
      )
    )
  )
  
  
  total_generated <- 0
  
  
  ##########################################################
  # Generate random genomic sequences in chunks
  ##########################################################
  
  while (
    total_generated < n_random
  ) {
    
    current_n <- min(
      chunk_size,
      n_random - total_generated
    )
    
    
    ########################################################
    # Randomly select reference sequences
    ########################################################
    
    contig_id <- sample(
      seq_along(
        genome
      ),
      size = current_n,
      replace = TRUE,
      prob = contig_prob
    )
    
    
    ########################################################
    # Random start position within each selected sequence
    ########################################################
    
    start_pos <- vapply(
      contig_id,
      function(i) {
        
        sample.int(
          valid_starts[i],
          size = 1
        )
        
      },
      integer(1)
    )
    
    
    ########################################################
    # Extract genomic sequences
    ########################################################
    
    random_seqs <- DNAStringSet(
      mapply(
        function(i, s) {
          
          as.character(
            subseq(
              genome[[i]],
              start = s,
              width = random_length
            )
          )
          
        },
        contig_id,
        start_pos,
        USE.NAMES = FALSE
      )
    )
    
    
    ########################################################
    # Randomize orientation
    #
    # Approximately 50% remain in the reference orientation
    # and 50% are reverse complemented.
    ########################################################
    
    reverse_random <- sample(
      c(
        FALSE,
        TRUE
      ),
      size = current_n,
      replace = TRUE
    )
    
    
    if (
      any(
        reverse_random
      )
    ) {
      
      random_seqs[
        reverse_random
      ] <- reverseComplement(
        random_seqs[
          reverse_random
        ]
      )
    }
    
    
    ########################################################
    # Count A/C/G/T at every position
    ########################################################
    
    cm <- consensusMatrix(
      random_seqs,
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
    
    
    total_counts <- total_counts + cm
    
    
    ########################################################
    # Update progress
    ########################################################
    
    total_generated <- total_generated +
      current_n
    
    cat(
      "\r",
      format(
        total_generated,
        big.mark = ","
      ),
      "/",
      format(
        n_random,
        big.mark = ","
      ),
      "random",
      random_length,
      "-mers generated"
    )
    
    
    ########################################################
    # Clear temporary objects
    ########################################################
    
    rm(
      random_seqs,
      reverse_random,
      contig_id,
      start_pos,
      cm
    )
    
    gc(
      verbose = FALSE
    )
  }
  
  
  cat(
    "\nFinished random genomic control.\n\n"
  )
  
  
  ##########################################################
  # Convert counts to tidy dataframe
  ##########################################################
  
  random_nt <- tibble(
    
    position = rep(
      seq_len(
        random_length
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
      times = random_length
    ),
    
    count = as.vector(
      total_counts
    )
    
  ) %>%
    
    group_by(
      position
    ) %>%
    
    mutate(
      
      total_count = sum(
        count
      ),
      
      frequency =
        count /
        total_count,
      
      ######################################################
      # Observed / expected
      #
      # Expected frequency for each nucleotide = 0.25
      ######################################################
      
      obs_expected =
        frequency /
        0.25,
      
      deviation =
        obs_expected -
        1
      
    ) %>%
    
    ungroup()
  
  
  return(
    random_nt
  )
}


############################################################
# 6. Generate random genomic control
############################################################

random_nt <- get_random_genomic_counts(
  genome = genome,
  n_random = n_random,
  random_length = random_length,
  chunk_size = random_chunk_size
)


############################################################
# 7. Verify nucleotide frequencies
############################################################

frequency_check <- random_nt %>%
  
  group_by(
    position
  ) %>%
  
  summarise(
    total_frequency = sum(
      frequency
    ),
    .groups = "drop"
  )


if (
  any(
    abs(
      frequency_check$total_frequency - 1
    ) > 1e-10
  )
) {
  
  stop(
    "Nucleotide frequencies do not sum to 1 at every position."
  )
}


############################################################
# 8. Inspect random control
############################################################

print(
  random_nt
)


############################################################
# 9. Inspect positions 7 and 8
#
# Unlike the TT-conditioned control, these positions are
# completely random in this control.
############################################################

print(
  random_nt %>%
    filter(
      position %in% c(
        7,
        8
      )
    ) %>%
    select(
      position,
      base,
      frequency,
      deviation
    )
)


############################################################
# 10. Build sequence-logo matrix
############################################################

random_logo_df <- random_nt %>%
  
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


random_logo_mat <- as.matrix(
  random_logo_df[
    ,
    -1
  ]
)

rownames(
  random_logo_mat
) <- as.character(
  random_logo_df$base
)


############################################################
# 11. Build base ggseqlogo object
############################################################

p_random_logo_base <- ggseqlogo(
  random_logo_mat,
  method = "custom",
  col_scheme = logo_colors
)


############################################################
# 12. Extract polygon geometry
############################################################

random_logo_build <- ggplot_build(
  p_random_logo_base
)

random_logo_polygons <-
  random_logo_build$data[[1]]


random_logo_polygons <-
  random_logo_polygons %>%
  
  mutate(
    position = round(
      x
    ),
    fill_upper = toupper(
      fill
    )
  ) %>%
  
  left_join(
    color_to_base,
    by = "fill_upper"
  )


############################################################
# 13. Verify nucleotide identities were mapped correctly
############################################################

if (
  any(
    is.na(
      random_logo_polygons$base
    )
  )
) {
  
  stop(
    "Some ggseqlogo polygons could not be mapped back to nucleotide identities."
  )
}


############################################################
# 14. Plot random genomic control
############################################################

p_random_logo <- ggplot(
  random_logo_polygons,
  aes(
    x = x,
    y = y,
    group = group
  )
) +
  
  ##########################################################
# Grey region around expected composition
##########################################################

annotate(
  "rect",
  xmin = -Inf,
  xmax = Inf,
  ymin = -0.05,
  ymax = 0.05,
  fill = "grey70",
  alpha = 0.25
) +
  
  ##########################################################
# Nucleotide letters
##########################################################

geom_polygon(
  aes(
    fill = base
  ),
  color = NA
) +
  
  ##########################################################
# Nucleotide colors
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
# Expected nucleotide frequency
##########################################################

geom_hline(
  yintercept = 0,
  linetype = "dashed",
  linewidth = 0.3,
  color = "black"
) +
  
  ##########################################################
# X axis
##########################################################

scale_x_continuous(
  
  limits = c(
    0.5,
    random_length + 0.5
  ),
  
  breaks = seq(
    1,
    random_length,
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
  
  ##########################################################
# Y axis
#
# Same scale as XR-seq logo.
##########################################################

scale_y_continuous(
  limits = c(
    -1.1,
    1.1
  ),
  breaks = c(
    -1,
    0,
    1
  ),
  expand = c(
    0,
    0
  )
) +
  
  labs(
    x = "Position within random genomic 50-mer (5' → 3')",
    y = "Observed / expected - 1"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    axis.text.x = element_text(
      size = 8
    ),
    legend.position = "none",
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 5,
      l = 5
    )
  )


############################################################
# 15. Display plot
############################################################

p_random_logo


############################################################
# 16. Create output directory if needed
############################################################

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


############################################################
# 17. Save figure
############################################################

ggsave(
  filename = file.path(
    output_dir,
    "random_genomic_1M_50mer_sequence_logo.pdf"
  ),
  plot = p_random_logo,
  width = 9,
  height = 4.5,
  units = "in"
)


############################################################
# 18. Save nucleotide composition
############################################################

write_csv(
  random_nt,
  file.path(
    output_dir,
    "random_genomic_1M_50mer_composition.csv"
  )
)


############################################################
# 19. Summary
############################################################

cat(
  "\n--------------------------------------------\n"
)

cat(
  "Random genomic control complete.\n"
)

cat(
  "Random sequences:",
  format(
    n_random,
    big.mark = ","
  ),
  "\n"
)

cat(
  "Sequence length:",
  random_length,
  "nt\n"
)

cat(
  "Mean nucleotide frequencies across all positions:\n"
)

print(
  random_nt %>%
    group_by(
      base
    ) %>%
    summarise(
      mean_frequency = mean(
        frequency
      ),
      .groups = "drop"
    )
)

cat(
  "--------------------------------------------\n"
)
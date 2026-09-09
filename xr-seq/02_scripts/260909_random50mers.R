############################################################
# RANDOM GENOMIC 50-MER CONTROL
#
# Generate 1,000,000 random 50-mers from the reference
# genome and calculate nucleotide composition at each
# position using the same observed/expected framework as
# the XR-seq analysis.
############################################################


############################################################
# 1. Settings
############################################################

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

genome


############################################################
# 3. Function to generate random genomic 50-mers
############################################################

get_random_50mer_counts <- function(
    genome,
    n_random = 1000000,
    random_length = 50,
    chunk_size = 100000
) {
  
  ##########################################################
  # Number of valid start sites per contig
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
      "No contig is long enough for the requested random sequence length."
    )
  }
  
  
  ##########################################################
  # Probability of choosing each contig
  #
  # Weighted by number of possible 50-mer start positions
  ##########################################################
  
  contig_prob <-
    valid_starts /
    sum(valid_starts)
  
  
  ##########################################################
  # Running nucleotide-count matrix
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
  # Generate random 50-mers in chunks
  ##########################################################
  
  while (
    total_generated < n_random
  ) {
    
    current_n <- min(
      chunk_size,
      n_random - total_generated
    )
    
    
    ########################################################
    # Randomly select contigs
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
    # Random start position within each selected contig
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
    # Extract random genomic 50-mers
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
    # Randomize strand
    #
    # 50% remain forward strand
    # 50% are reverse complemented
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
      ] <-
        
        reverseComplement(
          random_seqs[
            reverse_random
          ]
        )
    }
    
    
    ########################################################
    # Count A/C/G/T at each position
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
    
    
    total_counts <-
      total_counts +
      cm
    
    
    ########################################################
    # Progress
    ########################################################
    
    total_generated <-
      total_generated +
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
      "random 50-mers generated"
    )
    
    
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
    "\nFinished random control.\n"
  )
  
  
  ##########################################################
  # Convert counts into tidy table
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
      
      total_count =
        sum(
          count
        ),
      
      frequency =
        count /
        total_count,
      
      ######################################################
      # Same normalization as XR-seq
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
# 4. Generate random control
############################################################

random_nt <- get_random_50mer_counts(
  genome = genome,
  n_random = n_random,
  random_length = random_length,
  chunk_size = random_chunk_size
)


############################################################
# 5. Inspect control
############################################################

random_nt


random_nt %>%
  filter(
    position %in% c(
      7,
      8
    )
  )


############################################################
# 6. Build random-control logo matrix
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
  random_logo_df[, -1]
)

rownames(
  random_logo_mat
) <- as.character(
  random_logo_df$base
)


############################################################
# 7. Classify control nts using same ±2 percentage-point
#    threshold as XR-seq
############################################################

random_alpha_df <- random_nt %>%
  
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
# 8. Build base random logo
############################################################

p_random_logo_base <- ggseqlogo(
  random_logo_mat,
  method = "custom",
  col_scheme = logo_colors
)


############################################################
# 9. Extract polygon geometry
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
  ) %>%
  
  left_join(
    random_alpha_df,
    by = c(
      "position",
      "base"
    )
  ) %>%
  
  mutate(
    nt_alpha = ifelse(
      outside_2pct,
      1.00,
      1.00
    )
  )


############################################################
# 10. Plot random genomic control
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
# Grey region around expected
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
    fill = base,
    alpha = nt_alpha
  ),
  color = NA
) +
  
  ##########################################################
# Colors
##########################################################

scale_fill_manual(
  values = c(
    "A" = "springgreen4",
    "C" = "cyan3",
    "G" = "blue1",
    "T" = "firebrick4"
  )
) +
  
  scale_alpha_identity() +
  
  ##########################################################
# Expected = 25%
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
    50.5
  ),
  breaks = seq(
    1,
    50,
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
# Same Y scale as XR-seq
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
    legend.position = "none"
  )


############################################################
# 11. Display random control
############################################################

p_random_logo


############################################################
# 12. Save
############################################################

ggsave(
  filename =
    "xr-seq/03_output/random_genomic_1M_50mer_sequence_logo.pdf",
  plot = p_random_logo,
  width = 9,
  height = 4.5,
  units = "in"
)


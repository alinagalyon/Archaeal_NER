############################################################
# RANDOM GENOMIC TT-CENTERED CONTROL
# 200k each of 20, 30, 40, and 50 nt products
############################################################


############################################################
# 1. Settings
############################################################

reference_fasta <- file.path(
  input_dir,
  "TS559_reference_genome.fasta"
)

product_lengths <- c(
  50
)

n_per_length <- 250000

set.seed(12345)


############################################################
# 2. Read reference genome
############################################################

genome <- readDNAStringSet(
  reference_fasta
)


############################################################
# 3. Function to find all TT-centered genomic products
#    for one specified product length
############################################################

get_eligible_tt_products <- function(
    genome,
    product_length
) {
  
  eligible_products <- DNAStringSet()
  
  
  for (i in seq_along(genome)) {
    
    seq_forward <- genome[[i]]
    
    
    ########################################################
    # Forward orientation
    ########################################################
    
    starts_forward <- start(
      matchPattern(
        "TT",
        seq_forward
      )
    ) - 6
    
    
    starts_forward <- starts_forward[
      starts_forward >= 1 &
        starts_forward + product_length - 1 <= length(seq_forward)
    ]
    
    
    if (length(starts_forward) > 0) {
      
      forward_products <- DNAStringSet(
        Views(
          seq_forward,
          start = starts_forward,
          width = product_length
        )
      )
      
      eligible_products <- c(
        eligible_products,
        forward_products
      )
    }
    
    
    ########################################################
    # Reverse-complement orientation
    ########################################################
    
    seq_reverse <- reverseComplement(
      seq_forward
    )
    
    
    starts_reverse <- start(
      matchPattern(
        "TT",
        seq_reverse
      )
    ) - 6
    
    
    starts_reverse <- starts_reverse[
      starts_reverse >= 1 &
        starts_reverse + product_length - 1 <= length(seq_reverse)
    ]
    
    
    if (length(starts_reverse) > 0) {
      
      reverse_products <- DNAStringSet(
        Views(
          seq_reverse,
          start = starts_reverse,
          width = product_length
        )
      )
      
      eligible_products <- c(
        eligible_products,
        reverse_products
      )
    }
  }
  
  
  return(
    eligible_products
  )
}


############################################################
# 4. Generate eligible products and sample
#    250,000 UNIQUE sequences per length
############################################################

sampled_tt_by_length <- list()

eligible_counts <- tibble()


for (current_length in product_lengths) {
  
  cat(
    "\nProcessing",
    current_length,
    "nt products...\n"
  )
  
  
  ##########################################################
  # Find all eligible genomic products of this length
  ##########################################################
  
  eligible_current <- get_eligible_tt_products(
    genome = genome,
    product_length = current_length
  )
  
  
  ##########################################################
  # Remove duplicate sequence strings
  ##########################################################
  
  eligible_unique <- unique(
    eligible_current
  )
  
  
  ##########################################################
  # Record pool sizes
  ##########################################################
  
  eligible_counts <- bind_rows(
    eligible_counts,
    tibble(
      product_length = current_length,
      n_eligible_windows = length(eligible_current),
      n_unique_sequences = length(eligible_unique)
    )
  )
  
  
  cat(
    "Total eligible genomic windows:",
    format(
      length(eligible_current),
      big.mark = ","
    ),
    "\n"
  )
  
  cat(
    "Unique eligible sequences:",
    format(
      length(eligible_unique),
      big.mark = ","
    ),
    "\n"
  )
  
  
  ##########################################################
  # Make sure at least 250,000 unique sequences exist
  ##########################################################
  
  if (length(eligible_unique) < n_per_length) {
    
    stop(
      paste0(
        "Only ",
        format(
          length(eligible_unique),
          big.mark = ","
        ),
        " unique ",
        current_length,
        "-mers are available, but ",
        format(
          n_per_length,
          big.mark = ","
        ),
        " were requested."
      )
    )
  }
  
  
  ##########################################################
  # Sample 250,000 WITHOUT replacement
  ##########################################################
  
  sampled_indices <- sample(
    seq_along(eligible_unique),
    size = n_per_length,
    replace = FALSE
  )
  
  sampled_tt_by_length[[as.character(current_length)]] <-
    eligible_unique[sampled_indices]
  
  cat(
    "Unique sequences sampled:",
    format(
      length(
        sampled_tt_by_length[[as.character(current_length)]]
      ),
      big.mark = ","
    ),
    "\n"
  ) }

############################################################
# 5. Verify uniqueness
############################################################

for (current_length in product_lengths) {
  
  x <- sampled_tt_by_length[[as.character(current_length)]]
  
  cat(
    current_length,
    "nt:",
    "\n  total sampled =",
    format(length(x), big.mark = ","),
    "\n  unique sequences =",
    format(length(unique(x)), big.mark = ","),
    "\n  duplicated sequences =",
    format(length(x) - length(unique(x)), big.mark = ","),
    "\n\n"
  )
}
############################################################
# 5. Check eligible pool sizes
############################################################

eligible_counts


############################################################
# Confirm TT at positions 7–8
############################################################

unique(
  as.character(
    subseq(
      eligible_50mers,
      start = 7,
      width = 2
    )
  )
)

############################################################
# 5. Sample 1,000,000 TT-containing 50-mers
############################################################

sampled_tt_50mers <- eligible_50mers[
  
  sample(
    seq_along(
      eligible_50mers
    ),
    size = n_random,
    replace = TRUE
  )
]

############################################################
# 6. Calculate nucleotide composition
############################################################

tt_cm <- consensusMatrix(
  sampled_tt_50mers,
  as.prob = FALSE,
  baseOnly = TRUE
)


tt_cm <- tt_cm[
  c(
    "A",
    "C",
    "G",
    "T"
  ),
  ,
  drop = FALSE
]


############################################################
# 7. Convert to tidy dataframe
############################################################

tt_random_nt <- tibble(
  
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
    tt_cm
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
    
    obs_expected =
      frequency /
      0.25,
    
    deviation =
      obs_expected -
      1
  ) %>%
  
  ungroup()

tt_logo_df <- tt_random_nt %>%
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

tt_logo_mat <- as.matrix(
  tt_logo_df[, -1]
)

rownames(
  tt_logo_mat
) <- as.character(
  tt_logo_df$base
)

length(eligible_50mers)
#[1] 276583

############################################################
# Frequency of A at position 9 by product length
############################################################

for (current_length in product_lengths) {
  
  x <- sampled_tt_by_length[[as.character(current_length)]]
  
  pos9 <- as.character(
    subseq(
      x,
      start = 9,
      width = 1
    )
  )
  
  freq_A_pos9 <- mean(pos9 == "A")
  
  cat(
    current_length,
    "nt: A at position 9 =",
    round(freq_A_pos9 * 100, 2),
    "%\n"
  )
}

# 50 nt: A at position 9 = 16.05 %
############################################################
# 8. Define nucleotide colors
############################################################

logo_colors <- make_col_scheme(
  chars = c("A", "C", "G", "T"),
  groups = c("A", "C", "G", "T"),
  cols = c(
    "#45A77A",
    "#64A9D9",
    "#C17BA6",
    "#D99A2B"
  ),
  name = "Nucleotide"
)


############################################################
# 9. Define transparency based on ±2 percentage points
############################################################

tt_alpha_df <- tt_random_nt %>%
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
# 10. Build base ggseqlogo object
############################################################

p_tt_logo_base <- ggseqlogo(
  tt_logo_mat,
  method = "custom",
  col_scheme = logo_colors
)


############################################################
# 11. Extract polygon coordinates from ggseqlogo
############################################################

tt_logo_build <- ggplot_build(
  p_tt_logo_base
)

tt_logo_polygons <- tt_logo_build$data[[1]]

tt_logo_polygons <- tt_logo_polygons %>%
  mutate(
    position = round(x),
    fill_upper = toupper(fill)
  )


############################################################
# 12. Map polygon colors back to nucleotide identity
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


tt_logo_polygons <- tt_logo_polygons %>%
  left_join(
    color_to_base,
    by = "fill_upper"
  ) %>%
  left_join(
    tt_alpha_df,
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
# 13. Plot TT-conditioned random genomic logo
############################################################

p_tt_logo <- ggplot(
  tt_logo_polygons,
  aes(
    x = x,
    y = y,
    group = group
  )
) +
  
  ##########################################################
# Grey background around expectation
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
  
  scale_alpha_identity() +
  
  ##########################################################
# Expected frequency line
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
# Because TT is forced at positions 7 and 8:
# T = 100%
# 100% / 25% - 1 = 3
##########################################################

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
  
  labs(
    x = "Position within random genomic 20-50-mer (5' → 3')",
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
# 14. Display plot
############################################################

p_tt_logo


############################################################
# 15. Save plot
############################################################

ggsave(
  filename =
    "xr-seq/03_output/random_genomic_TT_pos7_8_1M_50mer_logo.pdf",
  plot = p_tt_logo,
  width = 9,
  height = 4.5,
  units = "in"
)


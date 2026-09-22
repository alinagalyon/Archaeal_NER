
############################################################
# RANDOM GENOMIC TT-CENTERED CONTROL
#
# Generates random genomic 50-mers in which:
#   - TT occurs at positions 7–8
#   - both genomic orientations are considered
#   - duplicate sequence strings are removed
#   - 250,000 unique sequences are sampled without replacement
#
# Nucleotide composition is plotted as:
#
#       observed frequency
#       ------------------  - 1
#       expected frequency
#
# where expected frequency = 0.25 for each nucleotide.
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

product_length <- 50

n_sample <- 250000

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
# 3. Function to identify genomic TT-centered products
#
# TT is required at positions 7–8.
#
# Therefore, if the first T begins at genomic position x,
# the extracted product begins at:
#
#     x - 6
#
# Both forward and reverse-complement orientations are
# searched independently.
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
    
    tt_positions_forward <- start(
      matchPattern(
        "TT",
        seq_forward
      )
    )
    
    starts_forward <- tt_positions_forward - 6
    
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
    
    tt_positions_reverse <- start(
      matchPattern(
        "TT",
        seq_reverse
      )
    )
    
    starts_reverse <- tt_positions_reverse - 6
    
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
# 4. Find all eligible genomic 50-mers
############################################################

cat(
  "Finding all eligible",
  product_length,
  "nt genomic products...\n"
)

eligible_50mers <- get_eligible_tt_products(
  genome = genome,
  product_length = product_length
)

cat(
  "Total eligible genomic windows:",
  format(
    length(eligible_50mers),
    big.mark = ","
  ),
  "\n"
)


############################################################
# 5. Remove duplicate sequence strings
############################################################

eligible_50mers_unique <- unique(
  eligible_50mers
)

cat(
  "Unique eligible sequences:",
  format(
    length(eligible_50mers_unique),
    big.mark = ","
  ),
  "\n\n"
)


############################################################
# 6. Confirm TT occurs at positions 7–8
############################################################

tt_check <- unique(
  as.character(
    subseq(
      eligible_50mers_unique,
      start = 7,
      width = 2
    )
  )
)

cat(
  "Sequences observed at positions 7–8:",
  paste(
    tt_check,
    collapse = ", "
  ),
  "\n\n"
)

if (
  length(tt_check) != 1 ||
  tt_check != "TT"
) {
  
  stop(
    "TT verification failed: positions 7–8 are not uniformly TT."
  )
}


############################################################
# 7. Check whether enough unique sequences are available
############################################################

if (
  length(eligible_50mers_unique) < n_sample
) {
  
  stop(
    paste0(
      "Only ",
      format(
        length(eligible_50mers_unique),
        big.mark = ","
      ),
      " unique eligible 50-mers are available, but ",
      format(
        n_sample,
        big.mark = ","
      ),
      " were requested."
    )
  )
}


############################################################
# 8. Sample 250,000 UNIQUE genomic 50-mers
#
# Sampling is WITHOUT replacement.
############################################################

sampled_indices <- sample(
  seq_along(
    eligible_50mers_unique
  ),
  size = n_sample,
  replace = FALSE
)

sampled_tt_50mers <- eligible_50mers_unique[
  sampled_indices
]


############################################################
# 9. Verify sampled sequences
############################################################

cat(
  "Total sequences sampled:",
  format(
    length(sampled_tt_50mers),
    big.mark = ","
  ),
  "\n"
)

cat(
  "Unique sampled sequences:",
  format(
    length(
      unique(
        sampled_tt_50mers
      )
    ),
    big.mark = ","
  ),
  "\n"
)

cat(
  "Duplicated sampled sequences:",
  format(
    length(sampled_tt_50mers) -
      length(
        unique(
          sampled_tt_50mers
        )
      ),
    big.mark = ","
  ),
  "\n\n"
)


############################################################
# 10. Re-confirm TT at positions 7–8 after sampling
############################################################

sampled_tt_check <- unique(
  as.character(
    subseq(
      sampled_tt_50mers,
      start = 7,
      width = 2
    )
  )
)

cat(
  "Positions 7–8 in sampled sequences:",
  paste(
    sampled_tt_check,
    collapse = ", "
  ),
  "\n\n"
)


############################################################
# 11. Calculate nucleotide composition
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
# 12. Convert nucleotide counts to tidy dataframe
############################################################

tt_random_nt <- tibble(
  
  position = rep(
    seq_len(
      product_length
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
    times = product_length
  ),
  
  count = as.vector(
    tt_cm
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
    
    obs_expected =
      frequency /
      0.25,
    
    deviation =
      obs_expected -
      1
    
  ) %>%
  
  ungroup()


############################################################
# 13. Sanity check nucleotide frequencies
############################################################

frequency_check <- tt_random_nt %>%
  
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
# 14. Report nucleotide composition at positions 7–9
############################################################

cat(
  "Nucleotide frequencies at positions 7–9:\n"
)

print(
  tt_random_nt %>%
    filter(
      position %in% 7:9
    ) %>%
    select(
      position,
      base,
      frequency
    ) %>%
    mutate(
      frequency = round(
        frequency,
        4
      )
    )
)


############################################################
# 15. Specifically report A frequency at position 9
############################################################

freq_A_pos9 <- tt_random_nt %>%
  
  filter(
    position == 9,
    base == "A"
  ) %>%
  
  pull(
    frequency
  )

cat(
  "\nA at position 9:",
  round(
    freq_A_pos9 * 100,
    2
  ),
  "%\n\n"
)


############################################################
# 16. Prepare custom sequence-logo matrix
############################################################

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
  tt_logo_df[
    ,
    -1
  ]
)

rownames(
  tt_logo_mat
) <- as.character(
  tt_logo_df$base
)


############################################################
# 17. Define nucleotide colors for ggseqlogo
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
# 18. Build base ggseqlogo object
############################################################

p_tt_logo_base <- ggseqlogo(
  
  tt_logo_mat,
  
  method = "custom",
  
  col_scheme = logo_colors
)


############################################################
# 19. Extract polygon coordinates from ggseqlogo
#
# This lets us retain the sequence-logo letter shapes while
# controlling the final ggplot appearance ourselves.
############################################################

tt_logo_build <- ggplot_build(
  p_tt_logo_base
)

tt_logo_polygons <- tt_logo_build$data[[1]]

tt_logo_polygons <- tt_logo_polygons %>%
  
  mutate(
    position = round(
      x
    ),
    fill_upper = toupper(
      fill
    )
  )


############################################################
# 20. Map polygon colors back to nucleotide identities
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
  )


############################################################
# 21. Check that every polygon was assigned a nucleotide
############################################################

if (
  any(
    is.na(
      tt_logo_polygons$base
    )
  )
) {
  
  stop(
    "Some ggseqlogo polygons could not be assigned to a nucleotide."
  )
}


############################################################
# 22. Plot TT-conditioned random genomic logo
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
    fill = base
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
    product_length + 0.5
  ),
  
  breaks = seq(
    1,
    product_length,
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
#
# T frequency = 1
#
# observed / expected - 1
# = 1 / 0.25 - 1
# = 3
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
# 23. Display plot
############################################################

p_tt_logo


############################################################
# 24. Create output directory if necessary
############################################################

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


############################################################
# 25. Save plot
############################################################

ggsave(
  
  filename = file.path(
    output_dir,
    "random_genomic_TT_pos7_8_250k_50mer_logo.pdf"
  ),
  
  plot = p_tt_logo,
  
  width = 9,
  
  height = 4.5,
  
  units = "in"
)


############################################################
# 26. Save nucleotide composition table
############################################################

write_csv(
  
  tt_random_nt,
  
  file.path(
    output_dir,
    "random_genomic_TT_pos7_8_250k_50mer_composition.csv"
  )
)


############################################################
# 27. Final summary
############################################################

cat(
  "\n--------------------------------------------\n"
)

cat(
  "TT-centered genomic control complete.\n"
)

cat(
  "Eligible genomic windows:",
  format(
    length(eligible_50mers),
    big.mark = ","
  ),
  "\n"
)

cat(
  "Unique eligible sequences:",
  format(
    length(eligible_50mers_unique),
    big.mark = ","
  ),
  "\n"
)

cat(
  "Unique sequences sampled:",
  format(
    length(sampled_tt_50mers),
    big.mark = ","
  ),
  "\n"
)

cat(
  "TT at positions 7–8:",
  paste(
    sampled_tt_check,
    collapse = ", "
  ),
  "\n"
)

cat(
  "A frequency at position 9:",
  round(
    freq_A_pos9 * 100,
    2
  ),
  "%\n"
)

cat(
  "--------------------------------------------\n"
)
```


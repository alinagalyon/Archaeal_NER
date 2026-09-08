############################################################
# XR-seq nucleotide composition + product-length distribution
#
# Observed / expected nucleotide frequency
#
# Expected frequency = 0.25
# Therefore:
#   25% observed = 1
#   50% observed = 2
#   75% observed = 3
############################################################

library(Rsamtools)
library(Biostrings)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(patchwork)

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

reference_fasta <- file.path(
  input_dir,
  "TS559_reference_genome.fasta"
)

annotation_file <- file.path(
  input_dir,
  "TS559_igv_annotations.gtf"
)

sample_levels <- names(bam_files)

############################################################
# 2. Settings
############################################################

chunk_size <- 250000

max_plot_position <- 50

############################################################
# 3. Function to process one BAM
############################################################

get_nt_composition <- function(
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
  # Running nucleotide counts
  #
  # Rows = A/C/G/T
  # Columns = positions within excision product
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
  # Running product-length counts
  ##########################################################
  
  length_counts <- integer(0)
  
  total_reads <- 0
  
  repeat {
    
    ########################################################
    # Read next chunk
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
    # Count excision-product lengths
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
    # Running read total
    ########################################################
    
    total_reads <- total_reads + length(seqs)
    
    cat(
      "\r",
      format(total_reads, big.mark = ","),
      "reads processed"
    )
    
    ########################################################
    # Restore original R1/excision-product orientation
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
    # Count A/C/G/T at every position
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
    # Expand running matrix if needed
    ########################################################
    
    if (ncol(cm) > ncol(total_counts)) {
      
      extra_cols <- ncol(cm) - ncol(total_counts)
      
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
    # Add counts from this chunk
    ########################################################
    
    total_counts[
      ,
      seq_len(ncol(cm))
    ] <-
      total_counts[
        ,
        seq_len(ncol(cm))
      ] + cm
    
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
    format(total_reads, big.mark = ","),
    "reads\n"
  )
  
  ##########################################################
  # 4. Convert nucleotide counts to frequencies
  ##########################################################
  
  coverage_per_position <-
    colSums(total_counts)
  
  frequency <-
    sweep(
      total_counts,
      2,
      coverage_per_position,
      "/"
    )
  
  ##########################################################
  # Observed / expected
  ##########################################################
  
  obs_expected <-
    frequency / 0.25
  
  ##########################################################
  # Tidy nucleotide composition dataframe
  ##########################################################
  
  composition_result <- tibble(
    sample = sample_name,
    
    position = rep(
      seq_len(ncol(obs_expected)),
      each = 4
    ),
    
    base = rep(
      c("A", "C", "G", "T"),
      times = ncol(obs_expected)
    ),
    
    count = as.vector(total_counts),
    
    frequency = as.vector(frequency),
    
    obs_expected = as.vector(obs_expected),
    
    reads_covering_position = rep(
      coverage_per_position,
      each = 4
    )
  )
  
  ##########################################################
  # Tidy product-length dataframe
  ##########################################################
  
  length_result <- tibble(
    sample = sample_name,
    product_length = seq_along(length_counts),
    count = length_counts
  ) %>%
    filter(count > 0)
  
  ##########################################################
  # Return both
  ##########################################################
  
  return(
    list(
      composition = composition_result,
      lengths = length_result
    )
  )
}

############################################################
# 5. Run both biological replicates
############################################################

composition_list <- lapply(
  names(bam_files),
  function(sample_i) {
    
    get_nt_composition(
      bam_file = bam_files[[sample_i]],
      sample_name = sample_i,
      chunk_size = chunk_size
    )
  }
)

############################################################
# 6. Extract composition and length data
############################################################

nt_composition <- bind_rows(
  lapply(
    composition_list,
    `[[`,
    "composition"
  )
)

product_lengths <- bind_rows(
  lapply(
    composition_list,
    `[[`,
    "lengths"
  )
)

############################################################
# 7. Combine biological replicates
############################################################

############################################################
# 7. Combine biological replicates
############################################################

############################################################
# 7. Combine biological replicates
############################################################

combined_nt <- nt_composition %>%
  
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
    total_reads_at_position = sum(count),
    
    frequency = count / total_reads_at_position,
    
    # Observed / expected
    # 1 = 25%
    # 2 = 50%
    # 3 = 75%
    # 4 = 100%
    obs_expected = frequency / 0.25
  ) %>%
  
  ungroup() %>%
  
  mutate(
    base = factor(
      base,
      levels = c("A", "C", "G", "T")
    )
  )
############################################################
# 8. Combine product-length distributions
############################################################

combined_lengths <- product_lengths %>%
  
  group_by(product_length) %>%
  
  summarise(
    count = sum(count),
    .groups = "drop"
  ) %>%
  
  mutate(
    frequency = 100 * count / sum(count)
  )

############################################################
# 9. Plot data
############################################################

plot_nt <- combined_nt %>%
  filter(
    position <= max_plot_position
  )

plot_lengths <- combined_lengths %>%
  filter(
    product_length <= max_plot_position
  )

############################################################
# 10. Nucleotide colors
############################################################

base_colors <- c(
  "A" = "#45A77A",
  "C" = "#64A9D9",
  "G" = "#C17BA6",
  "T" = "#D99A2B"
)

############################################################
# 11. Top plot: product-length frequency
############################################################

p_length <- ggplot(
  plot_lengths,
  aes(
    x = product_length,
    y = frequency
  )
) +
  
  geom_col(
    width = 0.85,
    fill = "#4C8DC2"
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
    y = "Excision product frequency (%)",
    fill = "Nucleotide"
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
# 12. Bottom plot: nucleotide composition
############################################################

############################################################
# Bottom plot: nucleotide composition
# Bars diverge from expected frequency (1×)
############################################################

p_nt <- ggplot(
  plot_nt,
  aes(
    x = position,
    fill = base,
    group = base
  )
) +
  
  # Thin bars extending from 1× expectation
  geom_rect(
    aes(
      xmin = position +
        (as.numeric(base) - 2.5) * 0.22 - 0.10,
      
      xmax = position +
        (as.numeric(base) - 2.5) * 0.22 + 0.10,
      
      ymin = pmin(1, obs_expected),
      ymax = pmax(1, obs_expected)
    )
  ) +
  
  # Expected frequency: 25% = 1×
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  
  scale_fill_manual(
    values = base_colors,
    breaks = c(
      "A",
      "C",
      "G",
      "T"
    )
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
  
  scale_y_continuous(
    breaks = seq(
      0,
      3,
      by = 0.5
    ),
    labels = function(x) paste0(x, "×"),
    limits = c(0, 3.1),
    expand = expansion(
      mult = c(0, 0.02)
    )
  ) +
  
  labs(
    x = "Position within excision product (5' → 3')",
    y = "Observed / expected nucleotide frequency",
    fill = "Nucleotide"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    legend.position = "right",
    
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
# 13. Combine aligned plots
############################################################

combined_plot <-
  p_length /
  p_nt +
  plot_layout(
    heights = c(
      1,
      2.5
    )
  )

combined_plot

############################################################
# 14. Save
############################################################

dir.create(
  "xr-seq/03_output",
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  filename =
    "xr-seq/03_output/CPD_combined_length_and_nt_composition.pdf",
  plot = combined_plot,
  width = 10,
  height = 6,
  units = "in"
)
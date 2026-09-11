############################################################
# XR-seq sequence logo + excision-product length distribution
# Nucleotide composition plots (minor and major products)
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

print(
  combined_nt %>%
    filter(
      position %in% c(7, 8)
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
# 11. Build sequence-logo matrix from deviation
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
# 12. Colors used internally by ggseqlogo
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
# 13. Classify nucleotides by ±2 percentage points
#
# Expected = 25%
#
# Faded:
#   23% <= frequency <= 27%
#
# Opaque:
#   frequency < 23% OR frequency > 27%
############################################################

alpha_df <- combined_nt %>%
  
  filter(
    position <= max_plot_position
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
# 14. Top panel: excision-product length distribution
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
    fill = "grey29"
  ) +
  
  scale_x_continuous(
    limits = c(
      0.5,
      max_plot_position + 0.5
    ),
    
    # Tick at every product length
    breaks = seq(
      1,
      max_plot_position,
      by = 1
    ),
    
    # Label only odd product lengths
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
  
  labs(
    x = "Excision-product length (nt)",
    y = "Excision-product\nfrequency (%)"
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  theme(
    axis.text.x = element_text(
      size = 8
    ),
    axis.ticks.x = element_line(),
    axis.line.x = element_line(),
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 5,
      l = 5
    )
  )


############################################################
# 15. Build base sequence logo
############################################################

p_logo_base <- ggseqlogo(
  logo_mat,
  method = "custom",
  col_scheme = logo_colors
)


############################################################
# 16. Extract ggseqlogo polygon geometry
############################################################

logo_build <- ggplot_build(
  p_logo_base
)

logo_polygons <- logo_build$data[[1]]


############################################################
# 17. Determine sequence position
############################################################

logo_polygons <- logo_polygons %>%
  
  mutate(
    position = round(x)
  )


############################################################
# 18. Shift y-axis upward by 1
#
# Original deviation scale:
#
#   0 = 25%
#   1 = 50%
#   2 = 75%
#
# Displayed observed/expected scale:
#
#   1 = 25%
#   2 = 50%
#   3 = 75%
############################################################




############################################################
# 19. Match ggseqlogo fill color to nucleotide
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
# 20. Join nucleotide identity + transparency
############################################################

logo_polygons <- logo_polygons %>%
  
  mutate(
    fill_upper = toupper(fill)
  ) %>%
  
  left_join(
    color_to_base,
    by = "fill_upper"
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
      1.00
    )
  )


############################################################
# 21. Final sequence-logo plot
############################################################

############################################################
# 21. Final sequence-logo plot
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
# Transparent grey background: -0.05 to +0.05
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
# Nucleotide polygons
##########################################################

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
    "A" = "springgreen4",
    "C" = "cyan2",
    "G" = "blue1",
    "T" = "red3"
  ),
  breaks = c(
    "A",
    "C",
    "G",
    "T"
  )
) +
  
  ##########################################################
# Transparency
##########################################################

scale_alpha_identity() +
  
  ##########################################################
# Expected nucleotide frequency = 25%
##########################################################

geom_hline(
  yintercept = 0,
  linetype = "dashed",
  linewidth = 0.5,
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
# Y axis
##########################################################

scale_y_continuous(
  limits = c(
    -2.1,
    2.1
  ),
  breaks = c(
    -2,
    -1,
    0,
    1,
    2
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
  y = "Observed / expected - 1",
  fill = "Nucleotide"
) +
  
  ##########################################################
# Theme
##########################################################

theme_classic(
  base_size = 14
) +
  
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    axis.title.x = element_blank(),
    legend.position = "none",
    plot.margin = margin(
      t = 0,
      r = 5,
      b = 5,
      l = 5
    )
  )

############################################################
# 22. Combine panels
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
# 23. Show
############################################################

logo_combined_plot


############################################################
# 24. Save
############################################################

dir.create(
  "xr-seq/03_output",
  recursive = TRUE,
  showWarnings = FALSE
)


ggsave(
  filename =
    "xr-seq/03_output/CPD_combined_length_and_sequence_logo_2pct.pdf",
  plot = logo_combined_plot,
  width = 9,
  height = 7,
  units = "in"
)

############################################################
# Nucleotide composition by excision-product length
############################################################

get_length_composition <- function(
    bam_file,
    sample_name,
    chunk_size = 250000
) {
  
  cat("\nProcessing composition by length:", sample_name, "\n")
  
  bf <- BamFile(
    bam_file,
    yieldSize = chunk_size
  )
  
  open(bf)
  on.exit(close(bf), add = TRUE)
  
  composition_list <- list()
  chunk_number <- 0
  
  repeat {
    
    bam <- scanBam(
      bf,
      param = ScanBamParam(
        what = c("seq", "flag"),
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
    
    # Restore original R1 / excision-product orientation
    reverse_reads <- bitwAnd(flags, 16) != 0
    
    if (any(reverse_reads)) {
      seqs[reverse_reads] <-
        reverseComplement(seqs[reverse_reads])
    }
    
    read_lengths <- width(seqs)
    
    # Split sequences by exact product length
    length_groups <- split(
      seq_along(seqs),
      read_lengths
    )
    
    chunk_number <- chunk_number + 1
    
    for (current_length in names(length_groups)) {
      
      idx <- length_groups[[current_length]]
      
      current_seqs <- seqs[idx]
      
      cm <- consensusMatrix(
        current_seqs,
        as.prob = FALSE,
        baseOnly = TRUE
      )
      
      cm <- cm[
        c("A", "C", "G", "T"),
        ,
        drop = FALSE
      ]
      
      current_df <- tibble(
        sample = sample_name,
        product_length = as.integer(current_length),
        position = rep(
          seq_len(ncol(cm)),
          each = 4
        ),
        base = rep(
          c("A", "C", "G", "T"),
          times = ncol(cm)
        ),
        count = as.vector(cm)
      )
      
      composition_list[[
        length(composition_list) + 1
      ]] <- current_df
    }
    
    cat(
      "\rChunk",
      chunk_number,
      "-",
      format(length(seqs), big.mark = ","),
      "reads"
    )
  }
  
  cat("\nFinished:", sample_name, "\n")
  
  bind_rows(composition_list)
}

length_composition_results <- lapply(
  names(bam_files),
  function(sample_i) {
    
    get_length_composition(
      bam_file = bam_files[[sample_i]],
      sample_name = sample_i,
      chunk_size = chunk_size
    )
  }
)

length_composition_raw <- bind_rows(
  length_composition_results
)

#Sum counts
length_composition <- length_composition_raw %>%
  
  group_by(
    product_length,
    position,
    base
  ) %>%
  
  summarise(
    count = sum(count),
    .groups = "drop"
  ) %>%
  
  group_by(
    product_length,
    position
  ) %>%
  
  mutate(
    total_count = sum(count),
    frequency = 100 * count / total_count
  ) %>%
  
  ungroup()


### Plot 20-32 nt
composition_20_32 <- length_composition %>%
  filter(
    product_length >= 20,
    product_length <= 32
  ) %>%
  mutate(
    base = factor(
      base,
      levels = c("T", "C", "A", "G")
    )
  )

p_comp_20_32 <- ggplot(
  composition_20_32,
  aes(
    x = position,
    y = frequency,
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
    breaks = c(
      "G",
      "A",
      "C",
      "T"
    ),
    name = "Base"
  ) +
  
  scale_y_continuous(
    limits = c(0, 100.5),   # small buffer instead of exactly 100
    breaks = c(0, 50, 100),
    expand = c(0, 0)
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 50, by = 10),
    expand = c(0, 0)
  ) +
  
  labs(
    x = "Position",
    y = "Nucleotide frequency (% of total)"
  ) +
  
  theme_bw(
    base_size = 13
  ) +
  
  theme(
    panel.grid = element_blank(),
    strip.text.y = element_text(
      angle = 0
    ),
    axis.text.y = element_text(size = 6),
    legend.position = "right"
  )

p_comp_20_32


ggsave(
  filename = "xr-seq/03_output/p_comp_20_32.pdf",
  plot = p_comp_20_32,
  device = cairo_pdf,
  width = 4,
  height = 3.5,   # adjust to fit however many length-facets are in this range
  units = "in"
)


##### Plot lengths 33-50 ######
composition_33_50 <- length_composition %>%
  filter(
    product_length >= 33,
    product_length <= 50
  ) %>%
  mutate(
    base = factor(
      base,
      levels = c("T", "C", "A", "G")
    )
  )

p_comp_33_50 <- ggplot(
  composition_33_50,
  aes(
    x = position,
    y = frequency,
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
    breaks = c(
      "G",
      "A",
      "C",
      "T"
    ),
    name = "Base"
  ) +
  
  scale_y_continuous(
    limits = c(0, 100.5),   # small buffer instead of exactly 100
    breaks = c(0, 100),
    expand = c(0, 0)
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 50, by = 10),
    expand = c(0, 0)
  ) +
  
  labs(
    x = "Position",
    y = "Nucleotide frequency (% of total)"
  ) +
  
  theme_bw(
    base_size = 13
  ) +
  
  theme(
    panel.grid = element_blank(),
    strip.text.y = element_text(
      angle = 0, size = 5
    ),
    axis.text.y = element_text(size = 4),
    axis.ticks.y = element_line(linewidth = 0.2),
    legend.position = "right"
  )

p_comp_33_50

ggsave(
  filename = "xr-seq/03_output/p_comp_33_50.pdf",
  plot = p_comp_33_50,
  device = cairo_pdf,
  width = 4,
  height = 3.5,   # adjust to fit however many length-facets are in this range
  units = "in"
)


####### Histograms to visualize distance from 5' and 3' ends #######
############################################################
# Dipyrimidine frequency by position across all reads
############################################################

get_dipyrimidine_frequency_by_position <- function(
    bam_file,
    sample_name,
    chunk_size = 250000,
    max_position = 50
) {
  
  cat("\nProcessing:", sample_name, "\n")
  
  bf <- BamFile(
    bam_file,
    yieldSize = chunk_size
  )
  
  open(bf)
  on.exit(close(bf), add = TRUE)
  
  dipyr_counts <- integer(max_position)
  coverage_counts <- integer(max_position)
  
  total_reads <- 0
  
  repeat {
    
    bam <- scanBam(
      bf,
      param = ScanBamParam(
        what = c("seq", "flag"),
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
    
    # Restore original R1 / excision-product orientation
    reverse_reads <- bitwAnd(flags, 16) != 0
    
    if (any(reverse_reads)) {
      seqs[reverse_reads] <-
        reverseComplement(seqs[reverse_reads])
    }
    
    seq_char <- as.character(seqs)
    read_lengths <- width(seqs)
    
    for (pos in seq_len(max_position - 1)) {
      
      # Only reads long enough to contain a dinucleotide
      # beginning at this position
      keep <- read_lengths >= (pos + 1)
      
      if (!any(keep)) {
        next
      }
      
      dinuc <- substr(
        seq_char[keep],
        pos,
        pos + 1
      )
      
      coverage_counts[pos] <-
        coverage_counts[pos] + length(dinuc)
      
      dipyr_counts[pos] <-
        dipyr_counts[pos] +
        sum(dinuc %in% c("TT", "TC", "CT", "CC"))
    }
    
    total_reads <- total_reads + length(seqs)
    
    cat(
      "\r",
      format(total_reads, big.mark = ","),
      "reads processed"
    )
  }
  
  cat("\nFinished:", sample_name, "\n")
  
  tibble(
    sample = sample_name,
    position = seq_len(max_position),
    dipyr_count = dipyr_counts,
    coverage = coverage_counts,
    frequency = dipyr_count / coverage
  ) %>%
    filter(
      coverage > 0
    )
}

### Run on BAMS ######
dipyr_freq_results <- lapply(
  names(bam_files),
  function(sample_i) {
    
    get_dipyrimidine_frequency_by_position(
      bam_file = bam_files[[sample_i]],
      sample_name = sample_i,
      chunk_size = chunk_size,
      max_position = 50
    )
  }
)

dipyr_freq_raw <- bind_rows(
  dipyr_freq_results
)

dipyr_freq_combined <- dipyr_freq_raw %>%
  group_by(position) %>%
  summarise(
    dipyr_count = sum(dipyr_count),
    coverage = sum(coverage),
    .groups = "drop"
  ) %>%
  mutate(
    frequency = dipyr_count / coverage,
    percent = 100 * frequency
  )

# Identify first dipyrimidine with >50% frequency
first_enriched_dipyr <- dipyr_freq_combined %>%
  filter(
    frequency > 0.50
  ) %>%
  slice_min(
    position,
    n = 1
  )

first_enriched_dipyr

p_dipyr_freq <- ggplot(
  dipyr_freq_combined,
  aes(
    x = position,
    y = percent
  )
) +
  
  geom_col(
    width = 0.85,
    fill = "grey29"
  ) +
  
  geom_hline(
    yintercept = 50,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  
  scale_x_continuous(
    breaks = seq(1, 50, by = 2)
  ) +
  
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 25),
    expand = c(0, 0)
  ) +
  
  labs(
    x = "Dipyrimidine start position",
    y = "Reads containing a\ndipyrimidine (%)"
  ) +
  
  theme_classic(
    base_size = 14
  )

p_dipyr_freq

############################################################
# Incision distances relative to enriched dipyrimidine
############################################################

enriched_start <- first_enriched_dipyr$position[[1]]
enriched_end   <- enriched_start + 1

cat(
  "Enriched dipyrimidine spans positions",
  enriched_start,
  "to",
  enriched_end,
  "\n"
)

############################################################
# 5' incision distance
############################################################

distance_5prime <- enriched_start - 1


############################################################
# 3' incision distance for each product length
############################################################

incision_3prime <- combined_lengths %>%
  mutate(
    distance = product_length - enriched_end
  ) %>%
  filter(
    distance >= 0
  ) %>%
  mutate(
    frequency = 100 * count / sum(count)
  )

### Build and plot 5' distribution ######
incision_5prime <- tibble(
  distance = distance_5prime,
  count = sum(combined_lengths$count),
  frequency = 100
)

p_5prime <- ggplot(
  incision_5prime,
  aes(
    x = distance,
    y = frequency
  )
) +
  geom_col(
    width = 0.85,
    fill = "firebrick4"
  ) +
  scale_x_continuous(
    limits = c(0, 50),
    breaks = seq(0, 50, by = 5),
    expand = expansion(mult = c(0, 0.015))
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20),
    expand = c(0, 0)
  ) +
  labs(
    x = "5' incision distance from dipyrimidine (nt)",
    y = "Excision-product frequency (%)"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    axis.title.y = element_text(size = 18),
    axis.text.y  = element_text(size = 16),
    axis.title.x = element_text(size = 18),
    axis.text.x  = element_text(size = 16)
  )

p_5prime


### Plot 3' distribution ####
p_3prime <- ggplot(
  incision_3prime,
  aes(
    x = distance,
    y = frequency
  )
) +
  geom_col(
    width = 0.85,
    fill = "darkgreen"
  ) +
  scale_x_continuous(
    limits = c(0, 50),
    breaks = seq(0, 50, by = 5),
    expand = expansion(mult = c(0, 0.015))
  ) +
  scale_y_continuous(
    limits = c(0, 10),
    breaks = seq(0, 10, by = 2),
    expand = c(0, 0)
  ) +
  labs(
    x = "3' incision distance from dipyrimidine (nt)",
    y = "Excision-product frequency (%)"
  ) +
  theme_classic(
    base_size = 14
  ) + 
  theme(
    axis.title.y = element_text(size = 18),
    axis.text.y  = element_text(size = 16),
    axis.title.x = element_text(size = 18),
    axis.text.x  = element_text(size = 16)
  )

p_3prime


ggsave(
  "xr-seq/03_output/CPD_5prime_incision_distance.pdf",
  plot = p_5prime,
  width = 7,
  height = 5,
  units = "in"
)

ggsave(
  "xr-seq/03_output/CPD_3prime_incision_distance.pdf",
  plot = p_3prime,
  width = 7,
  height = 5,
  units = "in"
)

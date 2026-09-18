# XR-seq R1 processing and quantitative QC workflow

This repository contains the code used to process XR-seq sequencing reads and
generate the quantitative read-length and nucleotide-composition data used in
the associated manuscript.

## Sequencing design

The libraries were sequenced as paired-end reads. **Only R1 was used for the
analysis in this repository.** R2 is retained as part of the original raw
sequencing dataset but is not analyzed by this workflow.

For a public sequencing-data deposition, submit the complete paired-end raw
FASTQ set (R1 and R2). In the GEO/SRA metadata, state explicitly that only R1
was used for the analyses reported in the manuscript.

## Recommended deposited files

### Raw data

Per sample:

```text
sample_R1.fastq.gz
sample_R2.fastq.gz
```

### Processed data

The quantitative files directly underlying the analyses/plots are:

```text
sample_read_length_distribution.tsv
sample_monomer_tidy.tsv
sample_monomer_summary.tsv
```

`sample_monomer_hr.tsv` is a human-readable alternate representation of the
same nucleotide-composition information and does not need to be deposited if
`sample_monomer_tidy.tsv` is provided.

BAM, SAM, and BED files are alignment/intermediate files in this workflow and
are not the primary processed-data products.

Replace this section with the final accession once assigned:

- GEO accession: **[GSE/TBD]**
- SRA accession: **[SRP/TBD]**
- Code release/DOI: **[GitHub release or Zenodo DOI/TBD]**

## Workflow

For each R1 FASTQ file, `xrseq_slurm_pipeline.sh`:

1. runs FastQC;
2. collapses exact raw R1 sequences with `fastx_collapser` before UMI/adapter
   removal;
3. removes the UMI-containing adapter with cutadapt;
4. aligns the resulting insert sequences to the reference genome with Bowtie2
   using `--very-sensitive`;
5. creates a coordinate-sorted BAM and mapped-read BED as intermediates;
6. retrieves strand-aware genomic sequences for all mapped reads;
7. calculates the mapped-read length distribution;
8. calculates position-wise A/T/G/C composition ("monomer analysis") for the
   requested read-length range.

No BigWig/bedGraph coverage files are generated because they were not used in
the manuscript analysis represented by this repository.

## Adapter sequence

The UMI-containing adapter removed by cutadapt is:

```text
GGCTCAGTTCGTATGAGTGCCGNNNNNNNNTGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC
```

The workflow uses:

```text
-O 30
--discard-untrimmed
-m 1
```

## Installation

```bash
mamba env create -f environment.yml
conda activate xrseq-r1
```

SLURM (`sbatch`) is supplied by the HPC cluster.

For the final release, record the exact software versions used for the
manuscript analysis.

## Example run

```bash
bash xrseq_slurm_pipeline.sh \
  --sample-dir /path/to/fastq \
  --bowtie2-index /path/to/reference/index_prefix \
  --genome /path/to/reference/reference.fa \
  --mon-min 18 \
  --mon-max 50
```

The default input pattern is:

```text
*_R1*.fastq.gz
```

so R2 files are intentionally ignored.

## Quantitative outputs

### Read-length distribution

For each sample:

```text
sample_read_length_distribution.tsv
```

Columns:

```text
length    count
```

The table is calculated from all mapped reads.

### Monomer analysis

For each sample:

```text
sample_monomer_tidy.tsv
```

Columns:

```text
length    position    nucleotide    count    total    fraction
```

`position` is 1-based. The sequence is obtained from the mapped genomic
interval using `bedtools getfasta -s`, so strand is respected.

Reads containing non-ATGC symbols are skipped.

The companion:

```text
sample_monomer_summary.tsv
```

contains the number of analyzed reads at each read length.

## Intermediate files

The following are retained under `work/` for traceability but are not the final
quantitative products:

```text
*_rawcollapsed.fasta
*_UMIdedup_insertonly.fasta
*_UMIdedup_insertonly.sam
*_trimmed_sorted.bam
*_trimmed_sorted.bed
*.fa
```

Because these intermediates can be regenerated from the raw FASTQ files using
the code and reference genome, they should not normally be committed to GitHub.

## Manuscript Methods wording

A concise version that can be adapted for the Methods section is:

> Paired-end libraries were sequenced, but only R1 reads were used for the
> analyses described here. Exact R1 sequences were first collapsed before
> removal of the UMI-containing adapter. Adapter-containing reads were trimmed
> with cutadapt and aligned to the reference genome with Bowtie2 using the
> `--very-sensitive` preset. Read-length distributions were calculated from all
> mapped reads. For nucleotide-composition analysis, strand-aware genomic
> sequences corresponding to mapped reads were retrieved and the fraction of
> each nucleotide at each read position was calculated separately by read
> length.

Add the exact reference-genome name/build and software versions used in the
final manuscript.

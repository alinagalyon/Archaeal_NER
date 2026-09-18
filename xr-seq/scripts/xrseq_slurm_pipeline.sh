#!/usr/bin/env bash
set -euo pipefail

# XR-seq R1 processing pipeline for SLURM
#
# Libraries may have been sequenced as paired-end, but this workflow
# intentionally analyzes only R1. R2 is not used.
#
# Workflow:
#   1. FastQC on R1
#   2. Collapse exact raw R1 sequences (insert + UMI + adapter)
#   3. Remove the UMI-containing adapter with cutadapt
#   4. Align insert sequences with Bowtie2
#   5. Convert mapped alignments to BED
#   6. Recover strand-aware genomic sequences from all mapped reads
#   7. Calculate read-length distribution from all mapped reads
#   8. Perform monomer analysis on all mapped reads
#
# BAM and BED files are pipeline intermediates. They are retained in WORK_DIR
# but are not intended as the primary processed-data products for GEO.

usage() {
    cat <<'EOF'
Usage:
  bash xrseq_slurm_pipeline.sh \
    --sample-dir /path/to/fastq \
    --bowtie2-index /path/to/bowtie2/index_prefix \
    --genome /path/to/reference.fa \
    [options]

Required:
  -d, --sample-dir DIR          Directory containing R1 FASTQ files.
  -b, --bowtie2-index PREFIX   Bowtie2 index prefix.
  -g, --genome FASTA           Reference genome FASTA.

Options:
      --r1-glob GLOB           Pattern used to identify R1 files.
                               Default: *_R1*.fastq.gz
      --mon-min INT            Minimum read length included in monomer analysis.
                               Default: 18
      --mon-max INT            Maximum read length included in monomer analysis.
                               Default: 50
      --results-dir DIR        Final quantitative output directory.
                               Default: results
      --work-dir DIR           Intermediate-file directory. Default: work
      --monomer-script FILE    Path to monomer_analysis.py.
                               Default: script directory/monomer_analysis.py
      --no-prompt              Submit jobs without interactive confirmation.
  -h, --help                   Show this help message.

Required software:
  SLURM/sbatch, FastQC, fastx_collapser, cutadapt, Bowtie2, samtools,
  bedtools, Python 3, and Biopython.
EOF
}

SAMPLE_DIR=""
BOWTIE2_INDEX=""
GENOME_FASTA=""
R1_GLOB="*_R1*.fastq.gz"
MON_MIN=18
MON_MAX=50
RESULTS_DIR="results"
WORK_DIR="work"
NO_PROMPT="false"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MONOMER_SCRIPT="${SCRIPT_DIR}/monomer_analysis.py"

while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help)
            usage
            exit 0
            ;;
        -d|--sample-dir|--dir)
            SAMPLE_DIR="$2"
            shift 2
            ;;
        -b|--bowtie2-index|--bowtie2index)
            BOWTIE2_INDEX="$2"
            shift 2
            ;;
        -g|--genome)
            GENOME_FASTA="$2"
            shift 2
            ;;
        --r1-glob)
            R1_GLOB="$2"
            shift 2
            ;;
        --mon-min|--mon_min)
            MON_MIN="$2"
            shift 2
            ;;
        --mon-max|--mon_max)
            MON_MAX="$2"
            shift 2
            ;;
        --results-dir)
            RESULTS_DIR="$2"
            shift 2
            ;;
        --work-dir)
            WORK_DIR="$2"
            shift 2
            ;;
        --monomer-script)
            MONOMER_SCRIPT="$2"
            shift 2
            ;;
        --no-prompt)
            NO_PROMPT="true"
            shift
            ;;
        *)
            echo "ERROR: Unrecognized argument: $1" >&2
            usage
            exit 1
            ;;
    esac
done

if [[ -z "$SAMPLE_DIR" || -z "$BOWTIE2_INDEX" || -z "$GENOME_FASTA" ]]; then
    echo "ERROR: --sample-dir, --bowtie2-index, and --genome are required." >&2
    usage
    exit 1
fi

if [[ ! -d "$SAMPLE_DIR" ]]; then
    echo "ERROR: Sample directory does not exist: $SAMPLE_DIR" >&2
    exit 1
fi

if [[ ! -f "$GENOME_FASTA" ]]; then
    echo "ERROR: Genome FASTA does not exist: $GENOME_FASTA" >&2
    exit 1
fi

if [[ ! -f "$MONOMER_SCRIPT" ]]; then
    echo "ERROR: Monomer-analysis script does not exist: $MONOMER_SCRIPT" >&2
    exit 1
fi

if ! [[ "$MON_MIN" =~ ^[0-9]+$ && "$MON_MAX" =~ ^[0-9]+$ ]]; then
    echo "ERROR: --mon-min and --mon-max must be non-negative integers." >&2
    exit 1
fi

if (( MON_MIN > MON_MAX )); then
    echo "ERROR: --mon-min must be <= --mon-max." >&2
    exit 1
fi

for exe in sbatch fastqc fastx_collapser cutadapt bowtie2 samtools bedtools python3; do
    if ! command -v "$exe" >/dev/null 2>&1; then
        echo "ERROR: Required executable not found in PATH: $exe" >&2
        exit 1
    fi
done

mkdir -p "$RESULTS_DIR" "$RESULTS_DIR/fastqc" "$RESULTS_DIR/logs" "$WORK_DIR"

# bedtools getfasta works most reliably with an indexed reference.
if [[ ! -f "${GENOME_FASTA}.fai" ]]; then
    echo "Reference FASTA index not found. Creating: ${GENOME_FASTA}.fai"
    samtools faidx "$GENOME_FASTA"
fi

# Record exact invocation and key analysis settings.
{
    date -Is
    printf 'Command: '
    printf '%q ' "$0" "$@"
    printf '\n'
    echo "R1 glob: ${R1_GLOB}"
    echo "Monomer-analysis range: ${MON_MIN}-${MON_MAX} nt"
    echo "R2 reads are not analyzed."
} > "${RESULTS_DIR}/command_log.txt"

mapfile -t R1_FILES < <(
    find "$SAMPLE_DIR" -maxdepth 1 -type f -name "$R1_GLOB" -print | sort
)

if (( ${#R1_FILES[@]} == 0 )); then
    echo "ERROR: No R1 files matched '${R1_GLOB}' in ${SAMPLE_DIR}" >&2
    exit 1
fi

sample_name_from_r1() {
    local file="$1"
    local stem
    stem="$(basename "$file" .fastq.gz)"
    stem="${stem%_R1_001}"
    stem="${stem%_R1}"
    printf '%s\n' "$stem"
}

echo "R1 files to be processed:"
for r1 in "${R1_FILES[@]}"; do
    echo "  $(basename "$r1")"
done
echo
echo "R2 files, if present, are intentionally not processed."

if [[ "$NO_PROMPT" != "true" ]]; then
    read -r -p "Press Enter to submit the SLURM jobs, or Ctrl-C to stop. "
fi

MANIFEST="${RESULTS_DIR}/output_manifest.tsv"
printf "sample\tr1_fastq\tread_length_distribution\tmonomer_tidy\tmonomer_summary\n" > "$MANIFEST"

# UMI-containing adapter used in the original analysis.
ADAPTER="GGCTCAGTTCGTATGAGTGCCGNNNNNNNNTGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC"

for R1 in "${R1_FILES[@]}"; do
    SAMPLE="$(sample_name_from_r1 "$R1")"

    echo "Submitting XR-seq R1 workflow for: ${SAMPLE}"

    RAW_COLLAPSED="${WORK_DIR}/${SAMPLE}_rawcollapsed.fasta"
    INSERT_FASTA="${WORK_DIR}/${SAMPLE}_UMIdedup_insertonly.fasta"
    SAM="${WORK_DIR}/${SAMPLE}_UMIdedup_insertonly.sam"
    BAM="${WORK_DIR}/${SAMPLE}_trimmed_sorted.bam"
    BED="${WORK_DIR}/${SAMPLE}_trimmed_sorted.bed"
    ALL_FASTA="${WORK_DIR}/${SAMPLE}.fa"

    # Independent FastQC job.
    sbatch \
        --job-name="${SAMPLE}_fastqc" \
        --output="${RESULTS_DIR}/logs/slurm-%j-${SAMPLE}-fastqc.out" \
        --wrap="fastqc --outdir '${RESULTS_DIR}/fastqc' '${R1}'" >/dev/null

    # 1. Collapse exact raw R1 sequences BEFORE UMI/adapter removal.
    jid1=$(sbatch --parsable \
        --mem=256g \
        -t 5-00:00:00 \
        --job-name="${SAMPLE}_rawcollapse" \
        --output="${RESULTS_DIR}/logs/slurm-%j-${SAMPLE}-rawcollapse.out" \
        --wrap="zcat '${R1}' | fastx_collapser -v -Q33 -o '${RAW_COLLAPSED}'")

    # 2. Remove the UMI-containing adapter.
    # Reads without the required adapter match are discarded.
    jid2=$(sbatch --parsable \
        --dependency=afterok:${jid1} \
        --mem=64g \
        -t 5-00:00:00 \
        --job-name="${SAMPLE}_cutUMIadapter" \
        --output="${RESULTS_DIR}/logs/slurm-%j-${SAMPLE}-cutUMIadapter.out" \
        --wrap="cutadapt \
            -a '${ADAPTER}' \
            -O 30 \
            --discard-untrimmed \
            -m 1 \
            -o '${INSERT_FASTA}' \
            '${RAW_COLLAPSED}' \
            > '${RESULTS_DIR}/${SAMPLE}_cutUMIadapter.log'")

    # 3. Align insert-only FASTA.
    jid3=$(sbatch --parsable \
        --dependency=afterok:${jid2} \
        --mem=128g \
        -t 1-00:00:00 \
        --job-name="${SAMPLE}_bowtie2" \
        --output="${RESULTS_DIR}/logs/slurm-%j-${SAMPLE}-bowtie2.out" \
        --wrap="bowtie2 \
            -x '${BOWTIE2_INDEX}' \
            -f '${INSERT_FASTA}' \
            -S '${SAM}' \
            --very-sensitive \
            2> '${RESULTS_DIR}/${SAMPLE}_bowtie2_alignment.log'")

    # 4. SAM -> coordinate-sorted BAM.
    jid4=$(sbatch --parsable \
        --dependency=afterok:${jid3} \
        --mem=64g \
        -t 1-00:00:00 \
        --job-name="${SAMPLE}_samtools_sort" \
        --output="${RESULTS_DIR}/logs/slurm-%j-${SAMPLE}-samtools_sort.out" \
        --wrap="samtools sort -o '${BAM}' '${SAM}'")

    # 5. BAM -> BED (mapped alignments).
    jid5=$(sbatch --parsable \
        --dependency=afterok:${jid4} \
        --mem=16g \
        -t 1-00:00:00 \
        --job-name="${SAMPLE}_bamtobed" \
        --output="${RESULTS_DIR}/logs/slurm-%j-${SAMPLE}-bamtobed.out" \
        --wrap="bedtools bamtobed -i '${BAM}' > '${BED}'")

    # 6. Recover strand-aware genomic sequence for ALL mapped reads.
    jid6=$(sbatch --parsable \
        --dependency=afterok:${jid5} \
        --mem=16g \
        -t 1-00:00:00 \
        --job-name="${SAMPLE}_getfasta_all" \
        --output="${RESULTS_DIR}/logs/slurm-%j-${SAMPLE}-getfasta_all.out" \
        --wrap="bedtools getfasta \
            -s \
            -fi '${GENOME_FASTA}' \
            -bed '${BED}' \
            -fo '${ALL_FASTA}'")

    # 7. Read-length distribution from ALL mapped reads.
    jid7=$(sbatch --parsable \
        --dependency=afterok:${jid5} \
        --mem=8g \
        -t 1-00:00:00 \
        --job-name="${SAMPLE}_length_dist" \
        --output="${RESULTS_DIR}/logs/slurm-%j-${SAMPLE}-length_dist.out" \
        --wrap="awk '{print \$3-\$2}' '${BED}' | \
            sort -k1,1n | \
            uniq -c | \
            awk 'BEGIN{OFS=\"\t\"; print \"length\",\"count\"} {print \$2,\$1}' \
            > '${RESULTS_DIR}/${SAMPLE}_read_length_distribution.tsv'")

    # 8. Monomer analysis from ALL mapped-read FASTA sequences.
    jid8=$(sbatch --parsable \
        --dependency=afterok:${jid6} \
        --mem=16g \
        -t 1-00:00:00 \
        --job-name="${SAMPLE}_monomer" \
        --output="${RESULTS_DIR}/logs/slurm-%j-${SAMPLE}-monomer.out" \
        --wrap="python3 '${MONOMER_SCRIPT}' \
            --input-fasta '${ALL_FASTA}' \
            --sample-name '${SAMPLE}' \
            --output-dir '${RESULTS_DIR}' \
            --mon-min '${MON_MIN}' \
            --mon-max '${MON_MAX}'")

    printf "%s\t%s\t%s\t%s\t%s\n" \
        "$SAMPLE" \
        "$R1" \
        "${RESULTS_DIR}/${SAMPLE}_read_length_distribution.tsv" \
        "${RESULTS_DIR}/${SAMPLE}_monomer_tidy.tsv" \
        "${RESULTS_DIR}/${SAMPLE}_monomer_summary.tsv" \
        >> "$MANIFEST"

    echo "  raw collapse:      ${jid1}"
    echo "  adapter trimming:  ${jid2}"
    echo "  Bowtie2:           ${jid3}"
    echo "  BAM -> BED:        ${jid5}"
    echo "  mapped FASTA:      ${jid6}"
    echo "  read-length table: ${jid7}"
    echo "  monomer analysis:  ${jid8}"
    echo
done

echo "All jobs submitted."
echo "Expected quantitative outputs are listed in: ${MANIFEST}"

#!/usr/bin/env python3
"""
Position-wise nucleotide composition ("monomer") analysis for XR-seq reads.

The input FASTA contains strand-aware genomic sequences recovered from mapped
reads. For every requested read length and 1-based read position, the script
reports A/T/G/C counts and fractions.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO


BASES = ("A", "T", "G", "C")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Calculate position-wise nucleotide composition by read length."
    )
    parser.add_argument(
        "--input-fasta",
        required=True,
        type=Path,
        help="FASTA containing mapped-read genomic sequences.",
    )
    parser.add_argument(
        "-s",
        "--sample-name",
        required=True,
        help="Sample name used in output filenames.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results"),
        help="Output directory. Default: results",
    )
    parser.add_argument(
        "--mon-min",
        "--mon_min",
        dest="mon_min",
        type=int,
        default=18,
        help="Minimum read length included. Default: 18",
    )
    parser.add_argument(
        "--mon-max",
        "--mon_max",
        dest="mon_max",
        type=int,
        default=50,
        help="Maximum read length included. Default: 50",
    )
    return parser.parse_args()


def monomer_analysis(
    fasta: Path,
    sample_name: str,
    output_dir: Path,
    mon_min: int,
    mon_max: int,
) -> None:
    if mon_min > mon_max:
        raise ValueError("--mon-min must be <= --mon-max")
    if not fasta.is_file():
        raise FileNotFoundError(f"Input FASTA not found: {fasta}")

    desired_lengths = set(range(mon_min, mon_max + 1))
    output_dir.mkdir(parents=True, exist_ok=True)

    counts = defaultdict(lambda: defaultdict(Counter))
    reads_per_length = Counter()
    skipped_ambiguous = 0

    for entry in SeqIO.parse(str(fasta), "fasta"):
        seq = str(entry.seq).upper()
        length = len(seq)

        if length not in desired_lengths:
            continue

        if any(base not in BASES for base in seq):
            skipped_ambiguous += 1
            continue

        reads_per_length[length] += 1
        for position, base in enumerate(seq, start=1):
            counts[length][position][base] += 1

    tidy_path = output_dir / f"{sample_name}_monomer_tidy.tsv"
    with tidy_path.open("w") as handle:
        handle.write("length\tposition\tnucleotide\tcount\ttotal\tfraction\n")
        for length in range(mon_min, mon_max + 1):
            for position in range(1, length + 1):
                total = sum(counts[length][position][base] for base in BASES)
                for base in BASES:
                    count = counts[length][position][base]
                    fraction = count / total if total else 0.0
                    handle.write(
                        f"{length}\t{position}\t{base}\t"
                        f"{count}\t{total}\t{fraction:.10g}\n"
                    )

    human_path = output_dir / f"{sample_name}_monomer_hr.tsv"
    with human_path.open("w") as handle:
        for length in range(mon_min, mon_max + 1):
            handle.write(f"# length={length}\treads={reads_per_length[length]}\n")
            handle.write("position\tA\tT\tG\tC\n")
            for position in range(1, length + 1):
                total = sum(counts[length][position][base] for base in BASES)
                fractions = [
                    counts[length][position][base] / total if total else 0.0
                    for base in BASES
                ]
                handle.write(
                    f"{position}\t" + "\t".join(f"{x:.10g}" for x in fractions) + "\n"
                )
            handle.write("\n")

    summary_path = output_dir / f"{sample_name}_monomer_summary.tsv"
    with summary_path.open("w") as handle:
        handle.write("length\treads\n")
        for length in range(mon_min, mon_max + 1):
            handle.write(f"{length}\t{reads_per_length[length]}\n")

    print(f"Sample: {sample_name}")
    print(f"Input FASTA: {fasta}")
    print(f"Length range: {mon_min}-{mon_max} nt")
    print(f"Skipped reads containing non-ATGC symbols: {skipped_ambiguous}")
    print(f"Wrote: {tidy_path}")
    print(f"Wrote: {human_path}")
    print(f"Wrote: {summary_path}")


def main() -> None:
    args = parse_args()
    monomer_analysis(
        fasta=args.input_fasta,
        sample_name=args.sample_name,
        output_dir=args.output_dir,
        mon_min=args.mon_min,
        mon_max=args.mon_max,
    )


if __name__ == "__main__":
    main()

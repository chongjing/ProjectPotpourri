"""Summarize exact, full-length protein sequence matches within each locus."""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path


def summarize(panel_path, table_path):
    panel = panel_path.read_text().splitlines()
    expected = set(panel)
    if not panel or len(expected) != len(panel) or any(not run.strip() for run in panel):
        raise ValueError("Expected one unique, nonempty sample identifier per panel line")

    with table_path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, [])
        if (len(header) < 2 or header[0] != "SampleName" or
                len(set(header)) != len(header) or not all(header)):
            raise ValueError("Expected SampleName followed by distinct locus columns")

        counts = {locus: Counter() for locus in header[1:]}
        observed = set()
        for line, row in enumerate(reader, start=2):
            if len(row) != len(header):
                raise ValueError(f"Line {line} has {len(row)} fields, expected {len(header)}")
            sample, *sequences = row
            if sample not in expected or sample in observed:
                raise ValueError(f"Unexpected or duplicate sample on line {line}: {sample}")
            observed.add(sample)
            for locus, sequence in zip(counts, sequences):
                if not sequence or set(sequence).difference("ACDEFGHIKLMNPQRSTVWY"):
                    raise ValueError(f"Missing or nonstandard amino acid for {sample}, {locus}")
                counts[locus][sequence] += 1

    if observed != expected:
        raise ValueError(f"Missing {len(expected - observed)} panel samples")
    return counts, len(panel)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path, help="one sample identifier per line")
    parser.add_argument("table", type=Path, help="tab-separated protein sequence table")
    args = parser.parse_args()
    try:
        counts, total = summarize(args.panel, args.table)
    except (ValueError, OSError, csv.Error) as error:
        parser.exit(1, f"{error}\n")

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["locus", "isolates_per_haplotype", "number_of_haplotypes", "percent_each"])
    for locus, by_sequence in counts.items():
        for size, number in sorted(Counter(by_sequence.values()).items(), reverse=True):
            writer.writerow([locus, size, number, f"{100 * size / total:.2f}"])


if __name__ == "__main__":
    main()

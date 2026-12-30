"""Write the 124 analysed SRA run accessions from the adapted project workbook."""

import argparse
import re
from collections import Counter
from pathlib import Path

from openpyxl import load_workbook


def read_panel(workbook):
    sheet = workbook["Supplementary Data 1"]
    rows = sheet.values
    header = next((row for row in rows if row[0] == "Isolate Name"), None)
    if not header or (header[1], header[7]) != ("NCBI ACCESSION #", "NCBI ACCESSION #"):
        raise ValueError("Expected run accessions in column B and studies in column H")

    runs = []
    isolates = set()
    studies = Counter()
    excluded = []
    for row in rows:
        if not any(value is not None for value in row):
            continue
        isolate, run, study = (str(row[i] or "").strip() for i in (0, 1, 7))
        if run == "SRR2153104":
            excluded.append(isolate)
            continue
        if not re.fullmatch(r"SRR[0-9]+", run) or not isolate or isolate in isolates:
            raise ValueError(f"Invalid run or repeated/missing isolate: {run}, {isolate}")
        runs.append(run)
        isolates.add(isolate)
        studies[study] += 1

    if excluded != ["T3-16"] or studies != {"PRJNA625429": 104, "SRP062198": 20}:
        raise ValueError(f"Unexpected panel membership: excluded={excluded}, studies={studies}")
    if len(set(runs)) != 124:
        raise ValueError("Expected 124 distinct run accessions")
    return runs


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    args = parser.parse_args()
    wb = load_workbook(args.workbook, read_only=True, data_only=True)
    try:
        print("\n".join(read_panel(wb)))
    finally:
        wb.close()

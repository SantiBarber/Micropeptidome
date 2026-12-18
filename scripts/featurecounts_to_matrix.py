#!/usr/bin/env python3
"""Turn featureCounts output into the microprotein raw count matrix.

The matrix holds integer fragment counts per candidate per sample, which is
what DESeq2 and edgeR expect. Counts come from the genomic alignments over
each candidate's CDS blocks, so there is no short-reference length artefact.

featureCounts runs with -O, so a fragment is counted for every candidate it
overlaps. Candidates overlap one another and their host genes, and each is
tested separately, so a column does not sum to the library size and the
matrix must not be used for between-feature comparisons within a sample.
Between-sample comparison of one feature, which is what differential
expression does, is unaffected.
"""

from __future__ import annotations

import argparse
import os

import pandas as pd


def clean_sample_name(column: str) -> str:
    name = os.path.basename(str(column))
    for suffix in (".Aligned.sortedByCoord.out.bam", ".bam", ".sam"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    return name


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--featurecounts", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--restrict_to_candidates", action="store_true")
    ap.add_argument("--out_matrix", required=True)
    ap.add_argument("--out_summary", required=True)
    args = ap.parse_args()

    counts = pd.read_csv(args.featurecounts, sep="\t", comment="#")
    meta_cols = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
    missing = [c for c in meta_cols if c not in counts.columns]
    if missing:
        raise SystemExit(
            f"featureCounts output is missing columns {missing}. "
            f"Found: {list(counts.columns)[:10]}"
        )

    sample_cols = [c for c in counts.columns if c not in meta_cols]
    if not sample_cols:
        raise SystemExit("No sample columns found in the featureCounts output.")

    matrix = counts[["Geneid"] + sample_cols].copy()
    matrix.columns = ["microprotein_id"] + [clean_sample_name(c) for c in sample_cols]
    if len(set(matrix.columns)) != len(matrix.columns):
        raise SystemExit(f"Sample names are not unique: {list(matrix.columns)}")

    for column in matrix.columns[1:]:
        matrix[column] = pd.to_numeric(matrix[column], errors="raise").astype("int64")

    candidates = pd.read_csv(
        args.candidates, sep="\t", usecols=["microprotein_id", "pass_filter", "tier"]
    )
    n_total = len(matrix)

    if args.restrict_to_candidates:
        keep = set(candidates.loc[candidates["pass_filter"] == 1, "microprotein_id"])
        matrix = matrix[matrix["microprotein_id"].isin(keep)].copy()

    matrix = matrix.sort_values("microprotein_id")
    matrix.to_csv(args.out_matrix, sep="\t", index=False)

    # Per-sample summary: library assignment plus how much landed on candidates.
    summary = pd.read_csv(args.summary, sep="\t")
    summary.columns = ["status"] + [clean_sample_name(c) for c in summary.columns[1:]]
    totals = matrix.iloc[:, 1:].sum(axis=0)
    detected = (matrix.iloc[:, 1:] > 0).sum(axis=0)

    extra = pd.DataFrame(
        {
            "status": ["CountsOnReportedCandidates", "CandidatesDetected"],
            **{
                sample: [int(totals[sample]), int(detected[sample])]
                for sample in matrix.columns[1:]
            },
        }
    )
    pd.concat([summary, extra], ignore_index=True).to_csv(
        args.out_summary, sep="\t", index=False
    )

    print(f"[featurecounts_to_matrix] features counted: {n_total}")
    print(f"[featurecounts_to_matrix] features in matrix: {len(matrix)}")
    print(f"[featurecounts_to_matrix] samples: {len(matrix.columns) - 1}")
    nonzero = (matrix.iloc[:, 1:].sum(axis=1) > 0).sum()
    print(
        f"[featurecounts_to_matrix] features with at least one count: {nonzero} "
        f"({100.0 * nonzero / max(1, len(matrix)):.1f}%)"
    )


if __name__ == "__main__":
    main()

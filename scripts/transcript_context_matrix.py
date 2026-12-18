#!/usr/bin/env python3
"""Build transcript-level context matrices from the StringTie -e tables.

These numbers are already computed: `stringtie -e` quantifies every merged
transcript in every sample, and the transcriptome filter needs that pass
anyway. Pivoting the per-sample tables costs almost nothing and answers the
question that actually matters when reading the microprotein counts: how
abundant is the transcript carrying this candidate, in this sample?

Two outputs:

  transcript TPM    one row per transcript kept in the cohort transcriptome.
  host TPM          one row per candidate microprotein, holding the TPM of
                    the most abundant transcript the ORF was called on. Rows
                    line up with the microprotein count matrix, so a count
                    column can be read directly against its host's abundance.

Caveat worth keeping in mind: StringTie's TPMs are normalised over the whole
merged transcriptome, before the expression filter removes anything, so they
are comparable between samples but do not sum to 1e6 over the kept subset.
They are abundance estimates, not counts; use the count matrix for testing.
"""

from __future__ import annotations

import argparse
import csv
import sys

import numpy as np

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


def load_kept_transcripts(support_path: str) -> list[str]:
    kept = []
    with open(support_path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"transcript_id", "kept"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise SystemExit(
                f"{support_path} must contain {sorted(required)}; "
                f"found {reader.fieldnames}"
            )
        for row in reader:
            if row["kept"] == "1":
                kept.append(row["transcript_id"])
    return kept


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--abundance", required=True, nargs="+")
    ap.add_argument("--support", required=True)
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--restrict_to_candidates", action="store_true")
    ap.add_argument("--out_transcript_tpm", required=True)
    ap.add_argument("--out_host_tpm", required=True)
    args = ap.parse_args()

    kept = load_kept_transcripts(args.support)
    if not kept:
        raise SystemExit(f"No transcripts marked kept in {args.support}")
    index = {tx: i for i, tx in enumerate(kept)}
    print(f"[transcript_context] transcripts in the cohort transcriptome: {len(kept)}")

    # Fill a transcripts x samples matrix, one file at a time.
    samples: list[str] = []
    columns: list[np.ndarray] = []
    for path in args.abundance:
        values = np.zeros(len(kept), dtype=np.float32)
        sample = None
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            try:
                col_sample = header.index("sample")
                col_tx = header.index("transcript_id")
                col_tpm = header.index("tpm")
            except ValueError:
                raise SystemExit(
                    f"{path} must be a TSV with sample/transcript_id/tpm columns; "
                    f"found {header}"
                )
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                if len(cols) <= max(col_sample, col_tx, col_tpm):
                    continue
                if sample is None:
                    sample = cols[col_sample]
                position = index.get(cols[col_tx])
                if position is None:
                    continue
                try:
                    values[position] = float(cols[col_tpm] or 0.0)
                except ValueError:
                    continue
        if sample is None:
            raise SystemExit(f"{path} has no data rows")
        if sample in samples:
            raise SystemExit(f"Duplicate sample {sample!r} across abundance tables")
        samples.append(sample)
        columns.append(values)

    order = np.argsort(samples)
    samples = [samples[i] for i in order]
    matrix = np.stack([columns[i] for i in order], axis=1)
    print(f"[transcript_context] samples: {len(samples)}")

    with open(args.out_transcript_tpm, "w") as out:
        out.write("transcript_id\t" + "\t".join(samples) + "\n")
        for i, tx in enumerate(kept):
            out.write(tx + "\t" + "\t".join(f"{v:.4f}" for v in matrix[i]) + "\n")

    # Host-transcript abundance per candidate.
    rows = 0
    skipped = 0
    with open(args.candidates, newline="") as fh, open(args.out_host_tpm, "w") as out:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"microprotein_id", "source_transcript_ids", "pass_filter"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise SystemExit(
                f"{args.candidates} must contain {sorted(required)}; "
                f"found {reader.fieldnames}"
            )
        out.write("microprotein_id\t" + "\t".join(samples) + "\n")
        for row in reader:
            if args.restrict_to_candidates and row["pass_filter"] != "1":
                continue
            positions = [
                index[tx]
                for tx in str(row["source_transcript_ids"]).split(",")
                if tx in index
            ]
            if positions:
                values = matrix[positions].max(axis=0)
            else:
                values = np.zeros(len(samples), dtype=np.float32)
                skipped += 1
            out.write(
                row["microprotein_id"]
                + "\t"
                + "\t".join(f"{v:.4f}" for v in values)
                + "\n"
            )
            rows += 1

    print(f"[transcript_context] candidates with host abundance: {rows}")
    if skipped:
        print(
            f"[transcript_context] WARNING: {skipped} candidates had no source "
            "transcript in the kept set; reported as zero."
        )


if __name__ == "__main__":
    main()

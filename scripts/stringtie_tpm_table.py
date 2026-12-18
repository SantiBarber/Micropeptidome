#!/usr/bin/env python3
"""Extract per-transcript TPM/coverage from a `stringtie -e` output GTF.

The re-estimation GTFs are large and only the transcript lines are needed, so
this reduces each one to a small table before the cohort-wide filter step.
"""

from __future__ import annotations

import argparse

from orfutils import iter_gtf, parse_gtf_attributes


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gtf", required=True, help="stringtie -e output GTF")
    ap.add_argument("--sample", required=True, help="Sample name")
    ap.add_argument("--out", required=True, help="Output TSV")
    args = ap.parse_args()

    rows = 0
    with open(args.out, "w") as out:
        out.write("sample\ttranscript_id\tgene_id\tref_gene_id\tcoverage\tfpkm\ttpm\n")
        for _chrom, _src, feature, _start, _end, _score, _strand, _frame, attrs in iter_gtf(
            args.gtf
        ):
            if feature != "transcript":
                continue
            attributes = parse_gtf_attributes(attrs)
            tx_id = attributes.get("transcript_id")
            if not tx_id:
                continue
            out.write(
                "\t".join(
                    [
                        args.sample,
                        tx_id,
                        attributes.get("gene_id", ""),
                        attributes.get("ref_gene_id", ""),
                        attributes.get("cov", "0"),
                        attributes.get("FPKM", "0"),
                        attributes.get("TPM", "0"),
                    ]
                )
                + "\n"
            )
            rows += 1

    print(f"[stringtie_tpm_table] {args.sample}: wrote {rows} transcripts to {args.out}")
    if rows == 0:
        raise SystemExit(f"No transcript records found in {args.gtf}")


if __name__ == "__main__":
    main()

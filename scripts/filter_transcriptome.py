#!/usr/bin/env python3
"""Reduce the merged transcriptome to transcripts the cohort expresses.

`stringtie --merge -G <reference>` emits every reference transcript whether or
not it is present in the data. ORF calling on that set describes the reference
annotation rather than the samples: in the previous Liver and Subcutaneous
runs the two tissues produced near-identical ORF inventories (7,018 vs 7,020
pseudogene ORFs, 187 unclassified ORFs in both) because most candidates came
from GENCODE, not from the RNA.

A transcript is kept when it reaches --min_tpm in at least --min_samples
samples, measured by `stringtie -e` against the merged set. Transcripts that
StringTie assembled de novo (no reference match) are reported separately so
the novel fraction of the transcriptome is visible.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict

from orfutils import iter_gtf, parse_gtf_attributes, smart_open


def load_abundances(paths: list[str], min_tpm: float):
    """Return per-transcript (n_samples_passing, max_tpm, mean_tpm)."""
    n_pass: dict[str, int] = defaultdict(int)
    tpm_sum: dict[str, float] = defaultdict(float)
    tpm_max: dict[str, float] = defaultdict(float)
    samples: set[str] = set()

    for path in paths:
        with smart_open(path) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            required = {"sample", "transcript_id", "tpm"}
            if reader.fieldnames is None or not required.issubset(reader.fieldnames):
                raise SystemExit(
                    f"{path} must be a TSV with columns {sorted(required)}; "
                    f"found {reader.fieldnames}"
                )
            for row in reader:
                tx_id = row["transcript_id"]
                samples.add(row["sample"])
                try:
                    tpm = float(row["tpm"] or 0.0)
                except ValueError:
                    tpm = 0.0
                tpm_sum[tx_id] += tpm
                if tpm > tpm_max[tx_id]:
                    tpm_max[tx_id] = tpm
                if tpm >= min_tpm:
                    n_pass[tx_id] += 1

    n_samples = len(samples)
    if n_samples == 0:
        raise SystemExit("No samples found in the abundance tables.")
    return n_pass, tpm_max, tpm_sum, n_samples


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--merged_gtf", required=True)
    ap.add_argument("--abundance", required=True, nargs="+", help="Per-sample TPM tables")
    ap.add_argument("--min_tpm", type=float, default=1.0)
    ap.add_argument("--min_samples", type=int, default=2)
    ap.add_argument("--out_gtf", required=True)
    ap.add_argument("--out_support", required=True)
    args = ap.parse_args()

    n_pass, tpm_max, tpm_sum, n_samples = load_abundances(args.abundance, args.min_tpm)

    # Transcript metadata from the merged GTF.
    meta: dict[str, dict] = {}
    for chrom, _src, feature, start, end, _score, strand, _frame, attrs in iter_gtf(
        args.merged_gtf
    ):
        if feature != "transcript":
            continue
        attributes = parse_gtf_attributes(attrs)
        tx_id = attributes.get("transcript_id")
        if not tx_id:
            continue
        meta[tx_id] = {
            "chrom": chrom,
            "start": start,
            "end": end,
            "strand": strand,
            "gene_id": attributes.get("gene_id", ""),
            "ref_gene_id": attributes.get("ref_gene_id", ""),
            # StringTie 3.0.3 --merge writes gene_name, not ref_gene_name:
            # ref_gene_name appears zero times in the merged GTF, so asking for
            # it alone silently produced an empty column for every transcript.
            # orfutils.parse_transcripts already falls back this way, which is
            # why host_gene_names was populated while host_ref_gene_name was not.
            "ref_gene_name": attributes.get(
                "ref_gene_name", attributes.get("gene_name", "")
            ),
            "class_code": attributes.get("class_code", ""),
        }

    if not meta:
        raise SystemExit(f"No transcript features found in {args.merged_gtf}")

    keep = {
        tx_id
        for tx_id in meta
        if n_pass.get(tx_id, 0) >= args.min_samples
    }

    # Support table for every merged transcript, kept or not.
    novel_kept = 0
    with open(args.out_support, "w") as out:
        out.write(
            "transcript_id\tgene_id\tchrom\tstart\tend\tstrand\tref_gene_id\t"
            "ref_gene_name\tclass_code\tis_novel\tn_samples_expressed\tmax_tpm\t"
            "mean_tpm\tkept\n"
        )
        for tx_id, record in sorted(meta.items()):
            is_novel = not record["ref_gene_id"]
            kept = tx_id in keep
            if kept and is_novel:
                novel_kept += 1
            out.write(
                "\t".join(
                    [
                        tx_id,
                        record["gene_id"],
                        record["chrom"],
                        str(record["start"]),
                        str(record["end"]),
                        record["strand"],
                        record["ref_gene_id"],
                        record["ref_gene_name"],
                        record["class_code"],
                        "1" if is_novel else "0",
                        str(n_pass.get(tx_id, 0)),
                        f"{tpm_max.get(tx_id, 0.0):.4f}",
                        f"{tpm_sum.get(tx_id, 0.0) / n_samples:.4f}",
                        "1" if kept else "0",
                    ]
                )
                + "\n"
            )

    if not keep:
        raise SystemExit(
            f"No transcript reached {args.min_tpm} TPM in {args.min_samples} samples. "
            "Lower min_tx_tpm/min_tx_samples in config/general_config.yaml, or check strandedness."
        )

    # Write the filtered GTF.
    written = 0
    with smart_open(args.merged_gtf) as fh, open(args.out_gtf, "w") as out:
        for line in fh:
            if line.startswith("#"):
                out.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            tx_id = parse_gtf_attributes(cols[8]).get("transcript_id")
            if tx_id and tx_id in keep:
                out.write(line)
                written += 1

    print(
        f"[filter_transcriptome] merged transcripts: {len(meta)}\n"
        f"[filter_transcriptome] samples: {n_samples}\n"
        f"[filter_transcriptome] threshold: >= {args.min_tpm} TPM in >= {args.min_samples} samples\n"
        f"[filter_transcriptome] kept: {len(keep)} "
        f"({100.0 * len(keep) / len(meta):.1f}%), of which novel (no ref_gene_id): {novel_kept}\n"
        f"[filter_transcriptome] GTF lines written: {written}"
    )


if __name__ == "__main__":
    main()

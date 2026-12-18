#!/usr/bin/env python3
"""Flatten a reference GTF into a BED of features for ORF classification.

GENCODE annotates untranslated regions with a single `UTR` feature, while
Ensembl distinguishes `five_prime_utr` from `three_prime_utr`. The previous
workflow dropped every GENCODE UTR into one undifferentiated `UTR_ORF`
bucket, which loses the uORF/dORF distinction that matters most for
microprotein work. Here the side is derived from each transcript's own CDS
span, so GENCODE and Ensembl give the same answer.

Output is BED6 whose name column packs the fields the classifier needs:
    feature|gene_id|gene_name|gene_type|transcript_id|transcript_type|phase
"""

from __future__ import annotations

import argparse
from collections import defaultdict

from orfutils import iter_gtf, parse_gtf_attributes, smart_open

KEEP_FEATURES = {
    "CDS",
    "UTR",
    "five_prime_utr",
    "three_prime_utr",
    "exon",
    "gene",
    "start_codon",
    "stop_codon",
}

PSEUDOGENE_HINT = "pseudogene"
NONCODING_TYPES = {
    "lncRNA",
    "lincRNA",
    "antisense",
    "sense_intronic",
    "sense_overlapping",
    "processed_transcript",
    "macro_lncRNA",
    "bidirectional_promoter_lncRNA",
}


def clean(value: str) -> str:
    return (value or "").replace("|", "_").replace("\t", "_")


def collect_cds_spans(gtf_path: str) -> dict[str, tuple[int, int, str]]:
    """transcript_id -> (cds_min, cds_max, strand) for coding transcripts."""
    spans: dict[str, list[int]] = {}
    strands: dict[str, str] = {}
    for _chrom, _src, feature, start, end, _score, strand, _frame, attrs in iter_gtf(
        gtf_path
    ):
        if feature != "CDS":
            continue
        tx_id = parse_gtf_attributes(attrs).get("transcript_id")
        if not tx_id:
            continue
        current = spans.get(tx_id)
        if current is None:
            spans[tx_id] = [start, end]
            strands[tx_id] = strand
        else:
            if start < current[0]:
                current[0] = start
            if end > current[1]:
                current[1] = end
    return {tx: (v[0], v[1], strands[tx]) for tx, v in spans.items()}


def utr_side(start: int, end: int, strand: str, cds_min: int, cds_max: int) -> str:
    """Decide whether a UTR block is 5' or 3' of the transcript's CDS."""
    if strand == "-":
        if start > cds_max:
            return "five_prime_utr"
        if end < cds_min:
            return "three_prime_utr"
    else:
        if end < cds_min:
            return "five_prime_utr"
        if start > cds_max:
            return "three_prime_utr"
    # Overlaps the CDS span (rare: UTR of one isoform inside another's CDS).
    return "UTR"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--out_bed", required=True)
    args = ap.parse_args()

    cds_spans = collect_cds_spans(args.gtf)
    print(f"[make_ref_feature_bed] coding transcripts with a CDS: {len(cds_spans)}")

    counts = defaultdict(int)
    with open(args.out_bed, "w") as out:
        for chrom, _src, feature, start, end, _score, strand, frame, attrs in iter_gtf(
            args.gtf
        ):
            if feature not in KEEP_FEATURES:
                continue
            attributes = parse_gtf_attributes(attrs)
            tx_id = attributes.get("transcript_id", "")

            emitted = feature
            if feature == "UTR" and tx_id in cds_spans:
                cds_min, cds_max, _ = cds_spans[tx_id]
                emitted = utr_side(start, end, strand, cds_min, cds_max)

            phase = frame if (feature == "CDS" and frame in {"0", "1", "2"}) else "."

            gene_type = attributes.get("gene_type") or attributes.get("gene_biotype") or ""
            tx_type = (
                attributes.get("transcript_type")
                or attributes.get("transcript_biotype")
                or ""
            )

            name = "|".join(
                [
                    emitted,
                    clean(attributes.get("gene_id", "")),
                    clean(attributes.get("gene_name", "")),
                    clean(gene_type),
                    clean(tx_id),
                    clean(tx_type),
                    phase,
                ]
            )
            out.write(
                "\t".join([chrom, str(start - 1), str(end), name, "0", strand]) + "\n"
            )
            counts[emitted] += 1

    print("[make_ref_feature_bed] features written:")
    for feature in sorted(counts):
        print(f"    {feature:20s} {counts[feature]}")
    if not counts:
        raise SystemExit(f"No usable features found in {args.gtf}")


if __name__ == "__main__":
    main()

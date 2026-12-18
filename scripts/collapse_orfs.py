#!/usr/bin/env python3
"""Collapse ORFs to one record per unique genomic CDS structure.

The same ORF is usually called on several assembled transcripts of the same
gene. Identity is the full exon-block structure of the CDS, not its start and
end: collapsing on span alone merges unrelated ORFs. In the previous output a
single "locus" spanned 54,832-112,792 on GL000194.1, 58 kb for a peptide of
under 150 aa, because only the outer coordinates were used as the key.

Outputs a GTF, a table, a protein FASTA and a featureCounts SAF, all keyed by
a stable microprotein id.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict

from orfutils import (
    blocks_key,
    iter_gtf,
    orf_length,
    parse_gtf_attributes,
    start_coordinate,
    stop_coordinate,
    write_fasta,
)

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--orf_gtf", required=True, help="orf_to_genome.py output")
    ap.add_argument("--orfs", required=True, help="select_candidate_orfs.py output")
    ap.add_argument("--out_gtf", required=True)
    ap.add_argument("--out_tsv", required=True)
    ap.add_argument("--out_faa", required=True)
    ap.add_argument("--out_saf", required=True)
    args = ap.parse_args()

    # ORF metadata keyed by TD2 orf id.
    orf_meta: dict[str, dict] = {}
    with open(args.orfs, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            orf_meta[row["orf_id"]] = row

    # Genomic blocks per TD2 orf id.
    blocks_by_orf: dict[str, list[tuple[int, int]]] = defaultdict(list)
    chrom_by_orf: dict[str, str] = {}
    strand_by_orf: dict[str, str] = {}
    for chrom, _src, feature, start, end, _score, strand, _frame, attrs in iter_gtf(
        args.orf_gtf
    ):
        if feature != "CDS":
            continue
        orf_id = parse_gtf_attributes(attrs).get("gene_id")
        if not orf_id:
            continue
        blocks_by_orf[orf_id].append((start, end))
        chrom_by_orf[orf_id] = chrom
        strand_by_orf[orf_id] = strand

    # Group by exact genomic CDS structure.
    groups: dict[str, list[str]] = defaultdict(list)
    for orf_id, blocks in blocks_by_orf.items():
        key = blocks_key(chrom_by_orf[orf_id], blocks, strand_by_orf[orf_id])
        groups[key].append(orf_id)

    def sort_key(item):
        key = item[0]
        chrom, block_str, _strand = key.rsplit(":", 2)
        first = int(block_str.split(",")[0].split("-")[0])
        return (chrom, first)

    ordered = sorted(groups.items(), key=sort_key)
    width = max(6, len(str(len(ordered))))

    sequence_conflicts = 0
    rows = []
    with open(args.out_gtf, "w") as gtf_out, open(args.out_faa, "w") as faa_out, open(
        args.out_saf, "w"
    ) as saf_out:
        saf_out.write("GeneID\tChr\tStart\tEnd\tStrand\n")

        for index, (key, orf_ids) in enumerate(ordered, start=1):
            mp_id = f"MP{index:0{width}d}"
            chrom = chrom_by_orf[orf_ids[0]]
            strand = strand_by_orf[orf_ids[0]]
            blocks = sorted(blocks_by_orf[orf_ids[0]])

            metas = [orf_meta[o] for o in orf_ids if o in orf_meta]
            if not metas:
                continue

            aa_variants = {m["aa_seq"] for m in metas}
            if len(aa_variants) > 1:
                sequence_conflicts += 1
            # Longest sequence wins when they disagree; they should not.
            meta = max(metas, key=lambda m: len(m["aa_seq"]))

            psauron_values = [
                float(m["psauron_score"]) for m in metas if m.get("psauron_score")
            ]
            psauron = max(psauron_values) if psauron_values else ""

            transcripts = sorted({m["transcript_id"] for m in metas})
            cds_len = orf_length(blocks)

            attrs = (
                f'gene_id "{mp_id}"; transcript_id "{mp_id}"; '
                f'n_source_orfs "{len(orf_ids)}"; '
                f'source_transcript_ids "{",".join(transcripts)}";'
            )
            for block in blocks:
                gtf_out.write(
                    "\t".join(
                        [
                            chrom,
                            "micropeptidome",
                            "CDS",
                            str(block[0]),
                            str(block[1]),
                            ".",
                            strand,
                            ".",
                            attrs,
                        ]
                    )
                    + "\n"
                )
                saf_out.write(
                    f"{mp_id}\t{chrom}\t{block[0]}\t{block[1]}\t{strand}\n"
                )

            write_fasta(faa_out, mp_id, meta["aa_seq"])

            rows.append(
                {
                    "microprotein_id": mp_id,
                    "cds_blocks": key,
                    "chrom": chrom,
                    "start": min(b[0] for b in blocks),
                    "end": max(b[1] for b in blocks),
                    "strand": strand,
                    "n_blocks": len(blocks),
                    "cds_len": cds_len,
                    "aa_len": len(meta["aa_seq"]),
                    "aa_seq": meta["aa_seq"],
                    "cds_seq": meta["cds_seq"],
                    "start_coord": start_coordinate(blocks, strand),
                    "stop_coord": stop_coordinate(blocks, strand),
                    "n_source_orfs": len(orf_ids),
                    "source_orf_ids": ",".join(sorted(orf_ids)),
                    "n_source_transcripts": len(transcripts),
                    "source_transcript_ids": ",".join(transcripts),
                    "representative_transcript_id": meta["transcript_id"],
                    "representative_tx_start": meta["tx_start"],
                    "representative_tx_end": meta["tx_end"],
                    "psauron_score": psauron,
                }
            )

    fieldnames = list(rows[0].keys()) if rows else []
    with open(args.out_tsv, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(f"[collapse_orfs] TD2 ORFs with genomic blocks: {len(blocks_by_orf)}")
    print(f"[collapse_orfs] unique microproteins: {len(rows)}")
    if sequence_conflicts:
        print(
            f"[collapse_orfs] WARNING: {sequence_conflicts} structures had differing "
            "peptide sequences across source ORFs."
        )
    if not rows:
        raise SystemExit("No microproteins were produced.")


if __name__ == "__main__":
    main()

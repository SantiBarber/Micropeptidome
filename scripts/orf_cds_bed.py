#!/usr/bin/env python3
"""Write candidate CDS blocks as BED6 with the GTF phase in the name field.

Phase is recomputed from the block structure here so the classification step
can compare reading frames against the reference annotation.
"""

from __future__ import annotations

import argparse
from collections import defaultdict

from orfutils import block_phases, iter_gtf, parse_gtf_attributes


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--orf_gtf", required=True)
    ap.add_argument("--out_bed", required=True)
    args = ap.parse_args()

    blocks: dict[str, list[tuple[int, int]]] = defaultdict(list)
    chrom_of: dict[str, str] = {}
    strand_of: dict[str, str] = {}

    for chrom, _src, feature, start, end, _score, strand, _frame, attrs in iter_gtf(
        args.orf_gtf
    ):
        if feature != "CDS":
            continue
        mp_id = parse_gtf_attributes(attrs).get("gene_id")
        if not mp_id:
            continue
        blocks[mp_id].append((start, end))
        chrom_of[mp_id] = chrom
        strand_of[mp_id] = strand

    written = 0
    with open(args.out_bed, "w") as out:
        for mp_id in sorted(blocks):
            strand = strand_of[mp_id]
            phases = block_phases(blocks[mp_id], strand)
            for block in sorted(blocks[mp_id]):
                out.write(
                    "\t".join(
                        [
                            chrom_of[mp_id],
                            str(block[0] - 1),
                            str(block[1]),
                            f"{mp_id}|{phases[block]}",
                            "0",
                            strand,
                        ]
                    )
                    + "\n"
                )
                written += 1

    print(f"[orf_cds_bed] microproteins: {len(blocks)}, blocks written: {written}")
    if written == 0:
        raise SystemExit("No CDS blocks found.")


if __name__ == "__main__":
    main()

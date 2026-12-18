#!/usr/bin/env python3
"""Map candidate ORFs from transcript coordinates onto the genome.

Writes a GTF of CDS blocks with correct strand and correct GTF phase, so the
downstream frame-aware classification can ask whether a candidate shares a
reading frame with an annotated CDS.

The previous implementation ignored the transcript strand when converting
coordinates and wrote phase 0 on every block, which makes any frame
comparison meaningless.
"""

from __future__ import annotations

import argparse
import csv

from orfutils import (
    block_phases,
    blocks_in_translation_order,
    orf_length,
    read_transcript_exons,
    transcript_to_genome_blocks,
)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--orfs", required=True, help="select_candidate_orfs.py output")
    ap.add_argument("--transcriptome_gtf", required=True)
    ap.add_argument("--out_gtf", required=True)
    args = ap.parse_args()

    transcripts = read_transcript_exons(args.transcriptome_gtf)
    print(f"[orf_to_genome] transcripts with exon models: {len(transcripts)}")

    written = 0
    skipped_no_transcript = 0
    skipped_no_blocks = 0
    length_mismatch = 0

    with open(args.orfs, newline="") as fh, open(args.out_gtf, "w") as out:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            tx_id = row["transcript_id"]
            record = transcripts.get(tx_id)
            if record is None:
                skipped_no_transcript += 1
                continue

            tx_start = int(row["tx_start"])
            tx_end = int(row["tx_end"])
            blocks = transcript_to_genome_blocks(
                record["exons"], record["strand"], tx_start, tx_end
            )
            if not blocks:
                skipped_no_blocks += 1
                continue

            expected = tx_end - tx_start + 1
            if orf_length(blocks) != expected:
                # Happens when the ORF span runs past the transcript model,
                # which should not occur; count it rather than emit a bad CDS.
                length_mismatch += 1
                continue

            strand = record["strand"]
            chrom = record["chrom"]
            phases = block_phases(blocks, strand)
            orf_id = row["orf_id"]

            attrs = (
                f'gene_id "{orf_id}"; transcript_id "{orf_id}"; '
                f'source_transcript_id "{tx_id}"; '
                f'tx_start "{tx_start}"; tx_end "{tx_end}";'
            )
            for block in blocks_in_translation_order(blocks, strand):
                out.write(
                    "\t".join(
                        [
                            chrom,
                            "micropeptidome",
                            "CDS",
                            str(block[0]),
                            str(block[1]),
                            ".",
                            strand,
                            str(phases[block]),
                            attrs,
                        ]
                    )
                    + "\n"
                )
            written += 1

    print(f"[orf_to_genome] ORFs mapped: {written}")
    if skipped_no_transcript:
        print(f"[orf_to_genome] skipped (transcript not in GTF): {skipped_no_transcript}")
    if skipped_no_blocks:
        print(f"[orf_to_genome] skipped (no genomic blocks): {skipped_no_blocks}")
    if length_mismatch:
        print(
            f"[orf_to_genome] skipped (CDS length did not match transcript span): "
            f"{length_mismatch}"
        )
    if written == 0:
        raise SystemExit("No ORFs could be mapped to the genome.")


if __name__ == "__main__":
    main()

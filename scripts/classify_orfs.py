#!/usr/bin/env python3
"""Frame-aware classification of candidate ORFs against the reference.

Why frame matters
-----------------
Roughly half of the previous output was labelled `oORF`, meaning "overlaps an
annotated CDS", with no distinction between two opposite situations:

  * the ORF lies in the same reading frame as the annotated CDS and inside
    it, so it is a fragment of a protein that is already known;
  * the ORF lies in a different reading frame, so it is a genuinely distinct
    peptide that happens to share sequence with a known gene.

Only the second is a microprotein candidate. This script tells them apart by
comparing GTF phase at a shared genomic position, and derives uORF/dORF from
the transcript's own CDS span so GENCODE and Ensembl behave alike.

Categories
----------
  CDS_fragment     in frame with, and inside, an annotated CDS   (not a candidate)
  CDS_variant      in frame with an annotated CDS but extending past it
  intORF           out of frame inside an annotated CDS
  uoORF / doORF    out of frame in a CDS and reaching into the 5'/3' UTR
  uORF / dORF      entirely within a 5'/3' UTR
  UTR_ORF          in a UTR whose side could not be resolved
  lncRNA_ORF       on a non-coding transcript
  pseudogene_ORF   on a pseudogene transcript
  riORF            on a retained-intron transcript
  NMD_ORF          on an NMD/non-stop-decay transcript
  exonic_ORF       exonic, none of the above
  intronic_ORF     inside a gene span but not in any annotated exon
  intergenic_ORF   no overlap with any annotated gene
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict

from orfutils import codon_offset_at

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))

SAME, DIFF, UTR5, UTR3, UTR, EXON = range(6)

NONCODING_TYPES = {
    "lncRNA",
    "lincRNA",
    "antisense",
    "sense_intronic",
    "sense_overlapping",
    "processed_transcript",
    "macro_lncRNA",
    "bidirectional_promoter_lncRNA",
    "TEC",
}
NMD_TYPES = {"nonsense_mediated_decay", "non_stop_decay"}


def new_counter():
    return [0, 0, 0, 0, 0, 0]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--overlaps", required=True, help="bedtools intersect -s -wo output")
    ap.add_argument("--orfs", required=True, help="collapse_orfs.py table")
    ap.add_argument("--out", required=True)
    ap.add_argument(
        "--same_frame_frac",
        type=float,
        default=0.8,
        help="Fraction of the ORF that must be in frame with an annotated CDS "
        "(within one transcript) to call it a CDS fragment or variant.",
    )
    args = ap.parse_args()

    orf_len: dict[str, int] = {}
    with open(args.orfs, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            orf_len[row["microprotein_id"]] = int(row["cds_len"])

    per_tx: dict[str, dict[str, list[int]]] = defaultdict(lambda: defaultdict(new_counter))
    gene_bp: dict[str, int] = defaultdict(int)
    host_genes: dict[str, set[str]] = defaultdict(set)
    host_names: dict[str, set[str]] = defaultdict(set)
    host_types: dict[str, set[str]] = defaultdict(set)
    tx_types: dict[str, set[str]] = defaultdict(set)

    rows_read = 0
    with open(args.overlaps) as fh:
        for line in fh:
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 13:
                continue
            rows_read += 1

            a_start0, a_end = int(cols[1]), int(cols[2])
            mp_id, a_phase_raw = cols[3].split("|", 1)
            strand = cols[5]

            b_start0, b_end = int(cols[7]), int(cols[8])
            b_fields = cols[9].split("|")
            if len(b_fields) < 7:
                continue
            feature, gene_id, gene_name, gene_type, tx_id, tx_type, b_phase_raw = b_fields[:7]
            overlap_bp = int(cols[12])

            if feature == "gene":
                gene_bp[mp_id] += overlap_bp
                if gene_id:
                    host_genes[mp_id].add(gene_id)
                if gene_name:
                    host_names[mp_id].add(gene_name)
                if gene_type:
                    host_types[mp_id].add(gene_type)
                continue

            if tx_type:
                tx_types[mp_id].add(tx_type)
            if gene_id:
                host_genes[mp_id].add(gene_id)
            if gene_name:
                host_names[mp_id].add(gene_name)
            if gene_type:
                host_types[mp_id].add(gene_type)

            counter = per_tx[mp_id][tx_id]

            if feature == "CDS":
                try:
                    a_phase = int(a_phase_raw)
                    b_phase = int(b_phase_raw)
                except ValueError:
                    continue
                shared = max(a_start0, b_start0) + 1  # 1-based
                offset_a = codon_offset_at(shared, a_start0 + 1, a_end, a_phase, strand)
                offset_b = codon_offset_at(shared, b_start0 + 1, b_end, b_phase, strand)
                counter[SAME if offset_a == offset_b else DIFF] += overlap_bp
            elif feature == "five_prime_utr":
                counter[UTR5] += overlap_bp
            elif feature == "three_prime_utr":
                counter[UTR3] += overlap_bp
            elif feature == "UTR":
                counter[UTR] += overlap_bp
            elif feature == "exon":
                counter[EXON] += overlap_bp

    print(f"[classify_orfs] overlap rows read: {rows_read}")

    summary = defaultdict(int)
    with open(args.out, "w") as out:
        out.write(
            "microprotein_id\tannotation_class\tin_frame_with_cds\t"
            "same_frame_frac\tdiff_frame_frac\tutr5_bp\tutr3_bp\texonic_bp\t"
            "host_gene_ids\thost_gene_names\thost_gene_types\thost_transcript_types\n"
        )
        for mp_id, length in sorted(orf_len.items()):
            by_tx = per_tx.get(mp_id, {})

            best_same = max((c[SAME] for c in by_tx.values()), default=0)
            best_diff = max((c[DIFF] for c in by_tx.values()), default=0)
            utr5 = max((c[UTR5] for c in by_tx.values()), default=0)
            utr3 = max((c[UTR3] for c in by_tx.values()), default=0)
            utr_any = max((c[UTR] for c in by_tx.values()), default=0)
            exonic = max((c[EXON] for c in by_tx.values()), default=0)

            same_frac = best_same / length if length else 0.0
            diff_frac = best_diff / length if length else 0.0
            types = tx_types.get(mp_id, set())

            if same_frac >= args.same_frame_frac:
                # Allow the stop codon to sit outside the annotated CDS.
                in_frame = True
                if best_same >= length - 3:
                    klass = "CDS_fragment"
                else:
                    klass = "CDS_variant"
            elif best_diff > 0:
                in_frame = False
                if utr5 > 0:
                    klass = "uoORF"
                elif utr3 > 0:
                    klass = "doORF"
                else:
                    klass = "intORF"
            elif utr5 > 0 and utr3 == 0:
                in_frame = False
                klass = "uORF"
            elif utr3 > 0:
                in_frame = False
                klass = "dORF"
            elif utr_any > 0:
                in_frame = False
                klass = "UTR_ORF"
            elif exonic > 0:
                in_frame = False
                if any("pseudogene" in t for t in types):
                    klass = "pseudogene_ORF"
                elif any("retained_intron" in t for t in types):
                    klass = "riORF"
                elif types & NMD_TYPES:
                    klass = "NMD_ORF"
                elif types & NONCODING_TYPES:
                    klass = "lncRNA_ORF"
                else:
                    klass = "exonic_ORF"
            elif gene_bp.get(mp_id, 0) > 0:
                in_frame = False
                klass = "intronic_ORF"
            else:
                in_frame = False
                klass = "intergenic_ORF"

            summary[klass] += 1
            out.write(
                "\t".join(
                    [
                        mp_id,
                        klass,
                        "1" if in_frame else "0",
                        f"{same_frac:.4f}",
                        f"{diff_frac:.4f}",
                        str(utr5),
                        str(utr3),
                        str(exonic),
                        ",".join(sorted(host_genes.get(mp_id, set()))[:20]),
                        ",".join(sorted(host_names.get(mp_id, set()))[:20]),
                        ",".join(sorted(host_types.get(mp_id, set()))[:20]),
                        ",".join(sorted(types)[:20]),
                    ]
                )
                + "\n"
            )

    print("[classify_orfs] classification summary:")
    for klass in sorted(summary, key=lambda k: -summary[k]):
        print(f"    {klass:18s} {summary[klass]}")


if __name__ == "__main__":
    main()

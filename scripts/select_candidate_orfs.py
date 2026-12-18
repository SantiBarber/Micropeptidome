#!/usr/bin/env python3
"""Select candidate microprotein ORFs from TD2 output.

Reads the authoritative transcript coordinates from the TD2 GFF3 rather than
from the FASTA headers, and joins the peptide and CDS sequences plus the
PSAURON coding score onto them.

Filters applied here:
  * complete ORFs only (both a start and a stop codon)
  * ORFs on the forward strand of the transcript; transcript sequences are
    already in transcript orientation, so a reverse-strand ORF is an artefact
    (TD2 is run with -S, so this should remove nothing, and says so if it does)
  * peptide length inside [min_aa, max_aa]
  * canonical ATG initiation, unless --require_atg is omitted
"""

from __future__ import annotations

import argparse
import re
from collections import defaultdict

from orfutils import (
    STOP_CODONS,
    iter_gtf,
    parse_gff3_attributes,
    read_fasta,
)

ORF_TYPE_RE = re.compile(r"ORF type:(\S+)")
PSAURON_RE = re.compile(r"psauron_score=([0-9.]+)")
TYPE_RE = re.compile(r"\btype:(\S+)")


def parse_td2_gff3(path: str) -> dict[str, dict]:
    """ORF id -> transcript id, transcript-coordinate CDS span, strand."""
    spans: dict[str, dict] = {}
    pieces: dict[str, list[tuple[int, int]]] = defaultdict(list)
    strands: dict[str, str] = {}
    tx_of: dict[str, str] = {}

    for seqid, _src, feature, start, end, _score, strand, _frame, attrs in iter_gtf(path):
        if feature != "CDS":
            continue
        attributes = parse_gff3_attributes(attrs)
        orf_id = attributes.get("Parent")
        if not orf_id:
            orf_id = attributes.get("ID", "")
            if orf_id.startswith("cds."):
                orf_id = orf_id[4:]
        if not orf_id:
            continue
        pieces[orf_id].append((start, end))
        strands[orf_id] = strand
        tx_of[orf_id] = seqid

    for orf_id, blocks in pieces.items():
        spans[orf_id] = {
            "transcript_id": tx_of[orf_id],
            "tx_start": min(b[0] for b in blocks),
            "tx_end": max(b[1] for b in blocks),
            "strand": strands[orf_id],
        }
    return spans


def parse_pep(path: str) -> dict[str, dict]:
    records: dict[str, dict] = {}
    for seq_id, description, sequence in read_fasta(path):
        orf_type = ""
        match = ORF_TYPE_RE.search(description) or TYPE_RE.search(description)
        if match:
            orf_type = match.group(1).rstrip(",")
        psauron = None
        match = PSAURON_RE.search(description)
        if match:
            try:
                psauron = float(match.group(1))
            except ValueError:
                psauron = None
        records[seq_id] = {
            "aa_seq": sequence.rstrip("*"),
            "orf_type": orf_type,
            "psauron_score": psauron,
        }
    return records


def parse_cds(path: str) -> dict[str, str]:
    return {seq_id: seq.upper() for seq_id, _desc, seq in read_fasta(path)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pep", required=True)
    ap.add_argument("--gff3", required=True)
    ap.add_argument("--cds", required=True)
    ap.add_argument("--min_aa", type=int, default=20)
    ap.add_argument("--max_aa", type=int, default=100)
    ap.add_argument("--require_atg", action="store_true")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    spans = parse_td2_gff3(args.gff3)
    peptides = parse_pep(args.pep)
    cds_seqs = parse_cds(args.cds)

    counts = defaultdict(int)
    kept = 0

    with open(args.out, "w") as out:
        out.write(
            "orf_id\ttranscript_id\ttx_start\ttx_end\taa_len\taa_seq\tcds_len\t"
            "cds_seq\tcds_includes_stop\torf_type\tpsauron_score\n"
        )
        for orf_id, peptide in peptides.items():
            counts["td2_orfs"] += 1

            span = spans.get(orf_id)
            if span is None:
                counts["no_gff3_record"] += 1
                continue

            if span["strand"] != "+":
                counts["reverse_strand_dropped"] += 1
                continue

            orf_type = peptide["orf_type"]
            if orf_type and orf_type != "complete":
                counts["incomplete_dropped"] += 1
                continue

            aa_seq = peptide["aa_seq"]
            aa_len = len(aa_seq)
            if aa_len < args.min_aa:
                counts["too_short"] += 1
                continue
            if aa_len > args.max_aa:
                counts["too_long"] += 1
                continue

            cds_seq = cds_seqs.get(orf_id, "")
            if not cds_seq:
                counts["no_cds_sequence"] += 1
                continue

            if args.require_atg and not cds_seq.startswith("ATG"):
                counts["non_atg_start"] += 1
                continue

            includes_stop = cds_seq[-3:] in STOP_CODONS
            if not includes_stop:
                # A complete ORF must terminate; if TD2 says complete but the
                # CDS has no stop the record is inconsistent.
                counts["no_stop_codon"] += 1
                continue

            out.write(
                "\t".join(
                    [
                        orf_id,
                        span["transcript_id"],
                        str(span["tx_start"]),
                        str(span["tx_end"]),
                        str(aa_len),
                        aa_seq,
                        str(len(cds_seq)),
                        cds_seq,
                        "1" if includes_stop else "0",
                        orf_type or "NA",
                        "" if peptide["psauron_score"] is None else f"{peptide['psauron_score']:.4f}",
                    ]
                )
                + "\n"
            )
            kept += 1

    print("[select_candidate_orfs] TD2 ORFs read:", counts["td2_orfs"])
    for key in (
        "no_gff3_record",
        "reverse_strand_dropped",
        "incomplete_dropped",
        "too_short",
        "too_long",
        "no_cds_sequence",
        "non_atg_start",
        "no_stop_codon",
    ):
        if counts[key]:
            print(f"[select_candidate_orfs] dropped ({key}): {counts[key]}")
    print(
        f"[select_candidate_orfs] kept: {kept} ORFs "
        f"({args.min_aa}-{args.max_aa} aa, complete"
        + (", ATG start" if args.require_atg else "")
        + ")"
    )

    if counts["reverse_strand_dropped"]:
        print(
            "[select_candidate_orfs] WARNING: reverse-strand ORFs were present. "
            "TD2 should have been run with -S."
        )
    if kept == 0:
        raise SystemExit("No candidate ORFs passed the filters.")


if __name__ == "__main__":
    main()

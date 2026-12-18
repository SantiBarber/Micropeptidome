#!/usr/bin/env python3
"""Score the initiation context of each candidate's start codon.

Kozak context is cheap, orthogonal to the other evidence, and well supported:
a purine at -3 and a G at +4 are the two positions that matter most for
initiation efficiency. Reported as both a categorical call and a continuous
match to the GCCRCCATGG consensus, so the candidate table can use either.
"""

from __future__ import annotations

import argparse
import csv
import sys

from orfutils import read_fasta

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))

# Weights over positions -6..-1 and +4, relative to the A of ATG at +1.
# -3 and +4 carry the bulk of the effect; the rest are weak preferences.
CONSENSUS = {
    -6: ("G", 0.5),
    -5: ("C", 0.5),
    -4: ("C", 0.5),
    -3: ("AG", 3.0),
    -2: ("C", 0.5),
    -1: ("C", 0.5),
    4: ("G", 2.0),
}
MAX_SCORE = sum(weight for _bases, weight in CONSENSUS.values())


def context_for(sequence: str, start_1based: int) -> tuple[str, str, str]:
    """Return (upstream6, start codon, plus4) around a transcript position."""
    idx = start_1based - 1
    upstream = sequence[max(0, idx - 6) : idx].rjust(6, "N")
    codon = sequence[idx : idx + 3]
    plus4 = sequence[idx + 3 : idx + 4] or "N"
    return upstream, codon, plus4


def score_context(upstream: str, plus4: str) -> tuple[float, str]:
    score = 0.0
    for offset, (bases, weight) in CONSENSUS.items():
        if offset < 0:
            base = upstream[offset]
        else:
            base = plus4
        if base in bases:
            score += weight

    minus3 = upstream[-3]
    strong_minus3 = minus3 in "AG"
    strong_plus4 = plus4 == "G"
    if strong_minus3 and strong_plus4:
        category = "strong"
    elif strong_minus3 or strong_plus4:
        category = "adequate"
    else:
        category = "weak"
    return score / MAX_SCORE, category


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--transcriptome_fa", required=True)
    ap.add_argument("--orfs", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    wanted: dict[str, list[tuple[str, int]]] = {}
    order: list[str] = []
    with open(args.orfs, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            mp_id = row["microprotein_id"]
            order.append(mp_id)
            tx_id = row["representative_transcript_id"]
            tx_start = int(row["representative_tx_start"])
            wanted.setdefault(tx_id, []).append((mp_id, tx_start))

    results: dict[str, tuple[str, str, str, float, str]] = {}
    for seq_id, _desc, sequence in read_fasta(args.transcriptome_fa):
        entries = wanted.get(seq_id)
        if not entries:
            continue
        sequence = sequence.upper()
        for mp_id, tx_start in entries:
            upstream, codon, plus4 = context_for(sequence, tx_start)
            score, category = score_context(upstream, plus4)
            results[mp_id] = (upstream, codon, plus4, score, category)

    missing = 0
    with open(args.out, "w") as out:
        out.write(
            "microprotein_id\tkozak_upstream\tstart_codon\tkozak_plus4\t"
            "kozak_score\tkozak_class\n"
        )
        for mp_id in order:
            record = results.get(mp_id)
            if record is None:
                missing += 1
                out.write(f"{mp_id}\t\t\t\t\tNA\n")
                continue
            upstream, codon, plus4, score, category = record
            out.write(
                f"{mp_id}\t{upstream}\t{codon}\t{plus4}\t{score:.4f}\t{category}\n"
            )

    print(f"[kozak_score] scored: {len(results)} of {len(order)} candidates")
    if missing:
        print(f"[kozak_score] WARNING: {missing} candidates had no transcript sequence")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Summarise BLASTP hits of candidate microproteins against reviewed proteins.

Reports the best hit per candidate with identity and query coverage, so the
candidate table can separate three things the previous workflow mixed:

  * a candidate that reproduces a known protein nearly end to end (a fragment
    or isoform of something already annotated, not a new microprotein);
  * a candidate with partial or weak similarity (a real candidate that may
    share a domain or a repeat);
  * a candidate with no hit at all.
"""

from __future__ import annotations

import argparse
import csv
import sys

from orfutils import read_fasta

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))

BLAST_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "aln_len",
    "qlen",
    "slen",
    "qstart",
    "qend",
    "evalue",
    "bitscore",
    "stitle",
]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--faa", required=True)
    ap.add_argument("--blast", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    query_len = {seq_id: len(seq) for seq_id, _desc, seq in read_fasta(args.faa)}

    best: dict[str, dict] = {}
    rows = 0
    with open(args.blast) as fh:
        for line in fh:
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < len(BLAST_COLUMNS):
                # stitle can contain tabs in some databases; rejoin the tail.
                if len(cols) < len(BLAST_COLUMNS) - 1:
                    continue
            record = dict(zip(BLAST_COLUMNS, cols))
            record["stitle"] = "\t".join(cols[len(BLAST_COLUMNS) - 1 :]).replace("\t", " ")
            rows += 1
            try:
                bitscore = float(record["bitscore"])
                pident = float(record["pident"])
                aln_len = int(record["aln_len"])
            except ValueError:
                continue
            qid = record["qseqid"]
            qlen = query_len.get(qid) or int(record.get("qlen") or 0) or 1
            candidate = {
                "sseqid": record["sseqid"],
                "pident": pident,
                "aln_len": aln_len,
                "qcov": 100.0 * aln_len / qlen,
                "evalue": record["evalue"],
                "bitscore": bitscore,
                "stitle": record["stitle"][:200],
            }
            current = best.get(qid)
            if current is None or candidate["bitscore"] > current["bitscore"]:
                best[qid] = candidate

    with open(args.out, "w") as out:
        out.write(
            "microprotein_id\tsp_hit_id\tsp_pident\tsp_qcov\tsp_aln_len\t"
            "sp_evalue\tsp_bitscore\tsp_hit_title\n"
        )
        for mp_id in sorted(query_len):
            hit = best.get(mp_id)
            if hit is None:
                out.write(f"{mp_id}\t\t\t\t\t\t\t\n")
                continue
            out.write(
                "\t".join(
                    [
                        mp_id,
                        hit["sseqid"],
                        f"{hit['pident']:.2f}",
                        f"{hit['qcov']:.2f}",
                        str(hit["aln_len"]),
                        str(hit["evalue"]),
                        f"{hit['bitscore']:.1f}",
                        hit["stitle"],
                    ]
                )
                + "\n"
            )

    print(f"[swissprot_homology] queries: {len(query_len)}, BLAST rows: {rows}")
    print(f"[swissprot_homology] queries with a hit: {len(best)}")


if __name__ == "__main__":
    main()

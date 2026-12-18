#!/usr/bin/env python3
"""Match candidates against the GENCODE Ribo-seq ORF catalogue.

This is the closest thing to experimental translation evidence available
without running Ribo-seq. The catalogue is a consensus set of ORFs found to
be translated across many published Ribo-seq experiments, distributed by
GENCODE as BED12 on GRCh38:

    https://www.gencodegenes.org/pages/riboseq_orfs/

A candidate is matched on reading frame and termination rather than on plain
overlap, because two ORFs that share sequence but stop at different places
are different peptides:

  exact      identical exon-block structure
  same_stop  same stop codon position on the same strand: same reading frame
             and the same C-terminus, differing only at the start codon
  overlap    blocks overlap but termination differs
  none       no overlap

Coordinates must be on the same assembly. The catalogue is GRCh38, so a
GRCh38 genome and annotation are required; chromosome naming (chr1 vs 1) is
normalised here.
"""

from __future__ import annotations

import argparse
import csv
import sys
from bisect import bisect_left
from collections import defaultdict

from orfutils import iter_gtf, parse_gtf_attributes, smart_open, stop_coordinate

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


def normalise_chrom(chrom: str) -> str:
    chrom = chrom.strip()
    if chrom.startswith("chr"):
        chrom = chrom[3:]
    if chrom in {"M", "MT"}:
        return "M"
    return chrom


def load_catalog(path: str):
    """Return catalogue ORFs as block structures keyed for matching."""
    by_exact: dict[tuple, str] = {}
    by_stop: dict[tuple, list[str]] = defaultdict(list)
    intervals: dict[tuple[str, str], list[tuple[int, int, str]]] = defaultdict(list)
    total = 0

    with smart_open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 12:
                continue
            chrom = normalise_chrom(cols[0])
            chrom_start = int(cols[1])
            name = cols[3]
            strand = cols[5]
            block_count = int(cols[9])
            block_sizes = [int(x) for x in cols[10].rstrip(",").split(",") if x != ""]
            block_starts = [int(x) for x in cols[11].rstrip(",").split(",") if x != ""]
            if len(block_sizes) != block_count or len(block_starts) != block_count:
                continue

            blocks = []
            for size, offset in zip(block_sizes, block_starts):
                start = chrom_start + offset + 1  # 1-based inclusive
                blocks.append((start, start + size - 1))
            blocks.sort()
            total += 1

            by_exact[(chrom, strand, tuple(blocks))] = name
            by_stop[(chrom, strand, stop_coordinate(blocks, strand))].append(name)
            intervals[(chrom, strand)].append(
                (min(b[0] for b in blocks), max(b[1] for b in blocks), name)
            )

    index = {}
    for key, items in intervals.items():
        items.sort()
        starts = [i[0] for i in items]
        longest = max((i[1] - i[0] + 1) for i in items)
        index[key] = (items, starts, longest)
    return by_exact, by_stop, index, total


def overlapping_names(index, chrom, strand, span_start, span_end, limit=5):
    """Overlapping catalogue ORFs, bounded by the longest interval present."""
    entry = index.get((chrom, strand))
    if entry is None:
        return []
    items, starts, longest = entry
    lo = bisect_left(starts, span_start - longest)
    hits = []
    for start, end, name in items[lo:]:
        if start > span_end:
            break
        if end >= span_start:
            hits.append(name)
            if len(hits) >= limit:
                break
    return hits


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--orf_gtf", required=True)
    ap.add_argument("--catalog_bed", required=True)
    ap.add_argument("--orfs", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    by_exact, by_stop, index, total = load_catalog(args.catalog_bed)
    print(f"[riboseq_catalog_overlap] catalogue ORFs loaded: {total}")
    if total == 0:
        raise SystemExit(f"No BED12 records parsed from {args.catalog_bed}")

    blocks_by_mp: dict[str, list[tuple[int, int]]] = defaultdict(list)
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
        blocks_by_mp[mp_id].append((start, end))
        chrom_of[mp_id] = normalise_chrom(chrom)
        strand_of[mp_id] = strand

    all_ids = []
    with open(args.orfs, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            all_ids.append(row["microprotein_id"])

    counts = defaultdict(int)
    with open(args.out, "w") as out:
        out.write("microprotein_id\triboseq_match\triboseq_orf_ids\n")
        for mp_id in all_ids:
            blocks = sorted(blocks_by_mp.get(mp_id, []))
            if not blocks:
                out.write(f"{mp_id}\tnone\t\n")
                counts["none"] += 1
                continue

            chrom = chrom_of[mp_id]
            strand = strand_of[mp_id]

            exact = by_exact.get((chrom, strand, tuple(blocks)))
            if exact:
                match, names = "exact", [exact]
            else:
                stop = stop_coordinate(blocks, strand)
                # Allow the stop codon to be included or excluded by either side.
                stop_hits = []
                for shift in (0, 3, -3):
                    candidate = stop + (shift if strand == "+" else -shift)
                    stop_hits.extend(by_stop.get((chrom, strand, candidate), []))
                if stop_hits:
                    match, names = "same_stop", sorted(set(stop_hits))[:5]
                else:
                    span_start = min(b[0] for b in blocks)
                    span_end = max(b[1] for b in blocks)
                    names = overlapping_names(
                        index, chrom, strand, span_start, span_end
                    )
                    match = "overlap" if names else "none"

            counts[match] += 1
            out.write(f"{mp_id}\t{match}\t{','.join(names)}\n")

    print("[riboseq_catalog_overlap] match summary:")
    for key in ("exact", "same_stop", "overlap", "none"):
        print(f"    {key:10s} {counts[key]}")
    supported = counts["exact"] + counts["same_stop"]
    print(
        f"[riboseq_catalog_overlap] candidates with published translation "
        f"evidence (exact or same_stop): {supported}"
    )


if __name__ == "__main__":
    main()

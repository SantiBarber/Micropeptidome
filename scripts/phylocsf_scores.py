#!/usr/bin/env python3
"""Optional: codon-level evolutionary selection from PhyloCSF bigWig tracks.

PhyloCSF scores how much a region looks like it is evolving under
protein-coding constraint. It is an independent line of evidence from
everything else here, and positive scores are good support for a real
microprotein. It is weak evidence *against* one, since short and
lineage-specific peptides are often not conserved, so a negative score never
removes a candidate in this workflow.

The published tracks are per reading frame and per strand, named like
PhyloCSF+0 / PhyloCSF+1 / ... / PhyloCSF-2. Point `phylocsf_bw` at a path
containing `{frame}` to use all three tracks on the candidate's strand and
keep the best score, which avoids depending on the tracks' frame-indexing
convention:

    phylocsf_bw: /refs/PhyloCSF{frame}.bw      # frame in +0,+1,+2,-0,-1,-2

A path without `{frame}` is used as a single track.

NOTE: this layer is off by default and has not been run end to end here,
because the PhyloCSF tracks are not present on this cluster. Check the first
few scores by hand before relying on it.
"""

from __future__ import annotations

import argparse
import csv
import os
import shutil
import subprocess
import sys
from collections import defaultdict

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


def run_bigwig_average(bigwig: str, bed: str, out_tab: str) -> dict[str, float]:
    """Mean score per BED name via UCSC bigWigAverageOverBed."""
    exe = shutil.which("bigWigAverageOverBed")
    if exe is None:
        raise SystemExit(
            "bigWigAverageOverBed not found. It is provided by the "
            "ucsc-bigwigaverageoverbed conda package (see envs/phylocsf.yaml)."
        )
    result = subprocess.run(
        [exe, bigwig, bed, out_tab], text=True, capture_output=True
    )
    if result.returncode != 0:
        raise SystemExit(
            f"bigWigAverageOverBed failed on {bigwig}:\n{result.stderr}"
        )

    scores: dict[str, float] = {}
    with open(out_tab) as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 6:
                continue
            # name size covered sum mean0 mean
            scores[cols[0]] = float(cols[5])
    return scores


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--orf_bed", required=True, help="orf_cds_bed.py output")
    ap.add_argument("--bigwig", required=True, help="Path, optionally with {frame}")
    ap.add_argument("--orfs", required=True)
    ap.add_argument("--tmpdir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    os.makedirs(args.tmpdir, exist_ok=True)

    strand_of: dict[str, str] = {}
    blocks_bed: dict[str, list[str]] = defaultdict(list)
    with open(args.orf_bed) as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 6:
                continue
            mp_id = cols[3].split("|", 1)[0]
            strand_of[mp_id] = cols[5]
            # bigWigAverageOverBed keys on the name column; one row per block
            # would split a candidate, so give every block the same name and
            # let the tool average over all of them.
            blocks_bed[cols[5]].append(
                "\t".join([cols[0], cols[1], cols[2], mp_id, "0", cols[5]])
            )

    templated = "{frame}" in args.bigwig
    results: dict[str, float] = {}

    for strand, rows in blocks_bed.items():
        bed_path = os.path.join(args.tmpdir, f"blocks{'plus' if strand == '+' else 'minus'}.bed")
        with open(bed_path, "w") as out:
            out.write("\n".join(rows) + "\n")

        frames = [f"{strand}{i}" for i in range(3)] if templated else [None]
        for frame in frames:
            bigwig = args.bigwig.format(frame=frame) if frame else args.bigwig
            if not os.path.exists(bigwig):
                print(f"[phylocsf] missing track, skipping: {bigwig}")
                continue
            tab = os.path.join(args.tmpdir, f"scores_{frame or 'single'}.tab")
            scores = run_bigwig_average(bigwig, bed_path, tab)
            print(f"[phylocsf] {bigwig}: {len(scores)} candidates scored")
            for mp_id, value in scores.items():
                if value > results.get(mp_id, float("-inf")):
                    results[mp_id] = value

    if not results:
        raise SystemExit(
            "No PhyloCSF scores were produced. Check that phylocsf_bw points at "
            "existing bigWig files."
        )

    order = []
    with open(args.orfs, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            order.append(row["microprotein_id"])

    with open(args.out, "w") as out:
        out.write("microprotein_id\tphylocsf_score\n")
        for mp_id in order:
            value = results.get(mp_id)
            out.write(f"{mp_id}\t{'' if value is None else f'{value:.4f}'}\n")

    positive = sum(1 for v in results.values() if v > 0)
    print(f"[phylocsf] candidates scored: {len(results)}, with a positive score: {positive}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Score candidate start codons with TIS Transformer.

TIS Transformer (Clauwaert et al., NAR Genomics and Bioinformatics 2023,
part of the `transcript_transformer` package) predicts translation initiation
sites from transcript nucleotide sequence alone. It needs no Ribo-seq, which
is what makes it usable here, and it is a transformer rather than a
physicochemical-feature classifier, so it is independent of both PSAURON and
ShortStop.

Only the transcripts that actually host a candidate are scored, which keeps
the run proportional to the candidate set rather than to the transcriptome.

Output: one row per candidate with the model's score at its start codon, plus
the best score anywhere on the host transcript for context.
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
import subprocess
import sys
from collections import defaultdict

from orfutils import read_fasta, write_fasta

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))

# transcript_transformer 1.1.1 names the score column "output". The more
# explicit names are tried first so a future release that renames it to
# something self-describing still wins, and "output" stays as the fallback
# rather than the expectation.
SCORE_HINTS = ("tis_transformer_score", "tis_score", "score", "output")
POSITION_HINTS = ("TIS_pos", "tis_pos", "start")
TRANSCRIPT_HINTS = ("transcript_id", "seqname", "ORF_id", "orf_id")


def pick_column(columns, hints, label):
    lowered = {c.lower(): c for c in columns}
    for hint in hints:
        if hint.lower() in lowered:
            return lowered[hint.lower()]
    for hint in hints:
        for column in columns:
            if hint.lower() in column.lower():
                return column
    raise SystemExit(
        f"Could not find a {label} column in the TIS Transformer output. "
        f"Columns present: {list(columns)}"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--transcriptome_fa", required=True)
    ap.add_argument("--orfs", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--model", default="human")
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--accelerator", default="cpu")
    ap.add_argument("--executable", default="tis_transformer")
    args = ap.parse_args()

    os.makedirs(args.workdir, exist_ok=True)

    # Candidates, and the transcript position of each start codon.
    order: list[str] = []
    starts: dict[str, tuple[str, int]] = {}
    by_transcript: dict[str, list[tuple[str, int]]] = defaultdict(list)
    with open(args.orfs, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            mp_id = row["microprotein_id"]
            tx_id = row["representative_transcript_id"]
            tx_start = int(row["representative_tx_start"])
            order.append(mp_id)
            starts[mp_id] = (tx_id, tx_start)
            by_transcript[tx_id].append((mp_id, tx_start))

    # Both the subset FASTA and the predictions are derived from these two,
    # so freshness is measured against them rather than against each other:
    # rewriting the subset on every call would make the predictions look stale
    # and buy back the hours this is trying to save.
    sources = (args.orfs, args.transcriptome_fa)

    subset_fa = os.path.join(args.workdir, "host_transcripts.fa")
    if is_fresh(subset_fa, sources):
        print(f"[tis_transformer] reusing host transcript subset: {subset_fa}")
    else:
        written = 0
        tmp = subset_fa + ".tmp"
        with open(tmp, "w") as out:
            for seq_id, _desc, sequence in read_fasta(args.transcriptome_fa):
                if seq_id in by_transcript:
                    write_fasta(out, seq_id, sequence.upper())
                    written += 1
        print(f"[tis_transformer] host transcripts to score: {written}")
        if written == 0:
            os.unlink(tmp)
            raise SystemExit("No host transcript sequences were found.")
        os.replace(tmp, subset_fa)

    # Inference takes hours on CPU; every step after it takes seconds. If a
    # previous attempt got as far as writing predictions and then failed
    # downstream -- a renamed column, a parsing bug -- rerunning should not pay
    # for the model again. Reuse only predictions newer than both inputs, which
    # is the same staleness test Snakemake applies to the rule itself.
    existing = find_predictions(args.workdir)
    if existing is not None and is_fresh(existing, sources):
        print(
            f"[tis_transformer] reusing predictions newer than the inputs: {existing}",
            flush=True,
        )
    else:
        run_inference(args, subset_fa)

    predictions_path = find_predictions(args.workdir)
    if predictions_path is None:
        raise SystemExit(f"TIS Transformer produced no CSV output under {args.workdir}")
    print(f"[tis_transformer] reading predictions from {predictions_path}")

    parse_predictions(args, predictions_path, order, starts, by_transcript)


def find_predictions(workdir):
    """The predictions CSV, ignoring the redundant/novel variants."""
    csv_files = sorted(
        p
        for p in glob.glob(os.path.join(workdir, "**", "*.csv"), recursive=True)
        if not any(tag in os.path.basename(p) for tag in ("redundant", "novel"))
    )
    return csv_files[0] if csv_files else None


def is_fresh(path, inputs) -> bool:
    try:
        produced = os.path.getmtime(path)
    except OSError:
        return False
    if os.path.getsize(path) == 0:
        return False
    for source in inputs:
        try:
            if os.path.getmtime(source) > produced:
                return False
        except OSError:
            return False
    return True


def run_inference(args, subset_fa) -> None:
    cmd = [
        args.executable,
        "--fasta",
        subset_fa,
        "--model",
        args.model,
        "--fold",
        str(args.fold),
        "--accelerator",
        args.accelerator,
    ]
    print("[tis_transformer] running:", " ".join(cmd), flush=True)
    result = subprocess.run(cmd, cwd=args.workdir, text=True, capture_output=True)
    sys.stdout.write(result.stdout)
    sys.stderr.write(result.stderr)
    if result.returncode != 0:
        raise SystemExit(
            f"tis_transformer exited with status {result.returncode}. "
            "Set run_tis_transformer: false in config/general_config.yaml to skip this layer."
        )


def parse_predictions(args, predictions_path, order, starts, by_transcript) -> None:
    with open(predictions_path, newline="") as fh:
        sample = fh.read(8192)
        fh.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",\t")
        except csv.Error:
            dialect = csv.excel
        reader = csv.DictReader(fh, dialect=dialect)
        columns = reader.fieldnames or []
        score_col = pick_column(columns, SCORE_HINTS, "score")
        pos_col = pick_column(columns, POSITION_HINTS, "TIS position")
        tx_col = pick_column(columns, TRANSCRIPT_HINTS, "transcript")
        print(
            f"[tis_transformer] using columns: transcript={tx_col}, "
            f"position={pos_col}, score={score_col}"
        )

        at_position: dict[tuple[str, int], float] = {}
        best_on_tx: dict[str, float] = {}
        for row in reader:
            tx_id = (row.get(tx_col) or "").strip()
            if not tx_id:
                continue
            # ORF_id is "<transcript_id>_<TIS_pos>"; strip the suffix if needed.
            if tx_id not in by_transcript and "_" in tx_id:
                tx_id = tx_id.rsplit("_", 1)[0]
            try:
                position = int(float(row.get(pos_col)))
                score = float(row.get(score_col))
            except (TypeError, ValueError):
                continue
            key = (tx_id, position)
            if score > at_position.get(key, -1.0):
                at_position[key] = score
            if score > best_on_tx.get(tx_id, -1.0):
                best_on_tx[tx_id] = score

    scored = 0
    with open(args.out, "w") as out:
        out.write("microprotein_id\ttis_score\ttis_best_on_transcript\n")
        for mp_id in order:
            tx_id, tx_start = starts[mp_id]
            score = at_position.get((tx_id, tx_start))
            best = best_on_tx.get(tx_id)
            if score is not None:
                scored += 1
            out.write(
                f"{mp_id}\t"
                f"{'' if score is None else f'{score:.6f}'}\t"
                f"{'' if best is None else f'{best:.6f}'}\n"
            )

    print(f"[tis_transformer] candidates with a score at their start: {scored}/{len(order)}")
    if scored == 0:
        print(
            "[tis_transformer] WARNING: no start positions matched. Check that "
            "TIS_pos is 1-based and refers to the same transcript ids."
        )


if __name__ == "__main__":
    main()

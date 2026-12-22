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

# The columns transcript_transformer writes, named outright rather than
# guessed at. envs/tis_transformer.yaml pins the version, so these are a
# fixed contract with a known release; if that pin moves and the names change,
# this fails immediately and says which column is missing.
#
# Guessing was worse than useless here. An earlier version tried a list of
# plausible names and fell back to substring matching, which could not find
# "output" (the score column) and threw away 8h20m of inference on the error.
# Worse, a substring rule can match the WRONG column and be believed: a future
# "output_path" or "score_type" would sail through and produce silent nonsense.
# A wrong number is more expensive than a loud failure.
TRANSCRIPT_COLUMN = "transcript_id"
POSITION_COLUMN = "TIS_pos"          # 1-based along the transcript
SCORE_COLUMN = "output"              # P(TIS) at that position

# transcript_transformer drops any transcript longer than this without
# comment: it returns fewer rows than it was given and logs nothing. Long
# StringTie models are mostly readthrough and intron-retention artefacts, but
# they carry many ORFs, so the silent loss is much larger than the transcript
# count suggests. Recorded per candidate so it can never pass as a low score.
MAX_MODEL_TRANSCRIPT_NT = 30000

STATUS_SCORED = "scored"
STATUS_TOO_LONG = "not_scored_host_transcript_over_30kb"
STATUS_NO_SITE = "not_scored_no_predicted_site_at_start"  # model ran, no site above its threshold
STATUS_ABSENT = "not_scored_transcript_absent_from_model_output"


def require_columns(columns) -> None:
    missing = [
        c
        for c in (TRANSCRIPT_COLUMN, POSITION_COLUMN, SCORE_COLUMN)
        if c not in columns
    ]
    if missing:
        raise SystemExit(
            "TIS Transformer output is missing expected column(s): "
            f"{', '.join(missing)}. Columns present: {list(columns)}. "
            "This usually means transcript_transformer changed its output "
            "format; check the version pinned in envs/tis_transformer.yaml."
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
    # Needed on both paths -- fresh or reused -- to tell a transcript the model
    # declined to score from one it scored and dismissed. Streamed, so the
    # sequences are never all held in memory at once.
    tx_lengths = fasta_lengths(subset_fa)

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

    parse_predictions(args, predictions_path, order, starts, by_transcript, tx_lengths)


def fasta_lengths(path) -> dict:
    """{sequence id: length}, without holding the sequences."""
    lengths: dict[str, int] = {}
    name = None
    total = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = total
                name = line[1:].split()[0]
                total = 0
            else:
                total += len(line.strip())
    if name is not None:
        lengths[name] = total
    return lengths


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


def parse_predictions(args, predictions_path, order, starts, by_transcript, tx_lengths) -> None:
    with open(predictions_path, newline="") as fh:
        sample = fh.read(8192)
        fh.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",\t")
        except csv.Error:
            dialect = csv.excel
        reader = csv.DictReader(fh, dialect=dialect)
        columns = reader.fieldnames or []
        require_columns(columns)
        tx_col, pos_col, score_col = (
            TRANSCRIPT_COLUMN,
            POSITION_COLUMN,
            SCORE_COLUMN,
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

    # Why a candidate has no score matters, and the tier logic cannot tell
    # "the model scored this near zero" from "the model never saw it" once
    # both are an empty cell. tis_status keeps them apart.
    # best_on_tx only holds transcripts with at least one site above the
    # model's own reporting threshold, so it cannot stand for "the model saw
    # this transcript". Length can: everything at or under the cap was
    # submitted and scored, whether or not any site cleared the threshold.
    counts: dict[str, int] = {}
    with open(args.out, "w") as out:
        out.write("microprotein_id\ttis_score\ttis_best_on_transcript\ttis_status\n")
        for mp_id in order:
            tx_id, tx_start = starts[mp_id]
            score = at_position.get((tx_id, tx_start))
            best = best_on_tx.get(tx_id)
            if score is not None:
                status = STATUS_SCORED
            elif tx_lengths.get(tx_id, 0) > MAX_MODEL_TRANSCRIPT_NT:
                status = STATUS_TOO_LONG
            elif tx_id in tx_lengths:
                status = STATUS_NO_SITE
            else:
                status = STATUS_ABSENT
            counts[status] = counts.get(status, 0) + 1
            out.write(
                f"{mp_id}\t"
                f"{'' if score is None else f'{score:.6f}'}\t"
                f"{'' if best is None else f'{best:.6f}'}\t"
                f"{status}\n"
            )

    scored = counts.get(STATUS_SCORED, 0)
    print(f"[tis_transformer] candidates with a score at their start: {scored}/{len(order)}")
    for status in (STATUS_TOO_LONG, STATUS_ABSENT, STATUS_NO_SITE):
        if counts.get(status):
            print(f"[tis_transformer]   {status}: {counts[status]}")
    over = sum(1 for t, L in tx_lengths.items() if L > MAX_MODEL_TRANSCRIPT_NT)
    if over:
        print(
            f"[tis_transformer] {over} host transcripts exceed "
            f"{MAX_MODEL_TRANSCRIPT_NT} nt and are dropped by the model without "
            "warning; their candidates are marked, not scored zero."
        )
    if scored == 0:
        print(
            "[tis_transformer] WARNING: no start positions matched. Check that "
            "TIS_pos is 1-based and refers to the same transcript ids."
        )


if __name__ == "__main__":
    main()

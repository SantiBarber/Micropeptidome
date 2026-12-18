#!/usr/bin/env python3
"""Optional: fold ShortStop predictions into the candidate table.

ShortStop classifies short peptides as secreted / anchored / membrane from
physicochemical features. That is a prediction about what a peptide would do
if it were made, not about whether it is translated, so in this workflow it
annotates candidates and never decides which ones are kept.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


def clean_id(value: str) -> str:
    return re.sub(r'^"+|"+$', "", str(value).strip()).strip("'")


def read_table(path: Path) -> tuple[list[str], list[dict]]:
    with open(path, newline="") as fh:
        sample = fh.read(8192)
        fh.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",\t")
        except csv.Error:
            dialect = csv.excel
        reader = csv.DictReader(fh, dialect=dialect)
        return list(reader.fieldnames or []), list(reader)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--shortstop_dir", required=True)
    ap.add_argument("--pred_csv", default="sams.csv")
    ap.add_argument("--orfs", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    pred_path = Path(args.shortstop_dir) / "predictions" / args.pred_csv
    if not pred_path.exists():
        raise SystemExit(f"ShortStop predictions not found: {pred_path}")

    columns, rows = read_table(pred_path)
    id_col = next(
        (c for c in columns if c.lower() in {"orf_id", "gene_id", "transcript_id"}),
        None,
    )
    if id_col is None:
        raise SystemExit(f"No id column in {pred_path}. Columns: {columns}")

    prob_col = next((c for c in columns if "probab" in c.lower()), None)
    class_col = next(
        (c for c in columns if c.lower() in {"classification", "class", "prediction"}),
        None,
    )

    by_id: dict[str, tuple[str, str]] = {}
    for row in rows:
        mp_id = clean_id(row.get(id_col, ""))
        if not mp_id:
            continue
        probability = row.get(prob_col, "") if prob_col else ""
        classification = row.get(class_col, "") if class_col else ""
        by_id[mp_id] = (str(probability), str(classification))

    order = []
    with open(args.orfs, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            order.append(row["microprotein_id"])

    matched = 0
    with open(args.out, "w") as out:
        out.write("microprotein_id\tshortstop_probability\tshortstop_class\n")
        for mp_id in order:
            probability, classification = by_id.get(mp_id, ("", ""))
            if classification or probability:
                matched += 1
            out.write(f"{mp_id}\t{probability}\t{classification}\n")

    print(f"[shortstop_table] predictions read: {len(by_id)}")
    print(f"[shortstop_table] candidates annotated: {matched}/{len(order)}")


if __name__ == "__main__":
    main()

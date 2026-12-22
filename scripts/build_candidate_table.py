#!/usr/bin/env python3
"""Join the evidence layers and assign candidate tiers.

Every ORF that reached this point stays in the table. Candidates that fail a
filter are kept with pass_filter = 0 and an exclusion_reason, so the count of
what was removed, and why, is visible rather than implicit.

Tiers
-----
  1  matched in the GENCODE Ribo-seq ORF catalogue (exact structure, or same
     reading frame and same stop codon). Published experimental evidence that
     this ORF is translated in human tissue.
  2  no catalogue match, but passes the filters and is supported by both the
     coding-potential models (PSAURON, TIS Transformer) and at least one of
     initiation context or evolutionary selection.
  3  passes the filters; prediction only.
  -  excluded (see exclusion_reason).

Interpreting the counts that follow
-----------------------------------
RNA-seq measures transcript abundance, not translation. For a candidate that
sits out of frame inside a coding gene, the reads over its CDS are the host
mRNA's reads, and no RNA-seq analysis can separate them. host_transcript_tpm
and annotation_class are carried into the table so this is explicit for every
row rather than discovered later.
"""

from __future__ import annotations

import argparse

import pandas as pd

NOVEL_CLASSES = {"intergenic_ORF", "lncRNA_ORF", "intronic_ORF"}
ALT_CLASSES = {"intORF", "uoORF", "doORF", "CDS_variant"}
UTR_CLASSES = {"uORF", "dORF", "UTR_ORF"}


def read_tsv(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_values=[""])


def to_num(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def class_group(value: str) -> str:
    if value in NOVEL_CLASSES:
        return "novel_coding"
    if value in ALT_CLASSES:
        return "altORF"
    if value in UTR_CLASSES:
        return "utr_ORF"
    if value in {"pseudogene_ORF"}:
        return "pseudogene"
    if value in {"CDS_fragment"}:
        return "known_cds"
    return "other"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--orfs", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--homology", required=True)
    ap.add_argument("--kozak", required=True)
    ap.add_argument("--transcript_support", required=True)
    ap.add_argument("--riboseq")
    ap.add_argument("--tis")
    ap.add_argument("--phylocsf")
    ap.add_argument("--shortstop")
    ap.add_argument("--min_tis_score", type=float, default=0.1)
    ap.add_argument("--min_psauron", type=float, default=0.5)
    ap.add_argument("--max_known_pident", type=float, default=90.0)
    ap.add_argument("--max_known_qcov", type=float, default=80.0)
    ap.add_argument("--drop_cds_fragments", action="store_true")
    ap.add_argument("--drop_known_proteins", action="store_true")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    df = read_tsv(args.orfs)
    n_start = len(df)

    for path in (args.annotation, args.homology, args.kozak):
        df = df.merge(read_tsv(path), on="microprotein_id", how="left")

    for path in (args.riboseq, args.tis, args.phylocsf, args.shortstop):
        if path:
            df = df.merge(read_tsv(path), on="microprotein_id", how="left")

    if "riboseq_match" not in df.columns:
        df["riboseq_match"] = "not_checked"
        df["riboseq_orf_ids"] = ""
    if "tis_score" not in df.columns:
        df["tis_score"] = pd.NA
    if "tis_status" not in df.columns:
        df["tis_status"] = "not_run" if not args.tis else "unknown"
    else:
        df["tis_status"] = df["tis_status"].fillna("unknown")
    if "phylocsf_score" not in df.columns:
        df["phylocsf_score"] = pd.NA

    # Host transcript expression, taken over every transcript the ORF was
    # called on, not just the representative one.
    support = read_tsv(args.transcript_support)
    support_numeric = support.assign(
        max_tpm=to_num(support["max_tpm"]),
        n_samples_expressed=to_num(support["n_samples_expressed"]),
    ).set_index("transcript_id")

    tpm_by_tx = support_numeric["max_tpm"].to_dict()
    nsamp_by_tx = support_numeric["n_samples_expressed"].to_dict()
    novel_by_tx = support_numeric["is_novel"].to_dict()
    gene_by_tx = support_numeric["ref_gene_name"].to_dict()

    def host_stat(ids: str, table: dict, reducer):
        values = [table.get(t) for t in str(ids).split(",") if t]
        values = [v for v in values if v is not None and v == v]
        return reducer(values) if values else None

    df["host_transcript_tpm"] = df["source_transcript_ids"].map(
        lambda s: host_stat(s, tpm_by_tx, max)
    )
    df["host_transcript_n_samples"] = df["source_transcript_ids"].map(
        lambda s: host_stat(s, nsamp_by_tx, max)
    )
    df["host_transcript_is_novel"] = df["representative_transcript_id"].map(
        lambda t: novel_by_tx.get(t)
    )
    df["host_ref_gene_name"] = df["representative_transcript_id"].map(
        lambda t: gene_by_tx.get(t)
    )

    # Numeric views of the evidence columns.
    psauron = to_num(df.get("psauron_score"))
    tis = to_num(df.get("tis_score"))
    phylocsf = to_num(df.get("phylocsf_score"))
    pident = to_num(df.get("sp_pident"))
    qcov = to_num(df.get("sp_qcov"))
    annotation_class = df["annotation_class"].fillna("unclassified")
    kozak_class = df.get("kozak_class", pd.Series(["NA"] * len(df))).fillna("NA")
    riboseq_match = df["riboseq_match"].fillna("none")

    df["is_known_protein"] = (
        (pident >= args.max_known_pident) & (qcov >= args.max_known_qcov)
    ).fillna(False)
    df["riboseq_supported"] = riboseq_match.isin(["exact", "same_stop"])
    df["class_group"] = annotation_class.map(class_group)

    # Exclusions.
    reason = pd.Series([""] * len(df), index=df.index)
    if args.drop_cds_fragments:
        mask = annotation_class.eq("CDS_fragment") & ~df["riboseq_supported"]
        reason = reason.mask(mask & reason.eq(""), "in_frame_fragment_of_annotated_CDS")
    if args.drop_known_proteins:
        mask = df["is_known_protein"] & ~df["riboseq_supported"]
        reason = reason.mask(mask & reason.eq(""), "matches_known_protein")

    df["exclusion_reason"] = reason
    df["pass_filter"] = reason.eq("").astype(int)

    # Tiers.
    #
    # Tier 2 requires all three: PSAURON, a TIS Transformer score, and
    # supportive initiation context. A candidate the model never scored
    # therefore cannot reach tier 2, and that is deliberate rather than an
    # oversight. The large group this affects sits on host transcripts over
    # 30 kb, which transcript_transformer drops without comment; those are
    # mostly readthrough and intron-retention models rather than anything
    # physiological, so promoting them on two legs out of three would be
    # claiming evidence that was never gathered.
    #
    # What changed is honesty, not the threshold: tis_status records why each
    # candidate lacks a score, so "scored near zero" and "never scored" can be
    # told apart in the table instead of both reading as an empty cell.
    supportive_context = kozak_class.isin(["strong", "adequate"]) | (phylocsf > 0)
    model_support = (psauron >= args.min_psauron).fillna(False)
    if args.tis:
        model_support = model_support & (tis >= args.min_tis_score).fillna(False)

    tier = pd.Series(["excluded"] * len(df), index=df.index)
    passing = df["pass_filter"].eq(1)
    tier = tier.mask(passing, "3")
    tier = tier.mask(passing & model_support & supportive_context, "2")
    tier = tier.mask(passing & df["riboseq_supported"], "1")
    df["tier"] = tier

    front = [
        "microprotein_id",
        "tier",
        "pass_filter",
        "exclusion_reason",
        "annotation_class",
        "class_group",
        "chrom",
        "start",
        "end",
        "strand",
        "cds_blocks",
        "aa_len",
        "aa_seq",
        "riboseq_match",
        "psauron_score",
        "tis_score",
        "tis_status",
        "kozak_class",
        "phylocsf_score",
        "sp_pident",
        "sp_qcov",
        "sp_hit_id",
        "host_ref_gene_name",
        "host_transcript_tpm",
        "host_transcript_n_samples",
    ]
    ordered = [c for c in front if c in df.columns]
    ordered += [c for c in df.columns if c not in ordered]
    df = df[ordered]
    df.to_csv(args.out, sep="\t", index=False)

    # Report.
    print(f"[build_candidate_table] ORFs in: {n_start}")
    print(f"[build_candidate_table] passing filters: {int(df['pass_filter'].sum())}")
    excluded = df.loc[df["pass_filter"].eq(0), "exclusion_reason"].value_counts()
    for key, value in excluded.items():
        print(f"    excluded, {key}: {value}")
    print("[build_candidate_table] tiers:")
    for key, value in df["tier"].value_counts().sort_index().items():
        print(f"    tier {key}: {value}")
    print("[build_candidate_table] annotation classes (passing only):")
    passing_df = df[df["pass_filter"].eq(1)]
    for key, value in passing_df["annotation_class"].value_counts().items():
        print(f"    {key:18s} {value}")
    if args.riboseq:
        print(
            "[build_candidate_table] with published Ribo-seq support: "
            f"{int(passing_df['riboseq_supported'].sum())}"
        )


if __name__ == "__main__":
    main()

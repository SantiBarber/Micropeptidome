"""Evidence layers used to decide which ORFs are credible microproteins.

Without Ribo-seq there is no direct measurement of translation in this data,
so the candidate set is built from independent, individually interpretable
lines of evidence rather than a single score:

  annotation_class  frame-aware relationship to the reference annotation.
                    An ORF that is in frame with, and inside, an annotated
                    CDS is a fragment of a known protein, not a microprotein.
  swissprot         homology to reviewed human proteins (removes known
                    proteins and their isoforms).
  riboseq_catalog   overlap with the GENCODE Ribo-seq ORF catalogue. This is
                    published, experimentally measured translation evidence
                    from other people's Ribo-seq, and is the strongest
                    positive evidence available here.
  tis_transformer   transformer model scoring translation initiation from
                    transcript sequence alone (no Ribo-seq needed).
  psauron           neural in-frame coding-potential score, from TD2.
  kozak             initiation context strength.
  phylocsf          optional codon-level evolutionary selection.
  shortstop         optional secreted/anchored/membrane classification. This
                    predicts a property of the peptide, not whether it is
                    translated, so it never gates the candidate set.
"""


rule reference_feature_bed:
    input:
        gtf=config["genome_gtf"],
        script=_repo_path("scripts/make_ref_feature_bed.py"),
    output:
        bed=ref_feature_bed(),
    threads: 1
    resources:
        mem_mb=int(config.get("mem_ref_bed_mb", 16000)),
        runtime=120,
    log:
        f"{REF_DIR}/make_ref_feature_bed.log",
    conda:
        "../envs/pydata.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.bed}")"

        python "{input.script}" \
          --gtf "{input.gtf}" \
          --out_bed "{output.bed}" \
          > "{log}" 2>&1

        test -s "{output.bed}"
        """


rule orf_cds_bed:
    input:
        gtf=microprotein_gtf(),
        script=_repo_path("scripts/orf_cds_bed.py"),
    output:
        bed=f"{EVIDENCE_DIR}/{COHORT}.orf_cds_blocks.bed",
    threads: 1
    resources:
        mem_mb=8000,
        runtime=60,
    conda:
        "../envs/pydata.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.bed}")"

        python "{input.script}" --orf_gtf "{input.gtf}" --out_bed "{output.bed}"
        test -s "{output.bed}"
        """


rule classify_orfs:
    """Frame-aware classification of each ORF against the reference."""
    input:
        orf_bed=f"{EVIDENCE_DIR}/{COHORT}.orf_cds_blocks.bed",
        ref_bed=ref_feature_bed(),
        orfs=microprotein_tsv(),
        script=_repo_path("scripts/classify_orfs.py"),
    output:
        tsv=annotation_class_tsv(),
    threads: int(config.get("threads_classify", 2))
    resources:
        mem_mb=int(config.get("mem_classify_mb", 24000)),
        runtime=180,
    params:
        overlaps=f"{EVIDENCE_DIR}/{COHORT}.orf_ref_overlaps.tsv",
    log:
        f"{EVIDENCE_DIR}/{COHORT}.classify_orfs.log",
    conda:
        "../envs/bedtools.yaml"
    shell:
        r"""
        set -euo pipefail

        # Same-strand overlaps between candidate CDS blocks and reference
        # features. bedtools exits 0 with an empty file when nothing overlaps,
        # so a non-zero exit is a real error and must not be swallowed: that
        # would silently classify every candidate as intergenic.
        bedtools intersect -s -wo \
          -a "{input.orf_bed}" \
          -b "{input.ref_bed}" \
          > "{params.overlaps}"

        python "{input.script}" \
          --overlaps "{params.overlaps}" \
          --orfs "{input.orfs}" \
          --out "{output.tsv}" \
          > "{log}" 2>&1

        test -s "{output.tsv}"
        """


rule swissprot_blastdb:
    input:
        fa=SWISSPROT_FA,
    output:
        done=f"{REF_DIR}/swissprot/db.done",
    threads: 1
    resources:
        mem_mb=16000,
        runtime=120,
    params:
        prefix=f"{REF_DIR}/swissprot/swissprot",
    log:
        f"{REF_DIR}/swissprot/makeblastdb.log",
    conda:
        "../envs/blast.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{params.prefix}")"

        makeblastdb \
          -in "{input.fa}" \
          -dbtype prot \
          -out "{params.prefix}" \
          > "{log}" 2>&1

        touch "{output.done}"
        """


rule swissprot_homology:
    input:
        faa=microprotein_faa(),
        db_done=f"{REF_DIR}/swissprot/db.done",
        script=_repo_path("scripts/swissprot_homology.py"),
    output:
        tsv=homology_tsv(),
    threads: int(config.get("threads_blastp", 16))
    resources:
        mem_mb=int(config.get("mem_blastp_mb", 24000)),
        runtime=int(config.get("runtime_blastp_min", 480)),
    params:
        prefix=f"{REF_DIR}/swissprot/swissprot",
        evalue=float(config.get("blastp_evalue", 1e-3)),
        tmp=f"{EVIDENCE_DIR}/{COHORT}.blastp_tmp",
    log:
        f"{EVIDENCE_DIR}/{COHORT}.swissprot_homology.log",
    conda:
        "../envs/blast.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{params.tmp}"

        blastp \
          -query "{input.faa}" \
          -db "{params.prefix}" \
          -evalue {params.evalue} \
          -max_target_seqs 20 \
          -num_threads {threads} \
          -seg no \
          -outfmt "6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore stitle" \
          -out "{params.tmp}/blastp.tsv" \
          > "{log}" 2>&1

        python "{input.script}" \
          --faa "{input.faa}" \
          --blast "{params.tmp}/blastp.tsv" \
          --out "{output.tsv}" \
          >> "{log}" 2>&1

        test -s "{output.tsv}"
        """


if RIBOSEQ_BED:

    rule riboseq_catalog_overlap:
        """Match candidates against published Ribo-seq ORFs (GENCODE catalogue)."""
        input:
            orf_gtf=microprotein_gtf(),
            catalog=RIBOSEQ_BED,
            orfs=microprotein_tsv(),
            script=_repo_path("scripts/riboseq_catalog_overlap.py"),
        output:
            tsv=riboseq_tsv(),
        threads: 1
        resources:
            mem_mb=16000,
            runtime=120,
        log:
            f"{EVIDENCE_DIR}/{COHORT}.riboseq_catalog.log",
        conda:
            "../envs/pydata.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "$(dirname "{output.tsv}")"

            python "{input.script}" \
              --orf_gtf "{input.orf_gtf}" \
              --catalog_bed "{input.catalog}" \
              --orfs "{input.orfs}" \
              --out "{output.tsv}" \
              > "{log}" 2>&1

            test -s "{output.tsv}"
            """


if RUN_TIS_TRANSFORMER:

    rule tis_transformer:
        """Transformer scoring of translation initiation, sequence only."""
        input:
            fa=transcriptome_fa(),
            orfs=microprotein_tsv(),
            script=_repo_path("scripts/run_tis_transformer.py"),
        output:
            tsv=tis_transformer_tsv(),
        threads: int(config.get("threads_tis_transformer", 8))
        resources:
            mem_mb=int(config.get("mem_tis_transformer_mb", 64000)),
            runtime=int(config.get("runtime_tis_transformer_min", 1440)),
            slurm_partition=config.get("tis_transformer_partition", "main"),
            slurm_extra=config.get("tis_transformer_slurm_extra", ""),
        params:
            workdir=f"{EVIDENCE_DIR}/tis_transformer",
            model=config.get("tis_transformer_model", "human"),
            fold=int(config.get("tis_transformer_fold", 0)),
            accelerator=config.get("tis_transformer_accelerator", "cpu"),
        log:
            f"{EVIDENCE_DIR}/{COHORT}.tis_transformer.log",
        conda:
            "../envs/tis_transformer.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "{params.workdir}"

            # The conda-forge pandas and torch wheels need GLIBCXX_3.4.29,
            # which neither /lib64/libstdc++.so.6 nor the OHPC gcc 9.3.0 copy
            # on LD_LIBRARY_PATH provides; the env ships its own, so put it
            # first. Without this the import fails before any work starts.
            export LD_LIBRARY_PATH="${{CONDA_PREFIX}}/lib:${{LD_LIBRARY_PATH:-}}"

            python "{input.script}" \
              --transcriptome_fa "{input.fa}" \
              --orfs "{input.orfs}" \
              --workdir "{params.workdir}" \
              --model "{params.model}" \
              --fold {params.fold} \
              --accelerator "{params.accelerator}" \
              --out "{output.tsv}" \
              > "{log}" 2>&1

            test -s "{output.tsv}"
            """


rule kozak_context:
    input:
        fa=transcriptome_fa(),
        orfs=microprotein_tsv(),
        script=_repo_path("scripts/kozak_score.py"),
    output:
        tsv=kozak_tsv(),
    threads: 1
    resources:
        mem_mb=16000,
        runtime=60,
    log:
        f"{EVIDENCE_DIR}/{COHORT}.kozak.log",
    conda:
        "../envs/pydata.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.tsv}")"

        python "{input.script}" \
          --transcriptome_fa "{input.fa}" \
          --orfs "{input.orfs}" \
          --out "{output.tsv}" \
          > "{log}" 2>&1

        test -s "{output.tsv}"
        """


if RUN_PHYLOCSF:

    rule phylocsf_scores:
        input:
            bed=f"{EVIDENCE_DIR}/{COHORT}.orf_cds_blocks.bed",
            orfs=microprotein_tsv(),
            script=_repo_path("scripts/phylocsf_scores.py"),
        output:
            tsv=phylocsf_tsv(),
        threads: 1
        resources:
            mem_mb=16000,
            runtime=180,
        params:
            # Passed as a parameter, not an input: the path may carry a
            # {frame} placeholder, which Snakemake would read as a wildcard.
            bw=lambda wildcards: config["phylocsf_bw"],
            tmp=f"{EVIDENCE_DIR}/{COHORT}.phylocsf_tmp",
        log:
            f"{EVIDENCE_DIR}/{COHORT}.phylocsf.log",
        conda:
            "../envs/phylocsf.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "{params.tmp}"

            python "{input.script}" \
              --orf_bed "{input.bed}" \
              --bigwig "{params.bw}" \
              --orfs "{input.orfs}" \
              --tmpdir "{params.tmp}" \
              --out "{output.tsv}" \
              > "{log}" 2>&1

            test -s "{output.tsv}"
            """


if RUN_SHORTSTOP:

    rule shortstop_install:
        output:
            done=f"{EVIDENCE_DIR}/.shortstop_installed",
        threads: 1
        resources:
            mem_mb=4000,
            runtime=60,
        conda:
            "../envs/shortstop.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "$(dirname "{output.done}")"
            python -m pip install --no-deps \
              "git+https://github.com/brendan-miller-salk/ShortStop.git@{SHORTSTOP_REV}"
            touch "{output.done}"
            """

    rule shortstop_predict:
        input:
            installed=f"{EVIDENCE_DIR}/.shortstop_installed",
            genome=config["genome_fa"],
            gtf=microprotein_gtf(),
            orfs=microprotein_tsv(),
            script=_repo_path("scripts/shortstop_table.py"),
        output:
            tsv=shortstop_tsv(),
        threads: int(config.get("threads_shortstop", 8))
        resources:
            mem_mb=int(config.get("mem_shortstop_mb", 32000)),
            runtime=int(config.get("runtime_shortstop_min", 480)),
        params:
            workdir=f"{EVIDENCE_DIR}/shortstop",
            pred_csv=config.get("shortstop_pred_csv", "sams.csv"),
        log:
            f"{EVIDENCE_DIR}/{COHORT}.shortstop.log",
        conda:
            "../envs/shortstop.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "{params.workdir}"

            cd "{params.workdir}"
            unset PYTHONPATH || true
            export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${{LD_LIBRARY_PATH:-}}"
            cache_root="${{SLURM_TMPDIR:-${{TMPDIR:-/tmp}}}}/shortstop_{COHORT}"
            mkdir -p "$cache_root/numba" "$cache_root/xdg"
            export NUMBA_CACHE_DIR="$cache_root/numba"
            export XDG_CACHE_HOME="$cache_root/xdg"

            "$CONDA_PREFIX/bin/shortstop" predict \
              --genome "{input.genome}" \
              --putative_smorfs_gtf "{input.gtf}" \
              --outdir shortstop_output \
              --threads {threads} \
              > "{log}" 2>&1

            python "{input.script}" \
              --shortstop_dir shortstop_output \
              --pred_csv "{params.pred_csv}" \
              --orfs "{input.orfs}" \
              --out "{output.tsv}" \
              >> "{log}" 2>&1
            """


rule build_candidate_table:
    """Join every evidence layer and assign candidate tiers."""
    input:
        unpack(lambda wc: evidence_inputs(wc)),
        orfs=microprotein_tsv(),
        support=transcript_support_table(),
        script=_repo_path("scripts/build_candidate_table.py"),
    output:
        tsv=candidate_table(),
    threads: 1
    resources:
        mem_mb=int(config.get("mem_build_table_mb", 16000)),
        runtime=120,
    params:
        optional_args=lambda wc, input: " ".join(
            f"--{key} {getattr(input, key)}"
            for key in ("riboseq", "tis", "phylocsf", "shortstop")
            if hasattr(input, key)
        ),
        min_tis=float(config.get("tier_min_tis_score", 0.1)),
        min_psauron=float(config.get("tier_min_psauron", 0.5)),
        max_known_pident=float(config.get("tier_max_known_pident", 90.0)),
        max_known_qcov=float(config.get("tier_max_known_qcov", 80.0)),
        drop_cds_fragments=(
            "--drop_cds_fragments"
            if bool(config.get("drop_cds_fragments", True))
            else ""
        ),
        drop_known_proteins=(
            "--drop_known_proteins"
            if bool(config.get("drop_known_proteins", True))
            else ""
        ),
    log:
        f"{RESULTS_DIR}/{COHORT}.build_candidate_table.log",
    conda:
        "../envs/pydata.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.tsv}")"

        python "{input.script}" \
          --orfs "{input.orfs}" \
          --annotation "{input.annotation}" \
          --homology "{input.homology}" \
          --kozak "{input.kozak}" \
          --transcript_support "{input.support}" \
          {params.optional_args} \
          --min_tis_score {params.min_tis} \
          --min_psauron {params.min_psauron} \
          --max_known_pident {params.max_known_pident} \
          --max_known_qcov {params.max_known_qcov} \
          {params.drop_cds_fragments} \
          {params.drop_known_proteins} \
          --out "{output.tsv}" \
          > "{log}" 2>&1

        test -s "{output.tsv}"
        """

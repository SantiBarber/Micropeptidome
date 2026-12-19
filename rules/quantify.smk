"""Quantification.

The previous workflow built an RSEM/bowtie2 reference out of the smORF CDS
sequences alone and aligned 2x150 bp read pairs to 90-450 nt references with
--no-mixed --no-discordant. Fragments cannot fit inside the short targets, so
41% of ORFs under 150 nt had zero counts in every sample against 5% of ORFs
over 350 nt: the numbers measured ORF length as much as expression. Nothing
else was in the reference either, so reads from a host gene had nowhere to go
but the overlapping smORF.

Two quantifications replace it:

featureCounts over the candidate CDS blocks, from the genomic BAMs. Reads are
assigned in genomic space against the whole genome, so there is no short
-reference artefact and no forced assignment. Output is integer raw counts,
which is what DESeq2/edgeR expect. This is the primary matrix.

Salmon against the full cohort transcriptome, which gives host-transcript
abundance. An ORF inside a coding gene cannot be separated from its host mRNA
by RNA-seq alone, so the host transcript's level is reported alongside each
candidate rather than hidden.
"""


rule featurecounts_microproteins:
    input:
        saf=microprotein_saf(),
        bams=all_star_bams,
        bais=all_star_bais,
    output:
        counts=featurecounts_raw(),
        summary=f"{featurecounts_raw()}.summary",
    threads: int(config.get("threads_featurecounts", 16))
    resources:
        mem_mb=int(config.get("mem_featurecounts_mb", 32000)),
        runtime=int(config.get("runtime_featurecounts_min", 480)),
    params:
        strand=FEATURECOUNTS_STRAND,
        # -O counts a fragment for every candidate it overlaps. Candidates
        # overlap each other and their host genes, and each is tested on its
        # own, so every feature should see every fragment that covers it.
        # Counts stay integers, which fractional assignment would not.
        extra=config.get("featurecounts_extra", ""),
    log:
        f"{QUANT_DIR}/featurecounts/{COHORT}.featureCounts.log",
    conda:
        "../envs/featurecounts.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.counts}")"

        featureCounts \
          -F SAF \
          -a "{input.saf}" \
          -o "{output.counts}" \
          -p --countReadPairs \
          -B -C \
          -O \
          -s {params.strand} \
          -T {threads} \
          {params.extra} \
          {input.bams:q} \
          > "{log}" 2>&1

        test -s "{output.counts}"
        test -s "{output.summary}"
        """


rule microprotein_counts_matrix:
    input:
        counts=featurecounts_raw(),
        summary=f"{featurecounts_raw()}.summary",
        candidates=candidate_table(),
        script=_repo_path("scripts/featurecounts_to_matrix.py"),
    output:
        matrix=counts_matrix(),
        summary=counts_summary(),
    threads: 1
    resources:
        mem_mb=16000,
        runtime=60,
    params:
        restrict=(
            "--restrict_to_candidates"
            if bool(config.get("counts_restrict_to_candidates", True))
            else ""
        ),
    log:
        f"{RESULTS_DIR}/{COHORT}.counts_matrix.log",
    conda:
        "../envs/pydata.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.matrix}")"

        python "{input.script}" \
          --featurecounts "{input.counts}" \
          --summary "{input.summary}" \
          --candidates "{input.candidates}" \
          {params.restrict} \
          --out_matrix "{output.matrix}" \
          --out_summary "{output.summary}" \
          > "{log}" 2>&1

        test -s "{output.matrix}"
        """


rule deseq_inputs:
    input:
        matrix=counts_matrix(),
        candidates=candidate_table(),
        script=_repo_path("scripts/make_deseq_inputs.R"),
        # Only a real path becomes an input; an unset value must not become
        # an empty filename.
        metadata=config.get("sample_metadata_csv") or [],
    output:
        rds=deseq_inputs_rds(),
    threads: 1
    resources:
        mem_mb=16000,
        runtime=60,
    params:
        metadata_arg=lambda wc: (
            f"--metadata {config['sample_metadata_csv']}"
            if config.get("sample_metadata_csv")
            else ""
        ),
        sample_column=config.get("metadata_sample_column", "sample_id"),
    log:
        f"{RESULTS_DIR}/{COHORT}.deseq_inputs.log",
    conda:
        "../envs/r-base.yaml"
    shell:
        r"""
        set -euo pipefail

        Rscript "{input.script}" \
          --counts "{input.matrix}" \
          --candidates "{input.candidates}" \
          {params.metadata_arg} \
          --sample_column "{params.sample_column}" \
          --out_rds "{output.rds}" \
          > "{log}" 2>&1

        test -s "{output.rds}"
        """


rule transcript_context_matrices:
    """Host-transcript abundance per candidate, from the StringTie -e tables.

    `stringtie -e` already quantifies every merged transcript in every sample
    because the transcriptome filter needs it, so this is a pivot of numbers
    that are paid for regardless. It answers the question that decides how to
    read any candidate's counts: how abundant is the transcript carrying it?
    """
    input:
        abundances=all_sample_abundances,
        support=transcript_support_table(),
        candidates=candidate_table(),
        script=_repo_path("scripts/transcript_context_matrix.py"),
    output:
        transcript_tpm=transcript_tpm_matrix(),
        host_tpm=host_tpm_matrix(),
    threads: 1
    resources:
        mem_mb=int(config.get("mem_transcript_context_mb", 16000)),
        runtime=120,
    params:
        restrict=(
            "--restrict_to_candidates"
            if bool(config.get("counts_restrict_to_candidates", True))
            else ""
        ),
    log:
        f"{RESULTS_DIR}/{COHORT}.transcript_context.log",
    conda:
        "../envs/pydata.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.host_tpm}")"

        python "{input.script}" \
          --abundance {input.abundances:q} \
          --support "{input.support}" \
          --candidates "{input.candidates}" \
          {params.restrict} \
          --out_transcript_tpm "{output.transcript_tpm}" \
          --out_host_tpm "{output.host_tpm}" \
          > "{log}" 2>&1

        test -s "{output.transcript_tpm}"
        test -s "{output.host_tpm}"
        """


# --------------------------------------------------------------------------
# Salmon transcript quantification (optional, off by default)
#
# Nothing downstream consumes this: host-transcript context comes from the
# StringTie pivot above, at no extra compute. Salmon earns its cost only if
# you want formal transcript-level differential expression as a separate
# analysis, where estimated counts and effective lengths matter. Enable with
# quantify_transcripts: true.
# --------------------------------------------------------------------------

if QUANTIFY_TRANSCRIPTS:

    rule salmon_index:
        input:
            fa=transcriptome_fa(),
            genome=config["genome_fa"],
        output:
            done=f"{salmon_index_dir()}/index.done",
        threads: int(config.get("threads_salmon_index", 16))
        resources:
            mem_mb=int(config.get("mem_salmon_index_mb", 64000)),
            runtime=int(config.get("runtime_salmon_index_min", 480)),
        params:
            index_dir=salmon_index_dir(),
            tmp=f"{QUANT_DIR}/salmon_index_tmp",
            use_decoys=int(bool(config.get("salmon_use_decoys", True))),
            kmer=int(config.get("salmon_kmer", 31)),
        log:
            f"{QUANT_DIR}/salmon_index.log",
        conda:
            "../envs/salmon.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "{params.tmp}" "{params.index_dir}"

            if [ "{params.use_decoys}" -eq 1 ]; then
              # Decoy-aware index: genomic sequence competes for reads that do
              # not truly come from the assembled transcriptome.
              grep '^>' "{input.genome}" | cut -d ' ' -f 1 | sed 's/^>//' \
                > "{params.tmp}/decoys.txt"
              cat "{input.fa}" "{input.genome}" > "{params.tmp}/gentrome.fa"
              salmon index \
                -t "{params.tmp}/gentrome.fa" \
                -d "{params.tmp}/decoys.txt" \
                -i "{params.index_dir}" \
                -k {params.kmer} \
                -p {threads} \
                > "{log}" 2>&1
            else
              salmon index \
                -t "{input.fa}" \
                -i "{params.index_dir}" \
                -k {params.kmer} \
                -p {threads} \
                > "{log}" 2>&1
            fi

            rm -rf "{params.tmp}"
            touch "{output.done}"
            """

    rule salmon_quant:
        input:
            r1=trimmed_r1_in,
            r2=trimmed_r2_in,
            index_done=f"{salmon_index_dir()}/index.done",
        output:
            quant=salmon_quant_sf(),
        threads: int(config.get("threads_salmon_quant", 12))
        resources:
            mem_mb=int(config.get("mem_salmon_quant_mb", 32000)),
            runtime=int(config.get("runtime_salmon_quant_min", 240)),
        params:
            index_dir=salmon_index_dir(),
            outdir=lambda wc: f"{QUANT_DIR}/salmon/{wc.sample}",
            libtype=SALMON_LIBTYPE,
        log:
            f"{QUANT_DIR}/salmon/{{sample}}/salmon.log",
        conda:
            "../envs/salmon.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "{params.outdir}"

            salmon quant \
              -i "{params.index_dir}" \
              -l "{params.libtype}" \
              -1 "{input.r1}" -2 "{input.r2}" \
              -o "{params.outdir}" \
              --validateMappings \
              --seqBias --gcBias \
              --threads {threads} \
              > "{log}" 2>&1

            test -s "{output.quant}"
            """

    rule transcript_counts:
        input:
            quants=all_salmon_quants,
            gtf=transcriptome_gtf(),
            script=_repo_path("scripts/make_transcript_counts.R"),
        output:
            rds=transcript_counts_rds(),
        threads: 1
        resources:
            mem_mb=int(config.get("mem_tximport_mb", 32000)),
            runtime=120,
        params:
            salmon_dir=f"{QUANT_DIR}/salmon",
        log:
            f"{RESULTS_DIR}/{COHORT}.transcript_counts.log",
        conda:
            "../envs/rstats.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "$(dirname "{output.rds}")"

            Rscript "{input.script}" \
              --salmon_dir "{params.salmon_dir}" \
              --gtf "{input.gtf}" \
              --out_rds "{output.rds}" \
              > "{log}" 2>&1

            test -s "{output.rds}"
            """

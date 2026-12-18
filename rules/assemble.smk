"""Transcript assembly and construction of the cohort transcriptome.

This is where the main defect of the previous workflow is fixed.

`stringtie --merge -G <reference>` copies every reference transcript into the
merged GTF whether or not the cohort expresses it, so ORF calling downstream
was mostly scanning GENCODE rather than the data. Here the merged set is
re-quantified in every sample with `stringtie -e` and then filtered to
transcripts the cohort actually expresses, which is the quantitative step the
canonical StringTie protocol prescribes.
"""


rule stringtie_assemble:
    input:
        bam=lambda wc: star_bam(wc.sample),
        bai=lambda wc: star_bai(wc.sample),
        ref_gtf=config["genome_gtf"],
    output:
        gtf=sample_assembly_gtf(),
    threads: int(config.get("threads_stringtie", 8))
    resources:
        mem_mb=int(config.get("mem_stringtie_mb", 16000)),
        runtime=int(config.get("runtime_stringtie_min", 240)),
    params:
        strand=STRINGTIE_STRAND_FLAG,
        min_len=int(config.get("stringtie_min_transcript_nt", 150)),
        min_cov=float(config.get("stringtie_min_coverage", 1.0)),
        extra=config.get("stringtie_extra", ""),
    log:
        f"{ASSEMBLY_DIR}/per_sample/{{sample}}/{{sample}}.stringtie.log",
    conda:
        "../envs/assembly.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.gtf}")"

        stringtie "{input.bam}" \
          -G "{input.ref_gtf}" \
          -o "{output.gtf}" \
          -p {threads} \
          {params.strand} \
          -m {params.min_len} \
          -c {params.min_cov} \
          {params.extra} \
          > "{log}" 2>&1

        test -s "{output.gtf}"
        """


rule stringtie_merge:
    input:
        gtfs=all_sample_assemblies,
        ref_gtf=config["genome_gtf"],
    output:
        gtf=merged_gtf_raw(),
    threads: int(config.get("threads_stringtie", 8))
    resources:
        mem_mb=int(config.get("mem_stringtie_merge_mb", 32000)),
        runtime=int(config.get("runtime_stringtie_merge_min", 240)),
    params:
        gtf_list=f"{ASSEMBLY_DIR}/{COHORT}.assembly_list.txt",
        # -G keeps reference transcript identity and improves merging; the
        # expression filter below removes whatever the cohort does not express.
        ref_flag=lambda wc, input: (
            f"-G {input.ref_gtf}"
            if bool(config.get("stringtie_merge_use_reference", True))
            else ""
        ),
        min_len=int(config.get("stringtie_min_transcript_nt", 150)),
        min_tpm=float(config.get("stringtie_merge_min_tpm", 0.5)),
    log:
        f"{ASSEMBLY_DIR}/{COHORT}.stringtie_merge.log",
    conda:
        "../envs/assembly.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.gtf}")"

        printf '%s\n' {input.gtfs:q} > "{params.gtf_list}"

        stringtie --merge \
          {params.ref_flag} \
          -o "{output.gtf}" \
          -p {threads} \
          -m {params.min_len} \
          -T {params.min_tpm} \
          "{params.gtf_list}" \
          > "{log}" 2>&1

        test -s "{output.gtf}"
        """


rule stringtie_reestimate:
    """Quantify every merged transcript in every sample (-e: no new assembly)."""
    input:
        bam=lambda wc: star_bam(wc.sample),
        bai=lambda wc: star_bai(wc.sample),
        merged=merged_gtf_raw(),
        script=_repo_path("scripts/stringtie_tpm_table.py"),
    output:
        tsv=sample_abundance_tab(),
    threads: int(config.get("threads_stringtie", 8))
    resources:
        mem_mb=int(config.get("mem_stringtie_mb", 16000)),
        runtime=int(config.get("runtime_stringtie_min", 240)),
    params:
        strand=STRINGTIE_STRAND_FLAG,
        gtf=lambda wc: f"{ASSEMBLY_DIR}/reestimate/{wc.sample}/{wc.sample}.reestimate.gtf",
    log:
        f"{ASSEMBLY_DIR}/reestimate/{{sample}}/{{sample}}.stringtie_e.log",
    conda:
        "../envs/assembly.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.tsv}")"

        stringtie "{input.bam}" \
          -e \
          -G "{input.merged}" \
          -o "{params.gtf}" \
          -p {threads} \
          {params.strand} \
          > "{log}" 2>&1

        python "{input.script}" \
          --gtf "{params.gtf}" \
          --sample "{wildcards.sample}" \
          --out "{output.tsv}"

        rm -f "{params.gtf}"
        test -s "{output.tsv}"
        """


rule filter_transcriptome:
    """Keep merged transcripts the cohort actually expresses."""
    input:
        merged=merged_gtf_raw(),
        abundances=all_sample_abundances,
        script=_repo_path("scripts/filter_transcriptome.py"),
    output:
        gtf=transcriptome_gtf(),
        support=transcript_support_table(),
    threads: 1
    resources:
        mem_mb=int(config.get("mem_filter_transcriptome_mb", 32000)),
        runtime=120,
    params:
        min_tpm=MIN_TX_TPM,
        min_samples=MIN_TX_SAMPLES,
        abundance_dir=f"{ASSEMBLY_DIR}/reestimate",
    log:
        f"{ASSEMBLY_DIR}/{COHORT}.filter_transcriptome.log",
    conda:
        "../envs/pydata.yaml"
    shell:
        r"""
        set -euo pipefail

        python "{input.script}" \
          --merged_gtf "{input.merged}" \
          --abundance {input.abundances:q} \
          --min_tpm {params.min_tpm} \
          --min_samples {params.min_samples} \
          --out_gtf "{output.gtf}" \
          --out_support "{output.support}" \
          > "{log}" 2>&1

        test -s "{output.gtf}"
        test -s "{output.support}"
        """


rule transcriptome_fasta:
    input:
        gtf=transcriptome_gtf(),
        genome=config["genome_fa"],
    output:
        fa=transcriptome_fa(),
    threads: 1
    resources:
        mem_mb=int(config.get("mem_gffread_mb", 16000)),
        runtime=int(config.get("runtime_gffread_min", 60)),
    log:
        f"{ASSEMBLY_DIR}/{COHORT}.gffread.log",
    conda:
        "../envs/assembly.yaml"
    shell:
        r"""
        set -euo pipefail

        gffread "{input.gtf}" \
          -g "{input.genome}" \
          -w "{output.fa}" \
          > "{log}" 2>&1

        test -s "{output.fa}"
        """

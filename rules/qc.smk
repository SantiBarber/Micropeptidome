"""Read trimming and QC aggregation.

fastp replaces Trim Galore: one pass does adapter detection, quality trimming
and poly-G/poly-X clipping, and emits a MultiQC-readable JSON so read QC is
part of the workflow instead of a separate manual step.
"""


rule fastp_trim:
    input:
        r1=fastq_r1,
        r2=fastq_r2,
    output:
        r1=trimmed_r1(),
        r2=trimmed_r2(),
        json=f"{QC_DIR}/fastp/{{sample}}.fastp.json",
        html=f"{QC_DIR}/fastp/{{sample}}.fastp.html",
    threads: int(config.get("threads_fastp", 8))
    resources:
        mem_mb=int(config.get("mem_fastp_mb", 8000)),
        runtime=int(config.get("runtime_fastp_min", 180)),
    params:
        min_len=int(config.get("fastp_min_read_length", 36)),
        qual=int(config.get("fastp_min_quality", 20)),
        extra=config.get("fastp_extra", ""),
    log:
        f"{QC_DIR}/fastp/{{sample}}.fastp.log",
    conda:
        "../envs/qc.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.r1}")" "$(dirname "{output.json}")"

        fastp \
          --in1 "{input.r1}" --in2 "{input.r2}" \
          --out1 "{output.r1}" --out2 "{output.r2}" \
          --detect_adapter_for_pe \
          --trim_poly_g \
          --cut_front --cut_tail \
          --cut_mean_quality {params.qual} \
          --length_required {params.min_len} \
          --json "{output.json}" \
          --html "{output.html}" \
          --thread {threads} \
          {params.extra} \
          > "{log}" 2>&1

        test -s "{output.r1}"
        test -s "{output.r2}"
        """


rule multiqc:
    """Read and alignment QC.

    Deliberately depends only on fastp and STAR, so the report is available
    as soon as alignment finishes rather than at the end of the run. Counting
    statistics are reported separately in
    results/<cohort>.microprotein_counts.summary.tsv.
    """
    input:
        fastp=expand(f"{QC_DIR}/fastp/{{sample}}.fastp.json", sample=SAMPLES),
        star=expand(f"{STAR_DIR}/{{sample}}/{{sample}}.Log.final.out", sample=SAMPLES),
    output:
        html=multiqc_report(),
    threads: 1
    resources:
        mem_mb=int(config.get("mem_multiqc_mb", 8000)),
        runtime=60,
    params:
        qc_dir=QC_DIR,
        star_dir=STAR_DIR,
        name=lambda wc, output: Path(output.html).name,
    log:
        f"{QC_DIR}/multiqc.log",
    conda:
        "../envs/qc.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{params.qc_dir}"

        multiqc \
          --force \
          --outdir "{params.qc_dir}" \
          --filename "{params.name}" \
          "{params.qc_dir}/fastp" "{params.star_dir}" \
          > "{log}" 2>&1
        """

"""ORF calling with TD2 and mapping of ORFs onto the genome.

Three corrections relative to the previous workflow:

* `-S` makes TD2 strand-specific. Transcript sequences from gffread are
  already in transcript orientation, so ORFs on the reverse strand of a
  transcript are artefacts. Without `-S` TD2 reports them, and the old
  transcript->genome mapper ignored the GFF3 strand column, placing them at
  the wrong genomic position.
* `--complete-orfs-only` drops 5'/3'-partial ORFs. About 22% of the previous
  output had no stop codon.
* `--all-good` reports every ORF that passes the filters. By default TD2
  keeps a single ORF per transcript, which silently removes uORFs and dORFs
  from protein-coding transcripts, exactly the classes this workflow is for.
"""

TD2_DIR = f"{ORF_DIR}/td2"
TD2_WORK = f"{TD2_DIR}/work"
TD2_INPUT_FA = f"{TD2_DIR}/{COHORT}.transcriptome.fa"


rule td2_longorfs:
    input:
        fa=transcriptome_fa(),
    output:
        pep=f"{TD2_WORK}/longest_orfs.pep",
        gff3=f"{TD2_WORK}/longest_orfs.gff3",
        cds=f"{TD2_WORK}/longest_orfs.cds",
        staged=TD2_INPUT_FA,
    threads: int(config.get("threads_td2", 8))
    resources:
        mem_mb=int(config.get("mem_td2_longorfs_mb", 32000)),
        runtime=int(config.get("runtime_td2_longorfs_min", 720)),
    params:
        td2_dir=TD2_DIR,
        work=TD2_WORK,
        min_aa=MIN_AA,
    log:
        f"{TD2_DIR}/{COHORT}.td2_longorfs.log",
    conda:
        "../envs/assembly.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{params.td2_dir}"

        # TD2.LongOrfs exits without doing anything when its output directory
        # already holds results, which would silently reuse a previous run.
        rm -rf "{params.work}"

        cp -f "{input.fa}" "{output.staged}"

        cd "{params.td2_dir}"
        TD2.LongOrfs \
          -t "$(basename "{output.staged}")" \
          -O "{params.work}" \
          -m {params.min_aa} \
          -M {params.min_aa} \
          -S \
          --complete-orfs-only \
          -@ {threads} \
          > "{log}" 2>&1

        test -s "{output.pep}"
        """


rule td2_predict:
    input:
        staged=TD2_INPUT_FA,
        pep=f"{TD2_WORK}/longest_orfs.pep",
    output:
        pep=td2_pep(),
        gff3=td2_gff3(),
        cds=f"{TD2_DIR}/{COHORT}.transcriptome.fa.TD2.cds",
    threads: int(config.get("threads_td2", 8))
    resources:
        mem_mb=int(config.get("mem_td2_predict_mb", 64000)),
        runtime=int(config.get("runtime_td2_predict_min", 720)),
    params:
        td2_dir=TD2_DIR,
        work=TD2_WORK,
        psauron=float(config.get("psauron_cutoff", 0.5)),
    log:
        f"{TD2_DIR}/{COHORT}.td2_predict.log",
    conda:
        "../envs/assembly.yaml"
    shell:
        r"""
        set -euo pipefail

        cd "{params.td2_dir}"
        TD2.Predict \
          -t "$(basename "{input.staged}")" \
          -O "{params.work}" \
          -P {params.psauron} \
          --complete-orfs-only \
          --all-good \
          > "{log}" 2>&1

        test -s "{output.pep}"
        test -s "{output.gff3}"
        """


rule select_candidate_orfs:
    """Length window, complete ORFs, canonical ATG start."""
    input:
        pep=td2_pep(),
        gff3=td2_gff3(),
        cds=f"{TD2_DIR}/{COHORT}.transcriptome.fa.TD2.cds",
        script=_repo_path("scripts/select_candidate_orfs.py"),
    output:
        tsv=candidate_orfs_tsv(),
    threads: 1
    resources:
        mem_mb=int(config.get("mem_select_orfs_mb", 16000)),
        runtime=120,
    params:
        min_aa=MIN_AA,
        max_aa=MAX_AA,
        require_atg=(
            "--require_atg" if bool(config.get("require_atg_start", True)) else ""
        ),
    log:
        f"{ORF_DIR}/{COHORT}.select_candidate_orfs.log",
    conda:
        "../envs/pydata.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.tsv}")"

        python "{input.script}" \
          --pep "{input.pep}" \
          --gff3 "{input.gff3}" \
          --cds "{input.cds}" \
          --min_aa {params.min_aa} \
          --max_aa {params.max_aa} \
          {params.require_atg} \
          --out "{output.tsv}" \
          > "{log}" 2>&1

        test -s "{output.tsv}"
        """


rule orf_to_genome:
    """Map ORFs from transcript coordinates to genomic CDS blocks."""
    input:
        orfs=candidate_orfs_tsv(),
        transcriptome_gtf=transcriptome_gtf(),
        script=_repo_path("scripts/orf_to_genome.py"),
    output:
        gtf=orf_genome_gtf(),
    threads: 1
    resources:
        mem_mb=int(config.get("mem_orf_to_genome_mb", 16000)),
        runtime=120,
    log:
        f"{ORF_DIR}/{COHORT}.orf_to_genome.log",
    conda:
        "../envs/pydata.yaml"
    shell:
        r"""
        set -euo pipefail

        python "{input.script}" \
          --orfs "{input.orfs}" \
          --transcriptome_gtf "{input.transcriptome_gtf}" \
          --out_gtf "{output.gtf}" \
          > "{log}" 2>&1

        test -s "{output.gtf}"
        """


rule collapse_orfs:
    """One record per unique genomic CDS block structure."""
    input:
        gtf=orf_genome_gtf(),
        orfs=candidate_orfs_tsv(),
        script=_repo_path("scripts/collapse_orfs.py"),
    output:
        gtf=microprotein_gtf(),
        tsv=microprotein_tsv(),
        faa=microprotein_faa(),
        saf=microprotein_saf(),
    threads: 1
    resources:
        mem_mb=int(config.get("mem_collapse_orfs_mb", 16000)),
        runtime=120,
    log:
        f"{ORF_DIR}/{COHORT}.collapse_orfs.log",
    conda:
        "../envs/pydata.yaml"
    shell:
        r"""
        set -euo pipefail

        python "{input.script}" \
          --orf_gtf "{input.gtf}" \
          --orfs "{input.orfs}" \
          --out_gtf "{output.gtf}" \
          --out_tsv "{output.tsv}" \
          --out_faa "{output.faa}" \
          --out_saf "{output.saf}" \
          > "{log}" 2>&1

        test -s "{output.tsv}"
        test -s "{output.faa}"
        test -s "{output.saf}"
        """

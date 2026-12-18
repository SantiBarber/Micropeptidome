"""STAR genome index and alignment.

A reused index is checked against the genome and annotation this run is
configured with. Reusing an index built from different reference files is a
quiet and expensive mistake on a shared cluster, and STAR records what it was
built from, so it can be caught before any alignment starts.
"""

STAR_INDEX_MARKER = f"{STAR_INDEX_DIR}/SA"
# The validation below must not claim a file the prebuilt index already has:
# Snakemake would see the output present and skip the rule on precisely the
# runs it exists to guard. It writes its own sentinel inside this run's
# reference directory instead, and star_align waits on that.
STAR_INDEX_OK = f"{REF_DIR}/star_index.validated"
STAR_REQUIRED_INDEX_FILES = [
    "Genome",
    "SA",
    "SAindex",
    "chrLength.txt",
    "chrName.txt",
    "chrStart.txt",
    "genomeParameters.txt",
]


if USE_PREBUILT_STAR_INDEX:

    localrules:
        validate_prebuilt_star_index,

    rule validate_prebuilt_star_index:
        output:
            ok=STAR_INDEX_OK,
        params:
            # In rerun triggers, so pointing the config at a different index,
            # genome or annotation re-runs the check instead of trusting a
            # sentinel left by an earlier, differently configured run.
            index_dir=STAR_INDEX_DIR,
            genome=config["genome_fa"],
            gtf=config["genome_gtf"],
        run:
            missing = [
                name
                for name in STAR_REQUIRED_INDEX_FILES
                if not Path(STAR_INDEX_DIR, name).is_file()
            ]
            if missing:
                raise ValueError(
                    "Prebuilt STAR index is incomplete. Missing in "
                    f"{STAR_INDEX_DIR}: {', '.join(missing)}"
                )

            # The real risk with a reused index is not the STAR version, which
            # STAR itself refuses, but an index built from a different genome
            # or annotation than the rest of the run uses. STAR records both
            # in genomeParameters.txt, so check them.
            params_file = Path(STAR_INDEX_DIR, "genomeParameters.txt")
            text = params_file.read_text(errors="replace")

            index_fasta = ""
            for line in text.splitlines():
                if line.startswith("genomeFastaFiles"):
                    index_fasta = line.split("\t", 1)[-1].strip()
                    break

            index_gtf = ""
            marker = "--sjdbGTFfile"
            if marker in text:
                tail = text.split(marker, 1)[1].split()
                if tail:
                    index_gtf = tail[0]

            def same_file(a: str, b: str) -> bool:
                if not a or not b:
                    return True  # nothing recorded; nothing to contradict
                return Path(a).resolve() == Path(b).resolve()

            problems = []
            if not same_file(index_fasta.split()[0] if index_fasta else "", config["genome_fa"]):
                problems.append(
                    f"  genome FASTA: index built from {index_fasta.strip()}\n"
                    f"                config says    {config['genome_fa']}"
                )
            if not same_file(index_gtf, config["genome_gtf"]):
                problems.append(
                    f"  annotation:   index built from {index_gtf}\n"
                    f"                config says    {config['genome_gtf']}"
                )
            if problems:
                raise ValueError(
                    "The prebuilt STAR index was built from different reference "
                    "files than this run is configured to use:\n"
                    + "\n".join(problems)
                    + "\n\nCoordinates would not be comparable across the workflow. "
                    "Either point star_index_dir at a matching index, or set "
                    "use_prebuilt_star_index: false to rebuild one."
                )

            version = next(
                (
                    line.split("\t", 1)[-1].strip()
                    for line in text.splitlines()
                    if line.startswith("versionGenome")
                ),
                "unknown",
            )
            print(
                f"[star] using prebuilt index {STAR_INDEX_DIR} "
                f"(genome format version {version}); reference files match config."
            )

            ok = Path(output.ok)
            ok.parent.mkdir(parents=True, exist_ok=True)
            ok.write_text(
                f"index_dir\t{STAR_INDEX_DIR}\n"
                f"versionGenome\t{version}\n"
                f"genomeFastaFiles\t{index_fasta.strip()}\n"
                f"sjdbGTFfile\t{index_gtf}\n"
            )

    STAR_ALIGN_INDEX = STAR_INDEX_OK

else:

    rule star_genome_index:
        input:
            genome=config["genome_fa"],
            gtf=config["genome_gtf"],
        output:
            sa=STAR_INDEX_MARKER,
        threads: int(config.get("threads_star_index", 16))
        resources:
            mem_mb=int(config.get("mem_star_index_mb", 64000)),
            runtime=int(config.get("runtime_star_index_min", 360)),
        params:
            index_dir=STAR_INDEX_DIR,
            sjdb_overhang=int(config.get("read_length", 150)) - 1,
        log:
            f"{STAR_DIR}/star_genome_index.log",
        conda:
            "../envs/star.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "{params.index_dir}" "$(dirname "{log}")"

            STAR \
              --runMode genomeGenerate \
              --runThreadN {threads} \
              --genomeDir "{params.index_dir}" \
              --genomeFastaFiles "{input.genome}" \
              --sjdbGTFfile "{input.gtf}" \
              --sjdbOverhang {params.sjdb_overhang} \
              --outFileNamePrefix "{params.index_dir}/" \
              > "{log}" 2>&1

            test -s "{output.sa}"
            """

    STAR_ALIGN_INDEX = STAR_INDEX_MARKER


rule star_align:
    input:
        r1=trimmed_r1_in,
        r2=trimmed_r2_in,
        index=STAR_ALIGN_INDEX,
    output:
        bam=star_bam(),
        bai=star_bai(),
        log_final=f"{STAR_DIR}/{{sample}}/{{sample}}.Log.final.out",
    threads: int(config.get("threads_star_align", 12))
    resources:
        mem_mb=int(config.get("mem_star_align_mb", 64000)),
        runtime=int(config.get("runtime_star_align_min", 720)),
    params:
        index_dir=STAR_INDEX_DIR,
        prefix=lambda wc: f"{STAR_DIR}/{wc.sample}/{wc.sample}.",
        twopass=STAR_TWOPASS_MODE,
        # outSAMstrandField intronMotif is required by StringTie for unstranded
        # data and harmless otherwise.
        extra=config.get("star_extra", ""),
    conda:
        "../envs/star.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{STAR_DIR}/{wildcards.sample}"

        STAR \
          --runThreadN {threads} \
          --genomeDir "{params.index_dir}" \
          --readFilesIn "{input.r1}" "{input.r2}" \
          --readFilesCommand zcat \
          --twopassMode {params.twopass} \
          --outFileNamePrefix "{params.prefix}" \
          --outSAMtype BAM SortedByCoordinate \
          --outSAMstrandField intronMotif \
          --outSAMattributes NH HI AS nM NM MD \
          --outFilterType BySJout \
          --outFilterMultimapNmax 20 \
          --alignSJoverhangMin 8 \
          --alignSJDBoverhangMin 1 \
          --outFilterMismatchNoverReadLmax 0.04 \
          --alignIntronMin 20 \
          --alignIntronMax 1000000 \
          --alignMatesGapMax 1000000 \
          {params.extra}

        samtools index -@ {threads} "{output.bam}"
        test -s "{output.bam}"
        test -s "{output.bai}"
        test -s "{output.log_final}"
        """

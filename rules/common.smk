"""Shared configuration parsing, path helpers and input validation."""


# --------------------------------------------------------------------------
# Path resolution
# --------------------------------------------------------------------------

# config/general_config.yaml carries everything shared between cohorts, but
# deliberately not what a cohort is. Those three keys come from the cohort
# config, so a run started without one fails here with something readable
# rather than a KeyError from the middle of a rule.
_missing = [k for k in ("cohort", "units_csv", "outdir") if not config.get(k)]
if _missing:
    raise ValueError(
        "Missing cohort settings: " + ", ".join(_missing) + ".\n"
        "config/general_config.yaml holds only the settings shared by every "
        "cohort. Pass a cohort config as well, for example:\n"
        "    sbatch run_snakemake.sbatch config/Visceral.yaml"
    )

OUTDIR = str(Path(config["outdir"]).resolve())


def _repo_path(value) -> str:
    """Resolve a path relative to the workflow directory (for scripts/refs)."""
    path = Path(str(value)).expanduser()
    return str(path if path.is_absolute() else (Path(workflow.basedir) / path).resolve())


def _out_path(value) -> str:
    """Resolve a path relative to the output directory."""
    path = Path(str(value)).expanduser()
    return str(path if path.is_absolute() else (Path(OUTDIR) / path).resolve())


def sanitize_label(value: str) -> str:
    label = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value).strip()).strip("._-")
    if not label:
        raise ValueError(f"Label {value!r} is empty after sanitisation.")
    return label


COHORT = sanitize_label(config.get("cohort", config.get("cohort_prefix", "cohort")))

for key in ("genome_fa", "genome_gtf", "units_csv"):
    if key not in config:
        raise ValueError(f"config/general_config.yaml must define '{key}'.")
    config[key] = _repo_path(config[key])

for key in ("swissprot_fa", "riboseq_orf_bed", "phylocsf_bw", "sample_metadata_csv"):
    if config.get(key):
        config[key] = _repo_path(config[key])


# Directory layout under outdir.
TRIM_DIR = _out_path("trimmed")
STAR_DIR = _out_path("star")
STAR_INDEX_DIR = _out_path(config.get("star_index_dir", "star_index"))
ASSEMBLY_DIR = _out_path("assembly")
ORF_DIR = _out_path("orfs")
EVIDENCE_DIR = _out_path("evidence")
QUANT_DIR = _out_path("quant")
RESULTS_DIR = _out_path("results")
QC_DIR = _out_path("qc")
REF_DIR = _out_path("references")


# --------------------------------------------------------------------------
# Options
# --------------------------------------------------------------------------

STRANDEDNESS = str(config.get("strandedness", "reverse")).lower()
if STRANDEDNESS not in {"none", "forward", "reverse"}:
    raise ValueError(
        f"strandedness must be one of none/forward/reverse, got {STRANDEDNESS!r}"
    )

# Library strandedness translated for each tool.
STRINGTIE_STRAND_FLAG = {"none": "", "forward": "--fr", "reverse": "--rf"}[STRANDEDNESS]
FEATURECOUNTS_STRAND = {"none": 0, "forward": 1, "reverse": 2}[STRANDEDNESS]
SALMON_LIBTYPE = {"none": "IU", "forward": "ISF", "reverse": "ISR"}[STRANDEDNESS]

USE_PREBUILT_STAR_INDEX = bool(config.get("use_prebuilt_star_index", False))
STAR_TWOPASS = str(config.get("star_twopass_mode", "basic")).strip().lower()
if STAR_TWOPASS not in {"none", "basic"}:
    raise ValueError(f"star_twopass_mode must be none or basic, got {STAR_TWOPASS!r}")
STAR_TWOPASS_MODE = "Basic" if STAR_TWOPASS == "basic" else "None"

MIN_AA = int(config.get("min_aa", 20))
MAX_AA = int(config.get("max_aa", 150))
if MIN_AA < 2 or MAX_AA < MIN_AA:
    raise ValueError(f"Invalid min_aa/max_aa: {MIN_AA}/{MAX_AA}")

# Transcriptome expression filter: a merged transcript is kept when it reaches
# min_tx_tpm in at least min_tx_samples samples. This is what stops the whole
# reference annotation from flowing into ORF calling.
MIN_TX_TPM = float(config.get("min_tx_tpm", 1.0))
MIN_TX_SAMPLES = int(config.get("min_tx_samples", 0))

# Optional evidence layers.
RUN_TIS_TRANSFORMER = bool(config.get("run_tis_transformer", True))
RUN_SHORTSTOP = bool(config.get("run_shortstop", False))
RUN_PHYLOCSF = bool(config.get("phylocsf_bw"))
QUANTIFY_TRANSCRIPTS = bool(config.get("quantify_transcripts", True))

SHORTSTOP_REV = str(config.get("shortstop_revision", "main"))
RIBOSEQ_BED = config.get("riboseq_orf_bed") or ""
SWISSPROT_FA = config.get("swissprot_fa") or ""
if not SWISSPROT_FA:
    raise ValueError(
        "config/general_config.yaml must define 'swissprot_fa' (reviewed human proteome FASTA); "
        "it is required to remove fragments of known proteins."
    )


# --------------------------------------------------------------------------
# Samples
# --------------------------------------------------------------------------

UNITS = {}
with open(config["units_csv"], newline="") as fh:
    reader = csv.DictReader(fh)
    if reader.fieldnames is None:
        raise ValueError(f"{config['units_csv']} is empty.")
    for row in reader:
        sample = (row.get("sample") or row.get("name") or "").strip()
        r1 = (row.get("r1") or row.get("fastq_r1") or row.get("read1") or "").strip()
        r2 = (row.get("r2") or row.get("fastq_r2") or row.get("read2") or "").strip()
        if not sample:
            continue
        if not r1 or not r2:
            raise ValueError(
                f"Sample {sample!r} in {config['units_csv']} is missing r1 or r2. "
                "This workflow requires paired-end reads."
            )
        if sample in UNITS:
            raise ValueError(f"Duplicate sample {sample!r} in {config['units_csv']}.")
        if sample != sanitize_label(sample):
            raise ValueError(
                f"Sample name {sample!r} contains characters that break file paths. "
                "Use letters, digits, dot, dash and underscore only."
            )
        UNITS[sample] = (r1, r2)

SAMPLES = sorted(UNITS)
if not SAMPLES:
    raise ValueError(f"No samples found in {config['units_csv']}.")

# Default: a transcript must be expressed in at least 20% of the cohort
# (minimum 2 samples). Explicit config wins.
if MIN_TX_SAMPLES <= 0:
    MIN_TX_SAMPLES = max(2, int(round(0.2 * len(SAMPLES))))
MIN_TX_SAMPLES = min(MIN_TX_SAMPLES, len(SAMPLES))


wildcard_constraints:
    sample="|".join(re.escape(s) for s in SAMPLES),


# --------------------------------------------------------------------------
# Per-sample paths
# --------------------------------------------------------------------------

def fastq_r1(wc):
    return UNITS[wc.sample][0]


def fastq_r2(wc):
    return UNITS[wc.sample][1]


def trimmed_r1(sample="{sample}") -> str:
    return f"{TRIM_DIR}/{sample}/{sample}.R1.fq.gz"


def trimmed_r2(sample="{sample}") -> str:
    return f"{TRIM_DIR}/{sample}/{sample}.R2.fq.gz"


def trimmed_r1_in(wc):
    return trimmed_r1(wc.sample)


def trimmed_r2_in(wc):
    return trimmed_r2(wc.sample)


def star_bam(sample="{sample}") -> str:
    return f"{STAR_DIR}/{sample}/{sample}.Aligned.sortedByCoord.out.bam"


def star_bai(sample="{sample}") -> str:
    return f"{star_bam(sample)}.bai"


def sample_assembly_gtf(sample="{sample}") -> str:
    return f"{ASSEMBLY_DIR}/per_sample/{sample}/{sample}.gtf"


def sample_abundance_tab(sample="{sample}") -> str:
    return f"{ASSEMBLY_DIR}/reestimate/{sample}/{sample}.abundance.tsv"


def all_sample_assemblies(_wc=None):
    return [sample_assembly_gtf(s) for s in SAMPLES]


def all_sample_abundances(_wc=None):
    return [sample_abundance_tab(s) for s in SAMPLES]


def all_star_bams(_wc=None):
    return [star_bam(s) for s in SAMPLES]


def all_star_bais(_wc=None):
    return [star_bai(s) for s in SAMPLES]


# --------------------------------------------------------------------------
# Cohort-level paths
# --------------------------------------------------------------------------

def merged_gtf_raw() -> str:
    return f"{ASSEMBLY_DIR}/{COHORT}.merged_raw.gtf"


def transcriptome_gtf() -> str:
    return f"{ASSEMBLY_DIR}/{COHORT}.transcriptome.gtf"


def transcript_support_table() -> str:
    return f"{ASSEMBLY_DIR}/{COHORT}.transcript_support.tsv"


def transcriptome_fa() -> str:
    return f"{ASSEMBLY_DIR}/{COHORT}.transcriptome.fa"


def td2_pep() -> str:
    return f"{ORF_DIR}/td2/{COHORT}.transcriptome.fa.TD2.pep"


def td2_gff3() -> str:
    return f"{ORF_DIR}/td2/{COHORT}.transcriptome.fa.TD2.gff3"


def candidate_orfs_tsv() -> str:
    return f"{ORF_DIR}/{COHORT}.orfs_transcript_coords.tsv"


def orf_genome_gtf() -> str:
    return f"{ORF_DIR}/{COHORT}.orfs_genomic.gtf"


def microprotein_gtf() -> str:
    return f"{ORF_DIR}/{COHORT}.microproteins.gtf"


def microprotein_tsv() -> str:
    return f"{ORF_DIR}/{COHORT}.microproteins.tsv"


def microprotein_faa() -> str:
    return f"{ORF_DIR}/{COHORT}.microproteins.faa"


def microprotein_saf() -> str:
    return f"{ORF_DIR}/{COHORT}.microproteins.saf"


def ref_feature_bed() -> str:
    return f"{REF_DIR}/reference_features.bed"


def annotation_class_tsv() -> str:
    return f"{EVIDENCE_DIR}/{COHORT}.annotation_class.tsv"


def homology_tsv() -> str:
    return f"{EVIDENCE_DIR}/{COHORT}.swissprot_homology.tsv"


def riboseq_tsv() -> str:
    return f"{EVIDENCE_DIR}/{COHORT}.riboseq_catalog.tsv"


def tis_transformer_tsv() -> str:
    return f"{EVIDENCE_DIR}/{COHORT}.tis_transformer.tsv"


def kozak_tsv() -> str:
    return f"{EVIDENCE_DIR}/{COHORT}.kozak.tsv"


def phylocsf_tsv() -> str:
    return f"{EVIDENCE_DIR}/{COHORT}.phylocsf.tsv"


def shortstop_tsv() -> str:
    return f"{EVIDENCE_DIR}/{COHORT}.shortstop.tsv"


def candidate_table() -> str:
    return f"{RESULTS_DIR}/{COHORT}.microprotein_candidates.tsv"


def counts_matrix() -> str:
    return f"{RESULTS_DIR}/{COHORT}.microprotein_counts.tsv"


def counts_summary() -> str:
    return f"{RESULTS_DIR}/{COHORT}.microprotein_counts.summary.tsv"


def deseq_inputs_rds() -> str:
    return f"{RESULTS_DIR}/{COHORT}.microprotein_dds_inputs.rds"


def transcript_counts_rds() -> str:
    return f"{RESULTS_DIR}/{COHORT}.transcript_counts.rds"


def transcript_tpm_matrix() -> str:
    return f"{RESULTS_DIR}/{COHORT}.transcript_tpm.tsv"


def host_tpm_matrix() -> str:
    return f"{RESULTS_DIR}/{COHORT}.microprotein_host_tpm.tsv"


def featurecounts_raw() -> str:
    return f"{QUANT_DIR}/featurecounts/{COHORT}.featureCounts.txt"


def salmon_index_dir() -> str:
    return f"{QUANT_DIR}/salmon_index"


def salmon_quant_sf(sample="{sample}") -> str:
    return f"{QUANT_DIR}/salmon/{sample}/quant.sf"


def all_salmon_quants(_wc=None):
    return [salmon_quant_sf(s) for s in SAMPLES]


def multiqc_report() -> str:
    return f"{QC_DIR}/{COHORT}.multiqc.html"


# --------------------------------------------------------------------------
# Evidence layers that are actually produced, for the table builder.
# --------------------------------------------------------------------------

def evidence_inputs(_wc=None):
    inputs = {
        "annotation": annotation_class_tsv(),
        "homology": homology_tsv(),
        "kozak": kozak_tsv(),
    }
    if RIBOSEQ_BED:
        inputs["riboseq"] = riboseq_tsv()
    if RUN_TIS_TRANSFORMER:
        inputs["tis"] = tis_transformer_tsv()
    if RUN_PHYLOCSF:
        inputs["phylocsf"] = phylocsf_tsv()
    if RUN_SHORTSTOP:
        inputs["shortstop"] = shortstop_tsv()
    return inputs

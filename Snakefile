####################################################################
# Micropeptidome v2
#
# Candidate microprotein discovery and quantification from
# paired-end bulk RNA-seq, without Ribo-seq.
#
# FASTQ
#   -> fastp                     (adapter/quality trimming + QC)
#   -> STAR                      (genome alignment, 2-pass)
#   -> StringTie                 (per-sample assembly)
#   -> StringTie --merge         (cohort transcriptome)
#   -> StringTie -e              (re-estimate every merged transcript in every sample)
#   -> expression filter         (drop reference transcripts the cohort does not express)
#   -> TD2.LongOrfs/-Predict     (complete, strand-specific ORFs + PSAURON coding score)
#   -> ORF -> genome mapping     (strand- and phase-aware)
#   -> collapse by CDS structure (one row per unique genomic ORF)
#   -> evidence layers           (frame-aware annotation class, SwissProt homology,
#                                 GENCODE Ribo-seq ORF catalogue, TIS Transformer,
#                                 Kozak, optional PhyloCSF, optional ShortStop)
#   -> tiering                   (candidate set)
#   -> featureCounts            (raw counts for candidates)
#   -> StringTie pivot          (host-transcript abundance per candidate)
#
# Primary outputs (see README.md):
#   <cohort>.microprotein_candidates.tsv
#   <cohort>.microprotein_counts.tsv          <- raw integer counts, DESeq2-ready
#   <cohort>.microprotein_host_tpm.tsv        <- host transcript abundance
#   <cohort>.microprotein_dds_inputs.rds
####################################################################

import csv
import re
from pathlib import Path

configfile: "config/general_config.yaml"


include: "rules/common.smk"
include: "rules/qc.smk"
include: "rules/align.smk"
include: "rules/assemble.smk"
include: "rules/orfs.smk"
include: "rules/evidence.smk"
include: "rules/quantify.smk"


### ------------------------------------------------------------------ ###

ALL_TARGETS = [
    candidate_table(),
    counts_matrix(),
    counts_summary(),
    deseq_inputs_rds(),
    multiqc_report(),
    transcript_support_table(),
    transcript_tpm_matrix(),
    host_tpm_matrix(),
]

if QUANTIFY_TRANSCRIPTS:
    ALL_TARGETS += [transcript_counts_rds()]


rule all:
    input:
        ALL_TARGETS

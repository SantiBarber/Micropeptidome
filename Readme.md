# Micropeptidome

Candidate microprotein discovery and quantification from paired-end bulk
RNA-seq, without Ribo-seq.

Input: FASTQ pairs listed in a units CSV.
Output: a raw integer count matrix over candidate microproteins, plus an
evidence table saying why each candidate is there.

---

## What this can and cannot tell you

RNA-seq measures transcript abundance. It does not measure translation. No
arrangement of these tools changes that, so the workflow is built to be
explicit about which part of each claim is measured and which is predicted:

| Claim | Status here |
|---|---|
| This ORF exists in a transcript the cohort expresses | **Measured.** Assembly plus a per-sample expression filter. |
| This ORF's region is covered at this depth in each sample | **Measured.** The count matrix. |
| This ORF is translated | **Predicted**, except where it matches the GENCODE Ribo-seq ORF catalogue, where it is measured by somebody else's Ribo-seq. |
| This microprotein is more abundant in condition A | **Not supported by this data.** You can test whether the *transcript region* encoding it differs. |

The last row matters most. For a candidate inside a coding gene, reads over
its CDS are the host mRNA's reads, and nothing separates them. The table
carries `annotation_class` and `host_transcript_tpm` on every row so that is
visible per candidate rather than discovered at the end. Candidates in
lncRNAs, UTRs and intergenic transcripts are much more interpretable than
candidates inside coding sequence.

---

## Workflow

```
FASTQ (paired)
  -> fastp                    trimming + QC JSON
  -> STAR (2-pass)            genome alignment
  -> StringTie                per-sample assembly
  -> StringTie --merge        cohort transcriptome
  -> StringTie -e             re-quantify every merged transcript in every sample
  -> expression filter        drop transcripts the cohort does not express   <-- key step
  -> gffread                  transcript sequences
  -> TD2.LongOrfs/.Predict    complete, strand-specific ORFs + PSAURON score
  -> ORF -> genome            strand- and phase-aware mapping
  -> collapse                 one record per unique genomic CDS structure
  -> evidence layers          see below
  -> tiering                  candidate set
  -> featureCounts            raw integer counts over candidate CDS blocks   <-- main output
  -> StringTie pivot          host-transcript abundance per candidate
```

### Read preprocessing

[fastp](https://github.com/OpenGene/fastp) is the first step on every
sample. It is a single C++ program that does in one pass over the FASTQ what
Trim Galore needed cutadapt plus FastQC for, and it writes a machine-readable
report as it goes, so read QC is part of the workflow rather than a manual
side step.

On each pair of FASTQs it:

| Flag | What it does |
|---|---|
| `--detect_adapter_for_pe` | Infers the adapter from read-pair overlap instead of being told. Both TruSeq ends are found automatically; nothing is hard-coded, so a library prepped with a different kit needs no config change. |
| `--trim_poly_g` | Removes poly-G tails. On two-colour instruments (NovaSeq, NextSeq) "no signal" is read as G, so a read running off the end of a fragment ends in a run of Gs that will not align. |
| `--cut_front --cut_tail --cut_mean_quality 20` | Slides a window in from each end and cuts while the mean quality is under Q20. Ends are where base calls decay. |
| `--length_required 36` | Drops reads left too short to place uniquely in the genome. |

It then writes `trimmed/<sample>/`, plus `qc/fastp/<sample>.fastp.json` for
MultiQC and `qc/fastp/<sample>.fastp.html` to read directly. Tunable through
`fastp_min_quality`, `fastp_min_read_length` and `fastp_extra`.

**What to look at in the report.** The summary table at the top is most of
the value:

- *mean length before / after filtering* — tells you the actual read length
  of the library, which is worth confirming rather than assuming. It is the
  average, so a 2x101 run reports 100.
- *duplication rate* — 20-30% is ordinary for deep bulk RNA-seq; much higher
  suggests a low-complexity library.
- *Q20 / Q30 bases* — expect above 95% and 90%.
- *reads passed filters* — should be well over 95%. A low value with a high
  "reads too short" count means heavy adapter read-through, i.e. fragments
  shorter than the read length.
- *detected adapters* and *insert size peak* — confirm the library is what
  you think it is.

fastp will not tell you about rRNA content, strandedness or mapping rate.
Those come from STAR, and both appear in the MultiQC report at
`qc/<cohort>.multiqc.html`, which depends only on fastp and STAR and so is
readable long before the run finishes. It is the first checkpoint worth
opening on any new cohort.

### Evidence layers

| Layer | What it is | Role |
|---|---|---|
| `annotation_class` | Frame-aware comparison with the reference annotation | Decides whether an ORF is a new peptide or a piece of a known protein |
| `riboseq_match` | Overlap with the GENCODE Ribo-seq ORF catalogue | Published experimental translation evidence; defines tier 1 |
| `tis_score` | TIS Transformer, a transformer over transcript sequence | Translation initiation, no Ribo-seq needed |
| `psauron_score` | PSAURON, a neural in-frame coding model (ships with TD2) | Coding potential |
| `kozak_class` | Initiation context | Weak, cheap, independent |
| `sp_pident` / `sp_qcov` | BLASTP against reviewed human proteins | Removes known proteins and isoforms |
| `phylocsf_score` | Codon-level selection (optional) | Positive evidence only; never removes a candidate |
| `shortstop_class` | Secreted/anchored/membrane (optional) | Annotation only; see below |

ShortStop predicts what a peptide would *do* if it were made, not whether it
is made. It is off by default and never gates the candidate set. Turn it on
with `run_shortstop: true` if you want the localisation call as a column.

### Tiers

| Tier | Meaning |
|---|---|
| 1 | Matches the GENCODE Ribo-seq ORF catalogue by structure, or by reading frame and stop codon. Measured translation evidence. |
| 2 | No catalogue match, but passes the filters and is supported by both coding-potential models plus initiation context or conservation. |
| 3 | Passes the filters. Prediction only. |
| excluded | In frame inside an annotated CDS, or reproduces a reviewed protein. Kept in the table with `pass_filter = 0` and an `exclusion_reason`. |

Nothing is deleted silently: every ORF that reaches the end appears in
`<cohort>.microprotein_candidates.tsv`, passing or not.

---

## Setup

### Snakemake

```bash
conda create -n snakemake -c conda-forge -c bioconda snakemake
conda activate snakemake
```

Snakemake 7.x uses `--slurm`. Snakemake 8.x needs `--executor slurm` and the
`snakemake-executor-plugin-slurm` package.

### Reference data

Genome and annotation (GENCODE, GRCh38; keep the same pair everywhere):

```bash
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh38.primary_assembly.genome.fa.gz
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.primary_assembly.annotation.gtf.gz
gunzip GRCh38.primary_assembly.genome.fa.gz gencode.v38.primary_assembly.annotation.gtf.gz
```

Reviewed human proteome:

```bash
wget -O human_proteome.faa \
  "https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true&format=fasta"
```

GENCODE Ribo-seq ORF catalogue. This is the only measured translation
evidence available without running Ribo-seq, and it is what tier 1 is built
from. Coordinates are GRCh38, so it works with any GENCODE release.

**Already downloaded** to `../references/`, with provenance in
`references/README.txt`, and `config/general_config.yaml` already points at
it. To fetch it elsewhere:

```bash
wget https://ftp.ebi.ac.uk/pub/databases/gencode/riboseq_orfs/phase2/Ribo-seq_ORFs.comprehensive.bed
```

**Use the Phase 2 comprehensive file.** Phase 2 is not simply a larger
Phase 1: it drops Phase 1's "16 aa or longer" rule, so its median entry is
13 aa and 47% of it is shorter than 16 aa, down to 2 aa. Entries that short
cannot match a candidate of 20 aa or more. What matters is how many entries
fall inside the window this workflow searches:

| File | ORFs | In 20-100 aa | In 20-150 aa |
|---|---|---|---|
| `Ribo-seq_ORFs.comprehensive.bed` (Phase 2, v45) | 28,359 | **14,179** | **14,897** |
| `Ribo-seq_ORFs.all.bed` (Phase 1, v35) | 7,264 | 6,136 | 6,440 |
| `Ribo-seq_ORFs.primary.bed` (Phase 2, v45) | 10,127 | 3,401 | 3,454 |

Widening `max_aa` from 100 to 150 adds only about 700 matchable entries, so
the catalogue is not the reason to choose one or the other.

Phase 2 comprehensive already contains 99% of Phase 1's in-window entries
(all but 139), so there is no reason to combine them. Never combine Phase 2
primary with comprehensive: primary is a strict subset.

Point `riboseq_orf_bed` at the file. Leave it empty to skip the layer, in
which case no candidate can reach tier 1.

### Configure

Configuration is split in two, and the split is by lifetime rather than by
topic: things that are true of the pipeline, and things that are true of one
cohort.

`config/general_config.yaml` holds everything shared by every cohort -- the
reference files, the library model, the read length and STAR index, the ORF
length window, the evidence layers and the cluster resources. The Snakefile
loads it itself, so it is never named on the command line. Edit it when the
pipeline changes, not when the tissue does.

`config/<Cohort>.yaml` says what a cohort is: `cohort`, `units_csv`, `outdir`
and `sample_metadata_csv`. It is layered on top, so it can override anything
in the general config, but in practice it rarely needs to. One exists per
tissue -- `Liver.yaml`, `Subcutaneous.yaml`, `Visceral.yaml` -- and a run
without one stops immediately with a message saying so, rather than falling
back on a default cohort and quietly writing to the wrong place.

**Every input except the FASTQs lives in `../references/`:** the genome and
annotation, the SwissProt proteome, the Ribo-seq ORF catalogue, the STAR
index, the units files and the sample metadata. That directory sits outside
the repository and is git-ignored, which is what keeps patient data out of
version control. `units.template.csv` and `SampleMetadata.template.csv` show
the expected shapes of the two tabular inputs.

The units CSV lists the FASTQ pairs, one per row; sample names become the
count matrix columns, and they must match the `sample_id` column of the
metadata file for the phenotype join to work.

**On the STAR index.** `use_prebuilt_star_index: true` means *use the index
already at `star_index_dir`* -- the workflow checks that it was built from
the configured genome and annotation, and then skips straight to alignment.
It does not build one on first use; a missing or mismatched index is an
error. Set it to `false` to put `star_genome_index` into the DAG and build
one, which takes about 30 minutes and 28 GB. The index in `../references/`
was built with `--sjdbOverhang 99` for this cohort's 2x101 reads, and
`build.log` beside it records how.

**Reference paths are rerun triggers.** Changing the string of `genome_fa`
or `genome_gtf` -- even to another path naming the same file -- marks
`validate_prebuilt_star_index` stale and re-runs every alignment below it.
Change them only when nothing is mid-run.

---

## Dry run

use either '--dry-run, --dryrun, -n'

```bash
source ~/miniconda3/etc/profile.d/conda.sh && conda activate snakemake
cd /storage/scratch01/groups/md/microproteins/Microproteins_pipeline/Micropeptidome

snakemake --configfile config/Liver.yaml --dry-run --quiet
```

## Run

To run, use whichever config we want and run 

```bash
sbatch run_snakemake.sbatch config/Liver.yaml
```

or directly:

```bash
snakemake --configfile config/Liver.yaml --use-conda --slurm -j 32 \
  --conda-prefix ~/conda_envs --latency-wait 60 --rerun-incomplete
```

Environments are built on the first run.

---

## Outputs

In `<outdir>/results/`:

| File | Contents |
|---|---|
| `<cohort>.microprotein_counts.tsv` | **Raw integer counts**, candidates x samples. DESeq2/edgeR ready. |
| `<cohort>.microprotein_candidates.tsv` | One row per candidate: coordinates, sequence, every evidence column, tier, exclusion reason. |
| `<cohort>.microprotein_host_tpm.tsv` | **Host-transcript abundance**, same rows as the count matrix: for each candidate, the TPM of the most abundant transcript it was called on. |
| `<cohort>.transcript_tpm.tsv` | Transcript x sample TPM for the whole cohort transcriptome. |
| `<cohort>.microprotein_counts.summary.tsv` | Per-sample assignment stats and how much landed on candidates. |
| `<cohort>.microprotein_dds_inputs.rds` | `counts`, `rowData`, `colData`, ready to build a DESeqDataSet. |
| `<cohort>.transcript_counts.rds` | Salmon + tximport, only when `quantify_transcripts: true`. |

Intermediates worth reading: `assembly/<cohort>.transcript_support.tsv` (what
the expression filter kept and dropped) and `qc/<cohort>.multiqc.html`.

Starting an analysis:

```r
x   <- readRDS("Liver.microprotein_dds_inputs.rds")
dds <- DESeq2::DESeqDataSetFromMatrix(x$counts, x$colData, ~ condition)
```

### How to read the count matrix

featureCounts runs with `-O`, so a fragment is counted for every candidate it
overlaps. Candidates overlap each other and their host genes, and each is
tested on its own.

* Comparing **one candidate across samples** is fine. That is what
  differential expression does.
* Comparing **two candidates within a sample** is not. A column does not sum
  to the library size, and feature lengths differ.

### Host-transcript abundance, and why it ships by default

`<cohort>.microprotein_host_tpm.tsv` has the same rows and columns as the
count matrix. Each cell is the TPM of the most abundant transcript that
candidate's ORF was called on, in that sample.

Read the two together. A candidate inside a coding gene cannot have its reads
separated from its host mRNA's, so if a candidate's counts rise and fall with
its host's TPM across samples, the count matrix is reporting the host gene.
If the candidate sits in a lncRNA or an intergenic transcript, the host *is*
the thing encoding it, and the two columns say the same thing on purpose.

The numbers come from `stringtie -e`, which quantifies every merged
transcript in every sample. The transcriptome filter needs that pass anyway,
so this is a pivot of results already paid for.

Two caveats. StringTie's TPMs are normalised over the whole merged
transcriptome, before filtering, so they compare across samples but do not
sum to 1e6 over the kept subset. And they are abundance estimates, not
counts: test with the count matrix, interpret with this one.

### Salmon

Off by default (`quantify_transcripts: false`). Nothing in the workflow
consumes its output: host context comes from the StringTie pivot above at no
extra cost, so a decoy-aware index over the transcriptome plus the genome,
and one quantification job per sample, would buy a file the pipeline never
reads. Turn it on only for a separate transcript-level differential
expression analysis, where Salmon's estimated counts and effective lengths
are genuinely better than StringTie's TPMs. It then writes
`<cohort>.transcript_counts.rds` via tximport.

---

## Choices worth knowing about

**Length window.** `min_aa: 20`, `max_aa: 150`. Microproteins are
conventionally under 100 aa, but 150 is the bound the recent literature
works to, and the one ShortStop's Swiss-Prot training set was built on, so
the window runs to 150 and the conventional cut is left as something to
filter on rather than a wall. Lowering `min_aa` raises runtime and the
false-positive rate steeply; below about 15 aa short-read RNA-seq has little
to say. TD2 reports `len:` including the stop codon position, while the
filter here uses true peptide length, so the two differ by one.

Be clear about what the extra 50 aa buys, which is little evidence. The
Ribo-seq catalogue is the only independent support this workflow has, and it
holds **14,179** entries between 20 and 100 aa against **14,897** between 20
and 150 aa: widening the window makes roughly 700 more entries matchable, a
5% gain on the layer that decides tier 1. What it does change is the triage
burden, since every extra ORF called in 100-150 aa arrives with the same thin
support as before, and that range sits above the conventional microprotein
definition, so a hit there needs an argument for why it counts. The reach is
worth having and the evidence is not improved by it; those are separate
things. `aa_len` is a column in the candidate table, so narrowing back to 100
is a filter on the output rather than a re-run -- set `max_aa: 100` if the
extra candidates are not earning their keep.

**Read length and the STAR index.** `read_length` exists for one purpose:
the STAR index is built with `--sjdbOverhang` set to `read_length - 1`. That
value is how much genomic sequence STAR keeps flanking each annotated splice
junction, so it decides how much anchor a junction-spanning read has to work
with. Set it to the library's actual read length, which fastp reports as
*mean length before filtering* — check it rather than assume it, since "150
bp" on a sample sheet and 2x101 in the FASTQs are both common.

Getting it too small is the damaging direction: reads lose anchor sequence
and spliced alignments are missed. Too large costs index size and little
else, and STAR's own manual notes that the default of 100 performs about as
well as the ideal value in most cases. So an index built for longer reads
than you have is usable, not broken, and does not justify stopping a run in
progress. Rebuild it at the next convenient point instead.

This matters more here than in a standard RNA-seq workflow, because the
candidate set is built from assembled transcript structures. Junction
evidence is what StringTie uses to resolve isoforms, and a novel isoform
that fails to assemble is a microprotein that never gets called. Shorter
reads lower that ceiling on their own; a mismatched index should not lower
it further.

**Expression filter.** A merged transcript enters ORF calling only if it
reaches `min_tx_tpm` (1.0) in `min_tx_samples` samples (default: 20% of the
cohort, minimum 2). This is the step that keeps the output about your
samples rather than about GENCODE. Relax it for discovery, tighten it for a
clean set.

**`-O` in featureCounts.** Chosen so each candidate sees every fragment that
covers it, and so counts stay integers. `--fraction` would break DESeq2.

**Multimapping reads are excluded.** Candidates in repeats and pseudogenes
are therefore undercounted. Changing this would create a different and worse
bias.

---

## Troubleshooting

**Conda environments fail to build.** Remove the prefix directory and retry:

```bash
rm -rf ~/conda_envs
conda clean --packages --tarballs -y
```

**"No transcript reached N TPM in M samples."** Usually `strandedness` is
wrong. Check a `qc/fastp/*.json` and a STAR `Log.final.out`, and confirm
`reverse` (dUTP protocols) is right for your library.

**STAR index errors.** An index can only be read by the STAR release that
built it. `envs/star.yaml` pins 2.7.11b; rebuild the index if your existing
one came from another version.

**TIS Transformer.** Off-switch is `run_tis_transformer: false`. The
environment installs CPU torch; for the cluster's A100 partition, install a
CUDA build in `envs/tis_transformer.yaml`, set
`tis_transformer_accelerator: gpu` and `tis_transformer_partition: gpu`.

**TD2 reuses old results.** `TD2.LongOrfs` exits without working if its
output directory already holds results. The rule deletes that directory
first, so changing `min_aa` does take effect.

---

## Status

Verified: coordinate mapping and frame logic (unit tests on both strands,
multi-exon, checked by independent translation), the classifier against
hand-built cases for every category, the expression filter, collapsing, the
count matrix and the R bundling, TD2 flag behaviour, and the Snakemake DAG
under three configurations.

Verified against real reference data: Ribo-seq catalogue matching, run on
the real 28,359-ORF Phase 2 file with 493 queries built from real catalogue
entries (492 as expected; the one difference was a trimmed decoy that
coincides with another genuine catalogue entry, which is correct); and the
prebuilt STAR index check, which confirms the existing Liver index was built
from the genome and annotation this config uses.

Not yet run end to end on real data. The PhyloCSF layer is untested because
the tracks are not on this cluster. TIS Transformer's output column names
are read defensively; the first real run will confirm them.

### What changed from v1, and why

| Change | Reason |
|---|---|
| Expression filter after `stringtie --merge` | `--merge -G` passed all of GENCODE through, so ORF calling described the annotation, not the cohort. Liver and Subcutaneous had produced near-identical ORF inventories. |
| `TD2 -S` | Without it TD2 calls ORFs on the reverse strand of transcripts, and the old mapper ignored the GFF3 strand column, placing them at wrong genomic coordinates. |
| `TD2 --complete-orfs-only` | 22% of previous candidates had no stop codon. |
| `TD2 --all-good` | TD2 keeps one ORF per transcript by default, which discards uORFs and dORFs on coding transcripts. Verified: 4 ORFs vs 1 on a test transcript. |
| Frame-aware classification | `oORF` merged in-frame fragments of known proteins with genuine out-of-frame peptides. 47% of v1 output was `oORF`. |
| Collapse on full CDS block structure | v1 keyed on outer coordinates, merging unrelated ORFs; one "locus" spanned 58 kb. |
| featureCounts replaces RSEM-on-CDS | The old CDS-only bowtie2/RSEM reference could not fit 2x150 fragments: 41% of ORFs under 150 nt were zero in every sample against 5% over 350 nt. The numbers tracked ORF length. |
| Host-transcript abundance from the StringTie pivot | Needed to interpret any candidate inside a gene, and free: the filter already computes it. Salmon is kept but off, since nothing consumes it. |
| GENCODE Ribo-seq ORF catalogue | Supplies measured translation evidence without running Ribo-seq. |
| TIS Transformer | Sequence-based transformer for initiation, independent of the feature-based tools. |
| ShortStop demoted to optional | It predicts localisation, not translation, so it should not gate candidates. |
| fastp replaces Trim Galore; MultiQC in-workflow | One tool for trimming and QC; QC stops being a manual side step. |
| Pinned tool versions | v1 installed ShortStop from GitHub HEAD and TD2 unpinned, so runs were not reproducible. |
| `SampleMetadata.csv` untracked | It held per-patient clinical data in a public repository. See below. |

## Possible future changes

**An expression requirement for tier 2.** Expression enters candidate calling
in exactly one place: `filter_transcriptome` keeps a merged transcript only if
it reaches `min_tx_tpm` in `min_tx_samples` samples. After that gate, the tier
is a statement about translation evidence alone -- Ribo-seq match for tier 1,
coding-potential models plus initiation context or conservation for tier 2.
Nothing downstream asks again how well the host transcript is expressed.

That separation is deliberate. Host abundance is not evidence of translation:
in the Liver pilot the correlation between log host transcript TPM and log
candidate counts was 0.54, and the four highest-count candidates in the whole
matrix were small ORFs inside ALB, FGB and the mitochondrial genome. Feeding
expression into the tier would promote exactly those artefacts rather than
flag them, which is why `host_transcript_tpm`, `host_transcript_n_samples`
and the per-sample host TPM matrix are carried alongside the tier instead of
folded into it.

The cost is that tier 2 can be reached on a thinly expressed host. In the
10-sample pilot the gate resolved to 1 TPM in 2 samples, and 7,256 tier 2
candidates sat on transcripts expressed in three samples or fewer. Tier 1 is
unaffected, since a catalogue match does not depend on how well the locus is
expressed here.

Most of this resolves itself with cohort size, because `min_tx_samples: 0`
means 20% of the cohort with a floor of 2: lenient at 10 samples, 18 samples
at 91. The change worth considering is adding a host-expression term to the
tier 2 condition in `scripts/build_candidate_table.py`, so that tier 2 means
what readers will assume it means -- predicted, and expressed in a reasonable
share of the cohort -- rather than leaving it as a column they have to know to
check. It is a few lines, it would not touch tier 1, and the columns needed are
already in the table.


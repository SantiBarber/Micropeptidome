"""Shared helpers for the Micropeptidome workflow.

Imported by the other scripts in this directory. Python puts a script's own
directory on sys.path, so `import orfutils` works from any working directory.
"""

from __future__ import annotations

import gzip
import re
from typing import Iterable, Iterator

ATTR_GTF_RE = re.compile(r'(\S+)\s+"([^"]*)"')
ATTR_GFF3_RE = re.compile(r"([^=;]+)=([^;]*)")

STOP_CODONS = {"TAA", "TAG", "TGA"}


def smart_open(path: str):
    """Open a plain or gzipped text file."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def parse_gtf_attributes(attr_str: str) -> dict[str, str]:
    """Parse a GTF attribute column (key "value"; ...)."""
    return {k: v for k, v in ATTR_GTF_RE.findall(attr_str)}


def parse_gff3_attributes(attr_str: str) -> dict[str, str]:
    """Parse a GFF3 attribute column (key=value;...)."""
    out = {}
    for part in attr_str.strip().split(";"):
        part = part.strip()
        if not part or "=" not in part:
            continue
        key, value = part.split("=", 1)
        out[key.strip()] = value.strip()
    return out


def iter_gtf(path: str) -> Iterator[tuple]:
    """Yield parsed GTF/GFF rows, skipping comments and malformed lines."""
    with smart_open(path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            yield (
                cols[0],
                cols[1],
                cols[2],
                int(cols[3]),
                int(cols[4]),
                cols[5],
                cols[6],
                cols[7],
                cols[8],
            )


def read_fasta(path: str) -> Iterator[tuple[str, str, str]]:
    """Yield (id, description, sequence) from a FASTA file."""
    seq_id = None
    description = ""
    chunks: list[str] = []
    with smart_open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if seq_id is not None:
                    yield seq_id, description, "".join(chunks)
                header = line[1:].strip()
                parts = header.split(None, 1)
                seq_id = parts[0] if parts else ""
                description = parts[1] if len(parts) > 1 else ""
                chunks = []
            elif seq_id is not None:
                chunks.append(line.strip())
    if seq_id is not None:
        yield seq_id, description, "".join(chunks)


def write_fasta(handle, seq_id: str, sequence: str, description: str = "", width: int = 60) -> None:
    header = f">{seq_id}" + (f" {description}" if description else "")
    handle.write(header + "\n")
    for i in range(0, len(sequence), width):
        handle.write(sequence[i : i + width] + "\n")


# --------------------------------------------------------------------------
# Transcript <-> genome coordinate handling
# --------------------------------------------------------------------------

def exons_in_transcript_order(exons: list[tuple[int, int]], strand: str) -> list[tuple[int, int]]:
    """Order 1-based inclusive genomic exons 5'->3' along the transcript."""
    return sorted(exons, key=lambda e: e[0], reverse=(strand == "-"))


def transcript_to_genome_blocks(
    exons: list[tuple[int, int]],
    strand: str,
    tx_start: int,
    tx_end: int,
) -> list[tuple[int, int]]:
    """Map a 1-based inclusive transcript interval onto genomic blocks.

    Returns blocks as 1-based inclusive (start, end) with start <= end,
    sorted by genomic start. Strand is honoured: on the minus strand
    transcript position 1 is the rightmost base of the rightmost exon.
    """
    if tx_start > tx_end:
        tx_start, tx_end = tx_end, tx_start

    blocks: list[tuple[int, int]] = []
    cursor = 1
    for exon_start, exon_end in exons_in_transcript_order(exons, strand):
        exon_len = exon_end - exon_start + 1
        exon_tx_start = cursor
        exon_tx_end = cursor + exon_len - 1

        ov_start = max(tx_start, exon_tx_start)
        ov_end = min(tx_end, exon_tx_end)
        if ov_start <= ov_end:
            offset_start = ov_start - exon_tx_start
            offset_end = ov_end - exon_tx_start
            if strand == "-":
                g_start = exon_end - offset_end
                g_end = exon_end - offset_start
            else:
                g_start = exon_start + offset_start
                g_end = exon_start + offset_end
            blocks.append((g_start, g_end))

        cursor = exon_tx_end + 1
        if cursor > tx_end:
            break

    return sorted(blocks)


def blocks_in_translation_order(
    blocks: Iterable[tuple[int, int]], strand: str
) -> list[tuple[int, int]]:
    """Order genomic blocks 5'->3' in the direction of translation."""
    return sorted(blocks, key=lambda b: b[0], reverse=(strand == "-"))


def block_phases(blocks: list[tuple[int, int]], strand: str) -> dict[tuple[int, int], int]:
    """GTF phase for each block: bases to skip to reach the next codon."""
    phases = {}
    consumed = 0
    for block in blocks_in_translation_order(blocks, strand):
        phases[block] = (3 - (consumed % 3)) % 3
        consumed += block[1] - block[0] + 1
    return phases


def codon_offset_at(
    position: int, block_start: int, block_end: int, phase: int, strand: str
) -> int:
    """Position of a genomic base within its codon (0, 1 or 2).

    `position`, `block_start` and `block_end` are 1-based inclusive.
    Two features share a reading frame when they return the same offset for
    the same genomic position.
    """
    if strand == "-":
        return (block_end - position + phase) % 3
    return (position - block_start + phase) % 3


def blocks_key(chrom: str, blocks: Iterable[tuple[int, int]], strand: str) -> str:
    """Stable string identity for a genomic CDS structure."""
    block_str = ",".join(f"{s}-{e}" for s, e in sorted(blocks))
    return f"{chrom}:{block_str}:{strand}"


def parse_blocks_key(key: str) -> tuple[str, list[tuple[int, int]], str]:
    chrom, block_str, strand = key.rsplit(":", 2)
    blocks = []
    for item in block_str.split(","):
        start, end = item.split("-")
        blocks.append((int(start), int(end)))
    return chrom, blocks, strand


def orf_span(blocks: Iterable[tuple[int, int]]) -> tuple[int, int]:
    blocks = list(blocks)
    return min(b[0] for b in blocks), max(b[1] for b in blocks)


def orf_length(blocks: Iterable[tuple[int, int]]) -> int:
    return sum(e - s + 1 for s, e in blocks)


def start_coordinate(blocks: list[tuple[int, int]], strand: str) -> int:
    """Genomic coordinate of the first translated base."""
    ordered = blocks_in_translation_order(blocks, strand)
    return ordered[0][1] if strand == "-" else ordered[0][0]


def stop_coordinate(blocks: list[tuple[int, int]], strand: str) -> int:
    """Genomic coordinate of the last base of the CDS (stop codon included)."""
    ordered = blocks_in_translation_order(blocks, strand)
    return ordered[-1][0] if strand == "-" else ordered[-1][1]


def read_transcript_exons(gtf_path: str) -> dict[str, dict]:
    """Collect exon structure per transcript from a GTF."""
    transcripts: dict[str, dict] = {}
    for chrom, _src, feature, start, end, _score, strand, _frame, attrs in iter_gtf(gtf_path):
        if feature != "exon":
            continue
        attributes = parse_gtf_attributes(attrs)
        tx_id = attributes.get("transcript_id")
        if not tx_id:
            continue
        record = transcripts.get(tx_id)
        if record is None:
            record = {
                "chrom": chrom,
                "strand": strand,
                "exons": [],
                "gene_id": attributes.get("gene_id", ""),
                "ref_gene_id": attributes.get("ref_gene_id", ""),
                "ref_gene_name": attributes.get("ref_gene_name", attributes.get("gene_name", "")),
            }
            transcripts[tx_id] = record
        record["exons"].append((start, end))
    for record in transcripts.values():
        record["exons"].sort()
        record["length"] = sum(e - s + 1 for s, e in record["exons"])
    return transcripts

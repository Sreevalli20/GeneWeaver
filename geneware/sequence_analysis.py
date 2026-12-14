"""Interactive DNA sequence analysis for GeneWeaver.

Operates on a single pasted/inline DNA sequence (or one record) and
returns real, computed sequence properties: nucleotide composition,
GC/AT content, windowed GC profile, reverse complement, codon
translation in all six reading frames, and open reading frames.

Everything here is deterministic sequence analysis — it does **not**
identify mutations, genetic disorders, or clinical variants. Those
require validated reference data (e.g. a matched control sample and a
curated variant database), which this module does not attempt.
"""

from __future__ import annotations

from typing import Any

from .aligner import revcomp
from .fasta import normalize_sequence

# Standard genetic code (NCBI transl_table 1), DNA codons.
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

STOP_CODONS = {"TAA", "TAG", "TGA"}
AA_NAMES = {
    "A": "Alanine", "R": "Arginine", "N": "Asparagine", "D": "Aspartic acid",
    "C": "Cysteine", "Q": "Glutamine", "E": "Glutamic acid", "G": "Glycine",
    "H": "Histidine", "I": "Isoleucine", "L": "Leucine", "K": "Lysine",
    "M": "Methionine", "F": "Phenylalanine", "P": "Proline", "S": "Serine",
    "T": "Threonine", "W": "Tryptophan", "Y": "Tyrosine", "V": "Valine",
    "*": "Stop",
}

# Detail caps keep API payloads reasonable for large pasted sequences.
MAX_TRANSLATED_CODEONS = 20_000       # codons per frame for the codon list
MAX_ORFS_PER_FRAME = 50
MAX_GC_WINDOWS = 240
MAX_DETAIL_BASES = 60_000             # cap for per-base interactive viewer


def _translate(codon: str) -> str:
    return CODON_TABLE.get(codon, "X")


def _frame_translation(seq: str, frame: int, strand: str) -> dict[str, Any]:
    """Translate one reading frame; returns codon list + protein string."""
    codons: list[dict[str, Any]] = []
    protein_chars: list[str] = []
    stops = 0
    for i in range(frame, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        aa = _translate(codon)
        protein_chars.append(aa)
        if aa == "*":
            stops += 1
        if len(codons) < MAX_TRANSLATED_CODEONS:
            codons.append({
                "index": len(codons),
                "position": i,
                "codon": codon,
                "aa": aa,
                "stop": aa == "*",
            })
    total = len(protein_chars)
    return {
        "strand": strand,
        "frame": frame + 1,
        "protein": "".join(protein_chars),
        "codons": codons,
        "stop_count": stops,
        "codon_count": total,
        "codons_truncated": total > len(codons),
        "truncated": False,
    }


def _find_orfs(seq: str, frame: int, strand: str,
               max_orfs: int = MAX_ORFS_PER_FRAME) -> list[dict[str, Any]]:
    """ATG..stop open reading frames in one reading frame (real scan)."""
    orfs: list[dict[str, Any]] = []
    start = None
    limit = len(seq) - 2
    for i in range(frame, limit, 3):
        codon = seq[i:i + 3]
        if codon == "ATG" and start is None:
            start = i
        elif codon in STOP_CODONS and start is not None:
            length_aa = (i - start) // 3 + 1
            orfs.append({
                "strand": strand,
                "frame": frame + 1,
                "start": start,
                "end": i + 3,
                "length_aa": length_aa,
                "sequence": seq[start:i + 3],
            })
            start = None
    if len(orfs) > max_orfs:
        orfs = sorted(orfs, key=lambda o: -o["length_aa"])[:max_orfs]
        orfs.sort(key=lambda o: o["start"])
    return orfs


def analyze_sequence(raw: str, name: str | None = None) -> dict[str, Any]:
    """Full composition + translation analysis of one DNA sequence."""
    seq, notes = normalize_sequence(raw, "input sequence")
    if not seq:
        raise ValueError("sequence is empty")

    length = len(seq)
    counts: dict[str, int] = {}
    for base in seq:
        counts[base] = counts.get(base, 0) + 1
    gc = counts.get("G", 0) + counts.get("C", 0)
    at = counts.get("A", 0) + counts.get("T", 0)
    ambiguous = sum(n for b, n in counts.items() if b not in "ACGT")

    rc = revcomp(seq)

    # Windowed GC profile — non-overlapping windows, real per-window counts.
    n_windows = min(MAX_GC_WINDOWS, max(1, length))
    win_len = max(1, -(-length // n_windows))  # ceil
    gc_windows: list[dict[str, Any]] = []
    for wstart in range(0, length, win_len):
        wseq = seq[wstart:wstart + win_len]
        wlen = len(wseq)
        wgc = sum(1 for b in wseq if b in "GC")
        gc_windows.append({
            "start": wstart,
            "end": wstart + wlen,
            "gc_percent": round(100.0 * wgc / wlen, 2) if wlen else 0.0,
        })

    # Six-frame translation + ORFs.
    frames: list[dict[str, Any]] = []
    orfs: list[dict[str, Any]] = []
    for strand, s in (("+", seq), ("-", rc)):
        for frame in range(3):
            t = _frame_translation(s, frame, strand)
            # Codon positions refer to the strand sequence; remap '-' frame
            # coordinates back to plus-strand coordinates for display.
            if strand == "-":
                for c in t["codons"]:
                    c["position"] = length - (c["position"] + 3)
                t["frame_length"] = length
            frames.append(t)
            orfs.extend(_find_orfs(s, frame, strand))
    orfs.sort(key=lambda o: (-o["length_aa"], o["start"]))
    for o in orfs:
        if o["strand"] == "-":
            o["start"], o["end"] = length - o["end"], length - o["start"]
            o["sequence"] = revcomp(o["sequence"])

    longest_orf = orfs[0] if orfs else None

    # Simple sequence-characteristic metrics.
    homopolymer_max = 1
    run = 1
    for i in range(1, length):
        if seq[i] == seq[i - 1]:
            run += 1
            homopolymer_max = max(homopolymer_max, run)
        else:
            run = 1

    return {
        "kind": "sequence_analysis",
        "name": name or "input sequence",
        "length": length,
        "base_counts": dict(sorted(counts.items())),
        "gc_percent": round(100.0 * gc / length, 2) if length else 0.0,
        "at_percent": round(100.0 * at / length, 2) if length else 0.0,
        "ambiguous_count": ambiguous,
        "ambiguous_percent": round(100.0 * ambiguous / length, 2) if length else 0.0,
        # IUPAC-aware complement (revcomp reverses; undo the reversal).
        "complement": revcomp(seq)[::-1][:MAX_DETAIL_BASES],
        "reverse_complement": rc[:MAX_DETAIL_BASES],
        "reverse_complement_truncated": length > MAX_DETAIL_BASES,
        "sequence_preview": seq[:MAX_DETAIL_BASES],
        "sequence_truncated": length > MAX_DETAIL_BASES,
        "gc_windows": gc_windows,
        "frames": frames,
        "orf_count": len(orfs),
        "longest_orf": longest_orf,
        "top_orfs": orfs[:10],
        "longest_homopolymer": homopolymer_max,
        "warnings": notes,
        "limitations": [
            "Composition and translation are computed directly from the "
            "entered sequence only.",
            "ORFs and translations are exploratory — a long ORF does not "
            "imply a functional gene, and no mutation or disease claim "
            "can be made without matched reference data.",
            "Ambiguous IUPAC bases translate as 'X' where undefined.",
        ],
    }

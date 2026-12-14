"""Built-in CRISPR reference library for GeneWeaver.

Ships real, publicly available DNA sequences fetched from NCBI Nucleotide
(``data/references/*.fasta``) together with metadata (organism, accession,
source) and guide-RNA candidates.

Guide entries are explicitly labelled:

* ``documented`` — a guide sequence published in the peer-reviewed
  literature for this locus (see ``source`` for the citation).
* ``generated``  — a computationally selected candidate produced by
  :func:`guide_candidates`; **not** an experimentally validated guide.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .fasta import FastaParseError, iter_fasta

REF_DIR = Path(__file__).resolve().parent.parent / "data" / "references"

_IUPAC_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn",
                                  "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")


def revcomp(seq: str) -> str:
    return seq.translate(_IUPAC_COMPLEMENT)[::-1]


@dataclass(frozen=True)
class ReferenceGuide:
    guide: str            # 5'->3' protospacer sequence to scan for
    kind: str             # "documented" | "generated"
    strand: str           # strand of the reference the site sits on ("+"|"-")
    pam: str              # PAM motif observed at the site
    position: int | None  # 0-based offset of the site (informational)
    source: str           # citation or generation method
    note: str = ""


@dataclass(frozen=True)
class Reference:
    id: str
    name: str
    organism: str
    gene_id: str
    accession: str
    fasta_file: str
    source: str
    description: str
    documented_guides: tuple[ReferenceGuide, ...] = ()
    guide_count: int = 6


REFERENCES: tuple[Reference, ...] = (
    Reference(
        id="phix174",
        name="phiX174 bacteriophage genome",
        organism="Escherichia phage phiX174",
        gene_id="Complete genome",
        accession="NC_001422.1",
        fasta_file="NC_001422.1.fasta",
        source="NCBI Nucleotide",
        description=(
            "Complete 5,386 bp genome of the well-studied phiX174 "
            "bacteriophage — the first DNA genome ever sequenced "
            "(Sanger, 1977). Compact enough for instant scans while "
            "remaining a real, fully annotated reference."
        ),
    ),
    Reference(
        id="tp53",
        name="TP53 mRNA — transcript variant 1",
        organism="Homo sapiens",
        gene_id="TP53 (tumor protein p53)",
        accession="NM_000546.6",
        fasta_file="NM_000546.6.fasta",
        source="NCBI RefSeq",
        description=(
            "2,512 bp human TP53 messenger RNA (RefSeq NM_000546.6), "
            "the transcript of the 'guardian of the genome' tumour "
            "suppressor. A clinically important locus and a common "
            "CRISPR editing target."
        ),
    ),
    Reference(
        id="hbb",
        name="HBB mRNA — hemoglobin beta",
        organism="Homo sapiens",
        gene_id="HBB (hemoglobin subunit beta)",
        accession="NM_000518.5",
        fasta_file="NM_000518.5.fasta",
        source="NCBI RefSeq",
        description=(
            "628 bp human hemoglobin beta mRNA (RefSeq NM_000518.5). "
            "HBB is the gene mutated in sickle-cell disease, and it is "
            "one of the most heavily targeted loci in therapeutic "
            "CRISPR research — including a guide used in a landmark "
            "2016 clinical-research study."
        ),
        documented_guides=(
            ReferenceGuide(
                guide="CTTGCCCCACAGGGCAGTAA",
                kind="documented",
                strand="-",
                pam="CGG",
                position=None,
                source=("DeWitt et al., Nature Biotechnology 34, "
                        "125–131 (2016), doi:10.1038/nbt.3443 — "
                        "sickle-mutation correction in human HSPCs"),
                note=("20-nt protospacer adjacent to a CGG PAM; the "
                      "published target sequence is "
                      "5'-CTTGCCCCACAGGGCAGTAACGG-3'."),
            ),
            ReferenceGuide(
                guide="GTAACGGCAGACTTCTCCTC",
                kind="documented",
                strand="-",
                pam="AGG",
                position=None,
                source=("HBB-targeting sgRNA panel, patent application "
                        "US20220380756A1 (SEQ ID NO:1/2)"),
                note=("20-nt protospacer adjacent to an AGG PAM "
                      "(non-canonical but SpCas9-compatible)."),
            ),
        ),
    ),
    Reference(
        id="m13",
        name="M13 bacteriophage genome",
        organism="Enterobacteria phage M13",
        gene_id="Complete genome",
        accession="NC_003287.2",
        fasta_file="NC_003287.2.fasta",
        source="NCBI Nucleotide",
        description=(
            "6,407 bp circular single-stranded DNA phage genome "
            "(NC_003287.2) — the workhorse of molecular cloning and "
            "phage display. A realistic mid-size bacterial-virus "
            "target for off-target scanning."
        ),
    ),
)

_BY_ID = {r.id: r for r in REFERENCES}


def list_references() -> list[dict]:
    """Public metadata for every reference (no sequences)."""
    out = []
    for ref in REFERENCES:
        out.append({
            "id": ref.id,
            "name": ref.name,
            "organism": ref.organism,
            "gene_id": ref.gene_id,
            "accession": ref.accession,
            "source": ref.source,
            "description": ref.description,
            "documented_guides": len(ref.documented_guides),
        })
    return out


def get_reference(ref_id: str) -> Reference | None:
    return _BY_ID.get(ref_id)


def load_records(ref: Reference):
    """Parse the reference FASTA; raises FastaParseError on failure."""
    return list(iter_fasta(REF_DIR / ref.fasta_file))


_IUPAC_SETS = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}


def _motif_matches(pattern: str, text: str) -> bool:
    return all(ch in _IUPAC_SETS[p] for p, ch in zip(pattern, text))


def _gc(seq: str) -> float:
    g = seq.count("G") + seq.count("C")
    a = seq.count("A") + seq.count("T")
    return 100.0 * g / max(g + a, 1)


def _guide_quality(seq20: str) -> float:
    """Simple ranking heuristic for generated guide candidates."""
    gc = _gc(seq20)
    score = 100.0 - abs(gc - 50.0) * 2.0
    for base in "ACGT":
        run = best = 0
        for ch in seq20:
            run = run + 1 if ch == base else 0
            best = max(best, run)
        score -= max(0, best - 3) * 8.0
    if "N" in seq20:
        score -= 50.0
    return score


def guide_candidates(ref: Reference, pam: str = "NGG",
                     limit: int = 6) -> list[dict]:
    """Ranked *generated* guide candidates for a reference.

    Finds 20-nt protospacers immediately followed by ``pam`` on either
    strand of the first record's sequence. These are computational
    suggestions only — never represented as validated guides.
    """
    records = load_records(ref)
    seq = records[0].sequence.upper()
    plen = len(pam)
    glen = 20
    found: list[tuple[float, str, str, int]] = []

    def scan(s: str, strand: str) -> None:
        for i in range(0, len(s) - glen - plen + 1):
            motif = s[i + glen:i + glen + plen]
            if not _motif_matches(pam.upper(), motif):
                continue
            g = s[i:i + glen]
            if "N" in g:
                continue
            found.append((_guide_quality(g), g, strand, i))

    scan(seq, "+")
    scan(revcomp(seq), "-")
    found.sort(key=lambda t: -t[0])

    out = []
    seen = set()
    for score, g, strand, pos in found:
        if g in seen:
            continue
        seen.add(g)
        out.append({
            "guide": g,
            "kind": "generated",
            "strand": strand,
            "pam": pam,
            "position": pos,
            "gc_percent": round(_gc(g), 1),
            "quality_score": round(score, 1),
            "source": ("GeneWeaver guide finder — computationally "
                       "selected 20-nt protospacer adjacent to an "
                       "NGG PAM; not experimentally validated."),
            "note": ("Generated candidate. Run the scan to see where "
                     "this guide matches in the reference."),
        })
        if len(out) >= limit:
            break
    return out


def reference_payload(ref: Reference, include_guides: bool = True) -> dict:
    """Full reference detail: metadata + records + guide list."""
    records = load_records(ref)
    guides = [
        {
            "guide": g.guide,
            "kind": g.kind,
            "strand": g.strand,
            "pam": g.pam,
            "position": g.position,
            "source": g.source,
            "note": g.note,
        }
        for g in ref.documented_guides
    ]
    if include_guides:
        guides.extend(guide_candidates(ref))
    return {
        "id": ref.id,
        "name": ref.name,
        "organism": ref.organism,
        "gene_id": ref.gene_id,
        "accession": ref.accession,
        "source": ref.source,
        "description": ref.description,
        "records": [
            {"id": r.record_id, "description": r.description,
             "length": r.length, "sequence": r.sequence}
            for r in records
        ],
        "guides": guides,
        "guide_kinds": {
            "documented": "Published guide from the peer-reviewed "
                          "literature (see source).",
            "generated": "Computationally generated candidate — not "
                         "an experimentally validated guide.",
        },
    }

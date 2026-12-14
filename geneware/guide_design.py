"""Guide-candidate suggestion helpers for GeneWeaver.

These functions only *propose* computationally derived guide spacers from a
user-supplied target sequence. They are not experimentally validated guides
and must always be labelled as generated candidates in the UI.
"""

from __future__ import annotations

from dataclasses import dataclass

from .aligner import bases_compatible, revcomp

_GUIDE_LEN = 20
_PAM_LEN = 3
_MAX_SCAN = 2_000_000


@dataclass(frozen=True)
class GuideCandidate:
    guide: str
    pam: str
    strand: str
    start: int          # plus-strand start of protospacer window
    end: int            # plus-strand end (half-open)
    pam_start: int
    pam_end: int
    gc_percent: float

    def to_dict(self) -> dict[str, object]:
        return {
            "guide": self.guide,
            "pam": self.pam,
            "strand": self.strand,
            "start": self.start,
            "end": self.end,
            "pam_start": self.pam_start,
            "pam_end": self.pam_end,
            "gc_percent": self.gc_percent,
        }


def _compatible(pattern_base: str, seq_base: str) -> bool:
    return bases_compatible(pattern_base, seq_base)


def _matches(seq: str, start: int, pattern: str) -> bool:
    if start < 0 or start + len(pattern) > len(seq):
        return False
    return all(
        _compatible(p, b)
        for p, b in zip(pattern, seq[start:start + len(pattern)], strict=True)
    )


def _gc_percent(seq: str) -> float:
    if not seq:
        return 0.0
    gc = sum(1 for b in seq if b in "GC")
    return round(100.0 * gc / len(seq), 2)


def _rank_key(item: GuideCandidate) -> tuple[int, int, int]:
    # Prefer balanced GC, then longer exact ACGT guides, then stable order.
    gc = item.gc_percent
    gc_penalty = 0 if 40.0 <= gc <= 60.0 else min(abs(gc - 50.0), 50.0)
    ambiguous = sum(1 for b in item.guide if b not in "ACGT")
    return (int(gc_penalty * 10), ambiguous, item.start)


def propose_guides(
    sequence: str,
    *,
    pam_pattern: str = "NGG",
    guide_len: int = _GUIDE_LEN,
    limit: int = 12,
) -> list[GuideCandidate]:
    """Return real guide candidates derived from ``sequence``.

    For a PAM match at plus-strand ``[j, j+pam_len)``:

    * forward-strand guide: ``sequence[j-guide_len:j]`` (PAM is 3' of the
      protospacer on the plus strand);
    * reverse-strand guide: reverse complement of
      ``sequence[j+pam_len:j+pam_len+guide_len]`` where the plus-strand PAM
      footprint matches ``revcomp(pam_pattern)``.
    """
    seq = "".join(sequence.split()).upper().replace("U", "T")
    pam = "".join(pam_pattern.split()).upper()
    if not seq or len(pam) != _PAM_LEN or guide_len < 10 or guide_len > 30:
        return []
    if len(seq) > _MAX_SCAN:
        seq = seq[:_MAX_SCAN]

    pam_rc = revcomp(pam)
    found: dict[tuple[str, int], GuideCandidate] = {}

    # Forward candidates: PAM directly after the plus-strand protospacer.
    for j in range(guide_len, len(seq) - _PAM_LEN + 1):
        if not _matches(seq, j, pam):
            continue
        guide = seq[j - guide_len:j]
        if len(guide) != guide_len:
            continue
        cand = GuideCandidate(
            guide=guide,
            pam=seq[j:j + _PAM_LEN],
            strand="+",
            start=j - guide_len,
            end=j,
            pam_start=j,
            pam_end=j + _PAM_LEN,
            gc_percent=_gc_percent(guide),
        )
        found[("+", cand.start)] = cand

    # Reverse candidates: plus-strand footprint is revcomp(PAM), and the
    # guide is the reverse complement of the downstream plus-strand window.
    for j in range(0, len(seq) - guide_len - _PAM_LEN + 1):
        if not _matches(seq, j, pam_rc):
            continue
        plus_window = seq[j + _PAM_LEN:j + _PAM_LEN + guide_len]
        guide = revcomp(plus_window)
        cand = GuideCandidate(
            guide=guide,
            pam=revcomp(seq[j:j + _PAM_LEN]),
            strand="-",
            start=j + _PAM_LEN,
            end=j + _PAM_LEN + guide_len,
            pam_start=j,
            pam_end=j + _PAM_LEN,
            gc_percent=_gc_percent(guide),
        )
        found[("-", cand.start)] = cand

    ranked = sorted(found.values(), key=_rank_key)
    # De-duplicate identical guide strings while preserving strand context.
    seen_guides: set[str] = set()
    out: list[GuideCandidate] = []
    for cand in ranked:
        key = cand.guide
        if key in seen_guides:
            continue
        seen_guides.add(key)
        out.append(cand)
        if len(out) >= limit:
            break
    return out

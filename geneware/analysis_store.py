"""Helpers for persisting and restoring GeneWeaver analyses."""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

from .aligner import Candidate, ScanStats
from .fasta import FastaRecord, iter_fasta
from .pipeline import AnalysisResult
from .scoring import ScoredCandidate
from . import store


def candidate_from_dict(d: dict[str, Any]) -> Candidate:
    return Candidate(
        chromosome=d["chromosome"],
        start=int(d["start"]),
        end=int(d["end"]),
        strand=d["strand"],
        mismatches=int(d["mismatches"]),
        mismatch_positions=tuple(d.get("mismatch_positions") or ()),
        pam=d.get("pam", ""),
        pam_compatible=bool(d.get("pam_compatible", True)),
        guide=d.get("guide", ""),
        matched_sequence=d.get("matched_sequence", ""),
        genomic_sequence=d.get("genomic_sequence", ""),
        ambiguous_positions=tuple(d.get("ambiguous_positions") or ()),
    )


def restore_analysis(payload: dict[str, Any]) -> AnalysisResult:
    """Rebuild an AnalysisResult from a persisted JSON payload."""
    extra = payload.get("extra") or {}
    inline = extra.get("inline_sequence")
    records: list[FastaRecord] = []
    fasta_path = payload.get("fasta_path") or ""
    if inline:
        per_record = (payload.get("sequence_stats") or {}).get("per_record") or []
        rid = (per_record[0].get("id") if per_record else None) or (
            (payload.get("candidates") or [{}])[0].get("chromosome")
        ) or "pasted_sequence"
        records = [FastaRecord(
            record_id=rid,
            description="inline pasted sequence",
            sequence=inline,
        )]
    else:
        try:
            records = list(iter_fasta(fasta_path))
        except Exception:
            records = []

    scored = [
        ScoredCandidate(candidate_from_dict(d), float(d.get("score", 0.0)))
        for d in payload.get("candidates") or []
    ]
    scan_stats = payload.get("scan_stats") or {}
    stats = ScanStats(
        bases_processed=int(scan_stats.get("bases_processed", 0)),
        windows_evaluated=int(scan_stats.get("windows_evaluated", 0)),
        candidates_found=int(scan_stats.get("candidates_found", 0)),
        chunks_scanned=int(scan_stats.get("chunks_scanned", 0)),
    )
    return AnalysisResult(
        backend=payload.get("backend", "cpu"),
        guide=payload.get("guide", ""),
        pam_patterns=tuple(payload.get("pam_patterns") or ()),
        strands=tuple(payload.get("strands") or ()),
        max_mismatches=int(payload.get("max_mismatches", 0)),
        require_pam=bool(payload.get("require_pam", True)),
        fasta_path=fasta_path,
        records=records,
        sequence_stats=payload.get("sequence_stats") or {},
        candidates=[s.candidate for s in scored],
        scored=scored,
        stats=stats,
        score_summary=payload.get("score_summary") or {},
        elapsed_seconds=float(payload.get("elapsed_seconds", 0.0)),
        extra=extra,
    )


def save_result(analysis: AnalysisResult, *, target_name: str | None = None,
                inline_sequence: str | None = None) -> str | None:
    """Persist an analysis and return its id (None on storage failure)."""
    payload = analysis.analysis_dict()
    payload["finished"] = payload.get("finished") or datetime.now(
        timezone.utc
    ).isoformat(timespec="seconds")
    extra = payload.setdefault("extra", {})
    if target_name:
        extra["display_name"] = target_name
    if inline_sequence:
        extra["inline_sequence"] = inline_sequence
        extra["target_kind"] = "pasted_sequence"
    else:
        extra.setdefault("target_kind", "fasta")
    try:
        return store.save_analysis(payload)
    except OSError:
        return None


def load_saved(analysis_id: str) -> tuple[dict[str, Any], AnalysisResult] | None:
    payload = store.load_analysis(analysis_id)
    if payload is None:
        return None
    return payload, restore_analysis(payload)

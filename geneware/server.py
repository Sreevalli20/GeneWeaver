"""GeneWeaver web application server (FastAPI + static SPA).

Serves the research-workspace frontend from ``geneware/static/`` and a
JSON API that drives the *same* Python scientific engine used by the CLI
and terminal dashboard: :mod:`geneware.fasta`,
:mod:`geneware.pipeline`, :mod:`geneware.alignment_view`,
:mod:`geneware.scoring`, and :mod:`geneware.reports`.

Run with::

    python -m geneware            # launches this server (default port 8501)
    python -m geneware --port N
    uvicorn geneware.server:app --port 8501

State is intentionally in-memory (one genome + one analysis at a time);
this is a desktop research workbench, not a multi-user service.
"""

from __future__ import annotations

import mimetypes
import threading
import traceback
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from fastapi import FastAPI, HTTPException, Response, UploadFile
from fastapi.responses import FileResponse, HTMLResponse
from pydantic import BaseModel, Field

from . import __version__, references as gw_references
from . import sequence_analysis, store
from .aligner import (
    DEFAULT_PAM_PATTERNS,
    DEFAULT_STRANDS,
    AlignError,
    Candidate,
    ScanStats,
    validate_guide,
)
from .alignment_view import alignment_segments, candidate_view
from .fasta import (
    FastaParseError,
    FastaRecord,
    compute_stats,
    iter_fasta,
    normalize_sequence,
)
from .guide_design import propose_guides
from .pipeline import (
    AnalysisResult,
    run_analysis,
    run_benchmark,
)
from .reports import write_csv, write_html, write_json, write_pdf
from .scoring import (
    ScoredCandidate,
    _effective_ambiguous_positions,
    score_breakdown,
)
from .store import MAX_UPLOAD_BYTES

STATIC_DIR = Path(__file__).resolve().parent / "static"
EXAMPLE_FASTA = Path(__file__).resolve().parent.parent / "data" / "example.fasta"
REPORT_DIR = Path(__import__("tempfile").gettempdir()) / "geneware_reports"
ALLOWED_SUFFIXES = store.ALLOWED_SUFFIXES

app = FastAPI(title="GeneWeaver", version=__version__)


_missing_frontend_html = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>GeneWeaver</title>
<style>body{background:#0b1120;color:#e2e8f0;font-family:system-ui,sans-serif;
display:flex;align-items:center;justify-content:center;height:100vh;margin:0}
.box{max-width:34rem;padding:2rem;border:1px solid #1e293b;border-radius:12px}
code{background:#111a2e;padding:.15rem .4rem;border-radius:4px}</style></head>
<body><div class="box"><h2>GeneWeaver frontend not built</h2>
<p>The API is running, but the React frontend has not been built yet.</p>
<p>From the repository root run:</p>
<pre><code>cd web
npm install
npm run build</code></pre>
<p>Then reload this page. For development, run <code>npm run dev</code>
in <code>web/</code> instead (it proxies <code>/api</code> here).</p>
</div></body></html>"""


_state: dict[str, Any] = {
    "fasta_path": None,
    "fasta_name": None,
    "records": [],
    "stats": None,
    "analysis": None,
    "history": [],
    "job": {
        "status": "idle",  # idle | running | done | error | cancelled
        "progress_done": 0,
        "progress_total": 0,
        "message": "",
        "error": None,
        "started": None,
        "finished": None,
    },
    "benchmarks": [],   # recorded Performance Center runs
    "bench_job": {
        "status": "idle", "progress_done": 0, "progress_total": 0,
        "message": "", "error": None, "started": None, "finished": None,
    },
    "cancel_requested": False,
}
_state["history"] = store.load_history()
_lock = threading.Lock()


class _AnalysisCancelled(Exception):
    """Raised inside the progress callback to stop a scan cooperatively."""


def _fresh_job() -> dict[str, Any]:
    return {
        "status": "idle", "progress_done": 0, "progress_total": 0,
        "message": "", "error": None, "started": None, "finished": None,
    }


MAX_SEQUENCE_WINDOW = 10_000
MAX_INLINE_SEQUENCE = 250_000


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _utcnow() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _require_genome() -> None:
    if not _state["records"]:
        raise HTTPException(status_code=409, detail="No genome loaded")


def _require_analysis() -> Any:
    analysis = _state["analysis"]
    if analysis is None:
        raise HTTPException(status_code=409, detail="No analysis results yet")
    return analysis


def _load_fasta(path: Path, name: str) -> dict[str, Any]:
    """Parse a FASTA file into app state. Raises HTTPException on error."""
    try:
        records = list(iter_fasta(path))
    except FastaParseError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    stats = compute_stats(records).to_dict()
    try:
        if Path(path).resolve().parent == store.genome_dir().resolve():
            store.write_genome_stats(Path(path).name, stats)
    except OSError:
        pass
    with _lock:
        _state["fasta_path"] = str(path)
        _state["fasta_name"] = name
        _state["records"] = records
        _state["stats"] = stats
        _state["analysis"] = None
        _state["job"] = _fresh_job()
        _state["cancel_requested"] = False
    return _genome_payload()


def _genome_payload() -> dict[str, Any]:
    records = _state["records"]
    if not records:
        return {"loaded": False}
    preview_len = 240
    items = []
    per_record = _state["stats"]["per_record"]
    for rec, pr in zip(records, per_record, strict=True):
        items.append({
            "id": rec.record_id,
            "description": rec.description,
            "length": rec.length,
            "gc_percent": pr["gc_percent"],
            "preview": rec.sequence[:preview_len],
            "preview_truncated": rec.length > preview_len,
        })
    return {
        "loaded": True,
        "filename": _state["fasta_name"],
        "path": _state["fasta_path"],
        "stats": _state["stats"],
        "records": items,
    }


def _analysis_summary(analysis: Any) -> dict[str, Any]:
    return {
        "backend": analysis.backend,
        "processing_method": analysis.processing_method,
        "guide": analysis.guide,
        "pam_patterns": list(analysis.pam_patterns),
        "strands": list(analysis.strands),
        "max_mismatches": analysis.max_mismatches,
        "require_pam": analysis.require_pam,
        "fasta_name": (
            analysis.extra.get("display_name")
            or Path(analysis.fasta_path).name
        ),
        "reference": analysis.extra.get("reference"),
        "elapsed_seconds": analysis.elapsed_seconds,
        "total_seconds": analysis.extra.get("total_seconds"),
        "candidate_count": len(analysis.scored),
        "matches_found": analysis.stats.candidates_found,
        "score_summary": analysis.score_summary,
        "scan_stats": analysis.stats.to_dict(),
        "sequence_stats": analysis.sequence_stats,
        "scan_diagnostics": (analysis.extra or {}).get("scan_diagnostics"),
        "extra": analysis.extra,
    }


# ---------------------------------------------------------------------------
# request models
# ---------------------------------------------------------------------------

class AnalyzeRequest(BaseModel):
    guide: str = Field(min_length=1)
    pam_patterns: list[str] | None = None
    strands: list[str] | None = None
    max_mismatches: int = Field(default=0, ge=0, le=10)
    require_pam: bool = True
    backend: str = "auto"


class SequenceAnalyzeRequest(AnalyzeRequest):
    """CRISPR scan request plus the inline target sequence.

    Exactly one target source is required: ``sequence`` (pasted text)
    or ``record`` (a record id from the currently loaded genome).
    """
    sequence: str | None = None
    record: str | None = None
    name: str | None = None
    # Optional provenance when the sequence came from the built-in
    # reference library — persisted with the saved analysis.
    reference_id: str | None = None
    reference_name: str | None = None
    guide_kind: str | None = None


class BenchmarkRequest(BaseModel):
    guide: str = Field(min_length=1)
    pam_patterns: list[str] | None = None
    strands: list[str] | None = None
    max_mismatches: int = Field(default=0, ge=0, le=10)
    require_pam: bool = True
    backend: str = "cpu"  # cpu | gpu | dask | auto
    chunk_size: int = Field(default=1_000_000, ge=1_000, le=50_000_000)
    overlap: int = Field(default=64, ge=0, le=10_000)


# ---------------------------------------------------------------------------
# API routes
# ---------------------------------------------------------------------------

@app.get("/api/system")
def system_info() -> dict[str, Any]:
    """Real environment + backend availability probe."""
    import os
    import platform
    import sys

    info: dict[str, Any] = {
        "version": __version__,
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "data_dir": str(store.data_dir()),
    }
    try:
        import numba
        info["numba"] = numba.__version__
    except Exception:
        info["numba"] = None
    try:
        from .gpu import detect_gpu
        gpu = detect_gpu()
        info["gpu"] = gpu.to_dict()
    except Exception as exc:  # never let a probe break the UI
        info["gpu"] = {"available": False, "reason": str(exc)}
    try:
        import distributed  # noqa: F401
        info["dask"] = {"available": True}
    except Exception:
        info["dask"] = {"available": False}
    return info


@app.get("/api/genome")
def get_genome() -> dict[str, Any]:
    return _genome_payload()


@app.get("/api/genome/sequence")
def genome_sequence(record: str, start: int = 0, end: int = 2000) -> dict[str, Any]:
    """Return a bounded window of a record's sequence for the viewer."""
    _require_genome()
    rec = next((r for r in _state["records"] if r.record_id == record), None)
    if rec is None:
        raise HTTPException(status_code=404, detail=f"record {record!r} not found")
    start = max(0, min(start, len(rec.sequence)))
    end = max(start, min(end, len(rec.sequence), start + MAX_SEQUENCE_WINDOW))
    return {
        "record": rec.record_id,
        "description": rec.description,
        "length": rec.length,
        "start": start,
        "end": end,
        "sequence": rec.sequence[start:end],
    }


@app.post("/api/genome/upload")
async def upload_genome(file: UploadFile) -> dict[str, Any]:
    suffix = Path(file.filename or "").suffix.lower()
    if suffix not in ALLOWED_SUFFIXES:
        raise HTTPException(
            status_code=422,
            detail=f"unsupported file type {suffix!r}; "
                   "expected .fasta/.fa/.fna",
        )
    store.ensure_dirs()
    dest = store.genome_dir() / store.safe_filename(file.filename or "")
    size = 0
    with dest.open("wb") as out:
        while chunk := await file.read(1024 * 1024):
            size += len(chunk)
            if size > MAX_UPLOAD_BYTES:
                out.close()
                dest.unlink(missing_ok=True)
                raise HTTPException(status_code=413, detail="file too large")
            out.write(chunk)
    return _load_fasta(dest, dest.name)


# ---------------------------------------------------------------------------
# genome library — previously uploaded FASTA files persist across restarts
# ---------------------------------------------------------------------------

@app.get("/api/genomes")
def genome_library() -> dict[str, Any]:
    loaded = _state["fasta_name"]
    items = []
    for entry in store.list_genomes():
        entry["loaded"] = entry["name"] == loaded
        items.append(entry)
    return {"items": items}


@app.post("/api/genomes/{name}/load")
def load_library_genome(name: str) -> dict[str, Any]:
    path = store.genome_path(name)
    if path is None:
        raise HTTPException(status_code=404, detail="genome not found")
    return _load_fasta(path, path.name)


@app.delete("/api/genomes/{name}")
def delete_library_genome(name: str) -> dict[str, Any]:
    path = store.genome_path(name)
    if path is None:
        raise HTTPException(status_code=404, detail="genome not found")
    was_loaded = _state["fasta_name"] == path.name
    store.delete_genome(name)
    if was_loaded:
        with _lock:
            _state["fasta_path"] = None
            _state["fasta_name"] = None
            _state["records"] = []
            _state["stats"] = None
            _state["analysis"] = None
            _state["job"] = _fresh_job()
            _state["cancel_requested"] = False
    return {"deleted": True, "was_loaded": was_loaded}


@app.post("/api/genome/example")
def load_example() -> dict[str, Any]:
    return _load_fasta(EXAMPLE_FASTA, EXAMPLE_FASTA.name)


@app.delete("/api/genome")
def clear_genome() -> dict[str, Any]:
    with _lock:
        _state["fasta_path"] = None
        _state["fasta_name"] = None
        _state["records"] = []
        _state["stats"] = None
        _state["analysis"] = None
        _state["job"] = _fresh_job()
        _state["cancel_requested"] = False
    return {"loaded": False}


@app.get("/api/history")
def history() -> dict[str, Any]:
    return {"items": list(reversed(_state["history"]))}


@app.post("/api/analyze", status_code=202)
def start_analysis(req: AnalyzeRequest) -> dict[str, Any]:
    _require_genome()
    job = _state["job"]
    if job["status"] == "running":
        raise HTTPException(status_code=409, detail="an analysis is already running")

    guide, pams, strands, backend = _validate_scan_request(req)
    _launch_scan_job(
        fasta_path=_state["fasta_path"],
        records=list(_state["records"]),
        guide=guide, pam_patterns=pams, strands=strands,
        max_mismatches=req.max_mismatches, require_pam=req.require_pam,
        backend=backend,
    )
    return {"status": "running"}


@app.post("/api/analyze/sequence", status_code=202)
def start_sequence_analysis(req: "SequenceAnalyzeRequest") -> dict[str, Any]:
    """CRISPR scan against a pasted inline sequence (no genome file).

    The sequence is normalised with the same IUPAC rules as FASTA
    parsing and scanned by the identical CPU/GPU/Dask engine. The scan
    target is stored inside the saved analysis payload so the run can be
    reopened later even though no FASTA file exists on disk.
    """
    job = _state["job"]
    if job["status"] == "running":
        raise HTTPException(status_code=409, detail="an analysis is already running")

    seq: str | None = None
    inline_sequence: str | None = None
    extra_meta: dict[str, Any] = {}
    display = (req.name or "").strip()
    fasta_path = "pasted_sequence"
    records: list[FastaRecord]

    if req.record:
        # Scan a single record of the currently loaded genome. The
        # record is already parsed in memory, so chromosome-scale
        # targets are supported without the inline-size cap.
        _require_genome()
        rec = next(
            (r for r in _state["records"] if r.record_id == req.record), None
        )
        if rec is None:
            raise HTTPException(
                status_code=404, detail=f"record {req.record!r} not found"
            )
        records = [rec]
        fasta_path = str(_state["fasta_path"])
        if not display:
            display = rec.record_id
        extra_meta["display_name"] = display or rec.record_id
        if req.guide_kind:
            extra_meta["guide_kind"] = req.guide_kind
    else:
        if not req.sequence:
            raise HTTPException(
                status_code=422,
                detail="provide either 'sequence' or 'record'",
            )
        try:
            seq, _notes = normalize_sequence(req.sequence, "pasted sequence")
        except FastaParseError as exc:
            raise HTTPException(status_code=422, detail=str(exc)) from exc
        if len(seq) > MAX_INLINE_SEQUENCE:
            raise HTTPException(
                status_code=422,
                detail=f"sequence too long ({len(seq):,} bp); "
                       f"maximum for inline scans is {MAX_INLINE_SEQUENCE:,} bp. "
                       "Upload larger genomes as FASTA instead.",
            )
        inline_sequence = seq
        records = [FastaRecord(
            record_id=display or "pasted_sequence",
            description="inline pasted sequence",
            sequence=seq,
        )]
        if req.reference_id:
            ref = gw_references.get_reference(req.reference_id)
            if ref is not None:
                extra_meta["reference"] = {
                    "id": ref.id, "name": ref.name,
                    "accession": ref.accession, "organism": ref.organism,
                    "gene_id": ref.gene_id,
                }
                display = display or f"{ref.name} ({ref.accession})"
        if display:
            extra_meta["display_name"] = display
        if req.guide_kind:
            extra_meta["guide_kind"] = req.guide_kind

    guide, pams, strands, backend = _validate_scan_request(req)
    _launch_scan_job(
        fasta_path=fasta_path,
        records=records,
        guide=guide, pam_patterns=pams, strands=strands,
        max_mismatches=req.max_mismatches, require_pam=req.require_pam,
        backend=backend,
        inline_sequence=inline_sequence,
        extra_meta=extra_meta,
    )
    return {"status": "running"}


def _validate_scan_request(req: AnalyzeRequest):
    try:
        guide = validate_guide(req.guide)
    except AlignError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    if req.backend not in ("cpu", "gpu", "dask", "auto"):
        raise HTTPException(status_code=422, detail="invalid backend")
    pams = tuple(p.strip().upper() for p in (req.pam_patterns or DEFAULT_PAM_PATTERNS) if p.strip())
    if not pams:
        raise HTTPException(status_code=422, detail="at least one PAM pattern required")
    strands = tuple(s for s in (req.strands or DEFAULT_STRANDS) if s in ("+", "-"))
    if not strands:
        raise HTTPException(status_code=422, detail="select at least one strand")
    return guide, pams, strands, req.backend


def _launch_scan_job(*, fasta_path: str, records: list[FastaRecord],
                     guide: str, pam_patterns: tuple[str, ...],
                     strands: tuple[str, ...], max_mismatches: int,
                     require_pam: bool, backend: str,
                     inline_sequence: str | None = None,
                     extra_meta: dict[str, Any] | None = None) -> None:
    """Start the shared background scan job used by both scan endpoints."""
    with _lock:
        _state["job"] = {
            "status": "running", "progress_done": 0, "progress_total": 0,
            "message": "initialising", "error": None,
            "started": _utcnow(), "finished": None,
        }
        _state["analysis"] = None
        _state["cancel_requested"] = False

    def progress(done: int, total: int) -> None:
        with _lock:
            if _state["cancel_requested"]:
                raise _AnalysisCancelled("cancelled by user")
            _state["job"]["progress_done"] = done
            _state["job"]["progress_total"] = max(total, 1)
            _state["job"]["message"] = f"scanning {done}/{max(total, 1)} chunks"

    def worker() -> None:
        try:
            result = run_analysis(
                fasta_path, guide,
                backend=backend,
                pam_patterns=pam_patterns,
                strands=strands,
                max_mismatches=max_mismatches,
                require_pam=require_pam,
                records=records,
                progress=progress,
            )
            if inline_sequence is not None:
                # Persisted inside the payload so saved runs can rebuild
                # their record context after a restart.
                result.extra["inline_sequence"] = inline_sequence
            if extra_meta:
                result.extra.update(extra_meta)
            # Persist the full payload so the run can be reopened later
            # and exported again; history gets a matching summary entry.
            # This happens BEFORE the job is marked done so clients that
            # react to "done" can always find the saved record.
            payload = result.analysis_dict()
            payload["finished"] = _utcnow()
            try:
                analysis_id = store.save_analysis(payload)
            except OSError:
                analysis_id = None
            entry = {
                "id": analysis_id,
                "kind": "crispr",
                "finished": payload["finished"],
                "summary": _analysis_summary(result),
            }
            try:
                store.append_history(entry)
            except OSError:
                pass
            with _lock:
                _state["analysis"] = result
                _state["job"].update(
                    status="done", message="complete",
                    finished=_utcnow(),
                )
                _state["history"].append(entry)
        except _AnalysisCancelled:
            with _lock:
                _state["job"].update(
                    status="cancelled", message="cancelled",
                    error="cancelled by user", finished=_utcnow(),
                )
        except Exception as exc:  # surfaced honestly to the UI
            with _lock:
                _state["job"].update(
                    status="error",
                    error=f"{type(exc).__name__}: {exc}",
                    message="failed",
                    finished=_utcnow(),
                )
                traceback.print_exc()

    threading.Thread(target=worker, daemon=True).start()


@app.post("/api/analysis/cancel")
def cancel_analysis() -> dict[str, Any]:
    """Request cooperative cancellation of the running analysis."""
    job = _state["job"]
    if job["status"] != "running":
        raise HTTPException(status_code=409, detail="no analysis is running")
    with _lock:
        _state["cancel_requested"] = True
        _state["job"]["message"] = "cancelling…"
    return {"status": "cancelling"}


@app.get("/api/analysis")
def analysis_status() -> dict[str, Any]:
    job = dict(_state["job"])
    analysis = _state["analysis"]
    job["summary"] = _analysis_summary(analysis) if analysis else None
    return job


@app.post("/api/benchmark", status_code=202)
def start_benchmark(req: BenchmarkRequest) -> dict[str, Any]:
    """Run a real timed benchmark on the loaded genome (background job)."""
    _require_genome()
    job = _state["bench_job"]
    if job["status"] == "running":
        raise HTTPException(status_code=409, detail="a benchmark is already running")

    try:
        guide = validate_guide(req.guide)
    except AlignError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    if req.backend not in ("cpu", "gpu", "dask", "auto"):
        raise HTTPException(status_code=422, detail="invalid backend")
    pams = tuple(p.strip().upper() for p in (req.pam_patterns or DEFAULT_PAM_PATTERNS) if p.strip())
    if not pams:
        raise HTTPException(status_code=422, detail="at least one PAM pattern required")
    strands = tuple(s for s in (req.strands or DEFAULT_STRANDS) if s in ("+", "-"))
    if not strands:
        raise HTTPException(status_code=422, detail="select at least one strand")

    with _lock:
        _state["bench_job"] = {
            "status": "running", "progress_done": 0, "progress_total": 0,
            "message": "initialising", "error": None,
            "started": _utcnow(), "finished": None,
        }

    def progress(done: int, total: int) -> None:
        with _lock:
            _state["bench_job"]["progress_done"] = done
            _state["bench_job"]["progress_total"] = max(total, 1)
            _state["bench_job"]["message"] = f"benchmarking {done}/{max(total, 1)} chunks"

    def worker() -> None:
        try:
            bench, analysis = run_benchmark(
                _state["fasta_path"], guide,
                backend=req.backend,
                chunk_size=req.chunk_size,
                overlap=req.overlap,
                pam_patterns=pams,
                strands=strands,
                max_mismatches=req.max_mismatches,
                require_pam=req.require_pam,
                progress=progress,
            )
            entry = bench.to_dict()
            entry["guide"] = guide
            entry["pam_patterns"] = list(pams)
            entry["strands"] = list(strands)
            entry["max_mismatches"] = req.max_mismatches
            entry["require_pam"] = req.require_pam
            entry["fasta_name"] = _state["fasta_name"]
            entry["recorded_at"] = _utcnow()
            import hashlib
            sig = hashlib.sha1()
            for key in sorted(
                (c.chromosome, c.start, c.end, c.strand)
                for c in analysis.candidates
            ):
                sig.update(repr(key).encode())
            entry["candidate_signature"] = sig.hexdigest()[:16]
            with _lock:
                _state["benchmarks"].append(entry)
                del _state["benchmarks"][:-25]
                _state["bench_job"].update(
                    status="done", message="complete", finished=_utcnow(),
                )
        except Exception as exc:
            with _lock:
                _state["bench_job"].update(
                    status="error",
                    error=f"{type(exc).__name__}: {exc}",
                    message="failed", finished=_utcnow(),
                )
                traceback.print_exc()

    threading.Thread(target=worker, daemon=True).start()
    return {"status": "running"}


@app.get("/api/benchmark/status")
def benchmark_status() -> dict[str, Any]:
    job = dict(_state["bench_job"])
    job["summary"] = _state["benchmarks"][-1] if _state["benchmarks"] else None
    return job


@app.get("/api/benchmarks")
def benchmarks() -> dict[str, Any]:
    return {"items": list(reversed(_state["benchmarks"]))}


@app.delete("/api/benchmarks")
def clear_benchmarks() -> dict[str, Any]:
    with _lock:
        _state["benchmarks"] = []
    return {"cleared": True}


class ResultFilter(BaseModel):
    """Optional candidate filters shared by live and saved results."""

    q: str | None = None
    strand: str | None = None            # "+" | "-" | None (both)
    match_type: str | None = None        # exact | near | ambiguous
    min_mismatches: int | None = None
    max_mismatches: int | None = None
    min_score: float | None = None
    max_score: float | None = None
    pam_compatible: bool | None = None


def _scored_matches(sc: ScoredCandidate, f: ResultFilter) -> bool:
    """Apply candidate filters to a scored candidate (pre-serialisation)."""
    c = sc.candidate
    q = (f.q or "").strip().lower()
    if q:
        hay = " ".join((
            c.chromosome, c.guide, c.matched_sequence,
            c.genomic_sequence, c.pam,
        )).lower()
        if q not in hay:
            return False
    if f.strand in ("+", "-") and c.strand != f.strand:
        return False
    mt = f.match_type
    if mt == "ambiguous":
        if not _effective_ambiguous_positions(c):
            return False
    elif mt in ("exact", "near") and c.match_type != mt:
        return False
    if f.min_mismatches is not None and c.mismatches < f.min_mismatches:
        return False
    if f.max_mismatches is not None and c.mismatches > f.max_mismatches:
        return False
    if f.min_score is not None and sc.score < f.min_score:
        return False
    if f.max_score is not None and sc.score > f.max_score:
        return False
    if f.pam_compatible is not None and c.pam_compatible != f.pam_compatible:
        return False
    return True


def _paged_results(scored: list[ScoredCandidate], limit: int, offset: int,
                   filt: ResultFilter) -> dict[str, Any]:
    """Filter, rank, and page scored candidates for the API."""
    limit = max(1, min(limit, 5000))
    offset = max(0, offset)
    ranked = [(i + 1, sc) for i, sc in enumerate(scored)]
    filtered = [(r, sc) for r, sc in ranked if _scored_matches(sc, filt)]
    items = []
    for rank, sc in filtered[offset : offset + limit]:
        d = sc.to_dict()
        d["rank"] = rank
        items.append(d)
    return {
        "total": len(filtered),
        "unfiltered_total": len(scored),
        "offset": offset,
        "items": items,
    }


@app.get("/api/results")
def results(
    limit: int = 500, offset: int = 0,
    q: str | None = None, strand: str | None = None,
    match_type: str | None = None,
    min_mismatches: int | None = None, max_mismatches: int | None = None,
    min_score: float | None = None, max_score: float | None = None,
    pam_compatible: bool | None = None,
) -> dict[str, Any]:
    analysis = _require_analysis()
    filt = ResultFilter(
        q=q, strand=strand, match_type=match_type,
        min_mismatches=min_mismatches, max_mismatches=max_mismatches,
        min_score=min_score, max_score=max_score,
        pam_compatible=pam_compatible,
    )
    return _paged_results(analysis.scored, limit, offset, filt)


def _alignment_payload(analysis: AnalysisResult, rank: int) -> dict[str, Any]:
    """Full alignment view for candidate ``rank`` (1-based) of ``analysis``."""
    if not (1 <= rank <= len(analysis.scored)):
        raise HTTPException(status_code=404, detail="candidate not found")
    scored = analysis.scored[rank - 1]
    cand = scored.candidate
    view = candidate_view(cand, records=analysis.records)
    segments = alignment_segments(view)

    # Plus-strand context window around protospacer + PAM footprint.
    rec = next(
        (r for r in analysis.records if r.record_id == cand.chromosome), None
    )
    plus_context = ""
    plus_offset = 0
    pam_len = len(cand.pam)
    if rec is not None:
        flank = 20
        win_start = max(0, cand.pam_start - flank)
        win_end = min(len(rec.sequence), cand.pam_end + flank)
        plus_context = rec.sequence[win_start:win_end]
        plus_offset = win_start

    return {
        "rank": rank,
        "score": scored.score,
        "score_breakdown": score_breakdown(cand),
        "chromosome": cand.chromosome,
        "start": cand.start,
        "end": cand.end,
        "strand": cand.strand,
        "mismatches": cand.mismatches,
        "mismatch_positions": list(cand.mismatch_positions),
        "ambiguous_positions": list(view.ambiguous_positions),
        "pam": cand.pam,
        "pam_compatible": cand.pam_compatible,
        "pam_start": cand.pam_start,
        "pam_end": cand.pam_end,
        "guide": view.guide,
        "matched_sequence": view.matched_sequence,
        "genomic_sequence": view.genomic_sequence,
        "pam_sequence": view.pam_sequence,
        "pam_plus_sequence": view.pam_plus_sequence,
        "match_type": view.match_type,
        "segments": segments,
        "plus_context": plus_context,
        "plus_offset": plus_offset,
    }


@app.get("/api/candidates/{rank}/alignment")
def candidate_alignment(rank: int) -> dict[str, Any]:
    analysis = _require_analysis()
    return _alignment_payload(analysis, rank)


# ---------------------------------------------------------------------------
# analysis target sequence — windowed access for the results sequence map
# ---------------------------------------------------------------------------

@app.get("/api/analysis/target")
def analysis_target(
    record: str | None = None,
    start: int = 0,
    end: int = MAX_SEQUENCE_WINDOW,
    analysis_id: str | None = None,
) -> dict[str, Any]:
    """Return record metadata and a bounded sequence window for the
    current (or a saved) analysis target.

    Works for genome-backed, record-scoped, and inline pasted scans —
    the analysis payload carries its own records, so this does not
    depend on a FASTA file still being loaded.
    """
    if analysis_id:
        _, analysis = _load_saved_analysis(analysis_id)
    else:
        analysis = _require_analysis()
    records = analysis.records
    items = [{"id": r.record_id, "length": r.length} for r in records]
    if not records:
        return {"available": False, "records": [], "sequence": None}
    if record is None:
        if len(records) == 1:
            record = records[0].record_id
        else:
            return {
                "available": True, "records": items, "sequence": None,
            }
    rec = next((r for r in records if r.record_id == record), None)
    if rec is None:
        raise HTTPException(status_code=404, detail=f"record {record!r} not found")
    start = max(0, min(int(start), len(rec.sequence)))
    end = max(start, min(int(end), len(rec.sequence), start + MAX_SEQUENCE_WINDOW))
    return {
        "available": True,
        "records": items,
        "record": rec.record_id,
        "description": rec.description,
        "length": rec.length,
        "start": start,
        "end": end,
        "sequence": rec.sequence[start:end],
    }


# ---------------------------------------------------------------------------
# saved analyses — persisted results that can be reopened and re-exported
# ---------------------------------------------------------------------------

def _candidate_from_dict(d: dict[str, Any]) -> Candidate:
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


def _restore_analysis(payload: dict[str, Any]) -> AnalysisResult:
    """Rebuild an AnalysisResult from a persisted analysis payload.

    Record sequences are re-parsed from the original FASTA when it still
    exists; when it does not, candidates still carry their stored
    matched/genomic sequences so tables and alignments remain correct —
    only plus-strand context windows are unavailable.
    """
    inline = (payload.get("extra") or {}).get("inline_sequence")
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
        ScoredCandidate(_candidate_from_dict(d), float(d.get("score", 0.0)))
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
        extra=payload.get("extra") or {},
    )


def _load_saved_analysis(analysis_id: str) -> tuple[dict[str, Any], AnalysisResult]:
    payload = store.load_analysis(analysis_id)
    if payload is None:
        raise HTTPException(status_code=404, detail="analysis not found")
    return payload, _restore_analysis(payload)


# ---------------------------------------------------------------------------
# analysis comparison — side-by-side metrics for two saved analyses.
# NOTE: must be registered BEFORE /api/analyses/{analysis_id} or the
# literal path segment "compare" would be captured as an analysis id.
# ---------------------------------------------------------------------------

@app.get("/api/analyses/compare")
def compare_analyses(a: str, b: str) -> dict[str, Any]:
    """Compare two saved analyses (summaries + numeric deltas)."""
    pa, aa = _load_saved_analysis(a)
    pb, ab = _load_saved_analysis(b)
    sa, sb = _analysis_summary(aa), _analysis_summary(ab)

    def _dig(d: dict[str, Any], *path: str) -> float | None:
        cur: Any = d
        for key in path:
            if not isinstance(cur, dict):
                return None
            cur = cur.get(key)
        return float(cur) if isinstance(cur, (int, float)) else None

    pairs = {
        "candidate_count": (("candidate_count",), ("candidate_count",)),
        "bases_processed": (
            ("scan_stats", "bases_processed"),
            ("scan_stats", "bases_processed"),
        ),
        "elapsed_seconds": (("elapsed_seconds",), ("elapsed_seconds",)),
        "total_seconds": (("total_seconds",), ("total_seconds",)),
        "mean_score": (
            ("score_summary", "mean_score"),
            ("score_summary", "mean_score"),
        ),
    }
    metrics = {}
    for key, (pa_, pb_) in pairs.items():
        va, vb = _dig(sa, *pa_), _dig(sb, *pb_)
        metrics[key] = {
            "a": va, "b": vb,
            "delta": (vb - va) if va is not None and vb is not None else None,
        }

    def _strand_counts(analysis: AnalysisResult) -> dict[str, int]:
        out = {"+": 0, "-": 0}
        for c in analysis.candidates:
            if c.strand in out:
                out[c.strand] += 1
        return out

    def _mm_hist(analysis: AnalysisResult) -> dict[str, int]:
        out: dict[str, int] = {}
        for c in analysis.candidates:
            k = str(min(c.mismatches, 6))
            out[k] = out.get(k, 0) + 1
        return out

    return {
        "a": {"id": pa.get("id"), "finished": pa.get("finished"),
              "summary": sa},
        "b": {"id": pb.get("id"), "finished": pb.get("finished"),
              "summary": sb},
        "metrics": metrics,
        "strand": {"a": _strand_counts(aa), "b": _strand_counts(ab)},
        "mismatch_histogram": {"a": _mm_hist(aa), "b": _mm_hist(ab)},
        "same_guide": sa.get("guide") == sb.get("guide"),
        "same_target": (
            sa.get("fasta_name") == sb.get("fasta_name")
        ),
    }


@app.get("/api/analyses")
def list_saved_analyses() -> dict[str, Any]:
    return {"items": store.list_analyses()}


@app.get("/api/analyses/{analysis_id}")
def get_saved_analysis(analysis_id: str) -> dict[str, Any]:
    payload, analysis = _load_saved_analysis(analysis_id)
    fasta_path = payload.get("fasta_path") or ""
    return {
        "id": payload.get("id"),
        "finished": payload.get("finished"),
        "summary": _analysis_summary(analysis),
        "genome_available": bool(fasta_path) and Path(fasta_path).is_file(),
        "fasta_path": fasta_path,
    }


@app.get("/api/analyses/{analysis_id}/results")
def saved_analysis_results(
    analysis_id: str, limit: int = 500, offset: int = 0,
    q: str | None = None, strand: str | None = None,
    match_type: str | None = None,
    min_mismatches: int | None = None, max_mismatches: int | None = None,
    min_score: float | None = None, max_score: float | None = None,
    pam_compatible: bool | None = None,
) -> dict[str, Any]:
    _, analysis = _load_saved_analysis(analysis_id)
    filt = ResultFilter(
        q=q, strand=strand, match_type=match_type,
        min_mismatches=min_mismatches, max_mismatches=max_mismatches,
        min_score=min_score, max_score=max_score,
        pam_compatible=pam_compatible,
    )
    return _paged_results(analysis.scored, limit, offset, filt)


@app.get("/api/analyses/{analysis_id}/alignment")
def saved_candidate_alignment(analysis_id: str, rank: int) -> dict[str, Any]:
    _, analysis = _load_saved_analysis(analysis_id)
    return _alignment_payload(analysis, rank)


@app.delete("/api/analyses/{analysis_id}")
def delete_saved_analysis(analysis_id: str) -> dict[str, Any]:
    if not store.delete_analysis(analysis_id):
        raise HTTPException(status_code=404, detail="analysis not found")
    return {"deleted": True}


_REPORT_WRITERS = {
    "csv": (write_csv, "text/csv"),
    "json": (write_json, "application/json"),
    "html": (write_html, "text/html"),
    "pdf": (write_pdf, "application/pdf"),
}


@app.get("/api/reports/{fmt}")
def download_report(
    fmt: str, inline: bool = False, analysis_id: str | None = None
) -> FileResponse:
    if analysis_id:
        _, analysis = _load_saved_analysis(analysis_id)
    else:
        analysis = _require_analysis()
    if fmt not in _REPORT_WRITERS:
        raise HTTPException(status_code=404, detail="unknown report format")
    writer, media_type = _REPORT_WRITERS[fmt]
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    path = writer(analysis, REPORT_DIR / f"geneware_{stamp}.{fmt}")
    return FileResponse(
        path,
        media_type=media_type,
        filename=path.name,
        content_disposition_type="inline" if inline else "attachment",
    )


# ---------------------------------------------------------------------------
# settings — persisted user preferences
# ---------------------------------------------------------------------------

class SettingsRequest(BaseModel):
    default_backend: str | None = None
    pam_patterns: str | None = None
    strands: list[str] | None = None
    max_mismatches: int | None = None
    require_pam: bool | None = None
    chunk_size: int | None = None
    overlap: int | None = None


@app.get("/api/settings")
def get_settings() -> dict[str, Any]:
    return {"settings": store.load_settings()}


@app.put("/api/settings")
def put_settings(req: SettingsRequest) -> dict[str, Any]:
    payload = {k: v for k, v in req.model_dump().items() if v is not None}
    return {"settings": store.save_settings(payload)}


# ---------------------------------------------------------------------------
# DNA sequence analysis — pasted sequence composition, translation, ORFs
# ---------------------------------------------------------------------------

class SequenceRequest(BaseModel):
    sequence: str = Field(min_length=1)
    name: str | None = None


@app.post("/api/sequence/analyze", status_code=201)
def analyze_dna_sequence(req: SequenceRequest) -> dict[str, Any]:
    """Analyse a pasted DNA sequence and persist the result."""
    try:
        seq, _notes = normalize_sequence(req.sequence, "input sequence")
    except FastaParseError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    if len(seq) > MAX_INLINE_SEQUENCE:
        raise HTTPException(
            status_code=422,
            detail=f"sequence too long ({len(seq):,} bp); "
                   f"maximum is {MAX_INLINE_SEQUENCE:,} bp.",
        )
    try:
        result = sequence_analysis.analyze_sequence(seq, name=req.name)
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    payload = {
        "kind": "sequence_analysis",
        "created": _utcnow(),
        "input_name": req.name,
        "sequence_length": len(seq),
        # Keep the full sequence so reopened records can re-render the
        # viewer and feed the 3D helix without re-pasting.
        "sequence": seq if len(seq) <= MAX_INLINE_SEQUENCE else None,
        "analysis": result,
    }
    try:
        record_id = store.save_sequence_record(payload)
    except OSError as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc
    store.append_history({
        "id": record_id, "kind": "sequence", "created": payload["created"],
        "summary": {
            "name": result["name"], "length": result["length"],
            "gc_percent": result["gc_percent"],
            "orf_count": result["orf_count"],
        },
    })
    return {"id": record_id, "analysis": result}


@app.get("/api/sequence/analyses")
def list_sequence_analyses() -> dict[str, Any]:
    return {"items": store.list_sequence_records()}


@app.get("/api/sequence/analyses/{record_id}")
def get_sequence_analysis(record_id: str) -> dict[str, Any]:
    payload = store.load_sequence_record(record_id)
    if payload is None:
        raise HTTPException(status_code=404, detail="analysis not found")
    return payload


@app.delete("/api/sequence/analyses/{record_id}")
def delete_sequence_analysis(record_id: str) -> dict[str, Any]:
    if not store.delete_sequence_record(record_id):
        raise HTTPException(status_code=404, detail="analysis not found")
    return {"deleted": True}


# ---------------------------------------------------------------------------
# workspace helpers — live sequence preview + computational guide suggestions
# ---------------------------------------------------------------------------

class SequencePreviewRequest(BaseModel):
    sequence: str = Field(min_length=1)


@app.post("/api/sequence/preview")
def sequence_preview(req: SequencePreviewRequest) -> dict[str, Any]:
    """Validate pasted sequence text and return composition statistics."""
    try:
        seq, notes = normalize_sequence(req.sequence, "input sequence")
    except FastaParseError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    if len(seq) > MAX_INLINE_SEQUENCE:
        raise HTTPException(
            status_code=422,
            detail=f"sequence too long ({len(seq):,} bp); "
                   f"maximum is {MAX_INLINE_SEQUENCE:,} bp.",
        )
    counts: dict[str, int] = {}
    for base in seq:
        counts[base] = counts.get(base, 0) + 1
    total = len(seq)
    gc = counts.get("G", 0) + counts.get("C", 0)
    ambiguous = total - sum(counts.get(b, 0) for b in "ACGT")
    ambiguous_codes = {
        b: n for b, n in sorted(counts.items()) if b not in "ACGT"
    }
    preview_len = 400
    return {
        "valid": True,
        "length": total,
        "gc_percent": round(100.0 * gc / total, 2) if total else 0.0,
        "base_counts": {b: counts.get(b, 0) for b in "ACGTRYSWKMBDHVN"},
        "acgt_counts": {b: counts.get(b, 0) for b in "ACGT"},
        "ambiguous_count": ambiguous,
        "ambiguous_codes": ambiguous_codes,
        "notes": notes,
        "preview": seq[:preview_len],
        "preview_truncated": total > preview_len,
    }


class GuideSuggestRequest(BaseModel):
    sequence: str | None = None
    record: str | None = None
    pam_pattern: str = "NGG"
    guide_len: int = Field(default=20, ge=10, le=30)
    limit: int = Field(default=12, ge=1, le=50)


@app.post("/api/guides/suggest")
def suggest_guides(req: GuideSuggestRequest) -> dict[str, Any]:
    """Propose computational guide candidates from a sequence or record.

    Results are heuristic suggestions only — they are NOT validated
    biological guide recommendations.
    """
    pam = "".join(req.pam_pattern.split()).upper() or "NGG"
    if req.record:
        _require_genome()
        rec = next(
            (r for r in _state["records"] if r.record_id == req.record), None
        )
        if rec is None:
            raise HTTPException(
                status_code=404, detail=f"record {req.record!r} not found"
            )
        seq = rec.sequence
        source = {"kind": "record", "id": rec.record_id,
                  "filename": _state["fasta_name"]}
    elif req.sequence:
        try:
            seq, _notes = normalize_sequence(req.sequence, "input sequence")
        except FastaParseError as exc:
            raise HTTPException(status_code=422, detail=str(exc)) from exc
        if len(seq) > MAX_INLINE_SEQUENCE:
            raise HTTPException(
                status_code=422,
                detail=f"sequence too long ({len(seq):,} bp); "
                       f"maximum is {MAX_INLINE_SEQUENCE:,} bp.",
            )
        source = {"kind": "sequence", "id": None, "filename": None}
    else:
        raise HTTPException(
            status_code=422, detail="provide either 'sequence' or 'record'"
        )
    candidates = propose_guides(
        seq, pam_pattern=pam, guide_len=req.guide_len, limit=req.limit
    )
    return {
        "source": source,
        "pam_pattern": pam,
        "guide_len": req.guide_len,
        "sequence_length": len(seq),
        # propose_guides scans at most its internal cap; be honest about it.
        "scanned_length": min(len(seq), 2_000_000),
        "truncated": len(seq) > 2_000_000,
        "count": len(candidates),
        "candidates": [c.to_dict() for c in candidates],
        "disclaimer": (
            "Computationally derived suggestions ranked by a simple "
            "GC/ambiguity heuristic. They are NOT experimentally "
            "validated guide RNAs."
        ),
    }


@app.get("/api/reference/example")
def reference_example() -> dict[str, Any]:
    """Bundled example FASTA as explicit reference data (not a user genome)."""
    try:
        records = list(iter_fasta(EXAMPLE_FASTA))
    except FastaParseError as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc
    return {
        "kind": "reference",
        "filename": EXAMPLE_FASTA.name,
        "note": ("Bundled reference sequence shipped with GeneWeaver — "
                 "illustrative data, not a personal genome."),
        "records": [
            {"id": r.record_id, "description": r.description,
             "length": r.length, "sequence": r.sequence}
            for r in records
        ],
    }


# ---------------------------------------------------------------------------
# built-in reference library — real public DNA sequences + guide candidates
# ---------------------------------------------------------------------------

@app.get("/api/references")
def list_references() -> dict[str, Any]:
    return {"items": gw_references.list_references()}


@app.get("/api/references/{ref_id}")
def get_reference(ref_id: str) -> dict[str, Any]:
    ref = gw_references.get_reference(ref_id)
    if ref is None:
        raise HTTPException(status_code=404, detail="reference not found")
    try:
        return gw_references.reference_payload(ref)
    except FastaParseError as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc


# ---------------------------------------------------------------------------
# dashboard — aggregate metrics computed from saved analyses only
# ---------------------------------------------------------------------------

_DASHBOARD_MAX_ANALYSES = 200


def _payload_target_name(payload: dict[str, Any]) -> str:
    extra = payload.get("extra") or {}
    if extra.get("display_name"):
        return extra["display_name"]
    ref = extra.get("reference") or {}
    if ref.get("name"):
        return f"{ref['name']} ({ref.get('accession', '')})".strip()
    return payload.get("fasta_filename") or "unknown"


@app.get("/api/dashboard")
def dashboard() -> dict[str, Any]:
    """Real aggregate statistics over every saved CRISPR analysis."""
    summaries = store.list_analyses()
    payloads: list[dict[str, Any]] = []
    for entry in summaries[:_DASHBOARD_MAX_ANALYSES]:
        payload = store.load_analysis(entry["id"])
        if payload is not None:
            payloads.append(payload)

    totals = {
        "analyses": len(payloads),
        "bases": 0,
        "candidates": 0,
        "exact": 0,
        "near": 0,
        "ambiguous": 0,
    }
    strand = {"+": 0, "-": 0}
    mismatches: dict[str, int] = {}
    pam = {"compatible": 0, "incompatible": 0}
    timeline: list[dict[str, Any]] = []
    targets: dict[str, dict[str, Any]] = {}
    recent: list[dict[str, Any]] = []

    for payload in payloads:
        scan = payload.get("scan_stats") or {}
        n_cand = int(payload.get("candidate_count") or 0)
        bases = int(scan.get("bases_processed") or 0)
        totals["bases"] += bases
        totals["candidates"] += n_cand

        for cand in payload.get("candidates") or []:
            mt = cand.get("match_type")
            if mt == "exact":
                totals["exact"] += 1
            else:
                totals["near"] += 1
            if cand.get("ambiguous_positions"):
                totals["ambiguous"] += 1
            s = cand.get("strand")
            if s in strand:
                strand[s] += 1
            mm = str(min(int(cand.get("mismatches") or 0), 6))
            mismatches[mm] = mismatches.get(mm, 0) + 1
            if cand.get("pam_compatible"):
                pam["compatible"] += 1
            else:
                pam["incompatible"] += 1

        seq_stats = payload.get("sequence_stats") or {}
        timeline.append({
            "finished": payload.get("finished"),
            "candidates": n_cand,
            "bases": bases,
        })
        name = _payload_target_name(payload)
        t = targets.setdefault(name, {
            "name": name,
            "analyses": 0, "bases": 0,
            "length": seq_stats.get("total_bases"),
            "gc_percent": seq_stats.get("gc_percent"),
            "reference": (payload.get("extra") or {}).get("reference"),
        })
        t["analyses"] += 1
        t["bases"] += bases
        if t["length"] is None:
            t["length"] = seq_stats.get("total_bases")
            t["gc_percent"] = seq_stats.get("gc_percent")
        recent.append({
            "id": payload.get("id"),
            "finished": payload.get("finished"),
            "guide": payload.get("guide"),
            "target": name,
            "candidate_count": n_cand,
            "elapsed_seconds": payload.get("elapsed_seconds"),
            "backend": payload.get("backend"),
            "reference": (payload.get("extra") or {}).get("reference"),
        })

    timeline.sort(key=lambda t: t.get("finished") or "")
    recent.sort(key=lambda r: r.get("finished") or "", reverse=True)
    return {
        "totals": totals,
        "strand": strand,
        "mismatches": mismatches,
        "pam": pam,
        "timeline": timeline[-60:],
        "targets": sorted(targets.values(), key=lambda t: -t["analyses"]),
        "recent": recent[:8],
        "capped": len(summaries) > _DASHBOARD_MAX_ANALYSES,
    }


# ---------------------------------------------------------------------------
# SPA serving — the React build lives in ``geneware/static`` (produced by
# ``npm run build`` inside ``web/``). Unknown non-API GET paths fall back
# to index.html so client-side routing works; real files are served
# directly. Registered last so every /api/* route wins first.
# ---------------------------------------------------------------------------

def _spa_lookup(full_path: str) -> tuple[Path, dict[str, str]] | None:
    """Resolve a SPA path to ``(file, extra_headers)`` or ``None``.

    ``None`` means no frontend build is present; ``api/`` paths always
    404 here because every real API route was registered earlier.
    """
    if full_path.startswith("api/"):
        raise HTTPException(status_code=404, detail="not found")
    root = STATIC_DIR.resolve()
    target = (root / full_path).resolve()
    if target != root and root in target.parents and target.is_file():
        headers = (
            {"Cache-Control": "public, max-age=31536000, immutable"}
            if full_path.startswith("assets/")
            else {}
        )
        return target, headers
    index = root / "index.html"
    if index.is_file():
        return index, {"Cache-Control": "no-cache"}
    return None


@app.get("/{full_path:path}", include_in_schema=False)
def spa(full_path: str):
    resolved = _spa_lookup(full_path)
    if resolved is None:
        return HTMLResponse(_missing_frontend_html, status_code=503)
    path, headers = resolved
    return FileResponse(path, headers=headers or None)


@app.head("/{full_path:path}", include_in_schema=False)
def spa_head(full_path: str) -> Response:
    """HEAD mirror of the SPA route: same status and headers, no body."""
    resolved = _spa_lookup(full_path)
    if resolved is None:
        return Response(status_code=503)
    path, headers = resolved
    headers = dict(headers)
    headers["Content-Length"] = str(path.stat().st_size)
    media_type = mimetypes.guess_type(path.name)[0] or "application/octet-stream"
    return Response(status_code=200, media_type=media_type, headers=headers)

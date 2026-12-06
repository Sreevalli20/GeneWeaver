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

import threading
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from fastapi import FastAPI, HTTPException, UploadFile
from fastapi.responses import FileResponse, HTMLResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from . import __version__
from .aligner import (
    DEFAULT_PAM_PATTERNS,
    DEFAULT_STRANDS,
    AlignError,
    validate_guide,
)
from .alignment_view import alignment_segments, candidate_view
from .fasta import FastaParseError, FastaRecord, compute_stats, iter_fasta
from .pipeline import AnalysisError, run_analysis, run_benchmark
from .reports import write_csv, write_html, write_json, write_pdf
from .scoring import score_breakdown

STATIC_DIR = Path(__file__).resolve().parent / "static"
EXAMPLE_FASTA = Path(__file__).resolve().parent.parent / "data" / "example.fasta"
UPLOAD_DIR = Path(__import__("tempfile").gettempdir()) / "geneware_uploads"
REPORT_DIR = Path(__import__("tempfile").gettempdir()) / "geneware_reports"
ALLOWED_SUFFIXES = {".fasta", ".fa", ".fna"}
MAX_UPLOAD_BYTES = 512 * 1024 * 1024  # 512 MiB

app = FastAPI(title="GeneWeaver", version=__version__)


@app.middleware("http")
async def frontend_revalidation_headers(request, call_next):
    """Keep the SPA fresh across restarts and redesigns.

    StaticFiles still provides ETag/Last-Modified validators, but an
    explicit revalidation policy prevents browsers from serving a stale
    index or asset bundle after the application files change.
    """
    response = await call_next(request)
    if request.url.path in {"/", "/index.html", "/styles.css", "/app.js"}:
        response.headers["Cache-Control"] = "no-cache, must-revalidate"
    return response


def _frontend_version() -> str:
    """Content hash used to bust cached SPA assets after frontend edits."""
    import hashlib

    digest = hashlib.sha256()
    for name in ("index.html", "styles.css", "app.js"):
        digest.update((STATIC_DIR / name).read_bytes())
    return digest.hexdigest()[:16]


def _index_html() -> str:
    html = (STATIC_DIR / "index.html").read_text(encoding="utf-8")
    version = _frontend_version()
    return html.replace(
        'href="styles.css"', f'href="styles.css?v={version}"'
    ).replace(
        'src="app.js"', f'src="app.js?v={version}"'
    )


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
_lock = threading.Lock()


class _AnalysisCancelled(Exception):
    """Raised inside the progress callback to stop a scan cooperatively."""


def _fresh_job() -> dict[str, Any]:
    return {
        "status": "idle", "progress_done": 0, "progress_total": 0,
        "message": "", "error": None, "started": None, "finished": None,
    }


MAX_SEQUENCE_WINDOW = 10_000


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
        "fasta_name": Path(analysis.fasta_path).name,
        "elapsed_seconds": analysis.elapsed_seconds,
        "total_seconds": analysis.extra.get("total_seconds"),
        "candidate_count": len(analysis.scored),
        "matches_found": analysis.stats.candidates_found,
        "score_summary": analysis.score_summary,
        "scan_stats": analysis.stats.to_dict(),
        "sequence_stats": analysis.sequence_stats,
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
        "frontend_version": _frontend_version(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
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
    UPLOAD_DIR.mkdir(parents=True, exist_ok=True)
    dest = UPLOAD_DIR / Path(file.filename or "genome.fasta").name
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
                _state["fasta_path"], guide,
                backend=req.backend,
                pam_patterns=pams,
                strands=strands,
                max_mismatches=req.max_mismatches,
                require_pam=req.require_pam,
                records=_state["records"],
                progress=progress,
            )
            with _lock:
                _state["analysis"] = result
                _state["job"].update(
                    status="done", message="complete",
                    finished=_utcnow(),
                )
                _state["history"].append({
                    "finished": _utcnow(),
                    "summary": _analysis_summary(result),
                })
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
    return {"status": "running"}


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


@app.get("/api/results")
def results(limit: int = 500, offset: int = 0) -> dict[str, Any]:
    analysis = _require_analysis()
    scored = analysis.scored
    limit = max(1, min(limit, 5000))
    offset = max(0, offset)
    items = []
    for i, s in enumerate(scored[offset : offset + limit], start=offset):
        d = s.to_dict()
        d["rank"] = i + 1
        items.append(d)
    return {"total": len(scored), "offset": offset, "items": items}


@app.get("/api/candidates/{rank}/alignment")
def candidate_alignment(rank: int) -> dict[str, Any]:
    analysis = _require_analysis()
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


_REPORT_WRITERS = {
    "csv": (write_csv, "text/csv"),
    "json": (write_json, "application/json"),
    "html": (write_html, "text/html"),
    "pdf": (write_pdf, "application/pdf"),
}


@app.get("/api/reports/{fmt}")
def download_report(fmt: str, inline: bool = False) -> FileResponse:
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


# SPA entry point — explicit routes take precedence over the static mount.
@app.get("/", include_in_schema=False)
@app.get("/index.html", include_in_schema=False)
def serve_index() -> HTMLResponse:
    return HTMLResponse(
        _index_html(), headers={"Cache-Control": "no-cache, must-revalidate"}
    )


# Static SPA — mounted last so /api/* routes always win.
app.mount("/", StaticFiles(directory=STATIC_DIR, html=True), name="static")

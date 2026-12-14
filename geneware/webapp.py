"""GeneWeaver — CRISPR DNA analysis platform (Streamlit).

Customer-facing Streamlit application. It uses the real GeneWeaver engine
(``fasta`` -> ``pipeline`` -> ``aligner`` -> ``scoring`` -> ``reports``) and
persists completed analyses through ``geneware.store`` / ``analysis_store``.

Run with::

    streamlit run geneware/webapp.py
    python -m geneware
"""

from __future__ import annotations

import html
import importlib.util
import json
import sys
import tempfile
import traceback
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

# Streamlit Community Cloud runs this file as a script (``streamlit run
# geneware/webapp.py``), which puts ``geneware/`` — the script's own
# directory — on ``sys.path`` instead of the repository root. Only add
# the repo root when the ``geneware`` package is not already importable,
# so ``python -m`` / pytest behaviour is unchanged.
if importlib.util.find_spec("geneware") is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd
import streamlit as st

from geneware import __version__, store
from geneware.aligner import AlignError, revcomp, validate_guide
from geneware.alignment_view import alignment_segments, candidate_view
from geneware.analysis_store import load_saved, restore_analysis, save_result
from geneware.fasta import (
    FastaParseError,
    FastaRecord,
    compute_stats,
    normalize_sequence,
    parse_fasta,
)
from geneware.guide_design import propose_guides
from geneware.pipeline import AnalysisError, run_analysis
from geneware.reports import write_csv, write_json, write_pdf
from geneware.scoring import score_breakdown, score_formula_text

try:  # Plotly is optional for the 3D schematic; native charts are the fallback.
    import plotly.graph_objects as go
    PLOTLY_AVAILABLE = True
except Exception:  # pragma: no cover - depends on environment
    go = None
    PLOTLY_AVAILABLE = False

PAGES = ["Overview", "DNA Workspace", "Analysis Results", "Reports", "History"]
MAX_INLINE_SEQUENCE = 250_000
PASTED_PATH = "pasted_sequence"
REPORT_DIR = Path(tempfile.gettempdir()) / "geneware_reports"
DEFAULT_PAM = "NGG"

_BASE_COLORS = {
    "A": "#22c55e", "C": "#38bdf8", "G": "#fbbf24", "T": "#f87171",
    "U": "#f87171", "N": "#94a3b8",
}

_CSS = """
<style>
:root { --gw-navy:#071426; --gw-navy2:#0d1b33; --gw-teal:#14b8a6; --gw-violet:#8b5cf6; --gw-ink:#eaf2ff; --gw-muted:#9fb0c8; }
html, body, [class*="css"] { color: var(--gw-ink); }
section[data-testid="stSidebar"] { background: linear-gradient(180deg,#0b1830 0%,#081224 100%); border-right:1px solid #1e3a5f; }
section[data-testid="stSidebar"] * { color: var(--gw-ink) !important; }
section[data-testid="stSidebar"] [data-testid="stRadio"] label { color:#dbeafe !important; }
header[data-testid="stHeader"] { background: transparent; }
.stApp { background: radial-gradient(1200px 600px at 80% -10%, #12315f 0%, var(--gw-navy) 55%); }
.gw-hero { border:1px solid #24466f; border-radius:22px; padding:34px 38px; background:linear-gradient(120deg,#0d1b33,#12315f 55%,#1e1b4b); box-shadow:0 18px 60px rgba(2,8,20,.55); }
.gw-hero h1 { margin:0 0 8px; font-size:42px; line-height:1.05; letter-spacing:-.02em; }
.gw-hero p { margin:0; color:#bcd0ee; font-size:16px; max-width:720px; }
.gw-card { background:#0d1b33; border:1px solid #24466f; border-radius:18px; padding:22px; box-shadow:0 10px 30px rgba(2,8,20,.35); }
.gw-card h3 { margin:0 0 12px; font-size:18px; }
.gw-muted { color:var(--gw-muted); }
.gw-pill { display:inline-flex; align-items:center; gap:6px; border:1px solid #31517a; background:#0b1830; color:#cfe0f7; border-radius:999px; padding:5px 11px; font-size:12px; font-weight:700; letter-spacing:.02em; }
.gw-pill.teal { border-color:#14b8a655; color:#7ff3e8; }
.gw-pill.violet { border-color:#8b5cf655; color:#d8ccff; }
.gw-pill.red { border-color:#f8717155; color:#ffc4c4; }
.nt-wrap { font-family:"JetBrains Mono",Consolas,monospace; font-size:13px; line-height:1.9; word-break:break-all; background:#081226; border:1px solid #24466f; border-radius:12px; padding:12px 14px; color:#eaf2ff; }
.nt { display:inline-block; min-width:1.05rem; text-align:center; font-weight:700; }
.aln { font-family:"JetBrains Mono",Consolas,monospace; font-size:13px; }
.aln .row { display:flex; gap:10px; margin:4px 0; }
.aln .lbl { width:110px; color:#8ea5c7; flex:none; }
.aln .k-match { background:transparent; }
.aln .k-mismatch { background:#7f1d1d; outline:1px solid #f87171; color:#fff !important; }
.aln .k-ambiguous { background:#78350f; color:#fde68a !important; }
.aln .marker { color:#f87171; }
.gw-track { font-family:"JetBrains Mono",Consolas,monospace; font-size:12px; line-height:2; word-break:break-all; background:#081226; border:1px solid #24466f; border-radius:12px; padding:12px; }
.gw-track .hl-proto { background:#14b8a6; color:#06231f; border-radius:3px; font-weight:800; }
.gw-track .hl-pam { background:#8b5cf6; color:#fff; border-radius:3px; font-weight:800; }
.gw-track .hl-mm { background:#ef4444; color:#fff; border-radius:3px; font-weight:800; }
.stButton>button[kind="primary"] { background:linear-gradient(90deg,#0f766e,#14b8a6); border:none; color:#04110f; font-weight:800; }
.stButton>button { border-radius:10px; }
[data-testid="stMetric"] { background:#0d1b33; border:1px solid #24466f; border-radius:14px; padding:12px 14px; }
[data-testid="stDataFrame"] { border-radius:14px; overflow:hidden; }
.gw-legend span { display:inline-block; width:10px; height:10px; border-radius:3px; margin-right:5px; }
</style>
"""


def _init_state() -> None:
    s = st.session_state
    s.setdefault("page", "Overview")
    s.setdefault("target_mode", "paste")
    s.setdefault("dna_raw", "")
    s.setdefault("dna_name", "")
    s.setdefault("fasta_records", [])
    s.setdefault("fasta_name", None)
    s.setdefault("fasta_path", None)
    s.setdefault("fasta_stats", None)
    s.setdefault("fasta_loaded_key", None)
    s.setdefault("guide_input", "")
    s.setdefault("guide_pending", None)
    s.setdefault("pam", "NGG — Cas9")
    s.setdefault("pam_custom", "NGG")
    s.setdefault("max_mm", 1)
    s.setdefault("strand", "Both strands")
    s.setdefault("backend", "Automatic (recommended)")
    s.setdefault("require_pam", True)
    s.setdefault("analysis", None)
    s.setdefault("analysis_id", None)
    s.setdefault("analysis_target_name", None)
    s.setdefault("guide_suggestions", [])
    s.setdefault("res_search", "")
    s.setdefault("res_strand", "all")
    s.setdefault("res_type", "all")
    s.setdefault("res_max_mm", 4)


def _fmt_int(n: Any) -> str:
    try:
        return f"{int(n):,}"
    except (TypeError, ValueError):
        return "n/a"


def _fmt_seconds(n: Any) -> str:
    try:
        return f"{float(n):.2f} s"
    except (TypeError, ValueError):
        return "n/a"


def _gc_percent(seq: str) -> float:
    if not seq:
        return 0.0
    return round(100.0 * sum(1 for b in seq if b in "GC") / len(seq), 2)


def _base_color(base: str) -> str:
    return _BASE_COLORS.get(base.upper(), "#94a3b8")


def seq_blocks(seq: str, max_len: int | None = None,
               highlights: dict[int, str] | None = None) -> str:
    text = seq if max_len is None else seq[:max_len]
    out = []
    for i, b in enumerate(text):
        kind = (highlights or {}).get(i)
        cls = "nt" + (f" k-{kind}" if kind else "")
        out.append(
            f'<span class="{cls}" style="color:{_base_color(b)}">'
            f"{html.escape(b)}</span>"
        )
    suffix = "…" if max_len is not None and len(seq) > max_len else ""
    return f'<div class="nt-wrap"><span class="bases">{"".join(out)}</span>{suffix}</div>'


def strand_pill(strand: str) -> str:
    if strand == "+":
        return '<span class="gw-pill teal">FORWARD +</span>'
    return '<span class="gw-pill violet">REVERSE −</span>'


def alignment_panel(view) -> str:
    seg = alignment_segments(view)
    if not seg:
        return "<p class='gw-muted'>Sequence context unavailable for this candidate.</p>"

    def row(label: str, key: str) -> str:
        spans = []
        for s in seg:
            kind = s["kind"] if key == "matched" else "match"
            spans.append(
                f'<span class="nt k-{kind}" style="color:{_base_color(s[key])}">'
                f'{html.escape(s[key])}</span>'
            )
        return f'<div class="row"><span class="lbl">{label}</span><span class="bases">{"".join(spans)}</span></div>'

    marker = "".join(
        "^" if s["kind"] == "mismatch" else "~" if s["kind"] == "ambiguous" else " "
        for s in seg
    )
    pam = (
        f'<div class="row"><span class="lbl">PAM</span>'
        f'<span style="font-family:JetBrains Mono,monospace;color:#7ff3e8">'
        f'{html.escape(view.pam_sequence)}</span>'
        f'<span class="gw-muted"> candidate strand · plus footprint '
        f'{html.escape(view.pam_plus_sequence or "n/a")}</span></div>'
    )
    return (
        f'<div class="aln">{row("Guide 5′→3′", "guide")}'
        f'{row("Genome match", "matched")}'
        f'<div class="row marker"><span class="lbl"></span>'
        f'<span class="bases">{html.escape(marker)}</span></div>{pam}</div>'
    )


def _candidate_explanation(sc) -> str:
    cand = sc.candidate
    mm = cand.mismatches
    if mm == 0 and cand.match_type == "exact":
        return ("Exact sequence match with a compatible PAM. This is the "
                "strongest candidate under the ranking heuristic, but it is "
                "still a computational prediction — not a confirmed edit.")
    if mm == 0:
        return ("No base mismatches, but compatible IUPAC ambiguity lowers "
                "confidence compared with an unambiguous exact match.")
    seed = any(p >= max(0, len(cand.guide) - 8) for p in cand.mismatch_positions)
    return (f"{mm} mismatch{'es' if mm != 1 else ''} relative to the guide. "
            + ("A mismatch lies in the PAM-proximal seed region. " if seed else "")
            + "The score is an experimental ranking heuristic, not a validated "
              "biological prediction.")


# ---------------------------------------------------------------------------
# Target sequence helpers
# ---------------------------------------------------------------------------

def _paste_target() -> tuple[FastaRecord | None, str | None]:
    raw = st.session_state.get("dna_raw", "")
    if not raw.strip():
        return None, "Paste a DNA sequence to define the target."
    try:
        seq, _notes = normalize_sequence(raw, "pasted sequence")
    except FastaParseError as exc:
        return None, str(exc)
    if len(seq) > MAX_INLINE_SEQUENCE:
        return None, (f"Sequence too long ({len(seq):,} bp); pasted targets are "
                      f"limited to {MAX_INLINE_SEQUENCE:,} bp. Upload FASTA for "
                      "larger sequences.")
    name = (st.session_state.get("dna_name") or "").strip() or "pasted sequence"
    return FastaRecord(record_id="pasted_sequence", description=name, sequence=seq), None


def _fasta_target() -> tuple[FastaRecord | None, str | None]:
    records = st.session_state.get("fasta_records") or []
    if not records:
        return None, "Upload a FASTA file and choose a record."
    rid = st.session_state.get("selected_record_id") or records[0].record_id
    rec = next((r for r in records if r.record_id == rid), records[0])
    return rec, None


def _current_target() -> tuple[FastaRecord | None, str | None, str]:
    if st.session_state.get("target_mode") == "fasta":
        rec, err = _fasta_target()
        name = st.session_state.get("fasta_name") or (rec.record_id if rec else "target")
        return rec, err, name
    rec, err = _paste_target()
    return rec, err, (st.session_state.get("dna_name") or "pasted sequence")


def _target_stats(rec: FastaRecord) -> dict[str, Any]:
    return compute_stats([rec]).to_dict()


# ---------------------------------------------------------------------------
# Backend / settings helpers
# ---------------------------------------------------------------------------

def _dask_available() -> bool:
    try:
        import distributed  # noqa: F401
        return True
    except Exception:
        return False


def _gpu_status():
    if "gpu_status" not in st.session_state:
        try:
            from geneware.gpu import detect_gpu
            st.session_state["gpu_status"] = detect_gpu()
        except Exception as exc:  # noqa: BLE001
            st.session_state["gpu_status"] = None
            st.session_state["gpu_error"] = f"{type(exc).__name__}: {exc}"
    return st.session_state["gpu_status"]


def _backend_options() -> list[str]:
    opts = ["Automatic (recommended)", "CPU"]
    if _dask_available():
        opts.append("Parallel CPU (Dask)")
    gpu = _gpu_status()
    if gpu is not None and gpu.available:
        opts.append("GPU acceleration")
    return opts


def _backend_value(label: str) -> str:
    return {
        "Automatic (recommended)": "auto",
        "CPU": "cpu",
        "Parallel CPU (Dask)": "dask",
        "GPU acceleration": "gpu",
    }.get(label, "auto")


def _pam_tuple() -> tuple[str, ...]:
    mode = st.session_state.get("pam", DEFAULT_PAM)
    if mode.startswith("NGG"):
        return ("NGG",)
    if mode.startswith("NAG"):
        return ("NAG",)
    raw = st.session_state.get("pam_custom", DEFAULT_PAM)
    parts = [p.strip().upper() for p in raw.replace(";", ",").split(",") if p.strip()]
    if not parts:
        raise AlignError("Enter at least one PAM pattern.")
    bad = sorted({c for p in parts for c in p if c not in "ACGTRYSWKMBDHVN"})
    if bad:
        raise AlignError(f"PAM contains invalid character(s) {bad!r}.")
    if len({len(p) for p in parts}) > 1:
        raise AlignError("All PAM patterns must have the same length.")
    return tuple(parts)


def _strand_tuple(choice: str) -> tuple[str, ...]:
    return {"Forward strand": ("+",), "Reverse strand": ("-",)}.get(choice, ("+", "-"))


# ---------------------------------------------------------------------------
# Charts / maps
# ---------------------------------------------------------------------------

def _strand_counts(analysis) -> dict[str, dict[str, int]]:
    out = {"+": {"total": 0, "exact": 0, "mm": 0, "pam_ok": 0},
           "-": {"total": 0, "exact": 0, "mm": 0, "pam_ok": 0}}
    for sc in analysis.scored:
        row = out.get(sc.candidate.strand)
        if row is None:
            continue
        row["total"] += 1
        if sc.candidate.mismatches == 0:
            row["exact"] += 1
        else:
            row["mm"] += 1
        if sc.candidate.pam_compatible:
            row["pam_ok"] += 1
    return out


def _mm_histogram(analysis) -> dict[int, int]:
    hist: dict[int, int] = {}
    for sc in analysis.scored:
        m = sc.candidate.mismatches
        hist[m] = hist.get(m, 0) + 1
    return dict(sorted(hist.items()))


def _position_svg(analysis, selected: Any | None = None) -> str:
    scored = analysis.scored
    if not scored:
        return ""
    width, height, pad = 920, 150, 34
    max_pos = max(sc.candidate.end for sc in scored) or 1
    max_count = 1
    bins: dict[int, int] = {}
    if len(scored) > 2500:
        n_bins = 120
        for sc in scored:
            b = min(n_bins - 1, int(sc.candidate.start / max_pos * n_bins))
            bins[b] = bins.get(b, 0) + 1
            max_count = max(max_count, bins[b])
    else:
        for sc in scored:
            max_count = max(max_count, 1)
    def x(pos: int) -> float:
        return pad + (pos / max_pos) * (width - 2 * pad)
    parts = [
        f'<svg viewBox="0 0 {width} {height}" width="100%" height="{height}" '
        'style="background:#081226;border:1px solid #24466f;border-radius:14px">'
    ]
    parts.append(f'<line x1="{pad}" y1="{height-pad}" x2="{width-pad}" y2="{height-pad}" stroke="#31517a" stroke-width="1"/>')
    parts.append(f'<text x="{pad}" y="{height-10}" fill="#9fb0c8" font-size="11">0</text>')
    parts.append(f'<text x="{width-pad}" y="{height-10}" fill="#9fb0c8" font-size="11" text-anchor="end">{_fmt_int(max_pos)} bp</text>')
    if len(scored) > 2500:
        bw = (width - 2 * pad) / 120
        for b, n in sorted(bins.items()):
            h = (n / max_count) * (height - 2 * pad - 20)
            parts.append(f'<rect x="{pad + b*bw:.1f}" y="{height-pad-h:.1f}" width="{max(bw-1,1):.1f}" height="{h:.1f}" fill="#14b8a6" opacity="0.75"/>')
    else:
        y_base = height - pad
        for rank, sc in enumerate(scored[:2500], start=1):
            c = sc.candidate
            cx = x(c.start + (c.end - c.start) / 2)
            color = "#f87171" if c.mismatches else "#22c55e"
            if selected is not None and sc.candidate == selected.candidate:
                color = "#8b5cf6"
            r = 4.5 if selected is not None and sc.candidate == selected.candidate else 3.2
            strand_y = y_base - 18 if c.strand == "+" else y_base - 4
            parts.append(f'<circle cx="{cx:.1f}" cy="{strand_y}" r="{r}" fill="{color}" opacity="0.9"><title>rank {rank} · {c.chromosome}:{c.start}-{c.end} · {c.strand} · {c.mismatches} mm</title></circle>')
    parts.append('</svg>')
    return "".join(parts)


def _sequence_track(analysis, view) -> str:
    cand = view.candidate
    rec = next((r for r in analysis.records if r.record_id == cand.chromosome), None)
    if rec is None:
        return "<p class='gw-muted'>Sequence context unavailable.</p>"
    flank = 90
    start = max(0, cand.start - flank)
    end = min(len(rec.sequence), cand.end + flank + len(cand.pam))
    seq = rec.sequence[start:end]
    # Build highlight map in plus-strand coordinates.
    proto_start = cand.start - start
    proto_end = cand.end - start
    pam_start = cand.pam_start - start
    pam_end = cand.pam_end - start
    if cand.strand == "+":
        mm_plus = {cand.start + p for p in cand.mismatch_positions}
    else:
        mm_plus = {cand.end - 1 - p for p in cand.mismatch_positions}
    out = []
    for i, b in enumerate(seq):
        pos = start + i
        cls = ""
        if proto_start <= i < proto_end and pos in mm_plus:
            cls = "hl-mm"
        elif proto_start <= i < proto_end:
            cls = "hl-proto"
        elif pam_start <= i < pam_end:
            cls = "hl-pam"
        out.append(f'<span class="{cls}" style="color:{_base_color(b)}">{html.escape(b)}</span>')
    return (
        f'<div class="gw-track">{"".join(out)}</div>'
        '<div class="gw-legend" style="margin-top:8px;color:#9fb0c8;font-size:12px">'
        '<span style="background:#14b8a6"></span>protospacer '
        '<span style="background:#8b5cf6"></span>PAM footprint '
        '<span style="background:#ef4444"></span>mismatch</div>'
    )


def _helix_plotly(analysis, view=None):
    if not PLOTLY_AVAILABLE:
        return None
    rec = None
    center = 0
    if view is not None:
        rec = next((r for r in analysis.records if r.record_id == view.candidate.chromosome), None)
        if rec is not None:
            center = (view.candidate.start + view.candidate.end) // 2
    elif analysis.records:
        rec = analysis.records[0]
        center = min(60, max(0, len(rec.sequence) // 2))
    if rec is None:
        return None
    half = 42
    start = max(0, center - half)
    end = min(len(rec.sequence), center + half)
    seq = rec.sequence[start:end]
    if not seq:
        return None
    import math
    radius = 2.2
    rise = 0.42
    xs1, ys1, zs1, colors1, texts1 = [], [], [], [], []
    xs2, ys2, zs2, colors2, texts2 = [], [], [], [], []
    proto = view.candidate if view is not None else None
    for i, b in enumerate(seq):
        pos = start + i
        ang = i * 0.62
        y = i * rise
        x1, z1 = math.cos(ang) * radius, math.sin(ang) * radius
        x2, z2 = -x1, -z1
        c1 = _base_color(b)
        c2 = {"A": "#fb923c", "T": "#22d3ee", "G": "#f472b6", "C": "#a3e635"}.get(b.upper(), "#64748b")
        if proto is not None:
            in_proto = proto.start <= pos < proto.end
            in_pam = proto.pam_start <= pos < proto.pam_end
            if in_proto:
                c1 = "#8b5cf6"
            if in_pam:
                c1 = "#14b8a6"
        xs1.append(x1); ys1.append(y); zs1.append(z1); colors1.append(c1); texts1.append(b)
        xs2.append(x2); ys2.append(y); zs2.append(z2); colors2.append(c2); texts2.append(b)
    fig = go.Figure()
    fig.add_trace(go.Scatter3d(x=xs1, y=ys1, z=zs1, mode="lines+markers", line=dict(color="#7dd3fc", width=3), marker=dict(size=4, color=colors1, symbol="circle"), name="Strand 1 (5′→3′)", text=texts1, hovertemplate="%{text}<extra>Strand 1</extra>"))
    fig.add_trace(go.Scatter3d(x=xs2, y=ys2, z=zs2, mode="lines+markers", line=dict(color="#c084fc", width=3), marker=dict(size=4, color=colors2, symbol="diamond"), name="Strand 2 (3′→5′)", text=texts2, hovertemplate="%{text}<extra>Strand 2</extra>"))
    fig.update_layout(
        height=430, margin=dict(l=0, r=0, t=30, b=0),
        paper_bgcolor="rgba(0,0,0,0)", scene_bgcolor="#081226",
        scene=dict(xaxis=dict(showticklabels=False, showbackground=False), yaxis=dict(showticklabels=False, showbackground=False), zaxis=dict(showticklabels=False, showbackground=False), aspectmode="data"),
        legend=dict(font=dict(color="#eaf2ff")),
        title=dict(text="Schematic DNA double helix — illustrative model, not a measured structure", font=dict(color="#9fb0c8", size=12)),
    )
    return fig


# ---------------------------------------------------------------------------
# Analysis run / persistence
# ---------------------------------------------------------------------------

def _run_analysis() -> None:
    rec, err, target_name = _current_target()
    if rec is None:
        st.error(err or "No target sequence is ready.")
        return
    try:
        guide = validate_guide(st.session_state.get("guide_input", ""))
        pams = _pam_tuple()
    except AlignError as exc:
        st.error(f"Check guide/PAM settings: {exc}")
        return
    backend = _backend_value(st.session_state.get("backend", "Automatic (recommended)"))
    # Avoid distributed-worker startup cost for small pasted/record targets.
    if backend == "auto" and len(rec.sequence) < 1_000_000:
        backend = "cpu"
    strands = _strand_tuple(st.session_state.get("strand", "Both strands"))
    max_mm = int(st.session_state.get("max_mm", 1))
    require_pam = bool(st.session_state.get("require_pam", True))
    fasta_path = PASTED_PATH if st.session_state.get("target_mode") == "paste" else (st.session_state.get("fasta_path") or PASTED_PATH)

    progress = st.progress(0, text="Preparing CRISPR scan")
    status = st.empty()

    def cb(done: int, total: int) -> None:
        if total:
            progress.progress(min(done / total, 0.99), text=f"Scanning {done:,} of {total:,} chunks")
            status.caption(f"Scanning {done:,} of {total:,} chunks")
        else:
            progress.progress(0.5, text="Scanning sequence")
            status.caption("Scanning sequence…")

    try:
        with st.status("Running real alignment scan…", expanded=False):
            result = run_analysis(
                fasta_path,
                guide,
                backend=backend,
                pam_patterns=pams,
                strands=strands,
                max_mismatches=max_mm,
                require_pam=require_pam,
                records=[rec],
                progress=cb,
            )
    except (FastaParseError, AlignError, AnalysisError, MemoryError) as exc:
        st.error(f"Analysis failed: {exc}")
        return
    except Exception as exc:  # noqa: BLE001
        st.error(f"Analysis failed unexpectedly: {type(exc).__name__}: {exc}")
        st.code(traceback.format_exc(limit=8))
        return
    finally:
        progress.empty()
        status.empty()

    result.extra["display_name"] = target_name
    if st.session_state.get("target_mode") == "paste":
        result.extra["inline_sequence"] = rec.sequence
        result.extra["target_kind"] = "pasted_sequence"
    else:
        result.extra.setdefault("target_kind", "fasta")
    aid = save_result(result, target_name=target_name,
                      inline_sequence=rec.sequence if st.session_state.get("target_mode") == "paste" else None)
    st.session_state["analysis"] = result
    st.session_state["analysis_id"] = aid
    st.session_state["analysis_target_name"] = target_name
    st.session_state["page"] = "Analysis Results"
    total = float((result.extra or {}).get("total_seconds", result.elapsed_seconds))
    st.success(f"Scan complete — {_fmt_int(len(result.scored))} candidate sites in {_fmt_seconds(total)}.")
    st.rerun()


# ---------------------------------------------------------------------------
# Pages
# ---------------------------------------------------------------------------

def page_overview() -> None:
    st.markdown(
        '<div class="gw-hero"><h1>GeneWeaver</h1>'
        '<p>Intelligent CRISPR DNA analysis and off-target detection. Paste a target sequence, '
        'provide a guide, and inspect real alignment candidates with interactive scientific '
        'visualizations and exportable reports.</p></div>',
        unsafe_allow_html=True,
    )
    st.space("large")
    c1, c2 = st.columns([1.4, 1])
    with c1:
        st.markdown('<div class="gw-card"><h3>Start an analysis</h3>'
                    '<p class="gw-muted">The workspace accepts pasted DNA or FASTA uploads, '
                    'validates guide and PAM settings, and runs the real alignment engine.</p></div>',
                    unsafe_allow_html=True)
        if st.button("Open DNA Workspace", type="primary", key="overview_start"):
            st.session_state["page"] = "DNA Workspace"
            st.rerun()
    with c2:
        st.markdown('<div class="gw-card"><h3>What this app does</h3>'
                    '<p class="gw-muted">Scans both DNA strands for guide-like protospacers, '
                    'checks PAM compatibility and mismatches, ranks candidates with a transparent '
                    'heuristic, and exports PDF/CSV/JSON reports. Predicted sites are computational '
                    'candidates, not confirmed biological edits.</p></div>',
                    unsafe_allow_html=True)

    items = store.list_analyses()[:50]
    st.space("large")
    st.markdown("### Recent analyses")
    if not items:
        st.info("No completed analyses yet. Run your first scan from the DNA Workspace — saved results will appear here.")
        return
    rows = []
    totals = {"analyses": 0, "bases": 0, "candidates": 0, "exact": 0, "mm": 0, "pam_ok": 0}
    per_analysis = []
    for item in items:
        payload = store.load_analysis(item.get("id", "")) or {}
        cands = payload.get("candidates") or []
        bases = int((payload.get("sequence_stats") or {}).get("total_bases") or 0)
        exact = sum(1 for c in cands if c.get("mismatches") == 0 and c.get("match_type") == "exact")
        mm = sum(1 for c in cands if c.get("mismatches", 0) > 0)
        pam_ok = sum(1 for c in cands if c.get("pam_compatible"))
        totals["analyses"] += 1
        totals["bases"] += bases
        totals["candidates"] += len(cands)
        totals["exact"] += exact
        totals["mm"] += mm
        totals["pam_ok"] += pam_ok
        per_analysis.append({"analysis": item.get("id"), "target": item.get("fasta_name"), "candidates": len(cands), "bases": bases})
        rows.append({
            "Finished": (item.get("finished") or "")[:19].replace("T", " "),
            "Target": item.get("fasta_name") or "—",
            "Guide": item.get("guide") or "—",
            "Candidates": len(cands),
            "Exact": exact,
            "Mismatched": mm,
            "PAM-compatible": pam_ok,
        })
    m1, m2, m3, m4, m5, m6 = st.columns(6)
    m1.metric("Analyses", totals["analyses"])
    m2.metric("Bases scanned", _fmt_int(totals["bases"]))
    m3.metric("Candidate sites", _fmt_int(totals["candidates"]))
    m4.metric("Exact", _fmt_int(totals["exact"]))
    m5.metric("Mismatched", _fmt_int(totals["mm"]))
    m6.metric("PAM-compatible", _fmt_int(totals["pam_ok"]))
    left, right = st.columns([1.2, 1])
    with left:
        st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
    with right:
        st.markdown('<div class="gw-card"><h3>Candidate activity</h3></div>', unsafe_allow_html=True)
        chart = pd.DataFrame(per_analysis[::-1]).tail(12)
        if not chart.empty:
            st.bar_chart(chart.set_index("analysis")["candidates"], height=260)
        st.caption("Candidate counts are computed from saved analysis payloads only.")


def page_workspace() -> None:
    st.markdown("## DNA Workspace")
    st.caption("Define the target DNA, provide a guide, choose simple settings, and run the scan.")
    mode = st.radio("Target source", ["Paste DNA sequence", "Upload FASTA"], horizontal=True,
                    index=0 if st.session_state.get("target_mode") == "paste" else 1,
                    key="target_mode_radio")
    st.session_state["target_mode"] = "paste" if mode == "Paste DNA sequence" else "fasta"

    rec = None
    if st.session_state["target_mode"] == "paste":
        raw = st.text_area("DNA sequence (5′→3′)", height=240, key="dna_raw",
                           placeholder="Paste ACGT… here. Whitespace is ignored; U is read as T.",
                           help="IUPAC DNA letters A C G T R Y S W K M B D H V N are accepted.")
        st.text_input("Target label (optional)", key="dna_name", placeholder="e.g. my-amplicon")
        # Live validation/stats
        try:
            seq, notes = normalize_sequence(raw, "pasted sequence") if raw.strip() else ("", [])
            invalid = None
        except FastaParseError as exc:
            seq, notes, invalid = "", [], str(exc)
        if invalid:
            st.error(invalid)
        elif seq:
            ambiguous = sum(1 for b in seq if b not in "ACGT")
            st.caption(f"{_fmt_int(len(seq))} bases · GC {_gc_percent(seq)}% · {_fmt_int(ambiguous)} ambiguous bases")
            st.markdown(seq_blocks(seq, max_len=220), unsafe_allow_html=True)
            if len(seq) > MAX_INLINE_SEQUENCE:
                st.warning(f"Pasted targets are limited to {MAX_INLINE_SEQUENCE:,} bp; upload FASTA for larger sequences.")
        if notes:
            st.info("; ".join(notes))
        rec, err = _paste_target()
    else:
        uploaded = st.file_uploader("FASTA file", type=["fasta", "fa", "fna"], key="fasta_upload",
                                    help="Optional. Multi-record FASTA files are supported.")
        if uploaded is not None:
            key = (uploaded.name, uploaded.size)
            if st.session_state.get("fasta_loaded_key") != key:
                try:
                    store.ensure_dirs()
                    dest = store.genome_dir() / store.safe_filename(uploaded.name)
                    dest.write_bytes(uploaded.getvalue())
                    records = parse_fasta(dest)
                    st.session_state["fasta_records"] = records
                    st.session_state["fasta_name"] = uploaded.name
                    st.session_state["fasta_path"] = str(dest)
                    st.session_state["fasta_stats"] = compute_stats(records).to_dict()
                    st.session_state["selected_record_id"] = records[0].record_id if records else None
                    st.session_state["fasta_loaded_key"] = key
                    st.session_state["analysis"] = None
                except FastaParseError as exc:
                    st.error(f"Could not parse FASTA: {exc}")
        records = st.session_state.get("fasta_records") or []
        if records:
            stats = st.session_state.get("fasta_stats") or compute_stats(records).to_dict()
            st.caption(f"{_fmt_int(stats.get('record_count', len(records)))} records · {_fmt_int(stats.get('total_bases', 0))} bases · GC {stats.get('gc_percent', 0)}%")
            ids = [r.record_id for r in records]
            if len(records) > 1:
                st.dataframe(pd.DataFrame([{
                    "Record": r.record_id,
                    "Length (bp)": r.length,
                    "GC %": round(_gc_percent(r.sequence), 2),
                    "Description": (r.description or "")[:80],
                } for r in records]), hide_index=True, width="stretch")
            if len(ids) > 1:
                st.selectbox("Target record", ids, key="selected_record_id",
                             format_func=lambda r: next((f"{x.record_id} — {x.length:,} bp" for x in records if x.record_id == r), r))
            else:
                st.session_state["selected_record_id"] = ids[0]
            rec, err = _fasta_target()
            if rec is not None:
                st.markdown(f"**{html.escape(rec.record_id)}** · {rec.length:,} bp · GC {_gc_percent(rec.sequence)}%")
                st.markdown(seq_blocks(rec.sequence, max_len=220), unsafe_allow_html=True)
        else:
            st.info("Upload a FASTA file to scan a record, or switch to pasted sequence mode.")
            rec, err = None, None

    st.space("large")
    left, right = st.columns([1.15, 1])
    with left:
        st.markdown('<div class="gw-card"><h3>Guide RNA</h3></div>', unsafe_allow_html=True)
        st.text_area("Guide sequence (5′→3′)", height=90, key="guide_input",
                     placeholder="Paste your guide spacer (10–30 nt). No guide is invented for you.")
        st.caption("Guide length must be 10–30 IUPAC DNA bases. U is read as T.")
        pam = st.selectbox("PAM motif", ["NGG — Cas9", "NAG — Cas9 variant", "Custom"], key="pam",
                           format_func=lambda x: x)
        if pam == "Custom":
            st.text_input("Custom PAM pattern(s)", key="pam_custom", value=st.session_state.get("pam_custom", "NGG"),
                          help="Comma-separated IUPAC patterns of equal length, e.g. NGG,NAG")
        mm = st.slider("Mismatch tolerance", 0, 4, int(st.session_state.get("max_mm", 1)), key="max_mm",
                       help="Maximum mismatches allowed between guide and target.")
        strand = st.selectbox("Strand", ["Both strands", "Forward strand", "Reverse strand"], key="strand")
    with right:
        st.markdown('<div class="gw-card"><h3>Analysis settings</h3></div>', unsafe_allow_html=True)
        st.markdown('<p class="gw-muted">PAM NGG means the motif 5′-NGG-3′ adjacent to the protospacer. '
                    'Forward searches the plus strand; reverse searches the minus strand.</p>', unsafe_allow_html=True)
        backend_opts = _backend_options()
        if st.session_state.get("backend") not in backend_opts:
            st.session_state["backend"] = backend_opts[0]
        backend_label = st.selectbox("Processing", backend_opts, key="backend")
        st.toggle("Require PAM-compatible site", value=bool(st.session_state.get("require_pam", True)), key="require_pam")
        st.caption("GPU and parallel processing are used only when genuinely available; CPU always works.")
        if st.button("Suggest guide candidates", key="suggest_guides", disabled=rec is None):
            pam_for_design = "NGG" if st.session_state.get("pam") != "Custom" else st.session_state.get("pam_custom", "NGG")
            try:
                pams = _pam_tuple()
                pam_for_design = pams[0] if len(pams) == 1 and len(pams[0]) == 3 else "NGG"
            except AlignError:
                pam_for_design = "NGG"
            st.session_state["guide_suggestions"] = propose_guides(rec.sequence, pam_pattern=pam_for_design, limit=12)
        if st.session_state.get("guide_suggestions"):
            st.markdown("**Generated guide candidates** — computational suggestions only, not experimentally validated.")
            gdf = pd.DataFrame([g.to_dict() for g in st.session_state["guide_suggestions"]])
            st.dataframe(gdf[["guide", "pam", "strand", "start", "end", "gc_percent"]], hide_index=True, width="stretch")
            pick = st.selectbox("Use suggested guide", range(len(st.session_state["guide_suggestions"])),
                                format_func=lambda i: st.session_state["guide_suggestions"][i].guide)
            if st.button("Fill guide from suggestion", key="fill_guide"):
                st.session_state["guide_pending"] = st.session_state["guide_suggestions"][pick].guide
                st.rerun()
    st.space("large")
    can_run = rec is not None and bool((st.session_state.get("guide_input") or "").strip())
    if st.button("Analyze target", type="primary", disabled=not can_run, key="run_analysis"):
        _run_analysis()
    if rec is None and err:
        st.caption(err)


def _filtered_candidates(analysis):
    search = st.session_state.get("res_search", "")
    strand = st.session_state.get("res_strand", "all")
    mtype = st.session_state.get("res_type", "all")
    max_mm = int(st.session_state.get("res_max_mm", 4))
    out = []
    for rank, sc in enumerate(analysis.scored, start=1):
        c = sc.candidate
        if c.mismatches > max_mm:
            continue
        if strand != "all" and c.strand != strand:
            continue
        if mtype != "all" and c.match_type != mtype:
            continue
        if search.strip():
            q = search.strip().lower()
            hay = " ".join([c.chromosome, c.pam, c.matched_sequence, c.genomic_sequence, c.guide, str(c.start), str(c.end)]).lower()
            if q not in hay:
                continue
        out.append((rank, sc))
    return out


def _candidate_row(rank: int, sc) -> dict[str, Any]:
    c = sc.candidate
    return {
        "Rank": rank,
        "Score": round(sc.score, 1),
        "Type": "Exact" if c.match_type == "exact" else "Near",
        "Location": f"{c.chromosome}:{c.start}-{c.end}",
        "Strand": "+" if c.strand == "+" else "−",
        "MM": c.mismatches,
        "PAM": c.pam,
        "PAM ok": "yes" if c.pam_compatible else "no",
        "Matched": c.matched_sequence,
    }


def _render_candidate_detail(analysis, filtered, selected_idx: int) -> None:
    if not filtered:
        return
    idx = max(0, min(selected_idx, len(filtered) - 1))
    rank, sc = filtered[idx]
    cand = sc.candidate
    view = candidate_view(cand, analysis.records)
    st.markdown(f"### Candidate {idx + 1} of {len(filtered)} · rank {rank}")
    st.markdown(strand_pill(cand.strand), unsafe_allow_html=True)
    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Location", f"{cand.chromosome}:{cand.start}-{cand.end}")
    m2.metric("Mismatches", cand.mismatches)
    m3.metric("PAM", cand.pam or "n/a")
    m4.metric("Score", f"{sc.score:.1f}")
    fig = _helix_plotly(analysis, view)
    if fig is not None:
        st.plotly_chart(fig, width="stretch")
        st.caption("3D view is a schematic molecular illustration generated from the real sequence window; it is not an experimentally measured structure.")
    st.markdown("**Plus-strand sequence context**")
    st.markdown(_sequence_track(analysis, view), unsafe_allow_html=True)
    st.markdown("**Guide-to-target alignment**")
    st.markdown(alignment_panel(view), unsafe_allow_html=True)
    st.write(_candidate_explanation(sc))
    with st.expander("Score breakdown and coordinates"):
        st.write(score_formula_text())
        st.json(score_breakdown(cand))
        st.json({
            "chromosome": cand.chromosome,
            "start": cand.start,
            "end": cand.end,
            "pam_start": cand.pam_start,
            "pam_end": cand.pam_end,
            "mismatch_positions": list(cand.mismatch_positions),
            "ambiguous_positions": list(cand.ambiguous_positions),
            "matched_sequence": view.matched_sequence,
            "genomic_sequence": view.genomic_sequence,
            "pam_plus_sequence": view.pam_plus_sequence,
        })


def page_results() -> None:
    analysis = st.session_state.get("analysis")
    if analysis is None:
        st.markdown("## Analysis Results")
        st.info("No analysis has been run yet. Paste a sequence and guide in the DNA Workspace, then run a scan.")
        if st.button("Go to DNA Workspace", key="results_empty"):
            st.session_state["page"] = "DNA Workspace"
            st.rerun()
        return
    st.markdown("## Analysis Results")
    target = st.session_state.get("analysis_target_name") or analysis.extra.get("display_name") or Path(analysis.fasta_path).name
    total = float((analysis.extra or {}).get("total_seconds", analysis.elapsed_seconds))
    n_exact = sum(1 for s in analysis.scored if s.candidate.match_type == "exact")
    n_mm = len(analysis.scored) - n_exact
    n_pam = sum(1 for s in analysis.scored if s.candidate.pam_compatible)
    st.caption(f"{target} · guide `{analysis.guide}` · PAM {', '.join(analysis.pam_patterns)} · {analysis.processing_method} · {_fmt_seconds(total)}")
    if not analysis.scored:
        st.warning("No candidate sites met the selected criteria. Try relaxing mismatch tolerance, changing PAM, or searching both strands.")
        return
    m1, m2, m3, m4, m5, m6 = st.columns(6)
    m1.metric("Bases scanned", _fmt_int(analysis.stats.bases_processed or analysis.sequence_stats.get("total_bases")))
    m2.metric("Candidate sites", _fmt_int(len(analysis.scored)))
    m3.metric("Exact", _fmt_int(n_exact))
    m4.metric("Mismatched", _fmt_int(n_mm))
    m5.metric("PAM-compatible", _fmt_int(n_pam))
    m6.metric("Scan time", _fmt_seconds(total))

    left, right = st.columns([1.25, 1])
    with left:
        st.markdown('<div class="gw-card"><h3>Genome-position map</h3></div>', unsafe_allow_html=True)
        st.markdown(_position_svg(analysis), unsafe_allow_html=True)
        st.caption("Positions are relative to the supplied sequence/record (0-based). Forward candidates plot above the axis; reverse below.")
    with right:
        st.markdown('<div class="gw-card"><h3>Mismatch distribution</h3></div>', unsafe_allow_html=True)
        hist = _mm_histogram(analysis)
        if hist:
            st.bar_chart(pd.DataFrame({"mismatches": list(hist.keys()), "sites": list(hist.values())}).set_index("mismatches"))
        strands = _strand_counts(analysis)
        st.markdown('<div class="gw-card"><h3>Strand comparison</h3></div>', unsafe_allow_html=True)
        st.bar_chart(pd.DataFrame({
            "strand": ["Forward +", "Reverse −"],
            "sites": [strands["+"]["total"], strands["-"]["total"]],
            "exact": [strands["+"]["exact"], strands["-"]["exact"]],
            "mismatched": [strands["+"]["mm"], strands["-"]["mm"]],
        }).set_index("strand"))

    st.space("large")
    st.markdown('<div class="gw-card"><h3>Candidate explorer</h3></div>', unsafe_allow_html=True)
    f1, f2, f3, f4 = st.columns([2, 1, 1, 1])
    with f1:
        st.text_input("Search candidates", key="res_search", placeholder="Sequence, PAM, location")
    with f2:
        st.selectbox("Strand", ["all", "+", "-"], key="res_strand", format_func=lambda x: {"all": "All strands", "+": "Forward +", "-": "Reverse −"}[x])
    with f3:
        st.selectbox("Match", ["all", "exact", "near"], key="res_type", format_func=lambda x: {"all": "All", "exact": "Exact", "near": "Near"}[x])
    with f4:
        st.slider("Max mismatches", 0, 4, int(st.session_state.get("res_max_mm", 4)), key="res_max_mm")
    filtered = _filtered_candidates(analysis)
    st.caption(f"Showing {len(filtered):,} of {len(analysis.scored):,} candidates")
    if not filtered:
        st.info("No candidates match the current filters.")
        return
    table_col, detail_col = st.columns([1.15, 1])
    with table_col:
        rows = [_candidate_row(rank, sc) for rank, sc in filtered]
        event = st.dataframe(pd.DataFrame(rows), hide_index=True, height=420, width="stretch",
                             on_select="rerun", selection_mode="single-row")
        selected_idx = 0
        try:
            sel = getattr(event, "selection", None)
            if sel is not None and getattr(sel, "rows", None):
                selected_idx = int(sel.rows[0])
        except Exception:
            selected_idx = 0
    with detail_col:
        _render_candidate_detail(analysis, filtered, selected_idx)


def _report_bytes(analysis, fmt: str) -> tuple[bytes, str]:
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    stem = f"geneware_{Path(analysis.fasta_path).stem}_{analysis.guide}_{datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')}"
    suffix = {"csv": "csv", "json": "json", "pdf": "pdf"}[fmt]
    path = REPORT_DIR / f"{stem}.{suffix}"
    if fmt == "csv":
        write_csv(analysis, path)
    elif fmt == "json":
        write_json(analysis, path)
    elif fmt == "pdf":
        write_pdf(analysis, path)
    data = path.read_bytes()
    try:
        path.unlink()
    except OSError:
        pass
    return data, f"{stem}.{suffix}"


def _report_buttons(analysis, prefix: str) -> None:
    cols = st.columns(3)
    for col, fmt in zip(cols, ["pdf", "csv", "json"]):
        with col:
            if st.button(fmt.upper(), key=f"{prefix}_{fmt}"):
                try:
                    data, name = _report_bytes(analysis, fmt)
                    st.session_state[f"{prefix}_{fmt}_download"] = (data, name)
                except Exception as exc:  # noqa: BLE001
                    st.error(f"Could not generate {fmt.upper()}: {exc}")
    for fmt in ["pdf", "csv", "json"]:
        item = st.session_state.get(f"{prefix}_{fmt}_download")
        if item:
            data, name = item
            st.download_button(f"Download {fmt.upper()}", data, file_name=name,
                               mime={"pdf": "application/pdf", "csv": "text/csv", "json": "application/json"}[fmt],
                               key=f"{prefix}_dl_{fmt}")


def page_reports() -> None:
    st.markdown("## Reports")
    analysis = st.session_state.get("analysis")
    if analysis is None:
        st.info("Run or open an analysis first. Reports are generated only from real completed scans.")
        return
    target = st.session_state.get("analysis_target_name") or analysis.extra.get("display_name") or Path(analysis.fasta_path).name
    st.markdown(f'<div class="gw-card"><h3>{html.escape(target)}</h3>'
                f'<p class="gw-muted">Guide `{html.escape(analysis.guide)}` · PAM {html.escape(", ".join(analysis.pam_patterns))} · '
                f'{html.escape(analysis.processing_method)} · {len(analysis.scored):,} candidates</p></div>', unsafe_allow_html=True)
    st.markdown("PDF reports include analysis settings, summary statistics, strand and mismatch distributions, candidate findings, alignments, performance data, and limitations. CSV/JSON exports contain the full ranked candidate table.")
    _report_buttons(analysis, "current")
    with st.expander("Export from a saved analysis"):
        items = store.list_analyses()
        if not items:
            st.caption("No saved analyses yet.")
        else:
            labels = {f"{i.get('id')} — {i.get('fasta_name')} — {i.get('candidate_count')} candidates": i.get("id") for i in items}
            sel = st.selectbox("Saved analysis", list(labels.keys()), key="report_saved_select")
            aid = labels[sel]
            loaded = load_saved(aid)
            if loaded:
                _report_buttons(loaded[1], f"saved_{aid}")


def _compare_analyses(a_id: str, b_id: str) -> None:
    la = load_saved(a_id)
    lb = load_saved(b_id)
    if not la or not lb:
        st.error("Could not load one of the selected analyses.")
        return
    _, aa = la
    _, ab = lb
    ka = {(c.chromosome, c.start, c.end, c.strand) for c in aa.scored}
    kb = {(c.chromosome, c.start, c.end, c.strand) for c in ab.scored}
    shared = ka & kb
    union = ka | kb
    rows = [
        {"Metric": "Guide", "A": aa.guide, "B": ab.guide},
        {"Metric": "Target", "A": aa.extra.get("display_name") or Path(aa.fasta_path).name, "B": ab.extra.get("display_name") or Path(ab.fasta_path).name},
        {"Metric": "Candidates", "A": len(aa.scored), "B": len(ab.scored)},
        {"Metric": "Exact", "A": sum(1 for s in aa.scored if s.candidate.match_type == "exact"), "B": sum(1 for s in ab.scored if s.candidate.match_type == "exact")},
        {"Metric": "Scan time (s)", "A": round(float((aa.extra or {}).get("total_seconds", aa.elapsed_seconds)), 3), "B": round(float((ab.extra or {}).get("total_seconds", ab.elapsed_seconds)), 3)},
        {"Metric": "Shared sites", "A": len(shared), "B": len(shared)},
        {"Metric": "Jaccard overlap", "A": round(len(shared) / len(union), 4) if union else 0.0, "B": ""},
    ]
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
    st.caption("Overlap uses plus-strand coordinates (record, start, end, strand). Different guides can still share physical sites; interpret accordingly.")


def page_history() -> None:
    st.markdown("## History")
    items = store.list_analyses()
    if not items:
        st.info("No saved analyses yet. Completed scans are stored automatically and can be reopened here.")
        return
    labels = {f"{i.get('finished', '')[:19].replace('T',' ')} · {i.get('fasta_name')} · {i.get('candidate_count')} candidates · guide {i.get('guide')}": i.get("id") for i in items}
    ids = list(labels.values())
    default_idx = 0
    sel_label = st.selectbox("Saved analysis", list(labels.keys()), key="history_select", index=default_idx)
    aid = labels[sel_label]
    loaded = load_saved(aid)
    if not loaded:
        st.error("Saved analysis could not be restored.")
        return
    payload, analysis = loaded
    st.markdown('<div class="gw-card"><h3>Saved analysis</h3></div>', unsafe_allow_html=True)
    st.write(f"**Target:** {analysis.extra.get('display_name') or Path(analysis.fasta_path).name}")
    st.write(f"**Guide:** `{analysis.guide}` · **PAM:** {', '.join(analysis.pam_patterns)} · **Candidates:** {len(analysis.scored):,} · **Finished:** {payload.get('finished', 'n/a')}")
    b1, b2, b3 = st.columns(3)
    with b1:
        if st.button("Open in Results", key="history_open"):
            st.session_state["analysis"] = analysis
            st.session_state["analysis_id"] = aid
            st.session_state["analysis_target_name"] = analysis.extra.get("display_name") or Path(analysis.fasta_path).name
            st.session_state["page"] = "Analysis Results"
            st.rerun()
    with b2:
        _report_buttons(analysis, f"hist_{aid}")
    with b3:
        if st.button("Delete this analysis", key="history_delete"):
            if store.delete_analysis(aid):
                st.success("Analysis deleted.")
                st.rerun()
            else:
                st.error("Delete failed.")
    st.space("large")
    st.markdown("### Compare two saved analyses")
    c1, c2 = st.columns(2)
    with c1:
        a_label = st.selectbox("Analysis A", list(labels.keys()), key="compare_a", index=0)
    with c2:
        b_label = st.selectbox("Analysis B", list(labels.keys()), key="compare_b", index=min(1, len(labels)-1))
    if st.button("Compare", key="compare_run"):
        _compare_analyses(labels[a_label], labels[b_label])


def main() -> None:
    st.set_page_config(page_title="GeneWeaver — CRISPR DNA Analysis", page_icon="🧬", layout="wide", initial_sidebar_state="expanded")
    st.markdown(_CSS, unsafe_allow_html=True)
    _init_state()
    pending_guide = st.session_state.pop("guide_pending", None)
    if pending_guide is not None:
        st.session_state["guide_input"] = pending_guide
    page = st.session_state.get("page", "Overview")
    with st.sidebar:
        st.markdown("<div style='padding:6px 0 2px'><span style='font-size:24px;font-weight:800'>GeneWeaver</span><br><span style='color:#9fb0c8;font-size:12px'>CRISPR DNA analysis & off-target detection</span></div>", unsafe_allow_html=True)
        for item in PAGES:
            if st.button(item, key=f"nav_{item}", width="stretch",
                         type="primary" if item == page else "secondary"):
                st.session_state["page"] = item
                st.rerun()
        st.divider()
        target = _current_target()[0]
        if target is not None:
            stats = _target_stats(target)
            st.markdown(f"**Target ready**<br><span style='color:#9fb0c8;font-size:12px'>{html.escape(target.record_id)} · {_fmt_int(stats.get('total_bases', target.length))} bp · GC {stats.get('gc_percent', 0)}%</span>", unsafe_allow_html=True)
        else:
            st.caption("No target loaded")
        st.caption(f"v{__version__} · heuristic ranking, not a validated biological prediction")
    if page == "DNA Workspace":
        page_workspace()
    elif page == "Analysis Results":
        page_results()
    elif page == "Reports":
        page_reports()
    elif page == "History":
        page_history()
    else:
        page_overview()


if __name__ == "__main__":
    main()

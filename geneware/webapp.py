"""GeneWeaver — CRISPR guide workbench (Streamlit).

One connected workflow: load a genome, configure a guide, run the real
alignment backend, inspect ranked candidates, and export reports. The UI
calls the same Python engine used by the CLI and terminal dashboard:
:mod:`geneware.fasta`, :mod:`geneware.pipeline`,
:mod:`geneware.alignment_view`, and :mod:`geneware.reports`.

Run with::

    streamlit run geneware/webapp.py
    # or simply:
    python -m geneware
"""

from __future__ import annotations

import html
import tempfile
import traceback
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import streamlit as st

from geneware import __version__
from geneware.aligner import AlignError, validate_guide
from geneware.alignment_view import alignment_segments, candidate_view
from geneware.fasta import IUPAC_DNA, FastaParseError, compute_stats, parse_fasta
from geneware.pipeline import AnalysisError, run_analysis
from geneware.reports import write_csv, write_html, write_json, write_pdf
from geneware.scoring import score_breakdown, score_formula_text

EXAMPLE_FASTA = Path(__file__).resolve().parent.parent / "data" / "example.fasta"
UPLOAD_DIR = Path(tempfile.gettempdir()) / "geneware_uploads"
REPORT_DIR = Path(tempfile.gettempdir()) / "geneware_reports"
ALLOWED_SUFFIXES = {".fasta", ".fa", ".fna"}
PAGES = ["Workbench", "System information"]
DEFAULT_GUIDE = "CCCGGGGNNNNAAAACCCC"
DEFAULT_PAM = "NGG"

# Functional styling for sequence visualization only. Application colors,
# typography, borders, and widget styling come from .streamlit/config.toml.
_SEQUENCE_CSS = """
<style>
    .nt {
        display: inline-block;
        min-width: 1.15rem;
        text-align: center;
        font-family: Consolas, "Courier New", monospace;
        font-weight: 700;
        font-size: .95rem;
        padding: .05rem .1rem;
        border-radius: 3px;
    }
    .nt-wrap {
        font-family: Consolas, monospace;
        font-size: .95rem;
        line-height: 1.9;
        word-break: break-all;
        background: #f1f5f9;
        border: 1px solid #d9e2ec;
        border-radius: 8px;
        padding: .65rem .8rem;
    }
    .aln { font-family: Consolas, monospace; font-size: .95rem; }
    .aln .row { display: flex; align-items: baseline; margin: .15rem 0; }
    .aln .lbl {
        color: #64748b;
        width: 8.5rem;
        flex: none;
        font-family: "Segoe UI", sans-serif;
        font-size: .8rem;
    }
    .aln .bases { letter-spacing: .5px; }
    .aln .k-match .nt { background: transparent; }
    .aln .k-mismatch .nt {
        background: #fee2e2;
        outline: 1px solid #ef4444;
        color: #991b1b !important;
    }
    .aln .k-ambiguous .nt {
        background: #fef3c7;
        color: #92400e !important;
    }
    .aln .marker { color: #dc2626; }
    .strand-pill {
        display: inline-block;
        padding: .12rem .6rem;
        border-radius: 999px;
        font-size: .78rem;
        font-weight: 700;
        letter-spacing: .3px;
    }
    .strand-fwd { background: #dcfce7; color: #166534; border: 1px solid #86efac; }
    .strand-rev { background: #fee2e2; color: #991b1b; border: 1px solid #fca5a5; }
</style>
"""


# ---------------------------------------------------------------------------
# Session state
# ---------------------------------------------------------------------------

def _state() -> dict:
    return st.session_state


def _init_state() -> None:
    s = _state()
    s.setdefault("nav", "Workbench")
    s.setdefault("upload_epoch", 0)
    s.setdefault("analyzing", False)
    s.setdefault("analysis_history", [])
    s.setdefault("report_paths", {})
    s.setdefault("report_stem", None)
    s.setdefault("last_error", None)


def genome_loaded() -> bool:
    return bool(_state().get("fasta_path")
                and _state().get("records") is not None)


def load_genome(path: Path, display_name: str) -> str | None:
    """Parse a FASTA file into session state. Returns an error or None."""
    try:
        records = parse_fasta(path)
    except FastaParseError as exc:
        _state()["load_error"] = str(exc)
        return str(exc)
    stats = compute_stats(records)
    s = _state()
    s["fasta_path"] = str(path)
    s["fasta_name"] = display_name
    s["records"] = records
    s["seq_stats"] = stats.to_dict()
    s["load_error"] = None
    s["analysis"] = None
    s["report_paths"] = {}
    s["report_stem"] = None
    s["analyze_error"] = None
    s["last_error"] = None
    return None


def clear_genome() -> None:
    s = _state()
    s["fasta_path"] = None
    s["fasta_name"] = None
    s["records"] = None
    s["seq_stats"] = None
    s["analysis"] = None
    s["report_paths"] = {}
    s["report_stem"] = None
    s["load_error"] = None
    s["uploaded_key"] = None
    s["upload_epoch"] = int(s.get("upload_epoch", 0)) + 1
    s["last_error"] = None


def gpu_status():
    """Probe GPU availability once per session (System Info only)."""
    if "gpu_status" not in _state():
        try:
            from geneware.gpu import detect_gpu
            _state()["gpu_status"] = detect_gpu()
        except Exception as exc:  # noqa: BLE001 - probe must never crash the UI
            _state()["gpu_status"] = None
            _state()["gpu_error"] = f"{type(exc).__name__}: {exc}"
    return _state()["gpu_status"]


def dask_available() -> bool:
    try:
        import distributed  # noqa: F401
        return True
    except Exception:  # noqa: BLE001 - availability probe only
        return False


def _fmt_int(n) -> str:
    try:
        return f"{int(n):,}"
    except (TypeError, ValueError):
        return "n/a"


def _fmt_seconds(n) -> str:
    try:
        return f"{float(n):.2f} s"
    except (TypeError, ValueError):
        return "n/a"


# ---------------------------------------------------------------------------
# Sequence visualisation helpers
# ---------------------------------------------------------------------------

_BASE_COLORS = {
    "A": "#16a34a",
    "C": "#2563eb",
    "G": "#d97706",
    "T": "#dc2626",
    "U": "#dc2626",
}


def _base_color(base: str) -> str:
    return _BASE_COLORS.get(base.upper(), "#64748b")


def seq_blocks(seq: str, max_len: int | None = None,
               kind_map: dict[int, str] | None = None) -> str:
    """Render a nucleotide sequence as coloured blocks."""
    text = seq if max_len is None else seq[:max_len]
    out = []
    for i, b in enumerate(text):
        cls = "nt"
        if kind_map and i in kind_map:
            cls += f" k-{kind_map[i]}"
        out.append(
            f'<span class="{cls}" style="color:{_base_color(b)}">'
            f"{html.escape(b)}</span>")
    suffix = "…" if max_len is not None and len(seq) > max_len else ""
    return f'<span class="nt-wrap"><span class="bases">{"".join(out)}</span>{suffix}</span>'


def strand_pill(strand: str) -> str:
    if strand == "+":
        return '<span class="strand-pill strand-fwd">FORWARD (+)</span>'
    return '<span class="strand-pill strand-rev">REVERSE (−)</span>'


def alignment_panel(view) -> str:
    """Guide-vs-candidate comparison with mismatch highlighting."""
    seg = alignment_segments(view)
    if not seg:
        return "<p>Sequence context unavailable for this candidate.</p>"

    def row(label: str, key: str) -> str:
        spans = []
        for s in seg:
            kind = s["kind"] if key == "matched" else "match"
            spans.append(
                f'<span class="nt k-{kind}" '
                f'style="color:{_base_color(s[key])}">'
                f'{html.escape(s[key])}</span>')
        return (f'<div class="row"><span class="lbl">{label}</span>'
                f'<span class="bases">{"".join(spans)}</span></div>')

    marker = "".join(
        "^" if s["kind"] == "mismatch"
        else "~" if s["kind"] == "ambiguous" else " "
        for s in seg)
    pam = (
        '<div class="row"><span class="lbl">PAM</span>'
        f'<span class="bases" style="font-family:Consolas,monospace;'
        f'color:#0f766e">{html.escape(view.pam_sequence)}</span>'
        '<span style="color:#64748b;font-size:.78rem;font-family:Segoe UI,sans-serif"> '
        f'candidate strand · plus-strand footprint '
        f'{html.escape(view.pam_plus_sequence) or "n/a"}</span></div>'
    )
    legend = (
        '<div style="color:#64748b;font-size:.8rem;margin-top:.5rem;'
        'font-family:Segoe UI,sans-serif">'
        '<span style="color:#16a34a">■</span> match &nbsp; '
        '<span style="color:#dc2626">■</span> mismatch &nbsp; '
        '<span style="color:#d97706">■</span> ambiguous base &nbsp; '
        '<span style="color:#dc2626">^</span> mismatch position'
        '</div>'
    )
    return (
        f'<div class="aln">{row("Guide 5\'→3\'", "guide")}'
        f'{row("Genome match", "matched")}'
        f'<div class="row marker"><span class="lbl"></span>'
        f'<span class="bases">{html.escape(marker)}</span></div>'
        f'{pam}</div>{legend}'
    )


def _candidate_explanation(sc) -> str:
    cand = sc.candidate
    mm = cand.mismatches
    if mm == 0 and cand.match_type == "exact":
        return ("This site matches the guide exactly and has a compatible "
                "PAM. It is the strongest kind of candidate under the "
                "ranking score, but the score is an experimental heuristic "
                "rather than a validated biological prediction.")
    if mm == 0:
        return ("This site has no base mismatches, but it contains "
                "ambiguous IUPAC bases, so confidence is lower than an "
                "unambiguous exact match.")
    seed_note = " One or more mismatches are in the PAM-proximal seed " \
        "region, which lowers the ranking score." if any(
            p >= max(0, len(cand.guide) - 8) for p in cand.mismatch_positions
        ) else ""
    return (f"This site differs from the guide at {mm} position"
            f"{'s' if mm != 1 else ''}. The highlighted bases are the "
            f"mismatches; each one reduces the experimental ranking "
            f"score.{seed_note}")


# ---------------------------------------------------------------------------
# Configuration helpers
# ---------------------------------------------------------------------------

def _backend_options() -> list[tuple[str, str]]:
    """(value, label); GPU is only offered when genuinely detected."""
    opts = [("cpu", "CPU — recommended"),
            ("auto", "Automatic — best available")]
    if dask_available():
        opts.append(("dask", "Parallel CPU"))
    gpu = gpu_status()
    if gpu is not None and gpu.available:
        opts.append(("gpu", "GPU"))
    return opts


def _backend_labels() -> list[str]:
    return [label for _, label in _backend_options()]


def _backend_value(label: str) -> str:
    return {lab: val for val, lab in _backend_options()}[label]


def _pam_patterns_from(raw: str) -> tuple[str, ...]:
    parts = [p.strip().upper() for p in raw.replace(";", ",").split(",")
             if p.strip()]
    if not parts:
        raise AlignError("enter at least one PAM pattern")
    bad = sorted({c for p in parts for c in p if c not in IUPAC_DNA})
    if bad:
        raise AlignError(
            f"PAM contains invalid nucleotide character(s) {bad!r} "
            "(expected IUPAC DNA alphabet)")
    lengths = {len(p) for p in parts}
    if len(lengths) > 1:
        raise AlignError("all PAM patterns must have the same length")
    return tuple(parts)


def _strand_tuple(choice: str) -> tuple[str, ...]:
    if choice == "Forward strand only":
        return ("+",)
    if choice == "Reverse strand only":
        return ("-",)
    return ("+", "-")


# ---------------------------------------------------------------------------
# Genome panel
# ---------------------------------------------------------------------------

def _render_genome_panel() -> None:
    if not genome_loaded():
        with st.container(border=True):
            st.subheader("Genome", icon=":material/biotech:")
            st.write("Upload a FASTA genome (.fasta, .fa, .fna) or load "
                     "the bundled example to start a CRISPR analysis.")
            up, ex = st.columns([2, 1])
            uploaded = up.file_uploader(
                "FASTA genome",
                type=["fasta", "fa", "fna"],
                accept_multiple_files=False,
                key=f"genome_upload_{_state().get('upload_epoch', 0)}",
                help="Choose a FASTA file containing DNA sequences",
            )
            if uploaded is not None:
                key = (uploaded.name, uploaded.size)
                if _state().get("uploaded_key") != key:
                    suffix = Path(uploaded.name).suffix.lower()
                    _state()["uploaded_key"] = key
                    if suffix not in ALLOWED_SUFFIXES:
                        _state()["load_error"] = (
                            f"Unsupported file type '{suffix}'. Upload a "
                            ".fasta, .fa, or .fna file.")
                    else:
                        UPLOAD_DIR.mkdir(parents=True, exist_ok=True)
                        dest = UPLOAD_DIR / Path(uploaded.name).name
                        dest.write_bytes(uploaded.getvalue())
                        err = load_genome(dest, uploaded.name)
                        if err is None:
                            st.rerun()
                        st.warning(f"Could not parse that file: {err}")
            if ex.button("Load example genome",
                         icon=":material/science:",
                         width="stretch", key="load_example"):
                err = load_genome(EXAMPLE_FASTA, EXAMPLE_FASTA.name)
                if err is None:
                    st.rerun()
                st.warning(f"Could not load the example genome: {err}")
            err = _state().get("load_error")
            if err:
                st.warning(f"Last load failed: {err}")
        st.info("Load a genome to configure a guide and run an analysis.")
        return

    stats = _state()["seq_stats"]
    records = _state()["records"]
    record_ids = [r.record_id for r in records]
    with st.container(border=True):
        st.subheader("Genome", icon=":material/biotech:")
        left, preview, right = st.columns([1, 1.5, .45])
        with left:
            st.markdown(f"**{html.escape(_state()['fasta_name'])}**")
            st.caption(
                f"{_fmt_int(stats['record_count'])} sequences · "
                f"{_fmt_int(stats['total_bases'])} bases · "
                f"GC {stats['gc_percent']}% · "
                f"{_fmt_int(stats.get('ambiguous_count', 0))} ambiguous")
            shown = record_ids[:5]
            if len(record_ids) > 5:
                shown.append("…")
            st.caption("Records: " + ", ".join(shown))
        with preview:
            if len(record_ids) > 1:
                rec_id = st.selectbox("Preview record", record_ids,
                                      key="preview_record")
            else:
                rec_id = record_ids[0]
            rec = next(r for r in records if r.record_id == rec_id)
            shown_len = min(180, rec.length)
            st.caption(f"{rec.record_id} · first {shown_len:,} of "
                       f"{rec.length:,} bp")
            st.markdown(seq_blocks(rec.sequence, max_len=180),
                        unsafe_allow_html=True)
        with right:
            st.write("\n")
            if st.button("Replace", icon=":material/refresh:",
                         width="stretch", key="replace_genome"):
                clear_genome()
                st.rerun()


# ---------------------------------------------------------------------------
# Guide + analysis setup
# ---------------------------------------------------------------------------

def _render_setup() -> None:
    with st.container(border=True):
        st.subheader("Guide and search", icon=":material/tune:")
        c1, c2, c3 = st.columns([2, 1, 1])
        with c1:
            guide = st.text_input(
                "Guide sequence",
                value=DEFAULT_GUIDE,
                key="guide_seq",
                max_chars=40,
                help="DNA guide written 5'→3', 10–30 bases. A/C/G/T and "
                     "IUPAC ambiguity codes are allowed; U is read as T.",
            )
            guide_clean = "".join(guide.split()).upper()
            if guide_clean:
                st.markdown("Guide: " + seq_blocks(guide_clean),
                            unsafe_allow_html=True)
        with c2:
            pam_choice = st.selectbox(
                "PAM",
                ["NGG — Cas9", "NAG — Cas9 variant", "Custom / multiple"],
                key="pam_preset",
                help="The motif required next to a match. N means any base.",
            )
        with c3:
            max_mm = st.slider(
                "Max mismatches", 0, 10, 1, key="max_mm",
                help="How many guide bases may differ from the genome. "
                     "0 = perfect matches only.",
            )

        if pam_choice == "Custom / multiple":
            pam_raw = st.text_input(
                "PAM patterns",
                value=DEFAULT_PAM,
                key="pam_custom",
                help="One or more IUPAC PAM patterns separated by commas, "
                     "e.g. NGG,NAG. All patterns must have the same length.",
            )
        else:
            pam_raw = pam_choice.split(" ", 1)[0]

        c4, c5, c6 = st.columns([1, 1, 1])
        with c4:
            strand_choice = st.selectbox(
                "Strand",
                ["Both strands", "Forward strand only", "Reverse strand only"],
                key="strand_scope",
                help="Search the forward strand, reverse strand, or both.",
            )
        with c5:
            backend_label = st.selectbox(
                "Processing",
                _backend_labels(),
                key="processing_mode",
                help="CPU is the reliable default. GPU/Dask are used only "
                     "when genuinely available.",
            )
        with c6:
            require_pam = st.toggle(
                "Require PAM match", value=True, key="require_pam",
                help="When off, PAM-incompatible sites are kept and scored "
                     "lower.",
            )

        st.caption("The engine scans the loaded genome for guide-like "
                   "sites on the selected strand(s), then ranks candidates "
                   "with an experimental heuristic score.")
        with st.container(horizontal=True, horizontal_alignment="right"):
            analyze_clicked = st.button(
                "Analyze genome",
                type="primary",
                icon=":material/play_arrow:",
                disabled=bool(_state().get("analyzing")),
                key="analyze_genome",
            )

    if not analyze_clicked:
        return
    _run_analysis(guide, pam_raw, int(max_mm), strand_choice,
                  backend_label, bool(require_pam))


def _run_analysis(guide: str, pam_raw: str, max_mm: int,
                  strand_choice: str, backend_label: str,
                  require_pam: bool) -> None:
    s = _state()
    try:
        guide_norm = validate_guide(guide)
        pams = _pam_patterns_from(pam_raw)
        strands = _strand_tuple(strand_choice)
        backend = _backend_value(backend_label)
    except AlignError as exc:
        st.error(f"Check the guide configuration: {exc}")
        return

    s["analyzing"] = True
    s["analyze_error"] = None
    progress_bar = st.progress(0, text="Preparing analysis")
    status = st.empty()

    def _progress(done: int, total: int) -> None:
        if total:
            progress_bar.progress(
                min(done / total, 0.99),
                text=f"Scanning chunk {done} of {total}")
            status.info(f"Scanning genome — chunk {done} of {total}")
        else:
            progress_bar.progress(0.5, text="Scanning genome")
            status.info("Scanning genome…")

    try:
        status.info("Starting analysis…")
        analysis = run_analysis(
            s["fasta_path"],
            guide_norm,
            backend=backend,
            pam_patterns=pams,
            strands=strands,
            max_mismatches=max_mm,
            require_pam=require_pam,
            records=s["records"],
            progress=_progress,
        )
    except (FastaParseError, AlignError, AnalysisError, MemoryError) as exc:
        s["last_error"] = {
            "type": type(exc).__name__,
            "message": str(exc),
            "traceback": traceback.format_exc(limit=8),
        }
        st.error(f"Analysis could not be completed: {exc}")
        return
    except Exception as exc:  # noqa: BLE001 - UI must surface any engine failure
        s["last_error"] = {
            "type": type(exc).__name__,
            "message": str(exc),
            "traceback": traceback.format_exc(limit=8),
        }
        st.error("Analysis failed unexpectedly. Open System information "
                 "for diagnostics.")
        return
    finally:
        s["analyzing"] = False
        progress_bar.empty()
        status.empty()

    s["analysis"] = analysis
    s["report_paths"] = {}
    s["report_stem"] = None
    total = float((analysis.extra or {}).get("total_seconds",
                                             analysis.elapsed_seconds))
    history = s.setdefault("analysis_history", [])
    history.append({
        "time": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "genome": Path(analysis.fasta_path).name,
        "guide": analysis.guide,
        "matches": len(analysis.scored),
        "method": analysis.processing_method,
        "elapsed": total,
    })
    s["analysis_history"] = history[-5:]
    st.success(f"Analysis complete — found {len(analysis.scored)} "
               f"candidate{'s' if len(analysis.scored) != 1 else ''} in "
               f"{total:.2f} s using {analysis.processing_method}.")


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------

def _candidate_matches(sc, search: str, strand: str, chromosome: str,
                       match_type: str, max_mm: int) -> bool:
    cand = sc.candidate
    if cand.mismatches > max_mm:
        return False
    if strand != "all" and cand.strand != strand:
        return False
    if chromosome != "all" and cand.chromosome != chromosome:
        return False
    want = {"all": None, "exact": "exact", "near": "near"}[match_type]
    if want is not None and cand.match_type != want:
        return False
    if search.strip():
        q = search.strip().lower()
        haystack = " ".join([
            cand.chromosome,
            cand.pam,
            cand.matched_sequence,
            cand.genomic_sequence,
            cand.guide,
            str(cand.start),
            str(cand.end),
        ]).lower()
        if q not in haystack:
            return False
    return True


def _filtered_scored(analysis):
    search = _state().get("res_search", "")
    strand = _state().get("res_strand", "all")
    chromosome = _state().get("res_chr", "all")
    match_type = _state().get("res_type", "all")
    max_mm = int(_state().get("res_max_mm", 10))
    return [
        (rank, sc)
        for rank, sc in enumerate(analysis.scored, start=1)
        if _candidate_matches(sc, search, strand, chromosome,
                              match_type, max_mm)
    ]


def _result_row(rank: int, sc) -> dict:
    cand = sc.candidate
    return {
        "Rank": rank,
        "Score": round(sc.score, 1),
        "Type": "Exact" if cand.match_type == "exact" else "Near",
        "Location": f"{cand.chromosome}:{cand.start}-{cand.end}",
        "Strand": cand.strand,
        "Mismatches": cand.mismatches,
        "PAM": cand.pam,
        "Matched sequence": cand.matched_sequence,
    }


def _render_results() -> None:
    analysis = _state().get("analysis")
    if analysis is None:
        st.caption("Results will appear here after you run an analysis.")
        return

    n_exact = sum(1 for s in analysis.scored
                  if s.candidate.match_type == "exact")
    total = float((analysis.extra or {}).get("total_seconds",
                                             analysis.elapsed_seconds))
    with st.container(border=True):
        st.subheader("Results", icon=":material/table:")
        st.caption(
            f"{len(analysis.scored)} candidate matches · {n_exact} exact · "
            f"{_fmt_seconds(total)} · {analysis.processing_method} · "
            f"guide `{analysis.guide}` · PAM "
            f"{', '.join(analysis.pam_patterns)}")

        if not analysis.scored:
            st.warning(
                "No matches found with these settings. Try a different "
                "guide, relax the PAM or mismatch settings, or search "
                "both strands.")
            _render_export(analysis)
            return

        chromosomes = sorted({s.candidate.chromosome
                              for s in analysis.scored})
        f1, f2, f3, f4, f5 = st.columns([2, 1, 1, 1, 1])
        with f1:
            st.text_input("Search", placeholder="Sequence, PAM, location",
                          key="res_search")
        with f2:
            st.selectbox("Strand", ["all", "+", "-"], key="res_strand",
                         format_func=lambda s: "All strands" if s == "all"
                         else ("Forward (+)" if s == "+" else "Reverse (−)"))
        with f3:
            st.selectbox("Chromosome", ["all"] + chromosomes,
                         key="res_chr",
                         format_func=lambda s: "All" if s == "all" else s)
        with f4:
            st.selectbox("Match", ["all", "exact", "near"],
                         key="res_type",
                         format_func=lambda s: {"all": "All",
                                                "exact": "Exact",
                                                "near": "Near"}[s])
        with f5:
            st.slider("Mismatches", 0, 10, 10, key="res_max_mm")

        filtered = _filtered_scored(analysis)
        st.caption(f"Showing {len(filtered):,} of "
                   f"{len(analysis.scored):,} matches")

        table_col, detail_col = st.columns([1.5, 1], gap="large")
        rows = [_result_row(rank, sc) for rank, sc in filtered]
        with table_col:
            if rows:
                event = st.dataframe(
                    pd.DataFrame(rows),
                    hide_index=True,
                    height=360,
                    key="candidate_results",
                    on_select="rerun",
                    selection_mode="single-row",
                    column_config={
                        "Score": st.column_config.NumberColumn(
                            "Score", format="%.1f",
                            help="Experimental ranking score (0–100)."),
                        "Matched sequence": st.column_config.TextColumn(
                            "Matched sequence", width="large"),
                    },
                )
            else:
                event = None
                st.info("No candidates match the current filters. "
                        "Adjust the filters above.")

        with detail_col:
            _render_candidate_detail(analysis, filtered, event)

        _render_export(analysis)


def _render_candidate_detail(analysis, filtered, event) -> None:
    st.subheader("Candidate details", icon=":material/science:")
    if not filtered:
        return
    selected_rows = []
    if event is not None:
        selection = getattr(event, "selection", None)
        if selection is not None:
            selected_rows = list(getattr(selection, "rows", []) or [])
    sel_idx = selected_rows[0] if selected_rows else 0
    sel_idx = max(0, min(sel_idx, len(filtered) - 1))
    rank, sc = filtered[sel_idx]
    cand = sc.candidate
    view = candidate_view(cand, analysis.records)

    st.markdown(
        f"**Match {sel_idx + 1} of {len(filtered)}** · rank {rank} · "
        f"{strand_pill(cand.strand)}",
        unsafe_allow_html=True,
    )
    st.table({
        "Location": f"{cand.chromosome}:{cand.start}–{cand.end}",
        "Strand": "Forward (+)" if cand.strand == "+" else "Reverse (−)",
        "PAM": cand.pam,
        "Mismatches": str(cand.mismatches),
        "Match type": "Exact" if cand.match_type == "exact" else "Near",
        "Score": f"{sc.score:.1f} / 100",
    }, width="content")
    st.markdown(alignment_panel(view), unsafe_allow_html=True)
    st.write(_candidate_explanation(sc))
    with st.expander("Score breakdown and sequence details"):
        st.write(score_formula_text())
        st.json(score_breakdown(cand))
        st.table({
            "Guide": view.guide,
            "Matched sequence": view.matched_sequence or "n/a",
            "Plus-strand genomic sequence": view.genomic_sequence or "n/a",
            "PAM plus-strand footprint": view.pam_plus_sequence or "n/a",
            "PAM coordinates": f"{cand.pam_start}–{cand.pam_end}",
            "Mismatch positions": ", ".join(map(str, cand.mismatch_positions)) or "none",
            "Ambiguous positions": ", ".join(map(str, cand.ambiguous_positions)) or "none",
        }, width="content")


# ---------------------------------------------------------------------------
# Reports
# ---------------------------------------------------------------------------

def _report_stem(analysis) -> str:
    s = _state()
    if not s.get("report_stem"):
        stamp = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
        s["report_stem"] = (f"geneware_{Path(analysis.fasta_path).stem}_"
                            f"{analysis.guide}_{stamp}")
    return s["report_stem"]


def _generate_report(analysis, fmt: str) -> None:
    s = _state()
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    path = REPORT_DIR / f"{_report_stem(analysis)}.{fmt}"
    try:
        if fmt == "csv":
            write_csv(analysis, path)
        elif fmt == "json":
            write_json(analysis, path)
        elif fmt == "html":
            write_html(analysis, path)
        elif fmt == "pdf":
            write_pdf(analysis, path)
    except Exception as exc:  # noqa: BLE001 - report backends vary by install
        st.error(f"Could not create the {fmt.upper()} report: {exc}")
        return
    s.setdefault("report_paths", {})[fmt] = str(path)


def _render_export(analysis) -> None:
    with st.expander("Export report", icon=":material/download:",
                     key="export_report_expander"):
        st.caption("Reports are generated from this analysis only and "
                   "include the guide, PAM settings, genome, timings, and "
                   "ranked candidates.")
        with st.container(horizontal=True):
            for fmt in ("csv", "json", "html", "pdf"):
                if st.button(fmt.upper(), key=f"export_{fmt}"):
                    _generate_report(analysis, fmt)

    paths = _state().get("report_paths", {})
    ready = [(fmt, Path(path_str)) for fmt, path_str in paths.items()
             if Path(path_str).exists()]
    if ready:
        st.markdown("**Generated reports**")
        with st.container(horizontal=True):
            for fmt, path in ready:
                mime = {
                    "csv": "text/csv",
                    "json": "application/json",
                    "html": "text/html",
                    "pdf": "application/pdf",
                }[fmt]
                st.download_button(
                    f"Download {fmt.upper()}",
                    path.read_bytes(),
                    file_name=path.name,
                    mime=mime,
                    key=f"download_{fmt}",
                )
        html_path = paths.get("html")
        if html_path and Path(html_path).exists():
            with st.expander("Preview HTML report"):
                st.html(Path(html_path).read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# Workbench page
# ---------------------------------------------------------------------------

def _step_badge(label: str, state: str) -> None:
    color = {"done": "green", "active": "blue"}.get(state, "gray")
    st.badge(label, color=color)


def _render_stepper() -> None:
    genome_done = genome_loaded()
    analysis = _state().get("analysis")
    guide_state = "done" if genome_done and _state().get("guide_seq") \
        else ("active" if genome_done else "pending")
    analyze_state = "done" if analysis is not None \
        else ("active" if genome_done else "pending")
    result_state = "done" if analysis is not None and analysis.scored \
        else ("active" if analysis is not None else "pending")
    with st.container(horizontal=True):
        _step_badge("1 Genome", "done" if genome_done else "active")
        st.markdown("→")
        _step_badge("2 Guide", guide_state)
        st.markdown("→")
        _step_badge("3 Analyze", analyze_state)
        st.markdown("→")
        _step_badge("4 Results", result_state)
    st.space("small")


def page_workbench() -> None:
    st.title("CRISPR workbench", icon=":material/science:")
    st.caption("Load DNA, configure a guide, run the alignment engine, "
               "and inspect real candidate matches in one place.")
    _render_stepper()
    _render_genome_panel()
    if genome_loaded():
        _render_setup()
        _render_results()


# ---------------------------------------------------------------------------
# System information
# ---------------------------------------------------------------------------

def page_system_information() -> None:
    st.title("System information", icon=":material/memory:")
    st.caption("Diagnostics for support and advanced troubleshooting. "
               "None of this changes your analysis results.")

    with st.container(border=True):
        st.subheader("Processing backends")
        gpu = gpu_status()
        if gpu is None:
            st.write("**GPU probe:** failed —",
                     _state().get("gpu_error", "unknown error"))
        elif gpu.available:
            details = []
            if gpu.device_name:
                details.append(gpu.device_name)
            if gpu.compute_capability:
                details.append(f"CC {gpu.compute_capability}")
            if gpu.vram_total_mb:
                details.append(f"{gpu.vram_total_mb / 1024:.1f} GiB VRAM")
            st.write(f"**GPU:** available via {gpu.backend} — "
                     + (" · ".join(details) if details else "detected"))
        else:
            st.write(f"**GPU:** unavailable — {gpu.reason}")
        st.write("**Dask distributed:**",
                 "available" if dask_available() else "not installed")
        import platform
        import sys
        st.write(f"**Python:** {sys.version.split()[0]} · "
                 f"{platform.platform()}")
        st.write(f"**GeneWeaver:** v{__version__}")

    analysis = _state().get("analysis")
    if analysis is not None:
        with st.container(border=True):
            st.subheader("Last analysis")
            st.json({
                "backend": analysis.backend,
                "processing_method": analysis.processing_method,
                "elapsed_seconds": analysis.elapsed_seconds,
                "extra": analysis.extra,
                "scan_stats": analysis.stats.to_dict(),
                "score_summary": analysis.score_summary,
            })

    last_error = _state().get("last_error")
    if last_error:
        with st.expander("Last error details"):
            st.write(f"**{last_error.get('type', 'Error')}:** "
                     f"{last_error.get('message', '')}")
            st.code(last_error.get("traceback", ""))


def main() -> None:
    st.set_page_config(
        page_title="GeneWeaver — CRISPR workbench",
        page_icon=":material/science:",
        layout="wide",
        initial_sidebar_state="expanded",
    )
    st.markdown(_SEQUENCE_CSS, unsafe_allow_html=True)
    _init_state()
    with st.sidebar:
        st.title("GeneWeaver", icon=":material/science:")
        st.caption("CRISPR guide workbench")
        page = st.radio("View", PAGES, key="nav",
                        label_visibility="collapsed")
        st.space("small")
        if genome_loaded():
            stats = _state()["seq_stats"]
            st.markdown("**Genome**")
            st.caption(_state()["fasta_name"])
            st.caption(f"{_fmt_int(stats['record_count'])} sequences · "
                       f"{_fmt_int(stats['total_bases'])} bases")
        else:
            st.caption("No genome loaded")
        history = _state().get("analysis_history", [])
        if history:
            st.markdown("**Recent runs**")
            for item in reversed(history[-3:]):
                st.caption(
                    f"{item['time'][:19].replace('T', ' ')} · "
                    f"{item['matches']} matches · {item['method']}")
        st.caption(f"v{__version__} · experimental score")

    if page == "System information":
        page_system_information()
    else:
        page_workbench()


if __name__ == "__main__":
    main()

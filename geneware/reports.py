"""Report and export generation for GeneWeaver.

Exports are built exclusively from real :class:`AnalysisResult` data:

* ``write_csv``      — ranked candidate alignment table (UTF-8 CSV)
* ``write_json``     — full analysis summary including settings
* ``write_html``     — self-contained human-readable HTML report
                       (inline CSS, no external resources)
* ``write_pdf``      — printable PDF report via ReportLab

Every report embeds the analysis settings (FASTA filename, guide, PAM,
mismatch threshold, strands, backend/method), real timings, sequence
statistics, candidate details, and the experimental score explanation.
"""

from __future__ import annotations

import csv
import html
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING

from .alignment_view import alignment_segments, candidate_view
from .scoring import score_breakdown, score_formula_text

if TYPE_CHECKING:
    from .pipeline import AnalysisResult

CSV_FIELDS = [
    "fasta_filename", "target_name", "reference_accession", "guide_kind",
    "guide", "pam_patterns", "strands", "max_mismatches",
    "require_pam", "backend", "processing_method", "sequences_processed",
    "candidate_count", "matches_found", "scan_seconds", "preprocess_seconds",
    "total_seconds", "score_model",
    "rank", "score", "score_breakdown", "match_type",
    "chromosome", "start", "end", "pam_start", "pam_end", "strand",
    "mismatches", "mismatch_positions", "ambiguous_positions",
    "pam", "pam_compatible", "matched_sequence", "genomic_sequence",
    "analysis_date",
]


def _esc(s: object) -> str:
    return html.escape(str(s))


def _processing_method(analysis: "AnalysisResult") -> str:
    parts = [analysis.backend]
    extra = analysis.extra or {}
    for key in ("mode", "dask_backend"):
        value = extra.get(key)
        if value and str(value) not in parts:
            parts.append(str(value))
    gpu = extra.get("gpu")
    if isinstance(gpu, dict) and gpu.get("backend") and gpu["backend"] not in parts:
        parts.append(str(gpu["backend"]))
    return "/".join(parts)


def _sequences_processed(analysis: "AnalysisResult") -> int:
    stats = analysis.sequence_stats or {}
    value = stats.get("record_count")
    return int(value) if value is not None else len(analysis.records)


def _candidate_count(analysis: "AnalysisResult") -> int:
    return len(analysis.scored)


def _matches_found(analysis: "AnalysisResult") -> int:
    return int(analysis.stats.candidates_found)


def _seconds(analysis: "AnalysisResult", key: str, default: float) -> float:
    value = (analysis.extra or {}).get(key, default)
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _reference_info(analysis: "AnalysisResult") -> dict:
    extra = analysis.extra or {}
    ref = extra.get("reference") or {}
    return {
        "target_name": extra.get("display_name")
            or (f"{ref.get('name')} ({ref.get('accession')})"
                if ref.get("name") else Path(analysis.fasta_path).name),
        "reference_name": ref.get("name"),
        "reference_accession": ref.get("accession"),
        "reference_organism": ref.get("organism"),
        "guide_kind": extra.get("guide_kind"),
    }


_GUIDE_KIND_LABELS = {
    "documented": "documented guide (published)",
    "generated": "generated guide candidate (not experimentally validated)",
}


def _reference_rows(analysis: "AnalysisResult") -> list[tuple[str, str]]:
    """(label, escaped value) provenance rows for reports; empty when the
    analysis did not come from the built-in reference library."""
    info = _reference_info(analysis)
    rows: list[tuple[str, str]] = []
    if info["target_name"]:
        tn = info["target_name"]
        if tn != Path(analysis.fasta_path).name:
            rows.append(("Target name", f"<code>{_esc(tn)}</code>"))
    if info["reference_name"]:
        acc = info["reference_accession"] or ""
        rows.append(("Reference",
                     f"{_esc(info['reference_name'])}"
                     + (f" ({_esc(acc)})" if acc else "")))
        if info["reference_organism"]:
            rows.append(("Reference organism",
                         _esc(info["reference_organism"])))
    if info["guide_kind"] in _GUIDE_KIND_LABELS:
        rows.append(("Guide provenance", _esc(_GUIDE_KIND_LABELS[info["guide_kind"]])))
    return rows


def _csv_metadata(analysis: "AnalysisResult") -> dict[str, object]:
    info = _reference_info(analysis)
    return {
        "fasta_filename": Path(analysis.fasta_path).name,
        "target_name": info["target_name"],
        "reference_accession": info["reference_accession"] or "",
        "guide_kind": info["guide_kind"] or "",
        "guide": analysis.guide,
        "pam_patterns": ",".join(analysis.pam_patterns),
        "strands": ",".join(analysis.strands),
        "max_mismatches": analysis.max_mismatches,
        "require_pam": analysis.require_pam,
        "backend": analysis.backend,
        "processing_method": _processing_method(analysis),
        "sequences_processed": _sequences_processed(analysis),
        "candidate_count": _candidate_count(analysis),
        "matches_found": _matches_found(analysis),
        "scan_seconds": analysis.elapsed_seconds,
        "preprocess_seconds": _seconds(analysis, "preprocess_seconds", 0.0),
        "total_seconds": _seconds(
            analysis, "total_seconds", analysis.elapsed_seconds
        ),
        "score_model": "geneware-heuristic-v1 (experimental, not validated)",
        "analysis_date": datetime.now(timezone.utc).isoformat(
            timespec="seconds"),
    }


def write_csv(analysis: "AnalysisResult", path: str | Path) -> Path:
    """Write ranked candidates to CSV. Returns the written path."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    metadata = _csv_metadata(analysis)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
        writer.writeheader()
        for rank, sc in enumerate(analysis.scored, start=1):
            c = sc.candidate
            row = dict(metadata)
            row.update({
                "rank": rank,
                "score": f"{sc.score:.4f}",
                "score_breakdown": json.dumps(
                    score_breakdown(c), sort_keys=True
                ),
                "match_type": c.match_type,
                "chromosome": c.chromosome,
                "start": c.start,
                "end": c.end,
                "pam_start": c.pam_start,
                "pam_end": c.pam_end,
                "strand": c.strand,
                "mismatches": c.mismatches,
                "mismatch_positions": ";".join(map(str, c.mismatch_positions)),
                "ambiguous_positions": ";".join(map(str, c.ambiguous_positions)),
                "pam": c.pam,
                "pam_compatible": c.pam_compatible,
                "matched_sequence": c.matched_sequence,
                "genomic_sequence": c.genomic_sequence,
            })
            writer.writerow(row)
    return path


def write_json(analysis: "AnalysisResult", path: str | Path) -> Path:
    """Write the full analysis summary (settings + results) as JSON."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = analysis.analysis_dict()
    payload["processing_method"] = _processing_method(analysis)
    payload["analysis_date"] = datetime.now(timezone.utc).isoformat(
        timespec="seconds")
    payload["sequences_processed"] = _sequences_processed(analysis)
    payload["candidate_count"] = _candidate_count(analysis)
    payload["matches_found"] = _matches_found(analysis)
    payload["preprocess_seconds"] = _seconds(
        analysis, "preprocess_seconds", 0.0
    )
    payload["total_seconds"] = _seconds(
        analysis, "total_seconds", analysis.elapsed_seconds
    )
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return path


def _fmt_bytes(n: object) -> str:
    if not isinstance(n, int):
        return "n/a"
    for unit in ("B", "KiB", "MiB", "GiB"):
        if n < 1024 or unit == "GiB":
            return f"{n} B" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024
    return f"{n} B"


def _alignment_html(view) -> str:
    if not view.matched_sequence:
        return "<p><em>Sequence context unavailable for this candidate.</em></p>"
    seg = alignment_segments(view)
    guide_html = "".join(
        f'<span class="base">{_esc(s["guide"])}</span>' for s in seg
    )
    match_html = "".join(
        f'<span class="base {s["kind"]}">{_esc(s["matched"])}</span>'
        for s in seg
    )
    marker = "".join(
        "^" if s["kind"] == "mismatch" else "~" if s["kind"] == "ambiguous" else " "
        for s in seg
    )
    return (
        "<div class='alignment'><div class='aln-row'><span class='lbl'>guide   </span>"
        f"<code>{guide_html}</code></div>"
        "<div class='aln-row'><span class='lbl'>candidate</span>"
        f"<code>{match_html}</code></div>"
        f"<div class='aln-row marker'><code>{_esc(marker)}</code></div>"
        f"<div class='aln-row'><span class='lbl'>PAM      </span>"
        f"<code>{_esc(view.pam_sequence)}</code> "
        f"<span class='note-small'>(candidate strand; plus-strand footprint "
        f"{_esc(view.pam_plus_sequence) or 'n/a'})</span></div></div>"
    )


def _candidate_detail_html(analysis: "AnalysisResult", rank: int,
                           sc) -> str:
    c = sc.candidate
    view = candidate_view(c, analysis.records)
    breakdown = score_breakdown(c)
    bd = ", ".join(
        f"{k}={v}" for k, v in breakdown.items() if k != "score"
    )
    return f"""
<details class="cand">
<summary>#{rank} { _esc(c.chromosome) }:{c.start}-{c.end} {c.strand}
 score={sc.score:.1f} type={c.match_type}</summary>
<table class="meta">
<tr><td>Guide (5'→3')</td><td><code>{_esc(view.guide)}</code></td></tr>
<tr><td>Matched sequence</td><td><code>{_esc(view.matched_sequence) or 'n/a'}</code></td></tr>
<tr><td>Plus-strand genomic sequence</td><td><code>{_esc(view.genomic_sequence) or 'n/a'}</code></td></tr>
<tr><td>PAM (candidate strand)</td><td><code>{_esc(view.pam_sequence)}</code></td></tr>
<tr><td>PAM plus-strand footprint</td><td><code>{_esc(view.pam_plus_sequence) or 'n/a'}</code></td></tr>
<tr><td>Coordinates</td><td>{c.start}..{c.end} (0-based half-open); PAM {c.pam_start}..{c.pam_end}</td></tr>
<tr><td>Strand</td><td>{c.strand}</td></tr>
<tr><td>Mismatch count</td><td>{c.mismatches}</td></tr>
<tr><td>Mismatch positions</td><td>{_esc(';'.join(map(str, c.mismatch_positions)) or '-')}</td></tr>
<tr><td>Ambiguous positions</td><td>{_esc(';'.join(map(str, c.ambiguous_positions)) or '-')}</td></tr>
<tr><td>PAM compatible</td><td>{'yes' if c.pam_compatible else 'no'}</td></tr>
<tr><td>Experimental score</td><td>{sc.score:.4f}</td></tr>
<tr><td>Score breakdown</td><td><code>{_esc(bd)}</code></td></tr>
</table>
{_alignment_html(view)}
</details>"""


def write_html(analysis: "AnalysisResult", path: str | Path) -> Path:
    """Write a self-contained HTML report (no external assets)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    a = analysis
    rows = []
    details = []
    for rank, sc in enumerate(a.scored, start=1):
        c = sc.candidate
        view = candidate_view(c, a.records)
        rows.append(
            "<tr>"
            f"<td>{rank}</td><td>{sc.score:.1f}</td>"
            f"<td>{_esc(c.match_type)}</td>"
            f"<td>{_esc(c.chromosome)}</td>"
            f"<td>{c.start}</td><td>{c.end}</td>"
            f"<td>{_esc(str(c.pam_start))}..{c.pam_end}</td>"
            f"<td>{c.strand}</td><td>{c.mismatches}</td>"
            f"<td>{_esc(';'.join(map(str, c.mismatch_positions)) or '-')}</td>"
            f"<td>{_esc(';'.join(map(str, c.ambiguous_positions)) or '-')}</td>"
            f"<td>{_esc(c.pam)}</td>"
            f"<td>{'yes' if c.pam_compatible else 'no'}</td>"
            f"<td><code>{_esc(view.matched_sequence) or 'n/a'}</code></td>"
            f"<td><code>{_esc(view.genomic_sequence) or 'n/a'}</code></td>"
            "</tr>"
        )
        details.append(_candidate_detail_html(a, rank, sc))
    table = (
        "<table><thead><tr>"
        "<th>#</th><th>Score</th><th>Type</th><th>Chr</th><th>Start</th>"
        "<th>End</th><th>PAM coords</th><th>Strand</th><th>MM</th>"
        "<th>MM pos</th><th>Ambig pos</th><th>PAM</th><th>PAM ok</th>"
        "<th>Matched</th><th>Genomic</th>"
        "</tr></thead><tbody>" + "".join(rows)
        + ("</tbody></table>" if rows else
           "<tr><td colspan=\"15\"><em>No candidates found.</em></td></tr>"
           "</tbody></table>")
    )

    sstats = a.sequence_stats
    scan = a.stats.to_dict()
    summ = a.score_summary
    extra_rows = "".join(
        f"<tr><td>{_esc(k)}</td><td><code>{_esc(v)}</code></td></tr>"
        for k, v in sorted(a.extra.items())
    )
    preprocess = _seconds(a, "preprocess_seconds", 0.0)
    total = _seconds(a, "total_seconds", a.elapsed_seconds)

    doc = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>GeneWeaver Analysis Report</title>
<style>
body {{ font-family: Segoe UI, Arial, sans-serif; margin: 2rem; color: #1c2430; }}
h1 {{ color: #1f4e79; }} h2 {{ color: #2e75b6; margin-top: 1.6rem; }}
table {{ border-collapse: collapse; width: 100%; margin: .6rem 0; }}
th, td {{ border: 1px solid #b9c6d8; padding: .3rem .5rem; font-size: .85rem; }}
th {{ background: #dce6f2; text-align: left; }}
tr:nth-child(even) td {{ background: #f4f7fb; }}
.meta td:first-child {{ font-weight: 600; width: 16rem; }}
.note {{ background: #fff4e5; border: 1px solid #e0a458; padding: .6rem .8rem;
        border-radius: 4px; }}
code {{ background: #eef1f5; padding: 0 .25rem; overflow-wrap: anywhere; }}
.cand {{ margin: .5rem 0; border: 1px solid #c7d3e3; padding: .5rem .7rem;
        border-radius: 4px; }}
.alignment {{ margin-top: .5rem; font-family: Consolas, monospace; }}
.aln-row {{ white-space: pre-wrap; }}
.lbl {{ color: #51606f; }}
.match {{ color: #1e7b34; font-weight: bold; }}
.mismatch {{ color: #b42318; font-weight: bold; text-decoration: underline; }}
.ambiguous {{ color: #b54708; font-weight: bold; }}
.marker {{ color: #b42318; }}
.note-small {{ color: #667085; font-family: Segoe UI, Arial, sans-serif; }}
</style></head><body>
<h1>GeneWeaver — CRISPR Alignment Report</h1>
<p class="note"><strong>Experimental tool.</strong> The score column uses an
internally designed heuristic ranking score; it is <em>not</em> a validated
biological off-target prediction and does not prove that a CRISPR mutation
will occur.</p>

<h2>Analysis settings</h2>
<table class="meta">
<tr><td>FASTA filename</td><td><code>{_esc(Path(a.fasta_path).name)}</code></td></tr>
{''.join(
    f'<tr><td>{label}</td><td>{value}</td></tr>'
    for label, value in _reference_rows(a)
)}
<tr><td>FASTA path</td><td><code>{_esc(a.fasta_path)}</code></td></tr>
<tr><td>Guide (5'→3')</td><td><code>{_esc(a.guide)}</code></td></tr>
<tr><td>PAM patterns</td><td><code>{_esc(', '.join(a.pam_patterns))}</code></td></tr>
<tr><td>Strands</td><td><code>{_esc(','.join(a.strands))}</code></td></tr>
<tr><td>Max mismatches</td><td>{a.max_mismatches}</td></tr>
<tr><td>Require PAM</td><td>{a.require_pam}</td></tr>
<tr><td>Backend</td><td><code>{_esc(a.backend)}</code></td></tr>
<tr><td>Processing method</td><td><code>{_esc(_processing_method(a))}</code></td></tr>
<tr><td>Preprocess / scan / total time</td><td>{preprocess:.6f} s / {a.elapsed_seconds:.6f} s / {total:.6f} s</td></tr>
<tr><td>Sequences processed</td><td>{_sequences_processed(a):,}</td></tr>
<tr><td>Candidate matches exported</td><td>{len(a.scored):,}</td></tr>
<tr><td>Matches found before export</td><td>{_matches_found(a):,}</td></tr>
<tr><td>Report generated</td><td>{datetime.now(timezone.utc):%Y-%m-%d %H:%M UTC}</td></tr>
</table>

<h2>Score model</h2>
<p><code>{_esc(score_formula_text())}</code></p>
<table class="meta">
<tr><td>Count</td><td>{summ.get('count')}</td></tr>
<tr><td>Mean score</td><td>{summ.get('mean_score')}</td></tr>
<tr><td>Min / Max score</td><td>{summ.get('min_score')} / {summ.get('max_score')}</td></tr>
<tr><td>Perfect scores (100)</td><td>{summ.get('perfect_matches')}</td></tr>
</table>

<h2>Sequence statistics</h2>
<table class="meta">
<tr><td>Records</td><td>{sstats.get('record_count')}</td></tr>
<tr><td>Total bases</td><td>{sstats.get('total_bases'):,}</td></tr>
<tr><td>GC %</td><td>{sstats.get('gc_percent')}%</td></tr>
<tr><td>Ambiguous bases</td><td>{sstats.get('ambiguous_count'):,}</td></tr>
</table>

<h2>Scan statistics</h2>
<table class="meta">
<tr><td>Bases processed</td><td>{scan.get('bases_processed'):,}</td></tr>
<tr><td>Windows evaluated</td><td>{scan.get('windows_evaluated'):,}</td></tr>
<tr><td>Chunks scanned</td><td>{scan.get('chunks_scanned'):,}</td></tr>
<tr><td>Candidates (deduplicated)</td><td>{scan.get('candidates_found'):,}</td></tr>
</table>

<h2>Backend details</h2>
<table class="meta">{extra_rows or '<tr><td colspan="2"><em>none</em></td></tr>'}</table>

<h2>Candidates ({len(a.scored)})</h2>
{table}

<h2>Candidate details and alignments</h2>
{''.join(details) if details else '<p><em>No candidates found.</em></p>'}

<p><small>Generated by GeneWeaver. Coordinates are 0-based half-open
[start, end) on the plus strand of each FASTA record; PAM coordinates are
the plus-strand footprint. Score model: geneware-heuristic-v1
(experimental, not a validated biological prediction).</small></p>
</body></html>"""

    path.write_text(doc, encoding="utf-8")
    return path


def _fmt_time(analysis: "AnalysisResult") -> str:
    sec = (analysis.extra or {}).get("total_seconds") or analysis.elapsed_seconds
    try:
        sec = float(sec)
    except (TypeError, ValueError):
        sec = 0.0
    if sec < 1:
        return f"{sec * 1000:.0f} ms"
    if sec < 60:
        return f"{sec:.2f} s"
    return f"{int(sec // 60)}m {sec % 60:.0f}s"


def _pdf_styles():
    from reportlab.lib.colors import HexColor
    from reportlab.lib.styles import ParagraphStyle

    ink = HexColor("#1b1f2a")
    soft = HexColor("#5b6b66")
    teal_dark = HexColor("#115e59")
    small = ParagraphStyle(
        "PdfSmall", fontName="Helvetica", fontSize=9, leading=12,
        textColor=ink, spaceAfter=4,
    )
    mono = ParagraphStyle(
        "PdfMono", fontName="Helvetica", fontSize=8.5, leading=11.5,
        textColor=ink, spaceAfter=4,
    )
    h1 = ParagraphStyle("PdfH1", fontName="Helvetica-Bold", fontSize=15,
                        leading=19, textColor=teal_dark, spaceBefore=16,
                        spaceAfter=8)
    h2 = ParagraphStyle("PdfH2", fontName="Helvetica-Bold", fontSize=11.5,
                        leading=15, textColor=ink, spaceBefore=10,
                        spaceAfter=5)
    return small, mono, h1, h2


def _pdf_alignment(view, small, mono) -> "object":
    """Guide/target/PAM alignment with per-base colour coding."""
    from reportlab.platypus import Paragraph

    if not view.matched_sequence:
        return Paragraph("<i>Sequence context unavailable for this "
                         "candidate.</i>", small)
    seg = alignment_segments(view)
    base_colors = {
        "A": "#1e7b34", "C": "#1d4ed8", "G": "#b45309", "T": "#b91c1c",
        "U": "#b91c1c",
    }

    def span(ch: str, color: str, bold: bool = False) -> str:
        inner = f"<b>{_esc(ch)}</b>" if bold else _esc(ch)
        return (f'<font face="Courier" size="8" color="{color}">'
                f"{inner}</font>")

    guide_html = "".join(
        span(s["guide"], base_colors.get(s["guide"].upper(), "#1f2937"))
        for s in seg
    )
    match_parts = []
    for s in seg:
        ch = s["matched"]
        if s["kind"] == "mismatch":
            match_parts.append(span(ch, "#b42318", bold=True))
        elif s["kind"] == "ambiguous":
            match_parts.append(span(ch, "#b54708", bold=True))
        else:
            match_parts.append(span(ch, base_colors.get(ch.upper(), "#1f2937")))
    match_html = "".join(match_parts)
    marker = "".join(
        "^" if s["kind"] == "mismatch" else "~" if s["kind"] == "ambiguous"
        else " "
        for s in seg
    )
    pam_html = (
        '<font face="Courier" size="8" color="#0e7490">'
        + _esc(view.pam_sequence) + "</font>"
        if view.pam_sequence else ""
    )
    body = (
        f"<b>guide 5'->3'</b>&nbsp;&nbsp;{guide_html}<br/>"
        f"<b>target&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;</b>&nbsp;&nbsp;{match_html}<br/>"
        f'<font face="Courier" color="#b42318">{_esc(marker)}</font><br/>'
    )
    if pam_html:
        body += (
            f"<b>PAM&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;</b>&nbsp;&nbsp;"
            f"{pam_html} "
            f"<font size='7' color='#667085'>(plus-strand footprint: "
            f"{_esc(view.pam_plus_sequence) or 'n/a'})</font><br/>"
        )
    body += (
        "<font size='7' color='#667085'>green/blue/amber/red = A/C/G/T · "
        "red bold = mismatch · orange = ambiguous IUPAC · teal = PAM</font>"
    )
    return Paragraph(body, mono)


def _strand_breakdown(analysis: "AnalysisResult") -> dict[str, dict[str, int]]:
    """Real per-strand counts: total, exact, mismatched, PAM-compatible."""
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


def _mismatch_histogram(analysis: "AnalysisResult") -> dict[int, int]:
    hist: dict[int, int] = {}
    for sc in analysis.scored:
        m = sc.candidate.mismatches
        hist[m] = hist.get(m, 0) + 1
    return dict(sorted(hist.items()))


def _position_histogram(analysis: "AnalysisResult", bins: int = 24) -> list[int]:
    """Candidate counts per equal-width position bin (real coordinates)."""
    max_end = max((sc.candidate.end for sc in analysis.scored), default=0)
    if max_end <= 0:
        return [0] * bins
    out = [0] * bins
    for sc in analysis.scored:
        idx = min(bins - 1, int(sc.candidate.start / max_end * bins))
        out[idx] += 1
    return out


def _pdf_bar_chart(title: str, labels: list[str], values: list[float],
                   colors: list[str] | None = None) -> "object":
    """Simple vector bar chart for PDF reports (real values only)."""
    from reportlab.graphics.shapes import Drawing, Line, Rect, String
    from reportlab.lib import colors as rl_colors

    width, height = 500.0, 150.0
    left, right, top, bottom = 46.0, 10.0, 26.0, 30.0
    plot_w = width - left - right
    plot_h = height - top - bottom
    max_v = max(values) if values else 0
    if max_v <= 0:
        max_v = 1
    n = len(values)
    slot = plot_w / max(n, 1)
    bar_w = max(4.0, slot * 0.62)
    d = Drawing(width, height)
    d.add(String(0, height - 14, title, fontName="Helvetica-Bold",
                 fontSize=9, fillColor=rl_colors.HexColor("#1b1f2a")))
    d.add(Line(left, bottom, left, bottom + plot_h, strokeColor=rl_colors.HexColor("#9fb0c8"), strokeWidth=0.7))
    d.add(Line(left, bottom, left + plot_w, bottom, strokeColor=rl_colors.HexColor("#9fb0c8"), strokeWidth=0.7))
    palette = colors or [rl_colors.HexColor("#14b8a6"), rl_colors.HexColor("#8b5cf6"), rl_colors.HexColor("#f59e0b"), rl_colors.HexColor("#38bdf8")]
    for i, (label, value) in enumerate(zip(labels, values, strict=False)):
        h = (float(value) / max_v) * plot_h
        x = left + i * slot + (slot - bar_w) / 2
        y = bottom
        fill = palette[i % len(palette)]
        d.add(Rect(x, y, bar_w, max(h, 0.8), fillColor=fill, strokeColor=rl_colors.HexColor("#0f766e"), strokeWidth=0.4))
        d.add(String(x + bar_w / 2, y + h + 3, f"{int(value):,}", fontName="Helvetica", fontSize=6.5,
                     fillColor=rl_colors.HexColor("#1b1f2a"), textAnchor="middle"))
        d.add(String(x + bar_w / 2, bottom - 8, str(label)[:10], fontName="Helvetica", fontSize=6,
                     fillColor=rl_colors.HexColor("#5b6b66"), textAnchor="middle"))
    return d


def _kv_table(rows: list[list[str]], label_w, value_w, colors_mod) -> "object":
    from reportlab.platypus import Table, TableStyle

    band, line = colors_mod
    tbl = Table(rows, colWidths=[label_w, value_w])
    tbl.setStyle(TableStyle([
        ("GRID", (0, 0), (-1, -1), 0.4, line),
        ("BACKGROUND", (0, 0), (0, -1), band),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
        ("LEFTPADDING", (0, 0), (-1, -1), 7),
        ("RIGHTPADDING", (0, 0), (-1, -1), 7),
    ]))
    return tbl


def write_pdf(analysis: "AnalysisResult", path: str | Path) -> Path:
    """Write a professionally formatted PDF report (real data only)."""
    try:
        from reportlab.lib import colors
        from reportlab.lib.pagesizes import letter
        from reportlab.lib.styles import ParagraphStyle
        from reportlab.lib.units import inch
        from reportlab.platypus import (
            Paragraph,
            SimpleDocTemplate,
            Spacer,
            Table,
            TableStyle,
        )
    except ImportError as exc:  # pragma: no cover - depends on env
        raise RuntimeError(
            "PDF export requires ReportLab: pip install reportlab"
        ) from exc

    small, mono, h1, h2 = _pdf_styles()

    TEAL = colors.HexColor("#0f766e")
    INK = colors.HexColor("#1b1f2a")
    SOFT = colors.HexColor("#5b6b66")
    LINE = colors.HexColor("#d8e2dd")
    BAND = colors.HexColor("#f2f7f4")
    WARN_BG = colors.HexColor("#fff7ed")
    WARN_LINE = colors.HexColor("#fdba74")

    def P(text: object, style=None) -> Paragraph:
        return Paragraph(
            str(text).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace("\n", "<br/>"),
            style or small,
        )

    def PM(text: object, style=None) -> Paragraph:
        """Paragraph for strings that already contain reportlab markup;
        interpolated data must be escaped with _esc() at the call site."""
        return Paragraph(str(text).replace("\n", "<br/>"), style or small)

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7.5)
        canvas.setFillColor(SOFT)
        canvas.drawString(0.9 * inch, 0.55 * inch,
                          "GeneWeaver — CRISPR binding-site analysis · "
                          "heuristic ranking, not a validated prediction")
        canvas.drawRightString(7.6 * inch, 0.55 * inch, f"page {doc.page}")
        canvas.restoreState()

    a = analysis
    fasta_name = _reference_info(a)["target_name"]
    sstats = a.sequence_stats or {}
    scan = a.stats.to_dict()
    summ = a.score_summary or {}
    extra = a.extra or {}
    preprocess = _seconds(a, "preprocess_seconds", 0.0)
    total = _seconds(a, "total_seconds", a.elapsed_seconds)
    strands = _strand_breakdown(a)
    hist = _mismatch_histogram(a)
    exact = sum(1 for sc in a.scored if sc.candidate.mismatches == 0)
    mm_any = len(a.scored) - exact
    pam_ok = sum(1 for sc in a.scored if sc.candidate.pam_compatible)
    n_plus = strands["+"]["total"]
    n_minus = strands["-"]["total"]

    story: list = []

    # ---------------- cover / title page ----------------
    stat_label = ParagraphStyle(
        "StatLabel", fontName="Helvetica-Bold", fontSize=8, leading=10,
        textColor=SOFT,
    )
    story += [
        Spacer(1, 1.4 * inch),
        Paragraph("GeneWeaver", ParagraphStyle(
            "CoverTitle", fontName="Helvetica-Bold", fontSize=30,
            leading=34, textColor=TEAL)),
        Spacer(1, 6),
        Paragraph("CRISPR Guide Binding-Site Analysis Report", ParagraphStyle(
            "CoverSub", fontName="Helvetica", fontSize=13, leading=18,
            textColor=SOFT)),
        Spacer(1, 22),
        Table(
            [[PM(f"<b>Target</b><br/>{_esc(fasta_name)}"),
              PM("<b>Guide (5'->3')</b><br/>"
                f"<font face='Courier'>{_esc(a.guide)}</font>"),
              PM(f"<b>Generated</b><br/>"
                f"{datetime.now(timezone.utc):%Y-%m-%d %H:%M UTC}")]],
            colWidths=[2.3 * inch, 2.6 * inch, 2.0 * inch],
            style=TableStyle([
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LINEAFTER", (0, 0), (-2, -1), 0.5, LINE),
                ("TOPPADDING", (0, 0), (-1, -1), 10),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 10),
            ]),
        ),
        Spacer(1, 26),
        Table(
            [[
                PM(f"{(scan.get('bases_processed') or sstats.get('total_bases') or 0):,}<br/>bases analyzed", stat_label),
                PM(f"{len(a.scored):,}<br/>candidate sites", stat_label),
                PM(f"{exact:,}<br/>exact matches", stat_label),
                PM(f"{mm_any:,}<br/>with mismatches", stat_label),
                PM(f"{pam_ok:,}<br/>PAM-compatible", stat_label),
                PM(f"{_fmt_time(a)}<br/>analysis time", stat_label),
            ]],
            colWidths=[1.15 * inch] * 6,
            style=TableStyle([
                ("BACKGROUND", (0, 0), (-1, -1), BAND),
                ("BOX", (0, 0), (-1, -1), 0.6, LINE),
                ("INNERGRID", (0, 0), (-1, -1), 0.4, LINE),
                ("TOPPADDING", (0, 0), (-1, -1), 10),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 10),
            ]),
        ),
        Spacer(1, 22),
        Table(
            [[PM(
                "<b>Interpretation notice.</b> Candidate sites are computed "
                "protospacer matches ranked by the internal "
                "<i>geneware-heuristic-v1</i> scoring model. They are "
                "computational predictions only — not confirmed off-target "
                "edits and not a medically validated biological forecast. "
                "Experimental validation is required before any conclusion "
                "about CRISPR activity.",
                ParagraphStyle("Notice", fontName="Helvetica", fontSize=9,
                               leading=13, textColor=INK),
            )]],
            colWidths=[6.9 * inch],
            style=TableStyle([
                ("BACKGROUND", (0, 0), (-1, -1), WARN_BG),
                ("BOX", (0, 0), (-1, -1), 0.8, WARN_LINE),
                ("TOPPADDING", (0, 0), (-1, -1), 10),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 10),
                ("LEFTPADDING", (0, 0), (-1, -1), 12),
                ("RIGHTPADDING", (0, 0), (-1, -1), 12),
            ]),
        ),
    ]

    # ---------------- 1. analysis overview ----------------
    story += [
        P("1. Analysis overview", h1),
        PM(
            f"GeneWeaver scanned <b>{_esc(fasta_name)}</b> for candidate "
            f"binding sites of guide "
            f"<font face='Courier'>{_esc(a.guide)}</font> "
            f"on the {' and '.join(a.strands)} strand"
            f", allowing up to {a.max_mismatches} mismatch"
            f"{'' if a.max_mismatches == 1 else 'es'} per protospacer"
            f"{' with a required PAM motif' if a.require_pam else ''}. "
            f"{len(a.scored):,} candidate site"
            f"{'' if len(a.scored) == 1 else 's'} met the criteria.",
        ),
    ]

    # ---------------- 2. input & settings ----------------
    meta_rows = [
        ["Target sequence", f"{fasta_name} ({a.fasta_path})"],
    ]
    ref_info = _reference_info(a)
    if ref_info["target_name"] and ref_info["target_name"] != fasta_name:
        meta_rows.append(["Target name", ref_info["target_name"]])
    if ref_info["reference_name"]:
        acc = ref_info["reference_accession"] or ""
        meta_rows.append(
            ["Reference", f"{ref_info['reference_name']} ({acc})"
             if acc else ref_info["reference_name"]])
        if ref_info["reference_organism"]:
            meta_rows.append(
                ["Reference organism", ref_info["reference_organism"]])
    if ref_info["guide_kind"] in _GUIDE_KIND_LABELS:
        meta_rows.append(
            ["Guide provenance", _GUIDE_KIND_LABELS[ref_info["guide_kind"]]])
    meta_rows += [
        ["Target records", f"{sstats.get('record_count', len(a.records)):,}"],
        ["Total bases", f"{sstats.get('total_bases', 0):,}"],
        ["GC content", f"{sstats.get('gc_percent', 0)}%"],
        ["Ambiguous bases", f"{sstats.get('ambiguous_count', 0):,}"],
        ["Guide RNA (5'->3')", a.guide],
        ["PAM patterns", ", ".join(a.pam_patterns)],
        ["Strands searched", ", ".join(a.strands)],
        ["Max mismatches", str(a.max_mismatches)],
        ["PAM required", "yes" if a.require_pam else "no"],
        ["Backend", a.backend],
        ["Processing method", _processing_method(a)],
        ["Analysis date (UTC)",
         f"{datetime.now(timezone.utc):%Y-%m-%d %H:%M:%S}"],
    ]
    story += [
        P("2. Input sequence & analysis settings", h1),
        _kv_table([[P(k, stat_label), P(v)] for k, v in meta_rows],
                  1.7 * inch, 5.2 * inch, (BAND, LINE)),
    ]

    # ---------------- 3. summary ----------------
    summ_rows = [
        ["Bases processed", f"{scan.get('bases_processed', 0):,}"],
        ["Alignment windows evaluated",
         f"{scan.get('windows_evaluated', 0):,}"],
        ["Chunks scanned", f"{scan.get('chunks_scanned', 0):,}"],
        ["Candidate sites (deduplicated)",
         f"{scan.get('candidates_found', 0):,}"],
        ["Candidates exported", f"{len(a.scored):,}"],
        ["Exact matches (0 mismatches)", f"{exact:,}"],
        ["Matches with mismatches", f"{mm_any:,}"],
        ["PAM-compatible sites", f"{pam_ok:,} of {len(a.scored):,}"],
        ["Forward-strand sites", f"{n_plus:,}"],
        ["Reverse-strand sites", f"{n_minus:,}"],
        ["Preprocess time", f"{preprocess:.3f} s"],
        ["Scan time", f"{a.elapsed_seconds:.3f} s"],
        ["Total time", f"{total:.3f} s"],
        ["Mean score", f"{summ.get('mean_score', 'n/a')}"],
        ["Score range",
         f"{summ.get('min_score', 'n/a')} – {summ.get('max_score', 'n/a')}"],
        ["Perfect scores (100)", f"{summ.get('perfect_matches', 0):,}"],
    ]
    story += [
        P("3. Analysis summary", h1),
        _kv_table([[P(k, stat_label), P(v)] for k, v in summ_rows],
                  2.6 * inch, 4.3 * inch, (BAND, LINE)),
        Spacer(1, 8),
        P("3a. Strand comparison", h2),
    ]
    strand_tbl = Table(
        [["Strand", "Sites", "Exact", "With mismatches", "PAM-compatible"]]
        + [[
            "+ (forward)" if s == "+" else "- (reverse)",
            f"{strands[s]['total']:,}",
            f"{strands[s]['exact']:,}",
            f"{strands[s]['mm']:,}",
            f"{strands[s]['pam_ok']:,}",
        ] for s in ("+", "-")],
        colWidths=[1.5 * inch, 1.1 * inch, 1.1 * inch, 1.5 * inch,
                   1.7 * inch],
    )
    strand_tbl.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), TEAL),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 8.5),
        ("GRID", (0, 0), (-1, -1), 0.4, LINE),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, BAND]),
        ("TOPPADDING", (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
    ]))
    story.append(strand_tbl)
    story += [
        Spacer(1, 8),
        _pdf_bar_chart(
            "Strand comparison — candidate sites",
            ["Forward +", "Reverse -"],
            [n_plus, n_minus],
            [TEAL, colors.HexColor("#8b5cf6")],
        ),
    ]
    if hist:
        hist_txt = ", ".join(f"{m} mm: {n:,}" for m, n in hist.items())
        story += [
            Spacer(1, 8),
            P(f"3b. Mismatch distribution — {hist_txt}", small),
            _pdf_bar_chart(
                "Mismatch distribution",
                [f"{m} mm" for m in hist],
                [hist[m] for m in hist],
                [colors.HexColor("#f59e0b")],
            ),
        ]
    pos_hist = _position_histogram(a)
    if any(pos_hist):
        story += [
            Spacer(1, 8),
            P("3c. Candidate distribution across target position "
              "(24 equal-width bins; positions are relative to the supplied "
              "sequence/record).", small),
            _pdf_bar_chart(
                "Candidate sites by position bin",
                [str(i + 1) for i in range(len(pos_hist))],
                pos_hist,
                [TEAL],
            ),
        ]

    # ---------------- 4. candidate findings table ----------------
    story += [P("4. Candidate binding-site findings", h1)]
    table_rows = [[
        "#", "Location", "Strand", "MM", "MM pos", "PAM", "PAM ok",
        "Score", "Type",
    ]]
    MAX_TABLE_ROWS = 500
    for rank, sc in enumerate(a.scored[:MAX_TABLE_ROWS], start=1):
        c = sc.candidate
        table_rows.append([
            str(rank), f"{c.chromosome}:{c.start}-{c.end}", c.strand,
            str(c.mismatches),
            ";".join(map(str, c.mismatch_positions)) or "-",
            c.pam or "-", "yes" if c.pam_compatible else "no",
            f"{sc.score:.1f}", c.match_type,
        ])
    if len(table_rows) == 1:
        table_rows.append(["-", "No candidate sites found", "-", "-", "-",
                           "-", "-", "-", "-"])
    cand_tbl = Table(table_rows, repeatRows=1, colWidths=[
        0.35 * inch, 1.9 * inch, 0.55 * inch, 0.4 * inch, 0.9 * inch,
        0.5 * inch, 0.55 * inch, 0.6 * inch, 0.8 * inch,
    ])
    cand_tbl.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), TEAL),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 7.5),
        ("GRID", (0, 0), (-1, -1), 0.3, LINE),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, BAND]),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 3),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
    ]))
    story.append(cand_tbl)
    if len(a.scored) > MAX_TABLE_ROWS:
        story += [PM(
            f"<i>Table shows the top {MAX_TABLE_ROWS:,} of "
            f"{len(a.scored):,} candidates; export CSV/JSON for the full "
            "set.</i>", small,
        )]

    # ---------------- 5. per-candidate detail ----------------
    MAX_DETAILS = 40
    detail_scored = a.scored[:MAX_DETAILS]
    if detail_scored:
        story += [
            P("5. Candidate details & alignments", h1),
            P(f"Showing detailed alignments for the top "
              f"{len(detail_scored)} ranked candidates.", small),
        ]
        for rank, sc in enumerate(detail_scored, start=1):
            c = sc.candidate
            view = candidate_view(c, a.records)
            story += [
                P(f"Candidate #{rank} — {c.chromosome}:{c.start}–{c.end} "
                  f"({c.strand} strand)", h2),
                PM(
                    f"Score {sc.score:.1f} · {c.match_type} · "
                    f"{c.mismatches} mismatch"
                    f"{'' if c.mismatches == 1 else 'es'}"
                    + (f" at positions "
                       f"{', '.join(map(str, c.mismatch_positions))}"
                       if c.mismatch_positions else "")
                    + f" · PAM "
                      f"<font face='Courier'>{_esc(view.pam_sequence)}</font> "
                    f"({'compatible' if c.pam_compatible else 'INCOMPATIBLE'})"
                    f" · PAM footprint {view.pam_plus_sequence or 'n/a'}"
                ),
                _pdf_alignment(view, small, mono),
                Spacer(1, 6),
            ]
        if len(a.scored) > MAX_DETAILS:
            story += [PM(
                f"<i>Detailed alignments shown for the top {MAX_DETAILS} of "
                f"{len(a.scored):,} candidates.</i>", small,
            )]

    # ---------------- 6. performance & backend ----------------
    story += [
        P("6. Performance summary", h1),
        PM(
            f"Backend <b>{_esc(a.backend)}</b> · processing method "
            f"<b>{_esc(_processing_method(a))}</b> · preprocess "
            f"{preprocess:.3f} s · scan {a.elapsed_seconds:.3f} s · "
            f"total {total:.3f} s.",
        ),
    ]
    gpu = extra.get("gpu")
    if isinstance(gpu, dict):
        story += [P(
            "GPU detail: " + (", ".join(
                f"{k}={v}" for k, v in gpu.items() if v is not None
            ) or "none recorded"),
            small,
        )]

    # ---------------- 7. limitations ----------------
    story += [
        P("7. Limitations & interpretation", h1),
        PM(
            "- Scores come from <i>geneware-heuristic-v1</i>, an internally "
            "designed ranking heuristic — not a calibrated biological "
            "model. Higher scores indicate closer sequence similarity to "
            "the guide under this heuristic only.<br/>"
            "- A candidate site is a sequence-level match; it does not prove "
            "that the nuclease will bind, cut, or edit that locus in cells. "
            "Chromatin accessibility, guide expression, DNA repair and cell "
            "type all influence real off-target activity.<br/>"
            "- IUPAC ambiguity codes in the target are reported separately "
            "and are compatible with multiple guide bases.<br/>"
            "- Coordinates are 0-based, half-open [start, end) on the plus "
            "strand of each FASTA record; PAM coordinates are the "
            "plus-strand footprint.<br/>"
            "- For pasted (unreferenced) sequences, 'chromosome' fields "
            "identify the input record name, not a genomic coordinate "
            "system."
        ),
        Spacer(1, 10),
        P("Generated by GeneWeaver · all values measured from the completed "
          "analysis run.", small),
    ]

    doc = SimpleDocTemplate(
        str(path), pagesize=letter,
        leftMargin=0.9 * inch, rightMargin=0.9 * inch,
        topMargin=0.8 * inch, bottomMargin=0.9 * inch,
        title="GeneWeaver CRISPR Analysis Report",
        author="GeneWeaver",
    )
    doc.build(story, onFirstPage=footer, onLaterPages=footer)
    return path


def write_report_bundle(
    analysis: "AnalysisResult",
    out_dir: str | Path,
    stem: str = "geneware_report",
) -> dict[str, Path]:
    """Write CSV + JSON + HTML + PDF into ``out_dir``."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return {
        "csv": write_csv(analysis, out_dir / f"{stem}.csv"),
        "json": write_json(analysis, out_dir / f"{stem}.json"),
        "html": write_html(analysis, out_dir / f"{stem}.html"),
        "pdf": write_pdf(analysis, out_dir / f"{stem}.pdf"),
    }

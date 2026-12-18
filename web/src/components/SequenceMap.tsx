import { useEffect, useMemo, useRef, useState } from "react";
import {
  CandidateRow, PamSite, ScanDiagnostics, api, fmtInt,
} from "../api";
import { Btn } from "./ui";

/**
 * Interactive sequence map: per-record canvas showing a coordinate
 * ruler, forward/reverse scan lanes, measured PAM-compatible regions,
 * candidate footprints, and the actual nucleotide sequence (letters
 * when zoomed in, per-column composition mosaic otherwise).
 *
 * All overlays come from real scan output: candidates from the results
 * payload and PAM-compatible windows from scan diagnostics.
 */

const CANVAS_W = 1320;
const CANVAS_H = 150;
const RULER_H = 20;
const LANE_Y = 28;
const LANE_H = 16;
const SEQ_Y = 58;
const SEQ_H = 50;
const FETCH_CHUNK = 10_000;
const MAX_FETCH_BASES = 120_000;

const BASE_COLORS: Record<string, string> = {
  A: "#38bdf8", C: "#34d399", G: "#fbbf24", T: "#fb7185",
};
const AMBIG_COLOR = "#64779c";

const SPAN_STEPS = [1, 0.25, 0.0625, 0.015625, 0.00390625];

interface SeqData {
  start: number;
  end: number;
  seq: string;
  truncated: boolean;
}

interface HoverInfo {
  x: number;
  y: number;
  text: string;
}

function niceStep(raw: number): number {
  const p = Math.pow(10, Math.floor(Math.log10(raw)));
  const m = raw / p;
  const nice = m <= 1 ? 1 : m <= 2 ? 2 : m <= 5 ? 5 : 10;
  return nice * p;
}

function fmtCoord(n: number): string {
  if (n >= 1_000_000) return `${(n / 1_000_000).toFixed(n % 1_000_000 === 0 ? 0 : 1)}M`;
  if (n >= 1_000) return `${(n / 1_000).toFixed(n % 1_000 === 0 ? 0 : 1)}k`;
  return String(Math.round(n));
}

export default function SequenceMap({
  records,
  candidates,
  diagnostics,
  analysisId,
  selectedRank,
  onSelect,
}: {
  records: { id: string; length: number }[];
  candidates: CandidateRow[];
  diagnostics?: ScanDiagnostics | null;
  analysisId?: string;
  selectedRank?: number | null;
  onSelect?: (c: CandidateRow) => void;
}) {
  const [spanIdx, setSpanIdx] = useState(0);
  const [startFrac, setStartFrac] = useState(0);
  const [seqData, setSeqData] = useState<Record<string, SeqData>>({});
  const [hover, setHover] = useState<HoverInfo | null>(null);
  const canvasRefs = useRef<Record<string, HTMLCanvasElement | null>>({});

  const spanFrac = SPAN_STEPS[spanIdx];
  const viewStartFrac = Math.min(startFrac, 1 - spanFrac);
  // Bound the rendered/fetched record count — large multi-record genomes
  // would otherwise fire hundreds of sequence requests on mount.
  const visibleRecords = useMemo(() => records.slice(0, 12), [records]);

  // PAM sites per record from diagnostics.
  const pamByRecord = useMemo(() => {
    const m = new Map<string, PamSite[]>();
    for (const r of diagnostics?.records ?? []) {
      m.set(r.id, r.pam_sites ?? []);
    }
    return m;
  }, [diagnostics]);

  const candidatesByRecord = useMemo(() => {
    const m = new Map<string, CandidateRow[]>();
    for (const c of candidates) {
      const arr = m.get(c.chromosome) ?? [];
      arr.push(c);
      m.set(c.chromosome, arr);
    }
    for (const arr of m.values()) {
      arr.sort((a, b) => a.start - b.start);
    }
    return m;
  }, [candidates]);

  // Fetch the sequence window covering the current view for each record.
  useEffect(() => {
    let cancelled = false;
    const jobs: Promise<void>[] = [];
    for (const rec of visibleRecords) {
      const wantStart = Math.floor(viewStartFrac * rec.length);
      const wantEnd = Math.min(
        rec.length,
        wantStart + Math.ceil(spanFrac * rec.length),
      );
      const fetchEnd = Math.min(wantEnd, wantStart + MAX_FETCH_BASES);
      const existing = seqData[rec.id];
      if (
        existing &&
        existing.start <= wantStart &&
        existing.end >= fetchEnd &&
        existing.truncated === (fetchEnd < wantEnd)
      ) {
        continue; // already have coverage
      }
      jobs.push((async () => {
        try {
          const chunks: string[] = [];
          let got = 0;
          for (let s = wantStart; s < fetchEnd; s += FETCH_CHUNK) {
            const e = Math.min(s + FETCH_CHUNK, fetchEnd);
            const res = await api.analysisTarget({
              record: rec.id, start: s, end: e, analysis_id: analysisId,
            });
            if (cancelled || !res.sequence) break;
            chunks.push(res.sequence);
            got += res.sequence.length;
          }
          if (cancelled || !got) return;
          setSeqData((prev) => ({
            ...prev,
            [rec.id]: {
              start: wantStart,
              end: wantStart + got,
              seq: chunks.join(""),
              truncated: fetchEnd < wantEnd,
            },
          }));
        } catch {
          /* sequence lane stays empty; lanes still render */
        }
      })());
    }
    return () => { cancelled = true; };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [visibleRecords, viewStartFrac, spanFrac, analysisId]);

  // Redraw canvases whenever view/data/candidates change.
  useEffect(() => {
    for (const rec of visibleRecords) drawRecord(rec);
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [visibleRecords, candidates, pamByRecord, seqData, spanFrac, viewStartFrac, selectedRank]);

  const drawRecord = (rec: { id: string; length: number }) => {
    const canvas = canvasRefs.current[rec.id];
    if (!canvas) return;
    const dpr = window.devicePixelRatio || 1;
    canvas.width = CANVAS_W * dpr;
    canvas.height = CANVAS_H * dpr;
    const ctx = canvas.getContext("2d");
    if (!ctx) return;
    ctx.scale(dpr, dpr);
    ctx.clearRect(0, 0, CANVAS_W, CANVAS_H);

    const len = Math.max(1, rec.length);
    const vStart = viewStartFrac * len;
    const vEnd = vStart + spanFrac * len;
    const span = Math.max(1, vEnd - vStart);
    const xOf = (bp: number) => ((bp - vStart) / span) * CANVAS_W;

    const cands = (candidatesByRecord.get(rec.id) ?? []).filter(
      (c) => c.end > vStart && c.start < vEnd,
    );
    const pams = (pamByRecord.get(rec.id) ?? []).filter(
      (p) => p.end > vStart && p.start < vEnd,
    );

    // ---- ruler ----
    ctx.font = "12px Inter, system-ui, sans-serif";
    ctx.fillStyle = "#7d90b5";
    ctx.strokeStyle = "#22345a";
    ctx.lineWidth = 1;
    const step = niceStep((span / CANVAS_W) * 90);
    const firstTick = Math.ceil(vStart / step) * step;
    for (let t = firstTick; t <= vEnd; t += step) {
      const x = xOf(t);
      ctx.beginPath();
      ctx.moveTo(x, RULER_H - 4);
      ctx.lineTo(x, RULER_H);
      ctx.stroke();
      ctx.fillText(fmtCoord(t), x + 3, RULER_H - 5);
    }
    ctx.fillStyle = "#42536f";
    ctx.fillText("5′", 4, RULER_H - 5);
    ctx.fillText("3′", CANVAS_W - 22, RULER_H - 5);

    // ---- lanes ----
    const laneDefs = [
      { y: LANE_Y, label: "+", color: "#38bdf8" },
      { y: LANE_Y + LANE_H + 7, label: "−", color: "#a78bfa" },
    ];
    for (const ld of laneDefs) {
      ctx.fillStyle = "rgba(29,43,71,0.55)";
      ctx.fillRect(0, ld.y, CANVAS_W, LANE_H);
      ctx.strokeStyle = "#17233a";
      ctx.strokeRect(0.5, ld.y + 0.5, CANVAS_W - 1, LANE_H - 1);
      ctx.fillStyle = ld.color;
      ctx.font = "bold 12px Inter, system-ui, sans-serif";
      ctx.fillText(ld.label, 7, ld.y + LANE_H - 4);
    }

    // ---- PAM-compatible regions ----
    for (const p of pams) {
      const y = p.strand === "+" ? LANE_Y : LANE_Y + LANE_H + 7;
      const x1 = Math.max(0, xOf(p.start));
      const x2 = Math.min(CANVAS_W, xOf(p.end));
      if (x2 <= x1) continue;
      ctx.fillStyle = "rgba(167,139,250,0.22)";
      ctx.fillRect(x1, y, x2 - x1, LANE_H);
      ctx.strokeStyle = "rgba(167,139,250,0.45)";
      ctx.strokeRect(x1 + 0.5, y + 0.5, x2 - x1 - 1, LANE_H - 1);
    }

    // ---- candidates ----
    for (const c of cands) {
      const y = c.strand === "+" ? LANE_Y : LANE_Y + LANE_H + 7;
      const x1 = Math.max(0, xOf(c.start));
      const x2 = Math.min(CANVAS_W, xOf(c.end));
      if (x2 <= x1) continue;
      const selected = selectedRank === c.rank;
      ctx.fillStyle = c.strand === "+"
        ? "rgba(45,212,191,0.5)" : "rgba(56,189,248,0.45)";
      ctx.fillRect(x1, y, x2 - x1, LANE_H);
      // PAM footprint shading
      const p1 = Math.max(0, xOf(c.pam_start));
      const p2 = Math.min(CANVAS_W, xOf(c.pam_end));
      if (p2 > p1) {
        ctx.fillStyle = "rgba(167,139,250,0.55)";
        ctx.fillRect(p1, y + LANE_H - 4, p2 - p1, 4);
      }
      ctx.strokeStyle = selected ? "#fbbf24" : (c.strand === "+" ? "#2dd4bf" : "#38bdf8");
      ctx.lineWidth = selected ? 2 : 1;
      ctx.strokeRect(x1 + 0.5, y + 0.5, x2 - x1 - 1, LANE_H - 1);
      ctx.lineWidth = 1;
    }

    // ---- sequence lane ----
    ctx.fillStyle = "rgba(8,14,26,0.85)";
    ctx.fillRect(0, SEQ_Y, CANVAS_W, SEQ_H);
    ctx.strokeStyle = "#17233a";
    ctx.strokeRect(0.5, SEQ_Y + 0.5, CANVAS_W - 1, SEQ_H - 1);

    const sd = seqData[rec.id];
    if (sd) {
      const pxPerBp = CANVAS_W / span; // canvas pixels per base
      const lettersMode = pxPerBp >= 3;
      if (lettersMode) {
        ctx.font = pxPerBp >= 8 ? "bold 12px JetBrains Mono, monospace" : "11px JetBrains Mono, monospace";
        ctx.textAlign = "center";
        const i0 = Math.max(sd.start, Math.floor(vStart));
        const i1 = Math.min(sd.end, Math.ceil(vEnd));
        const w = Math.max(1, pxPerBp);
        for (let i = i0; i < i1; i++) {
          const ch = sd.seq[i - sd.start];
          if (!ch) continue;
          const x = xOf(i);
          ctx.fillStyle = BASE_COLORS[ch] ?? AMBIG_COLOR;
          ctx.globalAlpha = ch in BASE_COLORS ? 0.92 : 0.6;
          ctx.fillRect(x, SEQ_Y + 3, w, SEQ_H - 6);
          if (pxPerBp >= 8) {
            ctx.fillStyle = "#060a13";
            ctx.fillText(ch, x + w / 2, SEQ_Y + SEQ_H / 2 + 4);
          }
        }
        ctx.globalAlpha = 1;
        ctx.textAlign = "left";
      } else {
        // mosaic: one colour per pixel column = dominant base
        const a0 = Math.max(sd.start, Math.floor(vStart));
        const a1 = Math.min(sd.end, Math.ceil(vEnd));
        const firstCol = Math.max(0, Math.floor(xOf(a0)));
        const lastCol = Math.min(CANVAS_W, Math.ceil(xOf(a1)));
        const counts: Record<string, number> = {};
        for (let px = firstCol; px < lastCol; px++) {
          const b0 = Math.max(a0, Math.floor(vStart + px / pxPerBp));
          const b1 = Math.min(a1, Math.ceil(vStart + (px + 1) / pxPerBp));
          for (const k of Object.keys(counts)) delete counts[k];
          let total = 0;
          for (let i = b0; i < b1; i++) {
            const ch = sd.seq[i - sd.start];
            if (!ch) continue;
            const key = ch in BASE_COLORS ? ch : "?";
            counts[key] = (counts[key] ?? 0) + 1;
            total++;
          }
          if (!total) continue;
          let best = "?";
          let bestN = 0;
          for (const [k, v] of Object.entries(counts)) {
            if (v > bestN) { bestN = v; best = k; }
          }
          ctx.fillStyle = best === "?" ? AMBIG_COLOR : (BASE_COLORS[best] ?? AMBIG_COLOR);
          ctx.globalAlpha = Math.min(1, 0.25 + 0.75 * (bestN / total));
          ctx.fillRect(px, SEQ_Y + 3, 1, SEQ_H - 6);
        }
        ctx.globalAlpha = 1;
      }
      // coverage boundary markers when the fetch was truncated
      if (sd.truncated || sd.end < Math.ceil(vEnd)) {
        const xb = xOf(Math.min(sd.end, vEnd));
        if (xb < CANVAS_W) {
          ctx.fillStyle = "rgba(251,191,36,0.5)";
          for (let y = SEQ_Y + 2; y < SEQ_Y + SEQ_H - 2; y += 4) {
            ctx.fillRect(xb, y, 2, 2);
          }
        }
      }
    } else {
      ctx.fillStyle = "#4d5f83";
      ctx.font = "13px Inter, system-ui, sans-serif";
      ctx.fillText("loading sequence…", 12, SEQ_Y + SEQ_H / 2 + 5);
    }

    // strand lane captions under sequence
    ctx.fillStyle = "#4d5f83";
    ctx.font = "11px Inter, system-ui, sans-serif";
    ctx.fillText("protospacer+PAM scan lanes", CANVAS_W - 150, SEQ_Y + SEQ_H + 10 > CANVAS_H ? CANVAS_H - 4 : SEQ_Y + SEQ_H + 10);
  };

  // ---- hover ----
  const onMove = (rec: { id: string; length: number }) => (e: React.MouseEvent<HTMLCanvasElement>) => {
    const canvas = canvasRefs.current[rec.id];
    if (!canvas) return;
    const rect = canvas.getBoundingClientRect();
    const px = ((e.clientX - rect.left) / rect.width) * CANVAS_W;
    const len = Math.max(1, rec.length);
    const vStart = viewStartFrac * len;
    const span = spanFrac * len;
    const bp = vStart + (px / CANVAS_W) * span;

    const cands = candidatesByRecord.get(rec.id) ?? [];
    const pams = pamByRecord.get(rec.id) ?? [];
    let text: string | null = null;

    const c = cands.find(
      (cd) => bp >= cd.start - 2 && bp <= cd.end + (cd.pam?.length ?? 3) + 2,
    );
    if (c) {
      text = `candidate #${c.rank} · ${c.chromosome}:${c.start.toLocaleString()}–${c.end.toLocaleString()} · ${c.strand} strand · ${c.mismatches} mm · PAM ${c.pam} · score ${c.score.toFixed(1)}`;
    } else {
      const p = pams.find((s) => bp >= s.start && bp <= s.end);
      if (p) {
        text = `PAM-compatible ${p.strand === "+" ? "forward" : "reverse"} window · ${rec.id}:${p.start.toLocaleString()}–${p.end.toLocaleString()}`;
      } else {
        const sd = seqData[rec.id];
        if (sd && bp >= sd.start && bp < sd.end) {
          const i = Math.floor(bp) - sd.start;
          const ch = sd.seq[i];
          if (ch) {
            text = `${rec.id}:${Math.floor(bp).toLocaleString()} · ${ch}`;
          }
        }
      }
    }
    if (text) {
      setHover({ x: e.clientX - rect.left, y: e.clientY - rect.top, text });
    } else {
      setHover(null);
    }
  };

  const zoomed = spanFrac < 1;
  const maxStart = Math.max(0, 1 - spanFrac);

  return (
    <div>
      {/* zoom controls */}
      <div style={{ display: "flex", alignItems: "center", gap: 10, flexWrap: "wrap", marginBottom: 12 }}>
        <div className="seg">
          {SPAN_STEPS.map((s, i) => (
            <button key={s} className={spanIdx === i ? "on" : ""}
                    onClick={() => { setSpanIdx(i); setStartFrac(0); }}>
              {s === 1 ? "Fit" : `1/${Math.round(1 / s)}×`}
            </button>
          ))}
        </div>
        {zoomed && (
          <>
            <input
              type="range" min={0} max={1000} value={Math.round((viewStartFrac / maxStart) * 1000)}
              onChange={(e) => setStartFrac((Number(e.target.value) / 1000) * maxStart)}
              style={{ flex: 1, minWidth: 120, accentColor: "#2dd4bf" }}
              aria-label="Pan along sequence"
            />
            <Btn size="sm" variant="ghost" onClick={() => { setSpanIdx(0); setStartFrac(0); }}>Reset</Btn>
          </>
        )}
        <span className="field-hint">
          {zoomed ? `viewing ${fmtInt(Math.round(spanFrac * 100))}% of each record` : "whole record"}
        </span>
      </div>

      {visibleRecords.map((rec) => {
        const diag = diagnostics?.records?.find((r) => r.id === rec.id);
        const nc = candidatesByRecord.get(rec.id)?.length ?? 0;
        const np = pamByRecord.get(rec.id)?.length ?? diag?.pam_compatible_forward ?? 0;
        const npTotal = diag
          ? diag.pam_compatible_forward + diag.pam_compatible_reverse
          : np;
        return (
          <div key={rec.id} style={{ marginBottom: 14, position: "relative" }}>
            <div className="map-lane-label" style={{ marginBottom: 5 }}>
              <span className="mono">{rec.id}</span>
              <span>
                {fmtInt(rec.length)} bp · {nc} candidate{nc === 1 ? "" : "s"} ·{" "}
                {fmtInt(npTotal)} PAM-compatible window{npTotal === 1 ? "" : "s"}
                {diag?.pam_sites_truncated ? " (sites truncated)" : ""}
              </span>
            </div>
            <div style={{ position: "relative" }}>
              <canvas
                ref={(el) => { canvasRefs.current[rec.id] = el; }}
                style={{ width: "100%", height: CANVAS_H, display: "block", borderRadius: 8, background: "var(--inset)", border: "1px solid var(--border-soft)", cursor: "crosshair" }}
                onMouseMove={onMove(rec)}
                onMouseLeave={() => setHover(null)}
                onClick={(e) => {
                  // click selects candidate under cursor
                  const canvas = canvasRefs.current[rec.id];
                  if (!canvas || !onSelect) return;
                  const rect = canvas.getBoundingClientRect();
                  const px = ((e.clientX - rect.left) / rect.width) * CANVAS_W;
                  const len = Math.max(1, rec.length);
                  const vStart = viewStartFrac * len;
                  const span = spanFrac * len;
                  const bp = vStart + (px / CANVAS_W) * span;
                  const c = (candidatesByRecord.get(rec.id) ?? []).find(
                    (cd) => bp >= cd.start && bp <= cd.end,
                  );
                  if (c) onSelect(c);
                }}
              />
              {hover && (
                <div
                  className="map-tooltip"
                  style={{ left: Math.min(hover.x + 12, CANVAS_W - 320), top: hover.y + 10 }}
                >
                  {hover.text}
                </div>
              )}
            </div>
          </div>
        );
      })}

      {records.length > visibleRecords.length && (
        <div className="field-hint" style={{ marginBottom: 8 }}>
          Showing the first {visibleRecords.length} of {records.length} records —
          scan statistics above cover all of them.
        </div>
      )}

      <div className="map-legend">
        <span><i style={{ background: "rgba(45,212,191,0.7)" }} />forward candidate (+)</span>
        <span><i style={{ background: "rgba(56,189,248,0.7)" }} />reverse candidate (−)</span>
        <span><i style={{ background: "rgba(167,139,250,0.5)" }} />PAM-compatible window / PAM footprint</span>
        <span>sequence lane: A/C/G/T colours · hover for coordinates</span>
      </div>
    </div>
  );
}

import { useMemo } from "react";
import {
  Bar, BarChart, CartesianGrid, Cell, Pie, PieChart, ReferenceArea,
  ResponsiveContainer, Tooltip, XAxis, YAxis,
} from "recharts";
import { CandidateRow, GenomeStats } from "../api";

const tooltipStyle = {
  background: "#0e1830",
  border: "1px solid #22345a",
  borderRadius: 10,
  fontSize: 13,
  color: "#e8eefb",
};

const AXIS = { fill: "#7d90b5", fontSize: 12 } as const;

// ---------------------------------------------------------------------------
// DNA position map — one lane per FASTA record, ticks = candidates.
// Click a tick to inspect that candidate.
// ---------------------------------------------------------------------------

export function PositionMap({
  candidates, stats, onSelect, selectedRank,
}: {
  candidates: CandidateRow[];
  stats: GenomeStats | undefined;
  onSelect?: (c: CandidateRow) => void;
  selectedRank?: number | null;
}) {
  const lanes = useMemo(() => {
    const recs = stats?.per_record ?? [];
    const names = recs.length ? recs.map((r) => r.id) : [...new Set(candidates.map((c) => c.chromosome))];
    const lengths = new Map<string, number>();
    for (const r of recs) lengths.set(r.id, r.length);
    for (const n of names) if (!lengths.has(n)) lengths.set(n, 1);
    return names.slice(0, 12).map((name) => ({
      name,
      length: Math.max(1, lengths.get(name) ?? 1),
      ticks: candidates
        .filter((c) => c.chromosome === name)
        .map((c) => ({
          cand: c,
          x: (100 * c.start) / Math.max(1, lengths.get(name) ?? 1),
        })),
    }));
  }, [candidates, stats]);

  if (!lanes.length) return null;
  const maxTicks = 4000;

  return (
    <div>
      {lanes.map((lane) => (
        <div key={lane.name} style={{ marginBottom: 12 }}>
          <div className="map-lane-label">
            <span className="mono">{lane.name}</span>
            <span>{lane.length.toLocaleString()} bp · {lane.ticks.length} sites</span>
          </div>
          <div className="map-lane">
            {lane.ticks.slice(0, maxTicks).map((t, i) => {
              const c = t.cand;
              const mm = c.mismatches;
              const cls = c.strand === "+" ? "plus" : "minus";
              return (
                <button
                  key={c.rank ?? i}
                  className={`map-tick ${cls} ${selectedRank === c.rank ? "selected" : ""}`}
                  style={{
                    left: `${t.x}%`,
                    opacity: mm === 0 ? 0.95 : Math.max(0.3, 0.95 - mm * 0.2),
                  }}
                  title={`#${c.rank} · ${c.strand} strand · ${mm} mm · ${c.pam} · score ${c.score.toFixed(1)}`}
                  onClick={() => onSelect?.(c)}
                />
              );
            })}
            {lane.ticks.length > maxTicks && (
              <span style={{ position: "absolute", right: 6, top: 4, fontSize: 9, color: "var(--muted)" }}>+{lane.ticks.length - maxTicks}</span>
            )}
          </div>
        </div>
      ))}
      <div className="map-legend">
        <span><i style={{ background: "var(--cyan)" }} />forward (+)</span>
        <span><i style={{ background: "var(--violet)" }} />reverse (−)</span>
        <span>tick opacity ∝ mismatches · click a tick to inspect</span>
      </div>
    </div>
  );
}

// ---------------------------------------------------------------------------
// Strand distribution donut — click a sector to filter by strand.
// ---------------------------------------------------------------------------

export function StrandDonut({
  candidates, active, onSelect,
}: {
  candidates: CandidateRow[];
  active?: string;
  onSelect?: (strand: string) => void;
}) {
  const data = useMemo(() => {
    const plus = candidates.filter((c) => c.strand === "+").length;
    const minus = candidates.filter((c) => c.strand === "-").length;
    return [
      { name: "Forward (+)", value: plus, color: "#38bdf8", strand: "+" },
      { name: "Reverse (−)", value: minus, color: "#a78bfa", strand: "-" },
    ].filter((d) => d.value > 0);
  }, [candidates]);
  if (!data.length) return null;
  return (
    <div>
      <ResponsiveContainer width="100%" height={230}>
        <PieChart>
          <Pie data={data} dataKey="value" nameKey="name" innerRadius={48} outerRadius={72}
               paddingAngle={3} strokeWidth={0}
               onClick={(d) => {
                 const strand = (d as unknown as { strand?: string }).strand;
                 if (strand && onSelect) onSelect(active === strand ? "" : strand);
               }}>
            {data.map((d) => (
              <Cell key={d.name} fill={d.color}
                    opacity={active && active !== d.strand ? 0.3 : 1} />
            ))}
          </Pie>
          <Tooltip contentStyle={tooltipStyle} />
        </PieChart>
      </ResponsiveContainer>
      <div className="field-hint" style={{ textAlign: "center", marginTop: -6 }}>
        {active ? `Filtered to ${active === "+" ? "forward" : "reverse"} — click again to clear` : "Click a segment to filter by strand"}
      </div>
    </div>
  );
}

// ---------------------------------------------------------------------------
// Mismatch-count distribution — click a bar to filter by mismatch count.
// ---------------------------------------------------------------------------

export function MismatchDist({
  candidates, activeMm, onSelect,
}: {
  candidates: CandidateRow[];
  activeMm?: number | null;
  onSelect?: (mm: number | null) => void;
}) {
  const data = useMemo(() => {
    const max = Math.min(8, Math.max(1, ...candidates.map((c) => c.mismatches)));
    const counts = new Map<number, number>();
    for (const c of candidates) {
      const k = Math.min(c.mismatches, max);
      counts.set(k, (counts.get(k) ?? 0) + 1);
    }
    return Array.from({ length: max + 1 }, (_, i) => ({
      mm: i === max && max > 0 ? `${i}+` : String(i),
      count: counts.get(i) ?? 0,
      idx: i,
      // the top bucket ("N+") represents >= N mismatches — not an exact count
      exact: !(i === max && max > 0),
    }));
  }, [candidates]);
  return (
    <div>
      <ResponsiveContainer width="100%" height={250}>
        <BarChart data={data} margin={{ top: 6, right: 8, left: -18, bottom: 0 }}>
          <CartesianGrid strokeDasharray="3 3" vertical={false} stroke="#1a2a45" />
          <XAxis dataKey="mm" tick={AXIS} tickLine={false} axisLine={false} />
          <YAxis tick={AXIS} tickLine={false} axisLine={false} allowDecimals={false} />
          <Tooltip contentStyle={tooltipStyle} cursor={{ fill: "rgba(148,163,200,0.06)" }} />
          <Bar
            dataKey="count" name="Candidates" fill="#2dd4bf" radius={[5, 5, 0, 0]} maxBarSize={34}
            onClick={(d) => {
              const p = d as unknown as { idx?: number; exact?: boolean };
              if (p.idx !== undefined && p.exact !== false && onSelect) {
                onSelect(activeMm === p.idx ? null : p.idx);
              }
            }}
          >
            {data.map((d) => (
              <Cell key={d.idx}
                    fill={activeMm === d.idx ? "#fbbf24" : "#2dd4bf"}
                    opacity={activeMm !== null && activeMm !== undefined && activeMm !== d.idx ? 0.35 : 1} />
            ))}
          </Bar>
        </BarChart>
      </ResponsiveContainer>
      {onSelect && (
        <div className="field-hint" style={{ textAlign: "center", marginTop: -6 }}>
          {activeMm !== null && activeMm !== undefined
            ? `Filtered to ${activeMm === Math.min(8, Math.max(1, ...candidates.map((c) => c.mismatches))) && activeMm > 0 ? `${activeMm}+` : activeMm} mismatches — click again to clear`
            : "Click a bar to filter by mismatch count"}
        </div>
      )}
    </div>
  );
}

// ---------------------------------------------------------------------------
// Candidate density across relative position (0→1 along each record)
// ---------------------------------------------------------------------------

export function PositionHist({
  candidates, stats,
}: { candidates: CandidateRow[]; stats: GenomeStats | undefined }) {
  const data = useMemo(() => {
    const BINS = 48;
    const lengths = new Map<string, number>();
    for (const r of stats?.per_record ?? []) lengths.set(r.id, r.length);
    const counts = new Array(BINS).fill(0);
    for (const c of candidates) {
      const len = lengths.get(c.chromosome);
      if (!len) continue;
      const rel = Math.min(0.9999, c.start / len);
      counts[Math.floor(rel * BINS)]++;
    }
    return counts.map((count, i) => ({
      pos: `${Math.round((i / BINS) * 100)}%`,
      count,
    }));
  }, [candidates, stats]);
  return (
    <ResponsiveContainer width="100%" height={250}>
      <BarChart data={data} margin={{ top: 6, right: 8, left: -18, bottom: 0 }}>
        <CartesianGrid strokeDasharray="3 3" vertical={false} stroke="#1a2a45" />
        <XAxis dataKey="pos" tick={AXIS} tickLine={false} axisLine={false} interval={7} />
        <YAxis tick={AXIS} tickLine={false} axisLine={false} allowDecimals={false} />
        <Tooltip contentStyle={tooltipStyle} cursor={{ fill: "rgba(148,163,200,0.06)" }} />
        <Bar dataKey="count" name="Candidates" fill="#38bdf8" radius={[3, 3, 0, 0]} maxBarSize={10} />
      </BarChart>
    </ResponsiveContainer>
  );
}

// ---------------------------------------------------------------------------
// Guide-position mismatch frequency (seed region highlighted)
// ---------------------------------------------------------------------------

export function GuideMismatchFreq({ candidates }: { candidates: CandidateRow[] }) {
  const guideLen = candidates[0]?.guide.length ?? 0;
  const data = useMemo(() => {
    if (!guideLen) return [];
    const counts = new Array(guideLen).fill(0);
    for (const c of candidates) {
      for (const p of c.mismatch_positions) {
        if (p >= 0 && p < guideLen) counts[p]++;
      }
    }
    const seedStart = Math.max(0, guideLen - 8);
    return counts.map((count, i) => ({
      pos: i + 1,
      count,
      seed: i >= seedStart,
    }));
  }, [candidates, guideLen]);
  if (!data.length) return null;
  const seedStart = guideLen - 8;
  return (
    <ResponsiveContainer width="100%" height={250}>
      <BarChart data={data} margin={{ top: 6, right: 8, left: -18, bottom: 0 }}>
        <CartesianGrid strokeDasharray="3 3" vertical={false} stroke="#1a2a45" />
        <XAxis dataKey="pos" tick={AXIS} tickLine={false} axisLine={false} />
        <YAxis tick={AXIS} tickLine={false} axisLine={false} allowDecimals={false} />
        <Tooltip contentStyle={tooltipStyle} cursor={{ fill: "rgba(148,163,200,0.06)" }} />
        <ReferenceArea x1={seedStart + 0.5} x2={guideLen + 0.5} fill="rgba(56,189,248,0.07)" label={{ value: "seed", position: "insideTop", fill: "#38bdf8", fontSize: 10 }} />
        <Bar dataKey="count" name="Mismatches" radius={[3, 3, 0, 0]} maxBarSize={18}>
          {data.map((d) => (
            <Cell key={d.pos} fill={d.seed ? "#38bdf8" : "#a78bfa"} />
          ))}
        </Bar>
      </BarChart>
    </ResponsiveContainer>
  );
}

// ---------------------------------------------------------------------------
// Scan coverage — windows evaluated at each permitted mismatch level
// (measured by scan diagnostics, not derived from candidates).
// ---------------------------------------------------------------------------

export function ScanMismatchHist({
  hist, maxMm, nearHits, pamBad,
}: {
  hist: Record<string, number> | null | undefined;
  maxMm: number;
  nearHits?: number | null;
  pamBad?: number | null;
}) {
  const data = useMemo(() => {
    if (!hist) return [];
    const top = Math.min(8, Math.max(maxMm, ...Object.keys(hist).map(Number), 0));
    return Array.from({ length: top + 1 }, (_, i) => ({
      mm: String(i),
      count: hist[String(i)] ?? 0,
      idx: i,
    }));
  }, [hist, maxMm]);
  if (!data.length) return null;
  return (
    <div>
      <ResponsiveContainer width="100%" height={250}>
        <BarChart data={data} margin={{ top: 6, right: 8, left: -18, bottom: 0 }}>
          <CartesianGrid strokeDasharray="3 3" vertical={false} stroke="#1a2a45" />
          <XAxis dataKey="mm" tick={AXIS} tickLine={false} axisLine={false}
                 label={{ value: "mismatches", position: "insideBottom", offset: -2, fill: "#64779c", fontSize: 10 }} />
          <YAxis tick={AXIS} tickLine={false} axisLine={false} allowDecimals={false} />
          <Tooltip contentStyle={tooltipStyle} cursor={{ fill: "rgba(148,163,200,0.06)" }} />
          <Bar dataKey="count" name="Windows within tolerance" fill="#a78bfa" radius={[5, 5, 0, 0]} maxBarSize={40} />
        </BarChart>
      </ResponsiveContainer>
      <div className="field-hint" style={{ textAlign: "center", marginTop: -6 }}>
        {nearHits != null
          ? `${nearHits.toLocaleString()} window${nearHits === 1 ? "" : "s"} matched within ≤${maxMm} mismatch${maxMm === 1 ? "" : "es"}` +
            (pamBad != null && pamBad > 0 ? ` · ${pamBad.toLocaleString()} rejected by PAM requirement` : "")
          : "Windows evaluated at each permitted mismatch level"}
      </div>
    </div>
  );
}

// ---------------------------------------------------------------------------
// Nucleotide composition
// ---------------------------------------------------------------------------

const BASE_COLORS: Record<string, string> = {
  A: "#38bdf8", C: "#34d399", G: "#fbbf24", T: "#fb7185",
};

export function CompositionChart({ stats }: { stats: GenomeStats | undefined }) {
  const data = useMemo(() => {
    const counts = stats?.base_counts ?? {};
    const total = Object.values(counts).reduce((a, b) => a + b, 0) || 1;
    return Object.entries(counts)
      .sort((a, b) => b[1] - a[1])
      .map(([base, n]) => ({
        base,
        pct: Math.round((1000 * n) / total) / 10,
        count: n,
      }));
  }, [stats]);
  if (!data.length) return null;
  return (
    <ResponsiveContainer width="100%" height={250}>
      <BarChart data={data} margin={{ top: 6, right: 8, left: -18, bottom: 0 }} layout="vertical">
        <CartesianGrid strokeDasharray="3 3" horizontal={false} stroke="#1a2a45" />
        <XAxis type="number" tick={AXIS} tickLine={false} axisLine={false} unit="%" />
        <YAxis type="category" dataKey="base" tick={AXIS} tickLine={false} axisLine={false} width={30} />
        <Tooltip contentStyle={tooltipStyle} cursor={{ fill: "rgba(148,163,200,0.06)" }}
          formatter={(v: number, _n: string, item: { payload?: { count?: number } }) =>
            [`${v}% (${(item.payload?.count ?? 0).toLocaleString()} bases)`, "Frequency"]} />
        <Bar dataKey="pct" name="Frequency" radius={[0, 5, 5, 0]} maxBarSize={16}>
          {data.map((d) => <Cell key={d.base} fill={BASE_COLORS[d.base] ?? "#64779c"} />)}
        </Bar>
      </BarChart>
    </ResponsiveContainer>
  );
}

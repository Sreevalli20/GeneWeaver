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
  fontSize: 12,
  color: "#e8eefb",
};

const AXIS = { fill: "#64789c", fontSize: 11 } as const;

// ---------------------------------------------------------------------------
// DNA position map — one lane per FASTA record, ticks = candidates.
// ---------------------------------------------------------------------------

export function PositionMap({
  candidates, stats,
}: { candidates: CandidateRow[]; stats: GenomeStats | undefined }) {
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
          x: (100 * c.start) / Math.max(1, lengths.get(name) ?? 1),
          strand: c.strand,
          mm: c.mismatches,
        })),
    }));
  }, [candidates, stats]);

  if (!lanes.length) return null;
  const maxTicks = 4000;

  return (
    <div>
      {lanes.map((lane) => (
        <div key={lane.name} style={{ marginBottom: 10 }}>
          <div style={{ display: "flex", justifyContent: "space-between", fontSize: 11, color: "var(--muted)", marginBottom: 3 }}>
            <span className="mono">{lane.name}</span>
            <span>{lane.length.toLocaleString()} bp · {lane.ticks.length} sites</span>
          </div>
          <div style={{ position: "relative", height: 16, background: "#0a1224", border: "1px solid var(--border-soft)", borderRadius: 6, overflow: "hidden" }}>
            {lane.ticks.slice(0, maxTicks).map((t, i) => (
              <div
                key={i}
                title={`${t.strand} strand · ${t.mm} mismatch${t.mm === 1 ? "" : "es"}`}
                style={{
                  position: "absolute", left: `${t.x}%`, top: 2, bottom: 2, width: 2,
                  background: t.strand === "+" ? "var(--cyan)" : "var(--violet)",
                  opacity: t.mm === 0 ? 0.95 : Math.max(0.35, 0.95 - t.mm * 0.18),
                  borderRadius: 1,
                }}
              />
            ))}
            {lane.ticks.length > maxTicks && (
              <span style={{ position: "absolute", right: 6, top: 1, fontSize: 9, color: "var(--muted)" }}>+{lane.ticks.length - maxTicks}</span>
            )}
          </div>
        </div>
      ))}
      <div style={{ display: "flex", gap: 16, fontSize: 11, color: "var(--muted)", marginTop: 6 }}>
        <span><i style={{ display: "inline-block", width: 8, height: 8, borderRadius: 2, background: "var(--cyan)", marginRight: 5 }} />forward (+)</span>
        <span><i style={{ display: "inline-block", width: 8, height: 8, borderRadius: 2, background: "var(--violet)", marginRight: 5 }} />reverse (−)</span>
        <span>opacity ∝ mismatches</span>
      </div>
    </div>
  );
}

// ---------------------------------------------------------------------------
// Strand distribution donut
// ---------------------------------------------------------------------------

export function StrandDonut({ candidates }: { candidates: CandidateRow[] }) {
  const data = useMemo(() => {
    const plus = candidates.filter((c) => c.strand === "+").length;
    const minus = candidates.filter((c) => c.strand === "-").length;
    return [
      { name: "Forward (+)", value: plus, color: "#38bdf8" },
      { name: "Reverse (−)", value: minus, color: "#a78bfa" },
    ].filter((d) => d.value > 0);
  }, [candidates]);
  if (!data.length) return null;
  return (
    <ResponsiveContainer width="100%" height={190}>
      <PieChart>
        <Pie data={data} dataKey="value" nameKey="name" innerRadius={48} outerRadius={72}
             paddingAngle={3} strokeWidth={0}>
          {data.map((d) => <Cell key={d.name} fill={d.color} />)}
        </Pie>
        <Tooltip contentStyle={tooltipStyle} />
      </PieChart>
    </ResponsiveContainer>
  );
}

// ---------------------------------------------------------------------------
// Mismatch-count distribution
// ---------------------------------------------------------------------------

export function MismatchDist({ candidates }: { candidates: CandidateRow[] }) {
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
    }));
  }, [candidates]);
  return (
    <ResponsiveContainer width="100%" height={200}>
      <BarChart data={data} margin={{ top: 6, right: 8, left: -18, bottom: 0 }}>
        <CartesianGrid strokeDasharray="3 3" vertical={false} stroke="#1a2a45" />
        <XAxis dataKey="mm" tick={AXIS} tickLine={false} axisLine={false} />
        <YAxis tick={AXIS} tickLine={false} axisLine={false} allowDecimals={false} />
        <Tooltip contentStyle={tooltipStyle} cursor={{ fill: "rgba(148,163,200,0.06)" }} />
        <Bar dataKey="count" name="Candidates" fill="#2dd4bf" radius={[5, 5, 0, 0]} maxBarSize={34} />
      </BarChart>
    </ResponsiveContainer>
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
    <ResponsiveContainer width="100%" height={200}>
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
    <ResponsiveContainer width="100%" height={200}>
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
    <ResponsiveContainer width="100%" height={200}>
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

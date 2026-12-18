import { useEffect, useMemo, useState } from "react";
import { Link } from "react-router-dom";
import {
  ArrowRight, Dna, FileUp, ScanSearch, ListChecks, FileDown,
  FlaskConical, Play, Activity, GitBranch, BarChart3,
} from "lucide-react";
import {
  Bar, BarChart, CartesianGrid, Cell, ResponsiveContainer,
  Tooltip, XAxis, YAxis,
} from "recharts";
import { api, DashboardData, fmtBases, fmtDate, fmtInt } from "../api";
import { Badge, Btn, Card, EmptyState, Notice, Spinner, Stat } from "../components/ui";

const STEPS = [
  { icon: <FileUp size={20} />, title: "Load a target", text: "Paste a DNA sequence, upload a FASTA file, or pick a reference genome." },
  { icon: <ListChecks size={20} />, title: "Choose a guide", text: "Enter a spacer or pick from computationally suggested candidates." },
  { icon: <ScanSearch size={20} />, title: "Configure the scan", text: "Set PAM patterns, strand, mismatch tolerance and backend." },
  { icon: <FlaskConical size={20} />, title: "Run the analysis", text: "The engine scans every window with IUPAC-aware matching." },
  { icon: <FileDown size={20} />, title: "Explore & export", text: "Inspect alignments, charts and rankings; export CSV, JSON, HTML or PDF." },
];

const TIP = {
  background: "#0e1830",
  border: "1px solid #22345a",
  borderRadius: 10,
  fontSize: 13,
  color: "#e8eefb",
};
const AXIS = { fill: "#7d90b5", fontSize: 12 } as const;

/** Large decorative DNA helix shown inside the hero. */
function HeroHelix() {
  return (
    <svg className="hero-helix" viewBox="0 0 340 300" fill="none" aria-hidden="true">
      {[0, 1, 2, 3, 4, 5, 6, 7, 8, 9].map((i) => {
        const y = 20 + i * 28;
        const wob = Math.sin(i * 0.9) * 46;
        return (
          <g key={i} opacity={0.85 - i * 0.04}>
            <line x1={170 + wob} y1={y} x2={170 - wob} y2={y}
                  stroke={i % 2 ? "#2dd4bf" : "#a78bfa"} strokeWidth="1.6" opacity="0.4" />
            <circle cx={170 + wob} cy={y} r="5.5" fill="#2dd4bf" opacity="0.85" />
            <circle cx={170 - wob} cy={y} r="5.5" fill="#a78bfa" opacity="0.85" />
          </g>
        );
      })}
    </svg>
  );
}

export default function Overview() {
  const [dash, setDash] = useState<DashboardData | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [loading, setLoading] = useState(true);

  useEffect(() => {
    api.dashboard()
      .then(setDash)
      .catch((e) => setError(e.message))
      .finally(() => setLoading(false));
  }, []);

  const hasHistory = (dash?.totals.analyses ?? 0) > 0;

  const strandData = useMemo(() => {
    if (!dash) return [];
    return [
      { name: "Forward (+)", value: dash.strand["+"] ?? 0, color: "#38bdf8" },
      { name: "Reverse (−)", value: dash.strand["-"] ?? 0, color: "#a78bfa" },
    ].filter((d) => d.value > 0);
  }, [dash]);

  const mismatchData = useMemo(() => {
    if (!dash) return [];
    return Object.entries(dash.mismatches)
      .map(([k, v]) => ({ mm: k === "+" || k === "-" ? k : `${k} mm`, count: v }))
      .sort((a, b) => Number(a.mm.split(" ")[0]) - Number(b.mm.split(" ")[0]));
  }, [dash]);

  const timelineData = useMemo(() => {
    if (!dash) return [];
    return dash.timeline.slice(-24).map((t) => ({
      t: t.finished ? fmtDate(t.finished) : "—",
      candidates: t.candidates,
    }));
  }, [dash]);

  return (
    <div className="fade-in">
      <div className="hero">
        <HeroHelix />
        <h1>
          CRISPR guide–target <span className="grad">alignment analytics</span>
        </h1>
        <p>
          GeneWeaver scans DNA sequences for protospacer sites matching a guide
          RNA, with IUPAC-aware base matching, PAM detection on both strands,
          mismatch tolerance, and transparent heuristic ranking. Every number
          on this site comes from the real analysis engine — nothing is mocked.
        </p>
        <div className="hero-actions">
          <Link to="/workspace">
            <Btn variant="primary"><Play size={15} /> Start analysis</Btn>
          </Link>
          <Link to="/history">
            <Btn variant="ghost"><Dna size={15} /> Saved analyses</Btn>
          </Link>
        </div>
      </div>

      <div className="card" style={{ marginBottom: 18 }}>
        <div className="steps">
          {STEPS.map((s, i) => (
            <div className="step" key={s.title}>
              <div className="step-num">{i + 1}</div>
              <h4>{s.title}</h4>
              <p>{s.text}</p>
            </div>
          ))}
        </div>
      </div>

      {error && <Notice kind="err">Could not load dashboard data: {error}</Notice>}
      {loading && <Spinner label="Loading activity…" />}

      {dash && !loading && (
        <>
          <div className="grid grid-4" style={{ marginBottom: 20 }}>
            <Stat label="Analyses run" value={fmtInt(dash.totals.analyses)} sub="saved CRISPR scans" />
            <Stat label="Bases scanned" value={fmtBases(dash.totals.bases)} sub="across all targets" tone="cyan" />
            <Stat label="Candidates" value={fmtInt(dash.totals.candidates)} sub={`${fmtInt(dash.totals.exact)} exact · ${fmtInt(dash.totals.near)} near`} tone="teal" />
            <Stat label="Ambiguous sites" value={fmtInt(dash.totals.ambiguous)} sub="IUPAC-tolerant matches" tone="violet" />
          </div>

          {(strandData.length > 0 || mismatchData.length > 0 || timelineData.length > 1) && (
            <div className="dash-charts">
              <Card title="Candidates by strand" icon={<GitBranch size={16} />}>
                {strandData.length ? (
                  <ResponsiveContainer width="100%" height={210}>
                    <BarChart data={strandData} margin={{ top: 8, right: 12, left: -18, bottom: 0 }}>
                      <CartesianGrid strokeDasharray="3 3" vertical={false} stroke="#1a2a45" />
                      <XAxis dataKey="name" tick={AXIS} tickLine={false} axisLine={false} />
                      <YAxis tick={AXIS} tickLine={false} axisLine={false} allowDecimals={false} />
                      <Tooltip contentStyle={TIP} cursor={{ fill: "rgba(148,163,200,0.06)" }} />
                      <Bar dataKey="value" name="Candidates" radius={[6, 6, 0, 0]} maxBarSize={64}>
                        {strandData.map((d) => <Cell key={d.name} fill={d.color} />)}
                      </Bar>
                    </BarChart>
                  </ResponsiveContainer>
                ) : <EmptyState title="No strand data" />}
              </Card>
              <Card title="Mismatch distribution" icon={<BarChart3 size={16} />}>
                {mismatchData.length ? (
                  <ResponsiveContainer width="100%" height={210}>
                    <BarChart data={mismatchData} margin={{ top: 8, right: 12, left: -18, bottom: 0 }}>
                      <CartesianGrid strokeDasharray="3 3" vertical={false} stroke="#1a2a45" />
                      <XAxis dataKey="mm" tick={AXIS} tickLine={false} axisLine={false} />
                      <YAxis tick={AXIS} tickLine={false} axisLine={false} allowDecimals={false} />
                      <Tooltip contentStyle={TIP} cursor={{ fill: "rgba(148,163,200,0.06)" }} />
                      <Bar dataKey="count" name="Candidates" fill="#2dd4bf" radius={[6, 6, 0, 0]} maxBarSize={44} />
                    </BarChart>
                  </ResponsiveContainer>
                ) : <EmptyState title="No mismatch data" />}
              </Card>
              <Card title="Scan activity" icon={<Activity size={16} />}>
                {timelineData.length > 1 ? (
                  <ResponsiveContainer width="100%" height={210}>
                    <BarChart data={timelineData} margin={{ top: 8, right: 12, left: -18, bottom: 0 }}>
                      <CartesianGrid strokeDasharray="3 3" vertical={false} stroke="#1a2a45" />
                      <XAxis dataKey="t" tick={AXIS} tickLine={false} axisLine={false} interval="preserveStartEnd" minTickGap={40} />
                      <YAxis tick={AXIS} tickLine={false} axisLine={false} allowDecimals={false} />
                      <Tooltip contentStyle={TIP} cursor={{ fill: "rgba(148,163,200,0.06)" }} />
                      <Bar dataKey="candidates" name="Candidates" fill="#a78bfa" radius={[6, 6, 0, 0]} maxBarSize={40} />
                    </BarChart>
                  </ResponsiveContainer>
                ) : <EmptyState title="Not enough history" />}
              </Card>
            </div>
          )}

          <div className="grid grid-2">
            <Card title="Recent activity" icon={<FlaskConical size={15} />}>
              {!hasHistory ? (
                <EmptyState
                  title="No analyses yet"
                  action={<Link to="/workspace"><Btn variant="primary" size="sm">Run your first scan</Btn></Link>}
                >
                  Analyses you run are saved automatically and will appear here
                  with their targets, guides and candidate counts.
                </EmptyState>
              ) : (
                <div className="table-wrap">
                  <table className="tbl">
                    <thead>
                      <tr><th>Finished</th><th>Target</th><th>Guide</th><th className="num">Candidates</th><th></th></tr>
                    </thead>
                    <tbody>
                      {dash.recent.map((r) => (
                        <tr key={r.id}>
                          <td style={{ whiteSpace: "nowrap" }}>{fmtDate(r.finished)}</td>
                          <td>{r.target}</td>
                          <td className="mono">{r.guide}</td>
                          <td className="num">{fmtInt(r.candidate_count)}</td>
                          <td>
                            <Link to={`/results?id=${r.id}`}>
                              <Btn size="sm" variant="ghost">Open</Btn>
                            </Link>
                          </td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              )}
            </Card>

            <Card title="Targets analysed" icon={<Dna size={15} />}>
              {dash.targets.length === 0 ? (
                <EmptyState title="Nothing scanned yet">
                  Upload a FASTA genome or paste a sequence in the DNA
                  Workspace to start building history.
                </EmptyState>
              ) : (
                <div className="table-wrap">
                  <table className="tbl">
                    <thead>
                      <tr><th>Target</th><th className="num">Analyses</th><th className="num">Length</th><th className="num">GC%</th></tr>
                    </thead>
                    <tbody>
                      {dash.targets.slice(0, 8).map((t) => (
                        <tr key={t.name}>
                          <td>{t.name}</td>
                          <td className="num">{t.analyses}</td>
                          <td className="num">{fmtBases(t.length)}</td>
                          <td className="num">{t.gc_percent ?? "—"}%</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              )}
            </Card>
          </div>

          <div style={{ marginTop: 18 }}>
            <Notice kind="info">
              Candidate ranking uses an experimental heuristic score
              (geneware-heuristic-v1): fewer mismatches, PAM-proximal seed
              penalties, and ambiguity penalties. It is a computational
              triage aid — <strong>not</strong> an experimentally validated
              biological prediction.
              <Link to="/results" style={{ marginLeft: 8, whiteSpace: "nowrap" }}>
                View results <ArrowRight size={13} style={{ verticalAlign: -2 }} />
              </Link>
            </Notice>
          </div>
          {dash.capped && <Badge tone="amber">Dashboard aggregates capped at 200 analyses</Badge>}
        </>
      )}
    </div>
  );
}

import { useEffect, useState } from "react";
import { Link } from "react-router-dom";
import {
  ArrowRight, Dna, FileUp, ScanSearch, ListChecks, FileDown,
  FlaskConical, Play,
} from "lucide-react";
import { api, DashboardData, fmtBases, fmtDate, fmtInt } from "../api";
import { Badge, Btn, Card, EmptyState, Notice, Spinner, Stat } from "../components/ui";

const STEPS = [
  { icon: <FileUp size={18} />, title: "Load a target", text: "Paste a DNA sequence, upload a FASTA file, or pick a reference genome." },
  { icon: <ListChecks size={18} />, title: "Choose a guide", text: "Enter a spacer or pick from computationally suggested candidates." },
  { icon: <ScanSearch size={18} />, title: "Configure the scan", text: "Set PAM patterns, strand, mismatch tolerance and backend." },
  { icon: <FlaskConical size={18} />, title: "Run the analysis", text: "The engine scans every window with IUPAC-aware matching." },
  { icon: <FileDown size={18} />, title: "Explore & export", text: "Inspect alignments, charts and rankings; export CSV, JSON, HTML or PDF." },
];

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

  return (
    <div className="fade-in">
      <div className="hero">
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
          <div className="grid grid-4" style={{ marginBottom: 18 }}>
            <Stat label="Analyses run" value={fmtInt(dash.totals.analyses)} sub="saved CRISPR scans" />
            <Stat label="Bases scanned" value={fmtBases(dash.totals.bases)} sub="across all targets" tone="cyan" />
            <Stat label="Candidates" value={fmtInt(dash.totals.candidates)} sub={`${fmtInt(dash.totals.exact)} exact · ${fmtInt(dash.totals.near)} near`} tone="teal" />
            <Stat label="Ambiguous sites" value={fmtInt(dash.totals.ambiguous)} sub="IUPAC-tolerant matches" tone="violet" />
          </div>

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

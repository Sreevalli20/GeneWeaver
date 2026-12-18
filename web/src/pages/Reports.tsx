import { useEffect, useState } from "react";
import { ChevronDown, Download, Eye, FileCode2, FileJson2, FileSpreadsheet, FileText } from "lucide-react";
import { SavedAnalysisItem, api, fmtDate } from "../api";
import { Badge, Btn, Card, EmptyState, Notice, Spinner } from "../components/ui";

const FORMATS = [
  {
    id: "csv",
    label: "CSV",
    desc: "Ranked candidate table — opens in Excel / any spreadsheet.",
    icon: <FileSpreadsheet size={20} />,
    ext: "text/csv",
  },
  {
    id: "json",
    label: "JSON",
    desc: "Full machine-readable payload: settings, stats, every candidate.",
    icon: <FileJson2 size={20} />,
    ext: "application/json",
  },
  {
    id: "html",
    label: "HTML",
    desc: "Self-contained printable report with inline styling.",
    icon: <FileCode2 size={20} />,
    ext: "text/html",
  },
  {
    id: "pdf",
    label: "PDF",
    desc: "Printable PDF report generated with ReportLab.",
    icon: <FileText size={20} />,
    ext: "application/pdf",
  },
];

export default function Reports() {
  const [analyses, setAnalyses] = useState<SavedAnalysisItem[] | null>(null);
  const [selected, setSelected] = useState<string>(""); // "" = current session
  const [hasLive, setHasLive] = useState<boolean | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [previewOpen, setPreviewOpen] = useState(false);

  useEffect(() => {
    api.analyses()
      .then((r) => {
        setAnalyses(r.items);
        // Default to newest saved analysis if present.
        if (r.items[0]?.id) setSelected(r.items[0].id);
      })
      .catch((e) => setError(e.message));
    api.analysisStatus()
      .then((j) => setHasLive(j.summary !== null))
      .catch(() => setHasLive(false));
  }, []);

  const reportUrl = (fmt: string) => api.reportUrl(fmt, selected || undefined);
  const canDownload = selected !== "" || hasLive === true;

  return (
    <div className="fade-in">
      <div className="page-head">
        <h1 className="page-title">Reports</h1>
        <p className="page-sub">
          Export any completed analysis — the current session or a saved run —
          in four formats. Reports contain the real scan settings, sequence
          statistics and the full ranked candidate table.
        </p>
      </div>

      {error && <div style={{ marginBottom: 14 }}><Notice kind="err">{error}</Notice></div>}

      <Card title="Choose analysis" style={{ marginBottom: 16 }}>
        {!analyses ? <Spinner label="Loading…" /> : (
          <div className="input-row" style={{ alignItems: "center" }}>
            <select
              className="input" style={{ maxWidth: 460 }}
              value={selected}
              onChange={(e) => setSelected(e.target.value)}
            >
              <option value="">— Current session analysis —</option>
              {analyses.map((a) => (
                <option key={a.id} value={a.id ?? ""}>
                  {a.fasta_name ?? "analysis"} · {a.guide ?? ""} · {fmtDate(a.finished)}
                </option>
              ))}
            </select>
            {selected && (
              <Badge tone="cyan">saved {analyses.find((a) => a.id === selected)?.id}</Badge>
            )}
          </div>
        )}
        {hasLive === false && !selected && (
          <div style={{ marginTop: 10 }}>
            <Notice kind="warn">No analysis in the current session — pick a saved analysis above.</Notice>
          </div>
        )}
      </Card>

      <div className="grid grid-2">
        {FORMATS.map((f) => (
          <Card key={f.id} className="chart-card">
            <div style={{ display: "flex", gap: 14, alignItems: "flex-start" }}>
              <div style={{
                width: 42, height: 42, borderRadius: 11, flexShrink: 0,
                display: "grid", placeItems: "center",
                background: "linear-gradient(135deg, rgba(13,148,136,0.2), rgba(124,58,237,0.18))",
                border: "1px solid var(--border)", color: "var(--teal)",
              }}>
                {f.icon}
              </div>
              <div style={{ flex: 1 }}>
                <div style={{ display: "flex", alignItems: "center", gap: 10 }}>
                  <strong style={{ fontSize: 15 }}>{f.label}</strong>
                  <Badge>{f.ext}</Badge>
                </div>
                <p className="field-hint" style={{ margin: "4px 0 12px" }}>{f.desc}</p>
                <a href={canDownload ? reportUrl(f.id) : "#"}>
                  <Btn variant="primary" size="sm" disabled={!canDownload}>
                    <Download size={14} /> Download .{f.id}
                  </Btn>
                </a>
              </div>
            </div>
          </Card>
        ))}
      </div>

      <div style={{ marginTop: 22 }}>
        <button className="tab" onClick={() => setPreviewOpen((v) => !v)}>
          <span style={{ display: "inline-flex", alignItems: "center", gap: 8 }}>
            <ChevronDown size={16} style={{ transform: previewOpen ? "rotate(180deg)" : "none", transition: "transform .2s" }} />
            <Eye size={16} /> HTML report preview
          </span>
        </button>
        {previewOpen && canDownload && (
          <div className="fade-in" style={{ marginTop: 12 }}>
            <iframe
              title="HTML report preview"
              src={reportUrl("html")}
              sandbox=""
              style={{
                width: "100%", height: 620, border: "1px solid var(--border)",
                borderRadius: 14, background: "#fff",
              }}
            />
          </div>
        )}
        {previewOpen && !canDownload && (
          <div style={{ marginTop: 12 }}>
            <Notice kind="warn">No analysis available to preview — pick a saved analysis above.</Notice>
          </div>
        )}
      </div>

      <div style={{ marginTop: 18 }}>
        <Notice kind="info">
          Report contents: analysis settings (guide, PAM patterns, strands,
          mismatch tolerance, backend), real timings, sequence statistics,
          score-model explanation, and every ranked candidate with
          coordinates, strand, mismatches, PAM and heuristic score.
        </Notice>
      </div>

      {analyses && analyses.length === 0 && (
        <div style={{ marginTop: 16 }}>
          <Card>
            <EmptyState title="Nothing to export yet" icon={<FileText size={40} />}>
              Run an analysis first — completed runs are saved automatically
              and can be exported here.
            </EmptyState>
          </Card>
        </div>
      )}
    </div>
  );
}

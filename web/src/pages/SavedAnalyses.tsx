import { useEffect, useMemo, useState } from "react";
import { Link } from "react-router-dom";
import { Archive, ArrowUpDown, Download, GitCompareArrows, Search, Trash2 } from "lucide-react";
import {
  CompareResponse, SavedAnalysisItem, api, fmtBases, fmtDate, fmtInt, fmtSeconds,
} from "../api";
import { Badge, Btn, Card, EmptyState, Modal, Notice, Spinner } from "../components/ui";

type SortKey = "finished" | "candidate_count" | "fasta_name" | "elapsed_seconds";

export default function SavedAnalyses() {
  const [items, setItems] = useState<SavedAnalysisItem[] | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [q, setQ] = useState("");
  const [sortKey, setSortKey] = useState<SortKey>("finished");
  const [sortDir, setSortDir] = useState<1 | -1>(-1);
  const [selected, setSelected] = useState<Set<string>>(new Set());
  const [compare, setCompare] = useState<CompareResponse | null>(null);
  const [comparing, setComparing] = useState(false);
  const [deleteId, setDeleteId] = useState<string | null>(null);
  const [deleting, setDeleting] = useState(false);

  const load = () => {
    api.analyses()
      .then((r) => setItems(r.items))
      .catch((e) => setError(e.message));
  };
  useEffect(load, []);

  const filtered = useMemo(() => {
    let out = items ?? [];
    const needle = q.trim().toLowerCase();
    if (needle) {
      out = out.filter((a) =>
        [a.fasta_name, a.guide, a.backend, a.id]
          .filter(Boolean).join(" ").toLowerCase().includes(needle)
      );
    }
    const val = (a: SavedAnalysisItem): string | number => {
      const v = a[sortKey];
      return v === null || v === undefined ? "" : v;
    };
    return [...out].sort((x, y) => {
      const a = val(x), b = val(y);
      const cmp = typeof a === "number" && typeof b === "number"
        ? a - b
        : String(a).localeCompare(String(b));
      return cmp * sortDir;
    });
  }, [items, q, sortKey, sortDir]);

  const toggleSelect = (id: string) => {
    setSelected((s) => {
      const n = new Set(s);
      if (n.has(id)) n.delete(id); else if (n.size < 2) n.add(id); else n.delete([...n][0]), n.add(id);
      return n;
    });
  };

  const runCompare = async () => {
    const [a, b] = [...selected];
    if (!a || !b) return;
    setComparing(true);
    try {
      setCompare(await api.compare(a, b));
    } catch (e) {
      setError((e as Error).message);
    } finally {
      setComparing(false);
    }
  };

  const doDelete = async () => {
    if (!deleteId) return;
    setDeleting(true);
    try {
      await api.deleteAnalysis(deleteId);
      setDeleteId(null);
      setSelected((s) => { const n = new Set(s); n.delete(deleteId); return n; });
      load();
    } catch (e) {
      setError((e as Error).message);
    } finally {
      setDeleting(false);
    }
  };

  const sortBtn = (key: SortKey, label: string) => (
    <button
      className="tab"
      style={{ padding: "4px 8px", fontSize: 12.5 }}
      onClick={() => {
        if (sortKey === key) setSortDir((d) => (d === 1 ? -1 : 1));
        else { setSortKey(key); setSortDir(key === "finished" ? -1 : 1); }
      }}
    >
      {label} {sortKey === key ? (sortDir === 1 ? "↑" : "↓") : <ArrowUpDown size={10} style={{ verticalAlign: -1 }} />}
    </button>
  );

  return (
    <div className="fade-in">
      <div className="page-head">
        <h1 className="page-title">Saved Analyses</h1>
        <p className="page-sub">
          Every completed scan is persisted automatically. Reopen results,
          compare runs side-by-side, or export reports again.
        </p>
      </div>

      {error && <div style={{ marginBottom: 14 }}><Notice kind="err">{error}</Notice></div>}

      <Card
        title="Analysis history"
        icon={<Archive size={15} />}
        actions={
          <div style={{ display: "flex", gap: 10, alignItems: "center" }}>
            <div style={{ position: "relative" }}>
              <Search size={15} style={{ position: "absolute", left: 12, top: 13, color: "var(--muted)" }} />
              <input className="input" style={{ paddingLeft: 38, width: "min(300px, 62vw)" }}
                placeholder="Search target, guide, id…" value={q} onChange={(e) => setQ(e.target.value)} />
            </div>
            {selected.size === 2 && (
              <Btn size="sm" variant="violet" onClick={runCompare} disabled={comparing}>
                <GitCompareArrows size={14} /> {comparing ? "Comparing…" : "Compare"}
              </Btn>
            )}
          </div>
        }
      >
        {!items ? <Spinner label="Loading…" /> : filtered.length === 0 ? (
          <EmptyState
            title={items.length === 0 ? "No saved analyses" : "No matches"}
            icon={<Archive size={40} />}
            action={items.length === 0 ? <Link to="/workspace"><Btn variant="primary" size="sm">Run an analysis</Btn></Link> : undefined}
          >
            {items.length === 0
              ? "Completed analyses are saved automatically and can be reopened here."
              : "Try a different search term."}
          </EmptyState>
        ) : (
          <div className="table-wrap">
            <table className="tbl">
              <thead>
                <tr>
                  <th style={{ width: 30 }}></th>
                  <th>{sortBtn("finished", "Finished")}</th>
                  <th>{sortBtn("fasta_name", "Target")}</th>
                  <th>Guide</th>
                  <th>{sortBtn("candidate_count", "Candidates")}</th>
                  <th>{sortBtn("elapsed_seconds", "Time")}</th>
                  <th>Backend</th>
                  <th></th>
                </tr>
              </thead>
              <tbody>
                {filtered.map((a) => (
                  <tr key={a.id}>
                    <td onClick={(e) => e.stopPropagation()}>
                      <input type="checkbox" checked={selected.has(a.id ?? "")}
                        onChange={() => a.id && toggleSelect(a.id)}
                        style={{ accentColor: "#7c3aed" }} />
                    </td>
                    <td style={{ whiteSpace: "nowrap" }}>{fmtDate(a.finished)}</td>
                    <td>
                      <Link to={`/results?id=${a.id}`} style={{ color: "var(--text)", fontWeight: 600 }}>
                        {a.fasta_name ?? "—"}
                      </Link>
                      {a.reference ? <Badge tone="violet" > ref</Badge> : null}
                    </td>
                    <td className="mono">{a.guide ?? "—"}</td>
                    <td className="num">{fmtInt(a.candidate_count)}</td>
                    <td className="num">{fmtSeconds(a.elapsed_seconds)}</td>
                    <td><Badge>{a.backend ?? "—"}</Badge></td>
                    <td onClick={(e) => e.stopPropagation()} style={{ whiteSpace: "nowrap" }}>
                      <Link to={`/results?id=${a.id}`}><Btn size="sm" variant="ghost">Open</Btn></Link>{" "}
                      <a href={api.reportUrl("csv", a.id ?? "")}><Btn size="sm" variant="ghost" title="Export CSV"><Download size={13} /></Btn></a>{" "}
                      <Btn size="sm" variant="ghost" className="btn-danger" onClick={() => setDeleteId(a.id ?? null)} title="Delete">
                        <Trash2 size={13} />
                      </Btn>
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        )}
        {selected.size > 0 && (
          <div className="field-hint" style={{ marginTop: 10 }}>
            {selected.size === 1 ? "Select one more analysis to compare." : "2 analyses selected — click Compare."}
          </div>
        )}
      </Card>

      {compare && (
        <Card title="Comparison" icon={<GitCompareArrows size={15} />} style={{ marginTop: 16 }}>
          <div className="grid grid-2" style={{ marginBottom: 16 }}>
            <CompareSide label="A" c={compare.a} />
            <CompareSide label="B" c={compare.b} />
          </div>
          <div className="table-wrap">
            <table className="tbl">
              <thead><tr><th>Metric</th><th className="num">A</th><th className="num">B</th><th className="num">Δ (B−A)</th></tr></thead>
              <tbody>
                {Object.entries(compare.metrics).map(([k, m]) => (
                  <tr key={k}>
                    <td>{k.replace(/_/g, " ")}</td>
                    <td className="num">{fmtMetric(k, m.a)}</td>
                    <td className="num">{fmtMetric(k, m.b)}</td>
                    <td className="num" style={{ color: (m.delta ?? 0) > 0 ? "var(--teal)" : (m.delta ?? 0) < 0 ? "var(--rose)" : "var(--muted)" }}>
                      {m.delta === null ? "—" : `${m.delta > 0 ? "+" : ""}${fmtMetric(k, m.delta)}`}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <div style={{ display: "flex", gap: 18, marginTop: 14, flexWrap: "wrap" }}>
            <span className="field-hint">Same guide: <strong>{compare.same_guide ? "yes" : "no"}</strong></span>
            <span className="field-hint">Same target: <strong>{compare.same_target ? "yes" : "no"}</strong></span>
            <span className="field-hint">
              Strands A: {compare.strand.a["+"] ?? 0}+/ {compare.strand.a["-"] ?? 0}− ·
              B: {compare.strand.b["+"] ?? 0}+/ {compare.strand.b["-"] ?? 0}−
            </span>
          </div>
          <div style={{ marginTop: 14 }}>
            <Btn size="sm" variant="ghost" onClick={() => setCompare(null)}>Close comparison</Btn>
          </div>
        </Card>
      )}

      {deleteId && (
        <Modal
          title="Delete saved analysis?"
          onClose={() => setDeleteId(null)}
          footer={
            <>
              <Btn variant="ghost" onClick={() => setDeleteId(null)}>Cancel</Btn>
              <Btn variant="danger" onClick={doDelete} disabled={deleting}>
                {deleting ? "Deleting…" : "Delete permanently"}
              </Btn>
            </>
          }
        >
          <p>
            This removes the stored result payload for{" "}
            <strong>{items?.find((a) => a.id === deleteId)?.fasta_name ?? deleteId}</strong>.
            This cannot be undone.
          </p>
        </Modal>
      )}
    </div>
  );
}

function fmtMetric(key: string, v: number | null): string {
  if (v === null) return "—";
  if (key.includes("seconds") || key.includes("elapsed") || key.includes("total")) return fmtSeconds(v);
  if (key === "mean_score") return v.toFixed(2);
  return fmtInt(Math.round(v * 100) / 100);
}

function CompareSide({ label, c }: { label: string; c: CompareResponse["a"] }) {
  const s = c.summary;
  return (
    <div style={{ border: "1px solid var(--border)", borderRadius: 12, padding: 16, background: "#0b1322" }}>
      <Badge tone={label === "A" ? "cyan" : "violet"}>{label}</Badge>{" "}
      <strong>{s.fasta_name}</strong>
      <div className="detail-grid" style={{ marginTop: 12 }}>
        <div className="kv"><span className="k">Guide</span><span className="v mono">{s.guide}</span></div>
        <div className="kv"><span className="k">Finished</span><span className="v">{fmtDate(c.finished)}</span></div>
        <div className="kv"><span className="k">Candidates</span><span className="v">{fmtInt(s.candidate_count)}</span></div>
        <div className="kv"><span className="k">Backend</span><span className="v">{s.processing_method}</span></div>
        <div className="kv"><span className="k">PAM</span><span className="v">{s.pam_patterns.join(", ")}</span></div>
        <div className="kv"><span className="k">Max mismatches</span><span className="v">{s.max_mismatches}</span></div>
      </div>
    </div>
  );
}

import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { useSearchParams } from "react-router-dom";
import {
  ArrowLeft, Dna, Download, Filter, Search, X,
} from "lucide-react";
import {
  AlignmentPayload, AnalysisSummary, CandidateRow, ResultsPage,
  api, fmtBases, fmtDate, fmtInt, fmtSeconds,
} from "../api";
import {
  Badge, Btn, Card, EmptyState, Field, Notice, Spinner,
} from "../components/ui";
import {
  CompositionChart, GuideMismatchFreq, MismatchDist, PositionHist,
  PositionMap, StrandDonut,
} from "../components/charts";

const CHART_LIMIT = 5000;

interface CategoryCounts {
  exact: number;
  ambiguous: number;
  mismatched: number;
}

function categorize(items: CandidateRow[]): CategoryCounts {
  const out: CategoryCounts = { exact: 0, ambiguous: 0, mismatched: 0 };
  for (const c of items) {
    const hasAmb = (c.ambiguous_positions?.length ?? 0) > 0;
    if (hasAmb) out.ambiguous++;
    else if (c.mismatches === 0) out.exact++;
    else out.mismatched++;
  }
  return out;
}

export default function Results() {
  const [params, setParams] = useSearchParams();
  const savedId = params.get("id");

  const [summary, setSummary] = useState<AnalysisSummary | null>(null);
  const [meta, setMeta] = useState<{ fasta_name?: string; finished?: string | null; genome_available?: boolean } | null>(null);
  const [allItems, setAllItems] = useState<CandidateRow[]>([]);
  const [allTotal, setAllTotal] = useState(0);
  const [page, setPage] = useState<ResultsPage | null>(null);
  const [loading, setLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);
  const [jobMsg, setJobMsg] = useState<string | null>(null);

  // explorer filters
  const [q, setQ] = useState("");
  const [fStrand, setFStrand] = useState("");
  const [fType, setFType] = useState("");
  const [fMinMm, setFMinMm] = useState("");
  const [fMaxMm, setFMaxMm] = useState("");
  const [fMinScore, setFMinScore] = useState("");
  const [fMaxScore, setFMaxScore] = useState("");
  const [fPam, setFPam] = useState("");
  const [offset, setOffset] = useState(0);
  const PAGE_SIZE = 100;

  const [selectedRank, setSelectedRank] = useState<number | null>(null);
  const [alignment, setAlignment] = useState<AlignmentPayload | null>(null);
  const [alignLoading, setAlignLoading] = useState(false);

  const filters = useMemo(() => ({
    q: q || undefined,
    strand: fStrand || undefined,
    match_type: fType || undefined,
    min_mismatches: fMinMm === "" ? undefined : Number(fMinMm),
    max_mismatches: fMaxMm === "" ? undefined : Number(fMaxMm),
    min_score: fMinScore === "" ? undefined : Number(fMinScore),
    max_score: fMaxScore === "" ? undefined : Number(fMaxScore),
    pam_compatible: fPam === "" ? undefined : fPam === "yes",
  }), [q, fStrand, fType, fMinMm, fMaxMm, fMinScore, fMaxScore, fPam]);

  // ---------- initial load ----------
  useEffect(() => {
    let cancelled = false;
    setLoading(true);
    setError(null);
    (async () => {
      try {
        if (savedId) {
          const [m, r] = await Promise.all([
            api.analysis(savedId),
            api.analysisResults(savedId, { limit: CHART_LIMIT }),
          ]);
          if (cancelled) return;
          setMeta(m);
          setSummary(m.summary);
          setAllItems(r.items);
          setAllTotal(r.total);
        } else {
          // live session: poll until an analysis exists
          const deadline = Date.now() + 30000;
          let job = await api.analysisStatus();
          while (job.status === "running" && Date.now() < deadline) {
            await new Promise((r) => setTimeout(r, 500));
            job = await api.analysisStatus();
          }
          if (cancelled) return;
          if (job.status === "running") {
            setJobMsg("An analysis is still running — it will appear here when finished.");
            setLoading(false);
            return;
          }
          if (!job.summary) {
            setError("No analysis has been run yet in this session.");
            setLoading(false);
            return;
          }
          const r = await api.results({ limit: CHART_LIMIT });
          if (cancelled) return;
          setSummary(job.summary);
          setAllItems(r.items);
          setAllTotal(r.total);
        }
        setLoading(false);
      } catch (e) {
        if (!cancelled) { setError((e as Error).message); setLoading(false); }
      }
    })();
    return () => { cancelled = true; };
  }, [savedId]);

  // ---------- explorer fetch (server-side filters) ----------
  const fetchPage = useCallback(async () => {
    try {
      const f = { ...filters, limit: PAGE_SIZE, offset };
      const r = savedId ? await api.analysisResults(savedId, f) : await api.results(f);
      setPage(r);
    } catch (e) {
      setError((e as Error).message);
    }
  }, [filters, offset, savedId]);

  useEffect(() => {
    setOffset(0);
  }, [filters]);

  useEffect(() => {
    if (!loading && summary) fetchPage();
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [filters, offset, loading, savedId]);

  // ---------- alignment detail ----------
  const openCandidate = async (rank: number) => {
    setSelectedRank(rank);
    setAlignLoading(true);
    setAlignment(null);
    try {
      const a = savedId ? await api.analysisAlignment(savedId, rank) : await api.alignment(rank);
      setAlignment(a);
    } catch (e) {
      setError((e as Error).message);
    } finally {
      setAlignLoading(false);
    }
  };

  const counts = useMemo(() => categorize(allItems), [allItems]);
  const guideLen = summary?.guide.length ?? allItems[0]?.guide.length ?? 0;

  if (loading) {
    return <div style={{ padding: 60 }}><Spinner label="Loading analysis…" /></div>;
  }

  if (error && !summary) {
    return (
      <div className="fade-in">
        <Notice kind="err">{error}</Notice>
        <div style={{ marginTop: 14 }}>
          <a href="/workspace"><Btn variant="ghost" size="sm"><ArrowLeft size={14} /> Back to workspace</Btn></a>
        </div>
      </div>
    );
  }

  if (!summary) {
    return (
      <div className="fade-in">
        <Card>
          <EmptyState
            title="No results to show"
            icon={<Dna size={40} />}
            action={<a href="/workspace"><Btn variant="primary" size="sm">Start an analysis</Btn></a>}
          >
            {jobMsg ?? "Run a scan in the DNA Workspace — results appear here automatically."}
          </EmptyState>
        </Card>
      </div>
    );
  }

  const reportBase = savedId ? `?analysis_id=${savedId}` : "";

  return (
    <div className="fade-in">
      <div className="page-head" style={{ display: "flex", justifyContent: "space-between", alignItems: "flex-start", gap: 16, flexWrap: "wrap" }}>
        <div>
          <h1 className="page-title">Analysis Results</h1>
          <p className="page-sub">
            {summary.fasta_name} · guide <span className="mono">{summary.guide}</span> ·{" "}
            {fmtDate(meta?.finished)} {savedId && <Badge tone="cyan">saved</Badge>}
          </p>
        </div>
        <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
          <Badge tone="teal">{summary.processing_method || summary.backend}</Badge>
          <Badge>PAM {summary.pam_patterns.join(", ")}</Badge>
          <Badge>{summary.strands.map((s) => (s === "+" ? "+" : "−")).join(" / ")}</Badge>
          <Badge>≤{summary.max_mismatches} mm</Badge>
          <Badge tone={summary.require_pam ? "green" : "amber"}>{summary.require_pam ? "PAM required" : "PAM optional"}</Badge>
        </div>
      </div>

      {error && <div style={{ marginBottom: 14 }}><Notice kind="err">{error}</Notice></div>}

      {/* ---- summary stats ---- */}
      <div className="grid grid-4" style={{ marginBottom: 18 }}>
        <div className="stat">
          <div className="stat-label">Candidates</div>
          <div className="stat-value teal">{fmtInt(summary.candidate_count)}</div>
          <div className="stat-sub">{fmtInt(summary.matches_found)} raw matches · {fmtSeconds(summary.elapsed_seconds)}</div>
        </div>
        <div className="stat">
          <div className="stat-label">Exact matches</div>
          <div className="stat-value cyan">{fmtInt(counts.exact)}</div>
          <div className="stat-sub">zero mismatches, unambiguous</div>
        </div>
        <div className="stat">
          <div className="stat-label">Ambiguous / near</div>
          <div className="stat-value violet">{fmtInt(counts.ambiguous + counts.mismatched)}</div>
          <div className="stat-sub">{fmtInt(counts.ambiguous)} with IUPAC ambiguity</div>
        </div>
        <div className="stat">
          <div className="stat-label">Mismatched</div>
          <div className="stat-value amber">{fmtInt(counts.mismatched)}</div>
          <div className="stat-sub">mean score {summary.score_summary.mean_score ?? "—"} / 100</div>
        </div>
      </div>

      {/* ---- position map ---- */}
      <Card title="Genomic position map" icon={<Dna size={15} />} style={{ marginBottom: 16 }}>
        {allItems.length ? (
          <PositionMap candidates={allItems} stats={summary.sequence_stats} />
        ) : (
          <EmptyState title="No candidates">This guide produced zero hits under the current settings.</EmptyState>
        )}
        {allTotal > allItems.length && (
          <div className="field-hint" style={{ marginTop: 8 }}>
            Showing first {fmtInt(allItems.length)} of {fmtInt(allTotal)} candidates in overview charts.
          </div>
        )}
      </Card>

      {/* ---- charts ---- */}
      {allItems.length > 0 && (
        <div className="grid grid-2" style={{ marginBottom: 16 }}>
          <Card title="Strand distribution" className="chart-card">
            <StrandDonut candidates={allItems} />
          </Card>
          <Card title="Mismatch distribution" className="chart-card">
            <MismatchDist candidates={allItems} />
          </Card>
          <Card title="Candidate density along target" className="chart-card">
            <PositionHist candidates={allItems} stats={summary.sequence_stats} />
          </Card>
          <Card title="Mismatch frequency per guide position" className="chart-card">
            <GuideMismatchFreq candidates={allItems} />
            <div className="field-hint">Blue = PAM-proximal seed region (last 8 nt)</div>
          </Card>
          <Card title="Nucleotide composition" className="chart-card">
            <CompositionChart stats={summary.sequence_stats} />
          </Card>
          <Card title="Sequence summary" className="chart-card">
            <div className="detail-grid">
              <div className="kv"><span className="k">Total bases</span><span className="v">{fmtBases(summary.sequence_stats.total_bases)}</span></div>
              <div className="kv"><span className="k">Records</span><span className="v">{summary.sequence_stats.record_count}</span></div>
              <div className="kv"><span className="k">GC content</span><span className="v">{summary.sequence_stats.gc_percent}%</span></div>
              <div className="kv"><span className="k">Ambiguous bases</span><span className="v">{fmtInt(summary.sequence_stats.ambiguous_count)}</span></div>
              <div className="kv"><span className="k">Windows evaluated</span><span className="v">{fmtInt(summary.scan_stats.windows_evaluated)}</span></div>
              <div className="kv"><span className="k">Bases processed</span><span className="v">{fmtBases(summary.scan_stats.bases_processed)}</span></div>
              <div className="kv"><span className="k">Scan time</span><span className="v">{fmtSeconds(summary.elapsed_seconds)}</span></div>
              <div className="kv"><span className="k">Score range</span><span className="v">{summary.score_summary.min_score ?? "—"} – {summary.score_summary.max_score ?? "—"}</span></div>
            </div>
            <div style={{ marginTop: 12 }}>
              <Badge tone="amber">experimental heuristic score</Badge>{" "}
              <span className="field-hint">geneware-heuristic-v1 — not a validated biological prediction</span>
            </div>
          </Card>
        </div>
      )}

      {/* ---- candidate explorer ---- */}
      <Card
        title="Candidate explorer"
        icon={<Search size={15} />}
        actions={
          <div style={{ display: "flex", gap: 8 }}>
            {savedId
              ? <a href={api.reportUrl("csv", savedId)}><Btn size="sm" variant="ghost"><Download size={13} /> CSV</Btn></a>
              : <a href={api.reportUrl("csv")}><Btn size="sm" variant="ghost"><Download size={13} /> CSV</Btn></a>}
          </div>
        }
      >
        <div className="filterbar" style={{ marginBottom: 14 }}>
          <div className="field" style={{ flex: 2, minWidth: 180 }}>
            <label className="field-label"><Filter size={11} style={{ verticalAlign: -1 }} /> Search</label>
            <input className="input" placeholder="chromosome, sequence, PAM…" value={q} onChange={(e) => setQ(e.target.value)} />
          </div>
          <div className="field">
            <label className="field-label">Strand</label>
            <select className="input" value={fStrand} onChange={(e) => setFStrand(e.target.value)}>
              <option value="">Both</option><option value="+">Forward +</option><option value="-">Reverse −</option>
            </select>
          </div>
          <div className="field">
            <label className="field-label">Match type</label>
            <select className="input" value={fType} onChange={(e) => setFType(e.target.value)}>
              <option value="">All</option><option value="exact">Exact</option>
              <option value="near">Near</option><option value="ambiguous">Ambiguous</option>
            </select>
          </div>
          <div className="field">
            <label className="field-label">Mismatches</label>
            <div style={{ display: "flex", gap: 6 }}>
              <input className="input" type="number" min={0} placeholder="min" value={fMinMm} onChange={(e) => setFMinMm(e.target.value)} />
              <input className="input" type="number" min={0} placeholder="max" value={fMaxMm} onChange={(e) => setFMaxMm(e.target.value)} />
            </div>
          </div>
          <div className="field">
            <label className="field-label">Score</label>
            <div style={{ display: "flex", gap: 6 }}>
              <input className="input" type="number" min={0} max={100} placeholder="min" value={fMinScore} onChange={(e) => setFMinScore(e.target.value)} />
              <input className="input" type="number" min={0} max={100} placeholder="max" value={fMaxScore} onChange={(e) => setFMaxScore(e.target.value)} />
            </div>
          </div>
          <div className="field">
            <label className="field-label">PAM</label>
            <select className="input" value={fPam} onChange={(e) => setFPam(e.target.value)}>
              <option value="">Any</option><option value="yes">Compatible</option><option value="no">Incompatible</option>
            </select>
          </div>
        </div>

        {page && (
          <div className="field-hint" style={{ marginBottom: 8 }}>
            {fmtInt(page.total)} of {fmtInt(page.unfiltered_total)} candidates
          </div>
        )}

        <div className="table-wrap">
          <table className="tbl">
            <thead>
              <tr>
                <th className="num">#</th><th>Target</th><th>Coordinates</th>
                <th>Strand</th><th className="num">MM</th><th>PAM</th>
                <th>Match</th><th className="num">Score</th>
              </tr>
            </thead>
            <tbody>
              {(page?.items ?? []).map((c) => (
                <tr
                  key={c.rank}
                  className={selectedRank === c.rank ? "selected" : ""}
                  onClick={() => openCandidate(c.rank)}
                >
                  <td className="num" style={{ color: "var(--muted)" }}>{c.rank}</td>
                  <td className="mono">{c.chromosome}</td>
                  <td className="mono">{c.start.toLocaleString()}–{c.end.toLocaleString()}</td>
                  <td><Badge tone={c.strand === "+" ? "cyan" : "violet"}>{c.strand === "+" ? "+" : "−"}</Badge></td>
                  <td className="num">{c.mismatches}{(c.ambiguous_positions?.length ?? 0) > 0 ? " •" : ""}</td>
                  <td className="mono">{c.pam}</td>
                  <td>
                    <Badge tone={c.match_type === "exact" ? "green" : "amber"}>
                      {c.match_type === "exact" ? "exact" : (c.ambiguous_positions?.length ?? 0) > 0 ? "ambiguous" : "near"}
                    </Badge>
                  </td>
                  <td className="num"><strong>{c.score.toFixed(1)}</strong></td>
                </tr>
              ))}
              {page && page.items.length === 0 && (
                <tr><td colSpan={8} style={{ textAlign: "center", color: "var(--muted)", padding: 26 }}>
                  No candidates match the current filters.
                </td></tr>
              )}
            </tbody>
          </table>
        </div>

        {page && page.total > PAGE_SIZE && (
          <div style={{ display: "flex", gap: 10, alignItems: "center", marginTop: 12 }}>
            <Btn size="sm" variant="ghost" disabled={offset === 0} onClick={() => setOffset(Math.max(0, offset - PAGE_SIZE))}>← Prev</Btn>
            <span className="field-hint">{offset + 1}–{Math.min(offset + PAGE_SIZE, page.total)} of {page.total}</span>
            <Btn size="sm" variant="ghost" disabled={offset + PAGE_SIZE >= page.total} onClick={() => setOffset(offset + PAGE_SIZE)}>Next →</Btn>
          </div>
        )}
      </Card>

      {/* ---- candidate detail ---- */}
      {selectedRank !== null && (
        <Card
          title={`Candidate #${selectedRank} detail`}
          icon={<Dna size={15} />}
          style={{ marginTop: 16 }}
          actions={<Btn size="sm" variant="ghost" onClick={() => { setSelectedRank(null); setAlignment(null); }}><X size={14} /> Close</Btn>}
        >
          {alignLoading || !alignment ? <Spinner label="Loading alignment…" /> : (
            <CandidateDetail a={alignment} guideLen={guideLen} />
          )}
        </Card>
      )}
    </div>
  );
}

// ---------------------------------------------------------------------------

function ContextHighlight({
  ctx, ranges,
}: {
  ctx: string;
  ranges: { s: number; e: number; color: string }[];
}) {
  const sorted = [...ranges].sort((a, b) => a.s - b.s);
  const parts: { text: string; color?: string }[] = [];
  let pos = 0;
  for (const r of sorted) {
    const s = Math.max(0, Math.min(r.s, ctx.length));
    const e = Math.max(s, Math.min(r.e, ctx.length));
    if (s > pos) parts.push({ text: ctx.slice(pos, s) });
    if (e > s) parts.push({ text: ctx.slice(s, e), color: r.color });
    pos = Math.max(pos, e);
  }
  if (pos < ctx.length) parts.push({ text: ctx.slice(pos) });
  return (
    <>
      {parts.map((p, i) =>
        p.color ? (
          <mark key={i} style={{ background: p.color, color: "#e0f2fe", borderRadius: 3, padding: "0 1px" }}>{p.text}</mark>
        ) : (
          <span key={i}>{p.text}</span>
        )
      )}
    </>
  );
}

function CandidateDetail({ a, guideLen }: { a: AlignmentPayload; guideLen: number }) {
  const seedStart = Math.max(0, guideLen - 8);
  const mmSet = new Set(a.mismatch_positions);
  const ambSet = new Set(a.ambiguous_positions);
  const sb = a.score_breakdown as Record<string, number | boolean | number[]>;

  // plus-strand context highlighting
  const ctxStart = a.start - a.plus_offset;
  const ctxEnd = a.end - a.plus_offset;
  const pamCtxStart = a.pam_start - a.plus_offset;
  const pamCtxEnd = a.pam_end - a.plus_offset;
  const ctx = a.plus_context || "";

  const rows: { label: string; text: string; cls: (i: number) => string }[] = [
    {
      label: "guide 5′→3′",
      text: a.guide,
      cls: (i) => (mmSet.has(i) ? "mismatch" : ambSet.has(i) ? "ambiguous" : "match"),
    },
    {
      label: a.strand === "+" ? "target +" : "target −",
      text: a.matched_sequence,
      cls: (i) => (mmSet.has(i) ? "mismatch" : ambSet.has(i) ? "ambiguous" : "match"),
    },
  ];

  return (
    <div className="fade-in">
      <div className="grid grid-4" style={{ marginBottom: 16 }}>
        <div className="stat"><div className="stat-label">Score</div><div className="stat-value teal">{a.score.toFixed(1)}</div></div>
        <div className="stat"><div className="stat-label">Coordinates</div><div className="stat-value" style={{ fontSize: 17 }}>{a.chromosome}:{a.start}–{a.end}</div></div>
        <div className="stat"><div className="stat-label">Strand</div><div className="stat-value">{a.strand === "+" ? "Forward" : "Reverse"}</div></div>
        <div className="stat"><div className="stat-label">PAM</div><div className="stat-value mono" style={{ fontSize: 18 }}>{a.pam}</div></div>
      </div>

      <div className="detail-grid" style={{ marginBottom: 16 }}>
        <div className="kv"><span className="k">Match type</span><span className="v">{a.match_type}</span></div>
        <div className="kv"><span className="k">Mismatches</span><span className="v">{a.mismatches} @ {a.mismatch_positions.join(", ") || "—"}</span></div>
        <div className="kv"><span className="k">Ambiguous positions</span><span className="v">{a.ambiguous_positions.join(", ") || "—"}</span></div>
        <div className="kv"><span className="k">PAM compatible</span><span className="v">{a.pam_compatible ? "yes" : "no"}</span></div>
        <div className="kv"><span className="k">PAM footprint</span><span className="v">{a.pam_start}–{a.pam_end}</span></div>
        <div className="kv"><span className="k">Guide length</span><span className="v">{a.guide.length} nt</span></div>
      </div>

      {/* alignment */}
      <div style={{ marginBottom: 8 }} className="field-label">Alignment (seed region shaded)</div>
      {rows.map((r) => (
        <div key={r.label} className="aln-row" style={{ marginBottom: 5 }}>
          <span className="aln-label">{r.label}</span>
          <span className="aln-track">
            {r.text.split("").map((ch, i) => (
              <span key={i} className={`aln-base ${r.cls(i)} ${i >= seedStart ? "seed" : ""}`}>{ch}</span>
            ))}
            <span style={{ width: 10 }} />
            {a.pam_sequence.split("").map((ch, i) => (
              <span key={`p${i}`} className="aln-base pam" title="PAM">{ch}</span>
            ))}
          </span>
        </div>
      ))}
      <div className="field-hint" style={{ margin: "6px 0 14px" }}>
        <span className="aln-base match" style={{ display: "inline-grid", width: 14, height: 16, fontSize: 9 }}>A</span> match{" "}
        <span className="aln-base mismatch" style={{ display: "inline-grid", width: 14, height: 16, fontSize: 9 }}>A</span> mismatch{" "}
        <span className="aln-base ambiguous" style={{ display: "inline-grid", width: 14, height: 16, fontSize: 9 }}>A</span> ambiguous{" "}
        <span className="aln-base pam" style={{ display: "inline-grid", width: 14, height: 16, fontSize: 9 }}>A</span> PAM
      </div>

      {/* genomic context */}
      {ctx && (
        <>
          <div className="field-label" style={{ marginBottom: 6 }}>Genomic context (plus strand)</div>
          <div className="seq-preview" style={{ maxHeight: 120 }}>
            <ContextHighlight ctx={ctx} ranges={[
              { s: ctxStart, e: ctxEnd, color: "rgba(56,189,248,0.25)" },
              { s: pamCtxStart, e: pamCtxEnd, color: "rgba(167,139,250,0.3)" },
            ]} />
          </div>
          <div className="field-hint" style={{ marginTop: 4 }}>
            <span style={{ color: "#7dd3fc" }}>■</span> protospacer{" "}
            <span style={{ color: "#c4b5fd" }}>■</span> PAM footprint
          </div>
        </>
      )}

      {/* score breakdown */}
      <div className="field-label" style={{ margin: "16px 0 8px" }}>Score breakdown — {String(sb.score_model ?? "geneware-heuristic-v1")}</div>
      <div className="table-wrap">
        <table className="tbl">
          <tbody>
            <tr><td>Base score</td><td className="num">100.0</td></tr>
            <tr><td>Mismatches ({String(sb.mismatches ?? a.mismatches)}) × 10</td><td className="num">−{Number(sb.mismatch_penalty ?? 0).toFixed(1)}</td></tr>
            <tr><td>Seed-region mismatches ({String(sb.seed_mismatches ?? 0)}) × 5</td><td className="num">−{Number(sb.seed_penalty ?? 0).toFixed(1)}</td></tr>
            <tr><td>PAM penalty</td><td className="num">−{Number(sb.pam_penalty ?? 0).toFixed(1)}</td></tr>
            <tr><td>Ambiguity ({Array.isArray(sb.ambiguous_positions) ? sb.ambiguous_positions.length : 0} positions) × 2</td><td className="num">−{Number(sb.ambiguity_penalty ?? 0).toFixed(1)}</td></tr>
            <tr><td><strong>Final score</strong></td><td className="num"><strong>{a.score.toFixed(1)}</strong></td></tr>
          </tbody>
        </table>
      </div>
      <Notice kind="info" >
        This ranking is an experimental heuristic for triage — not an
        experimentally validated prediction of guide activity or off-target
        cleavage.
      </Notice>
    </div>
  );
}

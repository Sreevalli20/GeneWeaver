import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { Link, useSearchParams } from "react-router-dom";
import {
  ArrowLeft, Dna, Download, Filter, Search, X,
} from "lucide-react";
import {
  AlignmentPayload, AnalysisSummary, CandidateRow, ResultsPage,
  ScanDiagnostics, api, fmtBases, fmtDate, fmtInt, fmtSeconds,
} from "../api";
import {
  Badge, Btn, Card, EmptyState, Notice, Spinner,
} from "../components/ui";
import SequenceMap from "../components/SequenceMap";
import {
  CompositionChart, GuideMismatchFreq, MismatchDist, PositionHist,
  ScanMismatchHist, StrandDonut,
} from "../components/charts";

const CHART_LIMIT = 5000;
const EXPORTS = ["csv", "json", "html", "pdf"] as const;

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
  const [params] = useSearchParams();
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
  const [filtersOpen, setFiltersOpen] = useState(false);
  const [offset, setOffset] = useState(0);
  const PAGE_SIZE = 100;

  const [selectedRank, setSelectedRank] = useState<number | null>(null);
  const [alignment, setAlignment] = useState<AlignmentPayload | null>(null);
  const [alignLoading, setAlignLoading] = useState(false);
  const autoSelected = useRef(false);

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

  const activeFilterCount = [
    q, fStrand, fType, fMinMm, fMaxMm, fMinScore, fMaxScore, fPam,
  ].filter((v) => v !== "").length;

  const clearFilters = () => {
    setQ(""); setFStrand(""); setFType(""); setFMinMm(""); setFMaxMm("");
    setFMinScore(""); setFMaxScore(""); setFPam("");
  };

  // ---------- initial load ----------
  useEffect(() => {
    let cancelled = false;
    setLoading(true);
    setError(null);
    setSelectedRank(null);
    setAlignment(null);
    autoSelected.current = false;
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

  // auto-select the top candidate once results arrive
  useEffect(() => {
    if (page && page.items.length && !autoSelected.current) {
      autoSelected.current = true;
      openCandidate(page.items[0].rank);
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [page]);

  // ---------- selection ----------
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

  const selectFromMap = (c: CandidateRow) => {
    openCandidate(c.rank);
    // if the candidate isn't on the current page, jump to its page
    if (page && !page.items.some((i) => i.rank === c.rank)) {
      const idx = allItems.findIndex((i) => i.rank === c.rank);
      if (idx >= 0) setOffset(Math.floor(idx / PAGE_SIZE) * PAGE_SIZE);
    }
  };

  const counts = useMemo(() => categorize(allItems), [allItems]);
  const guideLen = summary?.guide.length ?? allItems[0]?.guide.length ?? 0;
  const maxMmInData = useMemo(
    () => (allItems.length ? Math.min(8, Math.max(...allItems.map((c) => c.mismatches))) : 0),
    [allItems]
  );

  const diag: ScanDiagnostics | null = summary?.scan_diagnostics ?? null;
  const hasCandidates = (summary?.candidate_count ?? 0) > 0;
  const mapRecords = useMemo(() => {
    if (diag?.records?.length) {
      return diag.records.map((r) => ({ id: r.id, length: r.length }));
    }
    return (summary?.sequence_stats.per_record ?? []).map((r) => ({
      id: r.id, length: r.length,
    }));
  }, [diag, summary]);

  if (loading) {
    return <div style={{ padding: 60 }}><Spinner label="Loading analysis…" /></div>;
  }

  if (error && !summary) {
    return (
      <div className="fade-in">
        <Notice kind="err">{error}</Notice>
        <div style={{ marginTop: 14 }}>
          <Link to="/workspace"><Btn variant="ghost" size="sm"><ArrowLeft size={14} /> Back to workspace</Btn></Link>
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
            action={<Link to="/workspace"><Btn variant="primary" size="sm">Start an analysis</Btn></Link>}
          >
            {jobMsg ?? "Run a scan in the DNA Workspace — results appear here automatically."}
          </EmptyState>
        </Card>
      </div>
    );
  }

  const strandFilterActive = fStrand !== "";
  const mmFilterActive = fMinMm !== "" || fMaxMm !== "";
  const mmChartActive = !mmFilterActive ? null
    : fMinMm === fMaxMm ? Number(fMinMm)
    : null;

  return (
    <div className="fade-in">
      {/* ---------- header ---------- */}
      <div className="res-head">
        <div>
          <h1 className="page-title">Analysis results</h1>
          <p className="page-sub">
            <strong style={{ color: "var(--text)" }}>{summary.fasta_name}</strong>
            {" · "}guide <span className="mono">{summary.guide}</span>
            {" · "}{fmtDate(meta?.finished)}
            {savedId && <> <Badge tone="cyan">saved</Badge></>}
          </p>
        </div>
        <div className="config-chips">
          <Badge tone="teal">{summary.processing_method || summary.backend}</Badge>
          <Badge>PAM {summary.pam_patterns.join(", ")}</Badge>
          <Badge>{summary.strands.map((s) => (s === "+" ? "+" : "−")).join(" / ")}</Badge>
          <Badge>≤{summary.max_mismatches} mm</Badge>
          <Badge tone={summary.require_pam ? "green" : "amber"}>{summary.require_pam ? "PAM required" : "PAM optional"}</Badge>
          <span style={{ width: 6 }} />
          {EXPORTS.map((f) => (
            <a key={f} href={api.reportUrl(f, savedId ?? undefined)} title={`Download ${f.toUpperCase()} report`}>
              <Btn size="sm" variant="ghost"><Download size={13} /> {f.toUpperCase()}</Btn>
            </a>
          ))}
        </div>
      </div>

      {error && <div style={{ marginBottom: 14 }}><Notice kind="err">{error}</Notice></div>}

      {/* ---------- summary ---------- */}
      <div className="grid grid-4" style={{ marginBottom: 16 }}>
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

      {/* ---------- target sequence map (always rendered) ---------- */}
      <Card title="Target sequence map" icon={<Dna size={15} />} style={{ marginBottom: 16 }}>
        {mapRecords.length ? (
          <SequenceMap
            records={mapRecords}
            candidates={allItems}
            diagnostics={diag}
            analysisId={savedId ?? undefined}
            selectedRank={selectedRank}
            onSelect={selectFromMap}
          />
        ) : (
          <EmptyState title="Sequence unavailable" icon={<Dna size={36} />}>
            The target sequence is not available for this saved analysis
            (original FASTA missing and no inline sequence stored).
            Scan statistics below are still accurate.
          </EmptyState>
        )}
        {allTotal > allItems.length && (
          <div className="field-hint" style={{ marginTop: 8 }}>
            Showing first {fmtInt(allItems.length)} of {fmtInt(allTotal)} candidates in overview charts.
          </div>
        )}
      </Card>

      {/* ---------- scan coverage + composition (always rendered) ---------- */}
      <div className="grid grid-3" style={{ marginBottom: 16 }}>
        <Card title="Scan coverage" className="chart-card">
          <div className="detail-grid">
            <div className="kv"><span className="k">Target length</span><span className="v">{fmtBases(summary.sequence_stats.total_bases)}</span></div>
            <div className="kv"><span className="k">Records</span><span className="v">{summary.sequence_stats.record_count}</span></div>
            <div className="kv"><span className="k">Guide length</span><span className="v">{diag?.guide_length ?? guideLen} nt</span></div>
            <div className="kv"><span className="k">PAM</span><span className="v">{summary.pam_patterns.join(", ")} ({diag?.pam_length ?? "—"} nt)</span></div>
            <div className="kv"><span className="k">Windows evaluated</span><span className="v">{fmtInt(diag?.windows?.total ?? summary.scan_stats.windows_evaluated)}</span></div>
            <div className="kv"><span className="k">Forward / reverse</span><span className="v">{fmtInt(diag?.windows?.forward)} / {fmtInt(diag?.windows?.reverse)}</span></div>
            <div className="kv"><span className="k">PAM-compatible windows</span><span className="v">{fmtInt(diag?.pam_compatible_windows?.total)}</span></div>
            <div className="kv"><span className="k">Near hits ≤{summary.max_mismatches} mm</span><span className="v">{diag?.near_hits_within_tolerance != null ? fmtInt(diag.near_hits_within_tolerance) : "—"}</span></div>
            <div className="kv"><span className="k">PAM-rejected near hits</span><span className="v">{diag?.near_hits_pam_incompatible != null ? fmtInt(diag.near_hits_pam_incompatible) : "—"}</span></div>
            <div className="kv"><span className="k">Strands scanned</span><span className="v">{summary.strands.map((s) => (s === "+" ? "forward" : "reverse")).join(" + ")}</span></div>
            <div className="kv"><span className="k">Mismatch tolerance</span><span className="v">≤ {summary.max_mismatches}</span></div>
            <div className="kv"><span className="k">Scan time</span><span className="v">{fmtSeconds(summary.elapsed_seconds)}</span></div>
          </div>
          {diag?.windows_by_mismatches_available === false && (
            <div className="field-hint" style={{ marginTop: 10 }}>
              {(diag?.total_bases ?? 0) > 2_000_000
                ? "Per-mismatch histogram unavailable — target exceeds the 2,000,000 bp diagnostics budget."
                : "No windows were evaluated, so there is no mismatch distribution to show."}
            </div>
          )}
          <div style={{ marginTop: 12 }}>
            <Badge tone="amber">experimental heuristic score</Badge>{" "}
            <span className="field-hint">not a validated biological prediction</span>
          </div>
        </Card>
        <Card title="Windows within mismatch tolerance" className="chart-card">
          {diag?.windows_by_mismatches ? (
            <ScanMismatchHist
              hist={diag.windows_by_mismatches}
              maxMm={summary.max_mismatches}
              nearHits={diag.near_hits_within_tolerance}
              pamBad={diag.near_hits_pam_incompatible}
            />
          ) : (
            <EmptyState title="Histogram unavailable" icon={<Dna size={30} />}>
              {diag?.available === false
                ? "Scan diagnostics could not be computed for this run."
                : (diag?.windows?.total ?? 1) === 0
                  ? "No windows were evaluated — the target is too short for a guide+PAM footprint."
                  : "Per-window mismatch data unavailable for this target size or analysis age — rerun the scan to measure it."}
            </EmptyState>
          )}
        </Card>
        <Card title="Nucleotide composition" className="chart-card">
          <CompositionChart stats={summary.sequence_stats} />
          <div className="detail-grid" style={{ marginTop: 10 }}>
            <div className="kv"><span className="k">GC content</span><span className="v">{summary.sequence_stats.gc_percent}%</span></div>
            <div className="kv"><span className="k">Ambiguous bases</span><span className="v">{fmtInt(summary.sequence_stats.ambiguous_count)}</span></div>
            <div className="kv"><span className="k">Raw matches</span><span className="v">{fmtInt(summary.matches_found)}</span></div>
          </div>
        </Card>
      </div>

      {hasCandidates ? (
        <>
          {/* ---------- candidate analysis charts ---------- */}
          <div className="grid grid-3" style={{ marginBottom: 16 }}>
            <Card title="Strand distribution" className="chart-card">
              <StrandDonut candidates={allItems} active={strandFilterActive ? fStrand : undefined}
                           onSelect={(s) => setFStrand(s)} />
            </Card>
            <Card title="Mismatch distribution" className="chart-card">
              <MismatchDist candidates={allItems} activeMm={mmChartActive}
                            onSelect={(mm) => {
                              if (mm === null) { setFMinMm(""); setFMaxMm(""); }
                              else { setFMinMm(String(mm)); setFMaxMm(String(mm)); }
                            }} />
            </Card>
            <Card title="Candidate density along target" className="chart-card">
              <PositionHist candidates={allItems} stats={summary.sequence_stats} />
            </Card>
            <Card title="Mismatch frequency per guide position" className="chart-card">
              <GuideMismatchFreq candidates={allItems} />
              <div className="field-hint">Blue = PAM-proximal seed region (last 8 nt)</div>
            </Card>
          </div>

          {/* ---------- candidate explorer ---------- */}
          <Card
        title="Candidate explorer"
        icon={<Search size={15} />}
        actions={
          <div style={{ display: "flex", gap: 8, alignItems: "center" }}>
            {activeFilterCount > 0 && (
              <Btn size="sm" variant="ghost" onClick={clearFilters}><X size={13} /> Clear filters</Btn>
            )}
            <Btn size="sm" variant={filtersOpen ? "primary" : "ghost"}
                 onClick={() => setFiltersOpen((v) => !v)}>
              <Filter size={13} /> Filters
              {activeFilterCount > 0 && <Badge tone="teal">{activeFilterCount}</Badge>}
            </Btn>
          </div>
        }
      >
        {/* active filter chips */}
        {activeFilterCount > 0 && (
          <div style={{ display: "flex", gap: 8, flexWrap: "wrap", marginBottom: 12 }}>
            {q && <Chip label={`search: ${q}`} onClear={() => setQ("")} />}
            {fStrand && <Chip label={`strand ${fStrand === "+" ? "forward" : "reverse"}`} onClear={() => setFStrand("")} />}
            {fType && <Chip label={`type: ${fType}`} onClear={() => setFType("")} />}
            {(fMinMm !== "" || fMaxMm !== "") && (
              <Chip label={`mm ${fMinMm || "0"}–${fMaxMm || "∞"}`} onClear={() => { setFMinMm(""); setFMaxMm(""); }} />
            )}
            {(fMinScore !== "" || fMaxScore !== "") && (
              <Chip label={`score ${fMinScore || "0"}–${fMaxScore || "100"}`} onClear={() => { setFMinScore(""); setFMaxScore(""); }} />
            )}
            {fPam && <Chip label={`PAM ${fPam === "yes" ? "compatible" : "incompatible"}`} onClear={() => setFPam("")} />}
          </div>
        )}

        {filtersOpen && (
          <div className="filterbar fade-in" style={{ marginBottom: 14, padding: 14, border: "1px solid var(--border-soft)", borderRadius: 10, background: "var(--inset)" }}>
            <div className="field" style={{ flex: 2, minWidth: 180 }}>
              <label className="field-label"><Search size={11} style={{ verticalAlign: -1 }} /> Search</label>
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
        )}

        <div className="explorer">
          {/* ---------- candidate list ---------- */}
          <div>
            {page && (
              <div className="field-hint" style={{ marginBottom: 8 }}>
                {fmtInt(page.total)} of {fmtInt(page.unfiltered_total)} candidates
                {page.total !== page.unfiltered_total && ` · ${activeFilterCount} filter${activeFilterCount === 1 ? "" : "s"} active`}
              </div>
            )}
            <div className="table-wrap cand-list">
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
                      <td className="num" style={{ minWidth: 90 }}>
                        <div style={{ display: "flex", alignItems: "center", gap: 8, justifyContent: "flex-end" }}>
                          <div className="scorebar"><div style={{ width: `${Math.max(0, Math.min(100, c.score))}%` }} /></div>
                          <strong>{c.score.toFixed(1)}</strong>
                        </div>
                      </td>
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
          </div>

          {/* ---------- detail panel ---------- */}
          <div className="cand-detail">
            {selectedRank === null ? (
              <Card>
                <EmptyState title="No candidate selected" icon={<Dna size={36} />}>
                  Click a tick on the position map or a row in the table to
                  inspect its alignment, PAM and score breakdown.
                </EmptyState>
              </Card>
            ) : (
              <Card
                title={`Candidate #${selectedRank}`}
                icon={<Dna size={15} />}
                actions={<Btn size="sm" variant="ghost" onClick={() => { setSelectedRank(null); setAlignment(null); }}><X size={14} /> Close</Btn>}
              >
                {alignLoading || !alignment ? <Spinner label="Loading alignment…" /> : (
                  <CandidateDetail a={alignment} guideLen={guideLen} maxMm={maxMmInData} />
                )}
              </Card>
            )}
          </div>
        </div>
          </Card>
        </>
      ) : (
        <ZeroHit summary={summary} diag={diag} />
      )}
    </div>
  );
}

// ---------------------------------------------------------------------------
// Zero-candidate analysis — explains the real reason no windows passed,
// using measured scan diagnostics only.
// ---------------------------------------------------------------------------

function ZeroHit({
  summary, diag,
}: { summary: AnalysisSummary; diag: ScanDiagnostics | null }) {
  const winTotal = diag?.windows?.total ?? summary.scan_stats.windows_evaluated;
  const guideLen = diag?.guide_length ?? summary.guide.length;
  const pamLen = diag?.pam_length ?? 3;
  const minLen = guideLen + pamLen;
  const near = diag?.near_hits_within_tolerance;
  const pamBad = diag?.near_hits_pam_incompatible;
  const guideAmbiguous = /[^ACGT]/.test(summary.guide);

  const reasons: { title: string; detail: string }[] = [];
  if (winTotal === 0) {
    reasons.push({
      title: "No windows could be evaluated",
      detail:
        `Every target record is shorter than guide (${guideLen} nt) + ` +
        `PAM (${pamLen} nt) = ${minLen} nt, so the engine had no complete ` +
        `protospacer+PAM footprint to test. ${fmtBases(summary.sequence_stats.total_bases)} ` +
        `total bases were parsed but ${fmtInt(summary.scan_stats.windows_evaluated)} windows fit.`,
    });
  } else if (near === 0 || near === null) {
    reasons.push({
      title: "No window matched the guide within tolerance",
      detail:
        diag?.windows_by_mismatches_available
          ? `0 of ${fmtInt(winTotal)} evaluated windows matched the ` +
            `${guideLen}-nt guide within ≤${summary.max_mismatches} ` +
            `IUPAC-aware mismatch${summary.max_mismatches === 1 ? "" : "es"} ` +
            `on the scanned strand${summary.strands.length > 1 ? "s" : ""}.`
          : `${fmtInt(winTotal)} windows were evaluated but none produced ` +
            `a candidate under the configured criteria.`,
    });
  } else {
    const rejected = pamBad ?? near;
    reasons.push({
      title: `${fmtInt(near)} near-match window${near === 1 ? "" : "s"} failed the PAM filter`,
      detail:
        summary.require_pam
          ? `${fmtInt(rejected)} of ${fmtInt(near)} windows matched the guide ` +
            `within ≤${summary.max_mismatches} mismatches but had no PAM ` +
            `compatible with ${summary.pam_patterns.join(", ")}. ` +
            (diag?.pam_compatible_windows?.total
              ? `${fmtInt(diag.pam_compatible_windows.total)} PAM-compatible ` +
                `window${diag.pam_compatible_windows.total === 1 ? "" : "s"} exist ` +
                `in the target, but none coincided with a guide match.`
              : "No PAM-compatible window exists in the target at all.")
          : "Windows matched but were filtered out by the remaining criteria.",
    });
  }

  reasons.push({
    title: "Matching criteria applied",
    detail:
      `guide ${summary.guide} (${guideLen} nt, ${guideAmbiguous ? "contains IUPAC ambiguity — intersection matching" : "unambiguous"}) · ` +
      `PAM ${summary.pam_patterns.join(", ")} ${summary.require_pam ? "required" : "optional"} · ` +
      `≤${summary.max_mismatches} mismatches · ` +
      `${summary.strands.map((s) => (s === "+" ? "forward" : "reverse")).join(" + ")} strand${summary.strands.length > 1 ? "s" : ""} · ` +
      `IUPAC-aware base comparison.`,
  });

  return (
    <Card title="Zero candidates — scan analysis" icon={<Dna size={15} />}>
      <div className="grid grid-2" style={{ gap: 14 }}>
        <div>
          {reasons.map((r, i) => (
            <div key={i} style={{ marginBottom: 14 }}>
              <div style={{ fontWeight: 700, fontSize: 14, marginBottom: 4 }}>{r.title}</div>
              <div className="field-hint" style={{ lineHeight: 1.6 }}>{r.detail}</div>
            </div>
          ))}
          <div style={{ display: "flex", gap: 10, flexWrap: "wrap", marginTop: 6 }}>
            <Link to="/workspace"><Btn variant="primary" size="sm"><Dna size={13} /> New scan</Btn></Link>
            <Link to="/history"><Btn variant="ghost" size="sm">Saved analyses</Btn></Link>
          </div>
        </div>
        <div>
          <div className="section-label">What to try</div>
          <ul className="field-hint" style={{ paddingLeft: 18, lineHeight: 1.8, margin: 0 }}>
            <li>Increase the mismatch tolerance (currently ≤{summary.max_mismatches}).</li>
            <li>Relax the PAM requirement or try additional PAM patterns.</li>
            <li>Check the guide orientation — reverse-complement it and rescan.</li>
            <li>Scan a larger target region containing the intended site.</li>
            {guideAmbiguous && <li>This guide contains IUPAC codes (e.g. S = G/C); matching is ambiguity-aware, which widens hits rather than narrowing them.</li>}
          </ul>
          {diag?.notes?.map((n, i) => (
            <div key={i} className="field-hint" style={{ marginTop: 10 }}>{n}</div>
          ))}
        </div>
      </div>
    </Card>
  );
}

function Chip({ label, onClear }: { label: string; onClear: () => void }) {
  return (
    <span className="chip">
      {label}
      <button onClick={onClear} aria-label={`Remove filter ${label}`}><X size={10} /></button>
    </span>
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

function CandidateDetail({ a, guideLen, maxMm }: { a: AlignmentPayload; guideLen: number; maxMm: number }) {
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
      <div className="grid grid-4" style={{ marginBottom: 14 }}>
        <div className="stat"><div className="stat-label">Score</div><div className="stat-value teal">{a.score.toFixed(1)}</div></div>
        <div className="stat"><div className="stat-label">Coordinates</div><div className="stat-value" style={{ fontSize: 22 }}>{a.chromosome}:{a.start.toLocaleString()}–{a.end.toLocaleString()}</div></div>
        <div className="stat"><div className="stat-label">Strand</div><div className="stat-value">{a.strand === "+" ? "Forward" : "Reverse"}</div></div>
        <div className="stat"><div className="stat-label">PAM</div><div className="stat-value mono" style={{ fontSize: 24 }}>{a.pam}</div></div>
      </div>

      <div className="detail-grid" style={{ marginBottom: 16 }}>
        <div className="kv"><span className="k">Match type</span><span className="v">{a.match_type}</span></div>
        <div className="kv"><span className="k">Mismatches</span><span className="v">{a.mismatches} @ {a.mismatch_positions.join(", ") || "—"}</span></div>
        <div className="kv"><span className="k">Ambiguous positions</span><span className="v">{a.ambiguous_positions.join(", ") || "—"}</span></div>
        <div className="kv"><span className="k">PAM compatible</span><span className="v">{a.pam_compatible ? "yes" : "no"}</span></div>
        <div className="kv"><span className="k">PAM footprint</span><span className="v">{a.pam_start.toLocaleString()}–{a.pam_end.toLocaleString()}</span></div>
        <div className="kv"><span className="k">Guide length</span><span className="v">{a.guide.length} nt</span></div>
      </div>

      {/* alignment */}
      <div className="section-label">Guide–target alignment (seed region shaded)</div>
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
        <span className="aln-base match" style={{ display: "inline-grid", width: 20, height: 24, fontSize: 12 }}>A</span> match{" "}
        <span className="aln-base mismatch" style={{ display: "inline-grid", width: 20, height: 24, fontSize: 12 }}>A</span> mismatch{" "}
        <span className="aln-base ambiguous" style={{ display: "inline-grid", width: 20, height: 24, fontSize: 12 }}>A</span> ambiguous{" "}
        <span className="aln-base pam" style={{ display: "inline-grid", width: 20, height: 24, fontSize: 12 }}>A</span> PAM
        {maxMm > 0 && <> · up to {maxMm} mismatches allowed</>}
      </div>

      {/* genomic context */}
      {ctx && (
        <>
          <div className="section-label">Genomic context (plus strand)</div>
          <div className="seq-preview" style={{ maxHeight: 180 }}>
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
      <div className="section-label" style={{ marginTop: 18 }}>Score breakdown — {String(sb.score_model ?? "geneware-heuristic-v1")}</div>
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

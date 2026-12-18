import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { useNavigate } from "react-router-dom";
import {
  Check, ChevronDown, Dna, FileUp, FlaskConical, Library,
  Play, Sparkles, Upload, X,
} from "lucide-react";
import {
  api, GenomePayload, GenomeLibraryItem, GuideSuggestResponse,
  JobStatus, SequencePreview, fmtBases, fmtInt,
} from "../api";
import {
  Badge, Btn, Card, EmptyState, Field, Notice, Spinner,
} from "../components/ui";

type TargetMode = "paste" | "upload" | "library" | "example";

/** Extract raw sequence (+ optional name) from pasted text that may
 *  contain FASTA headers. Returns an error string for multi-record input. */
function unwrapPasted(raw: string): { sequence: string; name?: string } | { error: string } {
  const text = raw.trim();
  if (!text.includes(">")) return { sequence: text };
  const records: { header: string; seq: string[] }[] = [];
  let cur: { header: string; seq: string[] } | null = null;
  for (const line of text.split(/\r?\n/)) {
    const t = line.trim();
    if (!t) continue;
    if (t.startsWith(">")) {
      cur = { header: t.slice(1).trim(), seq: [] };
      records.push(cur);
    } else if (cur) {
      cur.seq.push(t);
    } else {
      // sequence lines before any header — treat as raw sequence
      return { sequence: text.split(/\r?\n/).filter((l) => !l.trim().startsWith(">")).join(" ") };
    }
  }
  if (records.length === 0) return { sequence: text };
  if (records.length > 1) {
    return { error: "Pasted FASTA contains multiple records — upload it as a file instead so you can pick a record." };
  }
  const r = records[0];
  return { sequence: r.seq.join(""), name: r.header.split(/\s+/)[0] || undefined };
}

const IUPAC_LEGEND: [string, string][] = [
  ["A C G T", "unambiguous"],
  ["R Y S W K M", "purine / pyrimidine / strong / weak / keto / amino"],
  ["B D H V N", "not-A / not-C / not-G / not-T / any base"],
];

export default function Workspace() {
  const navigate = useNavigate();

  // ---- target ----
  const [mode, setMode] = useState<TargetMode>("paste");
  const [sequence, setSequence] = useState("");
  const [seqName, setSeqName] = useState("");
  const [preview, setPreview] = useState<SequencePreview | null>(null);
  const [previewErr, setPreviewErr] = useState<string | null>(null);
  const [previewLoading, setPreviewLoading] = useState(false);

  const [genome, setGenome] = useState<GenomePayload>({ loaded: false });
  const [library, setLibrary] = useState<GenomeLibraryItem[]>([]);
  const [selectedRecord, setSelectedRecord] = useState<string>(""); // "" = all records
  const [uploading, setUploading] = useState(false);
  const [genomeError, setGenomeError] = useState<string | null>(null);
  const fileRef = useRef<HTMLInputElement>(null);

  // ---- guide ----
  const [guide, setGuide] = useState("");
  const [suggestions, setSuggestions] = useState<GuideSuggestResponse | null>(null);
  const [suggesting, setSuggesting] = useState(false);
  const [suggestErr, setSuggestErr] = useState<string | null>(null);

  // ---- scan config ----
  const [pam, setPam] = useState("NGG");
  const [maxMm, setMaxMm] = useState(1);
  const [strands, setStrands] = useState<string[]>(["+", "-"]);
  const [requirePam, setRequirePam] = useState(true);
  const [backend, setBackend] = useState("auto");
  const [advOpen, setAdvOpen] = useState(false);
  const [chunkSize, setChunkSize] = useState(1_000_000);
  const [overlap, setOverlap] = useState(64);

  // ---- run state ----
  const [job, setJob] = useState<JobStatus | null>(null);
  const [runError, setRunError] = useState<string | null>(null);
  const pollRef = useRef<number | null>(null);

  // ---------- data loading ----------
  const refreshGenome = useCallback(async () => {
    try {
      const [g, lib] = await Promise.all([api.genome(), api.genomes()]);
      setGenome(g);
      setLibrary(lib.items);
      setGenomeError(null);
    } catch (e) {
      setGenomeError((e as Error).message);
    }
  }, []);

  useEffect(() => { refreshGenome(); }, [refreshGenome]);

  // debounced live sequence preview
  useEffect(() => {
    if (mode !== "paste") { setPreview(null); setPreviewErr(null); return; }
    const raw = sequence.trim();
    if (!raw) { setPreview(null); setPreviewErr(null); return; }
    const unwrapped = unwrapPasted(raw);
    if ("error" in unwrapped) { setPreview(null); setPreviewErr(unwrapped.error); setPreviewLoading(false); return; }
    setPreviewLoading(true);
    const t = window.setTimeout(() => {
      api.sequencePreview(unwrapped.sequence)
        .then((p) => { setPreview(p); setPreviewErr(null); })
        .catch((e) => { setPreview(null); setPreviewErr(e.message); })
        .finally(() => setPreviewLoading(false));
    }, 450);
    return () => window.clearTimeout(t);
  }, [sequence, mode]);

  useEffect(() => () => { if (pollRef.current) window.clearInterval(pollRef.current); }, []);

  // ---------- actions ----------
  const onUpload = async (file: File) => {
    setUploading(true);
    setGenomeError(null);
    try {
      const g = await api.uploadGenome(file);
      setGenome(g);
      setSelectedRecord("");
      setMode("upload");
      await refreshGenome();
    } catch (e) {
      setGenomeError((e as Error).message);
    } finally {
      setUploading(false);
      if (fileRef.current) fileRef.current.value = "";
    }
  };

  const loadLibrary = async (name: string) => {
    setGenomeError(null);
    try {
      const g = await api.loadGenome(name);
      setGenome(g);
      setSelectedRecord("");
      setMode("library");
    } catch (e) {
      setGenomeError((e as Error).message);
    }
  };

  const loadExample = async () => {
    setGenomeError(null);
    try {
      const g = await api.loadExampleGenome();
      setGenome(g);
      setSelectedRecord("");
      setMode("example");
    } catch (e) {
      setGenomeError((e as Error).message);
    }
  };

  const pasted = useMemo(() => {
    if (mode !== "paste" || !sequence.trim()) return null;
    const u = unwrapPasted(sequence);
    return "error" in u ? null : u;
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [mode, sequence]);

  const suggestSource = useMemo(() => {
    if (mode === "paste") return pasted ? { sequence: pasted.sequence } : null;
    if (genome.loaded) {
      const rec = selectedRecord
        || (genome.records?.length === 1 ? genome.records[0].id : "");
      return rec ? { record: rec } : null;
    }
    return null;
  }, [mode, sequence, genome.loaded, genome.records, selectedRecord]);

  const runSuggest = async () => {
    setSuggestErr(null);
    setSuggestions(null);
    if (!suggestSource) {
      setSuggestErr(
        genome.loaded && (genome.records?.length ?? 0) > 1
          ? "Select a single FASTA record above to generate suggestions."
          : "Load or paste a target sequence first."
      );
      return;
    }
    setSuggesting(true);
    try {
      const res = await api.suggestGuides({
        ...suggestSource,
        pam_pattern: pam || "NGG",
        guide_len: 20,
        limit: 12,
      });
      setSuggestions(res);
    } catch (e) {
      setSuggestErr((e as Error).message);
    } finally {
      setSuggesting(false);
    }
  };

  const pollJob = () => {
    if (pollRef.current) window.clearInterval(pollRef.current);
    pollRef.current = window.setInterval(async () => {
      try {
        const j = await api.analysisStatus();
        setJob(j);
        if (j.status !== "running") {
          if (pollRef.current) window.clearInterval(pollRef.current);
          pollRef.current = null;
          if (j.status === "done") navigate("/results");
        }
      } catch { /* transient poll failure — keep polling */ }
    }, 400);
  };

  // ---------- readiness ----------
  const guideValid = guide.trim().length >= 10 && guide.trim().length <= 30;
  const pams = pam.split(",").map((s) => s.trim()).filter(Boolean);
  const targetReady = mode === "paste" ? pasted !== null : genome.loaded;
  const running = job?.status === "running";

  const canRun = useMemo(() => {
    if (running) return false;
    if (!guideValid || !targetReady) return false;
    if (!pams.length || !strands.length) return false;
    return true;
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [running, guide, pam, strands, targetReady]);

  const runAnalysis = async () => {
    setRunError(null);
    const cfg = {
      guide: guide.trim(),
      pam_patterns: pams,
      strands,
      max_mismatches: maxMm,
      require_pam: requirePam,
      backend,
    };
    try {
      if (mode === "paste") {
        if (!pasted) { setRunError("Fix the pasted sequence first."); return; }
        await api.analyzeSequence({
          ...cfg,
          sequence: pasted.sequence,
          name: seqName.trim() || pasted.name || undefined,
        });
      } else if (selectedRecord) {
        await api.analyzeSequence({
          ...cfg,
          record: selectedRecord,
          name: seqName.trim() || undefined,
        });
      } else {
        await api.analyze(cfg);
      }
      pollJob();
    } catch (e) {
      setRunError((e as Error).message);
    }
  };

  const cancelRun = async () => {
    try { await api.cancelAnalysis(); } catch { /* ignore */ }
  };

  // ---------- render helpers ----------
  const records = genome.records ?? [];
  const stats = genome.stats;
  const comp = preview?.acgt_counts ?? stats?.base_counts ?? null;

  const stepDone = [targetReady, guideValid, false];
  const stepActive = running ? 2 : (!targetReady ? 0 : !guideValid ? 1 : 2);

  return (
    <div className="fade-in">
      <div className="page-head">
        <h1 className="page-title">New analysis</h1>
        <p className="page-sub">
          Provide a target, pick or enter a guide, tune the scan, and run the
          real alignment engine — results open automatically when finished.
        </p>
      </div>

      <Stepper active={stepActive} done={stepDone} running={running} />

      <div className="workspace">
        {/* ============ LEFT: target + guide ============ */}
        <div>
          <Card title="1 · Target sequence" icon={<Dna size={15} />}>
            <div className="seg" style={{ marginBottom: 16, flexWrap: "wrap" }}>
              {([
                ["paste", "Paste sequence"],
                ["upload", "Upload FASTA"],
                ["library", "Library"],
                ["example", "Example"],
              ] as [TargetMode, string][]).map(([v, l]) => (
                <button key={v} className={mode === v ? "on" : ""} onClick={() => setMode(v)}>
                  {l}
                </button>
              ))}
            </div>

            {mode === "paste" && (
              <>
                <Field label="DNA sequence" hint="IUPAC codes allowed (N, R, Y…). U is normalised to T.">
                  <textarea
                    className="input"
                    rows={9}
                    placeholder={"> paste raw sequence or a small FASTA here\nACGTACGT…"}
                    value={sequence}
                    onChange={(e) => setSequence(e.target.value)}
                    spellCheck={false}
                  />
                </Field>
                <Field label="Target name (optional)">
                  <input className="input" value={seqName} onChange={(e) => setSeqName(e.target.value)} placeholder="e.g. my-gene-construct" />
                </Field>
                {preview && !previewLoading && (
                  <div className="field-hint" style={{ display: "flex", gap: 14, flexWrap: "wrap", marginTop: -6 }}>
                    <span><strong style={{ color: "var(--text)" }}>{fmtInt(preview.length)}</strong> bp</span>
                    <span><strong style={{ color: "var(--teal)" }}>{preview.gc_percent}%</strong> GC</span>
                    <span><strong style={{ color: "var(--violet)" }}>{fmtInt(preview.ambiguous_count)}</strong> ambiguous</span>
                  </div>
                )}
              </>
            )}

            {mode === "upload" && (
              <>
                <input
                  ref={fileRef} type="file" accept=".fasta,.fa,.fna"
                  style={{ display: "none" }}
                  onChange={(e) => e.target.files?.[0] && onUpload(e.target.files[0])}
                />
                <div
                  className="dropzone"
                  onClick={() => fileRef.current?.click()}
                  onDragOver={(e) => { e.preventDefault(); e.currentTarget.classList.add("over"); }}
                  onDragLeave={(e) => e.currentTarget.classList.remove("over")}
                  onDrop={(e) => {
                    e.preventDefault(); e.currentTarget.classList.remove("over");
                    const f = e.dataTransfer.files?.[0];
                    if (f) onUpload(f);
                  }}
                >
                  {uploading ? <Spinner label="Uploading & parsing…" /> : (
                    <>
                      <Upload size={26} style={{ color: "var(--teal)", marginBottom: 8 }} />
                      <div style={{ fontWeight: 600 }}>Drop a FASTA file or click to browse</div>
                      <div className="field-hint" style={{ marginTop: 4 }}>
                        .fasta / .fa / .fna — up to 512 MiB, multi-record files supported
                      </div>
                    </>
                  )}
                </div>
                {genome.loaded && (
                  <Notice kind="info" >
                    Loaded <strong>{genome.filename}</strong> — {fmtInt(stats?.total_bases)} bp
                    across {fmtInt(stats?.record_count)} record(s).
                  </Notice>
                )}
              </>
            )}

            {mode === "library" && (
              library.length === 0 ? (
                <EmptyState title="Library is empty" icon={<Library size={40} />}>
                  FASTA files you upload are kept in the genome library and can be
                  reloaded here after restarts.
                </EmptyState>
              ) : (
                <div style={{ display: "flex", flexDirection: "column", gap: 8 }}>
                  {library.map((g) => (
                    <div key={g.name} className="sugg-item" style={{ cursor: "default" }}>
                      <Library size={16} style={{ color: "var(--violet)", flexShrink: 0 }} />
                      <div style={{ flex: 1, minWidth: 0 }}>
                        <div style={{ fontWeight: 600, fontSize: 13 }}>{g.name}</div>
                        <div className="field-hint">
                          {fmtBases(g.size_bytes)} · {g.stats ? `${fmtInt(g.stats.total_bases)} bp · ${g.stats.record_count} rec` : "stats unavailable"}
                        </div>
                      </div>
                      {g.loaded
                        ? <Badge tone="green">loaded</Badge>
                        : <Btn size="sm" variant="ghost" onClick={() => loadLibrary(g.name)}>Load</Btn>}
                    </div>
                  ))}
                </div>
              )
            )}

            {mode === "example" && (
              <>
                <Notice kind="info">
                  The bundled example FASTA is real reference data shipped with
                  GeneWeaver for demonstration — it is not a personal genome.
                </Notice>
                <div style={{ marginTop: 14 }}>
                  <Btn variant="primary" onClick={loadExample} disabled={genome.loaded && genome.filename === "example.fasta"}>
                    <Dna size={15} /> Load example genome
                  </Btn>
                  {genome.loaded && genome.filename === "example.fasta" && (
                    <Badge tone="green" > loaded</Badge>
                  )}
                </div>
              </>
            )}

            {genomeError && <div style={{ marginTop: 12 }}><Notice kind="err">{genomeError}</Notice></div>}

            {/* sequence composition / record picker */}
            {mode !== "paste" && genome.loaded && stats && (
              <div style={{ marginTop: 16, borderTop: "1px solid var(--border-soft)", paddingTop: 14 }}>
                <div className="grid grid-4" style={{ marginBottom: 14 }}>
                  <div className="stat"><div className="stat-label">Total bases</div><div className="stat-value">{fmtBases(stats.total_bases)}</div></div>
                  <div className="stat"><div className="stat-label">Records</div><div className="stat-value">{stats.record_count}</div></div>
                  <div className="stat"><div className="stat-label">GC content</div><div className="stat-value teal">{stats.gc_percent}%</div></div>
                  <div className="stat"><div className="stat-label">Ambiguous</div><div className="stat-value violet">{fmtInt(stats.ambiguous_count)}</div></div>
                </div>
                {records.length > 1 ? (
                  <Field label="Scan target" hint="Pick one record, or scan all records in the file.">
                    <select className="input" value={selectedRecord} onChange={(e) => setSelectedRecord(e.target.value)}>
                      <option value="">All records ({records.length})</option>
                      {records.map((r) => (
                        <option key={r.id} value={r.id}>
                          {r.id} — {fmtBases(r.length)} · GC {r.gc_percent}%
                        </option>
                      ))}
                    </select>
                  </Field>
                ) : records.length === 1 ? (
                  <div className="field-hint">
                    Single-record FASTA: <strong>{records[0].id}</strong> ({fmtBases(records[0].length)})
                  </div>
                ) : null}
                {records.length > 0 && records.length <= 12 && (
                  <div className="table-wrap" style={{ marginTop: 10 }}>
                    <table className="tbl">
                      <thead><tr><th>Record</th><th className="num">Length</th><th className="num">GC%</th></tr></thead>
                      <tbody>
                        {records.map((r) => (
                          <tr key={r.id}
                              className={r.id === selectedRecord ? "selected" : ""}
                              onClick={() => setSelectedRecord(r.id === selectedRecord ? "" : r.id)}>
                            <td className="mono">{r.id}</td>
                            <td className="num">{fmtBases(r.length)}</td>
                            <td className="num">{r.gc_percent}%</td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                )}
              </div>
            )}
          </Card>

          {/* composition for pasted sequence */}
          {mode === "paste" && preview && !previewLoading && (
            <Card title="Sequence composition" icon={<FlaskConical size={15} />} style={{ marginTop: 16 }}>
              <SequenceStatsView preview={preview} />
            </Card>
          )}
          {mode === "paste" && previewLoading && (
            <Card title="Sequence composition" icon={<FlaskConical size={15} />} style={{ marginTop: 16 }}>
              <Spinner label="Analysing sequence…" />
            </Card>
          )}
          {mode === "paste" && !preview && !previewLoading && sequence.trim() && previewErr && (
            <Card title="Sequence composition" style={{ marginTop: 16 }}>
              <Notice kind="err">{previewErr}</Notice>
            </Card>
          )}

          {/* ============ guide ============ */}
          <Card title="2 · Guide RNA" icon={<Sparkles size={15} />} style={{ marginTop: 16 }}>
            <Field label="Guide spacer (10–30 nt, IUPAC allowed)" hint="5′→3′ spacer sequence; reverse-complement matches are found automatically.">
              <input
                className="input mono input-lg" value={guide}
                onChange={(e) => setGuide(e.target.value.toUpperCase())}
                placeholder="e.g. CCCGGGGAAAACCCCGGGG"
                maxLength={40}
                spellCheck={false}
              />
            </Field>
            <div style={{ display: "flex", gap: 10, alignItems: "center", flexWrap: "wrap" }}>
              <Btn variant="ghost" size="sm" onClick={runSuggest} disabled={suggesting || !targetReady}>
                {suggesting ? <Spinner /> : <Sparkles size={14} />} Suggest guides
              </Btn>
              {guide.trim() ? (
                <Badge tone={guideValid ? "green" : "amber"}>
                  {guide.trim().length} nt{guideValid ? "" : " — needs 10–30"}
                </Badge>
              ) : (
                <span className="field-hint">or pick a suggestion below</span>
              )}
            </div>
            {suggestErr && <div style={{ marginTop: 10 }}><Notice kind="err">{suggestErr}</Notice></div>}

            {suggestions && (
              <div style={{ marginTop: 14 }}>
                <Notice kind="info">
                  {suggestions.count} computational suggestion{suggestions.count === 1 ? "" : "s"}
                  {suggestions.truncated ? ` (first ${fmtBases(suggestions.scanned_length)} scanned)` : ""}.
                  Ranked by GC balance & ambiguity — <strong>not validated guides</strong>.
                </Notice>
                <div style={{ maxHeight: 320, overflowY: "auto", marginTop: 10, paddingRight: 4 }}>
                  {suggestions.candidates.map((c) => {
                    const active = guide === c.guide;
                    return (
                      <div key={`${c.strand}-${c.start}`} className="sugg-item"
                           style={active ? { borderColor: "rgba(45,212,191,0.6)", background: "rgba(45,212,191,0.07)" } : {}}
                           onClick={() => setGuide(c.guide)} title="Click to use as guide">
                        <span className="sugg-guide" style={{ color: "var(--teal)" }}>{c.guide}</span>
                        <span className="field-hint">PAM {c.pam}</span>
                        <Badge tone={c.strand === "+" ? "cyan" : "violet"}>{c.strand}</Badge>
                        <span className="field-hint" style={{ marginLeft: "auto" }}>{c.gc_percent}% GC</span>
                        {active && <Check size={15} style={{ color: "var(--teal)" }} />}
                      </div>
                    );
                  })}
                  {suggestions.count === 0 && (
                    <EmptyState title="No PAM sites found">Try a different PAM pattern or longer sequence.</EmptyState>
                  )}
                </div>
              </div>
            )}
          </Card>
        </div>

        {/* ============ RIGHT: scan configuration ============ */}
        <div>
          <Card title="3 · Scan settings" icon={<ScanIcon />}>
            <div className="grid grid-2" style={{ gap: "0 18px" }}>
              <Field label="PAM patterns" hint="IUPAC, comma-separated. Default NGG.">
                <input className="input mono" value={pam} onChange={(e) => setPam(e.target.value)} placeholder="NGG, NAG" />
              </Field>
              <Field label="Max mismatches">
                <select className="input" value={maxMm} onChange={(e) => setMaxMm(Number(e.target.value))}>
                  {[0, 1, 2, 3, 4, 5].map((n) => <option key={n} value={n}>{n}{n === 0 ? " — exact only" : ""}</option>)}
                </select>
              </Field>
            </div>
            <Field label="Strands">
              <div style={{ display: "flex", gap: 18 }}>
                {(["+", "-"] as const).map((s) => (
                  <label key={s} className="check">
                    <input type="checkbox" checked={strands.includes(s)}
                      onChange={(e) => setStrands((cur) => e.target.checked ? [...cur, s] : cur.filter((x) => x !== s))} />
                    {s === "+" ? "Forward (+)" : "Reverse (−)"}
                  </label>
                ))}
              </div>
            </Field>
            <Field label="PAM requirement">
              <label className="check">
                <input type="checkbox" checked={requirePam} onChange={(e) => setRequirePam(e.target.checked)} />
                Require PAM-compatible sites only
              </label>
            </Field>
            <Field label="Backend">
              <select className="input" value={backend} onChange={(e) => setBackend(e.target.value)}>
                <option value="auto">Auto (best available)</option>
                <option value="cpu">CPU</option>
                <option value="gpu">GPU (CUDA)</option>
                <option value="dask">Dask (parallel CPU)</option>
              </select>
            </Field>

            <button className="tab" style={{ padding: "4px 0" }} onClick={() => setAdvOpen((v) => !v)}>
              <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
                <ChevronDown size={14} style={{ transform: advOpen ? "rotate(180deg)" : "none", transition: "transform .2s" }} />
                Advanced settings
              </span>
            </button>
            {advOpen && (
              <div className="fade-in" style={{ marginTop: 8 }}>
                <div className="grid grid-2" style={{ gap: "0 18px" }}>
                  <Field label="Chunk size (bp)" hint="Dask/large-genome tiling.">
                    <input className="input" type="number" min={1000} step={100000} value={chunkSize}
                      onChange={(e) => setChunkSize(Number(e.target.value))} />
                  </Field>
                  <Field label="Chunk overlap (bp)">
                    <input className="input" type="number" min={0} step={8} value={overlap}
                      onChange={(e) => setOverlap(Number(e.target.value))} />
                  </Field>
                </div>
                <IupacLegend />
              </div>
            )}

            {runError && <div style={{ marginTop: 12 }}><Notice kind="err">{runError}</Notice></div>}

            <SummaryChips
              genome={genome} stats={stats} guide={guide} guideValid={guideValid}
              pam={pam} maxMm={maxMm} strands={strands} requirePam={requirePam}
            />
          </Card>
        </div>
      </div>

      {/* ---------- sticky run bar ---------- */}
      <div className="runbar">
        <div className="runbar-checks">
          <RunCheck ok={targetReady} label={targetReady
            ? (mode === "paste" ? "Sequence loaded" : `${genome.filename ?? "Target"} loaded`)
            : "Add a target sequence"} />
          <RunCheck ok={guideValid} label={guideValid ? `Guide ${guide.trim().length} nt` : "Enter a 10–30 nt guide"} />
          <RunCheck ok={pams.length > 0 && strands.length > 0}
            label={`PAM ${pams.join(", ") || "—"} · ${strands.map((s) => (s === "+" ? "+" : "−")).join("/") || "no strand"}`} />
        </div>
        {running && job ? (
          <>
            <div style={{ flex: "1 1 260px", minWidth: 200 }}>
              <div style={{ display: "flex", justifyContent: "space-between", fontSize: 12, color: "var(--text-dim)", marginBottom: 5 }}>
                <span>{job.message || "Running…"}</span>
                <span>{job.progress_total ? `${job.progress_done}/${job.progress_total}` : ""}</span>
              </div>
              <div className="progress">
                <div style={{ width: `${job.progress_total ? Math.min(100, (100 * job.progress_done) / job.progress_total) : 12}%` }} />
              </div>
            </div>
            <Btn variant="danger" onClick={cancelRun}>Cancel</Btn>
          </>
        ) : (
          <Btn variant="primary" size="lg" onClick={runAnalysis} disabled={!canRun}>
            <Play size={16} /> Run analysis
          </Btn>
        )}
      </div>
    </div>
  );
}

function Stepper({ active, done, running }: { active: number; done: boolean[]; running: boolean }) {
  const labels = ["Target", "Guide", running ? "Scanning…" : "Run"];
  return (
    <div className="stepper">
      {labels.map((l, i) => (
        <div key={l} style={{ display: "contents" }}>
          {i > 0 && <div className={`stepper-connector ${done[i - 1] ? "done" : ""}`} />}
          <div className={`stepper-item ${i === active ? "active" : ""} ${done[i] ? "done" : ""}`}>
            <span className="dot">{done[i] ? <Check size={13} /> : i + 1}</span>
            {l}
          </div>
        </div>
      ))}
    </div>
  );
}

function RunCheck({ ok, label }: { ok: boolean; label: string }) {
  return (
    <span className={`runbar-check ${ok ? "ok" : "miss"}`}>
      <span className="tick">{ok ? <Check size={11} /> : "!"}</span>
      {label}
    </span>
  );
}

function ScanIcon() {
  return <Dna size={15} />;
}

function SummaryChips({
  genome, stats, guide, guideValid, pam, maxMm, strands, requirePam,
}: {
  genome: GenomePayload; stats: GenomePayload["stats"] | undefined;
  guide: string; guideValid: boolean; pam: string; maxMm: number;
  strands: string[]; requirePam: boolean;
}) {
  const target = genome.loaded
    ? `${genome.filename ?? "target"} · ${fmtBases(stats?.total_bases)}`
    : "no target";
  return (
    <div style={{ marginTop: 14, borderTop: "1px solid var(--border-soft)", paddingTop: 12, display: "flex", gap: 8, flexWrap: "wrap" }}>
      <Badge tone={genome.loaded ? "green" : "amber"}>{target}</Badge>
      <Badge tone={guideValid ? "green" : "amber"}><span className="mono">{guide.trim() || "guide —"}</span></Badge>
      <Badge>PAM {pam || "—"}</Badge>
      <Badge>≤{maxMm} mm</Badge>
      <Badge>{strands.map((s) => (s === "+" ? "+" : "−")).join("/") || "—"}</Badge>
      <Badge tone={requirePam ? "green" : "amber"}>{requirePam ? "PAM required" : "PAM optional"}</Badge>
    </div>
  );
}

function SequenceStatsView({ preview }: { preview: SequencePreview }) {
  const acgt = preview.acgt_counts;
  const total = preview.length;
  const pct = (n: number) => (total ? (100 * n) / total : 0);
  const colors: Record<string, string> = { A: "#38bdf8", C: "#34d399", G: "#fbbf24", T: "#fb7185" };
  return (
    <>
      <div className="grid grid-4" style={{ marginBottom: 16 }}>
        <div className="stat"><div className="stat-label">Length</div><div className="stat-value">{fmtInt(total)}<span style={{ fontSize: 18, color: "var(--muted)", fontWeight: 600 }}> bp</span></div></div>
        <div className="stat"><div className="stat-label">GC content</div><div className="stat-value teal">{preview.gc_percent}%</div></div>
        <div className="stat"><div className="stat-label">A / T / G / C</div>
          <div className="stat-value" style={{ fontSize: 19, fontFamily: "var(--mono)" }}>
            {acgt.A ?? 0} / {acgt.T ?? 0} / {acgt.G ?? 0} / {acgt.C ?? 0}
          </div>
        </div>
        <div className="stat"><div className="stat-label">Ambiguous bases</div>
          <div className="stat-value violet">{fmtInt(preview.ambiguous_count)}</div>
        </div>
      </div>
      <div className="compbar" style={{ marginBottom: 8 }}>
        {["A", "C", "G", "T"].map((b) => (
          <span key={b} style={{ width: `${pct(acgt[b] ?? 0)}%`, background: colors[b] }} title={`${b}: ${acgt[b] ?? 0}`} />
        ))}
      </div>
      <div style={{ display: "flex", gap: 14, fontSize: 12, color: "var(--muted)", marginBottom: 10 }}>
        {["A", "C", "G", "T"].map((b) => (
          <span key={b}><strong style={{ color: colors[b] }}>{b}</strong> {pct(acgt[b] ?? 0).toFixed(1)}%</span>
        ))}
      </div>
      {preview.ambiguous_count > 0 && (
        <Notice kind="warn">
          {fmtInt(preview.ambiguous_count)} ambiguous IUPAC base{preview.ambiguous_count === 1 ? "" : "s"}
          {Object.keys(preview.ambiguous_codes).length > 0 &&
            ` (${Object.entries(preview.ambiguous_codes).map(([k, v]) => `${k}×${v}`).join(", ")})`}
          {" "}— these positions match tolerantly during scanning.
        </Notice>
      )}
      {preview.notes.map((n, i) => <div key={i} className="field-hint" style={{ marginTop: 8 }}>ℹ {n}</div>)}
      <div className="seq-preview" style={{ marginTop: 14, padding: "10px 18px 14px" }}>
        <div className="seq-ruler" aria-hidden="true">
          {Array.from({ length: Math.ceil(preview.preview.length / 10) }, (_, i) => (
            <span key={i}>{i * 10}</span>
          ))}
        </div>
        <div className="seq-line">
          {preview.preview.split("").map((ch, i) => {
            const up = ch.toUpperCase();
            const cls = ["A", "C", "G", "T"].includes(up) ? `b b-${up}` : "b b-X";
            return <span key={i} className={cls}>{ch}</span>;
          })}
          {preview.preview_truncated ? <span className="b b-X">…</span> : null}
        </div>
      </div>
      <div className="field-hint" style={{ marginTop: 8 }}>
        A <span style={{ color: "#38bdf8" }}>●</span> · C <span style={{ color: "#34d399" }}>●</span> ·
        G <span style={{ color: "#fbbf24" }}>●</span> · T <span style={{ color: "#fb7185" }}>●</span> ·
        other IUPAC <span style={{ color: "#7d90b5" }}>●</span>
      </div>
    </>
  );
}

function IupacLegend() {
  return (
    <div style={{ marginTop: 12 }}>
      <div className="field-label" style={{ marginBottom: 6 }}>IUPAC nucleotide codes</div>
      <div style={{ display: "flex", gap: 18, flexWrap: "wrap", fontSize: 12, color: "var(--text-dim)" }}>
        {IUPAC_LEGEND.map(([codes, desc]) => (
          <span key={codes} className="mono">{codes} <span style={{ fontFamily: "var(--font)" }}>— {desc}</span></span>
        ))}
      </div>
    </div>
  );
}

import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { useNavigate } from "react-router-dom";
import {
  Dna, FileUp, Library, Play, Sparkles, Upload, ChevronDown,
} from "lucide-react";
import {
  api, GenomePayload, GenomeLibraryItem, GuideSuggestResponse,
  JobStatus, SequencePreview, fmtBases, fmtInt,
} from "../api";
import {
  Badge, Btn, Card, EmptyState, Field, Notice, Spinner,
} from "../components/ui";

type TargetMode = "paste" | "upload" | "library" | "example";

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
    setPreviewLoading(true);
    const t = window.setTimeout(() => {
      api.sequencePreview(raw)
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

  const suggestSource = useMemo(() => {
    if (mode === "paste") return sequence.trim() ? { sequence: sequence } : null;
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
    }, 500);
  };

  const canRun = useMemo(() => {
    if (job?.status === "running") return false;
    if (!guide.trim()) return false;
    const pams = pam.split(",").map((s) => s.trim()).filter(Boolean);
    if (!pams.length || !strands.length) return false;
    if (mode === "paste") return sequence.trim().length > 0;
    return genome.loaded;
  }, [job, guide, pam, strands, mode, sequence, genome.loaded]);

  const runAnalysis = async () => {
    setRunError(null);
    const cfg = {
      guide: guide.trim(),
      pam_patterns: pam.split(",").map((s) => s.trim()).filter(Boolean),
      strands,
      max_mismatches: maxMm,
      require_pam: requirePam,
      backend,
    };
    try {
      if (mode === "paste") {
        await api.analyzeSequence({
          ...cfg,
          sequence: sequence,
          name: seqName.trim() || undefined,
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

  const running = job?.status === "running";

  // ---------- render helpers ----------
  const records = genome.records ?? [];
  const stats = genome.stats;
  const comp = preview?.acgt_counts ?? stats?.base_counts ?? null;
  const compTotal = comp ? Object.values(comp).reduce((a, b) => a + b, 0) : 0;

  return (
    <div className="fade-in">
      <div className="page-head">
        <h1 className="page-title">DNA Workspace</h1>
        <p className="page-sub">
          Prepare a target sequence and guide, tune the scan, then run the
          real alignment engine. Everything here feeds the same backend the
          reports are generated from.
        </p>
      </div>

      <div className="workspace">
        {/* ============ LEFT: target ============ */}
        <div>
          <Card title="Target sequence" icon={<Dna size={15} />}>
            <div className="tabs" style={{ marginBottom: 14 }}>
              {([
                ["paste", "Paste sequence"],
                ["upload", "Upload FASTA"],
                ["library", "Genome library"],
                ["example", "Example data"],
              ] as [TargetMode, string][]).map(([v, l]) => (
                <button key={v} className={`tab ${mode === v ? "on" : ""}`} onClick={() => setMode(v)}>
                  {l}
                </button>
              ))}
            </div>

            {mode === "paste" && (
              <>
                <Field label="DNA sequence" hint="IUPAC codes allowed (N, R, Y…). U is normalised to T.">
                  <textarea
                    className="input"
                    rows={7}
                    placeholder={"> paste raw sequence or a small FASTA here\nACGTACGT…"}
                    value={sequence}
                    onChange={(e) => setSequence(e.target.value)}
                    spellCheck={false}
                  />
                </Field>
                <Field label="Target name (optional)">
                  <input className="input" value={seqName} onChange={(e) => setSeqName(e.target.value)} placeholder="e.g. my-gene-construct" />
                </Field>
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
                  style={{
                    border: "1.5px dashed var(--border)", borderRadius: 12,
                    padding: "26px 18px", textAlign: "center", cursor: "pointer",
                    background: "#0b1322", transition: "border-color .15s",
                  }}
                  onClick={() => fileRef.current?.click()}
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
          </Card>

          {/* sequence stats */}
          <Card title="Sequence composition" icon={<Dna size={15} />} style={{ marginTop: 16 }}>
            {mode === "paste" ? (
              previewLoading ? <Spinner label="Analysing sequence…" />
              : previewErr ? <Notice kind="err">{previewErr}</Notice>
              : !preview ? <EmptyState title="Paste a sequence">Live nucleotide stats appear here as you type.</EmptyState>
              : (
                <SequenceStatsView preview={preview} />
              )
            ) : genome.loaded && stats ? (
              <>
                <div className="grid grid-4" style={{ marginBottom: 14 }}>
                  <div className="stat"><div className="stat-label">Total bases</div><div className="stat-value">{fmtBases(stats.total_bases)}</div></div>
                  <div className="stat"><div className="stat-label">Records</div><div className="stat-value">{stats.record_count}</div></div>
                  <div className="stat"><div className="stat-label">GC content</div><div className="stat-value teal">{stats.gc_percent}%</div></div>
                  <div className="stat"><div className="stat-label">Ambiguous bases</div><div className="stat-value violet">{fmtInt(stats.ambiguous_count)}</div></div>
                </div>
                {records.length > 1 && (
                  <Field label="Scan target" hint="Choose a single FASTA record, or leave on 'All records' to scan the whole file.">
                    <select className="input" value={selectedRecord} onChange={(e) => setSelectedRecord(e.target.value)}>
                      <option value="">All records ({records.length})</option>
                      {records.map((r) => (
                        <option key={r.id} value={r.id}>
                          {r.id} — {fmtBases(r.length)} · GC {r.gc_percent}%
                        </option>
                      ))}
                    </select>
                  </Field>
                )}
                {records.length === 1 && (
                  <div className="field-hint" style={{ marginBottom: 10 }}>
                    Single-record FASTA: <strong>{records[0].id}</strong> ({fmtBases(records[0].length)})
                  </div>
                )}
                {records.length > 0 && (
                  <div className="table-wrap">
                    <table className="tbl">
                      <thead><tr><th>Record</th><th className="num">Length</th><th className="num">GC%</th></tr></thead>
                      <tbody>
                        {records.slice(0, 12).map((r) => (
                          <tr key={r.id} onClick={() => records.length > 1 && setSelectedRecord(r.id === selectedRecord ? "" : r.id)}
                              className={r.id === selectedRecord ? "selected" : ""}>
                            <td className="mono">{r.id}</td>
                            <td className="num">{fmtBases(r.length)}</td>
                            <td className="num">{r.gc_percent}%</td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                )}
              </>
            ) : (
              <EmptyState title="No genome loaded" icon={<FileUp size={40} />}>
                Upload a FASTA file, load one from the library, or use the
                bundled example to see composition statistics.
              </EmptyState>
            )}
          </Card>
        </div>

        {/* ============ RIGHT: guide + config ============ */}
        <div>
          <Card title="Guide RNA" icon={<Sparkles size={15} />}>
            <Field label="Guide spacer (10–30 nt, IUPAC allowed)" hint="5′→3′ sequence of the guide; reverse-complement matches are found automatically.">
              <input
                className="input mono" value={guide}
                onChange={(e) => setGuide(e.target.value.toUpperCase())}
                placeholder="e.g. CCCGGGGAAAACCCCGGGG"
                maxLength={40}
              />
            </Field>
            <div style={{ display: "flex", gap: 10, alignItems: "center", flexWrap: "wrap" }}>
              <Btn variant="ghost" size="sm" onClick={runSuggest} disabled={suggesting}>
                {suggesting ? <Spinner /> : <Sparkles size={14} />} Suggest guides
              </Btn>
              {guide.trim() && (
                <Badge tone={guide.trim().length >= 10 && guide.trim().length <= 30 ? "green" : "amber"}>
                  {guide.trim().length} nt
                </Badge>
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
                <div style={{ maxHeight: 300, overflowY: "auto", marginTop: 10 }}>
                  {suggestions.candidates.map((c) => (
                    <div key={`${c.strand}-${c.start}`} className="sugg-item"
                         onClick={() => setGuide(c.guide)} title="Click to use as guide">
                      <span className="sugg-guide" style={{ color: "var(--teal)" }}>{c.guide}</span>
                      <span className="field-hint">PAM {c.pam}</span>
                      <Badge tone={c.strand === "+" ? "cyan" : "violet"}>{c.strand}</Badge>
                      <span className="field-hint" style={{ marginLeft: "auto" }}>{c.gc_percent}% GC</span>
                    </div>
                  ))}
                  {suggestions.count === 0 && (
                    <EmptyState title="No PAM sites found">Try a different PAM pattern or longer sequence.</EmptyState>
                  )}
                </div>
              </div>
            )}
          </Card>

          <Card title="Scan configuration" icon={<ScanIcon />} style={{ marginTop: 16 }}>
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

            {running && job && (
              <div style={{ margin: "14px 0" }}>
                <div style={{ display: "flex", justifyContent: "space-between", fontSize: 12.5, color: "var(--text-dim)", marginBottom: 6 }}>
                  <span>{job.message || "Running…"}</span>
                  <span>{job.progress_total ? `${job.progress_done}/${job.progress_total}` : ""}</span>
                </div>
                <div className="progress">
                  <div style={{ width: `${job.progress_total ? Math.min(100, (100 * job.progress_done) / job.progress_total) : 8}%` }} />
                </div>
              </div>
            )}

            <div style={{ display: "flex", gap: 10, marginTop: 6 }}>
              {running ? (
                <Btn variant="danger" onClick={cancelRun}>Cancel scan</Btn>
              ) : (
                <Btn variant="primary" onClick={runAnalysis} disabled={!canRun}>
                  <Play size={15} /> Run analysis
                </Btn>
              )}
              {!canRun && !running && (
                <span className="field-hint" style={{ alignSelf: "center" }}>
                  {!guide.trim() ? "Enter a guide to enable." : mode === "paste" && !sequence.trim() ? "Paste a sequence first." : ""}
                </span>
              )}
            </div>
          </Card>
        </div>
      </div>

    </div>
  );
}

function ScanIcon() {
  return <Dna size={15} />;
}

function SequenceStatsView({ preview }: { preview: SequencePreview }) {
  const acgt = preview.acgt_counts;
  const total = preview.length;
  const pct = (n: number) => (total ? (100 * n) / total : 0);
  const colors: Record<string, string> = { A: "#38bdf8", C: "#34d399", G: "#fbbf24", T: "#fb7185" };
  return (
    <>
      <div className="grid grid-4" style={{ marginBottom: 14 }}>
        <div className="stat"><div className="stat-label">Length</div><div className="stat-value">{fmtInt(total)} bp</div></div>
        <div className="stat"><div className="stat-label">GC content</div><div className="stat-value teal">{preview.gc_percent}%</div></div>
        <div className="stat"><div className="stat-label">A / T / G / C</div>
          <div className="stat-value" style={{ fontSize: 15, fontFamily: "var(--mono)" }}>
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
      {preview.notes.map((n, i) => <div key={i} className="field-hint" style={{ marginTop: 6 }}>ℹ {n}</div>)}
      <div className="seq-preview" style={{ marginTop: 12 }}>{preview.preview}{preview.preview_truncated ? "…" : ""}</div>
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



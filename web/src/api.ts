// Typed client for the GeneWeaver FastAPI backend.

export interface SystemInfo {
  version: string;
  python: string;
  platform: string;
  cpu_count: number | null;
  data_dir: string;
  numba: string | null;
  gpu: { available: boolean; reason?: string; backend?: string };
  dask: { available: boolean };
}

export interface GenomeRecordInfo {
  id: string;
  description: string;
  length: number;
  gc_percent: number;
  preview: string;
  preview_truncated: boolean;
}

export interface GenomeStats {
  record_count: number;
  total_bases: number;
  base_counts: Record<string, number>;
  ambiguous_count: number;
  gc_percent: number;
  per_record: { id: string; length: number; gc_percent: number }[];
}

export interface GenomePayload {
  loaded: boolean;
  filename?: string;
  path?: string;
  stats?: GenomeStats;
  records?: GenomeRecordInfo[];
}

export interface GenomeLibraryItem {
  name: string;
  size_bytes: number;
  modified: string;
  stats: GenomeStats | null;
  loaded: boolean;
}

export interface SequencePreview {
  valid: boolean;
  length: number;
  gc_percent: number;
  base_counts: Record<string, number>;
  acgt_counts: Record<string, number>;
  ambiguous_count: number;
  ambiguous_codes: Record<string, number>;
  notes: string[];
  preview: string;
  preview_truncated: boolean;
}

export interface GuideSuggestion {
  guide: string;
  pam: string;
  strand: string;
  start: number;
  end: number;
  pam_start: number;
  pam_end: number;
  gc_percent: number;
}

export interface GuideSuggestResponse {
  source: { kind: string; id: string | null; filename: string | null };
  pam_pattern: string;
  guide_len: number;
  sequence_length: number;
  scanned_length: number;
  truncated: boolean;
  count: number;
  candidates: GuideSuggestion[];
  disclaimer: string;
}

export interface ScanConfig {
  guide: string;
  pam_patterns?: string[];
  strands?: string[];
  max_mismatches?: number;
  require_pam?: boolean;
  backend?: string;
}

export interface SequenceScanConfig extends ScanConfig {
  sequence?: string;
  record?: string;
  name?: string;
  reference_id?: string;
  guide_kind?: string;
}

export interface JobStatus {
  status: "idle" | "running" | "done" | "error" | "cancelled";
  progress_done: number;
  progress_total: number;
  message: string;
  error: string | null;
  started: string | null;
  finished: string | null;
  summary: AnalysisSummary | null;
}

export interface ScoreSummary {
  count: number;
  mean_score: number | null;
  min_score: number | null;
  max_score: number | null;
  perfect_matches: number;
}

export interface ScanStats {
  bases_processed: number;
  windows_evaluated: number;
  candidates_found: number;
  chunks_scanned: number;
  windows_forward?: number;
  windows_reverse?: number;
  mismatch_histogram?: Record<string, number>;
  pam_rejected?: number;
}

export interface PamSite {
  start: number;
  end: number;
  strand: string;
}

export interface RecordDiagnostics {
  id: string;
  length: number;
  windows_forward: number;
  windows_reverse: number;
  pam_compatible_forward: number;
  pam_compatible_reverse: number;
  pam_sites: PamSite[];
  pam_sites_truncated: boolean;
}

export interface ScanDiagnostics {
  available?: boolean;
  error?: string;
  guide_length?: number;
  pam_length?: number;
  pam_patterns?: string[];
  strands?: string[];
  max_mismatches?: number;
  require_pam?: boolean;
  total_bases?: number;
  records?: RecordDiagnostics[];
  windows?: { forward: number; reverse: number; total: number };
  pam_compatible_windows?: { forward: number; reverse: number; total: number };
  windows_by_mismatches?: Record<string, number> | null;
  windows_by_mismatches_available?: boolean;
  near_hits_within_tolerance?: number | null;
  near_hits_pam_incompatible?: number | null;
  notes?: string[];
}

export interface TargetSequenceResponse {
  available: boolean;
  records: { id: string; length: number }[];
  record?: string;
  description?: string;
  length?: number;
  start?: number;
  end?: number;
  sequence?: string | null;
}

export interface AnalysisSummary {
  backend: string;
  processing_method: string;
  guide: string;
  pam_patterns: string[];
  strands: string[];
  max_mismatches: number;
  require_pam: boolean;
  fasta_name: string;
  reference: Record<string, unknown> | null;
  elapsed_seconds: number;
  total_seconds: number | null;
  candidate_count: number;
  matches_found: number;
  score_summary: ScoreSummary;
  scan_stats: ScanStats;
  sequence_stats: GenomeStats;
  scan_diagnostics?: ScanDiagnostics | null;
  extra: Record<string, unknown>;
}

export interface CandidateRow {
  rank: number;
  chromosome: string;
  start: number;
  end: number;
  strand: string;
  mismatches: number;
  mismatch_positions: number[];
  pam: string;
  pam_compatible: boolean;
  guide: string;
  matched_sequence: string;
  genomic_sequence: string;
  ambiguous_positions: number[];
  pam_start: number;
  pam_end: number;
  match_type: string;
  score: number;
  score_model?: string;
}

export interface ResultsPage {
  total: number;
  unfiltered_total: number;
  offset: number;
  items: CandidateRow[];
}

export interface ResultFilters {
  q?: string;
  strand?: string;
  match_type?: string;
  min_mismatches?: number;
  max_mismatches?: number;
  min_score?: number;
  max_score?: number;
  pam_compatible?: boolean;
  limit?: number;
  offset?: number;
}

export interface AlignmentSegment {
  kind: string;
  text: string;
  [key: string]: unknown;
}

export interface AlignmentPayload {
  rank: number;
  score: number;
  score_breakdown: Record<string, unknown>;
  chromosome: string;
  start: number;
  end: number;
  strand: string;
  mismatches: number;
  mismatch_positions: number[];
  ambiguous_positions: number[];
  pam: string;
  pam_compatible: boolean;
  pam_start: number;
  pam_end: number;
  guide: string;
  matched_sequence: string;
  genomic_sequence: string;
  pam_sequence: string;
  pam_plus_sequence: string;
  match_type: string;
  segments: AlignmentSegment[];
  plus_context: string;
  plus_offset: number;
}

export interface SavedAnalysisItem {
  id: string;
  finished: string | null;
  guide: string | null;
  backend: string | null;
  processing_method: string | null;
  fasta_name: string | null;
  reference: Record<string, unknown> | null;
  candidate_count: number | null;
  elapsed_seconds: number | null;
  max_mismatches: number | null;
}

export interface SavedAnalysisMeta {
  id: string;
  finished: string | null;
  summary: AnalysisSummary;
  genome_available: boolean;
  fasta_path: string;
}

export interface CompareResponse {
  a: { id: string; finished: string | null; summary: AnalysisSummary };
  b: { id: string; finished: string | null; summary: AnalysisSummary };
  metrics: Record<string, { a: number | null; b: number | null; delta: number | null }>;
  strand: { a: Record<string, number>; b: Record<string, number> };
  mismatch_histogram: { a: Record<string, number>; b: Record<string, number> };
  same_guide: boolean;
  same_target: boolean;
}

export interface DashboardData {
  totals: {
    analyses: number;
    bases: number;
    candidates: number;
    exact: number;
    near: number;
    ambiguous: number;
  };
  strand: Record<string, number>;
  mismatches: Record<string, number>;
  pam: { compatible: number; incompatible: number };
  timeline: { finished: string | null; candidates: number; bases: number }[];
  targets: {
    name: string;
    analyses: number;
    bases: number;
    length: number | null;
    gc_percent: number | null;
    reference: Record<string, unknown> | null;
  }[];
  recent: {
    id: string;
    finished: string | null;
    guide: string | null;
    target: string;
    candidate_count: number;
    elapsed_seconds: number | null;
    backend: string | null;
    reference: Record<string, unknown> | null;
  }[];
  capped: boolean;
}

export interface HistoryItem {
  id: string | null;
  kind?: string;
  finished?: string;
  created?: string;
  summary?: Record<string, unknown>;
}

export interface Settings {
  default_backend: string;
  pam_patterns: string;
  strands: string[];
  max_mismatches: number;
  require_pam: boolean;
  chunk_size: number;
  overlap: number;
}

export interface ReferenceItem {
  id: string;
  name: string;
  accession: string;
  organism: string;
  description?: string;
  length?: number;
  [key: string]: unknown;
}

// ---------------------------------------------------------------------------

export class ApiError extends Error {
  status: number;
  constructor(status: number, message: string) {
    super(message);
    this.status = status;
  }
}

async function request<T>(path: string, init?: RequestInit): Promise<T> {
  const res = await fetch(path, init);
  if (!res.ok) {
    let detail = `${res.status} ${res.statusText}`;
    try {
      const body = await res.json();
      if (body?.detail) detail = String(body.detail);
    } catch {
      /* non-JSON error body */
    }
    throw new ApiError(res.status, detail);
  }
  return res.json() as Promise<T>;
}

function qs(params: Record<string, string | number | boolean | undefined | null>): string {
  const sp = new URLSearchParams();
  for (const [k, v] of Object.entries(params)) {
    if (v !== undefined && v !== null && v !== "") sp.set(k, String(v));
  }
  const s = sp.toString();
  return s ? `?${s}` : "";
}

export const api = {
  system: () => request<SystemInfo>("/api/system"),
  genome: () => request<GenomePayload>("/api/genome"),
  genomeSequence: (record: string, start = 0, end = 2000) =>
    request<{ record: string; length: number; start: number; end: number; sequence: string }>(
      `/api/genome/sequence${qs({ record, start, end })}`
    ),
  uploadGenome: (file: File) => {
    const fd = new FormData();
    fd.append("file", file);
    return request<GenomePayload>("/api/genome/upload", { method: "POST", body: fd });
  },
  genomes: () => request<{ items: GenomeLibraryItem[] }>("/api/genomes"),
  loadGenome: (name: string) =>
    request<GenomePayload>(`/api/genomes/${encodeURIComponent(name)}/load`, { method: "POST" }),
  deleteGenome: (name: string) =>
    request<{ deleted: boolean }>(`/api/genomes/${encodeURIComponent(name)}`, { method: "DELETE" }),
  loadExampleGenome: () => request<GenomePayload>("/api/genome/example", { method: "POST" }),
  clearGenome: () => request<{ loaded: boolean }>("/api/genome", { method: "DELETE" }),
  sequencePreview: (sequence: string) =>
    request<SequencePreview>("/api/sequence/preview", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ sequence }),
    }),
  suggestGuides: (body: {
    sequence?: string;
    record?: string;
    pam_pattern?: string;
    guide_len?: number;
    limit?: number;
  }) =>
    request<GuideSuggestResponse>("/api/guides/suggest", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(body),
    }),
  analyze: (cfg: ScanConfig) =>
    request<{ status: string }>("/api/analyze", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(cfg),
    }),
  analyzeSequence: (cfg: SequenceScanConfig) =>
    request<{ status: string }>("/api/analyze/sequence", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(cfg),
    }),
  cancelAnalysis: () =>
    request<{ status: string }>("/api/analysis/cancel", { method: "POST" }),
  analysisStatus: () => request<JobStatus>("/api/analysis"),
  results: (f: ResultFilters = {}) =>
    request<ResultsPage>(`/api/results${qs({ ...f })}`),
  alignment: (rank: number) =>
    request<AlignmentPayload>(`/api/candidates/${rank}/alignment`),
  analysisTarget: (p: {
    record?: string; start?: number; end?: number; analysis_id?: string;
  }) => request<TargetSequenceResponse>(`/api/analysis/target${qs(p)}`),
  analyses: () => request<{ items: SavedAnalysisItem[] }>("/api/analyses"),
  analysis: (id: string) => request<SavedAnalysisMeta>(`/api/analyses/${id}`),
  analysisResults: (id: string, f: ResultFilters = {}) =>
    request<ResultsPage>(`/api/analyses/${id}/results${qs({ ...f })}`),
  analysisAlignment: (id: string, rank: number) =>
    request<AlignmentPayload>(`/api/analyses/${id}/alignment${qs({ rank })}`),
  deleteAnalysis: (id: string) =>
    request<{ deleted: boolean }>(`/api/analyses/${id}`, { method: "DELETE" }),
  compare: (a: string, b: string) =>
    request<CompareResponse>(`/api/analyses/compare${qs({ a, b })}`),
  reportUrl: (fmt: string, analysisId?: string) =>
    `/api/reports/${fmt}${qs({ analysis_id: analysisId })}`,
  dashboard: () => request<DashboardData>("/api/dashboard"),
  history: () => request<{ items: HistoryItem[] }>("/api/history"),
  settings: () => request<{ settings: Settings }>("/api/settings"),
  saveSettings: (s: Partial<Settings>) =>
    request<{ settings: Settings }>("/api/settings", {
      method: "PUT",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(s),
    }),
  references: () => request<{ items: ReferenceItem[] }>("/api/references"),
};

export function fmtBases(n: number | null | undefined): string {
  if (n === null || n === undefined) return "—";
  if (n >= 1e9) return `${(n / 1e9).toFixed(2)} Gb`;
  if (n >= 1e6) return `${(n / 1e6).toFixed(2)} Mb`;
  if (n >= 1e3) return `${(n / 1e3).toFixed(1)} kb`;
  return String(n);
}

export function fmtInt(n: number | null | undefined): string {
  if (n === null || n === undefined) return "—";
  return n.toLocaleString("en-US");
}

export function fmtSeconds(s: number | null | undefined): string {
  if (s === null || s === undefined) return "—";
  if (s < 0.001) return `${(s * 1e6).toFixed(0)} µs`;
  if (s < 1) return `${(s * 1000).toFixed(1)} ms`;
  return `${s.toFixed(2)} s`;
}

export function fmtDate(iso: string | null | undefined): string {
  if (!iso) return "—";
  const d = new Date(iso);
  if (Number.isNaN(d.getTime())) return iso;
  return d.toLocaleString("en-US", {
    month: "short",
    day: "numeric",
    hour: "2-digit",
    minute: "2-digit",
  });
}

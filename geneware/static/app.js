/* GeneWeaver SPA — drives the FastAPI backend (geneware.server). */
"use strict";

const state = {
  genome: null,
  system: null,
  job: null,
  results: [],          // all fetched candidate dicts
  resultsTotal: 0,
  selectedRank: null,
  aln: null,            // alignment payload for selectedRank
  pollTimer: null,
  runStartMs: null,
};

const $ = (sel) => document.querySelector(sel);
const $$ = (sel) => [...document.querySelectorAll(sel)];

async function api(path, opts = {}) {
  const res = await fetch(path, opts);
  if (!res.ok) {
    let detail = res.statusText;
    try { detail = (await res.json()).detail || detail; } catch (_) {}
    throw new Error(typeof detail === "string" ? detail : JSON.stringify(detail));
  }
  return res.status === 204 ? null : res.json();
}

const fmtInt = (n) => (n ?? 0).toLocaleString("en-US");
const fmtBases = (n) => {
  if (n == null) return "—";
  if (n >= 1e6) return (n / 1e6).toFixed(2) + " Mb";
  if (n >= 1e3) return (n / 1e3).toFixed(1) + " kb";
  return fmtInt(n) + " bp";
};
const fmtSec = (s) => (s == null ? "—" : s < 1 ? (s * 1000).toFixed(0) + " ms" : s.toFixed(2) + " s");
const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));

/* ---------------- router ---------------- */
function go(view) {
  $$(".view").forEach((v) => v.classList.toggle("active", v.id === "view-" + view));
  $$(".nav-item").forEach((b) => b.classList.toggle("active", b.dataset.view === view));
  if (view === "analysis") refreshAnalysis();
  if (view === "results") renderResults();
  if (view === "alignment") renderAlignmentView();
  if (view === "reports") renderReports();
  if (view === "workspace") renderWorkspace();
  if (view === "genome") renderGenome();
  if (view === "studio") renderStudio();
  $("#main").scrollTop = 0;
}
$$(".nav-item").forEach((b) => (b.onclick = () => go(b.dataset.view)));
window.go = go;

/* ---------------- boot ---------------- */
async function boot() {
  try { state.system = await api("/api/system"); } catch (_) {}
  renderSidebarFoot();
  await refreshGenome();
  await refreshJob();
  startPolling();
}

function startPolling() {
  if (state.pollTimer) return;
  state.pollTimer = setInterval(async () => {
    await refreshJob();
    if (state.job && state.job.status === "running") {
      if ($("#view-analysis").classList.contains("active")) renderAnalysisLive();
      const badge = $("#nav-job-badge");
      badge.style.display = "";
      badge.textContent = "running";
      badge.style.color = "var(--accent)";
    } else {
      $("#nav-job-badge").style.display = "none";
      if (state.job && state.job.status === "done") await loadResults();
    }
  }, 700);
}

/* ---------------- system ---------------- */
function renderSidebarFoot() {
  const s = state.system || {};
  const gpu = s.gpu || {};
  const chips = [
    `v${s.version || "?"}`,
    `Py ${s.python || "?"}`,
    gpu.available ? `GPU: ${gpu.backend || "cuda"}` : "GPU: unavailable",
    (s.dask || {}).available ? "Dask ✓" : "Dask —",
  ];
  $("#sidebar-foot").innerHTML = chips.map((c) => `<span class="chip">${esc(c)}</span>`).join("");
  const hint = $("#backend-hint");
  if (hint && s.gpu) {
    hint.textContent = gpu.available
      ? `GPU detected: ${gpu.device || gpu.backend}. 'Auto' will prefer GPU.`
      : `GPU unavailable: ${gpu.reason || "no CUDA device"}. CPU/Dask will be used.`;
  }
}

/* ---------------- genome ---------------- */
async function refreshGenome() {
  try { state.genome = await api("/api/genome"); } catch (_) { state.genome = { loaded: false }; }
  renderGenome();
  renderWorkspace();
}

function renderGenome() {
  const g = state.genome || { loaded: false };
  const statsEl = $("#genome-stats");
  if (!g.loaded) {
    statsEl.innerHTML = `<div class="stat"><div class="label">Status</div><div class="value small text-faint">No genome loaded</div></div>`;
    $("#rec-table").innerHTML = "";
    $("#rec-count").textContent = "";
    $("#rec-detail").innerHTML = "";
    $("#genome-file").textContent = "";
    return;
  }
  const st = g.stats || {};
  const b = st.base_counts || {};
  statsEl.innerHTML = [
    ["Records", fmtInt(st.record_count)],
    ["Total bases", fmtBases(st.total_bases)],
    ["GC content", (st.gc_percent ?? 0).toFixed(1) + " %"],
    ["Ambiguous", fmtInt(st.ambiguous_count)],
  ].map(([l, v]) => `<div class="stat"><div class="label">${l}</div><div class="value small">${v}</div></div>`).join("");
  $("#genome-file").textContent = g.filename || "";
  const q = ($("#rec-search").value || "").toLowerCase();
  const rows = (g.records || []).filter((r) =>
    !q || r.id.toLowerCase().includes(q) || (r.description || "").toLowerCase().includes(q));
  $("#rec-count").textContent = `${rows.length} / ${g.records.length} records`;
  $("#rec-table").innerHTML = rows.map((r, i) => `
    <tr data-idx="${i}">
      <td class="num">${esc(r.id)}</td>
      <td>${esc(r.description || "—")}</td>
      <td class="num">${fmtInt(r.length)}</td>
      <td class="num">${(r.gc_percent ?? 0).toFixed(1)}%</td>
      <td class="seq" style="max-width:340px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap">${colorSeq(r.preview)}${r.preview_truncated ? "…" : ""}</td>
    </tr>`).join("");
  $$("#rec-table tr").forEach((tr) => (tr.onclick = () => showRecord(+tr.dataset.idx)));
  if (rows.length) showRecord(0);
  else $("#rec-detail").innerHTML = "";
}

function colorSeq(seq) {
  return [...seq].map((c) => {
    const cls = "ACGT".includes(c) ? "b-" + c : c === "N" ? "b-N" : "";
    return cls ? `<span class="${cls}">${c}</span>` : c;
  }).join("");
}

function showRecord(idx) {
  const g = state.genome;
  if (!g || !g.loaded) return;
  const q = ($("#rec-search").value || "").toLowerCase();
  const rows = g.records.filter((r) => !q || r.id.toLowerCase().includes(q) || (r.description || "").toLowerCase().includes(q));
  const r = rows[idx];
  if (!r) return;
  $("#rec-detail").innerHTML = `
    <div class="flex-between"><h3 style="margin:0">${esc(r.id)} <span class="text-faint" style="font-weight:400">${esc(r.description || "")}</span></h3>
    <span class="text-faint mono-sm">${fmtInt(r.length)} bp · GC ${(r.gc_percent ?? 0).toFixed(2)}%</span></div>
    <div class="seq-block mt-8">${colorSeq(r.preview)}${r.preview_truncated ? "\n… (preview truncated — first " + r.preview.length + " bp shown)" : ""}</div>`;
}

$("#fasta-file").onchange = async (e) => {
  const f = e.target.files[0];
  if (!f) return;
  $("#genome-error").innerHTML = `<div class="notice"><span class="spinner"></span> Parsing ${esc(f.name)}…</div>`;
  const fd = new FormData();
  fd.append("file", f);
  try {
    state.genome = await api("/api/genome/upload", { method: "POST", body: fd });
    $("#genome-error").innerHTML = "";
    renderGenome(); renderWorkspace();
  } catch (err) {
    $("#genome-error").innerHTML = `<div class="error-box">${esc(err.message)}</div>`;
  }
  e.target.value = "";
};
$("#genome-example").onclick = async () => {
  $("#genome-error").innerHTML = `<div class="notice"><span class="spinner"></span> Loading example genome…</div>`;
  try {
    state.genome = await api("/api/genome/example", { method: "POST" });
    $("#genome-error").innerHTML = "";
    renderGenome(); renderWorkspace();
  } catch (err) {
    $("#genome-error").innerHTML = `<div class="error-box">${esc(err.message)}</div>`;
  }
};
$("#genome-clear").onclick = async () => {
  await api("/api/genome", { method: "DELETE" });
  state.genome = { loaded: false };
  renderGenome(); renderWorkspace(); renderStudio();
};
$("#rec-search").oninput = renderGenome;

/* ---------------- workspace ---------------- */
async function renderWorkspace() {
  const g = state.genome || { loaded: false };
  const s = state.system || {};
  $("#ws-genome").innerHTML = g.loaded
    ? `<div class="stat"><div class="label">File</div><div class="value small mono-sm" style="word-break:break-all">${esc(g.filename)}</div></div>
       <div class="stat mt-8"><div class="label">Records / bases</div><div class="value small">${fmtInt(g.stats.record_count)} · ${fmtBases(g.stats.total_bases)}</div></div>
       <div class="stat mt-8"><div class="label">GC / ambiguous</div><div class="value small">${(g.stats.gc_percent ?? 0).toFixed(1)}% · ${fmtInt(g.stats.ambiguous_count)}</div></div>`
    : `<div class="stat"><div class="value small text-faint">No genome loaded</div><div class="hint">Load a FASTA in Genome Explorer.</div></div>`;
  const sum = state.job && state.job.summary;
  $("#ws-analysis").innerHTML = sum
    ? `<div class="stat"><div class="label">Guide</div><div class="value small mono-sm">${esc(sum.guide)}</div></div>
       <div class="stat mt-8"><div class="label">Candidates</div><div class="value small accent">${fmtInt(sum.candidate_count)}</div></div>
       <div class="stat mt-8"><div class="label">Elapsed</div><div class="value small">${fmtSec(sum.elapsed_seconds)}</div></div>`
    : `<div class="stat"><div class="value small text-faint">No analysis yet</div><div class="hint">Configure a guide and run an analysis.</div></div>`;
  const gpu = s.gpu || {};
  $("#ws-backend").innerHTML = `
    <div class="stat"><div class="label">CPU</div><div class="value small">${s.cpu_count ?? "?"} threads · ${esc(s.platform || "")}</div></div>
    <div class="stat mt-8"><div class="label">GPU</div><div class="value small ${gpu.available ? "ok" : "warn"}">${gpu.available ? esc(gpu.device || gpu.backend || "available") : "unavailable"}</div></div>
    <div class="stat mt-8"><div class="label">Dask</div><div class="value small">${(s.dask || {}).available ? "available" : "not installed"}</div></div>`;
  try {
    const h = await api("/api/history");
    const items = h.items || [];
    $("#hist-count").textContent = items.length ? `${items.length} run${items.length > 1 ? "s" : ""}` : "";
    $("#ws-history").innerHTML = items.length ? items.map((it) => {
      const m = it.summary || {};
      return `<tr class="hist-row">
        <td class="mono-sm">${esc((it.finished || "").replace("T", " ").slice(0, 19))}</td>
        <td class="mono-sm">${esc(m.guide || "—")}</td>
        <td><span class="badge backend">${esc(m.processing_method || m.backend || "—")}</span></td>
        <td>${esc(m.fasta_name || "—")}</td>
        <td class="num">${fmtInt(m.candidate_count)}</td>
        <td class="num">${fmtSec(m.elapsed_seconds)}</td>
      </tr>`;
    }).join("") : `<tr><td colspan="6" class="text-faint" style="text-align:center;padding:26px">No analyses yet — run your first scan.</td></tr>`;
  } catch (_) {}
}
$("#ws-new-analysis").onclick = () => go("studio");

/* ---------------- studio ---------------- */
const IUPAC_RE = /^[ACGTRYSWKMBDHVNacgtryswkmbdhvn\s]+$/;
function guideStatus() {
  const raw = $("#guide-input").value;
  const g = raw.replace(/\s+/g, "").toUpperCase().replace(/U/g, "T");
  const hint = $("#guide-hint");
  if (!g) { hint.textContent = "Guide is empty."; hint.style.color = "var(--danger)"; return null; }
  if (!IUPAC_RE.test(raw)) { hint.textContent = "Invalid characters — IUPAC DNA only (ACGTRYSWKMBDHVN)."; hint.style.color = "var(--danger)"; return null; }
  if (g.length < 10 || g.length > 30) { hint.textContent = `Length ${g.length} — must be 10–30 nt.`; hint.style.color = "var(--warn)"; return null; }
  hint.textContent = `Valid guide · ${g.length} nt${g !== raw.trim() ? " (normalised)" : ""}.`;
  hint.style.color = "var(--ok)";
  return g;
}
function renderStudio() {
  guideStatus();
  const g = state.genome || {};
  const guide = guideStatus();
  const pams = ($("#pam-input").value || "").split(",").map((s) => s.trim()).filter(Boolean);
  const strands = [$("#strand-plus").checked ? "+" : "", $("#strand-minus").checked ? "-" : ""].filter(Boolean);
  const rows = [
    ["Genome", g.loaded ? esc(g.filename) : '<span style="color:var(--danger)">none loaded</span>'],
    ["Guide", `<span class="mono">${esc(guide || "—")}</span>`],
    ["PAM", `<span class="mono">${esc(pams.join(", ") || "—")}</span>`],
    ["Strands", `<span class="mono">${esc(strands.join(" + ") || "—")}</span>`],
    ["Max mismatches", `<span class="mono">${$("#mm-val").textContent}</span>`],
    ["Require PAM", $("#require-pam").checked ? "yes" : "no"],
    ["Backend", `<span class="mono">${esc($("#backend-select").value)}</span>`],
  ];
  $("#config-summary").innerHTML = rows.map(([k, v]) => `<div class="row"><span class="k">${k}</span><span class="v">${v}</span></div>`).join("");
}
$("#guide-input").addEventListener("input", renderStudio);
$("#pam-input").addEventListener("input", renderStudio);
$("#strand-plus").addEventListener("change", renderStudio);
$("#strand-minus").addEventListener("change", renderStudio);
$("#mm-range").addEventListener("input", () => { $("#mm-val").textContent = $("#mm-range").value; renderStudio(); });
$("#require-pam").addEventListener("change", renderStudio);
$("#backend-select").addEventListener("change", renderStudio);
$("#studio-goto-genome").onclick = () => go("genome");

$("#run-analysis").onclick = async () => {
  const err = $("#studio-error");
  err.innerHTML = "";
  if (!(state.genome || {}).loaded) { err.innerHTML = `<div class="error-box">Load a genome first (Genome Explorer).</div>`; go("genome"); return; }
  const guide = guideStatus();
  if (!guide) { err.innerHTML = `<div class="error-box">Fix the guide sequence first.</div>`; return; }
  const pams = $("#pam-input").value.split(",").map((s) => s.trim()).filter(Boolean);
  const strands = [$("#strand-plus").checked ? "+" : "", $("#strand-minus").checked ? "-" : ""].filter(Boolean);
  if (!pams.length) { err.innerHTML = `<div class="error-box">Enter at least one PAM pattern.</div>`; return; }
  if (!strands.length) { err.innerHTML = `<div class="error-box">Select at least one strand.</div>`; return; }
  try {
    await api("/api/analyze", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        guide,
        pam_patterns: pams,
        strands,
        max_mismatches: +$("#mm-range").value,
        require_pam: $("#require-pam").checked,
        backend: $("#backend-select").value,
      }),
    });
    state.runStartMs = Date.now();
    go("analysis");
  } catch (e) {
    err.innerHTML = `<div class="error-box">${esc(e.message)}</div>`;
  }
};

/* ---------------- analysis job ---------------- */
async function refreshJob() {
  try { state.job = await api("/api/analysis"); } catch (_) { return; }
  renderAnalysisLive();
}

function setStage(name, cls) {
  const li = document.querySelector(`#an-stages li[data-stage="${name}"]`);
  if (li) li.className = cls;
}

function renderAnalysisLive() {
  const j = state.job || { status: "idle" };
  const badge = $("#nav-job-badge");
  if (j.status === "running") { badge.style.display = ""; badge.textContent = "running"; badge.style.color = "var(--accent)"; }
  else if (j.status === "done") { badge.style.display = ""; badge.textContent = "done"; badge.style.color = "var(--ok)"; }
  else if (j.status === "error") { badge.style.display = ""; badge.textContent = "error"; badge.style.color = "var(--danger)"; }
  else badge.style.display = "none";

  // stage states
  const st = j.status;
  setStage("load", st === "idle" ? "" : st === "error" ? "error" : "done");
  if (st === "running") {
    const pct = j.progress_total ? j.progress_done / j.progress_total : 0;
    setStage("scan", pct > 0 ? "active" : "active");
    setStage("score", pct >= 1 ? "active" : "");
    setStage("done", "");
  } else if (st === "done") {
    setStage("scan", "done"); setStage("score", "done"); setStage("done", "done");
  } else if (st === "error") {
    setStage("scan", "error"); setStage("score", ""); setStage("done", "");
  } else {
    setStage("scan", ""); setStage("score", ""); setStage("done", "");
  }

  const statusEl = $("#an-status");
  const pct = j.progress_total ? Math.round(100 * j.progress_done / j.progress_total) : 0;
  $("#an-progress").style.width = st === "done" ? "100%" : st === "running" ? pct + "%" : "0%";
  $("#an-chunks").textContent = j.progress_total ? `${j.progress_done} / ${j.progress_total} chunks` : "";
  const elapsed = state.runStartMs ? (Date.now() - state.runStartMs) / 1000 : null;
  $("#an-elapsed").textContent = st === "running" && elapsed != null ? elapsed.toFixed(1) + " s" : "";

  if (st === "idle") {
    statusEl.innerHTML = `<div class="empty-state" style="padding:30px"><div class="big">No analysis running</div><div>Configure a guide in the Design Studio and press Run.</div></div>`;
    $("#an-result").innerHTML = ""; $("#an-actions").style.display = "none";
    return;
  }
  if (st === "running") {
    statusEl.innerHTML = `<div class="notice"><span class="spinner"></span> <b>${esc(j.message || "running")}</b> — backend executing on the real genome data.</div>`;
    $("#an-result").innerHTML = ""; $("#an-actions").style.display = "none";
    return;
  }
  if (st === "error") {
    statusEl.innerHTML = `<div class="error-box">${esc(j.error || "analysis failed")}</div>`;
    $("#an-result").innerHTML = ""; $("#an-actions").style.display = "none";
    return;
  }
  // done
  const s = j.summary;
  if (!s) { statusEl.innerHTML = `<div class="notice">Analysis finished.</div>`; return; }
  statusEl.innerHTML = `<div class="notice" style="border-color:rgba(52,211,153,.4);color:#6ee7b7">✓ Analysis complete on <b>${esc(s.processing_method)}</b></div>`;
  $("#an-result").innerHTML = `<div class="grid cols-3 mt-8">
    <div class="stat"><div class="label">Candidates</div><div class="value accent">${fmtInt(s.candidate_count)}</div></div>
    <div class="stat"><div class="label">Scan time</div><div class="value small">${fmtSec(s.elapsed_seconds)}</div></div>
    <div class="stat"><div class="label">Mean score</div><div class="value small">${s.score_summary && s.score_summary.mean_score != null ? s.score_summary.mean_score.toFixed(1) : "—"}</div></div>
  </div>`;
  $("#an-actions").style.display = "";
}

$("#an-open-results").onclick = () => go("results");
$("#an-open-reports").onclick = () => go("reports");

/* ---------------- results ---------------- */
async function loadResults() {
  try {
    const d = await api("/api/results?limit=5000");
    state.results = d.items || [];
    state.resultsTotal = d.total;
  } catch (_) { state.results = []; state.resultsTotal = 0; }
}

function renderResults() {
  const has = state.results.length > 0 || (state.job && state.job.status === "done");
  $("#res-empty").style.display = has ? "none" : "";
  if (!has) { $("#res-count").textContent = "No results — run an analysis first."; $("#res-table").innerHTML = ""; return; }
  const q = ($("#res-search").value || "").toLowerCase();
  const strand = $("#res-strand").value;
  const type = $("#res-type").value;
  const mmMax = $("#res-mm").value;
  const minScore = parseFloat($("#res-minscore").value);
  const s = state.job && state.job.summary;
  if (s) $("#res-subtitle").textContent = `Ranked candidates — guide ${s.guide} · ${s.fasta_name} · ${s.processing_method} · ${fmtSec(s.elapsed_seconds)}`;
  const filtered = state.results.filter((c) => {
    if (q) {
      const hay = `${c.chromosome} ${c.matched_sequence} ${c.genomic_sequence} ${c.pam} ${c.guide}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    if (strand && c.strand !== strand) return false;
    if (type && c.match_type !== type) return false;
    if (mmMax !== "" && c.mismatches > +mmMax) return false;
    if (!isNaN(minScore) && c.score < minScore) return false;
    return true;
  });
  $("#res-count").textContent = `${filtered.length} of ${state.resultsTotal} candidates`;
  $("#res-legend").textContent = "score = geneware-heuristic-v1 (experimental ranking, not a validated prediction)";
  $("#res-empty").style.display = filtered.length ? "none" : "";
  $("#res-table").innerHTML = filtered.slice(0, 400).map((c) => `
    <tr data-rank="${c.rank}" class="${state.selectedRank === c.rank ? "selected" : ""}">
      <td class="num">${c.rank}</td>
      <td><div class="score-cell"><div class="score-bar"><i style="width:${Math.max(0, Math.min(100, c.score))}%"></i></div><span class="score-num">${c.score.toFixed(0)}</span></div></td>
      <td class="num">${esc(c.chromosome)}:${fmtInt(c.start)}${c.strand === "-" ? "←" : "→"}</td>
      <td><span class="badge ${c.strand === "+" ? "strand-plus" : "strand-minus"}">${c.strand === "+" ? "+" : "−"}</span></td>
      <td class="num">${c.mismatches}</td>
      <td class="seq">${esc(c.pam)} <span class="${c.pam_compatible ? "pam-ok" : "pam-bad"}" style="font-size:10px">${c.pam_compatible ? "✓" : "✗"}</span></td>
      <td><span class="badge ${c.match_type}">${c.match_type}</span></td>
      <td class="seq">${colorSeq(c.matched_sequence)}</td>
    </tr>`).join("");
  $$("#res-table tr").forEach((tr) => (tr.onclick = () => selectCandidate(+tr.dataset.rank)));
}
["res-search", "res-strand", "res-type", "res-mm", "res-minscore"].forEach((id) => {
  $("#" + id).addEventListener("input", renderResults);
});

async function selectCandidate(rank) {
  state.selectedRank = rank;
  renderResults();
  go("alignment");
}

/* ---------------- alignment inspector ---------------- */
async function renderAlignmentView() {
  if (!state.selectedRank) return;
  try {
    state.aln = await api(`/api/candidates/${state.selectedRank}/alignment`);
  } catch (e) {
    $("#aln-empty").style.display = "";
    $("#aln-body").style.display = "none";
    return;
  }
  const a = state.aln;
  $("#aln-empty").style.display = "none";
  $("#aln-body").style.display = "";
  $("#aln-rank").textContent = `Candidate #${a.rank}`;
  const st = $("#aln-strand");
  st.textContent = a.strand === "+" ? "+ forward strand" : "− reverse strand";
  st.className = "badge " + (a.strand === "+" ? "strand-plus" : "strand-minus");
  const tp = $("#aln-type");
  tp.textContent = a.match_type;
  tp.className = "badge " + a.match_type;
  tp.style.marginLeft = "8px";

  const metas = [
    ["Locus", `${a.chromosome}:${fmtInt(a.start)}–${fmtInt(a.end)}`],
    ["PAM", `${a.pam} (${a.pam_compatible ? "compatible" : "incompatible"})`],
    ["Mismatches", `${a.mismatches} @ ${a.mismatch_positions.join(", ") || "—"}`],
    ["Score", `${a.score.toFixed(1)} / 100`],
    ["Ambiguous", a.ambiguous_positions.join(", ") || "none"],
    ["Guide", a.guide],
  ];
  $("#aln-meta").innerHTML = metas.map(([k, v]) =>
    `<div class="stat"><div class="label">${k}</div><div class="value small mono-sm" style="font-size:13px">${esc(v)}</div></div>`).join("");

  renderAlignmentGrid(a);
  $("#aln-context").innerHTML = a.plus_context ? esc(a.plus_context) : "—";
  const b = a.score_breakdown || {};
  const rows = [
    ["Start score", "100.0"],
    ["Mismatches", `−${(b.mismatch_penalty ?? 0).toFixed(1)} (${b.mismatches ?? 0})`],
    ["Seed-region penalty", `−${(b.seed_penalty ?? 0).toFixed(1)} (${b.seed_mismatches ?? 0})`],
    ["PAM penalty", `−${(b.pam_penalty ?? 0).toFixed(1)}`],
    ["Ambiguity penalty", `−${(b.ambiguity_penalty ?? 0).toFixed(1)}`],
    ["Final score", (b.score ?? a.score).toFixed(1), true],
  ];
  $("#aln-breakdown").innerHTML = rows.map(([k, v, t]) =>
    `<div class="brow${t ? " total" : ""}"><span>${k}</span><span class="${t ? "" : "pen"}">${v}</span></div>`).join("");

  // prev/next within filtered results order
  const idx = state.results.findIndex((c) => c.rank === a.rank);
  $("#aln-prev").disabled = idx <= 0;
  $("#aln-next").disabled = idx < 0 || idx >= state.results.length - 1;
  $("#aln-prev").onclick = () => idx > 0 && selectCandidate(state.results[idx - 1].rank);
  $("#aln-next").onclick = () => idx >= 0 && idx < state.results.length - 1 && selectCandidate(state.results[idx + 1].rank);
}

function renderAlignmentGrid(a) {
  const segs = a.segments || [];
  const pamLen = a.pam ? a.pam.length : 0;
  const L = segs.length;
  const grid = $("#aln-grid");

  const ruler = segs.map((s) => `<span class="nt">${(s.position + 1) % 10 === 0 ? (s.position + 1) / 10 : "·"}</span>`).join("");
  const guide = segs.map((s) => `<span class="nt">${esc(s.guide)}</span>`).join("");
  const match = segs.map((s) => `<span class="nt ${s.kind}">${esc(s.matched)}</span>`).join("");

  // PAM row aligned under the 3' end (guide orientation = candidate strand).
  // Spacer rows have L tiles; the PAM row has L gap tiles then pamLen tiles,
  // so the PAM sits immediately adjacent to the protospacer's 3' end.
  let pamCells = "";
  for (let i = 0; i < L + pamLen; i++) {
    const pi = i - L;
    if (pi >= 0) {
      const ch = a.pam_sequence ? a.pam_sequence[pi] : "";
      pamCells += `<span class="nt ${pi < pamLen ? "" : "gap"}">${pi < pamLen ? esc(ch || "·") : ""}</span>`;
    } else {
      pamCells += `<span class="nt gap"></span>`;
    }
  }
  // Actually render PAM starting at protospacer end: spacer occupies cols 0..L-1 in rows above;
  // simplest consistent layout: guide/match rows have L tiles; PAM row has L gaps + pamLen tiles.
  const row = (label, cls, cells) =>
    `<div class="aln-row"><div class="aln-label">${label}</div><div class="aln-bases ${cls}">${cells}</div></div>`;
  grid.innerHTML =
    row("Position", "aln-ruler", ruler) +
    row("Guide 5′→3′", "aln-guide", guide) +
    row("Candidate", "aln-match", match) +
    row("PAM", "aln-pam", pamCells);
}

/* ---------------- reports ---------------- */
function renderReports() {
  const s = state.job && state.job.summary;
  const has = !!s;
  $("#reports-empty").style.display = has ? "none" : "";
  $("#reports-body").style.display = has ? "" : "none";
  if (!has) return;
  $("#rep-config").innerHTML = [
    ["Guide", s.guide], ["PAM patterns", (s.pam_patterns || []).join(", ")],
    ["Strands", (s.strands || []).join(" + ")], ["Max mismatches", s.max_mismatches],
    ["Require PAM", s.require_pam ? "yes" : "no"], ["Backend", s.processing_method || s.backend],
    ["Scan time", fmtSec(s.elapsed_seconds)], ["Candidates", fmtInt(s.candidate_count)],
  ].map(([k, v]) => `<div class="row"><span class="k">${k}</span><span class="v">${esc(v)}</span></div>`).join("");
  $("#rep-genome").innerHTML = [
    ["FASTA file", s.fasta_name],
    ["Records", fmtInt(s.sequence_stats && s.sequence_stats.record_count)],
    ["Bases", fmtBases(s.sequence_stats && s.sequence_stats.total_bases)],
    ["GC %", s.sequence_stats ? (s.sequence_stats.gc_percent ?? 0).toFixed(2) : "—"],
    ["Windows evaluated", fmtInt(s.scan_stats && s.scan_stats.windows_evaluated)],
    ["Matches found", fmtInt(s.scan_stats && s.scan_stats.candidates_found)],
  ].map(([k, v]) => `<div class="row"><span class="k">${k}</span><span class="v">${esc(v)}</span></div>`).join("");
  $("#rep-preview").src = "/api/reports/html?inline=1&t=" + Date.now();
}

/* boot */
boot();

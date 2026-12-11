/* GeneWeaver SPA — single-workflow analysis UI over the FastAPI backend. */
"use strict";

const state = {
  genome: null,
  system: null,
  job: null,
  results: [],
  resultsTotal: 0,
  selectedRank: null,
  aln: null,
  pollTimer: null,
  benchPollTimer: null,
  runStartMs: null,
  benchStartMs: null,
  resultsLoaded: false,
  history: [],
  benchmarks: [],
  gv: { record: null, start: 0, window: 2000 },
  viewing: null,        // {id, summary, finished} when inspecting a saved analysis
  analyses: [],         // saved analyses from /api/analyses
  genomes: [],          // genome library entries
  settings: null,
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

/* Friendly label for internal processing-method strings (e.g. "cpu/sequential"). */
const MODE_LABELS = {
  cpu: "CPU", gpu: "GPU", dask: "Distributed CPU", auto: "Automatic",
  sequential: "sequential", processes: "parallel", threads: "parallel",
  cuda: "accelerated", numba: "accelerated", distributed: "distributed",
};
function modeLabel(m) {
  if (!m) return "—";
  return String(m).split("/").map((p) => MODE_LABELS[p] || p).join(" · ");
}
/* Friendly label for the processing-mode <select> value. */
function backendLabel(v) {
  return { auto: "Automatic", cpu: "CPU", gpu: "GPU", dask: "Distributed CPU" }[v] || v;
}

/* ---------------- router ---------------- */
function go(view) {
  $$(".view").forEach((v) => v.classList.toggle("active", v.id === "view-" + view));
  $$(".nav-item").forEach((b) => b.classList.toggle("active", b.dataset.view === view));
  if (view === "dashboard") renderDashboard();
  if (view === "genome") { renderGenome(); initSequenceViewer(); renderSequenceViewer(); refreshGenomeLibrary(); }
  if (view === "results") renderResults();
  if (view === "history") { refreshAnalyses(); }
  if (view === "performance") renderPerformance();
  if (view === "reports") renderReports();
  if (view === "settings") renderSettings();
  $("#main").scrollTop = 0;
}
$$(".nav-item").forEach((b) => (b.onclick = () => go(b.dataset.view)));
window.go = go;

/* ---------------- boot ---------------- */
async function boot() {
  try { state.system = await api("/api/system"); } catch (_) {}
  buildBackendOptions();
  buildBenchBackendOptions();
  renderSidebarFoot();
  await refreshGenome();
  await refreshJob();
  await refreshHistory();
  await refreshBenchmarks();
  await refreshAnalyses();
  await refreshGenomeLibrary();
  await loadSettings();
  applySettingsToForms();
  restoreViewing();
  initSequenceViewer();
  renderDashboard();
  renderConfigHints();
  startPolling();
}

/* Persist which saved analysis is open so a reload keeps the context. */
function persistViewing() {
  try {
    if (state.viewing) sessionStorage.setItem("gw_viewing", state.viewing.id);
    else sessionStorage.removeItem("gw_viewing");
  } catch (_) {}
}
async function restoreViewing() {
  let id = null;
  try { id = sessionStorage.getItem("gw_viewing"); } catch (_) {}
  if (!id) return;
  try {
    const meta = await api(`/api/analyses/${encodeURIComponent(id)}`);
    state.viewing = { id, summary: meta.summary, finished: meta.finished, fasta_name: meta.summary.fasta_name };
    await loadResults();
    state.resultsLoaded = true;
    showResultsPanel();
    renderResults();
  } catch (_) {
    try { sessionStorage.removeItem("gw_viewing"); } catch (_) {}
    state.viewing = null;
  }
}

function startPolling() {
  if (state.pollTimer) return;
  state.pollTimer = setInterval(async () => {
    const wasRunning = state.job && state.job.status === "running";
    await refreshJob();
    if (state.job && state.job.status === "running") {
      const badge = $("#nav-job-badge");
      badge.style.display = "";
      badge.textContent = "running";
      badge.style.color = "var(--accent)";
    } else {
      $("#nav-job-badge").style.display = "none";
      if (state.job && state.job.status === "done" && wasRunning) {
        state.viewing = null; persistViewing();
        await loadResults();
        state.resultsLoaded = true;
        showResultsPanel();
        renderResults();
        await refreshHistory();
        renderDashboard();
        renderReports();
        go("results");
      }
    }
  }, 700);
}

/* ---------------- system ---------------- */
function renderSidebarFoot() {
  const s = state.system || {};
  const g = state.genome || {};
  const chips = [
    `GeneWeaver v${s.version || "?"}`,
    g.loaded ? "Genome loaded" : "No genome loaded",
    s.cpu_count ? `${s.cpu_count} CPU threads` : null,
  ].filter(Boolean);
  $("#sidebar-foot").innerHTML = chips.map((c) => `<span class="chip">${esc(c)}</span>`).join("");
  const hint = $("#backend-hint");
  const gpu = s.gpu || {};
  if (hint && s.gpu) {
    hint.textContent = gpu.available
      ? "GPU acceleration is available — 'Automatic' will use it."
      : "GPU acceleration is not available on this machine — CPU processing will be used.";
  }
}

function buildBackendOptions() {
  const s = state.system || {};
  const gpu = s.gpu || {};
  const dask = s.dask || {};
  const opts = [
    ["auto", "Automatic — recommended"],
    ["cpu", "CPU"],
  ];
  if (gpu.available) opts.push(["gpu", "GPU — accelerated"]);
  if (dask.available) opts.push(["dask", "Distributed CPU"]);
  $("#backend-select").innerHTML = opts
    .map(([v, l]) => `<option value="${v}">${esc(l)}</option>`).join("");
}

/* ---------------- dashboard ---------------- */
async function refreshHistory() {
  try {
    const d = await api("/api/history");
    state.history = d.items || [];
  } catch (_) { state.history = []; }
}

function renderDashboard() {
  const g = state.genome || { loaded: false };
  const j = state.job || {};
  const s = j.summary;

  // Genome card — composition bar + record overview
  if (!g.loaded) {
    $("#dash-genome").innerHTML = `
      <div class="analysis-card" style="text-align:center;padding:34px 20px">
        <div style="font-family:var(--display);font-size:16px;font-weight:600;color:var(--ink-dim);margin-bottom:6px">No genome loaded</div>
        <div class="hint" style="margin-bottom:16px">Upload a FASTA file or load the bundled example to begin.</div>
        <div class="btn-row" style="justify-content:center">
          <button class="btn sm" onclick="go('genome')">Open Genome Workspace</button>
          <button class="btn sm primary" onclick="go('workspace')">Use example genome</button>
        </div>
      </div>`;
  } else {
    const st = g.stats || {};
    const b = st.base_counts || {};
    const total = st.total_bases || 1;
    const order = ["A", "C", "G", "T"];
    const others = Object.keys(b).filter((k) => !order.includes(k))
      .reduce((a, k) => a + (b[k] || 0), 0);
    const segs = [
      ...order.map((k) => ({ k, n: b[k] || 0 })),
      { k: "other", n: others },
    ].filter((s) => s.n > 0);
    const bar = segs.map((s) => {
      const pct = (s.n / total) * 100;
      const cls = s.k === "other" ? "b-N" : "b-" + s.k;
      const label = s.k === "other" ? "other" : s.k;
      return `<div class="basebar-i ${cls}" style="width:${pct.toFixed(2)}%" title="${label}: ${pct.toFixed(1)}%"></div>`;
    }).join("");
    const legend = segs.map((s) => {
      const pct = (s.n / total) * 100;
      const cls = s.k === "other" ? "b-N" : "b-" + s.k;
      const label = s.k === "other" ? "ambiguous" : s.k;
      return `<span class="lg"><span class="sw ${cls}" style="background:currentColor"></span>${label} ${pct.toFixed(1)}%</span>`;
    }).join("");
    const recs = (g.records || []).slice(0, 5);
    const maxLen = Math.max(...recs.map((r) => r.length), 1);
    $("#dash-genome").innerHTML = `
      <div class="dg-head">
        <span class="dg-file">${esc(g.filename || "")}</span>
        <span class="dg-meta">${fmtInt(st.record_count)} records · ${fmtBases(st.total_bases)} · GC ${(st.gc_percent ?? 0).toFixed(1)}%</span>
      </div>
      <div class="basebar">${bar}</div>
      <div class="basebar-legend">${legend}</div>
      ${recs.length ? `<div class="reclist">${recs.map((r) => `
        <div class="rec-row">
          <span class="rid">${esc(r.id)}</span>
          <span class="rlen">${fmtInt(r.length)} bp</span>
          <span class="rgc">${(r.gc_percent ?? 0).toFixed(1)}% GC</span>
          <span class="rec-track"><i style="width:${(r.length / maxLen * 100).toFixed(1)}%"></i></span>
        </div>`).join("")}</div>` : ""}`;
  }

  // Last analysis card
  if (s) {
    $("#dash-last").innerHTML = `
      <div class="analysis-card">
        <span class="ac-status">Complete</span>
        <div class="ac-guide">${esc(s.guide || "")}</div>
        <div class="ac-sub">${esc(s.fasta_name || "")} · ${modeLabel(s.processing_method || s.backend)}</div>
        <div class="config-summary">
          ${[["Candidates", fmtInt(s.candidate_count)],
             ["Scan time", fmtSec(s.elapsed_seconds)],
             ["PAM", (s.pam_patterns || []).join(", ") || "—"],
             ["Strands", (s.strands || []).join(" + ") || "—"],
          ].map(([k, v]) => `<div class="row"><span class="k">${k}</span><span class="v">${esc(v)}</span></div>`).join("")}
        </div>
        <div class="btn-row mt-16">
          <button class="btn sm primary" onclick="go('results')">View results →</button>
        </div>
      </div>`;
  } else {
    $("#dash-last").innerHTML = `<div class="analysis-card"><div class="value small text-faint" style="font-size:13px">No analysis has been run this session.</div></div>`;
  }

  // Processing capabilities
  const sys = state.system || {};
  const gpu = sys.gpu || {};
  const dask = sys.dask || {};
  const rows = [
    ["CPU processing", "Optimized genome scan engine", "var(--ok)"],
    ["GPU acceleration", gpu.available
      ? `${gpu.device_name || "GPU"} detected`
      : "Not available — CPU processing will be used", gpu.available ? "var(--ok)" : "var(--text-faint)"],
    ["Distributed processing", dask.available ? "Available — uses multiple CPU workers" : "Not available", dask.available ? "var(--ok)" : "var(--text-faint)"],
  ];
  $("#dash-backends").innerHTML = rows.map(([k, v, c]) => `
    <div class="stat"><div class="label">${k}</div>
    <div class="value small" style="font-size:12.5px;color:${c};margin-top:4px">${esc(v)}</div></div>`).join("");

  // History table
  const items = state.history.slice(0, 10);
  $("#dash-history-empty").style.display = items.length ? "none" : "";
  $("#dash-history").innerHTML = items.map((h) => {
    const m = h.summary || {};
    return `<tr ${h.id ? `data-hid="${esc(h.id)}" style="cursor:pointer" title="Open saved analysis"` : ""}>
      <td class="num">${esc((h.finished || "").replace("T", " ").slice(0, 19))}</td>
      <td>${esc(modeLabel(m.processing_method || m.backend))}</td>
      <td class="seq">${esc(m.guide || "—")}</td>
      <td class="num">${fmtInt(m.candidate_count)}</td>
      <td class="num">${fmtSec(m.elapsed_seconds)}</td>
      <td>${esc(m.fasta_name || "—")}</td>
    </tr>`;
  }).join("");
  $$("#dash-history tr[data-hid]").forEach((tr) =>
    (tr.onclick = () => openAnalysis(tr.dataset.hid)));
}

/* ---------------- genome ---------------- */
async function refreshGenome() {
  try { state.genome = await api("/api/genome"); } catch (_) { state.genome = { loaded: false }; }
  renderGenomeBar();
  renderGenome();
  renderWorkspaceChrome();
}

function colorSeq(seq) {
  return [...seq].map((c) => {
    const cls = "ACGT".includes(c) ? "b-" + c : c === "N" ? "b-N" : "";
    return cls ? `<span class="${cls}">${c}</span>` : c;
  }).join("");
}

function renderGenomeBar() {
  const g = state.genome || { loaded: false };
  const bar = $("#genome-bar");
  const nameEl = $("#ws-genome-name");
  $("#genome-clear").style.display = g.loaded ? "" : "none";
  if (!g.loaded) {
    nameEl.textContent = "";
    bar.innerHTML = `<div class="stat"><div class="value small text-faint">No genome loaded</div>
      <div class="hint">Upload a FASTA file or load the bundled example to start.</div></div>`;
    $("#genome-detail").style.display = "none";
    const dz = $("#dropzone-ws");
    if (dz) {
      dz.classList.remove("compact");
      dz.querySelector(".dz-title").textContent = "Drag & drop a FASTA genome here";
    }
    return;
  }
  const st = g.stats || {};
  nameEl.textContent = g.filename || "";
  const dz = $("#dropzone-ws");
  if (dz) {
    dz.classList.toggle("compact", true);
    dz.querySelector(".dz-title").textContent = "Genome loaded — drop a different FASTA to replace it";
  }
  bar.innerHTML = `<div class="grid cols-4">
    <div class="stat"><div class="label">Records</div><div class="value small">${fmtInt(st.record_count)}</div></div>
    <div class="stat"><div class="label">Total bases</div><div class="value small">${fmtBases(st.total_bases)}</div></div>
    <div class="stat"><div class="label">GC content</div><div class="value small">${(st.gc_percent ?? 0).toFixed(1)} %</div></div>
    <div class="stat"><div class="label">Ambiguous bases</div><div class="value small">${fmtInt(st.ambiguous_count)}</div></div>
  </div>`;
  // record preview selector
  const recs = g.records || [];
  $("#genome-detail").style.display = recs.length ? "" : "none";
  $("#rec-select").innerHTML = recs
    .map((r, i) => `<option value="${i}">${esc(r.id)} — ${fmtInt(r.length)} bp</option>`).join("");
  showRecordPreview(0);
  renderSidebarFoot();
}

function showRecordPreview(idx) {
  const g = state.genome;
  const r = g && g.records && g.records[idx];
  if (!r) { $("#rec-preview").innerHTML = ""; return; }
  $("#rec-meta").textContent = `${fmtInt(r.length)} bp · GC ${(r.gc_percent ?? 0).toFixed(2)}%${r.preview_truncated ? " · preview truncated" : ""}`;
  $("#rec-preview").innerHTML = colorSeq(r.preview) + (r.preview_truncated ? "\n…" : "");
}
$("#rec-select").addEventListener("change", (e) => showRecordPreview(+e.target.value));

function renderGenome() {
  const g = state.genome || { loaded: false };
  const statsEl = $("#genome-stats");
  if (!g.loaded) {
    statsEl.innerHTML = `<div class="stat"><div class="label">Status</div><div class="value small text-faint">No genome loaded</div></div>`;
    $("#rec-table").innerHTML = "";
    $("#rec-count").textContent = "";
    $("#genome-file").textContent = "";
    $("#genome-rec-detail").innerHTML = "";
    return;
  }
  const st = g.stats || {};
  const b = st.base_counts || {};
  statsEl.innerHTML = [
    ["Records", fmtInt(st.record_count)],
    ["Total bases", fmtBases(st.total_bases)],
    ["GC content", (st.gc_percent ?? 0).toFixed(1) + " %"],
    ["Ambiguous", fmtInt(st.ambiguous_count)],
    ["A / C / G / T", ["A","C","G","T"].map((k) => fmtInt(b[k] || 0)).join(" / ")],
  ].map(([l, v]) => `<div class="stat"><div class="label">${l}</div><div class="value small">${v}</div></div>`).join("");
  $("#genome-file").textContent = g.filename || "";
  const q = ($("#rec-search").value || "").toLowerCase();
  const rows = (g.records || []).filter((r) =>
    !q || r.id.toLowerCase().includes(q) || (r.description || "").toLowerCase().includes(q));
  $("#rec-count").textContent = `${rows.length} / ${g.records.length} records`;
  $("#rec-table").innerHTML = rows.map((r) => `
    <tr data-id="${esc(r.id)}">
      <td class="num">${esc(r.id)}</td>
      <td>${esc(r.description || "—")}</td>
      <td class="num">${fmtInt(r.length)}</td>
      <td class="num">${(r.gc_percent ?? 0).toFixed(1)}%</td>
      <td class="seq" style="max-width:340px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap">${colorSeq(r.preview)}${r.preview_truncated ? "…" : ""}</td>
    </tr>`).join("");
  $$("#rec-table tr").forEach((tr) => (tr.onclick = () => showGenomeRecord(tr.dataset.id)));
  if (rows.length) showGenomeRecord(rows[0].id);
  else $("#genome-rec-detail").innerHTML = "";
}

function showGenomeRecord(id) {
  const g = state.genome;
  if (!g || !g.loaded) return;
  const r = g.records.find((x) => x.id === id);
  if (!r) return;
  $("#genome-rec-detail").innerHTML = `
    <div class="flex-between"><h3 style="margin:0">${esc(r.id)} <span class="text-faint" style="font-weight:400">${esc(r.description || "")}</span></h3>
    <span class="text-faint mono-sm">${fmtInt(r.length)} bp · GC ${(r.gc_percent ?? 0).toFixed(2)}%</span></div>
    <div class="seq-block mt-8">${colorSeq(r.preview)}${r.preview_truncated ? "\n… (first " + r.preview.length + " bp shown)" : ""}</div>`;
}
$("#rec-search").addEventListener("input", renderGenome);

function genomeErrEl() {
  const gv = document.querySelector("#view-genome.active #genome-view-error");
  return gv || $("#genome-error");
}

async function uploadFasta(file) {
  const err = genomeErrEl();
  err.innerHTML = `<div class="notice"><span class="spinner"></span> Parsing ${esc(file.name)}…</div>`;
  const fd = new FormData();
  fd.append("file", file);
  try {
    state.genome = await api("/api/genome/upload", { method: "POST", body: fd });
    err.innerHTML = "";
    resetResults();
    await refreshJob();
    renderGenomeBar(); renderGenome(); renderWorkspaceChrome(); renderDashboard();
    initSequenceViewer();
  } catch (e2) {
    err.innerHTML = `<div class="error-box">${esc(e2.message)}</div>`;
  }
}

async function loadExampleGenome() {
  const err = genomeErrEl();
  err.innerHTML = `<div class="notice"><span class="spinner"></span> Loading example genome…</div>`;
  try {
    state.genome = await api("/api/genome/example", { method: "POST" });
    err.innerHTML = "";
    resetResults();
    await refreshJob();
    renderGenomeBar(); renderGenome(); renderWorkspaceChrome(); renderDashboard();
    initSequenceViewer();
  } catch (e2) {
    err.innerHTML = `<div class="error-box">${esc(e2.message)}</div>`;
  }
}

async function clearGenome() {
  await api("/api/genome", { method: "DELETE" });
  state.genome = { loaded: false };
  resetResults();
  await refreshJob();
  renderGenomeBar(); renderGenome(); renderWorkspaceChrome(); renderDashboard();
  initSequenceViewer();
}

function bindFileInput(inputSel, errSel) {
  $(inputSel).onchange = async (e) => {
    const f = e.target.files[0];
    e.target.value = "";
    if (f) await uploadFasta(f);
  };
}
bindFileInput("#fasta-file");
bindFileInput("#genome-file-input");

/* Drag & drop FASTA upload — works on both dropzones and anywhere on the page. */
function bindDropzone(zoneSel) {
  const zone = $(zoneSel);
  if (!zone) return;
  ["dragenter", "dragover"].forEach((ev) =>
    zone.addEventListener(ev, (e) => { e.preventDefault(); zone.classList.add("drag-over"); }));
  ["dragleave", "drop"].forEach((ev) =>
    zone.addEventListener(ev, (e) => { e.preventDefault(); zone.classList.remove("drag-over"); }));
  zone.addEventListener("drop", (e) => {
    const f = e.dataTransfer && e.dataTransfer.files && e.dataTransfer.files[0];
    if (!f) return;
    if (!/\.(fasta|fa|fna)$/i.test(f.name)) {
      genomeErrEl().innerHTML = `<div class="error-box">Unsupported file type — expected .fasta, .fa, or .fna.</div>`;
      return;
    }
    uploadFasta(f);
  });
}
bindDropzone("#dropzone-ws");
bindDropzone("#dropzone-gv");
/* Keep drops outside a zone from navigating the browser away. */
["dragover", "drop"].forEach((ev) =>
  window.addEventListener(ev, (e) => { if (!e.target.closest || !e.target.closest(".dropzone")) e.preventDefault(); }));

$("#genome-example").onclick = loadExampleGenome;
$("#genome-example2").onclick = loadExampleGenome;
$("#genome-clear").onclick = clearGenome;
$("#genome-clear2").onclick = clearGenome;

/* ---------------- sequence viewer ---------------- */
function initSequenceViewer() {
  const g = state.genome || {};
  const recs = g.records || [];
  const wsel = $("#gv-window");
  if (wsel) wsel.value = String(state.gv.window);
  $("#gv-rec").innerHTML = recs
    .map((r, i) => `<option value="${i}">${esc(r.id)} — ${fmtInt(r.length)} bp</option>`).join("");
  if (recs.length) {
    state.gv.record = recs[0].id;
    state.gv.start = 0;
  } else {
    state.gv.record = null;
    state.gv.start = 0;
  }
  renderSequenceViewer();
}

async function renderSequenceViewer() {
  const g = state.genome || {};
  const seqEl = $("#gv-seq");
  const metaEl = $("#gv-range");
  const nameEl = $("#gv-record-name");
  if (!g.loaded || !state.gv.record) {
    seqEl.innerHTML = `<span class="text-faint">No genome loaded.</span>`;
    metaEl.textContent = "";
    nameEl.textContent = "";
    return;
  }
  const rec = (g.records || []).find((r) => r.id === state.gv.record);
  const win = state.gv.window;
  // clamp start to record bounds
  const maxStart = Math.max(0, (rec ? rec.length : 0) - 1);
  state.gv.start = Math.max(0, Math.min(state.gv.start, maxStart));
  const end = Math.min(state.gv.start + win, rec ? rec.length : 0);
  try {
    const d = await api(`/api/genome/sequence?record=${encodeURIComponent(state.gv.record)}&start=${state.gv.start}&end=${end}`);
    seqEl.innerHTML = colorSeq(d.sequence);
    metaEl.textContent = `${fmtInt(d.start)}–${fmtInt(d.end)} of ${fmtInt(d.length)} bp`;
    nameEl.textContent = `${d.record}${d.description ? " — " + d.description : ""}`;
    $("#gv-prev").disabled = d.start <= 0;
    $("#gv-next").disabled = d.end >= d.length;
  } catch (e) {
    seqEl.innerHTML = `<span class="text-faint">${esc(e.message)}</span>`;
  }
}

$("#gv-rec").addEventListener("change", (e) => {
  const recs = (state.genome && state.genome.records) || [];
  const r = recs[+e.target.value];
  if (r) { state.gv.record = r.id; state.gv.start = 0; renderSequenceViewer(); }
});
$("#gv-window").addEventListener("change", (e) => {
  state.gv.window = Math.max(100, Math.min(10000, +e.target.value || 2000));
  renderSequenceViewer();
});
async function gvJump() {
  const v = parseInt($("#gv-jump").value, 10);
  if (isNaN(v) || v < 0) return;
  const g = state.genome || {};
  const rec = (g.records || []).find((r) => r.id === state.gv.record);
  if (rec) state.gv.start = Math.min(v, Math.max(0, rec.length - 1));
  await renderSequenceViewer();
}
$("#gv-jump-btn").onclick = gvJump;
$("#gv-jump").addEventListener("keydown", (e) => { if (e.key === "Enter") gvJump(); });
$("#gv-prev").onclick = () => { state.gv.start = Math.max(0, state.gv.start - state.gv.window); renderSequenceViewer(); };
$("#gv-next").onclick = async () => {
  // step forward by the actual window returned (may be < requested at edges)
  const g = state.genome || {};
  const rec = (g.records || []).find((r) => r.id === state.gv.record);
  if (rec) {
    const d = await api(`/api/genome/sequence?record=${encodeURIComponent(state.gv.record)}&start=${state.gv.start}&end=${state.gv.start + state.gv.window}`);
    state.gv.start = Math.min(d.end, rec.length - 1);
  }
  renderSequenceViewer();
};

function renderWorkspaceChrome() {
  const g = state.genome || { loaded: false };
  $("#ws-empty").style.display = (g.loaded || (state.job && state.job.summary)) ? "none" : "";
}

/* ---------------- guide config ---------------- */
const IUPAC_RE = /^[ACGTRYSWKMBDHVNacgtryswkmbdhvn\s]+$/;
function guideStatus() {
  const raw = $("#guide-input").value;
  const g = raw.replace(/\s+/g, "").toUpperCase().replace(/U/g, "T");
  const hint = $("#guide-hint");
  const prev = $("#guide-preview");
  const fail = (msg, color) => {
    hint.textContent = msg; hint.style.color = color;
    prev.style.display = "none"; return null;
  };
  if (!g) return fail("Guide is empty.", "var(--danger)");
  if (!IUPAC_RE.test(raw)) return fail("Invalid characters — IUPAC DNA only (ACGTRYSWKMBDHVN).", "var(--danger)");
  if (g.length < 10 || g.length > 30) return fail(`Length ${g.length} — must be 10–30 nt.`, "var(--warn)");
  hint.textContent = `Valid guide · ${g.length} nt${g !== raw.trim() ? " (normalised)" : ""}.`;
  hint.style.color = "var(--ok)";
  prev.innerHTML = colorSeq(g);
  prev.style.display = "";
  return g;
}
function renderConfigHints() {
  guideStatus();
  const pams = ($("#pam-input").value || "").split(",").map((s) => s.trim()).filter(Boolean);
  const strands = [$("#strand-plus").checked ? "+" : "", $("#strand-minus").checked ? "-" : ""].filter(Boolean);
  const cs = $("#config-summary");
  if (!pams.length && !strands.length) { cs.style.display = "none"; return; }
  cs.style.display = "";
  cs.innerHTML = `<div class="flex-between" style="font-size:12px">
    <span class="k">Configuration</span>
    <span>PAM <b class="v">${esc(pams.join(", ") || "—")}</b> · strands <b class="v">${esc(strands.join(" + ") || "—")}</b> · max MM <b class="v">${$("#mm-range").value}</b> · require PAM <b class="v">${$("#require-pam").checked ? "yes" : "no"}</b> · mode <b class="v">${esc(backendLabel($("#backend-select").value))}</b></span>
  </div>`;
}
["guide-input", "pam-input", "strand-plus", "strand-minus", "mm-range", "require-pam", "backend-select"]
  .forEach((id) => $("#" + id).addEventListener("input", renderConfigHints));
$("#mm-range").addEventListener("input", () => { $("#mm-val").textContent = $("#mm-range").value; renderConfigHints(); });
$("#cancel-analysis").onclick = async () => {
  try { await api("/api/analysis/cancel", { method: "POST" }); } catch (_) {}
};

function collectConfig() {
  const guide = guideStatus();
  const pams = ($("#pam-input").value || "").split(",").map((s) => s.trim()).filter(Boolean);
  const strands = [$("#strand-plus").checked ? "+" : "", $("#strand-minus").checked ? "-" : ""].filter(Boolean);
  return { guide, pams, strands };
}

/* ---------------- run analysis ---------------- */
$("#run-analysis").onclick = async () => {
  const err = $("#run-error");
  err.innerHTML = "";
  const g = state.genome || {};
  if (!g.loaded) { err.innerHTML = `<div class="error-box">Load a genome first — upload a FASTA or load the example.</div>`; return; }
  const { guide, pams, strands } = collectConfig();
  if (!guide) { err.innerHTML = `<div class="error-box">Fix the guide sequence first.</div>`; return; }
  if (!pams.length) { err.innerHTML = `<div class="error-box">Enter at least one PAM pattern.</div>`; return; }
  if (!strands.length) { err.innerHTML = `<div class="error-box">Select at least one strand.</div>`; return; }
  const btn = $("#run-analysis");
  btn.disabled = true;
  try {
    await api("/api/analyze", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        guide, pam_patterns: pams, strands,
        max_mismatches: +$("#mm-range").value,
        require_pam: $("#require-pam").checked,
        backend: $("#backend-select").value,
      }),
    });
    state.runStartMs = Date.now();
    state.selectedRank = null;
    state.aln = null;
    state.viewing = null; persistViewing();
    resetResults();
  } catch (e) {
    err.innerHTML = `<div class="error-box">${esc(e.message)}</div>`;
    btn.disabled = false;
    return;
  }
  await refreshJob();
};

/* ---------------- job polling / live status ---------------- */
async function refreshJob() {
  try { state.job = await api("/api/analysis"); } catch (_) { return; }
  renderRunStatus();
  // Page reload with a finished analysis: hydrate results once.
  const j = state.job;
  if (j && j.status === "done" && j.summary && !state.resultsLoaded) {
    state.resultsLoaded = true;
    await loadResults();
    showResultsPanel();
    renderResults();
  }
}

function renderRunStatus() {
  const j = state.job || { status: "idle" };
  const btn = $("#run-analysis");
  const statusEl = $("#run-status");
  const progWrap = $("#run-progress-wrap");
  const meta = $("#run-meta");
  const st = j.status;

  btn.disabled = st === "running";
  $("#cancel-analysis").style.display = st === "running" ? "" : "none";

  if (st === "idle") {
    statusEl.innerHTML = `<span class="text-faint" style="font-size:12.5px">Ready — press Start Analysis to scan the loaded genome.</span>`;
    progWrap.style.display = "none"; meta.style.display = "none";
    $("#run-error").innerHTML = "";
    return;
  }
  if (st === "running") {
    const pct = j.progress_total ? j.progress_done / j.progress_total : 0;
    const gg = state.genome || {};
    const gst = gg.stats || {};
    const scanInfo = gg.loaded
      ? ` — ${esc(gg.filename || "genome")} · ${fmtBases(gst.total_bases)} · both strands`
      : "";
    statusEl.innerHTML = `<div class="notice" style="padding:12px 16px"><span class="spinner"></span> <b>${esc(j.message || "running")}</b>${scanInfo}</div>`;
    progWrap.style.display = "";
    meta.style.display = "flex";
    $("#run-progress").style.width = Math.max(2, Math.round(pct * 100)) + "%";
    $("#run-chunks").textContent = j.progress_total ? `${j.progress_done} / ${j.progress_total} chunks` : "";
    const el = state.runStartMs ? (Date.now() - state.runStartMs) / 1000 : null;
    $("#run-elapsed").textContent = el != null ? el.toFixed(1) + " s" : "";
    return;
  }
  if (st === "error") {
    statusEl.innerHTML = "";
    progWrap.style.display = "none"; meta.style.display = "none";
    $("#run-error").innerHTML = `<div class="error-box">${esc(j.error || "analysis failed")}</div>`;
    return;
  }
  if (st === "cancelled") {
    statusEl.innerHTML = `<div class="notice" style="border-color:rgba(217,119,6,.45);color:var(--warn);padding:10px 14px">■ Analysis cancelled — partial results were discarded.</div>`;
    progWrap.style.display = "none"; meta.style.display = "none";
    $("#run-error").innerHTML = "";
    return;
  }
  // done
  progWrap.style.display = "";
  meta.style.display = "flex";
  $("#run-progress").style.width = "100%";
  $("#run-chunks").textContent = "complete";
  const s = j.summary;
  if (s) {
    statusEl.innerHTML = `<div class="notice" style="border-color:rgba(21,128,61,.4);color:var(--ok);padding:10px 14px;font-weight:600">✓ Analysis complete — ${fmtInt(s.candidate_count)} candidates found in ${fmtSec(s.elapsed_seconds)} (${modeLabel(s.processing_method)}).</div>`;
    $("#run-elapsed").textContent = fmtSec(s.total_seconds != null ? s.total_seconds : s.elapsed_seconds);
    renderExecPanel(s);
  } else {
    statusEl.innerHTML = `<div class="notice" style="padding:10px 14px">Analysis finished.</div>`;
  }
}

/* ---------------- execution metrics (real measured values) ---------------- */
function renderExecPanel(s) {
  const panel = $("#exec-panel");
  if (!panel || !s) return;
  panel.style.display = "";
  $("#exec-backend").textContent = modeLabel(s.processing_method || s.backend);
  const ex = s.extra || {};
  const st = s.scan_stats || {};
  const elapsed = s.elapsed_seconds || 0;
  const bases = st.bases_processed || 0;
  const throughput = elapsed > 0 && bases > 0 ? Math.round(bases / elapsed) : null;
  const mem = ex.memory_peak_bytes;

  const items = [
    ["Scan time (align)", fmtSec(elapsed)],
    ["Total time", fmtSec(ex.total_seconds)],
    ["Throughput", throughput != null ? fmtInt(throughput) + " bp/s" : "—"],
    ["Bases scanned", fmtBases(bases)],
    ["Windows evaluated", fmtInt(st.windows_evaluated)],
    ["Chunks scanned", ex.chunks_total != null
      ? `${fmtInt(st.chunks_scanned)} / ${fmtInt(ex.chunks_total)}`
      : fmtInt(st.chunks_scanned)],
    ["Peak memory", mem != null ? (mem / 1048576).toFixed(1) + " MiB" : "n/a"],
    ["Candidates", fmtInt(s.candidate_count)],
  ];
  const gt = ex.gpu_timing;
  if (gt) {
    items.push(["GPU transfer / compute / copy",
      `${fmtSec(gt.h2d_seconds)} / ${fmtSec(gt.kernel_seconds)} / ${fmtSec(gt.d2h_seconds)}`]);
    if (gt.vram_used_mb != null) items.push(["GPU memory used", gt.vram_used_mb.toFixed(1) + " MiB"]);
  }
  if (ex.dask_backend) items.push(["Distributed backend", String(ex.dask_backend)]);
  if (ex.workers != null) items.push(["Parallel workers", String(ex.workers)]);

  $("#exec-stats").innerHTML = items.map(([k, v]) =>
    `<div class="stat"><div class="label">${esc(k)}</div><div class="value small mono-sm" style="font-size:14px">${esc(v)}</div></div>`).join("");
  $("#exec-note").textContent =
    "All values are measured on this machine during the run. " +
    "Throughput = bases scanned ÷ scan time.";
}

/* ---------------- results ---------------- */
function resultsEndpoint() {
  return state.viewing
    ? `/api/analyses/${encodeURIComponent(state.viewing.id)}/results?limit=5000`
    : "/api/results?limit=5000";
}
function alignmentEndpoint(rank) {
  return state.viewing
    ? `/api/analyses/${encodeURIComponent(state.viewing.id)}/alignment?rank=${rank}`
    : `/api/candidates/${rank}/alignment`;
}

async function loadResults() {
  try {
    const d = await api(resultsEndpoint());
    state.results = d.items || [];
    state.resultsTotal = d.total;
  } catch (_) { state.results = []; state.resultsTotal = 0; }
}

function resetResults() {
  state.viewing = null; persistViewing();
  state.results = [];
  state.resultsTotal = 0;
  state.resultsLoaded = false;
  state.selectedRank = null;
  state.aln = null;
  $("#res-table").innerHTML = "";
  $("#results-panel").style.display = "none";
  $("#aln-panel").style.display = "none";
  $("#exec-panel").style.display = "none";
  $("#export-panel").style.display = "none";
  const rv = $("#rv-empty");
  if (rv) rv.style.display = "";
  const rb = $("#rv-banner");
  if (rb) rb.style.display = "none";
  const re = $("#reports-empty");
  if (re) re.style.display = "";
  renderWorkspaceChrome();
}

function showResultsPanel() {
  const s = state.viewing ? state.viewing.summary : (state.job && state.job.summary);
  if (!s) return;
  const rb = $("#rv-banner");
  if (rb) {
    rb.style.display = "";
    if (state.viewing) {
      rb.innerHTML = `
        <span class="db-check">🕘</span>
        <div class="db-text">
          <b>Viewing saved analysis</b>
          <span>${esc(state.viewing.finished ? state.viewing.finished.replace("T"," ").slice(0,19)+" UTC" : "")} · ${fmtInt(s.candidate_count)} candidates · guide <code>${esc(s.guide || "")}</code> · ${esc(modeLabel(s.processing_method || s.backend))} · ${fmtSec(s.elapsed_seconds)} · ${esc(s.fasta_name || "")}</span>
        </div>
        <button class="btn sm" id="rv-exit">← Back to live results</button>
        <button class="btn sm primary" onclick="go('reports')">Export report →</button>`;
      const exit = $("#rv-exit");
      if (exit) exit.onclick = () => { state.viewing = null; persistViewing(); resetResults(); refreshJob().then(() => { if (state.job && state.job.summary) { loadResults().then(() => { state.resultsLoaded = true; showResultsPanel(); renderResults(); }); } }); };
    } else {
      rb.innerHTML = `
        <span class="db-check">✓</span>
        <div class="db-text">
          <b>Analysis complete</b>
          <span>${fmtInt(s.candidate_count)} candidate${s.candidate_count === 1 ? "" : "s"} ranked · guide <code>${esc(s.guide || "")}</code> · ${esc(modeLabel(s.processing_method || s.backend))} · ${fmtSec(s.elapsed_seconds)} · ${esc(s.fasta_name || "")}</span>
        </div>
        <button class="btn sm" onclick="go('reports')">Export report →</button>`;
    }
  }
  $("#results-panel").style.display = "";
  $("#export-panel").style.display = "";
  const rv = $("#rv-empty");
  if (rv) rv.style.display = "none";
  const re = $("#reports-empty");
  if (re) re.style.display = "none";
  renderExecPanel(s);
  renderWorkspaceChrome();
}

function renderReports() {
  const has = !!(state.viewing || (state.job && state.job.summary));
  const ep = $("#export-panel");
  const re = $("#reports-empty");
  if (ep) ep.style.display = has ? "" : "none";
  if (re) re.style.display = has ? "none" : "";
  const q = state.viewing ? `?analysis_id=${encodeURIComponent(state.viewing.id)}` : "";
  const qi = state.viewing ? `?analysis_id=${encodeURIComponent(state.viewing.id)}&inline=1` : "?inline=1";
  $("#fmt-csv").href = "/api/reports/csv" + q;
  $("#fmt-json").href = "/api/reports/json" + q;
  $("#fmt-html").href = "/api/reports/html" + q;
  $("#fmt-pdf").href = "/api/reports/pdf" + q;
  $("#fmt-html-preview").href = "/api/reports/html" + qi;
  const ctx = $("#reports-context");
  if (ctx) {
    ctx.textContent = state.viewing
      ? `Report source: saved analysis ${state.viewing.id} — the stored candidates and configuration, not a new scan.`
      : "Report source: the latest completed analysis in this session.";
  }
}

function filteredResults() {
  const q = ($("#res-search").value || "").toLowerCase();
  const strand = $("#res-strand").value;
  const type = $("#res-type").value;
  const mmMax = $("#res-mm").value;
  const minScore = parseFloat($("#res-minscore").value);
  return state.results.filter((c) => {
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
}

function renderResults() {
  const s = state.viewing ? state.viewing.summary : (state.job && state.job.summary);
  const has = state.results.length > 0 || state.viewing || (state.job && state.job.status === "done" && s);
  if (!has) {
    $("#res-count").textContent = "No results — run an analysis first.";
    $("#res-table").innerHTML = "";
    return;
  }
  if (s) $("#res-summary").textContent =
    `${fmtInt(s.candidate_count)} candidates · guide ${s.guide} · ${modeLabel(s.processing_method)} · ${fmtSec(s.elapsed_seconds)}`;
  const filtered = filteredResults();
  $("#res-count").textContent = `${filtered.length} of ${state.resultsTotal} candidates`;
  $("#res-legend").textContent = "score = geneware-heuristic-v1 (experimental ranking, not a validated prediction)";
  $("#res-empty").style.display = filtered.length ? "none" : "";
  $("#res-table").innerHTML = filtered.slice(0, 400).map((c) => `
    <tr data-rank="${c.rank}" class="${state.selectedRank === c.rank ? "selected" : ""}">
      <td class="num">${c.rank}</td>
      <td><div class="score-cell"><div class="score-bar"><i style="width:${Math.max(0, Math.min(100, c.score))}%"></i></div><span class="score-num">${c.score.toFixed(0)}</span></div></td>
      <td class="num">${esc(c.chromosome)}</td>
      <td class="num">${fmtInt(c.start)}–${fmtInt(c.end)}</td>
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
  await renderAlignment();
  $("#aln-panel").scrollIntoView({ behavior: "smooth", block: "nearest" });
}

/* ---------------- alignment inspector ---------------- */
async function renderAlignment() {
  if (!state.selectedRank) return;
  try {
    state.aln = await api(alignmentEndpoint(state.selectedRank));
  } catch (e) {
    $("#aln-panel").style.display = "none";
    return;
  }
  const a = state.aln;
  $("#aln-panel").style.display = "";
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
    ["PAM footprint (plus)", `${a.pam_start}–${a.pam_end}`],
    ["Strand", a.strand === "+" ? "forward" : "reverse"],
  ];
  $("#aln-meta").innerHTML = metas.map(([k, v]) =>
    `<div class="stat"><div class="label">${k}</div><div class="value small mono-sm" style="font-size:13px">${esc(v)}</div></div>`).join("");

  renderAlignmentGrid(a);
  $("#aln-context").innerHTML = a.plus_context ? colorSeq(a.plus_context) : "—";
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

  const filtered = filteredResults();
  const idx = filtered.findIndex((c) => c.rank === a.rank);
  $("#aln-prev").disabled = idx <= 0;
  $("#aln-next").disabled = idx < 0 || idx >= filtered.length - 1;
  $("#aln-prev").onclick = () => idx > 0 && selectCandidate(filtered[idx - 1].rank);
  $("#aln-next").onclick = () => idx >= 0 && idx < filtered.length - 1 && selectCandidate(filtered[idx + 1].rank);
}

function renderAlignmentGrid(a) {
  const segs = a.segments || [];
  const pamLen = a.pam ? a.pam.length : 0;
  const L = segs.length;
  const grid = $("#aln-grid");

  const ruler = segs.map((s) => `<span class="nt">${(s.position + 1) % 10 === 0 ? (s.position + 1) / 10 : "·"}</span>`).join("");
  const guide = segs.map((s) => `<span class="nt">${esc(s.guide)}</span>`).join("");
  const match = segs.map((s) => `<span class="nt ${s.kind}">${esc(s.matched)}</span>`).join("");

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
  const row = (label, cls, cells) =>
    `<div class="aln-row"><div class="aln-label">${label}</div><div class="aln-bases ${cls}">${cells}</div></div>`;
  grid.innerHTML =
    row("Position", "aln-ruler", ruler) +
    row("Guide 5′→3′", "aln-guide", guide) +
    row("Candidate", "aln-match", match) +
    row("PAM", "aln-pam", pamCells);
}

/* ---------------- performance center ---------------- */
function buildBenchBackendOptions() {
  const s = state.system || {};
  const gpu = s.gpu || {};
  const dask = s.dask || {};
  const sel = $("#bench-backend");
  const hint = $("#bench-backend-hint");
  if (!sel) return;
  sel.innerHTML = [
    ["auto", "Automatic — recommended"],
    ["cpu", "CPU"],
    gpu.available ? ["gpu", "GPU — accelerated"] : null,
    dask.available ? ["dask", "Distributed CPU"] : null,
  ].filter(Boolean).map(([v, l]) => `<option value="${v}">${esc(l)}</option>`).join("");
  const upd = () => {
    const v = sel.value;
    hint.textContent = v === "gpu" && !gpu.available
      ? "GPU acceleration is not available on this machine — the run will report the real result."
      : v === "dask" && !dask.available
        ? "Distributed processing is not available — the run will report the real result."
        : "Runs the identical workload; results are recorded below.";
  };
  sel.onchange = upd; upd();
}

async function refreshBenchmarks() {
  try {
    const d = await api("/api/benchmarks");
    state.benchmarks = d.items || [];
  } catch (_) { state.benchmarks = []; }
}

function benchDetailsHtml(b) {
  const det = b.details || {};
  const gt = det.gpu_timing;
  const parts = [];
  if (gt) {
    parts.push(`GPU timing — transfer ${fmtSec(gt.h2d_seconds)}, compute ${fmtSec(gt.kernel_seconds)}, copy ${fmtSec(gt.d2h_seconds)}` +
      (gt.vram_used_mb != null ? `, memory used ~${gt.vram_used_mb.toFixed(1)} MiB` : ""));
  }
  if (det.dask_backend) parts.push(`Distributed backend: ${det.dask_backend}`);
  if (det.memory_peak_bytes != null) parts.push(`Memory peak: ${(det.memory_peak_bytes / 1048576).toFixed(1)} MiB`);
  return parts.length ? `<div class="hint" style="font-size:11px;margin-top:4px">${esc(parts.join(" · "))}</div>` : "";
}

function renderBenchmarks() {
  const items = state.benchmarks;
  const panel = $("#bench-results-panel");
  const tbody = $("#bench-table");
  if (!items.length) { panel.style.display = "none"; $("#bench-compare").innerHTML = ""; return; }
  panel.style.display = "";
  $("#bench-count").textContent = `${items.length} recorded run(s)`;
  tbody.innerHTML = items.slice(0, 30).map((b, i) => `
    <tr>
      <td class="num">${esc((b.recorded_at || "").replace("T", " ").slice(5, 19))}</td>
      <td><span class="badge backend">${esc(modeLabel(b.backend))}</span></td>
      <td>${esc(b.fasta_name || "")} <span class="text-faint">${esc(b.guide || "")}</span></td>
      <td class="num">${fmtInt(b.bases_processed)}</td>
      <td class="num">${fmtInt(b.chunks_scanned)}</td>
      <td class="num">${fmtSec(b.align_seconds)}</td>
      <td class="num">${fmtSec(b.total_seconds)}</td>
      <td class="num">${b.throughput_bases_per_sec ? fmtInt(Math.round(b.throughput_bases_per_sec)) + " bp/s" : "—"}</td>
      <td class="num">${b.memory_peak_bytes != null ? (b.memory_peak_bytes / 1048576).toFixed(1) + " MiB" : "n/a"}</td>
      <td class="num">${fmtInt(b.candidates_found)}</td>
      <td><button class="btn sm ghost" data-bi="${i}">details</button></td>
    </tr>
    <tr class="bench-detail" data-bd="${i}" style="display:none"><td colspan="11">${benchDetailsHtml(b)}
      <span class="hint" style="font-size:11px">signature ${esc(b.candidate_signature || "—")} · parse ${fmtSec(b.parse_seconds)} · windows ${fmtInt(b.windows_evaluated)}</span></td></tr>`).join("");
  $$("#bench-table [data-bi]").forEach((btn) => (btn.onclick = () => {
    const row = $(`#bench-table [data-bd="${btn.dataset.bi}"]`);
    row.style.display = row.style.display === "none" ? "" : "none";
  }));
  renderBenchCompare();
}

function renderBenchCompare() {
  const el = $("#bench-compare");
  const items = state.benchmarks;
  // Group by identical workload fingerprint (genome + guide + params).
  const groups = {};
  for (const b of items) {
    const key = [b.fasta_name, b.guide, b.pam_patterns, b.strands,
      b.max_mismatches, b.require_pam, b.bases_processed].join("|");
    (groups[key] = groups[key] || []).push(b);
  }
  let best = null;
  for (const g of Object.values(groups)) {
    const cpu = g.find((b) => b.backend === "cpu");
    const gpu = g.find((b) => b.backend === "gpu");
    if (cpu && gpu && cpu.align_seconds > 0 && gpu.align_seconds > 0) {
      const speedup = cpu.align_seconds / gpu.align_seconds;
      const consistent = cpu.candidate_signature && gpu.candidate_signature
        ? cpu.candidate_signature === gpu.candidate_signature : null;
      const card = `
        <div class="panel" style="padding:14px 16px">
          <div class="label" style="font-size:11px;color:var(--text-faint);text-transform:uppercase;letter-spacing:.6px">CPU vs GPU — ${esc(g[0].fasta_name || "")}</div>
          <div class="grid cols-3 mt-16">
            <div class="stat"><div class="label">CPU align</div><div class="value small">${fmtSec(cpu.align_seconds)}</div></div>
            <div class="stat"><div class="label">GPU align</div><div class="value small">${fmtSec(gpu.align_seconds)}</div></div>
            <div class="stat"><div class="label">GPU speedup</div><div class="value small" style="color:${speedup >= 1 ? "var(--ok)" : "var(--warn)"}">${speedup.toFixed(2)}×</div></div>
          </div>
          <div class="hint mt-8" style="font-size:11.5px">Candidates: CPU ${fmtInt(cpu.candidates_found)}, GPU ${fmtInt(gpu.candidates_found)}
            ${consistent === true ? "— identical result sets ✓" : consistent === false ? "— <b>result sets differ</b>" : ""}.
            GPU timing includes real data transfer, compute, and copy measurements (expand details above).</div>
        </div>`;
      if (!best) best = card;
    }
  }
  el.innerHTML = best || "";
}

function renderPerformance() {
  const g = (state.genome || {});
  const hasGenome = !!g.loaded;
  $("#perf-nogenome").style.display = hasGenome ? "none" : "";
  $("#perf-form").style.display = hasGenome ? "" : "none";
  // Pre-fill guide from the last analysis config when available.
  const lastGuide = (state.job && state.job.summary && state.job.summary.guide) || "";
  if (lastGuide && !$("#bench-guide").dataset.touched) {
    $("#bench-guide").value = lastGuide;
  }
  const sys = state.system || {};
  const gpu = sys.gpu || {};
  const dask = sys.dask || {};
  $("#perf-cpu").innerHTML = [
    ["Processor threads", sys.cpu_count ?? "?"],
    ["Scan engine", "Optimized genome-wide matcher"],
    ["Last scan", state.job && state.job.summary ? fmtSec(state.job.summary.elapsed_seconds) : "—"],
  ].map(([k, v]) => `<div class="stat"><div class="label">${k}</div><div class="value small" style="font-size:13px">${esc(v)}</div></div>`).join("");
  $("#perf-gpu").innerHTML = gpu.available ? [
    ["Device", gpu.device_name || "?"],
    ["Memory", gpu.vram_total_mb ? (gpu.vram_total_mb / 1024).toFixed(1) + " GiB" : "n/a"],
    ["Memory free", gpu.vram_free_mb != null ? (gpu.vram_free_mb / 1024).toFixed(1) + " GiB" : "n/a"],
    ["Status", "Available — used automatically in 'Automatic' mode"],
  ].map(([k, v]) => `<div class="stat"><div class="label">${k}</div><div class="value small" style="font-size:13px">${esc(v)}</div></div>`).join("")
    : `<div class="stat"><div class="value small text-faint" style="font-size:12.5px">Not available on this machine</div>
       <div class="hint mt-8" style="font-size:11px">GPU benchmarks are only offered when GPU acceleration is genuinely detected.</div></div>`;
  $("#perf-dask").innerHTML = dask.available
    ? `<div class="stat"><div class="value small" style="color:var(--ok);font-size:13px">Available</div>
       <div class="hint mt-8" style="font-size:11.5px">Splits the genome into independent chunks processed in parallel, then merges results identically to a sequential scan.</div></div>`
    : `<div class="stat"><div class="value small text-faint" style="font-size:12.5px">Not available</div>
       <div class="hint mt-8" style="font-size:11.5px">Distributed processing is not installed on this machine; CPU and GPU modes are unaffected.</div></div>`;
  renderBenchmarks();
  pollBenchJob();
}

async function pollBenchJob() {
  if (state.benchPollTimer) return;
  state.benchPollTimer = setInterval(async () => {
    try {
      const j = await api("/api/benchmark/status");
      renderBenchStatus(j);
      if (j.status === "done") {
        clearInterval(state.benchPollTimer); state.benchPollTimer = null;
        await refreshBenchmarks(); renderBenchmarks();
      } else if (j.status === "error") {
        clearInterval(state.benchPollTimer); state.benchPollTimer = null;
      }
    } catch (_) {}
  }, 800);
}

function renderBenchStatus(j) {
  const st = j.status || "idle";
  const btn = $("#bench-run");
  const wrap = $("#bench-progress-wrap");
  const err = $("#bench-error");
  if (st === "running") {
    btn.disabled = true;
    wrap.style.display = "";
    const pct = j.progress_total ? j.progress_done / j.progress_total : 0;
    $("#bench-progress").style.width = Math.max(2, Math.round(pct * 100)) + "%";
    $("#bench-status").innerHTML = `<span class="notice" style="padding:8px 12px;display:inline-block"><span class="spinner"></span> ${esc(j.message || "running")} — benchmark in progress.</span>`;
  } else if (st === "done") {
    btn.disabled = false; wrap.style.display = "none";
    const b = j.summary;
    $("#bench-status").innerHTML = b
      ? `<span class="notice" style="border-color:rgba(21,128,61,.4);color:var(--ok);padding:8px 12px;display:inline-block;font-weight:600">✓ Benchmark recorded — ${modeLabel(b.backend)} · ${fmtSec(b.align_seconds)} scan · ${b.throughput_bases_per_sec ? fmtInt(Math.round(b.throughput_bases_per_sec)) + " bp/s" : ""}</span>`
      : `<span class="notice" style="padding:8px 12px;display:inline-block">Benchmark complete.</span>`;
  } else if (st === "error") {
    btn.disabled = false; wrap.style.display = "none";
    err.innerHTML = `<div class="error-box">${esc(j.error || "benchmark failed")}</div>`;
  } else {
    btn.disabled = false; wrap.style.display = "none";
  }
}

$("#bench-guide").addEventListener("input", () => { $("#bench-guide").dataset.touched = "1"; });
$("#bench-run").onclick = async () => {
  const err = $("#bench-error");
  err.innerHTML = "";
  const g = state.genome || {};
  if (!g.loaded) { err.innerHTML = `<div class="error-box">Load a genome first.</div>`; return; }
  const guide = ($("#bench-guide").value || "").trim();
  const pams = ($("#bench-pam").value || "").split(",").map((s) => s.trim()).filter(Boolean);
  if (!guide || !pams.length) { err.innerHTML = `<div class="error-box">Guide and at least one PAM pattern are required.</div>`; return; }
  $("#bench-run").disabled = true;
  try {
    await api("/api/benchmark", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        guide, pam_patterns: pams,
        strands: ["+", "-"],
        max_mismatches: Math.max(0, Math.min(10, +$("#bench-mm").value || 0)),
        require_pam: true,
        backend: $("#bench-backend").value,
        chunk_size: Math.max(1000, +$("#bench-chunk").value || 1000000),
        overlap: 64,
      }),
    });
    state.benchStartMs = Date.now();
  } catch (e) {
    err.innerHTML = `<div class="error-box">${esc(e.message)}</div>`;
    $("#bench-run").disabled = false;
  }
};
$("#bench-clear").onclick = async () => {
  await api("/api/benchmarks", { method: "DELETE" });
  state.benchmarks = [];
  renderBenchmarks();
};

/* ---------------- genome library ---------------- */
const fmtBytes = (n) => {
  if (n == null) return "—";
  if (n >= 1048576) return (n / 1048576).toFixed(1) + " MiB";
  if (n >= 1024) return (n / 1024).toFixed(1) + " KiB";
  return n + " B";
};

async function refreshGenomeLibrary() {
  try {
    const d = await api("/api/genomes");
    state.genomes = d.items || [];
  } catch (_) { state.genomes = []; }
  renderGenomeLibrary();
}

function renderGenomeLibrary() {
  const items = state.genomes || [];
  const tbody = $("#genome-lib-table");
  if (!tbody) return;
  $("#genome-lib-count").textContent = items.length ? `${items.length} file(s)` : "";
  $("#genome-lib-empty").style.display = items.length ? "none" : "";
  tbody.innerHTML = items.map((g) => {
    const st = g.stats || {};
    return `<tr>
      <td class="num">${esc(g.name)}${g.loaded ? ' <span class="badge exact" style="margin-left:6px">loaded</span>' : ""}</td>
      <td class="num">${fmtBytes(g.size_bytes)}</td>
      <td class="num">${st.record_count != null ? fmtInt(st.record_count) : "—"}</td>
      <td class="num">${st.total_bases != null ? fmtBases(st.total_bases) : "—"}</td>
      <td class="num">${st.gc_percent != null ? (+st.gc_percent).toFixed(1) + "%" : "—"}</td>
      <td class="num">${esc((g.modified || "").replace("T", " ").slice(0, 16))}</td>
      <td style="white-space:nowrap">
        <button class="btn sm" data-gl="${esc(g.name)}">Load</button>
        <button class="btn sm ghost" data-gd="${esc(g.name)}">Delete</button>
      </td>
    </tr>`;
  }).join("");
  $$("#genome-lib-table [data-gl]").forEach((b) => (b.onclick = () => loadLibraryGenome(b.dataset.gl)));
  $$("#genome-lib-table [data-gd]").forEach((b) => (b.onclick = async () => {
    if (!confirm(`Delete ${b.dataset.gd} from the genome library?`)) return;
    try {
      const r = await api(`/api/genomes/${encodeURIComponent(b.dataset.gd)}`, { method: "DELETE" });
      if (r.was_loaded) { state.genome = { loaded: false }; resetResults(); }
      await refreshGenome(); await refreshGenomeLibrary(); renderDashboard();
    } catch (e) { alert(e.message); }
  }));
}

async function loadLibraryGenome(name) {
  const err = genomeErrEl();
  err.innerHTML = `<div class="notice"><span class="spinner"></span> Loading ${esc(name)}…</div>`;
  try {
    state.genome = await api(`/api/genomes/${encodeURIComponent(name)}/load`, { method: "POST" });
    err.innerHTML = "";
    resetResults();
    await refreshJob();
    renderGenomeBar(); renderGenome(); renderWorkspaceChrome(); renderDashboard();
    initSequenceViewer();
    await refreshGenomeLibrary();
  } catch (e2) {
    err.innerHTML = `<div class="error-box">${esc(e2.message)}</div>`;
  }
}

/* ---------------- analysis history (saved analyses) ---------------- */
async function refreshAnalyses() {
  try {
    const d = await api("/api/analyses");
    state.analyses = d.items || [];
  } catch (_) { state.analyses = []; }
  renderAnalyses();
}

function renderAnalyses() {
  const items = state.analyses || [];
  const badge = $("#nav-hist-badge");
  if (badge) {
    badge.style.display = items.length ? "" : "none";
    badge.textContent = items.length > 99 ? "99+" : String(items.length);
  }
  const tbody = $("#hist-table");
  if (!tbody) return;
  $("#hist-count").textContent = items.length ? `${items.length} saved` : "";
  $("#hist-empty").style.display = items.length ? "none" : "";
  tbody.innerHTML = items.map((a) => `
    <tr>
      <td class="num">${esc((a.finished || "").replace("T", " ").slice(0, 19))}</td>
      <td class="seq">${esc(a.guide || "—")}</td>
      <td>${esc(a.fasta_name || "—")}</td>
      <td><span class="badge backend">${esc(modeLabel(a.processing_method || a.backend))}</span></td>
      <td class="num">${fmtInt(a.candidate_count)}</td>
      <td class="num">${fmtSec(a.elapsed_seconds)}</td>
      <td class="num">${a.max_mismatches ?? "—"}</td>
      <td style="white-space:nowrap">
        <button class="btn sm" data-ho="${esc(a.id)}">Open</button>
        <button class="btn sm ghost" data-hd="${esc(a.id)}">Delete</button>
      </td>
    </tr>`).join("");
  $$("#hist-table [data-ho]").forEach((b) => (b.onclick = () => openAnalysis(b.dataset.ho)));
  $$("#hist-table [data-hd]").forEach((b) => (b.onclick = async () => {
    if (!confirm("Delete this saved analysis? Its report files are not affected.")) return;
    try {
      await api(`/api/analyses/${encodeURIComponent(b.dataset.hd)}`, { method: "DELETE" });
      if (state.viewing && state.viewing.id === b.dataset.hd) { state.viewing = null; persistViewing(); resetResults(); }
      await refreshAnalyses();
    } catch (e) { alert(e.message); }
  }));
}

async function openAnalysis(id) {
  try {
    const meta = await api(`/api/analyses/${encodeURIComponent(id)}`);
    state.viewing = {
      id, summary: meta.summary, finished: meta.finished,
      fasta_name: meta.summary.fasta_name,
    };
    persistViewing();
    state.results = []; state.resultsTotal = 0;
    state.selectedRank = null; state.aln = null;
    $("#res-table").innerHTML = "";
    $("#results-panel").style.display = "";
    $("#aln-panel").style.display = "none";
    $("#exec-panel").style.display = "none";
    $("#export-panel").style.display = "";
    $("#reports-empty").style.display = "none";
    $("#rv-empty").style.display = "none";
    await loadResults();
    state.resultsLoaded = true;
    showResultsPanel();
    renderResults(); renderReports();
    go("results");
  } catch (e) {
    alert("Could not open analysis: " + e.message);
  }
}
window.openAnalysis = openAnalysis;
$("#hist-refresh") && ($("#hist-refresh").onclick = refreshAnalyses);

/* ---------------- settings ---------------- */
async function loadSettings() {
  try {
    const d = await api("/api/settings");
    state.settings = d.settings || {};
  } catch (_) { state.settings = {}; }
  renderSettings();
}

function renderSettings() {
  const s = state.settings || {};
  const set = (id, v) => { const el = $("#" + id); if (el && v != null) el.value = v; };
  set("set-backend", s.default_backend || "auto");
  set("set-pam", s.pam_patterns || "NGG");
  set("set-mm", s.max_mismatches ?? 0);
  set("set-chunk", s.chunk_size ?? 1000000);
  const sp = $("#set-strand-plus"), sm = $("#set-strand-minus"), rp = $("#set-require-pam");
  if (sp) sp.checked = (s.strands || ["+", "-"]).includes("+");
  if (sm) sm.checked = (s.strands || ["+", "-"]).includes("-");
  if (rp) rp.checked = s.require_pam !== false;
  // GPU/dask options may be unavailable — hide them honestly.
  const gpu = (state.system && state.system.gpu) || {};
  const dask = (state.system && state.system.dask) || {};
  const backendSel = $("#set-backend");
  if (backendSel) {
    const opts = [["auto", "Automatic — recommended"], ["cpu", "CPU"]];
    if (gpu.available) opts.push(["gpu", "GPU — accelerated"]);
    if (dask.available) opts.push(["dask", "Distributed CPU"]);
    backendSel.innerHTML = opts.map(([v, l]) => `<option value="${v}">${esc(l)}</option>`).join("");
    backendSel.value = ["auto", "cpu", "gpu", "dask"].includes(s.default_backend) ? s.default_backend : "auto";
    if (![...backendSel.options].some((o) => o.value === backendSel.value)) backendSel.value = "auto";
  }
  const sys = state.system || {};
  $("#set-system").innerHTML = [
    ["Version", "GeneWeaver v" + (sys.version || "?")],
    ["Python", sys.python || "?"],
    ["Platform", sys.platform || "?"],
    ["CPU threads", sys.cpu_count ?? "?"],
    ["Numba JIT", sys.numba || "not installed"],
    ["GPU", (sys.gpu && sys.gpu.available) ? (sys.gpu.device_name || "available") : "not available"],
    ["Distributed", (sys.dask && sys.dask.available) ? "available" : "not available"],
  ].map(([k, v]) => `<div class="stat"><div class="label">${k}</div><div class="value small" style="font-size:12.5px">${esc(v)}</div></div>`).join("");
  $("#set-storage").innerHTML =
    `Genomes, saved analyses, history, and these settings are stored under<br>` +
    `<code class="mono-sm" style="word-break:break-all">${esc(sys.data_dir || "~/.geneware")}</code><br>` +
    `They persist across restarts. Reports are written to the system temp folder.`;
}

function applySettingsToForms() {
  const s = state.settings || {};
  if (!Object.keys(s).length) return;
  if (s.pam_patterns) $("#pam-input").value = s.pam_patterns;
  if (s.strands) {
    $("#strand-plus").checked = s.strands.includes("+");
    $("#strand-minus").checked = s.strands.includes("-");
  }
  if (s.max_mismatches != null) {
    $("#mm-range").value = s.max_mismatches;
    $("#mm-val").textContent = s.max_mismatches;
  }
  if (s.require_pam != null) $("#require-pam").checked = !!s.require_pam;
  if (s.default_backend) $("#backend-select").value = s.default_backend;
  if (s.pam_patterns) $("#bench-pam").value = s.pam_patterns;
  if (s.max_mismatches != null) $("#bench-mm").value = s.max_mismatches;
  if (s.chunk_size != null) $("#bench-chunk").value = s.chunk_size;
  renderConfigHints();
}

$("#set-save").onclick = async () => {
  const status = $("#set-status");
  status.innerHTML = `<span class="spinner"></span> Saving…`;
  const strands = [$("#set-strand-plus").checked ? "+" : "", $("#set-strand-minus").checked ? "-" : ""].filter(Boolean);
  try {
    const d = await api("/api/settings", {
      method: "PUT",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        default_backend: $("#set-backend").value,
        pam_patterns: ($("#set-pam").value || "").trim(),
        strands,
        max_mismatches: Math.max(0, Math.min(10, +$("#set-mm").value || 0)),
        require_pam: $("#set-require-pam").checked,
        chunk_size: Math.max(1000, +$("#set-chunk").value || 1000000),
      }),
    });
    state.settings = d.settings;
    applySettingsToForms();
    status.innerHTML = `<span class="notice" style="border-color:rgba(21,128,61,.4);color:var(--ok);padding:6px 12px;display:inline-block;font-weight:600">✓ Settings saved</span>`;
  } catch (e) {
    status.innerHTML = `<span class="error-box" style="padding:6px 12px">${esc(e.message)}</span>`;
  }
};

/* ---------------- boot ---------------- */
boot();

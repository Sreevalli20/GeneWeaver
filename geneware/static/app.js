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
  runStartMs: null,
  resultsLoaded: false,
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
  if (view === "genome") renderGenome();
  if (view === "system") renderSystem();
  $("#main").scrollTop = 0;
}
$$(".nav-item").forEach((b) => (b.onclick = () => go(b.dataset.view)));
window.go = go;

/* ---------------- boot ---------------- */
async function boot() {
  try { state.system = await api("/api/system"); } catch (_) {}
  buildBackendOptions();
  renderSidebarFoot();
  await refreshGenome();
  await refreshJob();
  startPolling();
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
        await loadResults();
        state.resultsLoaded = true;
        showResultsPanel();
        renderResults();
      }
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
    gpu.available ? `GPU: ${gpu.backend || "cuda"}` : "GPU: off",
    (s.dask || {}).available ? "Dask ✓" : "Dask —",
  ];
  $("#sidebar-foot").innerHTML = chips.map((c) => `<span class="chip">${esc(c)}</span>`).join("");
  const hint = $("#backend-hint");
  if (hint && s.gpu) {
    hint.textContent = gpu.available
      ? `GPU detected: ${gpu.device_name || gpu.backend}. 'Auto' will prefer GPU.`
      : `GPU unavailable (${gpu.reason || "no CUDA device"}); CPU/Dask will be used.`;
  }
}

function buildBackendOptions() {
  const s = state.system || {};
  const gpu = s.gpu || {};
  const dask = s.dask || {};
  const opts = [
    ["auto", "Auto — best available"],
    ["cpu", "CPU (Numba JIT)"],
  ];
  if (gpu.available) opts.push(["gpu", "GPU (CUDA) — " + (gpu.device_name || "detected")]);
  if (dask.available) opts.push(["dask", "Dask parallel CPU"]);
  $("#backend-select").innerHTML = opts
    .map(([v, l]) => `<option value="${v}">${esc(l)}</option>`).join("");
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
    return;
  }
  const st = g.stats || {};
  nameEl.textContent = g.filename || "";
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

$("#fasta-file").onchange = async (e) => {
  const f = e.target.files[0];
  if (!f) return;
  $("#genome-error").innerHTML = `<div class="notice"><span class="spinner"></span> Parsing ${esc(f.name)}…</div>`;
  const fd = new FormData();
  fd.append("file", f);
  try {
    state.genome = await api("/api/genome/upload", { method: "POST", body: fd });
    $("#genome-error").innerHTML = "";
    resetResults();
    await refreshJob();
    renderGenomeBar(); renderGenome(); renderWorkspaceChrome();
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
    resetResults();
    await refreshJob();
    renderGenomeBar(); renderGenome(); renderWorkspaceChrome();
  } catch (err) {
    $("#genome-error").innerHTML = `<div class="error-box">${esc(err.message)}</div>`;
  }
};
$("#genome-clear").onclick = async () => {
  await api("/api/genome", { method: "DELETE" });
  state.genome = { loaded: false };
  resetResults();
  await refreshJob();
  renderGenomeBar(); renderGenome(); renderWorkspaceChrome();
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
function renderConfigHints() { guideStatus(); }
["guide-input", "pam-input", "strand-plus", "strand-minus", "mm-range", "require-pam", "backend-select"]
  .forEach((id) => $("#" + id).addEventListener("input", renderConfigHints));
$("#mm-range").addEventListener("input", () => { $("#mm-val").textContent = $("#mm-range").value; });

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

  if (st === "idle") {
    statusEl.innerHTML = `<span class="text-faint" style="font-size:12.5px">Ready — press Run analysis to scan the loaded genome.</span>`;
    progWrap.style.display = "none"; meta.style.display = "none";
    $("#run-error").innerHTML = "";
    return;
  }
  if (st === "running") {
    const pct = j.progress_total ? j.progress_done / j.progress_total : 0;
    statusEl.innerHTML = `<div class="notice" style="padding:10px 14px"><span class="spinner"></span> <b>${esc(j.message || "running")}</b> — real backend execution.</div>`;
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
  // done
  progWrap.style.display = "";
  meta.style.display = "flex";
  $("#run-progress").style.width = "100%";
  $("#run-chunks").textContent = "complete";
  const s = j.summary;
  if (s) {
    statusEl.innerHTML = `<div class="notice" style="border-color:rgba(52,211,153,.4);color:#6ee7b7;padding:10px 14px">✓ Analysis complete on <b>${esc(s.processing_method)}</b> — ${fmtInt(s.candidate_count)} candidates in ${fmtSec(s.elapsed_seconds)}.</div>`;
    $("#run-elapsed").textContent = fmtSec(s.total_seconds != null ? s.total_seconds : s.elapsed_seconds);
  } else {
    statusEl.innerHTML = `<div class="notice" style="padding:10px 14px">Analysis finished.</div>`;
  }
}

/* ---------------- results ---------------- */
async function loadResults() {
  try {
    const d = await api("/api/results?limit=5000");
    state.results = d.items || [];
    state.resultsTotal = d.total;
  } catch (_) { state.results = []; state.resultsTotal = 0; }
}

function resetResults() {
  state.results = [];
  state.resultsTotal = 0;
  state.resultsLoaded = false;
  state.selectedRank = null;
  state.aln = null;
  $("#res-table").innerHTML = "";
  $("#results-panel").style.display = "none";
  $("#aln-panel").style.display = "none";
  $("#export-panel").style.display = "none";
  renderWorkspaceChrome();
}

function showResultsPanel() {
  const s = state.job && state.job.summary;
  if (!s) return;
  $("#results-panel").style.display = "";
  $("#export-panel").style.display = "";
  renderWorkspaceChrome();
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
  const s = state.job && state.job.summary;
  const has = state.results.length > 0 || (state.job && state.job.status === "done" && s);
  if (!has) {
    $("#res-count").textContent = "No results — run an analysis first.";
    $("#res-table").innerHTML = "";
    return;
  }
  if (s) $("#res-summary").textContent =
    `${fmtInt(s.candidate_count)} candidates · guide ${s.guide} · ${s.processing_method} · ${fmtSec(s.elapsed_seconds)}`;
  const filtered = filteredResults();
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
  await renderAlignment();
  $("#aln-panel").scrollIntoView({ behavior: "smooth", block: "nearest" });
}

/* ---------------- alignment inspector ---------------- */
async function renderAlignment() {
  if (!state.selectedRank) return;
  try {
    state.aln = await api(`/api/candidates/${state.selectedRank}/alignment`);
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
  $("#aln-context").textContent = a.plus_context || "—";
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

/* ---------------- system view ---------------- */
function renderSystem() {
  const s = state.system || {};
  const gpu = s.gpu || {};
  const dask = s.dask || {};
  $("#sys-runtime").innerHTML = [
    ["GeneWeaver", `v${s.version || "?"}`],
    ["Python", s.python || "?"],
    ["Platform", s.platform || "?"],
    ["CPU threads", s.cpu_count ?? "?"],
    ["Numba", s.numba || "not installed"],
  ].map(([k, v]) => `<div class="stat"><div class="label">${k}</div><div class="value small mono-sm" style="font-size:14px">${esc(v)}</div></div>`).join("");
  $("#sys-backends").innerHTML = [
    ["GPU (numba-cuda)", gpu.available
      ? `available — ${esc(gpu.device_name || "")} · CC ${esc(gpu.compute_capability || "?")} · ${gpu.vram_total_mb ? (gpu.vram_total_mb / 1024).toFixed(1) + " GiB VRAM" : ""}`
      : `unavailable — ${esc(gpu.reason || "no CUDA device")}`],
    ["Dask distributed", dask.available ? "available" : "not installed"],
    ["Aligner engine", "numba JIT with pure-Python fallback (GENEWEARE_ALIGNER_ENGINE)"],
  ].map(([k, v]) => `<div class="stat"><div class="label">${k}</div><div class="value small" style="font-size:13px">${v}</div></div>`).join("");
  const j = state.job;
  const sum = j && j.summary;
  $("#sys-last").innerHTML = sum ? `<div class="config-summary">
    ${[["Backend", sum.processing_method || sum.backend],
       ["Guide", sum.guide],
       ["Candidates", fmtInt(sum.candidate_count)],
       ["Scan time", fmtSec(sum.elapsed_seconds)],
       ["Genome", sum.fasta_name],
       ["Windows evaluated", fmtInt(sum.scan_stats && sum.scan_stats.windows_evaluated)],
    ].map(([k, v]) => `<div class="row"><span class="k">${k}</span><span class="v">${esc(v)}</span></div>`).join("")}
  </div>` : `<div class="stat"><div class="value small text-faint">No analysis has been run this session.</div></div>`;
}

/* ---------------- boot ---------------- */
boot();

/* GeneWeaver — customer-facing web app.
 *
 * Views: Home (analytics dashboard), Explore DNA (reference library),
 * Analyze (example or custom sequence), Results, History.
 * All scanning is performed by the real backend engine via /api/* —
 * this file only renders and orchestrates. No fabricated metrics.
 */
"use strict";

/* ---------------- helpers ---------------- */

const $ = (sel, root = document) => root.querySelector(sel);
const $$ = (sel, root = document) => [...root.querySelectorAll(sel)];

function esc(s) {
  return String(s ?? "").replace(/[&<>"']/g, (c) => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;",
  }[c]));
}

async function api(path, opts = {}) {
  const res = await fetch(path, opts);
  let body = null;
  try { body = await res.json(); } catch { /* non-JSON */ }
  if (!res.ok) {
    const detail = body && body.detail ? body.detail : `request failed (${res.status})`;
    const err = new Error(typeof detail === "string" ? detail : JSON.stringify(detail));
    err.status = res.status;
    throw err;
  }
  return body;
}

function toast(msg, isErr = false) {
  let el = $("#toast");
  if (!el) {
    el = document.createElement("div");
    el.id = "toast";
    document.body.appendChild(el);
  }
  el.textContent = msg;
  el.className = isErr ? "err show" : "show";
  clearTimeout(el._t);
  el._t = setTimeout(() => { el.className = isErr ? "err" : ""; }, 3800);
}

const IUPAC = "ACGTRYSWKMBDHVN";
const IUPAC_RE = new RegExp(`^[${IUPAC}acgtryswkmbdhvnUu]+$`);
const BASE_COLOR = { A: "#16a34a", C: "#2563eb", G: "#d97706", T: "#dc2626", U: "#dc2626" };

function cleanSeq(raw) {
  return String(raw || "").replace(/\s+/g, "").toUpperCase().replace(/U/g, "T");
}

function seqIssues(raw) {
  const compact = String(raw || "").replace(/\s+/g, "");
  const bad = [...new Set([...compact].filter((c) => !IUPAC_RE.test(c)))].sort();
  return { compact, bad };
}

function seqHtml(seq, maxLen) {
  const text = seq.length > maxLen ? seq.slice(0, maxLen) : seq;
  const spans = [...text].map((b) =>
    `<span class="nt" style="color:${BASE_COLOR[b] || "#64748b"}">${esc(b)}</span>`).join("");
  return `<span class="nt-wrap"><span class="bases">${spans}</span>${seq.length > maxLen ? "…" : ""}</span>`;
}

function fmtBases(n) {
  return (n ?? 0).toLocaleString("en-US") + " bases";
}

function fmtInt(n) {
  return (n ?? 0).toLocaleString("en-US");
}

function fmtTime(sec) {
  if (sec == null) return "—";
  if (sec < 1) return Math.round(sec * 1000) + " ms";
  if (sec < 60) return sec.toFixed(2) + " s";
  const m = Math.floor(sec / 60), s = Math.round(sec % 60);
  return `${m}m ${s}s`;
}

function fmtDate(iso) {
  if (!iso) return "—";
  const d = new Date(iso);
  return isNaN(d) ? iso : d.toLocaleString(undefined, {
    month: "short", day: "numeric", hour: "2-digit", minute: "2-digit",
  });
}

/* ---------------- tiny canvas chart helpers ---------------- */

const CH_COLORS = ["#0f766e", "#2563eb", "#d97706", "#dc2626", "#7c3aed", "#0891b2", "#65a30d", "#be185d"];

function setupCanvas(canvas) {
  const dpr = window.devicePixelRatio || 1;
  const w = canvas.clientWidth || 300;
  const h = canvas.clientHeight || 180;
  canvas.width = w * dpr;
  canvas.height = h * dpr;
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h };
}

function drawBarChart(canvas, labels, values, colors) {
  const { ctx, w, h } = setupCanvas(canvas);
  ctx.clearRect(0, 0, w, h);
  const padL = 30, padB = 26, padT = 10, padR = 8;
  const max = Math.max(...values, 1);
  const n = labels.length;
  const slot = (w - padL - padR) / n;
  const barW = Math.min(slot * 0.62, 64);
  ctx.font = "10px Inter, sans-serif";
  ctx.fillStyle = "#7d8b86";
  ctx.strokeStyle = "#e2e8e4";
  ctx.textAlign = "center";
  // gridlines + y labels
  for (let i = 0; i <= 4; i++) {
    const y = padT + (h - padT - padB) * (1 - i / 4);
    ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(w - padR, y); ctx.stroke();
    ctx.textAlign = "right";
    ctx.fillText(fmtInt(Math.round(max * i / 4)), padL - 6, y + 3);
  }
  labels.forEach((lab, i) => {
    const x = padL + slot * i + slot / 2;
    const bh = (h - padT - padB) * (values[i] / max);
    const y = h - padB - bh;
    ctx.fillStyle = colors[i % colors.length];
    ctx.beginPath();
    ctx.roundRect(x - barW / 2, y, barW, Math.max(bh, 2), 4);
    ctx.fill();
    ctx.fillStyle = "#45554f";
    ctx.fillText(lab, x, h - padB + 14);
    if (values[i] > 0) {
      ctx.fillStyle = "#14201c";
      ctx.font = "600 10px Inter, sans-serif";
      ctx.fillText(fmtInt(values[i]), x, y - 4);
      ctx.font = "10px Inter, sans-serif";
    }
  });
}

function drawDonut(canvas, segments) {
  // segments: [{label, value, color}]
  const { ctx, w, h } = setupCanvas(canvas);
  ctx.clearRect(0, 0, w, h);
  const total = segments.reduce((a, s) => a + s.value, 0);
  const cx = w / 2, cy = h / 2, r = Math.min(w, h) / 2 - 26;
  if (!total) {
    ctx.fillStyle = "#7d8b86"; ctx.font = "12px Inter, sans-serif";
    ctx.textAlign = "center"; ctx.fillText("No data yet", cx, cy);
    return;
  }
  let a0 = -Math.PI / 2;
  for (const s of segments) {
    const a1 = a0 + (s.value / total) * Math.PI * 2;
    ctx.beginPath();
    ctx.moveTo(cx, cy);
    ctx.arc(cx, cy, r, a0, a1);
    ctx.closePath();
    ctx.fillStyle = s.color;
    ctx.fill();
    a0 = a1;
  }
  ctx.beginPath(); ctx.arc(cx, cy, r * 0.62, 0, Math.PI * 2);
  ctx.fillStyle = "#ffffff"; ctx.fill();
  ctx.fillStyle = "#14201c"; ctx.font = "700 20px Fraunces, serif";
  ctx.textAlign = "center"; ctx.fillText(fmtInt(total), cx, cy + 2);
  ctx.fillStyle = "#7d8b86"; ctx.font = "10px Inter, sans-serif";
  ctx.fillText("total", cx, cy + 18);
  // legend
  let lx = 10, ly = h - 8;
  ctx.font = "10.5px Inter, sans-serif";
  for (const s of segments) {
    const txt = `${s.label} ${fmtInt(s.value)}`;
    const tw = ctx.measureText(txt).width + 22;
    if (lx + tw > w) { lx = 10; ly -= 15; }
    ctx.fillStyle = s.color;
    ctx.fillRect(lx, ly - 8, 9, 9);
    ctx.fillStyle = "#45554f";
    ctx.fillText(txt, lx + 13, ly);
    lx += tw + 8;
  }
}

function drawLineChart(canvas, points, label) {
  // points: [{x (label), y}]
  const { ctx, w, h } = setupCanvas(canvas);
  ctx.clearRect(0, 0, w, h);
  const padL = 34, padB = 26, padT = 10, padR = 10;
  const vals = points.map((p) => p.y);
  const max = Math.max(...vals, 1);
  ctx.font = "10px Inter, sans-serif";
  ctx.strokeStyle = "#e2e8e4";
  for (let i = 0; i <= 4; i++) {
    const y = padT + (h - padT - padB) * (1 - i / 4);
    ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(w - padR, y); ctx.stroke();
    ctx.fillStyle = "#7d8b86"; ctx.textAlign = "right";
    ctx.fillText(fmtInt(Math.round(max * i / 4)), padL - 6, y + 3);
  }
  if (points.length < 2) {
    ctx.fillStyle = "#7d8b86"; ctx.textAlign = "center";
    ctx.fillText(points.length ? "One analysis so far" : "No analyses yet", w / 2, h / 2);
    return;
  }
  const px = (i) => padL + (w - padL - padR) * (i / (points.length - 1));
  const py = (v) => padT + (h - padT - padB) * (1 - v / max);
  // area fill
  ctx.beginPath();
  ctx.moveTo(px(0), h - padB);
  points.forEach((p, i) => ctx.lineTo(px(i), py(p.y)));
  ctx.lineTo(px(points.length - 1), h - padB);
  ctx.closePath();
  ctx.fillStyle = "rgba(15,118,110,.10)"; ctx.fill();
  // line
  ctx.beginPath();
  points.forEach((p, i) => i ? ctx.lineTo(px(i), py(p.y)) : ctx.moveTo(px(i), py(p.y)));
  ctx.strokeStyle = "#0f766e"; ctx.lineWidth = 2; ctx.stroke();
  // points + labels
  ctx.fillStyle = "#0f766e";
  points.forEach((p, i) => {
    ctx.beginPath(); ctx.arc(px(i), py(p.y), 3, 0, Math.PI * 2); ctx.fill();
    if (i === 0 || i === points.length - 1 || i % Math.ceil(points.length / 6) === 0) {
      ctx.fillStyle = "#7d8b86"; ctx.font = "9.5px Inter, sans-serif"; ctx.textAlign = "center";
      ctx.fillText(p.x, px(i), h - padB + 13);
      ctx.fillStyle = "#0f766e";
    }
  });
}

/* ---------------- router ---------------- */

const App = {
  view: "home",
  analysisId: null,
  liveSummary: null,
  results: null,
  allItems: [],
  filters: { strand: "all", mm: "all", pam: "all" },
  selectedRank: null,
  helixHome: null,
  helixDash: null,
  helixResult: null,
  helixPreview: null,
  previewTimer: null,
  exampleSeq: null,
  // reference library state
  references: [],
  refDetail: null,          // full payload of selected reference
  refSelectedGuide: null,
  exSelectedGuide: null,
  analyzePath: "example",   // example | custom
  analyzeMode: "paste",     // paste | fasta (custom path)
  systemInfo: null,
};

function go(view) {
  App.view = view;
  $$(".view").forEach((v) => v.classList.toggle("active", v.id === `view-${view}`));
  $$(".nav-item").forEach((b) => b.classList.toggle("active", b.dataset.view === view));
  window.scrollTo({ top: 0 });
  if (view === "home") loadDashboard();
  if (view === "library") loadReferences();
  if (view === "analyze") { ensureExamplePicker(); ensureBackendOptions(); updatePreviewVisibility(); }
  if (view === "results") renderResults();
  if (view === "history") loadHistory();
}

function targetLabel(a) {
  const name = a.fasta_name || "";
  if (a.reference && a.reference.name) return a.reference.name;
  if (!name || name === "pasted_sequence") return "Pasted sequence";
  return name;
}

/* ---------------- dashboard ---------------- */

async function ensureDashHelix() {
  if (App.helixDash) { App.helixDash.autoRotate = true; return; }
  const canvas = $("#helix-dash");
  if (!canvas || !window.GWHelix) return;
  App.helixDash = window.gwMountHelix(canvas, {});
  try {
    const { items } = await api("/api/references");
    const r = (items || []).find((x) => x.id === "hbb") || (items || [])[0];
    if (!r) return;
    const payload = await api(`/api/references/${encodeURIComponent(r.id)}`);
    const rec = (payload.records || [])[0];
    if (rec) {
      App.helixDash.setDNA(rec.sequence.slice(0, 400), {
        title: "Reference DNA",
        subtitle: `${r.name} · ${r.accession} · ${rec.length.toLocaleString()} bp`,
      });
      $("#helix-dash-caption").textContent =
        `Interactive double helix of ${r.name} (${r.accession}) — drag to rotate, scroll to zoom.`;
    }
  } catch { /* helix stays empty; dashboard data is what matters */ }
}

async function loadDashboard() {
  ensureDashHelix();
  const empty = $("#dash-empty"), body = $("#dash-body");
  try {
    const d = await api("/api/dashboard");
    const t = d.totals || {};
    if (!t.analyses) {
      empty.hidden = false; body.hidden = true;
      return;
    }
    empty.hidden = true; body.hidden = false;
    renderDashboard(d);
  } catch (e) {
    empty.hidden = false; body.hidden = true;
    empty.querySelector("p").textContent = "Could not load dashboard data: " + e.message;
  }
}

function renderDashboard(d) {
  const t = d.totals;
  const totalCand = Math.max(t.candidates, 1);
  const stat = (label, value, sub = "") =>
    `<div class="stat"><div class="stat-label">${esc(label)}</div>` +
    `<div class="stat-value">${value}</div>` +
    (sub ? `<div class="stat-sub">${esc(sub)}</div>` : "") + `</div>`;
  $("#dash-stats").innerHTML = [
    stat("Analyses performed", fmtInt(t.analyses), "saved scan records"),
    stat("DNA bases analyzed", fmtInt(t.bases), "total across all scans"),
    stat("Candidate sites", fmtInt(t.candidates), "ranked binding sites"),
    stat("Exact matches", fmtInt(t.exact),
         `${((100 * t.exact) / totalCand).toFixed(1)}% of candidates`),
    stat("Mismatched sites", fmtInt(t.near),
         `${((100 * t.near) / totalCand).toFixed(1)}% of candidates`),
    stat("Ambiguous-base sites", fmtInt(t.ambiguous), "contain IUPAC bases"),
  ].join("");

  const strandTot = (d.strand["+"] || 0) + (d.strand["-"] || 0);
  drawDonut($("#ch-strand"), [
    { label: "+ forward", value: d.strand["+"] || 0, color: "#0f766e" },
    { label: "− reverse", value: d.strand["-"] || 0, color: "#7c3aed" },
  ]);
  if (!strandTot) $("#ch-strand").getContext("2d") &&
    drawDonut($("#ch-strand"), [{ label: "none", value: 0, color: "#cbd5e1" }]);

  const mmKeys = Object.keys(d.mismatches || {}).sort((a, b) => +a - +b);
  drawBarChart($("#ch-mm"),
    mmKeys.map((k) => k === "6" ? "6+" : `${k} mm`),
    mmKeys.map((k) => d.mismatches[k]),
    ["#16a34a", "#65a30d", "#d97706", "#ea580c", "#dc2626", "#b91c1c", "#7f1d1d"]);

  const pamTot = (d.pam.compatible || 0) + (d.pam.incompatible || 0);
  drawBarChart($("#ch-pam"), ["Compatible", "Incompatible"],
    [d.pam.compatible || 0, d.pam.incompatible || 0], ["#0891b2", "#dc2626"]);
  if (!pamTot) drawBarChart($("#ch-pam"), ["Compatible", "Incompatible"], [0, 0], ["#0891b2", "#dc2626"]);

  const tl = (d.timeline || []).map((p, i) => ({
    x: fmtDate(p.finished).split(",")[0],
    y: p.candidates,
  }));
  $("#ch-trend-hint").textContent = `${tl.length} analysis${tl.length === 1 ? "" : "es"}`;
  drawLineChart($("#ch-trend"), tl, "candidates");

  // recent activity
  const rl = $("#dash-recent");
  rl.innerHTML = "";
  for (const a of d.recent || []) {
    const btn = document.createElement("button");
    btn.className = "recent-item";
    btn.innerHTML = `
      <div>
        <div class="ri-guide">${esc(a.guide || "—")}</div>
        <div class="ri-meta">${esc(a.target || targetLabel(a))} · ${esc(fmtDate(a.finished))}</div>
      </div>
      <div class="ri-count">${fmtInt(a.candidate_count)} <small>candidates</small></div>`;
    btn.onclick = () => openSavedResults(a.id);
    rl.appendChild(btn);
  }

  // DNA sequence overview
  const tg = $("#dash-targets");
  tg.innerHTML = "";
  for (const t2 of (d.targets || []).slice(0, 8)) {
    const div = document.createElement("div");
    div.className = "target-row";
    div.innerHTML = `
      <div class="tr-name" title="${esc(t2.name)}">${esc(t2.name)}</div>
      <div class="tr-meta">${t2.length ? fmtInt(t2.length) + " bp" : "—"}${t2.gc_percent != null ? ` · GC ${t2.gc_percent}%` : ""}</div>
      <div class="tr-count">${t2.analyses}×</div>`;
    tg.appendChild(div);
  }
  if (!(d.targets || []).length) tg.innerHTML = `<div class="empty">No targets yet.</div>`;
}

/* ---------------- reference library ---------------- */

async function loadReferences() {
  const grid = $("#ref-grid");
  try {
    const { items } = await api("/api/references");
    App.references = items || [];
    grid.innerHTML = "";
    for (const r of App.references) {
      const card = document.createElement("button");
      card.className = "ref-card" + (App.refDetail && App.refDetail.id === r.id ? " active" : "");
      card.innerHTML = `
        <div class="ref-card-top">
          <span class="ref-kind">${r.documented_guides ? "Documented guides" : "Reference"}</span>
        </div>
        <div class="ref-name">${esc(r.name)}</div>
        <div class="ref-org">${esc(r.organism)}</div>
        <div class="ref-id">${esc(r.gene_id)} · ${esc(r.accession)}</div>
        <div class="ref-foot">
          <span>${esc(r.source)}</span>
          <span class="ref-open">Open →</span>
        </div>`;
      card.onclick = () => selectReference(r.id);
      grid.appendChild(card);
    }
  } catch (e) {
    grid.innerHTML = `<div class="empty">Could not load reference library: ${esc(e.message)}</div>`;
  }
}

async function selectReference(refId) {
  try {
    const payload = await api(`/api/references/${encodeURIComponent(refId)}`);
    App.refDetail = payload;
    App.refSelectedGuide = null;
    renderRefDetail();
    $$(".ref-card").forEach((c) => c.classList.remove("active"));
    const idx = App.references.findIndex((r) => r.id === refId);
    if (idx >= 0) $$(".ref-card")[idx].classList.add("active");
    $("#ref-detail").hidden = false;
    $("#ref-detail").scrollIntoView({ behavior: "smooth", block: "nearest" });
  } catch (e) {
    toast("Could not load reference: " + e.message, true);
  }
}

function renderRefDetail() {
  const r = App.refDetail;
  if (!r) return;
  $("#refd-title").textContent = r.name;
  $("#refd-sub").textContent = `${r.organism} · ${r.gene_id} · ${r.accession} · ${r.source}`;
  $("#refd-desc").textContent = r.description;
  const rec = (r.records || [])[0];
  $("#refd-meta").innerHTML = [
    ["Accession", r.accession],
    ["Organism", r.organism],
    ["Gene / locus", r.gene_id],
    ["Sequence length", rec ? fmtInt(rec.length) + " bp" : "—"],
    ["Records", (r.records || []).length],
    ["Source", r.source],
    ["Documented guides", (r.guides || []).filter((g) => g.kind === "documented").length],
  ].map(([k, v]) => `<div class="meta-cell"><div class="k">${esc(k)}</div><div class="v">${esc(v)}</div></div>`).join("");

  $("#refd-seq").innerHTML = rec ? seqHtml(rec.sequence, 320) : "";
  $("#refd-seqlen").textContent = rec
    ? `Showing first 320 of ${fmtInt(rec.length)} bp — full sequence is used automatically when you analyze.`
    : "";

  const gl = $("#refd-guides");
  gl.innerHTML = "";
  (r.guides || []).forEach((g, i) => {
    const lab = document.createElement("label");
    lab.className = "guide-opt";
    lab.innerHTML = `
      <input type="radio" name="refd-guide" value="${i}">
      <div class="guide-opt-body">
        <div class="guide-seq mono">${esc(g.guide)} <span class="pam-tag">PAM ${esc(g.pam)}</span> <span class="strand-tag">${g.strand === "-" ? "−" : "+"} strand</span></div>
        <div class="guide-src">
          <i class="kind-badge ${g.kind === "documented" ? "kind-doc" : "kind-gen"}">${g.kind === "documented" ? "Documented" : "Generated"}</i>
          ${esc(g.source)}
        </div>
        ${g.note ? `<div class="guide-note">${esc(g.note)}</div>` : ""}
      </div>`;
    lab.querySelector("input").onchange = () => { App.refSelectedGuide = g; };
    gl.appendChild(lab);
  });
  // default: first documented guide, else first generated
  const defIdx = (r.guides || []).findIndex((g) => g.kind === "documented");
  const pick = defIdx >= 0 ? defIdx : 0;
  if ((r.guides || [])[pick]) {
    const inp = gl.querySelector(`input[value="${pick}"]`);
    if (inp) inp.checked = true;
    App.refSelectedGuide = r.guides[pick];
  }
  $("#refd-action-note").textContent = "Uses default scan settings (both strands, NGG PAM, ≤2 mismatches) — adjust under Advanced options on the Analyze page.";
}

/* ---------------- analyze ---------------- */

let analyzeMode = "paste";
let pollTimer = null;

function setAnalyzePath(path) {
  App.analyzePath = path;
  $$("#an-path .seg-btn").forEach((b) => b.classList.toggle("active", b.dataset.path === path));
  $("#path-example").hidden = path !== "example";
  $("#path-custom").hidden = path !== "custom";
  $("#analyze-error").hidden = true;
  if (path === "example") ensureExamplePicker();
  if (path === "custom") updatePreviewVisibility();
}

function setAnalyzeMode(mode) {
  analyzeMode = mode;
  $$("#target-mode .seg-btn").forEach((b) =>
    b.classList.toggle("active", b.dataset.mode === mode));
  $("#mode-paste").hidden = mode !== "paste";
  $("#mode-fasta").hidden = mode !== "fasta";
  $("#analyze-error").hidden = true;
  updatePreviewVisibility();
}

async function ensureExamplePicker() {
  const sel = $("#ex-ref");
  if (sel.options.length && App.refDetail) {
    // Keep the picker in sync when a reference was chosen in the library.
    if (App.refDetail.id !== sel.value) {
      sel.value = App.refDetail.id;
      renderExamplePicker();
    }
    return;
  }
  try {
    if (!App.references.length) {
      const { items } = await api("/api/references");
      App.references = items || [];
    }
  } catch (e) {
    $("#ex-ref-info").textContent = "Could not load references: " + e.message;
    return;
  }
  sel.innerHTML = App.references.map((r) =>
    `<option value="${esc(r.id)}">${esc(r.name)} — ${esc(r.accession)}</option>`).join("");
  // Default to HBB (has documented guides) when present.
  const def = App.references.find((r) => r.id === "hbb") || App.references[0];
  if (def) sel.value = def.id;
  sel.onchange = () => loadExampleRef(sel.value);
  if (def) loadExampleRef(def.id);
}

async function loadExampleRef(refId) {
  try {
    const payload = await api(`/api/references/${encodeURIComponent(refId)}`);
    App.refDetail = payload;
    renderExamplePicker();
  } catch (e) {
    $("#ex-ref-info").textContent = "Could not load reference: " + e.message;
  }
}

function renderExamplePicker() {
  const r = App.refDetail;
  if (!r) return;
  const rec = (r.records || [])[0];
  $("#ex-ref-info").innerHTML = `
    <div class="ref-picked-meta">
      <strong>${esc(r.name)}</strong> · ${esc(r.organism)} · ${esc(r.gene_id)} ·
      accession ${esc(r.accession)} · ${rec ? fmtInt(rec.length) + " bp" : ""} · ${esc(r.source)}
    </div>`;
  $("#ex-seq-preview").innerHTML = rec ? seqHtml(rec.sequence, 160) : "";

  const gl = $("#ex-guides");
  gl.innerHTML = "";
  (r.guides || []).forEach((g, i) => {
    const lab = document.createElement("label");
    lab.className = "guide-opt";
    lab.innerHTML = `
      <input type="radio" name="ex-guide" value="${i}">
      <div class="guide-opt-body">
        <div class="guide-seq mono">${esc(g.guide)} <span class="pam-tag">PAM ${esc(g.pam)}</span> <span class="strand-tag">${g.strand === "-" ? "−" : "+"}</span></div>
        <div class="guide-src"><i class="kind-badge ${g.kind === "documented" ? "kind-doc" : "kind-gen"}">${g.kind === "documented" ? "Documented" : "Generated"}</i> ${esc(g.source)}</div>
      </div>`;
    lab.querySelector("input").onchange = () => { App.exSelectedGuide = g; };
    gl.appendChild(lab);
  });
  const defIdx = (r.guides || []).findIndex((g) => g.kind === "documented");
  const pick = defIdx >= 0 ? defIdx : 0;
  if ((r.guides || [])[pick]) {
    const inp = gl.querySelector(`input[value="${pick}"]`);
    if (inp) inp.checked = true;
    App.exSelectedGuide = r.guides[pick];
  }
}

function updateSeqMeta() {
  const raw = $("#seq-input").value;
  const { compact, bad } = seqIssues(raw);
  const meta = $("#seq-meta");
  const err = $("#seq-error");
  if (!compact) {
    meta.textContent = "0 bases";
    meta.className = "field-meta";
    err.hidden = true;
    return;
  }
  if (bad.length) {
    meta.textContent = `${compact.length.toLocaleString()} characters`;
    meta.className = "field-meta bad";
    err.textContent = `Invalid character(s): ${bad.join(", ")} — expected IUPAC DNA alphabet.`;
    err.hidden = false;
    return;
  }
  err.hidden = true;
  if (compact.length > 250000) {
    meta.textContent = `${fmtBases(compact.length)} — too long for inline scan; use FASTA file mode`;
    meta.className = "field-meta bad";
  } else {
    meta.className = "field-meta ok";
    meta.textContent = fmtBases(compact.length) +
      (compact.length > 50000 ? " — large sequence, scan may take a while" : "");
  }
  schedulePreview();
}

function ensurePreviewHelix() {
  if (App.helixPreview) return App.helixPreview;
  const canvas = $("#helix-preview");
  if (!canvas || !window.GWHelix) return null;
  App.helixPreview = window.gwMountHelix(canvas, {
    onSelect: (bp) => {
      const cap = $("#helix-preview-caption");
      if (!cap) return;
      cap.textContent = bp
        ? `Base pair #${bp.index + 1}${bp.plusPos != null ? ` · coordinate ${bp.plusPos + 1}` : ""} — ${bp.top} / ${bp.bottom}`
        : "Live preview — schematic double-helix model built from your pasted sequence. Drag to rotate, scroll to zoom.";
    },
  });
  return App.helixPreview;
}

function updatePreviewVisibility() {
  const wrap = $("#an-preview");
  if (!wrap) return;
  const show = App.analyzePath === "custom" && analyzeMode === "paste" &&
    seqIssues($("#seq-input").value).compact.length > 0;
  wrap.hidden = !show;
}

function schedulePreview() {
  updatePreviewVisibility();
  clearTimeout(App.previewTimer);
  App.previewTimer = setTimeout(renderPreview, 350);
}

function renderPreview() {
  const v = ensurePreviewHelix();
  if (!v) return;
  const { compact, bad } = seqIssues($("#seq-input").value);
  if (App.analyzePath !== "custom" || analyzeMode !== "paste" || !compact || bad.length || compact.length > 250000) {
    v.scene = null; v._dirty = true;
    return;
  }
  v.setDNA(compact, {
    title: "Your sequence",
    subtitle: `${compact.length.toLocaleString()} bp — first ${Math.min(compact.length, 120)} bp shown · schematic model`,
  });
}

function updateGuideMeta() {
  const { compact, bad } = seqIssues($("#guide-input").value);
  const meta = $("#guide-meta");
  const err = $("#guide-error");
  if (!compact) {
    meta.textContent = "10–30 bases · IUPAC alphabet · U is read as T";
    meta.className = "field-meta";
    err.hidden = true;
    return;
  }
  if (bad.length) {
    meta.textContent = `${compact.length} bases`;
    meta.className = "field-meta bad";
    err.textContent = `Invalid character(s): ${bad.join(", ")}`;
    err.hidden = false;
    return;
  }
  err.hidden = true;
  const len = compact.length;
  if (len < 10 || len > 30) {
    meta.textContent = `${len} bases — guide must be 10–30 bases`;
    meta.className = "field-meta bad";
  } else {
    meta.textContent = `${len} bases — valid guide`;
    meta.className = "field-meta ok";
  }
}

async function loadReferenceIntoPaste() {
  const note = $("#reference-note");
  try {
    const { items } = await api("/api/references");
    const r = (items || []).find((x) => x.id === "hbb") || (items || [])[0];
    if (!r) throw new Error("no references");
    const payload = await api(`/api/references/${encodeURIComponent(r.id)}`);
    const rec = (payload.records || [])[0];
    const guide = (payload.guides || [])[0];
    if (!rec || !guide) throw new Error("reference incomplete");
    $("#seq-input").value = rec.sequence;
    if (!$("#guide-input").value.trim()) $("#guide-input").value = guide.guide;
    note.textContent = `Loaded ${r.name} (${rec.length.toLocaleString()} bp) with guide ${guide.guide}.`;
    updateSeqMeta(); updateGuideMeta();
  } catch (e) {
    note.textContent = "";
    toast("Could not load reference: " + e.message, true);
  }
}

async function uploadFasta(file) {
  const err = $("#fasta-error");
  const meta = $("#fasta-meta");
  err.hidden = true;
  if (!file) return;
  meta.textContent = "Uploading…";
  const fd = new FormData();
  fd.append("file", file);
  try {
    const g = await api("/api/genome/upload", { method: "POST", body: fd });
    if (g.loaded) {
      const s = g.stats || {};
      meta.textContent = `${g.filename} — ${s.record_count ?? "?"} records, ` +
        `${(s.total_bases ?? 0).toLocaleString()} bases`;
      $("#dz-title").textContent = g.filename;
    }
  } catch (e) {
    meta.textContent = "";
    err.textContent = e.message;
    err.hidden = false;
    $("#dz-title").textContent = "Drop a FASTA file here, or click to browse";
  }
}

async function ensureBackendOptions() {
  if (App.systemInfo) return;
  try {
    App.systemInfo = await api("/api/system");
  } catch { App.systemInfo = {}; }
  const sel = $("#backend-select");
  if (!sel) return;
  const opts = [["auto", "Automatic — best available"], ["cpu", "CPU — recommended"]];
  if (App.systemInfo.dask && App.systemInfo.dask.available)
    opts.push(["dask", "Parallel CPU (Dask)"]);
  if (App.systemInfo.gpu && App.systemInfo.gpu.available)
    opts.push(["gpu", "GPU"]);
  sel.innerHTML = opts.map(([v, l]) => `<option value="${v}">${esc(l)}</option>`).join("");
}

function collectOptions() {
  const guide = cleanSeq($("#guide-input").value);
  const { compact: gRaw } = seqIssues($("#guide-input").value);
  if (!gRaw) throw new Error("Enter a guide sequence (10–30 bases).");
  if (gRaw.length < 10 || gRaw.length > 30)
    throw new Error(`Guide length ${gRaw.length} is outside the allowed 10–30 bases.`);
  if (!IUPAC_RE.test(gRaw)) throw new Error("Guide contains invalid characters.");

  const pamSel = $("#pam-select");
  const pam = pamSel && pamSel.value === "custom"
    ? ($("#pam-input").value.trim().toUpperCase().replace(/\s+/g, "") || "NGG")
    : (pamSel ? pamSel.value : "NGG");
  if (!pam || !IUPAC_RE.test(pam)) throw new Error("PAM pattern is invalid.");

  const strands = [];
  if ($("#strand-plus").checked) strands.push("+");
  if ($("#strand-minus").checked) strands.push("-");
  if (!strands.length) throw new Error("Select at least one strand.");

  return {
    guide,
    pam_patterns: [pam],
    strands,
    max_mismatches: parseInt($("#mm-select").value, 10),
    require_pam: true,
    backend: $("#backend-select") ? $("#backend-select").value : "auto",
  };
}

function collectExampleOptions() {
  const r = App.refDetail;
  const g = App.exSelectedGuide;
  if (!r || !(r.records || [])[0]) throw new Error("Select a reference sequence first.");
  if (!g) throw new Error("Select a guide for this reference.");
  const pamSel = $("#pam-select");
  const pam = pamSel && pamSel.value === "custom"
    ? ($("#pam-input").value.trim().toUpperCase().replace(/\s+/g, "") || "NGG")
    : (pamSel ? pamSel.value : "NGG");
  const strands = [];
  if ($("#strand-plus").checked) strands.push("+");
  if ($("#strand-minus").checked) strands.push("-");
  if (!strands.length) throw new Error("Select at least one strand.");
  return {
    sequence: r.records[0].sequence,
    name: `${r.name} (${r.accession})`,
    reference_id: r.id,
    guide_kind: g.kind,
    guide: g.guide,
    pam_patterns: [pam],
    strands,
    max_mismatches: parseInt($("#mm-select").value, 10),
    require_pam: true,
    backend: $("#backend-select") ? $("#backend-select").value : "auto",
  };
}

function showProgress(on) {
  $("#an-progress").hidden = !on;
  $("#btn-analyze").disabled = on;
  if (!on) {
    $("#an-progress-fill").style.width = "0%";
    $("#an-progress-text").textContent = "Starting…";
  }
}

async function startAnalysis() {
  const errEl = $("#analyze-error");
  errEl.hidden = true;
  let opts;
  try {
    opts = App.analyzePath === "example" ? collectExampleOptions() : collectOptions();
  } catch (e) {
    errEl.textContent = e.message;
    errEl.hidden = false;
    return;
  }

  let path, body;
  if (App.analyzePath === "example") {
    path = "/api/analyze/sequence";
    body = opts;
  } else if (analyzeMode === "fasta") {
    path = "/api/analyze";
    body = opts;
  } else {
    const { compact, bad } = seqIssues($("#seq-input").value);
    if (!compact) {
      errEl.textContent = "Paste a DNA sequence first.";
      errEl.hidden = false;
      return;
    }
    if (bad.length) {
      errEl.textContent = `Sequence contains invalid character(s): ${bad.join(", ")}`;
      errEl.hidden = false;
      return;
    }
    if (compact.length > 250000) {
      errEl.textContent = "Sequence too long for inline scan — use FASTA file mode.";
      errEl.hidden = false;
      return;
    }
    path = "/api/analyze/sequence";
    body = { ...opts, sequence: compact };
  }

  showProgress(true);
  try {
    await api(path, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(body),
    });
    pollAnalysis();
  } catch (e) {
    showProgress(false);
    errEl.textContent = e.message;
    errEl.hidden = false;
  }
}

function pollAnalysis() {
  clearTimeout(pollTimer);
  const tick = async () => {
    try {
      const job = await api("/api/analysis");
      const pct = job.progress_total
        ? Math.round(100 * job.progress_done / job.progress_total) : 0;
      $("#an-progress-fill").style.width = Math.max(4, pct) + "%";
      $("#an-progress-text").textContent =
        job.status === "running"
          ? (job.message || "Scanning…")
          : job.message || job.status;
      if (job.status === "running") {
        pollTimer = setTimeout(tick, 500);
        return;
      }
      showProgress(false);
      if (job.status === "done") {
        App.analysisId = null;
        App.liveSummary = job.summary;
        go("results");
      } else {
        const errEl = $("#analyze-error");
        errEl.textContent = job.error || "Analysis " + job.status;
        errEl.hidden = false;
        toast("Analysis failed: " + (job.error || job.status), true);
      }
    } catch (e) {
      showProgress(false);
      toast("Lost contact with the analysis job: " + e.message, true);
    }
  };
  tick();
}

async function cancelAnalysis() {
  try { await api("/api/analysis/cancel", { method: "POST" }); }
  catch { /* already finished */ }
}

/* ---------------- results ---------------- */

function resultsEndpoints() {
  if (App.analysisId) {
    return {
      summaryUrl: `/api/analyses/${encodeURIComponent(App.analysisId)}`,
      resultsUrl: `/api/analyses/${encodeURIComponent(App.analysisId)}/results?limit=5000`,
      alignmentUrl: (rank) => `/api/analyses/${encodeURIComponent(App.analysisId)}/alignment?rank=${rank}`,
      reportUrl: (fmt) => `/api/reports/${fmt}?analysis_id=${encodeURIComponent(App.analysisId)}`,
    };
  }
  return {
    summaryUrl: "/api/analysis",
    resultsUrl: "/api/results?limit=5000",
    alignmentUrl: (rank) => `/api/candidates/${rank}/alignment`,
    reportUrl: (fmt) => `/api/reports/${fmt}`,
  };
}

async function openSavedResults(id) {
  App.analysisId = id;
  App.selectedRank = null;
  App.results = null;
  go("results");
}

async function loadResults() {
  const ep = resultsEndpoints();
  try {
    const [sumRes, resRes] = await Promise.all([
      api(ep.summaryUrl),
      api(ep.resultsUrl),
    ]);
    const summary = App.analysisId ? sumRes.summary : sumRes.summary;
    App.liveSummary = summary;
    App.results = resRes;
    App.allItems = resRes.items || [];
    App.filters = { strand: "all", mm: "all", pam: "all" };
    syncFilterControls();
    drawResults();
  } catch (e) {
    resultsLoadedFor = null;
    $("#res-body").hidden = true;
    $("#res-zero").hidden = true;
    $("#res-empty").hidden = false;
    if (!App.analysisId) {
      try {
        const job = await api("/api/analysis");
        if (job.status === "running") {
          $("#res-empty-title").textContent = "Analysis in progress";
          $("#res-empty-text").textContent =
            (job.message || "Scanning…") + " — results will appear automatically.";
          $("#btn-empty-analyze").style.display = "none";
          setTimeout(() => { if (App.view === "results") renderResults(); }, 1200);
          return;
        }
      } catch { /* fall through */ }
    }
    $("#res-empty-title").textContent = "Could not load results";
    $("#res-empty-text").textContent = e.message;
    $("#btn-empty-analyze").style.display = "";
  }
}

let resultsLoadedFor = null;

function renderResults() {
  if (App.view !== "results") return;
  const key = App.analysisId || "live";
  if (resultsLoadedFor !== key) {
    resultsLoadedFor = key;
    loadResults();
    return;
  }
  drawResults();
}

function drawResults() {
  const sum = App.liveSummary;
  const res = App.results;
  const empty = $("#res-empty"), body = $("#res-body"), zero = $("#res-zero");
  $("#btn-empty-analyze").style.display = "";
  if (!sum || !res) { empty.hidden = false; body.hidden = true; zero.hidden = true; return; }

  const items = App.allItems;
  const total = res.total || items.length;

  if (total === 0) {
    // Zero-candidate result: real outcome, explained honestly.
    empty.hidden = true; body.hidden = true; zero.hidden = false;
    $("#res-subtitle").textContent =
      `Guide ${sum.guide} · ${sum.fasta_name || "target"} · scan complete — 0 candidates`;
    const scan = sum.scan_stats || {};
    $("#res-zero-text").textContent =
      `The scan examined ${(scan.bases_processed ?? 0).toLocaleString()} bases ` +
      `with guide ${sum.guide} (PAM ${(sum.pam_patterns || []).join(", ")}, ` +
      `up to ${sum.max_mismatches} mismatch${sum.max_mismatches === 1 ? "" : "es"}, ` +
      `strands ${(sum.strands || []).join(" ")}) and found no compatible protospacer sites. ` +
      `This is a real negative result — try the suggestions below.`;
    return;
  }

  empty.hidden = true; zero.hidden = true; body.hidden = false;

  const targetName = sum.reference && sum.reference.name
    ? `${sum.reference.name} (${sum.reference.accession || ""})`
    : (sum.fasta_name === "pasted_sequence" ? "pasted sequence" : sum.fasta_name);
  $("#res-subtitle").textContent =
    `Guide ${sum.guide} · ${targetName}` +
    ` · PAM ${(sum.pam_patterns || []).join(", ")} · strands ${(sum.strands || []).join(" ")}` +
    ` · up to ${sum.max_mismatches} mismatch${sum.max_mismatches === 1 ? "" : "es"}` +
    (sum.extra && sum.extra.guide_kind === "generated"
      ? " · generated guide candidate" : "");

  // ---- stat strip (all values measured by the backend) ----
  const scan = sum.scan_stats || {};
  const mmCount = {};
  let pamOk = 0, pamTotal = 0, shown = items.length;
  for (const it of items) {
    const m = Math.min(it.mismatches | 0, 6);
    mmCount[m] = (mmCount[m] || 0) + 1;
    if (it.pam != null) { pamTotal++; if (it.pam_compatible) pamOk++; }
  }
  const truncated = total > shown;
  const stat = (label, value, sub = "") =>
    `<div class="stat"><div class="stat-label">${esc(label)}</div>` +
    `<div class="stat-value">${value}</div>` +
    (sub ? `<div class="stat-sub">${esc(sub)}</div>` : "") + `</div>`;
  const dur = sum.total_seconds != null ? sum.total_seconds : sum.elapsed_seconds;
  $("#res-stats").innerHTML = [
    stat("Bases scanned", fmtInt(scan.bases_processed)),
    stat("Candidates found", fmtInt(total),
         truncated ? `top ${fmtInt(shown)} shown` : "all ranked matches"),
    stat("Exact matches", fmtInt(mmCount[0] || 0), "0 mismatches"),
    stat("With mismatches", fmtInt(total - (mmCount[0] || 0)), "≥ 1 mismatch"),
    stat("PAM compatible", pamTotal ? `${fmtInt(pamOk)} / ${fmtInt(pamTotal)}` : "—",
         "of shown candidates"),
    stat("Scan duration", fmtTime(dur), sum.processing_method || ""),
  ].join("");

  drawResultCharts(items);
  drawGenomeMap(sum, items);
  const filtered = applyFilters(items);
  drawCandidateList(filtered, total);
  if (!filtered.length && items.length) {
    $("#flt-count").textContent = `Showing 0 of ${items.length.toLocaleString()}`;
    $("#detail-empty").hidden = false;
    $("#detail-body").hidden = true;
    App.selectedRank = null;
    return;
  }
  const firstVisible = filtered.length ? filtered[0].rank : null;
  if (App.selectedRank == null && firstVisible != null) {
    selectCandidate(firstVisible);
  } else if (App.selectedRank != null) {
    drawDetailSelection();
  } else {
    $("#detail-empty").hidden = false;
    $("#detail-body").hidden = true;
  }
}

function drawResultCharts(items) {
  // mismatch distribution (real counts from returned candidates)
  const mm = {};
  const strand = { "+": 0, "-": 0 };
  const pam = { ok: 0, no: 0 };
  const bins = new Array(20).fill(0);
  let maxEnd = 1;
  for (const it of items) {
    const m = Math.min(it.mismatches | 0, 6);
    mm[m] = (mm[m] || 0) + 1;
    if (strand[it.strand] != null) strand[it.strand]++;
    if (it.pam_compatible) pam.ok++; else pam.no++;
    maxEnd = Math.max(maxEnd, it.end || 0);
    const pct = Math.min(99, Math.floor(((it.start || 0) / maxEnd) * 20));
    bins[pct]++;
  }
  const mmKeys = Object.keys(mm).sort((a, b) => +a - +b);
  drawBarChart($("#rc-mm"),
    mmKeys.map((k) => k === "6" ? "6+" : `${k} mm`),
    mmKeys.map((k) => mm[k]),
    ["#16a34a", "#65a30d", "#d97706", "#ea580c", "#dc2626", "#b91c1c", "#7f1d1d"]);
  drawDonut($("#rc-strand"), [
    { label: "+ forward", value: strand["+"], color: "#0f766e" },
    { label: "− reverse", value: strand["-"], color: "#7c3aed" },
  ]);
  drawBarChart($("#rc-pam"), ["PAM compatible", "PAM incompatible"],
    [pam.ok, pam.no], ["#0891b2", "#dc2626"]);
  drawBarChart($("#rc-pos"),
    bins.map((_, i) => `${i * 5}–${(i + 1) * 5}%`),
    bins, ["#0f766e"]);
}

/* ---------------- results filters ---------------- */

function applyFilters(items) {
  const f = App.filters;
  return (items || []).filter((it) => {
    if (f.strand !== "all" && it.strand !== f.strand) return false;
    if (f.mm !== "all" && (it.mismatches | 0) > parseInt(f.mm, 10)) return false;
    if (f.pam === "ok" && !it.pam_compatible) return false;
    if (f.pam === "no" && it.pam_compatible) return false;
    return true;
  });
}

function syncFilterControls() {
  $("#flt-strand").value = App.filters.strand;
  $("#flt-mm").value = App.filters.mm;
  $("#flt-pam").value = App.filters.pam;
}

function refreshFiltered() {
  const items = App.allItems || [];
  const filtered = applyFilters(items);
  drawCandidateList(filtered, App.results ? App.results.total : items.length);
  const cnt = $("#flt-count");
  if (cnt) {
    cnt.textContent = filtered.length === items.length
      ? `${items.length.toLocaleString()} candidate${items.length === 1 ? "" : "s"}`
      : `Showing ${filtered.length.toLocaleString()} of ${items.length.toLocaleString()}`;
  }
  if (!filtered.length) {
    $("#detail-empty").hidden = false;
    $("#detail-body").hidden = true;
    App.selectedRank = null;
  }
}

/* ---------------- genome overview map ---------------- */

const MM_HEIGHT = { 0: 14, 1: 10, 2: 8 };
const MAX_MAP_TICKS = 1200;

function drawGenomeMap(sum, items) {
  const wrap = $("#genome-map");
  const legend = $("#genome-legend");
  if (!wrap) return;
  if (!items || !items.length) {
    wrap.innerHTML = `<div class="empty">No candidate sites to map.</div>`;
    if (legend) legend.innerHTML = "";
    return;
  }

  const lenById = {};
  const perRecord = ((sum.sequence_stats || {}).per_record) || [];
  for (const r of perRecord) {
    if (r && r.id != null) lenById[String(r.id)] = r.length;
  }

  const groups = new Map();
  const rankByKey = new Map();
  for (const it of items) {
    const key = `${it.chromosome}|${it.start}|${it.end}|${it.strand}`;
    rankByKey.set(key, it.rank);
    if (!groups.has(it.chromosome)) groups.set(it.chromosome, []);
    groups.get(it.chromosome).push(it);
  }

  const order = perRecord.map((r) => String(r.id)).filter((id) => groups.has(id));
  for (const id of groups.keys()) if (!order.includes(id)) order.push(id);
  const shown = order.slice(0, 15);
  const hiddenCount = order.length - shown.length;

  let html = "";
  for (const id of shown) {
    const cands = groups.get(id);
    const len = lenById[id] || Math.max(...cands.map((c) => c.end)) || 1;
    const exactLen = !!lenById[id];
    html += `<div class="gm-row">
      <div class="gm-label" title="${esc(id)}">
        <span class="gm-id">${esc(id)}</span>
        <span class="gm-len">${exactLen ? len.toLocaleString() + " bp" : "≥ " + len.toLocaleString() + " bp"}</span>
      </div>
      <div class="gm-track" data-chrom="${esc(id)}" data-len="${len}">`;
    const ticks = cands.length > MAX_MAP_TICKS ? cands.slice(0, MAX_MAP_TICKS) : cands;
    for (const it of ticks) {
      const mid = (it.start + it.end) / 2;
      const pct = Math.max(0, Math.min(100, (mid / len) * 100));
      const h = MM_HEIGHT[Math.min(it.mismatches | 0, 2)] || 6;
      const cls = `gm-tick ${it.strand === "-" ? "minus" : "plus"}` +
        (it.mismatches === 0 ? " exact" : "");
      html += `<div class="${cls}" data-key="${esc(it.chromosome)}|${it.start}|${it.end}|${it.strand}"
        style="left:${pct.toFixed(3)}%;height:${h}px"
        title="#${it.rank} · ${it.chromosome}:${it.start}–${it.end} · ${it.strand === "-" ? "reverse" : "forward"} · ${it.mismatches} mm${it.pam_compatible ? "" : " · PAM incompatible"}"></div>`;
    }
    if (cands.length > MAX_MAP_TICKS) {
      html += `<div class="gm-note">+${(cands.length - MAX_MAP_TICKS).toLocaleString()} more sites not drawn</div>`;
    }
    html += `</div></div>`;
  }
  if (hiddenCount > 0) {
    html += `<div class="gm-more">…and ${hiddenCount.toLocaleString()} more record${hiddenCount === 1 ? "" : "s"} with candidates</div>`;
  }
  wrap.innerHTML = html;

  wrap.querySelectorAll(".gm-tick").forEach((el) => {
    el.onclick = () => {
      const rank = rankByKey.get(el.dataset.key);
      if (rank != null) selectCandidate(rank);
    };
  });

  if (legend) {
    legend.innerHTML = `
      <span class="lg"><i class="sw plus"></i>+ forward</span>
      <span class="lg"><i class="sw minus"></i>− reverse</span>
      <span class="lg"><i class="sw exact"></i>exact (0 mm)</span>
      <span class="lg-hint">${items.length.toLocaleString()} sites · click a tick to inspect</span>`;
  }
}

function mmBadge(m) {
  const cls = m === 0 ? "badge-mm0" : m === 1 ? "badge-mm1" : "badge-mm2";
  return `<span class="badge ${cls}">${m} mm</span>`;
}

function drawCandidateList(items, total) {
  const list = $("#cand-list");
  list.innerHTML = "";
  if (!items.length) {
    list.innerHTML = `<div class="empty" style="padding:30px">No candidate matches met the criteria.</div>`;
    return;
  }
  for (const it of items) {
    const div = document.createElement("div");
    div.className = "cand-item" + (it.rank === App.selectedRank ? " active" : "");
    div.dataset.rank = it.rank;
    div.innerHTML = `
      <div class="cand-rank">#${it.rank}</div>
      <div>
        <div class="cand-name">${esc(it.chromosome)}:${it.start.toLocaleString()}–${it.end.toLocaleString()}
          <span class="badge badge-strand">${it.strand === "-" ? "−" : "+"}</span>
          ${mmBadge(it.mismatches)}
          ${it.pam ? `<span class="badge ${it.pam_compatible ? "badge-pam-ok" : "badge-pam-no"}" title="PAM ${esc(it.pam)}">PAM ${esc(it.pam)}</span>` : ""}
        </div>
        <div class="cand-sub">${esc(it.match_type === "exact" ? "exact match" : "near match")} · guide ${esc(it.guide || "")}</div>
      </div>
      <div class="cand-score">
        <div class="score-num">${(it.score ?? 0).toFixed(0)}</div>
        <div class="score-lab">score</div>
      </div>`;
    div.onclick = () => selectCandidate(it.rank);
    list.appendChild(div);
  }
  if (total > items.length) {
    const more = document.createElement("div");
    more.className = "cand-more";
    more.textContent = `Showing top ${items.length.toLocaleString()} of ${total.toLocaleString()} candidates`;
    list.appendChild(more);
  }
}

async function selectCandidate(rank) {
  App.selectedRank = rank;
  $$(".cand-item").forEach((el) => {
    el.classList.toggle("active", parseInt(el.dataset.rank, 10) === rank);
  });
  const ep = resultsEndpoints();
  try {
    const aln = await api(ep.alignmentUrl(rank));
    drawDetail(aln);
  } catch (e) {
    toast("Could not load alignment: " + e.message, true);
  }
}

function drawDetailSelection() {
  if (App.selectedRank == null) return;
  selectCandidate(App.selectedRank);
}

function baseClass(kind, base) {
  const b = (base || "").toUpperCase();
  if (kind === "mismatch") return "mismatch";
  if (kind === "ambiguous") return "ambiguous";
  return "match " + ("acgt".includes(b) ? b : "n");
}

function alnRow(label, seq, kinds, extraCls = "") {
  const bases = [...seq].map((b, i) =>
    `<span class="aln-base ${baseClass(kinds[i], b)}">${esc(b)}</span>`).join("");
  return `<div class="aln-row ${extraCls}"><div class="aln-label">${esc(label)}</div><div class="aln-seq">${bases}</div></div>`;
}

function drawDetail(aln) {
  $("#detail-empty").hidden = true;
  $("#detail-body").hidden = false;

  $("#detail-head").innerHTML = `
    <div class="detail-title">Candidate #${aln.rank}
      <span class="badge badge-strand">${aln.strand === "-" ? "minus strand" : "plus strand"}</span>
      ${mmBadge(aln.mismatches)}
      ${aln.pam ? `<span class="badge ${aln.pam_compatible ? "badge-pam-ok" : "badge-pam-no"}">PAM ${esc(aln.pam)} ${aln.pam_compatible ? "compatible" : "incompatible"}</span>` : ""}
    </div>
    <div class="detail-loc">${esc(aln.chromosome)} · ${aln.start.toLocaleString()}–${aln.end.toLocaleString()} (0-based, half-open) · score ${aln.score.toFixed(1)}</div>`;

  ensureResultHelix();
  if (App.helixResult) {
    App.helixResult.setCRISPR({
      guide: aln.guide,
      protospacer: aln.matched_sequence,
      pam: aln.pam_sequence || "",
      mismatches: aln.mismatch_positions || [],
      strand: aln.strand,
    });
  }

  drawContextTrack(aln);

  const segs = aln.segments || [];
  const guideSeq = segs.map((s) => s.guide).join("") || aln.guide;
  const matchSeq = segs.map((s) => s.matched).join("") || aln.matched_sequence;
  const kinds = segs.map((s) => s.kind);
  let html = alnRow("Guide 5′→3′", guideSeq, kinds);
  html += alnRow("Target", matchSeq, kinds);
  if (aln.pam_sequence) {
    const pamKinds = [...aln.pam_sequence].map(() => "pam");
    html += alnRow("PAM", aln.pam_sequence, pamKinds, "pam-row");
  }
  html += `<div class="aln-legend">
    <span><span class="sw" style="background:var(--dna-a)"></span>match</span>
    <span><span class="sw" style="background:var(--danger)"></span>mismatch</span>
    <span><span class="sw" style="background:var(--warn)"></span>ambiguous (IUPAC)</span>
    <span><span class="sw" style="background:var(--pam)"></span>PAM</span>
    <span><span class="sw" style="background:var(--guide)"></span>guide RNA (3D view)</span>
  </div>`;
  $("#detail-alignment").innerHTML = html;

  const bd = aln.score_breakdown || {};
  $("#detail-meta").innerHTML = `
    <div><div class="k">Match type</div><div class="v">${esc(aln.match_type || "—")}</div></div>
    <div><div class="k">PAM sequence</div><div class="v mono">${esc(aln.pam_sequence || "—")}</div></div>
    <div><div class="k">Score model</div><div class="v">${bd.score != null ? esc(bd.score.toFixed ? bd.score.toFixed(1) : bd.score) : "—"} / 100</div></div>
    <div><div class="k">Mismatch positions</div><div class="v">${(aln.mismatch_positions || []).length ? esc(aln.mismatch_positions.join(", ")) : "none"}</div></div>
    <div class="detail-note">Coordinates are 0-based on the plus strand of the target record. The 3D view is a conceptual guide–target model, not a measured structure.</div>`;
}

function ensureResultHelix() {
  if (App.helixResult) return;
  const canvas = $("#helix-result");
  if (!canvas || !window.GWHelix) return;
  App.helixResult = window.gwMountHelix(canvas, {});
}

function drawContextTrack(aln) {
  const box = $("#detail-context");
  if (!box) return;
  const seq = aln.plus_context || "";
  if (!seq) { box.innerHTML = ""; return; }
  const winStart = aln.plus_offset || 0;
  const L = (aln.matched_sequence || aln.guide || "").length;
  const strand = aln.strand;
  const proto = [Math.min(aln.start, aln.end), Math.max(aln.start, aln.end)];
  const pamR = aln.pam_start != null && aln.pam_end != null
    ? [Math.min(aln.pam_start, aln.pam_end), Math.max(aln.pam_start, aln.pam_end)]
    : null;
  const mmPlus = new Set();
  for (const i of aln.mismatch_positions || []) {
    mmPlus.add(strand === "+" ? aln.start + i : aln.start + (L - 1 - i));
  }
  const n = seq.length;
  let html = `<div class="ctx-head">
      <span>Plus-strand genomic context</span>
      <span class="ctx-pos">${esc(aln.chromosome)} · ${winStart.toLocaleString()}–${(winStart + n - 1).toLocaleString()}</span>
    </div>
    <div class="ctx-seq">`;
  for (let i = 0; i < n; i++) {
    const pos = winStart + i;
    const b = seq[i].toUpperCase();
    let cls = "ctx-base " + ("acgt".includes(b) ? b : "n");
    if (pamR && pos >= pamR[0] && pos < pamR[1]) cls += " pam";
    if (pos >= proto[0] && pos < proto[1]) cls += " proto";
    if (mmPlus.has(pos)) cls += " mm";
    html += `<span class="${cls}">${esc(b)}</span>`;
  }
  html += `</div><div class="ctx-brackets">`;
  const spans = [[proto[0], proto[1], "protospacer", "proto"]];
  if (pamR) spans.push([pamR[0], pamR[1], "PAM", "pam"]);
  for (const [a, b, label, cls] of spans) {
    const l = Math.max(0, ((a - winStart) / n) * 100);
    const r = Math.min(100, ((b - winStart) / n) * 100);
    if (r <= l) continue;
    html += `<span class="ctx-br ${cls}" style="left:${l.toFixed(2)}%;width:${(r - l).toFixed(2)}%">${label}</span>`;
  }
  html += `</div>`;
  box.innerHTML = html;
}

/* ---------------- history ---------------- */

async function loadHistory() {
  const list = $("#history-list");
  const empty = $("#history-empty");
  try {
    const { items } = await api("/api/analyses");
    list.innerHTML = "";
    empty.hidden = (items || []).length > 0;
    for (const a of items || []) {
      const div = document.createElement("div");
      div.className = "hist-item";
      div.innerHTML = `
        <div class="hist-main">
          <div class="hist-guide">${esc(a.guide || "—")}</div>
          <div class="hist-target">${esc(targetLabel(a))} · up to ${a.max_mismatches ?? "?"} mismatches</div>
          <div class="hist-stats">
            <div class="hist-stat"><div class="n">${a.candidate_count ?? "—"}</div><div class="l">candidates</div></div>
            <div class="hist-stat"><div class="n">${fmtTime(a.elapsed_seconds)}</div><div class="l">scan time</div></div>
          </div>
        </div>
        <div class="hist-side">
          <div class="hist-date">${esc(fmtDate(a.finished))}</div>
          <button class="hist-del" title="Delete analysis" aria-label="Delete">×</button>
        </div>`;
      div.addEventListener("click", (e) => {
        if (e.target.closest(".hist-del")) return;
        openSavedResults(a.id);
      });
      div.querySelector(".hist-del").onclick = async (e) => {
        e.stopPropagation();
        try {
          await api(`/api/analyses/${encodeURIComponent(a.id)}`, { method: "DELETE" });
          toast("Analysis deleted");
          loadHistory();
        } catch (err) { toast(err.message, true); }
      };
      list.appendChild(div);
    }
  } catch (e) {
    empty.hidden = false;
    empty.querySelector("p").textContent = e.message;
  }
}

/* ---------------- wiring ---------------- */

function init() {
  $$(".nav-item").forEach((b) => (b.onclick = () => go(b.dataset.view)));
  $("#brand-home").onclick = () => go("home");
  $("#topbar-new").onclick = () => go("analyze");
  $("#dash-new").onclick = () => go("analyze");
  $("#dash-empty-analyze").onclick = () => { setAnalyzePath("custom"); go("analyze"); };
  $("#dash-empty-library").onclick = () => go("library");
  $("#dash-all-history").onclick = () => go("history");
  $("#dash-try-example").onclick = async () => {
    setAnalyzePath("example");
    go("analyze");
    await ensureExamplePicker();
  };
  $("#btn-empty-analyze").onclick = () => go("analyze");
  $("#btn-history-empty-analyze").onclick = () => go("analyze");
  $("#btn-new-analysis").onclick = () => { App.analysisId = null; go("analyze"); };
  $("#btn-history-new").onclick = () => go("analyze");
  $("#btn-zero-adjust").onclick = () => { App.analysisId = null; go("analyze"); };

  $$("#an-path .seg-btn").forEach((b) => (b.onclick = () => setAnalyzePath(b.dataset.path)));
  $$("#target-mode .seg-btn").forEach((b) => (b.onclick = () => setAnalyzeMode(b.dataset.mode)));
  $("#seq-input").addEventListener("input", updateSeqMeta);
  $("#guide-input").addEventListener("input", updateGuideMeta);
  const pamSel = $("#pam-select");
  if (pamSel) pamSel.addEventListener("change", () => {
    $("#pam-input").hidden = pamSel.value !== "custom";
    if (pamSel.value === "custom") $("#pam-input").focus();
  });
  for (const id of ["flt-strand", "flt-mm", "flt-pam"]) {
    const el = $("#" + id);
    if (el) el.addEventListener("change", () => {
      const key = { "flt-strand": "strand", "flt-mm": "mm", "flt-pam": "pam" }[id];
      App.filters[key] = el.value;
      refreshFiltered();
    });
  }
  $("#btn-reference").onclick = loadReferenceIntoPaste;
  $("#btn-analyze").onclick = startAnalysis;
  $("#btn-cancel").onclick = cancelAnalysis;
  $("#refd-close").onclick = () => { $("#ref-detail").hidden = true; };
  $("#refd-analyze").onclick = () => {
    if (!App.refSelectedGuide) { toast("Select a guide first.", true); return; }
    // Carry the library selection into the Analyze example path.
    $("#ex-ref").value = App.refDetail.id;
    setAnalyzePath("example");
    loadExampleRef(App.refDetail.id).then(() => {
      // re-select the same guide index in the analyze picker
      const guides = App.refDetail.guides || [];
      const idx = guides.findIndex((g) => g.guide === App.refSelectedGuide.guide && g.kind === App.refSelectedGuide.kind);
      if (idx >= 0) {
        const inp = $(`#ex-guides input[value="${idx}"]`);
        if (inp) { inp.checked = true; App.exSelectedGuide = guides[idx]; }
      }
      go("analyze");
      startAnalysis();
    });
  };

  const fastaInput = $("#fasta-input");
  $("#dropzone").addEventListener("click", () => fastaInput.click());
  $("#dropzone").addEventListener("dragover", (e) => { e.preventDefault(); $("#dropzone").classList.add("drag"); });
  $("#dropzone").addEventListener("dragleave", () => $("#dropzone").classList.remove("drag"));
  $("#dropzone").addEventListener("drop", (e) => {
    e.preventDefault();
    $("#dropzone").classList.remove("drag");
    if (e.dataTransfer.files.length) uploadFasta(e.dataTransfer.files[0]);
  });
  fastaInput.addEventListener("change", () => { if (fastaInput.files.length) uploadFasta(fastaInput.files[0]); });
  const exGenome = $("#btn-example-genome");
  if (exGenome) exGenome.onclick = async () => {
    $("#fasta-meta").textContent = "Loading example genome…";
    try {
      const g = await api("/api/genome/example", { method: "POST" });
      const s = g.stats || {};
      $("#fasta-meta").textContent = `${g.filename} — ${s.record_count ?? "?"} records, ${(s.total_bases ?? 0).toLocaleString()} bases`;
      $("#dz-title").textContent = g.filename;
      $("#fasta-error").hidden = true;
    } catch (e) {
      $("#fasta-meta").textContent = "";
      $("#fasta-error").textContent = e.message;
      $("#fasta-error").hidden = false;
    }
  };

  $("#btn-download").onclick = (e) => {
    e.stopPropagation();
    $("#download-menu").hidden = !$("#download-menu").hidden;
  };
  document.addEventListener("click", () => { $("#download-menu").hidden = true; });
  $$("#download-menu a").forEach((a) => {
    a.onclick = (e) => {
      e.preventDefault();
      const ep = resultsEndpoints();
      window.open(ep.reportUrl(a.dataset.report), "_blank");
      $("#download-menu").hidden = true;
    };
  });

  updateSeqMeta();
  updateGuideMeta();
  go("home");
}

document.addEventListener("DOMContentLoaded", init);

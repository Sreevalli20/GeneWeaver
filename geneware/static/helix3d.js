/* GeneWeaver interactive 3D viewer.
 *
 * A dependency-free software 3D renderer: every atom/bond is projected
 * with a real rotation + perspective camera each frame. Geometry is
 * generated procedurally from sequence data — a schematic molecular
 * model, NOT a measured structure or simulation.
 *
 * Public API (window.*):
 *   window.GWHelix                         -> renderer class
 *   window.gwMountHelix(canvas, opts)      -> viewer instance
 *   viewer.setDNA(seq, opts)               -> double-helix scene
 *   viewer.setCRISPR(model)                -> guide/target/PAM scene
 *   viewer.setLabels(bool) via .showLabels, viewer.reset()
 */
"use strict";

const GW_BASE_COLORS = {
  A: "#15803d", C: "#2563eb", G: "#d97706", T: "#dc2626",
  U: "#dc2626", R: "#7c8a3c", Y: "#0e7490", S: "#be185d",
  W: "#0f766e", K: "#4338ca", M: "#a16207", B: "#57534e",
  D: "#0369a1", H: "#86198f", V: "#4d7c0f", N: "#9aa0ad",
};
const GW_COMPLEMENT = {
  A: "T", C: "G", G: "C", T: "A", U: "A",
  R: "Y", Y: "R", S: "S", W: "W", K: "M", M: "K",
  B: "V", V: "B", D: "H", H: "D", N: "N",
};
const GW_PAM_COLOR = "#0e749e";
const GW_GUIDE_COLOR = "#7c3aed";
const GW_MISMATCH_COLOR = "#dc2626";
const GW_BACKBONE = "#64748b";

function gwBaseColor(b) {
  return GW_BASE_COLORS[(b || "N").toUpperCase()] || GW_BASE_COLORS.N;
}
function gwComp(b) {
  return GW_COMPLEMENT[(b || "N").toUpperCase()] || "N";
}

class GWHelix {
  constructor(canvas, opts = {}) {
    this.canvas = canvas;
    this.ctx = canvas.getContext("2d");
    this.opts = opts;
    this.yaw = opts.yaw ?? 0.6;
    this.pitch = opts.pitch ?? -0.25;
    this.dist = 0;             // auto-fit, recomputed per scene
    this.zoom = 1;
    this.autoRotate = false;
    this.showLabels = true;
    this.selected = -1;
    this.scene = null;         // {atoms, bonds, bps, labels, centerZ, radius}
    this._drag = null;
    this._bpScreen = [];       // per-frame screen positions for hit test
    this._raf = null;
    this._dirty = true;

    canvas.addEventListener("pointerdown", (e) => this._down(e));
    canvas.addEventListener("pointermove", (e) => this._move(e));
    window.addEventListener("pointerup", (e) => this._up(e));
    canvas.addEventListener("wheel", (e) => {
      e.preventDefault();
      this.zoom *= e.deltaY > 0 ? 0.92 : 1.08;
      this.zoom = Math.max(0.4, Math.min(4, this.zoom));
      this._dirty = true;
    }, { passive: false });
    canvas.addEventListener("click", (e) => this._click(e));

    if (typeof ResizeObserver !== "undefined") {
      this._ro = new ResizeObserver(() => { this._resize(); this._dirty = true; });
      this._ro.observe(canvas.parentElement || canvas);
    }
    this._resize();
    this._loop();
  }

  _resize() {
    const parent = this.canvas.parentElement || this.canvas;
    const w = parent.clientWidth || 800;
    const h = parent.clientHeight || 480;
    const dpr = window.devicePixelRatio || 1;
    this.canvas.width = w * dpr;
    this.canvas.height = h * dpr;
    this.canvas.style.width = w + "px";
    this.canvas.style.height = h + "px";
    this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    this.W = w; this.H = h;
    this._dirty = true;
  }

  /* ---------------- scene builders ---------------- */

  setDNA(seq, opts = {}) {
    seq = (seq || "").toUpperCase().replace(/[^ACGTRYSWKMBDHVN]/g, "N");
    if (!seq) { this.scene = null; this._dirty = true; return; }
    const MAX_BP = 120;
    let start = 0;
    if (seq.length > MAX_BP) {
      const c = opts.center ?? Math.floor(seq.length / 2);
      start = Math.max(0, Math.min(c - MAX_BP / 2, seq.length - MAX_BP));
    }
    const windowed = seq.slice(start, start + MAX_BP);
    const n = windowed.length;
    const dz = 0.55, R = 1.0, twist = (Math.PI * 2) / 10.5;
    const atoms = [], bonds = [], bps = [];
    const hl = opts.highlight || null;   // {start, end} in plus-strand coords

    const pt = (i, strand) => {
      const a = i * twist + (strand === "bottom" ? Math.PI : 0);
      return { x: R * Math.cos(a), y: R * Math.sin(a), z: i * dz };
    };

    for (let i = 0; i < n; i++) {
      const top = pt(i, "top"), bot = pt(i, "bottom");
      const tb = windowed[i], bb = gwComp(tb);
      atoms.push({ ...top, r: 0.40, color: gwBaseColor(tb), label: tb, kind: "base", strand: "top", index: i });
      atoms.push({ ...bot, r: 0.40, color: gwBaseColor(bb), label: bb, kind: "base", strand: "bottom", index: i });
      bonds.push({ a: top, b: bot, color: "#cbd5e1", width: 1.6, kind: "rung" });
      if (i > 0) {
        bonds.push({ a: pt(i - 1, "top"), b: top, color: GW_BACKBONE, width: 2.6, kind: "backbone" });
        bonds.push({ a: pt(i - 1, "bottom"), b: bot, color: GW_BACKBONE, width: 2.6, kind: "backbone" });
      }
      bps.push({
        index: i, plusPos: start + i, top: tb, bottom: bb,
        hl: !!(hl && start + i >= hl.start && start + i < hl.end),
      });
    }

    this.scene = {
      atoms, bonds, bps,
      centerZ: (n - 1) * dz / 2,
      radius: R,
      length: n * dz,
      title: opts.title || "DNA double helix",
      subtitle: opts.subtitle ||
        `${n} bp shown${seq.length > n ? ` (window of ${seq.length} bp)` : ""}`,
      highlight: opts.highlight || null,   // {start,end} in plus coords
      kind: "dna",
    };
    this.selected = -1;
    this._fitCamera();
    this._dirty = true;
    if (this.opts.onScene) this.opts.onScene(this.scene);
  }

  /* Conceptual CRISPR guide–target model.
   * model = {guide, protospacer, pam, mismatches[], strand, score?}
   * protospacer/pam are shown in guide (candidate-strand) orientation.
   */
  setCRISPR(model) {
    const guide = (model.guide || "").toUpperCase();
    const proto = (model.protospacer || "").toUpperCase();
    const pam = (model.pam || "").toUpperCase();
    const mm = new Set(model.mismatches || []);
    const Lp = proto.length, L = Lp + pam.length;
    if (!L) { this.scene = null; this._dirty = true; return; }
    const dz = 0.55, R = 1.0, Rg = 1.8, twist = (Math.PI * 2) / 10.5;
    const atoms = [], bonds = [], bps = [];

    const tp = (i, strand) => {
      const a = i * twist + (strand === "bottom" ? Math.PI : 0);
      return { x: R * Math.cos(a), y: R * Math.sin(a), z: i * dz };
    };
    const gp = (i) => {
      // guide sits opposite the top strand, antiparallel display:
      // column i pairs with protospacer position i; guide 5'->3' runs
      // right-to-left, so the atom at column i carries guide[Lp-1-i].
      const a = i * twist + Math.PI / 2;
      return { x: Rg * Math.cos(a), y: Rg * Math.sin(a), z: i * dz };
    };

    for (let i = 0; i < L; i++) {
      const isPam = i >= Lp;
      const tb = isPam ? pam[i - Lp] : proto[i];
      const bb = gwComp(tb);
      const top = tp(i, "top"), bot = tp(i, "bottom");
      atoms.push({ ...top, r: 0.36, color: isPam ? GW_PAM_COLOR : gwBaseColor(tb),
        label: tb, kind: "base", strand: "top", index: i, region: isPam ? "pam" : "proto" });
      atoms.push({ ...bot, r: 0.36, color: isPam ? GW_PAM_COLOR : gwBaseColor(bb),
        label: bb, kind: "base", strand: "bottom", index: i, region: isPam ? "pam" : "proto" });
      const rungColor = isPam ? GW_PAM_COLOR : (mm.has(i) ? GW_MISMATCH_COLOR : "#cbd5e1");
      bonds.push({ a: top, b: bot, color: rungColor, width: isPam || mm.has(i) ? 3.2 : 1.6,
        kind: isPam ? "pam-rung" : (mm.has(i) ? "mm-rung" : "rung") });
      if (i > 0) {
        bonds.push({ a: tp(i - 1, "top"), b: top, color: GW_BACKBONE, width: 2.6, kind: "backbone" });
        bonds.push({ a: tp(i - 1, "bottom"), b: bot, color: GW_BACKBONE, width: 2.6, kind: "backbone" });
      }
      // guide RNA atoms only over the protospacer
      if (i < Lp) {
        const gi = Lp - 1 - i;               // antiparallel index
        const gb = guide[gi] || "N";
        const gpos = gp(i);
        atoms.push({ ...gpos, r: 0.30, color: GW_GUIDE_COLOR, label: gb === "T" ? "U" : gb,
          kind: "guide", strand: "guide", index: i, mismatch: mm.has(i) });
        bonds.push({ a: gpos, b: tp(i, "top"), color: "rgba(124,58,237,.35)",
          width: 1.0, kind: "guide-pair", dashed: true });
        if (i > 0 && i - 1 < Lp) {
          bonds.push({ a: gp(i - 1), b: gpos, color: GW_GUIDE_COLOR,
            width: 2.2, kind: "guide-backbone" });
        }
      }
      bps.push({
        index: i, plusPos: i, top: tb, bottom: bb,
        isPam, mismatch: mm.has(i),
        guideBase: i < Lp ? (guide[Lp - 1 - i] || "N") : null,
      });
    }

    const labels = [
      { text: "guide RNA (5′→3′ right-to-left)", pos: gp(Lp - 1), color: GW_GUIDE_COLOR },
      { text: "target DNA", pos: tp(Math.floor(Lp / 2), "top"), color: "#334155" },
      { text: "PAM", pos: tp(L - 1, "top"), color: GW_PAM_COLOR },
      { text: "strand " + (model.strand === "-" ? "−" : "+"), pos: tp(0, "bottom"), color: "#64748b" },
    ];

    this.scene = {
      atoms, bonds, bps, labels,
      centerZ: (L - 1) * dz / 2,
      radius: Math.max(R, Rg),
      length: L * dz,
      title: "CRISPR guide–target model",
      subtitle: `guide ${guide} · ${Lp} nt protospacer + ${pam.length} nt PAM · ${mm.size} mismatch${mm.size === 1 ? "" : "es"}`,
      highlight: null,
      kind: "crispr",
      disclaimer: "Illustrative molecular model — not a measured structure or simulation.",
    };
    this.selected = -1;
    this._fitCamera();
    this._dirty = true;
    if (this.opts.onScene) this.opts.onScene(this.scene);
  }

  _fitCamera() {
    if (!this.scene) return;
    const s = this.scene;
    this.dist = Math.max(5, s.length * 0.55 + s.radius * 3.0);
  }

  /* ---------------- interaction ---------------- */

  _down(e) {
    this._drag = { x: e.clientX, y: e.clientY, yaw: this.yaw, pitch: this.pitch, moved: false };
    this.canvas.setPointerCapture && this.canvas.setPointerCapture(e.pointerId);
  }
  _move(e) {
    if (!this._drag) return;
    const dx = e.clientX - this._drag.x, dy = e.clientY - this._drag.y;
    if (Math.abs(dx) + Math.abs(dy) > 4) this._drag.moved = true;
    this.yaw = this._drag.yaw + dx * 0.008;
    this.pitch = Math.max(-1.45, Math.min(1.45, this._drag.pitch + dy * 0.008));
    this._dirty = true;
  }
  _up(e) {
    this._drag = null;
  }
  _click(e) {
    if (this._drag && this._drag.moved) return;
    if (!this.scene) return;
    const rect = this.canvas.getBoundingClientRect();
    const x = e.clientX - rect.left, y = e.clientY - rect.top;
    let best = -1, bestD = 22;
    this._bpScreen.forEach((p, i) => {
      if (!p) return;
      const d = Math.hypot(p.x - x, p.y - y);
      if (d < bestD) { bestD = d; best = i; }
    });
    this.selected = best;
    this._dirty = true;
    if (this.opts.onSelect) {
      this.opts.onSelect(best >= 0 ? this.scene.bps[best] : null, best);
    }
  }

  reset() {
    this.yaw = 0.6; this.pitch = -0.25; this.zoom = 1;
    this.selected = -1; this._dirty = true;
    if (this.opts.onSelect) this.opts.onSelect(null, -1);
  }

  /* ---------------- render ---------------- */

  _project(p) {
    // rotate about Y (yaw) then X (pitch)
    const cy = Math.cos(this.yaw), sy = Math.sin(this.yaw);
    const x1 = p.x * cy + p.z * sy;
    const z1 = -p.x * sy + p.z * cy;
    const y1 = p.y;
    const cp = Math.cos(this.pitch), sp = Math.sin(this.pitch);
    const y2 = y1 * cp - z1 * sp;
    const z2 = y1 * sp + z1 * cp;
    const d = this.dist * this.zoom;
    const f = Math.min(this.W, this.H) * 0.9;
    const denom = Math.max(0.5, d - (z2 - (this.scene ? this.scene.centerZ : 0)));
    return {
      x: this.W / 2 + (x1 * f) / denom,
      y: this.H / 2 - (y2 * f) / denom,
      z: z2,
      scale: f / denom,
    };
  }

  _loop = () => {
    if (this.autoRotate) { this.yaw += 0.004; this._dirty = true; }
    if (this._dirty || this.autoRotate) this._draw();
    this._raf = requestAnimationFrame(this._loop);
  };

  _draw() {
    this._dirty = false;
    const ctx = this.ctx;
    ctx.clearRect(0, 0, this.W, this.H);
    const s = this.scene;
    if (!s) {
      ctx.fillStyle = "#8a8f9c";
      ctx.font = "13px Inter, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText("No sequence loaded — choose a source above.", this.W / 2, this.H / 2);
      return;
    }

    // Project everything once.
    const items = [];
    for (const b of s.bonds) {
      const pa = this._project(b.a), pb = this._project(b.b);
      items.push({ kind: "bond", depth: (pa.z + pb.z) / 2, b, pa, pb });
    }
    const atomProj = s.atoms.map((a) => ({ a, p: this._project(a) }));
    for (const it of atomProj) items.push({ kind: "atom", depth: it.p.z, atom: it.a, p: it.p });
    items.sort((x, y) => x.depth - y.depth);   // far (small z) first

    this._bpScreen = new Array(s.bps.length).fill(null);

    for (const it of items) {
      if (it.kind === "bond") {
        const { b, pa, pb } = it;
        ctx.strokeStyle = b.color;
        ctx.lineWidth = Math.max(0.6, b.width * pa.scale * 0.04);
        ctx.globalAlpha = b.kind === "guide-pair" ? 0.8 : 0.95;
        ctx.beginPath();
        ctx.moveTo(pa.x, pa.y); ctx.lineTo(pb.x, pb.y);
        if (b.dashed) ctx.setLineDash([4, 4]); else ctx.setLineDash([]);
        ctx.stroke();
        ctx.setLineDash([]); ctx.globalAlpha = 1;
      } else {
        const { atom: a, p } = it;
        const r = Math.max(1.5, Math.min(16, a.r * p.scale));
        // simple sphere shading
        const g = ctx.createRadialGradient(p.x - r * 0.35, p.y - r * 0.4, r * 0.15, p.x, p.y, r);
        g.addColorStop(0, "#ffffff");
        g.addColorStop(0.25, a.color);
        g.addColorStop(1, shade(a.color, -0.45));
        ctx.fillStyle = g;
        ctx.beginPath(); ctx.arc(p.x, p.y, r, 0, Math.PI * 2); ctx.fill();
        ctx.strokeStyle = "rgba(15,23,42,.35)";
        ctx.lineWidth = 0.7;
        ctx.stroke();

        // region highlight (e.g. an ORF) — both strands of the pair
        const selBp = a.kind === "base" ? s.bps[a.index] : null;
        if (selBp && selBp.hl) {
          ctx.strokeStyle = "rgba(79,70,229,.85)"; ctx.lineWidth = 2;
          ctx.beginPath(); ctx.arc(p.x, p.y, r + 3, 0, Math.PI * 2); ctx.stroke();
        }
        // selection ring on BOTH strands of the chosen base pair
        if (this.selected >= 0 && a.kind === "base" && a.index === this.selected) {
          ctx.strokeStyle = "#4f46e5"; ctx.lineWidth = 2.6;
          ctx.beginPath(); ctx.arc(p.x, p.y, r + (selBp && selBp.hl ? 6.5 : 4), 0, Math.PI * 2); ctx.stroke();
        }
        // guide-RNA atom paired opposite a selected/ mismatched column
        if (a.kind === "guide" && a.index === this.selected) {
          ctx.strokeStyle = GW_GUIDE_COLOR; ctx.lineWidth = 2.4;
          ctx.beginPath(); ctx.arc(p.x, p.y, r + 4, 0, Math.PI * 2); ctx.stroke();
        }

        // base label on front-facing atoms
        if (this.showLabels && a.label && p.z > -1 && r > 5) {
          ctx.fillStyle = "#ffffff";
          ctx.font = `700 ${Math.max(8, r * 0.95)}px "JetBrains Mono", monospace`;
          ctx.textAlign = "center"; ctx.textBaseline = "middle";
          ctx.fillText(a.label, p.x, p.y);
        }
      }
    }

    // rung midpoints for hit-testing (recompute from atoms)
    this._bpScreen = s.bps.map((bp) => {
      const topAtom = s.atoms.find((a) => a.kind === "base" && a.strand === "top" && a.index === bp.index);
      const botAtom = s.atoms.find((a) => a.kind === "base" && a.strand === "bottom" && a.index === bp.index);
      if (!topAtom || !botAtom) return null;
      const pa = this._project(topAtom), pb = this._project(botAtom);
      return { x: (pa.x + pb.x) / 2, y: (pa.y + pb.y) / 2 };
    });

    // floating text labels
    if (s.labels) {
      ctx.font = "600 11px Inter, sans-serif";
      ctx.textAlign = "center";
      for (const l of s.labels) {
        const p = this._project(l.pos);
        const ly = p.y - 14;
        ctx.fillStyle = "rgba(255,255,255,.85)";
        const w = ctx.measureText(l.text).width + 12;
        roundRect(ctx, p.x - w / 2, ly - 9, w, 18, 9);
        ctx.fill();
        ctx.fillStyle = l.color;
        ctx.fillText(l.text, p.x, ly + 4);
      }
    }

    // title / disclaimer
    ctx.textAlign = "left";
    ctx.fillStyle = "#1b1f2a";
    ctx.font = "600 14px 'Space Grotesk', sans-serif";
    ctx.fillText(s.title, 14, 24);
    ctx.fillStyle = "#8a8f9c";
    ctx.font = "11.5px Inter, sans-serif";
    ctx.fillText(s.subtitle, 14, 42);
    if (s.disclaimer) {
      ctx.fillStyle = "#b45309";
      ctx.fillText(s.disclaimer, 14, this.H - 12);
    }
  }
}

function shade(hex, amt) {
  const n = parseInt(hex.slice(1), 16);
  const r = Math.max(0, Math.min(255, (n >> 16) + amt * 255));
  const g = Math.max(0, Math.min(255, ((n >> 8) & 255) + amt * 255));
  const b = Math.max(0, Math.min(255, (n & 255) + amt * 255));
  return `rgb(${r | 0},${g | 0},${b | 0})`;
}
function roundRect(ctx, x, y, w, h, r) {
  ctx.beginPath();
  ctx.moveTo(x + r, y);
  ctx.arcTo(x + w, y, x + w, y + h, r);
  ctx.arcTo(x + w, y + h, x, y + h, r);
  ctx.arcTo(x, y + h, x, y, r);
  ctx.arcTo(x, y, x + w, y, r);
  ctx.closePath();
}

/* ---------------- public API ---------------- */

/**
 * Mount an interactive helix viewer on a <canvas>.
 * opts.onSelect(bp, index) is called when a base pair is clicked;
 * opts.onScene(scene) after each new scene is loaded.
 * Returns the GWHelix instance.
 */
window.GWHelix = GWHelix;
window.gwMountHelix = function (canvas, opts = {}) {
  return new GWHelix(canvas, opts);
};

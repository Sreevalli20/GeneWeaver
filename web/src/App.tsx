import { lazy, Suspense, useState } from "react";
import { NavLink, Route, Routes } from "react-router-dom";
import {
  Dna, LayoutDashboard, FlaskConical, Table2, Archive, FileText, Menu, X,
} from "lucide-react";

const Overview = lazy(() => import("./pages/Overview"));
const Workspace = lazy(() => import("./pages/Workspace"));
const Results = lazy(() => import("./pages/Results"));
const SavedAnalyses = lazy(() => import("./pages/SavedAnalyses"));
const Reports = lazy(() => import("./pages/Reports"));

const NAV = [
  { to: "/", label: "Overview", icon: <LayoutDashboard size={17} />, end: true },
  { to: "/workspace", label: "New analysis", icon: <Dna size={17} /> },
  { to: "/results", label: "Results", icon: <FlaskConical size={17} /> },
  { to: "/history", label: "History", icon: <Archive size={17} /> },
  { to: "/reports", label: "Reports", icon: <FileText size={17} /> },
];

function Logo() {
  return (
    <span className="brand-mark">
      <svg viewBox="0 0 32 32" width="26" height="26" fill="none" aria-hidden="true">
        <path d="M9.5 6.5c4.2 5.2 4.2 13.8 0 19M22.5 6.5c-4.2 5.2-4.2 13.8 0 19" stroke="#e6fffa" strokeWidth="1.8" strokeLinecap="round" />
        <path d="M12 10.5h8M12 16h8M12 21.5h8" stroke="#99f6e4" strokeWidth="1.6" strokeLinecap="round" />
      </svg>
    </span>
  );
}

/** Decorative double-helix strip rendered at the bottom of the sidebar. */
function HelixDeco() {
  const rungs = [6, 16, 26, 36, 46];
  return (
    <svg className="helix-deco" viewBox="0 0 240 54" fill="none" aria-hidden="true">
      <path
        d="M60 4 C 20 14, 20 40, 60 50 C 100 60, 140 60, 180 50 C 220 40, 220 14, 180 4"
        stroke="url(#helixGrad)" strokeWidth="2.4" strokeLinecap="round" opacity="0.7"
      />
      <path
        d="M180 4 C 220 14, 220 40, 180 50 C 140 60, 100 60, 60 50 C 20 40, 20 14, 60 4"
        stroke="url(#helixGrad2)" strokeWidth="2.4" strokeLinecap="round" opacity="0.7"
      />
      {rungs.map((y, i) => (
        <line
          key={y}
          x1={52 + i * 2} y1={y} x2={188 - i * 2} y2={y}
          stroke={i % 2 ? "#2dd4bf" : "#a78bfa"}
          strokeWidth="1.4" opacity="0.35" strokeLinecap="round"
        />
      ))}
      <defs>
        <linearGradient id="helixGrad" x1="0" y1="0" x2="1" y2="0">
          <stop offset="0" stopColor="#2dd4bf" /><stop offset="1" stopColor="#38bdf8" />
        </linearGradient>
        <linearGradient id="helixGrad2" x1="0" y1="0" x2="1" y2="0">
          <stop offset="0" stopColor="#a78bfa" /><stop offset="1" stopColor="#38bdf8" />
        </linearGradient>
      </defs>
    </svg>
  );
}

export default function App() {
  const [open, setOpen] = useState(false);
  return (
    <div className="shell">
      <button
        className="burger"
        onClick={() => setOpen((v) => !v)}
        aria-label="Toggle navigation"
      >
        {open ? <X size={18} /> : <Menu size={18} />}
      </button>
      <aside className={`sidebar ${open ? "open" : ""}`}>
        <NavLink to="/" className="brand" onClick={() => setOpen(false)}>
          <Logo />
          <span>
            <span className="brand-name" style={{ display: "block" }}>GeneWeaver</span>
            <span className="brand-sub">CRISPR analytics</span>
          </span>
        </NavLink>
        <div className="nav-label">Workspace</div>
        <nav className="nav">
          {NAV.map((n) => (
            <NavLink
              key={n.to}
              to={n.to}
              end={n.end}
              className={({ isActive }) => `nav-item ${isActive ? "active" : ""}`}
              onClick={() => setOpen(false)}
            >
              {n.icon}
              {n.label}
            </NavLink>
          ))}
        </nav>
        <div className="sidebar-foot">
          <Table2 size={13} style={{ verticalAlign: -2, marginRight: 6 }} />
          Computational guide scanning — heuristic ranking, not validated predictions.
        </div>
        <HelixDeco />
      </aside>
      <main className="main">
        <Suspense fallback={<div style={{ padding: 24 }}><span className="spinner" /></div>}>
          <Routes>
            <Route path="/" element={<Overview />} />
            <Route path="/workspace" element={<Workspace />} />
            <Route path="/results" element={<Results />} />
            <Route path="/history" element={<SavedAnalyses />} />
            <Route path="/reports" element={<Reports />} />
            <Route path="*" element={<Overview />} />
          </Routes>
        </Suspense>
      </main>
    </div>
  );
}

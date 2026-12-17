import { useState } from "react";
import { NavLink, Route, Routes } from "react-router-dom";
import {
  Dna, LayoutDashboard, FlaskConical, Table2, Archive, FileText, Menu, X,
} from "lucide-react";
import Overview from "./pages/Overview";
import Workspace from "./pages/Workspace";
import Results from "./pages/Results";
import SavedAnalyses from "./pages/SavedAnalyses";
import Reports from "./pages/Reports";

const NAV = [
  { to: "/", label: "Overview", icon: <LayoutDashboard size={17} />, end: true },
  { to: "/workspace", label: "DNA Workspace", icon: <Dna size={17} /> },
  { to: "/results", label: "Analysis Results", icon: <FlaskConical size={17} /> },
  { to: "/history", label: "Saved Analyses", icon: <Archive size={17} /> },
  { to: "/reports", label: "Reports", icon: <FileText size={17} /> },
];

function Logo() {
  return (
    <span className="brand-mark">
      <svg viewBox="0 0 32 32" width="22" height="22" fill="none" aria-hidden="true">
        <path d="M9.5 6.5c4.2 5.2 4.2 13.8 0 19M22.5 6.5c-4.2 5.2-4.2 13.8 0 19" stroke="#e6fffa" strokeWidth="1.8" strokeLinecap="round" />
        <path d="M12 10.5h8M12 16h8M12 21.5h8" stroke="#99f6e4" strokeWidth="1.6" strokeLinecap="round" />
      </svg>
    </span>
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
          <Table2 size={12} style={{ verticalAlign: -2, marginRight: 5 }} />
          Computational guide scanning — heuristic ranking, not validated predictions.
        </div>
      </aside>
      <main className="main">
        <Routes>
          <Route path="/" element={<Overview />} />
          <Route path="/workspace" element={<Workspace />} />
          <Route path="/results" element={<Results />} />
          <Route path="/history" element={<SavedAnalyses />} />
          <Route path="/reports" element={<Reports />} />
          <Route path="*" element={<Overview />} />
        </Routes>
      </main>
    </div>
  );
}

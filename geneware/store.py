"""Persistent on-disk store for the GeneWeaver web workspace.

The web server keeps its *live* state in memory, but genomes, analysis
history, saved analysis payloads, and user settings are persisted under a
small data directory so a restart does not lose a research session:

* ``genomes/``       — uploaded FASTA files plus cached ``*.stats.json``
* ``analyses/``      — one JSON payload per completed analysis run
* ``history.jsonl``  — append-only log of completed-analysis summaries
* ``settings.json``  — user preferences (defaults, tolerances, modes)

The directory defaults to ``~/.geneware`` and can be overridden with the
``GENEWARE_DATA_DIR`` environment variable (used by tests).
"""

from __future__ import annotations

import json
import os
import re
import time
from pathlib import Path
from typing import Any

ALLOWED_SUFFIXES = {".fasta", ".fa", ".fna"}
MAX_UPLOAD_BYTES = 512 * 1024 * 1024  # 512 MiB

_SAFE_NAME = re.compile(r"[^\w.\-]+")


def data_dir() -> Path:
    """Root data directory (created lazily by callers)."""
    override = os.environ.get("GENEWARE_DATA_DIR")
    if override:
        return Path(override)
    return Path.home() / ".geneware"


def genome_dir() -> Path:
    return data_dir() / "genomes"


def analysis_dir() -> Path:
    return data_dir() / "analyses"


def _history_file() -> Path:
    return data_dir() / "history.jsonl"


def _settings_file() -> Path:
    return data_dir() / "settings.json"


def ensure_dirs() -> None:
    genome_dir().mkdir(parents=True, exist_ok=True)
    analysis_dir().mkdir(parents=True, exist_ok=True)


def safe_filename(name: str) -> str:
    """Reduce an uploaded filename to a safe single path component."""
    base = Path(name or "genome.fasta").name
    cleaned = _SAFE_NAME.sub("_", base).strip("._") or "genome.fasta"
    if Path(cleaned).suffix.lower() not in ALLOWED_SUFFIXES:
        cleaned += ".fasta"
    return cleaned


def genome_path(name: str) -> Path | None:
    """Resolve ``name`` inside the genome library, or None if unsafe."""
    if not name:
        return None
    base = Path(name).name
    if base != name or _SAFE_NAME.search(base):
        return None
    path = (genome_dir() / base).resolve()
    root = genome_dir().resolve()
    if root not in path.parents and path != root:
        return None
    return path if path.is_file() else None


def list_genomes() -> list[dict[str, Any]]:
    """List FASTA files in the library with cached stats when available."""
    ensure_dirs()
    out: list[dict[str, Any]] = []
    for path in sorted(genome_dir().iterdir(), key=lambda p: p.name.lower()):
        if not path.is_file() or path.suffix.lower() not in ALLOWED_SUFFIXES:
            continue
        entry: dict[str, Any] = {
            "name": path.name,
            "size_bytes": path.stat().st_size,
            "modified": time.strftime(
                "%Y-%m-%dT%H:%M:%S", time.localtime(path.stat().st_mtime)
            ),
        }
        sidecar = path.with_suffix(path.suffix + ".stats.json")
        try:
            entry["stats"] = json.loads(sidecar.read_text("utf-8"))
        except Exception:
            entry["stats"] = None
        out.append(entry)
    return out


def write_genome_stats(name: str, stats: dict[str, Any]) -> None:
    path = genome_path(name)
    if path is None:
        return
    sidecar = path.with_suffix(path.suffix + ".stats.json")
    try:
        sidecar.write_text(json.dumps(stats), encoding="utf-8")
    except OSError:
        pass


def delete_genome(name: str) -> bool:
    """Delete a library genome and its cached stats. Returns success."""
    path = genome_path(name)
    if path is None:
        return False
    path.unlink(missing_ok=True)
    path.with_suffix(path.suffix + ".stats.json").unlink(missing_ok=True)
    return True


def append_history(entry: dict[str, Any]) -> None:
    ensure_dirs()
    with _history_file().open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry, default=str) + "\n")


def load_history() -> list[dict[str, Any]]:
    """Load persisted history entries (oldest first)."""
    path = _history_file()
    if not path.is_file():
        return []
    out: list[dict[str, Any]] = []
    try:
        for line in path.read_text("utf-8").splitlines():
            line = line.strip()
            if line:
                out.append(json.loads(line))
    except (OSError, json.JSONDecodeError):
        return out
    return out[-200:]  # keep the log bounded


# ---------------------------------------------------------------------------
# saved analyses
# ---------------------------------------------------------------------------

def save_analysis(payload: dict[str, Any]) -> str:
    """Persist an analysis payload; returns its id."""
    ensure_dirs()
    analysis_id = payload.get("id") or time.strftime("%Y%m%d_%H%M%S")
    # Ensure uniqueness within the same second.
    base = analysis_id
    n = 1
    while (analysis_dir() / f"{analysis_id}.json").exists():
        n += 1
        analysis_id = f"{base}_{n}"
    payload = dict(payload)
    payload["id"] = analysis_id
    (analysis_dir() / f"{analysis_id}.json").write_text(
        json.dumps(payload, default=str), encoding="utf-8"
    )
    return analysis_id


def _analysis_id_ok(analysis_id: str) -> bool:
    return bool(re.fullmatch(r"[\w\-]+", analysis_id or ""))


def list_analyses() -> list[dict[str, Any]]:
    """Summaries of saved analyses, newest first."""
    ensure_dirs()
    out: list[dict[str, Any]] = []
    for path in analysis_dir().glob("*.json"):
        try:
            payload = json.loads(path.read_text("utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        out.append({
            "id": payload.get("id", path.stem),
            "finished": payload.get("finished"),
            "guide": payload.get("guide"),
            "backend": payload.get("backend"),
            "processing_method": payload.get("processing_method"),
            "fasta_name": payload.get("fasta_filename")
                or Path(payload.get("fasta_path", "")).name,
            "candidate_count": payload.get("candidate_count"),
            "elapsed_seconds": payload.get("elapsed_seconds"),
            "max_mismatches": payload.get("max_mismatches"),
        })
    out.sort(key=lambda a: a.get("finished") or "", reverse=True)
    return out


def load_analysis(analysis_id: str) -> dict[str, Any] | None:
    if not _analysis_id_ok(analysis_id):
        return None
    path = analysis_dir() / f"{analysis_id}.json"
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text("utf-8"))
    except (OSError, json.JSONDecodeError):
        return None


def delete_analysis(analysis_id: str) -> bool:
    if not _analysis_id_ok(analysis_id):
        return False
    path = analysis_dir() / f"{analysis_id}.json"
    if not path.is_file():
        return False
    path.unlink()
    return True


# ---------------------------------------------------------------------------
# settings
# ---------------------------------------------------------------------------

DEFAULT_SETTINGS: dict[str, Any] = {
    "default_backend": "auto",
    "pam_patterns": "NGG",
    "strands": ["+", "-"],
    "max_mismatches": 0,
    "require_pam": True,
    "chunk_size": 1_000_000,
    "overlap": 64,
}

SETTING_TYPES = {
    "default_backend": str,
    "pam_patterns": str,
    "strands": list,
    "max_mismatches": int,
    "require_pam": bool,
    "chunk_size": int,
    "overlap": int,
}


def load_settings() -> dict[str, Any]:
    """User settings merged over defaults."""
    merged = dict(DEFAULT_SETTINGS)
    path = _settings_file()
    if path.is_file():
        try:
            stored = json.loads(path.read_text("utf-8"))
        except (OSError, json.JSONDecodeError):
            stored = {}
        if isinstance(stored, dict):
            for key, value in stored.items():
                if key in DEFAULT_SETTINGS and isinstance(
                    value, SETTING_TYPES[key]
                ):
                    merged[key] = value
    return merged


def save_settings(settings: dict[str, Any]) -> dict[str, Any]:
    """Validate and persist settings; returns the merged result."""
    clean: dict[str, Any] = {}
    for key, expected in SETTING_TYPES.items():
        if key not in settings:
            continue
        value = settings[key]
        if not isinstance(value, expected):
            continue
        if key == "default_backend" and value not in (
            "auto", "cpu", "gpu", "dask"
        ):
            continue
        if key == "strands":
            value = [s for s in value if s in ("+", "-")]
            if not value:
                continue
        if key in ("max_mismatches", "chunk_size", "overlap"):
            value = max(0, int(value))
        clean[key] = value
    merged = {**load_settings(), **clean}
    ensure_dirs()
    _settings_file().write_text(
        json.dumps(merged, indent=2), encoding="utf-8"
    )
    return merged

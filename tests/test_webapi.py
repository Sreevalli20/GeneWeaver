"""Tests for the persistent store + new web API endpoints.

Uses a throwaway GENEWARE_DATA_DIR so nothing touches the real
``~/.geneware`` directory.
"""

import os
import tempfile
import time
from pathlib import Path

os.environ["GENEWARE_DATA_DIR"] = tempfile.mkdtemp(prefix="geneware_test_")

import pytest
from fastapi.testclient import TestClient

from geneware.server import app

ROOT = Path(__file__).resolve().parent.parent
EXAMPLE = ROOT / "test_upload.fasta"


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def _wait_job(client, timeout=60):
    deadline = time.time() + timeout
    while time.time() < deadline:
        job = client.get("/api/analysis").json()
        if job["status"] != "running":
            return job
        time.sleep(0.2)
    raise AssertionError("analysis did not finish")


def test_genome_upload_lands_in_library(client):
    with EXAMPLE.open("rb") as fh:
        r = client.post(
            "/api/genome/upload",
            files={"file": ("mygenome.fasta", fh, "text/plain")},
        )
    assert r.status_code == 200
    assert r.json()["loaded"] is True
    lib = client.get("/api/genomes").json()["items"]
    names = [g["name"] for g in lib]
    assert "mygenome.fasta" in names
    entry = next(g for g in lib if g["name"] == "mygenome.fasta")
    assert entry["loaded"] is True
    assert entry["stats"]["record_count"] == 2


def test_genome_library_load_and_delete(client):
    # Upload a second genome, then clear the active one.
    with EXAMPLE.open("rb") as fh:
        client.post(
            "/api/genome/upload",
            files={"file": ("second.fa", fh, "text/plain")},
        )
    client.delete("/api/genome")
    lib = client.get("/api/genomes").json()["items"]
    assert any(g["name"] == "second.fa" for g in lib)
    # Load it back from the library.
    r = client.post("/api/genomes/second.fa/load")
    assert r.status_code == 200
    assert r.json()["filename"] == "second.fa"
    # Path traversal is rejected.
    assert client.post("/api/genomes/..%2F..%2Fevil/load").status_code in (
        404, 405, 422,
    )
    # Delete removes it from the library.
    assert client.delete("/api/genomes/second.fa").status_code == 200
    names = [g["name"] for g in client.get("/api/genomes").json()["items"]]
    assert "second.fa" not in names
    assert client.delete("/api/genomes/second.fa").status_code == 404


def test_settings_roundtrip(client):
    r = client.put(
        "/api/settings",
        json={
            "default_backend": "cpu",
            "pam_patterns": "NGG, NAG",
            "strands": ["+"],
            "max_mismatches": 2,
            "require_pam": False,
            "chunk_size": 500_000,
        },
    )
    assert r.status_code == 200
    s = r.json()["settings"]
    assert s["default_backend"] == "cpu"
    assert s["pam_patterns"] == "NGG, NAG"
    assert s["strands"] == ["+"]
    assert s["max_mismatches"] == 2
    assert s["require_pam"] is False
    assert s["chunk_size"] == 500_000
    # Invalid values are ignored, not stored.
    r = client.put("/api/settings", json={"default_backend": "bogus"})
    assert r.json()["settings"]["default_backend"] == "cpu"
    # Persisted across a fresh read.
    assert client.get("/api/settings").json()["settings"]["max_mismatches"] == 2


def test_analysis_persists_and_reopens(client):
    # Genome already loaded from previous test (second.fa was deleted;
    # reload the library genome to be safe).
    client.post("/api/genome/example")
    r = client.post(
        "/api/analyze",
        json={
            "guide": "CCCGGGGNNNNAAAACCCC",
            "pam_patterns": ["NGG"],
            "strands": ["+", "-"],
            "max_mismatches": 1,
            "require_pam": True,
            "backend": "cpu",
        },
    )
    assert r.status_code == 202
    job = _wait_job(client)
    assert job["status"] == "done"

    analyses = client.get("/api/analyses").json()["items"]
    # Other tests may leave inline-sequence runs in the shared store;
    # pick the genome-backed run for this guide.
    mine = [a for a in analyses if a.get("guide") == "CCCGGGGNNNNAAAACCCC"]
    assert mine, "expected at least one saved analysis"
    aid = mine[0]["id"]

    meta = client.get(f"/api/analyses/{aid}").json()
    assert meta["summary"]["candidate_count"] >= 0
    assert meta["genome_available"] is True

    res = client.get(f"/api/analyses/{aid}/results", params={"limit": 5}).json()
    assert res["total"] == meta["summary"]["candidate_count"]
    if res["items"]:
        first = res["items"][0]
        assert first["rank"] == 1
        assert "chromosome" in first and "score" in first
        aln = client.get(
            f"/api/analyses/{aid}/alignment", params={"rank": 1}
        )
        assert aln.status_code == 200
        body = aln.json()
        assert body["guide"]
        assert body["segments"]

    # Reports can be regenerated from the saved payload.
    for fmt, ct in (("csv", "text/csv"), ("json", "application/json"),
                    ("html", "text/html"), ("pdf", "application/pdf")):
        rr = client.get(f"/api/reports/{fmt}", params={"analysis_id": aid})
        assert rr.status_code == 200
        assert ct in rr.headers["content-type"]

    # History is returned newest-first; the entry for this run is first.
    hist = client.get("/api/history").json()["items"]
    assert hist[0]["id"] == aid

    # Deleting the saved analysis removes it everywhere.
    assert client.delete(f"/api/analyses/{aid}").status_code == 200
    assert client.get(f"/api/analyses/{aid}").status_code == 404
    assert client.delete(f"/api/analyses/{aid}").status_code == 404


def test_history_persisted_to_disk(client):
    # A fresh client shares the same data dir; history file exists.
    from geneware import store

    entries = store.load_history()
    assert isinstance(entries, list)
    # The file itself is JSONL under the data dir.
    hf = store.data_dir() / "history.jsonl"
    if entries:
        assert hf.is_file()

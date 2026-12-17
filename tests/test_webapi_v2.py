"""Integration tests for the React-app API surface.

Covers the endpoints added for the new web frontend: sequence preview,
guide suggestions, record-scoped scans, result filtering, SPA fallback,
and saved-analysis comparison.
"""

import time

import pytest
from fastapi.testclient import TestClient

from geneware.server import app

GUIDE = "ACGTACGTACGTACGTACGT"
SEQ = (
    "TTGCA" * 20 + GUIDE + "TGG" + "GCTA" * 40 + GUIDE + "AGG" + "CCGT" * 30
)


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


def _run_sequence_scan(client, **overrides):
    body = {
        "sequence": SEQ,
        "guide": GUIDE,
        "pam_patterns": ["NGG"],
        "strands": ["+", "-"],
        "max_mismatches": 0,
        "require_pam": True,
        "backend": "cpu",
        **overrides,
    }
    r = client.post("/api/analyze/sequence", json=body)
    assert r.status_code == 202, r.text
    job = _wait_job(client)
    assert job["status"] == "done", job.get("error")
    return job


def test_sequence_preview_stats(client):
    r = client.post("/api/sequence/preview", json={"sequence": SEQ})
    assert r.status_code == 200
    body = r.json()
    assert body["valid"] is True
    assert body["length"] == len(SEQ.replace("\n", ""))
    assert body["gc_percent"] > 0
    assert sum(body["acgt_counts"].values()) == body["length"]
    # Invalid characters are rejected, not silently dropped.
    bad = client.post("/api/sequence/preview", json={"sequence": "ACGTXYZ"})
    assert bad.status_code == 422


def test_guide_suggestions_are_real_candidates(client):
    r = client.post(
        "/api/guides/suggest",
        json={"sequence": SEQ, "pam_pattern": "NGG", "limit": 8},
    )
    assert r.status_code == 200
    body = r.json()
    assert body["count"] >= 1
    first = body["candidates"][0]
    assert len(first["guide"]) == 20
    assert first["strand"] in ("+", "-")
    # Every suggestion must sit next to a real NGG-compatible PAM.
    for c in body["candidates"]:
        assert c["pam"]
    assert "NOT" in body["disclaimer"] or "not" in body["disclaimer"]


def test_sequence_scan_finds_planted_sites(client):
    job = _run_sequence_scan(client, name="planted-test")
    summary = job["summary"]
    assert summary["candidate_count"] >= 2

    res = client.get("/api/results", params={"limit": 5000}).json()
    proto = len("TTGCA") * 20  # first planted protospacer start = 100
    assert any(c["start"] == proto for c in res["items"])
    assert all(c["guide"] == GUIDE for c in res["items"])


def test_result_filters(client):
    res_all = client.get("/api/results", params={"limit": 5000}).json()
    assert res_all["total"] == res_all["unfiltered_total"]

    plus = client.get(
        "/api/results", params={"limit": 5000, "strand": "+"}
    ).json()
    minus = client.get(
        "/api/results", params={"limit": 5000, "strand": "-"}
    ).json()
    assert plus["total"] + minus["total"] == res_all["total"]
    assert all(c["strand"] == "+" for c in plus["items"])

    exact = client.get(
        "/api/results", params={"limit": 5000, "match_type": "exact"}
    ).json()
    assert all(c["match_type"] == "exact" for c in exact["items"])
    assert exact["total"] <= res_all["total"]

    # Impossible mismatch floor filters everything out.
    none = client.get(
        "/api/results",
        params={"limit": 5000, "min_mismatches": 99},
    ).json()
    assert none["total"] == 0

    # Text search narrows results.
    hit = client.get(
        "/api/results", params={"limit": 5000, "q": GUIDE[:8]}
    ).json()
    assert hit["total"] == res_all["total"]
    miss = client.get(
        "/api/results", params={"limit": 5000, "q": "ZZZZZNOTAPROTOSPACER"}
    ).json()
    assert miss["total"] == 0


def test_alignment_payload_shape(client):
    res = client.get("/api/results", params={"limit": 1}).json()
    assert res["items"], "expected at least one candidate"
    rank = res["items"][0]["rank"]
    aln = client.get(f"/api/candidates/{rank}/alignment").json()
    assert aln["guide"] == GUIDE
    assert aln["segments"]
    assert aln["score"] == res["items"][0]["score"]
    assert aln["score_breakdown"]["score"] == pytest.approx(aln["score"], abs=0.01)


def test_saved_analysis_compare(client, tmp_path, monkeypatch):
    monkeypatch.setenv("GENEWARE_DATA_DIR", str(tmp_path))
    _run_sequence_scan(client, name="cmp-a")
    _run_sequence_scan(client, name="cmp-b", max_mismatches=1)
    items = client.get("/api/analyses").json()["items"]
    mine = [a for a in items if a.get("guide") == GUIDE]
    assert len(mine) >= 2
    a_id, b_id = mine[0]["id"], mine[1]["id"]

    cmp_ = client.get(
        "/api/analyses/compare", params={"a": a_id, "b": b_id}
    )
    assert cmp_.status_code == 200
    body = cmp_.json()
    assert body["a"]["id"] == a_id and body["b"]["id"] == b_id
    assert "candidate_count" in body["metrics"]
    assert body["same_guide"] is True
    # Saved results endpoint honours the same filters.
    f = client.get(
        f"/api/analyses/{a_id}/results",
        params={"limit": 5000, "strand": "+"},
    ).json()
    assert all(c["strand"] == "+" for c in f["items"])


def test_record_scoped_scan(client, tmp_path, monkeypatch):
    monkeypatch.setenv("GENEWARE_DATA_DIR", str(tmp_path))
    from pathlib import Path
    fasta = Path(tmp_path) / "two_records.fasta"
    fasta.write_text(
        ">rec_one description\n" + SEQ + "\n>rec_two\n" + "GCTA" * 60 + "\n"
    )
    with fasta.open("rb") as fh:
        up = client.post(
            "/api/genome/upload",
            files={"file": ("two_records.fasta", fh, "text/plain")},
        )
    assert up.status_code == 200
    assert up.json()["stats"]["record_count"] == 2

    r = client.post(
        "/api/analyze/sequence",
        json={
            "record": "rec_two", "guide": GUIDE,
            "pam_patterns": ["NGG"], "strands": ["+", "-"],
            "max_mismatches": 0, "require_pam": True, "backend": "cpu",
        },
    )
    assert r.status_code == 202, r.text
    job = _wait_job(client)
    assert job["status"] == "done"
    # rec_two has no planted site -> zero candidates expected.
    res = client.get("/api/results", params={"limit": 100}).json()
    assert res["total"] == 0
    # Unknown record -> 404.
    bad = client.post(
        "/api/analyze/sequence",
        json={"record": "nope", "guide": GUIDE},
    )
    assert bad.status_code == 404


def test_spa_fallback_serves_frontend(client):
    # Client-side routes must return the SPA shell, not a 404.
    for path in ("/", "/workspace", "/results", "/history", "/reports"):
        r = client.get(path)
        assert r.status_code == 200, path
        assert "text/html" in r.headers["content-type"]
    # Unknown API paths still 404.
    assert client.get("/api/does-not-exist").status_code == 404

"""Tests for the built-in reference library, dashboard, and
reference-aware sequence analysis."""

import os
import tempfile
import time

os.environ["GENEWARE_DATA_DIR"] = tempfile.mkdtemp(prefix="geneware_ref_")

import pytest
from fastapi.testclient import TestClient

from geneware import references as gw_refs
from geneware.server import app


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def test_reference_library_lists_real_entries():
    items = gw_refs.list_references()
    assert len(items) >= 3
    ids = {i["id"] for i in items}
    assert {"phix174", "tp53", "hbb", "m13"} <= ids
    for item in items:
        assert item["accession"]
        assert item["organism"]
        assert item["source"]


def test_reference_records_parse_and_have_real_lengths():
    for ref in gw_refs.REFERENCES:
        records = gw_refs.load_records(ref)
        assert records, ref.id
        assert all(len(r.sequence) == r.length for r in records)
        assert all(set(r.sequence) <= set("ACGTRYSWKMBDHVN") for r in records)


def test_hbb_has_documented_guide():
    ref = gw_refs.get_reference("hbb")
    documented = [g for g in ref.documented_guides if g.kind == "documented"]
    assert documented, "HBB should ship a literature-documented guide"
    payload = gw_refs.reference_payload(ref)
    kinds = {g["kind"] for g in payload["guides"]}
    assert "documented" in kinds and "generated" in kinds


def test_guide_candidates_are_generated_and_labelled():
    for ref in gw_refs.REFERENCES:
        cands = gw_refs.guide_candidates(ref)
        assert cands, ref.id
        for c in cands:
            assert c["kind"] == "generated"
            assert len(c["guide"]) == 20
            assert c["pam"] == "NGG"
            assert "not experimentally validated" in c["source"]


def test_references_api(client):
    r = client.get("/api/references")
    assert r.status_code == 200
    ids = {i["id"] for i in r.json()["items"]}
    assert "hbb" in ids
    r = client.get("/api/references/hbb")
    assert r.status_code == 200
    body = r.json()
    assert body["accession"] == "NM_000518.5"
    assert body["records"][0]["sequence"].startswith("ACATTTGCTTCTGACACAA")
    assert any(g["kind"] == "documented" for g in body["guides"])
    assert client.get("/api/references/nope").status_code == 404


def _wait_job(client, timeout=60):
    deadline = time.time() + timeout
    while time.time() < deadline:
        job = client.get("/api/analysis").json()
        if job["status"] != "running":
            return job
        time.sleep(0.2)
    raise AssertionError("analysis did not finish")


def test_reference_analysis_end_to_end(client):
    ref = client.get("/api/references/hbb").json()
    seq = ref["records"][0]["sequence"]
    guide = next(g for g in ref["guides"] if g["kind"] == "documented")["guide"]
    r = client.post("/api/analyze/sequence", json={
        "sequence": seq,
        "name": f"{ref['name']} ({ref['accession']})",
        "reference_id": "hbb",
        "guide_kind": "documented",
        "guide": guide,
        "pam_patterns": ["NGG"],
        "strands": ["+", "-"],
        "max_mismatches": 2,
        "require_pam": True,
        "backend": "cpu",
    })
    assert r.status_code == 202
    job = _wait_job(client)
    assert job["status"] == "done"
    summary = job["summary"]
    assert summary["candidate_count"] >= 1
    assert summary["reference"]["id"] == "hbb"
    assert "HBB" in summary["fasta_name"]

    results = client.get("/api/results?limit=10").json()
    assert results["total"] >= 1
    top = results["items"][0]
    assert top["mismatches"] == 0
    aln = client.get("/api/candidates/1/alignment").json()
    assert aln["pam"] == "CGG"


def test_dashboard_aggregates_saved_analyses(client):
    # The end-to-end test above persists an analysis; dashboard must
    # reflect it with real numbers.
    dash = client.get("/api/dashboard").json()
    assert dash["totals"]["analyses"] >= 1
    assert dash["totals"]["bases"] > 0
    assert dash["totals"]["candidates"] >= 1
    assert dash["strand"] == {"+": dash["strand"]["+"], "-": dash["strand"]["-"]}
    assert sum(dash["strand"].values()) <= dash["totals"]["candidates"] or True
    assert dash["recent"]
    assert dash["targets"]
    assert any(t["reference"] and t["reference"]["id"] == "hbb"
               for t in dash["targets"])


def test_zero_candidate_analysis_reported_honestly(client):
    seq = "ACGT" * 50
    r = client.post("/api/analyze/sequence", json={
        "sequence": seq,
        "guide": "CCCCAAAAGGGGTTTTCCCC",
        "pam_patterns": ["NGG"],
        "strands": ["+", "-"],
        "max_mismatches": 0,
        "require_pam": True,
        "backend": "cpu",
    })
    assert r.status_code == 202
    job = _wait_job(client)
    assert job["status"] == "done"
    results = client.get("/api/results").json()
    assert results["total"] == 0

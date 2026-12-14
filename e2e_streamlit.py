"""Browser-level end-to-end check for the GeneWeaver Streamlit app.

Expects the app to be running at ``STREAMLIT_URL`` (default
``http://localhost:8501``)::

    python -m streamlit run geneware/webapp.py --server.headless true
    python e2e_streamlit.py

Saves screenshots to ``reports/shots_streamlit/``.
"""

from __future__ import annotations

import os
from pathlib import Path

from playwright.sync_api import sync_playwright

BASE = os.environ.get("STREAMLIT_URL", "http://localhost:8501")
OUT = Path("reports/shots_streamlit")
SEQ = "A" * 50 + "ACGTACGTACGTACGTACGT" + "TGG" + "C" * 50


def main() -> None:
    os.environ.setdefault("PYTHONIOENCODING", "utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        page = browser.new_page(viewport={"width": 1600, "height": 1000})
        page.goto(BASE, wait_until="networkidle", timeout=60000)
        page.wait_for_selector("text=GeneWeaver", timeout=60000)
        page.wait_for_timeout(1000)
        page.screenshot(path=str(OUT / "01_overview.png"), full_page=True)

        page.get_by_role("button", name="DNA Workspace", exact=True).click()
        page.wait_for_selector("textarea", timeout=30000)
        page.wait_for_timeout(500)
        page.screenshot(path=str(OUT / "02_workspace_empty.png"), full_page=True)

        dna = page.get_by_placeholder("Paste ACGT")
        guide = page.get_by_placeholder("Paste your guide spacer")
        dna.click()
        page.keyboard.type(SEQ, delay=1)
        page.keyboard.press("Tab")
        page.wait_for_timeout(1200)

        page.get_by_role("button", name="Suggest guide candidates", exact=True).click()
        page.wait_for_timeout(2000)
        fill = page.get_by_role("button", name="Fill guide from suggestion", exact=True)
        if fill.count():
            fill.first.click()
            page.wait_for_timeout(1500)
        page.screenshot(path=str(OUT / "03_workspace_filled.png"), full_page=True)

        analyze = page.get_by_role("button", name="Analyze target", exact=True)
        assert analyze.count() and analyze.first.is_enabled(), "Analyze target is not enabled"
        analyze.first.click()
        page.wait_for_selector("text=Candidate explorer", timeout=30000)
        page.wait_for_timeout(1000)
        page.screenshot(path=str(OUT / "04_results.png"), full_page=True)

        page.get_by_role("button", name="Reports", exact=True).click()
        page.wait_for_timeout(1500)
        page.screenshot(path=str(OUT / "05_reports.png"), full_page=True)
        pdf = page.get_by_role("button", name="PDF", exact=True)
        if pdf.count():
            pdf.first.click()
            page.wait_for_timeout(4000)
            page.screenshot(path=str(OUT / "06_reports_pdf.png"), full_page=True)

        page.get_by_role("button", name="History", exact=True).click()
        page.wait_for_timeout(1500)
        page.screenshot(path=str(OUT / "07_history.png"), full_page=True)
        assert "Saved analysis" in page.locator("body").inner_text()

        # Optional FASTA path smoke check.
        page.get_by_role("button", name="DNA Workspace", exact=True).click()
        page.wait_for_selector("textarea", timeout=30000)
        page.get_by_text("Upload FASTA", exact=True).click()
        page.wait_for_timeout(800)
        page.set_input_files("input[type=file]", "test_upload.fasta")
        page.wait_for_timeout(2500)
        page.screenshot(path=str(OUT / "08_fasta.png"), full_page=True)
        browser.close()
    print(f"E2E passed; screenshots in {OUT}")


if __name__ == "__main__":
    main()

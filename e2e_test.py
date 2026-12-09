"""End-to-end Playwright test of the GeneWeaver web workspace (FastAPI SPA).

Drives the real UI against a running server (default http://localhost:8501):
load example genome -> configure guide -> run analysis -> inspect results ->
alignment inspector -> report downloads -> invalid input handling.

Usage:  python -m geneware   (in one terminal)
        python e2e_test.py   (in another)
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

from playwright.sync_api import sync_playwright

BASE = "http://localhost:8501"
HERE = Path(__file__).parent
UPLOAD = HERE / "test_upload.fasta"
SHOTS = HERE / "reports" / "shots"
SHOTS.mkdir(parents=True, exist_ok=True)

results = []


def check(name, ok, detail=""):
    results.append((name, ok, detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")


def shot(page, name):
    page.screenshot(path=str(SHOTS / f"{name}.png"), full_page=True)


def wait_analysis_done(page, timeout_ms=120000):
    """Poll the run-status area until the job leaves 'running'."""
    page.wait_for_function(
        """() => {
            const el = document.querySelector('#run-status');
            const t = el ? el.innerText : '';
            return /complete|error|failed/i.test(t) && !/running|scanning/i.test(t);
        }""",
        timeout=timeout_ms,
    )


def main():
    with sync_playwright() as p:
        browser = p.chromium.launch()
        page = browser.new_page(viewport={"width": 1440, "height": 900})
        errors = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.on("console", lambda m: errors.append(m.text) if m.type == "error" else None)

        page.goto(BASE, wait_until="networkidle", timeout=60000)
        page.wait_for_selector("#view-dashboard.active", timeout=60000)
        page.wait_for_timeout(800)
        check("app loads (dashboard)", "Start New Analysis" in page.content())
        shot(page, "01_dashboard")

        # --- Guide Designer: load example genome ---
        page.click('button.nav-item[data-view="workspace"]')
        page.wait_for_timeout(500)
        page.click("#genome-example")
        page.wait_for_selector("#genome-detail", state="visible", timeout=30000)
        page.wait_for_timeout(800)
        content = page.content()
        check("example genome loads + stats", "chr_demo" in content and "GC content" in content)
        shot(page, "02_workspace_genome")

        # --- Genome view: records table ---
        page.click('button.nav-item[data-view="genome"]')
        page.wait_for_timeout(800)
        check("genome browser lists records", page.locator("#rec-table tr").count() >= 2)
        shot(page, "03_genome_browser")
        page.click('button.nav-item[data-view="workspace"]')
        page.wait_for_timeout(400)

        # --- Upload own FASTA ---
        page.locator("#fasta-file").set_input_files(str(UPLOAD))
        page.wait_for_timeout(2500)
        check("FASTA upload parses", "test_upload.fasta" in page.content())
        shot(page, "04_workspace_uploaded")

        # --- Guide config + run analysis (back on the example genome,
        #     which is known to contain a matching site) ---
        page.click("#genome-example")
        page.wait_for_selector("#genome-detail", state="visible", timeout=30000)
        page.wait_for_timeout(500)
        page.fill("#guide-input", "AAAACCCCGGGGTTTT")
        page.wait_for_timeout(400)
        check("guide validates", "Valid guide" in page.inner_text("#guide-hint"))
        # backend select lives inside the collapsed "Advanced" details
        page.click('summary:has-text("Advanced")')
        page.wait_for_timeout(200)
        page.select_option("#backend-select", "auto")
        page.click("#run-analysis")
        try:
            wait_analysis_done(page)
            ok = True
        except Exception:
            ok = False
        status_txt = page.inner_text("#run-status")
        check("analysis completes", ok and "complete" in status_txt.lower(),
              status_txt[:160])
        shot(page, "05_analysis_done")

        # --- Results explorer ---
        page.wait_for_selector("#results-panel", state="visible", timeout=30000)
        page.wait_for_timeout(800)
        n_rows = page.locator("#res-table tr").count()
        check("results table populated", n_rows >= 1, f"{n_rows} rows")
        shot(page, "06_results")

        # --- Alignment inspector ---
        if n_rows:
            page.locator("#res-table tr").first.click()
            page.wait_for_selector("#aln-panel", state="visible", timeout=15000)
            page.wait_for_timeout(600)
            check("alignment inspector renders",
                  "Candidate #" in page.inner_text("#aln-rank"))
            shot(page, "07_alignment")

        # --- Filters ---
        page.fill("#res-search", "ZZZNO_MATCH")
        page.wait_for_timeout(400)
        check("filters work", page.locator("#res-table tr").count() == 0)
        page.fill("#res-search", "")
        page.wait_for_timeout(300)

        # --- Reports view ---
        page.click('button.nav-item[data-view="reports"]')
        page.wait_for_timeout(600)
        page.wait_for_selector("#export-panel", state="visible", timeout=10000)
        for fmt in ("csv", "json", "html", "pdf"):
            with page.expect_download(timeout=20000) as dl_info:
                page.click(f'a[href="/api/reports/{fmt}"]')
            dl = dl_info.value
            out = SHOTS / f"download.{fmt}"
            dl.save_as(str(out))
            size = out.stat().st_size
            check(f"{fmt.upper()} report downloads ({size} B)", size > 100)
        shot(page, "08_reports")

        # --- Invalid inputs (back on Guide Designer) ---
        page.click('button.nav-item[data-view="workspace"]')
        page.wait_for_timeout(500)
        page.fill("#guide-input", "NOT_A_GUIDE!!!")
        page.wait_for_timeout(300)
        check("invalid guide flagged", "Invalid characters" in page.inner_text("#guide-hint"))
        page.click("#run-analysis")
        page.wait_for_timeout(600)
        check("invalid guide blocked client-side",
              "Fix the guide" in page.inner_text("#run-error"))

        # --- Performance view (backend capability cards) ---
        page.click('button.nav-item[data-view="performance"]')
        page.wait_for_timeout(800)
        check("performance cards show backends",
              "GPU acceleration" in page.content() and "Distributed processing" in page.content())
        shot(page, "09_performance")

        js_errors = [e for e in errors if "favicon" not in e.lower()]
        check("no JS/page errors", len(js_errors) == 0, "; ".join(js_errors[:3]))
        browser.close()

    fails = [r for r in results if not r[1]]
    print(f"\n=== {len(results) - len(fails)}/{len(results)} checks passed ===")
    sys.exit(1 if fails else 0)


main()

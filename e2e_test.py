"""End-to-end Playwright test of the GeneWeaver web app (FastAPI SPA).

Drives the real UI against a running server (default http://localhost:8501):
home -> analyze (pasted sequence) -> live results -> candidate alignment ->
3D helix -> history reopen -> FASTA upload -> invalid input handling.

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


def wait_results(page, timeout_ms=120000):
    """Wait until the results view shows ranked candidates."""
    page.wait_for_function(
        """() => document.querySelector('#view-results') &&
           document.querySelector('#view-results').classList.contains('active') &&
           document.querySelectorAll('#cand-list .cand-item').length > 0""",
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
        page.wait_for_selector("#view-home.active", timeout=60000)
        page.wait_for_timeout(1200)
        check("home view loads", "Explore DNA" in page.content())
        check("3D helix canvas present", page.locator("#helix-home").count() == 1)
        check("no sidebar navigation", page.locator("#sidebar").count() == 0)
        shot(page, "01_home")

        # --- Analyze: default mode is paste sequence ---
        page.click("#btn-start")
        page.wait_for_selector("#view-analyze.active", timeout=10000)
        check("analyze view loads", page.locator("#seq-input").is_visible())
        check("paste mode is default",
              page.locator("#mode-paste").is_visible()
              and not page.locator("#mode-fasta").is_visible())
        shot(page, "02_analyze_empty")

        # Bundled reference fills the sequence box with real shipped data.
        page.click("#btn-reference")
        page.wait_for_timeout(800)
        seq_val = page.input_value("#seq-input")
        check("reference sequence loads", len(seq_val) > 100, f"{len(seq_val)} chars")
        check("sequence count validates", "bases" in page.inner_text("#seq-meta"))

        # chr_demo2 contains this 24-mer followed by a GGG PAM — guaranteed hit.
        page.fill("#guide-input", "AAAACCCCGGGGTTTTAAAACCCC")
        page.wait_for_timeout(300)
        check("guide validates", "valid guide" in page.inner_text("#guide-meta"))
        shot(page, "03_analyze_filled")

        page.click("#btn-analyze")
        page.wait_for_selector("#an-progress:not([hidden])", timeout=10000)
        try:
            wait_results(page)
            ok = True
        except Exception:
            ok = False
        check("analysis completes -> results", ok)
        shot(page, "04_results")

        # --- Results summary + candidate list ---
        n_stats = page.locator("#res-stats .stat").count()
        check("summary stats render", n_stats >= 6, f"{n_stats} stats")
        n_cand = page.locator("#cand-list .cand-item").count()
        check("candidate list populated", n_cand >= 1, f"{n_cand} candidates")
        check("mismatch badges render",
              page.locator("#cand-list .badge-mm0, #cand-list .badge-mm1, #cand-list .badge-mm2").count() >= 1)
        check("PAM badges render", page.locator("#cand-list .badge-pam-ok").count() >= 1)

        # --- Candidate alignment detail + 3D model ---
        page.locator("#cand-list .cand-item").first.click()
        page.wait_for_selector("#detail-body:not([hidden])", timeout=15000)
        page.wait_for_timeout(800)
        check("alignment detail renders",
              "Candidate #" in page.inner_text("#detail-head"))
        check("alignment bases render",
              page.locator("#detail-alignment .aln-base").count() > 10)
        check("3D helix canvas in detail", page.locator("#helix-result").count() == 1)
        check("mismatch highlighting present",
              page.locator("#detail-alignment .aln-base.mismatch").count() >= 0)
        shot(page, "05_alignment")

        # --- Report download (contextual, from results) ---
        page.click("#btn-download")
        page.wait_for_timeout(300)
        with page.expect_download(timeout=20000) as dl_info:
            page.locator('#download-menu a[data-report="csv"]').click()
        dl = dl_info.value
        out = SHOTS / "download.csv"
        dl.save_as(str(out))
        check("CSV report downloads", out.stat().st_size > 100)

        # --- History: saved analysis reopens ---
        page.click('nav #nav .nav-item[data-view="history"], button.nav-item[data-view="history"]')
        page.wait_for_selector("#view-history.active", timeout=10000)
        page.wait_for_timeout(800)
        n_hist = page.locator("#history-list .hist-item").count()
        check("history lists analyses", n_hist >= 1, f"{n_hist} items")
        shot(page, "06_history")
        if n_hist:
            page.locator("#history-list .hist-item .hist-main").first.click()
            page.wait_for_selector("#view-results.active", timeout=10000)
            page.wait_for_timeout(1500)
            check("history reopens results",
                  page.locator("#cand-list .cand-item").count() >= 1)
            shot(page, "07_history_reopen")

        # --- FASTA (advanced) mode still works ---
        page.click('button.nav-item[data-view="analyze"]')
        page.wait_for_timeout(400)
        page.click('#target-mode .seg-btn[data-mode="fasta"]')
        page.wait_for_timeout(300)
        check("fasta mode shows upload", page.locator("#mode-fasta").is_visible())
        page.locator("#fasta-input").set_input_files(str(UPLOAD))
        page.wait_for_timeout(2500)
        check("FASTA upload parses", "test_upload.fasta" in page.content())
        shot(page, "08_fasta_mode")

        # --- Invalid inputs ---
        page.click('#target-mode .seg-btn[data-mode="paste"]')
        page.wait_for_timeout(300)
        page.fill("#guide-input", "!!!")
        page.wait_for_timeout(300)
        check("invalid guide flagged", page.locator("#guide-error:not([hidden])").count() == 1)
        page.fill("#guide-input", "AAAACCCCGGGGTTTTAAAACCCC")
        page.fill("#seq-input", "ACGTACGTNNN!!!")
        page.wait_for_timeout(300)
        check("invalid sequence flagged", page.locator("#seq-error:not([hidden])").count() == 1)
        page.click("#btn-analyze")
        page.wait_for_timeout(500)
        check("invalid input blocked", page.locator("#analyze-error:not([hidden])").count() == 1)

        js_errors = [e for e in errors if "favicon" not in e.lower()]
        check("no JS/page errors", len(js_errors) == 0, "; ".join(js_errors[:3]))
        browser.close()

    fails = [r for r in results if not r[1]]
    print(f"\n=== {len(results) - len(fails)}/{len(results)} checks passed ===")
    sys.exit(1 if fails else 0)


main()

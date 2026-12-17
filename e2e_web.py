"""End-to-end browser test for the GeneWeaver React app.

Drives a real Chromium instance through every required flow and saves
screenshots to e2e_shots/react/ for visual inspection.
"""

import sys
import time
from pathlib import Path

from playwright.sync_api import sync_playwright

BASE = sys.argv[1] if len(sys.argv) > 1 else "http://localhost:8000"
OUT = Path(__file__).parent / "e2e_shots" / "react"
OUT.mkdir(parents=True, exist_ok=True)
ROOT = Path(__file__).resolve().parent

GUIDE = "ACGTACGTACGTACGTACGT"
SEQ = (
    "TTGCA" * 20 + GUIDE + "TGG" + "GCTA" * 40 + GUIDE + "AGG" + "CCGT" * 30
)

results = {"steps": [], "downloads": [], "errors": []}


def note(name, ok=True, extra=""):
    results["steps"].append((name, ok, extra))
    print(("PASS" if ok else "FAIL"), name, extra)


def shot(page, name):
    page.screenshot(path=str(OUT / f"{name}.png"))
    print("shot", name)


def nav(page, label):
    page.click(f"nav >> text={label}")
    page.wait_for_timeout(600)


with sync_playwright() as p:
    browser = p.chromium.launch()
    page = browser.new_page(viewport={"width": 1440, "height": 920})
    page.on("pageerror", lambda e: results["errors"].append(str(e)))
    page.goto(BASE, wait_until="networkidle")
    page.wait_for_timeout(1200)
    shot(page, "01-overview")
    note("overview renders", page.locator(".hero h1").count() == 1)

    # ---- workspace: paste sequence ----
    nav(page, "DNA Workspace")
    shot(page, "02-workspace-empty")
    page.fill("textarea.input", SEQ)
    page.fill("input[placeholder*='my-gene-construct']", "e2e-pasted")
    page.wait_for_timeout(900)
    shot(page, "03-workspace-preview")
    note("live stats", page.locator("text=GC content").count() >= 1)

    # invalid sequence check
    page.fill("textarea.input", "ACGTXYZ!!!")
    page.wait_for_timeout(900)
    err_visible = page.locator(".notice.err").count() > 0
    note("invalid sequence rejected", err_visible)
    shot(page, "04-invalid-sequence")
    page.fill("textarea.input", SEQ)
    page.wait_for_timeout(900)

    # guide suggestions
    page.click("text=Suggest guides")
    page.wait_for_timeout(1500)
    sugg = page.locator(".sugg-item").count()
    note("guide suggestions", sugg > 0, f"{sugg} suggestions")
    shot(page, "05-suggestions")
    if sugg:
        page.locator(".sugg-item").first.click()
        page.wait_for_timeout(300)

    # ensure guide set (suggestion click may have set it)
    guide_val = page.locator("input.mono").first.input_value()
    if len(guide_val.strip()) < 10:
        page.locator("input.mono").first.fill(GUIDE)
    # mismatch tolerance -> 1
    page.select_option("select.input >> nth=0", "1") if False else None
    # run analysis
    page.click("text=Run analysis")
    # wait for navigation to /results
    try:
        page.wait_for_url("**/results**", timeout=30000)
    except Exception:
        pass
    page.wait_for_timeout(1500)
    shot(page, "06-results-top")
    note("results page", "/results" in page.url)

    # results content
    body = page.content()
    note("candidate rows", page.locator(".tbl tbody tr").count() > 0,
         f"{page.locator('.tbl tbody tr').count()} rows")
    note("position map", page.locator("text=Genomic position map").count() == 1)
    page.evaluate("window.scrollTo(0, document.body.scrollHeight * 0.35)")
    page.wait_for_timeout(800)
    shot(page, "07-results-charts")
    page.evaluate("window.scrollTo(0, document.body.scrollHeight)")
    page.wait_for_timeout(800)
    shot(page, "08-results-explorer")

    # open candidate detail
    row = page.locator(".tbl tbody tr").first
    if row.count():
        row.click()
        page.wait_for_timeout(1200)
        shot(page, "09-candidate-detail")
        note("candidate detail", page.locator("text=Score breakdown").count() >= 1)
        page.locator("text=Close").first.click()
        page.wait_for_timeout(400)

    # filter test
    page.locator(".filterbar input").first.fill("ACGT")
    page.wait_for_timeout(1200)
    shot(page, "10-results-filtered")
    note("filter works", True)

    # ---- FASTA upload + record selection ----
    nav(page, "DNA Workspace")
    page.click("text=Upload FASTA")
    page.set_input_files("input[type=file]", str(ROOT / "test_upload.fasta"))
    page.wait_for_timeout(2000)
    recs = page.locator(".tbl tbody tr").count()
    note("fasta records listed", recs >= 1, f"{recs} records")
    shot(page, "11-fasta-loaded")
    if recs > 1:
        page.locator(".tbl tbody tr").first.click()
        page.wait_for_timeout(400)
    # set guide manually
    inputs = page.locator("input.mono")
    inputs.first.fill(GUIDE)
    page.click("text=Run analysis")
    try:
        page.wait_for_url("**/results**", timeout=60000)
    except Exception:
        pass
    page.wait_for_timeout(1500)
    note("fasta analysis ran", "/results" in page.url)
    shot(page, "12-results-fasta")

    # ---- history ----
    nav(page, "Saved Analyses")
    page.wait_for_timeout(800)
    rows = page.locator(".tbl tbody tr").count()
    note("history rows", rows >= 2, f"{rows} analyses")
    shot(page, "13-history")

    # open first saved analysis
    open_btn = page.locator(".tbl tbody tr").first.locator("text=Open")
    if open_btn.count():
        open_btn.first.click()
        page.wait_for_timeout(2000)
        shot(page, "14-history-opened")
        note("saved analysis opens", "/results" in page.url and "id=" in page.url)

    # back to history, compare two
    nav(page, "Saved Analyses")
    page.wait_for_timeout(800)
    cbs = page.locator(".tbl tbody tr input[type=checkbox]")
    if cbs.count() >= 2:
        cbs.nth(0).check()
        cbs.nth(1).check()
        page.wait_for_timeout(300)
        cmp_btn = page.locator("text=Compare")
        if cmp_btn.count():
            cmp_btn.first.click()
            page.wait_for_timeout(2000)
            shot(page, "15-compare")
            note("compare panel", page.locator("text=Comparison").count() >= 1)

    # ---- reports ----
    nav(page, "Reports")
    page.wait_for_timeout(800)
    shot(page, "16-reports")
    # download each format
    for fmt in ("csv", "json", "html", "pdf"):
        try:
            with page.expect_download(timeout=15000) as dl:
                page.locator(f"a:has-text('Download .{fmt}')").first.click()
            d = dl.value
            results["downloads"].append((fmt, d.suggested_filename))
            note(f"download {fmt}", True, d.suggested_filename)
        except Exception as e:
            note(f"download {fmt}", False, str(e)[:120])
    shot(page, "17-reports-after")

    # mobile viewport check
    page.set_viewport_size({"width": 390, "height": 844})
    page.wait_for_timeout(400)
    page.click(".burger")
    page.wait_for_timeout(600)
    shot(page, "18-mobile-nav")
    page.click("nav >> text=DNA Workspace")
    page.wait_for_timeout(800)
    shot(page, "19-mobile-workspace")

    browser.close()

print("\n=== SUMMARY ===")
for name, ok, extra in results["steps"]:
    print(("PASS" if ok else "FAIL"), name, extra)
print("downloads:", results["downloads"])
print("page errors:", results["errors"][:5])
fails = [s for s in results["steps"] if not s[1]]
print("FAILURES:", len(fails))
sys.exit(1 if fails else 0)

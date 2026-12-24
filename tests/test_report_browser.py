"""Open the generated HTML pages in a real browser (Chromium via Playwright).

Checks what the string-level report tests cannot: the inlined Vega bundle
loads offline, every chart renders, tabs, sorting and filtering work, and the
page logs no JavaScript errors. Skipped when Playwright or its Chromium build
is not installed, unless ``AOC_REQUIRE_BROWSER=1`` (set by the CI job ``browser``).

The Mol* structure page is not covered: it loads Mol* from a CDN.
"""

from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

# CI sets AOC_REQUIRE_BROWSER=1 so a missing browser fails instead of skipping.
REQUIRED = os.environ.get("AOC_REQUIRE_BROWSER") == "1"
if REQUIRED:
    import playwright.sync_api as playwright_sync
else:
    playwright_sync = pytest.importorskip("playwright.sync_api")

from aoc import cohort, compare, report, standard  # noqa: E402

FIX = Path(__file__).parent / "fixtures" / "tiny"
MANIFEST = {"sequence": "tiny", "parts": [{"part": 2, "start0": 402, "end_excl": 480},
                                          {"part": 3, "start0": 480, "end_excl": 1089}]}


def _results(root: Path, name: str) -> Path:
    """Results dir with per-sample and project-level standardized tables."""
    res = root / name
    sel = res / "tiny" / "selection"
    shutil.copytree(FIX / "selection", sel)
    paths = {(p["part"], m): str(sel / f"part{p['part']}" / f"{m}.json")
             for p in MANIFEST["parts"] for m in standard.METHODS}
    tables = standard.build_standard_tables("tiny", MANIFEST, paths, relative_to=str(res))
    standard.write_standard_tables(tables, res / "tiny" / "standard")
    return res


@pytest.fixture(scope="module")
def pages(tmp_path_factory) -> dict[str, Path]:
    root = tmp_path_factory.mktemp("browser")
    res = _results(root, "results")
    std = res / "tiny" / "standard"
    sample_html = res / "tiny" / "report" / "index.html"
    report.write_sample_report("tiny", str(std), str(sample_html), str(sample_html.with_name("landscape.vl.json")))
    index_html = res / "index.html"
    report.write_project_index({"tiny": str(std)}, {"tiny": str(sample_html)}, str(index_html),
                               str(res / "standard"))
    other = _results(root, "results_b")
    report.write_project_index({"tiny": str(other / "tiny" / "standard")}, {}, str(other / "index.html"),
                               str(other / "standard"))
    compare.write_comparison(str(res), str(other), str(root / "comparison"))
    cohort.write_cohort([str(res), str(other)], str(root / "cohort"))
    return {"sample": sample_html, "index": index_html,
            "comparison": root / "comparison" / "index.html", "cohort": root / "cohort" / "index.html"}


@pytest.fixture(scope="module")
def browser():
    with playwright_sync.sync_playwright() as p:
        try:
            b = p.chromium.launch()
        except Exception as exc:  # Chromium build not downloaded
            if REQUIRED:
                raise
            pytest.skip(f"Chromium not available: {exc}")
        yield b
        b.close()


def _open(browser, path: Path):
    page = browser.new_page()
    errors: list[str] = []
    page.on("pageerror", lambda e: errors.append(f"pageerror: {e}"))
    page.on("console", lambda m: errors.append(f"console.{m.type}: {m.text}") if m.type == "error" else None)
    requests: list[str] = []
    page.on("request", lambda r: requests.append(r.url) if not r.url.startswith(("file:", "data:", "blob:")) else None)
    page.goto(path.as_uri())
    return page, errors, requests


def _charts_rendered(page) -> None:
    ids = page.eval_on_selector_all("[id^='chart-']", "els => els.map(e => e.id)")
    assert ids, "page has no charts"
    for buttons in page.query_selector_all("nav button"):
        buttons.click()
    for chart_id in ids:
        page.wait_for_selector(f"#{chart_id} canvas, #{chart_id} svg", state="attached", timeout=15000)
        assert "Chart failed to render" not in page.inner_text(f"#{chart_id}")


@pytest.mark.parametrize("name", ["sample", "index", "comparison", "cohort"])
def test_page_renders_without_errors(browser, pages, name):
    page, errors, requests = _open(browser, pages[name])
    _charts_rendered(page)
    assert errors == []
    assert requests == [], "report pages must work offline"
    page.close()


def test_sample_report_tabs_sort_and_filter(browser, pages):
    page, errors, _ = _open(browser, pages["sample"])
    page.click("nav button[data-t='status']")
    assert page.is_visible("section#status") and not page.is_visible("section#overview")
    assert page.url.endswith("#status")

    table = page.query_selector("section#status table.sortable")
    rows = lambda: [r.inner_text() for r in table.query_selector_all("tbody tr") if r.is_visible()]  # noqa: E731
    before = rows()
    assert len(before) > 1
    filt = page.query_selector("section#status input.filter")
    filt.fill("MEME")
    assert rows() and all("MEME" in r for r in rows())
    filt.fill("")
    table.query_selector("th").click()
    assert sorted(rows()) == sorted(before)
    assert errors == []
    page.close()

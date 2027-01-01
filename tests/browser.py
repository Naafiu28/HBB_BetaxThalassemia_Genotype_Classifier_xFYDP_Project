"""The page in a real browser: python tests/browser.py http://localhost:8000"""

import json
import sys
from pathlib import Path

from playwright.sync_api import expect, sync_playwright

ROOT = Path(__file__).resolve().parent.parent
URL = sys.argv[1] if len(sys.argv) > 1 else "http://localhost:8000"
ORIGIN = "/".join(URL.split("/")[:3])
CHROME = sys.argv[2] if len(sys.argv) > 2 else None
expect.set_options(timeout=15_000)
REPORT = json.loads((ROOT / "results" / "report.json").read_text(encoding="utf-8"))
EXAMPLES = json.loads((ROOT / "web" / "data" / "examples.json").read_text(encoding="utf-8"))["examples"]


def the_examples(page) -> None:
    label, note = page.locator(".label"), page.locator(".note")
    expect(label).to_have_text("Nothing to read yet")
    for name, says in (("A healthy pair", "Normal"), ("One broken copy", "Carrier"), ("Both copies broken", "Affected")):
        page.get_by_role("button", name=name).click()
        expect(label).to_have_text(says)
        expect(page.locator(".ribbon")).to_have_count(2)
        if says != "Normal":
            assert page.locator(".hits .what").count() == (2 if says == "Affected" else 1)
            assert page.locator(".letters .pathogenic").count() >= 1
    page.get_by_role("button", name="Just the reference").click()
    expect(label).to_have_text("Normal")
    expect(note).to_contain_text("No change known")
    assert page.locator(".letters b").count() == 0


def typing(page) -> None:
    label, box = page.locator(".label"), page.get_by_label("Paste one or two sequences")
    box.fill("ACGT" * 40)
    expect(label).to_have_text("That cannot be read")
    expect(page.locator(".note")).to_contain_text("letters")
    box.fill("ACGT hello")
    expect(page.locator(".note")).to_contain_text("not DNA")
    box.fill("")
    expect(label).to_have_text("Nothing to read yet")
    # Plain letters, no FASTA header, and one copy means both copies are the same
    only = EXAMPLES["Both copies broken"].split("\n")[1]
    box.fill(only)
    expect(label).to_have_text("Affected")
    expect(page.locator(".ribbon")).to_have_count(2)


def the_numbers(page) -> None:
    best = page.locator(".bar.best")
    expect(best).to_contain_text("Reading and looking up")
    expect(best).to_contain_text(f"{REPORT['lookup']['test_rows']['macro_f1']:.2f}")
    assert page.locator(".bar").count() == 1 + len(REPORT["models"])
    known = json.loads((ROOT / "web" / "data" / "clinvar.json").read_text(encoding="utf-8"))["rows"]
    expect(page.locator(".counts")).to_contain_text(str(sum(row[3] for row in known)))


def the_slider(page) -> None:
    slider = page.locator("#shift")
    page.locator(".strip").scroll_into_view_if_needed()
    written = page.locator(".written")
    slider.fill("0")
    expect(page.locator(".found")).to_contain_text("As far left as it will go")
    left = written.inner_text()
    slider.fill("6")
    assert written.inner_text() != left
    expect(page.locator(".found")).to_contain_text("Only the writing differs")


with sync_playwright() as play:
    browser = play.chromium.launch(executable_path=CHROME, args=["--no-sandbox"])
    for name, size in (("desktop", (1360, 900)), ("phone", (390, 844))):
        for journey in (the_examples, typing, the_numbers, the_slider):
            page = browser.new_page(viewport={"width": size[0], "height": size[1]})
            problems = []
            page.on("console", lambda message, into=problems: into.append(message.text) if message.type == "error" else None)
            page.on("pageerror", lambda error, into=problems: into.append(str(error)))
            page.on("request", lambda request, into=problems: into.append(f"went to {request.url}") if not request.url.startswith((ORIGIN, "blob:", "data:")) else None)
            page.goto(URL)
            page.wait_for_selector("html[data-ready]")
            journey(page)
            wide = page.evaluate("document.documentElement.scrollWidth - innerWidth")
            assert wide <= 0, f"{wide} pixels too wide"
            assert not problems, problems
            print(f"ok  {name}: {journey.__name__.replace('_', ' ')}")
            page.close()
    browser.close()

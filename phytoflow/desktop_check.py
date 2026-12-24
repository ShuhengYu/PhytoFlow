"""Opt-in desktop startup diagnostic. Only fixed actions in an empty local profile."""
from __future__ import annotations

import json
from pathlib import Path
import time
import traceback

from phytoflow import __version__


def run(webview, window, url: str, profile: Path) -> None:
    """Probe the actual platform renderer. A system-browser fallback would invalidate this check."""
    result = {"version": __version__, "native": False}

    def evaluate(expression):
        return window.evaluate_js(
            f"location.origin === {json.dumps(url)} && ({expression})"
        )

    def wait_until(name, expression):
        deadline = time.monotonic() + 60
        while time.monotonic() < deadline:
            if evaluate(expression):
                return
            time.sleep(0.15)
        raise RuntimeError(f"Timed out at {name}")

    def click(selector):
        # SVG branch targets support click events but have no HTMLElement.click method.
        if not evaluate(f"document.querySelector({json.dumps(selector)})?.dispatchEvent("
                        "new MouseEvent('click', {bubbles:true, view:window}))"):
            raise RuntimeError(f"Control unavailable: {selector}")

    def exercise():
        try:
            wait_until("home", "document.querySelectorAll('.ws-topic').length === 3 && !!window.pywebview?.api")
            result["renderer"] = str(getattr(webview, "renderer", "platform"))
            result["desks"] = 3
            click(".ws-topic [data-go=rna_analysis]")
            wait_until("ranked enrichment", """!!document.querySelector('#ra-run')
                && document.querySelectorAll('[data-ra-mode]').length === 3""")
            click("[data-ra-mode=design]")
            wait_until("raw count confirmation", "!!document.querySelector('#ra-raw')")
            click("[data-ra-mode=trends]")
            wait_until("time trends", """document.querySelector('[data-ra-mode=trends]')
                ?.getAttribute('aria-pressed') === 'true'""")
            result["rna_modes"] = 3
            click(".nav-btn[data-view=research]")
            wait_until("assembly panel", "!!document.querySelector('#qc-assembly-pipe .ap-shell > summary')")
            click("#qc-assembly-pipe .ap-shell > summary")
            click("[data-ap-tab=asm_hifi]")
            wait_until("HiFi input", "!!document.querySelector('input[data-ap-role=reads]')")
            click("[data-ap-tab=scripts]")
            wait_until("offline templates", "!!document.querySelector('[data-ap-field=scheduler]')")
            result["assembly_panel"] = True
            click(".nav-btn[data-view=panfamily]")
            wait_until("depth inputs", """!!document.querySelector('[data-dp=panel] [data-dp=batch]')
                && !!document.querySelector('[data-cv=review]')""")
            click("[data-cv=review]")
            wait_until("locus project", """!!document.querySelector('[data-project-wizard] [data-pb=preview]')
                && document.querySelector('[data-task]')?.value === 'absence'""")
            result["locus_project"] = True
            click(".nav-btn[data-view=evolution]")
            wait_until("tree", """document.querySelectorAll('#ex-picture .ex-branch-hit').length === 14
                && document.querySelector('#ex-picture svg').getBoundingClientRect().height > 60
                && !!window.Evolution.inputs.S().atlas""")
            result["branches"] = 14
            result["views"] = evaluate("document.querySelectorAll('.ex-map .ex-menu .ex-btn').length")
            if result["views"] != 24:
                raise RuntimeError("Unexpected view count")
            click("#ex-picture .ex-branch-hit")
            wait_until("selection", """!!document.querySelector('#ex-picture .ex-branch-hit[aria-pressed=true]')""")
            result["branch_selected"] = True
            click(".ex-map [data-chart=dots]")
            wait_until("dot plot", """window.Evolution.inputs.S().view.chart === 'dots'
                && document.querySelector('#ex-picture svg').getBoundingClientRect().width > 100""")
            result["second_view"] = "dots"
            click(".nav-btn[data-view=studio]")
            wait_until("gallery", "document.querySelectorAll('#bc-cards-grid [data-chart-id]').length === 60")
            result["gallery"] = 60
            click("#bc-cards-grid [data-chart-id=pca_score]")
            wait_until("editor", "!!document.querySelector('#bc-intro-file') && !!document.querySelector('#bc-preview-demo')")
            result["editor"] = "pca_score"
            result["native"] = True
        except Exception as exc:
            result["error"] = str(exc)[:200]
            traceback.print_exc()
        finally:
            window.destroy()

    webview.start(exercise)
    with (profile / "desktop_check.json").open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2)
    if not result["native"]:
        raise RuntimeError(f"Native diagnostic failed: {result.get('error', 'closed before completion')}")

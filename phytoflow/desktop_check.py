"""Opt-in desktop startup diagnostic. Only fixed actions in an empty local profile."""
from __future__ import annotations

import json
from pathlib import Path
import threading
import traceback

from phytoflow import __version__


def run(webview, window, url: str, profile: Path, *, check_save: bool = False) -> None:
    """Probe the actual platform renderer. A system-browser fallback would invalidate this check."""
    result = {"version": __version__, "native": False}

    def evaluate(expression):
        return window.evaluate_js(
            f"location.origin === {json.dumps(url)} && ({expression})"
        )

    def asynchronous(script, timeout=65):
        ready, reply = threading.Event(), []

        def receive(value):
            reply.append(value)
            ready.set()

        window.evaluate_js(
            f"location.origin === {json.dumps(url)} ? ({script}) : Promise.resolve(false)", callback=receive
        )
        if not ready.wait(timeout):
            raise RuntimeError("No native renderer response")
        return reply[0]

    def wait_until(name, expression):
        if evaluate(expression):
            return
        watch = """new Promise(resolve => {
            const finish = ok => {
                clearTimeout(limit);
                observer.disconnect();
                window.removeEventListener('pywebviewready', check);
                resolve(ok);
            };
            const check = () => { if (CONDITION) finish(true); };
            const limit = setTimeout(() => finish(false), 60000);
            const observer = new MutationObserver(check);
            observer.observe(document, {childList:true, attributes:true, subtree:true, characterData:true});
            window.addEventListener('pywebviewready', check);
            check();
        })"""
        if asynchronous(watch.replace("CONDITION", expression)) is not True:
            raise RuntimeError(f"Timed out at {name}")

    def save_demo():
        # Fixed, local demo only. The OS dialog still requires an explicit destination.
        reply = asynchronous("""(async () => {
            const post = async (path, payload) => {
                const svg = typeof payload === "string";
                const response = await fetch("/api/panel-composer/" + path, {
                    method:"POST", cache:"no-store",
                    headers:{"Content-Type":svg ? "image/svg+xml" : "application/json",
                         "X-PhytoFlow-Token":document.querySelector('meta[name=phytoflow-token]').content},
                    body:svg ? payload : JSON.stringify(payload)
                });
                if (!response.ok) throw Error(path + " " + response.status);
                return response.json();
            };
            const panels = [];
            for (const col of [0,1]) {
                const asset = await post("sources/svg",
                    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 120 70">' +
                    '<circle cx="' + (35 + 50*col) + '" cy="35" r="18" fill="#166047"/></svg>');
                panels.push({panel_id:"p"+(col+1), source_id:asset.source_id, row:0, col});
            }
            const p = await post("preview", {
                format:"phytoflow.composer/1", revision:1,
                page:{preset:"double", width_mm:180, height_mm:90, max_height_mm:230},
                grid:{rows:1,cols:2,row_weights:[1],col_weights:[1,1],gap_x_mm:4,gap_y_mm:4,margins_mm:[5,5,5,5]},
                labels:{font_family:"DejaVu Sans",size_pt:8,weight:"bold",align:"left",band_mm:5}, panels
            });
            const file = await post("export", {
                preview_id:p.preview_id, recipe_sha256:p.recipe_sha256, revision:p.revision, format:"svg",
                acknowledged:p.audit.filter(a => a.severity === "warning").map(a => a.warning_id)
            });
            const saved = await window.pywebview.api.save_chart(file.render_id, "svg");
            return saved ? file.sha256 : "cancelled";
        })().catch(e => String(e))""", timeout=120)
        if not isinstance(reply, str) or len(reply) != 64 or not all(c in "0123456789abcdef" for c in reply):
            raise RuntimeError(f"Native demo save failed: {str(reply)[:100]}")
        return reply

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
            click(".nav-btn[data-view=pan]")
            wait_until("pan tabs", "!!document.querySelector('#view-research [data-tab=pan_prep]')")
            click("#view-research [data-tab=pan_prep]")
            wait_until("material inputs", "!!document.querySelector('.pan-prep [data-name=species]')")
            result["pan_preparation"] = True
            click("#view-research [data-tab=syri_pair]")
            wait_until("chromosome inputs", "!!document.querySelector('[data-slot=pairs]')")
            result["syri_pair"] = True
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
            click("#bc-composer-open")
            wait_until("composer", "!!document.querySelector('#pf-panel-composer[open] #pc-grid')")
            click("#pc-close")
            wait_until("close composer", "!document.querySelector('#pf-panel-composer[open]')")
            result["panel_composer"] = True
            click("#bc-cards-grid [data-chart-id=pca_score]")
            wait_until("editor", "!!document.querySelector('#bc-intro-file') && !!document.querySelector('#bc-preview-demo')")
            result["editor"] = "pca_score"
            wait_until("chart registration", "document.querySelector('#bc-composer-add')?.disabled === true")
            if check_save:
                result["saved_sha256"] = save_demo()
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

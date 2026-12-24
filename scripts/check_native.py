"""Exercise the real pywebview UI. Does not accept a browser fallback as a native pass."""
from concurrent.futures import Future, TimeoutError as FutureTimeout
import ctypes
import faulthandler
import importlib.metadata
import io
import json
import os
from pathlib import Path
import platform
from queue import Empty, Queue
from threading import Event
import sys
import time
import traceback
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from phytoflow import main, __version__
from scripts.native_inputs import open_fixture, panfamily, start_matrix
import webview

receipt = {"platform":platform.platform(),"arch":platform.machine(),"version":__version__,
           "frozen":bool(getattr(sys,'frozen',False)),
           "pywebview":importlib.metadata.version("pywebview")}
record = Path('native-results.json').resolve()
# Optional GTK regression. Hold the last reply until a close attempt, after
# the actual file write, without holding a file handle or blocking GTK.
OVERLAP = sys.platform.startswith("linux") and os.getenv("PHYTOFLOW_NATIVE_CLOSE_PROBE") == "1"
close_seen = Event()
release_seen = Event()
close_events = []


def save():
    record.write_text(json.dumps(receipt, indent=2)+'\n', encoding='utf8')
    print(ascii(receipt), flush=True)


def _gtk_poll(glib, inspect_panel, timeout=1):
    """Cancel an unclaimed UI poll before permitting the next attempt.

    A delayed idle callback must never dismiss a later dialog. Once a poll has
    begun, wait for its result instead of scheduling another native response.
    """
    result = Future()

    def run():
        if not result.set_running_or_notify_cancel():
            return False
        try:
            found = inspect_panel()
        except Exception as error:
            result.set_exception(error)
        else:
            result.set_result(found)
        return False

    glib.idle_add(run, priority=glib.PRIORITY_DEFAULT)
    try:
        return result.result(timeout=timeout)
    except FutureTimeout:
        if result.cancel():
            return False
        # Already dispatched (or just finished). Propagate its actual result,
        # including any exception raised on the main thread.
        return result.result(timeout=10)


def close_panel(target=None):
    # Only handle a panel belonging to this process.
    if sys.platform == "win32":
        from ctypes import wintypes as wt
        user = ctypes.windll.user32
        found = []
        @ctypes.WINFUNCTYPE(wt.BOOL,wt.HWND,wt.LPARAM)
        def visit(hwnd, _):
            pid = wt.DWORD()
            user.GetWindowThreadProcessId(wt.HWND(hwnd), ctypes.byref(pid))
            if pid.value == os.getpid() and user.IsWindowVisible(wt.HWND(hwnd)):
                name = ctypes.create_unicode_buffer(256)
                user.GetClassNameW(wt.HWND(hwnd), name, 256)
                if name.value == '#32770':
                    if target is None:
                        user.PostMessageW(wt.HWND(hwnd), 0x10, 0, 0)
                    elif not user.IsWindowEnabled(wt.HWND(hwnd)):
                        return True
                    elif target.is_dir() or not target.exists():
                        # The dialog was opened at the fixture folder with a default save name.
                        user.GetDlgItem.restype = wt.HWND
                        accept = user.GetDlgItem(wt.HWND(hwnd), 1)
                        if not accept or not user.IsWindowEnabled(wt.HWND(accept)):
                            return True
                        user.PostMessageW(wt.HWND(hwnd),0x111,1,0)
                    else:
                        edits=[]
                        @ctypes.WINFUNCTYPE(wt.BOOL,wt.HWND,wt.LPARAM)
                        def child(handle, _):
                            klass=ctypes.create_unicode_buffer(80)
                            user.GetClassNameW(wt.HWND(handle),klass,80)
                            if klass.value=='Edit' and user.IsWindowVisible(wt.HWND(handle)):
                                edits.append(handle)
                            return True
                        user.EnumChildWindows(wt.HWND(hwnd),child,0)
                        if not edits:
                            return True
                        user.SendMessageW(wt.HWND(edits[-1]),12,0,ctypes.c_wchar_p(str(target)))
                        user.PostMessageW(wt.HWND(hwnd),0x111,1,0)
                    found.append(name.value)
            return True
        user.EnumWindows(visit,0)
        return bool(found)
    if sys.platform == "darwin":
        import AppKit
        app = AppKit.NSApplication.sharedApplication()
        panel = app.modalWindow()
        if panel is not None and panel.isKindOfClass_(AppKit.NSSavePanel):
            if target is None:
                panel.performSelectorOnMainThread_withObject_waitUntilDone_('cancel:',None,False)
            else:
                # The macOS picker is hosted by a system service. Exercise it
                # only on a disposable GUI runner with our modal in front.
                if os.getenv('GITHUB_ACTIONS')!='true':
                    raise RuntimeError('macOS file selection requires a dedicated CI runner')
                import Quartz
                if not Quartz.CGPreflightPostEventAccess():
                    raise RuntimeError('Runner does not grant UI event permission')
                opening = panel.isKindOfClass_(AppKit.NSOpenPanel)
                def focused():
                    return app.isActive() and app.modalWindow()==panel and panel.isKeyWindow()
                def key(code,flags=0):
                    # Go to Folder can take key focus inside the same Open panel.
                    if not app.isActive() or app.modalWindow()!=panel or (not opening and not focused()):
                        return False
                    for down in (True,False):
                        event=Quartz.CGEventCreateKeyboardEvent(None,code,down)
                        Quartz.CGEventSetFlags(event,flags)
                        Quartz.CGEventPost(Quartz.kCGHIDEventTap,event)
                    time.sleep(1)
                    return True
                if not focused():
                    return False
                if not opening:
                    # A hosted Save As panel can become key while its default name
                    # and button are still loading. Only accept our named fixture.
                    def ready():
                        return focused() and str(panel.nameFieldStringValue()) in (target.name, target.stem)
                    if not ready():
                        return False
                    time.sleep(1.25)
                    if not ready() or not key(36):
                        return False
                    receipt.setdefault('mac_save_presses', {})[target.name] = 1
                    # Never send another Return to a new panel or a confirmation.
                    for _ in range(12):
                        if not ready():
                            return True
                        time.sleep(.25)
                    if ready() and key(36):
                        receipt['mac_save_presses'][target.name] = 2
                    return True
                if target.is_file():
                    # Use Go to Folder on the hosted runner. Unlike a down-arrow,
                    # this does not depend on the current Finder view or focus.
                    board=AppKit.NSPasteboard.generalPasteboard()
                    board.clearContents()
                    board.setString_forType_(str(target),AppKit.NSPasteboardTypeString)
                    key(5,Quartz.kCGEventFlagMaskCommand | Quartz.kCGEventFlagMaskShift)
                    key(9,Quartz.kCGEventFlagMaskCommand)
                    key(36)
                    board.clearContents()
                return key(36)
            return True
        return False
    from gi.repository import Gtk, GLib

    def inspect_panel():
        for panel in Gtk.Window.list_toplevels():
            if isinstance(panel,Gtk.FileChooserDialog) and panel.is_visible():
                if target is None:
                    panel.response(Gtk.ResponseType.CANCEL)
                else:
                    if panel.get_action()==Gtk.FileChooserAction.SAVE:
                        panel.set_current_folder(str(target.parent))
                        panel.set_current_name(target.name)
                    else:
                        panel.set_filename(str(target))
                    GLib.timeout_add(600,lambda current=panel:current.response(Gtk.ResponseType.OK))
                return True
        return False

    return _gtk_poll(GLib, inspect_panel)


def wait(fn,timeout=30):
    end=time.monotonic()+timeout
    while time.monotonic()<end:
        value=fn()
        if value:
            return value
        time.sleep(.25)
    raise TimeoutError("Timed out waiting for "+str(fn))


def exercise():
    w=webview.windows[0]
    js=w.evaluate_js
    # Windows may create and delete a zero-byte probe during Save As. Reading it
    # before the dialog returns can itself block the rename. Observe completion
    # of the real bridge operation before opening any of the result files.
    original_save = main._save_chart
    saves = Queue()
    armed = Event()
    if OVERLAP:
        def observe_close():
            close_events.append(time.monotonic())
            close_seen.set()

        w.events.closing += observe_close

    def observe_save(*args, **kwargs):
        try:
            ok = original_save(*args, **kwargs)
        except Exception as exc:
            saves.put(exc)
            raise
        saves.put(ok)
        if armed.is_set() and close_seen.wait(25):
            release_seen.set()
        return ok
    completed_saves=[]
    def check_save(file, expected=True):
        try:
            outcome = saves.get(timeout=20)
        except Empty:
            raise TimeoutError(f"No native save result for {file.name}") from None
        if isinstance(outcome, Exception):
            raise outcome
        assert outcome is expected, (file.name, outcome)
        assert file.is_file() is expected, (file.name, "unexpected file state")
        completed_saves.append(file.suffix)
    main._save_chart = observe_save
    try:
        wait(lambda:js("!!(document.querySelector('#btn-run-job') && window.pywebview && window.pywebview.api.pick_file)"))
        receipt['native']=str(webview.renderer)
        receipt['storage']=js("(()=>{try{return window.localStorage?'available':'absent'}catch{return 'blocked'}})()")
        receipt['window']=list(w.get_size()) if hasattr(w,'get_size') else [w.width,w.height]
        save()
        for method in ('pick_file','pick_directory'):
            js("window.testReturn=null;window.pywebview.api."+method+"().then(v=>window.testReturn=v);true")
            wait(close_panel,20)
            wait(lambda:js("window.testReturn===''"),10)
            receipt[method+'_cancelled']=True
            save()
        wait(lambda:js("document.getElementById('health-pill').dataset.online==='yes'"))
        legacy = Path(os.environ["PHYTOFLOW_DATA_DIR"]) / "legacy"
        js("document.querySelector('.nav-btn[data-view=jobs]').click()")
        wait(lambda:js("document.querySelectorAll('.job-item .status-pill.completed').length===2"))
        js("document.querySelector('.job-item').click()")
        wait(lambda:js("!!document.querySelector('#detail-steps')?.innerText.trim()"))
        receipt["family_history"]=True
        js("document.querySelector('.nav-btn[data-view=rnaseq]').click()")
        start_matrix(js,legacy)
        wait(lambda:js("document.querySelectorAll('.job-item .status-pill.completed').length===3"),70)
        receipt["rnaseq"]=True
        js('''window.pfProbe=null;api("/api/comparative/jobs",{
          method:"POST",body:JSON.stringify({task:"preflight",backend:"native"})
        }).then(async a=>{
          while(true){
            const r=await api("/api/comparative/jobs/"+a.key);
            if(!["running","queued"].includes(r.status)){window.pfProbe=r;return;}
            await new Promise(resolve=>setTimeout(resolve,250));
          }
        });true''')
        wait(lambda:js("!!window.pfProbe"),30)
        assert js("""window.pfProbe.status==='complete' &&
            Object.keys(window.pfProbe.preflight.tools).length===25 &&
            ['tblastn','miniprot','samtools','bedtools','mosdepth','quast','busco','liftoff','minimap2','hifiasm']
                .every(k=>!!window.pfProbe.preflight.tools[k])""")
        receipt["native_preflight"]=True
        save()
        directory=Path(os.environ["PHYTOFLOW_DATA_DIR"]).resolve()/'校验 example'
        directory.mkdir()
        fixture=directory/'sample 01.tsv'
        fixture.write_text('id\tvalue\nA\t12\n',encoding='utf-8')
        # Start at the fixture folder, leaving the panel and its return value native.
        original_dialog=w.create_file_dialog
        w.create_file_dialog=lambda kind:original_dialog(kind,directory=str(directory))
        for method,path in [('pick_directory',directory),('pick_file',fixture)]:
            print('Selecting',method,flush=True)
            js("window.testReturn=null;window.pywebview.api."+method+"().then(v=>window.testReturn=v).catch(e=>window.testReturn='Error '+String(e));true")
            time.sleep(1.5)
            try:
                wait(lambda:close_panel(path),10)
                wait(lambda:js("window.testReturn!==null"),7)
                selected=js("window.testReturn")
                print(method,ascii(selected),flush=True)
                receipt[method+'_selected']=bool(selected and Path(selected).resolve()==path)
            except TimeoutError:
                print('No return value. Cancelling panel:',close_panel(),flush=True)
                wait(lambda:js("window.testReturn!==null"),7)
                receipt[method+'_selected']=False
            save()
        w.create_file_dialog=original_dialog
        js("document.querySelector('[data-view=\"studio\"]').click()")
        wait(lambda:js("!!document.querySelector('[data-chart-id=\"volcano_plot\"]')"))
        js("document.querySelector('[data-chart-id=\"volcano_plot\"]').click()")
        wait(lambda:js("!!document.getElementById('bc-preview-demo')"))
        js("document.getElementById('bc-preview-demo').click()")
        wait(lambda:js("!!(document.getElementById('bc-dl-zip').href && document.getElementById('bc-canvas-img').naturalWidth)"))
        receipt['chart_preview']=True
        save()
        # Keep the default export filename but start in an empty test directory.
        def save_in_fixture(kind, directory, save_filename):
            result = original_dialog(kind, directory=str(fixture.parent),save_filename=save_filename)
            if result:
                actual = Path(result if isinstance(result, str) else result[0])
                if actual.resolve() != (fixture.parent / save_filename).resolve():
                    raise AssertionError(f"Unexpected destination for {save_filename}")
            return result
        w.create_file_dialog=save_in_fixture
        path=directory/'volcano_plot_reproducible_bundle.zip'
        assert not path.exists()
        assert js("!!window.pywebview.api.save_chart")
        js("setTimeout(()=>document.getElementById('bc-dl-zip').click(),100);true")
        wait(close_panel,15)
        check_save(path, False)
        time.sleep(.5)  # Allow the JS promise to release the button.
        receipt['save_cancelled']=True
        save()
        js("setTimeout(()=>document.getElementById('bc-dl-zip').click(),100);true")
        time.sleep(2)
        wait(lambda:close_panel(path),15)
        receipt['save_dialog']=True
        save()
        from zipfile import is_zipfile
        check_save(path)
        assert is_zipfile(path)
        w.create_file_dialog=original_dialog
        with ZipFile(path) as archive:
            assert archive.testzip() is None
            assert all(archive.getinfo(f).file_size>0 for f in [
                'runtime/phytoflow/charts/engine.py','requirements.txt','README.txt',
                'volcano_plot.svg','volcano_plot.png','volcano_plot.pdf'])
        receipt['chart_files']=True
        receipt['native_download']=True
        if os.getenv('GITHUB_ACTIONS')=='true':
            import shutil
            shutil.copyfile(path, 'demo-chart.zip')
        previous_table = js("document.getElementById('bc-dl-table').getAttribute('href')")
        js("document.getElementById('bc-btn-back').click()")
        js("document.querySelector('[data-chart-id=\"network_venn\"]').click()")
        wait(lambda:js("!!document.getElementById('bc-preview-demo')"))
        js("document.getElementById('bc-preview-demo').click()")
        wait(lambda:js("(()=>{const el=document.getElementById('bc-dl-table');return !el.hidden && "
                       "!!el.getAttribute('href') && el.getAttribute('href')!=="+json.dumps(previous_table)+"})()"),30)
        table=directory/'network_venn_plot_data.tsv'
        w.create_file_dialog=save_in_fixture
        js("setTimeout(()=>document.getElementById('bc-dl-table').click(),100);true")
        time.sleep(1.5)
        wait(lambda:close_panel(table),15)
        check_save(table)
        content = table.read_bytes()
        w.create_file_dialog=original_dialog
        import csv
        with io.StringIO(content.decode('utf-8-sig'), newline='') as stream:
            rows=list(csv.DictReader(stream, delimiter='\t'))
        assert len(rows)==154 and sum(row['set_count']=='3' for row in rows)==5
        receipt['native_table']=True
        js("document.querySelector('[data-view=\"evidence\"]').click()")
        wait(lambda: js("!!document.getElementById('ev-archive')"))
        open_fixture(js,legacy,"PhytoFlow_Evidence.zip","ev-archive")
        wait(lambda: js("document.getElementById('ev-count')?.textContent==='36 / 36'"))
        js("document.querySelector('#view-evidence [data-subset=\"omitted\"]').click()")
        wait(lambda: js("document.getElementById('ev-count')?.textContent==='4 / 36'"))
        js("document.querySelector('#ev-table [data-mark]').click()")
        js("document.getElementById('ev-candidates').click()")
        wait(lambda: js("document.getElementById('ev-count')?.textContent==='1 / 36'"))
        project=directory/'PhytoFlow_Evidence.zip'
        w.create_file_dialog=save_in_fixture
        js("setTimeout(()=>document.querySelector('#view-evidence [data-export=\"zip\"]').click(),100);true")
        time.sleep(2)
        wait(lambda:close_panel(project),25)
        check_save(project)
        assert is_zipfile(project)
        w.create_file_dialog=original_dialog
        with ZipFile(project) as archive:
            assert archive.testzip() is None
            assert len(json.loads(archive.read('workspace.json'))["notes"])==1
            assert json.loads(archive.read('summary.json'))["shared"]==8
            assert archive.read('Membership.pdf').startswith(b"%PDF")
            assert all(archive.getinfo(name).file_size for name in ('report.html','candidates.tsv','evidence.tsv','inputs/fit_1.tsv'))
        receipt['native_evidence_project']=True
        if os.getenv('GITHUB_ACTIONS')=='true':
            shutil.copyfile(project, 'demo-evidence.zip')
        save()
        wait(lambda: js("document.getElementById('view-evidence').getAttribute('aria-busy')==='false'"))
        js("document.querySelector('#view-evidence [data-chart=\"radial_heatmap\"]').click()")
        wait(lambda:js("!!document.querySelector('#bc-reopen-note button') && !!document.getElementById('bc-dl-table').getAttribute('href')"))
        js("document.querySelector('#bc-reopen-note button').click()")
        wait(lambda: js("document.getElementById('view-evidence').classList.contains('active') && document.getElementById('ev-count').textContent==='1 / 36'"))
        receipt['native_evidence_chart']=True
        save()

        # Exercise the same native bridge for a research ZIP and a two-panel book.
        js("document.getElementById('pf-capacity').click()")
        wait(lambda:js("!!document.querySelector('#hp[open] #hp-this .hp-verdict')"))
        js("document.querySelector('#hp [data-close]').click()")
        receipt['native_capacity']=True
        panfamily(js,legacy)
        wait(lambda:js("!!document.querySelector('#rs-output svg') && !document.getElementById('rs-zip').disabled"))
        js("document.getElementById('rs-add').click()")
        wait(lambda:js("document.querySelector('#pf-basket b').textContent==='1'"))
        example=directory/'PhytoFlow_panfamily_demo.zip'
        w.create_file_dialog=save_in_fixture
        js("setTimeout(()=>document.getElementById('rs-zip').click(),100);true")
        time.sleep(1.6)
        wait(lambda:close_panel(example),25)
        check_save(example)
        w.create_file_dialog=original_dialog
        with ZipFile(example) as archive:
            assert archive.testzip() is None
            inputs=json.loads(archive.read('inputs.json'))
            assert inputs['synthetic'] and inputs['analysis']=='panfamily'
        receipt['native_panfamily']=True
        js("document.querySelector('.nav-btn[data-view=rnaseq]').click()")
        js("document.querySelector('#tabs-rnaseq [data-study=network]').click()")
        wait(lambda:js("!!document.getElementById('wc-example')"))
        open_fixture(js,legacy,"fit.zip","fit")
        wait(lambda:js("!!document.querySelector('#wf-figure svg') && !!document.getElementById('wf-add')"))
        js("document.querySelector('.wf-drill').open=true;document.querySelector('[data-wf-gene]').click()")
        wait(lambda:js("document.querySelectorAll('#gp-chart [data-gp-point]').length===24"),30)
        js("document.getElementById('gp-groups').click()")
        assert js("document.getElementById('gp-groups').getAttribute('aria-pressed')==='true'")
        assert js("document.querySelectorAll('#gp-neighbors button').length>0")
        js("document.getElementById('gp').close()")
        receipt['native_gene_profile']=True
        # The aggregate cutoff report must also work through the native save bridge.
        js("document.querySelector('[data-wf=sensitivity]').click()")
        wait(lambda:js("document.getElementById('wf-all')?.textContent==='90 / 160'"))
        js("document.querySelector('[data-wf-level=\"0.95\"]').click()")
        assert js("document.getElementById('wf-here').textContent==='11 / 45' && document.getElementById('wf-all').textContent==='18 / 160'")
        cutoff_html=directory/'PhytoFlow_Candidate_Cutoffs.html'
        w.create_file_dialog=save_in_fixture
        js("setTimeout(()=>document.getElementById('wf-share').click(),100);true")
        time.sleep(1.6)
        wait(lambda:close_panel(cutoff_html),25)
        check_save(cutoff_html)
        w.create_file_dialog=original_dialog
        content=cutoff_html.read_text(encoding="utf-8")
        assert '<td>0.95</td><td>11</td><td>18</td>' in content
        assert '<script' not in content and 'Demo093' not in content
        js("document.getElementById('wf-reference').click()")
        assert js("document.getElementById('wf-all').textContent==='90 / 160'")
        js("document.querySelector('[data-wf=matrix]').click()")
        receipt['native_cutoffs']=True
        js("document.getElementById('wf-add').click()")
        wait(lambda:js("document.querySelector('#pf-basket b').textContent==='2'"))
        receipt['native_fit_example']=True
        js("document.getElementById('pf-basket').click()")
        js("document.getElementById('book-brief').click()")
        wait(lambda:js("document.querySelectorAll('#br-paper img').length===3"))
        js("document.getElementById('br-apply').click()")
        # Rehearsal and slide editing work even on WebViews without a recorder.
        js("document.getElementById('book-film').click()")
        wait(lambda:js("!!document.querySelector('#bk-frame[aria-label]') && document.querySelectorAll('#bk-jump button').length===2"))
        js("document.querySelector('#bk-jump button').click()")
        js("(()=>{const q=document.getElementById('bk-talk');q.value='Preview A & B';q.dispatchEvent(new Event('input'));return true;})()")
        wait(lambda:js("document.getElementById('bk-frame').getAttribute('aria-label')?.includes('Preview A & B')"))
        js("document.getElementById('bk-forward').click()")
        wait(lambda:js("document.getElementById('bk-frame').getAttribute('aria-label')?.startsWith('B ·')"))
        assert js("document.getElementById('bk-talk').value===''")
        receipt['recorder_advertised']=bool(js("!!document.getElementById('bk-record')"))
        js("document.getElementById('bk-movie').close()")
        wait(lambda:js("!document.getElementById('bk-movie')"))
        js("document.getElementById('book-store').click()")
        wait(lambda:js("document.getElementById('book-saved').textContent.includes('1') && !document.getElementById('book-store').disabled"))
        js("document.getElementById('book-drafts').click()")
        wait(lambda:js("!!document.querySelector('#bk-shelf [data-bk-open]')"))
        js("document.querySelector('#bk-shelf [data-bk-open]').click()")
        wait(lambda:js("!document.getElementById('bk-shelf') && document.querySelectorAll('#book-list button').length===2"))
        receipt['native_draft']=True
        figure_book=directory/'PhytoFlow_FigureBook.zip'
        w.create_file_dialog=save_in_fixture
        js("setTimeout(()=>document.getElementById('book-zip').click(),100);true")
        time.sleep(1.8)
        wait(lambda:close_panel(figure_book),25)
        check_save(figure_book)
        w.create_file_dialog=original_dialog
        with ZipFile(figure_book) as archive:
            assert archive.testzip() is None and archive.read('Brief.svg')
            projects=json.loads(archive.read('figure_book.json'))
            assert len(projects["items"])==2 and all(item["demo"] for item in projects["items"])
            assert projects["brief"]["panels"]==[0,1]
            assert projects["items"][0]["talk"]=="Preview A & B" and not projects["items"][1].get("talk")
            assert b"Preview A &amp; B" in archive.read("Slides.html")
            assert b"Preview A &amp; B" not in archive.read("Report.html")
        receipt['native_rehearsal']=True
        receipt['native_book']=True
        save()
        js("document.querySelector('[data-view=\"evolution\"]').click()")
        wait(lambda: js("!!document.getElementById('ex-open')"))
        open_fixture(js,legacy,"PhytoFlow_Evolution.zip","ex-open")
        def evolution_ready():
            return js("document.querySelector('#view-evolution')?.getAttribute('aria-busy')==='false' && !!document.querySelector('#ex-picture svg')")
        wait(evolution_ready)
        assert js("window.Evolution.inputs.S().demo && window.Evolution.inputs.S().charts.includes('locus')")
        js("document.querySelector('#view-evolution [data-ex=\"toggle-in\"]').click()")
        wait(evolution_ready)
        assert js("window.Evolution.inputs.S().branches.filter(x=>x.visible).length") == 10
        js("document.querySelector('#view-evolution [data-ex=\"undo\"]').click()")
        wait(evolution_ready)
        js("document.querySelector('#view-evolution [data-ex=\"contrast\"]').click()")
        wait(evolution_ready)
        assert js("window.Evolution.inputs.V().chart==='contrast'")
        receipt["native_branch_contrast"]=True
        evolution=directory/"PhytoFlow_Evolution.zip"
        if OVERLAP:
            armed.set()
        w.create_file_dialog=save_in_fixture
        js("document.querySelector('#ex-exports').click()")
        wait(lambda:js("!!document.querySelector('#ex-dialog[open] [data-key=\"zip\"]')"))
        js("setTimeout(()=>document.querySelector('#ex-dialog [data-key=\"zip\"]').click(),100);true")
        time.sleep(2)
        wait(lambda:close_panel(evolution),30)
        check_save(evolution)
        w.create_file_dialog=original_dialog
        with ZipFile(evolution) as archive:
            assert archive.testzip() is None
            manifest=json.loads(archive.read("project.json"))
            assert manifest["simulated"] and manifest["view"]["outgroups"]==["Cle","Cpa"]
            assert manifest["view"]["chart"]=="contrast"
            assert archive.read("results/contrast.tsv")
        if os.getenv("GITHUB_ACTIONS")=="true":
            shutil.copyfile(evolution,"demo-evolution.zip")
        receipt["native_evolution_project"]=True
        receipt['save_callbacks']=len(completed_saves)
        assert len(completed_saves)==8
        receipt['passed']=all(receipt.get(key) for key in ('pick_directory_selected','pick_file_selected'))
    except Exception as e:
        close_panel()
        traceback.print_exc()
        for p in Path(os.environ['PHYTOFLOW_DATA_DIR']).glob('jobs/*/job_state.json'):
            state=json.loads(p.read_text(encoding='utf8'))
            print(state['status'],state.get('error',''),flush=True)
        receipt['failure']=str(e)
    finally:
        main._save_chart = original_save
        save()
        w.destroy()


if __name__=='__main__':
    if os.getenv('GITHUB_ACTIONS')=='true':
        faulthandler.dump_traceback_later(240,exit=True)
    real_start=webview.start
    def start():
        real_start(exercise)
    def reject_fallback(*args,**kwargs):
        raise RuntimeError('Native backend unavailable')
    webview.start=start
    main.webbrowser.open=reject_fallback
    history=(Path.cwd() / "build/native-history").resolve()
    if not (history/"legacy/panel.json").is_file():
        raise RuntimeError("First run python tests/prepare_ui_history.py build/native-history --native in a fresh checkout")
    os.environ["PHYTOFLOW_DATA_DIR"]=str(history)
    save()
    main.cli()
    receipt["main_returned"] = True
    if OVERLAP:
        receipt["overlap_released"] = release_seen.wait(5)
        receipt["close_events"] = len(close_events)
        if not (len(close_events) >= 2 and receipt["overlap_released"]):
            receipt["passed"] = False
            receipt["failure"] = "GTK closed with a pending native reply"
    save()
    if not receipt.get("passed"):
        raise SystemExit(1)

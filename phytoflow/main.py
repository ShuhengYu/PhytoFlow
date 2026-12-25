"""PhytoFlow desktop application entrypoint (native OS WebView via pywebview, or --web fallback)."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import secrets
import shutil
import socket
import sys
import tempfile
import threading
import traceback
import webbrowser
from typing import Tuple

import uvicorn

from phytoflow import __app_name__, __version__
from phytoflow.api.app import create_app
from phytoflow.config import get_app_data_dir


class _GtkBridgeClose:
    """Keep the GTK loop available while pywebview delivers a native reply.

    In pywebview 6 a bridge function runs in a one-shot worker. The worker
    still needs a GTK idle callback *after* our function returns to resolve
    its JS promise. Destroying the last window then can strand that worker
    in evaluate_js and prevent process exit. Never join it on the UI thread.
    """

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._pending: set[threading.Thread] = set()
        self._waiting = False
        self._closed = False

    def begin(self) -> bool:
        caller = threading.current_thread()
        with self._lock:
            if self._closed:
                return False
            if caller is not threading.main_thread():
                self._pending = {t for t in self._pending if t.is_alive()}
                self._pending.add(caller)
            return True

    def closing(self, window) -> bool:
        with self._lock:
            if self._closed:
                return True
            active = [t for t in self._pending if t.is_alive()]
            if not active:
                self._closed = True
                return True
            if not self._waiting:
                self._waiting = True
                threading.Thread(
                    target=self._after_reply,
                    args=(window, active),
                    name="PhytoFlow-GTK-close",
                    daemon=True,
                ).start()
        return False  # Cancel only this close request. Keep GTK dispatching events.

    def _after_reply(self, window, active: list[threading.Thread]) -> None:
        for worker in active:
            worker.join()
        with self._lock:
            self._waiting = False
            if self._closed:
                return
        # A second close event checks for any calls that arrived while waiting.
        window.destroy()


def _chosen_path(selection) -> str:
    """Cocoa may provide a single path string. GTK/WebView2 usually return a list or tuple."""
    if not selection:
        return ""
    if isinstance(selection, (tuple, list)):
        selection = selection[0]
    return str(selection) if selection else ""


def _save_chart(window, save_dialog, manager, render_id: str, fmt: str) -> bool:
    """Copy only a registered chart, to the path returned by the native chooser."""
    with manager.borrow_file(render_id, fmt) as src:
        if src is None:
            raise FileNotFoundError("Chart expired. Please render it again.")
        return _save_registered_file(window, save_dialog, src)


def _save_plant_case(window, save_dialog, manager, case_id: str) -> bool:
    """Generate only a trusted, built-in TSV. The user selects the destination."""
    table = manager.case_table(case_id)
    with tempfile.TemporaryDirectory(prefix="phytoflow-case-") as temp:
        src = Path(temp) / table.filename
        src.write_bytes(table.df.to_csv(sep="\t", index=False, lineterminator="\r\n").encode("utf-8-sig"))
        return _save_registered_file(window, save_dialog, src)


def _save_plant_study(window, save_dialog, manager, study: str) -> bool:
    """Validate the project in the catalogue before constructing its export path."""
    data = manager.study_archive(study)
    with tempfile.TemporaryDirectory(prefix="phytoflow-study-") as temp:
        src = Path(temp) / f"PhytoFlow_{study}_inputs.zip"
        src.write_bytes(data)
        return _save_registered_file(window, save_dialog, src)


def _save_registered_file(window, save_dialog, src: Path) -> bool:
    folder = Path.home() / "Downloads"
    selection = window.create_file_dialog(
        save_dialog, directory=str(folder if folder.is_dir() else Path.home()), save_filename=src.name
    )
    filename = _chosen_path(selection)
    if not filename:
        return False
    dest = Path(filename)
    if dest.exists() and dest.resolve() == src.resolve():
        return True
    # GTK does not consistently ask about overwrites in pywebview.
    if dest.exists() and sys.platform.startswith("linux") and not window.create_confirmation_dialog(
        "PhytoFlow", f"替换已有文件？ / Replace existing file?\n{dest.name}"
    ):
        return False
    tmp = tempfile.NamedTemporaryFile(dir=dest.parent, delete=False)
    try:
        with tmp, src.open("rb") as stream:
            shutil.copyfileobj(stream, tmp)
        Path(tmp.name).replace(dest)
    finally:
        Path(tmp.name).unlink(missing_ok=True)
    return True


def _ensure_stdio() -> None:
    """Guard against sys.stdout/sys.stderr being None under Windows pythonw.exe or PyInstaller --noconsole."""
    if sys.stdout is None or sys.stderr is None:
        log_file = get_app_data_dir() / "startup.log"
        log_file.parent.mkdir(parents=True, exist_ok=True)
        fh = log_file.open("a", encoding="utf-8", buffering=1)
        if sys.stdout is None:
            sys.stdout = fh  # type: ignore[assignment]
        if sys.stderr is None:
            sys.stderr = fh  # type: ignore[assignment]


def _bind_loopback_socket(preferred: int = 18765, requested: int = 0) -> Tuple[socket.socket, int]:
    """Bind and retain a dedicated 127.0.0.1 socket so another process cannot race between pick and listen."""
    candidates = [requested] if requested > 0 else [preferred, 0]
    last_err: Exception | None = None
    for port in candidates:
        sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        try:
            if sys.platform != "win32":
                sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            sock.bind(("127.0.0.1", port))
            sock.listen(128)
            return sock, int(sock.getsockname()[1])
        except OSError as exc:
            sock.close()
            last_err = exc
    raise RuntimeError(f"Failed to bind loopback socket on 127.0.0.1: {last_err}")


def _start_api_server(
    sock: socket.socket, port: int, api_token: str
) -> Tuple[uvicorn.Server, threading.Thread]:
    app = create_app(api_token=api_token)
    # log_config=None avoids uvicorn calling sys.stdout.isatty() under pythonw / GUI bundles
    config = uvicorn.Config(app, host="127.0.0.1", port=port, log_level="warning", log_config=None)
    ready = threading.Event()

    class LocalServer(uvicorn.Server):
        async def startup(self, sockets=None):
            await super().startup(sockets=sockets)
            ready.set()

    server = LocalServer(config)

    def serve():
        try:
            server.run(sockets=[sock])
        finally:
            ready.set()  # A startup exception must also release the launcher.

    t = threading.Thread(target=serve, daemon=True)
    t.start()
    if not ready.wait(15.0) or not server.started or not t.is_alive():
        server.should_exit = True
        t.join(timeout=2.0)
        sock.close()
        raise RuntimeError(f"PhytoFlow local API server failed to start on 127.0.0.1:{port} within 15s.")
    return server, t


def cli() -> None:
    # Windowed builds create startup.log when wiring stderr. Check emptiness before that first write.
    empty_profile = ("--check-window" in sys.argv[1:] and bool(os.environ.get("PHYTOFLOW_DATA_DIR"))
                     and not any(get_app_data_dir().iterdir()))
    _ensure_stdio()
    parser = argparse.ArgumentParser(description=f"{__app_name__} v{__version__} — Plant Multi-Omics Desktop Workbench")
    parser.add_argument("--web", action="store_true", help="Launch in system browser instead of native desktop window.")
    parser.add_argument("--no-browser", action="store_true", help="Used with --web to start API only without opening browser.")
    parser.add_argument("--port", type=int, default=0, help="Local API port (0 = auto-pick free port).")
    parser.add_argument("--check-window", action="store_true",
                        help="Verify the native window in a new, empty PHYTOFLOW_DATA_DIR, then exit.")
    parser.add_argument("--check-save", action="store_true",
                        help="With --check-window, also open a native Save As dialog for a demo plate.")
    parser.add_argument("--ready-port", type=int, default=0, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.check_save and not args.check_window:
        parser.error("--check-save requires --check-window.")
    if args.ready_port and not (args.web and args.no_browser and 1024 <= args.ready_port <= 65535):
        parser.error("--ready-port requires --web --no-browser and a non-privileged loopback port.")
    if args.check_window:
        if args.web or args.no_browser or not empty_profile:
            parser.error("--check-window requires an empty dedicated PHYTOFLOW_DATA_DIR and native mode.")

    sock, port = _bind_loopback_socket(requested=args.port)
    api_token = secrets.token_urlsafe(32)
    url = f"http://127.0.0.1:{port}"
    server, server_thread = _start_api_server(sock, port, api_token)

    try:
        if args.web:
            if args.ready_port:
                with socket.create_connection(("127.0.0.1", args.ready_port), timeout=5.0) as ack:
                    ack.sendall(b"ready")
            print(f"[{__app_name__} v{__version__}] Running in web mode at {url}", flush=True)
            if not args.no_browser:
                webbrowser.open(url)
            try:
                server_thread.join()
            except KeyboardInterrupt:
                pass
            return

        try:
            import webview  # type: ignore

            # Allow native downloads for ordinary links such as templates.
            webview.settings["ALLOW_DOWNLOADS"] = True
            dialog = getattr(webview, "FileDialog", None)

            guard = _GtkBridgeClose()

            def begin_dialog() -> bool:
                if not sys.platform.startswith("linux") or getattr(webview, "renderer", "") != "gtkwebkit2":
                    return True
                return guard.begin()

            class DesktopBridge:
                """Native OS file/folder dialog helpers exposed to frontend via window.pywebview.api."""

                def pick_file(self) -> str:
                    if not begin_dialog():
                        return ""
                    win = webview.windows[0]
                    res = win.create_file_dialog(dialog.OPEN if dialog else webview.OPEN_DIALOG)
                    return _chosen_path(res)

                def pick_directory(self) -> str:
                    if not begin_dialog():
                        return ""
                    win = webview.windows[0]
                    res = win.create_file_dialog(dialog.FOLDER if dialog else webview.FOLDER_DIALOG)
                    return _chosen_path(res)

                def save_chart(self, render_id: str, fmt: str) -> bool:
                    if not begin_dialog():
                        return False
                    return _save_chart(
                        webview.windows[0], dialog.SAVE if dialog else webview.SAVE_DIALOG,
                        server.config.app.state.chart_manager, render_id, fmt
                    )

                def save_plant_case(self, case_id: str) -> bool:
                    if not begin_dialog():
                        return False
                    return _save_plant_case(
                        webview.windows[0], dialog.SAVE if dialog else webview.SAVE_DIALOG,
                        server.config.app.state.chart_manager, case_id
                    )

                def save_plant_study(self, study: str) -> bool:
                    if not begin_dialog():
                        return False
                    return _save_plant_study(
                        webview.windows[0], dialog.SAVE if dialog else webview.SAVE_DIALOG,
                        server.config.app.state.chart_manager, study
                    )

            window = webview.create_window(
                f"{__app_name__} v{__version__} — Plant Multi-Omics Workbench",
                url=url,
                width=1360,
                height=860,
                min_size=(1060, 700),
                js_api=DesktopBridge(),
                hidden=args.check_window,
            )
            if sys.platform.startswith("linux"):
                window.events.closing += guard.closing
            if args.check_window:
                from phytoflow.desktop_check import run

                run(webview, window, url, get_app_data_dir(), check_save=args.check_save)
            else:
                webview.start()
        except Exception as exc:
            if args.check_window:
                raise
            print(f"[{__app_name__}] Native desktop window unavailable ({exc}); opening browser at {url}", flush=True)
            traceback.print_exc()
            webbrowser.open(url)
            try:
                server_thread.join()
            except KeyboardInterrupt:
                pass
    finally:
        server.should_exit = True
        server_thread.join(timeout=3.0)
        if not server_thread.is_alive():
            server.config.app.state.chart_manager.close()
        try:
            sock.close()
        except OSError:
            pass


if __name__ == "__main__":
    cli()

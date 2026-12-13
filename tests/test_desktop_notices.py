import json

import pytest

from scripts import desktop_notices as notices
from scripts.smoke_desktop import verify_notices


def test_windows_filters(monkeypatch):
    monkeypatch.setattr(notices.sys, "platform", "win32")
    assert notices.allowed("webview/lib/runtimes/win-x64/native/WebView2Loader.dll")
    assert notices.allowed("webview/lib/runtimes/win-x86/native/WebView2Loader.dll")
    assert notices.allowed(r"webview\lib\runtimes\win-arm64\native\WebView2Loader.dll")
    assert not notices.allowed("webview/lib/pywebview-android.jar")
    assert not notices.allowed("libreadline.so.8")
    assert notices.allowed("frontend/app.js")


def test_reviewed_notices():
    sdk = notices.TEXT / "webview2"
    assert "Microsoft Corporation" in (sdk / "LICENSE.txt").read_text(encoding="utf8")
    assert "NOTICES AND INFORMATION" in (sdk / "NOTICE.txt").read_text(encoding="utf8")
    assert len(json.loads((notices.TEXT / "webview2.json").read_text())) == 5
    proxy = (notices.TEXT / "proxy-tools-0.1.0/PROVENANCE.txt").read_text()
    assert "MIT" in proxy and "BSD" in proxy and "Armin Ronacher" in proxy


def test_exclude_host_icons(monkeypatch):
    monkeypatch.setattr(notices.sys, "platform", "linux")
    assert not notices.allowed("share/icons/hicolor/48x48/apps/firefox.png")
    assert not notices.allowed("share/icons/Adwaita/index.theme")
    assert notices.allowed("frontend/icons/plot.svg")
    assert notices.allowed("share/glib-2.0/schemas/gschemas.compiled")


def test_notice_body_integrity(tmp_path):
    body = b"Microsoft Corporation\r\nExample text\r\n"
    key = notices.digest(b"\xef\xbb\xbf" + body)
    package = {"texts": [{"sha256": key}]}
    (tmp_path / "RUNTIME_COMPONENTS.json").write_text(json.dumps({"packages": [package, package]}))
    path = tmp_path / "RUNTIME_NOTICES.txt"
    header = f"Example {key}\n\n----- {key} -----\n".encode()
    path.write_bytes(header + body + b"\n")
    verify_notices(tmp_path)
    path.write_bytes(header + body.replace(b"Example", b"Damaged") + b"\n")
    with pytest.raises(ValueError, match="Incorrect runtime notice body"):
        verify_notices(tmp_path)

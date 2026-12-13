from pathlib import Path
import json

from scripts import desktop_notices as notices


def test_windows_filters(monkeypatch):
    monkeypatch.setattr(notices.sys, "platform", "win32")
    assert notices.allowed("webview/lib/runtimes/win-x64/native/WebView2Loader.dll")
    assert not notices.allowed("webview/lib/runtimes/win-x86/native/WebView2Loader.dll")
    assert not notices.allowed(r"webview\lib\runtimes\win-arm64\native\WebView2Loader.dll")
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

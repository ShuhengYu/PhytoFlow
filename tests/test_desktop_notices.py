import json

import pytest

from scripts import desktop_notices as notices
from scripts.smoke_desktop import verify_notices


def test_machine_uses_python_platform_when_windows_env_is_missing(monkeypatch):
    monkeypatch.setattr(notices.sys, "platform", "win32")
    monkeypatch.setattr(notices.platform, "machine", lambda: "")
    monkeypatch.setattr(notices.sysconfig, "get_platform", lambda: "win-amd64")
    assert notices.target_machine() == "AMD64"
    monkeypatch.setattr(notices.sysconfig, "get_platform", lambda: "unknown")
    with pytest.raises(ValueError):
        notices.target_machine()


def test_local_ubuntu_binding_requires_its_matching_package(tmp_path):
    binding=tmp_path/"usr"/"lib"/"Example.typelib"
    binding.parent.mkdir(parents=True)
    binding.write_bytes(b"example")
    assert not list(notices.staged_documents([],None))
    with pytest.raises(ValueError,match="PHYTOFLOW_STAGED_DEBS"):
        list(notices.staged_documents([binding],None))
    with pytest.raises(ValueError,match="No matching staged package"):
        list(notices.staged_documents([binding],tmp_path))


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

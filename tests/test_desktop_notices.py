import json
import zipfile

import pytest

from scripts import desktop_notices as notices
from scripts.smoke_desktop import verify_notices
from scripts.verify_package import inspect_archive


@pytest.mark.parametrize("platform", ["win32", "linux", "darwin"])
def test_installer_origins_are_private_on_every_platform(monkeypatch, platform):
    monkeypatch.setattr(notices.sys, "platform", platform)
    assert not notices.allowed(r"example-1.0.dist-info\direct_url.json")
    assert not notices.allowed("example-1.0.dist-info/DIRECT_URL.JSON")
    assert not notices.allowed("packages/test.egg-link")
    for sidecar in ("METADATA", "WHEEL", "licenses/LICENSE.txt", "NOTICE"):
        assert notices.allowed("example-1.0.dist-info/" + sidecar)


@pytest.mark.parametrize("unexpected", ["example.dist-info/direct_url.json", "local.egg-link"])
def test_final_archive_rejects_install_locations(tmp_path, unexpected):
    path = tmp_path / "desktop.zip"
    with zipfile.ZipFile(path, "w") as bundle:
        bundle.writestr("PhytoFlow/_internal/phytoflow/evolution/brassicaceae.pfatlas", b"")
        bundle.writestr("PhytoFlow/_internal/" + unexpected, b"")
    with pytest.raises(RuntimeError, match="installer origin"):
        inspect_archive(path)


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


def test_desktop_release_metadata_and_pdf_dependency():
    from pathlib import Path
    from phytoflow import __version__

    root = Path(__file__).resolve().parents[1]
    read = lambda name: (root / name).read_text(encoding="utf8")
    assert f'version = "{__version__}"' in read("pyproject.toml")
    assert f'v{__version__}' in read("frontend/index.html")
    assert f'default="{__version__}"' in read("scripts/verify_package.py")
    for name in ("pyproject.toml", "requirements.txt"):
        assert "pypdf>=6.0,<7" in read(name)

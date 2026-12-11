#!/usr/bin/env python3
"""Boot-verify standalone frozen Windows PhytoFlow.exe (API auth + plugins + native GUI window)."""

from __future__ import annotations

import json
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path


def main() -> None:
    dist_dir = Path(r"F:\PhytoFlow\dist\PhytoFlow")
    exe = dist_dir / "PhytoFlow.exe"
    if not exe.exists():
        raise FileNotFoundError(f"Executable not found: {exe}")

    total_mb = round(sum(p.stat().st_size for p in dist_dir.rglob("*") if p.is_file()) / 1024 / 1024, 1)
    file_count = sum(1 for p in dist_dir.rglob("*") if p.is_file())
    print(f"Bundle verified: {exe} ({total_mb} MB across {file_count} files)")

    # 1. Headless API & Token Security Check
    t0 = time.perf_counter()
    proc = subprocess.Popen([str(exe), "--web", "--no-browser", "--port", "18899"])
    try:
        for _ in range(50):
            try:
                with urllib.request.urlopen("http://127.0.0.1:18899/api/health", timeout=2) as r:
                    health = json.loads(r.read().decode("utf-8"))
                    boot_sec = round(time.perf_counter() - t0, 2)
                    print(f"[PASS] /api/health HTTP 200 in {boot_sec}s: {health}")
                    break
            except Exception:
                time.sleep(0.25)
        else:
            raise RuntimeError("PhytoFlow.exe failed to respond on /api/health within 12.5s")

        # Unauthenticated privileged API MUST be rejected with 401
        try:
            urllib.request.urlopen("http://127.0.0.1:18899/api/plugins", timeout=2)
            raise RuntimeError("Expected HTTP 401 without session token!")
        except urllib.error.HTTPError as e:
            assert e.code == 401, f"Expected 401, got {e.code}"
            print("[PASS] Unauthenticated /api/plugins blocked with HTTP 401")

        # Index HTML serves injected per-launch token
        with urllib.request.urlopen("http://127.0.0.1:18899/", timeout=2) as r:
            html_txt = r.read().decode("utf-8")
        m = re.search(r'name="phytoflow-token" content="([^"]+)"', html_txt)
        assert m, "Missing injected phytoflow-token meta tag"
        tok = m.group(1)

        # Authenticated API returns both bundled plugins
        req = urllib.request.Request("http://127.0.0.1:18899/api/plugins", headers={"X-PhytoFlow-Token": tok})
        with urllib.request.urlopen(req, timeout=2) as r:
            plugins = json.loads(r.read().decode("utf-8"))
        pids = [p["id"] for p in plugins]
        assert "plant-rnaseq" in pids and "plant-gene-family" in pids, f"Missing plugins: {pids}"
        print(f"[PASS] Authenticated /api/plugins HTTP 200 -> {pids}")

        with urllib.request.urlopen("http://127.0.0.1:18899/static/app.js", timeout=2) as r:
            body = r.read()
            assert r.status == 200 and len(body) > 1000
        print(f"[PASS] Static frontend/app.js HTTP 200 ({len(body)} bytes)")
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()

    # 2. Native Windows Desktop GUI Window Check (EdgeWebView2)
    t1 = time.perf_counter()
    gui_proc = subprocess.Popen([str(exe)])
    try:
        hwnd_ok = False
        win_title = ""
        for _ in range(30):
            ps = subprocess.run(
                [
                    "powershell",
                    "-NoProfile",
                    "-Command",
                    f"(Get-Process -Id {gui_proc.pid} -ErrorAction SilentlyContinue) | "
                    "Select-Object MainWindowHandle, MainWindowTitle | ConvertTo-Json -Compress",
                ],
                capture_output=True,
                text=True,
                timeout=5,
            )
            if ps.stdout.strip():
                try:
                    info = json.loads(ps.stdout.strip())
                    if int(info.get("MainWindowHandle") or 0) != 0:
                        hwnd_ok = True
                        win_title = str(info.get("MainWindowTitle") or "")
                        break
                except Exception:
                    pass
            time.sleep(0.35)
        gui_sec = round(time.perf_counter() - t1, 2)
        if not hwnd_ok:
            raise RuntimeError("Native PhytoFlow.exe GUI window handle did not appear!")
        print(f"[PASS] Native Windows GUI window opened in {gui_sec}s -> '{win_title}'")
    finally:
        subprocess.run(
            ["powershell", "-NoProfile", "-Command", f"Stop-Process -Id {gui_proc.pid} -Force -ErrorAction SilentlyContinue"],
            capture_output=True,
        )

    print("ALL STANDALONE EXE VERIFICATION CHECKS PASSED!")


if __name__ == "__main__":
    main()

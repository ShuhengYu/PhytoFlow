"""Transient, encrypted CI handoff. The receiving runner creates its own one-use key.

Only public certificates and encrypted packages or evidence are uploaded. No
personal data, credentials or app inputs are required to use the workflow.
"""
from __future__ import annotations

import argparse
import base64
from datetime import datetime, timedelta, timezone
import io
import json
import os
from pathlib import Path
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
import zipfile

from cryptography import x509
from cryptography.hazmat.primitives import hashes, serialization as ser
from cryptography.hazmat.primitives.asymmetric import rsa
from cryptography.hazmat.primitives.ciphers import algorithms
from cryptography.hazmat.primitives.serialization import pkcs7

from verify_package import digest, inspect_archive, read_json, require, save


ARCHIVES = {t: f"PhytoFlow-{t}" + (".tar.gz" if t == "Linux-x64" else ".zip")
            for t in ("Windows-x64", "Linux-x64", "macOS-arm64", "macOS-x86_64")}
PRIVATE = "pf-verify-key.der"
CERT = "verify.cer"


def generate(private_dir):
    key = rsa.generate_private_key(public_exponent=65537, key_size=3072)
    now = datetime.now(timezone.utc)
    name = x509.Name([x509.NameAttribute(x509.oid.NameOID.COMMON_NAME, "PhytoFlow CI verifier")])
    cert = (x509.CertificateBuilder().subject_name(name).issuer_name(name).public_key(key.public_key())
            .serial_number(x509.random_serial_number())
            .not_valid_before(now - timedelta(hours=1)).not_valid_after(now + timedelta(days=1))
            .sign(key, hashes.SHA256()))
    with open(private_dir / PRIVATE, "xb", opener=lambda n, f: os.open(n, f, 0o600)) as out:
        out.write(key.private_bytes(ser.Encoding.DER, ser.PrivateFormat.PKCS8, ser.NoEncryption()))
    Path(CERT).write_bytes(cert.public_bytes(ser.Encoding.DER))


def seal(data, recipient, second=None):
    desktop = x509.load_der_x509_certificate(base64.b64decode(recipient, validate=True))
    envelope = pkcs7.PKCS7EnvelopeBuilder().set_data(data).set_content_encryption_algorithm(algorithms.AES256)
    envelope = envelope.add_recipient(desktop)
    if second:
        envelope = envelope.add_recipient(x509.load_der_x509_certificate(second))
    return envelope.encrypt(ser.Encoding.DER, [pkcs7.PKCS7Options.Binary])


def send(target, recipient):
    package = Path(ARCHIVES[target])
    delivery = {"archive": package.name, "members": inspect_archive(package),
                "sha256": digest(package), "bytes": package.stat().st_size}
    print("Transfer archive", json.dumps(delivery), flush=True)
    save(Path("delivery.json"), delivery)
    packet = seal(package.read_bytes(), recipient, (Path("recipient") / CERT).read_bytes())
    Path("package.der").write_bytes(packet)


def receive(target, private_dir):
    directory = Path("incoming")
    cert = x509.load_der_x509_certificate(Path(CERT).read_bytes())
    key = ser.load_der_private_key((private_dir / PRIVATE).read_bytes(), password=None)
    raw = pkcs7.pkcs7_decrypt_der((directory / "package.der").read_bytes(), cert, key, [])
    delivery = read_json(directory / "delivery.json")
    package = Path(ARCHIVES[target])
    require(delivery["archive"] == package.name and len(raw) == delivery["bytes"], "Wrong build")
    with package.open("xb") as out:
        out.write(raw)
    require(digest(package) == delivery["sha256"] and inspect_archive(package) == delivery["members"],
            "Package failed identity check")


def evidence(target, recipient):
    source = Path("checked")
    result = read_json(source / "clean.json")
    require(result["sha256"] == digest(Path(ARCHIVES[target])), "Evidence refers to another file")
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(source.rglob("*")):
            if f.is_file():
                require(f.suffix in (".png", ".json") and not f.is_symlink(), "Unexpected test export")
                z.writestr(f.relative_to(source).as_posix(), f.read_bytes())
    Path("evidence.der").write_bytes(seal(out.getvalue(), recipient))


def wait_for_artifact(kind, target):
    # The clean OS and compiler jobs run in parallel. Only query this attempt's immutable artifacts.
    run = int(os.environ["GITHUB_RUN_ID"])
    attempt = int(os.environ["GITHUB_RUN_ATTEMPT"])
    name = f"{kind}-{target}-{attempt}"
    url = f"https://api.github.com/repos/{os.environ['GITHUB_REPOSITORY']}/actions/runs/{run}"
    headers = {"Authorization": "Bearer " + os.environ["GH_TOKEN"], "Accept": "application/vnd.github+json"}
    end = time.monotonic() + (80 if kind == "desktop" else 20) * 60
    ticks = 0
    while time.monotonic() < end:
        try:
            with urlopen(Request(url + "/artifacts?per_page=100", headers=headers), timeout=25) as response:
                rows = json.load(response)["artifacts"]
            if any(x["name"] == name and not x["expired"] for x in rows):
                print("Available", name, flush=True)
                return
            if ticks % 5 == 0:
                print("Waiting for", name, flush=True)
                with urlopen(Request(url + "/jobs?per_page=100", headers=headers), timeout=25) as response:
                    jobs = json.load(response)["jobs"]
                peer = "Test, build & verify" if kind == "desktop" else "Fresh install"
                for job in jobs:
                    if job["name"] == f"{peer} ({target})" and job["conclusion"] in ("cancelled", "failure", "timed_out"):
                        raise RuntimeError(f"{peer} failed for {target}")
        except HTTPError as e:
            if e.code not in (408, 429, 500, 502, 503, 504):
                raise
        except (URLError, TimeoutError):
            print("Retrying inventory after a network error", flush=True)
        ticks += 1
        time.sleep(25)
    raise TimeoutError(f"Timed out waiting for {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("init", "wait-cert", "wait-package", "send", "receive", "evidence"))
    action = parser.parse_args().action
    target = os.environ["TARGET"]
    require(target in ARCHIVES, "Unknown package")
    tmp = Path(os.environ["RUNNER_TEMP"])
    if action == "init":
        generate(tmp)
    elif action.startswith("wait-"):
        wait_for_artifact("desktop" if action == "wait-package" else "receiver", target)
    elif action == "receive":
        receive(target, tmp)
    elif action == "send":
        send(target, os.environ["PUBLIC_CERTIFICATE"])
    else:
        evidence(target, os.environ["PUBLIC_CERTIFICATE"])


if __name__ == "__main__":
    main()

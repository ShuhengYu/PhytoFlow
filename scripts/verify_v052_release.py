"""Check the published PhytoFlow files, source contents and run receipts against each other."""
from pathlib import Path
import sys, zipfile, tarfile, re, subprocess, json, hashlib, struct

build, publish = sys.argv[1:3]
tag="v0.5.2"
root=Path("dist")/tag
repo="ShuhengYu/PhytoFlow"

def cmd(*args):
    return subprocess.check_output(args,encoding="utf8", errors="replace", timeout=130).strip()
def api(url):
    return json.loads(cmd("gh","api","repos/"+repo+"/"+url))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,"sha256").hexdigest()
def nl(b):
    return b.replace(b"\r\n",b"\n")

head=cmd("git","rev-parse",tag+"^{commit}")
assert head==cmd("git","rev-parse","HEAD")==api("commits/main")["sha"]==api("commits/"+tag)["sha"]
release=api("releases/tags/"+tag)
assert not release["draft"] and not release["prerelease"] and api("releases/latest")["tag_name"]==tag
assert api("actions/runs/"+build)["head_sha"]==head
for run in (build,publish):
    status=api("actions/runs/"+run)
    assert status["conclusion"]=="success" and status["head_sha"]==head
assets={x["name"]:x for x in release["assets"]}
sums="SHA256SUMS.txt"
checks={line.split()[1]:line.split()[0] for line in (root/sums).read_text().splitlines() if line.strip()}
assert len(checks)==4 and set(assets)==set(checks)|{sums}
for fn,x in assets.items():
    p=root/fn
    assert x["state"]=="uploaded" and x["size"]==p.stat().st_size and x["digest"]=="sha256:"+sha(p)
    if fn!=sums: assert checks[fn]==sha(p)
print("All assets match GitHub digests and the release checksums")
jobs=api("actions/runs/"+build+"/jobs")["jobs"]
log=Path("build/release052/"+build+".log").read_text(encoding="utf8", errors="replace")
items=[]
for platform in ("Windows-x64","Linux-x64","macOS-arm64","macOS-x86_64"):
    filename="PhytoFlow-"+platform+(".tar.gz" if "Linux" in platform else ".zip")
    package=root/filename
    job,=[j for j in jobs if platform in j["name"]]
    assert job["conclusion"]=="success"
    lines="\n".join(line for line in log.splitlines() if platform in line.split("\t")[0])
    assert checks[filename] in lines, filename
    assert "UI passed:" in lines and "Local service ready PhytoFlow 0.5.2" in lines
    count=re.findall(r"(\d+) passed",lines)[-1]
    resources="PhytoFlow/_internal/" if "macOS" not in platform else "PhytoFlow.app/Contents/Resources/"
    if "Linux" in platform:
        archive=tarfile.open(package)
        def get(name): return archive.extractfile(name).read()
        binary=get("PhytoFlow/PhytoFlow")
        assert (archive.getmember("PhytoFlow/PhytoFlow").mode & 0o111) and binary[:4]==b"\x7fELF" and binary[4]==2 and int.from_bytes(binary[18:20],"little")==62
    else:
        archive=zipfile.ZipFile(package)
        assert archive.testzip() is None
        get=archive.read
        if "macOS" in platform:
            exe="PhytoFlow.app/Contents/MacOS/PhytoFlow"
            binary=get(exe)
            assert archive.getinfo(exe).external_attr >> 16 & 0o111
            assert struct.unpack_from("<II",binary)==(0xfeedfacf,0x0100000c if "arm64" in platform else 0x01000007)
        else:
            binary=get("PhytoFlow/PhytoFlow.exe")
            pe=struct.unpack_from("<I",binary,60)[0]
            assert binary[pe:pe+6]==b"PE\0\0d\x86"
    for asset in ("frontend/styles.css","frontend/index.html","frontend/app.js","frontend/biocharts.js","frontend/botanical.svg","phytoflow/core/worker_contract.py","plugins/plant-rnaseq/scripts/run_rnaseq_remote.py","plugins/plant-rnaseq/scripts/run_deseq2_enrich.R","plugins/plant-gene-family/scripts/run_genefamily_remote.py"):
        assert nl(get(resources+asset))==nl(Path(asset).read_bytes()), asset
    archive.close()
    print("PASS",platform,count,"tests + built UI, architecture, asset sources, and SHA256")
    items.append(dict(target=platform,url=job['html_url'],runner=job['labels'][0],tests=int(count),ui="passed",filename=filename,sha256=checks[filename],bytes=package.stat().st_size))
out=dict(tag=tag,commit=head,release=release["html_url"],published=release["published_at"],build=build,publish=publish,targets=items)
(root/"verification.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")

"""Check the regular data files collected by GTK in the original Linux package."""
import pathlib, subprocess, hashlib, json, tarfile, os, csv
from pathlib import Path
z=Path('linux.tar.gz')
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(z.read_bytes())=='48377b5c71342f87dd3060c3c38e4c9aafcf2edce6855cd56392c7e2b7bdadc3'
data={}
with tarfile.open(z,'r:gz') as archive:
 for m in archive:
  if not m.isfile() or '/_internal/share/' not in m.name:continue
  path='/usr/share/'+m.name.split('/_internal/share/',1)[1]
  assert '..' not in path
  data[path]=sha(archive.extractfile(m).read())
out=Path('recovered')
out.mkdir(exist_ok=True)
info={}
owners={}
fmt='|'.join('$'+'{'+x+'}' for x in ('binary:Package','Version','source:Package','source:Version'))+'\n'
for line in subprocess.check_output(['dpkg-query','-W','-f='+fmt],text=True).splitlines():
 name,ver,src,sv=line.split('|')
 lst=Path('/var/lib/dpkg/info')/(name+'.list')
 if not lst.is_file():continue
 matched=set(lst.read_text(errors='replace').splitlines()) & data.keys()
 if not matched:continue
 for x in matched:owners[x]=name
 pkg=name.split(':')[0]
 doc=Path('/usr/share/doc')/pkg/'copyright'
 info[name]=dict(version=ver,source=src,source_version=sv,copyright=doc.is_file())
 if doc.is_file() and pkg not in ['google-chrome-stable','microsoft-edge-stable']:
  target=out/'ubuntu'/name.replace(':','_')/'copyright'
  target.parent.mkdir(exist_ok=True,parents=True)
  target.write_bytes(doc.read_bytes())
print(os.getenv('ImageVersion'),len(data),sorted(info))
with (out/'Linux-resources.tsv').open('w',newline='') as h:
 w=csv.writer(h,delimiter='\t')
 w.writerow(['path','sha256','ubuntu_package','byte_match_at_path'])
 for path,digest in sorted(data.items()):
  f=Path(path)
  ok=f.is_file() and sha(f.read_bytes())==digest
  if path not in owners or not ok:print('unmatched',path,ok)
  w.writerow([path[5:],digest,owners.get(path,''),ok])
(out/'resources.json').write_text(json.dumps(dict(image=os.getenv('ImageVersion'),packages=info),indent=2))

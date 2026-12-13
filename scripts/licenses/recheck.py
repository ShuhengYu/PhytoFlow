def call(url):
 return json.loads(subprocess.check_output(['gh','api','repos/ShuhengYu/PhytoFlow/'+url]))
from pathlib import Path
import hashlib,zipfile,tarfile,json,subprocess,concurrent.futures,sys,io,re
d=Path(__file__).parent/'verified'
d.mkdir(exist_ok=True)
assert call('actions/runs/49080234939')['head_sha']=='aa59b29850785bc77f5bd01dbdda5630d4fd744f'
items=call('actions/runs/49080234939/artifacts')['artifacts']
assert len(items)==4
def test(row):
 n=row['name']
 f=d/(n+'.zip')
 if not f.exists() or f.stat().st_size!=row['size_in_bytes']:
  with f.open('wb') as z:
   subprocess.run(['gh','api','repos/ShuhengYu/PhytoFlow/actions/artifacts/'+str(row['id'])+'/zip'],stdout=z,stderr=subprocess.PIPE,timeout=240,check=True)
 assert 'sha256:'+hashlib.sha256(f.read_bytes()).hexdigest()==row['digest']
 with zipfile.ZipFile(f) as outer:
  names=outer.namelist()
  assert len(names)==1
  raw=outer.read(names[0])
  dat=io.BytesIO(raw)
  if names[0].endswith('tar.gz'):
   z=tarfile.open(fileobj=dat,mode='r:gz')
   filenames=[m.name for m in z if m.isfile()]
   read=lambda name:z.extractfile(name).read()
  else:
   z=zipfile.ZipFile(dat)
   filenames=[m.filename for m in z.infolist() if not m.is_dir() and (m.external_attr>>16)&0o170000!=0o120000]
   read=z.read
  pkg,txt=[read(next(n for n in filenames if n.endswith('/'+k))) for k in ['RUNTIME_COMPONENTS.json','RUNTIME_NOTICES.txt']]
  index=json.loads(pkg)
  bad=[n for n in filenames if any(k in n.lower() for k in ('libreadline.so','/botocore/','/apport/','/pytest/','.jar','/share/icons/'))]
  assert not bad,bad[:2]
  text=txt.decode()
  parts=re.split(r'\n\n----- ([a-f0-9]{64}) -----\n',text)
  blocks=dict(zip(parts[1::2],parts[2::2]))
  required={t['sha256'] for v in index['packages'] for t in v['texts']}
  assert required==set(blocks) and all(b.strip() for b in blocks.values())
  unmatched=[k for k,v in blocks.items() if hashlib.sha256(v[:-1].encode()).hexdigest()!=k and hashlib.sha256(b'\xef\xbb\xbf'+v[:-1].encode()).hexdigest()!=k]
  assert not unmatched
  report=dict(name=n,action_id=row['id'],action_digest=row['digest'],archive=names[0],sha256=hashlib.sha256(raw).hexdigest(),regular_files=len(filenames),inventory_entries=len(index['packages']),text_blocks=len(blocks),text_encoding_differences=unmatched,trim_check='passed')
  (d/(n+'.json')).write_bytes(pkg)
  (d/(n+'.txt')).write_bytes(txt)
  (d/(n+'.check.json')).write_text(json.dumps(report,indent=2))
  print(json.dumps(report)[:720],flush=True)
  print(n,'dependencies:',', '.join(row['component'] for row in index['packages'] if not ':' in row['component']),flush=True)
  print(n,len(index['packages']),len(blocks),len(unmatched),flush=True)
def run(row):
 try:test(row)
 except Exception:raise
with concurrent.futures.ThreadPoolExecutor(4) as pool:
 list(pool.map(run,items))

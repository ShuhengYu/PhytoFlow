"""Reconstruct v0.5.2 notice inputs from the original build logs and the shipped file hashes."""
from pathlib import Path
import concurrent.futures, hashlib, json, os, re, shutil, subprocess, tarfile, time, urllib.request, zipfile, io
root=Path("recovered")
root.mkdir(exist_ok=True)
targets=json.loads(Path(__file__).with_name('targets.json').read_text())['targets']
def sha(b):return hashlib.sha256(b).hexdigest()
def fetch(url):
    for i in range(3):
        try:
            with urllib.request.urlopen(url,timeout=40) as f:return f.read()
        except Exception:
            if i==2:raise
            time.sleep(1)
def output(path,data):
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_bytes(data)
def record(name,data):output(root/(name+'.json'),(json.dumps(data,indent=2,sort_keys=True)+'\n').encode())
def license_files(filename,b):
    wanted=re.compile(r'(^|/)(?:licenses?/.*|(?:[\w.-]*?(?:license|licence|copying|copyright|notice|exception|redist|authors|thirdparty|third_party_notices))[\w.-]*)$',re.I)
    keep=lambda n:wanted.search(n) and not n.endswith(('/','.py','.pyi','.pyc','.so','.dll','.h','.json','.yaml'))
    if filename.endswith('.tar.gz'):
        with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as tf:
            return {m.name:tf.extractfile(m).read() for m in tf if m.isfile() and keep(m.name) and m.size}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        return {n:z.read(n) for n in z.namelist() if keep(n) and z.getinfo(n).file_size}
def save_files(key,files):
    used={}
    for name,content in sorted(files.items()):
        dst=root/'texts'/key/(sha(content)[:10]+'-'+Path(name).name)
        output(dst,content)
        used[name]=dst.relative_to(root).as_posix()
    return used
def recover(triple):
    project,ver,filename=triple
    meta=json.loads(fetch(f'https://pypi.org/pypi/{project}/{ver}/json'))
    urls=meta['urls']
    wheel=next(t for t in urls if t['filename']==filename)
    def payload(row):
        data=fetch(row['url'])
        if sha(data)!=row['digests']['sha256']:raise ValueError(filename)
        return data
    b=payload(wheel)
    key=project+'-'+ver
    texts=license_files(filename,b)
    src=next((s for s in urls if s['packagetype']=='sdist'),{})
    if src and (not texts or project.lower() in ['pyinstaller','bottle','proxy_tools','setuptools','pywebview','certifi','fonttools','matplotlib','pillow','numpy','scipy']):
        try:
            for n,content in license_files(src['filename'],payload(src)).items():
                if content not in texts.values() and len(content)<500000:texts['sdist/'+n]=content
        except Exception as exc:print('sdist',key,str(exc))
    info=meta['info']
    return dict(filename=filename,project=project,version=ver,url=wheel['url'],sha256=sha(b),source=src.get('url'),source_hash=src.get('digests',{}).get('sha256'),license=info.get('license_expression') or info.get('license') or '',home=info.get('project_urls'),notices=save_files(key,texts))
def packages():
    data={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        jobs={pool.submit(recover,t):t for t in sorted(set(tuple(i) for k in targets.values() for i in k['packages']))}
        for job in concurrent.futures.as_completed(jobs):
            k=jobs[job][-1]
            try:
                row=job.result()
                data[k]=row
                if not row['notices']:print('Missing text',k,row['license'][:80],row['home'])
            except Exception as ex: print('Error',k,str(ex))
    record('python',data)
    print('recovered wheels',len(data),'of',len(jobs))
def system():
    t=targets['Linux-x64']
    packages={}
    modules=set(t['modules'])
    lib={Path(k).name:k for k in t['system']}
    files={};found={}
    owners=set()
    fmt='|'.join('$'+'{'+x+'}' for x in ('binary:Package','Version','source:Package','source:Version'))+'\n'
    for line in subprocess.check_output(['dpkg-query','-W','-f='+fmt],text=True).splitlines():
        package,version,src,sv=line.split('|')
        pkg=package.split(':')[0]
        lst=Path('/var/lib/dpkg/info')/(package+'.list')
        if not lst.is_file():continue
        for filename in lst.read_text(errors='replace').splitlines():
            name=filename.rsplit('/',1)[-1]
            if name in lib:
                f=Path(filename)
                if f.is_file() and f.stat().st_size and (lib[name] not in files or not files[lib[name]]['match']):
                    h=sha(f.read_bytes())
                    files[lib[name]]=dict(provider=package,sha256=h,path=filename,match=h==t['system'][lib[name]])
                    owners.add(package)
            if 'python3/dist-packages/' in filename:
                top=filename.split('python3/dist-packages/')[1].split('/')[0].split('.')[0]
                if top in modules:
                    found.setdefault(top,set()).add(package)
                    owners.add(package)
        if package in owners or pkg in ['python3.12','libpython3.12-stdlib','python3-wheel','python3-apport','python3-dbus','libc6','libgcc-s1','shared-mime-info','adwaita-icon-theme','gsettings-desktop-schemas','hicolor-icon-theme','librsvg2-2','libgdk-pixbuf-2.0-0','libwebkit2gtk-4.1-0','libjavascriptcoregtk-4.1-0','libsoup-3.0-0','python3-cairo','zlib1g']:
            doc=Path('/usr/share/doc')/pkg/'copyright'
            if not doc.is_file():doc=Path('/usr/share/doc')/package/'copyright'
            if doc.is_file():
                output(root/'ubuntu'/package.replace(':','_')/'copyright',doc.read_bytes())
            else:print('NO copyright',package)
            packages[package]=dict(version=version,source=src,source_version=sv,source_url=f'https://launchpad.net/ubuntu/+source/{src}/{sv}',copyright=doc.is_file())
    print('hash matches',sum(v['match'] for v in files.values()),'of',len(t['system']))
    print('missing',sorted(set(t['system'])-files.keys()))
    print('different',[k for k,v in files.items() if not v['match']])
    print('modules',sorted(found))
    record('ubuntu',dict(image=os.environ.get('ImageVersion'),packages=packages,files=files,modules={k:sorted(v) for k,v in found.items()}))
    shutil.copytree('/usr/share/common-licenses',root/'common',dirs_exist_ok=True)
def upstream():
    links={'CPython-3.11.9':'https://raw.githubusercontent.com/python/cpython/v3.11.9/LICENSE',
        'CPython-3.12.3':'https://raw.githubusercontent.com/python/cpython/v3.12.3/LICENSE',
        'OpenSSL-3':'https://raw.githubusercontent.com/openssl/openssl/openssl-3.0.13/LICENSE.txt',
        'libffi':'https://raw.githubusercontent.com/libffi/libffi/v3.4.4/LICENSE',
        'bottle':'https://raw.githubusercontent.com/bottlepy/bottle/0.13.5/LICENSE',
        'Python-3.11-docs':'https://raw.githubusercontent.com/python/cpython/v3.11.9/Doc/license.rst',
        'MPL-2.0':'https://www.mozilla.org/media/MPL/2.0/index.815ca599c9df.txt',
        'proxy-tools':'https://raw.githubusercontent.com/jtushman/proxy_tools/master/LICENSE',
        'MS-WebView2':'https://api.nuget.org/v3-flatcontainer/microsoft.web.webview2/1.0.3856.49/microsoft.web.webview2.1.0.3856.49.nupkg'}
    result={}
    for key,url in links.items():
        try:
            data=fetch(url)
            if key=='MS-WebView2':
                z=zipfile.ZipFile(io.BytesIO(data))
                files={n:z.read(n) for n in z.namelist() if n.endswith(('.txt','.md','.nuspec'))}
                print('WebView2',list(files)[:20])
                record('webview-sha',{n:sha(z.read(n)) for n in z.namelist() if n.endswith('.dll')})
            else:files={key+'.txt':data}
            result[key]=dict(source=url,sha256=sha(data),notices=save_files(key,files))
        except Exception as ex:print('Upstream',key,str(ex))
    record('upstream',result)
if __name__=='__main__':
    system()
    packages()
    upstream()


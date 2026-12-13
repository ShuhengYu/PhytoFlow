"""Run in an isolated test directory against a configured PhytoFlow Linux profile."""
from pathlib import Path
import json,sys,os,subprocess as sp,time,hashlib,tempfile,uuid
from unittest.mock import patch
import argparse
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from phytoflow.config import ProfileStore
import phytoflow.core.remote_ssh as ssh
from phytoflow.core.job_manager import JobManager
from phytoflow.core.models import JobState,JobConfig
from phytoflow.core.worker_contract import write_result_manifest

ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('profile_id')
ap.add_argument('synthetic_demo',type=Path,help='Existing synthetic 80-gene test directory')
args=ap.parse_args()
if not __debug__: raise SystemExit('Assertions required')
work=Path('build/acceptance')/('ssh-'+uuid.uuid4().hex[:10])
work.mkdir(parents=True)
prof=ProfileStore().get(args.profile_id)
base=prof.remote_work_root+'/'+work.name
prof=prof.model_copy(update={'remote_work_root':base})
class IsolatedProfile:
    def get(self,key):
        return prof if key==prof.id else None
store=IsolatedProfile()
out={}
print(work,flush=True)
def record(key,value):
    out[key]=value
    (work/'report.json').write_text(json.dumps(out,indent=2))
    print(key,value,flush=True)
def cmd(s):
    rc,o,e=ssh.run_ssh_command(prof,s)
    assert not rc,e
    return o.strip()
def checksum(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def wait(pred,limit=100):
    start=time.monotonic()
    while not pred():
        if time.monotonic()>start+limit: raise TimeoutError(str(pred))
        time.sleep(.6)
# Cancel only a unique, short-lived sleep job launched and checked by this test.
sleepdir=base+'/sleeper'
ssh.upload_bundle(prof,sleepdir,{'sleep.py':'import time\ntime.sleep(110)\n','config.json':'{}'})
launch=lambda:ssh.launch_detached_remote_pipeline(prof,sleepdir,sleepdir+'/sleep.py',sleepdir+'/config.json')
pid=launch()
assert pid==launch()==ssh.read_remote_pid(prof,sleepdir)
assert sleepdir+'/sleep.py' in cmd(f'ps -p {pid} -o args=')
record('idempotent_launch',True)
jm=JobManager(work,store)
cfg=JobConfig(job_name='test cancel',execution_mode='remote_ssh',server_profile_id=prof.id)
st=JobState(job_id="sleeper",config=cfg,status='running',local_work_dir=str(work/'jobs/sleeper'),remote_work_dir=sleepdir)
jm._jobs[st.job_id]=st
assert jm.cancel_job('sleeper').status=='running'
record('unconfirmed_missing_pid_stays_running',True)
st.remote_pid=pid
assert jm.cancel_job('sleeper').status=='cancelled'
assert not ssh.poll_remote_job(prof,sleepdir,pid)['alive']
record('cancel_confirmed_worker_stopped',True)
results=work/'results'
results.mkdir()
payload=results/'test.bin'
payload.write_bytes(os.urandom(12*1024*1024))
(results/'reproducibility_bundle.json').write_text('{"app_version":"0.5.2"}')
write_result_manifest(results)
dest=base+'/transfer'
try:
    ssh.upload_bundle(prof,dest,local_paths={'results':results},timeout=.18)
except sp.TimeoutExpired:
    record('upload_interrupted_by_timeout',True)
else: raise ValueError('No interruption')
ssh.upload_bundle(prof,dest,local_paths={'results':results})
assert cmd('sha256sum '+dest+'/results/test.bin').split()[0]==checksum(payload)
record('repeat_upload_verified',True)
target=work/'download'
(target/'results').mkdir(parents=True)
old=target/'results'/'previous.txt'
old.write_text('previous')
realrun=sp.run
def interrupt(args,**kw):
    assert args[0]=='scp'
    return realrun([args[0],'-l','1024',*args[1:]],**dict(kw,timeout=2))
with patch.object(ssh.subprocess,'run',side_effect=interrupt):
    try: ssh.download_directory(prof,dest+'/results',target)
    except sp.TimeoutExpired: pass
    else: raise ValueError("No interruption")
assert old.read_text()=='previous' and len(list(target.iterdir()))==1
record('interrupted_scp_preserved_previous',True)
ssh.download_directory(prof,dest+'/results',target)
assert checksum(target/'results/test.bin')==checksum(payload)
record('redownload_verified',True)
# Use the synthetic count demo, separate from any scientific case study.
demo=args.synthetic_demo.resolve()
cfg=JobConfig(job_name="Recovery",server_profile_id=prof.id,input_type="matrix",execution_mode="remote_ssh",upload_local_inputs=True,
              sample_sheet=str(demo/'sample_sheet.csv'),annotation_table=str(demo/'plant_go_kegg.tsv'),
              counts_matrix=str(demo/'counts_matrix.tsv'),aligner="salmon",de_method="deseq2",threads=2)
def disconnect(*args,**kwargs):
    raise ConnectionError("test client detached")
with patch.object(jm,'_poll_and_finalize_remote',side_effect=disconnect):
    j=jm.submit_job(cfg)
    wait(lambda:j.status=='failed')
assert j.remote_pid,j.error
record('disconnected_while_remote_started',ssh.poll_remote_job(prof,j.remote_work_dir,j.remote_pid)['alive'])
jm2=JobManager(work,store)
again=jm2.reattach_remote_job(j.job_id)
assert jm2.reattach_remote_job(j.job_id).remote_pid==j.remote_pid
wait(lambda:again.status in ('failed','completed'),140)
assert again.status=='completed' and Path(again.report_html).is_file(),again.error
assert ssh.read_remote_pid(prof,j.remote_work_dir)==j.remote_pid
record('reattached_same_job_id_pid_html',True)
record('metrics', {k:v for k,v in again.summary_metrics.items() if type(v) in [int,float]})

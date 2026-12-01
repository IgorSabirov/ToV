import argparse
import subprocess, shutil, sys, fcntl, tempfile, uuid
from pathlib import Path
from json import loads
parser = argparse.ArgumentParser(description='Exercise store recovery without launching any field updates.')
parser.add_argument('fixture', type=Path, help='unpacked four-seed cycle-72 recovery tree')
parser.add_argument('mount', type=Path, help='separate, writable disposable test mount with 2 GiB free')
args = parser.parse_args()
script = Path(__file__).resolve().with_name('supervise_primary.py')
mount = args.mount.resolve()
assert mount.is_mount() and mount != Path('/')
k=str(uuid.uuid4()); job=mount/k; work=Path(tempfile.mkdtemp())
def check(src,flags,success):
 p=subprocess.run([sys.executable,str(src),*flags],capture_output=True,text=True)
 assert (p.returncode==0)==success,(p.returncode,p.stderr)
 if success: assert loads(p.stdout)=={str(i):72 for i in range(13501,13505)}
 return p.stderr
job.mkdir(mode=0o700)
try:
 shutil.copytree(args.fixture,job,dirs_exist_ok=True)
 (job/'store-id').write_text(k); (job/'run164_now').mkdir(); lock=job/'pilot164/primary_run/active.lock';lock.touch()
 a=work/'original';a.mkdir();src=a/'watch.py';shutil.copy(script,src)
 opts=['--mount',str(mount),'--store-id',k,'--check']
 check(src,opts,True)
 with lock.open() as held:
  fcntl.flock(held,fcntl.LOCK_EX)
  shutil.rmtree(a); b=work/'replacement';b.mkdir();src=b/'watch.py';shutil.copy(script,src)
  assert 'BlockingIOError' in check(src,opts,False)
 check(src,opts,True)
 (job/'store-id').write_text(str(uuid.uuid4()));assert 'Store identity mismatch' in check(src,opts,False)
 assert 'separate mounted volume' in check(src,['--mount',str(work),'--store-id',k,'--check'],False)
 assert 'Supply the existing' in check(src,[],False)
 print('Read four real fields before and after workspace replacement. Rejected busy lock, wrong marker, missing mount, and missing arguments. No scientific driver launched.')
finally:
 shutil.rmtree(work); shutil.rmtree(job,ignore_errors=True)

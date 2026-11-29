"""Process projected triple branches as soon as the broad first-stage geometric solver has confirmed they really need a refinement. Reconcile against terminal 'left' at the end. Saves no duplicate large native tables."""
from pathlib import Path
import subprocess,os,sys,json,re,time
P=Path(__file__).resolve().parent
def run(ty,dr,g):
 r=Path(dr);d=r/f'{ty}-triple-leaf';p=r/f'{ty}-back-g{g}-m-3';fn=r/f'{ty}back{g}all.log';done=set();mark=d/'stream-done';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1');done=set(json.loads(mark.read_text()))if mark.exists()else set()
 for n,src in [('stream-local3','seven19_backbone_local.cpp'),('stream-local4','seven19_fourfold_local.cpp')]:
  ex=r/n;ss=P/src
  if not ex.exists()or ex.stat().st_mtime<ss.stat().st_mtime:subprocess.run(['c++','-std=c++17','-O3',ss,'-o',ex],check=True)
 while True:
  f=fn.read_text()if fn.exists()else'';C={int(x)for x in re.findall(r'relaxed center (\d+) iterations',f)};last=None
  if 'summary 'in f and(p/'left').exists():last=set(json.loads((p/'left').read_text()));C|=last
  for j in sorted(C-done):
   for cmd in [[r/'stream-local3',d,j],[r/'stream-local4',d,'local',j]]:subprocess.run(list(map(str,cmd)),env=env,check=True)
   done.add(j);mark.write_text(json.dumps(sorted(done)));print('completed necessary true local 3D and 4D',j,flush=True)
  if last is not None and last<=done:print('all final central representatives covered',sorted(last),flush=True);break
  time.sleep(2)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]))

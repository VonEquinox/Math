"""One-command fully fresh single h replay. Scratch raw highs are regenerated, hashed; report includes orbit masses and every original completion line, compressed internally for replay."""
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
from itertools import product
import subprocess,json,sys,gzip,shutil,hashlib
p=Path(__file__).resolve().parent;base=p.parent;h=int(sys.argv[1]);ex=int(sys.argv[2])if len(sys.argv)>2 else -1;T=json.loads((p/f'h{h}/cases.json').read_text());cert=p/f'cert{h}';cert.mkdir(exist_ok=True)
def digest(x):
 A=hashlib.sha256()
 with x.open('rb')as f:
  for b in iter(lambda:f.read(1<<20),b''):A.update(b)
 return A.hexdigest()
J=[]
for ki,q in T.items():
 if ex!=-1 and len(q['nonunit'])!=ex:continue
 for v in q['folds']:
  a,w,c,e,B,C=v;k=f'k{ki}-{a}-{w}-{c}-{e}-{B}';J.append((k,int(ki),a,w,c,e,B,C))
J.sort(key=lambda x:(0 if x[1] else 1,-x[6],x[1],x[0]));side=12
for start in range(0,len(J),side):
 J0=[t for t in J[start:start+side]if not (cert/(t[0]+'.json')).exists()]
 if not J0:continue
 with TemporaryDirectory(dir=p,prefix=f'tmp-h{h}-')as tmp:
  d=Path(tmp);U=d/'upper.lst';L=d/'lower.lst';U.write_text(''.join(f'{p}/h{h}/{ki}.dat {a} {w} {c} {e} {B} {d}/{k}.in\n'for k,ki,a,w,c,e,B,C in J0));L.write_text(''.join(f'{p}/h{h}/{ki}.dat {d}/{k}.in {d}/{k}.log\n'for k,ki,a,w,c,e,B,C in J0))
  subprocess.run([str(base/'pair_unified_high'),str(U)],check=True,stdout=subprocess.DEVNULL);r=subprocess.run([str(base/'pair_unified_low_checked'),str(L)],stdout=subprocess.DEVNULL)
  if r.returncode:shutil.copytree(d,p/f'EXAMINE-{h}-{start}',dirs_exist_ok=True);raise RuntimeError(r.returncode)
  for k,ki,a,w,c,e,B,C in J0:
   ix=d/(k+'.in');z=d/(k+'.log');zz=ix.open().readline().split();assert list(map(int,zz[:5]))==[h,a+w+c,e,B,C];lab,n=map(int,zz[-2:]);n0=mass=0;last=''
   with z.open()as f:
    for line in f:
     if line.startswith('case '):
      v=line.split();assert v[:4]==['case',str(n0),'high','orbit']and T[str(ki)]['gorder']%int(v[4])==0;n0+=1;mass+=int(v[4])
     else:last=line.strip()
   assert (n0,mass)==(n,lab) and last.startswith(f'COMPLETE {h} range 0 {n} labels {lab} ')and last.endswith('native systems zero')
   obj=dict(id=k,case=ki,param=[a,w,c,e,B,C],n=n,mass=mass,high_sha=digest(ix),low_sha=digest(z),last=last)
   with z.open('rb')as fi,gzip.open(cert/(k+'.log.gz'),'wb',compresslevel=2)as fo:shutil.copyfileobj(fi,fo)
   (cert/(k+'.json')).write_text(json.dumps(obj,separators=(',',':'))+'\n')
 print('done',start+len(J0),'/',len(J),'last',J0[-1][0],flush=True)
print('PASS unified complete h',h,'requested fixed exception count',ex,'covering',len(J),'actual labelled high types after algebraic shape restrictions',flush=True)

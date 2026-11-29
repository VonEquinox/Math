"""Classify supports of rank-one global calibration defect C(V) over the ten genuine fixed faces; true K5 target stabilizer only."""
from pathlib import Path
from itertools import combinations
from residual_screen import div
from refined_cnf import best_fooling,encode
import json,subprocess,gzip,tempfile,shutil,hashlib,sys
p=Path(__file__).resolve().parent;t=p/'nativeGraph';c=t/'cal1';c.mkdir(exist_ok=True);P=json.load((t/'K5rank4_poly.json').open());S0=json.load((t/'forced233699955_1.json').open());S=[[tuple(q)for q in r]for r in S0['S']];K=json.load((t/'K5rank6profileSpace.json').open());fixed=K['rows'];H=P['axes'];norm=lambda r:tuple(div(v,next(z for z in r if any(z)))for v in r);N=list(map(norm,S));J=S0['columns'];G=[]
for l in(p/'eleven_native/H3target.dat').open():
 g=list(map(int,l.split()));I={j for j in range(30)if S0['m']>>j&1}
 if {g[k]for k in I}!=I:continue
 j0=[J.index(g[i])for i in J];g0=[N.index(norm([q[j]for j in j0]))for q in S];G.append(tuple(fixed.index(g0[j])for j in fixed))
orbits={}
for m0 in range(1,1024):
 g={sum(1<<a[j]for j in range(10)if m0>>j&1)for a in G};orbits[min(g)]=g
assert sum(map(len,orbits.values()))==1023
def sub(m):return [S[i]for j,i in enumerate(fixed)if m>>j&1]
def risk(m,deg=5):
 T=sub(m);A=best_fooling(T,0.12)
 if len(A)>deg:(c/f'{m}.fool{deg}').write_text(json.dumps(A));return 'fool'
 with tempfile.TemporaryDirectory(prefix='r4calE',dir='/tmp/ico9sixpure')as w:
  d=Path(w);f=d/'f';raw=d/'proof';pr=d/'trim';encode(T,deg,f,A,True,True,False);q=subprocess.run([p.parent/'ico_mining/external/Cadical/build/cadical','-q','-t','22','--no-binary',f,raw],capture_output=True,text=True)
  if q.returncode!=20:return 'SAT_relax'if q.returncode==10 else'OPEN'
  ck=subprocess.run(['/tmp/ico_drattrim',f,raw,'-l',pr],check=True,text=True,capture_output=True);assert 's VERIFIED'in ck.stdout
  op=c/f'{m}.w{deg}.gz'
  with gzip.open(op,'wb')as a,pr.open('rb')as b:shutil.copyfileobj(b,a)
  (c/f'{m}.w{deg}.json').write_text(json.dumps({'m':m,'A':A,'h':hashlib.sha256(f.read_bytes()).hexdigest(),'p':hashlib.sha256(op.read_bytes()).hexdigest()}));return 'PROVED'
if __name__=='__main__':
 from collections import Counter
 print('actual stabilizer',len(G),'all nonempty fixed facet orbits by sizes',dict(Counter(m.bit_count()for m in orbits)),flush=True);(c/'orbits.json').write_text(json.dumps({m:sorted(v)for m,v in orbits.items()},separators=(',',':')));h,deg,sh,mo=map(int,sys.argv[1:]);R=[m for m in sorted(orbits)if m.bit_count()==h]
 for j,m in enumerate(R):
  if j%mo==sh:print('subset lower',m,'size',h,'budget',deg,'physical orbit',len(orbits[m]),risk(m,deg),flush=True)

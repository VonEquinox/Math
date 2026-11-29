"""Affirmative heuristic, fixes only unit rows in selected small profiles; a failure or timeout is never used for a lower bound. Accepts only independently recomputed 64-point literal witness."""
from pathlib import Path
import tempfile,subprocess,sys,os,json,random
from itertools import product
p=Path(__file__).resolve().parent;d=p.parents[1]/'pair_small_exact';k=int(sys.argv[1]);phase=int(sys.argv[2]);cl=float(sys.argv[3]);r=(29*k+11)//12;F=p/'positive_real_spectrum'
with tempfile.TemporaryDirectory() as z:
 t=Path(z);rr=(d/'reduce.py').read_text().replace('assert 0<=R<=10','assert 0<=R<=55').replace('all true max traces have unit','unit-only positive search; nonunits NOT excluded')
 (t/'reduce.py').write_text(rr);subprocess.run([sys.executable,'-B',t/'reduce.py',str(k),str(r)],check=True)
 Z=json.loads((t/f'k{k}m{r}/jobs.json').read_text());X=t/f'k{k}m{r}';cs=[]
 def gen(z,i,v):
  if i==6:cs.append(tuple(1-u for u in v+(z,)))
  else:
   for b in range(z+1):gen(z-b,i+1,v+(b,))
 gen(5,0,());J=[];rnd=random.Random(26373+phase)
 for i,(f,a,b,c,e,P,T,h,G)in enumerate(Z):
  if a or b>1 or c>7 or e>9 or h>8 or not h or P>5 or T>12:continue
  if min(c,e)>5:continue
  # First near the actually present case26 type; add nonzero marks when budget permits.
  sc=abs(e-6)*.6+abs(c-3)*.45+abs(P-2)*.55+abs(T-3)*.18+abs(h-2)*.2+(b!=0)*1.5
  J.append((sc+rnd.uniform(0,7),i))
 J.sort();print('selected',len(J),'first',[(i,Z[i][1:8])for s,i in J[:5]],flush=True)
 env={**os.environ,'TARGET_K':str(k),'TARGET_M':str(r)}
 for kk,(s,i)in enumerate(J[:700]):
  f,a,b,c,e,P,T,h,G=Z[i];hf=t/'high';lf=t/'low';A=t/'j1';B=t/'j2';A.write_text(f'{X/f} {a} {b} {c} {e} {P} {hf}\n');B.write_text(f'{X/f} {hf} {lf}\n')
  try:
   u=subprocess.run([d/'bin/high',A],env=env,timeout=cl,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
   if u.returncode:continue
   v=subprocess.run([d/'bin/low',B],env=env,timeout=cl*4,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
  except subprocess.TimeoutExpired:continue
  if v.returncode==7:
   cols=[int(j)for j in next(l for l in lf.read_text().splitlines()if l.startswith('TRUE')).split('original ids')[-1].split()];R=[cs[j]for j in cols];y=[sum(sum(c[j]for j in range(6)if t>>j&1)==1 for c in R)for t in range(64)];assert len(R)==r and y[0]==0 and y[3]==h and min(y[s]for s in range(1,64)if s!=3)>=k
   fn=F/f'free-k{k}-m{r}.json';fn.write_text(json.dumps(dict(k=k,m=r,actual_h=h,group=f'short original unit profiles {i}',planes=[(1,c)for c in R],hits=y),separators=(',',':')));print('NATIVE',k,r,h,i,flush=True);break
  if kk%30==0:print('pass',kk,i,flush=True)

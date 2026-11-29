"""Only affirmative construction. Delete or slightly replace true rows of larger covers; replay in literal native coordinates before retaining anything."""
from pathlib import Path
from itertools import combinations_with_replacement as cw
from collections import Counter
import numpy as np,sys,json,random
from scipy.optimize import milp,Bounds,LinearConstraint
p=Path(__file__).resolve().parent;full=json.loads((p/'spectrum_release/certificates.json').read_text());strict=json.loads((p/'strict_spectrum_release/certificates.json').read_text());physical=p.parents[1]/'pair_small_exact'/'q26_audit';out=p/'positive_real_spectrum';Klist=[int(x)for x in sys.argv[1].split(',')];offset=int(sys.argv[2]);secs=float(sys.argv[3]);q=3;C=sorted(tuple(1-z.count(i)for i in range(7))for z in cw(range(7),5));M=np.array([[sum(c[i]for i in range(6)if s>>i&1)==1 for c in C]for s in range(64)],int);ii={c:i for i,c in enumerate(C)};V=[s for s in range(1,64)if s!=q];S=[]
for fname in physical.glob('FREE_k26*.json'):
 z=json.loads(fname.read_text());S.append((26,Counter(map(tuple,z['rows'])),fname.name))
for b in strict['blocks']+full['blocks']:
 if b['k']<37:S.append((b['k'],Counter({tuple(c):u for c,u in b['hyperplanes']}),f'spectrum original {b["k"]}'))
for f in list(out.glob('*.json'))+list((p/'positive_spectrum').glob('k*.json')):
 z=json.loads(f.read_text())
 if z['k']>36:continue
 rr=z.get('planes');cc=z.get('rows')
 if rr and all(d==1 and tuple(c)in ii for d,c in rr):Q=Counter(tuple(c)for d,c in rr)
 elif cc and all(len(c)==7 and tuple(c)in ii for c in cc):Q=Counter(map(tuple,cc))
 else:continue
 S.append((z['k'],Q,f.name))
S=[a for a in S if a[0]in(22,23,26)];rng=random.Random(19918+offset);rng.shuffle(S)
def find(target,r,st,base,zid,extra):
 x0=np.array([base[c]for c in C]);take=np.arange(462)if extra else np.flatnonzero(x0)
 if st:take=take[M[3,take]==0]
 if not len(take):return
 if sum(x0[take])+extra<r:return
 B=M[np.ix_(V,take)];F=B if not extra else np.vstack((B,(x0[take]==0)))
 l=np.r_[[target]*62,0]if extra else np.full(62,target);u=np.r_[[r]*62,extra]if extra else np.full(62,r)
 F=np.vstack((F,np.ones(len(take))));l=np.r_[l,r];u=np.r_[u,r]
 a=milp(np.zeros(len(take)),integrality=np.ones(len(take)),bounds=Bounds(0,x0[take]+extra),constraints=LinearConstraint(F,l,u),options={'time_limit':secs})
 if a.x is None:return
 x=np.rint(a.x).astype(int);R=[C[j]for z,j in zip(x,take)for _ in range(z)];h=[sum(sum(c[i]for i in range(6)if s>>i&1)==1 for c in R)for s in range(64)]
 if len(R)!=r or min(h[s]for s in V)<target or h[0]or(st and h[3]):return
 f=out/f'{"strict" if not h[3]else "free"}-k{target}-m{r}.json'
 if not f.exists():f.write_text(json.dumps(dict(k=target,m=r,actual_h=h[3],group='subdeck '+zid,planes=[(1,c)for c in R],hits=h),separators=(',',':')));print('NATIVE',target,r,h[3],zid,flush=True)
for extra in(0,1,2,3,5):
 for st in(False,):
  for k in Klist:
   r=(29*k+11)//12+int(k%60 in(7,12,19,24,31,36,43,48));fn=out/f'strict-k{k}-m{r}.json';fn2=out/f'free-k{k}-m{r}.json'
   for n,b,zid in S:
    if fn.exists()or(not st and fn2.exists()):break
    if not(k<n<=k+13)or sum(b.values())+extra<r:continue
    find(k,r,st,b,zid,extra)
  print('phase',extra,st,flush=True)

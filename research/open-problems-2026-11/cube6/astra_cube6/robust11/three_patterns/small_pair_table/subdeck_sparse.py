from pathlib import Path
from collections import Counter
from itertools import combinations_with_replacement as cw
import sys,numpy as np,json,random,os,warnings
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;src=p.parent;out=src/'positive_real_spectrum';ext=src.parents[1]/'pair_small_exact/q26_audit';mode=sys.argv[1];rng=random.Random(int(sys.argv[2]));tim=float(sys.argv[3]);st=mode=='strict';goals={'strict':[(22,54),(20,49),(19,47),(9,23),(4,11),(6,15),(7,18),(8,20),(5,14)],'free':[(13,32),(5,13)]}[mode]
def rows(q):
 if'planes'in q:return q['planes']
 if'rows'in q:return [(1,c)for c in q['rows']]
 return [(1,c)for c,t in q['hyperplanes'] for _ in range(t)]
A=[]
for f in list(out.glob('*.json'))+list(ext.glob('FREE_k26*.json'))+list((src/'positive_spectrum').glob('*.json')):
 q=json.loads(f.read_text());Q=rows(q);C=Counter((d,tuple(c))for d,c in Q);N=q.get('k',26)
 if N>35:continue
 A.append((N,C,f.name))
for ff in ['strict_spectrum_release/certificates.json','spectrum_release/certificates.json']:
 for q in json.loads((src/ff).read_text())['blocks']:
  if q['k']<=36:A.append((q['k'],Counter((d,tuple(c))for d,c in rows(q)),ff+str(q['k'])))
U=[(1,tuple(1-z.count(i)for i in range(7)))for z in cw(range(7),5)]
record=set();V=[s for s in range(1,64)if s!=3]
def ready(k,m):return (out/f'strict-k{k}-m{m}.json').exists()or(not st and (out/f'free-k{k}-m{m}.json').exists())
def eval(k,m,base,source,extra,alt):
 if ready(k,m):return
 J=[z for z in base if(not st or sum(z[1][:2])!=z[0])];nbase=len(J)
 if extra:J+=rng.sample([z for z in U if z not in base and(not st or sum(z[1][:2])!=z[0])],min(alt,sum(z not in base and(not st or sum(z[1][:2])!=z[0])for z in U)))
 n=len(J);uc=[base.get(z,0)+(1 if extra else 0)for z in J];key=(k,tuple(J),tuple(uc)); 
 if key in record:return
 record.add(key);B=np.array([[int(sum(c[j]for j in range(6)if v>>j&1)==d)for d,c in J]for v in range(64)],int)
 if sum(uc)<m or min((B[V]@uc))<k:return
 T=np.vstack([B[V],np.ones(n)]);L=np.r_[[k]*62,m];H=np.r_[[100]*62,m]
 if extra:T=np.vstack((T,[int(t>=nbase)for t in range(n)]));L=np.r_[L,0];H=np.r_[H,extra]
 sol=milp(np.array([rng.uniform(0,1e-5)for _ in range(n)]),integrality=np.ones(n),bounds=Bounds(0,uc),constraints=LinearConstraint(T,L,H),options={'time_limit':tim,'threads':1,'mip_rel_gap':0.0})
 if sol.x is None:return
 x=np.rint(sol.x).astype(int);h=B@x
 if np.any(x<0)or sum(x)!=m or min(h[V])<k or h[0]or(st and h[3]):return
 R=[z for z,mu in zip(J,x)for _ in range(mu)];fn=out/f'{"free"if h[3]else"strict"}-k{k}-m{m}.json'
 if not fn.exists():fn.write_text(json.dumps(dict(k=k,m=m,actual_h=int(h[3]),planes=R,hits=h.tolist(),group='restricted split '+source),separators=(',',':')))
 print('NATIVE',k,m,h[3],source,flush=True)
for extra,alt in [(0,0),(1,15),(1,50),(2,45),(3,70),(4,75),(8,100)]:
 for k,m in goals:
  if ready(k,m):continue
  arr=[(n,Q,f)for n,Q,f in A if n>k and(not st or sum(mu for (d,c),mu in Q.items()if c[0]+c[1]!=d)>=m-2)]
  arr.sort(key=lambda t:(abs(t[0]-2*k)*.1+rng.random(),t[0])); 
  for n,Q,f in arr[:28]:eval(k,m,Q,f,extra,alt)
  print('pass',k,extra,alt,len(record),flush=True)

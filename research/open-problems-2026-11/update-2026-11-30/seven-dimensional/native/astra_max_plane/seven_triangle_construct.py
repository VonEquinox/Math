"""Positive 17/6 search from genuine 5D 14/6 templates, with a triangle on the three split labels.
Fixing actual 5D restrictions is NOT a proof of impossibility if search fails."""
import itertools,json,sys,os,random,warnings,numpy as np
from collections import Counter
from pathlib import Path
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
warnings.filterwarnings('ignore');P=Path(__file__).parent;B0=P.parent/'astra_cube6'/'small';native={}
for l in (P.parent/'astra_clifton4/real_orbits5.tsv').read_text().splitlines():
 d,*x,sz=map(int,l.split())
 for a in set(itertools.permutations(x)):
  V=[0]
  for c in a[:5]:V+=[z+c for z in V]
  h=sum(1<<(s-1)for s in range(1,32)if V[s]==d);native[h]=(d,a,V)
def run(I,H,sec,rel):
 cand=[];ind=[];coef=[];m=len(H)
 for j,h in enumerate(H):
  d,a,V=native[h];vals=set(V);S=set();v=np.array(V)
  for t,u in itertools.product(vals,repeat=2):S.add((t,u));S.add((t,u-t+d));S.add((u-t+d,t))
  for t,u in S:
   w=np.concatenate([v==t,v==u,v==(t+u-d)]);cand.append(w);ind.append(j);coef.append((d,a,(d-t,d-u)))
 A=np.vstack([np.array(cand).T,np.array([np.array(ind)==j for j in range(m)])]).astype(int);nb=len(cand);low=np.array([4]*96+[1]*m);hi=np.array([np.inf]*96+[1]*m)
 # All three upper sheets equivalent; require one nondecreasing? not for individual slots simultaneously.
 z=linprog(np.zeros(nb),A_ub=-A[:96],b_ub=-low[:96],A_eq=A[96:],b_eq=low[96:],bounds=(0,1),options=dict(threads=1));
 if z.x is None:return 'LP'
 if rel:return 'LPOK'
 r=milp(np.zeros(nb),integrality=np.ones(nb),bounds=Bounds(0,np.ones(nb)),constraints=LinearConstraint(A,low,hi),options=dict(time_limit=sec,threads=1,mip_rel_gap=1.,random_seed=72+I))
 if r.x is None:return str(r.status)
 y=np.rint(r.x).astype(int);assert np.all(A@y>=low)and np.all((A@y)[96:]==1);L=[]
 for i in np.flatnonzero(y):
  d,a,(s,t)=coef[i];v=tuple(a[:5])+(s,t);L.append(dict(den=d,normal=v,mult=1))
 for v in [(1,0),(0,1),(1,1)]:L.append(dict(den=1,normal=(0,)*5+v,mult=1))
 h=[sum(sum(c for j,c in enumerate(b['normal'])if s>>j&1)==b['den']for b in L)for s in range(128)];assert h[0]==0 and min(h[1:])>=6
 out=dict(n=7,k=6,m=17,source='five-six triangle',base=I,planes=L);(P/'certificate_examples'/'small7_k6_m17_triangle.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('YES',I,Counter(h[1:]),flush=True);return 'YES'
if __name__=='__main__':
 L=[list(map(int,l.split()))for l in (B0/'all144k6.txt').read_text().splitlines()];inds=list(range(len(L)));random.Random(353).shuffle(inds);j,step,secs,rel=map(int,sys.argv[1:]);
 for i in inds[j::step]:
  s=run(i,L[i],secs,rel);print(i,s,flush=True)
  if s=='YES':break

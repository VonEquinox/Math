"""Rows lower/upper and individually capped multiplicities; all bounds exact from point budgets, marked restrictions, or symmetries."""
import numpy as np,sys,os
from pathlib import Path
from itertools import combinations,permutations
E=list(combinations(range(8),2))
if not os.environ.get('SEVEN_IGNORE_CHARGE'):
 from seven_pack_sat import charges
for fn in sys.argv[2:]:
 g=int(Path(fn).stem[1:]);J=np.load(fn);t=int(J['remainder']);req=J['req'];V=[tuple(map(int,v))for v in J['v']];X=np.unpackbits(J['bits'],axis=1,bitorder='little')[:,1:].astype(int);ed=[e for i,e in enumerate(E)if g>>i&1];H=np.zeros((len(V),len(ed)),dtype=int) if os.environ.get('SEVEN_IGNORE_CHARGE') else np.array([charges(v,ed)for v in V]);y=J['weights'];cap=X@y.T;M=cap.max(axis=0);slack=t*M-req@y.T;assert min(slack)>=0
 rows=list(X.T)+list(H.T>0);lo=list(req)+[0]*len(ed);hi=list(np.minimum(t,req+np.min(np.where(y.T>0,slack//np.maximum(1,y.T),t).astype('int64'),axis=1)))+[2]*len(ed)
 # add root discrepancy occupation caps for subsets, sound integer Chebyshev.
 seen=set()
 for j,s in enumerate(slack):
  d=M[j]-cap[:,j]
  for i in range(1,t):
   w=d*(i+1)>s;key=(i,w.tobytes());
   if key not in seen and sum(w)>i:rows.append(w);lo.append(0);hi.append(i);seen.add(key)
 U=[int(min([t]+[s//z for s,z in zip(slack,M-c)if z>0]+[a for a,b in zip(hi,np.array(rows)[:,i])if b]+[t-r for r,a in zip(req,x)if not a])) if max(h)<2 else 0 for i,(c,x,h)in enumerate(zip(cap,X,H))]
 G={tuple(p)for p in permutations(range(8))if {tuple(sorted((p[a],p[b])))for a,b in ed}==set(ed)};I={v:i for i,v in enumerate(V)}
 U=[min(U[I[w]]if w in I else 0 for w in ((v[0],)+tuple(v[j+1]for j in p)for p in G))for v in V];idx=np.flatnonzero(U);rr=[j for j,row in enumerate(rows)if lo[j] or hi[j]<t];out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
 with (out/f'g{g}.dat').open('w')as f:
  print(t,len(rr),len(idx),file=f);print(*(lo[j]for j in rr),file=f);print(*(hi[j]for j in rr),file=f)
  for i in idx:print(U[i],i,''.join(str(int(rows[j][i]))for j in rr),file=f)

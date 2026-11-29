"""Search upper; any positive is verified on all native cube vertices without floating-point assumptions."""
from itertools import combinations_with_replacement
from collections import Counter
from pathlib import Path
from fractions import Fraction
import numpy as np,scipy.optimize as so,sys,json
p=Path(__file__).resolve().parent;k=int(sys.argv[1]);r=int(sys.argv[2]);out=p/f'pair-free-k{k}-m{r}.json'
exec((p/'pair28_every_h.py').read_text().split('for gs in Gset:')[0].replace("hvals=list(map(int,sys.argv[1:]))or[5,1,4,3,2,6,7,8,9,10,11,12,13,14,15]","hvals=[]"))
out=p/f'pair-free-k{k}-m{r}.json'
for gi,gs in enumerate(Gset):
 G=gen(gs);seen=set();orbs=[]
 for i,c in enumerate(rows):
  if i in seen:continue
  v=sorted({ix[tuple(c[j]for j in g)]for g in G});seen.update(v);orbs.append(v)
 H=np.array([N[:,v].sum(axis=1)for v in orbs]).T;sz=np.array(list(map(len,orbs)));M=np.unique(H[V],axis=0);T=np.vstack([M,sz]);size=len(orbs);go=so.milp(np.zeros(size),bounds=so.Bounds(0,r//sz),integrality=np.ones(size),constraints=so.LinearConstraint(T,[k]*len(M)+[r],[r]*len(M)+[r]),options={'time_limit':12});print('try',gi,'group',len(G),go.message,flush=True)
 if go.x is None:continue
 u=np.rint(go.x).astype(int);R=[rows[j]for n,rr in zip(u,orbs)for _ in range(n)for j in rr];y=[sum(sum(c[j]for j in range(6)if v>>j&1)==1 for c in R)for v in range(64)];assert len(R)==r and y[0]==0 and min(y[v]for v in V)>=k;out.write_text(json.dumps(dict(k=k,m=r,actual_h=y[3],rows=R,hits=y),separators=(',',':')));print('NATIVE',r,k,y[3],Counter(y[v]for v in V),flush=True);break

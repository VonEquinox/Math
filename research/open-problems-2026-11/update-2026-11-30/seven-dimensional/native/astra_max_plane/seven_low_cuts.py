"""Complete candidates for the few-cut branch: a fixed four-layer point weighting, with optimal profile 8820 for every noncut row incl wedge. Starting budget is 917 or 3857. Fully native small pack."""
from pathlib import Path
import sys,numpy as np
from itertools import permutations,combinations
from seven_graph_joint_price import TABS,rowvals,unpack,cut
from scipy.optimize import linprog
from collections import Counter
P=Path(__file__).parent;N=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=np.int8);ly=np.array([min(s.bit_count(),8-s.bit_count())-1 for s in range(1,128)]);ww=np.array([660,5,184,243])[ly];E=list(combinations(range(8),2))
def go(g,path):
 ec=[j for j in range(28)if g>>j&1];p=len(ec);t=19-p;r=np.maximum(0,7-cut[:,ec].sum(axis=1));lb=r@ww-(t-1)*8820;S=[];cnt=0
 for d,a in [(v[0],v[1:9])for v in (list(map(int,l.split()))for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:])]+[(2,[0]*5+[1,1,2])]:
  if a==[0]*6+[1,1]:continue
  cost=int((N@a==d)@ww);assert cost<=8820
  if cost>=lb:S.extend((d,*b)for b in set(permutations(a)))
 V=np.array(S,dtype=np.int16);X=(N@V[:,1:].T==V[:,0]).T;X=np.ascontiguousarray(X);print('start',g,p,t,lb,len(S),flush=True)
 weights=[ww];Q=np.max(X@ww);S=int(r@ww);K=np.flatnonzero(X@ww>=S-(t-1)*Q);V=V[K];X=X[K];rng=np.random.default_rng(g)
 for a in range(28):
  n=len(X);d=np.maximum(.01,r+rng.normal(0,[0,.1,.2,.4][a%4],127));F=np.empty((0,127));J=rng.choice(n,min(n,400),replace=False)
  for _ in range(80):
   z=linprog(-d,A_ub=X[J],b_ub=np.ones(len(J)),bounds=(0,1),options=dict(threads=1));y=z.x;v=X@y
   if v.max()<=1.0000001:break
   K=np.argpartition(-v,min(n-1,72))[:min(72,n)];J=np.union1d(J,K)
  w=np.rint(y*10**6).astype(int);v=X@w;Q=v.max();S=int(r@w);weights.append(w)
  if S>t*Q:print('dualNO',g,a,len(X),S-t*Q,flush=True);return
  K=np.flatnonzero(v>=S-(t-1)*Q);V=V[K];X=X[K]
 print('pack',g,len(X),flush=True);xx=np.packbits(np.c_[np.zeros(len(X),dtype=X.dtype),X],axis=1,bitorder='little');path.mkdir(parents=True,exist_ok=True);np.savez_compressed(path/f'g{g}.npz',remainder=t,req=r,v=V,bits=xx,weights=np.array(weights),complete=True)
if __name__=='__main__':
 for g,p,t in np.loadtxt(sys.argv[1],dtype=int,ndmin=2):
  if p in [1,2]:go(int(g),Path(sys.argv[2]))

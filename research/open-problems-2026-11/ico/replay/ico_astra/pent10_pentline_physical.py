"""All potential physical native D when exactly six strong failures and five of them lie in one actual five-slot plane. The five nondegenerate positive circuits form a polygon in a two-dimensional coordinate face, hence their five distinct native images are on one true physical plane; at a true rank-three section all fifth-plane K normals are proportional. The one remaining nonzero contraction, modulo all five weak rows of the removed pentagon, must lie in the span of those five stress vectors (actual integer left nullspace). This argument does not use a maximal carrier or a 36-vertex assumption."""
from pathlib import Path
import sys,json
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];O=h/'pent10_fivefour'
from itertools import combinations
from collections import Counter
def positions():
 from reflection_search import vs,fs,cross,diff,dot,O,G
 from sympy import Matrix
 F=set(fs[0]);A=Matrix([[((1 if len(f)==3 else -1)if j in f else 0)for f in fs]for j in range(30)]);Z=Matrix.hstack(*A.T.nullspace());assert A.rank()==25;K=Z[sorted(F),:].nullspace();assert len(K)==1;H={j for j in range(30)if(Z[j,:]*K[0])[0]==0};assert len(H)==20 and F<=H
 sec=set()
 for a,b,c in combinations(range(30),3):
  n=cross(diff(vs[b],vs[a]),diff(vs[c],vs[a]));assert n!=(O,O,O)
  v=dot(n,vs[a]);L=frozenset(j for j,p in enumerate(vs)if dot(n,p)==v and j not in F)
  if len(L)>=5:sec.add(L)
 P={tuple(s)for e in sec for s in combinations(sorted(e),5)};laws={tuple(sorted((*p,t)))for p in P for t in H-F-set(p)};G0=[g[32:]for g in G if g[0]==0];assert len(G0)==10
 cls=set();ID=set()
 for w in laws:
  if w in ID:continue
  orb={tuple(sorted(g[i]for i in w))for g in G0};assert orb<=laws;ID|=orb;cls.add(min(orb))
 assert ID==laws
 print('PASS exact native five-groups',len(P),'outside missing pentagon; light row in',len(H-F),'potential native positions after mandatory contraction; literal failed-six masks',len(laws),'target stabilizer classes',len(cls),flush=True)
 return sorted(cls)
def run(k,s):
 import gamma_dd_census as g
 from gamma_fast_verify import A,B,E
 from reflection_search import fs
 from fractions import Fraction as F
 import subprocess,numpy as np
 from math import lcm
 from scipy.optimize import linprog
 from scipy.sparse import csc_matrix
 all0=positions();f0=0;keep=[p for p,(i,j)in enumerate(E)if i!=f0];pdir=O/'gamma_pentline';pdir.mkdir(exist_ok=True)
 for ix,d in enumerate(all0):
  if ix%s!=k:continue
  key='_'.join(map(str,d));fn=pdir/(key+'.json');D=tuple(sorted((*fs[0],*d)))
  H=[a for j,a in enumerate(A)if j not in D];v=subprocess.run(['/tmp/ico_gam_dd'],input=' '.join(map(str,[len(H),*(v for r in H for v in r)]))+'\n',capture_output=True,text=True,check=True);nr,mx,_,*L=map(int,v.stdout.split());assert 1 in L and len(L)==nr and all(r==1 or not(r&1)for r in L);L=[r for r in L if not(r&1)]
  M=[sum(1<<i for i,r in enumerate(L)if r>>j&1)for j in range(32)];m=(1<<len(L))-1;b=[m^sum([])for _ in range(30)]
  for j,x in enumerate(B):
   T=0
   for i in range(32):
    if x>>i&1:T|=M[i]
   b[j]=m^T
  X={m};Q=[m];Y=set()
  while Q:
   u=Q.pop()
   for w in b:
    t=w&u
    if not t or t in X:continue
    X.add(t);Q.append(t);r=sum(1<<i for i in range(32)if M[i]&t);c=sum(1<<j for j,y in enumerate(B)if not(y&r));assert c;Y.add((r,c))
  Y=sorted(Y);rows=np.asarray(Y,dtype=np.uint64);em=((rows[:,0]>>g.er[keep])&(rows[:,1]>>g.ec[keep])&1).astype(np.uint8);assert np.all(em.sum(axis=1)>0);_,ix0=np.unique(np.packbits(em,axis=1),axis=0,return_index=True)
  if fn.exists():w=[(i,F(x))for i,x in json.loads(fn.read_text())['weights']]
  else:
   r=linprog(np.ones(len(Y)),A_ub=-csc_matrix(em[ix0].astype(float)),b_ub=-np.ones(len(ix0)),bounds=(0,None),method='highs');assert r.success
   w=[(keep[int(ix0[i])],F(float(x)).limit_denominator(1000000))for i,x in enumerate(-r.ineqlin.marginals)if x>1.e-9]
  q=g.audit(Y,w);t=dict(weights=[(i,str(v))for i,v in w],q=str(q),rays=len(L),rects=len(Y));assert not fn.exists()or json.loads(fn.read_text())==json.loads(json.dumps(t));fn.write_text(json.dumps(t,separators=(',',':'))+'\n')
  print('DONE',ix,key,'rays',len(L),'maximal',len(Y),'score',q,'BOUND' if q>10 else 'OPEN',flush=True)
if __name__=='__main__':
 if len(sys.argv)==1:positions()
 else:run(*map(int,sys.argv[1:]))

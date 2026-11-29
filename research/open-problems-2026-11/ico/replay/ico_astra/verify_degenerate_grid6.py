"""For every geometrically possible 2-by-3 target grid, independently prove an uncovered positive slack. This verifier uses no LP in replay; geometrically valid grid orbits can be regenerated separately in gale_degenerate_grid6.py."""
from gale_degenerate_grid6 import *
from gale_partial_deformation import info
from gale_full_vertex_space import ker
from verify_full_vertex_cover import dotq,su
from left_fiber import ref
from construct_ico import U
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
def run(replay=False):
 S,B,A,K=info();W=list(zip(*ker(A)));X=json.loads((here/'gale_degenerate_grid6_all.json').read_text());counts=Counter();evidence=[]
 f=here/'gale_degenerate_grid6_witnesses.json';saved=json.loads(f.read_text())if replay else None
 if not replay:Y=json.loads((here/'full_vertex_cones30_1.json').read_text())['positive']
 @lru_cache(None)
 def scope(T):
  z=0
  for j in T:z|=B[j]
  I=[i for i in range(32)if z>>i&1];K=ker([W[i]for i in I]);return [[dotq(w,h)for h in K]for w in W]
 def blocked(T,row,cert=None):
  H=scope(T);dt=len(H[0])
  if all(x==O for x in H[row]):assert cert in (None,[]);counts['linear']+=1;return []
  if cert is None:
   M=np.array([[float(fl(x))for x in h]for h in H]).T;d=linprog(np.ones(len(H)),A_eq=M,b_eq=-M[:,row],bounds=(0,None),method='highs');assert d.success,(T,row,d.message);J=[i for i,v in enumerate(d.x)if v>1.e-8];L=[[H[j][i]for j in J]+[neg(H[row][i])]for i in range(dt)];pi,R=ref(L);assert pi==list(range(len(J)));cert=[[j,[str(x)for x in R[i][-1]]]for i,j in enumerate(J)]
  out=[(i,tuple(Q(v)for v in t))for i,t in cert];assert all(sign(w)>0 for i,w in out);assert all(add(H[row][k],su(mul(w,H[i][k])for i,w in out))==O for k in range(dt));counts['positive Farkas']+=1;return cert
 for ix,s in enumerate(X):
  G0=s['grid'];P=[p[0]for p in G0];T=[p[1]for p in G0];B0=[tuple(sorted(P)),tuple(sorted(T))]
  if not replay:
   def rows(A):
    mask=sum(1<<j for j in A);return sum(1<<i for i in range(32)if any(r>>i&1 and not(mask&~c)for r,c in Y))
   fits=[]
   for a,(u,v)in enumerate(G0):
    rs=rows((u,v))
    for z,j in enumerate((u,v)):
     F=rs|rows(B0[z]);fits.extend((a,z,j,i)for i in range(32)if S[i][j]!=O and not(F>>i&1))
   assert fits;at,z,j,i=min(fits);c1=c2=None
  else:at,z,j,i,c1,c2=saved[ix];assert j==G0[at][z]and S[i][j]!=O
  c1=blocked(B0[z],i,c1);c2=blocked(tuple(sorted(G0[at])),i,c2);evidence.append([at,z,j,i,c1,c2])
 assert len(X)==91 and sum(s['mult']for s in X)==5270
 if not replay:f.write_text(json.dumps(evidence,separators=(',',':'))+'\n')
 print('PASS 91/91 H3 orbits (5270 oriented-grid classes modulo row/column swaps in the target) have an uncovered actual positive cell; 182 one-label annihilator checks',counts,flush=True)
if __name__=='__main__':run('replay'in sys.argv)

"""Actual projective height kernels of the least expensive rank-six sign orbit.
Two antipodal pairs are killed, fixing a unique functional in the exact
three-dimensional calibrated quotient. No finite-field reduction of a real
candidate is used."""
from real_rays import *
from native_graph_disconnected_k2_types import getray
from native_global_balance_joint_exact import S as SS,Gp,X
from functools import lru_cache
import json
@lru_cache(None)
def actual():
 R,V=getray(0);I=[i for i,v in enumerate(V)if v]
 R=[tuple((k,0)for k in R[i])for i in I];V=[V[i]for i in I];assert len(R)==12
 S,G=data0();j=ref(S)[0];assert len(j)==4
 A=[[r[k]for k in j]+[G[0][i][a]for i in range(3)]for a,r in enumerate(S)]
 Z=[]
 for r in R:
  p,F=ref([v+[w]for v,w in zip(A,r)]);assert p==list(range(7))
  Z.append(tuple(F[i][-1]for i in range(4,7)))
 K=set()
 u=json.loads((H/'nativeGraph/globalBalancedLinearRank6Price.json').read_text())[-1]['q']
 for cp,rp in Gp:
  v=[0]*12
  for i,s in enumerate(u):v[rp[i]]=s
  K.add(min(tuple(v),tuple(-t for t in v)))
 out=[]
 for v in sorted(K):
  Q=ker([p for p,a in zip(Z,v)if not a]);assert len(Q)==1
  u=Q[0]
  z=[sign(sumq(mul(x,y)for x,y in zip(r,u)))for r in Z];assert tuple(v)in [tuple(z),tuple(-a for a in z)]
  out.append((v,u,tuple(sumq(mul(x,y)for x,y in zip(r,u))for r in Z)))
 assert len(out)==15
 return R,V,Z,out
if __name__=='__main__':
 for q,a,c in actual()[-1]:print('true rational quadratic q16 vanishing form',q,a,c)
 print('PASS all 15 actual unoriented physical q16 height constraints',flush=True)

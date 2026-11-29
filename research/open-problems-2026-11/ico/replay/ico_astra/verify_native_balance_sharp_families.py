"""Read literal Q(phi) source/reached-column coefficients; rebuild physical
native slack, never assume support feasibility implies numerical reachability.
One degree/facet source's ability to reach two columns globally is also checked;
this is a sharp LOCAL family, and not an 11-term completion of the full matrix."""
from native_global_balance_capacity import *
from fractions import Fraction as F
from itertools import product
def a(x,y):return x[0]+y[0],x[1]+y[1]
def mult(x,y):u,v=x;s,t=y;return u*s+v*t,u*t+v*s+v*t
def su(q):return reduce(a,q,(0,0))
def number(x):return tuple(map(F,x))
def verify():
 SS,X,co=ge();G,H=getray(0);G=[v for v,d in zip(G,H)if d.bit_count()>=2];raw=load(False)
 for n,k in [(4,4),(5,5),(6,7)]:
  zz=json.load((T/f'globalBalancedSharp{n}_{k}.json').open());J=zz['j'];assert len(J)==k and len(set(J))==k and len(zz['u'])==len(zz['v'])==n;U=[];V=[];occ=[]
  for rr,v in zip(zz['u'],zz['v']):
   rr={int(i):mult((4,0),number(x))for i,x in rr.items()};v=[number(x)for x in v];assert rr and all(sign(x)>0 for x in rr.values())and all(sign(x)>=0 for x in v);u=[su(mult((G[i][f],0),x)for i,x in rr.items())for f in range(32)];assert all(su(mult((c,0),x)for c,x in zip(r,u))==(0,0)for r in A);U.append(u);V.append(v);possible=[j for j in range(30)if all(raw[i][j]!=(0,0)or x==(0,0)for i,x in enumerate(u))];active={j for x,j in zip(v,J)if sign(x)>0};assert active.issubset(possible)and len(set(possible)-set(J)|active)>=2;occ.append(len(active))
  for l,j in enumerate(J):
   for i in range(32):assert su(mult(u[i],v[l])for u,v in zip(U,V))==tuple(raw[i][j])
  print('PASS local, honest exact physical attained',n,'labels',k,'columns',J,'source occupancies within chosen targets',occ, '; each label can have a second positive use without spoiling any chosen column.',flush=True)
if __name__=='__main__':verify()

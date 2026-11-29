"""Actual all-real three-level balanced 4-section budget20. The earlier complete envelope sweep showed the only orbit allowing twenty is blocks (1,12,50), t>=phi^2, finite. Test symbolic affine endpoints at t=t0+u, u>=0, not just one numerical favorable slope."""
from polar_threelevel_pencils import *
from itertools import combinations
from collections import Counter
from fractions import Fraction as Q
import sys,json
h=Path(__file__).resolve().parent
def affine():
 A,U,L=data();R=json.loads((h/'polar_threelevel_pencils.json').read_text());assert R[2]['blocks']==[1,12,50]and R[2]['orbit']==30
 cand=[(i,b[0],None if b[1]is None else tuple(map(Q,b[1])))for i,b in enumerate(R[2]['Z'])if b[2]==20];assert list(range(155,175))==[i for i,_,_ in cand]and cand[0][1:] ==('event',(Q(1),Q(1)))and cand[-1][1]=='interval-right';t0=cand[0][2];a,b,c=R[2]['blocks'];X=[{},{}];E=[]
 for j,e in enumerate(L):
  coeff=[tuple(sumq(U[e[k]][i]for k in range(6)if m>>k&1)for m in(a,b))for i in range(30)];g0=[add(y,mul(t0,z))for y,z in coeff];g1=[z for y,z in coeff];r=[(div(g0[i],S[i][j]),div(g1[i],S[i][j]))for i in range(30)if S[i][j]!=O];ids=[]
  for sg in(1,-1):
   leads=[(v,w)for v,w in r if all(sign(sub(c0,v))*sg>=0 and sign(sub(c1,w))*sg>=0 for c0,c1 in r)];assert leads,'genuine change of active envelope requires further subdivision';q0,q1=leads[0];sgn=lambda z:z if sg==1 else (-z[0],-z[1]);v0=tuple(sgn(sub(v,mul(q0,S[i][j])))for i,v in enumerate(g0));v1=tuple(sgn(sub(v,mul(q1,S[i][j])))for i,v in enumerate(g1));assert all(sign(z)>=0 for z in v0+v1);side=sg==-1;ids.append(X[side].setdefault((v0,v1),len(X[side])))
  E.append(tuple(ids))
 assert [len(y)for y in X]==[8,12];V=[*X[0],*X[1]];E=[(p,len(X[0])+q)for p,q in E];d=Counter(y for x in E for y in x);assert len(d)==20
 actual=[len({y for y,z in V}),len({(y,z)for y,z in V})];print('PASS all u>=0 symbolic canonical endpoint affines; order comparisons certified by BOTH coefficients at phi^2,+infinity; two shores',list(map(len,X)),'degrees',Counter(d.values()),'number exact physical ray vectors at u=0, affine-family',actual,flush=True)
 # Numerically equality of endpoint vectors is possible in principle for a special positive u, but the complete graph-spectrum result says always at least20, while the above 20 candidate endpoints always suffice.
 # At <=20, an actually absent canonical endpoint forces every incident physical target to be supplied with an additional point. Check *all* its missing-set possibilities, not just individually.
 n=20;inc=[sum(1<<i for i,(a,b)in enumerate(E)if j in(a,b))for j in range(n)];cost=[0]*(1<<n);good=[]
 for m in range(1,1<<n):cost[m]=cost[m&(m-1)]|inc[(m&-m).bit_length()-1]
 for m in range(1<<n):
  if cost[m].bit_count()<=m.bit_count():good.append(m)
 mx=[r for r in good if not any(r!=s and not r&~s for s in good)];print('budget20 actual omitted legal sets',len(good),'maximal',mx,'sizes',list(map(int.bit_count,mx)),flush=True)
 return V,E,mx,t0
if __name__=='__main__':affine()

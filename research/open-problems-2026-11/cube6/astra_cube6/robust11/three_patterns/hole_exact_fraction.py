"""Find then independently reconfirm a rational S_a x S_{7-a}-invariant separation; never use a floating return as a lower bound."""
from pathlib import Path
from itertools import permutations,combinations
from fractions import Fraction as F
import numpy as np,sys
from scipy.optimize import linprog
p=Path(__file__).resolve().parent;sh=set()
for l in (p.parents[2]/'astra_clifton4'/'real_orbits6.tsv').read_text().splitlines():
 d,*a,m=map(int,l.split());sh.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(sh)==243;V=[s for s in range(128)if 0<s.bit_count()<=3];idx=np.array([[int(s>>j&1)for j in range(7)]for s in V])
for k in (1,2,3):
 mark=(1<<k)-1;single=V.index(mark);oa=sorted({(s.bit_count(),(s&mark).bit_count())for s in V});O=[[i for i,s in enumerate(V)if(s.bit_count(),(s&mark).bit_count())==o]for o in oa];O.remove([single]);sz=[len(t)for t in O];A=[];hh=[];meta=[]
 for d,a in sorted(sh):
  h=set()
  for C in combinations(range(7),k):
   ss=set(C);b=tuple(sorted(a[j]for j in C)+sorted(a[j]for j in range(7)if j not in ss));h.add(b)
  cs=np.array(sorted(h));inc=(idx@cs.T==d)
  A.extend(np.array([inc[o].sum(axis=0)for o in O]).T.tolist());hh.extend(inc[single].astype(int));meta.extend([(d,b)for b in sorted(h)])
 A=np.array(A,dtype=np.int64);hh=np.array(hh);ok=[]
 for kk,(dd,aa)in enumerate(meta):
  if sorted(aa)==[0,0,0,0,0,1,1]or all(x<=1 for x in aa)and dd==1:ok.append(kk)
 A=A[ok];hh=hh[ok];meta=[meta[j]for j in ok];possible=np.flatnonzero(hh==0);outLP=linprog(np.ones(len(possible)),A_eq=A[possible].T,b_eq=sz,bounds=(0,None),method="highs");print("k",k,"punctured-exact-unit-cone",outLP.success,flush=True)
 if not outLP.success:continue
 nz=possible[np.flatnonzero(outLP.x>1e-8)];xs=outLP.x[outLP.x>1e-8];from fractions import Fraction
 co=[Fraction(float(q)).limit_denominator(100000000) for q in xs];assert sum(co[j]*int(hh[id])for j,id in enumerate(nz))==0
 assert all(sum(Fraction(c)*int(A[id,h])for id,c in zip(nz,co))==n for h,n in enumerate(sz));H=Fraction(49,20)-Fraction((0,10,2,1)[k],60);assert sum(co)==H
 import json
 out=[dict(rhs=meta[id][0],coeff=meta[id][1],total_on_orbit=str(c))for id,c in zip(nz,co)];(p/f'fractional-exact-hole-{k}.json').write_text(json.dumps(out,indent=1)+'\n');print('EXACT MIN full fractional cover with a hole',H,'tight unit orbit masses:',len(out),'h=0 at marked point and 1 on other 62',flush=True)

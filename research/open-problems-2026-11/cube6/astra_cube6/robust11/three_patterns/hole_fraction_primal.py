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
 A=A[ok];hh=hh[ok];meta=[meta[j]for j in ok];f=linprog(hh,A_ub=-A.T,b_ub=-11*np.array(sz),A_eq=np.ones((1,len(A))),b_eq=[27],bounds=(0,None),method='highs');assert f.success
 means=[F(-float(z)).limit_denominator(100000)for z in f.ineqlin.marginals];mm=min(F(int(u))-sum(t*int(v)for t,v in zip(means,row))for u,row in zip(hh,A));assert min(means)>=0
 lower=sum(11*w*z for w,z in zip(sz,means))+27*mm;print('k',k,'face orbits',len(A),'continuous optimum',f.fun,'EXACT lower',lower,'ratings',*[str(t)for t in means],'offset',mm,flush=True)

 nz=np.flatnonzero(f.x>1e-8);out=[(int(meta[j][0]),meta[j][1],F(float(f.x[j])).limit_denominator(100000000))for j in nz];assert sum(z[2]for z in out)==27 and sum(z[2]*int(hh[j])for j,z in zip(nz,out))==0;assert all(sum(z[2]*int(A[j,l])for j,z in zip(nz,out))>=11*n for l,n in enumerate(sz));import json;rec=[dict(rhs=d,coeff=a,total_on_orbit=str(v))for d,a,v in out];(p/f'fractional-27-hole-{k}.json').write_text(json.dumps(rec,indent=1)+'\n');print('PASS exact rational fractional 27 unit sheets, puncture has zero, 62 intact; support orbit count',len(out),flush=True)

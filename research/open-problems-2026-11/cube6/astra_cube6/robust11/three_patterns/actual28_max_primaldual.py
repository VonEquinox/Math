"""Optimize r=28 fixed cardinality averaged fractional model; verify final seven-bucket dual by exact integer arithmetic on every physical type. No lower on integer maximum without actual native witness."""
from collections import Counter
from itertools import permutations
from fractions import Fraction as F
from pathlib import Path
import json,numpy as np
from scipy.optimize import linprog
p=Path(__file__).resolve().parent;rows=set();v=[s for s in range(128)if 0<s.bit_count()<=3 and s!=3];labels=sorted(set((s.bit_count(),(s&3).bit_count())for s in v));inds=[[(s,tuple(i for i in range(7)if s>>i&1))for s in v if(s.bit_count(),(s&3).bit_count())==L]for L in labels];fn=[len(x)for x in inds]
for l in (p.parents[2]/'astra_clifton4/real_orbits6.tsv').open():
 d,*c,m=map(int,l.split());x=c+[2*d-sum(c)];a=set(x)
 for b in a:
  w=x.copy();w.remove(b)
  for s in set(w):
   rest=w.copy();rest.remove(s);rows.add((d,tuple(sorted((b,s)))+tuple(sorted(rest))))
T={}
for d,co in rows:
 y=[sum(sum(co[i]for i in z)==d for t,z in subset)for subset in inds];hq=int(co[0]+co[1]==d);T[tuple(y)+(hq,)]=(d,co)
K=list(T);A=np.array([x[:-1]for x in K]).T;hh=np.array([x[-1]for x in K]);sol=linprog(-hh,A_ub=-A,b_ub=-11*np.array(fn),A_eq=[np.ones(len(K))],b_eq=[28],bounds=(0,None),method='highs');assert sol.success
# Dual y>=0, t with t - sum_i y_i h_i >= qhit per real column. For any complete vector, h<=28*t -11*sum fn_i*y_i.
y=[F(-a).limit_denominator(2000000)for a in sol.ineqlin.marginals];t=F(-sol.eqlin.marginals[0]).limit_denominator(2000000)
assert all(v>=0 for v in y)and all(t-sum(v*z for v,z in zip(y,k[:-1]))>=k[-1]for k in K);cap=28*t-11*sum(v*z for v,z in zip(y,fn));pvec=[F(i).limit_denominator(2000000)for i in sol.x];assert sum(pvec)==28 and all(sum(x*k[i]for x,k in zip(pvec,K))>=11*fn[i]for i in range(7))and sum(v*k[-1]for v,k in zip(pvec,K))==cap
print('PASS fractional optimum max actual hit at 28 faces',cap,'integer upper',cap.numerator//cap.denominator,'bins',labels,fn,'dual t',t,'y',y,'real marked orbits',len(rows),'signatures',len(K))
print('primal',[(tuple(T[k]),str(x))for x,k in zip(pvec,K)if x])

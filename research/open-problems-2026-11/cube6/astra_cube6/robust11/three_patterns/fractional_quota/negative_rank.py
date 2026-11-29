"""Sharp mass of normalized hyperplanes with at least two negative augmented coefficients in a six-dimensional harmonic endpoint optimum; finite true units only."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from math import comb
from scipy.optimize import linprog
import numpy as np
p=Path(__file__).resolve().parent;n=6;b=5
T=[]
def gen(q,z):
 if len(z)==6:T.append(tuple(1-u for u in z+(q,)));return
 for i in range(q+1):gen(q-i,z+(i,))
gen(5,());assert len(T)==462
S=[(0,j)for j in range(1,5)]+[(1,j)for j in range(3)]+[(2,0)]
co={};den=[comb(2,a)*comb(b,j)for a,j in S];needs=den[:];needs[-1]*=2
for c in T:
 if (c[0]==1)+(c[1]==1)!=int(c[0]+c[1]==1):continue
 row=tuple(sum(sum(c[i]for i in A+B)==1 for A in combinations(range(2),a)for B in combinations(range(2,7),j))for a,j in S);fee=int(sum(v<0 for v in c)>=2);co.setdefault((row,fee),c)
U=list(co);X=np.array([row for row,fee in U]).T;Y=[fee for row,fee in U];z=linprog(Y,A_eq=X,b_eq=needs,bounds=(0,None));assert z.success;x=[F(float(v)).limit_denominator()for v in z.x];w=[F(float(v)).limit_denominator()for v in z.eqlin.marginals];lo=sum(d*u for d,u in zip(needs,w));assert all(sum(v*u for v,u in zip(r,w))<=cost for r,cost in U);assert all(sum(u*r[j]for (r,c),u in zip(U,x))==k for j,k in enumerate(needs));assert sum(f*u for (_,f),u in zip(U,x))==lo and min(x)>=0
print('raw classes',S,'orbit total needs',needs,'integer-count dual multipliers',list(map(str,w)),'exact minimum two-negative mass',lo)
print('positive mixture',[(co[v],str(y))for v,y in zip(U,x)if y]);print('direct fixed-unit upper/lower PASS')

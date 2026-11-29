"""Propose using scipy; two rational integer checks in verify_through.py are the proof."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import numpy as np,json,sys,sympy as sy
from scipy.optimize import linprog
p=Path(__file__).resolve().parent;root=Path(sys.argv[1]);q={}
for b in range(2,8):
 r=[list(map(int,l.split()))for l in (root/f'b{b}').read_text().splitlines()];cs=np.array([v[:b-1]for v in r],dtype=float).T;den=[comb(b,j)for j in range(1,b)];A=cs/np.array(den)[:,None];res=linprog(np.ones(len(r)),A_ub=-A,b_ub=-np.ones(b-1),bounds=(0,None));assert res.success
 y=[F(float(-e)).limit_denominator(100000000)for e in res.ineqlin.marginals];idx=[i for i,v in enumerate(res.x)if v>1e-9];x=[F(float(res.x[i])).limit_denominator(100000000)for i in idx];m=sum(x);assert m==sum(y)and all(z>=0 for z in y) and all(z>0 for z in x)
 assert all(sum(F(z[j],den[j])*y[j]for j in range(b-1))<=1 for z in r);assert all(sum(F(r[i][j],den[j])*v for i,v in zip(idx,x))>=1 for j in range(b-1))
 q[str(b)]={'value':str(m),'dual_class_prices':[str(v) for v in y],'primal':[[r[i][b-1:],str(z)]for i,z in zip(idx,x)]};print(b,m,y,q[str(b)]['primal'],flush=True)
(p/'through_2_7.json').write_text(json.dumps(q,separators=(',',':'))+'\n')

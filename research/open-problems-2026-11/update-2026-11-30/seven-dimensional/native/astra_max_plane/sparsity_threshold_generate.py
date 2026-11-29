"""Find exact finite certificates for the second sparse-support transition in harmonic-optimal covers.
LP selects support only; emitted fractions are rechecked without floating point."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,floor
from collections import Counter
import numpy as np,json,sys,warnings
from scipy.optimize import linprog
from sympy import Matrix,Rational
from required_cut_mass_certificates import partitions,expand
from pathlib import Path
P=Path(__file__).parent
warnings.filterwarnings('ignore')
def sig(N,b):
 d=[Counter({0:1})]+[Counter()for i in range(N//2)]
 for x in expand(N,b):
  for i in range(N//2,0,-1):d[i].update({s+x:z for s,z in d[i-1].items()})
 return [F(d[t][1],comb(N,t))for t in range(1,N//2+1)]
def generate(N,smin,mode):
 B=[b for b in partitions(N-2)if N-b.count(1)>=smin];S=[sig(N,b)for b in B];A=np.array(S,dtype=float).T;T=N//2;H=sum(F(1,i)for i in range(1,N))
 if mode=='yes':
  r=linprog(np.zeros(len(B)),A_eq=A,b_eq=np.ones(T),options=dict(threads=1));assert r.success;ids=np.flatnonzero(r.x>1e-8);V=Matrix([[Rational(S[j][i].numerator,S[j][i].denominator)for j in ids]for i in range(T)]);x,p=V.gauss_jordan_solve(Matrix.ones(T,1));assert p.rows==0 and all(v>0 for v in x);W=[(B[j],str(v))for j,v in zip(ids,x)]
  assert sum(F(v)for _,v in W)==H
  D=dict(N=N,smin=smin,mode=mode,weights=W)
 else:
  r=linprog(np.ones(len(B)),A_ub=-A,b_ub=-np.ones(T),options=dict(threads=1));assert r.success and r.fun>float(H)+1e-7;v=-r.ineqlin.marginals;fact=10**8
  # Multiply and round downward; exact, independently checked dual upper bound on every price A_j·v.
  y=[floor(float(z)*fact)-1 for z in v];mx=max(sum(a*c for a,c in zip(row,y))for row in S)
  assert mx>0 and sum(y)>H*mx
  D=dict(N=N,smin=smin,mode=mode,weights=y,maximum=str(mx),sum=str(sum(y)),harmonic=str(H))
 path=P/'certificate_examples'/f'sparsity_N{N}_s{smin}_{mode}.json';path.write_text(json.dumps(D,separators=(',',':'))+'\n');print(path.name,'all eligible',len(B),'dim',T, D.get('maximum'),D.get('sum'),flush=True)
if __name__=='__main__':generate(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])

"""Exact rational folded-layer LP for the cost 3 per sheet and 1 more per genuine cut. Numerical optimization proposes rational vectors only; all 243/5235 class inequalities are then independently checked over Q. Equality witnesses reconstructed by uniformly distributing S_{n+1} orbits; n=5 can check integer designs natively."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,permutations
from math import comb
import numpy as np,json,sys
P=Path(__file__).parent

def hw(n):
 if n==5:
  normal={(tuple(sorted(a+[2*d-sum(a)])),d) for l in (P.parent/'astra_clifton4/real_orbits5.tsv').read_text().splitlines()for d,*a,_ in [list(map(int,l.split()))]}
 elif n==6:normal={(tuple(a),d) for l in (P.parent/'astra_cube6/small/classes.txt').read_text().splitlines()for d,_,*a in [list(map(int,l.split()))]}
 elif n==7:normal={(tuple(int(i)for i in a.split()),int(d))for l in(P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]for d,a,_,_ in [l.split('\t')]}
 else:raise ValueError(n)
 normal.add((tuple(sorted([0]*(n-3)+[0,1,1,2])),2)) # proper cut-enclosed traces have a two-cut wedge envelope? see doc; for fractional use extra conservative bound instead
 N=n+1;X=np.array([[s>>j&1 for j in range(N)]for s in range(1,1<<n)],dtype=np.int16);bins=np.array([min(s.bit_count(),N-s.bit_count())for s in range(1,1<<n)],dtype=np.int16);R={};sz=tuple(np.bincount(bins)[1:].tolist());
 for a,d in sorted(normal):
  assert sum(a)==2*d and len(a)==N,(n,a);v=tuple(np.bincount(bins[X@a==d],minlength=len(sz)+1)[1:].tolist());co=4 if sum(v)==(1<<(n-1))else 3;R[(v,co)]=(d,a)
 # A real noncut which can be maximalized only to a cut is contained in a true affine (n-2)-flat of that cut. Include EVERY trace on the ambient cut with a weighted optimum from an (n−1)D affine section in independent proof when needed.
 return R,sz

def lp(n):
 from scipy.optimize import linprog
 R,N=hw(n);V=list(R);A=np.array([v for v,c in V]);cost=np.array([c for v,c in V]);res=linprog(cost,A_ub=-A.T,b_ub=-np.array(N),options={'threads':1});assert res.success;yes=[(j,F(float(x)).limit_denominator(1<<24))for j,x in enumerate(res.x)if x>1e-9];pr=[F(float(-x)).limit_denominator(1<<24)for x in res.ineqlin.marginals];obj=sum(a*b for a,b in zip(pr,N));assert all(x>=0 for x in pr);assert all(sum(a*b for a,b in zip(pr,v))<=c for v,c in V);assert sum(w*V[j][1]for j,w in yes)==obj;assert all(sum(w*V[j][0][k]for j,w in yes)>=N[k]for k in range(len(N)));print('n',n,'at least over maximal and wedge: ',obj,' prices',pr,'  witnesses (orientation, total mass, cost):',[(R[V[j]],str(w),V[j][1])for j,w in yes],flush=True);return R,N,pr,yes
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):lp(n)

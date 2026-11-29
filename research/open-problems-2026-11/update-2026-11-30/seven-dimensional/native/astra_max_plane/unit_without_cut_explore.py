"""Explore, then verify separate exact certificates, for symmetric fractional unit convex hull excluding cuts."""
from math import comb,factorial
from collections import Counter
from fractions import Fraction as F
from scipy.optimize import linprog
from pathlib import Path
import numpy as np,sys
def parts(m,M=9999):
 if m==0:yield ();return
 for j in range(min(m,M),0,-1):
  for q in parts(m-j,j):yield(j,)+q
def sig(N,b):
 a=[1-v for v in b]+[1]*(N-len(b));k=N//2
 dp=[{}for j in range(k+1)];dp[0][0]=1
 for z in a:
  for j in range(k,0,-1):
   for q,v in dp[j-1].items():dp[j][q+z]=dp[j].get(q+z,0)+v
 return [dp[j].get(1,0)/comb(N,j)for j in range(1,k+1)]
def go(N):
 bs=[v for v in parts(N-2)if v[0]>=2];A=np.array([sig(N,v)for v in bs]).T;s=linprog(np.ones(len(bs)),A_ub=-A,b_ub=-np.ones(N//2),options=dict(threads=1));H=sum(F(1,j)for j in range(1,N));delta=s.fun-float(H);print('N',N,'H',H,'pure noncut',F(s.fun).limit_denominator(10000000),'gap',delta,'active',[(bs[i],round(z,5))for i,z in enumerate(s.x)if z>1e-7],flush=True)
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):go(n)

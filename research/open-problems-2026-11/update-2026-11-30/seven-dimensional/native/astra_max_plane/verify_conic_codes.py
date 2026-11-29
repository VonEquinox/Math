import random
from math import comb
from verify_guardo_first_jumps import rowrank
from verify_guardo_multipuncture import evalblock
import numpy as np
def J(D,ms):
 v=0
 for p in range(D//2+1):
  k=D-2*p;a=[max(0,m-p) for m in ms]
  if max(a,default=0)<=k:v+=max(0,2*k+1-sum(a))
 return v
def dist(N,m,D):
 if D<m:return N
 if D<(3*m+1)//2:return N-2
 if D<2*m:return max(1,N-3)
 return max(1,N-2*(D-2*m+2))
R=random.Random(9721);nchecks=0
for N,m in [(4,1),(4,4),(5,2),(6,3),(8,3),(10,2),(14,2)]:
 X=[(t,t*t+3*t+1) for t in R.sample(range(39),N)]
 for D in range(2*m+N//2+1):
  A=[evalblock(2,D,m,x) for x in X];r=rowrank(np.concatenate(A));dt=N;cl=comb(D+2,2)
  for c in range(N+1):
   cr=R.sample(A,c);u=rowrank(np.concatenate(cr)) if cr else 0;assert cl-u==J(D,[m]*c),(N,m,D,c,u)
   if r>u:dt=min(dt,N-c)
   nchecks+=1
  assert dt==dist(N,m,D),(N,m,D,dt)
 print('N m',N,m,'full Hilbert and block distance PASS',flush=True)
for z in range(80):
 N=R.randrange(1,13);D=R.randrange(16);ms=[R.randrange(1,6) for _ in range(N)];X=[(t,2*t*t-t+3) for t in R.sample(range(37),N)]
 u=rowrank(np.concatenate([evalblock(2,D,m,x) for m,x in zip(ms,X)]));assert comb(D+2,2)-u==J(D,ms);nchecks+=1
print('PASS',nchecks,'raw Hasse ranks')

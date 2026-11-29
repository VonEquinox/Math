"""Independently builds original Cartesian Hasse rows on two geometric lines.
Compare the full Hilbert function of every pair of row counts, full min-distance
formula, analytic generalized weights, and samples of heterogeneous demand."""
from itertools import combinations
from math import comb
import random,numpy as np
from verify_guardo_first_jumps import P,rowrank
from verify_guardo_multipuncture import evalblock
def ih(D,A,B):
 out=0
 for i in range(D+1):
  k=D-i;u=sum(max(0,h-i) for h in A)
  v=next((j for j in range(k+1) if j+sum(max(0,h-j) for h in B)<=k),None)
  if v is not None:out+=max(0,k-u-v+1)
 return out
def closed(b,m,d):
 if d<m:return 2*b
 if d<2*m-m//b:return b
 if d<=2*m:return b-1
 return max(1,2*m+b-1-d)
def rank(cr):return rowrank(np.concatenate(cr)) if cr else 0
checks=0; rng=random.Random(818)
for b,M in ((2,5),(3,4),(4,3),(5,3)):
 x1=[(2*j+1,0) for j in range(b)];x2=[(j*j+2,j*j+9) for j in range(b)] # second row y=x+7; crossing (-7,0) unmarked
 for m in range(1,M+1):
  cb=0
  for D in range(2*m+b+1):
   A=[evalblock(2,D,m,x) for x in x1];B=[evalblock(2,D,m,x) for x in x2];ncol=comb(D+2,2)
   rfull=rank(A+B);rr={};delta=2*b;dims=[0]*(2*b+1);pred=dims.copy()
   for c in range(b+1):
    for d in range(b+1):
     sels=rng.sample(A,c)+rng.sample(B,d);nred=rank(sels)
     h=ih(D,[m]*c,[m]*d);assert ncol-nred==h,(b,m,D,c,d,h,ncol-nred)
     assert h==ih(D,[m]*d,[m]*c)
     checks+=1;cb+=1
     if rfull>nred:delta=min(delta,2*b-c-d)
     st=2*b-c-d;dims[st]=max(dims[st],rfull-nred)
     pred[st]=max(pred[st],h-ih(D,[m]*b,[m]*b))
   assert delta==closed(b,m,D),(b,m,D,delta)
   assert pred==dims,(b,m,D,pred,dims)
  print('crossing affine lines',b,'points per line',m,'fold: actual Hilbert / all generalized block weights PASS; raw ranks',cb,flush=True)
for z in range(60):
 b=rng.randrange(2,7);a=rng.randrange(2,7);X=[(i,1) for i in range(a)];Y=[(2*i+2,3*i+14) for i in range(b)]
 A=[rng.randrange(1,6) for x in X];B=[rng.randrange(1,6) for x in Y];D=rng.randrange(14);v=rank([evalblock(2,D,mm,x) for mm,x in zip(A+B,X+Y)])
 assert comb(D+2,2)-v==ih(D,A,B)==ih(D,B,A),(A,B,D,v);checks+=1
print('PASS',checks,'direct Hasse ranks over F_'+str(P))

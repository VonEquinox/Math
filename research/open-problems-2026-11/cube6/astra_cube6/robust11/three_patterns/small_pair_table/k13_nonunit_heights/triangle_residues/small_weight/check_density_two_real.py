from itertools import combinations,product,combinations_with_replacement
from fractions import Fraction
from collections import Counter
from math import gcd
from functools import reduce
import sys
for r in map(int,sys.argv[1:]):
 n=3+2*r;N=n+1;rows=[]
 for p,q in product(range(2),repeat=2):
  c=[1]*N;c[0+p]=c[2+q]=-r;rows.append(c)
 xs=[tuple(s>>i&1 for i in range(n))for s in range(1,1<<n)]
 g=[sum(sum(ci*xi for ci,xi in zip(c,x))==1 for c in rows)//2 for x in xs];ids=[i for i,z in enumerate(g)if z];vonly=[xs[i]for i in ids];D={i for i,z in enumerate(g)if z==2};okS=sum(1<<i for i in ids);t=sum(w<<(2*i)for i,w in enumerate(g))
 def tr(c,k):return sum(1<<i for i,x in enumerate(xs)if sum(a*b for a,b in zip(x,c))==k)
 def found(library):
  L=[(sum(((mask>>i)&1)<<(2*i)for i in ids),mask,z)for mask,z in library.items()];memo={j:v for j,m,v in L}
  for a,m,u in L:
   for b,k,v in L:
    if t-a-b in memo:return(u,v,memo[t-a-b])
 C={}
 for den in range(1,3):
  for c in product(range(-2,3),repeat=n):
   m=tr(c,den)
   if m and not m&~okS:C[m]=(den,c)
  z=found(C)
  if z:print('GENUINE 3',r,z,flush=True);break
 else:
  # enumerate every possible set of desired true linear equations, up to an independent spanning subset.
  # basis entries (pivot, integer augmented coefficients scaled with positive pivot); residual affine consistency checked in augmented space.
  def gauss(an):
   piv=[]
   for ii in an:
    u=[*vonly[ii],1]
    for j,z in piv:
     t=u[j]
     if t:u=[z[j]*a-t*b for a,b in zip(u,z)];gg=reduce(gcd,map(abs,u));u=[a//gg for a in u]if gg>1 else u
    j=next((j for j in range(n)if u[j]),n)
    if j==n:return None
    piv.append((j,u))
   return piv
  def forced(x,piv):
   u=list(x)+[1]
   for j,z in piv:
    t=u[j]
    if t:u=[z[j]*a-t*b for a,b in zip(u,z)]
   return not any(u)
  T={};count=0
  for k in range(1,n+1):
   for an in combinations(range(len(ids)),k):
    b=gauss(an)
    if not b:continue
    m=sum(1<<i for i,x in enumerate(xs)if forced(x,b));count+=1
    if m and not m&~okS:T[m]=an
  z=found(T);print('exact all true trace',r,'positive native',len(ids),'trace basis checked',count,'admissible',len(T),'3 possible',z,flush=True)

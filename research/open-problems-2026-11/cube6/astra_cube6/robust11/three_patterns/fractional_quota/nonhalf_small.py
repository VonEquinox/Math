"""Auxiliary exact small-n check for the full augmented hyperedge-packing result. Sufficient over all Cramer-bounded primitive augmented normals, including nonmaximal extras. Integer arithmetic only."""
from itertools import combinations_with_replacement
from math import gcd,comb,lcm
from fractions import Fraction as F
for n,M in [(4,2),(5,3),(6,6)]:
 d0=lcm(*(j*comb(n,j)for j in range(1,n+1)));w=[0]+[d0//(j*comb(n,j))for j in range(1,n+1)];jw=[w[s.bit_count()]for s in range(1<<n)];g=[((s&-s).bit_length()-1,s&(s-1))for s in range(1,1<<n)];best=-1;num=0
 for c in combinations_with_replacement(range(-M,M+1),n+1):
  z=sum(c);d=z//2
  if z%2 or d<=0 or gcd(d,*c)!=1 or any(v%d==0 for v in c)or all((2*v)%d==0 for v in c):continue
  num+=1;sm=[0]
  for j,p in g:sm.append(sm[p]+c[j])
  f=sum(t for t,vs in zip(jw,sm)if vs==d);assert 2*n*f<=(n-1)*d0,(n,c,F(f,d0));best=max(best,f)
 print('dimension',n,'all-fraction non-half candidates',num,'max harmonic',F(best,d0)if num else 'none','vs threshold',F(n-1,2*n),flush=True)
print('PASS.')

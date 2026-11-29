from itertools import product,combinations
from functools import reduce
from operator import or_
from fractions import Fraction as F
from math import isqrt
from random import Random
from paired_tree_marking import LP,data
from last112_forest_protocol import ctx,L
def valid(a,F):
 return any(j>=0 for j in a) and all(len({a[i]for i in s if a[i]>=0})!=1 for s in F)
def mark(n,F,q):
 return next((a for a in product(range(-1,q),repeat=n)if valid(a,F)),None)
def eup(R):
 U=[reduce(or_,[s for i,s in enumerate(R)if w>>i&1],0)for w in range(1<<len(R))]
 return any(U[a]==U[b]and not(a&b)for a in range(1,len(U))for b in range(1,a))
def core(n,F):
 W=set(range(n))
 while W:
  J=next((W&set(s)for s in F if len(W&set(s))==1),None)
  if not J:break
  W-=J
 return W
def connected(n,F):
 a={0}
 for _ in range(n):a|=set().union(*(set(s) for s in F if a&set(s)))
 return len(a)==n
def chrom(n,F):
 for k in range(1,n+1):
  if any(all(z[i]!=z[j]for i,j in F)for z in product(range(k),repeat=n)):return k
def run():
 C=ctx();r=Random(202611291948);states=tests=graphs=0
 for t in range(500):
  n=r.randrange(2,6);m=r.randrange(1,7);R=[r.randrange(1,1<<m)for _ in range(n)];H=[tuple(i for i,s in enumerate(R)if s>>j&1)for j in range(m)];H=[s for s in H if s];assert eup(R)==bool(mark(n,H,2));b=(1+isqrt(1+8*len(H)))//2;assert bool(core(n,H))==bool(mark(n,H,min(b,n))); states+=1
  q=r.randrange(1,5);a=mark(n,H,q);E=[(1<<q)-1]*n
  if a:
   w=max(sum(a[i]>=0 for i in s)for s in H);h=1+(w-1)*(q-1);M=[[h if a[i]==j else 1 for j in range(q)]for i in range(n)];assert not LP(E,E,H,M,C)
  else:assert LP(E,E,H,data(E,E,{},q,r),C)
  tests+=1
 for n in range(2,6):
  EE=list(combinations(range(n),2))
  for z in range(1,1<<len(EE)):
   H=[e for k,e in enumerate(EE)if z>>k&1]
   if not connected(n,H):continue
   chi=chrom(n,H)
   for q in (max(1,chi-1),chi):assert bool(mark(n,H,q))==(q>=chi)
   graphs+=1
 for n in range(3,10):
  H=list(combinations(range(n),2));E=[(1<<n)-1]*n
  for h in (F(1,3),n-1,n-1+F(1,1000)):
   M=[[h if i==j else 1 for j in range(n)]for i in range(n)];assert LP(E,E,H,M,C)==(h<=n-1);tests+=1
 L.Z3_del_context(C);print('PASS',states,'row dictionaries, EUP and sharp core budget;',graphs,'connected labeled graphs chi-1/chi; exact rational LPs',tests)
if __name__=='__main__':run()

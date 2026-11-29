"""Given only F, reconstruct integer core counts by triangular and Lagrange transforms, raw first hits as a third check."""
from collections import Counter
from itertools import combinations_with_replacement, permutations
from functools import lru_cache
from math import factorial
from random import Random
def sub(m):
 t=m
 while t:yield t;t=(t-1)&m
def solve(F,n):
 phi={};margs=Counter()
 for S in sorted(F,key=int.bit_count):
  a=S.bit_count()
  @lru_cache(None)
  def k(U,r):
   if not U:return 1
   i=U&-U
   return sum(r*factorial(C.bit_count()-1)*k(U^C,r)for C in sub(U)if C&i and S^C in F)
  beta=Counter()
  for A in sub(S):
   if A in phi and phi[A]:beta[A]=phi[A]*k(S^A,A.bit_count())
  phi[S]=beta[S]=factorial(a-1)-sum(beta.values())
  closed=sum(factorial(A.bit_count())*k(S^A,-a)for A in sub(S)if A in F)
  assert a*phi[S]==closed and phi[S]>=0,(F,S,phi[S],closed)
  # native taboos use only F; coefficient of permutations with first exact hit on the given S.
  actual=Counter();bits=[1<<i for i in range(n)if S>>i&1]
  for pi in permutations(bits):
   z=0
   for i in pi:
    z|=i
    if z in F:break
   if z==S:actual[i]+=1
  for i in bits:
   assert sum(f for A,f in beta.items()if A&i)==actual[i],(S,i,F,beta,actual)
   margs[i]+=actual[i]*factorial(n-a)
 return phi,margs
def go(v,h):
 n=len(v[0]);r=len(v);sums=[tuple([0]*r)]
 for vals in zip(*v):
  sums += [tuple(a+b for a,b in zip(z,vals))for z in sums]
 F={i for i,vv in enumerate(sums)if vv==h}
 if not F:return 0,0,0
 pi,m=solve(F,n);return len(F),sum(x>0 for x in pi.values()),sum(factorial(S.bit_count())for S in F)
if __name__=='__main__':
 nr=sr=nt=nf=0; rng=Random(26011128)
 for n in range(1,9):
  for r in range(1,min(n,3)+1):
   vs=([(v,)for v in combinations_with_replacement(range(-2,4),n)]if n<=5 and r==1 else
       [tuple(tuple(rng.randint(-2,3)for i in range(n))for j in range(r))for q in range(60)])
   for v in vs:
    target=tuple(rng.choice((1,2,3,-1))for j in range(r))
    f,t,w=go(v,target);nr+=1;sr+=f;nt+=t;nf+=w
  print('n',n,'all lists',nr,'local hit tables',sr,'positive native tree cores',nt,'raw word orders',nf,'PASS',flush=True)

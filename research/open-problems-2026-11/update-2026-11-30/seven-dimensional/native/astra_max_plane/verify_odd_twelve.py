"""Exact finite bracket on zero-sum subsets, not a bounded-denominator assumption.
Proof of coverage of every relation lattice is in ODD_TWELVE_ZH.md."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache, reduce
from itertools import product, combinations, permutations
from math import comb,gcd,lcm,factorial
from operator import or_
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def primitive(x):
 g=reduce(gcd,map(abs,x));z=tuple(v//g for v in x);return z if next(v for v in z if v)>0 else tuple(-v for v in z)
def odd(x):
 while x%2==0:x//=2
 return x
def cross(x,y):return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
def lcm_sequence(t):
 B=[F(0)]*(t+1)
 for j in range(2,t//2+1):
  B[j]=max(F(comb(3,s),comb(t+1,j+s-1)) for s in range(4))/(2 if j*2==t else 1)
 return B
@lru_cache(None)
def kernels(M):
 k=len(M);P=list(product(*(range(-x,x+1) for x in M)));idx={p:i for i,p in enumerate(P)};bit=[1<<i for i in range(len(P))];zero=(0,)*k;z0=bit[idx[zero]]
 def key(ids):return reduce(or_,(bit[i] for i in ids),0)
 bad=key(i for i,x in enumerate(P) if sum(abs(v) for v in x)==1 or (sum(v!=0 for v in x)==2 and sum(abs(v) for v in x)==2))
 out={z0}
 def add(mask):
  if not (mask&bad):out.add(mask)
 # Full rational rank k: an independent minor bounds the common denominator.
 # Its determinant is at most k! prod M by Leibniz.
 dmax=factorial(k)
 for b in M:dmax*=b
 for d in range(3,dmax+1,2):
  # Choosing each direction positive is harmless if all independent sign changes
  # are also enumerated (done below), including at the finite-rank step.
  for ab in combinations(range(1,1+d//2),k):
   if reduce(gcd,ab,d)!=1:continue
   for a in permutations(ab):
    for signs in product([1,-1],repeat=k-1):
     aa=tuple(v*s for v,s in zip(a,(1,)+signs));add(key(i for i,x in enumerate(P) if dot(aa,x)%d==0))
 # Rank 1: subgroup of a primitive line, with positive integral step h.
 if k>=2:
  us={primitive(x) for x in P if x!=zero}
  for u in us:
   L=min(m//abs(v) for m,v in zip(M,u) if v)
   for h in range(1,L+1):
    if h%2==0:continue
    add(key(idx[tuple(v*j for v in u)] for j in range(-(L//h)*h,L+1,h)))
 # Rank 2 in Z^3: saturate the integer span of two independent bounded relations.
 # Its index is the gcd of two-by-two minors; map on saturated lattice extends
 # over Z^3 because the saturation is a direct summand.
 if k==3:
  cs={(0,0,0)}
  S=[x for x in P if x!=zero and next(v for v in x if v)>0]
  for x,y in combinations(S,2):cs.add(cross(x,y))
  pars={(primitive(c),odd(reduce(gcd,map(abs,c)))) for c in cs if any(c)}
  for v,h in pars:
   rows=[(i,x) for i,x in enumerate(P) if dot(x,v)==0];full=key(i for i,x in rows)
   if not (full&bad):out.add(full);continue # dominates every finite character on this saturation
   for a in product(range(h),repeat=k):
    add(key(i for i,x in rows if dot(x,a)%h==0))
 return idx,out
def consider(ns):
 k=len(ns);t=sum(a+b for a,b in ns);B=lcm_sequence(t);den=lcm(*(x.denominator for x in B));M=tuple(max(a,b) for a,b in ns);idx,K=kernels(M)
 # weights combine all choices giving the same signed multiplicity vector.
 tab=Counter()
 V=product(*(list(product(range(a+1),range(b+1))) for a,b in ns))
 for take in V:
  j=sum(a+b for a,b in take)
  if not B[j]:continue
  mult=1
  for (a,b),(x,y) in zip(ns,take):mult*=comb(a,x)*comb(b,y)
  key=idx[tuple(x-y for x,y in take)];tab[key]+=mult*int(B[j]*den)
 yes=1<<idx[tuple(a-b for a,b in ns)];best=max((sum(v for i,v in tab.items() if (mask>>i)&1) for mask in K if mask&yes),default=0)
 return F(best,den)
def configs(t):
 # Permuting directions, or reversing simultaneously a direction and its signed
 # multiplicities, is already absorbed by the enumerated relation kernels.
 def gen(z,ns):
  if z==0:yield tuple(ns);return
  for a in range(2,z-1):
   for b in range(2,min(a,z-a)+1):
    if ns and (a,b)<ns[-1]:continue
    yield from gen(z-a-b,ns+[(a,b)])
 yield from gen(t,[])
if __name__=='__main__':
 for t in range(4,13):
  cases=list(configs(t))
  rs=[(consider(n),n) for n in cases];v,n=max(rs,default=(0,()))
  print(t,len(cases),str(v), 'limit',F(t,2)-1,'worst',n,flush=True);assert v<=F(t,2)-1

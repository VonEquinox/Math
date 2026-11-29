from zero_return_kernel import weight
from fractions import Fraction as F
from math import factorial,comb
from random import Random
from itertools import combinations,product
def raw(c):
 n=len(c);D=len(c[0]);tup=(F(1),)+(F(0),)*(D-1);res=F(0)
 dp=[(F(0),)*D]*(1<<n)
 for s in range(1,1<<n):
  b=s&-s;dp[s]=tuple(i+j for i,j in zip(dp[s^b],c[b.bit_length()-1]))
  if dp[s]==tup:h=s.bit_count();res+=F(1,h*comb(n,h))
 return res
rng=Random(33627013);V=0
for D in [1,2,3]:
 for n in range(1,11):
  for z in range(40):
   c=[(F(rng.choice([-2,-1,0,1,1,2,3]),rng.choice([1,1,1,2,3])),)+tuple(F(0) if rng.randrange(3) else F(rng.choice([-2,-1,1,2]),rng.choice([1,2]))for j in range(D-1))for i in range(n)]
   ret=weight(c);assert F(ret['weight'])==raw(c),(c,ret);V+=1
print(V,'exact scalar, quadratic-basis and cubic-basis cube evaluations versus raw labelled subsets',flush=True)
C=0
def enc(v,cs):
 k=len(cs);a=[]
 for j in range(1,v+1):
  for truth in (0,1):
   a.append(10**(j-1)+sum(10**(v+k+s)*sum(1 for lit in cl if abs(lit)==j and (lit>0)==truth)for s,cl in enumerate(cs)))
 for s in range(k):
  for t in (1,2,3):a.append(10**(v+s)+t*10**(v+k+s))
 T=sum(10**i for i in range(v+k))+4*sum(10**i for i in range(v+k,v+2*k));return a,T
for v in (2,3):
 for k in (1,2):
  for z in range(5):
   cs=[[rng.choice([-1,1])*rng.randint(1,v) for j in range(rng.randint(1,3))]for s in range(k)]
   sat=sum(all(any(bool(bits[abs(j)-1])==(j>0)for j in cl)for cl in cs)for bits in product((0,1),repeat=v))
   a,T=enc(v,cs);m=len(a);ell=v+k;P=2;S=sum(a);K=S+1;t=K+S;a.extend([K+T,K+S-T]);D=2*P+2;B=1+D*t
   for split in (False,True):
    W=10*(1+2*B+2*P+D*sum(a))+10
    core=[B,B] if not split else [F(2*W+1,2),B-F(2*W+1,2),F(4*W+1,2),B-F(4*W+1,2)]
    aug=[F(1)]*P+[-P]+[-D*j for j in a]+core
    assert sum(aug)==2
    n=len(aug)-1;s=int(split)
    want=P+2*sat*(F(1,comb(n-1,ell+1+s))+F(1,comb(n-1,m-ell+1+s)))
    # Sparse subset loss dictionary, no numeric-size loop; cap is enormous here but test cases small.
    out=weight([[x]for x in aug[:-1]]);assert n*F(out['weight'])==want,(aug,want,out)
    if v==2 and k==1:assert n*raw([(F(x),)for x in aug[:-1]])==want
    C+=1
print(C,'equal-two-big/four-half CNF reductions checked with independent zero-return DP; smallest also direct complete cube',flush=True)

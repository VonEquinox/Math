"""Direct rational checks of the point inequality, the random-pair inequality, and the uniform dyadic theorem."""
from math import comb
from fractions import Fraction as Q
from itertools import combinations
from random import Random
def wt(d):
 n=len(d)-1;assert sum(d)==2
 return sum((Q(sum(sum(v)==1 for v in combinations(d[:-1],i)),i*comb(n,i))for i in range(1,n+1)),Q())
def pairs(labels):
 if not labels:yield [];return
 i,*others=labels
 for k,j in enumerate(others):
  for P in pairs(others[:k]+others[k+1:]):yield [(i,j)]+P
def main():
 checks=0
 for q in range(2,7):
  for b in range(1,11):
   for p in range(1,16):
    for x in range(b+1):
     for u in range(p+1):
      if u+x in (0,p+b):continue
      assert comb(q*b,q*x)*comb(b+p-2,x+u-1)<=comb(b,x)*comb(q*b+p-2,q*x+u-1)
      checks+=1
 rng=Random(774);profiles=sub=0
 for n in range(2,10):
  for run in range(120):
   e=rng.randrange(1,5);v=[Q(rng.randint(-9,11),2**e) for _ in range(n)];d=v+[2-sum(v)];f=wt(d)
   assert sum(k.denominator!=1 for k in v)<=2*n*(1-f);profiles+=1
   mx=max(a.denominator for a in d)
   if mx==1:continue
   M=[i for i,a in enumerate(d)if a.denominator==mx];I=[i for i in range(len(d))if i not in M]
   assert len(M)%2==0
   if not I or len(M)>8:continue
   V=[];m=n-len(M)//2
   for P in pairs(M):
    z=[d[i] for i in I]+[d[i]+d[j]for i,j in P];V.append(m*wt(z));sub+=1
   assert n*f<=sum(V)/len(V)
 print('Binomial pointwise comparisons:',checks,'; dyadic original normals:',profiles,'; exact paired quotients:',sub,'; PASS')
if __name__=='__main__':main()

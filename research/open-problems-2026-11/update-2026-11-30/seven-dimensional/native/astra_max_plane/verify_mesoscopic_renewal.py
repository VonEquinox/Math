from math import exp,factorial
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as mm
def calc(types,d,exact=False):
 num=F if exact else float;memo={}
 def row(S,t):
  if S not in memo:memo[S]=[num(1)]
  c=memo[S];M=sum(a*n for a,n in S);q=sum(n for a,n in S)
  while len(c)<=t:
   k=len(c);v=(q-1)*c[-1]
   for i,(a,n) in enumerate(S):
    if a<k:
     T=S[:i]+(((a,n-1),) if n>1 else ())+S[i+1:]
     v-=n*row(T,k-a-1)
   c.append(c[-1]+v/(M-k+2))
  return c[t]
 M=sum(a*n for a,n in types);q=sum(n for a,n in types);p=M-d
 return row(tuple(types),d)*(p+q)/(p+1)
def cube(a,d):
 from math import comb
 p=sum(a)-d;q=len(a);n=p+q;w=F(0)
 for m in range(1<<q):
  k=1+sum(x for i,x in enumerate(a) if m>>i&1);j=k+m.bit_count()
  if k<=p:w+=F(comb(p,k),j*comb(n,j))
 return n*(1-w)
from collections import Counter
z=0
for a in mm(range(1,6),4):
 tp=list(sorted(Counter(a).items()))
 for d in range(sum(a)+1):
  assert calc(tp,d,True)==cube(a,d);z+=1
print('exact recursion versus original grouped cube subsets:',z)
for name,A,q,t,types,truth in [
 ('uniform',A,4*A,t,[(A,4*A)],sum((-1)**j*exp(t-j)*(t-j)**j/factorial(j) for j in range(int(t)+1)))
 for t in [.5,1.,1.5,2.,2.5] for A in [30,100,320]]+[
 ('two scales',A,4*A,t,[(1,2*A),(2*A-1,2*A)],exp(t/2)) for t in [.5,1.,1.5,2.] for A in [30,100,320]]:
 val=calc(types,round(A*t));print(name,A,t,'finite',round(val,7),'limit',round(truth,7))

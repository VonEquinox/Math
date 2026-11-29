from functools import lru_cache
from collections import Counter
from itertools import combinations_with_replacement,product
from math import factorial,gcd
import sys
@lru_cache(None)
def parts(P,k,lo=1):
 if k==1:return [(P,)]if P>=lo else []
 return [(i,)+x for i in range(lo,P//k+1)for x in parts(P-i,k-1,i)]
def theta(v):
 # v includes p positive, q-1 negative labels; the suppressed demand is sum(v)>0.
 a=len(v);total=1<<a;s=[0]*total
 for i,x in enumerate(v):
  t=1<<i
  s[t:t+t]=[z+x for z in s[:t]]
 zero=[i for i in range(total)if s[i]==0];Z=set(zero);r={0:1}
 by=[[]for i in range(a)]
 for t in zero[1:]:
  for b in range(a):
   if t>>b&1:
    by[b].append(t)
 for u in zero[1:]:
  b=(u&-u).bit_length()-1
  r[u]=-a*sum(factorial(c.bit_count()-1)*r[u^c]for c in by[b]if c&u==c)
 x=sum(factorial(a-u.bit_count())*r[u]for u in zero);assert x%a==0
 return x//a
def main(M=17,Q=9):
 best={};N=0
 for P in range(1,M+1):
  for p in range(1,(Q>>1)+1):
   for q in range(p,Q-p+1):
    for u in parts(P,p):
     for v in parts(P,q):
      if p==q and u>v or gcd(*u,*v)!=1 or p+q>P+1:continue
      d=theta(u+tuple(-x for x in v[:-1]))
      b=factorial(p-1)*factorial(q-1)
      assert d>0
      key=(p,q)
      if key not in best or d<best[key][0]:best[key]=(d,u,v)
      if d<b:print('counterexample',u,v,d,b,flush=True);return
      N+=1
  print('mass<=',P,'tested',N,'minima',dict((k,z[0])for k,z in sorted(best.items())if k[0]>=2 and k[1]>=3),flush=True)
if __name__=='__main__':main(*(int(x)for x in sys.argv[1:]))

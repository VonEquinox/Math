"""True good-row spectra, integer conditional occupancy, and an independent quadratic cap for half rows."""
from itertools import combinations,product
from math import comb
from fractions import Fraction as F
from collections import defaultdict
DATA=((-1,1,1,1),(-2,1,1,1,1),(-1,-1,1,1,1,1),(-3,1,1,1,1,1),(-2,-1,1,1,1,1,1),(-1,-1,-1,1,1,1,1,1))
def good_options(s):
 O={}
 for W in DATA:
  w=W+(0,)*(11-len(W));g=w.count(1)-3
  for ins in {tuple(sorted(w[i] for i in v)) for v in combinations(range(11),s)}:
   out=list(w)
   for i in ins:out.remove(i)
   v=ins+tuple(out);A=(1<<s)-1;ss=[0]*2048;c=0
   for x in range(1,2048):
    u=x&(x-1);ss[x]=ss[u]+v[(u^x).bit_length()-1]
    if ss[x]==1 and (x&A).bit_count()%2:c+=1
   k=(g,ins.count(1))
   O[k]=max(O.get(k,0),F(c,1024))
 return O
def halfcap(t):return F(3,8)*(F(comb(t,t//2),2**(t-1)) if t else 1)
def go(s,n_h=0):
 oo=good_options(s);D={(0,0):0}
 for _ in range(8):
  E={}
  for (p,t),v in D.items():
   for (pp,tt),u in oo.items():
    k=(p+pp,t+tt)
    if k[0]<=2:E[k]=max(E.get(k,0),v+u)
  D=E
 m=3-n_h;L={}
 for T in product(range(8),repeat=m):
  t=sum(T)
  L[t]=max(L.get(t,0),sum(halfcap(a)for a in T))
 best=(-100,None);bs=(-100,None)
 for (p,t),v in D.items():
  for tt,w in L.items():
   if t+tt>=4*s:
    if v+w>best[0]:best=(v+w,(p,t,tt,v,w))
    u=min(v,F(7,2))+w
    if u>bs[0]:bs=(u,(p,t,tt,min(v,F(7,2)),w))
 return best,bs
if __name__=='__main__':
 for s in (4,6,8,10):
  for h in [0,1]:print(s,h,go(s,h))

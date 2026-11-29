"""Joint capacity for complementary fourth Walsh probes; only necessary conditions."""
from itertools import combinations,permutations,product
from collections import Counter
from functools import cache
import seven_six_nocut_reduction as H
from seven_six_fourier import A,Dd
T=[sum(1<<i for i in v)for v in combinations(range(8),4)if 7 not in v];I4=T+[255^v for v in T];
@cache
def wal(v):
 d=sum(v)//2;q=[0]
 for u in v[:7]:q+=[k+u for k in q]
 return tuple(sum((-1)**((x&t).bit_count())for x,c in enumerate(q)if c==d)for t in I4)
def go(i):
 u,e=H.S[i];freq={H.D[j]:x for j,x in enumerate(u)if x};ac,dc=freq.get(A,0),freq.get(Dd,0);r=[t for t,c in freq.items()if t not in [A,Dd]for _ in range(c)];cand=[]
 for j,t in enumerate(r):
  w={v for L in H.W[t].values()for v in L};cand.append(sorted(w)if j==0 else sorted({q for v in w for q in permutations(v)}))
 ev=e[1]+e[3];od=e[0]+e[2];E=ev+od
 keep=[]
 for y in product(*cand):
  f=[sum(z)for z in zip(*(wal(v)for v in y))]if y else [0]*70
  options=[]
  for h,j in zip(f[:35],f[35:]):
   w=[]
   for x in range(-dc,ac+1):
    for z in range(-dc,ac+1):
     a=6+h-48*x;b=6+j-48*z
     if max(abs(a),abs(b))<=E and abs(a+b)<=2*ev and abs(a-b)<=2*od:w.append((x,z))
   options.append(tuple(w))
  st={(0,0)}
  for w in options:st={(q+max(0,x)+max(0,z),r+max(0,-x)+max(0,-z))for q,r in st for x,z in w if q+max(0,x)+max(0,z)<=ac and r+max(0,-x)+max(0,-z)<=dc}
  if any(q-r==ac-dc for q,r in st):keep.append((y,options))
 print('paired',i+1,len(keep),'/',math.prod(map(len,cand)),[(len(v),f)for v,f in Counter(keep[0][1]).items()]if keep else None,flush=True);return keep
import math
if __name__=='__main__':
 for i in (0,5,6,7,8,9,30):go(i)
